# START HERE — current state of the pipeline

The short snapshot: how to run it today, what data exists, what's open, what's next, and how to
work with the user. **`PIPELINE_PLAN.md` has the full explanation** — every stage, the methods
and why, the Dragonfly/Fiji facts, and the validation record. Read it before changing a method.

Last updated **2026-10-28**. `PIPELINE_PLAN.md` still dates from 2026-09-16 and does not yet
describe Dragonfly 2027.1, Fast Split, or the failed-split floor — see Next, item 1.

---

## Status

**The pipeline runs a whole biopsy from one command and the sweep now works.** It segments in
**Dragonfly 2027.1** and splits nuclei with **Fast Split**, not connected components.

**Five biopsies are complete: 142 sections, 52 fibers.** Subject 1 BL R and D3 L, Subject 5 BL R
and Day 3 L, Subject 7 BL R. Subject 5 Post TX L and R have a handful of test sections each.

**The thing that had been breaking runs for two days is fixed and understood.** Fiji was opening
the whole-biopsy overview scans, and any overview above 2 GiB crashes Bio-Formats outright,
killing the macro before a single section was written. It presented as `Fiji wrote no status file`
with no reason, three biopsies at a time. See *The Fiji crash* below — it is the single most
useful thing in this document if a run ever dies in seconds again.

**Two things now block the rest of the study, and neither is a bug:**

1. **Disk.** 103 GB free, and the sessions alone are 385 GB. At 3.1 GB per section the remaining
   biopsies do not fit. See *Storage*.
2. **Image quality on some biopsies.** Subject 5 Post TX L segments badly — not dim, *hazy* — and
   the brightness check cannot see that failure mode by construction. See Open issues 1–2.

---

## The Fiji crash

**Symptom:** a biopsy stops in 6–30 seconds with `STOPPED: Fiji wrote no status file`, no sections
run, nothing written, no reason given. It hit three Subject 5 biopsies on 2026-10-26 and the same
three again on 2026-10-27.

**Cause:** `discover()` correctly excludes overview scans, ECM images and fiber bundles from the
stem list, but the macro then globbed the raw folder itself and opened **every** `.nd2` it found.
Bio-Formats allocates an image as one Java byte array, so anything over 2 GiB overflows a signed
int:

```
Caused by: java.lang.NegativeArraySizeException: -1716615086
    at loci.formats.MinMaxCalculator.openBytes
```

`-1716615086` read as unsigned is 2,578,352,210 — and `24_Wu_5_Day3_L.nd2` is 2,578,681,856 bytes.
The IJ macro language has no try/catch, so the whole macro dies. `24_Wu_…` sorts before `5_…`, so
it died on the first file every time.

It only hit some biopsies because only some overviews are over the line:

| overview | size | result |
|---|---|---|
| `24_Wu_5_PostTX_L.nd2` | 2.78 GB | crash |
| `24_Wu_5_PostTX_R.nd2` | 2.73 GB | crash |
| `24_Wu_5_Day3_L.nd2` | 2.58 GB | crash |
| `24_Wu_5_BL_R.nd2` | 1.90 GB | opens, 1 channel, skipped cleanly |
| `24_Wu_7_BL_R.nd2` | 1.79 GB | opens, 1 channel, skipped cleanly |

Section files are larger still (3.04 GB) and open fine — they are read plane by plane. It is the
single tiled plane in an overview that overflows, so **file size alone is not a predictor** and a
size check would wrongly skip valid sections.

**Fix:** `run_fiji` passes the exact list as `files=` in the macro argument, and the macro
processes only those. Without `files=` — a person running it from the GUI — it globs as before.
`parse_fiber_name` stays the only thing that decides what a section is; copying that rule into the
macro is what `CLAUDE.md` forbids.

**Also fixed:** the macro writes `_run/<run_id>/fiji_macro.log` itself, one timestamped line per
file *before* opening it. Fiji's launcher is a GUI-subsystem binary — `fiji.bat` exists only to
allocate it a console — and its output reaches neither a pipe nor a file the caller hands it, so
every capture `run_fiji` attempted came back empty. The macro's own log is the only record that
survives, and an empty one is informative: it means Fiji never reached the macro.

Verified 2026-10-27 against `Subject 5 Day 3 L`, the folder holding the 2.58 GB overview: asked for
one section, got `state: ok, processed: 1` in 17 seconds, overview never opened. The full
25-section biopsy then ran end to end in 116 minutes.

---

## The centerline

`src/constructing.py:180` raises `centerline looks diverged` and points here.

`derive_local_axes` cuts the fiber into 30 slabs along its PCA axis and takes each slab's centroid.
`radius_um` is **derived** from the arc length (`area = count·voxel_vol/width`, `width = arc/30`),
so it shrinks when the arc grows. The `wall_NN` columns are **measured** from voxel positions
perpendicular to the path and know nothing about arc. Comparing them is the only genuinely
external check available, and the guard fires when `derived/geometric` leaves 0.75–1.35.

**Do not try to fix a divergence by iterating the slab-centroid path.** It has been tried; it
converges on a worse path. The check exists because divergence reached tortuosity 4.9 and 6.4 on
two earlier occasions while every *internal* metric said the path was fine.

**Three sections failed it on 2026-10-26**, all in Subject 7 BL R: `Fiber6-2_01` (ratio 0.672),
`Fiber6-2_03` (0.660), `Fiber8-2_03` (0.563), arcs 400–441 µm. What distinguishes them is the
mask, not the check:

| | the 3 failures | the 25 that passed |
|---|---|---|
| surface area per voxel | 4080, 4135, 4452 | 1037 – 2550 |
| fiber voxels | 152.7 – 159.4 M | 175 – 446 M |
| Feret max/min | 4.35 – 5.11 | 3.77 – 6.22 (no difference) |

Same outer envelope, ~30% less filled, roughly twice the surface. Slab centroids jitter on a mask
like that and inflate the arc. Re-running the analysis will reproduce the error — the mask is the
problem, not the analysis. Their Dragonfly output is still on disk.

**Not related to image brightness:** all three have healthy DAPI and nucleolin.

---

## Storage

This is now the binding constraint on finishing the study.

| what | per section | cleared between biopsies? |
|---|---|---|
| `.ORSSession` | **~3.1 GB** | no — accumulates |
| `data/<stem>/` masks + objects | ~1.5 GB | no |
| split TIFs in `input_data/` | ~3 GB | yes, by the sweep |

**103 GB free. `Sessions/` is 385 GB and `data/` is 212 GB.** Sessions cost twice what the data
they describe costs, and they are review artifacts only — every measurement is in the per-section
CSVs, and `rebuild_master` rebuilds the workbook entirely from those.

```
Subject_7_BL_R-Analysis    95 GB
Subject_5_BL_R-Analysis    93 GB
Subject_1_BL_R-Analysis    80 GB
Subject_1_D3_L-Analysis    70 GB
```

A 25–30 section biopsy needs roughly 75 GB of transient TIFs plus 40 GB of permanent `data/`.
**Run with `--session-batch 0` unless you specifically want a session to look at** — that is how
Subject 5 Day 3 L was run on 2026-10-27, and it is why it fit. The decision still outstanding is
whether sessions become opt-in by default, get a retention policy, or move to an external drive.

---

## How to run it

From the project root, conda base active. **Close `master_spreadsheet.xlsx` in Excel first.**
**Check no Dragonfly is already running**, or the sections fail with no status.

The bare `python` on PATH is a different install without scikit-image. Use conda base:

```bash
"C:/Users/Dreyer Lab/anaconda3/python.exe" df_pipeline.py
```

```bash
python df_pipeline.py                                    # raw_data/; a folder of BIOPSY FOLDERS sweeps them
python df_pipeline.py --raw-dir "D:\Subject 1 BL R"      # one biopsy, read in place off a drive
python df_pipeline.py --raw-dir "D:\24_Wu_Data" --only "Subject 5 Day 3 L" --redo --session-batch 0
python df_pipeline.py --from-stage dragonfly             # from TIFs already in input_data/
python df_pipeline.py --from-stage analysis --only STEM  # re-analyze only, seconds each
```

| flag | effect |
|---|---|
| `--from-stage {fiji,dragonfly,analysis}` | start here and run every later stage (default `fiji`) |
| `--only NAME` | repeatable. A section stem normally; **a biopsy folder name** when sweeping, case-insensitive. Required with `--from-stage analysis`. **Naming a biopsy always runs it**, analysed or not |
| `--raw-dir PATH` | where the ND2s are. One biopsy folder, or a parent to sweep |
| `--all-biopsies` | sweep every biopsy under `--raw-dir`, or under the default raw folder. Usually unnecessary — a folder holding biopsy folders sweeps automatically |
| `--redo` | run biopsies already analysed instead of skipping them. Skipping exists only so an interrupted sweep can restart |
| `--session-batch N` | one `.ORSSession` per N sections (default 5). **`0` disables sessions** — use it unless you want one to look at |
| `--defer-master` | don't stop when the workbook is open; leave the rebuild to the next run. A sweep passes this to each biopsy automatically |
| `--close-dragonfly` | close Dragonfly at the end. Default: it stays open with the batch loaded for review |
| `--output-tag NAME` | everything into a parallel tree, for comparing a method change |

- **A folder of biopsy folders sweeps automatically.** Fiji needs ND2s directly in the folder it
  is given, so a parent folder can only mean a sweep. It is announced, never silent, and only
  happens when the folder has no sections of its own.
- **Exit codes:** `0` all ok, `1` nothing to run or bad arguments, `2` a section failed,
  `3` stage-level failure that processed nothing, `4` every section ok but the workbook was not
  rebuilt. `4` exists because a locked workbook used to be indistinguishable from a biopsy that
  produced nothing.
- **A locked workbook no longer costs a sweep its biopsies.** The sweep checks once before it
  starts and refuses; after that each biopsy carries `--defer-master`, so a workbook opened part
  way through costs that one rebuild. On 2026-10-27 two biopsies did no work at all because Excel
  happened to be open.
- **To stop a run, press Ctrl-C — do not close the terminal.** Dragonfly is a separate process
  running a self-driving macro queue, so closing the window leaves it segmenting with nothing
  watching. Ctrl-C now always closes Dragonfly and stops a sweep instead of rolling to the next
  biopsy. Closing the window cannot be handled from inside Python: Windows terminates the process
  without running any `finally`. If it happens, the Dragonfly output is still on disk — recover
  with `--from-stage analysis --only <stem>` for each section.
- **Watching a run:** `_run/<run_id>/fiji_macro.log` for the Fiji stage;
  `batch_progress.json` and `df_fiber_queue.log` for Dragonfly; `<stem>/df_heartbeat.txt` for the
  current phase and `df_process_segmentation.log` for per-section detail.
- **Other scripts:** `reanalyze_all.py --no-history` re-runs the Python analysis for every section
  and rebuilds the master. `clear_folders.py` empties the staging folders with a confirmation.
  `python_analysis.py --stem STEM` for one section by hand.
- **In Dragonfly's console:** `import df_process_segmentation; df_process_segmentation.main(job_path)`.

---

## Where things live

| | |
|---|---|
| **Source ND2s** | `C:\Users\Dreyer Lab\Desktop\24_Wu_Data` — 7 biopsy folders. `raw_data/` is a disposable staging copy |
| **Staging** | `Dragonfly Analysis/raw_data/`, `input_data/DAPI-nuclei/`, `input_data/NUCLEOLIN-nucleoli/` |
| **Dragonfly output** | `data/<stem>/` — CSVs, `_channels.csv`, objects, masks. **212 GB** |
| **Analysis output** | `Dragonfly Analysis/output_data/` — `master_spreadsheet.xlsx`, `per_section/`, `per_fiber/`, `run_history.csv`, `run_failures.csv` |
| **Sessions** | `Dragonfly Analysis/Sessions/<Biopsy>-Analysis/`. **385 GB** |
| **Run scratch** | `Dragonfly Analysis/_run/<YYYY-MM-DD_HH-MM>/` |
| **Free disk** | **103 GB** |

---

## Current data and settings

142 sections, 52 fibers in the master. Per-biopsy, from the latest row of each section:

| biopsy | sections | fibers | nuclei | nuclei/mm | mean fiber diam (µm) | DAPI haze | last run |
|---|---|---|---|---|---|---|---|
| 1_BL_R | 30 | 11 | 1,823 | 152 | 68.3 | 1.45 | 10-23 |
| 1_D3_L | 27 | 10 | 1,693 | 154 | 61.9 | 1.49 | 10-26 |
| 5_BL_R | 30 | 10 | 1,724 | 127 | 70.6 | 1.56 | 10-26 |
| 5_Day3_L | 25 | 9 | 1,279 | 118 | 66.5 | 1.42 | 10-27 |
| 7_BL_R | 25 | 10 | 3,204 | 223 | 86.0 | 1.62 | 10-26 |
| 5_PostTX_L | 3 | 1 | 346 | 296 | 74.7 | **1.81** | 10-27 |
| 5_PostTX_R | 2 | 1 | 117 | 131 | 67.7 | 1.58 | 10-27 |

"DAPI haze" is p99 ÷ background, the median per biopsy. Across all 142 sections it correlates
**0.62** with the nuclei count.

**Still to run:** Subject 5 Post TX L (29) and Post TX R (30), minus the test sections above, plus
Subject 7's three centerline failures. The drive holds 7 biopsy folders; the wider study has more.

| | |
|---|---|
| **Models** | `SF_model1_12` (`c41758cf…`, `[dapi]`), `N_model1_16` (`3da768ab…`, `[nucleolin, dapi]`) |
| **Nuclei splitting** | **Fast Split**, erode 8 layers, reserve 4, non-homogeneous on |
| **Nucleoli splitting** | connected components (`"cc"`) — **never Fast Split; erosion destroys them** |
| **Dragonfly debris floors** | nuclei 41.8 µm³, fiber 100 µm³, **nucleoli 0.1 µm³ (10 voxels, lowered 2026-11-18)** |
| **Python filter** | nuclei ESD ≥ 5 µm |
| **Failed-split floor** | 58,000 voxels (`python_analysis.FAILED_SPLIT_VOXELS`) — a **label only** |
| **Dim-channel floor** | peak over background < 10, provisional. **Blind to haze — see Open issue 2** |
| **Centerline** | 30 slabs, 80 µm smoothing, abort outside ratio 0.75–1.35 |
| **DBSCAN** | eps 30 µm, min_samples 3 |
| **Voxel** | 0.1615 µm x/y, 0.4 µm z — 0.010439 µm³ |
| **Stack depth** | varies 155–251 slices (62–100 µm). **Every** fiber mask fills its stack top to bottom and is cut flat by it — `feretMin` equals the stack depth on all 142 sections. Normal, not a defect |

---

## Open issues

1. **Subject 5 Post TX L is segmenting badly, and its 3 sections are in the master as real data.**
   The nuclei model is massively over-calling: 233 objects in `Fiber1-1_01` covering **17.9%** of
   the fiber's volume, where every healthy biopsy sits near 1.5%. Mean nucleus volume 1,110 µm³
   against a normal 366–441. The cause is diffuse haze, not brightness — same background median
   (107 vs 106) and same peak (1297 vs 1357) as a good biopsy, but p99 is 16% higher and p99.9 is
   48% higher. The user's own Fiji measurement agrees: identical ROI, mean 130.3 vs 113.3.
   **Decide whether to drop those rows** before they reach any analysis.
2. **The dim-channel check cannot see this failure mode.** It computes peak ÷ background, so it
   only catches a stain that is too *weak*. Post TX L scored 14.7 and 19.1 — among the best in the
   project. A second check on `p99/background` would catch hazy as well as dim, and the statistic
   is already recorded per section. Don't set the threshold from three sections.
3. **Can hazy images be rescued?** Adjusting levels in Fiji only changes the display LUT; the model
   sees raw values. Dragonfly 2027 ships `OrsFilterRBFShadingCorrection`,
   `OrsFilter3DRBFShadingCorrection` and `HistogramNormalization`, any of which could go before
   `applyModel`. **Untested.** The one-section test is: correct `5_PostTX_L_Fiber1-1_01`,
   re-segment, and see whether nuclei-to-fiber volume lands near 1.5% instead of 17.9%.
   Note the trap: 142 sections are analysed with no preprocessing, and volume is the calibration
   anchor, so turning it on globally means re-running everything for comparability.
4. **Subject 7's counts look high but are probably real.** 223 nuclei/mm against 118–154. Its
   fibers are genuinely bigger (86 µm diameter against 62–71), and the two size-independent
   checks are normal — volume fraction 0.015 and mean nucleus volume 366 µm³, both mid-pack.
   Bigger fibers need more nuclei. Worth a look, not an alarm.
5. **`5_Day3_L` is the wrong timepoint label.** 25 files are named `Day3` where Subject 1 uses
   `D3`, and the regex accepts any alphanumeric token, so it parsed cleanly into a *second*
   timepoint. Anything grouped by timepoint now splits day 3 in two. Fix by renaming the source
   files, not the parser — then delete the stale `5_Day3_L_*` folders under `per_section/` and
   `data/`, since the master is rebuilt from whatever summaries are on disk.
6. **Storage** — see above. A decision, not a bug.
7. **The dim-channel flag fires on over half the sections**, and it is DAPI driving it, not
   nucleolin. The floor of 10 was set from six *nucleolin* channels. Either per-channel floors or
   DAPI needs its own rule.
8. **`failed_split` is uncommitted** and wants a verdict. Flags 2.6% of nuclei overall. Decide
   whether a flagged object should keep counting in `n_nuclei` and every average, which it does.
9. **% peripheral is 99.4–100% on every fiber** — unchanged since September, worth a look against
   the images / the mentor.
10. **Shape thresholds** — the inherited 0.8/0.55 cutoffs were never chosen for 3D.
11. **Do sections overlap?** `combine_sections` adds them up assuming not.
12. **Neighbour-fraction and cluster columns** — near-copies / parameter-dependent; kept for
    continuity pending the user and mentor.
13. **Results are no longer in git.** `Dragonfly Analysis/output_data/` is neither tracked nor
    ignored, so the master and every result file exist in one place on disk only.
14. **Fiber mesh opacity** — `setOpacityForAllViews(0.1)` doesn't take effect. Low priority.
15. **Splitting touching nuclei beyond Fast Split** and **rouleaux** — parked (PIPELINE_PLAN 7.1,
    7.2). **Planned but never built** (7.4) — per-nucleus myonuclear domain, oblate/prolate
    classes, border objects.

---

## Next

1. **Bring `PIPELINE_PLAN.md` up to date.** Six weeks and ~30 commits behind: no Fast Split, no
   erode tuning record, no 2027.1 notes, no failed-split floor, old folder layout.
2. **Decide what to do about Post TX L** — drop the rows, or test shading correction on one
   section first (Open issues 1 and 3).
3. **Free disk before the next biopsy.** Sessions are the only thing here costing more than the
   data it describes.
4. **Add the haze check** (`p99/background`) alongside the dim one.
5. **Rename the `Day3` files** and clear the stale output.
6. **A `stop_pipeline.py`** for when the terminal is already gone: read `dragonfly_pid.txt` from
   the newest `_run` folder, show which run and how far it got, confirm, kill that PID. By PID,
   never by image name — an interactive Dragonfly session must survive it. Designed, not built.
7. Later: delete the `.raw` masks once analysis is final (not while still re-analyzing). At 1.5 GB
   per section this is the largest single reclaim available after sessions.

---

## Recent changes

**2026-10-27 / 28**
- **Fiji is told which files to process** (`files=` in the macro argument) instead of globbing the
  raw folder. This is what had been killing whole biopsies — see *The Fiji crash*.
- **The macro writes its own log**, `_run/<run_id>/fiji_macro.log`, one line per file before
  opening it, because Fiji's GUI-mode launcher defeats every attempt to capture its output. On
  failure `run_fiji` prints that log and distinguishes "never reached the macro" from "died on
  this file".
- **A folder of biopsy folders sweeps automatically**, and `--all-biopsies` no longer demands
  `--raw-dir`.
- **`--only` always runs what you name**, analysed or not; **`--redo`** turns skipping off for a
  whole sweep, and a skipped biopsy now says how to override.
- **A locked workbook no longer costs a sweep its biopsies** — checked once up front, then
  `--defer-master` per biopsy. **New exit code `4`**: every section ok, workbook not rebuilt.
- **Ctrl-C stops things.** It closes Dragonfly instead of leaving it running, and stops a sweep
  instead of moving to the next biopsy.

**2026-10-26**
- **`--only` selects biopsy folders** when sweeping.
- **Re-runs swap sessions atomically** and say so; only superseded rows are kept.
- **The sweep fix:** Dragonfly is closed between biopsies, and non-sections are no longer counted
  as work. This is what the 2026-10-23 overnight sweep died of.

**2026-10-23**
- `--all-biopsies`, `--raw-dir`, live progress bar. Fast Split erode 7 → **8**. Sessions grouped
  per biopsy, one per 5 sections.

**2026-10-21**
- **Channel brightness recorded per section**, with a warning when a stain is weak. (It catches
  dim, not hazy — Open issue 2.)
- **`clear_folders.py`**. Everything moved under `Dragonfly Analysis/`.

**2026-10-16 to 10-19**
- **Dragonfly 2027.1 and Fast Split**, erode tuned by eye 30 → 20 → 7. `applyModel` returns a list.
- **Nucleoli are not Fast Split.** **Nucleoli model → `N_model1_16`**, stamped onto every
  segmentation. `--output-tag`.

**2026-10-07 to 10-09**
- `reanalyze_all.py`. Mean nucleoli per nucleus counts only nuclei that have one. Failed sections
  recorded in `run_failures.csv`.

**Uncommitted on `dragonfly-2027`**
- **`failed_split`**: objects above 58,000 voxels labelled as probably two nuclei. A label only.
- The 2026-10-27/28 changes above, in `df_pipeline.py` and
  `macros/split_images.ijm`.

---

## How to work with the user

**The user decides the split per task.** They write some code themselves and hand other pieces
over ("go ahead and write it"). Scaffold and review when they're writing; implement when handed
over; ask when unsure. Either way say **where** code lives (file:line) and how pieces connect.

- **"Show me how" means explain, never edit.** Name things concretely: the class/function name,
  its inputs, where it goes. No vague pseudocode; state imports up front ("none" included). Give
  one recommendation, not a menu.
- **Answer the literal question first**, briefly. Don't re-explain what their wording shows they
  know.
- **Once they've decided, act** — no side checks first.
- **Only do what was asked or agreed.** Don't fold your own suggestions into a task list, and
  don't add analyses beyond the old pipeline's scope.
- **A worry about losing work or data is a requirement**, not something to reassure away.
- **Never delete anything without being asked.** "It's recoverable" is not a reason.
- **When they want a behaviour, change the default** — a flag they must remember is not the fix.
- **Measure before naming a cause, and say which parts are measured.** Several explanations
  offered during the 2026-10-26/27 debugging were plausible and wrong — instance reuse, disk
  space, stack clipping — and each cost time. The answer came from a stack trace and a byte count.
- **Their observation of the images outranks any inference from the numbers.** When they said the
  Post TX images looked fine in Fiji and the segmentation did not, they were right and the
  segmentation-shape metrics being compared were the wrong tool.
- **Ask them about things they know from doing the work** (models, click-paths, acquisition,
  what the images look like) in one sentence instead of reverse-engineering it.
- **Build up from what worked, one change at a time**, and state what changed before any
  expensive Dragonfly launch. Never report "it works" from one toy run.
- **Function names and docstrings must say what the thing is for.**
- **When they edit a file mid-task, re-read it before editing.**
- **Convention:** function arguments follow the object hierarchy — fiber → nuclei → nucleoli.
