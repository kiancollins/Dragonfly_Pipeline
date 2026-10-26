# START HERE — current state of the pipeline

The short snapshot: how to run it today, what data exists, what's open, what's next, and how to
work with the user. **`PIPELINE_PLAN.md` has the full explanation** — every stage, the methods
and why, the Dragonfly/Fiji facts, and the validation record. Read it before changing a method.

Last updated **2026-10-26**. `PIPELINE_PLAN.md` still dates from 2026-09-16 and does not yet
describe Dragonfly 2027.1, Fast Split, or the failed-split floor — see Next, item 1.

---

## Status

**The pipeline runs a whole biopsy from one command, and is now being pushed across the study
one biopsy at a time.** It segments in **Dragonfly 2027.1** and splits nuclei with **Fast Split**,
not connected components.

**One biopsy is complete: Subject 1 BL R** — 30 sections, 11 fibers, 1,823 nuclei, finished
2026-10-23. That is the only biopsy with results on disk.

**A drive-wide sweep was attempted overnight 2026-10-23→24 and failed almost completely.**
22 biopsies, 641 sections, every one `dragonfly / no status` — the known failure mode where a
second Dragonfly instance backs off silently and the section never writes a status file. The
sweep opened a new Dragonfly per biopsy without closing the last. Fixed 2026-10-26 (commits
`e56232e`, `cbbff8d`, `151bdd7`); see Recent changes.

**That fix is under test right now.** Subject 1 D3 L, 27 sections, started 2026-10-26 12:02 —
the first sections came back `ok` in ~200 s each. Until this run finishes, treat the sweep as
unproven: it has only ever been shown to work on one biopsy.

---

## How to run it

From the project root, conda base active. **Close `master_spreadsheet.xlsx` in Excel first** —
every run checks and refuses to start otherwise. **Check no Dragonfly is already running**, or
the sections fail with no status.

The bare `python` on PATH is a different install without scikit-image. Use conda base:

```bash
"C:/Users/Dreyer Lab/anaconda3/python.exe" df_pipeline.py
```

```bash
python df_pipeline.py                                    # every ND2 in Dragonfly Analysis/raw_data/
python df_pipeline.py --raw-dir "D:\Subject 1 BL R"      # one biopsy, read in place off a drive
python df_pipeline.py --raw-dir "D:\24_Wu_Data" --all-biopsies   # every biopsy under a parent
python df_pipeline.py --from-stage dragonfly             # from TIFs already in input_data/
python df_pipeline.py --from-stage analysis --only STEM  # re-analyze only, seconds each
```

| flag | effect |
|---|---|
| `--from-stage {fiji,dragonfly,analysis}` | start here and run every later stage (default `fiji`) |
| `--only NAME` | repeatable. A section stem (`1_BL_R_Fiber1-1_01`) normally; **a biopsy folder name** under `--all-biopsies`, matched case-insensitively. Required with `--from-stage analysis` |
| `--raw-dir PATH` | where the ND2s are. **One biopsy folder**, normally an external drive, never copied locally. Split images still go to `input_data/` |
| `--all-biopsies` | `--raw-dir` points at the **parent**; run every biopsy under it one at a time, clearing each one's split images before the next. Skips biopsies already analysed, so an interrupted sweep restarts |
| `--output-tag NAME` | everything into a parallel tree — `data-NAME/` and `Dragonfly Analysis/NAME/` — for comparing a method change without overwriting results |
| `--session-batch N` | save a `.ORSSession` every N sections and release them from memory (default 5; `0` keeps everything loaded) |
| `--close-dragonfly` | close Dragonfly at the end. **Default: it stays open** with the current batch loaded for review (~5 GB per section) |

- **What runs:** `fiji` takes every `*.nd2` in the raw dir; `dragonfly` every stem with both TIFs
  in `input_data/`; `analysis` takes `--only`. A section that fails a stage does not go on. Only
  real sections are queued — `_ECM`, `FiberBundle` and other non-sections are skipped.
- **What happens:** Fiji runs headless. Dragonfly opens on its own (~2 min to start, ~3.5 min per
  section) — leave the window alone. A live progress bar shows which section it is on. Analysis
  takes seconds per section.
- **What you get:** a section × stage table printed and saved to `_run/<run_id>/run_report.txt`;
  exit code `0` all ok, `1` nothing to run or bad arguments, `2` a section failed, `3`
  stage-level failure (workbook locked, Fiji wrote no status, master not rebuilt).
- **Watching a run:** `_run/<run_id>/batch_progress.json` has the index, current stem and every
  finished section with its seconds; `df_fiber_queue.log` is the batch log;
  `<stem>/df_heartbeat.txt` names the current phase and `df_process_segmentation.log` has the
  per-section detail including object counts and ESD distributions.
- **Other scripts:** `python reanalyze_all.py` re-runs the Python analysis for every section from
  Dragonfly data already on disk and rebuilds the master (`--no-history` so the pass does not
  count as a run and flood the Duplicates tab). `python clear_folders.py` empties `raw_data/` and
  the two split-image folders between subjects, with a confirmation; `--dry-run`, `--raw`,
  `--input`. `python python_analysis.py --stem STEM` for one section by hand.
- **In Dragonfly's console:** `import df_process_segmentation; df_process_segmentation.main(job_path)`.
  If `-play_macro` ever stops working: `df_pipeline.write_jobs(stems, df_pipeline.new_run_id())`,
  then `import sys; sys.path.insert(0, r"C:\Users\Dreyer Lab\Desktop\3D_Analysis_Pipeline\macros"); import df_fiber_queue; df_fiber_queue.main(r"<queue.json path>")`,
  then `--from-stage analysis`.

---

## Where things live

Everything the pipeline reads and writes moved under `Dragonfly Analysis/` on 2026-10-21, except
the Dragonfly per-section CSVs and masks, which stay in `data/<stem>/` at the project root.

| | |
|---|---|
| **Source ND2s** | `C:\Users\Dreyer Lab\Desktop\24_Wu_Data` — 6 biopsy folders present locally. `raw_data/` is a disposable staging copy, so `clear_folders.py` never moves anything to `vault/` |
| **Staging** | `Dragonfly Analysis/raw_data/` (empty), `input_data/DAPI-nuclei/` and `input_data/NUCLEOLIN-nucleoli/` (30 pairs, Subject 1 D3 L) |
| **Dragonfly output** | `data/<stem>/` — CSVs, `_channels.csv`, segmentation objects, masks. 43 GB |
| **Analysis output** | `Dragonfly Analysis/output_data/` — `master_spreadsheet.xlsx`, `per_section/<stem>/`, `per_fiber/<fiber>.csv`, `run_history.csv`, `run_failures.csv` |
| **Sessions** | `Dragonfly Analysis/Sessions/<Biopsy>-Analysis/`, one `.ORSSession` per 5 sections |
| **Run scratch** | `Dragonfly Analysis/_run/<YYYY-MM-DD_HH-MM>/` |
| **On disk** | `Dragonfly Analysis/` 224 GB, `data/` 43 GB |

---

## Current data and settings

| | |
|---|---|
| **Complete** | **Subject 1 BL R** — 30 sections, 11 fibers, 1,823 nuclei (39–86 per section, median 59), segmented 2026-10-23 |
| **In progress** | **Subject 1 D3 L** — 27 sections, running since 2026-10-26 12:02 |
| **Failed, to redo** | Subjects 5, 7, 10, 11, 12, 14, 17, 18, 24 — 22 biopsies, 641 sections, all from the broken sweep |
| **Master** | 11 fiber rows × 50 columns; Fiber_Summary, Key (50 rows), Duplicates (24 rows) |
| **Models** | `SF_model1_12` (`c41758cf…`, `[dapi]`), **`N_model1_16`** (`3da768ab…`, `[nucleolin, dapi]`) |
| **Nuclei splitting** | **Fast Split**, erode 8 layers, reserve 4, non-homogeneous on |
| **Nucleoli splitting** | connected components (`"cc"`) — **never Fast Split; erosion destroys them** |
| **Dragonfly debris floors** | nuclei 41.8 µm³, fiber 100 µm³, nucleoli 1 µm³ |
| **Python filter** | nuclei ESD ≥ 5 µm |
| **Failed-split floor** | 58,000 voxels (`python_analysis.FAILED_SPLIT_VOXELS`) — a **label only**, nothing is removed |
| **Dim-channel floor** | peak over background < 10, provisional (`df_process_segmentation.DIM_CHANNEL_PEAK_RATIO`) |
| **Centerline** | 30 slabs, 80 µm smoothing |
| **DBSCAN** | eps 30 µm, min_samples 3 |
| **Voxel** | 0.1615 µm x/y, 0.4 µm z — 0.010439 µm³ |

Subject 1 BL R, across the 11 fibers: nuclei/mm 105–186 (median 159); mean fiber diameter
56.6–76.4 µm (median 68.1); mean nuclei volume 317–395 µm³; domain volume 20,010–24,145 µm³;
peripheral 99.4–100%; nucleoli per nucleus 1.0–1.1 with 30–71% of nuclei having one; Elongated
35–83%, Intermediate 15–61%, Spherical 0.5–7.5%; failed-split 1–12 per fiber, 0.8–6.9%
(48 of 1,823 nuclei, 2.6%).

---

## Open issues

1. **The sweep is unproven.** It has worked on one biopsy. Until the Subject 1 D3 L run finishes
   and a second `--all-biopsies` pass completes, assume it can still fail wholesale. Check
   `run_failures.csv` after every sweep, not just the terminal.
2. **22 biopsies still to run**, all of them once-failed. `--all-biopsies` skips biopsies already
   analysed, so a restart picks up where it stopped.
3. **The dim-channel flag fires on over half the sections** — 17 of 30 on Subject 1 BL R, and it
   is **DAPI** driving it, not nucleolin. DAPI peak-over-background runs 7.3–14.8 with a median of
   10.1, straddling the threshold, while nucleolin runs 4.1–36.6 (median 15.8, only 4 below 10).
   The floor of 10 was set from six *nucleolin* channels. Either the floor needs a per-channel
   value or DAPI needs its own rule; as it stands the flag means little on DAPI.
4. **`failed_split` is uncommitted** and wants a verdict. The floor was read off 12 sections of
   Subject 1 BL R by eye, per fiber (pooling hides the break). It flags 2.6% of nuclei overall and
   6.9% of fiber 4. Decide whether a flagged object should keep counting in `n_nuclei` and in
   every average, which is what it does today.
5. **% peripheral is 99.4–100% on every fiber** — unchanged since September, still worth a look
   against the images / the mentor.
6. **Shape thresholds** — the inherited 0.8/0.55 cutoffs now give 0.5–7.5% Spherical rather than
   zero, but they were never chosen for 3D. Needs the mentor.
7. **Do sections overlap?** `combine_sections` adds sections up assuming not.
8. **Neighbour-fraction and cluster columns** — near-copies of the `%_` columns / parameter-
   dependent; kept for continuity with the old master pending the user and mentor.
9. **Results are no longer in git.** The folder move left `Dragonfly Analysis/output_data/` neither
   tracked nor ignored, so the master and all 164 result files exist in one place on disk only.
   They were committed before the move.
10. **Fiber mesh opacity** — `setOpacityForAllViews(0.1)` doesn't take effect. Low priority.
11. **Splitting touching nuclei beyond Fast Split** — parked (PIPELINE_PLAN 7.1).
    **Rouleaux** — parked, needs a fiber that has one (7.2).
12. **Planned but never built** (PIPELINE_PLAN 7.4) — per-nucleus myonuclear domain, oblate /
    prolate shape classes, border objects, and whether Dragonfly formally replaces Imaris.

---

## Next

1. **Bring `PIPELINE_PLAN.md` up to date.** It is six weeks and ~28 commits behind: no Fast Split,
   no erode tuning record, no 2027.1 notes, no failed-split floor, and it still describes the old
   folder layout. It is the doc to read before changing a measurement, so the gap matters.
2. **Finish the Subject 1 D3 L run**, then sweep the rest of the drive and read `run_failures.csv`.
3. **Resume after a crash** (needs Dragonfly to test). For now restart by hand with
   `--from-stage` / `--only`; `run_report.txt` shows which sections got how far.
4. **Keep Fiji's skip reasons** — `run_fiji` discards Fiji's stdout, so a failed ND2 shows no
   reason.
5. The open questions above, with the user / mentor.
6. Later: delete the `.raw` masks once analysis is final (not while still re-analyzing).

---

## Recent changes

**2026-10-26**
- **`--only` selects biopsy folders** when used with `--all-biopsies`, so one biopsy out of a
  parent can be re-run without editing paths.
- **Re-runs swap sessions atomically** and say so; only superseded rows are kept.
- **The sweep fix:** Dragonfly is closed between biopsies, and non-sections (`_ECM`,
  `FiberBundle`) are no longer counted as work. This is what the overnight sweep died of.

**2026-10-23**
- **`--all-biopsies`**: run every biopsy under a parent folder, one at a time.
- **`--raw-dir`**: read ND2s anywhere, so a biopsy never has to be copied locally.
- **Live progress bar** while Dragonfly works through the queue.
- Fast Split erode 7 → **8**.
- Session files grouped into a per-biopsy folder; **one session per 5 sections** instead of one
  per biopsy, so each file is openable and a long run does not grow.

**2026-10-21**
- **Channel brightness recorded per section**, with a loud warning when a stain is weak. A weak
  stain does not fail anything — it segments the few brightest real objects and fills noise around
  them, which looks plausible and is wrong. `1_D3_L_Fiber7-2` went that way across all three
  sections and was only caught when one found zero nucleoli and crashed the join.
- **`clear_folders.py`**: empty the staging folders, with a real confirmation.
- Everything moved under `Dragonfly Analysis/`; all results cleared before the full re-run.

**2026-10-16 to 10-19**
- **Moved to Dragonfly 2027.1 and split nuclei with Fast Split**, erode tuned by eye on real
  nuclei 30 → 20 → 7. `applyModel` now returns a list.
- **Nucleoli are not Fast Split** — erosion destroys them.
- **Nucleoli model → `N_model1_16`.** The model is stamped onto every segmentation it produces.
- **`--output-tag`**: run into a parallel output tree.
- `split_check` was added to screen a split run for the errors an eye test finds, then **removed**
  in the 2026-10-19 cleanup. It is not in the tree.

**2026-10-07 to 10-09**
- `reanalyze_all.py`: re-run the Python analysis for every section.
- Mean nucleoli per nucleus counts only nuclei that have one.
- Failed sections recorded in `output_data/run_failures.csv`, not just the terminal.

**Uncommitted on `dragonfly-2027`**
- **`failed_split`**: objects above 58,000 voxels are labelled as probably two nuclei the splitter
  never separated — `flag_failed_splits` in `src/constructing.py`, `#_`/`%_failed_split` per
  section and pooled per fiber, three new rows in `master_key.csv`. A label only; every count and
  average still includes them.

---

## How to work with the user

**The user decides the split per task.** They write some code themselves and hand other pieces
over ("go ahead and write it"). Scaffold and review when they're writing; implement when handed
over; ask when unsure. Either way say **where** code lives (file:line) and how pieces connect.

- **"Show me how" means explain, never edit.** Name things concretely: the class/function name,
  its inputs, where it goes. No vague pseudocode; state imports up front ("none" included). Give
  one recommendation, not a menu.
- **Answer the literal question first**, briefly. Don't re-explain what their wording shows they
  know. Read shorthand in context ("stage → process_segmentation" kept the `df_` prefix).
- **Once they've decided, act** — no side checks first.
- **Only do what was asked or agreed.** Don't fold your own suggestions into a task list, and
  don't add analyses beyond the old pipeline's scope.
- **A worry about losing work or data is a requirement**, not something to reassure away.
- **When they want a behaviour, change the default** — a flag they must remember is not the fix.
- **Ask them about things they know from doing the work** (models, click-paths, acquisition,
  what the images look like) in one sentence instead of reverse-engineering it.
- **Never contradict what they saw on screen**, and don't narrate a cause before checking.
- **Build up from what worked, one change at a time**, and state what changed before any
  expensive Dragonfly launch. Never report "it works" from one toy run.
- **Function names and docstrings must say what the thing is for.**
- **When they edit a file mid-task, re-read it before editing.** When their edit conflicts with
  how the code works, ask what they want, then make the code fit.
- **Convention:** function arguments follow the object hierarchy — fiber → nuclei → nucleoli.
