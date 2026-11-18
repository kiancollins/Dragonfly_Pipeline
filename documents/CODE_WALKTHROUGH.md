# Code walkthrough — one section, end to end

Written to be read in order, following a single section from an ND2 file to a row in the master
spreadsheet. Every step names the function that does it and where it lives, so this doubles as the
reference for writing the Methods section and the supplemental.

Companions: `CURRENT_STATE.md` (what runs today, what is open), `PIPELINE_PLAN.md` (why each
method was chosen — note it dates from 2026-09-16 and predates Dragonfly 2027.1 and Fast Split),
`PAPER_OUTLINE.md` (where all this goes in the paper).

Accurate as of **2026-11-13**, branch `dragonfly-2027`.

---

## 0. The shape of the thing

Three stages. Each hands off to the next **through files on disk**, never in memory, so any stage
can be re-run on its own and a crash never loses the stages before it.

```
ND2  ──Fiji──▶  two TIFs  ──Dragonfly──▶  data/<stem>/  ──Python──▶  master_spreadsheet.xlsx
                (DAPI,                    CSVs, masks,               per_section/, per_fiber/,
                 NUCLEOLIN)               .ORSObject                 run_history.csv
```

**A "stem" is the unit of work** — one imaged section, e.g. `1_BL_R_Fiber1-1_01`: subject 1,
baseline, right leg, fiber 1, type 1, section 01. Several sections pool into one fiber; one row per
fiber reaches the master.

### Two Python runtimes, and they are not interchangeable

| Where | Runtime | Rules |
|---|---|---|
| `macros/*.py` | Dragonfly's bundled Python 3.10, pandas 1.5.3 | No f-strings, no argparse, no type hints, `%`-formatting, stdlib only. `ORS*` imports go *inside* functions |
| root and `src/` | conda base, Python 3.13 | f-strings, pathlib, type hints all fine |

Root-level scripts need conda base — the bare `python` on PATH lacks scikit-image:

```bash
"C:/Users/Dreyer Lab/anaconda3/python.exe" df_pipeline.py
```

---

## 1. Entry points

| Command | Function | What it does |
|---|---|---|
| `python df_pipeline.py` | [df_pipeline.py:1389](df_pipeline.py:1389) `main` | All three stages for every section found |
| `python df_pipeline.py --raw-dir <parent>` | [df_pipeline.py:1268](df_pipeline.py:1268) `run_all_biopsies` | Sweeps biopsy folders one at a time |
| `python reanalyze_all.py` | [reanalyze_all.py:60](reanalyze_all.py:60) `main` | Stage 3 only, every section on disk |
| `python python_analysis.py --stem S` | [python_analysis.py:287](python_analysis.py:287) `main` | Stage 3 for one section |
| `python clear_folders.py` | [clear_folders.py:130](clear_folders.py:130) `main` | Empties the staging folders, with confirmation |

`main` resolves arguments, then sets the environment overrides **before importing anything that
reads them** — `MYO_RAW_DIR`, `MYO_DATA_DIR`, `MYO_OUTPUT_DIR` become module constants at import
time, so the order matters. It checks the master workbook is closed
([writing.py:310](src/writing.py:310) `check_master_writable`) before starting, because a locked
workbook would otherwise only surface after hours of segmentation.

**Exit codes:** `0` all ok · `1` nothing to run or bad arguments · `2` a section failed · `3`
stage-level failure that processed nothing · `4` every section ok but the workbook was not rebuilt.

**A folder of biopsy folders sweeps automatically.** Fiji needs ND2s directly in the folder it is
given, so a parent folder can only mean a sweep. Announced, never silent.

---

## 2. Naming — the one rule everything depends on

[loading.py:76](src/loading.py:76) `NAME_PATTERN` and [loading.py:84](src/loading.py:84)
`parse_fiber_name` are the **single** authority on what counts as a section:

```
^(?P<subject>\d+)_(?P<timepoint>[A-Za-z0-9]+)_(?P<leg>[LR])_Fiber(?P<fiber>\d+)-(?P<type>\d+)_(?P<section>\d+)$
```

Anything that does not match — overview scans, `_ECM` images, `FiberBundle` — is not a section and
is skipped. [loading.py:111](src/loading.py:111) `fiber_id` drops the section number to give the
fiber a section belongs to, which is how sections get pooled later.

This rule is **never duplicated**. The Fiji macro does not decide for itself what a section is;
`run_fiji` hands it an explicit file list. That is the fix for the crash described in §3.

> **Known trap:** the timepoint group accepts any alphanumeric token, so `Day3` and `D3` parse into
> two *different* timepoints. Subject 5's files use `Day3`; everyone else uses `D3`. Anything
> grouped by timepoint currently splits day 3 in two. Fix by renaming the source files, not the
> regex.

---

## 3. Stage 1 — Fiji: ND2 → two TIFs

**Driver:** [df_pipeline.py:189](df_pipeline.py:189) `run_fiji`
**Macro:** `macros/split_images.ijm`

Fiji runs headless and splits each ND2 into a DAPI TIF and a NUCLEOLIN TIF, written to
`Dragonfly Analysis/input_data/DAPI-nuclei/` and `.../NUCLEOLIN-nucleoli/`.

Three things about this stage are load-bearing:

1. **Fiji returns no usable exit code.** Success is decided by comparing the TIFs present before
   and after: [df_pipeline.py:376](df_pipeline.py:376) `scan_existing` takes the before picture,
   [df_pipeline.py:348](df_pipeline.py:348) `fiji_verdict` the after.
2. **The exact file list is passed as `files=` in the macro argument.** Without it the macro globs
   the folder and opens *every* ND2 — including whole-biopsy overview scans. Bio-Formats allocates
   an image as one Java byte array, so any overview above 2 GiB throws
   `NegativeArraySizeException` and, since the IJ macro language has no try/catch, kills the whole
   macro before a single section is written. This destroyed three biopsies twice over on
   2026-10-26/27. The macro only globs when `files=` is absent — a person running it from the GUI.
3. **The macro writes its own log**, `_run/<run_id>/fiji_macro.log`, one timestamped line per file
   *before* opening it. Fiji's launcher is a GUI-subsystem binary whose output reaches neither a
   pipe nor a file the caller supplies, so every capture attempt came back empty. On failure
   [df_pipeline.py:141](df_pipeline.py:141) `report_fiji_failure` prints that log — and an empty one
   is itself informative: Fiji never reached the macro.

Fiji writes `macros/fiji_status.json` (`state`, `found`, `processed`, `skipped`), which is a run
artifact, rewritten every run.

---

## 4. Stage 2 — Dragonfly: TIFs → objects, CSVs, masks

The complex stage, because **Dragonfly has no headless mode and never exits.** It is launched with
`-play_macro`, and the only completion signal either side has is a file appearing on disk.

### 4.1 The handoff

```
df_pipeline.write_jobs   ──▶  _run/<run_id>/queue.json      (the list of jobs)
                              _run/<run_id>/<stem>/job.json  (every parameter for one section)
                                      │
                      MYO_QUEUE ──────┘   (env var — -play_macro's own argument never arrives)
                                      │
                              df_fiber_queue.main  ──▶ loops sections
                                      │
                              df_process_segmentation.main(job) ──▶ one section
                                      │
                              df_status.json + df_heartbeat.txt  ──▶ read by the poller
```

- [df_pipeline.py:536](df_pipeline.py:536) `write_jobs` writes the queue and one `job.json` per
  section carrying **every** parameter — model ids, split method, Fast Split settings, debris
  floors, output paths. Nothing is implicit.
- [df_pipeline.py:683](df_pipeline.py:683) `install_macro_entry` writes the small macro stub
  Dragonfly actually plays, which reads `MYO_QUEUE` and calls into `macros/`.
- [df_pipeline.py:764](df_pipeline.py:764) `run_dragonfly` launches Dragonfly and then **polls the
  filesystem**. It uses the heartbeat ([df_pipeline.py:725](df_pipeline.py:725) `_heartbeat`), the
  log size ([df_pipeline.py:732](df_pipeline.py:732) `_log_size`) and per-phase time budgets
  (`PHASE_BUDGET_SECS`, [df_pipeline.py:714](df_pipeline.py:714)) to tell "working" from "stalled
  on a modal dialog". [df_pipeline.py:753](df_pipeline.py:753) `progress_bar` draws the live bar.
- [df_pipeline.py:431](df_pipeline.py:431) `dismiss_dialogs` closes Dragonfly's startup dialogs by
  window title. [df_pipeline.py:474](df_pipeline.py:474) `kill_pid` kills **by PID only** — an
  interactive Dragonfly must survive.
- [df_fiber_queue.py:96](macros/df_fiber_queue.py:96) `save_and_clear_session` saves one
  `.ORSSession` per N sections (default 5, `0` disables) and releases them from memory, so a long
  run does not grow without limit.

> **A second Dragonfly instance backs off silently** and the section fails within a minute with no
> status file. Check none is running before a run. This is also why the sweep closes Dragonfly
> between biopsies.

### 4.2 One section, phase by phase

[df_process_segmentation.py:547](macros/df_process_segmentation.py:547) `main` runs five phases in
this order. Every `print()` is redirected into the per-section log by
[df_process_segmentation.py:56](macros/df_process_segmentation.py:56) `StdoutToLog`, and
[df_process_segmentation.py:92](macros/df_process_segmentation.py:92) `Stage` carries the job,
channels, segmentations, checks and artifacts.

**1. `phase_import`** — [df_process_segmentation.py:249](macros/df_process_segmentation.py:249)
Reads both TIFs as Dragonfly channels. Then the checks that matter most:
- **Spacing validity.** A channel whose calibration Dragonfly does not trust corrupts every volume,
  every Feret and the whole centerline, silently. Checked explicitly, and that spacing is not the
  default 1.0.
- **Channel dimensions match** between DAPI and nucleolin.
- **Channel statistics** ([df_process_segmentation.py:190](macros/df_process_segmentation.py:190)
  `channel_stats`) — background, p99, p99.9, peak, peak-over-background, sampled over 9 slices,
  written to `data/<stem>/<stem>_channels.csv`. A channel below
  `DIM_CHANNEL_PEAK_RATIO = 10.0` is flagged **non-fatally**, because a weak stain does not fail
  anything: it produces a segmentation that finds the few brightest real objects and picks up noise
  everywhere else, which looks plausible and is wrong. Keeping the numbers per section means a
  section analysed weeks ago can still be audited.

**2. `phase_segment`** — [df_process_segmentation.py:362](macros/df_process_segmentation.py:362)
Applies two trained models via `AIInterfaceMethods.applyModel`:

| Model | Id | Inputs | Classes produced |
|---|---|---|---|
| `SF_model1_12` | `c41758cf…` | `[DAPI]` | **Fiber**, **Nucleus** |
| `N_model1_16` | `3da768ab…` | `[NUCLEOLIN, DAPI]` | **Nucleolus** |

Two details worth knowing:
- [df_process_segmentation.py:304](macros/df_process_segmentation.py:304) `one_segmentation` exists
  because `applyModel` returns a **list** in 2027.1 where 2025.1 returned a single segmentation.
  Unhandled this surfaces as `'list' object has no attribute 'setAsTemporaryObject'`, which is what
  the first 2027 run failed with.
- [df_process_segmentation.py:329](macros/df_process_segmentation.py:329) `stamp_provenance` writes
  which model made each segmentation onto the segmentation itself, so a saved object is
  self-describing.

**3. `phase_save_segmentation`** — [df_process_segmentation.py:489](macros/df_process_segmentation.py:489)
Writes `.ORSObject` files so a fiber can be looked at later without re-running inference. Wrapped
and non-fatal — the measurements are already on disk either way.

**4. `phase_mask`** — [df_process_segmentation.py:508](macros/df_process_segmentation.py:508)
Exports the **Fiber** class as a raw binary mask (`fiber_<stem>_raw.dat` + `.raw`), which is what
the Python centerline is built from. Also exports the **Nucleus** class as a second mask —
deliberately *before* `phase_objects`, so it is the raw class with **no island removal** and the
debris floor stays a Python decision. Non-fatal: nothing downstream reads it.

Run before measuring because it frees the analyzer's peak memory.

**5. `phase_objects`** — [df_process_segmentation.py:412](macros/df_process_segmentation.py:412)
Turns each class into individual objects and measures them. Per class:

| Object | Class | Debris floor | Split method |
|---|---|---|---|
| fiber | Fiber | 100 µm³ | `cc` (never splits — it is meant to be one object) |
| nuclei | Nucleus | 41.8 µm³ | **`fastsplit`** |
| nucleoli | Nucleolus | 0.1 µm³ (10 voxels) | **`cc` only** |

**Why nucleoli are never Fast Split:** Fast Split erodes, and the median nucleolus is 1.70 µm
across — 10.5 voxels in xy but only 4.2 in z. Measured 2026-10-16 at erode 20: nucleoli dropped
46 → 38 and 43 → 31, total nucleolar volume fell 14% and 62%, and the smallest survivor came out at
0.00 µm³. Fragments, not objects. Nuclei are ~9 µm ESD and have the depth to take it.

### 4.3 The Dragonfly API library

`macros/df_segmentation_tools.py` is the layer that knows how Dragonfly actually behaves.

| Function | Line | Job |
|---|---|---|
| `objects` | [193](macros/df_segmentation_tools.py:193) | Class → Multi-ROI of individual objects, measured. The main entry point |
| `fast_split` | [135](macros/df_segmentation_tools.py:135) | Instance separation. Erode 8 / reserve 4 — below ~10 the erode depth is the live control |
| `remove_islands` | [569](macros/df_segmentation_tools.py:569) | Debris removal, **µm³ converted to voxels at runtime** |
| `export_mask` | [593](macros/df_segmentation_tools.py:593) | Class → `.dat` + `.raw` binary mask |
| `build_table` | [762](macros/df_segmentation_tools.py:762) | Measurements → table, with the unit scaling |
| `write_csv` | [808](macros/df_segmentation_tools.py:808) | Per-object CSV, column set per object kind |
| `units_report` | [695](macros/df_segmentation_tools.py:695) | Sanity-checks the unit scaling |
| `contour_mesh` | [93](macros/df_segmentation_tools.py:93) | Fiber surface mesh for review |
| `score_against`, `split_sweep` | [358](macros/df_segmentation_tools.py:358), [449](macros/df_segmentation_tools.py:449) | Method-development tools, not used in a normal run |

**Thresholds are physical, never voxel counts** ([df_segmentation_tools.py:564](macros/df_segmentation_tools.py:564)):
41.8 µm³ is 4,000 voxels at this acquisition's 0.1615 × 0.1615 × 0.4 µm, but a fixed voxel count
would mean a different physical size on a different acquisition.

**Nothing in this stage is fatal unless it has to be.** Provenance, meshes, mask exports and
session saves are all wrapped, because a section costs minutes of inference and bookkeeping must
never be what loses it.

### 4.4 What a section leaves on disk

```
data/<stem>/
    <stem>_fiber.csv          one row (the fiber)
    <stem>_nuclei.csv         one row per nucleus
    <stem>_nucleoli.csv       one row per nucleolus
    <stem>_channels.csv       one row per channel (intensity stats)
    fiber_<stem>_raw.dat/.raw binary fiber mask
    nuclei_<stem>_raw.dat/.raw binary nucleus-class mask
    <stem>_SF_seg.ORSObject   saved segmentations
    <stem>_N_seg.ORSObject
```

Plus, in the run folder: `df_status.json` (state, checks, artifacts), `df_heartbeat.txt`,
`df_process_segmentation.log`.

---

## 5. Stage 3 — Python analysis: CSVs → one row

Never touches Dragonfly. [python_analysis.py:91](python_analysis.py:91) `analyze_fiber` orchestrates
`src/`, in this order. Follow the list and you have followed the whole measurement.

### 5.1 Load — `src/loading.py`

[loading.py:155](src/loading.py:155) `load_fiber`, [loading.py:177](src/loading.py:177)
`load_nuclei`, [loading.py:196](src/loading.py:196) `load_nucleoli` read the semicolon-delimited
CSVs and rename columns through [loading.py:26](src/loading.py:26) `COLUMN_MAP`, which is also
where **unit conversion** happens: Dragonfly exports mm and mm³, everything downstream is µm and
µm³, so each entry carries its scale factor (`"Volume (mm³)" → ("volume_um3", 1e-9)`).

Two `COLUMN_MAP` facts worth carrying into the paper:
- `Phi (°)` / `Theta (°)` are the object's **long axis** — verified, dot −0.99995 against the
  fiber's PCA axis.
- `Phi/Theta of Maximum Eigen Vector` is the max-**inertia** axis, which lies *across* an elongated
  object (dot −0.008). Not what you want for orientation.

[loading.py:250](src/loading.py:250) `load_fiber_mask` loads the binary mask, downsamples to
near-cubic voxels (~0.8 µm, by per-axis majority vote), and keeps **only the largest connected
component**, dropping debris specks. It returns the mask plus the *downsampled* spacing — not the
header spacing.

### 5.2 Filter

[filtering.py:8](src/filtering.py:8) `filter_objects` applies the real nucleus cut: **ESD ≥ 5 µm**.
This is the Python-side filter, distinct from the Dragonfly-side debris floor — the Dragonfly floor
clears obvious specks cheaply, and this is the cut that defines a nucleus.

### 5.3 Link nucleoli to nuclei

[constructing.py:11](src/constructing.py:11) `connect_objects` assigns each nucleolus to the
**nearest** nucleus centre of mass, then keeps it only if the distance is within that nucleus's
effective radius (`esd/2 × aspect_ratio^(2/3)`). A nucleolus inside no nucleus gets
`excluded = True` and is left out of every nucleolus measurement — probably not functioning as one
(possibly a satellite cell), and it drops stray specks too. Adds `n_nucleoli` per nucleus.

### 5.4 The fiber centerline — the heart of the spatial measurements

[constructing.py:77](src/constructing.py:77) `derive_local_axes`. Given the mask and its spacing:

1. PCA on all mask voxels gives the fiber's overall axis.
2. Cut into **30 slabs** along that axis; take each slab's centroid.
3. Smooth the path with a Savitzky-Golay filter over an **80 µm** window.
4. Push the two end points out to where the fiber really stops.
5. **Arc length** along the path — `arc_um.iloc[-1]` is the fiber length.
6. Tangent at each point = the local fiber direction.
7. Local cross-sectional area from voxel count (`area = count × voxel_volume / width`), hence
   `radius_um = sqrt(area/π)`.
8. **Wall radius in 12 angular bins** per slab, the 97th percentile of perpendicular voxel
   distances, with sparse bins interpolated.

The first and last rows sit where the fiber leaves the imaged volume, so their area reads low —
**excluded from every summary**.

**The divergence guard** ([constructing.py:161](src/constructing.py:161)): `radius_um` is *derived*
from arc, so it shrinks when arc grows; the wall table is *measured* from voxel positions and knows
nothing about arc. Comparing them is the only genuinely external check available. Outside a ratio
of 0.75–1.35 it aborts. Worth having because divergence has happened twice, reaching tortuosity 4.9
and 6.4, while every *internal* metric said the path was fine.

> **Do not try to fix a divergence by iterating the slab-centroid path.** It has been tried and
> converges on a worse path. When it fires, the mask is the problem.

If there is no mask, [constructing.py:198](src/constructing.py:198) `ref_per_nuclei` falls back to
the global PCA axis from [constructing.py:63](src/constructing.py:63) `derive_fiber_axis` — and
there is then no tortuosity, no local radius and no theta. With a mask,
[constructing.py:211](src/constructing.py:211) `local_ref_per_nuclei` gives each nucleus the
centerline point, tangent and arc position nearest to it.

### 5.5 Per-nucleus measurements

| What | Function | Definition |
|---|---|---|
| Position along fiber, radial distance, **peripheral fraction** | [constructing.py:271](src/constructing.py:271) `distances_per_nuclei` | Radial distance ÷ wall radius *in that nucleus's own direction*. ~1 = at the membrane. `is_central` = fraction ≤ 0.5 |
| Wall radius at a nucleus | [constructing.py:247](src/constructing.py:247) `wall_at_nuclei` | Interpolates between the 12 angular bins |
| Radial geometry | [constructing.py:232](src/constructing.py:232) `axis_distances` | Splits the nucleus-to-axis vector into along-axis and perpendicular parts |
| **Orientation** | [constructing.py:307](src/constructing.py:307) `nuclei_orientation` | Angle between nucleus long axis and local tangent, folded to 0–90° |
| **Shape and orientation classes** | [constructing.py:330](src/constructing.py:330) `classify_nuclei` | See the warning below |
| Fused-nucleus label | [constructing.py:360](src/constructing.py:360) `flag_failed_splits` | `voxel_count > 58,000`. A **label only** — still counted everywhere |
| Neighbours | [constructing.py:384](src/constructing.py:384) `neighbor_features` | Mean distance to the 3 and 5 nearest, plus their shape/orientation composition |
| Clusters | [constructing.py:414](src/constructing.py:414) `dbscan_clustering` | DBSCAN, eps 30 µm, min_samples 3 |

> ### ⚠ The shape thresholds do not match their own documentation
>
> `classify_nuclei`'s **docstring says 0.55 / 0.8**. The **code cuts at 0.4 / 0.65**:
> ```python
> pd.cut(nuclei["feret_ratio"], [0, 0.4, 0.65, 1.0], labels=["Elongated", "Intermediate", "Spherical"])
> ```
> Changed in commit `c60d14d` on 2026-10-19; the docstring was never updated, and
> `CURRENT_STATE.md` open issue 10 still calls them "the inherited 0.8/0.55 cutoffs".
> `src/nucleus_gallery.py` uses 0.41 / 0.64, which is consistent with the current code.
>
> **Every shape-class number in the master was computed with 0.4 / 0.65.** Settle the values and
> fix the docstring before the paper quotes a threshold.

`feret_ratio` is `feret_min_um / feret_max_um` — deliberately the prior 2D paper's minor/major
convention, **not** Dragonfly's `aspect_ratio`, which is an inertia-eigenvalue ratio ≥ 1.

Orientation bins (`Parallel` ≤ 10°, `IM_Orientation` 10–80°, `Perpendicular` ≥ 80°) are taken
straight from the prior 2D pipeline's code, which never published them (see `PAPER_OUTLINE.md`).

### 5.6 Summarise — `src/summarize.py`

Two levels, and both emit columns in the master's order (`documents/master_key.csv`).

**[summarize.py:23](src/summarize.py:23) `summarize_data`** — one row per **section**. Every key is
always present, NaN when unavailable, so all section rows share one column set. Counts and
percentages read the `shape_class` / `orientation_class` columns rather than re-thresholding the
raw angles, so the row can never disagree with the per-nucleus table.

Column families: nuclei counts and per-mm · nucleoli (per nucleus, % with any, % excluded) ·
position (% peripheral / central, mean/median/SD peripheral fraction) · volumes · fiber geometry
(volume, surface area, diameter mean/min/max/SD, length, chord, tortuosity) ·
`nuclei_volume_fraction` · `domain_volume_um3` · `surface_domain_um2` · sphericity and feret ratio ·
shape and orientation class counts and percentages · angle statistics · NN3/NN5 context ·
clustering.

Two definitions that are easy to get wrong:
- **`mean_nucleoli_per_nucleus` is averaged over nuclei that HAVE at least one nucleolus**, not over
  every nucleus. Including the empty ones blended two different questions — how many nucleoli a
  nucleus carries, and how often a nucleus carries any — and the second is reported separately as
  `%_nuclei_with_nucleoli`.
- **`domain_volume_um3` is fiber volume ÷ nuclei count**, a single number, not a per-nucleus
  distribution. The per-nucleus version is designed but unbuilt.

**[summarize.py:180](src/summarize.py:180) `combine_sections`** — pools one fiber's sections into
its master row. Sections are separate, non-overlapping parts of one fiber, so this is **not** an
average of rows — that would let a 25-nucleus section count as much as an 81-nucleus one. Instead:

| Quantity | How it pools |
|---|---|
| counts, lengths, volumes, areas | added up |
| percentages, per-mm values | recomputed from those totals |
| means over nuclei | weighted by each section's `n_nuclei` |
| means over nucleoli | weighted by nucleoli inside a nucleus |
| nucleolus/nucleus volume ratio | weighted by nuclei with nucleoli |
| mean fiber diameter | weighted by section length |
| `largest_cluster_n` | the largest in any section |

A value **any** section is missing makes the fiber's value NaN, never a total over only some of its
sections. That is why a column added later (like `#_failed_split`) reads blank until every section
is re-analysed.

### 5.7 Write — `src/writing.py`

| Step | Function | Output |
|---|---|---|
| Per-section log, teed from stdout | [94](src/writing.py:94) `run_log` | `per_section/<stem>/<stem>_log.txt` |
| Enriched per-object tables | [230](src/writing.py:230) `write_fiber_tables` | `per_section/<stem>/<stem>_{nuclei,nucleoli}_enriched.csv` |
| The section summary row | [210](src/writing.py:210) `write_fiber_summary` | `per_section/<stem>/<stem>_summary.csv` |
| Run history | [254](src/writing.py:254) `append_history` | `run_history.csv`, one row per section per run |
| Failures | [272](src/writing.py:272) `append_failures` | `run_failures.csv` |
| **The master** | [401](src/writing.py:401) `rebuild_master` | `master_spreadsheet.xlsx` |

**`rebuild_master` rebuilds the whole workbook from scratch from every per-section summary on
disk.** Re-running a section therefore *replaces* its row rather than appending — and deleting a
stale `per_section/<stem>/` folder is how you remove a section from the results. Tabs:
`Fiber_Summary` (one row per fiber), `Key` (column definitions from
`documents/master_key.csv`, via [378](src/writing.py:378) `column_key`), `Duplicates` (every run of
any section run more than once), `Failures`. [348](src/writing.py:348) `sort_fibers` sorts by
subject then fiber, numerically.

**Everything is written atomically** ([184](src/writing.py:184) `write_atomically`) — write to a
temporary file, then replace — so a crash cannot corrupt the master or the history.

---

## 6. Every guard rail in one place

The automated checks are a selling point, so here they are collected. "Abort" means the section
fails and writes no row.

| Check | Where | Behaviour |
|---|---|---|
| Master workbook closed | [writing.py:310](src/writing.py:310) | Refuses to start (or defers with `--defer-master`) |
| Channel spacing valid, not default | [df_process_segmentation.py:249](macros/df_process_segmentation.py:249) | Abort |
| DAPI/nucleolin dimensions match | same | Abort |
| Channel not dim (peak/background ≥ 10) | same | **Warn only** |
| Expected classes present | [df_process_segmentation.py:362](macros/df_process_segmentation.py:362) | Abort (nucleoli warn) |
| Possibly-fused nuclei (ESD ≥ 13 µm) | `FUSION_FLAG_ESD_UM` | Warn |
| Nuclei export empty | [python_analysis.py:91](python_analysis.py:91) | Abort |
| Every object below the ESD floor | same | Abort |
| Median nucleus ESD ≤ 20 µm (unit sanity) | same | Abort |
| Nuclei volume ≥ 1.0 × fiber volume | `NUCLEI_FRACTION_IMPOSSIBLE` | Abort — geometrically impossible |
| Nuclei volume > 0.10 × fiber volume | `NUCLEI_FRACTION_WARN` | **Warn only**, row still written |
| Mask and CSV describe the same fiber (±10%) | [python_analysis.py:91](python_analysis.py:91) | Abort |
| Centerline divergence (ratio 0.75–1.35) | [constructing.py:161](src/constructing.py:161) | Abort |
| Nucleoli export empty | [python_analysis.py:91](python_analysis.py:91) | Abort |

The volume-fraction check is the one to understand. The unit check takes the **median** ESD, robust
on purpose, so a handful of enormous blobs among normal nuclei leaves it untouched — one section
passed with 3 objects averaging 431,346 µm³, roughly 1,100× a real myonucleus, and reached the
master reading 6.2 nuclei/mm against a normal 110–250. Robust statistics are the wrong tool for
finding outliers; the volume fraction is a **total**, so one bad object moves it. Measured across
870 sections: median 0.017, p99 0.19, and every one of the twelve sections above 0.10 was visibly
over-segmented.

---

## 7. Every parameter, and where it lives

| Parameter | Value | Defined in |
|---|---|---|
| Voxel size | 0.1615 × 0.1615 × 0.4 µm | acquisition |
| Nuclei debris floor | 41.8 µm³ | [df_segmentation_tools.py:564](macros/df_segmentation_tools.py:564) |
| Fiber debris floor | 100 µm³ | same |
| Nucleoli debris floor | 0.1 µm³ = 10 voxels | [df_segmentation_tools.py](macros/df_segmentation_tools.py) |
| Nuclei split method | `fastsplit` | [df_pipeline.py:93](df_pipeline.py:93) |
| Fast Split erode / reserve | 8 / 4 layers, non-homogeneous | [df_pipeline.py:104](df_pipeline.py:104) |
| Nucleoli split method | `cc` | [df_pipeline.py:97](df_pipeline.py:97) |
| Fiber model | `SF_model1_12` `c41758cf…` | [df_pipeline.py:109](df_pipeline.py:109) |
| Nucleoli model | `N_model1_16` `3da768ab…` | [df_pipeline.py:110](df_pipeline.py:110) |
| Dim channel floor | peak/background < 10 | [df_process_segmentation.py:182](macros/df_process_segmentation.py:182) |
| Fusion warn | ESD ≥ 13 µm | [df_process_segmentation.py:53](macros/df_process_segmentation.py:53) |
| Nucleus ESD floor | 5 µm | [python_analysis.py:22](python_analysis.py:22) |
| Volume-fraction abort / warn | 1.0 / 0.10 | [python_analysis.py:31](python_analysis.py:31) |
| Centerline slabs / smoothing | 30 / 80 µm | [python_analysis.py:33](python_analysis.py:33) |
| DBSCAN eps / min_samples | 30 µm / 3 | [python_analysis.py:35](python_analysis.py:35) |
| Failed-split floor | 58,000 voxels | [python_analysis.py:45](python_analysis.py:45) |
| Shape class cuts | **0.4 / 0.65** (docstring says 0.55/0.8) | [constructing.py:349](src/constructing.py:349) |
| Orientation class cuts | 10° / 80° | [constructing.py:353](src/constructing.py:353) |
| Session batch size | 5 sections | [df_pipeline.py:61](df_pipeline.py:61) |
| Mask downsample target | ~0.8 µm cubic | [loading.py:250](src/loading.py:250) |

Several of these are tuned from measurements and say so in their docstrings. **Do not change one
without re-measuring** — and remember that volume is the calibration anchor, so anything shifting
volume shifts every derived measurement.

---

## 8. Where everything lives on disk

| | |
|---|---|
| Source ND2s | `C:\Users\Dreyer Lab\Desktop\24_Wu_Data` |
| Staging | `Dragonfly Analysis/raw_data/`, `input_data/DAPI-nuclei/`, `input_data/NUCLEOLIN-nucleoli/` |
| Dragonfly output | `data/<stem>/` |
| Analysis output | `Dragonfly Analysis/output_data/` — master, `per_section/`, `per_fiber/`, `run_history.csv`, `run_failures.csv` |
| Sessions | `Dragonfly Analysis/Sessions/<Biopsy>-Analysis/` |
| Run scratch | `Dragonfly Analysis/_run/<YYYY-MM-DD_HH-MM>/` |

Redirected by `MYO_RAW_DIR`, `MYO_DATA_DIR`, `MYO_OUTPUT_DIR`, `MYO_QUEUE`, `MYO_JOB` — read at
import time, so they must be set before the importing module loads.

---

## 9. Reading the record of a run

| File | Tells you |
|---|---|
| `_run/<run_id>/run_report.txt` | The section × stage table, saved even on a crash |
| `_run/<run_id>/fiji_macro.log` | Which ND2 Fiji was on; empty = never reached the macro |
| `_run/<run_id>/batch_progress.json` | Index, current stem, every finished section with its seconds |
| `_run/<run_id>/df_fiber_queue.log` | The batch log |
| `_run/<run_id>/<stem>/df_heartbeat.txt` | Current phase |
| `_run/<run_id>/<stem>/df_process_segmentation.log` | Per-section detail: object counts, ESD distributions, every check |
| `output_data/run_history.csv` | One row per section per run, every summary column plus `run_utc` |
| `output_data/run_failures.csv` | `run_utc`, `run_id`, `stem`, `stage`, `error` |
| `per_section/<stem>/<stem>_log.txt` | The Python analysis log for that section |

---

## 10. Things that are not what you would guess

Collected because each one has cost real time.

- **Voxels are anisotropic** — 0.1615 µm in xy against 0.4 µm in z. Any operation counting voxel
  layers or distances is two and a half times more aggressive in depth. This has caused real bugs.
- **`-play_macro`'s own argument never reaches the macro.** The queue path travels by environment
  variable.
- **Fiji returns no usable exit code**, and its GUI-subsystem launcher defeats output capture. The
  macro's own log is the only record.
- **Dragonfly 2027.1's `applyModel` returns a list**, where 2025.1 returned one segmentation.
- **Dragonfly's `aspect_ratio` is an inertia ratio ≥ 1**, not minor/major. Use `feret_ratio`.
- **The max-eigenvector φ/θ lies across an elongated object**, not along it. Use plain φ/θ.
- **`feretMin` equals the stack depth on every section** — fiber masks fill their stack top to
  bottom and are cut flat by it. Normal, not a defect.
- **A second Dragonfly instance fails silently**, with no status file.
- **To stop a run press Ctrl-C, never close the terminal** — Windows terminates without running any
  `finally`, leaving Dragonfly segmenting with nothing watching. Recover with
  `--from-stage analysis --only <stem>`.
- **`clear_folders.py`'s own docstring still calls itself `clear_staging.py`** in all four usage
  lines, left from a rename.
- **`phase_mask`'s comment refers to `src/splitting.py`**, which does not exist in the tree.
- **`macros/fiji_status.json` is tracked in git** but rewritten by every run, so it shows as a
  modification constantly. It belongs in `.gitignore` with the other regenerated files.

---

## 11. There is no test framework

Verification is done by running a single section and comparing against known numbers, or by
exercising a function on synthetic or historical data in a scratchpad. `reanalyze_all.py` re-runs
the Python analysis for every section in seconds each, which is the practical regression test after
changing a calculation — use `--no-history` so the pass does not count as a run and flood the
`Duplicates` tab.
