# Dragonfly 3D Myonuclei Pipeline — how it works and why

The full explanation of the pipeline: architecture, every stage in order, the methods and the
reasons behind them, the facts about Dragonfly and Fiji that cost real time to learn, and the
validation record. **`CURRENT_STATE.md` is the short snapshot** (how to run it today, current
data, open issues, next steps) — read that first in a new session.

Rewritten 2026-09-16. The original August design doc was retired in the 2026-09-15 cleanup;
everything from it that still holds is here.

---

## 1. Purpose and scope

A true-3D analysis pipeline for muscle fiber myonuclei, built on **Dragonfly 3D World**
deep-learning segmentation. It succeeds the lab's published 2.5D pipeline
(`references/SF_analysis_pipeline.py`, Fiji + Imaris; paper in `references/pipeline_paper.pdf`).

**Scope rule:** the project rebuilds the old pipeline's measurements in true 3D — nuclei per
length, domains, shape classes, orientation classes, nearest-neighbour context, clusters,
rouleaux — and adds what 3D makes possible (the nucleolus layer, exact fiber volume, a real
centerline, peripheral position). **New statistical analyses beyond the old pipeline are not
added without the user asking.** (Spacing/stagger randomness tests were added once without
being asked and removed on 2026-09-15.)

---

## 2. Architecture

### 2.1 Three stages, two Pythons

```
ND2 (raw_data/)
  -> [Fiji, headless]         Dragonfly_Split_Images.ijm
       <stem>-DAPI.tif + <stem>-NUCLEOLIN.tif   (input_data/DAPI-nuclei/, input_data/NUCLEOLIN-nucleoli/)
  -> [Dragonfly, GUI]         df_fiber_queue -> df_process_segmentation (per section)
       3 CSVs + fiber mask + 2 saved segmentations   (data/<stem>/)
  -> [Python analysis]        python_analysis -> src/
       per-section summary + enriched tables          (output_data/per_section/<stem>/)
       per-fiber file, one row per section            (output_data/per_fiber/<fiber>.csv)
       master workbook, one row per fiber             (output_data/master_spreadsheet.xlsx)
```

- **`df_pipeline.py`** is the one command and runs under **conda base** (Python 3.13).
- Everything in **`macros/`** runs inside **Dragonfly's bundled Python 3.10** (pandas 1.5.3,
  numpy 1.22): no 3.11+ syntax, no numpy-2 idioms.
- **Neither Fiji nor Dragonfly returns a usable exit code.** Fiji's `bail()` calls a plain
  `exit()`, so the JVM reports 0 on a logical failure; Dragonfly has no headless mode and its
  macro player swallows exceptions. So **a status file appearing is the only completion
  signal, and its absence means failure.** Never branch on returncode.

### 2.2 The naming convention — one, and only one

`18_BL_R_Fiber1-1_01` = subject 18, timepoint BL, leg R, fiber 1, type 1, section 01 (which
imaged part of the fiber). Parsed by `NAME_PATTERN` in `src/loading.py`.

- **There is exactly one convention.** If it ever changes, change the pattern — never support
  two formats side by side (older formats were removed on 2026-09-16).
- A name that does not match prints a warning and gets blank identity columns; it never kills
  a run.
- `META_COLS = ["subject", "timepoint", "leg", "fiber", "type", "section"]` — a regex named
  group fills the column of the same name.
- **The stem flows through every stage unchanged:** `<stem>.nd2` → `<stem>-DAPI.tif` /
  `<stem>-NUCLEOLIN.tif` (`df_pipeline.tif_paths`, the only place TIF naming lives) →
  `data/<stem>/` → `output_data/per_section/<stem>/`.
- **`stem` is internal (`ID_COL`).** Every table carries it — `writing.py` refuses a row
  without it, names folders by it, groups and sorts on it — but it never reaches the workbook:
  the split fields plus `file_path` identify a row there. Do not add it to `META_COLS`.
- `fiber_id(stem)` strips the section: `18_BL_R_Fiber1-1_01` → `18_BL_R_Fiber1-1`.

### 2.3 Folder layout

```
Dragonfly Analysis/
    raw_data/        ND2s to run. Fiji reads only here.
    vault/           the user's ND2s that have already been analyzed. The pipeline must NEVER
                     look in it -- keeping them out of reach is the point of the folder.
    input_data/      DAPI-nuclei/, NUCLEOLIN-nucleoli/  (TIFs from Fiji)
    output_data/     per_section/, per_fiber/, master_spreadsheet.xlsx, run_history.csv
    _run/<run_id>/   one folder per pipeline run / Dragonfly launch (section 4.8)
data/<stem>/         Dragonfly's exports for each section
macros/              Dragonfly-side Python, the Fiji macro, fiji_status.json
src/                 analysis modules
documents/           CURRENT_STATE.md, PIPELINE_PLAN.md, master_key.csv, per-fiber_key.csv
references/          the old pipeline, its paper, Battey 2023
```

---

## 3. Stage 1 — Fiji: ND2 → two TIFs

`macros/Dragonfly_Split_Images.ijm`, run headless by `df_pipeline.run_fiji`. Splits each ND2
in `raw_data/` into `<stem>-DAPI.tif` and `<stem>-NUCLEOLIN.tif`. Skips an ND2 whose TIFs
already exist. Output is **byte-identical to a hand export** (verified by SHA256).

- **ND2 channel 2 is NUCLEOLIN, not PAX7** (corrected 2026-09-11). The job key is
  `nucleolin_path`; a job still carrying `pax7_path` makes `load_job` raise. `Pax7` in the
  `.ijm` and `HOW_TO_USE_Dragonfly_Macros.txt` refers to the lab's separate cleaning macros.
- **Do not contrast-adjust images headed for Dragonfly.** Bit depth and calibration must
  survive untouched.
- **`run("Bio-Formats Importer", ...)` is broken under `--headless`** (`VerifyError`, every
  file unreadable). Use **`Ext.openImagePlus(path)`**. Track images by ID
  (`getImageID`/`selectImage`) — headless has no windows.
- **`-batch` must be passed explicitly with `--headless`**; the Jaunch launcher no longer adds
  it. Fiji is `C:\Users\Dreyer Lab\Fiji\fiji-windows-x64.exe` (no `ImageJ-win64.exe`;
  `fiji.bat` is avoided because the macro argument contains `|`).
- **`Duplicate` ignores a `slices=a-b-step` increment** — silently keeps one slice. Use
  `Make Substack`.
- **The display range lives in the TIFF metadata** and differs between import paths; pinning it
  to the full type range is what makes headless output byte-identical. Metadata only.
- **Fiji's `state: "ok"` does not mean it did anything** — written unconditionally, and skip
  reasons go only to stdout (currently discarded). `fiji_verdict` judges each stem by its TIF
  pair on disk against a snapshot (`scan_existing`) taken before Fiji ran.

---

## 4. Stage 2 — Dragonfly: TIFs → objects, CSVs and mask

### 4.1 How Dragonfly is driven

`df_pipeline.write_jobs` writes one `job.json` per section plus `queue.json`;
`install_macro_entry` regenerates the entry macro; `run_dragonfly` launches Dragonfly and polls.

- **`Dragonfly.exe -play_macro macro_path [argument_path]`** — recovered from
  `libs/OrsVisualMain.dll`, dispatched as `OrsMacroPlayer().startMacroWithAutoSelection`. The
  GUI always opens.
- **`argument_path` is never delivered** (`sys.argv` arrives empty). The queue path travels by
  the **`MYO_QUEUE` environment variable**. A second argument is still passed; whether it is
  required is unknown.
- **A macro file must** live in `%LOCALAPPDATA%\Comet\Dragonfly2025.1\pythonUserExtensions\Macros\`,
  be named `<name>_<uuid>.py` with a matching `:UUID:` in a field-list module docstring, and
  wrap its code in `# ********** BEGIN MACRO ********** #` / `END MACRO` with a block docstring
  carrying `:name:` and `:execution: execute`. Ordinary Python works inside, including
  `sys.path` edits and importing project modules.
- **No backslashes in any macro docstring.** Dragonfly parses docstrings as reStructuredText →
  XML; a backslash becomes a NULL byte, the XML parse throws, and the whole startup macro scan
  dies. Dragonfly writes each recorded macro's own path into its docstring, so its own macros
  can trigger this.
- **The entry macro is generated**, not hand-kept: `df_macro_entry_6c6729c8ae2c11f1a61cfa756ed9a1e2.py`
  is rewritten every run (pinned uuid; a fresh uuid per run left dead macros behind). It adds
  `macros/` to `sys.path` and calls `df_fiber_queue.main()`.
- **`__file__` is not defined** under the macro player. Paths are hardcoded.
- **Startup takes ~200–240 s** before the macro fires — which is why every section runs inside
  one session (`df_fiber_queue`) instead of one launch per section.
- **A modal "Non-Commercial Use License" dialog blocks startup**: it blocks Qt's event loop, so
  the macro never dispatches and nothing is logged. `dismiss_dialogs()` closes it by exact
  window title with `WM_CLOSE` on every poll. (Seven launches were lost to it before it was
  seen; theories about UUIDs, macro counts and import patterns were all wrong.)
- `OrsAutoMacroExecutor`, `OrsAutoProcessStack`, `OrsPlugAnalyzer` fail "License is not valid"
  at every startup. Harmless.
- **Application log:** `%LOCALAPPDATA%\Comet\Dragonfly2025.1\logs\Application_<host>.log`,
  reset at every launch.

### 4.2 The three macros

| file | job |
|---|---|
| `df_fiber_queue.py` | reads `queue.json`, runs `df_process_segmentation.main(job)` for each section, each in its own `try`. Never raises. Writes `dragonfly_pid.txt`, `batch_progress.json`, `batch_done.json`, `df_fiber_queue.log` |
| `df_process_segmentation.py` | **everything for one section**, from TIFs in to CSVs out, as one unit (so a section succeeds or fails whole and its memory is released once). Reads `job.json`, writes `df_status.json` |
| `df_segmentation_tools.py` | the helpers both call: `label_table`, `class_index`, `objects`, `remove_islands`, `export_mask`, `contour_mesh`, `publish_as`, `write_csv`, `discard`, `units_report`, `list_objects`, `find_object`, `score_against`, `split_sweep` |

### 4.3 Per-section phases (`df_process_segmentation.main`)

1. **import** — load DAPI + NUCLEOLIN; checks: spacing validity flags, spacing not 1.0,
   channel dimensions match.
2. **segment** — apply `SF_model1_12` to `[dapi]` and `N_model1_12` to `[nucleolin, dapi]`;
   check the required class names exist.
3. **save segmentation** — `<stem>_SF_seg.ORSObject`, `<stem>_N_seg.ORSObject`.
4. **mask** — export the SF model's Fiber class as `fiber_<stem>_raw.dat` + `.raw`, *before*
   measuring (frees the analyzer's peak memory).
5. **objects** — Process Islands on a temporary copy of each class ROI, connected components,
   measure, write `<stem>_fiber.csv`, `_nuclei.csv`, `_nucleoli.csv`; build the fiber contour
   mesh; publish the nuclei/nucleoli objects.
6. **status** — `df_status.json`, then (only with `--close-dragonfly`) release session objects.

**Logging:** `StdoutToLog` replaces `sys.stdout` for the length of `main()`, so every `print()`
— including all of `df_segmentation_tools` — lands in the section's `df_process_segmentation.log`
(under `-play_macro` there is no console and prints were lost until 2026-09-16). `Stage.log`
only prints a timestamped line; tool lines sit untimestamped between them.

### 4.4 Deep-learning models

- **Active since 2026-09-14:** `SF_model1_12` (`c41758cfa71611f18aa0fa756ed9a1e2`, input
  `[dapi]`, classes include Fiber and Nucleus) and `N_model1_12`
  (`982e291cad3a11f18cf7fa756ed9a1e2`, inputs `[nucleolin, dapi]`, class Nucleolus). Set once
  in `df_pipeline.py` and written into every job; `df_process_segmentation.py` keeps the same
  IDs as a fallback. Models live in
  `%LOCALAPPDATA%\Comet\Dragonfly2025.1\pythonUserExtensions\PythonPluginExtensions\DeepTrainer\models\`.
- **The N model takes NUCLEOLIN FIRST.** Measured on 18-11 with the predecessor `N_model_11`:
  `[dapi, nucleolin]` gave 15 objects, none ≥ 2 µm, median ESD 1.31 µm; `[nucleolin, dapi]`
  gave 84, 51 ≥ 2 µm, median 2.22 µm (18-9's validated reference: 46 at 2.5–2.9 µm). The
  model's own description lists `N-Fiber18-10, SF-Fiber18-10` in that order.
- **Judge input order by the class a model exists to find**, not one it also outputs: the fiber
  class agreed with the SF model to 0.01% under the WRONG order.
- **Use the SF model's Fiber class for the mask**, not the N model's: SF carves nuclei out of
  the fiber (3.4% difference), matching the validated mask.
- `applyModel(..., inputSettings=model.getMultiSliceSettings())` — the settings list length
  tracks the input count. It returns a temporary `MultiROI`: `setAsTemporaryObject(False)`
  then `publish()`. ~80 s per model on 2048×2048×155.
- Predecessors: `SF_model1_6` (`ff20a5b98f5811f19d86aed6de3dcdd0`), `N_model_11`
  (`1c57e00a8b7611f1840aaea7126b49d9`).

**Which segmentation errors matter downstream:**

| error | affects |
|---|---|
| tiny specks | nothing — filtered |
| inflated boundaries | volume, ESD, surface area, sphericity / shape, nucleolar volume fraction. **Not** count, centre of mass, axis geometry, the nucleolus link, or myonuclear domain |
| **split nuclei** | count **and** centre of mass — which feeds the axis, radial distance and the nucleolus link. The size filter cannot catch them (half a 9.5 µm nucleus is ~7.5 µm ESD, above the floor) |

**Training lessons (from the nuclei-model history, 2026-08-21):** model 6 beat models 7–9, which
over-inflated boundaries and added speck noise — a later model doing no better on its own
training image meant the extra annotations added noise, most likely inconsistent "is this glow
nucleus or not?" boundary calls. Train for **connectivity** (fill interiors, close gaps) while
holding a conservative "when in doubt, not nucleus" edge rule; conflating the two is what
produced the worse models. **A consistent boundary convention matters more than an objectively
correct one** — systematic bias cancels in comparisons, inconsistent bias does not.

### 4.5 Debris filtering — two filters, different jobs

- **Dragonfly side (`remove_islands`, wrapping `ProcessIslandHelper.processIslands`) is for
  speed only and deliberately loose:** `NUCLEI_DEBRIS_UM3 = 41.8` µm³ (= 4,000 voxels at
  0.1615 × 0.1615 × 0.4 µm — the user's call after seeing specks in a kept session),
  `FIBER_DEBRIS_UM3 = 100.0`. It runs on a temporary copy of each class ROI; the saved
  segmentation is never cleaned, which is why specks still show in `<stem>_SF_seg`.
- **The real cut is in Python:** `filter_objects(esd_um >= 5)` — physical, portable, printed
  as an audit trail every run.
- **Thresholds are in µm³, never voxels.** 5 µm ESD is 6,270 voxels at a 0.4 µm z-step but
  2,788 at 0.9 µm.
- **Headroom is narrow:** 4,000 voxels vs the Python cut at 6,270 and the smallest real nucleus
  seen at 6,470 (18-11; 14,319 on 18-6, 26,061 on 18-9). An earlier 8,000–10,000 voxel
  suggestion would have deleted real nuclei. Check a fiber's smallest nucleus before raising it.
- **The size gap depends on the fiber.** 18-9 (hand-cleaned) had a clean gap: debris ≤ 3.8 µm
  ESD, real nuclei ≥ 8.0 µm. 18-6 (not hand-cleaned) was tight: largest gap 4.81 → 6.58 µm, so
  the 5 µm floor had only 0.19 µm of margin below; 18-11's clearance was 0.05 µm.
- **Filtering is per object type.** A nuclei-tuned threshold would delete real nucleoli.
- **Stop hand-removing specks before export** — the Python floor does it consistently, with no
  human variability.

### 4.6 Dragonfly API facts

- **The MultiROIAnalyzer returns micrometres** (not SI metres) — every bounding-box span is a
  whole number of voxels, and `getLabelsEquivalentRadius()` matches a volume-derived ESD/2 at
  exactly 1.0. Feret and surface area are µm / µm²; **Phi and Theta are radians**.
- **Sphericity uses a smoothed surface**, surface area the voxel-wise one (the ~1.43 ratio is
  the staircase factor). Both self-consistent.
- **Label arrays are 1-based and inclusive:** labels run `1..getLabelCount()`.
  `range(getLabelCount())` silently drops the last class.
- **`MultiROIAnalyzer.stats` is monkey-patched at runtime** (`ORSModel/__init__.py:4408`) —
  invisible to autocomplete; nothing is wrong.
- **`exportChannel(ch, path, extension='dat')` appends the extension** — pass the stem. It blocks
  until written (byte count exactly nx·ny·nz), returns `(result, cancelled)`, and does not raise.
- **There is no `ROI.export`.** Mask: temp UCHAR `Channel` → `copyShapeFromStructuredGrid` →
  `overwriteValueWithROI(roi, 255)` → `exportChannel`.
- **Compute Measurements in the GUI is slow because of Closest Object and Convex Hull**, neither
  read by the pipeline — 10 minutes vs 5 seconds. `closest_obj_index` also goes stale after
  filtering.
- **Unpublished objects still accumulate** (`getLabelAsROI`, `createLabeledROIFromROI`) —
  invisible in Data Properties but held by the app. `discard()` and `cleanup=` handle it.
- **Contour mesh:** `roi.getAsMarchingCubesMesh(50.0, True, False, 0, 4, 4, 4, False, True, None, None)`
  — the GUI's call. Not `generateContourMeshFromAROIAndPublish`, which pops a modal dialog on
  failure. Display settings live on `mesh.getVisual()` (one `setOpacityForAllViews`).
- **Everything must be a Multi-ROI** before Compute Measurements appears in the GUI.
- A catalogue of all 153 recordable classes and methods:
  `python\OrsPythonPlugins\OrsMacroEditor_*\blockpy\src\ors_blocks\ors_methods.js`.

### 4.7 The kept session (default)

After a run Dragonfly **stays open and is never force-closed**, holding per section:
`<stem>_DAPI`, `<stem>_NUCLEOLIN`, `<stem>_SF_seg`, `<stem>_N_seg`, `<stem>_fiber_mesh`,
`<stem>_nuclei_objects`, `<stem>_nucleoli_objects` (exactly what went into the CSVs). Roughly
**5 GB per section**; the machine has 127 GB, so about 20 sections — `main()` warns above 20.

`--close-dragonfly` releases everything and closes Dragonfly. Close is by **PID from
`dragonfly_pid.txt`** (`Popen` only sees the splash launcher, which re-execs); `kill_pid` posts
`WM_CLOSE` then `taskkill /F`, and the force-close is why Dragonfly shows an error report.

(Until 2026-09-16 the default was release-and-close; a long batch would have ended with every
segmentation gone. Keeping the session is the default on purpose.)

### 4.8 Run folders, stall detection, the run report

- **`_run/<run_id>/`**, `run_id` = `YYYY-MM-DD_HH-MM` (`_2` on a same-minute clash). One per
  pipeline run.
- **During a launch** the two programs talk only through files: `queue.json`, per section
  `job.json`, `df_status.json`, `df_heartbeat.txt`, `df_process_segmentation.log`; plus
  `dragonfly_pid.txt`, `batch_progress.json`, `batch_done.json`, `df_fiber_queue.log`.
- **Stall detection:** the heartbeat holds the current phase name; each phase has a time budget
  (`PHASE_BUDGET_SECS`). A section is stalled only when the heartbeat AND the log size are both
  unchanged past the budget — the heartbeat alone cannot tell working from a modal dialog.
- **After a launch where every section succeeded**, `tidy_run_folder` cuts the folder to
  `df_fiber_queue.log`, `run_summary.json` (every section's status) and `<stem>.log` per
  section. `run_dragonfly` first waits up to 60 s for `batch_done.json`, since Dragonfly stays
  open. **If any section failed, every file is kept** for debugging.
- **`run_report.txt`** — the end-of-run table (section × stage) — is written by
  `format_report` / `save_report` on every way out of `main()`: normal finish, early stop,
  crash or Ctrl-C.

### 4.9 Storage

Per section: segmentations (both `.ORSObject`) ~20–48 MB; fiber mask `.raw` 650 MB–1 GB.
Label volumes compress ~58:1. A saved segmentation regenerates the mask via `export_mask`
without re-inference, so **keep segmentations; the `.raw` is deletable once analysis is final**
— but every analysis run re-derives the centerline from it, so not while still re-analyzing.

---

## 5. Stage 3 — Python analysis

`python_analysis.py` (runs alone or in-process from `df_pipeline`). Per section:
load → filter → link nucleoli → centerline → per-nucleus position, orientation, shape →
neighbours and clusters → section summary → write. Then `rebuild_master`.

### 5.1 Loading and units (`src/loading.py`)

- **Dragonfly CSVs are semicolon-delimited, and every value labelled `(mm)` is actually
  nanometres.** `COLUMN_MAP` scales lengths ×1e-3, areas ×1e-6, volumes ×1e-9 and renames.
  Nothing downstream ever sees nanometres. (Verified: fiber `feret_min/2` = 31.4 µm vs
  √(V/πL) = 30.9 µm only if read as nm.)
- **The `.dat` header's `<Spacing>` is already micrometres** — do not run it through `COLUMN_MAP`.
- **RAW axis order is (z, y, x).** Wrong order gives no error, just a scrambled volume.
- **The mask is 0/255**, not 0/1.
- **`np.argwhere` returns (z, y, x)** while spacing is (x, y, z) — a silent ~1% error in z if
  mixed up.
- `fiber_paths(stem)` finds inputs only in `data/<stem>/`; the mask is `fiber_<stem>_raw.dat`.
- **The fiber CSV has several rows** (the real fiber plus debris). Select the real one by
  **largest `voxel_count`, never a hardcoded row index** — on 18-6 the real fiber was 45,197×
  the next largest row.
- **The mask and the CSVs share one coordinate frame** — on 18-6 the mask centroid and the fiber
  CSV's centre of mass differ by 0.66 µm, and every nucleus centre falls inside the mask's
  extent. No transform is needed.
- A worked unit example: one voxel reads 10,439,231 "mm³" in the CSV → cube root ≈ 218 nm.
- `load_fiber_mask`: memory-map the `.raw`, block-average per axis toward ~0.8 µm near-cubic
  voxels (factors 5, 5, 2 on a 0.1615 × 0.1615 × 0.4 grid), majority-vote, keep the largest
  connected component (must match `load_fiber`'s max-voxel row, or mask and CSV describe
  different objects).
- **Hard aborts:** mask vs CSV fiber volume must agree within 10%; median nucleus ESD must land
  in 5–20 µm (a units sanity check).

### 5.2 Nucleoli → nuclei (`connect_objects`)

Each nucleolus is linked to the nearest nucleus if within `(esd/2)·aspect_ratio^(2/3)`.
Validated on 18-9: 46/46 linked, 0 orphans, each nucleolus 5–15× closer to its parent than the
runner-up. **Nucleoli get no size filter** — a speck is the size of a real nucleolus;
containment is the filter. The `aspect_ratio^(2/3)` reasoning is wrong (see 5.6) but the result
is not — re-tested with the corrected formula, same 46/46. **Do not re-litigate.**

**Nucleoli inside no nucleus are EXCLUDED** (2026-09-16, the user's call): they are probably
not working as nucleoli (possibly satellite cells), and the rule also removes stray specks —
false positives inside a nucleus are believed to be rare. They are flagged `excluded` in the
nucleoli table (kept in `_nucleoli_enriched.csv` so they can be found), left out of every
nucleolus measurement, and counted: `#_excluded_nucleoli` and `%_excluded_nucleoli` (excluded ÷
all nucleoli found) in the section / per-fiber rows, `%_excluded_nucleoli` only in the master.
`n_nucleoli` counts only the kept nucleoli. Note "inside" means within the containment radius
above, so a speck at a nucleus's edge is kept; most specks are already removed by the 1 µm³
Dragonfly floor. On the 9 sections: 7 of 658 excluded.

### 5.3 The fiber centerline (`derive_local_axes`)

**Method: slab centroids down the fiber mask.**
1. PCA the mask voxels for the overall direction; project each voxel onto it.
2. Cut into **30 equal slabs** (~15 µm, about a quarter of the diameter); take each slab's
   centroid and voxel count.
3. **Savitzky–Golay** smooth each coordinate (window ≈ 80 µm, cubic).
4. **Move** the end points outward by half a slab (don't append points — that double-counts
   the end slabs).
5. Arc length = cumulative distance; tangent = `np.gradient(path, arc)`, normalised.
6. Local area = count × voxel volume ÷ slab width; radius = √(area/π).
7. **Angular wall table:** 12 wall distances per slab (97th percentile of voxel radial distance
   per angular bin), stored as `wall_00..wall_11` — the cross-section is an ellipse (AR
   1.07–1.39), so one circle radius misplaces nuclei on the long axis. `cross_basis` defines the
   angular basis identically for building and lookup.

Output: a 30-row table (`x_um, y_um, z_um, arc_um, tan_*, area_um2, radius_um, wall_*`), ~3 s.

**Caveat on the wall table's 97th percentile:** it was first chosen because the median gap from
nucleus centre to wall matched the median nucleus radius (4.37 vs 4.47 µm) — reasoning that
assumed nuclei sit one radius inside the fiber, which is false (5.4). That match was
coincidence. The parameter stands because the result is stable, not because it is derived:
the median peripheral fraction moves 0.005 across every mask-repair variant, and the
`is_central` conclusion holds across all four denominators tried (including the old pipeline's
absolute 15 µm cutoff). Treat the absolute median as method-dependent.

**Rules that matter:**
- **DO NOT ITERATE.** Re-assigning voxels to the current path and re-centroiding diverges
  unconditionally (tortuosity 4.9 and 6.4 on a fiber whose truth is 1.02), and both failures
  looked fine by their own internal metrics.
- **Divergence abort:** compare the **derived** radius (from area/arc — shrinks when arc grows)
  against the **measured** wall table (from voxel geometry — knows nothing about arc), interior
  slabs only; abort outside 0.75–1.35. Real 18-6: 32.68 vs 33.71 (0.97); arc ×3: 0.56.
  **The originally prescribed `(area × width).sum()` vs mask volume check is vacuous** — it
  reduces to `count.sum() × voxel_volume` and reads 1.000000 even with the arc tripled.
- **The end slabs are field-limited** (radius ~16–19 µm vs ~32) — dropped from radius and
  diameter summaries.
- Sensitivity on 18-6: 20/30/50 slabs give arc 466.7/470.5/473.7 µm, tortuosity
  1.018/1.021/1.023.

**Rejected alternatives, and why:**
- **Dragonfly's Create Dense Graph** — minutes per fiber, manual, proprietary export.
- **`skimage.morphology.skeletonize`** — returns a medial *surface* on real masks (30,504 branch
  points on 18-6). Cause is boundary roughness: smooth elliptical tubes skeletonize cleanly up
  to AR 3:1, but boundary noise between 3% and 8% of radius collapses them.
- **Polynomial fits to nuclei** — nuclei sit on the wall, not the axis; degree ≥ 3 invents
  curvature ~95% of the radius on a straight fiber.
- **The ends-vs-middle curvature test** — reported "straight" (corr +0.042) on 18-6 while the
  axis was off by 75% of a radius.

**Does it overcorrect?** Straightening 18-6 with its own centerline gives tortuosity 1.0028 and
a 3.4 µm noise floor against a 27.6 µm real offset. **What it buys:** a straight axis falsely
flagged 10 of 52 nuclei on 18-6 as central; the curved axis fixed essentially all of them.

### 5.4 Per-nucleus position, orientation, shape (`src/constructing.py`)

- **`along_fiber_um`** is arc position: nearest centerline row's `arc_um` plus the projection of
  (nucleus − that point) onto its tangent (without the second term every nucleus snaps to one of
  30 arc values). **Careful:** inside `axis_distances` the parallel component is still computed,
  as the part subtracted off to leave the perpendicular distance — it is NOT interchangeable
  with the arc position (different origins; substituting one for the other gave radial
  distances up to 448 µm on a fiber of radius 32).
- **`radial_dist_um`**, **`local_radius_um`** (wall in that nucleus's own direction, interpolated
  between bins), **`peripheral_fraction`** = radial distance ÷ local wall (~1 = at the
  membrane), **`is_central`** = peripheral_fraction ≤ 0.5. **Reading it:** a median near 1
  means nuclei hug the membrane — healthy. A cluster near 0 would mean central nucleation, a
  pathology marker; the straight-axis false positives (5.3) are why the centerline matters for it.
- **The fiber ROI excludes the nuclei, by design** — 51 of 52 nucleus centres on 18-6 fall
  outside the mask. So a distance-transform check returns all zeros, and peripheral_fraction
  measures distance to a wall the nucleus helped carve. Morphological repair barely moves it
  (median shifts 0.005), so it is left alone.
- **`angle_to_fiber_deg`** (0 = along, 90 = across) from the nucleus's plain `Phi`/`Theta` (its
  long axis) against the local tangent, sign folded. **"Max Eigen Vector" is the transverse
  axis** — verified dot −0.008 vs −0.99995 for plain Phi/Theta.
- **Orientation classes:** Parallel ≤ 10°, IM 10–80°, Perpendicular ≥ 80°. **Not symmetric in
  probability:** a random 3D direction lands in 0–10° 1.5% of the time and 80–90° 17.4%;
  random orientations give a median of 60°, not 0. So raw counts mislead: 18-6 read "more
  perpendicular than parallel" (14 vs 6), but by enrichment over chance parallel was 7.6× and
  perpendicular 1.6×; on 18-9 perpendicular was depleted (0.5×). **Decision (2026-08-28):** no
  enrichment columns for now — revisit once there are enough fibers to estimate the class
  probabilities empirically.
- **Shape: `feret_ratio` = feret_min / feret_max** (0–1, 1 = sphere; the lab paper's
  convention). Classes: Elongated < 0.55, Intermediate 0.55–0.8, Spherical ≥ 0.8.
  - **Dragonfly's `aspect_ratio` is not a length ratio** — an inertia-eigenvalue ratio (1.28–5.42
    here, reciprocal of the documented 0–1) that scales as length²; `√(2·aspect_ratio)`
    recovers a length ratio.
  - **The inherited 0.8/0.55 cutoffs give zero Spherical nuclei in 3D.** They were tuned on 2D
    projections, which read higher than 3D min/max: an ellipsoid with semi-axes a ≥ b ≥ c
    projects to an ellipse of ratio ≈ b/a, while 3D measures c/a ≤ b/a (max ratios 0.736 on
    18-6, 0.790 on 18-9). Old and new shape classes are not comparable in any convention, and
    the paper calls the thresholds "user-defined", so there is no published 3D value to inherit.
  - Battey 2023's 3D aspect ratio is skeletal length / diameter.
  - `feret_max` is not the fiber length (a diagonal including thickness); `feret_min` is
    unreliable on 18-6 (z-elongated cross-section).

**Without a mask** (`has_mask` False) the analysis falls back to a global axis — PCA of the
nuclei centres (`derive_fiber_axis`) — and the equivalent-cylinder radius √(V / π·feret_max).
There is then no tortuosity, no local radius, no angle around the fiber (`theta_deg` NaN), and
`along_fiber_um` is signed from the fiber midpoint instead of arc length from one end (same
ordering, different zero). A missing mask changes what the row means, which is why `has_mask` is
recorded. Every current section has a mask.

### 5.5 Neighbours and clustering

- **`neighbor_features`**: for each nucleus, its 3 and 5 nearest nuclei in 3D — mean distance,
  mean feret ratio, mean angle, fraction in each shape and orientation class. Same idea as the
  old pipeline, which summarized NN3 only.
- **Fiber-level neighbour fractions sit within ~0.06 of the plain `%_` columns**: averaged over
  all nuclei, each nucleus counts about k times, so the mean collapses to the fiber's overall mix.
  They are kept for continuity with the old master; whether to keep them is an open question.
- **`dbscan_clustering`**: eps 30 µm, min_samples 3. The old `eps = 20` leaves 42 of 52 as noise
  in 3D; the sklearn default `min_samples = 5` gives zero clusters.
- **`Cluster#` depends on eps and min_samples** — eps equals the typical neighbour spacing
  (31–39 µm), so it is not by itself evidence a fiber is clustered. Kept as the old pipeline's
  measure.
- Nuclei occupy a shell, not a volume, so 3D density is partly measured across the hollow interior.
- `closest_obj_dist_um` from Dragonfly is surface-to-surface (~10 µm below our nearest-neighbour
  distance) and its index is stale after filtering. Not used.

### 5.6 The section summary (`summarize_data`)

One row per section, **every key always present** (NaN when a section cannot supply it), in the
master's column order with detail columns (counts, medians, SDs, geometry) right after the master
column they belong with. Identity and `has_mask` first; `file_path`, `run_utc` last
(`build_summary_row`). Columns are described in `documents/per-fiber_key.csv` (for people; not read
by code).

Notable definitions: `nuclei_per_mm`, `clusters_per_mm` use `fiber_length_um` (centerline arc);
`%_Peripheral` + `%_Central` = 100 and both are kept on purpose; `surface_domain_um2` = fiber
surface area ÷ **peripheral** nuclei (the user's choice); `domain_volume_um3` = fiber volume ÷
nuclei; `mean_nucleolus_nucleus_volume_ratio` = for each nucleus with nucleoli, summed nucleolar
volume ÷ its volume, averaged over those nuclei; `mean_fiber_diameter_um` = 2 × mean interior
slab radius (the 28 slabs between the two field-limited end slabs), with
`min_ / max_ / SD_fiber_diameter_um` over the same slabs — those three are section-level only
(per-section and per-fiber files, not the master, by the user's choice). In the master the
fiber's mean diameter is the sections' means **weighted by section length**.

### 5.7 Sections → fiber (`combine_sections`)

Sections are separate parts of one fiber, **assumed not to overlap**. Not a plain average (a
25-nucleus section would count as much as an 81-nucleus one):
- counts, lengths, fiber volume and surface area — **added up**
- percentages and per-mm values — **recomputed from the totals**
- means over nuclei — **weighted by n_nuclei**; over nucleoli — by nucleoli inside a nucleus;
  the volume ratio — by nuclei with nucleoli; mean diameter — by section length
- `largest_cluster_n` — the max
- a value missing from any section makes the fiber's value NaN, never a partial total
- `n_sections` replaces `section`; `file_path` joins the ND2s with `; `; `run_utc` is the newest

Verified by hand on Fiber1-1 (7 columns) on 2026-09-15.

### 5.8 The master and other outputs (`src/writing.py`)

- **The master is rebuilt from scratch every run**, never appended: `rebuild_master` globs every
  `per_section/*/*_summary.csv`, groups by `fiber_id`, writes `per_fiber/<fiber>.csv` (all
  columns, one row per section), pools with `combine_sections`, and writes one row per fiber.
  A re-run replaces its section's values; a new column cannot misalign old rows.
- **It follows the lab's past single-fiber master** (`Aim1+Aim2_wide_for_R_.csv`): compact,
  mostly percentages and per-mm / per-nucleus values. The columns and their descriptions are
  `documents/master_key.csv`, which feeds the **Key** tab — read with `csv`, only the
  first two fields count, so notes in a third field and blank lines are fine.
- **Column order is set when the row is written**, not rearranged afterwards (the user's choice).
  To reorder: change `combine_sections` / `summarize_data` and move the rows in the matching key.
  `order_columns` only guards a fiber whose section files come from different code versions.
- **`run_history.csv`** appends every section run and is never replaced — the only place earlier
  results survive. It feeds the **Duplicates** tab (sections run more than once).
- **Every output is written atomically** (`write_atomically`): master, `run_history.csv`,
  `per_fiber/*.csv`, summaries and enriched tables go to `<name>.writing<ext>` and are swapped in
  with `os.replace` only when complete. A crash, error or Excel lock part-way leaves the old file
  byte-identical (tested 2026-09-16).
- **An open workbook** is checked before any work (`check_master_writable`) and again at the write.
- **`file_path`** is the section's ND2 in `raw_data/` (`source_image`); blank if it isn't there.
- Per section also: `<stem>_nuclei_enriched.csv` (~53 columns), `_nucleoli_enriched.csv`,
  `_centerline.csv` (a result, never read back — it goes stale the moment slab settings change),
  `_run.log` (everything the analysis printed).

### 5.9 Hard aborts and flags

- **Abort:** centerline divergence; mask vs CSV volume > 10%; median nucleus ESD outside 5–20 µm;
  Dragonfly-side spacing/dimension/class/count checks; a stale `pax7_path` job; workbook locked.
- **Flag, not fatal:** nuclei with ESD ≥ 13 µm (possibly fused; validated fibers top out at
  11.4 µm); debris-floor clearance printed every run; a failed fiber mesh is skipped.

---

## 6. Validation record

### 6.1 The 9 Subject 18 sections — current models (2026-09-14)

`SF_model1_12`, `N_model1_12`, nuclei islands 4,000 voxels, all with a mask.

```
section              nuclei  nucleoli   tort   radius
18_BL_R_Fiber1-1_01      73        92  1.019    39.36
18_BL_R_Fiber1-1_02      68        82  1.031    39.97
18_BL_R_Fiber1-1_03      81        89  1.030    38.15
18_BL_R_Fiber2-1_01      62        88  1.031    39.67
18_BL_R_Fiber2-1_02      64        74  1.005    39.95
18_BL_R_Fiber2-1_03      68       102  1.109    39.62
18_BL_R_Fiber3-1_01      25        36  1.002    28.76
18_BL_R_Fiber3-1_02      33        45  1.038    28.74
18_BL_R_Fiber3-1_03      37        50  1.027    28.30
```

Fiber 3 is genuinely smaller with fewer nuclei — the user checked the segmentation.

### 6.2 Method-development fibers (data removed 2026-09-15; numbers kept as the record)

- **18-6** — hand-exported, curved; the centerline regression baseline. Arc 470.5 µm, chord
  460.8, tortuosity 1.0210, median local radius 32.58 µm (32.68 dropping end slabs);
  peripheral median 0.860, 0 central of 52; feret ratio median 0.522 (Elongated 31, Intermediate
  21, Spherical 0); orientation median 39.7° (Parallel 6, IM 32, Perpendicular 14); nn3 median
  31.0 µm, nn5 36.3 (means 32.0 / 36.8).
- **18-9** — hand-exported, hand-cleaned, no mask: 55 nuclei, 46 nucleoli all linked.
- **18-11** — first fully scripted fiber (2026-09-10, previous models): 67 nuclei, 84 nucleoli,
  67/67 against a hand-seeded reference (weaker evidence than it sounds: both partitioned the
  same ROI).

---

## 7. Parked designs

### 7.1 Splitting touching nuclei — no test case exists

The pipeline uses **plain connected components** (`split_method = "cc"`), because no available
fiber has fused nuclei to split (18-11: 67/67, max ESD 11.46 µm; 18-9: 55, max 11.38 µm).

- **Dragonfly's `computeAdaptiveWatershed` is actively harmful here** — split 37 of 67 nuclei on
  18-11 (67 → 597 objects); it hardcodes `peak_local_max(min_distance=1)`.
- **The lab's workflow:** Refine ROI → Process Islands → Create Seeds for Watersheds (Ultimate
  Erode: `expansion`, `seedSize`) → Connected Components on the seeds → Watershed Transform.
- **No `expansion` value works in general:** one erosion length must encode both "how long is a
  nucleus" and "how close are two nuclei", which overlap.
- **h-maxima escapes that** — keys on valley *depth*, not spacing; synthetically correct across a
  10× range of `h`. `split_sweep()` implements it. Untested on real fused nuclei.
- `Create Seeds for Watersheds` is not scriptable (dialog-driven); every primitive under it is.
  `Watershed Transform` is: `computeWatershedWithMask(multiROI, channelLandscape, maskROI, 0)`.
- **Reopen only with a fiber that has genuinely fused nuclei.** Until then the ESD ≥ 13 µm flag
  reports anomalies instead of silently splitting.

### 7.2 Rouleaux — blocked on a positive control

- The old `Aspect_Ratio > 4` proxy does not port to 3D (18-6: minimum surface gap 2.46 µm, none
  below 4 µm).
- Design: pairwise surface gaps from ellipsoids (semi-axes feret_max/2, feret_min/2); a run of
  ≥ 3 nuclei consecutive in arc and within an angular window; report the longest run. How to
  score it statistically is to be agreed with the user (scope rule, section 1).
- Consecutive nuclei are not co-oriented (median 59° vs 60° random). The mentor has seen runs of
  up to 10 — needs such a fiber.

### 7.3 Open scientific questions

Shape thresholds for 3D; whether sections overlap; nucleoli per nucleus running high (1.1–1.5);
whether the neighbour-fraction and cluster columns earn their place.

### 7.4 In the original design but not built

From the August design and the gap against the old pipeline's output — none of these exist yet:

- **Per-nucleus myonuclear domain.** Each nucleus owns the stretch of fiber between the
  midpoints to its neighbours along the arc × the local cross-sectional area → a domain
  *distribution*, not just fiber volume ÷ count, and a way to test whether domain size tracks
  nuclear volume or nucleolar count. Needs a decision on the two end nuclei (extend to the fiber
  end, or flag). The master currently has only `domain_volume_um3` = total volume ÷ nuclei.
- **Oblate / prolate / spherical** classes from Feret min / mean / max plus sphericity
  (currently only feret_min/feret_max classes).
- **Border objects** — flag or exclude nuclei clipped by the imaged volume's edge (fibers are
  field-limited, so the end slabs cut through nuclei).
- **Does Dragonfly replace Imaris?** The old pipeline merged Imaris columns; the 3D pipeline gets
  count, length and exact volume directly and has no Imaris merge. Never formally decided.
- **Cross-fiber normalization** — deferred until there are many fibers.

---

## 8. Environment

- **conda base:** `C:\Users\Dreyer Lab\anaconda3\python.exe` — Python 3.13.9, numpy 2.3.5,
  scipy 1.16.3, sklearn 1.7.2, skimage 0.25.2, pandas 2.3.3, matplotlib 3.10.6. `conda init
  powershell` has been run. `environment.yml` holds floors, not pins.
- **Dragonfly's bundled Python:** 3.10, pandas 1.5.3, numpy 1.22 — `macros/` must stay compatible.
- **The codebase is numpy-2 clean** (the only break was `ndarray.ptp()`).
- **Never install `scipy-stubs`** — forces numpy ≥ 2.0.
- **In files using `from src_module import *`, those imports come before `import pandas` /
  `import numpy`** — the wildcard re-exports `pd` / `np` and would otherwise clobber them, which
  kills Pylance completions.
- **Git-Bash's `python` is 3.14 with no pandas** — call the conda interpreter explicitly outside a
  conda-activated PowerShell.
- `.vscode/settings.json` pins a per-machine interpreter; check it first if Pylance loses
  completions.
- **Python caches modules:** after editing `macros/`, `importlib.reload()` in Dragonfly's console,
  and a run started before an edit lands uses the old code.

---

## 9. Where things live

- `df_pipeline.py` — the one command; `python_analysis.py` — the analysis stage, also runs alone
- `src/` — `loading.py`, `filtering.py`, `constructing.py`, `summarize.py`, `writing.py`,
  `calculating.py`, `plotting.py`
- `macros/` — `df_fiber_queue.py`, `df_process_segmentation.py`, `df_segmentation_tools.py`,
  `Dragonfly_Split_Images.ijm`, `HOW_TO_USE_Dragonfly_Macros.txt`, `fiji_status.json`
- `documents/` — `CURRENT_STATE.md`, `PIPELINE_PLAN.md`, `master_key.csv` (feeds the Key tab),
  `per-fiber_key.csv` (section/per-fiber columns, for people), `Dragonfly Bible.docx` (lab notes, out of date in places)
- `references/` — `SF_analysis_pipeline.py`, `pipeline_paper.pdf`, Battey 2023
- Dragonfly install: `C:\Users\Dreyer Lab\Desktop\Dragonfly\` — `python\ORSModel\ors.pyi` is an
  18,072-line type stub; `python\OrsPythonPlugins\` holds ~100 readable plugin sources
- Dragonfly Macros folder: `%LOCALAPPDATA%\Comet\Dragonfly2025.1\pythonUserExtensions\Macros\`
  — the generated `df_macro_entry_…py` and the user's `Workflow1` and `test` macros
- Source training images: `C:\Users\Dreyer Lab\Desktop\Nucleolus Dragonfly Pilot\Training_Images\Subject 18\`
  (`SF-Fiber18-N.tif` DAPI, `N-Fiber18-N.tif` NUCLEOLIN, N = 1..12, 0.4 µm z-step); training ND2s
  in `Nucleolus Training 7.16.26\`
