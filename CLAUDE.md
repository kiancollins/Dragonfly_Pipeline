# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

A pipeline that measures myonuclei along single muscle fibers from 3D confocal
stacks. It takes ND2 images through Fiji, then Dragonfly segmentation, then
Python analysis, and ends in one master spreadsheet.

**Read `documents/CURRENT_STATE.md` first.** It is the living status: what runs
today, what is open, and how the user wants to be worked with.
`documents/PIPELINE_PLAN.md` has the full method rationale and should be read
before changing any measurement.

---

## The one thing that will trip you up

**There are two Python runtimes in this repo and they are not interchangeable.**

| Where | Runtime | Rules |
|---|---|---|
| `macros/*.py` | Dragonfly's bundled Python 3.10, pandas 1.5.3, numpy 1.22 | No f-strings, no argparse, no type hints, `%`-formatting, stdlib only. ORS imports go *inside* functions, never at module level. |
| root and `src/` | conda base, Python 3.13 | f-strings, argparse, pathlib, type hints all fine. |

Each macro file states this in its header. Code written in root style will fail
inside Dragonfly, often not at import but deep into a run.

Run root-level scripts with conda base. The bare `python` on PATH is a separate
install without scikit-image:

```bash
"C:/Users/Dreyer Lab/anaconda3/python.exe" df_pipeline.py
```

---

## Commands

```bash
python df_pipeline.py                         # every ND2 in raw_data, all three stages
                                              # (a folder of BIOPSY FOLDERS sweeps them one at a time)
python df_pipeline.py --from-stage dragonfly  # skip Fiji, start from existing split images
python df_pipeline.py --only STEM             # one section; repeatable; required with --from-stage analysis
python df_pipeline.py --raw-dir "E:\Subject 1 BL R"   # read ND2s off a drive, never copied locally
python df_pipeline.py --output-tag NAME       # whole run into a parallel tree, for comparing methods
python df_pipeline.py --session-batch 5       # one .ORSSession per N sections (default 5; 0 disables)

python reanalyze_all.py --no-history          # re-run Python analysis for every section, no Dragonfly
python python_analysis.py --stem STEM         # one section by hand
python clear_folders.py --dry-run             # empty staging folders, asks first
```

Exit codes from `df_pipeline.py`: `0` all ok, `1` nothing to run or bad
arguments, `2` a section failed, `3` a stage-level failure that processed
nothing (Fiji wrote no status, or the workbook was already open at the start),
`4` every section succeeded but the master workbook could not be rebuilt.

A sweep checks the workbook once before it starts and passes `--defer-master`
to each biopsy, so a workbook opened part way through costs that one rebuild
rather than the rest of the sweep. Fiji's output is redirected to
`_run/<run_id>/fiji_output.log`, and its tail is printed when Fiji writes no
status file.

**Preconditions every run checks or needs:** the master workbook closed in Excel,
and no Dragonfly already running. A second Dragonfly instance backs off silently
and the section fails within a minute with no status file.

**There is no test framework.** Verification is done by running a single section
and comparing against known numbers, or by exercising a function on synthetic or
historical data in the scratchpad. Follow that pattern rather than introducing a
test runner.

---

## Architecture

Three stages, each isolated from the next by files on disk.

**1. Fiji** splits each ND2 into a DAPI and a NUCLEOLIN TIF, headless, driven by
`macros/Dragonfly_Split_Images.ijm`. Fiji returns no usable exit code, so
`fiji_verdict()` decides success by comparing the TIFs present before and after.

`run_fiji` passes the exact file list as `files=` in the macro argument, and the
macro only globs the folder when that is absent (a person running it from the
GUI). It must stay that way: `parse_fiber_name` is the one thing that decides
what a section is, and when the macro decided separately it opened the
whole-biopsy overview scans, which crash Bio-Formats outright above 2 GiB and
take the whole run with them. The macro also writes its own
`_run/<run_id>/fiji_macro.log`, because Fiji's launcher is a GUI-subsystem
binary whose output reaches neither a pipe nor a file the caller supplies.

**2. Dragonfly** segments. This is the complex part, because Dragonfly has no
headless mode and never exits. `df_pipeline.run_dragonfly` launches it with
`-play_macro` and then *polls the filesystem*, because a status file is the only
completion signal either side has.

The handoff is entirely through files:

- `df_pipeline.write_jobs` writes `_run/<run_id>/queue.json` plus one
  `job.json` per section, carrying every parameter.
- The macro reads the queue path from the `MYO_QUEUE` environment variable.
  `-play_macro`'s own argument never reaches the macro.
- `macros/df_fiber_queue.py` loops the sections, calling
  `macros/df_process_segmentation.py` for each.
- Each section writes `df_status.json` (state, checks, artifacts) and a
  `df_heartbeat.txt` naming its current phase. The poller uses both plus the log
  size to tell "working" from "stalled on a modal dialog".
- `macros/df_segmentation_tools.py` is the Dragonfly API library: object
  building, splitting, measurement, mask export.

Results land in `data/<stem>/` as plain CSVs, segmentation objects and masks.

**3. Python analysis** reads `data/<stem>/` and never touches Dragonfly.
`python_analysis.analyze_fiber` orchestrates `src/`: `loading` → `filtering` →
`constructing` (derived per-nucleus columns, shape and orientation classes) →
`summarize` (one row per section, then pooled per fiber) → `writing`.

`src/writing.rebuild_master` rebuilds the workbook **from scratch from every
per-section summary on disk**, so re-running a section replaces its row rather
than appending. Everything is written atomically.

### Environment overrides

Module constants read these at import, so they must be set before the importing
module loads. `df_pipeline` sets them early in `main()` for that reason.

| Variable | Redirects |
|---|---|
| `MYO_RAW_DIR` | where ND2 files are read from |
| `MYO_DATA_DIR` | where Dragonfly writes per-section output |
| `MYO_OUTPUT_DIR` | the whole analysis output tree, master included |
| `MYO_QUEUE`, `MYO_JOB` | how the macros find their work |

---

## Conventions that are load-bearing

**Volume is the calibration anchor.** Voxel counts times voxel volume. Anything
that silently shifts volume shifts every derived measurement, so changes there
need measuring, not reasoning about.

**Thresholds are physical, not voxel counts.** Debris floors are in µm³ and are
converted to voxels at runtime, because a fixed voxel count means a different
physical size on a different acquisition. The real cut stays in Python as an
equivalent-diameter filter.

**Voxels are anisotropic**, 0.1615 µm in x and y against 0.4 µm in z. Any
operation counting voxel layers or distances is two and a half times more
aggressive in depth. This has caused real bugs.

**Function arguments follow the object hierarchy:** fiber, then nuclei, then
nucleoli.

**Docstrings explain why, not what**, and carry dated empirical findings with the
numbers that justified a choice. Match that when editing. Several constants are
tuned from measurements and say so; do not change them without re-measuring.

**Nothing in the Dragonfly stage may be fatal unless it has to be.** Provenance,
masks and session saves are all wrapped and non-fatal, because a section costs
minutes of inference and bookkeeping must never be what loses it.
