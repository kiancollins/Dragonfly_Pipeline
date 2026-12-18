# Dragonfly 3D Myonuclei Pipeline

A true-3D pipeline for measuring myonuclei and nucleoli along single muscle fibers, built on
[Dragonfly 3D World](https://www.theobjects.com/dragonfly/) deep-learning segmentation. It
succeeds the lab's prior 2D pipeline
([DreyerLabUO/23Wu-SingleFiber](https://github.com/DreyerLabUO/23Wu-SingleFiber)), which worked
from 2D projections of z-stacks because widefield imaging distorted true 3D nuclear shape.

Confocal ND2 stacks go in; a spreadsheet of per-fiber morphology comes out — nuclei per mm,
nuclear position relative to the fiber membrane, shape and orientation classes, nearest-neighbour
context, clustering, and a nucleolus layer that 3D makes possible.

## Running it

One command takes a whole biopsy through all three stages. Before starting: **close
`master_spreadsheet.xlsx`** and **check no Dragonfly is already running**.

The bare `python` on PATH is a different install without scikit-image — use conda base:

```bash
"C:/Users/Dreyer Lab/anaconda3/python.exe" df_pipeline.py
```

```bash
python df_pipeline.py                                     # the default raw folder
python df_pipeline.py --raw-dir "D:\Subject 1 BL R"       # one biopsy, read in place off a drive
python df_pipeline.py --raw-dir "D:\24_Wu_Data" --only "Subject 5 Day 3 L" --session-batch 0
python df_pipeline.py --from-stage dragonfly              # from TIFs already split
python df_pipeline.py --from-stage analysis --only STEM   # re-analyze only, seconds each
```

**A folder of biopsy folders sweeps automatically** — Fiji needs ND2s directly in the folder it is
given, so a parent folder can only mean a sweep. It is always announced, never silent.

| flag | effect |
|---|---|
| `--from-stage {fiji,dragonfly,analysis}` | start here and run every later stage (default `fiji`) |
| `--only NAME` | a section stem, or a **biopsy folder name** when sweeping. Repeatable. Always runs what you name, analysed or not. Required with `--from-stage analysis` |
| `--raw-dir PATH` | where the ND2s are — one biopsy folder, or a parent to sweep |
| `--all-biopsies` | sweep every biopsy under the raw folder. Usually unnecessary; a parent folder sweeps on its own |
| `--redo` | run biopsies already analysed instead of skipping them |
| `--session-batch N` | one `.ORSSession` per N sections (default 5). **`0` disables sessions** — use it unless you want one to look at |
| `--defer-master` | don't stop when the workbook is open; leave the rebuild to the next run |
| `--close-dragonfly` | close Dragonfly at the end. Default: it stays open with the batch loaded |
| `--output-tag NAME` | write everything into a parallel tree, for comparing a method change |

Exit codes: `0` all ok, `1` nothing to run or bad arguments, `2` a section failed, `3` a
stage-level failure that processed nothing, `4` every section ok but the workbook was not rebuilt.

**To stop a run, press Ctrl-C — do not close the terminal.** Dragonfly is a separate process
running a self-driving macro queue; closing the window leaves it segmenting with nothing watching,
and Windows gives Python no chance to clean up. If that happens, the Dragonfly output is still on
disk — recover with `--from-stage analysis --only <stem>`.

Other entry points: `reanalyze_all.py` re-runs the Python analysis for every section and rebuilds
the master; `clear_folders.py` empties the staging folders; `python_analysis.py --stem STEM` does
one section by hand.

## The three stages

```
ND2 (raw_data/ or --raw-dir)
  → [Fiji, headless]      split channels      → <stem>-DAPI.tif, <stem>-NUCLEOLIN.tif
  → [Dragonfly, GUI]      segment + measure   → 3 CSVs, fiber mask, saved segmentations
  → [Python]              analyze             → summaries, enriched tables, master workbook
```

Nuclei are segmented with `SF_model1_12` on DAPI and split with **Fast Split** (erode 8, reserve
4). Nucleoli use `N_model1_16` on `[nucleolin, dapi]` — in that order — and are split by connected
components only, because erosion destroys them.

Neither Fiji nor Dragonfly returns a usable exit code, so **a status file appearing is the only
completion signal** and its absence means failure. Nothing branches on a return code.

Watching a run: `_run/<run_id>/fiji_macro.log` for the Fiji stage, `batch_progress.json` and
`df_fiber_queue.log` for Dragonfly, `<stem>/df_heartbeat.txt` for the current phase.

## What you get

```
Dragonfly Analysis/output_data/
    per_section/<stem>/     summary row, enriched nuclei + nucleoli tables, centerline, run log
    per_fiber/<fiber>.csv   every column, one row per section
    master_spreadsheet.xlsx Fiber_Summary (one row per fiber), Key, Duplicates
    run_history.csv         every section run ever, never overwritten
    run_failures.csv        sections that failed, with the reason
```

The master is rebuilt from scratch out of the per-section summaries on every run, so re-running a
section updates its fiber's row instead of adding a second one. Every output is written
atomically — a crash or an open workbook leaves the previous file byte-identical.

**Results are not tracked in git.** They carry per-nucleus measurements for human biopsy subjects,
so they live on lab storage. Column descriptions are in `documents/master_key.csv` (which feeds the
workbook's Key tab) and `documents/per-fiber_key.csv`.

## Storage

Budget roughly **3.1 GB per section** for an `.ORSSession`, plus ~1.5 GB of permanent `data/<stem>/`
and ~3 GB of transient split TIFs. A 25–30 section biopsy therefore needs about 75 GB of scratch
and 40 GB that stays. Sessions are review artifacts only — every measurement is in the CSVs — so
run with `--session-batch 0` unless you specifically want one to look at.

## Setup

```bash
conda env create -f environment.yml
conda activate myonuclei3d
```

Two Python runtimes are involved and they are **not** interchangeable:

| where | runtime | rules |
|---|---|---|
| `macros/*.py` | Dragonfly's bundled 3.10, pandas 1.5.3, numpy 1.22 | no f-strings, no argparse, no type hints; ORS imports go inside functions |
| root and `src/` | conda base, 3.13 | f-strings, argparse, pathlib, type hints all fine |

Paths to Fiji and Dragonfly are set at the top of `df_pipeline.py` and are machine-specific.

## Naming

```
1_BL_R_Fiber1-1_01   subject 1, timepoint BL, leg R, fiber 1, type 1, section 01
```

There is exactly one convention, parsed by `NAME_PATTERN` in `src/loading.py`, and it is the only
thing that decides what counts as a section — overview scans, ECM images and fiber bundles are
excluded by failing to match. A section is one imaged part of a fiber; sections are pooled into one
row per fiber in the master.

## Layout

| | |
|---|---|
| `df_pipeline.py` | the one command — orchestrates all three stages and the biopsy sweep |
| `python_analysis.py` | the analysis stage; also runs standalone for one section |
| `reanalyze_all.py`, `clear_folders.py` | re-run every analysis; empty the staging folders |
| `src/` | `loading`, `filtering`, `constructing`, `summarize`, `writing`, `calculating`, `plotting`, `nucleus_gallery` |
| `macros/` | Dragonfly-side Python and the Fiji macro |
| `documents/` | the state documents, the paper outline and the column keys |

## Documentation

- **`documents/CURRENT_STATE.md`** — start here. What runs today, the current data, open issues,
  what's next, and a worked account of the failures worth knowing about.
- **`documents/PIPELINE_PLAN.md`** — every stage, each method and why it was chosen, the rejected
  alternatives, and the validation record. Read it before changing a method. *(Dates from
  2026-09-16 and does not yet cover 2027.1 or Fast Split.)*
- **`documents/CODE_WALKTHROUGH.md`** — what the code actually does, file by file.
- **`documents/PAPER_OUTLINE.md`** — the manuscript skeleton.
