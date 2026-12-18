# Dragonfly (3D Myonuclei) Pipeline

A true-3D pipeline for measuring myonuclei and nucleoli along single muscle fibers, built on
[Dragonfly 3D World](https://www.theobjects.com/dragonfly/) deep-learning segmentation. It
succeeds the lab's published 2.5D pipeline (Fiji + Imaris, `references/SF_analysis_pipeline.py`).

Confocal ND2 stacks go in; a spreadsheet of per-fiber morphology comes out — nuclei per mm,
nuclear position relative to the fiber membrane, shape and orientation classes,
nearest-neighbour context, clustering, and the nucleolus layer that 3D makes possible.

## Running it

One command does all three stages. **Close `master_spreadsheet.xlsx` in Excel first** — every
run checks and refuses to start otherwise.

```bash
python df_pipeline.py                                    # every ND2 in raw_data/
python df_pipeline.py --from-stage dragonfly             # from TIFs already in input_data/
python df_pipeline.py --from-stage analysis --only STEM  # re-analyze only, seconds each
```

| flag | effect |
|---|---|
| `--from-stage {fiji,dragonfly,analysis}` | start here and run every later stage (default `fiji`) |
| `--only STEM` | just this section, e.g. `18_BL_R_Fiber1-1_01`. Repeatable. Required with `--from-stage analysis` |
| `--close-dragonfly` | close Dragonfly at the end. By default it stays open with every section loaded for review (~5 GB each) |

Exit codes: `0` all ok, `1` nothing to run, `2` a section failed, `3` stage-level failure. Every
run prints a section × stage table and saves it to `_run/<run_id>/run_report.txt`.

The analysis stage also runs on its own:

```bash
python python_analysis.py --stem 18_BL_R_Fiber1-1_01
```

## The three stages

```
ND2 (raw_data/)
  → [Fiji, headless]      split channels      → <stem>-DAPI.tif, <stem>-NUCLEOLIN.tif
  → [Dragonfly, GUI]      segment + measure   → 3 CSVs, fiber mask, saved segmentations
  → [Python]              analyze             → summaries, enriched tables, master workbook
```

Fiji runs headless (~seconds per ND2). Dragonfly opens its own window and takes ~4 minutes to
start plus ~4–6 minutes per section — leave it alone while it works. Analysis takes seconds.

Neither Fiji nor Dragonfly returns a usable exit code, so **a status file appearing is the only
completion signal** and its absence means failure. Nothing in the pipeline branches on a return
code.

## The outputs

```
Dragonfly Analysis/output_data/
    per_section/<stem>/     summary row, enriched nuclei + nucleoli tables, centerline, run log
    per_fiber/<fiber>.csv   every column, one row per section
    master_spreadsheet.xlsx Fiber_Summary (one row per fiber), Key, Duplicates
    run_history.csv         every section run ever, never overwritten
```

The master is rebuilt from scratch out of the per-section summaries on every run, so re-running a
section updates its fiber's row instead of adding a second one. Every output is written
atomically — a crash or an open workbook leaves the previous file byte-identical.

Column descriptions live in `documents/master_key.csv` (which feeds the workbook's **Key** tab)
and `documents/per-fiber_key.csv` for the section-level detail columns.

## Setup

```bash
conda env create -f environment.yml
conda activate myonuclei3d
```

Two Pythons are involved and only one is yours to manage: the pipeline runs under conda
(3.12+, numpy/pandas/scipy/sklearn/skimage), while everything in `macros/` runs inside
Dragonfly's bundled Python 3.10 (pandas 1.5.3, numpy 1.22) and must stay compatible with it.

Paths to Fiji and Dragonfly are set at the top of `df_pipeline.py` and are machine-specific.

## Naming convnention

```
18_BL_R_Fiber1-1_01   subject 18, timepoint BL, leg R, fiber 1, type 1, section 01
```

There is exactly one convention, parsed by `NAME_PATTERN` in `src/loading.py`. The stem flows
through every stage unchanged. A section is one imaged part of a fiber; sections are pooled into
one row per fiber in the master.

## Layout

| | |
|---|---|
| `df_pipeline.py` | the one command — orchestrates all three stages |
| `python_analysis.py` | the analysis stage; also runs standalone |
| `src/` | `loading`, `filtering`, `constructing`, `summarize`, `writing`, `calculating`, `plotting` |
| `macros/` | Dragonfly-side Python and the Fiji macro |
| `documents/` | the two state documents and the column keys |
| `references/` | the old 2.5D pipeline and its paper |

Imaging data, Dragonfly binaries (`.ORSObject`, `.raw`) and per-run scratch are gitignored — the
acquisitions are ~200 GB and belong on lab storage.
