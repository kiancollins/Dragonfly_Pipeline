# START HERE — current state of the pipeline

The short snapshot: how to run it today, what data exists, what's open, what's next, and how to
work with the user. **`PIPELINE_PLAN.md` has the full explanation** — every stage, the methods
and why, the Dragonfly/Fiji facts, and the validation record. Read it before changing a method.

Last updated **2026-09-16**.

---

## Status

**The whole pipeline runs from one command and works end to end.** `python df_pipeline.py`
takes ND2s through Fiji → Dragonfly → analysis → master spreadsheet with no manual step.
Verified on all 9 Subject 18 sections (2026-09-14) and re-verified in Dragonfly on 2026-09-16
(logging, renamed macros, keep-open default, run-folder tidy).

---

## How to run it

From the project root, conda base active. **Close `master_spreadsheet.xlsx` in Excel first** —
every run checks and refuses to start otherwise.

```bash
python df_pipeline.py                                    # every ND2 in raw_data/
python df_pipeline.py --from-stage dragonfly             # from TIFs already in input_data/
python df_pipeline.py --from-stage analysis --only STEM  # re-analyze only, seconds each
```

| flag | effect |
|---|---|
| `--from-stage {fiji,dragonfly,analysis}` | start here and run every later stage (default `fiji`) |
| `--only STEM` | just this section, e.g. `18_BL_R_Fiber1-1_01`. Repeatable. Required with `--from-stage analysis` |
| `--close-dragonfly` | release everything and close Dragonfly at the end. **Default: Dragonfly stays open with every section loaded for review** (~5 GB each, ~20 max) |

- **What runs:** `fiji` takes every `raw_data/*.nd2`; `dragonfly` every stem with both TIFs in
  `input_data/`; `analysis` takes `--only`. A section that fails a stage does not go on. Fiji
  splits all of `raw_data/` regardless of `--only`, skipping ND2s whose TIFs exist.
- **What happens:** Fiji runs headless. Dragonfly opens on its own (~4 min to start, ~4–6 min per
  section) — leave the window alone. Analysis takes seconds per section.
- **What you get:** a section × stage table printed and saved to `_run/<run_id>/run_report.txt`
  (even on a crash); exit code `0` all ok, `1` nothing to run, `2` a section failed, `3`
  stage-level failure (workbook locked, Fiji wrote no status, master not rebuilt).
- **By hand:** `python python_analysis.py --stem STEM`; in Dragonfly's console
  `import df_process_segmentation; df_process_segmentation.main(job_path)`. If `-play_macro`
  ever stops working: `df_pipeline.write_jobs(stems, df_pipeline.new_run_id())`, then in
  Dragonfly's console `import sys; sys.path.insert(0, r"C:\Users\Dreyer Lab\Desktop\3D_Analysis_Pipeline\macros"); import df_fiber_queue; df_fiber_queue.main(r"<queue.json path>")`,
  then `--from-stage analysis`.

---

## Current data and settings

| | |
|---|---|
| **Sections** | 9: `18_BL_R_Fiber{1,2,3}-1_{01,02,03}` — segmented 2026-09-14, all re-analyzed on current code |
| **Master** | 3 fibers × 48 columns; Fiber_Summary, Key, and Duplicates (Fiber1-1_01 has been run 3 times) |
| **ND2s** | `raw_data/`: Fiber1-1_01. `vault/`: the other 8 (already analyzed — the pipeline never looks in `vault/`) |
| **TIFs** | `input_data/`: Fiber1-1_01 only (the rest were deleted in cleanup; Fiji re-makes them) |
| **Models** | `SF_model1_12` (`c41758cf…`, `[dapi]`), `N_model1_12` (`982e291c…`, `[nucleolin, dapi]`) |
| **Dragonfly debris floors** | nuclei 41.8 µm³ (4,000 voxels), fiber 100 µm³, nucleoli 1 µm³ |
| **Python filter** | nuclei ESD ≥ 5 µm |
| **Splitting** | connected components (`"cc"`) |
| **Centerline** | 30 slabs, 80 µm smoothing |
| **DBSCAN** | eps 30 µm, min_samples 3 |
| **Run folders kept** | `_run/2026-09-14_13-29` (the 9-section run), `2026-09-16_11-47`, `2026-09-16_12-14` (single-section tests) |

Master fiber rows: Fiber 1 — 161 nuclei/mm, diameter 75.7 µm; Fiber 2 — 179, 79.6 µm;
Fiber 3 — 92, 56.9 µm (genuinely smaller; the user checked).

---

## Open issues

1. **Nucleoli per nucleus looks high** — 1.1–1.5 across the 9 sections. Ask the user whether it
   matches what they see.
2. **% peripheral is 99.5–100% on every fiber** — worth a look against the images / the mentor.
3. **Shape thresholds** — the inherited 0.8/0.55 cutoffs give zero Spherical nuclei in 3D. Needs
   the mentor.
4. **Do sections overlap?** The user is checking; `combine_sections` adds sections up assuming not.
5. **Neighbour-fraction and cluster columns** — near-copies of the `%_` columns / parameter-
   dependent; kept for continuity with the old master pending the user and mentor.
6. **Fiber mesh opacity** — `setOpacityForAllViews(0.1)` doesn't take effect. Logging now works,
   so any error it throws will show in the section log. Low priority.
7. **Splitting touching nuclei** — parked, no fiber with fused nuclei (PIPELINE_PLAN 7.1).
8. **Rouleaux** — parked, needs a fiber that has one (PIPELINE_PLAN 7.2).
9. **Planned but never built** (PIPELINE_PLAN 7.4) — per-nucleus myonuclear domain, oblate /
   prolate shape classes, border objects, and whether Dragonfly formally replaces Imaris.

---

## Next

1. **Resume after a crash** (needs Dragonfly to test). For now restart by hand with
   `--from-stage` / `--only`; `run_report.txt` shows which sections got how far.
2. **Keep Fiji's skip reasons** — `run_fiji` discards Fiji's stdout, so a failed ND2 shows no
   reason (needs a Fiji run to test).
3. The open questions above, with the user / mentor.
4. Later: delete the `.raw` masks once analysis is final (not while still re-analyzing).

---

## Recent changes

**2026-09-16**
- Dragonfly **stays open by default**; `--close-dragonfly` replaces `--keep-session`.
- Dragonfly-side `print()`s now reach the section log (`StdoutToLog`).
- Macros renamed: `df_stage` → `df_process_segmentation`, `df_batch` → `df_fiber_queue`,
  `df_measure` → `df_segmentation_tools` (logs renamed to match).
- `_run/` folders named `YYYY-MM-DD_HH-MM` and tidied after a fully successful launch;
  `run_report.txt` saved on every run.
- **Every output file written atomically** — a crash can no longer corrupt the master or history.
- One naming convention only; legacy input layouts, old name formats, dead code removed.
- **Nucleoli inside no nucleus are excluded** from every nucleolus measurement: `n_nucleoli`
  counts only kept ones; `#_` and `%_excluded_nucleoli` in the per-fiber rows, `%_` only in the
  master (replacing the old `orphan` columns). Flagged `excluded` in `_nucleoli_enriched.csv`.
- Fiber diameter min / max / SD added to the section and per-fiber rows (master keeps the mean).
- Key files renamed by the user to `master_key.csv` / `per-fiber_key.csv`; the code followed
  (the Key tab had been silently blank — it now warns if the file is missing).

**2026-09-15**
- Master became **one row per fiber** (sections pooled), following the lab's past master;
  columns from `documents/master_key.csv` (section columns described in `per-fiber_key.csv`).
- Output layout: `output_data/per_section/<stem>/`, `output_data/per_fiber/<fiber>.csv`.
- Removed: spacing/stagger randomness tests, `study`/`session` columns, the legacy test fibers
  (18-1/2/3, 18-6, 18-9, 18-11) and 41 GB of test data (Recycle Bin).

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
