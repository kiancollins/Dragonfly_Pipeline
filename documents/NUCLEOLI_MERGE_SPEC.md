# Nucleoli: lower the island floor, rejoin components split by a missed slice

Implementation instructions. Written 2026-11-16, corrected 2026-11-18.

**Status: Step 1 is done.** The floor was lowered on 2026-11-18 and takes effect for sections
segmented from then on — every earlier CSV still reflects the old 96-voxel cut. Steps 0 and 2–5
are not built.

## The problem

**Nothing splits nucleoli.** They are segmented with connected components (`"cc"`) and never Fast
Split — erosion destroys objects that small. So any two nucleolus objects in the export are, by
definition, **not touching**: they do not share a voxel.

That is the whole mechanism. When the model **misses voxels in a slice**, it cuts one real
nucleolus into two disconnected components, and connected components dutifully reports them as two
objects. The gap is wherever the model's confidence dipped, and because it is usually a missed
*slice*, the two pieces sit **offset along z** — one z-step is 0.4 µm.

Two consequences follow, and they pull in opposite directions:

- **Counted twice.** A real nucleolus broken across a missed slice becomes two rows.
- **Deleted entirely.** When the model captures only a sliver of a real nucleolus, that sliver
  falls under the island floor and is removed, so the nucleolus is never counted at all.

The old 1 µm³ floor (96 voxels, 1.24 µm ESD) was far too aggressive and caused the second failure.
A size floor cannot fix the first, because what separates "a piece of that one" from "a small
nucleolus of its own" is **where it sits**, not how big it is.

---

## The decision

1. **Island floor goes to 10 voxels**, permanently, in the code. Everything above 10 voxels is
   kept. This removes only the absolute smallest specks.
2. **Containment stays** — `connect_objects` already drops any nucleolus inside no nucleus, which
   is what removes genuine stray specks.
3. **A Python merge step** rejoins components that are pieces of the same nucleolus.

---

## Step 1 — Lower the floor — DONE 2026-11-18

`remove_islands` takes µm³ and converts at runtime
(`threshold = int(round(min_volume_um3 / voxel_volume))`), so the floor is expressed in µm³ and
**0.1 µm³ rounds to exactly 10 voxels** on this acquisition (0.1 / 0.010439 = 9.58 → 10).

**1.1** `macros/df_segmentation_tools.py`, beside `NUCLEI_DEBRIS_UM3` and `FIBER_DEBRIS_UM3`
(~line 564). Dragonfly runtime: `%` formatting, no f-strings, no type hints.

```python
NUCLEOLI_DEBRIS_UM3 = 0.1   # = 10 voxels at 0.1615 x 0.1615 x 0.4 um (0.58 um ESD).
                            # Was 1.0 um3 = 96 voxels = 1.24 um ESD, which deleted
                            # real nucleoli the model had only partly captured: the
                            # measured ESD minimum sat exactly on the floor, so the
                            # size distribution was truncated by the filter, not by
                            # biology. 10 voxels keeps everything but the smallest
                            # specks; stray specks are removed by containment in
                            # connect_objects instead. Changed <DATE>.
```

**1.2** `macros/df_process_segmentation.py:439`, the hardcoded `1.0` in `phase_objects`'s plan:

```python
plan.append(("nucleoli", st.segs["n"], "Nucleolus",
             df_segmentation_tools.NUCLEOLI_DEBRIS_UM3, nucleoli_method))
```

That is the entire change. **No job parameter, no `write_jobs` key, no `setdefault`** — the two
other floors are job parameters for historical reasons, and this one does not need to follow them.

### What it costs to adopt

The floor is applied before export, so the sub-floor objects are not in any existing CSV. Every
analysed section needs its **Dragonfly stage re-run** to pick them up — `reanalyze_all.py` cannot
do it. That is the expensive half.

---

## Step 2 — The merge step

New function in `src/constructing.py`, directly after `connect_objects`. Root runtime, so f-strings
and type hints are fine. Docstring explains why, with the dated numbers behind the thresholds.

This half is **free to adopt**: pure Python, so `reanalyze_all.py` redoes every section in seconds.
It also works on the fragments already above the old 1 µm³ floor, so it can be built and validated
before Step 1 is ever run.

### 2.1 Signature and placement

```python
def merge_split_nucleoli(nuclei: pd.DataFrame, nucleoli: pd.DataFrame,
                         max_gap_um: float, max_fragment_um3: float
                         ) -> tuple[pd.DataFrame, pd.DataFrame]:
```

Arguments follow the object hierarchy — nuclei, then nucleoli. Called from
`python_analysis.analyze_fiber` immediately after `connect_objects`, with the thresholds as module
constants beside the other knobs.

### 2.2 The gap measure

Dragonfly exports `Closest Object (Distance)` and `COLUMN_MAP` can read it, but **`SCALES` never
writes it** — it exists only in hand-exported files. So compute it:

```
gap_um = euclidean(com_a, com_b) - (esd_a + esd_b) / 2
```

Centre-of-mass distance minus the two sphere-equivalent radii, clamped at 0. Approximate for
arbitrary shapes, fine here because nucleoli are near-spherical. **Do not use raw centroid
distance** — it scales with the size of the larger object, so one threshold would mean different
things next to a 3.4 µm nucleolus and a 1.4 µm one.

**Because the cause is a missed slice, the expected gap is small and axial.** One missed slice is
0.4 µm; two is 0.8 µm. That is the scale `max_gap_um` should sit at — not microns of free space.

### 2.3 Consider testing the z-offset directly

A missed slice has a signature a plain distance test throws away: the two pieces are **close in
x/y and separated in z**. Worth measuring in Step 0 and using if it separates cleanly, because it
distinguishes the real failure mode from two genuinely adjacent nucleoli far better than distance
alone:

```
dz = |com_z_a - com_z_b|          expect ~0.4-1.2 um (1-3 slices)
dxy = hypot(dx, dy)               expect small - the pieces overlap in projection
```

A pair that is far apart in x/y is two nucleoli, however close their centres happen to be in z.

### 2.4 The algorithm

1. **Group by nearest nucleus.** Only merge nucleoli sharing a parent — pieces in neighbouring
   nuclei must never combine. This needs the *nearest* nucleus, not the contained one: add a
   `nearest_nucleus_label` column to `connect_objects` that is always set, keeping
   `parent_nucleus_label` as the containment-filtered version it already is. That lets a piece
   which fell just outside the effective radius still rejoin the body it belongs to.
2. **Candidate pairs** within a group, where both hold:
   - `min(volume_a, volume_b) <= max_fragment_um3`
   - `gap_um <= max_gap_um` (plus the z-offset test, if Step 0 supports it)
3. **Union-find over the pairs**, so an A–B–C chain gives one object and the result does not depend
   on iteration order.
4. **Collapse each group of 2+** into one row, keeping the largest component's `label` so
   references to the Dragonfly export still resolve.

### 2.5 What the merged row carries

| Column | Value |
|---|---|
| `volume_um3`, `voxel_count` | sum |
| `com_x/y/z_um` | volume-weighted mean |
| `esd_um` | recomputed from the summed volume, `(6V/π)^(1/3)` |
| `label` | the largest component's |
| `n_components` | how many rows went in (1 for everything untouched) |
| `merged_labels` | the labels absorbed, for audit |
| `merged_gap_um` | the largest gap bridged, so the decision stays checkable |
| `surface_area_um2`, `sphericity`, `aspect_ratio`, `feret_*` | **NaN** |

The NaNs matter. Surface area cannot be summed — two surfaces facing each other give less area than
the sum — and a Feret or sphericity cannot be recomputed without the voxels, which Python never
sees (`phase_mask` exports only Fiber and Nucleus, never Nucleolus).

This is safe **only because nothing downstream reads nucleolus shape**: `summarize_data` uses
nucleolus volume and counts, nothing else. Confirm that is still true before building, and NaN the
columns rather than leaving stale values that look valid to whoever opens
`<stem>_nucleoli_enriched.csv` later.

### 2.6 Do not fill the gap

Sum the two volumes and stop. Under this diagnosis the missing volume is estimable — it is roughly
one slice of the object's cross-section — which makes gap-filling more defensible than it first
looked, but it is still invented volume with no voxels behind it, and **volume is the calibration
anchor**. It would flow straight into `mean_nucleolus_volume_um3` and
`mean_nucleolus_nucleus_volume_ratio`, and it is a modelling assumption to defend in the paper for
a correction of a few percent. `merged_gap_um` keeps the option open without committing to it.

---

## Step 3 — Recompute what the merge invalidates

`connect_objects` computes three columns the merge changes: `nucleoli["n_siblings"]`,
`nuclei["n_nucleoli"]`, `nuclei["nucleoli_labels"]`. Extract that block into
`count_nucleoli_per_nucleus(nuclei, nucleoli)` and call it from both `connect_objects` and the end
of `merge_split_nucleoli`, rather than duplicating it.

Re-apply containment to merged rows too: the merged object has a new centre of mass, so a piece
that was outside the effective radius alone may be inside once joined to its body.

---

## Step 0 — Measure, to set the two thresholds

The current data cannot tell you where the thresholds go, because the old floor truncated the
distribution exactly where the answer lives. From a recent run log:

```
Nucleolus  ESD um   min 1.25   p25 1.43   median 1.79   p75 2.00   max 3.42
```

1 µm³ is 1.24 µm ESD, so **that minimum is the floor, not biology**.

After Step 1, re-run one section — ideally the one holding the purple/green pair, so there is a
known-correct answer — and for every **pair of nucleoli sharing a nearest nucleus** record
`min_volume_um3`, `gap_um`, `dz`, `dxy`. Then:

- **Scatter `min_volume_um3` against `gap_um`.** Pieces of one nucleolus should sit bottom-left.
  The thresholds go in the valley. If there is no valley, say so — that is a real result, and it
  means a size-and-distance rule cannot work.
- **Check whether `dz` clusters near multiples of 0.4 µm.** If it does, that confirms the
  missed-slice diagnosis outright and justifies the z-offset test in 2.3.
- **Count how many merges fire**, and confirm the purple/green pair merges while the orange
  nucleolus in the same field does not.

Record the numbers and the date in the docstrings, the way the other tuned constants do.

---

## Step 4 — What changes in the output

| Column | Direction |
|---|---|
| `n_nucleoli` | **down** from merging, **up** from the recovered sub-floor objects |
| `#_`/`%_nuclei_with_nucleoli` | up |
| `mean_nucleoli_per_nucleus` | net effect unknown — measure it |
| `mean_nucleolus_volume_um3` | up from merging, down from recovered pieces |
| `mean_nucleolus_nucleus_volume_ratio` | follows volume |
| `#_`/`%_excluded_nucleoli` | up, and **this column becomes meaningful** — it currently reports only on objects that already survived the floor |

If `n_components` or `merged_gap_um` reach a summary column, add their descriptions to
`documents/master_key.csv`, which fills the workbook's `Key` tab.

---

## Step 5 — Verify

No test framework; follow the project's usual pattern.

1. **The known case** — the purple/green pair merges, the orange one does not.
2. **One section, before and after.** `reanalyze_all.py --no-history` on one stem, diff the summary
   row, and name a reason for every column that moved.
3. **Count the merges** and look at the `merged_gap_um` distribution. The merge at the top of the
   range is the one to open in Dragonfly.
4. **Spot-check in Dragonfly** — two or three merges and two or three near-misses. What they look
   like outranks the numbers.
5. Only then re-run more widely.

---

## Open decisions

1. **`max_gap_um` and `max_fragment_um3`** — blocked on Step 0.
2. **Whether to use the z-offset test** (2.3) or distance alone. Step 0's `dz` distribution decides
   it.
3. **Whether excluded nucleoli are merge-eligible.** 2.4 says yes, via nearest-nucleus grouping.
   Merging only among contained ones is simpler and defensible; decide once Step 0 shows how many
   pieces sit near the radius boundary.
4. **Reporting.** Whether merged objects are named in the paper's methods as a processing step, and
   whether to report counts both ways. Probably yes to both, since it changes a reported number.
