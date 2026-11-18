# Paper outline — true-3D myonuclear morphology along single muscle fibers

A skeleton, not a draft. Each section says **what belongs in it** and roughly how long, so the
writing order is clear and nothing load-bearing gets left out. Detail lives in
`PIPELINE_PLAN.md` (methods and why) and `CODE_WALKTHROUGH.md` (what the code actually does).

---

## The prior paper, and what it actually claims

Schroeder ET, Megowan HG, Luu M, Shuaib A, Fries AC, Searcy J, Dreyer HC. *"A semi-automated
pipeline for morphological analysis of myonuclei along single muscle fibers."* bioRxiv
[10.64898/2025.12.15.694446](https://doi.org/10.64898/2025.12.15.694446), posted 2025-12-17.
Local copy: `documents/references/pipeline_paper.pdf`. Its code:
`documents/references/SF_analysis_pipeline.py` and
[github.com/DreyerLabUO/23Wu-SingleFiber](https://github.com/DreyerLabUO/23Wu-SingleFiber).

**Read this before writing anything.** The project's internal shorthand calls it "the 2.5D
pipeline", but **the paper itself says 2D**, and that matters for how this paper is positioned:

> It used **widefield** microscopy, "which prevents true 3D morphology assessment", because
> z-axis elongation and light scattering "distorted the true shapes of the myonuclei". The authors
> therefore "pivot[ed] to a 2D analysis using 2D projections of the original 3D z-stacks", and the
> Discussion states the approach quantifies "in two dimensions" and that "some 3D detail is lost".

Three consequences worth having straight:

1. **Shape and orientation were measured on a standard-deviation z-projection**, in the x-y plane.
   The abstract says "three-dimensional orientation", but the relative angle is computed in x-y
   against a local skeleton axis from PCA. Be careful and fair about this in the Introduction —
   describe what the method does, and do not quote the abstract's phrase as if it meant a 3D angle.
2. **Z was inferred, not measured.** Each nucleus's z came from the mean of per-pixel intensity
   argmax indices, kept only when the within-object SD fell below a threshold (default 2).
   "3D" nearest-neighbour and DBSCAN measures were computed on that inferred z.
3. **Fiber volume was a cylinder:** `π·(MeanDiameter/2)²·ImarisFiberLength`, with length from an
   Imaris Filament and diameter sampled along the skeleton every 100 µm. Myonuclear domain was that
   volume ÷ nuclei count.

**Its structure**, for reference — note there is no separate Results section:

```
ABSTRACT · Introduction · Methods and Results
    Ethical approval · Biopsies · Single fiber isolation and immunohistochemistry
    Image acquisition · 3D myonuclear quantification using Imaris · 3D fiber length measurement
    2D analysis of myonuclear shape, position, orientation, and co-localization
        Overview of the FIJI macro pipeline (1-4)
        Python-based myonuclear analysis (1-13)
Discussion · Funding · Data and materials availability · Acknowledgements · Bibliography
```

**What it validated:** Imaris nuclei counts against manual QC on 622 fibers (Bland-Altman bias
3.821, limits −3.489 to 11.13; 171.9 vs 165.3 nuclei/mm), and Imaris fiber length against manual
150 µm segments on 88 fibers (bias 0.279 µm, limits −2.511 to 3.069; 3054 vs 3045 µm). It reported
**no validation of the morphometrics** — not the shape classes, orientation, clusters, diameter or
domain volume. It gives no subject count and no count of Python-analysed fibers.

> Two things to check against the PDF before citing: the text says 622 fibers with r = 0.9961 while
> the Figure 3 legend says N = 619 and r = 0.9910; and the median filter is "radius = 1 pixel" in
> the Methods but "filter width = 2 px" in the Figure 6 legend. Also note the paper's DBSCAN is
> eps 20 µm / min_samples 2 and says that requires "at least three nuclei", which does not match
> scikit-learn's definition. Don't inherit an inconsistency.

---

## 0. What this paper is, in one paragraph

Decide this first and keep it visible while writing everything else.

It is a **methods paper with a first application**: the lab's myonuclear morphometrics rebuilt so
that every measurement is made **in the imaged volume** rather than on a projection of it, with z
measured rather than inferred.

The claim has two halves:
- It **changes** numbers the prior pipeline reported — shape class proportions, fiber volume and
  domain, length, nuclei per mm — by amounts worth knowing.
- It **adds** what projection could not do at all: the nucleolus layer, voxel-exact fiber volume, a
  measured centerline with real tortuosity, and radial position within the fiber as a continuous
  fraction.

**The enabling change is the microscope, and the paper should say so plainly.** The prior work used
a widefield Leica DMi8 Thunder at 20×/0.4 with a **2.7 µm** z-step, and named z-elongation and
scattering as the reason true 3D was impossible. This work uses confocal stacks at
**0.1615 × 0.1615 × 0.4 µm** — a ~6.75× finer z-step with optical sectioning. The deep-learning
segmentation is what makes that volume tractable; the optics are what make it meaningful. Framing
it as "we switched to a better algorithm" undersells it and invites the reviewer question "why
couldn't you just do this before?"

What it is **not**: a biology paper about an intervention. Keep the timepoint contrasts descriptive
and save the biological question for its own paper. The project's standing scope rule is that the 3D
pipeline rebuilds the old pipeline's measurements and adds what 3D makes possible — new statistical
analyses are out of scope unless deliberately chosen.

---

## 1. Title and abstract

**Title** should carry "three-dimensional", "myonuclei", "single muscle fibers" and "deep
learning". Signal the relationship to the prior paper rather than hiding it. Avoid echoing
"semi-automated" — this pipeline is one command with no manual step, and that is a selling point.

**Abstract**, ~250 words, in this order:
- Why myonuclear morphology is measured, one sentence.
- The limit being removed: projection-based shape and orientation, inferred z, cylinder-approximated
  volume.
- What was built: confocal stacks → Fiji channel split → deep-learning 3D segmentation → Python
  measurement, one command, fully automated.
- Scale achieved (sections, fibers, subjects, nuclei) — see §4.1.
- Two or three headline numbers, including at least one 2D-vs-3D disagreement.
- One sentence on the 3D-only measurements.
- Availability.

---

## 2. Introduction

Four short paragraphs, about a page.

1. **Why myonuclei.** Number, domain size, position, shape and orientation as readouts of fiber
   adaptation. Cite the lab's own prior work for the framing.
2. **Why it is hard.** Manual counting and classification is slow and biased — the motivation the
   prior paper already makes. Cite it; don't re-argue it.
3. **What the prior pipeline did and where it stops.** Be specific and fair, using its own stated
   reasoning: widefield optics prevented true 3D, so shape and orientation were measured on an SD
   z-projection, z was inferred from intensity, and fiber volume was a cylinder. Each was a
   reasonable response to the available optics. This paragraph is where this paper earns its
   existence.
4. **Aim.** The two claims from §0, plus the named readouts.

---

## 3. Methods

The longest section. Keep each subsection to what a reader needs to reproduce it; push parameter
tables to supplemental.

### 3.1 Subjects, tissue and imaging
Mirror the prior paper's subsections (Ethical approval · Biopsies · Single fiber isolation and
immunohistochemistry · Image acquisition) so a reader can compare them side by side, and **cite it
for anything unchanged** rather than restating protocol.

What must be stated here because it differs: **confocal acquisition**, objective, laser lines,
voxel size 0.1615 × 0.1615 × 0.4 µm, stack depth 155–251 slices (62–100 µm), and the **nucleolin
antibody**, which the prior work did not use. From the user's own knowledge: subject numbers and
how many, timepoints (baseline, day 3, post-TX), legs, and whether fiber typing was done the same
way (prior: MyHC-1 in TRITC, Type I vs Type II).

Say that each fiber is imaged as **several sections** that are pooled, and that fibers are
field-limited in z — every fiber mask fills its stack top to bottom, which is expected, not a
defect.

### 3.2 Image preparation
Fiji, headless, splitting each ND2 into a DAPI and a nucleolin channel. One sentence plus the macro
name. Note the contrast: the prior pipeline's Fiji stage did the **measurement preparation**
(SD projection, thresholding, skeletonisation); here Fiji only splits channels, because the
measurement moved into the volume.

### 3.3 Segmentation
The core methods subsection.
- Dragonfly 3D World 2027.1. Two trained models: one on DAPI producing **Fiber** and **Nucleus**
  classes, one on [nucleolin, DAPI] producing **Nucleolus**.
- **Model training — the user must supply this.** How many slices, from which fibers, how
  annotated, architecture, training settings. A reviewer will ask whether any fiber used for
  training also appears in the results; have the answer ready.
- Instance separation: nuclei by **Fast Split** (erode 8 layers, reserve 4, non-homogeneous seed
  cleanup), nucleoli by **connected components only** — erosion destroys objects that small, with
  the measured numbers to back it (nucleoli 46 → 38 and 43 → 31, nucleolar volume −14% and −62% at
  erode 20). State that erode depth was tuned by eye against real nuclei.
- Debris removal: physical thresholds in µm³ converted to voxels at runtime (nuclei 41.8, fiber
  100, nucleoli 0.1), because a fixed voxel count means a different physical size on a different
  acquisition.
- State plainly that **voxel count × voxel volume is the calibration anchor** for everything
  downstream — this replaces the prior pipeline's cylinder approximation.

### 3.4 Object measurement and export
What Dragonfly measures per object (volume, surface area, ESD, sphericity, Feret min/mean/max,
centre of mass, long-axis φ/θ), exported per section as CSVs. One sentence that the long axis is
Dragonfly's φ/θ, verified against the fiber's own PCA axis, not the maximum-inertia eigenvector,
which lies *across* an elongated object.

### 3.5 Derived measurements
One short paragraph per family. Every name used in Results must be defined here. **For each one,
say in a clause how it differs from the prior paper's version** — that comparison is the paper.

| Measurement | Prior paper | This paper |
|---|---|---|
| Fiber length | Imaris Filament | Arc length of a measured centerline |
| Fiber volume | π r²h cylinder | Voxel-exact from the mask |
| Fiber diameter | Nuclei projected perpendicular to skeleton, every 100 µm | Local cross-sectional area per slab |
| Tortuosity | not measured | Arc ÷ end-to-end chord |
| Nucleus z | inferred from intensity argmax | measured |
| Shape | Aspect ratio minor/major on a projection | Feret min/max in 3D |
| Orientation | x-y angle vs local skeleton PCA axis | 3D angle to the local tangent |
| Position | Centroid-to-skeleton distance, µm | Peripheral fraction, radial distance ÷ wall radius |
| Nucleoli | not measured | Linked to parent nuclei, counted, volume ratio |
| Domain | Cylinder volume ÷ count | Mask volume ÷ count (per-nucleus still unbuilt) |
| Clustering | DBSCAN eps 20 µm, min_samples 2 | DBSCAN eps 30 µm, min_samples 3 |
| Neighbours | NN3, NN5 on inferred z | NN3, NN5 on measured 3D |

Then the definitions:
- **Centerline, length, diameter, tortuosity.** Mask cut into 30 slabs along its PCA axis, each
  slab's centroid taken, path smoothed over 80 µm, arc length along it = fiber length. Local
  cross-sectional area gives local radius and diameter; length ÷ chord gives tortuosity. The two
  end slabs are excluded because the fiber leaves the imaged volume there.
- **Position.** Perpendicular distance to the local axis ÷ the fiber wall radius measured in that
  nucleus's own direction (12 angular bins, interpolated). ~1 = at the membrane; central is ≤ 0.5.
  Note explicitly that the prior paper reported a **distance to skeleton in µm** and defined
  "central" from it but never defined "peripheral" — so this is a new quantity, not a restatement.
- **Orientation.** Angle between nucleus long axis and local fiber tangent, folded to 0–90°, binned
  Parallel ≤ 10°, Intermediate 10–80°, Perpendicular ≥ 80°. The prior paper used the same 0–90°
  convention and the same class names but **did not publish the bin boundaries** — so state these
  as this paper's, and say they match the prior code.
- **Shape.** Feret min ÷ Feret max, deliberately matching the prior convention of minor/major
  rather than Dragonfly's inertia-based aspect ratio. **Report the thresholds actually used, 0.4
  and 0.65** — see §9.1. The prior paper **did not publish its cutoffs** (they are 0.8 and 0.55 in
  its code only), so this paper is the first to state any, and should justify them on 3D data.
  Note the prior paper's class names are inconsistent across its own sections ("ellipsoid" vs
  "elongated"); pick one and define it.
- **Nucleolus layer.** Each nucleolus assigned to the nearest nucleus, kept only if inside that
  nucleus's effective radius; a nucleolus inside no nucleus is excluded and counted. Report
  nucleoli per nucleus **over nuclei that have one**, the percentage with any, and
  nucleolus-to-nucleus volume ratio. Entirely new.
- **Spatial context.** Mean distance to the 3 and 5 nearest neighbours in 3D plus their shape and
  orientation composition; DBSCAN eps 30 µm, min 3. Flag that cluster counts depend on those
  parameters, and that they differ from the prior paper's, so cluster counts are **not**
  comparable between the two without re-running one at the other's settings.
- **Domain.** Currently fiber volume ÷ count. If per-nucleus domain gets built it belongs here —
  it is the measurement 3D most obviously enables and is still unbuilt.

### 3.6 Quality control, and what gets excluded
A real subsection, not a footnote — **the prior paper validated counts and length but none of the
morphometrics**, so automated QC is this paper's strongest methodological contribution.
- Per-section hard aborts: unit sanity on median nucleus ESD; nuclei-to-fiber volume fraction
  (impossible above 1.0, warned above 0.10 against a normal 1–2%); centerline divergence caught by
  comparing the derived radius against the measured wall; mask-vs-CSV agreement within 10%.
- Labels that do not remove data: `failed_split` for objects large enough to be two fused nuclei.
- Channel statistics recorded per section (background, p99, peak, peak-over-background) so a
  section analysed weeks earlier can still be audited.
- State the exclusion rules and resulting counts: nuclei below a 5 µm ESD floor, nucleoli inside no
  nucleus, and any section dropped for image quality, **with the number dropped**.

### 3.7 Implementation and availability
Three stages isolated by files on disk, one command, the master rebuilt from per-section summaries
so a re-run replaces rather than appends. Repository link, Dragonfly version, model identifiers.
Point to `CODE_WALKTHROUGH.md` as the supplemental description, and cite the prior repo alongside
the new one.

### 3.8 Statistics
Keep deliberately small. How sections pool into a fiber (counts and volumes summed, percentages
recomputed from totals, means weighted by the nuclei they were taken over — **not** a plain average
of section rows), and the agreement statistics for §4.3. **Use Bland-Altman plus correlation, the
same framework the prior paper used for its validation** — it makes the two papers directly
readable against each other. Agree this with the mentor before writing and add nothing beyond it.

---

## 4. Results

The prior paper folded results into "Methods and Results" and had no Results heading. **Give this
one a real Results section** — there is more to report, and the comparison deserves its own space.

### 4.1 Pipeline performance and scale
Biopsies, sections, fibers, nuclei, nucleoli, and wall-clock time per section and per biopsy. The
honest throughput number including failures and why they failed. This is the paragraph that turns
"semi-automated" into "automated". Compare against the prior paper's scale (622 fibers for the
Imaris count validation) so the reader can size the two.

### 4.2 Descriptive 3D morphology
The reference table of what a healthy fiber looks like in 3D: nuclei per mm, nucleus volume, fiber
diameter and length, tortuosity, domain volume, shape and orientation class proportions, peripheral
fraction, nucleoli per nucleus, nearest-neighbour distance. Per fiber, with the spread across
fibers. One figure of distributions.

### 4.3 2D versus 3D — the core comparison
**The most important result, and it does not exist yet.** Run both pipelines on the same fibers and
report where they agree and where they do not. Where to expect the interesting disagreements:
- **Shape class proportions.** A projected minor/major ratio reads systematically higher than a true
  3D Feret ratio — the prior code's cutoffs give almost no Spherical nuclei in 3D, which is itself
  the finding.
- **Fiber volume and domain.** Cylinder versus voxel-exact. A tortuous or non-circular fiber should
  diverge most, and tortuosity is now measurable, so you can show divergence *as a function of*
  tortuosity. That is a strong panel.
- **Fiber length**, Imaris Filament versus measured arc, and hence nuclei per mm.
- **Orientation**, x-y projected angle versus 3D angle to the local tangent.
- **Count**, where 3D Fast Split separation differs from 2D watershed — the prior paper names
  unseparated overlapping nuclei as a source of **underestimated counts**, so this is a predicted,
  directional result worth testing rather than just reporting.
- **Nucleus z**, inferred versus measured — a direct check on the prior method's weakest step, and
  cheap to do since both numbers exist.
Present as paired per-fiber comparisons with Bland-Altman, matching the prior paper's framework.

### 4.4 Validation of the morphometrics
**The gap in the prior paper, and the place to fill it.** It validated counts and fiber length
against manual measurement; nothing else. Options, cheapest first: manual classification of a
nucleus subset against the automated shape and orientation classes; manual nucleolus counts on a
subset; a second rater; repeat segmentation of the same fiber. Even one of these materially
strengthens the paper. Decide with the mentor, and report it in the prior paper's Bland-Altman
format.

### 4.5 What only 3D provides
Short. The nucleolus layer; radial position as a continuous fraction rather than a distance in µm;
true local diameter along the fiber; tortuosity.

### 4.6 Failure modes the pipeline detects
Built on the project's own record: over-segmentation from diffuse image haze caught by the
nuclei-to-fiber volume fraction (one section reached 17.9% against a normal ~1.5%); centerline
divergence caught by the wall comparison; weak stains caught by channel statistics. These are
caught automatically and would be invisible in a hand-checked workflow. Be candid that
peak-over-background catches *dim* images but not *hazy* ones, which is why the volume-fraction
check exists.

---

## 5. Discussion

About a page and a half, four paragraphs:
1. What changed by going to 3D, and which previously reported quantities should be revisited.
2. **The shape-threshold finding**: cutoffs defined on projections do not transfer to 3D, and 3D
   needs its own, defined on 3D data. Transferable to anyone else doing this, and the prior paper
   never published cutoffs at all — so this is a contribution, not a correction.
3. Throughput and reproducibility: the automated audit trail, re-running from stored segmentations,
   per-section provenance stamped onto each segmentation.
4. What this enables next, biologically, without claiming it here. The prior Discussion speculates
   that arrangements such as rouleaux may correlate with age, disuse or exercise status — this
   pipeline is what would test that.

---

## 6. Limitations

Write plainly; several are already documented.
- Shape and orientation class boundaries remain **conventions**, not biology, and the 3D ones are
  not yet validated against anything external.
- Peripheral fraction reads 99.4–100% peripheral on every fiber so far. Either central nuclei are
  genuinely near-absent in this tissue, or the denominator is generous. **Resolve or state this
  before publishing** — it is the weakest number in the set, and the prior paper offers no
  comparison because it never defined peripheral.
- Fibers are field-limited in z, so end slabs are truncated and nuclei at the imaged edge are
  clipped. Border objects are not currently flagged.
- Sections are assumed non-overlapping when pooled.
- Cluster and neighbour measures depend on chosen parameters, and those parameters differ from the
  prior paper's.
- Model generalisation: trained on this cohort's acquisition. Hazy or differently acquired images
  degrade in a way that needs the volume-fraction guard to catch.
- Myonuclear domain is still fiber volume ÷ count, not a per-nucleus distribution.
- Confocal throughput: optical sectioning at 0.4 µm costs acquisition time against widefield. Say
  what a fiber costs to image.

---

## 7. Figures and tables

1. **Pipeline schematic** — ND2 → two channels → three segmented classes → measured objects →
   per-section and per-fiber rows. One panel per stage. Worth mirroring the prior paper's figure 1
   layout so the two read as a series.
2. **Segmentation quality** — a representative fiber: raw DAPI, nucleus class, Fast Split result,
   fiber mask with centerline overlaid, nucleoli inside nuclei.
3. **The measurement geometry** — one diagram carrying centerline, arc, local tangent, radial
   vector, wall radius and nucleus long axis. Draw it carefully; it defines half the Methods.
4. **2D projection vs 3D volume, side by side** on the same nucleus — the single most persuasive
   panel available, and it directly illustrates the prior paper's stated z-elongation problem.
5. **Descriptive distributions** — nucleus volume, Feret ratio, angle to fiber, peripheral
   fraction, nearest-neighbour distance.
6. **2D vs 3D** — Bland-Altman panels per quantity from §4.3. The headline figure.
7. **Failure modes** — a good fiber beside the hazy over-segmented one, with the volume-fraction
   number on each.
- **Table 1**: cohort and what was imaged. **Table 2**: every parameter and threshold with value,
  units and how it was chosen. **Table 3**: the prior-vs-current method comparison from §3.5 —
  readers will want it as a table. **Table 4**: per-fiber summary (or supplemental if large).

---

## 8. Supplemental

- The parameter table in full, with empirical justification for each tuned value.
- `CODE_WALKTHROUGH.md`, lightly edited, as the pipeline description.
- The master spreadsheet column key (`documents/master_key.csv`, `documents/per-fiber_key.csv`) —
  every column named and defined.
- QC check definitions and the full per-section QC table.
- Fast Split tuning record (erode 30 → 20 → 7 → 8 and what each change did).

---

## 9. Decisions to settle before writing

Not part of the paper — what the paper cannot be honest about until resolved. All are open in
`CURRENT_STATE.md`.

1. **The shape thresholds are 0.4 / 0.65 in the code, but the docstring and `CURRENT_STATE.md` both
   still say 0.55 / 0.8.** Changed 2026-10-19; the documentation never followed. Every shape number
   in the master was computed with 0.4 / 0.65. Decide the values, re-run if they change, and state
   what was used. Note the prior paper published no cutoffs at all, so there is no published value
   to be consistent with — only its code.
2. **Does the hazy biopsy stay in?** Subject 5 Post TX L is over-segmenting badly and its sections
   are in the master as real data. Drop them, or test shading correction first — but turning
   preprocessing on globally means re-running everything for comparability, because volume is the
   calibration anchor.
3. **The duplicate timepoint label** (`Day3` vs `D3`) splits day 3 into two groups in anything
   grouped by timepoint. Fix before any grouped analysis.
4. **Is 99.4–100% peripheral right?** Needs the images and the mentor.
5. **Do the neighbour-fraction and cluster columns earn a place**, or are they continuity with the
   old master only? If they stay, decide whether to re-run DBSCAN at the prior paper's eps 20 /
   min 2 so the two are comparable.
6. **Does the 2D-vs-3D comparison get run on the same fibers?** Without it §4.3 does not exist, and
   §4.3 is the paper's main claim. This needs fibers imaged both ways, or the prior pipeline run on
   projections of the confocal stacks — decide which, because they answer slightly different
   questions.
7. **What morphometric validation is feasible** (§4.4)? The prior paper did none; doing any is a
   clear advance.
8. **Is per-nucleus myonuclear domain in scope** for this paper or the next?
9. **Final cohort.** Five biopsies complete; the study has more, and disk space is currently the
   binding constraint.
10. **Authorship and framing** — same lab and an overlapping author list, so settle whether this is
    a companion paper, a methods advance, or a replacement.
