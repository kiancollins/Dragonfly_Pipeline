import os
import sys
import argparse
from pathlib import Path
import traceback

PROJECT_ROOT = Path(__file__).parent # assuming pipeline.py sits directly in the project folder
sys.path.insert(0, str(PROJECT_ROOT / "src"))   # so src/ modules import each other unprefixed hello``

from loading import *
from filtering import *
from constructing import *
from summarize import *
from writing import *

import pandas as pd
import numpy as np

# ------------------------------- Parameters ----------------------------------
# Named here rather than buried as call-site defaults, so every knob the pipeline
# turns is visible in one place.
ESD_FLOOR_UM     = 5
# Nuclei cannot occupy more of the fiber than the fiber contains, so IMPOSSIBLE
# needs no tuning -- it is geometry, not biology, and it aborts. WARN is the
# judgement call and only prints: across 870 sections the fraction runs a median
# of 0.017 and a p99 of 0.19, and every one of the twelve sections above 0.10 was
# visibly over-segmented. It warns rather than aborts because the nine between
# 0.10 and 1.0 are two different faults -- 366 shattered fragments in one section,
# 3 fused blobs in another -- and dropping both outright would throw away the
# fused ones that failed_split exists to label. Measured 2026-11-13.
NUCLEI_FRACTION_IMPOSSIBLE = 1.0
NUCLEI_FRACTION_WARN       = 0.10
N_SLABS          = 30
SMOOTH_UM        = 80
DBSCAN_EPS       = 30
DBSCAN_MIN       = 3

# Above this many voxels an object is probably two nuclei the splitter never
# separated, and failed_split marks it. Read off the 12 sections of subject 1 BL R
# (2026-10-23, 649 objects): every fiber shows a break in its top tail, at
# 53.8k->62.7k, 55.3k->63.0k, 54.2k->73.1k and 45.8k->65.4k. 58k clears all four.
# 55k would land inside the second one, flagging the last normal nucleus with it.
# Pooling the fibers hides the break, because their medians differ (29.6k-36.7k)
# and stacking them fills the valley -- look per fiber when re-reading this.
FAILED_SPLIT_VOXELS = 58000

# Where a section's inputs live: the Dragonfly stage writes them to data/<stem>/.
# Where Dragonfly wrote each section's CSVs and masks. MYO_DATA_DIR redirects it,
# so a comparison run reads the Dragonfly output that belongs to it rather than the
# previous run's. See MYO_OUTPUT_DIR in writing.py.
INPUT_DIR = PROJECT_ROOT / os.environ.get("MYO_DATA_DIR", "data")

# Where the original ND2s live. Must match df_pipeline.RAW_DIR. Recorded in the
# master's last column (file_path) so every row points back at its image.
RAW_DIR = PROJECT_ROOT / "Dragonfly Analysis" / "raw_data"


def fiber_paths(stem: str) -> dict:
    """ Resolve a section stem to its input files in data/<stem>/. fiber and nuclei
        are required; nucleoli and the binary mask are optional and come back None
        when absent. The mask is fiber_<stem>_raw.dat -- the word order Dragonfly's
        export uses, unlike the CSVs.   """

    folder = INPUT_DIR / stem

    def find(name):
        path = folder / name
        return path if path.exists() else None

    paths = {
        "fiber":    find(f"{stem}_fiber.csv"),
        "nuclei":   find(f"{stem}_nuclei.csv"),
        "nucleoli": find(f"{stem}_nucleoli.csv"),
        "mask":     find(f"fiber_{stem}_raw.dat"),
    }

    missing = [k for k in ("fiber", "nuclei") if paths[k] is None]
    if missing:
        raise FileNotFoundError(
            f"section '{stem}' is missing required input(s): {missing}\nsearched: {folder}")
    return paths


def source_image(stem: str) -> str | None:
    """ The ND2 this fiber was split from, or None when there isn't one -- a run
        that started from TIFs, or an ND2 since moved. Recorded, never required. """
    nd2 = RAW_DIR / f"{stem}.nd2"
    return str(nd2) if nd2.exists() else None


def analyze_fiber(stem: str, plots: bool = False) -> dict:
    """ Run the full analysis for one fiber. Returns every table plus the summary
        dict, so callers can write, plot or inspect without re-running anything.

        Works with or without the binary mask. With it, the centerline gives local
        axes and the angular wall table; without it, the axis falls back to a single
        global PCA vector and an equivalent-cylinder radius -- which is measurably
        worse (it manufactured 10 false central nuclei on 18-6) but is all 18-9 has.
    """
    paths = fiber_paths(stem)
    print(f"\n=== {stem} ===")

    # Load 
    fiber  = load_fiber(str(paths["fiber"]))
    nuclei = load_nuclei(str(paths["nuclei"]))
    n_raw = len(nuclei)
    if n_raw == 0:
        raise ValueError(f"{stem}: the nuclei export is empty -- Dragonfly found no objects")

    # Filter
    nuclei = filter_objects(nuclei, "esd_um", ESD_FLOOR_UM)
    if len(nuclei) == 0:

        raise ValueError(f"{stem}: all {n_raw} objects fell below the {ESD_FLOOR_UM} um ESD")


    # ---- ABORT CHECK: units ------------------------------------------------
    # A real myonucleus is roughly 6-12 um across. Being out by 1e3 or 1e6 -- the
    # SI-metres-vs-micrometres mixup waiting in the Dragonfly stage -- produces a
    # spreadsheet that looks perfectly normal and is entirely wrong.
    median_esd = nuclei["esd_um"].median()
    if not median_esd <= 20:
        raise ValueError(f"median nucleus ESD is {median_esd:.3g} um, above the 20 um maximum. "
                         "Recommend comparing the exported column headers against COLUMN_MAP")

    # ---- ABORT CHECK: has the nuclei class swallowed the fiber? -------------
    # Subject 11 ran with brightness and contrast problems that over-segmented the
    # NUCLEUS class so badly that in places it held more voxels than the fiber that
    # was supposed to contain it -- 11_PostTX_R_Fiber6-2_01 reached 4.29.
    #
    # The units check above cannot see this. It takes the MEDIAN ESD, which is
    # robust on purpose, so a handful of enormous blobs among normal nuclei leaves
    # it untouched: 11_PostTX_L_Fiber9-2_02 passed with 3 objects averaging
    # 431,346 um3, roughly 1,100x a real myonucleus, and reached the master reading
    # 6.2 nuclei/mm against a normal 110-250. Robust statistics are the wrong tool
    # for finding outliers; this is a total, so one bad object moves it.
    #
    # Checked HERE rather than in summarize because it costs nothing and sits ahead
    # of the mask load, and because a Python-side check can be applied to sections
    # already on disk with reanalyze_all -- a Dragonfly-side one only guards runs
    # that have not happened yet.
    nuclei_fraction = float(nuclei["volume_um3"].sum()) / float(fiber["volume_um3"].iloc[0])
    if nuclei_fraction >= NUCLEI_FRACTION_IMPOSSIBLE:
        raise ValueError(
            f"{stem}: the {len(nuclei)} nuclei total {nuclei_fraction:.2f}x the fiber's own "
            f"volume, which cannot happen -- the nucleus class is over-segmented and every "
            f"number from this section would be wrong. Check the DAPI contrast for this fiber.")
    if nuclei_fraction > NUCLEI_FRACTION_WARN:
        print(f"[analyze_fiber] WARNING: the {len(nuclei)} nuclei fill "
              f"{nuclei_fraction:.1%} of the fiber, against the 1-2% a real section runs. "
              f"Suspect over-segmentation -- the row is still written.")

    # How much room the debris floor actually had. On 18-6 the largest debris sits
    # 0.19 um under the cutoff, so this is not a comfortable margin on every fiber.
    dropped = n_raw - len(nuclei)
    if dropped:
        print(f"[analyze_fiber] debris floor: dropped {dropped}, "
              f"smallest kept {nuclei['esd_um'].min():.2f} um "
              f"(floor {ESD_FLOOR_UM} um, clearance {nuclei['esd_um'].min() - ESD_FLOOR_UM:.2f} um)")

    nucleoli = None
    if paths["nucleoli"] is not None:
        nucleoli = load_nucleoli(str(paths["nucleoli"]))
        if nucleoli.empty:
            raise ValueError(f"{stem}: The nucleoli export is empty. Dragonfly found zero nucleoli for this section.")
        nuclei, nucleoli = connect_objects(nuclei, nucleoli)


    # Fiber axis ---------------------------------------------------------
    fiber_center, fiber_direction = derive_fiber_axis(nuclei)

    centerline = None
    if paths["mask"] is not None:
        fiber_mask, fiber_spacing = load_fiber_mask(str(paths["mask"]))
        centerline = derive_local_axes(fiber_mask, fiber_spacing,
                                       n_slabs=N_SLABS, smooth_um=SMOOTH_UM)

        # ---- ABORT CHECK: do the mask and the CSV describe the same object? --
        # load_fiber takes the biggest CSV row, load_fiber_mask takes the biggest
        # connected component. If those pick different things, every spatial number
        # is measured against the wrong body. 18-6 agrees to 0.3%.
        mask_volume = float(fiber_mask.sum() * np.prod(fiber_spacing))
        csv_volume  = float(fiber["volume_um3"].iloc[0])
        agreement   = mask_volume / csv_volume
        if not 0.9 <= agreement <= 1.1:
            raise ValueError(
                f"mask and CSV disagree about the fiber: mask {mask_volume:,.0f} um3 vs "
                f"CSV {csv_volume:,.0f} um3 (ratio {agreement:.3f}). They are probably "
                f"different objects -- check that the biggest CSV row and the biggest "
                f"mask component are the same fiber.")
        print(f"[analyze_fiber] mask/CSV volume agreement {agreement:.4f}")

        ref_points, ref_dirs, ref_arcs = local_ref_per_nuclei(nuclei, centerline)
    else:
        print(f"[analyze_fiber] no binary mask for {stem} -- falling back to the "
              f"global PCA axis. No tortuosity, no local radius, no theta.")
        ref_points, ref_dirs, ref_arcs = ref_per_nuclei(nuclei, fiber_center, fiber_direction)

    # Per-nucleus measurements -------------------------------------------
    nuclei = distances_per_nuclei(fiber, nuclei, ref_points, ref_dirs, ref_arcs, centerline)
    nuclei = nuclei_orientation(nuclei, ref_dirs)
    nuclei = classify_nuclei(nuclei)
    nuclei = flag_failed_splits(nuclei, FAILED_SPLIT_VOXELS)

    # Spatial organisation -----------------------------------------------
    nuclei = neighbor_features(nuclei)
    nuclei = dbscan_clustering(nuclei, eps=DBSCAN_EPS, min_samples=DBSCAN_MIN)

    summary = summarize_data(fiber, nuclei, nucleoli, centerline=centerline)

    if plots:
        from plotting import nuclei_shapes_histogram, plot_centerline_3d
        nuclei_shapes_histogram(nuclei, 10)
        if centerline is not None:
            plot_centerline_3d(nuclei, centerline)

    return {"fiber": fiber, "nuclei": nuclei, "nucleoli": nucleoli,
            "centerline": centerline, "summary": summary}


def channel_quality(stem: str) -> dict:
    """ The image statistics the Dragonfly stage measured, as summary columns.

        Why they belong in the row rather than only in a run folder: a weak stain
        does not fail anything. It yields a segmentation that finds the few
        brightest real objects and fills in noise around them, which looks
        plausible and is wrong. 1_D3_L_Fiber7-2 went that way across all three of
        its sections and was only noticed because one of them happened to find
        zero nucleoli and crash the join. Carrying the numbers into the master
        means a section analysed weeks ago can still be checked.

        Background is recorded but is not the signal -- it was 111 to 112 on every
        section measured, dim and healthy alike. What separates them is the peak
        above it, so peak_over_background is the column to look at.

        Missing file means a section segmented before this existed: the columns
        come back empty rather than wrong, which is the correct degrade.   """
    path = INPUT_DIR / stem / f"{stem}_channels.csv"
    out = {}
    if not path.exists():
        return out
    try:
        table = pd.read_csv(path)
    except Exception as exc:
        print(f"[channel_quality] could not read {path.name}: {exc}")
        return out

    for _, row in table.iterrows():
        channel = str(row.get("channel", "")).lower()
        if not channel:
            continue
        for field in ("background", "p99", "peak", "peak_over_background"):
            if field in row:
                out[f"{channel}_{field}"] = row[field]
    # One flag across both channels, so a dim section is visible without reading
    # four numbers and knowing which matters.
    if "dim" in table.columns:
        out["dim_channel"] = bool(table["dim"].any())
    return out


def provenance(result: dict) -> dict:
    """ Recorded alongside the row. has_mask stays because it changes what the row
        MEANS -- without a mask there is no tortuosity and no local radius, so
        those NaNs are a method difference, not a measurement. """
    out = {"has_mask": result["centerline"] is not None}
    stem = str(result["fiber"][ID_COL].iloc[0]) if ID_COL in result["fiber"] else None
    if stem:
        out.update(channel_quality(stem))
    return out


def run_fiber(stem: str, plots: bool = False, write: bool = True) -> dict:
    """ Analyze one fiber, capture the whole run to its log, write its summary row. """
    if not write:
        return analyze_fiber(stem, plots=plots)

    with run_log(stem, inputs={k: v for k, v in fiber_paths(stem).items() if v}) as log_path:
        result = analyze_fiber(stem, plots=plots)
        write_fiber_tables(stem, result["nuclei"], result["nucleoli"], result["centerline"])
        write_fiber_summary(result["fiber"], result["summary"], provenance(result),
                            file_path=source_image(stem))
    print(f"[run_fiber] log -> {log_path.name}")
    return result


def main():
    parser = argparse.ArgumentParser(description="Run the 3D myonuclei analysis for one fiber.")
    parser.add_argument("--stem", action="append", metavar="STEM",
                        help="section to run, e.g. 18_BL_R_Fiber1-1_01. Repeatable.")
    parser.add_argument("--plots", action="store_true",
                        help="show the histograms and the 3D centerline plot. OFF by "
                             "default -- plt.show() blocks forever without a display.")
    parser.add_argument("--no-write", action="store_true",
                        help="analyze only, do not touch output_data/")
    parser.add_argument("--print-summary", action="store_true",
                        help="print every summary key/value to the terminal")
    args = parser.parse_args()

    if not args.stem:
        parser.error("nothing to run -- pass at least one --stem, e.g. --stem 18_BL_R_Fiber1-1_01")

    # Fail here, before any compute, rather than after the last fiber is analyzed.
    if not args.no_write:
        try:
            check_master_writable()
        except PermissionError as e:
            print(e)
            return 1
        
    # Per-fiber isolation. A 40-fiber batch must not lose fibers 8-40 because
    # fiber 7 hit a units check -- and, worse, must not skip rebuild_master()
    # and leave the workbook disagreeing with per-fiber CSVs already on disk.
    #
    # Exception, NOT BaseException: Ctrl-C has to still abort the whole run.
    failures = []
    for stem in args.stem:
        try:
            result = run_fiber(stem, plots=args.plots, write=not args.no_write)
        except Exception as exc:
            traceback.print_exc()
            failures.append((stem, type(exc).__name__, str(exc)))
            continue

        if args.print_summary:
            for key, value in result["summary"].items():
                print(f"{key}:   {value}")

    # Runs even when fibers failed -- that is the whole point. Still skipped by
    # --no-write, which promises not to touch output_data/ at all.
    if not args.no_write:
        try:
            rebuild_master()
        except PermissionError as e:
            print(e)
            return 3

    if failures:
        print("")
        print(f"{len(failures)} of {len(args.stem)} fiber(s) FAILED:")
        for stem, kind, message in failures:
            print(f"  {stem}: {kind}: {message}")
        return 2

    return 0


if __name__ == "__main__":
    sys.exit(main())
