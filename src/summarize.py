from loading import *
from filtering import *
from constructing import *

import pandas as pd
import numpy as np

# Final data analysis/summary functions
#
# Two levels:
#   summarize_data     one row per imaged SECTION (18_BL_R_Fiber1-1_01), written to
#                      output_data/per_section/<stem>/<stem>_summary.csv
#   combine_sections   pools one fiber's section rows into the ONE row per fiber
#                      that goes into the master spreadsheet
# Both emit columns in the master's order (documents/master_key.csv). A
# section row adds its detail columns (counts, medians, SDs, geometry) right after
# the master column they belong with.

NN_FRACTIONS = ("elongated", "intermediate", "spherical",
                "parallel", "im_orientation", "perpendicular")


def summarize_data(fiber: pd.DataFrame, nuclei: pd.DataFrame, nucleoli: pd.DataFrame = None,
                   centerline: pd.DataFrame = None) -> dict:
    """ Roll every per-object measurement up into one row for this section.

        fiber, nuclei, nucleoli   the enriched tables. nucleoli is optional --
                                  18-6 has no nucleoli export and none is coming.
        centerline                derive_local_axes output. Adds length, diameter,
                                  tortuosity, and everything per mm.

        Every key is always present, NaN when this section cannot supply it, so all
        section rows share one set of columns. Keep the #_ counts: combine_sections
        pools sections from the counts, not from the percentages.

        Counts and percentages read the shape_class / orientation_class columns
        rather than re-thresholding the raw angles, so this row can never
        disagree with the per-nucleus table.
    """
    n = len(nuclei)
    pct = lambda count, total=n: float(count) / total * 100 if total else np.nan

    fiber_volume = float(fiber["volume_um3"].iloc[0])
    fiber_area = float(fiber["surface_area_um2"].iloc[0])
    length = float(centerline["arc_um"].iloc[-1]) if centerline is not None else np.nan
    per_mm = lambda count: float(count) / (length / 1000) if length else np.nan

    n_central = int(nuclei["is_central"].sum())
    n_peripheral = n - n_central

    has_nucleoli = nucleoli is not None and "n_nucleoli" in nuclei.columns
    if has_nucleoli:
        linked = nucleoli[nucleoli["parent_nucleus_label"].notna()]
        # A nucleolus inside no nucleus is EXCLUDED: probably not working as a
        # nucleolus (possibly a satellite cell), and it drops stray specks too.
        # n_nucleoli counts only the kept ones; every nucleolus metric uses those.
        n_nucleoli = len(linked)
        n_excluded = len(nucleoli) - len(linked)
        n_with = int((nuclei["n_nucleoli"] > 0).sum())
        # per nucleus: total volume of the nucleoli inside it, NaN when it has none
        nucleolar_volume = nuclei["label"].map(linked.groupby("parent_nucleus_label")["volume_um3"].sum())
        volume_ratio = (nucleolar_volume / nuclei["volume_um3"]).dropna()
    else:
        linked, n_nucleoli, n_excluded, n_with = None, np.nan, np.nan, np.nan
        volume_ratio = pd.Series(dtype=float)

    # An object flagged as two nuclei fused. Counted but NOT removed: n_nuclei
    # still includes it, and so does every average. The column is here so a fiber
    # with a lot of them can be spotted, and so the counts can be pooled upward.
    n_failed = int(nuclei["failed_split"].sum()) if "failed_split" in nuclei.columns else np.nan

    # Nuclei and nucleoli -----------------------------------------------
    result = {"nuclei_per_mm": per_mm(n),
              "n_nuclei": n}
    result["#_failed_split"] = n_failed
    result["%_failed_split"] = pct(n_failed) if n_failed == n_failed else np.nan

    # Averaged over nuclei that HAVE at least one nucleolus, not over every
    # nucleus. Including the empty ones made this a blend of two different
    # questions -- how many nucleoli a nucleus carries, and how often a nucleus
    # carries any -- and the second one is already reported on its own as
    # %_nuclei_with_nucleoli. n_with can be 0 on a section whose nucleolin stain
    # failed (1_D3_L_Fiber7-2), so it is guarded rather than divided by.
    result["mean_nucleoli_per_nucleus"] = (
        float(nuclei.loc[nuclei["n_nucleoli"] > 0, "n_nucleoli"].mean())
        if has_nucleoli and n_with else np.nan)
    result["n_nucleoli"] = n_nucleoli
    result["%_nuclei_with_nucleoli"] = pct(n_with) if has_nucleoli else np.nan
    result["#_nuclei_with_nucleoli"] = n_with
    result["%_excluded_nucleoli"] = pct(n_excluded, len(nucleoli)) if has_nucleoli else np.nan
    result["#_excluded_nucleoli"] = n_excluded

    result["%_Peripheral"] = pct(n_peripheral)
    result["#_Peripheral"] = n_peripheral
    result["%_Central"] = pct(n_central)
    result["#_Central"] = n_central
    result["mean_peripheral"] = float(nuclei["peripheral_fraction"].mean())
    result["median_peripheral"] = float(nuclei["peripheral_fraction"].median())
    result["SD_peripheral"] = float(nuclei["peripheral_fraction"].std())

    result["mean_nuclei_volume_um3"] = float(nuclei["volume_um3"].mean())
    result["median_nuclei_volume_um3"] = float(nuclei["volume_um3"].median())
    result["SD_nuclei_volume_um3"] = float(nuclei["volume_um3"].std())
    result["mean_nucleolus_volume_um3"] = (float(linked["volume_um3"].mean())
                                           if has_nucleoli and len(linked) else np.nan)
    result["mean_nucleolus_nucleus_volume_ratio"] = (float(volume_ratio.mean())
                                                     if len(volume_ratio) else np.nan)

    # Fiber -------------------------------------------------------------
    result["fiber_volume_um3"] = fiber_volume
    result["fiber_surface_area_um2"] = fiber_area
    if centerline is not None:
        # first and last slabs sit where the fiber leaves the imaged volume, so
        # their radius reads low -- drop them
        interior = centerline["radius_um"].iloc[1:-1]
        P = centerline[["x_um", "y_um", "z_um"]].to_numpy()
        chord = float(np.linalg.norm(P[-1] - P[0]))
        diameters = 2 * interior
        result["mean_fiber_diameter_um"] = float(diameters.mean())
        # min / max / SD stay in the section rows (per_section, per_fiber files);
        # combine_sections does not read them, so the master keeps only the mean
        result["min_fiber_diameter_um"] = float(diameters.min())
        result["max_fiber_diameter_um"] = float(diameters.max())
        result["SD_fiber_diameter_um"] = float(diameters.std())
        result["fiber_length_um"] = length
        result["fiber_chord_length_um"] = chord
        result["fiber_tortuosity"] = length / chord if chord else np.nan
        result["median_local_radius_um"] = float(interior.median())
    else:
        for key in ("mean_fiber_diameter_um", "min_fiber_diameter_um", "max_fiber_diameter_um",
                    "SD_fiber_diameter_um", "fiber_length_um", "fiber_chord_length_um",
                    "fiber_tortuosity", "median_local_radius_um"):
            result[key] = np.nan
    result["nuclei_volume_fraction"] = float(nuclei["volume_um3"].sum() / fiber_volume)
    result["domain_volume_um3"] = fiber_volume / n if n else np.nan
    result["surface_domain_um2"] = fiber_area / n_peripheral if n_peripheral else np.nan

    # Shape: sphericity, then feret_min/feret_max and its classes ----------
    for column, name in (("sphericity", "nuclei_sphericity"), ("feret_ratio", "feret_ratio")):
        result[f"mean_{name}"] = float(nuclei[column].mean())
        result[f"median_{name}"] = float(nuclei[column].median())
        result[f"SD_{name}"] = float(nuclei[column].std())
    for cls in ("Elongated", "Intermediate", "Spherical"):
        c = int((nuclei["shape_class"] == cls).sum())
        result[f"%_{cls}"] = pct(c)
        result[f"#_{cls}"] = c

    # Orientation: angle to the local fiber axis ---------------------------
    for cls in ("Parallel", "IM_Orientation", "Perpendicular"):
        c = int((nuclei["orientation_class"] == cls).sum())
        result[f"%_{cls}"] = pct(c)
        result[f"#_{cls}"] = c
    result["mean_angle"] = float(nuclei["angle_to_fiber_deg"].mean())
    result["median_angle"] = float(nuclei["angle_to_fiber_deg"].median())
    result["SD_angle"] = float(nuclei["angle_to_fiber_deg"].std())

    # Neighbour context: section-level means of the per-nucleus NN columns --
    for k in (3, 5):
        result[f"Mean_NN{k}_dist_um"] = float(nuclei[f"nn{k}_mean_dist_um"].mean())
        result[f"SD_NN{k}_dist_um"] = float(nuclei[f"nn{k}_mean_dist_um"].std())
        for frac in NN_FRACTIONS:
            result[f"Mean_NN{k}_frac_{frac}"] = float(nuclei[f"nn{k}_frac_{frac}"].mean())
        result[f"Mean_NN{k}_ratio"] = float(nuclei[f"nn{k}_mean_ratio"].mean())
        result[f"Mean_NN{k}_angle_deg"] = float(nuclei[f"nn{k}_mean_angle_deg"].mean())

    # Clustering. NOTE: the cluster count depends on eps and min_samples. ---
    lab = nuclei["cluster"]
    n_clusters = int(lab[lab != -1].nunique())
    n_noise = int((lab == -1).sum())
    sizes = lab[lab != -1].value_counts()
    result["clusters_per_mm"] = per_mm(n_clusters)
    result["Cluster#"] = n_clusters
    result["%_Noise"] = pct(n_noise)
    result["#_Noise"] = n_noise
    result["largest_cluster_n"] = int(sizes.iloc[0]) if len(sizes) else 0

    return result


def combine_sections(sections: pd.DataFrame) -> dict:
    """ Pool one fiber's section rows (its summary CSVs) into the fiber's master row.

        Sections are separate, non-overlapping parts of one fiber, so this is not a
        plain average of rows -- that would let a 25-nucleus section count as much
        as an 81-nucleus one. Instead:
            counts, lengths, volumes, areas   added up
            percentages and per-mm values     recomputed from those totals
            means over nuclei                 weighted by each section's n_nuclei
            means over nucleoli               weighted by nucleoli inside a nucleus
            nucleolus/nucleus volume ratio    weighted by nuclei with nucleoli
            mean fiber diameter               weighted by section length
            largest_cluster_n                 the largest in any section

        A value any section is missing (no mask, no nucleoli export, a summary
        written before that column existed) makes the fiber's value NaN, never a
        total over only some of its sections.

        Columns come out in master order -- this dict's order IS the master's. """

    def column(name):
        return sections[name] if name in sections else pd.Series(np.nan, index=sections.index)

    def total(name):
        values = column(name)
        return float(values.sum()) if values.notna().all() else np.nan

    def per(numerator, denominator, scale=1.0):
        return numerator / denominator * scale if denominator else np.nan

    def weighted(name, weights):
        values = column(name)
        if weights.isna().any():
            return np.nan
        use = weights > 0
        if not use.any() or values[use].isna().any():
            return np.nan
        return float((values[use] * weights[use]).sum() / weights[use].sum())

    n = total("n_nuclei")
    length_mm = total("fiber_length_um") / 1000
    n_peripheral = total("#_Peripheral")
    nuclei_w = column("n_nuclei")
    linked_w = column("n_nucleoli")          # already only nucleoli inside a nucleus

    first = sections.iloc[0]
    row = {c: first.get(c) for c in META_COLS if c != "section"}
    row["n_sections"] = len(sections)

    # Nuclei and nucleoli -----------------------------------------------
    row["nuclei_per_mm"] = per(n, length_mm)
    # Added up, like any other count. total() is NaN if ANY section lacks the
    # column, so a fiber with one summary written before failed_split existed
    # reads blank rather than under-reporting -- re-run the analysis to fill it.
    row["#_failed_split"] = total("#_failed_split")
    row["%_failed_split"] = per(total("#_failed_split"), n, 100)
    # Weighted by the nuclei the section's mean was actually taken over, which is
    # now the ones WITH a nucleolus, not all of them. Using n_nuclei here would
    # over-weight a section where few nuclei had any. weighted() drops zero-weight
    # sections, so a section with no nucleoli falls out instead of poisoning the row.
    row["mean_nucleoli_per_nucleus"] = weighted("mean_nucleoli_per_nucleus",
                                                column("#_nuclei_with_nucleoli"))
    row["%_nuclei_with_nucleoli"] = per(total("#_nuclei_with_nucleoli"), n, 100)
    # excluded / ALL nucleoli found -- n_nucleoli holds only the kept ones
    row["%_excluded_nucleoli"] = per(total("#_excluded_nucleoli"),
                                     total("n_nucleoli") + total("#_excluded_nucleoli"), 100)
    row["%_Peripheral"] = per(n_peripheral, n, 100)
    row["%_Central"] = per(total("#_Central"), n, 100)
    row["mean_nuclei_volume_um3"] = weighted("mean_nuclei_volume_um3", nuclei_w)
    row["mean_nucleolus_volume_um3"] = weighted("mean_nucleolus_volume_um3", linked_w)
    row["mean_nucleolus_nucleus_volume_ratio"] = weighted("mean_nucleolus_nucleus_volume_ratio",
                                                          column("#_nuclei_with_nucleoli"))

    # Fiber -------------------------------------------------------------
    fiber_volume = total("fiber_volume_um3")
    fiber_area = total("fiber_surface_area_um2")
    row["fiber_volume_um3"] = fiber_volume
    row["fiber_surface_area_um2"] = fiber_area
    row["mean_fiber_diameter_um"] = weighted("mean_fiber_diameter_um", column("fiber_length_um"))
    row["nuclei_volume_fraction"] = per(row["mean_nuclei_volume_um3"] * n, fiber_volume)
    row["domain_volume_um3"] = per(fiber_volume, n)
    row["surface_domain_um2"] = per(fiber_area, n_peripheral)

    # Shape and orientation -----------------------------------------------
    row["mean_nuclei_sphericity"] = weighted("mean_nuclei_sphericity", nuclei_w)
    row["mean_feret_ratio"] = weighted("mean_feret_ratio", nuclei_w)
    for cls in ("Elongated", "Intermediate", "Spherical",
                "Parallel", "IM_Orientation", "Perpendicular"):
        row[f"%_{cls}"] = per(total(f"#_{cls}"), n, 100)

    # Neighbour context -----------------------------------------------------
    for k in (3, 5):
        row[f"Mean_NN{k}_dist_um"] = weighted(f"Mean_NN{k}_dist_um", nuclei_w)
        for frac in NN_FRACTIONS:
            row[f"Mean_NN{k}_frac_{frac}"] = weighted(f"Mean_NN{k}_frac_{frac}", nuclei_w)

    # Clustering --------------------------------------------------------------
    row["clusters_per_mm"] = per(total("Cluster#"), length_mm)
    row["%_Noise"] = per(total("#_Noise"), n, 100)
    largest = column("largest_cluster_n")
    row["largest_cluster_n"] = int(largest.max()) if largest.notna().all() else np.nan

    paths = column("file_path").dropna().astype(str)
    runs = column("run_utc").dropna().astype(str)
    row["file_path"] = "; ".join(paths) if len(paths) else None
    row["run_utc"] = runs.max() if len(runs) else None
    return row
