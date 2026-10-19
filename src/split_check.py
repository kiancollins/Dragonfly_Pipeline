""" Screen a split run for the mistakes an eye test finds, across every section.

    Why this exists. When Fast Split was first checked at erode 20, the summary
    statistics said it was fine -- object count up from 72 to 85, total volume
    conserved to within 0.4%. Looking at the images told a different story: a crumb
    sheared off one nucleus, and a normal-sized nucleus split in half. Both were
    sitting in the data the whole time; the aggregate numbers just could not show
    them. Mapping each split object back to the object it came from found exactly
    the three problems the eye found.

    So this is not a replacement for looking. It is a way to look at the right 3
    objects out of 72, and to do that for all 27 sections instead of one.

    WHAT IT FLAGS, and why each one is a mistake

      crumb            a piece far too small to be a nucleus was cut off. Measured
                       at erode 20: real nuclei in that section ran 250 um3 and up,
                       while both bad splits shed exactly 73 um3. Those crumbs are
                       5.18 um ESD and the pipeline filter cuts at 5.0, so they
                       survive by 0.18 um and end up in the results.

      normal_split     the parent was never big enough to hold two nuclei, so there
                       was nothing to separate. One parent at 0.95x the median was
                       split anyway.

      under_split      an object survived that is still too big to be one nucleus.
                       Not a splitting error as such -- it is the case the splitter
                       MISSED, and worth knowing because these stay visible as size
                       outliers, which is how they can be caught downstream.

    HOW PARENTS ARE MATCHED. There is no label linking a split object to the object
    it came from, so children are matched to the nearest parent centre of mass. That
    is an inference, not a fact, so every group is checked for volume conservation:
    children of one parent should sum to roughly the parent's volume. Groups that do
    not are reported as unreliable rather than quietly trusted.

    Thresholds are fractions of each SECTION's own median object, never absolute
    volumes, so a fiber with larger nuclei is not flagged for being large.
"""

import glob
import os

import numpy as np
import pandas as pd

COM = ["com_x_um", "com_y_um", "com_z_um"]

CRUMB_FRACTION = 0.40      # a child under this much of the median is not a nucleus
NORMAL_PARENT_MAX = 1.30   # a parent under this had no room for a second nucleus
OVERSIZED = 1.60           # an object over this is still too big to be one nucleus
VOLUME_TOLERANCE = 0.05    # how far a parent group may drift before the match is
                           # called unreliable


def match_parents(before, after):
    """ Tie each object in the split run back to the object it came from.

        Nearest centre of mass. Splitting moves a child's centroid away from its
        parent's, but never as far as the next object, so this holds for anything
        short of a dense cluster -- which is exactly where the volume check below
        earns its place.   """
    pc = before[COM].to_numpy(dtype=float)
    out = []
    for _, kid in after.iterrows():
        d = np.linalg.norm(pc - kid[COM].to_numpy(dtype=float), axis=1)
        out.append(int(np.argmin(d)))
    return after.assign(parent_row=out)


def check_section(before_csv, after_csv, stem=None):
    """ Flags for one section. Returns (flags_dataframe, summary_dict). """
    before = pd.read_csv(before_csv)
    after = pd.read_csv(after_csv)
    stem = stem or os.path.basename(after_csv).replace("_nuclei_enriched.csv", "")

    median = float(before["volume_um3"].median())
    kids = match_parents(before, after)

    flags, unreliable = [], 0
    for prow, group in kids.groupby("parent_row"):
        parent_vol = float(before["volume_um3"].iloc[prow])
        child_vols = sorted(group["volume_um3"].tolist(), reverse=True)
        ratio = parent_vol / median

        # Did the pieces actually come from this parent? If they do not add up,
        # the nearest-centroid guess is wrong and these flags cannot be trusted.
        drift = abs(sum(child_vols) - parent_vol) / parent_vol
        reliable = drift <= VOLUME_TOLERANCE or len(child_vols) == 1
        if not reliable:
            unreliable += 1

        if len(child_vols) > 1:
            for v in child_vols:
                if v < CRUMB_FRACTION * median:
                    flags.append({"stem": stem, "issue": "crumb",
                                  "parent_um3": parent_vol, "parent_x_median": ratio,
                                  "piece_um3": v, "piece_x_median": v / median,
                                  "pieces": len(child_vols), "reliable": reliable})
            if ratio < NORMAL_PARENT_MAX:
                flags.append({"stem": stem, "issue": "normal_split",
                              "parent_um3": parent_vol, "parent_x_median": ratio,
                              "piece_um3": min(child_vols),
                              "piece_x_median": min(child_vols) / median,
                              "pieces": len(child_vols), "reliable": reliable})

    # Under-splits are a property of the OUTPUT, not of any parent group.
    med_after = float(after["volume_um3"].median())
    for _, row in after.iterrows():
        if row["volume_um3"] / med_after >= OVERSIZED:
            flags.append({"stem": stem, "issue": "under_split",
                          "parent_um3": np.nan, "parent_x_median": np.nan,
                          "piece_um3": float(row["volume_um3"]),
                          "piece_x_median": float(row["volume_um3"]) / med_after,
                          "pieces": 1, "reliable": True})

    f = pd.DataFrame(flags)
    summary = {
        "stem": stem,
        "before": len(before),
        "after": len(after),
        "split_parents": int((kids.groupby("parent_row").size() > 1).sum()),
        "crumb": int((f["issue"] == "crumb").sum()) if len(f) else 0,
        "normal_split": int((f["issue"] == "normal_split").sum()) if len(f) else 0,
        "under_split": int((f["issue"] == "under_split").sum()) if len(f) else 0,
        "unreliable_groups": unreliable,
    }
    return f, summary


def check_all(before_dir, after_dir):
    """ Every section that exists in both runs. Prints a per-section table and
        returns (all_flags, summary_table).

        Read the summary first. If every section shows a couple of flags, the
        settings travel. If one shows fifteen, that fiber is different and is the
        one to open in Dragonfly.   """
    rows, frames = [], []
    for path in sorted(glob.glob(os.path.join(after_dir, "*", "*_nuclei_enriched.csv"))):
        stem = os.path.basename(path).replace("_nuclei_enriched.csv", "")
        before = os.path.join(before_dir, stem, "%s_nuclei_enriched.csv" % stem)
        if not os.path.exists(before):
            continue
        f, s = check_section(before, path, stem)
        rows.append(s)
        if len(f):
            frames.append(f)

    summary = pd.DataFrame(rows)
    flags = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    if summary.empty:
        print("no section appears in both runs")
        return flags, summary

    print("%-24s %7s %7s %7s %7s %7s %7s %6s"
          % ("section", "before", "after", "split", "crumb", "normal", "under", "bad?"))
    print("-" * 82)
    for _, r in summary.iterrows():
        print("%-24s %7d %7d %7d %7d %7d %7d %6d"
              % (r["stem"], r["before"], r["after"], r["split_parents"],
                 r["crumb"], r["normal_split"], r["under_split"],
                 r["unreliable_groups"]))
    print("-" * 82)
    print("%-24s %7d %7d %7d %7d %7d %7d %6d"
          % ("TOTAL", summary["before"].sum(), summary["after"].sum(),
             summary["split_parents"].sum(), summary["crumb"].sum(),
             summary["normal_split"].sum(), summary["under_split"].sum(),
             summary["unreliable_groups"].sum()))
    print()
    print("crumb  = a piece too small to be a nucleus was cut off")
    print("normal = a parent with no room for two nuclei was split anyway")
    print("under  = an object survived that is still too big to be one nucleus")
    print("bad?   = parent groups whose volumes do not add up, so the matching")
    print("         is a guess and those rows should not be trusted")
    return flags, summary


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    ROOT = Path(__file__).parent.parent / "Dragonfly Analysis"

    ap = argparse.ArgumentParser(
        description="Screen a split run against the run it should be compared to.")
    ap.add_argument("--after", default="fast-split-output-data",
                    help="the output folder of the run being checked "
                         "(default: fast-split-output-data)")
    ap.add_argument("--before", default="output_data",
                    help="the output folder to compare against, normally the "
                         "connected-components results (default: output_data)")
    ap.add_argument("--flags", metavar="CSV",
                    help="also write every flagged object to this file, so the "
                         "list can be worked through one by one in Dragonfly")
    args = ap.parse_args()

    flags, summary = check_all(str(ROOT / args.before / "per_section"),
                               str(ROOT / args.after / "per_section"))
    if args.flags and len(flags):
        flags.to_csv(args.flags, index=False)
        print("\n%d flagged object(s) -> %s" % (len(flags), args.flags))
