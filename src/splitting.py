""" Separating touching nuclei, worked out OFF-LINE on an exported mask.

    The problem. Connected components fuses nuclei that share a voxel, so a handful
    of objects per section are really two or more nuclei counted as one. That
    undercounts, and it drags the centre of mass, which feeds the fiber axis, the
    radial distance and the nucleus-nucleolus join.

    Why the obvious fix fails. Seeding a watershed from local maxima of a distance
    map needs a minimum SPACING between seeds. A long nucleus's distance map is a
    RIDGE, so several maxima land along it and one nucleus is cut in half. Two
    touching nuclei sitting close together have peaks nearer to each other than that
    ridge is long, so raising the spacing to protect the long nucleus merges the
    pair. The two quantities overlap and no threshold separates them. That is
    Dragonfly's computeAdaptiveWatershed, and it is also anisotropy-blind: its
    one-voxel spacing means 0.1615 um across but 0.4 um in depth.

    What this uses instead. The DEPTH of the valley between two peaks, not their
    spacing. For two touching nuclei the distance map dips at the neck, and the dip
    is about the nucleus radius minus the neck radius -- a shape quantity that does
    not care how far apart the centres are. Along a single long nucleus the map is a
    plateau, so there is no valley and nothing to cut. h-maxima keys on exactly that
    depth, in micrometers.

    Nothing here touches the pipeline. It reads the mask that phase_mask exports and
    prints tables. Wire a setting in only once it has been checked against nuclei
    separated by hand.
"""

import numpy as np
from scipy import ndimage
from scipy.spatial import ConvexHull
from skimage.morphology import h_maxima
from skimage.segmentation import watershed

from loading import read_raw_header

# Mirrors df_segmentation_tools.NUCLEI_DEBRIS_UM3 and the floor_um that
# df_segmentation_tools.objects passes for nuclei. Kept here so a sweep reports the
# same object counts the pipeline would.
NUCLEI_DEBRIS_UM3 = 41.8
ESD_FLOOR_UM = 5.0

# Measured on 1_BL_R_Fiber1-1_01 (2026-10-07), 82 objects, which is the object set
# the pipeline itself produced on that section.
#
# h alone over-splits: at sigma 0 it cut 15 objects at h=1.0 and still 6 at h=2.5,
# and median solidity FELL every time, meaning it was cutting good nuclei. Adding
# smoothing fixed it, because the spurious maxima it removes are the ones sitting
# along the ridge of a long nucleus. At h=1.0 with sigma 0.3 it cuts exactly 3,
# median solidity RISES 0.843 -> 0.847, median ESD barely moves 8.81 -> 8.77, and
# max ESD drops 13.98 -> 12.82. sigma 0.6 gives the same three cuts, so this sits
# on a plateau rather than a knife edge.
SPLIT_H_UM = 1.0
SPLIT_SIGMA_UM = 0.3


# ------------------------------------------------------------------ loading --

def load_nuclei_mask(dat_path: str) -> tuple[np.ndarray, tuple[float, float, float]]:
    """ Reads the nuclei mask phase_mask exports, at FULL resolution.

        Deliberately not load_fiber_mask, which downsamples to 0.8 um near-cubic
        voxels and keeps only the largest connected component. Both are right for
        the fiber and wrong here: shape work needs the real voxels, and every
        object matters, not the biggest one.

        Returns:
            mask        3D bool array, shape (nz, ny, nx), True inside a nucleus
            spacing_xyz (sx, sy, sz) voxel size in um, straight from the header """

    shape, spacing_xyz, dtype = read_raw_header(dat_path)
    raw_path = str(dat_path)[:-4] + ".raw"
    vol = np.memmap(raw_path, dtype=dtype, mode="r", shape=shape)
    return np.asarray(vol) > 0, spacing_xyz


def voxel_volume_um3(spacing_xyz) -> float:
    sx, sy, sz = spacing_xyz
    return sx * sy * sz


def _sampling_zyx(spacing_xyz):
    """ ndimage wants per-axis spacing in ARRAY order (z, y, x); headers give
        (x, y, z). Getting this backwards silently makes the distance map wrong by
        2.5x on this acquisition. """
    sx, sy, sz = spacing_xyz
    return (sz, sy, sx)


# ------------------------------------------------------------------- shape ---

def esd_um(volume_um3: float) -> float:
    """ Equivalent spherical diameter: the diameter of a sphere of that volume.
        The same quantity the pipeline filters nuclei on at 5 um. """
    return (6.0 * volume_um3 / np.pi) ** (1.0 / 3.0)


def _surface_points_um(sub: np.ndarray, spacing_xyz) -> np.ndarray:
    """ The CORNERS of the object's surface voxels, in um.

        Two choices here that both matter.

        Only surface voxels: the convex hull of a solid equals the hull of its
        surface, so dropping the interior is exact rather than an approximation, and
        it turns tens of thousands of points into a few thousand.

        Corners, not centres: a voxel is a box, not a point. Hulling the centres
        stops half a voxel short on every side while the volume counts whole voxels,
        so solidity comes out ABOVE 1 -- measured at 1.046 on a convex test capsule.
        Hulling all eight corners makes the hull contain the voxel solid, so
        solidity is bounded by 1 and a threshold on it means something. """
    eroded = ndimage.binary_erosion(sub, border_value=0)
    zz, yy, xx = np.nonzero(sub & ~eroded)
    sx, sy, sz = spacing_xyz

    # +-half a voxel on each axis: 8 corners per surface voxel
    dx, dy, dz = sx / 2.0, sy / 2.0, sz / 2.0
    pts = []
    for ox in (-dx, dx):
        for oy in (-dy, dy):
            for oz in (-dz, dz):
                pts.append(np.column_stack((xx * sx + ox, yy * sy + oy, zz * sz + oz)))
    return np.vstack(pts)


def solidity(sub: np.ndarray, spacing_xyz) -> float:
    """ Object volume over the volume of its convex hull.

        This is the shape cue that separates the two cases the distance map cannot.
        A single nucleus is close to convex however LONG it is, so solidity stays
        high. Two fused nuclei have a waist that the hull bridges over, so solidity
        drops. It is scale-free and elongation-blind, which is exactly the property
        a spacing threshold lacks.

        Returns nan when the hull is degenerate (a flat or tiny object). """
    pts = _surface_points_um(sub, spacing_xyz)
    if len(pts) < 4:
        return float("nan")
    try:
        hull = ConvexHull(pts)
    except Exception:
        return float("nan")
    if hull.volume <= 0:
        return float("nan")
    return float(sub.sum() * voxel_volume_um3(spacing_xyz) / hull.volume)


def elongation(sub: np.ndarray, spacing_xyz) -> float:
    """ Longest principal axis over the shortest, from the inertia tensor.

        Reported so a sweep can be read honestly: if a setting raises the object
        count while elongation collapses towards 1, it is cutting long nuclei into
        round pieces rather than separating fused ones. """
    zz, yy, xx = np.nonzero(sub)
    if len(zz) < 4:
        return float("nan")
    sx, sy, sz = spacing_xyz
    pts = np.column_stack((xx * sx, yy * sy, zz * sz)).astype(np.float64)
    pts -= pts.mean(axis=0)
    eig = np.linalg.eigvalsh(np.cov(pts, rowvar=False))
    eig = np.clip(eig, 0.0, None)
    if eig[0] <= 0:
        return float("nan")
    return float(np.sqrt(eig[-1] / eig[0]))


def describe(labels: np.ndarray, spacing_xyz, with_shape: bool = True) -> list:
    """ One row per labelled object: volume, ESD, and optionally solidity and
        elongation. Works on each object's bounding box, never the whole volume. """
    vv = voxel_volume_um3(spacing_xyz)
    rows = []
    for i, sl in enumerate(ndimage.find_objects(labels), start=1):
        if sl is None:
            continue
        sub = labels[sl] == i
        count = int(sub.sum())
        if count == 0:
            continue
        vol = count * vv
        row = {"label": i, "voxels": count, "volume_um3": vol, "esd_um": esd_um(vol)}
        if with_shape:
            row["solidity"] = solidity(sub, spacing_xyz)
            row["elongation"] = elongation(sub, spacing_xyz)
        rows.append(row)
    return rows


# --------------------------------------------------------------- separating --

def connected_components(mask: np.ndarray):
    """ What the pipeline does today. ndimage's default structure is 6-connected in
        3D, matching remove_islands(as26connected=False). """
    return ndimage.label(mask)


def split_by_depth(mask: np.ndarray, spacing_xyz, h_um: float, sigma_um: float = 0.0,
                   min_volume_um3: float = NUCLEI_DEBRIS_UM3):
    """ Connected components, then cut each object wherever the distance map has a
        valley at least h_um deep.

        h_um      how deep the waist must be before it counts as two nuclei. This
                  is the whole parameter. Large h splits only deep necks.
        sigma_um  smoothing of the distance map before seeding. Its job is to flatten
                  noise on the ridge of a LONG nucleus so small h stays safe there.

        Returns (labels, n_objects_that_were_cut). """

    labels, n = connected_components(mask)
    if n == 0:
        return labels, 0

    sampling = _sampling_zyx(spacing_xyz)
    vv = voxel_volume_um3(spacing_xyz)
    sigma_vox = None
    if sigma_um:
        sz_, sy_, sx_ = sampling
        sigma_vox = (sigma_um / sz_, sigma_um / sy_, sigma_um / sx_)

    out = np.zeros_like(labels)
    next_label = 1
    n_cut = 0

    for i, sl in enumerate(ndimage.find_objects(labels), start=1):
        if sl is None:
            continue
        sub = labels[sl] == i
        if not sub.any():
            continue

        edt = ndimage.distance_transform_edt(sub, sampling=sampling)
        if sigma_vox:
            edt = ndimage.gaussian_filter(edt, sigma_vox)

        markers, n_seeds = ndimage.label(h_maxima(edt, h_um))
        if n_seeds <= 1:
            out[sl][sub] = next_label          # untouched
            next_label += 1
            continue

        pieces = watershed(-edt, markers, mask=sub)

        # A cut that leaves a crumb is not a real separation, it is a nibble off the
        # edge. Drop pieces under the debris floor and, if only one piece survives,
        # keep the object whole rather than shrinking it.
        keep = [k for k in range(1, n_seeds + 1)
                if int((pieces == k).sum()) * vv >= min_volume_um3]
        if len(keep) <= 1:
            out[sl][sub] = next_label
            next_label += 1
            continue

        n_cut += 1
        for k in keep:
            piece = pieces == k
            out[sl][piece] = next_label
            next_label += 1

    return out, n_cut


# ------------------------------------------------------------------ suspects --

def suspects(rows: list, solidity_max: float = 0.78,
             volume_ratio_min: float = 1.6) -> list:
    """ Which objects are even candidates for splitting.

        Only a handful per section are wrong, so a method applied to every object
        risks breaking the ones that are already right. Two independent cues:
        a waist (low solidity) and an object far bigger than a typical nucleus.

        volume_ratio is against the MEDIAN object volume in this section, which is a
        single nucleus by construction when most objects are correct.

        Both thresholds are MEASURED, not assumed. On 1_BL_R_Fiber1-1_01 the volume
        cue flagged labels 29, 70 and 71, and the depth method independently cut
        exactly those three and nothing else. Their volumes split 322+308, 1102+330
        and 360+358 um3 against a section median of 358, so two of the three came
        apart as near-equal halves of one nucleus each.

        On solidity, 0.92 was wrong: it came from a smooth synthetic sphere and
        flagged all 82 objects. Real nuclei are rough, with a median of 0.844. The
        three cut objects read 0.646, 0.684 and 0.748 against a 10th percentile of
        0.779 for the rest, hence 0.78. Treat it as the weaker cue: one uncut object
        sits at 0.580, so solidity alone gives false positives. Volume is the cue
        that matched the user's own count of two to six per section. """
    vols = [r["volume_um3"] for r in rows]
    if not vols:
        return []
    median_vol = float(np.median(vols))
    flagged = []
    for r in rows:
        ratio = r["volume_um3"] / median_vol if median_vol else float("nan")
        sol = r.get("solidity", float("nan"))
        why = []
        if sol == sol and sol < solidity_max:
            why.append("waist")
        if ratio >= volume_ratio_min:
            why.append("oversized")
        if why:
            flagged.append(dict(r, volume_ratio=ratio, why="+".join(why)))
    return flagged


# -------------------------------------------------------------------- sweep --

def _summary(rows: list, n_cut: int = 0) -> dict:
    esds = [r["esd_um"] for r in rows]
    kept = [e for e in esds if e >= ESD_FLOOR_UM]
    sols = [r["solidity"] for r in rows if r.get("solidity") == r.get("solidity")]
    elos = [r["elongation"] for r in rows if r.get("elongation") == r.get("elongation")]
    return {"objects": len(rows),
            "kept": len(kept),
            "median_esd": float(np.median(esds)) if esds else float("nan"),
            "max_esd": float(np.max(esds)) if esds else float("nan"),
            "median_solidity": float(np.median(sols)) if sols else float("nan"),
            "median_elongation": float(np.median(elos)) if elos else float("nan"),
            "cut": n_cut}


def sweep(dat_path: str, h_values=(0.4, 0.6, 0.8, 1.0, 1.5, 2.0),
          sigma_values=(0.0, 0.3, 0.6), min_volume_um3: float = NUCLEI_DEBRIS_UM3):
    """ Compare connected components against h-maxima over a grid of depth and
        smoothing, on one exported mask, and print the result.

        How to read it. A setting that GAINS objects while the median ESD and the
        median elongation HOLD is separating real nuclei. One that gains objects
        while the median falls is cutting single nuclei into pieces. Median solidity
        should RISE when fused pairs are correctly separated, because the waist that
        depressed it is gone. """

    mask, spacing = load_nuclei_mask(dat_path)
    vv = voxel_volume_um3(spacing)
    print("mask %s  voxel %.4f x %.4f x %.4f um  (%.6f um3)"
          % ("x".join(str(d) for d in mask.shape),
             spacing[0], spacing[1], spacing[2], vv))

    base_labels, n_base = connected_components(mask)
    base_rows = [r for r in describe(base_labels, spacing)
                 if r["volume_um3"] >= min_volume_um3]
    results = [("connected components", _summary(base_rows))]

    for sigma in sigma_values:
        for h in h_values:
            labels, n_cut = split_by_depth(mask, spacing, h, sigma, min_volume_um3)
            rows = [r for r in describe(labels, spacing)
                    if r["volume_um3"] >= min_volume_um3]
            results.append(("h=%.2f um sigma=%.2f" % (h, sigma), _summary(rows, n_cut)))

    head = ("%-28s %8s %8s %11s %9s %9s %11s %6s"
            % ("method", "objects", ">=5um", "median ESD", "max ESD", "solidity",
               "elongation", "cut"))
    print("\n" + head)
    print("-" * len(head))
    for name, s in results:
        print("%-28s %8d %8d %11.2f %9.2f %9.3f %11.2f %6d"
              % (name, s["objects"], s["kept"], s["median_esd"], s["max_esd"],
                 s["median_solidity"], s["median_elongation"], s["cut"]))

    flagged = suspects(base_rows)
    both = [r for r in flagged if r["why"] == "waist+oversized"]
    print("\n%d of %d objects trip at least one cue, and %d trip BOTH."
          % (len(flagged), len(base_rows), len(both)))
    print("Both is the set worth acting on. A low solidity on its own is often just a")
    print("rough single nucleus: most waist-only objects below are at or under the")
    print("median volume, so there is no second nucleus in them to separate.")
    if flagged:
        print("%-7s %11s %9s %9s %11s  %s"
              % ("label", "volume um3", "ESD um", "solidity", "x median", "why"))
        for r in sorted(flagged, key=lambda r: r["volume_ratio"], reverse=True):
            print("%-7d %11.1f %9.2f %9.3f %11.2f  %s"
                  % (r["label"], r["volume_um3"], r["esd_um"], r["solidity"],
                     r["volume_ratio"], r["why"]))
    print("\nthese are the objects to look at in Dragonfly. A setting is right when it")
    print("cuts THESE and leaves the rest alone, not when the total count looks good.")
    return results


if __name__ == "__main__":
    import sys
    import argparse
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).parent))

    ap = argparse.ArgumentParser(
        description="Try ways of separating touching nuclei on an exported mask.")
    ap.add_argument("dat_path", help="path to nuclei_<stem>_raw.dat")
    ap.add_argument("--h", type=float, nargs="+",
                    default=[0.4, 0.6, 0.8, 1.0, 1.5, 2.0],
                    help="valley depths to try, in um")
    ap.add_argument("--sigma", type=float, nargs="+", default=[0.0, 0.3, 0.6],
                    help="distance-map smoothing to try, in um")
    args = ap.parse_args()
    sweep(args.dat_path, tuple(args.h), tuple(args.sigma))
