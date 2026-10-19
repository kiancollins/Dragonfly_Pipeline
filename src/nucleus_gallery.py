""" Render every nucleus in a section as a small picture, outside Dragonfly.

    Why this exists: judging whether a shape threshold is in the right place means
    LOOKING at nuclei either side of it, and Dragonfly's 3D view is not always
    available. This reads the exported nuclei mask and draws each nucleus directly,
    so the check needs nothing but Python.

    Each nucleus is rotated onto its own principal axes before being drawn. That
    matters: a nucleus lies at an arbitrary angle in the volume, so an axis-aligned
    view of it shows a foreshortened shape rather than its real proportions. After
    rotation the three views are length by width, length by thickness, and width by
    thickness, which is exactly what the feret ratio is about.

    Every panel is drawn at the same micrometers-per-pixel scale, so sizes are
    comparable across the sheet.
"""

import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")                      # write files, never open a window
import matplotlib.pyplot as plt

from loading import read_raw_header

NUCLEI_DEBRIS_UM3 = 41.8                   # mirrors the Dragonfly-side floor
ESD_FLOOR_UM = 5.0                         # mirrors the Python-side filter


def load_mask(dat_path):
    """ The nuclei mask at full resolution, with its voxel spacing in um. """
    shape, spacing_xyz, dtype = read_raw_header(dat_path)
    raw = str(dat_path)[:-4] + ".raw"
    return np.asarray(np.memmap(raw, dtype=dtype, mode="r", shape=shape)) > 0, spacing_xyz


def principal_views(sub, spacing_xyz, pad_um=1.0, um_per_px=0.25):
    """ Three orthogonal projections of one nucleus, taken along its OWN axes.

        Returns (long-by-wide, long-by-thick, wide-by-thick) as boolean images, all
        at the same um_per_px so panels are comparable.   """
    sx, sy, sz = spacing_xyz
    zz, yy, xx = np.nonzero(sub)
    pts = np.column_stack((xx * sx, yy * sy, zz * sz)).astype(np.float64)
    pts -= pts.mean(axis=0)

    # columns of V are the principal axes, longest first
    _, _, vt = np.linalg.svd(pts, full_matrices=False)
    rot = pts @ vt.T                        # axis 0 = longest, 2 = shortest

    views = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        u, v = rot[:, a], rot[:, b]
        lo_u, hi_u = u.min() - pad_um, u.max() + pad_um
        lo_v, hi_v = v.min() - pad_um, v.max() + pad_um
        nu = max(2, int(np.ceil((hi_u - lo_u) / um_per_px)))
        nv = max(2, int(np.ceil((hi_v - lo_v) / um_per_px)))
        img = np.zeros((nv, nu), dtype=bool)
        iu = np.clip(((u - lo_u) / um_per_px).astype(int), 0, nu - 1)
        iv = np.clip(((v - lo_v) / um_per_px).astype(int), 0, nv - 1)
        img[iv, iu] = True
        views.append(img)
    return views


def match_to_csv(labels, spacing_xyz, table):
    """ Tie each labelled blob in the mask to its row in the enriched CSV.

        The mask is exported BEFORE island removal, so it holds more blobs than the
        CSV does. Matching is by nearest centre of mass, and a blob with no row
        within 2 um is dropped rather than guessed at.   """
    sx, sy, sz = spacing_xyz
    coms = ndimage.center_of_mass(labels > 0, labels,
                                  range(1, labels.max() + 1))
    want = table[["com_x_um", "com_y_um", "com_z_um"]].to_numpy(dtype=float)

    pairs = []
    for i, (cz, cy, cx) in enumerate(coms, start=1):
        if np.isnan(cz):
            continue
        here = np.array([cx * sx, cy * sy, cz * sz])
        d = np.linalg.norm(want - here, axis=1)
        j = int(np.argmin(d))
        if d[j] <= 2.0:
            pairs.append((i, j, float(d[j])))
    return pairs


def gallery(dat_path, table, out_path, cut_low=0.41, cut_high=0.64,
            um_per_px=0.25, per_row=6):
    """ One page, every nucleus, sorted by feret ratio with the cutoffs marked. """
    mask, spacing = load_mask(dat_path)
    labels, n = ndimage.label(mask)
    vv = spacing[0] * spacing[1] * spacing[2]

    pairs = match_to_csv(labels, spacing, table)
    print("mask blobs %d, csv rows %d, matched %d" % (n, len(table), len(pairs)))

    items = []
    boxes = ndimage.find_objects(labels)
    for lab, row_idx, _ in pairs:
        sl = boxes[lab - 1]
        sub = labels[sl] == lab
        if sub.sum() * vv < NUCLEI_DEBRIS_UM3:
            continue
        row = table.iloc[row_idx]
        items.append((float(row["feret_ratio"]), int(row["label"]), sub))
    items.sort(key=lambda t: t[0])

    rows = int(np.ceil(len(items) / per_row))
    fig, axes = plt.subplots(rows, per_row, figsize=(per_row * 2.1, rows * 2.5))
    axes = np.atleast_2d(axes)

    for ax in axes.ravel():
        ax.axis("off")

    for k, (ratio, lab, sub) in enumerate(items):
        ax = axes[k // per_row][k % per_row]
        long_wide, long_thick, _ = principal_views(sub, spacing, um_per_px=um_per_px)
        # stack the two most informative views: length-by-width over length-by-thickness
        h = max(long_wide.shape[0], long_thick.shape[0])
        w = max(long_wide.shape[1], long_thick.shape[1])
        canvas = np.zeros((h * 2 + 3, w), dtype=float)
        for r, img in enumerate((long_wide, long_thick)):
            top = r * (h + 3) + (h - img.shape[0]) // 2
            left = (w - img.shape[1]) // 2
            canvas[top:top + img.shape[0], left:left + img.shape[1]] = img
        cls = ("elongated" if ratio < cut_low
               else "spherical" if ratio >= cut_high else "intermediate")
        colour = {"elongated": "tab:orange", "intermediate": "tab:blue",
                  "spherical": "tab:red"}[cls]
        ax.imshow(canvas, cmap="gray_r", interpolation="nearest")
        ax.set_title("#%d   %.2f" % (lab, ratio), fontsize=8, color=colour)
        ax.axis("off")

    fig.suptitle("top row of each panel = length x width,  bottom = length x thickness\n"
                 "orange < %.2f elongated    blue intermediate    red >= %.2f spherical"
                 % (cut_low, cut_high), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out_path, dpi=110)
    plt.close(fig)
    print("wrote %s  (%d nuclei)" % (out_path, len(items)))
    return out_path
