"""
Measure a per-object Multi-ROI and write a CSV that loading.py can read unchanged.

Runs inside DRAGONFLY's bundled Python (3.10, pandas 1.5.3, numpy 1.22) -- no 3.11+
syntax, no numpy 2 idioms.

    import sys; sys.path.insert(0, r"...\\3D_Analysis_Pipeline\\macros")
    import df_segmentation_tools
    df_segmentation_tools.units_report(cc, dapi)                     # do this FIRST
    df_segmentation_tools.write_csv(cc, dapi, r"...\\18-x_nuclei.csv")

WHY units_report EXISTS
    Only the LOCATION accessors have been measured (bounding boxes divide into whole
    voxel counts, so they are micrometres). getLabelsSurfaceArea and getFeretLength*
    are NOT verified. Volume derived from voxel count x voxel volume is unambiguous,
    so units_report calibrates every other quantity against it and tells you the
    factor. Assume nothing here: an unnoticed 1e6 would corrupt every number
    downstream while the spreadsheet still looked normal.
"""

import math
import numpy as np
import pandas as pd

from ORSModel import MultiROIAnalyzer

# stats bitmask -- values from COMWrapper/ORS_def.py, names from the runtime-patched
# enum in ORSModel/__init__.py:4408 (invisible to type checkers; that is expected)
STATS = (MultiROIAnalyzer.stats.basic
         | MultiROIAnalyzer.stats.sphericity
         | MultiROIAnalyzer.stats.equivalent_radius
         | MultiROIAnalyzer.stats.surface_area
         | MultiROIAnalyzer.stats.tensor_inertia
         | MultiROIAnalyzer.stats.center_of_mass
         | MultiROIAnalyzer.stats.feret_length)


def label_table(multiroi, tag=""):
    """ Class names and their voxel share. Labels are 1-BASED and the range is
        INCLUSIVE of getLabelCount() -- range(n) silently drops the last class. """
    n = multiroi.getLabelCount()
    total = multiroi.getXSize() * multiroi.getYSize() * multiroi.getZSize()
    print("--- %s ---  labels: %d  total voxels: %s" % (tag, n, format(total, ",")))
    for i in range(1, n + 1):
        s = multiroi.getLabelSize(i)
        print("  %d  %-14r %12s  %5.2f%%"
              % (i, multiroi.getLabelName(i), format(s, ","), 100.0 * s / total))


def class_index(multiroi, class_name):
    """ Resolve a class by NAME. Never hardcode an index: it means different things
        in different models, and getting it wrong fails silently. """
    for i in range(1, multiroi.getLabelCount() + 1):
        if multiroi.getLabelName(i).strip().lower() == class_name.strip().lower():
            return i
    return None


def discard(*objs):
    """ Delete Dragonfly objects, ignoring anything already gone.

        Unpublished intermediates are invisible in Data Properties but still held
        by the application -- each fiber otherwise leaves behind three ROIs and
        three Multi-ROIs shaped like the full volume. Harmless for one fiber,
        fatal for a batch of forty in one session.  """
    n = 0
    for o in objs:
        if o is None:
            continue
        try:
            o.deleteObject()
            n += 1
        except Exception:
            pass
    return n


def publish_as(obj, title):
    """ Make an object visible in Data Properties under `title`. Same sequence
        df_process_segmentation uses for the model outputs: not temporary, titled, published.
        Without this, getLabelAsROI and createLabeledROIFromROI results are held
        by the app but never shown -- which is why a session could not show what
        the pipeline actually did.   """
    try:
        obj.setAsTemporaryObject(False)
    except Exception:
        pass
    obj.setTitle(title)
    obj.publish()
    return obj


def contour_mesh(roi, title, isovalue=50.0, sampling=4, opacity=0.1):
    """ Contour mesh of an ROI, published under `title`. Returns the mesh or None.

        Same defaults as the GUI's Generate Contour Mesh for an ROI (threshold 50,
        sampling 4 x 4 x 4), and the same underlying call it makes. NOT the
        plugin's generateContourMeshFromAROIAndPublish: on failure that pops a
        modal message box, and a modal dialog blocks an unattended batch forever.
        Here a failure is printed and skipped -- the mesh is for looking at, not
        for any measurement.   """

    try:
        if roi.getIsEmpty():
            print("[df_segmentation_tools] %s: ROI empty, no mesh" % title)
            return None
        mesh = roi.getAsMarchingCubesMesh(isovalue, True, False, 0,
                                          sampling, sampling, sampling,
                                          False, True, None, None)
        if mesh is None:
            print("[df_segmentation_tools] %s: marching cubes returned nothing" % title)
            return None
        try:
            mesh.setDefaultColor(roi.getInitialColor())
        except Exception:
            pass
        publish_as(mesh, title)
        try:
            # VisualMesh has a single opacity applied to every view, 2D and 3D.
            # The visual only exists once the mesh is published.
            mesh.getVisual().setOpacityForAllViews(opacity)
        except Exception as exc:
            print("[df_segmentation_tools] %s: could not set opacity -- %s" % (title, exc))
        return mesh
    except Exception as exc:
        print("[df_segmentation_tools] %s: mesh failed -- %s" % (title, exc))
        return None


# Tuned by eye against real nuclei on 2026-10-19, not taken from the defaults.
FAST_SPLIT_ERODE_LAYERS = 8      # see fast_split: BELOW ~10 this is the live control
FAST_SPLIT_RESERVE_LAYERS = 4    # 5 and 6 both lost splits that were obviously right


def fast_split(roi, erode_layers=FAST_SPLIT_ERODE_LAYERS,
               reserve_layers=FAST_SPLIT_RESERVE_LAYERS,
               non_homogeneous=True, tag=""):
    """ Separate touching objects by EROSION. Dragonfly 2027.1 and later only.

        Why this and not computeAdaptiveWatershed: that seeds from local maxima of a
        distance map with a minimum SPACING, and spacing cannot tell one long
        nucleus from two close ones -- a long nucleus's distance map is a ridge,
        several maxima land along it, and it gets cut in half. Erosion keys on how
        THIN the neck is instead: a narrow waist disappears after a few layers while
        a long nucleus survives, because erosion peels uniformly from the surface.

        Both parameters control the same thing from opposite ends -- how fat the
        seeds end up -- and fatter seeds mean fewer splits.

        erode_layers      SATURATES at the top: past ~25 every object is already
                          down to its reserved core, so 25, 30 and 1000 behave
                          identically, and 10 through 20 are nearly the same too.
                          BELOW about 10 it becomes the live control, because
                          erosion stops before the reserve floor is reached and the
                          seeds stay large. 7 is where the eye test landed: it keeps
                          the splits that are obviously right while leaving a
                          genuinely ambiguous end-to-end pair whole.
        reserve_layers    the floor erosion stops at. 4 is right here. 5 and 6 were
                          both tested and lost splits that were clearly correct, so
                          this is the less forgiving of the two knobs.
        non_homogeneous   Dragonfly's 'Non-homogeneous shapes'. Opens the SEEDS
                          (erode twice, dilate twice) with a 3x3x1 cross to drop
                          ill-defined ones. In-plane only, so it never eats through
                          the thin z axis of these voxels. On, because nuclei vary a
                          lot in shape -- one section measured 31 flattened against
                          28 elongated.

        NOT exposed: Dragonfly's 'Filter data before split'. That smooths the input
        with a 5x5x5 Gaussian at sigma 2 VOXELS and re-thresholds at 0.5, and the
        split is then computed from the smoothed copy, so the measurements come off
        smoothed data. Measured on 1_BL_R_Fiber1-1_01: total volume -1.8%, median
        object 358.0 -> 346.5 um3, and the object count moved 82 -> 83 on its own.
        Volume is the calibration anchor and the dataset is a baseline-vs-day-3
        comparison, so a systematic 1.8% shift on only the newer sections would be
        indistinguishable from a real effect. Seed-level cleanup is what
        over-segmentation actually needs, and non_homogeneous does that for free.

        Returns the per-object MultiROI, or None if the GPGPU call fails. """

    from ORSServiceClass.gpgpuoperations.gpgpufastsplit import GpgpuFastSplit

    out = GpgpuFastSplit.fastSplit(roi, erode_layers, reserve_layers,
                                   non_homogeneous, True)   # always fully expand
    if out is None:
        print("%s fast split: returned nothing (erode=%d reserve=%d)"
              % (tag, erode_layers, reserve_layers))
        return None
    print("%s fast split: erode %d, reserve %d, non-homogeneous %s -> %d objects"
          % (tag, erode_layers, reserve_layers, non_homogeneous, out.getLabelCount()))
    return out


def objects(multiroi, class_name, channel, tag="", floor_um=5.0,
            min_volume_um3=None, separate=False, cleanup=False, mesh_title=None,
            method=None, fast_split_params=None):
    """ Pull one class out as an ROI, split it into per-object components, and
        summarise the size distribution. Returns the per-object MultiROI.

        min_volume_um3 drops obvious specks BEFORE the components are labelled and
        measured, which is where the cost is -- on 18-11 it takes the fiber class
        from 1069 objects to 6. Loose by design; see NUCLEI_DEBRIS_UM3.

        method picks how touching objects are separated. Use a splitting method for
        NUCLEI and NUCLEOLI, never for the fiber, which is meant to be one object.
            "cc"         plain connected components: anything sharing a voxel is one
                         object. Undercounts fused nuclei and drags their centre of
                         mass, which feeds the fiber axis and every radial distance.
            "fastsplit"  erosion-based separation (Dragonfly 2027.1+). See fast_split.
            "watershed"  computeAdaptiveWatershed. Kept for comparison only: it seeds
                         on peak SPACING, which cuts long nuclei in half.

        separate is the old boolean and still works: True means "watershed", False
        means "cc". method wins when both are given.

        cleanup=True deletes the intermediate class ROI once the objects are built.
        Leave it False when working interactively (you may want the ROI); df_process_segmentation
        passes True so a batch run does not accumulate one per class per fiber.  """
    from OrsPythonPlugins.OrsVolumeROITools.OrsVolumeROITools import OrsVolumeROITools

    idx = class_index(multiroi, class_name)
    if idx is None:
        print("%s: no class named %r" % (tag, class_name))
        return None

    roi = multiroi.getLabelAsROI(idx, False)
    if min_volume_um3:
        remove_islands(roi, channel, min_volume_um3, as26connected=False,
                       tag="%s %s" % (tag, class_name))
    if mesh_title:
        contour_mesh(roi, mesh_title)

    if method is None:
        method = "watershed" if separate else "cc"

    cc = None
    if method == "fastsplit":
        cc = fast_split(roi, tag="%s %s" % (tag, class_name),
                        **(fast_split_params or {}))
        if cc is None:
            # Falling back rather than failing: a section is worth more than a
            # splitting method, and the log plus the method stamp below say which
            # one actually ran, so a fallback can never be mistaken for a split.
            print("%s: fast split failed, falling back to connected components" % tag)
            method = "cc"

    elif method == "watershed":
        # computeAdaptiveWatershed does the lab's whole manual sequence in one call:
        # Euclidean distance map -> peak_local_max(min_distance=1) for seeds ->
        # invert the map -> watershed. Equivalent to Create mapping of > Distance map,
        # Modify and Transform > Invert, Create seeds for watersheds (1 px),
        # Connected Components 3D, then Watershed Transform.
        #
        # Kept only so the two can be compared. Its seeding is anisotropy-blind --
        # min_distance is in VOXELS, 0.1615 um across but 0.4 um deep -- and spacing
        # cannot separate a long nucleus from a close pair.
        cc = OrsVolumeROITools.computeAdaptiveWatershed(roi, 0, None)
        if cc is None:
            print("%s: adaptive watershed returned nothing, falling back to "
                  "connected components" % tag)
            method = "cc"

    if cc is None:
        cc = OrsVolumeROITools.createLabeledROIFromROI(
                aROI=roi, IProgress=None, includeDiagonal=False, perSlice=False)

    # Which method actually produced these objects, on the objects themselves. The
    # fallbacks above mean the requested method and the one that ran can differ.
    try:
        cc.setUserInfo("split_method", method)
    except Exception:
        pass

    if cleanup:
        discard(roi)          # cc is independent of it; regenerable via getLabelAsROI

    vv = channel.getXSpacing() * channel.getYSpacing() * channel.getZSpacing()
    vols = sorted(v for v in (cc.getLabelSize(i) * vv
                              for i in range(1, cc.getLabelCount() + 1)) if v > 0)
    esds = sorted(math.pow(6.0 * v / math.pi, 1.0 / 3.0) for v in vols)

    print("--- %s: %s ---" % (tag, class_name))
    print("  objects        %d" % len(esds))
    if esds:
        q = lambda p: esds[min(len(esds) - 1, int(p * len(esds)))]
        print("  ESD um         min %.2f  p25 %.2f  median %.2f  p75 %.2f  max %.2f"
              % (esds[0], q(.25), q(.5), q(.75), esds[-1]))
        print("  volume um3     total %s   median %.1f"
              % (format(int(sum(vols)), ","), vols[len(vols) // 2]))
        print("  ESD >= %.0f um   %d   <- these are the real objects"
              % (floor_um, sum(1 for e in esds if e >= floor_um)))
        print("  ESD <  1 um    %d   (debris)" % sum(1 for e in esds if e < 1))
    return cc


def _describe(vols, floor_um):
    """ (count, count above floor, median ESD, max ESD) for a list of um3 volumes. """
    if not vols:
        return 0, 0, 0.0, 0.0
    esds = sorted(math.pow(6.0 * v / math.pi, 1.0 / 3.0) for v in vols)
    return (len(esds),
            sum(1 for e in esds if e >= floor_um),
            esds[len(esds) // 2],
            esds[-1])


def _instances(cls):
    """ getAllRepresentableInstances returns an ORS collection, not a python list.
        Handle both an iterable and a getCount()/getAt() collection. """
    try:
        got = cls.getAllRepresentableInstances()
    except Exception:
        return []
    if got is None:
        return []
    try:
        return list(got)
    except TypeError:
        pass
    out = []
    try:
        for i in range(got.getCount()):
            out.append(got.getAt(i))
    except Exception:
        pass
    return out


def list_objects():
    """ Print every published ROI and Multi-ROI with its title, so an object made
        by hand in the GUI can be found and bound without drag-and-drop. """
    from ORSModel import ROI, MultiROI

    print("--- Multi-ROIs ---")
    for o in _instances(MultiROI):
        try:
            print("  %-40s %d labels" % (o.getTitle(), o.getLabelCount()))
        except Exception:
            print("  %-40s (could not read)" % o.getTitle())
    print("--- ROIs ---")
    for o in _instances(ROI):
        try:
            print("  %-40s %s voxels" % (o.getTitle(), format(o.getVoxelCount(0), ",")))
        except Exception:
            print("  %-40s (could not read)" % o.getTitle())


def find_object(title, kind="multiroi"):
    """ Fetch a published object by its exact title (case-insensitive). """
    from ORSModel import ROI, MultiROI
    cls = MultiROI if kind.lower().startswith("multi") else ROI
    for o in _instances(cls):
        if o.getTitle().strip().lower() == title.strip().lower():
            return o
    print("no %s titled %r -- run df_segmentation_tools.list_objects() to see what exists" % (kind, title))
    return None


def score_against(reference, candidate, channel, min_overlap=0.20, tag=""):
    """ Score an automatic separation against a hand-seeded reference.

        A COUNT ALONE IS NOT ENOUGH: a method can hit the right total by splitting
        one nucleus and merging two others, and the errors cancel. This matches
        objects to objects instead.

        reference   MultiROI from your manual seeds + watershed (the truth)
        candidate   MultiROI from whatever automatic method is being tested
        min_overlap fraction of a reference object a candidate must cover to count
                    as overlapping it. Ignores slivers along shared boundaries.

        Reports, per reference object:
          matched   exactly one candidate covers it            <- correct
          split     two or more candidates cover it            <- over-segmented
          merged    its candidate also covers other references <- under-segmented
          missed    no candidate covers it at all
    """
    import numpy as np

    ref = reference.getNDArray()
    cand = candidate.getNDArray()
    if ref.shape != cand.shape:
        raise ValueError("reference %s and candidate %s are different shapes"
                         % (ref.shape, cand.shape))

    vv = channel.getXSpacing() * channel.getYSpacing() * channel.getZSpacing()

    inside = ref > 0
    r = np.asarray(ref[inside]).ravel()
    c = np.asarray(cand[inside]).ravel()

    ref_labels, ref_sizes = np.unique(r, return_counts=True)
    ref_size = dict(zip(ref_labels.tolist(), ref_sizes.tolist()))

    # overlap table: how many voxels of reference i are covered by candidate j
    pair = {}
    key = r.astype(np.int64) * (int(c.max()) + 1) + c.astype(np.int64)
    uk, uc = np.unique(key, return_counts=True)
    base = int(c.max()) + 1
    for k, n in zip(uk.tolist(), uc.tolist()):
        pair[(k // base, k % base)] = n

    # which candidates meaningfully cover each reference, and vice versa
    covers = {}
    covered_by = {}
    for (ri, ci), n in pair.items():
        if ci == 0 or ri == 0:
            continue
        if n < min_overlap * ref_size[ri]:
            continue
        covers.setdefault(ri, []).append(ci)
        covered_by.setdefault(ci, []).append(ri)

    matched = split = merged = missed = 0
    split_detail, merge_detail = [], []
    for ri in ref_labels.tolist():
        if ri == 0:
            continue
        cs = covers.get(ri, [])
        if not cs:
            missed += 1
        elif len(cs) > 1:
            split += 1
            split_detail.append((ri, len(cs), ref_size[ri] * vv))
        elif len(covered_by.get(cs[0], [])) > 1:
            merged += 1
            merge_detail.append((ri, len(covered_by[cs[0]]), ref_size[ri] * vv))
        else:
            matched += 1

    n_ref = int((ref_labels > 0).sum())
    n_cand = int(candidate.getLabelCount())
    print("\n--- %s: scored against the hand-seeded reference ---" % tag)
    print("  reference objects  %d" % n_ref)
    print("  candidate objects  %d   (%+d)" % (n_cand, n_cand - n_ref))
    print("  matched 1:1        %d   (%.0f%% of reference)"
          % (matched, 100.0 * matched / max(n_ref, 1)))
    print("  SPLIT              %d   one nucleus cut into pieces" % split)
    print("  MERGED             %d   fused with a neighbour" % merged)
    print("  missed             %d   nothing covers it" % missed)
    if split_detail:
        print("    split examples (ref label, pieces, um3):",
              ", ".join("%d/%d/%.0f" % d for d in split_detail[:6]))
    if merge_detail:
        print("    merge examples (ref label, refs fused, um3):",
              ", ".join("%d/%d/%.0f" % d for d in merge_detail[:6]))
    return {"reference": n_ref, "candidate": n_cand, "matched": matched,
            "split": split, "merged": merged, "missed": missed}


def split_sweep(multiroi, class_name, channel, h_values=(0.5, 1.0, 1.5, 2.0),
                sigma_um=0.0, min_volume_um3=None, floor_um=5.0, tag=""):
    """ Compare ways of separating touching objects, on ONE class, in one pass.

        The problem this exists to solve: seeds from local maxima of a distance map
        need a spacing parameter, and no value works. A long nucleus's distance map
        is a RIDGE, so several maxima land along it and one nucleus splits. Two
        touching round nuclei have two peaks that may sit closer together than that
        ridge is long, so raising the spacing merges them. The two quantities
        overlap; there is no threshold between them.

        h-maxima keys on a different quantity -- the DEPTH of the valley between two
        peaks, not their spacing. A real neck between two nuclei makes the distance
        map dip sharply; a ridge along one nucleus is a plateau. h is in um.

        Also note Dragonfly's own seeding uses peak_local_max(min_distance=1) on the
        raw array, where 1 means one VOXEL -- 0.1615 um in xy but 0.4 um in z with
        these voxels. It is anisotropy-blind. The EDT here is given the real spacing.

        Memory: works on each object's bounding box, never the whole volume at once.
    """
    from scipy import ndimage
    from skimage.morphology import h_maxima
    from skimage.segmentation import watershed
    from OrsPythonPlugins.OrsVolumeROITools.OrsVolumeROITools import OrsVolumeROITools

    idx = class_index(multiroi, class_name)
    if idx is None:
        print("%s: no class named %r" % (tag, class_name))
        return None
    roi = multiroi.getLabelAsROI(idx, False)
    if min_volume_um3:
        remove_islands(roi, channel, min_volume_um3, tag="%s %s" % (tag, class_name))

    sx, sy, sz = channel.getXSpacing(), channel.getYSpacing(), channel.getZSpacing()
    vv = sx * sy * sz
    sampling = (sz, sy, sx)          # getNDArray is (z, y, x); spacing is (x, y, z)

    rows = []

    # --- baseline 1: plain connected components (what the pipeline does today) ----
    cc = OrsVolumeROITools.createLabeledROIFromROI(aROI=roi, IProgress=None,
                                                  includeDiagonal=False, perSlice=False)
    base_vols = [cc.getLabelSize(i) * vv for i in range(1, cc.getLabelCount() + 1)]
    base_vols = [v for v in base_vols if v > 0]
    rows.append(("connected components",) + _describe(base_vols, floor_um))

    # --- baseline 2: Dragonfly's shipped adaptive watershed ----------------------
    try:
        aw = OrsVolumeROITools.computeAdaptiveWatershed(roi, 0, None)
        if aw is not None:
            v = [aw.getLabelSize(i) * vv for i in range(1, aw.getLabelCount() + 1)]
            rows.append(("adaptive watershed",) + _describe([x for x in v if x > 0], floor_um))
            aw.deleteObject()
    except Exception as exc:
        rows.append(("adaptive watershed", -1, -1, 0.0, 0.0))
        print("  adaptive watershed failed: %s" % exc)

    # --- h-maxima seeding, per object, on its bounding box only ------------------
    lab = cc.getNDArray()
    boxes = ndimage.find_objects(lab)
    sigma_vox = None
    if sigma_um:
        sigma_vox = (sigma_um / sz, sigma_um / sy, sigma_um / sx)

    for h in h_values:
        vols, n_split = [], 0
        for i, sl in enumerate(boxes, start=1):
            if sl is None:
                continue
            sub = (lab[sl] == i)
            if sub.sum() == 0:
                continue
            edt = ndimage.distance_transform_edt(sub, sampling=sampling)
            if sigma_vox:
                edt = ndimage.gaussian_filter(edt, sigma_vox)
            markers, n = ndimage.label(h_maxima(edt, h))
            if n <= 1:
                vols.append(int(sub.sum()) * vv)
                continue
            ws = watershed(-edt, markers, mask=sub)
            n_split += 1
            for k in range(1, n + 1):
                c = int((ws == k).sum())
                if c:
                    vols.append(c * vv)
        label = "h-maxima h=%.2f um%s" % (h, "" if not sigma_um else " sigma=%.2f" % sigma_um)
        rows.append((label,) + _describe(vols, floor_um))
        rows[-1] = rows[-1] + (n_split,)

    print("\n=== %s %s: separation sweep ===" % (tag, class_name))
    print("%-34s %8s %10s %12s %10s  %s"
          % ("method", "objects", ">=%.0fum" % floor_um, "median ESD", "max ESD", "split"))
    for r in rows:
        split = ("%d objects split" % r[5]) if len(r) > 5 else ""
        print("%-34s %8d %10d %12.2f %10.2f  %s" % (r[0], r[1], r[2], r[3], r[4], split))
    print("\nread it as: a method that gains objects while the MEDIAN ESD holds is")
    print("separating real nuclei. One that gains objects while the median FALLS is")
    print("cutting single nuclei into pieces. Max ESD dropping well under a plausible")
    print("nucleus (~11 um here) means it is chopping the big ones.")
    return cc


# Dragonfly-side debris removal, in um3 so it means the same physical size on any
# acquisition. A raw voxel count does NOT: 5 um ESD is 6,270 voxels at a 0.4 um
# z-step but only 2,788 at 0.9 um, so a fixed count silently changes meaning.
#
# These are DELIBERATELY LOOSE. They exist to cut measurement cost, not to make a
# scientific decision -- the real cut stays in Python as filter_objects(esd_um >= 5),
# which is physical, portable, and prints the audit trail ("kept 52/58").
#
# Margins on the three fibers measured so far: the smallest REAL nucleus is 6,470
# voxels (18-11), 14,319 (18-6), 26,061 (18-9) -- so 5 um3 sits ~13x below the
# tightest case. NOTE: CURRENT_STATE once recommended 8,000-10,000 voxels; that
# DELETES a real nucleus on 18-11. Do not raise these to replace the Python filter.
NUCLEI_DEBRIS_UM3 = 41.8    # = 4,000 voxels at 0.1615 x 0.1615 x 0.4 um (~4.3 um ESD). Stay well
                            # under 65 um3 / 6,270 vox: smallest real nucleus seen was 6,470 vox
FIBER_DEBRIS_UM3  = 100.0   # ~5.8 um ESD. cuts 1069 -> 6 objects on 18-11

# Nucleoli get almost no floor, and for a different reason than the two above.
# Nothing splits them -- they are connected components, never Fast Split -- so two
# nucleolus objects in an export are by definition not touching. When the model
# misses voxels in a slice it cuts one real nucleolus in two, and when it captures
# only a sliver that sliver is all there is. The old 1.0 um3 (96 voxels, 1.24 um
# ESD) deleted those slivers outright: the measured ESD minimum sat exactly ON the
# floor (min 1.25, p25 1.43, median 1.79), so the size distribution was truncated
# by the filter rather than by biology.
#
# 10 voxels keeps everything but the absolute smallest specks. Stray specks are
# removed by containment in connect_objects instead -- a nucleolus inside no
# nucleus is dropped -- which is the right evidence for the question, since what
# separates a piece of a nucleolus from a small nucleolus is WHERE it sits, not
# how big it is. Changed 2026-11-18.
NUCLEOLI_DEBRIS_UM3 = 0.1   # = 10 voxels at 0.1615 x 0.1615 x 0.4 um (0.58 um ESD)


def remove_islands(roi, channel, min_volume_um3, as26connected=False, tag=""):
    """ Drop connected components smaller than min_volume_um3, in place.

        Same call the GUI's Refine ROI -> Process Islands 3D -> Remove by Voxel
        Count makes. as26connected=False is the 6-connected option.

        Leaves any substantial fragment alive on purpose: if the fiber ever
        fragments, several large objects survive and load_fiber's max-voxel rule
        plus the mask/CSV volume check will notice. Keeping only the single largest
        would hide that.   """

    from OrsHelpers.processislandhelper import ProcessIslandHelper

    vv = channel.getXSpacing() * channel.getYSpacing() * channel.getZSpacing()
    threshold = int(round(min_volume_um3 / vv))
    if threshold < 1:
        threshold = 1

    ProcessIslandHelper.processIslands(roi, threshold, True, as26connected, 0, None)
    print("[df_segmentation_tools] %s islands: removed components under %.1f um3 (%s voxels at "
          "%.6f um3/voxel)" % (tag, min_volume_um3, format(threshold, ","), vv))
    return roi


def export_mask(multiroi, class_name, path):
    """ Write one class out as the .dat/.raw binary pair that load_fiber_mask reads.

        There is no ROI.export in the API. The GUI's 'Export -> ROI as binary' builds
        a UCHAR Channel that is 255 inside the ROI and saves THAT, so we copy the
        pattern (exportROIAsBinary_*.py:120).

        exportChannel returns (result, cancelled) -- it does NOT raise on failure, so
        an unchecked call fails silently and the centerline step later reads a file
        that is missing or truncated. Both the flag and the byte count are asserted.  """

    import os
    from ORSModel import Channel
    from OrsPlugins.orsimagesaver import OrsImageSaver

    idx = class_index(multiroi, class_name)
    if idx is None:
        raise ValueError("no class named %r in this Multi-ROI" % class_name)
    roi = multiroi.getLabelAsROI(idx, False)

    tmp = Channel()
    tmp.setAsTemporaryObject()
    tmp.copyShapeFromStructuredGrid(roi)
    if not tmp.initializeDataForUCHAR():
        raise RuntimeError("could not allocate the UCHAR channel for the mask")
    tmp.overwriteValueWithROI(roi, 255)
    tmp.setAsTemporaryObject(False)

    nx, ny, nz = tmp.getXSize(), tmp.getYSize(), tmp.getZSize()
    discard(roi)      # tmp already holds the voxels; the class ROI would leak

    # exportChannel APPENDS the extension, it does not replace it: passing
    # "fiber_18-11_raw.dat" produced "fiber_18-11_raw.dat.dat" + ".dat.raw".
    # Callers pass the .dat path they want (matching load_fiber_mask), so strip it.
    stem = path[:-4] if path.lower().endswith(".dat") else path

    try:
        result, cancelled = OrsImageSaver.exportChannel(tmp, stem, extension="dat")
    finally:
        tmp.deleteObject()

    if not result or cancelled:
        raise RuntimeError("mask export failed (result=%s cancelled=%s) for %s"
                           % (result, cancelled, path))

    raw = stem + ".raw"
    expected = nx * ny * nz                      # UCHAR -> one byte per voxel
    if not os.path.exists(raw):
        raise RuntimeError("exportChannel said OK but %s does not exist -- it may "
                           "not block until the write finishes" % raw)
    actual = os.path.getsize(raw)
    if actual != expected:
        raise RuntimeError("%s is %d bytes, expected %d (%dx%dx%d). Either the write "
                           "had not finished or the dtype is not UCHAR."
                           % (raw, actual, expected, nx, ny, nz))

    print("[df_segmentation_tools] mask %s  %dx%dx%d  %s bytes OK"
          % (path, nx, ny, nz, format(actual, ",")))
    return path


def _arr(accessor):
    """ Analyzer accessors hand back an ORS Array. Label arrays are 1-BASED --
        index 0 is an empty slot -- so drop it and return plain numpy. """
    a = accessor()
    if a is None:
        return None
    return np.asarray(a.getAsNDArray())[1:]


def raw_measurements(multiroi, channel):
    """ Every accessor we need, straight off the analyzer, unscaled.
        channel supplies the voxel spacing, which is the one thing we trust. """

    sx, sy, sz = channel.getXSpacing(), channel.getYSpacing(), channel.getZSpacing()
    voxel_volume = sx * sy * sz          # um3, since imread reports spacing in um

    an = multiroi.generateAnalyzer(None, None, 0, STATS, False, None)

    counts = _arr(an.getIndiciesCountInLabels).astype(float)
    out = {
        "voxel_count":  counts,
        "volume_um3":   counts * voxel_volume,      # UNAMBIGUOUS -- the calibration anchor
        "surface_raw":  _arr(an.getLabelsSurfaceArea),
        "eqradius_raw": _arr(an.getLabelsEquivalentRadius),
        "feret_min_raw":  _arr(an.getFeretLengthMin),
        "feret_mean_raw": _arr(an.getFeretLengthMean),
        "feret_max_raw":  _arr(an.getFeretLengthMax),
        "aspect_ratio": _arr(an.getLabelsAspectRatio),
        "sphericity":   _arr(an.getLabelsSphericity),
        "com_x_raw":    _arr(an.getLabelsCenterOfMassX),
        "com_y_raw":    _arr(an.getLabelsCenterOfMassY),
        "com_z_raw":    _arr(an.getLabelsCenterOfMassZ),
        "phi_raw":      _arr(an.getLabelsInertiaEigenVectorWithMinEigenValuePhiAngle),
        "theta_raw":    _arr(an.getLabelsInertiaEigenVectorWithMinEigenValueThetaAngle),
    }
    out["_voxel_volume"] = voxel_volume
    out["_spacing"] = (sx, sy, sz)
    out["_analyzer"] = an
    return out


def units_report(multiroi, channel, floor_um=5.0):
    """ Calibrate every accessor against the voxel-derived volume and print the
        factor. Run this BEFORE trusting write_csv on a new install or version. """

    m = raw_measurements(multiroi, channel)
    vol = m["volume_um3"]
    esd = np.cbrt(6.0 * vol / math.pi)               # um, derived from volume
    big = esd >= floor_um                            # judge on real objects, not debris
    if big.sum() == 0:
        print("no objects above the size floor -- nothing to calibrate against")
        return m

    def ratio(name, expected, label):
        v = m[name]
        if v is None:
            print("  %-16s accessor returned None" % label)
            return
        r = np.median(v[big] / expected[big])
        guess = ("um" if 0.3 < r < 3 else
                 "MILLIMETRES?" if 3e-4 < r < 3e-3 else
                 "METRES?" if 3e-7 < r < 3e-6 else
                 "unexpected")
        print("  %-16s median ratio %12.6g   -> %s" % (label, r, guess))

    print("objects: %d total, %d above %.1f um ESD" % (len(vol), int(big.sum()), floor_um))
    print("voxel volume %.6f um3   spacing %s" % (m["_voxel_volume"], m["_spacing"]))
    print("volume from voxel count is the ANCHOR. median %.1f um3, ESD %.2f um"
          % (np.median(vol[big]), np.median(esd[big])))
    print("each accessor divided by its expected um value:")
    ratio("eqradius_raw", esd / 2.0,            "equiv radius")
    ratio("feret_max_raw", esd,                 "feret max")
    ratio("feret_min_raw", esd,                 "feret min")
    ratio("surface_raw", math.pi * esd ** 2,    "surface area")
    print("  (feret ratios need not be exactly 1 -- an elongated object has")
    print("   feret_max > ESD > feret_min. Only the ORDER OF MAGNITUDE matters here.)")

    for nm in ("phi_raw", "theta_raw"):
        v = m[nm]
        if v is not None:
            lo, hi = float(np.nanmin(v)), float(np.nanmax(v))
            print("  %-16s range %8.3f .. %8.3f  -> %s"
                  % (nm, lo, hi, "RADIANS" if abs(hi) <= 6.5 else "degrees"))
    return m


# Dragonfly's exported header -> the value in um/deg, and the factor that turns it
# into the mislabeled-"mm" convention COLUMN_MAP expects (lengths 1e3, areas 1e6,
# volumes 1e9). Keep these headers EXACT, superscripts and degree signs included.
SCALES = [
    ("Label Index",                          None,            1.0),
    ("Voxel count",                          "voxel_count",   1.0),
    ("Volume (mm³)",                    "volume_um3",    1e9),
    ("Surface Area (voxel-wise) (mm²)", "surface_um2",   1e6),
    ("Equivalent Spherical Diameter (mm)",   "esd_um",        1e3),
    ("Aspect Ratio",                         "aspect_ratio",  1.0),
    ("Sphericity",                           "sphericity",    1.0),
    ("Feret Min (mm)",                       "feret_min_um",  1e3),
    ("Feret Mean (mm)",                      "feret_mean_um", 1e3),
    ("Feret Max (mm)",                       "feret_max_um",  1e3),
    ("Center Of Mass X (mm)",                "com_x_um",      1e3),
    ("Center Of Mass Y (mm)",                "com_y_um",      1e3),
    ("Center Of Mass Z (mm)",                "com_z_um",      1e3),
    ("Phi (°)",                         "phi_deg",       1.0),
    ("Theta (°)",                       "theta_deg",     1.0),
]


def build_table(multiroi, channel, length_scale=1.0, angles_in_radians=True):
    """ Raw accessors -> a table in honest um and degrees.

        length_scale converts an accessor's native unit to um. It is 1.0 when the
        accessor already returns um -- confirmed for the location accessors. Change
        it only if units_report says otherwise, and change it knowingly. """

    m = raw_measurements(multiroi, channel)
    vol = m["volume_um3"]
    t = {}
    t["voxel_count"]  = m["voxel_count"]
    t["volume_um3"]   = vol
    t["esd_um"]       = np.cbrt(6.0 * vol / math.pi)   # derived, never from an accessor
    t["surface_um2"]  = m["surface_raw"] * (length_scale ** 2)
    t["feret_min_um"] = m["feret_min_raw"] * length_scale
    t["feret_mean_um"]= m["feret_mean_raw"] * length_scale
    t["feret_max_um"] = m["feret_max_raw"] * length_scale
    t["aspect_ratio"] = m["aspect_ratio"]
    t["sphericity"]   = m["sphericity"]
    t["com_x_um"]     = m["com_x_raw"] * length_scale
    t["com_y_um"]     = m["com_y_raw"] * length_scale
    t["com_z_um"]     = m["com_z_raw"] * length_scale
    conv = (180.0 / math.pi) if angles_in_radians else 1.0
    t["phi_deg"]      = m["phi_raw"] * conv
    t["theta_deg"]    = m["theta_raw"] * conv
    return pd.DataFrame(t)


# Per-object-type column sets, matching the measurements the lab ticked in the GUI's
# Compute Measurements before this was scripted. "Closest Object (Distance)/(Index)" appear in the
# manual procedure but are DELIBERATELY not emitted -- they are not analyzer stats
# (the GUI builds a Euclidean distance map + watershed for them, which is most of
# the ~10 min export time), nothing in src/ reads them, and closest_obj_index goes
# stale the moment filter_objects drops anything.
COLUMN_SETS = {
    "nuclei":   [h for h, _, _ in SCALES],                       # everything
    "nucleoli": [h for h, _, _ in SCALES
                 if h not in ("Phi (°)", "Theta (°)")],
    "fiber":    ["Label Index", "Voxel count", "Volume (mm³)",
                 "Surface Area (voxel-wise) (mm²)",
                 "Feret Min (mm)", "Feret Max (mm)",
                 "Center Of Mass X (mm)", "Center Of Mass Y (mm)",
                 "Center Of Mass Z (mm)"],
}


def write_csv(multiroi, channel, path, kind="nuclei",
              length_scale=1.0, angles_in_radians=True):
    """ Write the Dragonfly-schema CSV that loading.py reads UNCHANGED.

        kind   "nuclei" | "nucleoli" | "fiber" -- selects the column set, matching
               the manual export procedure per object type.

        Semicolon delimited, utf-8-sig, and it must carry 'Time Step' and
        'Name (NA)': the loaders drop those columns, and while they now pass
        errors="ignore", the hand-exported files have them and this keeps a
        scripted file indistinguishable from a manual one. """

    if kind not in COLUMN_SETS:
        raise ValueError("kind must be one of %s, got %r"
                         % (sorted(COLUMN_SETS), kind))
    wanted = COLUMN_SETS[kind]

    t = build_table(multiroi, channel, length_scale, angles_in_radians)

    out = pd.DataFrame()
    out["Time Step"] = np.zeros(len(t), dtype=int)
    out["Name (NA)"] = ""
    for header, key, factor in SCALES:
        if header not in wanted:
            continue
        if key is None:                                  # Label Index, 1..N
            out[header] = np.arange(1, len(t) + 1)
        else:
            out[header] = t[key] * factor

    out.to_csv(path, sep=";", index=False, encoding="utf-8-sig")
    print("[df_segmentation_tools] wrote %s  (%s, %d rows x %d cols)"
          % (path, kind, len(out), len(out.columns)))
    return out
