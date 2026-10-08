""" Can a Python-computed split be turned into a Dragonfly Multi-ROI?

    This is the one unknown blocking the real fix. The splitting method is settled
    (src/splitting.py, waist depth 1.0 um with 0.3 um smoothing), worked out
    off-line on an exported mask. But every nucleus measurement the pipeline uses --
    volume, surface area, sphericity, Feret, centre of mass -- comes from
    Dragonfly's analyzer running on a Multi-ROI. So the split has to end up in a
    Multi-ROI, not in a numpy array beside it.

    ROUTE A, writing straight into the Multi-ROI's array, was MEASURED AND FAILS.
    On 2026-10-07 this probe wrote label 83 into a Multi-ROI array and read back 82:
    MultiROI.getNDArray returns a COPY. Reading the API had suggested otherwise,
    because Dragonfly's own code assigns through getNDArray at
    ORSModel/__init__.py:1106 -- but that is added to Channel and ROI, and MultiROI
    is not in that dispatch list. Step 1 below keeps checking it so the finding
    stays honest if a Dragonfly update changes it.

    ROUTE B is what this now tests, and it needs no array write-back into a
    Multi-ROI at all:

        numpy labels -> a temporary Channel -> MultiROI.fromChannel

    MultiROI.fromChannel exists at ors.pyi:10362. The temporary Channel is built
    exactly the way export_mask already builds one, which is a pattern this codebase
    has run successfully on every section.

    SAFE BY CONSTRUCTION. It never touches a published object. It builds its own
    throwaway Multi-ROI from the Nucleus class, works on that, and deletes
    everything it made. Nothing in the open session is modified.

    Run it from Dragonfly's Python console:

        import sys; sys.path.insert(0, r"C:\\Users\\Dreyer Lab\\Desktop\\3D_Analysis_Pipeline\\macros")
        import df_probe_label_write; df_probe_label_write.main()
"""

import os
import traceback

LOG_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "probe_label_write.log")

_lines = []


def say(msg=""):
    print(msg)
    _lines.append(str(msg))


def _flush():
    try:
        with open(LOG_PATH, "w") as fh:
            fh.write("\n".join(_lines) + "\n")
        print("[probe] log -> %s" % LOG_PATH)
    except Exception as exc:
        print("[probe] could not write the log: %s" % exc)


def find_nuclei_segmentation():
    """ The Multi-ROI holding a class called 'Nucleus', found by its CLASSES rather
        than by title, so this does not depend on how the session was named. """
    import df_segmentation_tools as tools
    from ORSModel import MultiROI

    for obj in tools._instances(MultiROI):
        try:
            if tools.class_index(obj, "Nucleus") is not None:
                return obj
        except Exception:
            continue
    return None


def main(h_um=1.0, sigma_um=0.3):
    _lines[:] = []
    made = []
    try:
        _run(h_um, sigma_um, made)
    except Exception:
        say("\nPROBE CRASHED:")
        say(traceback.format_exc())
    finally:
        for obj in made:
            try:
                obj.deleteObject()
            except Exception:
                pass
        if made:
            say("\ncleaned up %d temporary object(s). The session is unchanged." % len(made))
        _flush()


def _run(h_um, sigma_um, made):
    import numpy as np
    from scipy import ndimage
    from skimage.morphology import h_maxima
    from skimage.segmentation import watershed
    from ORSModel import Channel, MultiROI
    from OrsPythonPlugins.OrsVolumeROITools.OrsVolumeROITools import OrsVolumeROITools

    import df_segmentation_tools as tools

    say("=== turning a Python split into a Multi-ROI ===")
    say("h=%.2f um  sigma=%.2f um" % (h_um, sigma_um))
    say("")

    seg = find_nuclei_segmentation()
    if seg is None:
        say("FAIL: no Multi-ROI in this session has a 'Nucleus' class.")
        say("Run df_segmentation_tools.list_objects() to see what is loaded.")
        return
    say("found segmentation: %r" % seg.getTitle())

    chans = tools._instances(Channel)
    if not chans:
        say("FAIL: no Channel in this session, so there is no voxel spacing to use.")
        return
    channel = max(chans, key=lambda c: c.getXSize() * c.getYSize() * c.getZSize())
    sx, sy, sz = channel.getXSpacing(), channel.getYSpacing(), channel.getZSpacing()
    vv = sx * sy * sz
    say("channel %r  spacing %.4f x %.4f x %.4f um  (%.6f um3/voxel)"
        % (channel.getTitle(), sx, sy, sz, vv))

    # ---- our own throwaway Multi-ROI, so the session is untouched -------------
    idx = tools.class_index(seg, "Nucleus")
    roi = seg.getLabelAsROI(idx, False)
    tools.remove_islands(roi, channel, tools.NUCLEI_DEBRIS_UM3, tag="probe")
    cc = OrsVolumeROITools.createLabeledROIFromROI(aROI=roi, IProgress=None,
                                                   includeDiagonal=False,
                                                   perSlice=False)
    tools.discard(roi)
    if cc is None:
        say("FAIL: createLabeledROIFromROI returned nothing.")
        return
    made.append(cc)

    n0 = cc.getLabelCount()
    say("throwaway Multi-ROI built: %d labels" % n0)

    # ---- STEP 1: confirm route A is still a dead end -------------------------
    say("\n--- step 1: is the MULTI-ROI array writable? (route A) ---")
    arr = cc.getNDArray()
    say("array shape %s dtype %s" % (arr.shape, arr.dtype))
    if arr.dtype == np.uint8:
        say("NOTE: uint8 caps the label count at 255. Fine for nuclei (82 here,")
        say("85 after splitting), but it is a real ceiling to remember.")

    sizes = [(i, cc.getLabelSize(i)) for i in range(1, n0 + 1)]
    sizes = [s for s in sizes if s[1] > 0]
    target, target_vox = max(sizes, key=lambda s: s[1])
    say("largest object: label %d, %s voxels (%.1f um3)"
        % (target, format(target_vox, ","), target_vox * vv))

    where = np.argwhere(arr == target)
    if len(where) == 0:
        say("FAIL: label %d does not appear in the array at all." % target)
        return
    z, y, x = where[0]
    arr[z, y, x] = n0 + 1
    readback = cc.getNDArray()[z, y, x]
    route_a = (readback == n0 + 1)
    say("wrote %d, read back %d -> %s"
        % (n0 + 1, readback,
           "LIVE VIEW (route A viable after all)" if route_a else "COPY, as measured before"))
    arr[z, y, x] = target

    # ---- STEP 2: split one object in numpy -----------------------------------
    say("\n--- step 2: split the largest object in numpy ---")
    sl = ndimage.find_objects(arr == target)[0]
    sub = (arr[sl] == target)
    sampling = (sz, sy, sx)
    edt = ndimage.distance_transform_edt(sub, sampling=sampling)
    if sigma_um:
        edt = ndimage.gaussian_filter(edt, (sigma_um / sz, sigma_um / sy, sigma_um / sx))
    markers, n_seeds = ndimage.label(h_maxima(edt, h_um))
    say("seeds found in label %d: %d" % (target, n_seeds))
    if n_seeds < 2:
        say("this object does not split at this setting, so there is nothing to")
        say("rebuild. Re-run with a smaller h to exercise the write path.")
        return

    pieces = watershed(-edt, markers, mask=sub)
    piece_counts = [(k, int((pieces == k).sum())) for k in range(1, n_seeds + 1)]
    piece_counts = [p for p in piece_counts if p[1] > 0]
    piece_counts.sort(key=lambda p: -p[1])
    say("pieces: %s" % ", ".join("%.1f um3" % (c * vv) for _, c in piece_counts))

    # largest piece keeps the original label, the rest become new labels
    labels = arr.copy()
    new_label = n0
    expected = {}
    block = labels[sl]
    for k, count in piece_counts[1:]:
        new_label += 1
        block[pieces == k] = new_label
        expected[new_label] = count
    labels[sl] = block
    kept_count = piece_counts[0][1]
    say("rebuilt label array: %d labels (was %d)" % (new_label, n0))
    say("  label %d keeps %s voxels (%.1f um3), was %s (%.1f um3)"
        % (target, format(kept_count, ","), kept_count * vv,
           format(target_vox, ","), target_vox * vv))
    for l, c in expected.items():
        say("  label %d is new: %s voxels (%.1f um3)" % (l, format(c, ","), c * vv))

    # ---- STEP 3: numpy -> Channel (route B, first half) ---------------------
    say("\n--- step 3: numpy -> a temporary Channel ---")
    tmp = Channel()
    tmp.setAsTemporaryObject()
    tmp.copyShapeFromStructuredGrid(cc)
    if not tmp.initializeDataForUCHAR():
        say("FAIL: could not allocate the UCHAR channel.")
        return
    tmp.setAsTemporaryObject(False)
    made.append(tmp)
    say("channel allocated: %dx%dx%d  spacing %.4f x %.4f x %.4f um"
        % (tmp.getXSize(), tmp.getYSize(), tmp.getZSize(),
           tmp.getXSpacing(), tmp.getYSpacing(), tmp.getZSpacing()))

    carr = tmp.getNDArray()
    carr[...] = labels
    check = tmp.getNDArray()
    channel_writable = bool((check == labels).all())
    say("wrote the label array into the channel -> %s"
        % ("stuck, channel arrays ARE writable" if channel_writable
           else "LOST, channel arrays are copies too"))
    if not channel_writable:
        say("\nVERDICT: neither a Multi-ROI nor a Channel accepts a numpy array")
        say("in place. The split must be rebuilt with Dragonfly's own calls.")
        return
    say("distinct values in the channel: %d (expect %d labels plus background)"
        % (len(np.unique(check)), new_label))

    # ---- STEP 4: Channel -> Multi-ROI (route B, second half) ---------------
    say("\n--- step 4: MultiROI.fromChannel ---")
    try:
        rebuilt = MultiROI()
    except Exception:
        try:
            rebuilt = MultiROI(cc)
        except Exception as exc:
            say("FAIL: could not construct a MultiROI (%s)" % exc)
            return
    made.append(rebuilt)
    try:
        rebuilt.fromChannel(tmp)
    except Exception:
        say("fromChannel raised:")
        say(traceback.format_exc())
        say("\nVERDICT: route B's second half fails. Fall back to building each")
        say("piece as a ROI via Channel.getAsROIWithinRange and inserting those.")
        return

    say("fromChannel returned. getLabelCount() = %d (expected %d)"
        % (rebuilt.getLabelCount(), new_label))

    # ---- STEP 5: does the ANALYZER measure it? -----------------------------
    say("\n--- step 5: does the analyzer measure the rebuilt Multi-ROI? ---")
    try:
        m = tools.raw_measurements(rebuilt, channel)
        counts = m["voxel_count"]
        say("analyzer returned %d labels" % len(counts))

        ok_count = len(counts) >= new_label
        say("expected at least %d -> %s" % (new_label, "OK" if ok_count else "TOO FEW"))

        agree = True
        for l, want in expected.items():
            if l <= len(counts):
                got = int(counts[l - 1])
                match = abs(got - want) <= max(1, want // 1000)
                agree = agree and match
                say("  new label %d: analyzer %s voxels vs numpy %s -> %s"
                    % (l, format(got, ","), format(want, ","),
                       "match" if match else "MISMATCH"))
                say("     %.1f um3, sphericity %.3f, aspect %.2f"
                    % (got * vv, m["sphericity"][l - 1], m["aspect_ratio"][l - 1]))
            else:
                agree = False
                say("  new label %d: MISSING from the analyzer" % l)

        if target <= len(counts):
            got = int(counts[target - 1])
            match = abs(got - kept_count) <= max(1, kept_count // 1000)
            agree = agree and match
            say("  label %d: analyzer %s voxels vs numpy %s -> %s"
                % (target, format(got, ","), format(kept_count, ","),
                   "match" if match else "MISMATCH"))

        total_before = sum(cc.getLabelSize(i) for i in range(1, n0 + 1))
        total_after = int(counts.sum())
        say("  total labelled voxels: %s before, %s after (should be equal)"
            % (format(total_before, ","), format(total_after, ",")))

        say("")
        if ok_count and agree:
            say("VERDICT: ROUTE B WORKS. numpy -> Channel -> MultiROI.fromChannel,")
            say("and the analyzer measures the result correctly. The split belongs")
            say("in Dragonfly and nothing downstream has to change.")
        else:
            say("VERDICT: route B builds the object but the measurements do not")
            say("agree with numpy. Do not wire this in until that is understood.")
    except Exception:
        say("the analyzer raised:")
        say(traceback.format_exc())
        say("VERDICT: cannot measure a Multi-ROI built this way.")


if __name__ == "__main__":
    main()
