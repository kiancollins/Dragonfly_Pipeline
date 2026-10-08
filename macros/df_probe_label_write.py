""" Can a Python-computed split be written back into a Dragonfly Multi-ROI?

    This is the one unknown blocking the real fix. The splitting method is settled
    (src/splitting.py, waist depth 1.0 um with 0.3 um smoothing), and it was worked
    out off-line on an exported mask. But every nucleus measurement the pipeline
    uses -- volume, surface area, sphericity, Feret, centre of mass -- comes from
    Dragonfly's analyzer running on a Multi-ROI. So the split has to end up in the
    Multi-ROI, not in a numpy array beside it.

    Reading the installed API says this should work: the arrays Dragonfly hands back
    are live views, not copies (its own noise code assigns straight through
    getNDArray), and MultiROI has setLabelCount to declare the extra object. What
    reading cannot tell us is whether the ANALYZER picks up a rewritten label array.
    That is what this measures.

    SAFE BY CONSTRUCTION. It never touches a published object. It builds its own
    throwaway Multi-ROI from the Nucleus class, writes into that, and deletes it at
    the end. Nothing in the open session is modified.

    Run it from Dragonfly's Python console:

        import sys; sys.path.insert(0, r"C:\\Users\\Dreyer Lab\\Desktop\\3D_Analysis_Pipeline\\macros")
        import df_probe_label_write; df_probe_label_write.main()
"""

import os
import sys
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
    try:
        _run(h_um, sigma_um)
    except Exception:
        say("\nPROBE CRASHED:")
        say(traceback.format_exc())
    finally:
        _flush()


def _run(h_um, sigma_um):
    import numpy as np
    from scipy import ndimage
    from skimage.morphology import h_maxima
    from skimage.segmentation import watershed
    from OrsPythonPlugins.OrsVolumeROITools.OrsVolumeROITools import OrsVolumeROITools

    import df_segmentation_tools as tools

    say("=== can a Python split be written into a Multi-ROI? ===")
    say("h=%.2f um  sigma=%.2f um" % (h_um, sigma_um))
    say("")

    seg = find_nuclei_segmentation()
    if seg is None:
        say("FAIL: no Multi-ROI in this session has a 'Nucleus' class.")
        say("Run df_segmentation_tools.list_objects() to see what is loaded.")
        return
    say("found segmentation: %r" % seg.getTitle())

    # the channel is only needed for voxel spacing
    from ORSModel import Channel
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

    n0 = cc.getLabelCount()
    say("throwaway Multi-ROI built: %d labels" % n0)

    # ---- STEP 1: is the array a live view, or a copy? ------------------------
    say("\n--- step 1: is getNDArray writable? ---")
    arr = cc.getNDArray()
    say("array shape %s dtype %s" % (arr.shape, arr.dtype))

    # pick the biggest object and find a voxel belonging to it
    sizes = [(i, cc.getLabelSize(i)) for i in range(1, n0 + 1)]
    sizes = [s for s in sizes if s[1] > 0]
    target, target_vox = max(sizes, key=lambda s: s[1])
    say("largest object: label %d, %s voxels (%.1f um3)"
        % (target, format(target_vox, ","), target_vox * vv))

    probe_value = n0 + 1
    where = np.argwhere(arr == target)
    if len(where) == 0:
        say("FAIL: label %d does not appear in the array at all." % target)
        cc.deleteObject()
        return
    z, y, x = where[0]
    arr[z, y, x] = probe_value
    readback = cc.getNDArray()[z, y, x]
    writable = (readback == probe_value)
    say("wrote %d at (z=%d, y=%d, x=%d), read back %d -> %s"
        % (probe_value, z, y, x, readback,
           "LIVE VIEW, writes stick" if writable else "COPY, writes are lost"))
    arr[z, y, x] = target          # put it back

    if not writable:
        say("\nVERDICT: the array is a copy. The direct-write design will not work;")
        say("use Channel.fromNDArray plus MultiROI.insertLabeledMultiROI instead.")
        cc.deleteObject()
        return

    # ---- STEP 2: split one object and write the new label in -----------------
    say("\n--- step 2: write a real split in ---")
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
        say("write. Re-run with a smaller h to test the write path.")
        cc.deleteObject()
        return

    pieces = watershed(-edt, markers, mask=sub)
    vols = [(k, int((pieces == k).sum())) for k in range(1, n_seeds + 1)]
    vols = [v for v in vols if v[1] > 0]
    vols.sort(key=lambda v: -v[1])
    say("pieces: %s" % ", ".join("%.0f um3" % (c * vv) for _, c in vols))

    # keep the largest piece as the original label, move the rest to new labels
    new_label = n0
    moved = 0
    for k, count in vols[1:]:
        new_label += 1
        region = (pieces == k)
        block = arr[sl]
        block[region] = new_label
        arr[sl] = block
        moved += count
        say("  piece -> new label %d (%s voxels, %.1f um3)"
            % (new_label, format(count, ","), count * vv))

    say("declaring the new count: setLabelCount(%d)" % new_label)
    cc.setLabelCount(new_label)
    try:
        cc.setDataDirty()
        say("setDataDirty() ok")
    except Exception as exc:
        say("setDataDirty() unavailable or failed (%s) -- continuing" % exc)

    # ---- STEP 3: does the ANALYZER see the new objects? ---------------------
    say("\n--- step 3: does the analyzer re-measure? ---")
    say("getLabelCount() now reports %d (was %d)" % (cc.getLabelCount(), n0))

    sizes_after = {i: cc.getLabelSize(i) for i in range(1, cc.getLabelCount() + 1)}
    say("getLabelSize on the new labels: %s"
        % ", ".join("%d=%s" % (l, format(sizes_after.get(l, -1), ","))
                    for l in range(n0 + 1, new_label + 1)))

    try:
        m = tools.raw_measurements(cc, channel)
        counts = m["voxel_count"]
        say("analyzer returned %d labels" % len(counts))
        ok_len = len(counts) >= new_label
        say("expected at least %d -> %s" % (new_label, "OK" if ok_len else "TOO FEW"))
        for l in range(n0 + 1, new_label + 1):
            if l <= len(counts):
                say("  new label %d: %s voxels, %.1f um3, sphericity %.3f"
                    % (l, format(int(counts[l - 1]), ","),
                       counts[l - 1] * vv, m["sphericity"][l - 1]))
        say("  original label %d now: %s voxels (%.1f um3), was %s (%.1f um3)"
            % (target, format(int(counts[target - 1]), ","),
               counts[target - 1] * vv, format(target_vox, ","), target_vox * vv))

        shrank = counts[target - 1] < target_vox
        gained = ok_len and all(counts[l - 1] > 0 for l in range(n0 + 1, new_label + 1))
        say("")
        if shrank and gained:
            say("VERDICT: WORKS. The analyzer re-measured the rewritten labels.")
            say("The split belongs in Dragonfly and nothing downstream changes.")
        elif not shrank:
            say("VERDICT: the original label did not shrink, so the analyzer is")
            say("reading stale data. Use the insertLabeledMultiROI route instead.")
        else:
            say("VERDICT: new labels came back empty. Use the insertLabeledMultiROI")
            say("route instead.")
    except Exception:
        say("the analyzer raised:")
        say(traceback.format_exc())
        say("VERDICT: cannot re-measure after a direct write.")

    # ---- clean up ------------------------------------------------------------
    try:
        cc.deleteObject()
        say("\nthrowaway Multi-ROI deleted. Nothing in the session was modified.")
    except Exception as exc:
        say("\ncould not delete the throwaway Multi-ROI: %s" % exc)


if __name__ == "__main__":
    main()
