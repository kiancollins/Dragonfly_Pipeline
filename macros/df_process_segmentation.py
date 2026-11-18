"""
df_process_segmentation.py -- the Dragonfly half of the pipeline.

Runs inside DRAGONFLY's bundled Python (3.10, pandas 1.5.3, numpy 1.22).
No 3.11+ syntax, no numpy 2 idioms.

    import sys; sys.path.insert(0, r"...\\3D_Analysis_Pipeline\\macros")
    import df_process_segmentation; df_process_segmentation.main()

Reads one job file, does everything Dragonfly-side, writes a status file:

    import both TIFs -> assert calibration
    SF model on DAPI            -> Fiber + Nucleus classes
    N  model on [NUCLEOLIN, DAPI]    -> Nucleolus class        (order matters, see below)
    per class: remove islands -> separate objects -> measure -> CSV
    fiber mask -> .dat/.raw
    status json

WHY THE STATUS FILE MATTERS
    A macro that raises is caught by Dragonfly's macro player, which shows its
    window and leaves the app open forever. No crash, no exit code. So the ONLY
    reliable completion signal is this file appearing, and the finally block must
    always write it -- including on failure, with the traceback.
"""

import json
import os
import sys
import time
import traceback
from datetime import datetime

import df_segmentation_tools

# ---------------------------------------------------------------- constants --
# N_model_11 takes the NUCLEOLUS channel FIRST. Settled empirically on 18-11:
# [nucleolin, dapi] gives 51 nucleoli above 2 um in a 2.2 um median band, matching
# 18-9's validated 46 at 2.5-2.9. [dapi, nucleolin] gives 15 specks and NOTHING above
# 2 um. Judge a model's input order by the class it exists to find -- the fiber
# class agrees with the WRONG order to 0.01%, which is how this got called
# backwards once already.
SF_MODEL_ID = "c41758cfa71611f18aa0fa756ed9a1e2"   # SF_model1_12: fiber + nuclei, 1 input  [dapi]
N_MODEL_ID  = "3da768abb90f11f1bae5c37be78c3471"   # N_model1_16: nucleoli, 2 inputs [nucleolin, dapi]

JOB_PATH_ENV = "MYO_JOB"
DEFAULT_JOB = (r"C:\Users\Dreyer Lab\Desktop\3D_Analysis_Pipeline"
               r"\Dragonfly Analysis\_run\current_job.json")

# Objects bigger than this are suspicious: both validated fibers top out at
# 11.4 um ESD, so anything much larger is probably two nuclei fused. Flagged in
# the status file rather than split, because splitting silently is worse than
# reporting an anomaly. See CURRENT_STATE on the watershed question.
FUSION_FLAG_ESD_UM = 13.0


class StdoutToLog(object):
    """Stands in for sys.stdout while one section runs, so every print() -- including
       the ones inside df_segmentation_tools -- is appended to that section's df_process_segmentation.log.
       Under -play_macro there is no console, so without this those messages are lost.

       log_path   the section's df_process_segmentation.log (Stage.log_path)
       original   the sys.stdout this replaces. Text is passed on to it too, so a
                  section run by hand in Dragonfly's Python console still prints
                  there. None under -play_macro, and then it is skipped."""

    def __init__(self, log_path, original):
        self.log_path = log_path
        self.original = original

    def write(self, text):
        # never raise: a logging problem must not be what kills a section
        try:
            with open(self.log_path, "a", encoding="utf-8") as fh:
                fh.write(text)
        except Exception:
            pass
        if self.original is not None:
            try:
                self.original.write(text)
            except Exception:
                pass
        return len(text)

    def flush(self):
        if self.original is not None:
            try:
                self.original.flush()
            except Exception:
                pass


class Stage(object):
    """Holds the run's state so the phases can share it and the finally block
       can report whatever got as far as being measured."""

    def __init__(self, job):
        self.job = job
        self.stem = job["stem"]
        self.out_dir = job["out_dir"]
        self.started = time.time()
        self.artifacts = {}
        self.checks = []
        self.log_path = os.path.join(job["run_dir"], "df_process_segmentation.log")
        self.beat_path = os.path.join(job["run_dir"], "df_heartbeat.txt")
        self.channels = {}
        self.segs = {}

    # -- logging -------------------------------------------------------------
    def log(self, msg):
        # print only -- main() points sys.stdout at StdoutToLog, which appends it to
        # df_process_segmentation.log. Writing the file here as well would log every line twice.
        print("%s  %s" % (datetime.utcnow().strftime("%H:%M:%S"), msg))

    def beat(self, phase):
        """Rewrite the heartbeat. The master polls this to tell 'still working'
           from 'a modal dialog is waiting for a human', which no wall-clock
           timeout can distinguish."""
        self.log("--- %s" % phase)
        try:
            with open(self.beat_path, "w", encoding="utf-8") as fh:
                fh.write("%s %s\n" % (datetime.utcnow().isoformat(timespec="seconds"), phase))
        except Exception:
            pass

    def check(self, name, passed, value, expected, fatal=True):
        self.checks.append({"check": name, "value": value, "expected": expected,
                            "passed": bool(passed), "fatal": bool(fatal)})
        if not passed:
            msg = "%s FAILED: got %s, expected %s" % (name, value, expected)
            self.log(msg)
            if fatal:
                raise RuntimeError(msg)
        else:
            self.log("%s ok (%s)" % (name, value))



# ------------------------------------------------------------------- phases --
def load_job(path=None):
    path = path or os.environ.get(JOB_PATH_ENV) or DEFAULT_JOB
    with open(path, "r", encoding="utf-8") as fh:
        job = json.load(fh)
    # The nucleoli channel was called "pax7" until the stain was correctly
    # identified as NUCLEOLIN (2026-09-11). nucleolin_path is read with .get()
    # below, so a job file still carrying the old key would silently yield no
    # nucleolin channel, skip phase_segment's N model, and finish "ok" with zero
    # nucleoli. Fail loudly instead of quietly producing a wrong run.
    if "pax7_path" in job:
        raise KeyError("job file uses the old key 'pax7_path' -- rename it to "
                       "'nucleolin_path'. The nucleoli stain is nucleolin, not PAX7.")
    job.setdefault("run_dir", os.path.dirname(path))
    job.setdefault("split_method", "cc")
    job.setdefault("nuclei_debris_um3", df_segmentation_tools.NUCLEI_DEBRIS_UM3)
    job.setdefault("fiber_debris_um3", df_segmentation_tools.FIBER_DEBRIS_UM3)
    job.setdefault("do_nucleoli", True)
    # OFF by default. Dropping the published channels and segmentations frees the
    # session, but then inspecting a suspicious fiber means re-running ~3 min of
    # inference. Only worth turning on if a long batch actually runs out of memory.
    job.setdefault("cleanup_session", False)
    # Write each segmentation to .ORSObject so a fiber can be reloaded and looked at
    # WITHOUT re-inference, even after cleanup_session or a restart.
    job.setdefault("save_segmentation", False)
    return job


# Peak over background, below which a channel is called dim. PROVISIONAL.
#
# Measured on six nucleolin channels with the exact sampling below:
#
#   1_D3_L_Fiber7-2_01   6.82        1_D3_L_Fiber2-1_01   11.30
#   1_D3_L_Fiber7-2_02   8.92        1_D3_L_Fiber1-1_01   13.70
#   1_D3_L_Fiber7-2_03   7.24        1_D3_L_Fiber9-1_01   19.76
#
# The three on the left are the fiber that produced almost no nucleoli across all
# three of its sections. 10 sits in the gap with margin on both sides, which is
# why it is not 9.
#
# Six sections is not a validated threshold, and peak is a single-voxel statistic
# and therefore noisy. This is set to warn on what is clearly wrong rather than to
# catch everything. The recorded columns are what make a better rule possible once
# a full subject has been measured, so revisit after the first 57 sections.
DIM_CHANNEL_PEAK_RATIO = 10.0

# Evenly spaced z slices to sample for the intensity statistics. The full volume
# is ~688 million voxels and percentiles over it are slow; 9 slices is ~37
# million, fast and representative of a stain that varies smoothly through depth.
INTENSITY_SLICES = 9


def channel_stats(ch):
    """ Background, p99, p99.9 and peak for one channel, from sampled slices.

        Why these four. On the six sections measured, BACKGROUND SAYS NOTHING --
        it was 111 to 114 on every one, good and bad alike. What separated the
        failed fiber was the signal above it: its peak ran 344 to 990 where
        healthy sections ran 1102 to 1534. So the useful quantity is the ratio of
        peak to background, and the four raw numbers are recorded so a better
        rule can be derived later without re-running anything.

        Returns a dict, or None if the array cannot be read -- this is diagnostic,
        and must never be the reason a section fails.   """
    import numpy

    try:
        arr = ch.getNDArray()
        n_z = arr.shape[0]
        idx = sorted(set(int(round(i)) for i in
                         numpy.linspace(0, n_z - 1, min(INTENSITY_SLICES, n_z))))
        sample = numpy.concatenate([numpy.asarray(arr[i]).ravel() for i in idx])
        background = float(numpy.median(sample))
        p99, p999 = [float(v) for v in numpy.percentile(sample, [99, 99.9])]
        peak = float(sample.max())
        return {"background": background, "p99": p99, "p999": p999, "peak": peak,
                "peak_over_background": peak / background if background else float("nan"),
                "slices_sampled": len(idx)}
    except Exception as exc:
        print("[df_process_segmentation] could not measure channel intensity: %s" % exc)
        return None


def write_channel_stats(st, stats_by_channel):
    """ One row per channel in data/<stem>/<stem>_channels.csv.

        The analysis stage reads data/<stem>/*.csv and never sees df_status.json,
        so the numbers need a file to travel in. Measured here rather than from
        the TIFs because the split images are deleted between subjects, and
        because this guarantees the numbers describe exactly the data that was
        segmented.   """
    import csv

    path = os.path.join(st.out_dir, "%s_channels.csv" % st.stem)
    fields = ["stem", "channel", "background", "p99", "p999", "peak",
              "peak_over_background", "slices_sampled", "dim"]
    try:
        with open(path, "w") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            for key, s in sorted(stats_by_channel.items()):
                row = {"stem": st.stem, "channel": key}
                row.update(s)
                row["dim"] = s["peak_over_background"] < DIM_CHANNEL_PEAK_RATIO
                writer.writerow(row)
        st.artifacts["channels_csv"] = path
        st.log("wrote %s" % os.path.basename(path))
    except Exception as exc:
        st.log("could not write the channel statistics (not fatal): %s" % exc)


def phase_import(st):
    st.beat("import")
    from ORSModel import Channel

    stats_by_channel = {}
    for key, path in (("dapi", st.job["dapi_path"]), ("nucleolin", st.job.get("nucleolin_path"))):
        if not path:
            continue
        ch = Channel.imread(path)
        ch.setTitle("%s_%s" % (st.stem, key.upper()))
        ch.publish()
        st.channels[key] = ch
        st.log("%s: %dx%dx%d  spacing %.5f %.5f %.5f"
               % (key, ch.getXSize(), ch.getYSize(), ch.getZSize(),
                  ch.getXSpacing(), ch.getYSpacing(), ch.getZSpacing()))

        # A channel whose calibration Dragonfly does not trust corrupts every
        # volume, every Feret and the whole centerline -- silently.
        st.check("%s spacing validity" % key,
                 ch.getSpacingXValidity() and ch.getSpacingYValidity() and ch.getSpacingZValidity(),
                 (ch.getSpacingXValidity(), ch.getSpacingYValidity(), ch.getSpacingZValidity()),
                 "(True, True, True)")
        st.check("%s spacing not default" % key,
                 not (ch.getXSpacing() == 1.0 and ch.getZSpacing() == 1.0),
                 (ch.getXSpacing(), ch.getZSpacing()), "not 1.0/1.0")

        # A weak stain does not fail anything. It produces a segmentation that
        # finds the few brightest real objects and then picks up noise everywhere
        # else, which looks plausible and is wrong. 1_D3_L_Fiber7-2 went that way
        # across all three sections and was only noticed because one of them
        # happened to find zero nucleoli and crash the join. NOT fatal: the
        # section still has usable nuclei, and the call on whether to keep it is
        # the user's.
        stats = channel_stats(ch)
        if stats is not None:
            stats_by_channel[key] = stats
            st.log("%s intensity: background %.0f  p99 %.0f  p99.9 %.0f  peak %.0f"
                   % (key, stats["background"], stats["p99"], stats["p999"], stats["peak"]))
            st.check("%s signal strength" % key,
                     stats["peak_over_background"] >= DIM_CHANNEL_PEAK_RATIO,
                     round(stats["peak_over_background"], 2),
                     ">= %.1f peak/background" % DIM_CHANNEL_PEAK_RATIO,
                     fatal=False)

    if stats_by_channel:
        write_channel_stats(st, stats_by_channel)

    if "nucleolin" in st.channels:
        d, p = st.channels["dapi"], st.channels["nucleolin"]
        st.check("channel dimensions match",
                 (d.getXSize(), d.getYSize(), d.getZSize()) ==
                 (p.getXSize(), p.getYSize(), p.getZSize()),
                 (p.getXSize(), p.getYSize(), p.getZSize()), "same as DAPI")


def one_segmentation(result, st, tag):
    """ applyModel's return changed shape in Dragonfly 2027.1.

        2025.1 returned a single segmentation. 2027.1 returns a LIST, because that
        release added applying several trained models at once -- its own docstring
        now says "The model output(s)" while still claiming a StructuredGrid rtype.
        Unhandled, this surfaces as

            AttributeError: 'list' object has no attribute 'setAsTemporaryObject'

        which is what both sections failed with on the first 2027 run.

        Accepts either shape so the macro runs on both versions. We apply exactly
        one model per call, so more than one output means an assumption broke and
        it is worth saying so rather than silently taking the first.   """
    if not isinstance(result, (list, tuple)):
        return result
    if not result:
        raise RuntimeError("%s: applyModel returned an empty list" % tag)
    if len(result) > 1:
        st.log("%s: applyModel returned %d outputs for one model, using the first"
               % (tag, len(result)))
    return result[0]


def stamp_provenance(st, seg, model, inputs, model_id):
    """ Write which model made this segmentation onto the segmentation itself.

        Dragonfly records this NOWHERE. A saved .ORSObject contains the title, the
        voxel spacing and the orientation, and no reference to the model at all --
        checked by searching a 13 MB N_seg for the model name and GUID, zero hits.
        The only automatic trace is the GUID in Dragonfly's ActionLog, which is a
        rolling file that turns over, so a session from a few weeks ago is simply
        unanswerable.

        setUserInfo comes from Managed, which MultiROI inherits through
        StructuredGrid and Node, and a saved file already carries a <UserInfo>
        element, so what is written here persists with the object and travels with
        the session.

        Read it back in Dragonfly's console with getUserInfoAsArray(), which
        returns flattened key, value pairs.

        The channel ORDER is stamped alongside the model because it changes the
        result as much as the model does and is just as invisible afterwards --
        see the note above N_MODEL_ID.

        Non-fatal: provenance is bookkeeping and must never cost a segmentation. """
    try:
        seg.setUserInfo("model_name", str(model.getName()))
        seg.setUserInfo("model_id", str(model_id))
        seg.setUserInfo("model_inputs", ", ".join(inputs))
        seg.setUserInfo("stem", st.stem)
        seg.setUserInfo("segmented_utc", datetime.utcnow().isoformat(timespec="seconds"))
    except Exception as exc:
        st.log("could not stamp provenance (not fatal): %s" % exc)


def phase_segment(st):
    st.beat("segment")
    from ORSServiceClass.segmentation.model.aiinterfacemethods import AIInterfaceMethods

    mgr = AIInterfaceMethods.getAIModelsManager()

    sf_id = st.job.get("sf_model_id", SF_MODEL_ID)
    sf = AIInterfaceMethods.getAIModel(mgr, sf_id)
    st.log("SF model: %s  (%s)" % (sf.getName(), sf_id))
    seg = AIInterfaceMethods.applyModel(sf, mgr, inputs=[st.channels["dapi"]], mask=None,
                                        useMarkedSlices=False,
                                        inputSettings=sf.getMultiSliceSettings(), progress=None)
    seg = one_segmentation(seg, st, "SF model")
    seg.setAsTemporaryObject(False)
    seg.setTitle("%s_SF_seg" % st.stem)
    stamp_provenance(st, seg, sf, ["DAPI"], sf_id)
    seg.publish()
    st.segs["sf"] = seg
    _report_classes(st, seg, "SF")
    for want in ("Fiber", "Nucleus"):
        st.check("SF has %s class" % want,
                 df_segmentation_tools.class_index(seg, want) is not None, want, "present")

    if st.job["do_nucleoli"] and "nucleolin" in st.channels:
        n_id = st.job.get("n_model_id", N_MODEL_ID)
        nm = AIInterfaceMethods.getAIModel(mgr, n_id)
        st.log("N model: %s  (%s)  (inputs = [NUCLEOLIN, DAPI])" % (nm.getName(), n_id))
        nseg = AIInterfaceMethods.applyModel(
            nm, mgr, inputs=[st.channels["nucleolin"], st.channels["dapi"]], mask=None,
            useMarkedSlices=False, inputSettings=nm.getMultiSliceSettings(), progress=None)
        nseg = one_segmentation(nseg, st, "N model")
        nseg.setAsTemporaryObject(False)
        nseg.setTitle("%s_N_seg" % st.stem)
        stamp_provenance(st, nseg, nm, ["NUCLEOLIN", "DAPI"], n_id)
        nseg.publish()
        st.segs["n"] = nseg
        _report_classes(st, nseg, "N")
        st.check("N has Nucleolus class",
                 df_segmentation_tools.class_index(nseg, "Nucleolus") is not None,
                 "Nucleolus", "present", fatal=False)


def _report_classes(st, seg, tag):
    total = seg.getXSize() * seg.getYSize() * seg.getZSize()
    for i in range(1, seg.getLabelCount() + 1):     # 1-based, INCLUSIVE
        size = seg.getLabelSize(i)
        st.log("  %s class %d %-12r %12d  %5.2f%%"
               % (tag, i, seg.getLabelName(i), size, 100.0 * size / total))


def phase_objects(st):
    st.beat("objects")
    dapi = st.channels["dapi"]

    # "cc" | "fastsplit" | "watershed" -- see df_segmentation_tools.objects. The
    # fiber never splits whatever this says; it is meant to be a single object.
    method = st.job.get("split_method", "cc")
    fs_params = {
        "erode_layers": st.job.get("fast_split_erode_layers",
                                   df_segmentation_tools.FAST_SPLIT_ERODE_LAYERS),
        "reserve_layers": st.job.get("fast_split_reserve_layers",
                                     df_segmentation_tools.FAST_SPLIT_RESERVE_LAYERS),
        "non_homogeneous": st.job.get("fast_split_non_homogeneous", True),
    }

    # Nucleoli stay on connected components. Fast Split ERODES, and a nucleolus is
    # far too small to survive it: the median one is 1.70 um across, which is 10.5
    # voxels in xy but only 4.2 voxels in z. Erode 20 layers and there is nothing
    # left. Measured on 2026-10-16 with erode 20 / reserve 4: nucleoli dropped
    # 46 -> 38 and 43 -> 31, total nucleolar volume fell 14% and 62%, and the
    # smallest surviving object came out at 0.00 um3 -- fragments, not objects.
    #
    # Nuclei are ~9 um ESD and have the depth to take it. Nucleoli do not, and they
    # are near-spherical and rarely fused anyway, so there is nothing to gain.
    nucleoli_method = st.job.get("nucleoli_split_method", "cc")

    plan = [("fiber", st.segs["sf"], "Fiber", st.job["fiber_debris_um3"], "cc"),
            ("nuclei", st.segs["sf"], "Nucleus", st.job["nuclei_debris_um3"], method)]
    if "n" in st.segs:
        plan.append(("nucleoli", st.segs["n"], "Nucleolus",
                     df_segmentation_tools.NUCLEOLI_DEBRIS_UM3, nucleoli_method))

    # A kept session (cleanup_session false) holds, per fiber: the two input
    # images, both segmentations, a contour mesh of the fiber ROI, and the
    # nuclei and nucleoli Multi-ROIs that went into the CSVs. The class ROIs
    # and the fiber objects are released.
    keep = not st.job.get("cleanup_session", False)

    for kind, seg, class_name, debris, split_method in plan:
        cc = df_segmentation_tools.objects(seg, class_name, dapi, tag=st.stem,
                                floor_um=(50.0 if kind == "fiber" else 5.0),
                                min_volume_um3=debris, method=split_method,
                                fast_split_params=fs_params, cleanup=True,
                                mesh_title=("%s_fiber_mesh" % st.stem
                                            if keep and kind == "fiber" else None))
        if cc is None:
            st.check("%s objects" % kind, False, 0, ">0", fatal=(kind != "nucleoli"))
            continue

        vv = dapi.getXSpacing() * dapi.getYSpacing() * dapi.getZSpacing()
        vols = [cc.getLabelSize(i) * vv for i in range(1, cc.getLabelCount() + 1)]
        vols = [v for v in vols if v > 0]
        st.check("%s object count" % kind, len(vols) > 0, len(vols), ">0",
                 fatal=(kind != "nucleoli"))

        if kind == "nuclei":
            esds = [pow(6.0 * v / 3.141592653589793, 1.0 / 3.0) for v in vols]
            big = [e for e in esds if e >= FUSION_FLAG_ESD_UM]
            # NOT fatal and NOT split. Both validated fibers top out at 11.4 um,
            # so a bigger object is probably two nuclei fused -- but splitting on
            # a guess is worse than reporting it. See CURRENT_STATE.
            st.check("nuclei possibly fused (ESD >= %.0f um)" % FUSION_FLAG_ESD_UM,
                     len(big) == 0, len(big), "0", fatal=False)

        path = os.path.join(st.out_dir, "%s_%s.csv" % (st.stem, kind))
        df_segmentation_tools.write_csv(cc, dapi, path, kind=kind)
        st.artifacts["%s_csv" % kind] = path

        # The measurements are on disk now. A batch cannot afford to hold a
        # full-volume object per class per fiber, so it is discarded -- unless the
        # session is being kept, where it is published as exactly what went into
        # the CSV.
        if keep and kind in ("nuclei", "nucleoli"):
            df_segmentation_tools.publish_as(cc, "%s_%s_objects" % (st.stem, kind))
        else:
            df_segmentation_tools.discard(cc)


def phase_save_segmentation(st):
    """ Persist the segmentations so a fiber stays inspectable without re-running
        the models. The CSVs carry every measurement, but only the voxels let you
        LOOK at a fiber that reported something odd. """
    if not st.job.get("save_segmentation"):
        return
    st.beat("save segmentation")
    for key, seg in st.segs.items():
        path = os.path.join(st.out_dir, "%s_%s_seg.ORSObject" % (st.stem, key.upper()))
        try:
            seg.atomicSaveAccordingToPreferences(path, False)
            size = os.path.getsize(path) if os.path.exists(path) else -1
            st.log("saved %s (%s bytes)" % (path, format(size, ",")))
            st.artifacts["%s_seg" % key] = path
        except Exception as exc:
            # Not fatal: the measurements are already on disk either way.
            st.log("could not save %s segmentation: %s" % (key, exc))


def phase_mask(st):
    st.beat("mask")
    path = os.path.join(st.out_dir, "fiber_%s_raw.dat" % st.stem)
    df_segmentation_tools.export_mask(st.segs["sf"], "Fiber", path)
    st.artifacts["mask_dat"] = path
    st.artifacts["mask_raw"] = path[:-4] + ".raw"

    # The NUCLEUS class as a second mask, so nuclei can be looked at and worked on
    # OUTSIDE Dragonfly -- rendering them in Python, and the touching-nuclei
    # splitting work in src/splitting.py. Exported HERE, before phase_objects, so
    # it is the raw class with NO island removal: every blob is present and the
    # debris floor stays a Python decision.
    #
    # Deliberately non-fatal. Nothing downstream reads this file -- the centerline
    # and every measurement come from the fiber mask and the Multi-ROIs -- so a
    # failure here must not cost a section that otherwise segmented fine.
    if st.job.get("export_nuclei_mask", True):
        nuclei_path = os.path.join(st.out_dir, "nuclei_%s_raw.dat" % st.stem)
        try:
            df_segmentation_tools.export_mask(st.segs["sf"], "Nucleus", nuclei_path)
            st.artifacts["nuclei_mask_dat"] = nuclei_path
            st.artifacts["nuclei_mask_raw"] = nuclei_path[:-4] + ".raw"
        except Exception as exc:
            st.log("could not export the nuclei mask (not fatal): %s" % exc)


# --------------------------------------------------------------------- main --
def write_status(st, state, error=None):
    path = os.path.join(st.job["run_dir"], "df_status.json")
    payload = {"stage": "dragonfly", "stem": st.stem, "state": state,
               "seconds": round(time.time() - st.started, 1),
               "finished": datetime.utcnow().isoformat(timespec="seconds"),
               "artifacts": st.artifacts, "checks": st.checks, "error": error}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    st.log("status -> %s (%s)" % (path, state))
    return path


def main(job_path=None):
    job = load_job(job_path)
    if not os.path.isdir(job["out_dir"]):
        os.makedirs(job["out_dir"])
    st = Stage(job)
    # From here on every print() lands in df_process_segmentation.log. Put back as the LAST line
    # of the finally below, so cleanup messages are captured too.
    original_stdout = sys.stdout
    sys.stdout = StdoutToLog(st.log_path, original_stdout)
    st.log("=" * 60)
    st.log("%s  split_method=%s" % (st.stem, job["split_method"]))

    try:
        phase_import(st)
        phase_segment(st)
        phase_save_segmentation(st)
        phase_mask(st)        # BEFORE measuring: frees the analyzer's peak memory
        phase_objects(st)
        write_status(st, "ok")
        return 0
    except BaseException as exc:
        st.log("FAILED: %s" % exc)
        st.log(traceback.format_exc())
        try:
            write_status(st, "failed", "%s: %s" % (type(exc).__name__, exc))
        except Exception:
            pass
        raise
    finally:
        # In the FINALLY, not the try. A fiber that raised still holds its two
        # ~650 MB channels and both segmentations, and across a 40-fiber batch
        # that accumulates until the session runs out of memory.
        #
        # The inner try matters: an exception here would REPLACE the real
        # traceback on its way out. write_status has already run by this point,
        # so the status file is on disk either way.
        # A batch run (cleanup_session true) releases the input images and both
        # segmentations. A kept session holds on to them, next to the fiber mesh
        # and the nuclei/nucleoli objects published in phase_objects.
        if job.get("cleanup_session", False):
            try:
                n = df_segmentation_tools.discard(*list(st.segs.values()),
                                       *list(st.channels.values()))
                st.log("released %d session object(s)" % n)
            except Exception as cleanup_exc:
                st.log("session cleanup failed: %s" % cleanup_exc)
        st.beat("done")
        sys.stdout = original_stdout


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else None))
