"""
df_fiber_queue.py -- runs a whole queue of fibers inside ONE Dragonfly session.

Runs in DRAGONFLY's bundled Python (3.10, pandas 1.5.3, numpy 1.22).
No 3.11+ syntax, no numpy 2 idioms, stdlib only.

    df_fiber_queue.main(r"...\\_run\\<run_id>\\queue.json")

or, as df_macro_entry does it, with the path in the MYO_QUEUE environment
variable. Reads the queue, calls df_process_segmentation.main() once per job, writes progress
as it goes.

WHY THE LOOP LIVES HERE AND NOT IN df_pipeline
    Dragonfly takes 200-240 seconds to start. Launching it once per fiber would
    spend ~2.7 hours of pure startup on a 40-fiber run. One session, one launch,
    N fibers.

WHY main() MUST NEVER RAISE
    A macro that raises is caught by Dragonfly's macro player, which shows its
    window and leaves the app open forever -- no crash, no exit code, and a
    master that is polling for status files waits until its timeout. So every
    failure is caught, recorded, and turned into a normal return.

    df_process_segmentation.main() re-raises by design. Containing that is this file's job:
    one fiber blowing up must not end the batch.
"""

import json
import os
import sys
import time
import traceback
from datetime import datetime

import df_process_segmentation

QUEUE_ENV = "MYO_QUEUE"
DEFAULT_QUEUE = (r"C:\Users\Dreyer Lab\Desktop\3D_Analysis_Pipeline"
                 r"\Dragonfly Analysis\_run\current_queue.json")


def _write_json(path, payload):
    """Best effort. A batch must never die because a progress file was locked."""
    try:
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)
    except Exception:
        pass


def _log(run_root, msg):
    line = "%s  %s" % (datetime.utcnow().strftime("%H:%M:%S"), msg)
    print(line)
    try:
        with open(os.path.join(run_root, "df_fiber_queue.log"), "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
    except Exception:
        pass


def biopsy_folder(stems):
    """ The per-biopsy subfolder these sessions belong in.

        1_BL_R_Fiber5-1_01  ->  Subject_1_BL_R-Analysis

        Everything in one run normally shares subject, timepoint and leg, so this
        keeps each biopsy's session files together instead of letting every
        subject pile into one folder. Taken from the FIRST stem: if a queue ever
        mixed biopsies the group would still land somewhere sensible rather than
        failing.   """
    head = stems[0].split("_Fiber")[0]
    return "Subject_%s-Analysis" % head


def session_name(stems):
    """ A filename describing which sections are inside.

        Every section in a group shares its subject, timepoint and leg, so that
        prefix appears once and the fiber range follows:

            1_D3_L_Fiber1-1_01-to-Fiber3-1_02.ORSSession

        Falls back to the plain first and last stem if they do not share a prefix,
        which happens only if a queue mixes subjects.   """
    first, last = stems[0], stems[-1]
    if first == last:
        return first
    marker = "_Fiber"
    head = first.split(marker)[0]
    if marker in first and marker in last and last.startswith(head + marker):
        return "%s_Fiber%s-to-Fiber%s" % (head, first.split(marker, 1)[1],
                                          last.split(marker, 1)[1])
    return "%s-to-%s" % (first, last)


def save_and_clear_session(run_root, sessions_dir, stems):
    """ Write the loaded objects to one .ORSSession, then drop them from memory.

        WHY NOT A REAL NEW SESSION. Dragonfly's own New Session calls
        WorkingContext.deleteAllContexts() and then re-runs OrsBootstrap, which
        tears down and rebuilds every plugin context -- including the one this
        macro is running inside. Model.deleteAllObjects has the same problem: both
        of its call sites immediately rebuild the main window. Saving and then
        deleting the data objects is what Dragonfly's own shipped batch example
        does, and it gives the same result: each file holds only its own fibers.

        STAGED WRITE. saveSessionToFile writes straight to the path it is given,
        with no temporary file, so a failure part way through leaves a truncated
        .ORSSession where a good one used to be. It is written beside the target
        and swapped in with os.replace only once the save reports success.

        RE-RUNS OVERWRITE, and say so. A session is a viewing artifact, not a
        result: the measurements live in the CSVs and the workbook, which keep
        superseded runs in their Duplicates tab. A session from an older run was
        made with different settings, so keeping both would leave two files that
        look equivalent and are not. At 13 GB each, versioning them would also
        fill a drive in a few re-runs. The replacement is logged with the old
        file's size and date so it is never silent.

        NEVER RAISES. This module's contract is that main() does not raise, and a
        session file is a convenience -- every measurement is already on disk by
        the time this runs. A failure here is logged and the batch continues.   """
    try:
        from OrsPythonPlugins.OrsSessionManager.OrsSessionManager import OrsSessionManager
    except Exception as exc:
        _log(run_root, "session save unavailable (%s) -- continuing without it" % exc)
        return

    name = session_name(stems)
    folder = os.path.join(sessions_dir, biopsy_folder(stems))
    final = os.path.join(folder, name + ".ORSSession")
    staging = os.path.join(folder, name + ".saving.ORSSession")

    try:
        if not os.path.isdir(folder):
            os.makedirs(folder)
        for leftover in (staging,):
            if os.path.exists(leftover):
                os.remove(leftover)

        started = time.time()
        result = OrsSessionManager.saveSessionToFile(staging, None)
        if result != 0 or not os.path.exists(staging):
            _log(run_root, "session save FAILED for %s (code %s)" % (name, result))
            if os.path.exists(staging):
                os.remove(staging)
        else:
            # os.replace, NOT remove-then-rename. The earlier version deleted the
            # old file first, which left a window where neither existed -- undoing
            # the whole point of staging the write. os.replace swaps atomically on
            # Windows, so there is always one complete file at that path.
            replaced = None
            if os.path.exists(final):
                replaced = (os.path.getsize(final) / 1e9,
                            time.strftime("%Y-%m-%d %H:%M",
                                          time.localtime(os.path.getmtime(final))))
            os.replace(staging, final)
            if replaced:
                # Said out loud, the way the workbook records a superseded run.
                # A session is a viewing artifact and the newest one should win,
                # but silently destroying 13 GB deserves a line in the log.
                _log(run_root, "  replaced an existing session (%.1f GB from %s)"
                     % replaced)
            size_gb = os.path.getsize(final) / 1e9
            _log(run_root, "session saved: %s/%s  (%d section(s), %.1f GB, %.0fs)"
                 % (biopsy_folder(stems), os.path.basename(final), len(stems),
                    size_gb, time.time() - started))
    except BaseException as exc:
        _log(run_root, "session save errored for %s: %s" % (name, exc))
        _log(run_root, traceback.format_exc())

    # Clear regardless of whether the save worked. The point of the group boundary
    # is to stop memory growing across a long run, and a failed save is not a
    # reason to carry 30 GB into the next group.
    try:
        objects = list(OrsSessionManager.getSessionDataObjects())
        released = 0
        for obj in reversed(objects):
            try:
                obj.deleteObject()
                released += 1
            except Exception:
                pass
        _log(run_root, "released %d session object(s)" % released)
    except BaseException as exc:
        _log(run_root, "could not release session objects: %s" % exc)


def main(queue_path=None):
    """ Run every job in the queue. Returns 0 if the batch completed (even with
        failed fibers), 1 if the queue itself could not be read.

        Resolution order mirrors df_process_segmentation.load_job: explicit arg, then the
        environment variable, then a fixed default. The env var is the channel
        that matters -- -play_macro accepts an [argument_path] but never
        delivers it to the macro, measured 2026-09-11.   """

    started = time.time()
    run_root = ""

    try:
        queue_path = queue_path or os.environ.get(QUEUE_ENV) or DEFAULT_QUEUE
        with open(queue_path, "r", encoding="utf-8") as fh:
            queue = json.load(fh)

        run_root = os.path.dirname(queue_path)
        jobs = queue.get("jobs", [])

        # The master kills Dragonfly by PID when the queue drains -- never by
        # image name, which would also kill a user's own interactive session.
        # The pid Popen sees is the splash launcher; THIS is the real one.
        try:
            with open(os.path.join(run_root, "dragonfly_pid.txt"), "w") as fh:
                fh.write(str(os.getpid()))
        except Exception:
            pass

        _log(run_root, "=" * 60)
        _log(run_root, "batch start: %d job(s), pid %d" % (len(jobs), os.getpid()))

        progress_path = os.path.join(run_root, "batch_progress.json")
        finished = []

        # Session batching. Every N fibers the loaded objects are written to one
        # .ORSSession file and then dropped from memory, so each saved file holds
        # only its own fibers and the next group starts clean.
        #
        # Zero or missing turns it off and everything accumulates as before.
        batch_size = queue.get("session_batch_size") or 0
        sessions_dir = queue.get("sessions_dir")
        batch_stems = []

        for index, job_path in enumerate(jobs):
            # Read the stem for reporting. If the job file itself is unreadable
            # there is nothing to run, so record it and move on.
            try:
                with open(job_path, "r", encoding="utf-8") as fh:
                    stem = json.load(fh).get("stem", "?")
            except Exception as exc:
                _log(run_root, "job %d unreadable: %s" % (index, exc))
                finished.append({"stem": "?", "job": job_path, "state": "failed",
                                 "error": "unreadable job file: %s" % exc})
                continue

            _write_json(progress_path, {
                "run_id": queue.get("run_id"),
                "total": len(jobs), "index": index, "current_stem": stem,
                "started_utc": datetime.utcnow().isoformat(timespec="seconds"),
                "finished": finished,
            })
            _log(run_root, "--- [%d/%d] %s" % (index + 1, len(jobs), stem))

            fiber_started = time.time()
            try:
                df_process_segmentation.main(job_path)
                state, error = "ok", None
            except BaseException as exc:
                # BaseException, not Exception: df_process_segmentation re-raises whatever it
                # caught, and a KeyboardInterrupt or MemoryError from one fiber
                # still must not take the remaining fibers down with it.
                state = "failed"
                error = "%s: %s" % (type(exc).__name__, exc)
                _log(run_root, "FAILED %s -- %s" % (stem, error))
                _log(run_root, traceback.format_exc())

            finished.append({"stem": stem, "job": job_path, "state": state,
                             "seconds": round(time.time() - fiber_started, 1),
                             "error": error})
            _log(run_root, "%s %s in %.1fs" % (stem, state, time.time() - fiber_started))

            # Save and clear at every Nth fiber, and again after the last one so a
            # trailing partial group is not lost. A failed fiber still counts
            # toward the group: it may have loaded images before it died, and
            # those need releasing too.
            if batch_size and sessions_dir:
                batch_stems.append(stem)
                if len(batch_stems) >= batch_size or index == len(jobs) - 1:
                    save_and_clear_session(run_root, sessions_dir, batch_stems)
                    batch_stems = []

        ok = len([f for f in finished if f["state"] == "ok"])
        _write_json(os.path.join(run_root, "batch_done.json"), {
            "state": "done",
            "total": len(jobs), "ok": ok, "failed": len(finished) - ok,
            "seconds": round(time.time() - started, 1),
            "finished_utc": datetime.utcnow().isoformat(timespec="seconds"),
            "fibers": finished,
        })
        _log(run_root, "batch done: %d ok, %d failed, %.1fs"
             % (ok, len(finished) - ok, time.time() - started))
        return 0

    except BaseException as exc:
        # The queue could not be read, or something outside the per-fiber try
        # broke. Still write batch_done so the master stops waiting instead of
        # sitting on its timeout for an hour.
        detail = "%s: %s" % (type(exc).__name__, exc)
        if run_root:
            _log(run_root, "BATCH CRASHED: %s" % detail)
            _log(run_root, traceback.format_exc())
            _write_json(os.path.join(run_root, "batch_done.json"),
                        {"state": "crashed", "error": detail,
                         "seconds": round(time.time() - started, 1)})
        else:
            print("df_fiber_queue could not even read its queue: %s" % detail)
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else None))
