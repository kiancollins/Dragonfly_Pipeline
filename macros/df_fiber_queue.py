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
