""" Re-run the PYTHON analysis for every section, from Dragonfly data already on
    disk, then rebuild the master.

    For when a calculation changes and the numbers need to catch up. Nothing here
    touches Dragonfly: it reads the per-section CSVs in data/<stem>/ that previous
    runs already wrote, so a full pass is seconds per section rather than minutes.

    This is df_pipeline.py --from-stage analysis for everything at once, without
    having to name all 66 sections on the command line.

    WHAT IT CHANGES
      per_section/<stem>/   the enriched tables, summary and log, overwritten
      per_fiber/<fiber>.csv rebuilt
      master_spreadsheet    Fiber_Summary rebuilt from scratch with the new numbers
      run_history.csv       one row appended PER SECTION, as with any run

    The history append is worth thinking about before you run it. The Duplicates
    tab lists every run of any section run more than once, so a full re-analysis
    makes every section a duplicate and the tab grows to hold your entire history.
    That is the designed behaviour, not a bug, but --no-history is there if you
    would rather this pass not count as a run.

    A section that fails does not stop the others. Failures are collected, printed
    at the end, and appended to run_failures.csv like any other run.
"""

import argparse
import glob
import os
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

import python_analysis as pa
from writing import rebuild_master, append_failures, MASTER_XLSX


DATA_DIR = PROJECT_ROOT / "data"


def runnable_stems():
    """ Every section with the two inputs the analysis actually requires.

        fiber and nuclei are required; the nucleoli table and the fiber mask are
        optional, and a section missing them still analyzes (with fewer columns),
        which is why they are not checked here.   """
    out = []
    for folder in sorted(p for p in DATA_DIR.glob("*") if p.is_dir()):
        stem = folder.name
        if (folder / f"{stem}_fiber.csv").exists() and (folder / f"{stem}_nuclei.csv").exists():
            out.append(stem)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Re-run the Python analysis for every section and rebuild the master.")
    ap.add_argument("--only", action="append", default=[], metavar="STEM",
                    help="limit to this section. Repeatable.")
    ap.add_argument("--dry-run", action="store_true",
                    help="list what would run and stop")
    ap.add_argument("--no-history", action="store_true",
                    help="do not append a run_history row per section, so this pass "
                         "does not turn every section into a Duplicates entry")
    ap.add_argument("--keep-going", action="store_true", default=True,
                    help="carry on after a section fails (the default)")
    args = ap.parse_args(argv)

    stems = runnable_stems()
    if args.only:
        wanted = set(args.only)
        missing = wanted - set(stems)
        if missing:
            ap.error("no data/ folder with the required CSVs for: %s"
                     % ", ".join(sorted(missing)))
        stems = [s for s in stems if s in wanted]

    if not stems:
        print("nothing to run -- no section in data/ has both a fiber and a nuclei CSV")
        return 1

    print("%d section(s) to analyze" % len(stems))
    if args.dry_run:
        for s in stems:
            print("  " + s)
        return 0

    # Checked up front rather than after twenty minutes of work, the same way the
    # pipeline does it.
    locked = MASTER_XLSX.with_name("~$" + MASTER_XLSX.name)
    if locked.exists():
        print("\n%s is open in Excel. Close it first -- the rebuild at the end "
              "would fail and the whole pass would be wasted." % MASTER_XLSX.name)
        return 3

    # Suppressing the history row means suppressing the append, not faking it.
    if args.no_history:
        import writing
        writing.append_history = lambda row: None
        print("--no-history: run_history will not be touched")

    started = time.time()
    ok, failed = [], []
    for i, stem in enumerate(stems, start=1):
        print("[%d/%d] %s" % (i, len(stems), stem), flush=True)
        try:
            pa.run_fiber(stem)
            ok.append(stem)
        except Exception as exc:
            failed.append((stem, "%s: %s" % (type(exc).__name__, exc)))
            print("   FAILED -- %s: %s" % (type(exc).__name__, exc))
            if not args.keep_going:
                break

    # Rebuilt even when some sections failed: the ones that worked should still
    # reach the master, and a section that failed keeps its previous row rather
    # than vanishing.
    print("\nrebuilding the master from every per-section summary on disk")
    try:
        rebuild_master()
    except Exception:
        print(traceback.format_exc())
        print("MASTER NOT REBUILT -- the per-section files are still updated")
        _report(ok, failed, started)
        return 3

    if failed:
        append_failures([{
            "run_utc": datetime.utcnow().isoformat(timespec="seconds"),
            "run_id": "reanalyze_all",
            "stem": stem,
            "stage": "analysis",
            "error": msg,
            "log": str(PROJECT_ROOT / "Dragonfly Analysis" / "output_data"
                       / "per_section" / stem / ("%s_run.log" % stem)),
        } for stem, msg in failed])

    _report(ok, failed, started)
    return 2 if failed else 0


def _report(ok, failed, started):
    print("\n" + "=" * 60)
    print("analyzed %d, failed %d  |  %.1f min"
          % (len(ok), len(failed), (time.time() - started) / 60))
    for stem, msg in failed:
        print("  %-26s %s" % (stem, msg))
    print("=" * 60)


if __name__ == "__main__":
    sys.exit(main())
