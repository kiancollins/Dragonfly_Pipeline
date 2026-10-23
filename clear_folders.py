""" Empty the staging folders between subjects, with a confirmation you have to read.

    Running a new subject means clearing raw_data and the two split-image folders
    first. That is 78 GB of deletions done by hand, against folders whose names
    differ by one word, and getting it wrong costs a Fiji re-run or a re-copy from
    24_Wu_Data.

    WHAT IT CHANGES
      Dragonfly Analysis/raw_data/                    every file
      Dragonfly Analysis/input_data/DAPI-nuclei/      every file
      Dragonfly Analysis/input_data/NUCLEOLIN-nucleoli/

    The folders themselves are never removed, only their contents, so the layout
    the pipeline expects survives. Nothing outside these three folders is touched.

    It does NOT move ND2 files to vault. Every source image now lives in
    Desktop\\24_Wu_Data, so the copy in raw_data is disposable and a move would only
    shuffle 78 GB from one folder to another. Worth revisiting if that changes.

      python clear_staging.py                 both, asking before each
      python clear_staging.py --raw           just the ND2 files
      python clear_staging.py --input         just the split images
      python clear_staging.py --dry-run       show what would go, change nothing
"""

import argparse
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent
sys.path.insert(0, str(PROJECT_ROOT))

# Imported rather than redefined so these can never drift from the folders the
# pipeline actually reads and writes.
from df_pipeline import RAW_DIR, DAPI_DIR, NUCLEOLIN_DIR

# How many filenames to print in full before collapsing to a count. Enough to see
# which subject you are about to delete, short enough that the prompt stays on
# screen -- a confirmation you have to scroll past is a confirmation you stop
# reading.
SHOW_FILES = 8


def human(n_bytes: int) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n_bytes < 1024 or unit == "TB":
            return f"{n_bytes:.1f} {unit}" if unit != "B" else f"{n_bytes} B"
        n_bytes /= 1024.0


def contents(folder: Path) -> list:
    """ Files directly in this folder, sorted. Subdirectories are ignored and left
        alone: input_data holds two channel folders and clearing the parent must
        not take them with it. """
    if not folder.is_dir():
        return []
    return sorted(p for p in folder.iterdir() if p.is_file())


def busy() -> str:
    """ Which of Dragonfly or Fiji is running, if either.

        Clearing the inputs out from under a running segmentation produces a
        failure a long way from its cause, so it is worth one cheap check. Returns
        an empty string when nothing is running, or when the check itself cannot
        run -- an unavailable tasklist should not block a legitimate clear. """
    try:
        out = subprocess.run(["tasklist"], capture_output=True, text=True,
                             timeout=15).stdout.lower()
    except Exception:
        return ""
    found = [name for name, needle in (("Dragonfly", "dragonfly"), ("Fiji", "fiji"))
             if needle in out]
    return " and ".join(found)


def describe(folder: Path, label: str) -> tuple:
    """ Print what is in a folder. Returns (files, total_bytes). """
    files = contents(folder)
    total = sum(f.stat().st_size for f in files)
    print(f"\n{label}")
    print(f"  {folder}")
    if not files:
        print("  already empty")
        return files, 0
    print(f"  {len(files)} file(s), {human(total)}")
    for f in files[:SHOW_FILES]:
        print(f"    {f.name}")
    if len(files) > SHOW_FILES:
        print(f"    ... and {len(files) - SHOW_FILES} more")
    return files, total


def clear(folder: Path, label: str, assume_yes: bool, dry_run: bool) -> int:
    """ Describe, confirm, then delete the FILES in one folder. Returns how many
        were removed. """
    files, total = describe(folder, label)
    if not files:
        return 0
    if dry_run:
        print(f"  --dry-run: would delete {len(files)} file(s), {human(total)}")
        return 0

    if not assume_yes:
        names = ", ".join(f.name for f in files[:SHOW_FILES])
        if len(files) > SHOW_FILES:
            names += f", and {len(files) - SHOW_FILES} more"
        print(f"\nAre you sure you want to clear {folder}?")
        print(f"This includes: {names}.")
        try:
            answer = input("Y/N: ").strip()
        except EOFError:
            answer = ""
        if answer not in ("Y", "y"):
            print("  skipped")
            return 0

    removed = 0
    for f in files:
        try:
            f.unlink()
            removed += 1
        except Exception as exc:
            print(f"  could not delete {f.name}: {exc}")
    print(f"  deleted {removed} of {len(files)} file(s), {human(total)}")
    return removed


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Clear the staging folders before running a new subject.")
    ap.add_argument("--raw", action="store_true",
                    help="only the ND2 files in raw_data")
    ap.add_argument("--input", action="store_true",
                    help="only the split images in input_data")
    ap.add_argument("--dry-run", action="store_true",
                    help="show what would be deleted and stop")
    ap.add_argument("--yes", action="store_true",
                    help="do not ask. For scripts; think before using it by hand")
    args = ap.parse_args(argv)

    # Neither flag means both, which is the usual case when swapping subjects.
    do_raw = args.raw or not (args.raw or args.input)
    do_input = args.input or not (args.raw or args.input)

    running = busy()
    if running and not args.dry_run:
        print(f"\n{running} is running. Clearing the staging folders mid-run would "
              f"break it.\nClose it first, or use --dry-run to look without deleting.")
        return 3

    targets = []
    if do_raw:
        # RAW_DIR follows MYO_RAW_DIR, which --raw-dir points at a biopsy folder on
        # an external drive. Those ND2 files are the SOURCE DATA, not a staging
        # copy, and this script must never be the thing that deletes them.
        try:
            RAW_DIR.resolve().relative_to(PROJECT_ROOT.resolve())
            inside_project = True
        except ValueError:
            inside_project = False

        if inside_project:
            targets.append((RAW_DIR, "RAW ND2 FILES"))
        else:
            print(f"\nREFUSING to clear {RAW_DIR}")
            print("That is outside the project, so it is source data rather than a "
                  "staging copy.")
            print("Delete it by hand if you really mean to.")
            if not do_input:
                return 3
    if do_input:
        targets.append((DAPI_DIR, "SPLIT IMAGES, DAPI"))
        targets.append((NUCLEOLIN_DIR, "SPLIT IMAGES, NUCLEOLIN"))

    removed = sum(clear(folder, label, args.yes, args.dry_run)
                  for folder, label in targets)

    print()
    if args.dry_run:
        print("--dry-run: nothing was deleted")
    else:
        print(f"removed {removed} file(s) in total")
    return 0


if __name__ == "__main__":
    sys.exit(main())
