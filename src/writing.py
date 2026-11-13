from pathlib import Path
from datetime import datetime, timezone
from contextlib import contextmanager
import os
import sys
import time
import traceback
import csv
import pandas as pd

from loading import META_COLS, ID_COL, fiber_id
from summarize import combine_sections

PROJECT_ROOT = Path(__file__).parent.parent
# MYO_OUTPUT_DIR redirects every output this module writes -- per_section,
# per_fiber, the master, the run history and the failures record -- into a parallel
# folder. It exists so a run with changed methods can be compared side by side
# against the existing results instead of overwriting them. Read from the
# environment rather than passed as an argument because these are module constants
# that a dozen functions close over; df_pipeline sets it before importing anything
# that reads them.
OUTPUT_DIR = PROJECT_ROOT / "Dragonfly Analysis" / os.environ.get("MYO_OUTPUT_DIR",
                                                                 "output_data")
MASTER_XLSX = OUTPUT_DIR / "master_spreadsheet.xlsx"
HISTORY_CSV = OUTPUT_DIR / "run_history.csv"
# Every section that did NOT finish a stage. run_history only ever gets a row for
# a section that succeeded, so before this file existed a failure left no trace in
# output_data at all -- a section that crashed looked exactly like one that was
# never run. The full traceback is still in per_section/<stem>/<stem>_run.log; this
# is the index that says which logs to go and read.
FAILURES_CSV = OUTPUT_DIR / "run_failures.csv"
# output_data holds two folders, not a pile of section folders:
#   per_section/<stem>/   one folder per imaged section -- its summary row, the
#                         enriched tables, the centerline and the run log
#   per_fiber/<fiber>.csv every column, one row per section of that fiber
SECTIONS_DIR = OUTPUT_DIR / "per_section"
FIBERS_DIR = OUTPUT_DIR / "per_fiber"

SUMMARY_TAB = "Fiber_Summary"
DUPLICATE_TAB = "Duplicates"
FAILURES_TAB = "Failures"

# The last columns of every summary row, in order. build_summary_row writes them
# there; rebuild_master uses this list only so summaries written before a column
# change still line up in the master. Keep the two in step.
TRAILING_COLS = ["file_path", "run_utc"]

# The Key tab: one row per master column saying what it means. The descriptions
# live in this CSV, NOT in the workbook -- the workbook is rebuilt from scratch
# every run, so anything typed into it directly is lost. Edit the CSV in Excel.
# A column with no row in the CSV still shows on the Key tab, description blank.
# Only the first two fields of a row are read, so a note in a third field or a
# blank line between groups is fine. documents/per-fiber_key.csv describes the
# per-section / per-fiber columns for people; the code does not read it.
KEY_TAB = "Key"
COLUMN_KEY_CSV = PROJECT_ROOT / "documents" / "master_key.csv"

# Writing results out. Two conventions live here and they are deliberately different:
#   per-fiber CSVs   plain comma, utf-8   -- OUR files, machine-read
#   Dragonfly CSVs   semicolon, utf-8-sig -- THEIRS, read by loading.py
# Keeping them visibly unalike stops anyone feeding an output back through load_nuclei.


def section_dir(stem: str) -> Path:
    """ This section's output folder under per_section/, created if absent. Returns
        a Path so callers can just do  section_dir(stem) / f"{stem}_summary.csv"  """

    if not stem or any(c in str(stem) for c in ("/", "\\", "..")):
        raise ValueError(f"unsafe stem for a folder name: {stem!r}")

    out = SECTIONS_DIR / str(stem)
    out.mkdir(parents=True, exist_ok=True)
    return out


class _Tee:
    """ Writes to two places at once. Used to send stdout to the terminal AND the
        run log, so no existing print() has to change to be recorded. """

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for s in self.streams:
            s.write(text)
        return len(text)

    def flush(self):
        for s in self.streams:
            s.flush()


@contextmanager
def run_log(stem: str, inputs: dict = None):
    """ Capture everything the run prints into per_section/<stem>/<stem>_run.log.

        Every print in loading / filtering / constructing lands in the file as well
        as the terminal, in order, so a finished run can be read back afterwards --
        which is the whole point once nobody is watching it happen. Anything you add
        later shows up for free just by printing it.

        The log is UTF-8, so the 'um' that the Windows console mangles is readable
        here. Tracebacks go to stderr and would otherwise be missed, so a failure is
        written into the log explicitly before being re-raised.    """

    path = section_dir(stem) / f"{stem}_run.log"
    started = time.time()

    with open(path, "w", encoding="utf-8") as handle:
        handle.write(f"{'=' * 70}\n{stem}\nstarted  {datetime.now(timezone.utc).isoformat(timespec='seconds')}\n")
        for key, value in (inputs or {}).items():
            handle.write(f"{key:>9}  {value}\n")
        handle.write(f"{'=' * 70}\n\n")
        handle.flush()

        original = sys.stdout
        sys.stdout = _Tee(original, handle)
        status = "ok"
        try:
            yield path
        except BaseException as exc:
            status = f"FAILED - {type(exc).__name__}"
            handle.write(f"\n{'-' * 70}\n{traceback.format_exc()}")
            raise
        finally:
            sys.stdout = original
            handle.write(f"\n{'=' * 70}\n{status} in {time.time() - started:.1f}s\n")


def fiber_metadata(fiber: pd.DataFrame) -> dict:
    """ Pull the identity columns off a loaded dataframe. This is the missing link
        between load_* (which parses the filename onto every row) and summarize_data
        (which returns measurements only, no identity).

        Raises if the frame carries no identity or disagrees with itself -- better
        than writing an unattributable row into the master table.   """

    present = [c for c in [ID_COL] + META_COLS if c in fiber.columns]
    if not present:
        raise KeyError(
            "no identity columns on this dataframe. It was probably loaded with "
            "add_meta=False -- summary rows must be attributable to a fiber.")

    meta = {}
    for col in present:
        values = fiber[col].dropna().unique()
        if len(values) > 1:
            raise ValueError(f"dataframe mixes several fibers: {col}={list(values)}")
        meta[col] = values[0] if len(values) else None

    if not meta.get("stem"):
        raise ValueError("identity columns present but 'stem' is empty")
    return meta


def build_summary_row(fiber: pd.DataFrame, summary: dict, provenance: dict = None,
                      file_path: str = None) -> dict:
    """ Build the row in the order its columns are written:
        identity, provenance, measurements, then TRAILING_COLS (file_path, run_utc).

        fiber        any loaded frame carrying the META_COLS (fiber or nuclei)
        summary      summarize_data output -- measurement keys only, no identity
        provenance   qc flags recorded next to identity (has_mask)
        file_path    the source ND2, or None. run_utc is added after it.

        Validation happens HERE, before anything touches disk -- pandas' ExcelWriter
        saves on its way out even when the body raises, so a check inside the write
        leaves the bad row in the file.    """

    row = fiber_metadata(fiber)
    row.update(provenance or {})
    tail = {"file_path": file_path,
            "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}

    clash = (set(row) | set(tail)) & set(summary)
    if clash:
        raise KeyError(f"identity/provenance keys collide with summary keys: {sorted(clash)}")

    row.update(summary)
    row.update(tail)
    return row


def write_atomically(path: Path, write) -> None:
    """ Write a file so that a crash, an error or a locked file part-way through can
        never leave it half-written or deleted.

        path    the real file
        write   a function that takes a path and writes the whole file there

        The file is first written to <name>.writing<ext> next to the real one. Only
        once that has finished does os.replace swap it in -- a single step, so the
        real file is always either the old version or the complete new one. If
        anything fails, the temporary file is removed and the real file is left
        exactly as it was.   """

    path = Path(path)
    tmp = path.with_name(path.stem + ".writing" + path.suffix)
    try:
        write(tmp)
        os.replace(tmp, path)
    except BaseException:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        raise


def write_fiber_summary(fiber: pd.DataFrame, summary: dict, provenance: dict = None,
                        file_path: str = None) -> dict:
    """ Write this fiber's one-row summary, overwriting any previous run of the
        SAME fiber, and append the run to the history. Returns the row written.
        Columns go out in the order build_summary_row builds them. """

    row = build_summary_row(fiber, summary, provenance, file_path)
    stem = row["stem"]
    df = pd.DataFrame([row])

    path = section_dir(stem) / f"{stem}_summary.csv"
    replaced = path.exists()
    write_atomically(path, lambda tmp: df.to_csv(tmp, index=False))

    append_history(row)
    print(f"[write] {stem}: {'replaced' if replaced else 'wrote'} {path.name} "
          f"({len(row)} columns)")
    return row


def write_fiber_tables(stem: str, nuclei: pd.DataFrame = None,
                       nucleoli: pd.DataFrame = None, centerline: pd.DataFrame = None) -> list:
    """ Write the per-object tables that were previously computed and thrown away.

        The centerline is a RESULT, not a cache -- arc length, tortuosity and the
        diameter profile all live in it. Writing it is also what makes the 784 MB
        .raw deletable. It must never be read back in place of recomputing from a
        mask that is still present: it goes stale the moment n_slabs or smooth_um
        change, and silently.   """

    out = section_dir(stem)
    written = []
    for name, table in (("nuclei_enriched", nuclei),
                        ("nucleoli_enriched", nucleoli),
                        ("centerline", centerline)):
        if table is None or len(table) == 0:
            continue
        path = out / f"{stem}_{name}.csv"
        write_atomically(path, lambda tmp: table.to_csv(tmp, index=False))
        written.append(path)
        print(f"[write] {stem}: {path.name} ({len(table)} rows x {len(table.columns)} cols)")
    return written


def append_history(row: dict) -> Path:
    """ Every run ever, all fibers, one row each. Read-concat-write rather than a
        positional append: pd.concat aligns on column NAMES, so a reordered or
        newly-extended summary can never land under the wrong header.   """

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    new = pd.DataFrame([row])

    if HISTORY_CSV.exists():
        old = pd.read_csv(HISTORY_CSV)
        new = pd.concat([old, new], ignore_index=True)

    # The whole history is rewritten every time, so a crash mid-write would lose
    # every past run, not just this one.
    write_atomically(HISTORY_CSV, lambda tmp: new.to_csv(tmp, index=False))
    return HISTORY_CSV


def append_failures(rows: list) -> Path:
    """ Record every section that failed a stage, one row per failure.

        Same read-concat-write as append_history, for the same reason: pd.concat
        aligns on column NAMES, so adding a field later cannot push old rows under
        the wrong header.

        Each row carries run_utc, run_id, stem, stage, error and log. `log` is the
        per-section run log holding the full traceback -- the point of this file is
        to tell you which log to open, not to duplicate it.

        Never raises. It is called from the orchestrator's finally block, where a
        run has usually already gone wrong, and a failure to record a failure must
        not replace the real error with a different one.   """

    if not rows:
        return FAILURES_CSV
    try:
        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        new = pd.DataFrame(rows)
        if FAILURES_CSV.exists():
            new = pd.concat([pd.read_csv(FAILURES_CSV), new], ignore_index=True)
        write_atomically(FAILURES_CSV, lambda tmp: new.to_csv(tmp, index=False))
        print("[append_failures] %d failure(s) -> %s" % (len(rows), FAILURES_CSV.name))
    except Exception as exc:
        print("[append_failures] could not record failures: %s" % exc)
    return FAILURES_CSV


def _locked_message() -> str:
    lock = MASTER_XLSX.with_name("~$" + MASTER_XLSX.name)
    hint = " -- Excel's lock file is sitting next to it" if lock.exists() else ""
    return (f"\n{MASTER_XLSX.name} is open in another program{hint}.\n"
            f"The existing workbook was left untouched. Close it in Excel and run again:\n"
            f"the workbook is rebuilt from scratch out of the per-section summary CSVs.\n"
            f"  {MASTER_XLSX}\n")


def check_master_writable() -> None:
    """ Called BEFORE any analysis runs. An open workbook blocks the write, and
        finding that out after segmenting 40 fibers is an expensive way to learn it.

        Opens the file for update rather than guessing from the lock file -- a stale
        ~$ file survives an Excel crash, so it is a hint, not evidence. This tests
        exactly what rebuild_master will do.   """

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    if not MASTER_XLSX.exists():
        return                      # nothing to lock yet
    try:
        with open(MASTER_XLSX, "r+b"):   # r+b needs write access, never truncates
            pass
    except OSError:
        raise PermissionError(_locked_message()) from None


# Master row order. The first two are what the sheet is read by; the rest are
# tiebreakers only. See sort_fibers for why these are not sorted as strings.
SORT_COLS = ["subject", "fiber", "timepoint", "leg", "type"]


def order_columns(df: pd.DataFrame) -> pd.DataFrame:
    """ Identity (META_COLS) first, everything else in its existing order, then
        TRAILING_COLS last. Columns a frame lacks are skipped, never invented.

        The master is built by stacking every fiber's summary CSV, and pd.concat
        puts a column wherever it FIRST meets it. Summaries written before a
        META_COLS change lack the new identity columns, so without this they get
        pushed out past the measurements.   """

    lead = [c for c in [ID_COL] + META_COLS if c in df.columns]
    tail = [c for c in TRAILING_COLS if c in df.columns]
    middle = [c for c in df.columns if c not in lead and c not in tail]
    return df[lead + middle + tail]


def sort_fibers(df: pd.DataFrame) -> pd.DataFrame:
    """ Row order for the master: subject ascending, then fiber ascending.

        Sorted NUMERICALLY, which is the whole point. NAME_PATTERN captures
        subject and fiber as digit strings, so the lexicographic order they
        arrive in reads 1, 10, 11, 12, 14, 17, 18, 2 -- the sheet was sorted,
        just not the way anyone reads it.

        Subject then fiber is the order asked for; timepoint, leg and type only
        break ties, so the same fiber number from two timepoints keeps a stable
        position instead of whichever combine_sections happened to reach first.
        They are compared as text, since BL/D3 and L/R are not numbers.

        A name that failed NAME_PATTERN has None in these columns. to_numeric
        turns that into NaN and na_position puts it last, so unparsed rows
        collect at the bottom of the sheet rather than scattering through it.   """

    keys = [c for c in SORT_COLS if c in df.columns]
    if df.empty or not keys:
        return df

    def key(values):
        numeric = pd.to_numeric(values, errors="coerce")
        return numeric if numeric.notna().any() else values.astype("string")

    order = pd.DataFrame({c: key(df[c]) for c in keys}, index=df.index)
    return df.loc[order.sort_values(keys, na_position="last").index].reset_index(drop=True)



def column_key(columns) -> pd.DataFrame:
    """ Using the master_key csv file in /documents, build a key for all variables in the spreadsheet """

    described = {}
    if COLUMN_KEY_CSV.exists():
        # Excel's plain "CSV" save uses the Windows code page, not UTF-8, and a
        # single micro sign would then crash the rebuild. Read either.
        try:
            text = COLUMN_KEY_CSV.read_text(encoding="utf-8-sig")
        except UnicodeDecodeError:
            text = COLUMN_KEY_CSV.read_text(encoding="cp1252")
        # csv, not pandas: a row with a third field or no description is fine
        for row in list(csv.reader(text.splitlines()))[1:]:
            if row and row[0].strip():
                described[row[0].strip()] = row[1].strip() if len(row) > 1 else ""
    else:
        # A renamed or moved key file used to leave the Key tab silently blank.
        print(f"[column_key] WARNING: {COLUMN_KEY_CSV} not found -- "
              f"the Key tab will have no descriptions")
    return pd.DataFrame({"column": list(columns),
                         "description": [described.get(c, "") for c in columns]})


def rebuild_master() -> Path:
    """ Rebuild the per-fiber files and the master workbook from scratch. Never
        appends, so re-running a section updates its fiber's row instead of adding
        a second one, and a new column cannot misalign the old rows.

        per_fiber/<fiber>.csv
                        every column, one row per imaged section of that fiber,
                        gathered from the per_section summary CSVs
        Fiber_Summary   ONE row per fiber: its sections pooled by
                        combine_sections, which sets the master's columns and their
                        order. Rows are ordered by sort_fibers -- subject, then
                        fiber, both ascending and both numeric
        Duplicates      every run of any section that has been run more than once,
                        oldest first, so you can diff a re-run against what it
                        replaced and see whether the inputs or the parameters moved   """

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    by_fiber = {}
    for path in sorted(SECTIONS_DIR.glob("*/*_summary.csv")):
        section = pd.read_csv(path)
        by_fiber.setdefault(fiber_id(str(section[ID_COL].iloc[0])), []).append(section)
    if not by_fiber:
        print("[rebuild_master] no per-section summaries found, nothing written")
        return MASTER_XLSX

    FIBERS_DIR.mkdir(parents=True, exist_ok=True)
    fibers = []
    for fid in sorted(by_fiber):
        sections = order_columns(pd.concat(by_fiber[fid], ignore_index=True).sort_values(ID_COL))
        write_atomically(FIBERS_DIR / f"{fid}.csv", lambda tmp: sections.to_csv(tmp, index=False))
        fibers.append(combine_sections(sections))
    current = sort_fibers(pd.DataFrame(fibers))
    n_sections = sum(len(frames) for frames in by_fiber.values())

    # Superseded runs only. The newest run of a section is what Fiber_Summary
    # shows, because a re-run overwrites that section's summary file and the
    # workbook is rebuilt from those -- so the latest numbers are the main ones
    # by default, which is what a re-run usually means.
    #
    # Duplicates therefore holds what was REPLACED, not every run. Including the
    # current row here as well just repeats the main sheet and makes the tab
    # harder to read, while losing the one thing it is for: seeing what a re-run
    # changed.
    duplicates = pd.DataFrame()
    if HISTORY_CSV.exists():
        history = pd.read_csv(HISTORY_CSV)
        repeated = history["stem"].value_counts()
        repeated = repeated[repeated > 1].index
        if len(repeated):
            older = (history[history["stem"].isin(repeated)]
                     .sort_values(["stem", "run_utc"])
                     .groupby("stem", as_index=False, group_keys=False)
                     .apply(lambda g: g.iloc[:-1]))      # drop each stem's newest
            if len(older):
                duplicates = order_columns(older)

    # Surfaced in the workbook, not just in a CSV, because the workbook is what
    # actually gets opened. A failed section is otherwise invisible here: it has no
    # summary row, so it cannot be told apart from one that was never run.
    failures = pd.DataFrame()
    if FAILURES_CSV.exists():
        try:
            failures = pd.read_csv(FAILURES_CSV)
        except Exception as exc:
            print(f"[rebuild_master] could not read {FAILURES_CSV.name}: {exc}")

    def write_workbook(target):
        with pd.ExcelWriter(target, engine="openpyxl", mode="w") as writer:
            # stem stays in the per-section files but never reaches the workbook:
            # the split name fields plus file_path identify each row there.
            current.to_excel(writer, sheet_name=SUMMARY_TAB, index=False)
            column_key(current.columns).to_excel(writer, sheet_name=KEY_TAB, index=False)
            writer.sheets[KEY_TAB].column_dimensions["A"].width = 30
            writer.sheets[KEY_TAB].column_dimensions["B"].width = 100
            if not duplicates.empty:
                duplicates.drop(columns=[ID_COL], errors="ignore") \
                          .to_excel(writer, sheet_name=DUPLICATE_TAB, index=False)
            if not failures.empty:
                failures.to_excel(writer, sheet_name=FAILURES_TAB, index=False)
                sheet = writer.sheets[FAILURES_TAB]
                for col, width in (("C", 30), ("D", 12), ("E", 60), ("F", 60)):
                    sheet.column_dimensions[col].width = width

    # Built in a temporary file and swapped in only once complete, so an error, a
    # crash, or Excel opening the workbook part-way through a long run leaves the
    # existing master exactly as it was.
    try:
        write_atomically(MASTER_XLSX, write_workbook)
    except PermissionError:
        raise PermissionError(_locked_message()) from None

    note = ""
    if not duplicates.empty:
        note = (f" | {DUPLICATE_TAB}: {len(duplicates)} superseded row(s) from "
                f"{duplicates['stem'].nunique()} re-run section(s)")
    if not failures.empty:
        note += (f" | {FAILURES_TAB}: {len(failures)} recorded, "
                 f"{failures['stem'].nunique()} section(s)")
    print(f"[rebuild_master] {n_sections} sections -> {len(current)} fibers -> "
          f"{FIBERS_DIR.name}/ and {MASTER_XLSX.name}{note}")
    return MASTER_XLSX
