"""
df_pipeline.py -- the master orchestrator.

Chains the three stages from one command:

    ND2s in raw_data/  ->  [Fiji]  ->  per-channel TIFs in input_data/
                       ->  [Dragonfly]  ->  3 CSVs + binary mask per fiber
                       ->  [python_analysis]  ->  enriched tables + master_spreadsheet.xlsx

Runs under the CONDA BASE interpreter (3.13), not Dragonfly's bundled 3.10 --
only macros/ has that constraint.

THE RULE THAT SHAPES EVERYTHING
    Neither Fiji nor Dragonfly returns a usable exit code. Fiji's bail() calls a
    plain exit(), so the JVM reports 0 on a logical failure. Dragonfly has no
    headless mode and its macro player swallows exceptions. So a STATUS FILE
    APPEARING is the only completion signal, and its ABSENCE means failure.
    Never branch on returncode.
"""

import json
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

# ------------------------------------------------------------------- paths --
# Verified on this machine. FIJI_EXE is the Jaunch launcher -- there is no
# ImageJ-win64.exe, and fiji.bat is deliberately NOT used: the macro argument
# contains "|" characters, which cmd.exe would read as pipe operators.
PROJECT_ROOT = Path(__file__).parent

# Where the ND2 files are. MYO_RAW_DIR, or --raw-dir, points this anywhere --
# normally one biopsy folder on an external drive.
#
# The point is disk. A biopsy is ~78 GB of ND2 plus ~68 GB of split TIFs, so
# copying the ND2s locally first means holding 146 GB for one biopsy, and there
# are 15 of them. Reading straight from the drive halves that and skips the copy.
# The split TIFs still have to be local, because Dragonfly reads them repeatedly.
#
# Point this at ONE biopsy folder, not the drive root. discover() says so if it
# finds no ND2s directly but sees them in subfolders.
RAW_DIR   = Path(os.environ.get("MYO_RAW_DIR",
                                str(PROJECT_ROOT / "Dragonfly Analysis" / "raw_data")))
DAPI_DIR  = PROJECT_ROOT / "Dragonfly Analysis" / "input_data" / "DAPI-nuclei"
NUCLEOLIN_DIR  = PROJECT_ROOT / "Dragonfly Analysis" / "input_data" / "NUCLEOLIN-nucleoli"
RUN_ROOT  = PROJECT_ROOT / "Dragonfly Analysis" / "_run"

# One .ORSSession per SESSION_BATCH_SIZE sections, written here. A whole biopsy in
# one file reached 30.6 GB, which is too heavy to open, and a session nobody can
# open is not worth saving. At 5 sections a file is about 5-6 GB.
#
# This also removes the reason --close-dragonfly existed. Releasing every 5
# sections holds roughly 5-6 GB at a time instead of 1.1 GB per section for the
# whole run, so a 100-section batch no longer needs Dragonfly closed to fit.
#
# 0 turns it off: objects accumulate for the whole run, as they used to.
SESSIONS_DIR = PROJECT_ROOT / "Dragonfly Analysis" / "Sessions"
SESSION_BATCH_SIZE = 5
MACROS    = PROJECT_ROOT / "macros"
STATUS_FILE = PROJECT_ROOT / "macros" / "fiji_status.json"

FIJI_EXE    = Path(r"C:\Users\Dreyer Lab\Fiji\fiji-windows-x64.exe")
SPLIT_MACRO = MACROS / "Dragonfly_Split_Images.ijm"

# Dragonfly 2027.1. The two must stay in step: -play_macro only loads from the
# macros folder belonging to the version being launched, so pointing the exe at one
# version and the macro folder at another silently runs nothing.
#
# 2025.1 is still installed at ...\Desktop\Dragonfly for comparison runs. Switching
# back means changing BOTH lines. Checked before the move: SF_model1_12 and
# N_model1_16 are present in 2027's model library under the same ids, which was the
# main migration risk since the deep model file format changed in this release.
DRAGONFLY_EXE = Path(r"C:\Users\Dreyer Lab\Desktop\Dragonfly_2027\Dragonfly.exe")

# Where Dragonfly keeps macros. -play_macro can only load from here.
DF_MACROS_DIR = (Path(os.environ["LOCALAPPDATA"])
                 / "Comet" / "Dragonfly2027.1"
                 / "pythonUserExtensions" / "Macros")

# Dragonfly writes each section's CSVs, mask and segmentations here, one
# subfolder per stem.
DATA_DIR = PROJECT_ROOT / os.environ.get("MYO_DATA_DIR", "data")

# Job defaults. Named here so every knob the Dragonfly stage turns is
# visible in one place, matching python_analysis.py's Parameters block.
# "fastsplit" | "cc" | "watershed". fastsplit separates touching nuclei by EROSION
# (Dragonfly 2027.1+), which keys on how thin the neck is. "cc" was the old default
# and fuses anything sharing a voxel. "watershed" seeds on peak SPACING and cuts long
# nuclei in half -- kept only for comparison. See df_segmentation_tools.fast_split.
SPLIT_METHOD      = "fastsplit"
# Nucleoli are NOT fast split. A median nucleolus is 1.70 um across -- 4.2 voxels
# deep at this z spacing -- so eroding 20 layers destroys it. Measured: counts fell
# 46->38 and 43->31, nucleolar volume fell 14% and 62%.
NUCLEOLI_SPLIT_METHOD = "cc"
# Tuned by eye on real nuclei, 2026-10-19. Erode saturates above ~25 and 10-20 are
# all much the same, but BELOW ~10 it becomes the live control: erosion stops before
# the reserve floor, seeds stay fat, and only deep necks separate. 7 keeps the
# obviously-correct splits, cleans up a 3-nucleus cluster, and leaves an ambiguous
# end-to-end pair whole, which is the preferred failure. Reserve 5 and 6 were both
# tried and lost good splits.
FAST_SPLIT_ERODE_LAYERS   = 8
FAST_SPLIT_RESERVE_LAYERS = 4     # lower splits more aggressively
FAST_SPLIT_NON_HOMOGENEOUS = True # seed cleanup, for objects of varied shape and size
NUCLEI_DEBRIS_UM3 = 41.8     # = 4,000 voxels at 0.1615 x 0.1615 x 0.4 um. The real cut (5 um ESD) is in Python
FIBER_DEBRIS_UM3  = 100.0
SF_MODEL_ID       = "c41758cfa71611f18aa0fa756ed9a1e2"   # SF_model1_12, [dapi]
N_MODEL_ID        = "3da768abb90f11f1bae5c37be78c3471"   # N_model1_16, [nucleolin, dapi]

# The macro appends these to the ND2 stem. Defined at Dragonfly_Split_Images.ijm:55-58.
DAPI_TOKEN = "-DAPI"
NUCLEOLIN_TOKEN = "-NUCLEOLIN"


# ------------------------------------------------------------ stem contract --
def tif_paths(stem: str) -> tuple[Path, Path]:
    """ The two TIFs Fiji will produce for one ND2 stem, as (dapi, nucleolin).

        This is the single place the naming convention lives. The Dragonfly job
        writer reads the same function, so the two stages cannot drift apart.

        <stem>.nd2  ->  DAPI_DIR/<stem>-DAPI.tif , NUCLEOLIN_DIR/<stem>-NUCLEOLIN.tif   """

    dapi = DAPI_DIR / f"{stem}{DAPI_TOKEN}.tif"
    nucleolin = NUCLEOLIN_DIR / f"{stem}{NUCLEOLIN_TOKEN}.tif"
    return dapi, nucleolin



# ------------------------------------------------------------
# ------------------------------------------------------------
# ------------------------------------------------------------ stage 1: Fiji --
# Bio-Formats narrates its ND2 metadata parse, one line per block, hundreds of
# lines per file. Nothing in it says what went wrong, so it is stripped before
# the tail of a failed run is printed.
FIJI_NOISE = ("Parsing block ", "Searching for blocks")


def report_fiji_failure(log_path: Path, returncode) -> None:
    """ Say WHY Fiji produced nothing.

        Until 2026-10-27 run_fiji captured Fiji's output and then threw it away,
        so when three biopsies died within seconds on 2026-10-26 the only record
        was "Fiji wrote no status file" -- no exit code, no message, nothing to
        work from. The whole output is now kept on disk and its tail printed
        with the parsing chatter removed.   """

    print("[run_fiji] Fiji exited with code %s and wrote no status file" % returncode)

    # The macro's own log first: it is written by the macro, so it survives the
    # launcher's unreliable console. Empty or missing means Fiji never got that
    # far; a last line naming a file means that file is what killed it.
    macro_log = log_path.with_name("fiji_macro.log")
    if macro_log.exists():
        lines = [ln for ln in macro_log.read_text(encoding="utf-8",
                                                  errors="replace").splitlines() if ln.strip()]
        if lines:
            print("[run_fiji] the macro's own log ends with:")
            for line in lines[-8:]:
                print("    " + line)
            print("[run_fiji] full macro log -> %s" % macro_log)
        else:
            print("[run_fiji] the macro's log is empty -- Fiji never reached the macro")
    else:
        print("[run_fiji] no macro log at all -- Fiji never reached the macro")

    try:
        output = log_path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        print("[run_fiji] could not read back %s: %s" % (log_path, exc))
        return

    lines = [ln for ln in output.splitlines()
             if ln.strip() and not ln.startswith(FIJI_NOISE)]
    if not lines:
        # The launcher is a GUI-subsystem binary and warns that its console
        # output is unreliable, so an empty capture is possible. The exit code
        # above is still more than there used to be.
        print("[run_fiji] Fiji printed nothing that was captured")
    else:
        print("[run_fiji] last %d line(s) of Fiji output:" % min(len(lines), 25))
        for line in lines[-25:]:
            print("    " + line)
    print("[run_fiji] full output -> %s" % log_path)


def run_fiji(status_path: Path, files: list[str] = None,
             timeout_secs: int = 1800, log_path: Path = None) -> dict | None:
    """ Split every ND2 in RAW_DIR into per-channel TIFs, headlessly.

        Returns the parsed status dict, or None if Fiji never wrote one --
        which is the "crashed before the loop" case and must be read as failure.

        Does NOT decide per-fiber success. The counts in the status file cannot
        do that (see fiji_verdict).   """

    # Build the arg and command for running the macro.
    #
    # files= carries the exact list discover() settled on. Without it the macro
    # globs the raw folder itself and opens every .nd2 there, including the
    # whole-biopsy overview scans -- which discover() had already excluded, and
    # which crash Bio-Formats outright once they pass 2 GiB. The two must not
    # each decide what a section is.
    arg = f"raw={RAW_DIR} | dapi={DAPI_DIR} | nucleolin={NUCLEOLIN_DIR} | status={status_path}"
    macro_log = (log_path or status_path).with_name("fiji_macro.log")
    arg += f" | log={macro_log}"
    if files:
        arg += " | files=" + ";".join(files)
    # WHY pythonw.exe IS IN THE MIDDLE. The launcher is a GUI-subsystem binary with
    # no stdout of its own, so it calls AttachConsole(ATTACH_PARENT_PROCESS) and
    # writes to the console of its PARENT -- this interpreter's, which is the
    # user's shell. Hundreds of "Parsing block" lines per file land there while
    # the redirected handles catch nothing.
    #
    # The parent is the only part that matters, and these three all failed on a
    # real terminal (2026-10-28) because none of them changed it. Do not try
    # them again:
    #   CREATE_NO_WINDOW              -- still attached to the parent's console
    #   DETACHED_PROCESS              -- ditto; it governs inheritance, not
    #                                    parentage
    #   --jaunch-skip-console-check   -- fiji.bat's own flag; no effect here
    #
    # So the parent becomes a console-less one: pythonw.exe, which is the same
    # interpreter built for the GUI subsystem and therefore has no console to
    # find. It runs one line that execs Fiji and passes the exit code back. The
    # attach walks up to pythonw, finds nothing, and the chatter has nowhere to
    # go. Verified from a REAL terminal, 2026-10-28, 7_D3_L_Fiber2-1_01: not one
    # leaked line, state ok, both TIFs written.
    #
    # IT DOES NOT FILL fiji_output.log, and nothing tried does. Fiji writes to a
    # console or to nothing; denied a console it discards the output rather than
    # falling back to the handle. Four attempts, all measured from a real
    # terminal -- a captured pipe has no console and cannot tell the difference,
    # which is how two of these were wrongly called fixed:
    #     CREATE_NO_WINDOW             chatter stayed, log empty
    #     DETACHED_PROCESS             chatter stayed, log empty
    #     --jaunch-skip-console-check  chatter stayed, log empty
    #     pythonw parent               chatter GONE, log still empty
    # cmd /c as the parent silences it too and does capture cmd's OWN errors,
    # but not Fiji's, and it cannot be quoted reliably: cmd strips the outer
    # quotes of its command line before parsing, so the space in
    # "C:\Users\Dreyer Lab\..." broke the command position --
    #     'C:\Users\Dreyer' is not recognized as an internal or external command
    # -- and the bare exe name with cwd set did not resolve either. pythonw
    # takes argv as a list, so there is no shell to quote for; the inner command
    # goes through as JSON for the same reason.
    #
    # The macro's own fiji_macro.log remains the only record of this stage, and
    # report_fiji_failure reads it first for that reason.
    inner = [str(FIJI_EXE), "--jaunch-skip-console-check",
             "--headless", "-batch", str(SPLIT_MACRO), arg]
    pythonw = Path(sys.executable).with_name("pythonw.exe")
    if pythonw.exists():
        command = [str(pythonw), "-c",
                   "import json,subprocess,sys;"
                   "sys.exit(subprocess.run(json.loads(sys.argv[1])).returncode)",
                   json.dumps(inner)]
    else:
        # Nothing here is worth losing a run over. Without pythonw the chatter
        # comes back and the log stays empty, exactly as before 2026-10-28, and
        # the stage still works.
        print("[run_fiji] no pythonw.exe beside %s -- Fiji's output will go to "
              "the terminal" % sys.executable)
        command = inner

    # Check for the input folders
    DAPI_DIR.mkdir(parents=True, exist_ok=True)
    NUCLEOLIN_DIR.mkdir(parents=True, exist_ok=True)

    # Fiji's output goes straight into a FILE, not a pipe. Two reasons: it
    # survives for reading after a failure, and a pipe is the less reliable of
    # the two here -- the launcher is a GUI-subsystem binary that attaches to
    # whatever console it finds, which is how Bio-Formats' chatter reached the
    # terminal through a capture_output=True that was meant to swallow it.
    #
    # THIS LOG IS EMPTY AND THAT IS NOT A BUG HERE. Every fiji_output.log in
    # the project is 0 bytes -- ten runs on 2026-10-27, all empty, while
    # Bio-Formats' "Parsing block" chatter filled the terminal instead. The
    # launcher writes to the console DEVICE rather than to the stdout handle it
    # was handed, and it re-execs the real JVM as a grandchild (see kill_pid),
    # so neither a pipe nor a file ever sees that output.
    #
    # WHY CREATE_NO_WINDOW ALONE WAS NOT ENOUGH, 2026-10-28. It gives the
    # launcher a hidden console of its own, but a process can still call
    # AttachConsole(ATTACH_PARENT_PROCESS) and walk UP to its parent's console
    # -- this interpreter's, which is the user's terminal. So the chatter came
    # back on a real run. It was tested first from a captured pipe, where there
    # was no console to attach to and the test could not tell the difference;
    # that result proved nothing. A console fix can only be tested from a real
    # terminal.
    #
    # DETACHED_PROCESS is the one that holds: the launcher gets NO console and
    # none to inherit downward, so the grandchild has nothing to attach to
    # either. CREATE_NEW_PROCESS_GROUP goes with it because a detached process
    # no longer receives this console's Ctrl-C -- which it never usefully did
    # anyway: Ctrl-C killed the poller while Fiji kept parsing and kept printing
    # over the shell prompt. Detached and explicitly killed is honest about
    # what was already happening.
    #
    # The macro's own fiji_macro.log stays the only record of the Fiji stage
    # that survives, which is why report_fiji_failure reads it first. Keep
    # writing this file anyway: it costs nothing, and if a future Fiji build
    # ever honours the handles, the plumbing is already here.
    log_path = log_path or status_path.with_name("fiji_output.log")
    log_path.parent.mkdir(parents=True, exist_ok=True)

    # Deleting the status file first means that if it exists afterwards, THIS
    # run wrote it -- a leftover from a previous run can never be mistaken for
    # a fresh result.
    status_path.unlink(missing_ok=True)
    fiji = None
    try:
        with open(log_path, "wb") as sink:
            fiji = subprocess.Popen(command, stdout=sink,
                                    stderr=subprocess.STDOUT,
                                    creationflags=subprocess.DETACHED_PROCESS
                                    | subprocess.CREATE_NEW_PROCESS_GROUP)
            done = subprocess.CompletedProcess(command,
                                               fiji.wait(timeout=timeout_secs))
    except KeyboardInterrupt:
        # A detached Fiji outlives this interpreter, so Ctrl-C has to take it
        # down by hand or it carries on splitting a biopsy nobody is waiting
        # for -- and carries on printing into the shell that just got its
        # prompt back. Straight to taskkill, not kill_pid: headless Fiji has no
        # windows to ask politely, and 10s of WM_CLOSE on a Ctrl-C is 10s of
        # looking hung.
        kill_fiji_tree(fiji, "interrupted")
        raise
    except subprocess.TimeoutExpired:
        # Popen.wait(timeout=) only RAISES -- unlike subprocess.run(timeout=),
        # it leaves the process alive. Killing the tree here is what keeps the
        # old promise in this message: without it a hung Fiji would be left
        # running while the pipeline said it had been killed.
        kill_fiji_tree(fiji, "timed out")
        print("[run_fiji] TIMED OUT after %ds -- Fiji was killed" % timeout_secs)
        report_fiji_failure(log_path, "timed out")
        return None

    if not status_path.exists():
        report_fiji_failure(log_path, done.returncode)
        return None
    with open(status_path, encoding="utf-8") as result:
        return json.load(result)


def fiji_verdict(stems: list[str], before: dict) -> dict:
    """ Turn what is on disk into a per-stem verdict.

        Returns {stem: "ok" | "skipped_existing" | "failed"}.

        WHY THIS IS NOT JUST READING status["processed"]
        The macro writes state:"ok" unconditionally once the loop ends, even if
        every single ND2 was skipped, and the REASONS for a skip go only to
        stdout, never into the JSON. So the counts cannot answer "did THIS fiber
        get its TIFs" -- only the files themselves can.

        `before` is {stem: bool} from scan_existing() called BEFORE Fiji ran. It
        is the only thing separating "Fiji made this" from "this was already
        here", because both look identical afterwards.   """

    after = scan_existing(stems)

    verdict = {}
    for stem in stems:
        if not after[stem]:
            verdict[stem] = "failed"
        elif before.get(stem, False):
            verdict[stem] = "skipped_existing"
        else:
            verdict[stem] = "ok"
    return verdict


def scan_existing(stems: list[str]) -> dict:
    """ {stem: True/False} -- does this stem's TIF pair already exist?
        Must be called BEFORE run_fiji, to feed fiji_verdict's `before`. """

    found = {}
    for stem in stems:
        dapi, nucleolin = tif_paths(stem)
        # BOTH or neither. The macro writes the pair together and skips an ND2
        # if EITHER output exists, so a lone DAPI file means something went
        # wrong -- not that the job is half finished.
        found[stem] = dapi.exists() and nucleolin.exists()
    return found


# -------------------------------------------------------
# -------------------------------------------------------
# ------------------------------------------------------ startup dialogs --
# Dragonfly shows a modal dialog on startup (the Non-Commercial Use License
# notice). A modal dialog blocks the Qt event loop, so -play_macro never gets
# dispatched: the app opens, the log goes quiet, and NOTHING is logged about it.
# Invisible if Dragonfly opens behind other windows, which is how this went
# unnoticed through seven launches.
#
# Addressed by WINDOW TITLE and closed with WM_CLOSE -- no pixel coordinates, no
# synthetic clicks, no extra dependency. ctypes is stdlib.
DIALOG_TITLES = (
    "Non-Commercial Use License",
)
WM_CLOSE = 0x0010


def list_windows() -> list[tuple[int, str]]:
    """Every visible top-level window, as (hwnd, title). Used to discover which
       dialogs Dragonfly actually shows -- the license notice is the one we know
       about, and there may be others."""
    import ctypes
    from ctypes import wintypes

    user32 = ctypes.windll.user32
    found = []

    @ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)
    def callback(hwnd, _lparam):
        if user32.IsWindowVisible(hwnd):
            length = user32.GetWindowTextLengthW(hwnd)
            if length:
                buf = ctypes.create_unicode_buffer(length + 1)
                user32.GetWindowTextW(hwnd, buf, length + 1)
                found.append((hwnd, buf.value))
        return True

    user32.EnumWindows(callback, 0)
    return found


def dismiss_dialogs(verbose: bool = False) -> int:
    """Close any known startup dialog. Returns how many were closed.

       Matches on EXACT title so it can never close something of the user's that
       merely looks similar."""
    import ctypes
    user32 = ctypes.windll.user32

    closed = 0
    for hwnd, title in list_windows():
        if title in DIALOG_TITLES:
            user32.PostMessageW(hwnd, WM_CLOSE, 0, 0)
            print("[dismiss_dialogs] closed %r" % title)
            closed += 1
        elif verbose:
            print("    window: %r" % title)
    return closed


# ------------------------------------------------------- stage 2: Dragonfly --
def _windows_for_pid(pid: int) -> list[tuple[int, str]]:
    """Visible top-level windows owned by one process."""
    import ctypes
    from ctypes import wintypes

    user32 = ctypes.windll.user32
    found = []

    @ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)
    def callback(hwnd, _lparam):
        owner = wintypes.DWORD()
        user32.GetWindowThreadProcessId(hwnd, ctypes.byref(owner))
        if owner.value == pid and user32.IsWindowVisible(hwnd):
            length = user32.GetWindowTextLengthW(hwnd)
            buf = ctypes.create_unicode_buffer(length + 1)
            user32.GetWindowTextW(hwnd, buf, length + 1)
            found.append((hwnd, buf.value))
        return True

    user32.EnumWindows(callback, 0)
    return found


def kill_pid(pid: int, why: str = "") -> None:
    """ Kill one process and its children, BY PID.

        Never by image name. "taskkill /IM Dragonfly.exe" would also kill the
        user's own interactive session, which may have hours of unsaved work in
        it. /T takes the tree (the launcher re-execs, so the real work happens
        in a child), /F forces it.   """

    # Ask first. taskkill /F is a HARD kill -- Dragonfly notices and offers to
    # report an error next launch, which looks like a crash to the user. Posting
    # WM_CLOSE to its windows lets it shut down normally.
    import ctypes
    user32 = ctypes.windll.user32
    asked = 0
    for hwnd, _title in _windows_for_pid(pid):
        user32.PostMessageW(hwnd, WM_CLOSE, 0, 0)
        asked += 1
    if asked:
        print("[kill_pid] asked %d window(s) of pid %d to close" % (asked, pid))
        for _ in range(20):                       # up to 10s to go quietly
            time.sleep(0.5)
            if not _windows_for_pid(pid):
                break

    subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"], capture_output=True)
    print("[kill_pid] killed %d %s" % (pid, why))


def kill_fiji_tree(fiji, why: str) -> None:
    """ Kill a detached Fiji and the JVM it re-execs, by PID.

        Separate from kill_pid because the two want opposite things. kill_pid
        posts WM_CLOSE first and waits up to 10s, which is right for an
        interactive Dragonfly holding unsaved work; headless Fiji has no windows
        to ask and nothing to save, and 10s of waiting on a Ctrl-C reads as a
        hang. /T is the part that matters -- the launcher re-execs, so killing
        the pid alone leaves the JVM parsing.

        Takes the Popen rather than a pid so it is safe to call from a handler
        that may run before the process ever started.   """

    if fiji is None or fiji.poll() is not None:
        return
    subprocess.run(["taskkill", "/PID", str(fiji.pid), "/T", "/F"],
                   capture_output=True)
    print("[run_fiji] killed Fiji (pid %d) -- %s" % (fiji.pid, why))


# --------------------------------------------------------- job + queue files --
def new_run_id() -> str:
    """ One id per Dragonfly launch, readable and in date order: 2026-09-14_13-29.
        Every launch gets its own _run/<run_id>/ tree so an old df_status.json can
        never be mistaken for a fresh one -- so a second launch in the same minute
        gets _2, _3 instead of reusing the folder. """
    base = datetime.now().strftime("%Y-%m-%d_%H-%M")
    run_id, n = base, 1
    while (RUN_ROOT / run_id).exists():
        n += 1
        run_id = "%s_%d" % (base, n)
    return run_id


def write_jobs(stems: list[str], run_id: str, keep_session: bool = True,
               session_batch: int = SESSION_BATCH_SIZE) -> Path:
    """ Write one job.json per fiber plus the queue.json listing them, and
        return the queue path.

        Every key is written explicitly rather than leaning on df_process_segmentation's
        load_job defaults -- the job file is the record of what was actually
        asked for, and a default that changes later would silently rewrite
        history.

        out_dir is data/<stem>/ because python_analysis.fiber_paths() already
        probes "<directory>/<stem>/<name>" for data/, so this needs no change
        downstream. run_dir is PER FIBER and must stay that way: df_process_segmentation keys
        its status, log and heartbeat off run_dir, so a shared one means fiber 2
        overwrites fiber 1's results.   """

    run_root = RUN_ROOT / run_id
    run_root.mkdir(parents=True, exist_ok=True)

    job_paths = []
    for stem in stems:
        dapi, nucleolin = tif_paths(stem)

        run_dir = run_root / stem
        out_dir = DATA_DIR / stem
        run_dir.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)

        job = {
            "stem": stem,
            "dapi_path": str(dapi),
            # None, not "", when the TIF is missing: df_process_segmentation tests truthiness
            # and skips the channel, which is the correct degrade.
            "nucleolin_path": str(nucleolin) if nucleolin.exists() else None,
            "out_dir": str(out_dir),
            "run_dir": str(run_dir),
            "split_method": SPLIT_METHOD,
            "nucleoli_split_method": NUCLEOLI_SPLIT_METHOD,
            "fast_split_erode_layers": FAST_SPLIT_ERODE_LAYERS,
            "fast_split_reserve_layers": FAST_SPLIT_RESERVE_LAYERS,
            "fast_split_non_homogeneous": FAST_SPLIT_NON_HOMOGENEOUS,
            "nuclei_debris_um3": NUCLEI_DEBRIS_UM3,
            "fiber_debris_um3": FIBER_DEBRIS_UM3,
            "sf_model_id": SF_MODEL_ID,
            "n_model_id": N_MODEL_ID,
            "do_nucleoli": True,
            "save_segmentation": True,
            # keep_session (the DEFAULT) leaves each section's images, segmentations
            # and objects in the Dragonfly session so they can be reviewed after the
            # run. False (--close-dragonfly) releases them in df_process_segmentation's
            # finally block -- for batches too big to hold, ~5 GB per section.
            "cleanup_session": not keep_session,
        }

        job_path = run_dir / "job.json"
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        job_paths.append(job_path)

    # cleanup_session releases each fiber's objects as it finishes, which would
    # leave nothing for the group boundary to save. Session batching replaces it,
    # so the two can never both be on.
    if session_batch and not keep_session:
        print("[write_jobs] --close-dragonfly releases each fiber as it goes, so "
              "session batching is off for this run")
        session_batch = 0
    if session_batch:
        SESSIONS_DIR.mkdir(parents=True, exist_ok=True)

    queue_path = run_root / "queue.json"
    queue_path.write_text(json.dumps({
        "run_id": run_id,
        "created_utc": datetime.utcnow().isoformat(timespec="seconds"),
        "session_batch_size": session_batch,
        "sessions_dir": str(SESSIONS_DIR) if session_batch else None,
        "jobs": [str(p) for p in job_paths],
    }, indent=2), encoding="utf-8")

    print("[write_jobs] %d job(s) -> %s" % (len(job_paths), queue_path))
    return queue_path


# ------------------------------------------------------ the macro entry point --
# -play_macro can only load a file from Dragonfly's own Macros folder, and only
# if it is a real macro: <name>_<uuid>.py, a matching :UUID: in a field-list
# docstring, and the code wrapped in BEGIN/END MACRO markers. So df_pipeline
# installs it rather than expecting a human to have put it there.
#
# The UUID is FIXED, not generated. A fresh uuid every run would leave a trail
# of dead macro files in the user's Macros folder, each one scanned at startup.
# PINNED, not generated. uuid.uuid1() at import gave a new uuid -- and so a new
# macro file -- every time df_pipeline ran, leaving a trail of dead entry macros
# for Dragonfly to scan at every startup. This is the uuid1 of the entry file
# that ran the first successful 3-fiber batch (18-1/2/3, 2026-09-11).
MACRO_ENTRY_UUID = "6c6729c8ae2c11f1a61cfa756ed9a1e2"

# NO BACKSLASHES IN ANY DOCSTRING BELOW.
# Dragonfly parses macro docstrings as reStructuredText and converts the result
# to XML. RST turns every backslash into a NULL byte, which is an invalid XML
# token, and the exception kills the whole startup macro-cache scan -- taking
# unrelated macros down with it. A Windows path in a docstring is enough to do
# it. (Dragonfly's own recorded macros have this bug; measured 2026-09-11.)
MACRO_ENTRY_TEMPLATE = '''"""

:author: df_pipeline
:contact:
:email:
:organization:
:address:
:copyright:
:date: @@DATE@@
:dragonflyVersion: 2025.1.0.2081
:UUID: @@UUID@@
"""

__version__ = '1.0.0'

# Macro name: df_macro_entry

# ********** BEGIN MACRO ********** #
"""
Entry point for a df_pipeline batch. Reads the queue path from the MYO_QUEUE
environment variable and hands it to df_fiber_queue.

:name: dfMacroEntry
:execution: execute
"""

# ----- BEGIN INPUT ARGUMENT DEFINITION ----- #
# ----- END INPUT ARGUMENT DEFINITION ----- #
import os
import sys

# Hardcoded, not derived from __file__ -- the macro player does not define
# __file__ (measured: has_file false). And this file lives in Dragonfly's
# Macros folder, not next to df_fiber_queue, so there is nothing to derive from.
MACROS = r"@@MACROS@@"
if MACROS not in sys.path:
    sys.path.insert(0, MACROS)

import df_fiber_queue

df_fiber_queue.main(os.environ.get("MYO_QUEUE"))

# ********** END MACRO ********** #
'''


def install_macro_entry() -> Path:
    """ Write df_macro_entry into Dragonfly's Macros folder and return its path.

        Rewritten every run. It is generated, cheap, and self-repairing -- if
        the user deletes it, or the macros/ folder moves, the next run fixes it
        without anyone needing to know this file exists.   """

    DF_MACROS_DIR.mkdir(parents=True, exist_ok=True)
    target = DF_MACROS_DIR / ("df_macro_entry_%s.py" % MACRO_ENTRY_UUID)

    # Remove entry macros left under any other uuid. Only files this function
    # owns -- the df_macro_entry_ prefix -- are ever touched.
    for stale in DF_MACROS_DIR.glob("df_macro_entry_*.py"):
        if stale != target:
            stale.unlink()
            print("[install_macro_entry] removed stale %s" % stale.name)

    body = (MACRO_ENTRY_TEMPLATE
            .replace("@@DATE@@", datetime.now().strftime("%b %d %Y %H:%M"))
            .replace("@@UUID@@", MACRO_ENTRY_UUID)
            .replace("@@MACROS@@", str(MACROS)))

    target.write_text(body, encoding="utf-8")
    print("[install_macro_entry] %s" % target)
    return target


# ------------------------------------------------------------- the poller --
# phase -> seconds that phase may go without any sign of life. Generous because
# df_process_segmentation beats ONCE at the start of each phase: inside "objects" the heartbeat
# never moves, so a tight budget would call a working fiber stalled.
PHASE_BUDGET_SECS = {
    None:                 420,   # fiber not started -- Dragonfly is still booting
    "import":             300,
    "segment":            720,   # two ~80s inferences plus a cold model load
    "save segmentation":  600,
    "mask":               900,
    "objects":           1200,
    "done":               120,   # beat says done but no status file yet
}


def _heartbeat(run_dir: Path) -> str:
    try:
        return (run_dir / "df_heartbeat.txt").read_text(encoding="utf-8").strip()
    except Exception:
        return ""


def _log_size(run_dir: Path) -> int:
    try:
        return (run_dir / "df_process_segmentation.log").stat().st_size
    except Exception:
        return -1


PROGRESS_WIDTH = 104
def clear_progress_bar():
    """ Wipe the in-place bar so an ordinary print does not land on top of it.

        Call before ANY other print inside the poll loop. Without it the two
        collide and leave a mangled half-line, which makes a real warning hard to
        read at exactly the moment you need to read it.   """
    print("\r" + " " * PROGRESS_WIDTH + "\r", end="", flush=True)

def _mmss(seconds) -> str:
    """ 2591 -> '43:11'. A run is tens of minutes, so hours never appear. """
    seconds = max(0, int(seconds))
    return "%d:%02d" % (seconds // 60, seconds % 60)

def progress_bar(done, total, stem, phase, elapsed, remaining, width=16):
    """ Progress bar in terminal during Dragonfly phase of pipeline."""
    fill = int(width * done / total) if total else 0
    bar = "=" * fill + "-" * (width - fill)
    eta = ("~%s left" % _mmss(remaining)) if remaining else "estimating"
    line = "[%s] %d/%d  %-22s %-16s %s elapsed  %s" % (
        bar, done, total, stem, phase or "starting", _mmss(elapsed), eta)
    return line.ljust(PROGRESS_WIDTH)[:PROGRESS_WIDTH]



def run_dragonfly(queue_path: Path, stems: list[str],
                  poll_secs: int = 5, stall_floor_secs: int = 720,
                  keep_open: bool = True) -> dict:
    """ Launch Dragonfly on the queue and wait for it, fiber by fiber.

        Returns {stem: df_status dict | None}. None means that fiber never
        produced a status file -- stalled, or the batch died before reaching it.

        WHY Popen AND A POLL LOOP
        Dragonfly has no headless mode and never exits on its own, so run()
        would block forever. And a status file is the only completion signal
        either side has: there is no exit code, and a macro that raises is
        swallowed by the macro player.

        STALL DETECTION
        The heartbeat alone cannot tell "still working" from "a modal dialog is
        waiting for a human" -- within one phase it never moves. df_process_segmentation.log is
        opened in APPEND mode and every check() writes to it, so a live phase
        grows it. A fiber is stalled only when the heartbeat AND the log size
        have both been unchanged for that phase's budget.   """

    run_root = queue_path.parent
    entry = install_macro_entry()

    for signal in ("batch_done.json", "batch_progress.json", "dragonfly_pid.txt"):
        (run_root / signal).unlink(missing_ok=True)

    env = dict(os.environ, MYO_QUEUE=str(queue_path))
    print("[run_dragonfly] launching -- the GUI will open, leave it alone")
    print("[run_dragonfly] ~4 min of startup before the first fiber begins")
    # The binary documents "-play_macro macro_path [argument_path]". Every launch
    # that has ever dispatched passed a second argument, so one is passed here.
    # Whether it is REQUIRED is unknown: the one-argument launch that failed on
    # 2026-09-11 also had the license dialog blocking startup, which is what
    # broke every failed launch that day.
    #
    # The macro cannot READ it (argv arrives empty), so the queue travels by
    # MYO_QUEUE. The queue path is passed anyway so the two agree if a future
    # Dragonfly version starts delivering it.
    proc = subprocess.Popen(
        [str(DRAGONFLY_EXE), "-play_macro", str(entry), str(queue_path)], env=env)

    results = {}
    pending = list(stems)
    signature = None
    last_change = time.time()

    # For the bar. section_times is how long each FINISHED section actually took,
    # which makes a better estimate than PHASE_BUDGET_SECS: it is measured on this
    # machine, on this data, and it self-corrects if a biopsy runs slow.
    run_started = time.time()
    section_started = time.time()
    section_times = []

    interrupted = False
    try:
        while pending:
            stem = pending[0]
            run_dir = run_root / stem
            status_file = run_dir / "df_status.json"

            if status_file.exists():
                time.sleep(0.5)                      # let the write land
                clear_progress_bar()
                try:
                    with open(status_file, encoding="utf-8") as fh:
                        results[stem] = json.load(fh)
                except Exception as exc:
                    print("[run_dragonfly] %s status unreadable: %s" % (stem, exc))
                    results[stem] = None
                state = (results[stem] or {}).get("state", "?")
                took = time.time() - section_started
                section_times.append(took)
                print("[run_dragonfly] %s -> %s  (%d/%d, %s)"
                      % (stem, state, len(results), len(stems), _mmss(took)))
                pending.pop(0)
                section_started = time.time()
                signature, last_change = None, time.time()
                continue

            # df_fiber_queue finished without producing this fiber's status: it
            # crashed, or the queue and the stem list disagree. Either way,
            # waiting longer cannot help.
            if (run_root / "batch_done.json").exists():
                clear_progress_bar()
                print("[run_dragonfly] batch reported done with %d fiber(s) unaccounted for"
                      % len(pending))
                break

            if proc.poll() is not None:
                clear_progress_bar()
                print("[run_dragonfly] Dragonfly exited early (code %s)" % proc.returncode)
                break

            dismiss_dialogs()
            beat = _heartbeat(run_dir)
            current = (beat, _log_size(run_dir))
            if current != signature:
                signature, last_change = current, time.time()

            phase = beat.split(" ", 1)[1] if " " in beat else None
            budget = max(PHASE_BUDGET_SECS.get(phase, 600), stall_floor_secs)
            if time.time() - last_change > budget:
                clear_progress_bar()
                print("[run_dragonfly] STALLED: %s has not moved in phase '%s' for %ds"
                      % (stem, phase or "not started", budget))
                print("[run_dragonfly] most likely a modal dialog -- look at the window")
                break

            # Redrawn in place every poll. The estimate is the mean of finished
            # sections times what is left, minus however far into the current one
            # we already are. Nothing to go on until the first one finishes, and
            # progress_bar says "estimating" rather than guessing.
            mean = (sum(section_times) / len(section_times)) if section_times else 0
            remaining = max(0.0, mean * len(pending) - (time.time() - section_started)) \
                if mean else 0
            print("\r" + progress_bar(len(results), len(stems), stem, phase,
                                      time.time() - run_started, remaining),
                  end="", flush=True)

            time.sleep(poll_secs)

    except BaseException:
        # Ctrl-C, or anything else thrown out of the loop. Dragonfly is a
        # SEPARATE process running a self-driving macro queue -- nothing in here
        # keeps it alive, so stopping the poller used to leave it quietly
        # segmenting every remaining section with no terminal left to say so.
        # Stopping the watcher has to stop the work.
        interrupted = True
        print("")
        print("[run_dragonfly] interrupted -- closing Dragonfly")
        raise
    finally:
        # Give df_fiber_queue a moment to write batch_done.json after the last
        # section's status. Dragonfly stays open by default, so without this
        # tidy_run_folder could delete the message files while it is still
        # writing. Skipped when interrupted: no last section is coming, and a
        # minute of apparent hanging after Ctrl-C reads as being ignored.
        if not interrupted:
            deadline = time.time() + 60
            while (not (run_root / "batch_done.json").exists() and proc.poll() is None
                   and time.time() < deadline):
                time.sleep(1)
        # Only with --close-dragonfly: kill the pid df_fiber_queue reported.
        # proc.pid is the splash launcher, which re-execs -- killing it can leave
        # the real process running forever.
        pid = proc.pid
        try:
            pid = int((run_root / "dragonfly_pid.txt").read_text().strip())
        except Exception:
            pass
        if keep_open and not interrupted:
            # Leave the session up so the images and segmentations can be
            # inspected. Nothing downstream waits on Dragonfly any more.
            print("[run_dragonfly] Dragonfly LEFT OPEN (pid %d)" % pid)
        else:
            # keep_open is about reviewing a FINISHED batch. An interrupted one
            # is not that, and leaving it open would mean leaving it running.
            kill_pid(pid, "(interrupted)" if interrupted else "(batch finished)")

    for stem in pending:
        results.setdefault(stem, None)
    return results


# Files that exist only so df_pipeline and the macros can talk while Dragonfly
# runs. Once every section has succeeded, nothing reads them again.
RUN_MESSAGE_FILES = ("queue.json", "batch_progress.json", "batch_done.json", "dragonfly_pid.txt")
SECTION_MESSAGE_FILES = ("job.json", "df_status.json", "df_heartbeat.txt")


def tidy_run_folder(run_root: Path, results: dict) -> bool:
    """ After a launch where EVERY section succeeded, cut _run/<run_id>/ down to
        what a person reads:

            df_fiber_queue.log   the queue's own log
            run_summary.json     every section's status (state, seconds, checks...)
            <stem>.log           each section's df_process_segmentation.log

        The message files are deleted. batch_done.json is not kept as the summary
        because Dragonfly can be closed before it is written; run_summary.json is
        built from the status files run_dragonfly already read.

        If ANY section failed or never reported, nothing is touched -- those files
        are what you debug from. Returns True if the folder was fully tidied.   """

    if not results or not all(st and st.get("state") == "ok" for st in results.values()):
        print("[tidy_run_folder] not every section succeeded -- left %s as is for debugging"
              % run_root.name)
        return False

    summary = {"run_id": run_root.name, "sections": results}
    (run_root / "run_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    problems = []
    for stem in results:
        section = run_root / stem
        try:
            log = section / "df_process_segmentation.log"
            if log.exists():
                log.replace(run_root / ("%s.log" % stem))
            for name in SECTION_MESSAGE_FILES:
                (section / name).unlink(missing_ok=True)
            section.rmdir()          # fails, and is reported, if anything unexpected is left
        except OSError as exc:
            problems.append("%s: %s" % (stem, exc))
    for name in RUN_MESSAGE_FILES:
        try:
            (run_root / name).unlink(missing_ok=True)
        except OSError as exc:
            problems.append("%s: %s" % (name, exc))

    for problem in problems:
        print("[tidy_run_folder] could not tidy %s" % problem)
    print("[tidy_run_folder] %s -> df_fiber_queue.log, run_summary.json, %d section log(s)"
          % (run_root.name, len(results)))
    return not problems


# -------------------------------------------------------- stage 3: analysis --
def run_analysis(stems: list[str], plots: bool = False) -> tuple[dict, bool]:
    """ Analyze each fiber, then rebuild the master workbook.

        Returns ({stem: "ok" | "<ExcType>: <message>"}, master_rebuilt).

        IN-PROCESS, not a subprocess: df_pipeline and python_analysis share the
        conda interpreter, so calling run_fiber directly gives each fiber's real
        exception instead of one ambiguous exit code. The import is lazy because
        python_analysis pulls in pandas/scipy/sklearn, and a Fiji-only or
        Dragonfly-only run should not pay for that.

        rebuild_master() runs even when fibers failed -- otherwise the workbook
        disagrees with per-fiber CSVs that were already written.   """

    import python_analysis as pa

    results = {}
    for stem in stems:
        try:
            pa.run_fiber(stem, plots=plots, write=True)
            results[stem] = "ok"
        except Exception as exc:        # not BaseException: Ctrl-C must still abort
            results[stem] = "%s: %s" % (type(exc).__name__, exc)
            print("[run_analysis] %s FAILED -- %s" % (stem, results[stem]))

    try:
        pa.rebuild_master()
        master_ok = True
    except PermissionError as exc:
        print("[run_analysis] master NOT rebuilt -- %s" % exc)
        master_ok = False

    return results, master_ok


# ---------------------------------------------------------------------- main --
STAGES = ("fiji", "dragonfly", "analysis")


def discover(from_stage: str, only: list[str]) -> list[str]:
    """ Which fibers to run, based on where the run starts.

        fiji       every ND2 in RAW_DIR
        dragonfly  every stem with BOTH TIFs in input_data -- starts from
                   already-split images without touching Fiji
        analysis   --only is required: a re-analysis is always chosen by hand

        --only narrows any of them.   """

    if from_stage == "fiji":
        if not RAW_DIR.is_dir():
            print("[discover] raw folder does not exist: %s" % RAW_DIR)
            return []
        # Only files that parse as sections. Every biopsy folder carries extras
        # -- overview scans like 24_Wu_7_D3_L, ECM images, fiber bundles -- and
        # Fiji correctly refuses them (an overview has one channel, not two).
        # Before this they stayed in the stem list and were reported as failed
        # sections, so NO biopsy could ever come back clean and a real failure
        # was buried in noise that was never a section to begin with.
        all_nd2 = sorted(RAW_DIR.glob("*.nd2"))
        stems = [f.stem for f in all_nd2 if parse_stem_ok(f.stem)]
        skipped = [f.stem for f in all_nd2 if not parse_stem_ok(f.stem)]
        if skipped:
            print("[discover] ignoring %d file(s) that are not sections: %s"
                  % (len(skipped), ", ".join(skipped)))
        if not stems:
            # The easy mistake with --raw-dir is pointing at the drive root rather
            # than one biopsy folder. Say which folders are there instead of just
            # reporting nothing to do.
            nested = sorted({p.parent for p in RAW_DIR.glob("*/*.nd2")})
            if nested:
                print("[discover] no ND2 files directly in %s, but %d subfolder(s) "
                      "have them.\n  Add --all-biopsies to run them all one at a "
                      "time, or point --raw-dir at ONE of these:" % (RAW_DIR, len(nested)))
                for folder in nested[:15]:
                    print("    %s   (%d nd2)" % (folder, len(list(folder.glob("*.nd2")))))
                if len(nested) > 15:
                    print("    ... and %d more" % (len(nested) - 15))
    elif from_stage == "dragonfly":
        suffix = DAPI_TOKEN + ".tif"
        stems = [f.name[:-len(suffix)] for f in sorted(DAPI_DIR.glob("*" + suffix))]
        stems = [stem for stem in stems if tif_paths(stem)[1].exists()]
    else:
        stems = list(only)

    if only:
        stems = [stem for stem in stems if stem in only]
    return stems


def collect_warnings(run_id: str) -> list:
    """ Every non-fatal check that FAILED, across the sections of one run.

        A fatal check stops its section and lands in the table as a failure. A
        non-fatal one is just recorded in df_status.json and nobody opens that, so
        the thing it exists to tell you is invisible. The dim-channel warning is
        the case this was built for: a weak stain does not fail anything, it
        quietly produces a wrong segmentation, and a two-hour run finishing with
        27 'ok' rows is exactly when you would never go looking.

        Returns [(stem, check, value, expected)], empty when a run folder has
        already been tidied away or nothing warned.   """
    out = []
    run_root = RUN_ROOT / run_id
    if not run_root.is_dir():
        return out
    for status in sorted(run_root.glob("*/df_status.json")):
        try:
            with open(status, encoding="utf-8") as fh:
                payload = json.load(fh)
        except Exception:
            continue
        stem = payload.get("stem", status.parent.name)
        for check in payload.get("checks", []):
            if not check.get("passed", True) and not check.get("fatal", True):
                out.append((stem, check.get("check", "?"),
                            check.get("value"), check.get("expected")))
    return out


def format_report(report: dict, stages: tuple, master_ok, seconds: float, note: str = "",
                  warnings: list = None) -> str:
    """ The end-of-run table as text: one row per section, one column per stage that
        ran, then the full text of anything that went wrong (the table truncates it).

        master_ok   True / False once the analysis stage has run, None if it never did
        note        why the run stopped early or crashed, if it did
        warnings    non-fatal checks that failed, from collect_warnings. These do not
                    make a section fail, so without printing them here they reach
                    nobody.   """

    width = 22 + 18 * len(stages)
    lines = ["", "=" * width,
             "%-22s" % "fiber" + "".join("%-18s" % stage for stage in stages),
             "-" * width]
    for stem, row in report.items():
        cells = []
        for stage in stages:
            value = row.get(stage, "not run")
            short = value if len(value) <= 16 else value[:13] + "..."
            cells.append("%-18s" % short)
        lines.append("%-22s" % stem + "".join(cells))
    lines.append("-" * width)
    master = {True: "rebuilt", False: "NOT rebuilt"}.get(master_ok, "not rebuilt (analysis did not run)")
    lines.append("master workbook %s  |  %.1f min" % (master, seconds / 60))
    if note:
        lines.append(note)

    for stem, row in report.items():
        for stage in stages:
            value = row.get(stage, "not run")
            if value not in ("ok", "skipped_existing", "not run"):
                lines.append("  %s  %s: %s" % (stem, stage, value))

    # Loud on purpose. These sections finished and say "ok" in the table above,
    # which is exactly why the warning has to be impossible to scroll past.
    if warnings:
        lines.append("")
        lines.append("!" * width)
        lines.append("WARNINGS -- %d section(s) finished but something looks wrong"
                     % len({w[0] for w in warnings}))
        lines.append("!" * width)
        for stem, check, value, expected in warnings:
            lines.append("  %-22s %-24s got %s, wanted %s"
                         % (stem, check, value, expected))
        lines.append("These did NOT fail. Their results are in the master and may be "
                     "wrong.")
    return "\n".join(lines)


# A section is "failed" on exactly the terms format_report already uses, so the
# table and the CSV can never disagree about what went wrong. "not run" is excluded
# on purpose: it is the consequence of an earlier stage failing, not a second fault,
# and recording it would bury the real cause under follow-on noise.
NOT_A_FAILURE = ("ok", "skipped_existing", "not run")


def record_failures(report: dict, stages: tuple, run_id: str) -> None:
    """ Append every failed section-stage to output_data/run_failures.csv.

        run_history only ever gets a row for a section that SUCCEEDED, so without
        this a failure leaves nothing in output_data: a section that crashed is
        indistinguishable from one that was never run. Found on 2026-10-08, when
        1_D3_L_Fiber7-2_02 died in analysis and the only durable record was a
        timestamped _run folder nobody would think to open.

        The full traceback already lives in the per-section run log. This records
        WHICH log to read, not a copy of it.   """

    rows = []
    for stem, row in report.items():
        for stage in stages:
            value = row.get(stage, "not run")
            if value in NOT_A_FAILURE:
                continue
            log = (PROJECT_ROOT / "Dragonfly Analysis" / "output_data" / "per_section"
                   / stem / ("%s_run.log" % stem))
            rows.append({"run_utc": datetime.utcnow().isoformat(timespec="seconds"),
                         "run_id": run_id,
                         "stem": stem,
                         "stage": stage,
                         "error": value,
                         "log": str(log) if log.exists() else ""})
    if not rows:
        return
    try:
        sys.path.insert(0, str(PROJECT_ROOT / "src"))
        from writing import append_failures
        append_failures(rows)
    except Exception as exc:
        # Never let bookkeeping replace the real error. The report file and the
        # per-section logs are already on disk by this point.
        print("[record_failures] could not write the failures file: %s" % exc)


def save_report(run_id: str, text: str) -> Path:
    """ Keep the end-of-run table in _run/<run_id>/run_report.txt -- terminal
        scrollback is not a record. Called on every way out of main(), including
        a crash or Ctrl-C, which is when the table matters most. """

    path = RUN_ROOT / run_id / "run_report.txt"
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text.lstrip("\n") + "\n", encoding="utf-8")
        print("[main] report saved -> %s" % path)
    except OSError as exc:
        print("[main] could not save the report: %s" % exc)
    return path


def biopsy_folders(parent: Path) -> list:
    """ Subfolders of `parent` that directly contain ND2 files, sorted. """
    return sorted({p.parent for p in parent.glob("*/*.nd2")})


def biopsy_done(folder: Path) -> bool:
    """ Has every section in this biopsy already been analysed?

        Lets a 60-hour run be interrupted and restarted without redoing work.
        Keyed on the per-section summary because that is the last thing written
        for a section, so a half-finished one is never mistaken for a done one. """
    sections = PROJECT_ROOT / "Dragonfly Analysis" / \
        os.environ.get("MYO_OUTPUT_DIR", "output_data") / "per_section"
    stems = [f.stem for f in folder.glob("*.nd2")
             if parse_stem_ok(f.stem)]
    if not stems:
        return True                       # nothing analysable in here
    return all((sections / s / ("%s_summary.csv" % s)).exists() for s in stems)


def parse_stem_ok(stem: str) -> bool:
    """ Does this filename parse as a section? Overview scans, ECM images and
        fiber bundles do not, and the pipeline skips them. """
    try:
        sys.path.insert(0, str(PROJECT_ROOT / "src"))
        from loading import parse_fiber_name
        return bool(parse_fiber_name(stem)["matched"])
    except Exception:
        return True                       # cannot tell -- let the pipeline decide


def clear_split_images(folder: Path) -> int:
    """ Delete the split images belonging to ONE biopsy, between biopsies.

        A biopsy is ~68 GB of TIFs and there are 34 of them, so without this a
        full sweep fills the disk around the fourth one.

        Deletes ONLY the two TIFs for each stem in that biopsy, derived through
        tif_paths so it can never drift from what Fiji wrote. It does not empty
        the folder, so anything the run did not create survives -- this is the
        first thing in the pipeline that deletes without asking, and it should
        only ever remove what it made.   """
    removed = 0
    for nd2 in sorted(folder.glob("*.nd2")):
        for tif in tif_paths(nd2.stem):
            try:
                if tif.exists():
                    tif.unlink()
                    removed += 1
            except Exception as exc:
                print("[clear_split_images] could not delete %s: %s" % (tif.name, exc))
    return removed


def run_all_biopsies(parent: Path, args, selected: list = None) -> int:
    """ Run every biopsy under `parent`, one at a time, clearing between them.

        Not a recursive glob. Fiji splits every ND2 in the folder it is given
        BEFORE Dragonfly starts, so pointing it at a drive with ~1000 sections
        would try to write ~2.3 TB of TIFs before segmenting anything. One
        biopsy at a time with a clear-down between is the only shape that fits
        on disk.

        Each biopsy is a full, independent run with its own run folder and
        report, so one failing cannot take down the rest.   """
    folders = biopsy_folders(parent)
    if not folders:
        print("[all-biopsies] no subfolder of %s contains ND2 files" % parent)
        return 1

    # Once, before anything starts. Each biopsy also carries --defer-master so a
    # workbook opened LATER costs only that rebuild, but there is no reason to
    # begin a sweep that is already going to end with a stale workbook.
    import python_analysis as pa
    try:
        pa.check_master_writable()
    except PermissionError as exc:
        print(exc)
        print("[all-biopsies] not starting -- close the workbook and run again")
        return 3

    # With --all-biopsies, --only names BIOPSY FOLDERS rather than sections,
    # because that is the unit being run here. Matched case-insensitively, since
    # these names are long and contain spaces and nobody should have to get the
    # capitals right.
    if selected:
        wanted = {s.strip().lower() for s in selected}
        chosen = [f for f in folders if f.name.lower() in wanted]
        missing = wanted - {f.name.lower() for f in chosen}
        if missing:
            print("[all-biopsies] no biopsy folder named: %s"
                  % ", ".join(sorted(missing)))
            print("  available under %s:" % parent)
            for f in folders:
                print("    %s" % f.name)
            return 1
        folders = chosen

    print("\n%s\n%d biopsy folder(s) under %s\n%s" % ("=" * 70, len(folders), parent, "=" * 70))
    # Skipping exists for ONE reason: letting a 60-hour sweep be interrupted and
    # restarted without redoing twenty biopsies. It has no business overriding an
    # explicit request, so naming biopsies with --only always runs them, and
    # --redo turns it off for a whole sweep.
    rerun = bool(selected) or getattr(args, "redo", False)
    todo, skipped = [], 0
    for folder in folders:
        done = False if rerun else biopsy_done(folder)
        print("  %-46s %s" % (folder.name, "already analysed, skipping" if done else "queued"))
        skipped += done
        if not done:
            todo.append(folder)
    if skipped:
        print("  (add --redo to run the skipped one(s) again)")
    if not todo:
        print("\nevery biopsy is already analysed -- nothing to do."
              " Add --redo to run them again")
        return 0
    print("\nrunning %d, clearing split images between each" % len(todo))

    outcomes = {}
    started = time.time()
    for i, folder in enumerate(todo, start=1):
        print("\n%s\n[all-biopsies] %d/%d  %s\n%s"
              % ("=" * 70, i, len(todo), folder.name, "=" * 70))
        # ALWAYS close Dragonfly at the end of each biopsy. This is not optional
        # in a sweep: Dragonfly left open makes the NEXT launch back off silently
        # and write no status, so every later biopsy stalls out and produces
        # nothing. That is exactly what happened on 2026-10-23 -- biopsy one ran
        # 30 sections perfectly, then 33 biopsies in a row did nothing and the
        # sweep burned 10.5 hours waiting out stall timers.
        #
        # A kept session is for reviewing one biopsy by hand. It makes no sense
        # across 34 of them, and session batching already saves the objects to
        # disk at every group boundary, so nothing is lost by closing.
        sub = ["--raw-dir", str(folder), "--close-dragonfly", "--defer-master"]
        if args.from_stage != "fiji":
            sub += ["--from-stage", args.from_stage]
        if args.session_batch != SESSION_BATCH_SIZE:
            sub += ["--session-batch", str(args.session_batch)]
        if args.output_tag:
            sub += ["--output-tag", args.output_tag]

        try:
            code = main(sub)
        except KeyboardInterrupt:
            # One biopsy must never take down the other 33 -- but Ctrl-C is not
            # one biopsy failing, it is being told to stop. Caught by the clause
            # below, it moved on to the next biopsy instead.
            print("[all-biopsies] interrupted -- stopping the sweep")
            raise
        except BaseException as exc:
            # One biopsy must never take down the other 33.
            code = -1
            print("[all-biopsies] %s CRASHED: %s: %s" % (folder.name, type(exc).__name__, exc))
            print(traceback.format_exc())
        outcomes[folder.name] = code

        freed = clear_split_images(folder)
        print("[all-biopsies] cleared %d split image(s) for %s" % (freed, folder.name))

    print("\n%s\n[all-biopsies] %d biopsy(s) in %.1f h\n%s"
          % ("=" * 70, len(todo), (time.time() - started) / 3600, "=" * 70))
    meaning = {0: "ok", 1: "nothing to run", 2: "a section failed",
               3: "stage failure -- nothing was processed",
               4: "every section ok, workbook not rebuilt", -1: "crashed"}
    for name, code in outcomes.items():
        print("  %-46s %s" % (name, meaning.get(code, "exit %s" % code)))
    if any(code == 4 for code in outcomes.values()):
        print("")
        print("  the workbook is out of date, the sections are not. Close Excel "
              "and run")
        print("    python reanalyze_all.py --no-history")
    return 0 if all(c == 0 for c in outcomes.values()) else 2


def main(argv: list[str] = None) -> int:
    """ Exit codes: 0 all ok, 1 nothing to run / bad arguments, 2 at least one
        fiber failed somewhere, 4 every fiber ok but the master workbook could
        not be rebuilt, 3 stage-level failure (workbook locked at the start, Fiji
        wrote no status, master not rebuilt).   """

    import argparse
    parser = argparse.ArgumentParser(
        description="Fiji -> Dragonfly -> analysis in one command.")
    parser.add_argument("--from-stage", choices=STAGES, default="fiji",
                        help="start here and run every later stage (default: fiji)")
    parser.add_argument("--only", action="append", default=[], metavar="NAME",
                        help="what to run, repeatable. With --all-biopsies this is "
                             "a BIOPSY FOLDER name, matched case-insensitively and "
                             "quoted if it contains spaces. Otherwise it is a "
                             "section stem such as 18_BL_R_Fiber1-1_01. Required "
                             "with --from-stage analysis")
    parser.add_argument("--output-tag", metavar="NAME",
                        help="write EVERYTHING this run produces into a parallel set "
                             "of folders instead of the usual ones: Dragonfly's CSVs "
                             "and masks go to data-NAME/ and the analysis, master, "
                             "history and failures go to 'Dragonfly Analysis/NAME'. "
                             "For comparing a change in method against existing "
                             "results without overwriting them.")
    parser.add_argument("--raw-dir", metavar="PATH",
                        help="where the ND2 files are. Point it at ONE biopsy folder, "
                             "normally on an external drive, so they never have to be "
                             "copied locally. The split images still go to input_data. "
                             "(default: Dragonfly Analysis/raw_data)")
    parser.add_argument("--all-biopsies", action="store_true",
                        help="run every biopsy under --raw-dir (or under the "
                             "default raw folder) one at a time, deleting each one's "
                             "split images before the next. Skips biopsies already "
                             "analysed, so an interrupted sweep can be restarted")
    parser.add_argument("--session-batch", type=int, default=SESSION_BATCH_SIZE,
                        metavar="N",
                        help="save a .ORSSession every N sections and release them "
                             "from memory, so each file is openable and a long run "
                             "does not grow. 0 keeps everything loaded for the whole "
                             "run (default: %d)" % SESSION_BATCH_SIZE)
    parser.add_argument("--redo", action="store_true",
                        help="run biopsies that have already been analysed "
                             "instead of skipping them. The skipping is only "
                             "there so an interrupted sweep can be restarted; "
                             "naming biopsies with --only already implies this")
    parser.add_argument("--defer-master", action="store_true",
                        help="carry on when the master workbook is open instead "
                             "of stopping, and leave rebuilding it to the next "
                             "run. What a sweep passes to each biopsy, so one "
                             "open workbook cannot cost it the segmentation")
    parser.add_argument("--close-dragonfly", action="store_true",
                        help="release each section's images and segmentations and "
                             "close Dragonfly when done. By default Dragonfly stays "
                             "open with every section loaded for review; use this for "
                             "batches too big to hold (~5 GB per section)")
    args = parser.parse_args(argv)

    if args.from_stage == "analysis" and not args.only:
        parser.error("--from-stage analysis needs at least one --only STEM")

    if args.all_biopsies:
        # Without --raw-dir, sweep the default raw folder. Biopsy folders live
        # there whenever they have been copied off the drive, and requiring the
        # path to be retyped for the folder the pipeline already reads by
        # default was the only thing standing in the way.
        parent = Path(args.raw_dir).expanduser() if args.raw_dir else RAW_DIR
        if not parent.is_dir():
            parser.error("--raw-dir does not exist: %s" % parent)
        return run_all_biopsies(parent, args, selected=args.only)

    # Before anything reads it. Rebound in globals() because discover() and
    # run_fiji() both resolve RAW_DIR at call time.
    if args.raw_dir:
        raw = Path(args.raw_dir).expanduser()
        if not raw.is_dir():
            parser.error("--raw-dir does not exist: %s" % raw)
        os.environ["MYO_RAW_DIR"] = str(raw)
        globals()["RAW_DIR"] = raw
        print("[main] reading ND2 files from %s" % raw)

    # A folder holding biopsy FOLDERS can only mean a sweep. Fiji splits the ND2s
    # sitting directly in the folder it is given, so a parent folder has nothing
    # for it to do -- and printing "add --all-biopsies" only means retyping the
    # same command. Taken only when the folder has no sections of its own, so it
    # can never pre-empt a normal run. Announced, never silent.
    if (args.from_stage == "fiji" and not any(RAW_DIR.glob("*.nd2"))
            and any(RAW_DIR.glob("*/*.nd2"))):
        print("[main] %s holds biopsy folders, not sections -- running them one "
              "at a time" % RAW_DIR)
        return run_all_biopsies(RAW_DIR, args, selected=args.only)

    # BEFORE python_analysis or writing are imported, because both read these at
    # import time into module constants that everything else closes over. Rebinding
    # this module's DATA_DIR too, since write_jobs has already captured the default.
    if args.output_tag:
        tag = args.output_tag
        os.environ["MYO_OUTPUT_DIR"] = tag
        os.environ["MYO_DATA_DIR"] = "data-%s" % tag
        globals()["DATA_DIR"] = PROJECT_ROOT / ("data-%s" % tag)
        DATA_DIR.mkdir(parents=True, exist_ok=True)
        (PROJECT_ROOT / "Dragonfly Analysis" / tag).mkdir(parents=True, exist_ok=True)
        print("[main] --output-tag %s" % tag)
        print("       Dragonfly CSVs and masks -> %s" % DATA_DIR)
        print("       analysis and master      -> %s"
              % (PROJECT_ROOT / "Dragonfly Analysis" / tag))

    stems = discover(args.from_stage, args.only)
    if not stems:
        print("nothing to run -- no fibers found for --from-stage %s" % args.from_stage)
        return 1
    print("fibers: %s" % ", ".join(stems))

    stages = STAGES[STAGES.index(args.from_stage):]
    started = time.time()

    # Every run ends in the analysis stage, and an open workbook would only
    # surface after hours of segmentation. Check it before anything starts.
    import python_analysis as pa
    try:
        pa.check_master_writable()
    except PermissionError as exc:
        print(exc)
        if not args.defer_master:
            return 3
        # Inside a sweep this must not be fatal. The workbook is rebuilt from
        # scratch out of the per-section summaries every time, so skipping one
        # rebuild costs nothing, while abandoning the biopsy throws away the
        # segmentation too. On 2026-10-27 two biopsies did no work at all
        # because Excel happened to be open.
        print("[main] --defer-master: processing the sections anyway, and leaving "
              "the workbook to the next run that finds it closed")

    # One id for the whole run: the Dragonfly launch folder and run_report.txt share it.
    run_id = new_run_id()
    report = {stem: {} for stem in stems}
    master_ok = None            # None until the analysis stage has run
    note = ""

    try:
        if "fiji" in stages:
            before = scan_existing(stems)                  # snapshot BEFORE Fiji
            # Fiji's own chatter no longer reaches the terminal, so these two
            # lines are the only sign the stage is alive -- and it is minutes of
            # silence on a 30-section biopsy. Say what it is doing, then what
            # happened; the detail is in fiji_output.log either way.
            print("[fiji] splitting %d section(s) into DAPI + NUCLEOLIN TIFs" % len(stems))
            fiji_started = time.time()
            status = run_fiji(STATUS_FILE,
                              files=[stem + ".nd2" for stem in stems],
                              log_path=RUN_ROOT / run_id / "fiji_output.log")
            if status is None:
                note = "STOPPED: Fiji wrote no status file"
                print("[main] Fiji wrote no status file -- stopping")
                return 3
            verdict = fiji_verdict(stems, before)
            outcomes = list(verdict.values())
            print("[fiji] done in %.0fs -- %d split, %d already present, %d failed"
                  % (time.time() - fiji_started,
                     outcomes.count("ok"),
                     outcomes.count("skipped_existing"),
                     outcomes.count("failed")))
            for stem in stems:
                report[stem]["fiji"] = verdict[stem]
            stems = [stem for stem in stems if verdict[stem] != "failed"]

        if "dragonfly" in stages and stems:
            # Two separate things, and --close-dragonfly used to conflate them:
            #   keep_open    leave the PROCESS running after the batch
            #   keep_session let each fiber's objects accumulate in memory
            #
            # Session batching already releases objects at every group boundary,
            # so the per-fiber release is redundant and would leave nothing for
            # the boundary to save. Keeping them separate means a sweep can batch
            # sessions AND still close Dragonfly at the end, which it must do or
            # the next biopsy's launch backs off and silently does nothing.
            keep_open = not args.close_dragonfly
            keep_session = True if args.session_batch else keep_open

            if keep_session and not args.session_batch and len(stems) > 20:
                print("[main] WARNING: %d sections will stay loaded in Dragonfly (~5 GB each, "
                      "127 GB on this machine). Pass --close-dragonfly for a batch this big."
                      % len(stems))
            queue = write_jobs(stems, run_id, keep_session=keep_session,
                               session_batch=args.session_batch)
            results = run_dragonfly(queue, stems, keep_open=keep_open)
            tidy_run_folder(queue.parent, results)
            for stem in stems:
                st = results.get(stem)
                report[stem]["dragonfly"] = "no status" if st is None else st.get("state", "?")
            stems = [stem for stem in stems if report[stem]["dragonfly"] == "ok"]

        if "analysis" in stages and stems:
            results, master_ok = run_analysis(stems)
            for stem, outcome in results.items():
                report[stem]["analysis"] = outcome

        failed = any(row.get(stage) not in ("ok", "skipped_existing")
                     for row in report.values() for stage in stages)
        if failed:
            return 2
        # Its own code, not 3. Every section ran and every result is on disk;
        # only the workbook is stale. Reported as a stage failure, it was
        # indistinguishable from a biopsy that produced nothing at all.
        return 4 if master_ok is False else 0

    except BaseException as exc:
        note = "RUN CRASHED -- %s: %s" % (type(exc).__name__, exc)
        raise
    finally:
        # Printed AND saved on every way out: a normal finish, an early stop, a
        # crash or Ctrl-C.
        text = format_report(report, stages, master_ok, time.time() - started, note,
                             warnings=collect_warnings(run_id))
        print(text)
        save_report(run_id, text)

        # The same report, as rows in output_data, so a failure is visible without
        # knowing which timestamped _run folder to dig into. Here rather than in
        # the analysis stage because this covers every stage: a section that dies
        # in Fiji or Dragonfly never reaches analysis and would otherwise leave no
        # trace outside the terminal.
        record_failures(report, stages, run_id)


if __name__ == "__main__":
    sys.exit(main())
