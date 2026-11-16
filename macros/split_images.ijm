// ============================================================================
//  Dragonfly_Split_ND2.ijm  —  Dreyer Lab   (Dragonfly pipeline, STEP 1)
//
//  WHAT IT DOES  (batch, over a whole folder of raw microscope files)
//    For every .nd2 in your raw data folder it splits the two channels and
//    saves each one as its own TIF:
//        DAPI  -> nuclei     -> <stem>-DAPI.tif
//        NUCLEOLIN  -> nucleoli   -> <stem>-NUCLEOLIN.tif
//
//    e.g.  23_Wu_06_D14_R.nd2  ->  23_Wu_06_D14_R-DAPI.tif
//                              ->  23_Wu_06_D14_R-NUCLEOLIN.tif
//
//  IMPORTANT — THIS MACRO DOES NOT ADJUST THE IMAGES
//    Unlike the Pax7 / Macrophage cleaning macros, nothing here touches the
//    pixel values. No 8-bit conversion, no background subtraction, no contrast,
//    no LUT. Those macros prepare images for a HUMAN to clean by eye. These
//    images feed Dragonfly deep-learning segmentation and every measurement
//    downstream, so the bit depth and the voxel calibration must survive
//    intact. "Improving" the contrast here corrupts every number the pipeline
//    later reports.
//
//  HOW TO RUN -- two ways, same macro
//
//    BY HAND (unchanged):
//      Plugins > Macros > Run...  then pick, in order:
//        RAW DATA folder  ->  DAPI (nuclei) folder  ->  NUCLEOLIN (nucleoli) folder
//
//    FROM A SCRIPT (no window, no clicking):
//      fiji-windows-x64.exe --headless -batch "<this file>" "raw=...|dapi=...|nucleolin=...|status=..."
//        raw     folder holding the .nd2 files
//        dapi    output folder for <stem>-DAPI.tif
//        nucleolin    output folder for <stem>-NUCLEOLIN.tif
//        status  OPTIONAL. a JSON file written at the end saying what happened
//      -batch must be passed explicitly -- the current Fiji launcher no longer
//      adds it for you when --headless is given (config/jaunch/fiji.toml).
//      Paths are absolute. Forward or back slashes both work.
//
//  A FILE IS SKIPPED (and listed in the popup) IF
//    - its output already exists          (nothing is ever overwritten)
//    - it holds more than one series      (expected: one fiber per file)
//    - it does not have exactly 2 channels
//    - Bio-Formats cannot open it
//
//  REQUIRES
//    Bio-Formats, which ships with Fiji. Plain ImageJ will not read .nd2.
// ============================================================================

// ---------------------------- CONFIG ---------------------------------------
// Which channel in the ND2 is which. If DAPI and NUCLEOLIN come out swapped, swap
// these two numbers — that is the only edit needed.
DAPI_CHANNEL = 1;        // nuclei
NUCLEOLIN_CHANNEL = 2;        // nucleoli

// What gets appended to the file name for each channel.
DAPI_TOKEN = "-DAPI";
NUCLEOLIN_TOKEN = "-NUCLEOLIN";

OUT_EXT = ".tif";
// ---------------------------------------------------------------------------

// In the IJ macro language a variable is LOCAL to a function unless it was
// declared with `var` out here. writeStatus() and bail() read all of these, so
// they have to be declared, or the status file comes out full of blanks.
var headless   = false;
var statusFile = "";
var rawDir     = "";
var dapiDir    = "";
var nucleolinDir    = "";
var logFile    = "";
var nd2count   = 0;
var processed  = 0;
var skipped    = 0;

// ---- where the folders come from -------------------------------------------
// An argument means we are being driven by a script: no dialogs, no popups, and
// nothing that waits for a human. No argument means a person ran it by hand, and
// the behaviour is exactly what it always was.
arg      = getArgument();
headless = (arg != "");
statusFile = "";

if (headless) {
    statusFile = argValue(arg, "status");
    rawDir     = ensureSep(argValue(arg, "raw"));
    dapiDir    = ensureSep(argValue(arg, "dapi"));
    nucleolinDir    = ensureSep(argValue(arg, "nucleolin"));
    logFile    = argValue(arg, "log");
    filesArg   = argValue(arg, "files");

    if (rawDir == "" || dapiDir == "" || nucleolinDir == "")
        bail("argument must supply raw=, dapi= and nucleolin=, separated by | . Got: " + arg);
    if (!File.exists(rawDir))
        bail("raw data folder does not exist: " + rawDir);
    if (!File.exists(dapiDir)) File.makeDirectory(dapiDir);
    if (!File.exists(nucleolinDir)) File.makeDirectory(nucleolinDir);
} else {
    rawDir = pickDir("Select your RAW DATA folder (the .nd2 files).",
                     "Select your raw data folder");
    if (rawDir == "") exit("Cancelled — no raw data folder chosen.");

    dapiDir = pickDir("Select where your DAPI (nuclei) images should go.",
                      "Select your DAPI (nuclei) output folder");
    if (dapiDir == "") exit("Cancelled — no DAPI output folder chosen.");
    if (!File.exists(dapiDir)) File.makeDirectory(dapiDir);

    nucleolinDir = pickDir("Select where your NUCLEOLIN (nucleoli) images should go.",
                      "Select your NUCLEOLIN (nucleoli) output folder");
    if (nucleolinDir == "") exit("Cancelled — no NUCLEOLIN output folder chosen.");
    if (!File.exists(nucleolinDir)) File.makeDirectory(nucleolinDir);
}

// ---- which ND2s to process -------------------------------------------------
// files= is the list df_pipeline.discover() already settled on, and it is the
// ONLY thing that decides what counts as a section. The macro must not work that
// out again: globbing the folder is what fed Bio-Formats the whole-biopsy
// overview scans, and one over 2 GiB overflows the signed int sizing its byte
// array -- 24_Wu_5_Day3_L.nd2, 2.58 GB, threw
// NegativeArraySizeException: -1716615086, which is exactly that file's pixel
// data read as a signed 32-bit int. There is no try/catch in this language, so
// it killed the macro before one section was written and the run reported only
// "Fiji wrote no status file". Three biopsies were lost that way on 2026-10-26
// and again on 2026-10-27.
//
// Copying the section-name rule in here instead was the other option, and is
// what CLAUDE.md forbids: parse_fiber_name is the one naming convention.
//
// No files= means a person is running this by hand from the GUI, and it globs
// exactly as it always did.
nd2s = newArray(0);
if (filesArg != "") {
    wanted = split(filesArg, ";");
    for (i = 0; i < wanted.length; i++) {
        if (wanted[i] == "") continue;
        if (File.exists(rawDir + wanted[i]))
            nd2s = Array.concat(nd2s, wanted[i]);
        else
            logLine("MISSING  " + wanted[i]);
    }
} else {
    list = getFileList(rawDir);
    for (i = 0; i < list.length; i++) {
        if (isND2(list[i])) nd2s = Array.concat(nd2s, list[i]);
    }
}

if (nd2s.length == 0)
    bail("No .nd2 files found in: " + rawDir +
         " -- check that this is the folder holding the raw microscope files," +
         " not the parent folder.");

nd2count = nd2s.length;   // global, so writeStatus() can see it
logLine("start: " + nd2count + " file(s) from " + rawDir);
run("Bio-Formats Macro Extensions");

// ---- process each file -----------------------------------------------------
setBatchMode(true);
close("*");
processed = 0;
skipped   = 0;
skipLog   = "";

for (i = 0; i < nd2s.length; i++) {
    name = nd2s[i];
    path = rawDir + name;
    logLine("[" + (i + 1) + "/" + nd2s.length + "] " + name);
    if (headless) print("[fiji] " + (i + 1) + "/" + nd2s.length + "  " + name);
    stem = substring(name, 0, lastIndexOf(name, "."));

    dapiOut = dapiDir + stem + DAPI_TOKEN + OUT_EXT;
    nucleolinOut = nucleolinDir + stem + NUCLEOLIN_TOKEN + OUT_EXT;

    // --- never overwrite anything already there ---
    if (File.exists(dapiOut) || File.exists(nucleolinOut)) {
        skipped++;
        skipLog = skipLog + "   " + name +
                  "\n        output already exists — not overwritten\n";
        continue;
    }

    // --- one fiber per file, so more than one series is unexpected ---
    Ext.setId(path);
    Ext.getSeriesCount(nSeries);
    if (nSeries != 1) {
        skipped++;
        skipLog = skipLog + "   " + name + "\n        holds " + nSeries +
                  " series (expected 1) — nothing written\n";
        continue;
    }

    // --- open exactly as acquired: no autoscale, no conversion ---
    // Ext.openImagePlus, NOT run("Bio-Formats Importer", ...). The Importer is a
    // plugin and throws java.lang.VerifyError under --headless, so nImages comes
    // back 0 and every file looks unreadable. The macro extension goes through the
    // library directly and works in both modes. Verified to preserve what matters:
    // 2048x2048, c=2, z=84, voxel 0.1615 x 0.1615 x 0.9 microns.
    close("*");
    Ext.openImagePlus(path);

    if (nImages == 0) {
        skipped++;
        skipLog = skipLog + "   " + name +
                  "\n        Bio-Formats could not open it\n";
        continue;
    }

    // Track by image ID, not window title -- openImagePlus titles the image with
    // its full path, and there are no windows to select at all when headless.
    srcID = getImageID();
    Stack.getDimensions(w, h, channels, slices, frames);

    if (channels != 2) {
        skipped++;
        skipLog = skipLog + "   " + name + "\n        has " + channels +
                  " channel(s), expected 2 — nothing written\n";
        close("*");
        continue;
    }

    // --- DAPI: duplicate keeps every z-slice and the calibration ---
    selectImage(srcID);
    run("Duplicate...", "title=__dapi duplicate channels=" + DAPI_CHANNEL);
    fullDisplayRange();
    saveAs("Tiff", dapiOut);
    close();

    // --- NUCLEOLIN ---
    selectImage(srcID);
    run("Duplicate...", "title=__nucleolin duplicate channels=" + NUCLEOLIN_CHANNEL);
    fullDisplayRange();
    saveAs("Tiff", nucleolinOut);
    close();

    close("*");
    processed++;
}

setBatchMode(false);
close("*");

msg = "Done.\n \n" +
      "Processed: " + processed + " of " + nd2s.length + " ND2 file(s)\n \n" +
      "DAPI (nuclei)   -> " + dapiDir + "\n" +
      "NUCLEOLIN (nucleoli) -> " + nucleolinDir + "\n \n" +
      "Pixel values, bit depth and voxel calibration are unchanged.\n" +
      "Check Image > Properties on one output before running the rest.";
if (skipped > 0) {
    msg = msg + "\n \n------------------------------------------\n" +
          "SKIPPED " + skipped + " FILE(S)\n" +
          "(nothing was written for these)\n \n" + skipLog;
}

logLine("done: " + processed + " processed, " + skipped + " skipped");
if (headless) {
    print(msg);
    writeStatus("ok", "");
} else {
    showMessage("Dragonfly ND2 split complete", msg);
}

// ============================= functions ===================================

// Append one timestamped line to the macro's own log.
//
// WHY THIS EXISTS. Fiji's launcher is a GUI-subsystem binary -- fiji.bat exists
// only to allocate a console for it -- so its stdout reaches neither a pipe nor
// a file the caller hands it, and it says so itself: "GUI program launched from
// unknown parent process. Console output may be unreliable." Every capture
// df_pipeline tried came back empty. A file this macro writes itself is the only
// record that survives, and an empty one is informative too: it means Fiji never
// reached the macro at all.
function logLine(msg) {
    if (logFile == "") return;
    getDateAndTime(yr, mo, dow, dy, hr, mn, sc, ms);
    File.append(IJ.pad(hr, 2) + ":" + IJ.pad(mn, 2) + ":" + IJ.pad(sc, 2) +
                "  " + msg, logFile);
}

// True for .nd2 (case-insensitive). Subfolders come back from getFileList with
// a trailing separator, so they fail this test and are ignored.
function isND2(n) {
    return endsWith(toLowerCase(n), ".nd2");
}

// Show a folder chooser. On Mac the chooser doesn't display its title, so pop a
// short "pick this folder" message first (Windows shows the title, so skip it).
// Interactive path ONLY -- never reached when an argument was supplied.
function pickDir(instruction, title) {
    if (File.separator != "\\")
        showMessage("Which folder to pick", instruction);
    return getDirectory(title);
}

// PIXEL VALUES ARE NOT TOUCHED. This sets only the stored DISPLAY range, which
// lives in the ImageJ metadata string and is a viewing hint, nothing more.
// Ext.openImagePlus records the data's actual min/max, where the old Importer call
// recorded the type's full range. Pinning it to the full range makes the headless
// output byte-identical to the hand-exported TIFs that have already been validated
// through Dragonfly -- worth more than a nicer default contrast in Fiji.
function fullDisplayRange() {
    bd = bitDepth();
    if (bd == 8)       setMinAndMax(0, 255);
    else if (bd == 16) setMinAndMax(0, 65535);
    // 32-bit float has no fixed range; leave it alone.
}

// ---- argument handling -----------------------------------------------------
// The argument is "key=value|key=value|...". Pulling values out by name rather
// than by position means the caller can reorder or omit the optional ones.
function argValue(a, key) {
    parts = split(a, "|");
    for (j = 0; j < parts.length; j++) {
        p = String.trim(parts[j]);
        if (startsWith(toLowerCase(p), toLowerCase(key) + "="))
            return substring(p, lengthOf(key) + 1);
    }
    return "";
}

// getDirectory() hands back a trailing separator; a path from the command line
// probably does not. Everything downstream concatenates, so normalise here.
function ensureSep(p) {
    if (p == "") return p;
    last = substring(p, lengthOf(p) - 1);
    if (last == "/" || last == "\\") return p;
    return p + File.separator;
}

// Windows backslashes are not legal in a JSON string without doubling. Forward
// slashes are, and Windows accepts them in paths, so sidestep the escaping.
function toJson(p) {
    return replace(p, "\\\\", "/");
}

function writeStatus(state, error) {
    if (statusFile == "") return;
    j = "{\n";
    j = j + "  \"stage\": \"fiji\",\n";
    j = j + "  \"state\": \"" + state + "\",\n";
    j = j + "  \"raw_dir\": \"" + toJson(rawDir) + "\",\n";
    j = j + "  \"dapi_dir\": \"" + toJson(dapiDir) + "\",\n";
    j = j + "  \"nucleolin_dir\": \"" + toJson(nucleolinDir) + "\",\n";
    j = j + "  \"found\": " + nd2count + ",\n";
    j = j + "  \"processed\": " + processed + ",\n";
    j = j + "  \"skipped\": " + skipped + ",\n";
    j = j + "  \"error\": \"" + toJson(error) + "\"\n";
    j = j + "}\n";
    File.saveString(j, statusFile);
}

// Stop, but leave a machine-readable reason behind. exit() with a string pops a
// dialog, which would hang a headless run forever -- so print instead.
function bail(reason) {
    if (headless) {
        print("FAILED: " + reason);
        writeStatus("failed", reason);
        exit();
    }
    exit(reason);
}
