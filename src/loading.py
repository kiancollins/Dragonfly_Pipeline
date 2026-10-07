import pandas as pd
import xml.etree.ElementTree as ET
import numpy as np
import re
from scipy import ndimage
from pathlib import Path
PROJECT_ROOT = Path(__file__).parent.parent # assuming pipeline.py sits directly in the project folder

# Loading and prepare dataframes


def load_df(file_path: str) -> pd.DataFrame:
    """ Enter file path starting in the root directory (projectfolder).
        Returns a dataframe, only works for csv     """

    file_path = PROJECT_ROOT/file_path
    if file_path.suffix == ".csv":
        return pd.read_csv(file_path, delimiter=";")
    else:
        raise ValueError("Unsupported file type, must be csv/excel/json")



# raw Dragonfly name -> (clean_name, scale_multiplier)
# scale converts the mislabeled-"mm" nanometer values: length 1e-3, area 1e-6, volume 1e-9; else 1
COLUMN_MAP = {
    "Label Index":                                  ("label",               1),     # keep! Closest Object Index points at this
    "Voxel count":                                  ("voxel_count",         1),
    "Volume (mm³)":                                 ("volume_um3",          1e-9),
    "Surface Area (voxel-wise) (mm²)":              ("surface_area_um2",    1e-6),
    "Equivalent Spherical Diameter (mm)":           ("esd_um",              1e-3),
    "Aspect Ratio":                                 ("aspect_ratio",        1),
    "Sphericity":                                   ("sphericity",          1),
    "Feret Min (mm)":                               ("feret_min_um",        1e-3),
    "Feret Mean (mm)":                              ("feret_mean_um",       1e-3),
    "Feret Max (mm)":                               ("feret_max_um",        1e-3),
    "Center Of Mass X (mm)":                        ("com_x_um",            1e-3),
    "Center Of Mass Y (mm)":                        ("com_y_um",            1e-3),
    "Center Of Mass Z (mm)":                        ("com_z_um",            1e-3),
    # Dragonfly's plain Phi/Theta = the object's LONG axis (verified: dot -0.99995 vs PCA fiber axis)
    "Phi (°)":                                      ("long_axis_phi_deg",   1),
    "Theta (°)":                                    ("long_axis_theta_deg", 1),
    # "Max Eigen Vector" = max-INERTIA axis, which is ACROSS an elongated object, not along it
    # (verified: dot -0.008 vs PCA fiber axis). Fiber export only; not actually needed.
    "Phi of Maximum Eigen Vector in World (°)":     ("transverse_phi_deg",  1),
    "Theta of Maximum Eigen Vector in World (°)":   ("transverse_theta_deg",1),
    "Closest Object (Distance) (mm)":               ("closest_obj_dist_um", 1e-3),
    "Closest Object (Index)":                       ("closest_obj_index",   1),
}
DROP_COLS = ["Time Step", "Name (NA)"]

# Dragonfly <Format> tag -> numpy dtype, for the binary ROI export
RAW_FORMATS = {"UCHAR": np.uint8, "USHORT": np.uint16, "FLOAT": np.float32}


# ------------------------------ Filename parsing -----------------------------
# ONE naming convention, and only one. If it ever changes, change NAME_PATTERN --
# do not add a second pattern alongside it.
#   18_BL_R_Fiber1-1_01   subject_timepoint_leg_Fiber{fiber}-{type}_{section}
#                         section = which part of the fiber was imaged
# The name fields, in spreadsheet order. A regex named group in NAME_PATTERN
# fills the column of the same name.
META_COLS = ["subject", "timepoint", "leg", "fiber", "type", "section"]

# The full name without extension. NOT a spreadsheet column -- the split fields
# plus file_path identify each row there -- but every table still carries it:
# writing.py names each output folder by it, sorts on it and builds the
# Duplicates tab on it. add_fiber_metadata puts it ahead of META_COLS, and
# rebuild_master drops it when the workbook is written.
ID_COL = "stem"

# object-type suffixes that sit between the fiber stem and the extension
OBJECT_SUFFIXES = ("_fiber", "_nuclei", "_nucleoli")

# 18_BL_R_Fiber1-1_01 -> subject 18, timepoint BL, leg R, fiber 1, type 1, section 01
NAME_PATTERN = re.compile(
    r"^(?P<subject>\d+)_"
    r"(?P<timepoint>[A-Za-z0-9]+)_"
    r"(?P<leg>[LR])_"
    r"Fiber(?P<fiber>\d+)-(?P<type>\d+)_"
    r"(?P<section>\d+)$")


def parse_fiber_name(name: str) -> dict:
    """ Pull the metadata out of a filename, a path, or a bare stem.

        Accepts "data/18_BL_R_Fiber1-1_01/18_BL_R_Fiber1-1_01_nuclei.csv" or
        "18_BL_R_Fiber1-1_01.nd2" -- the directory, the extension and the
        object-type suffix (_fiber / _nuclei / _nucleoli) are all stripped first.

        Returns a dict holding every key in META_COLS, plus "stem" and "matched".
        Never raises: a name that does not follow NAME_PATTERN comes back with
        META_COLS all None and matched False, so a bad filename degrades instead
        of killing the run.   """

    stem = Path(name).stem
    for suffix in OBJECT_SUFFIXES:
        if stem.lower().endswith(suffix):
            stem = stem[:-len(suffix)]
            break

    out = {col: None for col in META_COLS}
    out["stem"] = stem
    match = NAME_PATTERN.match(stem)
    out["matched"] = match is not None
    if match:
        out.update(match.groupdict())
    return out


def fiber_id(stem: str) -> str:
    """ The whole fiber a section belongs to: the stem without its _<section>.
        18_BL_R_Fiber1-1_01 -> 18_BL_R_Fiber1-1. A name that does not follow the
        naming convention has no section to strip and comes back unchanged. """

    meta = parse_fiber_name(stem)
    if meta["matched"]:
        return meta["stem"][:-(len(meta["section"]) + 1)]
    return meta["stem"]


def add_fiber_metadata(df: pd.DataFrame, name: str) -> pd.DataFrame:
    """ Insert the parse_fiber_name fields as the FIRST columns of df, so every
        row carries the fiber it came from. Column order matches META_COLS.
        Warns when the name does not follow the naming convention -- its identity
        columns would be blank in every table and the master. """

    meta = parse_fiber_name(name)
    if not meta["matched"]:
        print(f"[add_fiber_metadata] '{meta['stem']}' does not follow the naming convention "
              f"(e.g. 18_BL_R_Fiber1-1_01) -- its identity columns will be blank")

    df = df.copy()
    for i, col in enumerate([ID_COL] + META_COLS):
        df.insert(i, col, meta[col])
    return df


def rename_cols(df: pd.DataFrame) -> tuple[pd.DataFrame, list]:
    """ Scales nm->um using COLUMN_MAP, then renames columns to clean names.
        Returns (cleaned_df, [columns not covered by COLUMN_MAP]). """
    
    df = df.copy()  # avoid SettingWithCopyWarning on the fiber .iloc slice
    skipped = [c for c in df.columns if c not in COLUMN_MAP]

    # scale while names are still raw (skip the x1 columns so ints stay ints)
    for raw, (clean, scale) in COLUMN_MAP.items():
        if raw in df.columns and scale != 1:
            df[raw] = df[raw] * scale

    name_map = {raw: clean for raw, (clean, _) in COLUMN_MAP.items()}
    return df.rename(columns=name_map), skipped

    
def load_fiber(file: str, add_meta: bool = True) -> pd.DataFrame:
    """ Loads and cleans fiber data.
        add_meta prepends the stem + META_COLS columns
        parsed from the filename -- pass False for the bare measurement table. """
    # Importing -----------
    df = load_df(file)

    # Cleaning -------------
    # Only take the biggest object
    df = df.sort_values(by="Voxel count", ascending=False)
    df = df.iloc[[0]]

    # Correct columns
    df = df.drop(columns=DROP_COLS, errors="ignore")
    df, skipped = rename_cols(df)
    if skipped:
        print(f"[load_fiber] unmapped columns: {skipped}")
    if add_meta:
        df = add_fiber_metadata(df, file)
    return df


def load_nuclei(file: str, add_meta: bool = True) -> pd.DataFrame:
    """ Loads and cleans nuclei data.
        add_meta prepends the stem + META_COLS columns
        parsed from the filename -- pass False for the bare measurement table. """

    # Importing -----------
    df = load_df(file)

    # Cleaning -------------
    # Correct columns
    df = df.drop(columns=DROP_COLS, errors="ignore")
    df, skipped = rename_cols(df)
    if skipped:
        print(f"[load_nuclei] unmapped columns: {skipped}")
    if add_meta:
        df = add_fiber_metadata(df, file)
    return df


def load_nucleoli(file: str, add_meta: bool = True) -> pd.DataFrame:
    """ Loads and cleans nucleolus data.
        add_meta prepends the stem + META_COLS columns
        parsed from the filename -- pass False for the bare measurement table. """

    # Importing -----------
    df = load_df(file)

    # Cleaning -------------
    # Correct columns
    df = df.drop(columns=DROP_COLS, errors="ignore")
    df, skipped = rename_cols(df)
    if skipped:
        print(f"[load_nucleoli] unmapped columns: {skipped}")
    if add_meta:
        df = add_fiber_metadata(df, file)
    return df


def read_raw_header(dat_path: str) -> tuple[tuple[int, int, int],
                                            tuple[float, float, float],
                                            np.dtype]:
    """ Reads the .dat sidecar Dragonfly writes next to a .raw export.

        Returns:
            shape_zyx   (nz, ny, nx) voxel counts - Z first, X last, because
                        X varies fastest in the file
            spacing_xyz (sx, sy, sz) size of one voxel in MICROMETERS
            dtype       numpy dtype of one voxel (uint8 for a binary ROI)

        NOTE: spacing here is ALREADY in um - do not run it through COLUMN_MAP. """

    dat_path = PROJECT_ROOT / dat_path
    root = ET.parse(dat_path).getroot()

    res, spa, fmt = root.find("Resolution"), root.find("Spacing"), root.find("Format")
    if res is None or spa is None or fmt is None:
        raise ValueError(f"{dat_path.name}: missing Resolution/Spacing/Format")

    nx, ny, nz = (int(res.attrib[a]) for a in "XYZ")      # attribs are strings
    sx, sy, sz = (float(spa.attrib[a]) for a in "XYZ")
    dtype = np.dtype(RAW_FORMATS[fmt.text.strip()])       # Format is TEXT, not attrib

    shape = (nz, ny, nx)      # X varies fastest in the file, so numpy wants it LAST

    raw_path = dat_path.with_suffix(".raw")
    expected = nx * ny * nz * dtype.itemsize
    actual = raw_path.stat().st_size
    if actual != expected:
        raise ValueError(f"{raw_path.name}: {actual:,} bytes, expected {expected:,}")

    return shape, (sx, sy, sz), dtype


def load_fiber_mask(dat_path: str, target_um: float = 0.8
                    ) -> tuple[np.ndarray, tuple[float, float, float]]:
    """ Loads the fiber binary mask, downsamples to near-cubic voxels, and keeps
        only the largest connected component (drops the debris specks).

        Returns:
            mask        3D bool array, shape (nz, ny, nx), True inside the fiber
            spacing_xyz (sx, sy, sz) voxel size of the DOWNSAMPLED grid, in um
                        - not the same as the header spacing """

    shape, (sx, sy, sz), dtype = read_raw_header(dat_path)
    nz, ny, nx = shape

    # one factor per axis, so the result is near-cubic
    fx, fy, fz = (max(1, round(target_um / s)) for s in (sx, sy, sz))
    nz2, ny2, nx2 = nz // fz, ny // fy, nx // fx

    raw_path = (PROJECT_ROOT / dat_path).with_suffix(".raw")
    vol = np.memmap(raw_path, dtype=dtype, mode="r", shape=shape)

    mask = np.zeros((nz2, ny2, nx2), dtype=bool)
    for z in range(nz2):
        block = vol[z*fz:(z+1)*fz, :ny2*fy, :nx2*fx]
        block = (block > 0).astype(np.float32)          # 0/255 -> 0/1 FIRST
        block = block.reshape(fz, ny2, fy, nx2, fx).mean(axis=(0, 2, 4))
        mask[z] = block >= 0.5                          # majority vote

    labels, n = ndimage.label(mask)
    if n > 1:
        sizes = ndimage.sum_labels(mask, labels, index=np.arange(1, n + 1))
        mask = labels == (np.argmax(sizes) + 1)         # labels start at 1, sizes at 0
        print(f"[load_fiber_mask] {n} components, kept largest "
              f"({int(sizes.max()):,} voxels)")

    spacing = (sx * fx, sy * fy, sz * fz)
    volume = mask.sum() * spacing[0] * spacing[1] * spacing[2]
    print(f"[load_fiber_mask] {mask.sum():,} voxels = {volume:,.0f} um^3, "
          f"spacing {tuple(round(s, 4) for s in spacing)}")
    return mask, spacing


def main():

    fiber = load_fiber("data/18-9_fiber.csv")
    print(fiber)

    # nuclei = load_nuclei("data/18-9_nuclei.csv")
    # print(nuclei.head(5))

    # nucleoli = load_nucleoli("data/18-9_nucleoli.csv")
    # print(nucleoli.head(5))


if __name__ == "__main__":
    main()


