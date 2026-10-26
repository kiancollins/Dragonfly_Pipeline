from calculating import *
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.signal import savgol_filter
from sklearn.cluster import DBSCAN
import numpy as np
# For all functions that add new data columns to the dataframes before
# final data analysis and summarizing


def connect_objects(nuclei: pd.DataFrame, nucleoli: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """ Check which nucleoli are within which nuclei

        Adds a "parent nuclei" column to the nucleoli dataframe, with nuclei labels.
        Adds an "excluded" column to the nucleoli dataframe: True when it is inside no nucleus.
        Adds a "nucleoli_labels" column to nuclei dataframe, with nucleoli labels.
        Adds a "n_nucleoli" column to nuclei dataframe, with counts of nucleoli in each nuclei.
        """
    # Create copy first
    nuclei, nucleoli = nuclei.copy(), nucleoli.copy()

    # Grab center of mass columns
    nuclei_com   = nuclei[["com_x_um", "com_y_um", "com_z_um"]]
    nucleoli_com = nucleoli[["com_x_um", "com_y_um", "com_z_um"]]

    # Create arrays for nuclei labels and radii
    nuclei_label = nuclei["label"].to_numpy()
    nuclei_radius = ((nuclei["esd_um"] / 2) * nuclei["aspect_ratio"]**(2/3)).to_numpy() #

    # Create matrix of all euclidian (pairwise) distances
    D = cdist(nucleoli_com, nuclei_com)
    
    # Nearest positions and distances
    nearest_dist = D.min(axis=1)           # collapses matrix to list of minimum distance values
    nearest_pos  = D.argmin(axis=1)        # collapses matrix to list to those positions

    # Position -> Dragonfly label
    parent_label  = nuclei_label[nearest_pos] 
    parent_radius = nuclei_radius[nearest_pos]

    # Check if nucleolus in nucleus, set label to 
    is_inside = nearest_dist <= parent_radius   # dist between nucleolus and nucleus should be smaller than radius
    parent_label = parent_label.astype(float)   # so NaN is allowed
    parent_label[~is_inside] = np.nan   # ~ means "not"

    # Insert everything into the dataframes -----

    nucleoli["parent_nucleus_label"] = parent_label
    # inside no nucleus -> left out of every nucleolus measurement (summarize_data)
    nucleoli["excluded"] = np.isnan(parent_label)

    counts = nucleoli.groupby("parent_nucleus_label").size()    #
    nucleoli["n_siblings"] = nucleoli["parent_nucleus_label"].map(counts) - 1
    nuclei["n_nucleoli"] = nuclei["label"].map(counts).fillna(0).astype(int)

    label_lists = nucleoli.groupby("parent_nucleus_label")["label"].apply(list)
    nuclei["nucleoli_labels"] = nuclei["label"].map(label_lists)

    return nuclei, nucleoli



def derive_fiber_axis(nuclei: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """ Derive fiber axis from nuclei center points.
        Input a Dataframe, output the center and direction. """
    # Extract nuclei center of masses, and center them 
    coords = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy() 
    center = coords.mean(axis=0)
    centered = coords - center

    # SVD to get principal components
    U, S, Vt = np.linalg.svd(centered, full_matrices=False)
    direction = Vt[0] # Grab 1st principal component
    return center, direction


def derive_local_axes(mask: np.ndarray, spacing: tuple, n_slabs = 30, smooth_um = 80) -> pd.DataFrame:
    """ Traces the fiber's centerline from its binary mask to create accurate local fiber axes.
        Cuts the fiber into n_slabs slices along its overall (PCA) axis, takes
        the centre of each slice, and smooths the result.

        Returns one row per slab:
            x_um, y_um, z_um    the centerline point
            arc_um              distance along the centerline to that point.
                                arc_um.iloc[-1] is the true fiber length
            tan_x/y/z           unit vector, the fiber's direction there
            area_um2            local cross-sectional area
            radius_um           local radius, sqrt(area/pi)

        NOTE: the first and last rows sit where the fiber leaves the imaged
        volume, so their area/radius read low. Ignore them.  """
    
    # Return coordiinates for all "True" in mask
    coords = np.argwhere(mask)[:, ::-1]  * spacing # comes out reversed, so add indexing
    center = np.mean(coords, axis=0)
    centered = coords - center

    # PCA to find direction
    U, S, Vt = np.linalg.svd(centered, full_matrices=False)
    direction = Vt[0] # Grab 1st principal component

    # How far along the fiber
    t = centered @ direction

    # Split fiber into chunks       
    edges = np.linspace(t.min(), t.max(), n_slabs + 1)
    chunks = np.clip(np.digitize(t, edges) - 1, 0, n_slabs - 1)

    # Building axes and volume
    path = np.array([np.mean(coords[chunks == c], axis=0) for c in range(n_slabs)])   # the axis for each chunk
    count = np.array([(chunks == c).sum() for c in range(n_slabs)])     # the # of voxels in each chunk

    # Smooth out the lines using Savitzky-Golay filter
    window = round(smooth_um / (np.ptp(t) / n_slabs)) | 1
    path = np.column_stack([savgol_filter(path[:, d], window, 3) for d in range(3)])

    # 1. push the end points out to where the fiber really stops
    half      = np.ptp(t) / (2 * n_slabs)
    start_dir = (path[1]  - path[0])  / np.linalg.norm(path[1]  - path[0])
    end_dir   = (path[-1] - path[-2]) / np.linalg.norm(path[-1] - path[-2])
    path[0]  = path[0]  - half * start_dir
    path[-1] = path[-1] + half * end_dir

    # Arc length: distance travelled along the centerline to each point
    steps = np.linalg.norm(np.diff(path, axis=0), axis=1)
    arc = np.concatenate([[0.0], np.cumsum(steps)])

    # Local direction of the fiber at each point
    tangents = np.gradient(path, arc, axis=0)
    tangents = tangents / np.linalg.norm(tangents, axis=1, keepdims=True)

    # Local thickness
    voxel_volume = spacing[0] * spacing[1] * spacing[2]
    width = arc[-1] / n_slabs
    area = count * voxel_volume / width
    radius = np.sqrt(area / np.pi)

    e1, e2 = cross_basis(tangents)
    ang_edges = np.linspace(-np.pi, np.pi, 13)
    wall = np.empty((n_slabs, 12))

    for s in range(n_slabs):
        sel = coords[chunks == s]
        w = sel - path[s]
        wp  = w - (w @ tangents[s])[:, None] * tangents[s]
        r = np.linalg.norm(wp, axis=1)
        ang = np.arctan2(wp @ e2[s], wp @ e1[s])          # -pi .. +pi, one per voxel
        b = np.clip(np.digitize(ang, ang_edges) - 1, 0, 11)
        for k in range(12):
            rr = r[b == k]
            wall[s, k] = np.percentile(rr, 97) if len(rr) > 20 else np.nan

        # sparse bins (mostly the truncated end slabs) -> interpolate down each column
    for k in range(12):
        col = wall[:, k]
        bad = ~np.isfinite(col)
        if bad.any() and (~bad).any():
            i = np.arange(n_slabs)
            col[bad] = np.interp(i[bad], i[~bad], col[~bad])

    # ---- ABORT CHECK: has the centerline diverged? --------------------------
    # radius_um is DERIVED from arc (area = count*voxel_vol/width, width = arc/n_slabs),
    # so it shrinks when arc grows. The wall table is MEASURED from voxel positions
    # perpendicular to the path and knows nothing about arc. Comparing them is the
    # only genuinely external check available here.
    #
    # NOT (area*width).sum() vs mask volume, the check the original plan prescribed:
    # that reduces algebraically to count.sum()*voxel_volume, arc cancels, and it
    # reads exactly 1.000000 even with the arc tripled. It cannot detect divergence.
    #
    # Worth having because divergence has happened twice, reaching tortuosity 4.9
    # and 6.4, and both times every INTERNAL metric said the path was fine.
    interior = slice(1, -1)     # ends read low: the fiber leaves the imaged volume
    geometric = np.nanmedian(wall[interior])
    derived   = np.nanmedian(radius[interior])
    if np.isfinite(geometric) and geometric > 0:
        ratio = derived / geometric
        if not 0.75 <= ratio <= 1.35:
            raise ValueError(
                f"centerline looks diverged: radius from area/arc is {derived:.2f} um but "
                f"the measured wall is {geometric:.2f} um (ratio {ratio:.3f}, expected ~1).\n"
                f"arc={arc[-1]:.1f} um over {n_slabs} slabs. A too-long arc shrinks the "
                f"derived radius while the wall stays put.\nDO NOT iterate the slab-centroid "
                f"path -- see 'The centerline' in documents/CURRENT_STATE.md.")

    df = pd.DataFrame({
        "x_um": path[:, 0], "y_um": path[:, 1], "z_um": path[:, 2],
        "arc_um": arc,
        "tan_x": tangents[:, 0], "tan_y": tangents[:, 1], "tan_z": tangents[:, 2],
        "area_um2": area, "radius_um": radius,
    })
    for k in range(12):
        df[f"wall_{k:02d}"] = wall[:, k]

    return df


def ref_per_nuclei(nuclei: pd.DataFrame, center: np.ndarray, direction: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ Using the direction and center of the fiber axis, output a reference point, direction, and arc
        for each nuclei to be used in finding the unique distances from the fiber axis"""
    n = len(nuclei)
    coords = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()

    ref_points = np.tile(center, (n, 1))
    ref_dirs = np.tile(direction, (n, 1))
    ref_arc = (coords - center) @ direction # how far along the fiber that point sits

    return ref_points, ref_dirs, ref_arc


def local_ref_per_nuclei(nuclei: pd.DataFrame, centerline: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ Using the centerline, output a reference point, direction, and arc"""

    # Grab nuclei and fiber data
    nuclei_coords = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()
    fiber_coords = centerline[["x_um", "y_um", "z_um"]].to_numpy()
    fiber_dirs = centerline[["tan_x", "tan_y", "tan_z"]].to_numpy() 
    fiber_arcs = centerline["arc_um"].to_numpy() 

    # Compute closest points, and collapse into array of closest matches for each nuclei
    D = cdist(nuclei_coords, fiber_coords)
    nearest = D.argmin(axis=1)

    ref_points = fiber_coords[nearest]
    ref_dirs = fiber_dirs[nearest]
    ref_arcs = fiber_arcs[nearest] + ((nuclei_coords - ref_points) * ref_dirs).sum(axis=1)


    return ref_points, ref_dirs, ref_arcs


def axis_distances(nuclei: pd.DataFrame, ref_points: np.ndarray, ref_dirs: np.ndarray,) -> tuple[np.ndarray, np.ndarray]:
    """ Using the axis reference points/directions for each nuclei, 
        get the individual vectors between each nuclei and the center axis"""
   
    coords = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy() #xyz center of mass coords for all nuclei
    v = coords - ref_points     # Diagonal vectors from center of fiber to center of each nucleus

    parallel = (v * ref_dirs).sum(axis=1)            # how far past the ref point (small, +/-8 um)
    radial_vec = v - parallel[:, None] * ref_dirs 
    radial_dist = np.linalg.norm(radial_vec, axis=1)    # Length of the perpindicular line
    radial_dirs = radial_vec / radial_dist[:, None]     # which direction it sits in

    return radial_dist, radial_dirs


def wall_at_nuclei(nuclei: pd.DataFrame, centerline: pd.DataFrame,
                   radial_dirs: np.ndarray) -> np.ndarray:
    """ Distance from the local axis out to the fiber wall, in the direction each
        nucleus sits. Reads the wall_NN columns, interpolating between angles. """

    C = centerline[["x_um", "y_um", "z_um"]].to_numpy()
    T = centerline[["tan_x", "tan_y", "tan_z"]].to_numpy()
    W = centerline[[c for c in centerline.columns if c.startswith("wall_")]].to_numpy()
    n_ang = W.shape[1]

    coords = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()
    nearest = cdist(coords, C).argmin(axis=1)          # which slab each nucleus is in

    e1, e2 = cross_basis(T)                            # SAME rule as derive_local_axes
    ang = np.arctan2((radial_dirs * e2[nearest]).sum(axis=1),
                     (radial_dirs * e1[nearest]).sum(axis=1))

    x = (ang + np.pi) / (2 * np.pi) * n_ang - 0.5      # fractional position across the bins
    k0 = np.floor(x).astype(int)
    f = x - k0
    wall_radius = (1 - f) * W[nearest, k0 % n_ang] + f * W[nearest, (k0 + 1) % n_ang]
    return wall_radius, ang


def distances_per_nuclei(fiber: pd.DataFrame, nuclei: pd.DataFrame, ref_points: np.ndarray, 
                         ref_dirs: np.ndarray, ref_arc: np.ndarray, centerline: pd.DataFrame = None) -> pd.DataFrame:
    """ Adds per-nucleus position columns.

        along_fiber_um:       position along the fiber. With a centerline this is
                             arc length from one end; without, it's signed from
                             the fiber midpoint.
        radial_dist_um:       perpendicular distance out to the fiber axis
        local_radius_um:      the fiber radius used as the denominator
        peripheral_fraction:  radial_dist / fiber radius. ~1 = at the membrane
        is_central           peripheral_fraction <= 0.5
    """
    nuclei = nuclei.copy()

    # Use existing function to calculate radial distance and along-fiber position
    radial_dist, radial_dirs = axis_distances(nuclei, ref_points, ref_dirs)

    # Add to nuclei
    nuclei["radial_dist_um"] = radial_dist
    nuclei["along_fiber_um"] = ref_arc

    # Calculate fiber radius, and get peripheral fraction
    if centerline is not None:
        fiber_radius, theta = wall_at_nuclei(nuclei, centerline, radial_dirs)
        nuclei["theta_deg"] = np.degrees(theta)
    else:
        fiber_radius = equivalent_cylinder_radius(fiber["volume_um3"].iloc[0],
                                                  fiber["feret_max_um"].iloc[0])
        nuclei["theta_deg"] = np.nan
    nuclei["local_radius_um"] = fiber_radius
    nuclei["peripheral_fraction"] = radial_dist / fiber_radius
    nuclei["is_central"] = (nuclei["peripheral_fraction"] <= 0.5)

    return nuclei


def nuclei_orientation(nuclei: pd.DataFrame, ref_dirs: np.ndarray) -> pd.DataFrame:
    """ Once fiber axis is found, use """
    nuclei = nuclei.copy()

    # Grab nuclei axes
    phi = nuclei["long_axis_phi_deg"]
    theta = nuclei["long_axis_theta_deg"]

    # Function turns axes into vectors for calculation
    nuclei_vectors = angles_to_vector(phi, theta)

    # Dot product nuclei vectors with their direction along the fiber
    dots = (nuclei_vectors * ref_dirs).sum(axis=1)
    dots = np.abs(dots) # absolute value to "fold" the sign and contain it within 0-90 degrees, not 0-180

    # Convert to an angle
    angle = np.degrees(np.arccos(np.clip(dots, 0, 1)))  # from 0-90 deg, where 0 lies along fiber, 90 is perpindicular

    # Add to dataframe
    nuclei["angle_to_fiber_deg"] = angle
    return nuclei


def classify_nuclei(nuclei: pd.DataFrame) -> pd.DataFrame:
    """ Adds two categorical columns derived from existing numeric ones.

        feret_ratio = feret_min/feret_max, 0-1, 1 = sphere. This is the lab
        paper's convention (minor/major axis length), NOT Dragonfly's
        aspect_ratio column, which is an inertia-eigenvalue ratio >= 1.

        shape_class        Elongated    ratio < 0.55
                           Intermediate 0.55 <= ratio < 0.8
                           Spherical    ratio >= 0.8
        orientation_class  Parallel        angle <= 10 deg
                           IM_Orientation  10 < angle < 80
                           Perpendicular   angle >= 80

        NOTE: the shape cutoffs are inherited from the 2D pipeline and give
        ZERO Spherical nuclei on both 18-6 and 18-9 (max ratio 0.736/0.790).
        3D min/max ratios read lower than 2D projected ones. Revisit.  """
    nuclei = nuclei.copy()
    nuclei["feret_ratio"] = nuclei["feret_min_um"] / nuclei["feret_max_um"]
    nuclei["shape_class"] = pd.cut(
        nuclei["feret_ratio"], [0, 0.4, 0.65, 1.0],
        labels=["Elongated", "Intermediate", "Spherical"], include_lowest=True)

    nuclei["orientation_class"] = pd.cut(
        nuclei["angle_to_fiber_deg"], [0, 10, 80, 90],
        labels=["Parallel", "IM_Orientation", "Perpendicular"], include_lowest=True)

    return nuclei


def flag_failed_splits(nuclei: pd.DataFrame, voxel_floor: int) -> pd.DataFrame:
    """ Mark objects big enough that they are probably two nuclei the splitter
        never separated.

        Connected components fuses nuclei that share a voxel, and Fast Split does
        not always break the pair, so a few objects per section are really two
        counted as one. Nothing here removes them: the column is a LABEL, and every
        count and average still includes them unless something downstream chooses
        otherwise.

        voxel_count, not volume_um3, because the threshold was read off voxel
        counts by eye. The two are interchangeable at a fixed voxel size -- 0.01044
        um3 on this biopsy -- but NOT across acquisitions at different spacing, so
        a biopsy imaged differently needs the floor re-read rather than reused.

        The cut is per-object and absolute, deliberately. A multiple of the
        section median would adapt to a fiber whose nuclei run large, but the
        median moves when a section happens to hold several fused pairs, which is
        exactly when it must not move.   """
    nuclei = nuclei.copy()
    nuclei["failed_split"] = nuclei["voxel_count"] > voxel_floor
    return nuclei


def neighbor_features(nuclei: pd.DataFrame, ks=(3, 5)) -> pd.DataFrame:
    """ For each nucleus, describe its k nearest neighbours in 3D:
        how far away they are, and what shapes/orientations they have. """
    nuclei = nuclei.copy()

    P = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()
    D = cdist(P, P)
    np.fill_diagonal(D, np.inf)      # a nucleus is not its own neighbour
    order = np.argsort(D, axis=1)    # column 0 = nearest, column 1 = next...

    shape  = nuclei["shape_class"].to_numpy()
    orient = nuclei["orientation_class"].to_numpy()
    ratio  = nuclei["feret_ratio"].to_numpy()
    angle  = nuclei["angle_to_fiber_deg"].to_numpy()

    for k in ks:
        nb = order[:, :k]            # (n_nuclei, k) neighbour indices

        nuclei[f"nn{k}_mean_dist_um"]   = np.take_along_axis(D, nb, axis=1).mean(axis=1)
        nuclei[f"nn{k}_mean_ratio"]     = ratio[nb].mean(axis=1)
        nuclei[f"nn{k}_mean_angle_deg"] = angle[nb].mean(axis=1)

        for cls in ("Elongated", "Intermediate", "Spherical"):
            nuclei[f"nn{k}_frac_{cls.lower()}"] = (shape[nb] == cls).mean(axis=1)
        for cls in ("Parallel", "IM_Orientation", "Perpendicular"):
            nuclei[f"nn{k}_frac_{cls.lower()}"] = (orient[nb] == cls).mean(axis=1)

    return nuclei


def dbscan_clustering(nuclei: pd.DataFrame, eps=30, min_samples=3):
    nuclei = nuclei.copy()
    P = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()

    clustering = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(P)
    nuclei["cluster"] = clustering

    return nuclei
