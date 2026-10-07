from loading import *
from filtering import *
from constructing import *
from summarize import *

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def nuclei_orientation_histogram(nuclei: pd.DataFrame, bins: int):
    """ Histogram showing all nuclei orientations on range of angles 0-90 degrees
        Input nuclei dataframe and number of bins   """

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(nuclei["angle_to_fiber_deg"],          
            bins=bins,                                
            edgecolor="white" )

    ax.set_xlabel("anlge to fiber, 0-90 deg")
    ax.set_ylabel("nuclei orientation plot")
    ax.set_title("nuclei orientation distribution")

    plt.show()


def nuclei_volume_histogram(nuclei: pd.DataFrame, bins: int):
    """ Histogram showing all nuclei volumes
        Input nuclei dataframe and number of bins   """

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(nuclei["volume_um3"],          
            bins=bins,                               
            edgecolor="white" )

    ax.set_xlabel("nuclei volume um3")
    ax.set_ylabel("# of nuclei")
    ax.set_title("nuclei volume distribution")

    plt.show()


def nuclei_sphericity_histogram(nuclei: pd.DataFrame, bins: int):
    """ Histogram showing nuclei sphericity distribution
        Input nuclei dataframe and number of bins   """

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(nuclei["sphericity"],         
            bins=bins,                              
            edgecolor="white" )

    ax.set_xlabel("nuclei sphericity")
    ax.set_ylabel("# of nuclei")
    ax.set_title("nuclei sphericity distribution")

    plt.show()


def nuclei_shapes_histogram(nuclei: pd.DataFrame, bins: int):
    """ Histogram showing nuclei aspect ratios and shape classes
        Input nuclei dataframe and number of bins   """

    fig, ax = plt.subplots(figsize=(7, 4))

    plt.axvline(x=0.55, color="gray", linestyle="--", linewidth=2)
    plt.axvline(x=0.8, color="gray", linestyle="--", linewidth=2)

    plt.axvspan(xmin=0, xmax=.55, color="red", alpha=0.1, zorder=1, label="Elongated (0 - 0.55)")
    plt.axvspan(xmin=.55, xmax=.8, color="green", alpha=0.1, zorder=1, label="Intermediate (0.55 - 0.8)")
    plt.axvspan(xmin=.8, xmax=1, color="blue", alpha=0.1, zorder=1, label="Spherical (0.8 - 1.0)")

    ax.hist(nuclei["feret_ratio"],           
                bins=bins,                              
                edgecolor="white")

    ax.set_xlabel("nuclei aspect ratios (with shape classes)")
    ax.set_ylabel("# of nuclei")
    ax.set_title("nuclei aspect ratios and shape class distribution")
    ax.legend(loc="upper left")

    plt.show()


def nuclei_peripherals_histogram(nuclei: pd.DataFrame, bins: int):
    """ Histogram showing nuclei peripheral fractions
        Input nuclei dataframe and number of bins   """

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(nuclei["peripheral_fraction"],           
            bins=bins,                              
            edgecolor="white" )

    ax.set_xlabel("nuclei peripheral fraction")
    ax.set_ylabel("# of nuclei")
    ax.set_title("nuclei peripheral fraction distribution")

    plt.show()




def plot_3d(nuclei: pd.DataFrame, nucleoli: pd.DataFrame, fiber_center, fiber_direction):
    """ 3-Dimensional plot showing:
            - Fiber axis: dotted line
            - nuclei size, location, and orientation: lines showing size, color changes with orientation
            - nucleoli location: regular plots with same color      """

    # create plot
    fig = plt.figure(figsize= (18, 10))
    ax = fig.add_subplot(projection="3d")

    # positions, directions and angles
    vecs = angles_to_vector(nuclei["long_axis_phi_deg"], nuclei["long_axis_theta_deg"])
    L = nuclei["feret_max_um"].to_numpy() * 1.25                      # arrow length = each nucleus's real long axis * 1.25
    u, v, w = vecs[:, 0] * L, vecs[:, 1] * L, vecs[:, 2] * L    # the three columns of vecs, each scaled by L
    x, y, z = nuclei["com_x_um"].to_numpy(), nuclei["com_y_um"].to_numpy(), nuclei["com_z_um"].to_numpy()   # the three com_ columns, each backed up by half its own component

    angle_values = nuclei["angle_to_fiber_deg"]
    cmap = plt.get_cmap("magma")
    seg_colors = cmap(angle_values/ 90)     # -> (55, 4) RGBA

    # plot the nuclei
    ax.quiver(x-u/2, y-v/2, z-w/2, u, v, w,
            colors=seg_colors,
            arrow_length_ratio=0,     # headless
            linewidth=1.5)

    # plot the nucleoli
    x_, y_, z_ = nucleoli["com_x_um"].to_numpy(), nucleoli["com_y_um"].to_numpy(), nucleoli["com_z_um"].to_numpy()   # the three com_ columns, each backed up by half its own component
    ax.scatter(x_, y_, z_, s=15)

    # plot the fiber axis
    t = np.array([nuclei["along_fiber_um"].min(), nuclei["along_fiber_um"].max()])
    ax.plot(fiber_center[0] + t*fiber_direction[0], fiber_center[1] + t*fiber_direction[1], fiber_center[2] + t*fiber_direction[2],
            color="blue", lw=1, ls="--", zorder=0, label="fiber axis")

    # orientation color label
    sm = plt.cm.ScalarMappable(cmap="magma", norm=plt.Normalize(0, 90))
    fig.colorbar(sm, ax=ax, label="angle to fiber (°)", pad=0.15, shrink=0.6)

    # Adjust plot sizes and labels
    ax.set_box_aspect((np.ptp(x), np.ptp(y), np.ptp(z)), zoom = 1.2)
    ax.set_xlabel("x (µm)"); ax.set_ylabel("y (µm)"); ax.set_zlabel("z (µm)")
    plt.show()







def plot_centerline_3d(nuclei: pd.DataFrame, centerline: pd.DataFrame,
                       fiber_center=None, fiber_direction=None,
                       show_spokes=True, save_path=None):
    """ 3D plot of the nuclei against the fiber centerline.
            - centerline: red line
            - nuclei: dots, coloured by distance from the centerline
            - spokes: thin grey line from each nucleus to its reference point
            - straight axis: dashed blue, for comparison (optional) """

    P = nuclei[["com_x_um", "com_y_um", "com_z_um"]].to_numpy()
    C = centerline[["x_um", "y_um", "z_um"]].to_numpy()

    nearest = cdist(P, C).argmin(axis=1)
    ref_points = C[nearest]
    radial = np.linalg.norm(P - ref_points, axis=1)

    fig = plt.figure(figsize=(18, 10))
    ax = fig.add_subplot(projection="3d")

    # spokes: each nucleus to the centerline point it attached to
    if show_spokes:
        for p, r in zip(P, ref_points):
            ax.plot([p[0], r[0]], [p[1], r[1]], [p[2], r[2]],
                    color="0.75", lw=0.6, zorder=1)

    # nuclei
    s = ax.scatter(P[:, 0], P[:, 1], P[:, 2], c=radial, cmap="viridis",
                   s=45, depthshade=False, zorder=3, label="nuclei")

    # centerline
    ax.plot(C[:, 0], C[:, 1], C[:, 2], color="crimson", lw=3, zorder=4,
            label="centerline")
    ax.scatter(C[:, 0], C[:, 1], C[:, 2], color="crimson", s=12, zorder=5)

    # the old straight axis, for comparison
    if fiber_center is not None and fiber_direction is not None:
        t = np.array([-260, 260])
        ax.plot(fiber_center[0] + t*fiber_direction[0],
                fiber_center[1] + t*fiber_direction[1],
                fiber_center[2] + t*fiber_direction[2],
                color="royalblue", lw=1.5, ls="--", zorder=2, label="straight axis")

    fig.colorbar(s, ax=ax, label="distance from centerline (µm)", pad=0.15, shrink=0.6)
    ax.set_box_aspect((np.ptp(P[:, 0]), np.ptp(P[:, 1]), np.ptp(P[:, 2])), zoom=1.2)
    ax.set_xlabel("x (µm)"); ax.set_ylabel("y (µm)"); ax.set_zlabel("z (µm)")
    ax.legend(loc="upper left")

    if save_path:
        plt.savefig(save_path, dpi=120, bbox_inches="tight")
    else:
        plt.show()