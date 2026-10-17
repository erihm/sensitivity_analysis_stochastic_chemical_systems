import json
import os
import json
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from datetime import datetime
import itertools
import numpy as np
import ast  # to safely parse the string tuple
from mpl_toolkits.mplot3d import Axes3D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import pandas as pd
from matplotlib import cm
import matplotlib as mpl


def scale_vectors(data, max_length):    
    """
    Function to scale down the gradients.
    """
    
    factor = max(abs(val) for vector in data.values() for val in vector) / max_length

    scaled_vectors = {}
    for origin, destination in data.items():
        scaled_vector = [destination[i] / factor for i in range(len(destination))] # multiply by 100 due to python quiver built in function
        # scaled_vector = [destination[i] / factor * 100 for i in range(len(destination))] # multiply by 100 due to python quiver built in function
        scaled_vectors[origin] = scaled_vector

    return scaled_vectors              
        
def points_to_gradient_dict(points_json):
    """
    Converts a list of point dictionaries into a dictionary where
    keys are coordinate tuples (as strings) and values are gradient vectors.
    
    Parameters:
        points_json (list[dict]): List of point data with 'coordinates' and 'gradient_vector'
    
    Returns:
        dict: { "(x, y, z)": [gx, gy, gz], ... }
    """
    gradient_dict = {}
    for point in points_json:
        coord_str = str(tuple(point["coordinates"]))
        gradient_dict[coord_str] = point["gradient_vector"]
    return gradient_dict

def convert_dict_keys_str_to_tuple(d):
    """
    Converts dictionary keys from string representations of tuples
    into actual tuple keys.
    """
    return {ast.literal_eval(k): v for k, v in d.items()}

def plot_simplex_colored_by_magnitude_2d(vectors_dict, save_path="simplex_magnitude_2d.png"):
    """
    Plots a 2D simplex (triangle) where each point is colored according to the magnitude of its vector.
    Zero vectors are marked with a cross. Points are drawn without triangle outlines.
    """

    # --- Helper: barycentric (x,y,z with x+y+z=1) → 2D equilateral triangle ---
    def barycentric_to_cartesian(coords):
        v1 = np.array([0, 0])                       # binding
        v2 = np.array([1, 0])                       # unbindings
        v3 = np.array([0.5, np.sqrt(3)/2])          # catalysis
        x, y, z = coords
        return x*v1 + y*v2 + z*v3

    # Load vectors
    # with open(vectors_file, "r") as f:
    #     vectors_dict = json.load(f)

    origins = []
    magnitudes = []
    zeros = []

    # Collect points
    for origin_str, delta in vectors_dict.items():
        origin = np.array(tuple(map(float, origin_str.strip("()").split(","))))
        delta = np.array(delta, dtype=float)

        if np.allclose(delta, [0.0,0.0,0.0], atol=1e-12):
            zeros.append(barycentric_to_cartesian(origin))
        else:
            origins.append(barycentric_to_cartesian(origin))
            magnitudes.append(np.linalg.norm(delta))

    origins = np.array(origins)
    magnitudes = np.array(magnitudes)
    zeros = np.array(zeros)

    # --- Plot ---
    fig, ax = plt.subplots(figsize=(6, 6))

    # Annotate corners (no triangle outline)
    ax.text(0, -0.1, "binding", ha="right", va="top")
    ax.text(0.95, -0.1, "unbinding", ha="left", va="top")
    ax.text(0.5, np.sqrt(3)/2 + 0.1, "catalysis", ha="center", va="bottom")

    # Plot zeros with black crosses
    if len(zeros) > 0:
        ax.scatter(zeros[:,0], zeros[:,1], c='k', marker='x', s=40)

    # Plot magnitude-colored points
    if len(origins) > 0:
        sc = ax.scatter(
            origins[:,0], origins[:,1],
            c=magnitudes, cmap='plasma', s=50, edgecolor='none'
        )
        plt.colorbar(sc, ax=ax, label="Vector magnitude", fraction=0.035, pad=0.15)

    # Formatting
    ax.set_aspect('equal')
    ax.set_xlim([-0.2, 1.2])
    ax.set_ylim([-0.2, 1.0])
    ax.set_axis_off()

    plt.savefig(save_path, dpi=500, bbox_inches='tight')
    plt.show()

def plot_simplex_projected_gradients_objective_2d(json_file, vectors_dict, save_path="simplex_projected_gradients_objective_2d.png"):
    """
    Plots a 2D simplex (triangle) with projected gradient vectors.
    Points are colored by objective_value from json_file.
    Crosses are used if objective_value == -1 or vector is zero.
    """

    # --- Helper: barycentric (x,y,z with x+y+z=1) → 2D equilateral triangle ---
    def barycentric_to_cartesian(coords):
        v1 = np.array([0, 0])                       # binding
        v2 = np.array([1, 0])                       # unbinding
        v3 = np.array([0.5, np.sqrt(3)/2])          # catalysis
        x, y, z = coords
        return x*v1 + y*v2 + z*v3

    # --- Load objective values ---
    with open(json_file, "r") as f:
        obj_data = json.load(f)
    origin_to_obj = {tuple(entry["coordinates"]): entry["objective_value"] for entry in obj_data}

    # --- Load vectors ---
    # with open(vectors_file, "r") as f:
    #     vectors_dict = json.load(f)

    origins_list, delta_proj_list, objectives_list = [], [], []

    for origin_str, delta in vectors_dict.items():
        origin = tuple(map(float, origin_str.strip("()").split(",")))
        delta = np.array(delta, dtype=float)

        # Project delta onto plane x+y+z=1
        n = np.array([1/np.sqrt(3)]*3)
        delta_proj = delta - np.dot(delta, n) * n

        obj_val = origin_to_obj.get(origin, -1)

        origins_list.append(origin)
        delta_proj_list.append(delta_proj)
        objectives_list.append(obj_val)

    origins_array = np.array(origins_list)
    objectives_array = np.array(objectives_list, dtype=float)

    # --- Normalize colormap ---
    non_neg_mask = objectives_array != -1
    if np.any(non_neg_mask):
        norm = plt.Normalize(vmin=objectives_array[non_neg_mask].min(),
                             vmax=objectives_array[non_neg_mask].max())
    else:
        norm = plt.Normalize(vmin=0, vmax=1)
    cmap = plt.cm.viridis

    # --- Plot ---
    fig, ax = plt.subplots(figsize=(6, 6))

    # Annotate corners (no black triangle outline!)
    ax.text(0, -0.1, "binding", ha="right", va="top")
    ax.text(0.95, -0.1, "unbinding", ha="left", va="top")
    ax.text(0.5, np.sqrt(3)/2 + 0.1, "catalysis", ha="center", va="bottom")

    # Scatter + quiver arrows
    for origin, delta_proj, obj_val in zip(origins_array, delta_proj_list, objectives_array):
        color = cmap(norm(obj_val)) if obj_val != -1 else 'k'

        # Map origin + target to 2D
        origin_2d = barycentric_to_cartesian(origin)
        target_2d = barycentric_to_cartesian(origin + delta_proj)

        if np.allclose(delta_proj, [0.0, 0.0, 0.0], atol=1e-12) or obj_val == -1:
            ax.scatter(*origin_2d, c='k', marker='x', s=40)
        else:
            ax.scatter(*origin_2d, c=[color], marker='o', s=50, edgecolor='none')
            dx, dy = target_2d - origin_2d
            ax.quiver(
                *origin_2d,
                dx, dy,
                color=color,
                angles='xy',
                scale_units='xy',
                scale=1,
                width=0.01,     # similar thickness as your reference
                headwidth=2.5,
                headlength=4,
                alpha=1
            )

    # Formatting
    ax.set_aspect('equal')
    ax.set_xlim([-0.2, 1.2])
    ax.set_ylim([-0.2, 1.0])
    ax.set_axis_off()

    # Colorbar (vertical, consistent with reference)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cbar = plt.colorbar(sm, ax=ax, orientation='vertical', fraction=0.035, pad=0.15)
    cbar.set_label("Simulation time")

    plt.savefig(save_path, dpi=500, bbox_inches='tight')
    plt.show()
 
 

def plot_simplex_projected_gradients_objective_3d(json_file, vectors_dict, save_path="simplex_projected_gradients_objective.png"):
    fig = plt.figure(figsize=(6,6))
    ax = fig.add_subplot(111, projection='3d')

    # Annotate simplex corners
    # simplex_vertices = np.array([[1.3,0,0], [0,1.3,0], [0,0,1.2]])
    # corner_names = ["binding", "unbinding", "catalysis"]
    # for name, (x,y,z) in zip(corner_names, simplex_vertices):
    #     ax.text(x, y, z, name, ha='center', va='center')

    # Load objective JSON
    with open(json_file, "r") as f:
        obj_data = json.load(f)
    origin_to_obj = {tuple(entry["coordinates"]): entry["objective_value"] for entry in obj_data}

    # Simplex normal
    n = np.array([1/np.sqrt(3)]*3)

    # Prepare lists
    origins_list, delta_proj_list, objectives_list, projected_mags = [], [], [], []

    for origin_str, delta in vectors_dict.items():
        origin = tuple(map(float, origin_str.strip("()").split(",")))
        delta = np.array(delta, dtype=float)
        delta_proj = delta - np.dot(delta, n) * n
        obj_val = origin_to_obj.get(origin, -1)
        origins_list.append(origin)
        delta_proj_list.append(delta_proj)
        objectives_list.append(obj_val)
        projected_mags.append(np.linalg.norm(delta_proj))

    origins_array = np.array(origins_list)
    objectives_array = np.array(objectives_list, dtype=float)
    projected_mags = np.array(projected_mags)

    # Normalize objective values
    non_neg_mask = objectives_array != -1
    norm = plt.Normalize(vmin=objectives_array[non_neg_mask].min() if np.any(non_neg_mask) else 0,
                         vmax=objectives_array[non_neg_mask].max() if np.any(non_neg_mask) else 1)
    cmap = plt.cm.viridis

    # # Simplex vertices
    simplex_vertices = np.array([[1,0,0], [0,1,0], [0,0,1]])
    # triangle = [list(simplex_vertices)]

    # # Add light gray surface first (background)
    # ax.add_collection3d(
    #     Poly3DCollection(triangle, facecolors='lightgray', alpha=0.3)
    # )

    verts = [list(simplex_vertices)]
    ax.plot_trisurf(simplex_vertices[:,0], simplex_vertices[:,1], simplex_vertices[:,2],
                color='lightgray', alpha=0.1, linewidth=0.5, edgecolor='gray')

    # Then plot points and vectors
    for origin, delta_proj, obj_val, mag in zip(origins_array, delta_proj_list, objectives_array, projected_mags):
        color = cmap(norm(obj_val)) if obj_val != -1 else 'k'
        if np.allclose(delta_proj, 0, atol=1e-12) or obj_val == -1:
            ax.scatter(*origin, c='k', marker='x', s=30, depthshade=False)
        else:
            ax.scatter(*origin, c=[color], marker='o', s=55, depthshade=False)
            ax.quiver(*origin, *delta_proj, color=color, length=10, normalize=False,
                    arrow_length_ratio=0.35, linewidth=4.2)
    
    # Axes and view
    ax.set_xlabel("parameter 1"); ax.set_ylabel("parameter 2"); ax.set_zlabel("parameter 3")
    ax.set_xlim(0,1.1); ax.set_ylim(0,1.1); ax.set_zlim(0,1.1)
    ax.view_init(elev=45, azim=45)
    # ax.set_facecolor("white"); ax.set_axis_off()
    ax.set_aspect('equal')
    ax.grid(True)
    
    # Colorbar
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    plt.colorbar(sm, ax=ax, label="Observable", fraction=0.035, pad=0.15)

    plt.savefig(save_path, dpi=500, bbox_inches='tight', pad_inches=0.5)
    plt.show()
    

def plot_simplex_uncertainty_subplots(processed_csv_path, save_path="simplex_uncertainty_subplots.png"):
    """
    Creates three subplots (dim = 0,1,2), each showing the 2D simplex projection
    with points colored by Angle Uncertainty.
    """

    # --- Helper: barycentric → 2D cartesian ---
    def barycentric_to_cartesian(coords):
        v1 = np.array([0, 0])                       # binding
        v2 = np.array([1, 0])                       # unbinding
        v3 = np.array([0.5, np.sqrt(3)/2])          # catalysis
        x, y, z = coords
        return x*v1 + y*v2 + z*v3

    # --- Load processed CSV ---
    df = pd.read_csv(processed_csv_path)

    # Parse Point x → numpy array
    def parse_point(pt):
        pt = pt.strip()[1:-1]     # remove brackets
        return np.array([float(x) for x in pt.split()])

    df["PointArray"] = df["Point x"].apply(parse_point)

    # Convert to 2D simplex coordinates
    df["Cartesian"] = df["PointArray"].apply(barycentric_to_cartesian)

    # Global color range (only for values >= 0)
    mask_valid = df["Angle Uncertainty"] > 5
    if mask_valid.any():
        vmin = df.loc[mask_valid, "Angle Uncertainty"].min()
        vmax = df.loc[mask_valid, "Angle Uncertainty"].max()
    else:
        vmin, vmax = 0, 1  # fallback to avoid errors

    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    cmap = cm.winter

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    corner_labels = ["Aldol-add-forward", "unbinding", "catalysis"]
    corner_positions = [
        np.array([0.25, -0.1]),
        np.array([0.7, -0.1]),
        np.array([0.5, np.sqrt(3)/2 + 0.1])
    ]

    for dim in [0, 1, 2]:
        ax = axes[dim]
        df_dim = df[df["dim"] == dim]

        # ----- triangle corner labels
        # Annotate corners (no triangle outline)
        ax.text(0.25, -0.1, "Aldol-add-forward", ha="right", va="top")
        ax.text(0.7, -0.1, "Aldol-add-backward", ha="left", va="top")
        ax.text(0.5, np.sqrt(3)/2 + 0.1, "Keto-enol", ha="center", va="bottom")

        # ax.text(corner_positions[0][0], corner_positions[0][1] - 0.08, corner_labels[0], ha='center')
        # ax.text(corner_positions[1][0], corner_positions[1][1] - 0.08, corner_labels[1], ha='center')
        # ax.text(corner_positions[2][0], corner_positions[2][1] + 0.08, corner_labels[2], ha='center')

        # ----- separate valid and invalid points
        df_valid = df_dim[df_dim["Angle Uncertainty"] >= 0]
        df_invalid = df_dim[df_dim["Angle Uncertainty"] == -1]

        # ----- plot invalid ones: black X
        if len(df_invalid) > 0:
            pts_invalid = np.vstack(df_invalid["Cartesian"].values)
            ax.scatter(
                pts_invalid[:, 0], pts_invalid[:, 1],
                c="k", marker="x", s=40
            )

        # ----- plot valid colored points
        if len(df_valid) > 0:
            pts = np.vstack(df_valid["Cartesian"].values)
            cols = df_valid["Angle Uncertainty"].values

            # Boolean mask
            mask_magenta = df_valid["Angle Uncertainty"] <= 5

            handles = []  # collect legend entries

            # --- Magenta points ---
            if mask_magenta.any():
                sc_magenta = ax.scatter(
                    pts[mask_magenta, 0],
                    pts[mask_magenta, 1],
                    c='m',
                    s=50,
                    edgecolor='none',
                    label="Angle\nuncertainty ≤ 5"
                )
                handles.append(sc_magenta)

            # --- Regular colormap points ---
            
            if (~mask_magenta).any():
                sc = ax.scatter(
                    pts[~mask_magenta, 0],
                    pts[~mask_magenta, 1],
                    c=cols[~mask_magenta],
                    cmap=cmap,
                    s=50,
                    edgecolor='none',
                    norm=norm
                )

                cb = plt.colorbar(sc, ax=ax, fraction=0.035, pad=0.15)
                cb.set_label("Angle uncertainty")
            else:
                # Create an all-white colormap
                white_cmap = mpl.colors.ListedColormap(["white"])

                # Create a ScalarMappable with no real data
                dummy_sm = mpl.cm.ScalarMappable(
                    norm=mpl.colors.Normalize(vmin=0, vmax=1),
                    cmap=white_cmap
                )

                # Add the dummy colorbar
                cb = plt.colorbar(dummy_sm, ax=ax, fraction=0.035, pad=0.15)

                # Make completely invisible
                cb.set_ticks([])
                cb.set_ticklabels([])
                cb.set_label("", fontsize=0)
                cb.outline.set_visible(False)

            # --- Legend ---
            if handles:
                ax.legend(
                handles=handles,
                loc="upper left",      # ← inside the simplex
                bbox_to_anchor=(0.02, 0.98),
                fontsize=7,
                markerscale=0.7,
                framealpha=0.7,
                borderpad=0.2,
                labelspacing=0.2
            )

        else:
            sc = None

        # ax.set_title(f"Perturbing dimension {corner_labels[dim]}", fontsize=14)
        ax.set_aspect("equal")
        ax.set_xlim([-0.2, 1.2])
        ax.set_ylim([-0.2, 1.0])
        # ax.set_xlim([-0.1, 1.1])
        # ax.set_ylim([-0.1, (np.sqrt(3)/2) + 0.1])
        ax.set_axis_off()

    plt.savefig(save_path, dpi=300, bbox_inches="tight")
    plt.close()

    
    
plot_simplex_uncertainty_subplots("processed_points_formose.csv")