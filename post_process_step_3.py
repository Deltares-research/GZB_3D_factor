# SAMPLE ALONG PLANES

#%% imports
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from pykrige.uk import UniversalKriging

def select_nodes_on_planes(df, quads, tol=1e-3):
    """
    Select nodes lying on a set of planar quadrilateral surfaces.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame indexed by node_id with columns ['x', 'y', 'z']

    quads : list of list
        List of quadrilateral surfaces.
        Each quad = list of 4 points [[x,y,z], ... ]

    tol : float
        Distance tolerance for plane inclusion

    Returns
    -------
    pd.DataFrame
        Subset of df containing unique nodes lying on any of the planes
    """

    # Precompute plane normals
    planes = []
    for quad in quads:
        quad = np.array(quad)
        p0, p1, _, p3 = quad

        normal = np.cross(p1 - p0, p3 - p0)
        normal = normal / np.linalg.norm(normal)

        planes.append((quad, p0, normal))

    selected_ids = set()  # ✅ prevents duplicates automatically

    for node_id, row in df.iterrows():
        p = np.array([row["x"], row["y"], row["z"]])

        for quad, p0, normal in planes:

            # --- 1. distance to plane ---
            dist = np.dot(p - p0, normal)
            if abs(dist) > tol:
                continue

            # --- 2. inside quad (split into triangles) ---
            p0, p1, p2, p3 = quad

            def in_triangle(pt, a, b, c):
                v0 = b - a
                v1 = c - a
                v2 = pt - a

                d00 = np.dot(v0, v0)
                d01 = np.dot(v0, v1)
                d11 = np.dot(v1, v1)
                d20 = np.dot(v2, v0)
                d21 = np.dot(v2, v1)

                denom = d00 * d11 - d01 * d01
                if denom == 0:
                    return False

                v = (d11 * d20 - d01 * d21) / denom
                w = (d00 * d21 - d01 * d20) / denom
                u = 1 - v - w

                return (u >= -tol) and (v >= -tol) and (w >= -tol)

            if in_triangle(p, p0, p1, p2) or in_triangle(p, p0, p2, p3):
                selected_ids.add(node_id)
                break  # ✅ no need to check other planes

    return df.loc[list(selected_ids)].sort_index()

def load_results(model_directory: str, model_folder: str)-> pd.DataFrame:
    results_folder      = os.path.join(model_directory, model_folder)
    results_csv         = os.path.join(results_folder, "nodal_results.csv")
    return pd.read_csv(results_csv, index_col=0)


#%% Step 1: Define planes along which to sample

#GZB surface is characterized by 3 parts
A_coords = [[0,0,0],
            [-0.95,0,0.2],
            [-0.95,25,0.2],
            [0,25,0]]

B_coords = [[-0.95,25,0.2],
            [0,25,0],
            [0,27.4,0.5],
            [-0.95,27.4,0.5]]

C_coords = [[-0.95,27.4,0.5],
            [0,27.4,0.5],
            [0,100,0.5],
            [-0.95,100,0.5]]


#%% Load in nodal results
model_directory = r"C:\Users\holstvoo\OneDrive - Stichting Deltares\Documents\02_projecten\3D factor\02_model\00_python"

nodal_results_df_V11    = load_results(model_directory, 'GZB-v11.gid')

#%% Select along the plane
quads = [A_coords, B_coords, C_coords]
# quads = [B_coords]

df_surface = select_nodes_on_planes(
    nodal_results_df_V11,
    quads,
    tol=0.1
)

df_subset_1 = df_surface[(df_surface["y"] >= 24) & (df_surface["y"] <= 27)].iloc[::5]
df_subset_2 = df_surface[(df_surface["y"] > 27) & (df_surface["y"] < 27.8)]
df_subset_3 = df_surface[(df_surface["y"] >= 27.8) & (df_surface["y"] <= 35)].iloc[::5]
df_subset = pd.concat([df_subset_1, df_subset_2, df_subset_3])

#%% Grid

# extract arrays
x = df_subset["x"].values
y = df_subset["y"].values
z1 = df_subset["heads"].values  #Heads
z2 = df_subset["q_magnitude_ms"].values  #Flux
z3 = df_subset["i_magnitude"].values  #Gradients
z4 = df_subset["flux_x_ms"].values  #Gradients
z5 = df_subset["flux_y_ms"].values  #Gradients
z6 = df_subset["flux_z_ms"].values  #Gradients

grid_x = np.linspace(x.min(), x.max(), 100)
grid_y = np.linspace(y.min(), y.max(), 200)

grid_xx, grid_yy = np.meshgrid(grid_x, grid_y)

#%% Kriging

UK_heads = UniversalKriging(
    x, y, z1,
    variogram_model="linear",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)


#%%
UK_flux = UniversalKriging(
    x, y, z2,
    variogram_model="gaussian",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)

UK_gradients = UniversalKriging(
    x, y, z3,
    variogram_model="gaussian",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)

UK_flux_X = UniversalKriging(
    x, y, z4,
    variogram_model="gaussian",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)

UK_flux_Y = UniversalKriging(
    x, y, z5,
    variogram_model="gaussian",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)

UK_flux_Z = UniversalKriging(
    x, y, z6,
    variogram_model="gaussian",   # try: 'linear', 'power', 'gaussian', 'spherical'
    drift_terms=["regional_linear"]  # adds trend
)
# %%
z_heads, ss = UK_heads.execute("grid", grid_x, grid_y)
z_fluxes, ss = UK_flux.execute("grid", grid_x, grid_y)
z_gradients, ss = UK_gradients.execute("grid", grid_x, grid_y)
z_fluxes_x, ss = UK_flux_X.execute("grid", grid_x, grid_y)
z_fluxes_y, ss = UK_flux_Y.execute("grid", grid_x, grid_y)
z_fluxes_z, ss = UK_flux_Z.execute("grid", grid_x, grid_y)

#%% Head field

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_heads, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z, edgecolor="k", s=10)

plt.colorbar(label="Hydraulic head [m]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Heads")
plt.show()

#%% Gradient field

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_gradients, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z3, edgecolor="k", s=10, zorder=4)

plt.colorbar(label="Gradients [-]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Gradients")
plt.show()

#%% Flux field

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_fluxes, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z2, edgecolor="k", s=10, zorder=4)

plt.colorbar(label="Fluxes [m/s]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Fluxes")
plt.show()

# %% Flux field X

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_fluxes_x, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z2, edgecolor="k", s=10, zorder=4)

plt.colorbar(label="Fluxes [m/s]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Fluxes X direction")
plt.show()

# %% Flux field Y

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_fluxes_y, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z2, edgecolor="k", s=10, zorder=4)

plt.colorbar(label="Fluxes [m/s]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Fluxes Y direction")
plt.show()

# %% Flux field Z

plt.figure(figsize=(8, 2))
plt.pcolormesh(grid_yy, grid_xx, z_fluxes_z, cmap="viridis", zorder=2)
# plt.scatter(y, x, c=z2, edgecolor="k", s=10, zorder=4)

plt.colorbar(label="Fluxes [m/s]")
plt.xlabel("y [m]")
plt.ylabel("x [m]")
plt.xlim(24, 35)
plt.ylim(0, -0.95)
plt.axvline(x=25, ymin=0, ymax=1, color='k', zorder=3)
plt.axvline(x=27.4, ymin=0, ymax=1, color='k', zorder=3)
plt.title("Fluxes Z direction")
plt.show()
# %%
