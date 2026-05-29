# SAMPLE ALONG LINES

#%% imports
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.interpolate import UnivariateSpline
import numpy as np

def point_to_segment_distance(p, a, b):
    """
    Distance from point p to line segment a-b in 3D
    """
    p = np.array(p)
    a = np.array(a)
    b = np.array(b)

    ab = b - a
    ap = p - a

    t = np.dot(ap, ab) / np.dot(ab, ab)
    t = np.clip(t, 0.0, 1.0)

    closest = a + t * ab
    return np.linalg.norm(p - closest)


def select_nodes_near_polyline(df, coords, tol):
    """
    Select nodes within tolerance of a polyline (piecewise segments)
    """
    selected = []

    for node_id, row in df.iterrows():
        p = [row["x"], row["y"], row["z"]]

        # check all segments
        min_dist = float("inf")
        for i in range(len(coords) - 1):
            a = coords[i]
            b = coords[i + 1]

            d = point_to_segment_distance(p, a, b)
            min_dist = min(min_dist, d)

        if min_dist <= tol:
            selected.append(node_id)

    return df.loc[selected]

def load_results(model_directory: str, model_folder: str)-> pd.DataFrame:
    results_folder      = os.path.join(model_directory, model_folder)
    results_csv         = os.path.join(results_folder, "nodal_results.csv")
    return pd.read_csv(results_csv, index_col=0)


#%% Step 1: Define line along which to sample

# on the surface of the GHB in the middle

# Ref model is defined by 2 points
V10_coords = [[-0.475, 0, 0.1], #-0.475
              [-0.475, 100, 0.1]]

# Scenario model is defined by 4 points as surface changes
V11_coords = [[-0.475, 0, 0.1],
              [-0.475, 25, 0.1],
              [-0.475, 27.4, 0.5],
              [-0.475, 100, 0.5]]


#%% Load in nodal results
model_directory = r"C:\Users\holstvoo\OneDrive - Stichting Deltares\Documents\02_projecten\3D factor\02_model\00_python"

nodal_results_df_V10d   = load_results(model_directory, 'GZB-v10-d.gid')
nodal_results_df_V10    = load_results(model_directory, 'GZB-v10.gid')
nodal_results_df_V11    = load_results(model_directory, 'GZB-v11.gid')
#%% Select along line
V10d_line_df            = select_nodes_near_polyline(nodal_results_df_V10d, V10_coords, tol=0.025).sort_values("y")
V10_line_df             = select_nodes_near_polyline(nodal_results_df_V10, V10_coords, tol=0.025).sort_values("y")
V11_line_df             = select_nodes_near_polyline(nodal_results_df_V11, V11_coords, tol=0.01).sort_values("y")

#%% Comparison Gradients V10 and V10d
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(V10d_line_df['y'], V10d_line_df['i_magnitude'], label='V10-d')
ax.plot(V10_line_df['y'], V10_line_df['i_magnitude'], label='V10')
ax.grid()
ax.legend()
ax.set_xlabel('y')
ax.set_ylabel('Gradients [-]')
ax.set_title('Gradients along y')
ax.set_xlim(0,100)
# ax.set_xlim(23, 33)
ax.set_ylim(0.1, 0.16)
# ax.set_ylim(0,2.5)
# ax.axvline(x=25, ymin=0, ymax=2.5, color='k')
# ax.axvline(x=27.4, ymin=0, ymax=2.5, color='k')

#%% Comparison Gradients V11 and V10d
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(V10d_line_df['y'], V10d_line_df['i_magnitude'], label='V10-d')
ax.plot(V11_line_df['y'], V11_line_df['i_magnitude'], label='V11')
ax.grid()
ax.legend()
ax.set_xlabel('y')
ax.set_ylabel('Gradients [-]')
ax.set_title('Gradients along y')
ax.set_xlim(0,100)
# ax.set_xlim(23, 33)
ax.set_ylim(0.1, 0.16)
ax.set_ylim(0,2.5)
ax.axvline(x=25, ymin=0, ymax=2.5, color='k')
ax.axvline(x=27.4, ymin=0, ymax=2.5, color='k')

#%% Heads along line V11
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(V11_line_df['y'], V11_line_df['heads'], label='V11')
ax.grid()
ax.legend()
ax.set_xlabel('y')
ax.set_ylabel('Heads [m NAP]')
ax.set_title('Heads along y')
ax.set_xlim(0,100)
ax.set_xlim(23, 33)
ax.axvline(x=25, ymin=0, ymax=2.5, color='k')
ax.axvline(x=27.4, ymin=0, ymax=2.5, color='k')

#%% Flux along line
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(V11_line_df['y'], V11_line_df['q_magnitude_ms'], label='q')
ax.plot(V11_line_df['y'], V11_line_df['flux_x_ms'], label='qx')
ax.plot(V11_line_df['y'], V11_line_df['flux_y_ms'], label='qy')
ax.plot(V11_line_df['y'], V11_line_df['flux_z_ms'], label='qz')
ax.grid()
ax.legend()
ax.set_xlabel('y')
ax.set_ylabel('Flux [m/s]')
ax.set_title('Flux along y')
# ax.set_xlim(0,100)
ax.set_xlim(23, 33)
ax.axvline(x=25, ymin=0, ymax=2.5, color='k')
ax.axvline(x=27.4, ymin=0, ymax=2.5, color='k')

#%% Heads comparison V11 and V10
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(V10d_line_df['y'], V10d_line_df['heads'], label='V10-d')
ax.plot(V10_line_df['y'], V10_line_df['heads'], label='V10')
ax.plot(V11_line_df['y'], V11_line_df['heads'], label='V11')
ax.grid()
ax.legend()

#%% 3D factors at point
y_values = np.linspace(0, 100, 1000)
i_V10d = np.interp(y_values, V10d_line_df["y"], V10d_line_df["i_magnitude"])
i_V11  = np.interp(y_values, V11_line_df["y"], V11_line_df["i_magnitude"])

factor_3D = i_V11 / i_V10d

factor_3D

i_V11_25  = np.interp(25, V11_line_df["y"], V11_line_df["i_magnitude"])
i_V10d_25 = np.interp(25, V10d_line_df["y"], V10d_line_df["i_magnitude"])
factor_3D_25 = i_V11_25/i_V10d_25
factor_3D_25

#%% 3D factor V11
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(y_values, factor_3D)
ax.grid()
ax.set_xlabel('y')
ax.set_ylabel('3D Factor [-]')
ax.set_title('3D factor Gameren (V11/V10d)')
ax.set_xlim(0,100)
ax.set_ylim(0,17)




