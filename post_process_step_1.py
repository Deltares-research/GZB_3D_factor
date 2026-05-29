#%% imports
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import json

def build_nodal_results(mesh_file: str, res_file: str, mat_file: str, mdpa_file: str) -> pd.DataFrame:
    """
    Build a nodal results DataFrame from Kratos mesh, result, material, and mdpa files.

    The function performs the following steps:
    1. Reads node coordinates from the mesh file
    2. Extracts HYDRAULIC_HEAD, HYDRAULIC_DISCHARGE, and FLUID_FLUX_VECTOR
       from the results file in a single pass
    3. Converts flux from m/s to m/day
    4. Reads intrinsic permeability from the material file and converts it
       to hydraulic conductivity (m/day) using:
           K = (k * rho * g / mu) * 86400
    5. Parses the mdpa file to assign nodes to Background and GZB soil
       SubModelParts (including Dutch naming variants)
    6. Detects interface nodes (nodes belonging to multiple SubModelParts)
       and assigns them to GZB soil
    7. Merges all data into a single DataFrame indexed by node_id
    8. Computes hydraulic gradients using Darcy's law:
           i = -q / K
    9. Computes magnitudes of flux and hydraulic gradient vectors

    Parameters
    ----------
    mesh_file : str
        Path to mesh file containing a "Coordinates" block with:
        node_id, x, y, z [m]

    res_file : str
        Path to Kratos .res file containing:
        - HYDRAULIC_HEAD [m]
        - HYDRAULIC_DISCHARGE [m³/s or model-dependent]
        - FLUID_FLUX_VECTOR [m/s]

    mat_file : str
        Path to MaterialParameters.json containing intrinsic permeability,
        fluid density, and dynamic viscosity

    mdpa_file : str
        Path to mdpa file containing SubModelPart definitions for soil regions

    Returns
    -------
    pd.DataFrame
        DataFrame indexed by node_id with columns:

        Coordinates:
            x, y, z [m]

        Hydraulic results:
            heads              [m]
            Q                  [model units, typically m³/s]

        Flux:
            flux_x_ms, flux_y_ms, flux_z_ms   [m/s]
            flux_x_md, flux_y_md, flux_z_md   [m/day]

        Hydraulic conductivity:
            K_X, K_Y, K_Z                    [m/day]

        Soil classification:
            soil_group                       ['background' or 'gzb']

        Hydraulic gradients:
            i_x, i_y, i_z                   [-]

        Magnitudes:
            q_magnitude_ms                  [m/s]
            i_magnitude                     [-]

    Notes
    -----
    - Interface nodes are nodes belonging to multiple SubModelParts
    - Interface nodes are assigned hydraulic properties of GZB soil
    - Only Background and GZB submodel parts are considered
    - Flux and conductivity are both expressed in m/day for gradient computation,
      resulting in a dimensionless hydraulic gradient
    - Darcy's law is applied in component form:
          q = -K * grad(h)
    """

    # -----------------------------
    # 1. READ MESH
    # -----------------------------
    nodes = []
    with open(mesh_file) as f:
        read = False
        for line in f:
            line = line.strip()
            if line.startswith("Coordinates"):
                read = True
                continue
            if line.startswith("End Coordinates"):
                break
            if read:
                p = line.split()
                if p:
                    nodes.append([int(p[0]), float(p[1]), float(p[2]), float(p[3])])

    df_nodes = pd.DataFrame(nodes, columns=["node_id", "x", "y", "z"])

    # -----------------------------
    # 2. READ RESULTS (single pass)
    # -----------------------------
    heads, discharge, flux = [], [], []

    current = None
    read_values = False

    with open(res_file) as f:
        for line in f:
            line = line.strip()

            if 'HYDRAULIC_HEAD' in line:
                current = "H"
                read_values = False
            elif 'HYDRAULIC_DISCHARGE' in line:
                current = "Q"
                read_values = False
            elif 'FLUID_FLUX_VECTOR' in line:
                current = "F"
                read_values = False

            elif line == "Values":
                read_values = True
                continue

            elif line == "End Values":
                current = None
                read_values = False

            elif read_values and line:
                p = line.split()
                nid = int(p[0])

                if current == "H":
                    heads.append([nid, float(p[1])])
                elif current == "Q":
                    discharge.append([nid, float(p[1])])
                elif current == "F":
                    flux.append([nid, float(p[1]), float(p[2]), float(p[3])])

    df_H = pd.DataFrame(heads, columns=["node_id", "heads"])
    df_Q = pd.DataFrame(discharge, columns=["node_id", "Q"])
    df_F = pd.DataFrame(flux, columns=["node_id", "flux_x_ms", "flux_y_ms", "flux_z_ms"])
    time_factor = 60 * 60 * 24 #m/s to m/day
    df_F[["flux_x_md", "flux_y_md", "flux_z_md"]] = df_F[["flux_x_ms", "flux_y_ms", "flux_z_ms"]] * time_factor

    # -----------------------------
    # 3. READ MATERIALS
    # -----------------------------
    with open(mat_file) as f:
        data = json.load(f)

    results = {"background": {}, "gzb": {}}

    for prop in data["properties"]:
        name = prop["model_part_name"]
        v = prop["Material"]["Variables"]
    
        rho = v.get("DENSITY_WATER")
        mu = v.get("DYNAMIC_VISCOSITY")
        g = 9.81

        factor = rho * g / mu

        if "_Background" in name or "_Achtergrond" in name:
            results["background"] = {
                "K_XX": v.get("PERMEABILITY_XX") * factor * time_factor,
                "K_YY": v.get("PERMEABILITY_YY") * factor * time_factor,
                "K_ZZ": v.get("PERMEABILITY_ZZ") * factor * time_factor,
            }


        elif "_GZB" in name:
            results["gzb"] = {
                "K_XX": v.get("PERMEABILITY_XX") * factor * time_factor,
                "K_YY": v.get("PERMEABILITY_YY") * factor * time_factor,
                "K_ZZ": v.get("PERMEABILITY_ZZ") * factor * time_factor,
            }


    # -----------------------------
    # 4. READ MDPA (node groups)
    # -----------------------------
    model_parts = {}
    current = None
    reading = False

    with open(mdpa_file) as f:
        for line in f:
            tokens = line.strip().split()
            if not tokens:
                continue

            if tokens[:2] == ["Begin", "SubModelPart"]:
                name = tokens[2]
                if "_Background" in name or "_Achtergrond" in name or "_GZB" in name:
                    current = name
                    model_parts[current] = []
                else:
                    current = None

            elif tokens[:2] == ["Begin", "SubModelPartNodes"]:
                reading = current is not None

            elif "End" in tokens and "SubModelPartNodes" in tokens:
                reading = False

            elif reading:
                model_parts[current] += [int(t) for t in tokens if t.isdigit()]

    # -----------------------------
    # 5. NODE → SOIL TYPE
    # -----------------------------
    node_map = {}
    for part, nodes in model_parts.items():
        for n in nodes:
            node_map.setdefault(n, []).append(part)

    rows = []
    for n, parts in node_map.items():
        soil = "interface" if len(parts) > 1 else parts[0]

        if soil == "interface":
            gzb_part = next((p for p in parts if "_GZB" in p), parts[0])
            def_soil = gzb_part
        else:
            def_soil = soil

        group = "gzb" if "_GZB" in def_soil else "background"

        rows.append({
            "node_id": n,
            "soil_group": group,
            "K_X": results[group]["K_XX"],
            "K_Y": results[group]["K_YY"],
            "K_Z": results[group]["K_ZZ"],
        })

    df_types = pd.DataFrame(rows)

    # -----------------------------
    # 6. MERGE
    # -----------------------------
    df = (
        df_nodes
        .merge(df_H, on="node_id", how="left")
        .merge(df_Q, on="node_id", how="left")
        .merge(df_F, on="node_id", how="left")
        .merge(df_types, on="node_id", how="left")
        .set_index("node_id")
        .sort_index()
    )


    # -----------------------------
    # 7. COMPUTE HYDRAULIC GRADIENT
    # -----------------------------
    df["i_x"] = -df["flux_x_md"] / df["K_X"]
    df["i_y"] = -df["flux_y_md"] / df["K_Y"]
    df["i_z"] = -df["flux_z_md"] / df["K_Z"]

    # -----------------------------
    # 8. Compute magnitudes
    
    df["q_magnitude_ms"] = (
        df["flux_x_ms"]**2 +
        df["flux_y_ms"]**2 +
        df["flux_z_ms"]**2
    ) ** 0.5
    
    df["i_magnitude"] = (
        df["i_x"]**2 +
        df["i_y"]**2 +
        df["i_z"]**2
    ) ** 0.5

    return df


#%% User input
# Creates a csv with nodal results from which selections can be made

model_directory = r"C:\Users\holstvoo\OneDrive - Stichting Deltares\Documents\02_projecten\3D factor\02_model\00_python"

for model_folder in ['GZB-v10-d.gid', 'GZB-v10.gid', 'GZB-v11.gid']:
    results_folder      = os.path.join(model_directory, model_folder)
    output_csv          = os.path.join(results_folder, "nodal_results.csv")

    mesh_file, res_file, mdpa_file, mat_file = None, None, None, None

    for fname in os.listdir(results_folder):
        if fname.lower().endswith((".msh")):
            mesh_file = os.path.join(results_folder, fname)
        elif fname.lower().endswith(".res"):
            res_file = os.path.join(results_folder, fname)
        elif fname.lower().endswith(".mdpa"):
            mdpa_file = os.path.join(results_folder, fname)
        elif fname.lower().endswith(".json") and "Material" in fname:
            mat_file = os.path.join(results_folder, fname)

    df = build_nodal_results(mesh_file, res_file, mat_file, mdpa_file)
    df.to_csv(output_csv)


# %%
