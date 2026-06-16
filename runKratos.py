#%% Imports
import KratosMultiphysics
import KratosMultiphysics.GeoMechanicsApplication
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
from dg0_to_kratos import convert_dg0_to_kratos
import os
from pathlib import Path
import shutil

def copy_and_rename_model(model_dir: Path, old_name: str, new_name: str, change_contents=False):
    old_scen_path = model_dir / f"{old_name}.gid"
    new_scen_path = model_dir / f"{new_name}.gid"

    if not old_scen_path.exists():
        raise FileNotFoundError(f"{old_scen_path} does not exist")

    # 1. Copy entire folder
    shutil.copytree(old_scen_path, new_scen_path)

    # 2. Loop through ALL files (no renaming directories here)
    for file_path in new_scen_path.rglob('*'):
        if file_path.is_file():
            
            # Rename file if needed
            if old_name in file_path.name:
                new_file_path = file_path.with_name(
                    file_path.name.replace(old_name, new_name)
                )
                file_path.rename(new_file_path)
                file_path = new_file_path  # update reference

            # 3. Optionally update file contents
            if change_contents:
                try:
                    text = file_path.read_text()
                    if old_name in text:
                        file_path.write_text(text.replace(old_name, new_name))
                except Exception:
                    pass  # skip binary files

    print(f"Created: {new_scen_path}")

def run_kratos(folder_dir):
    try:
        os.chdir(folder_dir)
        model = KratosMultiphysics.Model()
        with open("ProjectParameters.json",'r') as parameter_file:
            parameters = KratosMultiphysics.Parameters(parameter_file.read())
        simulation = GeoMechanicsAnalysis(model, parameters)
        simulation.Run()
        print(f'finished running {folder_dir}')
    except Exception as e:
        raise RuntimeError(f"An error occurred while running the simulation: {e}")
    
#%% Conversion / Running
model_directory = Path(r"C:\Users\holstvoo\OneDrive - Stichting Deltares\11210714 GZB Sterke Lekdijk - General\B. Measurements and calculations\3D_factor\03_modellen")

#%%
if __name__=="__main__":
    for folder_name in ['GZB_v17.gid','GZB_v18.gid']: #, 'GZB_v16.gid']: #'GZB-v10-d.gid', 'GZB-v10.gid', 'GZB-v11.gid']:
        folder_dir = model_directory.joinpath(folder_name)
        convert_dg0_to_kratos(folder_dir)
        print(f'converted {folder_name}')
        run_kratos(folder_dir)


# %%


copy_and_rename_model(model_directory, 'GZB_v17', 'GZB_v18', change_contents=True)

# %%
