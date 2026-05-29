#%% Imports
import KratosMultiphysics
import KratosMultiphysics.GeoMechanicsApplication
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
from dg0_to_kratos import convert_dg0_to_kratos
import os
from pathlib import Path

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
working_directory = Path(r"C:\Users\holstvoo\OneDrive - Stichting Deltares\Documents\02_projecten\3D factor\02_model\00_python")

if __name__=="__main__":
    for folder_name in ['GZB-v11.gid']: #'GZB-v10-d.gid', 'GZB-v10.gid', 'GZB-v11.gid']:
        folder_dir = working_directory.joinpath(folder_name)
        #convert_dg0_to_kratos(folder_dir)
        run_kratos(folder_dir)

# %%
