import os, sys
import json

class Dg0Converter():
    def __init__(self):

        #find dg0 file in working directory
        self.filename = None
        for file in os.listdir('.'):
            if file.endswith('.dg0') and "echo_forward" not in file:
                self.filename = file
                break
        if self.filename is None:
            raise RuntimeError("No .dg0 file found in the specified directory.")
        self.project_name = os.path.basename(self.filename).replace('.dg0', '')
        self.n_dim = None
        self.dg0 = self.read()
        if self.dg0 is None:
            raise RuntimeError(f"Failed to read mesh from {self.filename}")
        self.materials = {'properties':[]}


    def compressiblity_to_bulk_modulus(self, compressibility):
        """
        Convert compressibility to bulk modulus.
        If compressibility is 0, return a very high value (1e9).
        Otherwise, return the inverse of compressibility.
        """
        if compressibility == 0.0:
            return 1e20
        else:
            return 1.0 / float(compressibility)

    def calculate_first_pipe_element(self):
        # get all pipe elements
        pipe_elements = [element for element in self.dg0['elements'].values() if element['physics'] == "PIP"]
        if not pipe_elements:
            raise RuntimeError("No pipe elements found in the mesh.")
        maxX = -sys.float_info.max
        first_pipe_element = None
        for element in pipe_elements:
            if element['nodes']:
                first_node = element['nodes'][0]
                first_node_data = self.dg0['nodes'][first_node]
                x_coordinate = first_node_data['coordinates'][0]
                if x_coordinate > maxX:
                    maxX = x_coordinate
                    first_pipe_element = element['id']
        if first_pipe_element is None:
            raise RuntimeError("No valid pipe element found with nodes.")
        return first_pipe_element


    def add_materials(self):
        for soil in self.dg0['materials_soil'].items():
            id, data = soil
            name = data['name']

            if self.n_dim == 2:
                constitutive_law_name = "GeoLinearElasticPlaneStrain2DLaw"
            elif self.n_dim == 3:
                constitutive_law_name = "GeoIncrementalLinearElastic3DLaw"
            else:
                raise RuntimeError(f"Unsupported dimension: {self.n_dim}")

            print(f"Adding soil material: {name} with ID {id}")
            self.materials['properties'].append({"model_part_name": f"PorousDomain.{name}",
                                                 "properties_id": id,
                                                 "Material": {
                                                 "constitutive_law": {
                                                    "name": constitutive_law_name,
                                                 },
                                                 "Variables": {}}})

            variables = self.materials['properties'][-1]['Material']['Variables']
            variables["YOUNG_MODULUS"] = 100000
            variables["POISSON_RATIO"] = 0.2
            variables["DENSITY_SOLID"] = float(data['rhoP'][0]) + float(self.dg0['materials_fluid'][1]['density'][1])
            variables["DENSITY_WATER"] = float(self.dg0['materials_fluid'][1]['density'][1])
            variables["POROSITY"] = float(data['porosity'][1])
            variables["BULK_MODULUS_SOLID"] = self.compressiblity_to_bulk_modulus(float(data['compressibility'][0]))
            variables["BULK_MODULUS_FLUID"] = self.compressiblity_to_bulk_modulus(float(self.dg0['materials_fluid'][1]['compressibility'][0]))
            variables["PERMEABILITY_XX"] = float(data['permeability'][0])
            # no pipes so type is always not equal to pip
            # if data['type'] != "PIP":
            variables["PERMEABILITY_YY"] = float(data['permeability'][4])
            variables["PERMEABILITY_XY"] = float(data['permeability'][1])
            if self.n_dim == 3:
                variables["PERMEABILITY_ZZ"] = float(data['permeability'][8])
                variables["PERMEABILITY_ZX"] = float(data['permeability'][6])
                variables["PERMEABILITY_YZ"] = float(data['permeability'][5])
            variables["DYNAMIC_VISCOSITY"] = float(self.dg0['materials_fluid'][1]['viscosity'][1])
            variables["BIOT_COEFFICIENT"] = 1.0
            variables["RETENTION_LAW"] = "SaturatedLaw"
            variables["SATURATED_SATURATION"] = 1.0
            # if data['type'] == "PIP":
            #     variables["PIPE_ETA"] = float(data['white'][0])
            #     variables["PIPE_THETA"] = float(data['bedding'][0])
            #     variables["PIPE_START_ELEMENT"] = self.calculate_first_pipe_element()
            #     variables["PIPE_MODIFIED_D"] = bool(self.dg0['settings']['modified'][0])
            #     variables["PIPE_MODEL_FACTOR"] = float(self.dg0['settings']['modelFactor'][0])
            #     variables["PIPE_WIDTH_FACTOR"] = float(self.dg0['settings']['pipeWidthFactor'][0]) if 'pipeWidthFactor' in self.dg0['settings'] else 10.0
            #     variables["PIPE_D_70"] = float(data['diameter'][0])
            #     variables["PIPE_HEIGHT"] = float(self.dg0['settings']['iniPipeDepth'][0]) if 'iniPipeDepth' in self.dg0['settings'] else 0.0

    def export_materials(self):
        self.add_materials()
        try:
            with open("MaterialParameters.json", 'w') as file:
                json.dump(self.materials, file, indent=4)
        except IOError as e:
            print(f"Error writing to file MaterialParameters.json: {e}")

    def read(self):
        dg0_dict = {'settings':{}, 'nodes': {}, 'elements': {}, 'n_dim': None, 'mesh_boundary_tables': {}, 'materials_soil': {}, 'materials_fluid': {}}
        try:
            with open(self.filename, 'r') as file:
                for line in file:
                    if line.strip() == "<DgFlow>":
                        break
                for line in file:
                    if line.strip() == "<\DgFlow>":
                        break
                    if line.strip().startswith("nStep"):
                        steps = int(line.split()[1])
                        dg0_dict['settings']['steps'] = {"nStep": steps, "timestep": None, "time": []}
                        for _ in range(steps):
                            _, time, _ = next(file).strip().split()
                            dg0_dict['settings']['steps']['time'].append(float(time))
                        times = dg0_dict['settings']['steps']['time']
                        dg0_dict['settings']['steps']['timestep'] = (times[-1] - times[0])/(steps-1) if len(times) > 1 else 0.0
                    data = line.strip().split()
                    dg0_dict['settings'][data[0]] = data[1:]

                for line in file:
                    if line.strip() == "<DgMaterial>":
                        break
                for line in file:
                    if line.strip() == "</DgMaterial>":
                        break
                    if line.strip().startswith("nSoil"):
                        no_materials = int(line.split()[1])
                        print(f"Number of soil materials found: {no_materials}")
                        data = next(file).strip().split()
                        material_id = int(data[0])
                        material_name = data[1]
                        print(f"Adding soil material: {material_name} with ID {material_id}")
                        dg0_dict['materials_soil'][material_id] = {"name": material_name}
                        for _ in range(no_materials):
                            while True:
                                line = next(file).strip()
                                # if line starts with a number continue loop to next soil material
                                if line[0].isdigit():
                                    data = line.strip().split()
                                    material_id = int(data[0])
                                    material_name = data[1]
                                    print(f"Adding soil material: {material_name} with ID {material_id}")
                                    dg0_dict['materials_soil'][material_id] = {"name": material_name}
                                    break
                                if line.strip().startswith("nFluid"):
                                    break
                                data = line.strip().split()
                                dg0_dict['materials_soil'][material_id][data[0]] = data[1:]
                    if line.strip().startswith("nFluid"):
                        no_materials = int(line.split()[1])
                        print(f"Number of fluid materials found: {no_materials}")
                        data = next(file).strip().split()
                        material_id = int(data[0])
                        material_name = data[1]
                        print(f"Adding fluid material: {material_name} with ID {material_id}")
                        dg0_dict['materials_fluid'][int(material_id)] = {"name": material_name}
                        for _ in range(no_materials):
                            while True:
                                line = next(file).strip()
                                # if line starts with a number continue loop to next soil material
                                if line[0].isdigit():
                                    data = line.strip().split()
                                    material_id = int(data[0])
                                    material_name = data[1]
                                    print(f"Adding fluid material: {material_name} with ID {material_id}")
                                    dg0_dict['materials_fluid'][int(material_id)] = {"name": material_name}
                                    break
                                if line.strip().startswith("<\DgMaterial>"):
                                    break
                                data = line.strip().split()
                                dg0_dict['materials_fluid'][material_id][data[0]] = data[1:]
                        if line.strip().startswith("<\DgMaterial>"):
                            break
                for line in file:
                    if line.strip() == "<DgClosure>":
                        break
                file.readline()
                no_boundaries = int(file.readline().split()[1])

                for no_boundary in range(1, no_boundaries+1):
                    boundary_id, boundary_type = file.readline().split()
                    if boundary_type != "headF":
                        raise RuntimeError(f"Unsupported boundary type: {boundary_type}")
                    boundary_id = int(boundary_id)
                    boundary_name, no_samples = file.readline().split()[0:2]
                    dg0_dict['mesh_boundary_tables'][boundary_id] = []
                    no_samples = int(no_samples)
                    for sample in range(no_samples):
                        sample_line = file.readline().strip()
                        ind, time, value = sample_line.split()
                        dg0_dict['mesh_boundary_tables'][boundary_id].append([float(time), float(value)])

                for line in file:
                    if line.strip() == "<DgMesh>":
                        break
                n_dim = int(file.readline().split()[1])
                self.n_dim = n_dim
                dg0_dict['n_dim'] = n_dim
                for line in file:
                    if line.strip() == "</DgMesh>":
                        break
                    if line.startswith("nNode"):
                        num_nodes = int(line.split()[1])
                        for _ in range(num_nodes):
                            node_line = next(file).strip()
                            # nr, coordinate [1]..coordinate[nDim], observation, closure
                            data = node_line.split()
                            dg0_dict['nodes'][int(data[0])] = {'coordinates': list(map(float, data[1:1+n_dim])),
                                                                'observation': int(data[1+n_dim]),
                                                                'closure': int(data[2+n_dim])}
                    elif line.startswith("nElement"):
                        num_elements = int(line.split()[1])
                        for _ in range(num_elements):
                            element_line = next(file).strip()
                            # nr soil closure physics numerics nNode node[1]..node[nNode]
                            data = element_line.split()
                            element_id = int(data[0])
                            material = int(data[1])
                            closure = int(data[2])
                            physics = data[3]
                            element_type = data[4]
                            dg0_dict['materials_soil'][material]['type'] = physics

                            nNode = int(data[5])
                            dg0_dict['elements'][element_id] = { 'id': element_id,
                                                                 'material': material,
                                                                 'closure': closure,
                                                                 'physics': physics,
                                                                 'element_type': element_type,
                                                                 'nodes': list(map(int, data[6:6+nNode]))}



        except RuntimeError as e:
            print(f"Error reading file {self.filename}: {e}")
            return None

        return dg0_dict


    def process_element_type_mdpa(self, element_id):
        """
        Process elements based on their ID and return relevant data.
        """
        element_conversion = {("FLD","TET4"): f"SteadyStatePwElement{self.n_dim}D4N",
                              ("PIP", "BAR2"): f"GeoSteadyStatePwPipingElement{self.n_dim}D2N",
                              ("FLD","HEX8"): f"SteadyStatePwElement{self.n_dim}D8N"}

        if element_id in self.dg0['elements']:
            element_data = self.dg0['elements'][element_id]
            return element_conversion[(element_data['physics'], element_data['element_type'])]
        else:
            raise ValueError(f"Element ID {element_id} not found in mesh.")

    def export_mdpa(self):
        """
        Export the mesh data to a .mdpa file format.
        """
        try:
            output_filename = f"{self.project_name}.mdpa"
            with open(output_filename, 'w') as file:
                # table section
                #Begin Table 1 TIME delta_head
                for boundary_id, samples in self.dg0['mesh_boundary_tables'].items():
                    file.write(f"Begin Table {boundary_id} TIME delta_head\n")
                    for sample in samples:
                        time, value = sample
                        file.write(f"    {time}     {value}\n")
                    file.write("End Table\n\n")

                # properties section
                material_indices = set(element['material'] for element in self.dg0['elements'].values())
                for material_index in material_indices:
                    file.write(f"Begin Properties {material_index}\n")
                    file.write(f"End Properties\n\n")

                # node section
                file.write("Begin Nodes\n")
                for node_id, node_data in self.dg0['nodes'].items():
                    coordinates = " ".join(map(str, node_data['coordinates']))
                    file.write(f"  {node_id}  {coordinates}\n")
                file.write("End Nodes\n\n")

                # element section
                mdpa_element_types = {}
                for element_id in self.dg0['elements'].keys():
                    mdpa_element_type = self.process_element_type_mdpa(element_id)
                    if mdpa_element_type not in mdpa_element_types.keys():
                        mdpa_element_types[mdpa_element_type] = [element_id]
                    else:
                        mdpa_element_types[mdpa_element_type].append(element_id)

                for element_type, element_ids in mdpa_element_types.items():
                    file.write(f"Begin Elements {element_type}\n")
                    for element_id in element_ids:
                        element_data = self.dg0['elements'][element_id]
                        nodes_str = " ".join(map(str, element_data['nodes']))
                        file.write(f"  {element_id}  {element_data['material']}  {nodes_str}\n")
                    file.write("End Elements\n\n")

                # submodelparts section
                # material submodelparts
                for material_index in material_indices:
                    name = self.dg0['materials_soil'][material_index]['name']
                    file.write(f"Begin SubModelPart {name}\n")
                    file.write("  Begin SubModelPartNodes\n")
                    for node_id, node_data in self.dg0['nodes'].items():
                        if any(element['material'] == material_index for element in self.dg0['elements'].values() if node_id in element['nodes']):
                            file.write(f"    {node_id}\n")
                    file.write("  End SubModelPartNodes\n")
                    file.write("  Begin SubModelPartElements\n")
                    for element_id in self.dg0['elements'].keys():
                        if self.dg0['elements'][element_id]['material'] == material_index:
                            file.write(f"    {element_id}\n")
                    file.write("  End SubModelPartElements\n")
                    file.write(f"End SubModelPart\n\n")

                # all soil submodelpart
                file.write("Begin SubModelPart Soil\n")
                file.write("  Begin SubModelPartNodes\n")
                for node_id, node_data in self.dg0['nodes'].items():
                    file.write(f"    {node_id}\n")
                file.write("  End SubModelPartNodes\n")
                file.write("  Begin SubModelPartElements\n")
                for element_id in self.dg0['elements'].keys():
                    file.write(f"    {element_id}\n")
                file.write("  End SubModelPartElements\n")
                file.write("End SubModelPart\n\n")

                # boundary conditions section
                # collate closure indices >0 from element['closure']
                closure_indices = set()

                for element in self.dg0['elements'].values():
                    if element['closure'] > 0:
                        closure_indices.add(element['closure'])

                for node in self.dg0['nodes'].values():
                    if node['closure'] > 0:
                        closure_indices.add(node['closure'])

                print(f"Closure indices found: {closure_indices}")
                for closure_index in closure_indices:
                    file.write(f"Begin SubModelPart Boundary_{closure_index}\n")
                    file.write("  Begin SubModelPartNodes\n")
                    for node_id, node_data in self.dg0['nodes'].items():
                        if node_data['closure'] == closure_index:
                            file.write(f"    {node_id}\n")
                    file.write("  End SubModelPartNodes\n")
                    file.write("  Begin SubModelPartElements\n")
                    for element_id in self.dg0['elements'].keys():
                        if self.dg0['elements'][element_id]['closure'] == closure_index:
                            file.write(f"    {element_id}\n")
                    file.write("  End SubModelPartElements\n")
                    file.write("  Begin SubModelPartTables\n")
                    file.write(f"    {closure_index}\n")
                    file.write("  End SubModelPartTables\n")
                    file.write(f"End SubModelPart\n\n")

        except IOError as e:
            print(f"Error writing to file {output_filename}: {e}")


    def add_boundary_processes(self, json_dict):

        for boundary_id in self.dg0['mesh_boundary_tables'].keys():
            model_part_name = f"PorousDomain.Boundary_{boundary_id}"
            json_dict["processes"]["constraints_process_list"].append({})
            process = json_dict["processes"]["constraints_process_list"][-1]
            process["python_module"] = "apply_scalar_constraint_table_process"
            process["kratos_module"] = "KratosMultiphysics.GeoMechanicsApplication"
            process["process_name"] = "ApplyScalarConstraintTableProcess"
            process["Parameters"] = {}

            parameters = process["Parameters"]
            parameters["model_part_name"] = model_part_name
            parameters["variable_name"] = "WATER_PRESSURE"
            parameters["is_fixed"] = True
            parameters["fluid_pressure_type"] = "Hydrostatic"
            parameters["gravity_direction"] = self.dg0['n_dim'] - 1
            parameters["reference_coordinate"] = 0.0
            parameters["table"] = boundary_id
            parameters["pressure_tension_cut_off"] = sys.float_info.max
            parameters["specific_weight"] = float(self.dg0['materials_fluid'][1]['density'][1]) * float(self.dg0['settings']['gravity'][0])


    def export_project_parameters(self):
        output_filename = "ProjectParameters.json"
        # open project parameters file from assets directory
        # get this python file location
        # Absolute path to the current file
        file_path = os.path.abspath(__file__)
        # Directory containing the file
        assets_directory = os.path.join(os.path.dirname(file_path), 'assets')

        with open(os.path.join(assets_directory, 'TemplateProjectParameters.json'), 'r') as file:
            project_parameters = json.load(file)
        self.add_boundary_processes(project_parameters)

        problem_data = project_parameters["problem_data"]
        problem_data["problem_name"] = self.project_name
        problem_data["start_time"] = self.dg0['settings']['steps']['time'][0]
        problem_data["end_time"] = self.dg0['settings']['steps']['time'][-1]

        solver_settings = project_parameters["solver_settings"]
        solver_settings["domain_size"] = self.dg0['n_dim']
        solver_settings["model_import_settings"]["input_filename"] = self.project_name
        solver_settings["time_stepping"]["time_step"] = self.dg0['settings']['steps']['timestep']
        solver_settings["max_piping_iterations"] = 0 #piping is not included

        solver_settings["problem_domain_sub_model_part_list"] = ["Soil"]
        for material in self.dg0['materials_soil'].values():
            if 'type' in material and material['type'] == "PIP":
                solver_settings["problem_domain_sub_model_part_list"].append(f"{material['name']}")
        solver_settings["body_domain_sub_model_part_list"] = solver_settings["problem_domain_sub_model_part_list"]

        solver_settings["processes_sub_model_part_list"] = ["Soil"]
        for boundary_id in self.dg0['mesh_boundary_tables'].keys():
            solver_settings["processes_sub_model_part_list"].append(f"Boundary_{boundary_id}")

        project_parameters["output_processes"]["gid_output"][0]["output_name"] = self.project_name
        project_parameters["output_processes"]["gid_output"][0]["Parameters"]["output_name"] = self.project_name

        gravity_process = project_parameters["processes"]["loads_process_list"][0]["Parameters"]

        if self.dg0['n_dim'] == 2:
            gravity_process["active"] = [False, True, False]
            gravity_process["value"] =  [0.0, -float(self.dg0['settings']['gravity'][0]), 0.0]
        elif self.dg0['n_dim'] == 3:
            gravity_process["active"] = [False, False, True]
            gravity_process["value"] =  [0.0, 0.0, -float(self.dg0['settings']['gravity'][0])]

        with open(output_filename, 'w') as f:
            json.dump(project_parameters, f, indent=4)

def convert_dg0_to_kratos(working_directory):
    org_dir = os.getcwd()
    # try:
    os.chdir(working_directory)
    mesh = Dg0Converter()
    mesh.export_mdpa()
    print("exported mdpa")
    mesh.export_materials()
    print("exported materials")
    mesh.export_project_parameters() 
    print("exported project params")
    # except Exception as e:
        # print(f"An error occurred: {e}")
    # finally:
        # os.chdir(org_dir)

