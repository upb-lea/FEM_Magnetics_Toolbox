"""Define the magnetic component."""
# Python standard libraries
import csv
import fileinput
import os
import sys
import json
import warnings
import inspect
import re
import subprocess
from datetime import datetime
import time
import logging
import dataclasses
import ast
from PIL import Image, ImageDraw

# Third party libraries
from onelab import onelab
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
import gmsh

# Local libraries
import femmt.functions as ff
from femmt.constants import *
from femmt.mesh import Mesh
from femmt.model import VirtualWindingWindow, WindingWindow, Core, Insulation, StrayPath, AirGaps, Conductor, LinearComplexCoreMaterial, \
    ImportedComplexCoreMaterial
from femmt.enumerations import *
from femmt.data import FileData, MeshData
from femmt.drawing import TwoDaxiSymmetric
from femmt.thermal import thermal_simulation, calculate_heat_flux_round_wire, read_results_log
from femmt.dtos import *
import femmt.functions_reluctance as fr

logger = logging.getLogger(__name__)

class MagneticComponent:
    """
    A MagneticComponent is the main object for all simulation purposes in femmt.

    - One or more "MagneticComponents" can be created
    - Each "MagneticComponent" owns its own instance variable values
    """

    # Initialization of all class variables
    # Common variables for all instances
    onelab_folder_path: str = None
    is_onelab_silent: bool = False

    def __init__(self, simulation_type: SimulationType = SimulationType.FreqDomain, component_type: ComponentType = ComponentType.Inductor,
                 working_directory: str = None, clean_previous_results: bool = True, onelab_verbosity: Verbosity = 1, visualization_mode: VisualizationMode = 1,
                 is_gui: bool = False, simulation_name: str | None = None, wwr_enabled=True,
                 electro_magnetic_folder_path: str | None = None, strands_coefficients_folder_path: str | None = None):
        """
        Initialize the magnetic component.

        :param component_type: Available options:
                               - "inductor"
                               - "transformer"
                               - "integrated_transformer" (Transformer with included stray-path)
        :type component_type: ComponentType
        :param working_directory: Sets the working directory
        :type working_directory: string
        :param visualization_mode: Sets the visualization mode. it is used in the time and frequency domain simulation.
        :type visualization_mode: VisualizationMode
        :param is_gui: Asks at first startup for onelab-path. Distinction between GUI and command line. Defaults to 'False' in command-line-mode.
        :type is_gui: bool
        :param simulation_name: name without any effect. Will just be displayed in the result-log file
        :type simulation_name: str
        :param electro_magnetic_folder_path: Optional process-local solver input directory
        :type electro_magnetic_folder_path: str | None
        :param strands_coefficients_folder_path: Optional process-local strand coefficient directory
        :type strands_coefficients_folder_path: str | None
        """
        # Get caller filepath when no working_directory was set
        if working_directory is None:
            caller_filename = inspect.stack()[1].filename
            working_directory = os.path.join(os.path.dirname(caller_filename), "femmt")

        if not os.path.exists(working_directory):
            os.mkdir(working_directory)

        # Create file paths class in order to handle all paths
        self.file_data: FileData = FileData(working_directory, electro_magnetic_folder_path,
                                            strands_coefficients_folder_path)
        # Clear result folder structure in case of missing
        if clean_previous_results:
            self.file_data.clear_previous_simulation_results()

        # Variable to set silent mode for onelab
        self.verbosity = onelab_verbosity
        if not gmsh.isInitialized():
            gmsh.initialize()

        if onelab_verbosity != Verbosity.ToConsole:
            gmsh.option.setNumber("General.Terminal", 0)
            self.is_onelab_silent = True

        if onelab_verbosity == Verbosity.ToFile:
            self.is_onelab_silent = True

        self.wwr_enabled = wwr_enabled

        # visulization
        self.visualization_mode = visualization_mode

        logger.info(f"--- --- --- --- --- --- --- --- --- --- --- --- ---\n"
                    f"Initialized a new Magnetic Component of type {component_type.name}")

        # To make sure femm is only imported once
        self.femm_is_imported = False

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # Component Geometry
        self.component_type = component_type  # "inductor", "transformer", "integrated_transformer" (or "three-phase-transformer")
        self.simulation_type = simulation_type  # frequency domain # time domain

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # Components
        self.core: Core = None  # Contains all information about the cores
        self.is_core_parameter_valid = False
        self.air_gaps: AirGaps | None = None  # Contains every air gap
        self.is_airgap_parameter_valid = False
        self.windings = None
        # self.windings: List of the different winding objects which the following structure:
        # windings[0]: primary, windings[1]: secondary, windings[2]: tertiary ....
        self.insulation: Insulation = None  # Contains information about the needed insulations
        self.winding_windows = None
        self.is_winding_windows_valid = False
        # self.winding_windows: Contains a list of every winding_window which was created containing a
        # list of virtual_winding_windows
        self.stray_path = None  # Contains information about the stray_path (only for integrated transformers)

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # Control Flags
        self.plot_fields = "standard"  # can be "standard" or False

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # Excitation Parameters for freq and time domain
        # Empty lists will be set when a winding window is added to the magnetic component
        self.imposed_reduced_frequency = None
        self.flag_excitation_type = None

        self.current = []                       # Defined for every conductor
        self.current_density = []               # Defined for every conductor
        self.voltage = []                       # Defined for every conductor
        self.charge = []
        self.v_core = None
        # self.v_ground_core = None
        self.v_ground_out_boundary = None
        self.capacitance_matrix_nodes = {}
        self.time = []                          # Defined for time domain simulation
        self.average_currents = []              # Defined for average currents for every winding
        self.rms_currents = []                  # Defined for rms currents for every winding
        self.step_time = None
        self.time_period = None
        self.initial_time = None  # Default 0
        self.max_time = None  # Simulation's duration
        self.nb_steps_per_period = None  # Number of time steps
        self.nb_steps = None
        self.frequency = None
        self.phase_deg = None  # Default is zero, Defined for every conductor
        self.red_freq = None  # [] * self.n_windings  # Defined for every conductor
        self.max_reduced_frequency = 3.25
        self.delta = None
        # Saturation threshold used in method 'excitation' for reluctance model pre-check (Default: 0.7 of material saturation)
        self._saturation_threshold: float = 0.7

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # MeshData to store the mesh size for different points
        # Object is added in set_core
        padding = 1.5
        global_accuracy = 0.5
        self.mesh_data = MeshData(global_accuracy, global_accuracy, global_accuracy, global_accuracy, padding, mu_0)
        self.mesh = None
        self.two_d_axi: TwoDaxiSymmetric = None

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # -- Used for Litz Validation --
        self.sweep_frequencies = None

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # 2 and 3 winding transformer inductance matrix
        self.L_1_1 = None
        self.L_2_2 = None
        self.L_3_3 = None
        self.M = None
        self.M_12 = None
        self.M_21 = None
        self.M_13 = None
        self.M_32 = None
        self.M_32 = None
        self.M_23 = None
        self.Pv = None
        # 2 and 3 winding transformer primary concentrated equivalent circuit
        self.n_conc = None
        self.L_s_conc = None
        self.L_h_conc = None
        self.L_s1 = None
        self.L_s2 = None
        self.L_s3 = None
        self.L_h = None
        self.L_s12 = None
        self.L_s13 = None
        self.L_s23 = None
        self.n_12 = None
        self.n_13 = None

        # -- FEMM variables --
        self.tot_loss_femm = None

        self.onelab_setup(is_gui)
        self.onelab_client = onelab.client(__file__)
        self.simulation_name = simulation_name

    def get_core_parameter(self) -> Core:
        """
        Return the core parameter.

        :return: Core parameter of geo-object
        :rtype:  Core
        """
        # Check, if core parameter are invalid
        if not self.is_core_parameter_valid:
            raise ValueError("Core parameter are invalid. You need to set them by method 'initialize_core_parameter'!")
        # Return core parameter
        return self.core

    def calc_hystersis_losses_with_MagNet_model_PB_based_on_reluctance(self, peak_magnetizing_current: float = 1, b_wave: WaveformType = WaveformType.Sine,
                                                                       custom_b_wave: np.ndarray = None) -> float:
        """
        Calculate the hysteresis losses with the MagNet model of Paderborn University based on a reluctance model.

        :param peak_magnetizing_current: peak value of the magnetizing current
        :type peak_magnetizing_current: peak value of the magnetizing current
        :param b_wave: type of the waveform of the magnetic flux density/magnetizing current
        :type b_wave: WaveformType
        :param custom_b_wave: normalized signal of the magnetic flux density/magnetizing current (normalized -> amplitude of 1)
        :type custom_b_wave: np.ndarray
        :return: hysteresis losses
        :rtype: float
        """
        total_reluctance = self.calculate_core_reluctance()[0] + self.air_gaps_reluctance()[0]
        center_leg_area = np.pi*(self.core.geometry.core_inner_diameter/2)**2

        turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=0)
        inductance = (turns**2)/total_reluctance
        b_field_peak = inductance*peak_magnetizing_current/center_leg_area/turns

        # multiply the normalized signal of the magnetic flux density with the peak value of the magnetic flux density
        if b_wave is WaveformType.Sine:
            b_wave = np.sin(np.linspace(0, 2*np.pi, 1024)) * b_field_peak
        elif b_wave is WaveformType.Custom:
            b_wave = custom_b_wave * b_field_peak

        power_loss = ff.calc_power_loss_from_MagNet_model_PB(material_name=self.core.material.material, b_wave=b_wave, frequency=self.frequency,
                                                             temperature=self.core.material.temperature) * self.calculate_core_volume()
        return power_loss

    def calc_hystersis_losses_with_MagNet_model_PB_based_on_mesh_results(self, b_wave: WaveformType = WaveformType.Sine,
                                                                         custom_b_wave: np.ndarray = None) -> float:
        """
        Calculate the hysteresis losses with the MagNet model of Paderborn University based on FEM-simulation results.

        - uses the local magnetic flux density in each mesh cell
        - arbitrary waveforms are possible. But FEM simulation assumes a sinusoidal waveform and the peak of the magnetic flux density result of each mesh cell
          is used to linearly scale the arbitrary waveform to its max. value
        - for each mesh cell, the magnet model is applied

        :param b_wave: type of the waveform of the magnetic flux density/magnetizing current
        :type b_wave: WaveformType
        :param custom_b_wave: normalized signal of the magnetic flux density/magnetizing current (normalized -> amplitude of 1)
        :type custom_b_wave: np.ndarray
        :return: dict containing the hysteresis losses
        """
        flux, volume = self.calc_magnetic_flux_density_based_on_simulation_results()

        # multiply the normalized signal of the magnetic flux density with the peak value of the magnetic flux density
        if b_wave is WaveformType.Sine:
            b_wave = np.array([np.sin(np.linspace(0, 2*np.pi, 1024)) * b for b in flux])
        elif b_wave is WaveformType.Custom:
            b_wave = np.array([custom_b_wave * b for b in flux])

        hyst_losses_density = ff.calc_power_loss_from_MagNet_model_PB(material_name=self.core.material.material, b_wave=b_wave,
                                                                      frequency=np.array([self.frequency] * b_wave.shape[0]),
                                                                      temperature=np.array([self.core.material.temperature] * b_wave.shape[0]))
        power_loss = float(np.dot(hyst_losses_density, volume))
        return power_loss

    def calc_magnetic_flux_density_based_on_simulation_results(self) -> tuple[np.ndarray, np.ndarray]:
        """Calculate the magnetic flux density and volume for every mesh cell of the core."""
        with open(os.path.join(self.file_data.e_m_fields_folder_path, "Magb.pos"), 'r') as file:
            content = file.read()  # type of content: str

        # find both occurrence of "Magnitude B-Field / T", Elements and Nodes in Magb.pos
        indexes_B_Field = np.array([m.start() for m in re.finditer('"Magnitude B-Field / T"', content)])
        indexes_Elements = np.array([m.start() for m in re.finditer('Elements', content)])
        indexes_Coords = np.array([m.start() for m in re.finditer('Nodes', content)])
        # filter magnetic flux density out of Magb.pos(data is between the both occurrences of "Magnitude B-Field / T") and put data into list
        data_B_Field = np.array([float(x) for x in content[indexes_B_Field[0]:indexes_B_Field[1]].split()[11:-3]])
        # filter elements(ID of triangles and nodes) out of Magb.pos(data is between the both occurrences of "Elements") and put data into list
        data_Elements = np.array([int(x) for x in content[indexes_Elements[0]:indexes_Elements[1]].split()[2:-1]])
        # filter coordinates of nodes out of Magb.pos(data is between the both occurrences of "Elements") and put data into list
        data_Coords = np.array([float(x) for x in content[indexes_Coords[0]:indexes_Coords[1]].split()[2:-1]])
        # divide long list into lists for every triangle/mesh-cell
        chunks_B_Field = [data_B_Field[x:x + 5] for x in range(0, data_B_Field.shape[0], 5)]
        chunks_Elements = np.array([data_Elements[x:x + 8] for x in range(0, data_Elements.shape[0], 8)])
        chunks_Coords = np.array([data_Coords[x:x + 4] for x in range(0, data_Coords.shape[0], 4)])

        data_triangle = np.concatenate((chunks_Elements, np.array(chunks_B_Field)), axis=1)
        # rearrange arrays for data that is needed for calculation of mesh cell volume
        Triangle_Core = [[x[0], x[5], x[6], x[7], np.mean(x[10:])] for x in data_triangle if x[3] // 10000 == 12]
        # x[0] = ID of mesh cell(triangle), x[5] = ID of first node of triangle, x[5] = ID of second node of triangle, x[5] = ID of third node of triangle,
        # np.mean(x[10:]) = avr. of magnetic flux density of all three nodes

        xyz = {}
        for x in chunks_Coords:  # rearrange coordinates of nodes. These are the coordinates from the nodes of the whole mesh.
            xyz[str(x[0])] = np.array([x[1], x[2], x[3]])  # key of dict is ID of node

        for index, TriangleNode in enumerate(Triangle_Core):
            xi = xyz[str(TriangleNode[1:4][0])]  # first node of triangle (x1, y1, z1)
            xj = xyz[str(TriangleNode[1:4][1])]  # second node of triangle (x2, y2, z2)
            xk = xyz[str(TriangleNode[1:4][2])]  # third node of triangle (x3, y3, z3)

            radius = np.mean([xi[0], xj[0], xk[0]])  # radius -> average of x-values np.mean(x1, x2, x3)

            a = np.sqrt(np.dot(xi - xj, xi - xj))  # distance between first and second node
            b = np.sqrt(np.dot(xi - xk, xi - xk))  # distance between first and third node
            c = np.sqrt(np.dot(xj - xk, xj - xk))  # distance between second and third node

            # Heron's formula
            s = (a + b + c) / 2  # semiperimeter of mesh cell (triangle)
            dA = np.sqrt(s * (s - a) * (s - b) * (s - c))  # area of mesh cell

            volume = 2 * np.pi * radius * dA

            Triangle_Core[index].append(volume)

        flux = np.array([x[-2] for x in Triangle_Core])
        volume = np.array([x[-1] for x in Triangle_Core])

        return flux, volume

    def update_mesh_accuracies(self, mesh_accuracy_core: float, mesh_accuracy_window: float, mesh_accuracy_conductor, mesh_accuracy_air_gaps: float):
        """
        Update mesh accuracies for core, windows, conductors and air gaps.

        :param mesh_accuracy_core: mesh accuracy of the core
        :type mesh_accuracy_core: float
        :param mesh_accuracy_window: mesh accuracy of the winding window
        :type mesh_accuracy_window: float
        :param mesh_accuracy_conductor: mesh accuracy of the conductors
        :type mesh_accuracy_conductor: float
        :param mesh_accuracy_air_gaps: mesh accuracy of the air gaps
        :type mesh_accuracy_air_gaps: float
        """
        self.mesh_data.mesh_accuracy_core = mesh_accuracy_core
        self.mesh_data.mesh_accuracy_window = mesh_accuracy_window
        self.mesh_data.mesh_accuracy_conductor = mesh_accuracy_conductor
        self.mesh_data.mesh_accuracy_air_gaps = mesh_accuracy_air_gaps

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Thermal simulation
    def thermal_simulation(self, thermal_conductivity_dict: dict, boundary_temperatures_dict: dict, boundary_flags_dict: dict, case_gap_top: float,
                           case_gap_right: float, case_gap_bot: float, show_thermal_simulation_results: bool = True, pre_visualize_geometry: bool = False,
                           color_scheme: dict = ff.colors_femmt_default, colors_geometry: dict = ff.colors_geometry_femmt_default,
                           flag_insulation: bool = True):
        """
        Start the thermal simulation using thermal_simulation.py.

        :param thermal_conductivity_dict: Contains the thermal conductivities for every region
        :type thermal_conductivity_dict: dict
        :param boundary_temperatures_dict: Contains the temperatures at each boundary line
        :type boundary_temperatures_dict: dict
        :param boundary_flags_dict: Sets the boundary type (Dirichlet or von Neumann) for each boundary line
        :type boundary_flags_dict: dict
        :param case_gap_top: Size of the top case
        :type case_gap_top: float
        :param case_gap_right: Size of the right case
        :type case_gap_right: float
        :param case_gap_bot: Size of the bot case
        :type case_gap_bot: float
        :param show_thermal_simulation_results: Shows thermal results in gmsh, defaults to True
        :type show_thermal_simulation_results: bool, optional
        :param pre_visualize_geometry: Shows the thermal model before simulation, defaults to False
        :type pre_visualize_geometry: bool, optional
        :param color_scheme: Color scheme for visualization, defaults to ff.colors_femmt_default
        :type color_scheme: dict, optional
        :param colors_geometry: Color geometry for visualization, defaults to ff.colors_geometry_femmt_default
        :type colors_geometry: dict, optional
        :param flag_insulation: True to simulate the insulation
        :type flag_insulation: bool
        """
        # Create necessary folders
        self.file_data.create_folders(self.file_data.thermal_results_folder_path)

        self.mesh.generate_thermal_mesh(case_gap_top, case_gap_right, case_gap_bot, color_scheme, colors_geometry, pre_visualize_geometry)

        # insulation_tag = self.mesh.ps_insulation if flag_insulation and len(self.insulation.core_cond) == 4 else None

        if not os.path.exists(self.file_data.e_m_results_log_path):
            # Simulation results file not created
            raise Exception("Cannot run thermal simulation -> Magnetic simulation needs to run first (no results_log.json found")

        # Check if the results log path simulation settings fit the current simulation settings
        current_settings = MagneticComponent.encode_settings(self)
        del current_settings["working_directory"]
        del current_settings["date"]

        with open(self.file_data.e_m_results_log_path, "r") as fd:
            content = json.load(fd)
            log_settings = content["simulation_settings"]
        del log_settings["working_directory"]
        del log_settings["date"]

        if current_settings != log_settings:
            raise Exception(f"The settings from the log file {self.file_data.e_m_results_log_path} do not match "
                            f"the current simulation settings. Please re-run the magnetic simulation.")

        tags = {
            "core_tags": self.mesh.ps_core,
            "background_tag": self.mesh.ps_air,
            "winding_tags": self.mesh.ps_cond,
            "air_gaps_tag": self.mesh.ps_air_gaps if self.air_gaps.number > 0 else None,
            "boundary_regions": self.mesh.thermal_boundary_region_tags,
            "insulations_tag": self.mesh.ps_insulation if flag_insulation else None
        }

        # Core area -> Is needed to estimate the heat flux
        # Power density for volumes W/m^3
        # core_area = self.calculate_core_volume()
        core_area = self.calculate_core_parts_volume()

        # Set wire radii
        wire_radii = [winding.conductor_radius for winding in self.windings]

        thermal_parameters = {
            "file_data": self.file_data,
            "tags_dict": tags,
            "thermal_conductivity_dict": thermal_conductivity_dict,
            "boundary_temperatures": boundary_temperatures_dict,
            "boundary_flags": boundary_flags_dict,
            "boundary_physical_groups": {
                "top": self.mesh.thermal_boundary_ps_groups[0],
                "top_right": self.mesh.thermal_boundary_ps_groups[1],
                "right": self.mesh.thermal_boundary_ps_groups[2],
                "bot_right": self.mesh.thermal_boundary_ps_groups[3],
                "bot": self.mesh.thermal_boundary_ps_groups[4]
            },
            "core_area": core_area,
            "conductor_radii": wire_radii,
            "wire_distances": self.get_wire_distances(),
            "case_volume": self.core.geometry.r_outer * case_gap_top + self.core.geometry.core_h * case_gap_right + self.core.geometry.r_outer * case_gap_bot,
            "show_thermal_fem_results": show_thermal_simulation_results,
            "print_sensor_values": False,
            "silent": self.verbosity == Verbosity.Silent,  # Add verbosity for thermal simulation
            "flag_insulation": flag_insulation
        }

        thermal_simulation.run_thermal(**thermal_parameters)
        logger.info(f"The electromagnetic results are stored here: {self.file_data.e_m_results_log_path}")
        logger.info(f"The thermal results are stored here: {self.file_data.results_folder_path}/results_thermal.json")

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Setup
    def onelab_setup(self, is_gui: bool):
        """
        Set up the onelab filepaths.

        Either reads ONELAB parent folder path from config.json or asks the user to provide the ONELAB path it.
        Creates a config.json inside the site-packages folder at first run.

        :param is_gui: set to True to avoid terminal output question for onelab file path at first run. Used especially in GUI
        :type is_gui: bool
        """
        # check if config.json is available and not empty
        if os.path.isfile(self.file_data.config_path) and os.stat(self.file_data.config_path).st_size != 0:
            onelab_path = ""
            with open(self.file_data.config_path, "r") as fd:
                loaded_dict = json.loads(fd.read())
                onelab_path = loaded_dict['onelab']

            if os.path.exists(onelab_path) and os.path.isfile(os.path.join(onelab_path, "onelab.py")):
                # Path found
                self.file_data.onelab_folder_path = onelab_path
                return

        # Let the user enter the onelab_path:
        # Find out the onelab_path of installed module, or in case of running directly from git,
        # find the onelab_path of git repository loop until path is correct
        onelab_path_wrong = True

        # This is needed because in the gui the input() command cannot be called (it would result in an infinite loop).
        # If the config file was not found just return out of the function.
        # The config file will be added later by the gui handler.
        if is_gui:
            return

        while onelab_path_wrong:
            onelab_path = os.path.normpath(input("Enter the path of onelab's parent folder (path to folder which contains getdp, onelab executable files): "))

            if os.path.exists(onelab_path):
                onelab_path_wrong = False
                break
            else:
                logger.info('onelab not found! Tool searches for onelab.py in the folder. Please re-enter path!')
        self.file_data.onelab_folder_path = onelab_path

        # Write the path to the config.json
        onelab_path_dict = {"onelab": onelab_path}
        with open(os.path.join(self.file_data.config_path), 'w', encoding='utf-8') as fd:
            json.dump(onelab_path_dict, fd, indent=2, ensure_ascii=False)

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Geometry Parts
    def high_level_geo_gen(self, frequency: float = None, skin_mesh_factor: float = None):
        """
        Update the mesh data and creates the model and mesh objects.

        :param frequency: Frequency used in the mesh density, defaults to None
        :type frequency: float, optional
        :param skin_mesh_factor: Used in the mesh density, defaults to None
        :type skin_mesh_factor: float, optional
        """
        # Default values for global_accuracy and padding
        self.mesh_data.update_spatial_data(self.core.geometry.core_inner_diameter, self.core.geometry.window_w, self.windings)

        # Update mesh data
        self.mesh_data.update_data(frequency, skin_mesh_factor)

        # Create model
        self.two_d_axi = TwoDaxiSymmetric(self.core, self.mesh_data, self.air_gaps, self.winding_windows, self.stray_path,
                                          self.insulation, self.component_type, len(self.windings), self.verbosity)
        self.two_d_axi.draw_model()

        # Create mesh
        self.mesh = Mesh(self.two_d_axi, self.windings, self.winding_windows, self.core.geometry.correct_outer_leg,
                         self.file_data, self.verbosity, None, self.wwr_enabled)
        # self.mesh = Mesh(self.two_d_axi, self.windings, self.core.geometry.correct_outer_leg, self.file_data, None, ff.silent)

    def mesh(self, frequency: float = None, skin_mesh_factor: float = None):
        """
        Generate model and mesh.

        :param frequency: Frequency used in the mesh density, defaults to None
        :type frequency: float, optional
        :param skin_mesh_factor: Used in the mesh density, defaults to None
        :type skin_mesh_factor: float, optional
        """
        self.high_level_geo_gen(frequency=frequency, skin_mesh_factor=skin_mesh_factor)
        self.mesh.generate_hybrid_mesh()  # create the mesh itself with gmsh
        self.mesh.generate_electro_magnetic_mesh()  # assign the physical entities/domains to the mesh

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Create Model
    def set_insulation(self, insulation: Insulation):
        """
        Add insulation to the model.

        :param insulation: insulation object
        :type insulation: Insulation
        """
        # For integrated transformers, check if top and bottom core insulations are set
        if self.component_type == ComponentType.IntegratedTransformer:
            if (insulation.top_section_core_cond is None or not insulation.top_section_core_cond) or (
                    insulation.bot_section_core_cond is None or not insulation.bot_section_core_cond):
                raise Exception("Insulations for the top and bottom core sections must be set for integrated transformers")
        else:
            if insulation.cond_cond is None or not insulation.cond_cond:
                raise Exception("insulations between the conductors must be set")

        if self.simulation_type == SimulationType.ElectroStatic and insulation.bobbin_dimensions is None:
            raise Exception("bobbin parameters must be set in electrostatic simulations")

        insulation.bobbin_dimensions = self.simulation_type == SimulationType.ElectroStatic

        self.insulation = insulation

    def set_stray_path(self, stray_path: StrayPath):
        """
        Add the stray path to the model.

        :param stray_path: StrayPath object
        :type stray_path: StrayPath
        """
        self.stray_path = stray_path

    def set_air_gaps(self, air_gaps: AirGaps):
        """
        Add the air_gaps to the model.

        :param air_gaps: AirGaps object
        :type air_gaps: AirGaps
        """
        # Sorting air gaps from lower to upper
        air_gaps.midpoints.sort(key=lambda x: x[1])

        self.air_gaps = air_gaps

        # Set core parameter flag to True
        self.is_airgap_parameter_valid = True

    def set_winding_windows(self, winding_windows: list[WindingWindow]):
        """
        Add the winding windows to the model.

        Creates the windings list, which contains the conductors from the virtual winding windows but sorted
        by the winding_number (ascending). Sets empty lists for excitation parameters.

        :param winding_windows: list of WindingWindow objects
        :type winding_windows: list[WindingWindow]
        """
        self.winding_windows = winding_windows
        windings = []
        for ww in winding_windows:
            for vww in ww.virtual_winding_windows:
                if not vww.winding_is_set:
                    raise Exception("Each virtual winding window needs to have a winding")
                for winding in vww.windings:
                    if winding not in windings:
                        windings.append(winding)

        self.windings = sorted(windings, key=lambda x: x.winding_number)

        # Print statement was moved here so the silence functionality is not needed in Conductors class.
        # TODO Can this be even removed?
        for winding in self.windings:
            if winding.conductor_type == ConductorType.RoundLitz:
                logger.info(f"Updated Litz Configuration: \n"
                            f"    ff: {winding.ff} \n"
                            f"    Number of layers/strands: {winding.n_layers}/{winding.n_strands} \n"
                            f"    Strand radius: {winding.strand_radius} \n"
                            f"    Conductor radius: {winding.conductor_radius}")
        # Set excitation parameter lists
        self.current = [None] * len(windings)
        self.current_density = [None] * len(windings)
        self.voltage = [None] * len(windings)
        self.phase_deg = np.zeros(len(windings))

        # Correct the turns lists in each vww, so that they have the same length
        for ww in winding_windows:
            for vww in ww.virtual_winding_windows:
                zeros_to_append = (len(self.windings) - len(vww.turns))
                if zeros_to_append < 0:
                    for _ in range(0, -zeros_to_append):
                        vww.turns.pop()
                else:
                    for _ in range(0, zeros_to_append):
                        vww.turns.append(0)

        self.is_winding_windows_valid = True

    def set_core(self, core: Core):
        """Add the core to the model.

        :param core: Core object
        :type core: Core
        """
        self.core = core
        # Set core parameter flag to True
        self.is_core_parameter_valid = True

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Pre-Processing

    def create_model(self, freq: float, skin_mesh_factor: float = 0.5, pre_visualize_geometry: bool = False, save_png: bool = False,
                     color_scheme: dict = ff.colors_femmt_default, colors_geometry: dict = ff.colors_geometry_femmt_default, benchmark: bool = False):
        """
        Create a model from the abstract geometry description inside onelab including optional mesh generation.

        :param freq: Frequency [Hz]
        :type freq: float
        :param skin_mesh_factor: [default to 0.5]
        :type skin_mesh_factor: float
        :param pre_visualize_geometry: True for a pre-visualization (e.g. check your geometry) and after this a simulation runs, False for a direct simulation
        :type pre_visualize_geometry: bool
        :param save_png: True to save a png-figure, false for no figure
        :type save_png: bool
        :param color_scheme: color file (definition for red, green, blue, ...)
        :type color_scheme: dict
        :param colors_geometry: definition for e.g. core is gray, winding is orange, ...
        :type colors_geometry: dict
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        """
        if self.core is None:
            raise Exception("A core class needs to be added to the magnetic component")
        if self.air_gaps is None:
            self.air_gaps = AirGaps(None, None)
            logger.info("No air gaps are added")
        if self.insulation is None:
            raise Exception("An insulation class need to be added to the magnetic component")
        if self.winding_windows is None:
            raise Exception("Winding windows are not set properly. Please check the winding creation")

        if benchmark:
            start_time = time.time()
            self.high_level_geo_gen(frequency=freq, skin_mesh_factor=skin_mesh_factor)
            high_level_geo_gen_time = time.time() - start_time
            start_time = time.time()
            self.mesh.generate_hybrid_mesh(visualize_before=pre_visualize_geometry, save_png=save_png,
                                           color_scheme=color_scheme, colors_geometry=colors_geometry)
            generate_hybrid_mesh_time = time.time() - start_time

            return high_level_geo_gen_time, generate_hybrid_mesh_time
        else:
            self.high_level_geo_gen(frequency=freq, skin_mesh_factor=skin_mesh_factor)
            self.mesh.generate_hybrid_mesh(visualize_before=pre_visualize_geometry, save_png=save_png,
                                           color_scheme=color_scheme, colors_geometry=colors_geometry)

        if self.component_type in [ComponentType.Inductor, ComponentType.Transformer, ComponentType.IntegratedTransformer]:
            self.log_coordinates_description()

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -   -  -  -  -  -  -  -  -  -  -  -
    # Miscellaneous
    def calculate_core_cross_sectional_area(self):
        """
        Calculate the effective cross-sectional area of the core using the core inner diameter.

        :return: Cross-sectional area of the core.
        :rtype: float
        """
        # Calculate the cross-sectional area using the inner diameter of the core
        core_radius = self.core.geometry.core_inner_diameter / 2
        cross_sectional_area = np.pi * (core_radius ** 2)
        return cross_sectional_area

    def calculate_core_volume_with_air(self) -> float:
        """
        Calculate the volume of the core including air.

        :return: Volume of the core
        :rtype: float
        """
        if self.core.geometry.core_type == CoreType.Single:
            core_height = self.core.geometry.window_h + self.core.geometry.core_inner_diameter / 2
        elif self.core.geometry.core_type == CoreType.Stacked:
            core_height = self.core.geometry.window_h_bot + self.core.geometry.window_h_top + self.core.geometry.core_inner_diameter * 3 / 4
            # TODO: could also be done arbitrarily

        core_width = self.core.geometry.r_outer

        return np.pi * core_width ** 2 * core_height

    def calculate_core_volume(self) -> float:
        """
        Calculate the volume of the core excluding air.

        :return: Volume of the core.
        :rtype: float
        """
        core_height = None
        winding_height = None
        if self.core.geometry.core_type == CoreType.Single:
            core_height = self.core.geometry.window_h + self.core.geometry.core_inner_diameter / 2
            winding_height = self.core.geometry.window_h
        elif self.core.geometry.core_type == CoreType.Stacked:
            core_height = self.core.geometry.window_h_bot + self.core.geometry.window_h_top + self.core.geometry.core_inner_diameter * 3 / 4
            # TODO: could also be done arbitrarily
            winding_height = self.core.geometry.window_h_bot + self.core.geometry.window_h_top  # TODO: could also be done arbitrarily

        core_width = self.core.geometry.r_outer

        winding_width = self.core.geometry.window_w

        air_gap_volume = 0
        inner_leg_width = self.core.geometry.r_inner - winding_width

        for leg_position, _, height in self.air_gaps.midpoints:
            if leg_position == AirGapLegPosition.LeftLeg.value:  # left leg
                # TODO this is wrong since the air gap is not centered on the y axis
                width = core_width - self.core.geometry.r_inner
            elif leg_position == AirGapLegPosition.CenterLeg.value:  # center leg
                width = inner_leg_width
            elif leg_position == AirGapLegPosition.RightLeg.value:  # right leg
                # TODO this is wrong since the air gap is not centered on the y axis
                width = core_width - self.core.geometry.r_inner
            else:
                raise Exception(f"Invalid leg position tag {leg_position} used for an air gap.")

            air_gap_volume += np.pi * width ** 2 * height

        return np.pi * (core_width ** 2 * core_height - (inner_leg_width + winding_width) ** 2 * winding_height + \
                        inner_leg_width ** 2 * winding_height) - air_gap_volume

    def calculate_core_parts_volume(self) -> list:
        """
        Calculate the volume of the part core excluding air.

        :return: Volume of the core part.
        :rtype: list
        """
        # Extract heights from the midpoints of air gaps
        if self.air_gaps.midpoints:
            heights = [point[2] for point in self.air_gaps.midpoints]
        core_parts_volumes = []

        def get_width(part_number: int):
            """
            If there is a stray path, calculate width based on its starting index and part number.

            part_number is the core_part_i+2; means that if the start_index is 0, the stray path is in core_part_2
            if the start_index is 1, the stray path is in core_part_3 and so on

            :param part_number: core_part_i+2
            :type part_number: int
            """
            if self.stray_path and part_number == self.stray_path.start_index + 2:
                return self.stray_path.length
            return self.core.geometry.core_inner_diameter / 2

        if self.air_gaps.midpoints:
            # # Sorting air gaps from lower to upper
            sorted_midpoints = sorted(self.air_gaps.midpoints, key=lambda x: x[1])
            # Finding position of first airgap
            bottommost_airgap_position = sorted_midpoints[0][1]
            bottommost_airgap_height = sorted_midpoints[0][2]
            # Finding position of last airgap
            topmost_airgap_position = sorted_midpoints[-1][1]
            topmost_airgap_height = sorted_midpoints[-1][2]

        # if single core
        if self.core.geometry.core_type == CoreType.Single:
            # if Airgap is existed
            if self.air_gaps.midpoints:
                # For single core and more than one core_part, volume for every core part is calculated
                # core_part_1 is divided into parts cores
                # # subpart1: bottom left subpart
                subpart1_1_height = bottommost_airgap_position + self.core.geometry.window_h / 2 - bottommost_airgap_height / 2
                subpart1_1_width = self.core.geometry.core_inner_diameter / 2
                subpart1_1_volume = np.pi * subpart1_1_width ** 2 * subpart1_1_height

                # # subpart2: bottom mid subpart
                subpart1_2_height = self.core.geometry.core_inner_diameter / 4
                subpart1_2_width = self.core.geometry.r_outer
                subpart1_2_volume = np.pi * subpart1_2_width ** 2 * subpart1_2_height

                # subpart3: right subpart
                subpart1_3_height = self.core.geometry.window_h
                subpart1_3_width = self.core.geometry.r_outer
                subpart1_3_volume = np.pi * subpart1_3_width ** 2 * subpart1_3_height - \
                    (np.pi * (self.core.geometry.window_w + self.core.geometry.core_inner_diameter / 2) ** 2 * self.core.geometry.window_h)

                # subpart4: top mid-subpart
                subpart1_4_height = self.core.geometry.core_inner_diameter / 4
                subpart1_4_width = self.core.geometry.r_outer
                subpart1_4_volume = np.pi * subpart1_4_width ** 2 * subpart1_4_height

                # subpart5: top left subpart
                subpart1_5_height = self.core.geometry.window_h / 2 - topmost_airgap_position - topmost_airgap_height / 2
                subpart1_5_width = self.core.geometry.core_inner_diameter / 2
                subpart1_5_volume = np.pi * subpart1_5_width ** 2 * subpart1_5_height

                # Calculate the volume of core part 1 by summing up subpart volumes
                core_part_1_volume = subpart1_1_volume + subpart1_2_volume + subpart1_3_volume + subpart1_4_volume + subpart1_5_volume
                core_parts_volumes.append(core_part_1_volume)

                # Calculate the volumes of the core parts between the air gaps
                for i in range(len(sorted_midpoints) - 1):
                    air_gap_1_position = sorted_midpoints[i][1]
                    air_gap_1_height = sorted_midpoints[i][2]
                    air_gap_2_position = sorted_midpoints[i + 1][1]
                    air_gap_2_height = sorted_midpoints[i + 1][2]
                    # calculate the height based on airgap positions and heights, and the width
                    core_part_height = air_gap_2_position - air_gap_2_height / 2 - (air_gap_1_position + air_gap_1_height / 2)
                    core_part_width = get_width(i + 2)
                    # calculate the volume
                    core_part_volume = np.pi * core_part_width ** 2 * core_part_height
                    core_parts_volumes.append(core_part_volume)

            else:
                # subpart1: left subpart
                subpart1_1_height = self.core.geometry.window_h
                subpart1_1_width = self.core.geometry.core_inner_diameter / 2
                subpart1_1_volume = np.pi * subpart1_1_width ** 2 * subpart1_1_height

                # subpart2: top subpart
                subpart1_2_height = self.core.geometry.core_inner_diameter / 4
                subpart1_2_width = self.core.geometry.r_outer
                subpart1_2_volume = np.pi * subpart1_2_width ** 2 * subpart1_2_height

                # subpart3: right subpart
                subpart1_3_height = self.core.geometry.window_h
                subpart1_3_width = self.core.geometry.r_outer
                subpart1_3_volume = np.pi * subpart1_3_width ** 2 * subpart1_3_height - \
                    (np.pi * (self.core.geometry.window_w + self.core.geometry.core_inner_diameter / 2) ** 2 * self.core.geometry.window_h)

                # subpart4: bottom subpart
                subpart1_4_height = self.core.geometry.core_inner_diameter / 4
                subpart1_4_width = self.core.geometry.r_outer
                subpart1_4_volume = np.pi * subpart1_4_width ** 2 * subpart1_4_height

                # Calculate the volume of core part 1 by summing up subpart volumes
                core_part_1_volume = subpart1_1_volume + subpart1_2_volume + subpart1_3_volume + subpart1_4_volume
                core_parts_volumes.append(core_part_1_volume)

            # Return the total core part volume
            # return core_parts_volumes

        elif self.core.geometry.core_type == CoreType.Stacked:

            # For stacked core types, the volume is divided into different core  * parts, each of which is further
            # divided into parts to calculate the total volume of each core part.

            # core_part_2 : core part between the bottom air gap and subpart_1 of core_part_1
            core_part_1_height = self.core.geometry.window_h_bot / 2 - heights[0] / 2
            core_part_1_width = self.core.geometry.core_inner_diameter / 2
            core_part_1_volume = np.pi * core_part_1_width ** 2 * core_part_1_height
            core_parts_volumes.append(core_part_1_volume)

            # Core Part 1 Calculation
            # Core part 1 is calculated as the sum of three different parts
            # subpart_1: bottom left subpart
            subpart2_1_height = self.core.geometry.window_h_bot / 2 - heights[0] / 2
            subpart2_1_width = self.core.geometry.core_inner_diameter / 2
            subpart2_1_volume = np.pi * subpart2_1_width ** 2 * subpart2_1_height

            # subpart_2 : bottom mid subpart
            subpart2_2_height = self.core.geometry.core_inner_diameter / 4
            subpart2_2_width = self.core.geometry.r_outer
            subpart2_2_volume = np.pi * subpart2_2_width ** 2 * subpart2_2_height

            # subpart_3: bottom right subpart
            subpart2_3_height = self.core.geometry.window_h_bot
            subpart2_3_width = self.core.geometry.r_outer
            subpart2_3_volume = np.pi * (subpart2_3_width ** 2 * subpart2_3_height) - \
                np.pi * ((self.core.geometry.window_w + self.core.geometry.core_inner_diameter/2) ** 2 * self.core.geometry.window_h_bot)

            # Summing up the volumes of the parts to get the total volume of core part 1
            core_part_2_volume = subpart2_1_volume + subpart2_2_volume + subpart2_3_volume
            core_parts_volumes.append(core_part_2_volume)

            # core_part_3 : left mid core part (stacked)
            core_part_3_height = self.core.geometry.core_inner_diameter / 4
            core_part_3_width = self.core.geometry.r_inner
            core_part_3_volume = np.pi * core_part_3_width ** 2 * core_part_3_height
            core_parts_volumes.append(core_part_3_volume)

            # core_part_4: right mid core part
            core_part_4_height = self.core.geometry.core_inner_diameter / 4
            core_part_4_width = self.core.geometry.r_outer
            core_part_4_volume = np.pi * core_part_4_width ** 2 * core_part_4_height - core_part_3_volume
            core_parts_volumes.append(core_part_4_volume)

            # core_part_5
            # core_part_5 is divided into 3 parts
            # subpart_1: left top subpart
            subpart5_1_height = self.core.geometry.window_h_top - heights[1] / 2
            subpart5_1_width = self.core.geometry.core_inner_diameter / 2
            subpart5_1_volume = np.pi * subpart5_1_width ** 2 * subpart5_1_height

            # subpart_2: mid top subpart
            subpart5_2_height = self.core.geometry.core_inner_diameter / 4
            subpart5_2_width = self.core.geometry.r_outer
            subpart5_2_volume = np.pi * subpart5_2_width ** 2 * subpart5_2_height

            # subpart 3: top right subpart
            subpart5_3_height = self.core.geometry.window_h_top
            subpart5_3_width = self.core.geometry.r_outer
            subpart5_3_volume = np.pi * (subpart5_3_width ** 2 * subpart5_3_height) - \
                np.pi * ((self.core.geometry.window_w + self.core.geometry.core_inner_diameter / 2) ** 2 * self.core.geometry.window_h_top)

            # Summing up the volumes of the parts to get the total volume of core_part_5
            core_part_5_volume = subpart5_1_volume + subpart5_2_volume + subpart5_3_volume
            core_parts_volumes.append(core_part_5_volume)

        # Core Volume Consistency Check
        # Sum all the core part volumes
        total_parts_volume = sum(core_parts_volumes)

        # Calculate the whole core volume
        whole_core_volume = self.calculate_core_volume()

        # Define a margin of error
        margin_of_error = 1e-5

        # Check if the volumes are equal within the margin of error
        if not (abs(whole_core_volume - total_parts_volume) <= margin_of_error):
            error_message = (f"Sum of core parts ({total_parts_volume}) does not equal the whole core  "
                             f"volume ({whole_core_volume}) within the margin of error ({margin_of_error}).")
            raise ValueError(error_message)

        # Returning the final list of core part volumes
        return core_parts_volumes

    def calculate_core_weight(self) -> float:
        """
        Calculate the weight of the core in kg.

        This method is using the core volume from for an ideal rotation-symmetric core and the volumetric mass density from the material database.
        """
        if self.core.material.material == 'custom':
            warnings.warn("Volumetric mass density not implemented for custom cores. "
                          "Returns '0' in log-file: Core cost will also result to 0.", stacklevel=2)
            return float(0)
        else:
            return self.calculate_core_volume() * int(self.core.material.density)

    def get_wire_distances(self) -> list[list[float]]:
        """
        Return the distance (radius) of each conductor to the y-axis.

        :return: Wire distances
        :rtype: list[list[float]]
        """
        # wire_distance = []
        # for winding in self.two_d_axi.p_conductor:
        #     # 5 points are for 1 wire
        #     num_points = len(winding)
        #     num_windings = num_points // 5
        #     winding_list = []
        #     for i in range(num_windings):
        #         winding_list.append(winding[i * 5][0])
        #     wire_distance.append(winding_list)
        #
        # return wire_distance

        wire_distance = []
        for _, conductor in enumerate(self.two_d_axi.p_conductor):
            num_points = len(conductor)
            num_turns = num_points // 5
            point_increment = 5

            winding_list = []
            for i in range(num_turns):
                winding_list.append(conductor[i * point_increment][0])
            wire_distance.append(winding_list)

        return wire_distance

    def calculate_wire_lengths(self) -> list[float]:
        """Calculate the wire length of all conductors inside the magnetic component."""
        distances = self.get_wire_distances()
        lengths = []
        for winding in distances:
            lengths.append(sum([2 * np.pi * turn for turn in winding]))

        return lengths

    def calculate_wire_volumes(self) -> list[float]:
        """Calculate the wire volume of the magnetic component."""
        wire_volumes = []
        wire_lengths = self.calculate_wire_lengths()
        for index, winding in enumerate(self.windings):
            cross_section_area = 0
            if winding.conductor_type == ConductorType.RoundLitz or winding.conductor_type == ConductorType.RoundSolid:
                # For round wire it is always the same
                cross_section_area = np.pi * winding.conductor_radius ** 2
            elif winding.conductor_type == ConductorType.RectangularSolid:
                # Since the foil sizes also depends on the winding scheme, conductor_arrangement and wrap_para_type
                # the volume calculation is different.
                for ww in self.winding_windows:
                    for vww_index, vww in enumerate(ww.virtual_winding_windows):
                        winding_type = vww.winding_type
                        winding_scheme = vww.winding_scheme
                        wrap_para_type = vww.wrap_para
                        for vww_winding in vww.windings:
                            if vww_winding.winding_number == index:
                                if winding_type == WindingType.Single:
                                    if winding_scheme == WindingScheme.Full:
                                        cross_section_area = self.core.geometry.window_h * self.core.geometry.window_w
                                    elif winding_scheme == WindingScheme.FoilHorizontal:
                                        cross_section_area = self.core.geometry.window_w * winding.thickness
                                    elif winding_scheme == WindingScheme.FoilVertical:
                                        if wrap_para_type == WrapParaType.FixedThickness:
                                            cross_section_area = self.core.geometry.window_h * winding.thickness
                                        elif wrap_para_type == WrapParaType.Interpolate:
                                            cross_section_area = self.core.geometry.window_h * self.core.geometry.window_w / vww.turns[vww_index]
                                        else:
                                            raise Exception(f"Unknown wrap para type {wrap_para_type}")
                                    else:
                                        raise Exception(f"Unknown winding scheme {winding_scheme}")
                                elif winding_type == WindingType.TwoInterleaved:
                                    # Since interleaved winding type currently only
                                    # supports round conductors this can be left empty.
                                    pass
                                elif winding_type == WindingType.CenterTappedGroup:
                                    cross_section_area = self.core.geometry.window_w * winding.thickness
                                else:
                                    raise Exception(f"Unknown winding type {winding_type}")
            else:
                raise Exception(f"Unknown conductor type {winding.conductor_type}")

            wire_volumes.append(cross_section_area * wire_lengths[index])

        return wire_volumes

    def calculate_wire_weight(self) -> list[float]:
        """Calculate the weight of all wires used inside the magnetic component."""
        wire_material = ff.wire_material_database()

        wire_weight = []

        # TODO: distinguish between wire material. Only copper at the moment
        for wire_volume in self.calculate_wire_volumes():
            wire_weight.append(wire_volume * wire_material["Copper"].volumetric_mass_density)

        return wire_weight

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -
    # GetDP Interaction / Simulation / Excitation
    def excitation(self, frequency: float, amplitude_list: list, phase_deg_list: list = None, ex_type: str = 'current', plot_interpolation: bool = False, 
                   perform_saturation_pre_check: bool = True):
        """
        Run the electromagnetic simulation.

        - excitation of the electromagnetic problem
        - current, voltage or current density
        - frequency or reduced frequency

        :param plot_interpolation:
        :param frequency: Frequency
        :type frequency: float
        :param amplitude_list: Current amplitudes according to windings
        :type amplitude_list: list
        :param phase_deg_list: Current phases in degree according to the current amplitudes (according to windings)
        :type phase_deg_list: list
        :param ex_type: Excitation type. 'Current' implemented only. Future use may: 'voltage' and 'current_density'
        :type ex_type: str
        :param perform_saturation_pre_check: True to perform the saturation pre check (default)
        :type perform_saturation_pre_check: bool
        """
        # negative currents are not allowed and lead to wrong simulation results. Check for this.
        # this message appears after meshing but before simulation

        for amplitude in amplitude_list:
            if amplitude < 0:
                raise ValueError("Negative currents are not allowed. Use the phase + 180 degree to generate a negative current.")

        logger.info(f"Excitation:\n"
                    f"    Frequency: {frequency}\n"
                    f"    Current(s): {amplitude_list}\n"
                    f"    Phase(s): {phase_deg_list}")

        # -- Excitation --
        self.flag_excitation_type = ex_type  # 'current', 'current_density', 'voltage'
        if isinstance(self.core.material, ImportedComplexCoreMaterial):
            self.core.material.update_core_material_pro_file(frequency, self.file_data.electro_magnetic_folder_path, plot_interpolation=plot_interpolation)
            self.core.material.update_permittivity(frequency)

        # Has the user provided a list of phase angles?
        phase_deg_list = phase_deg_list or []
        # phase_deg_list = np.asarray(phase_deg_list)

        for num in range(len(self.windings)):

            # Imposed current
            if self.flag_excitation_type == 'current':
                if len(phase_deg_list) == 0:
                    if self.component_type == ComponentType.Inductor:
                        # Define complex current phasor as real value
                        self.current[num] = complex(amplitude_list[num], 0)
                        phase_deg_list.append(0)  # set to zero

                    else:
                        raise ValueError("Missing phases inside excitation, e.g. 'phase_deg_list = [0, 180]'. ")
                else:
                    self.phase_deg = phase_deg_list
                    # Define complex current phasor as excitation
                    self.current[num] = complex(amplitude_list[num] * np.cos(np.deg2rad(phase_deg_list[num])),
                                                amplitude_list[num] * np.sin(np.deg2rad(phase_deg_list[num])))

        # Imposed current density
        if self.flag_excitation_type == 'current_density':
            raise NotImplementedError

        # Imposed voltage
        if self.flag_excitation_type == 'voltage':
            raise NotImplementedError

        # -- Frequency --

        self.frequency = frequency  # in Hz

        # Define reduced frequency (used for homogenization technique)
        # self.red_freq = np.empty(2)
        self.red_freq = []
        for _ in range(len(self.windings)):
            self.red_freq.append([])

        if self.frequency != 0:
            self.delta = np.sqrt(2 / (2 * self.frequency * np.pi * self.windings[0].cond_sigma * mu_0))  # TODO: distinguish between material conductivities
            for num in range(len(self.windings)):
                if self.windings[num].conductor_type == ConductorType.RoundLitz:
                    self.red_freq[num] = self.windings[num].strand_radius / self.delta
                elif self.windings[num].conductor_type == ConductorType.RoundSolid:
                    self.red_freq[num] = self.windings[num].conductor_radius / self.delta
                else:
                    logger.info("Reduced Frequency does not have a physical value here")
                    logger.info(self.windings[num].conductor_type)
                    self.red_freq[num] = 1  # TODO: doesn't make sense like this -> rewrite fore conductor windings shape
        else:
            # DC case
            self.delta = 1e20  # random huge value
            for num in range(len(self.windings)):
                self.red_freq[num] = 0

        # check the core saturation ( It does not work for custom)
        if self.core.material.material != "custom" and perform_saturation_pre_check:
            self.reluctance_model_pre_check(self._saturation_threshold)

    def excitation_time_domain(self, current_list: list[list[float]], time_list: list[float], number_of_periods: int, ex_type: str = 'current',
                               plot_interpolation: bool = False, imposed_red_f=0):
        """
        Excites the electromagnetic problem in the time domain with specified current and time settings.

        :param current_list: A nested list containing current values for each time step and winding.
        :type current_list: list[list[float]]
        :param time_list: A nested list containing the corresponding time values for each current value.
        :type time_list: list[float]
        :param number_of_periods: The total number of periods within the provided time period of simulation.
        :type number_of_periods: int
        :param ex_type: Excitation type. 'current' implemented only. Future use may include 'voltage' and 'current_density'.
        :type ex_type: str
        :param plot_interpolation: If True, plot the interpolation between the provided current values.
        :type plot_interpolation: bool
        :param imposed_red_f: An optional parameter for future use.
        :type imposed_red_f: float
        """
        if any(len(sublist) != len(time_list) for sublist in current_list):
            raise ValueError("The length of at least one sublist in current_list does not match the length of time_list.")

        logger.info(f"\n---\n"
                    f"Excitation: \n"
                    f"Maximum Time(sec): {number_of_periods}\n"
                    f"Current(s): {current_list}\n"
                    f"Time(s): {time_list}\n")
        self.frequency = 1/time_list[-1]
        # -- Excitation --
        self.flag_excitation_type = ex_type  # 'current', 'current_density', 'voltage'

        if isinstance(self.core.material, ImportedComplexCoreMaterial):
            raise NotImplementedError("Time domain simulation is only valid for custom material")

        # time simulation parameters
        self.initial_time = 0  # defined 0
        self.step_time = time_list[1]  # convention!!! for fixed time steps
        self.time_period = time_list[-1]
        logger.info(f"{1/self.frequency=}")
        logger.info(f"{time_list[-1]=}")
        self.nb_steps_per_period = len(time_list)
        self.max_time = number_of_periods * (self.time_period + self.step_time)
        # current excitation
        for num in range(len(self.windings)):
            if self.flag_excitation_type == 'current':
                if self.flag_excitation_type == 'current':
                    # self.current[num] = current_list[num]
                    # self.time = time_list  # define the time list
                    self.current[num] = number_of_periods * current_list[num]  # define the current vector ( list of list)
        # Iterate over the number of periods
        for period in range(number_of_periods):
            # Iterate over the original_time_list
            for i in range(len(time_list)):
                # Calculate each time value and append it to self.time to deal with more one period
                time_value = time_list[i % len(time_list)] + period * len(time_list) * self.step_time
                self.time.append(time_value)
        # number of steps
        self.nb_steps = len(self.time)
        # Imposed current density
        if self.flag_excitation_type == 'current_density':
            raise NotImplementedError

        # Imposed voltage
        if self.flag_excitation_type == 'voltage':
            raise NotImplementedError

        # -- Frequency --

        # Define reduced frequency (used for homogenization technique)
        # self.red_freq = np.empty(2)
        self.red_freq = []
        for _ in range(len(self.windings)):
            self.red_freq.append([])

        if self.frequency != 0:
            self.delta = np.sqrt(2 / (2 * self.frequency * np.pi * self.windings[0].cond_sigma * mu_0))  # TODO: distinguish between material conductivities
            for num in range(len(self.windings)):
                if self.windings[num].conductor_type == ConductorType.RoundLitz:
                    self.red_freq[num] = self.windings[num].strand_radius / self.delta
                elif self.windings[num].conductor_type == ConductorType.RoundSolid:
                    self.red_freq[num] = self.windings[num].conductor_radius / self.delta
                else:
                    logger.info("Reduced Frequency does not have a physical value here")
                    logger.info(self.windings[num].conductor_type)
                    self.red_freq[num] = 1  # TODO: doesn't make sense like this -> rewrite fore conductor windings shape
        else:
            # DC case
            self.delta = 1e20  # random huge value
            for num in range(len(self.windings)):
                self.red_freq[num] = 0

    def excitation_electrostatic(self, voltage: list[list[float]] = None, core_voltage: float = None, charge: list[list[float]] = None,
                                 ground_outer_boundary: bool = False, plot_interpolation: bool = False):
        """
        Run the electrostatic simulation.

        - Excitation of the electrostatic problem using voltage applied for each turn as [[V_winding_1_turn_1, V_winding_1_turn_2], [V_winding_2_turn_1,
         V_winding_2_turn_2],....] or charge applied to each turn as [[Q_winding_1_turn_1, Q_winding_1_turn_2], [Q_winding_2_turn_1, Q_winding_2_turn_2],....].

        :param voltage: Values to apply to each turn in each winding as voltages. Example: [[V_winding_1_turn_1, V_winding_2_turn_2], [V_winding_2_turn_1,
         V_winding2_turn_42]]
        :type voltage: list[list[float]]
        :param charge: Values to apply to each turn in each winding as charges. Example: [[Q_winding_1_turn_1, Q_winding_1_turn_2],
         [Q_winding_2_turn_1, Q_winding_2_turn_2]]
        :type charge: list[list[float]]
        :param core_voltage: excite the core with a voltage
        :type core_voltage: float
        :param ground_outer_boundary: If True, ground the outer boundary. Defaults to False.
        :type ground_outer_boundary: bool
        :param plot_interpolation: If True, plot the interpolation between the provided values for the material.
        :type plot_interpolation: bool
        """
        # prevent ground the core and induce a voltage to it in the same time
        # if ground_core and core_voltage is not None:
        #     raise ValueError("Cannot use 'ground_core=True' and 'core_potential' at the same time. Choose one.")

        # Validate input
        if voltage is None and charge is None:
            raise ValueError("Either 'voltage_list' or 'charge_list' must be provided.")

        if voltage is not None and charge is not None:
            raise ValueError("Only one of 'voltage_list' or 'charge_list' should be provided, not both.")

        # Determine excitation type and values
        if voltage is not None:
            excitation_type = 'voltage'
            value_list = voltage
        else:
            excitation_type = 'charge'
            value_list = charge

        # Validate that value_list contains nested lists with the correct number of turns
        if not isinstance(value_list, list) or not all(isinstance(inner_list, list) for inner_list in value_list):
            raise ValueError(
                f"{excitation_type.capitalize()} list should be a list of lists, where each inner list represents values for each turn in a winding.")

        # Check that no negative voltages are provided if using voltage excitation
        # if excitation_type == 'voltage':
        #     for winding_voltages in value_list:
        #         for voltage in winding_voltages:
        #             if voltage < 0:
        #                 raise ValueError("Negative voltages are not allowed in this setup. Please adjust the excitation accordingly.")

        # Print excitation details
        logger.info(f"\n---\n"
                    f"Excitation: \n"
                    f"{excitation_type.capitalize()} Excitation\n"
                    f"Value(s): {value_list}\n")

        # Set the excitation type (voltage or charge)
        self.flag_excitation_type = excitation_type

        # Apply the excitation to each turn in each winding
        num_windings = len(self.windings)

        if excitation_type == 'charge':
            self.voltage = None
            # Initialize charges with zero values
            self.charge = [[0.0] * len(turns) for turns in value_list]
            for winding_index in range(num_windings):
                for turn_index in range(len(value_list[winding_index])):
                    # Assign charge value to each turn in each winding
                    self.charge[winding_index][turn_index] = value_list[winding_index][turn_index]
        else:
            self.charge = None
            # Initialize voltages with zero values
            self.voltage = [[0.0] * len(turns) for turns in value_list]
            for winding_index in range(num_windings):
                for turn_index in range(len(value_list[winding_index])):
                    # Assign voltage value to each turn in each winding
                    self.voltage[winding_index][turn_index] = value_list[winding_index][turn_index]

        # assign a voltage to the core
        # self.v_core = core_voltage if core_voltage else None
        self.v_core = core_voltage if core_voltage is not None else None

        # Set grounding conditions for core and outer boundary
        # self.v_ground_core = 0 if ground_core else None
        self.v_ground_out_boundary = 0 if ground_outer_boundary else None

        # Set reduced frequency as 0 for DC-like electrostatic setup
        self.red_freq = [0 for _ in range(num_windings)]

        logger.info("Electrostatic problem set up for excitation.")

    def _run_getdp_subclient(self, command: str) -> None:
        """Run GetDP, logging and checking its status when no ONELAB server is attached."""
        if getattr(self.onelab_client, "socket", None) is None:
            with open(self.file_data.getdp_log, "w", encoding="utf-8") as getdp_log:
                getdp_log.write(f"PID: {os.getpid()}\n")
                getdp_log.write(f"Working directory: {self.file_data.working_directory}\n")
                getdp_log.write(f"Command: {command}\n\n")
                getdp_log.flush()
                completed_process = subprocess.run(
                    command,
                    shell=True,
                    cwd=self.file_data.working_directory,
                    stdout=getdp_log,
                    stderr=subprocess.STDOUT,
                    text=True,
                    check=False,
                )
            if completed_process.returncode != 0:
                with open(self.file_data.getdp_log, "r", encoding="utf-8") as getdp_log:
                    output_tail = "".join(getdp_log.readlines()[-40:])
                raise RuntimeError(
                    f"GetDP failed with exit code {completed_process.returncode} in "
                    f"{self.file_data.working_directory}. See {self.file_data.getdp_log}.\n{output_tail}")
            return

        client_command = command
        if self.verbosity == Verbosity.ToFile:
            client_command += " > " + self.file_data.getdp_log
        self.onelab_client.runSubClient("myGetDP", client_command)

    def simulate(self):
        """Initialize the onelab client. Provides the GetDP based solver with the created mesh file."""
        logger.info("Initialize ONELAB API")
        logger.info("Run Simulation")
        if not self.simulation_type == SimulationType.ElectroStatic:
            self.log_material_properties()

        # -- Simulation --
        # create a new onelab client

        # Initial Clearing of gmsh data
        gmsh.clear()

        # fix 2026-11-14:
        # Keep solver arguments short: older GetDP builds use a 256-byte buffer
        # for .pre/.res filenames. Resolve paths relative to the execution cwd
        # before changing directory, including when FileData contains relative paths.
        solver_directory = os.path.relpath(self.file_data.electro_magnetic_folder_path, self.file_data.working_directory)
        solver_freq = os.path.join(solver_directory, "ind_axi_python_controlled.pro")
        solver_time = os.path.join(solver_directory, "ind_axi_python_controlled_time.pro")
        solver_electrostatic = os.path.join(solver_directory, "ind_axi_python_controlled_electrostatic.pro")

        # old, absolute filepath version:
        # solver_freq = os.path.join(self.file_data.electro_magnetic_folder_path, "ind_axi_python_controlled.pro")
        # solver_time = os.path.join(self.file_data.electro_magnetic_folder_path, "ind_axi_python_controlled_time.pro")
        # solver_electrostatic = os.path.join(self.file_data.electro_magnetic_folder_path, "ind_axi_python_controlled_electrostatic.pro")

        os.chdir(self.file_data.working_directory)

        if self.verbosity == Verbosity.Silent:
            verbose = "-verbose 1"
        else:
            verbose = "-verbose 5"

        to_file_str = ""
        if self.verbosity == Verbosity.ToFile:
            to_file_str = " > " + self.file_data.getdp_log

        # Run GetDP directly in worker processes, or through ONELAB when connected.
        getdp_filepath = os.path.join(self.file_data.onelab_folder_path, "getdp")
        if self.simulation_type == SimulationType.FreqDomain:
            if self.visualization_mode == VisualizationMode.Stream:
                # It opens gmsh and runs live
                # 1) Start GUI
                if not gmsh.isInitialized():
                    gmsh.initialize()
                if '-nopopup' not in sys.argv:
                    gmsh.fltk.initialize()
                gmsh.onelab.run("myGetDP", getdp_filepath + " " + solver_freq + " -msh " + self.file_data.e_m_mesh_file + \
                                " -solve Analysis -v2" + verbose + to_file_str)
                gmsh.fltk.run()
            elif self.visualization_mode == VisualizationMode.Post:
                gmsh.onelab.run("myGetDP", getdp_filepath + " " + solver_freq + " -msh " + self.file_data.e_m_mesh_file + \
                                " -solve Analysis -v2" + verbose + to_file_str)
                gmsh.fltk.run()
            else:
                self._run_getdp_subclient(getdp_filepath + " " + solver_freq + " -msh " + \
                                          self.file_data.e_m_mesh_file + " -solve Analysis -v2" + " " + verbose)
        if self.simulation_type == SimulationType.TimeDomain:
            if self.visualization_mode == VisualizationMode.Stream:
                # 1) Start GUI
                if not gmsh.isInitialized():
                    gmsh.initialize()
                if '-nopopup' not in sys.argv:
                    gmsh.fltk.initialize()
                gmsh.onelab.run("myGetDP", getdp_filepath + " " + solver_time + " -msh " + self.file_data.e_m_mesh_file + \
                                " -solve Analysis -pos Map_local  " + verbose + to_file_str)
                gmsh.fltk.run()
            else:
                # the two commands work but some changes should be done in fields_time.pro
                self._run_getdp_subclient(getdp_filepath + " " + solver_time + " -msh " + self.file_data.e_m_mesh_file + \
                                          " -solve Analysis -pos Map_local " + verbose)
        if self.simulation_type == SimulationType.ElectroStatic:
            if self.visualization_mode == VisualizationMode.Stream:
                if not gmsh.isInitialized():
                    gmsh.initialize()
                if '-nopopup' not in sys.argv:
                    gmsh.fltk.initialize()
                gmsh.onelab.run("myGetDP", getdp_filepath + " " + solver_electrostatic + " -msh " + \
                                self.file_data.e_m_mesh_file + " -solve EleSta_v -pos Get_global" + verbose + to_file_str)
                gmsh.fltk.run()
            elif self.visualization_mode == VisualizationMode.Post:
                gmsh.onelab.run("myGetDP", getdp_filepath + " " + solver_electrostatic + " -msh " + \
                                self.file_data.e_m_mesh_file + " -solve EleSta_v -v2" + verbose + to_file_str)
                gmsh.fltk.run()
            else:
                self._run_getdp_subclient(getdp_filepath + " " + solver_electrostatic + " -msh " + \
                                          self.file_data.e_m_mesh_file + " -solve EleSta_v -v2" + verbose)

    def write_simulation_parameters_to_pro_files(self):
        """
        Interaction between python and Prolog files.

        Writes the simulation parameters to .pro-files

        Parameter.pro: includes material properties, currents, phases, ...
        postquantities.pro: includes directions to store the raw results from the FEM simulation
        """
        # All shared control variables and parameters are passed to a temporary Prolog file
        logger.info("Write simulation parameters to .pro files (file communication).")

        # Write initialization parameters for simulation in 'Parameter.pro' file
        if self.simulation_type == SimulationType.ElectroStatic:
            self.write_electro_static_parameter_pro()
        else:
            self.write_electro_magnetic_parameter_pro()

        # Write postprocessing parameters in 'postquantities.pro' file
        self.write_electro_magnetic_post_pro()

    def overwrite_conductors_with_air(self, physical_surfaces_to_overwrite: list):
        """
        EXPERIMENTAL. Overwrite conductors with air. Danger. Use with care.

        :param physical_surfaces_to_overwrite: List of physical surfaces to overwrite
        :type physical_surfaces_to_overwrite: list
        """
        if True:
            with open(os.path.join(os.path.join(self.file_data.e_m_mesh_file)), "r") as mesh_file:
                mesh_data = mesh_file.read()

            for ps in physical_surfaces_to_overwrite:
                # mesh_data = mesh_data.replace(f'1 {ps} 4', f'1 {ps+1000000} 4')
                mesh_data = mesh_data.replace(f'1 {ps} 4', f'1 {ps + 1000000} 4')

            with open(os.path.join(os.path.join(self.file_data.e_m_mesh_file)), "w") as mesh_file:
                mesh_file.write(mesh_data)

    def overwrite_air_conductors_with_conductors(self, physical_surfaces_to_overwrite: list):
        """
        Overwrite conductors made of air with real conductors. Experimental. Danger, use with care.

        :param physical_surfaces_to_overwrite: List of physical surfaces to overwrite
        :type physical_surfaces_to_overwrite: list
        """
        if True:
            with open(os.path.join(os.path.join(self.file_data.e_m_mesh_file)), "r") as mesh_file:
                mesh_data = mesh_file.read()

            for ps in physical_surfaces_to_overwrite:
                mesh_data = mesh_data.replace(f'1 {ps} 4', f'1 {ps - 1000000} 4')

            with open(os.path.join(os.path.join(self.file_data.e_m_mesh_file)), "w") as mesh_file:
                mesh_file.write(mesh_data)

    def single_simulation_with_current_offset(self, freq: float, current: list[float], current_offset: float,
                                              initial_mag_curve: pd.DataFrame, phi_deg: list[float] = None,
                                              plot_interpolation: bool = False, show_fem_simulation_results: bool = True,
                                              benchmark: bool = False) -> tuple[float, float]:
        """
        Start a _single_ electromagnetic ONELAB simulation with current offset.

        Therefor the h-offset is calculated in a first simulation to load the complex permeability.

        :param freq: frequency to simulate
        :type  freq: float
        :param current: List of current measured points within a period (average value has to be 0)
        :type  current: list[float]
        :param current_offset: current offset
        :type  current_offset: float
        :param initial_mag_curve: Initial magnetization curve
        :type  initial_mag_curve: pd.DataFrame
        :param phi_deg: phase angle in degree of current measured points
        :type phi_deg: list[float]
        :param plot_interpolation: If True, plots interpolation of data. (Not used in sub-methods)
        :type plot_interpolation: bool
        :param show_fem_simulation_results: Set to True to show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        :return: Dynamic inductance and static inductance
        :rtype:  tuple[float, float]
        """
        # Variable declaration
        h_offset = 0
        h_offset_max = 0

        # Create the model (ASA: Later to check condition, if this is necessary)
        self.create_model(freq=freq, pre_visualize_geometry=show_fem_simulation_results, save_png=False)

        # First calculation without offet
        self.core.material.calculate_without_h_offset()

        # Check if current offset is set to 0
        if current_offset == 0:
            self.single_simulation(freq, current, phi_deg, plot_interpolation, show_fem_simulation_results, benchmark)
            return

        # Due to symetry set current offset as absolute value (positive)
        current_offset = abs(current_offset)

        current_offset_list = [current_offset]
        # Calculate with low frequency (1 Hz) to get the b-offset
        self.single_simulation(1, current_offset_list, show_fem_simulation_results=show_fem_simulation_results)
        result_data_file = os.path.join(self.file_data.results_folder_path, "log_electro_magnetic.json")

        if os.path.exists(result_data_file):
            with open(result_data_file, 'r', encoding='utf-8') as file_handler:
                result_data = json.load(file_handler)
        else:
            raise ValueError(f"Result data file  {result_data_file} is not created!")

        # Get static inductance
        static_inductance = float(result_data["single_sweeps"][0]["winding1"]["flux_over_current"][0])

        # Calculate the b-Field from json data
        core_inner_diameter = result_data["simulation_settings"]["core"]["core_inner_diameter"]
        b_field = (result_data["single_sweeps"][0]["winding1"]["flux"][0]) / core_inner_diameter
        # Calculate h_offset from  initial magnetization curve
        b_lower_line = initial_mag_curve[initial_mag_curve["b"] <= b_field].iloc[-1]
        b_upper_line = initial_mag_curve[initial_mag_curve["b"] >= b_field].iloc[0]
        # Interplolate h-offset within initial magnetization curve between 2 measured points (if necessary)
        if b_lower_line["b"] == b_upper_line["b"]:
            required_h_offset = b_lower_line["h"]
        else:
            required_h_offset = (b_lower_line["h"] + (b_upper_line["h"] - b_lower_line["h"]) * (
                                 b_field - b_lower_line["b"]) / (b_upper_line["b"] - b_lower_line["b"]))

        # Set h-offset for calculation
        self.core.material.calculate_with_h_offset(required_h_offset)
        # Perform simulation with h-offset
        self.single_simulation(freq, current, phi_deg, plot_interpolation, show_fem_simulation_results, benchmark)

        if os.path.exists(result_data_file):
            with open(result_data_file, 'r', encoding='utf-8') as file_handler:
                result_data = json.load(file_handler)
        else:
            raise ValueError(f"Result data file  {result_data_file} is not created!")
        # Get dynamic inductance value
        dynamic_inductance = float(result_data["single_sweeps"][0]["winding1"]["flux_over_current"][0])
        # Reset h-Offset calculation
        self.core.material.calculate_without_h_offset()

        return dynamic_inductance, static_inductance

    def single_simulation(self, freq: float, current: list[float], phi_deg: list[float] = None,
                          plot_interpolation: bool = False, show_fem_simulation_results: bool = True,
                          benchmark: bool = False):
        """
        Start a _single_ electromagnetic ONELAB simulation.

        :param plot_interpolation:
        :param freq: frequency to simulate
        :type freq: float
        :param current: current to simulate
        :param phi_deg: phase angle in degree
        :type phi_deg: list[float]
        :param show_fem_simulation_results: Set to True to show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        """
        # negative currents are not allowed and lead to wrong simulation results. Check for this.
        # this message appears before meshing and before simulation
        # there is another ValueError rising inside excitation()-method for safety (but after meshing).
        if not isinstance(current, list):
            raise Exception("The current must be given in a list.")
        for current_value in current:
            if current_value < 0:
                raise ValueError("Negative currents are not allowed. Use the phase + 180 degree to generate a negative current.")

        phi_deg = phi_deg or []
        if benchmark:
            start_time = time.time()
            self.mesh.generate_electro_magnetic_mesh()
            generate_electro_magnetic_mesh_time = time.time() - start_time

            start_time = time.time()
            self.excitation(frequency=freq, amplitude_list=current, phase_deg_list=phi_deg, plot_interpolation=plot_interpolation)  # frequency and current
            self.check_create_empty_material_log()
            self.write_simulation_parameters_to_pro_files()
            self.generate_load_litz_approximation_parameters()

            prepare_simulation_time = time.time() - start_time

            start_time = time.time()
            self.simulate()
            real_simulation_time = time.time() - start_time

            start_time = time.time()
            self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped
            self.log_reluctance_and_inductance()
            logging_time = time.time() - start_time
            if self.visualization_mode == VisualizationMode.Final:
                if show_fem_simulation_results:
                    self.visualize()

            return generate_electro_magnetic_mesh_time, prepare_simulation_time, real_simulation_time, logging_time
        else:
            self.mesh.generate_electro_magnetic_mesh()
            self.excitation(frequency=freq, amplitude_list=current, phase_deg_list=phi_deg, plot_interpolation=plot_interpolation)  # frequency and current
            self.check_create_empty_material_log()
            self.write_simulation_parameters_to_pro_files()
            self.generate_load_litz_approximation_parameters()
            self.simulate()
            self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped
            self.log_reluctance_and_inductance()
            if self.visualization_mode == VisualizationMode.Final:
                if show_fem_simulation_results:
                    self.visualize()
        logger.info(f"The electromagnetic results are stored here: {self.file_data.e_m_results_log_path}")

    def time_domain_simulation(self, current_period_vec: list[list[float]], time_period_vec: list[float], number_of_periods: int,
                               plot_interpolation: bool = False, show_fem_simulation_results: bool = True,
                               show_rolling_average: bool = True, rolling_avg_window_size: int = 5, benchmark: bool = False):
        """
        Start a time_domain  electromagnetic ONELAB simulation.

        :param plot_interpolation: Plot interpolation for the used material between the given data from the material database
        :type plot_interpolation: bool
        :param current_period_vec: current to simulate in a vector for all windings.
        :type current_period_vec: list[list[float]]
        :param time_period_vec: time list
        :type time_period_vec: list[float]
        :param number_of_periods: periods (1, 2, 3,...)
        :type number_of_periods: int
        :param show_fem_simulation_results: Set to True to show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param show_rolling_average: set to True to show the dynamic average
        :type show_rolling_average: bool
        :param rolling_avg_window_size: how many data points used in each calculation of the average
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        """
        self.check_create_empty_material_log()

        if benchmark:
            start_time = time.time()
            self.mesh.generate_electro_magnetic_mesh()
            generate_electro_magnetic_mesh_time = time.time() - start_time

            start_time = time.time()
            self.excitation_time_domain(current_list=current_period_vec, time_list=time_period_vec,
                                        number_of_periods=number_of_periods, plot_interpolation=plot_interpolation)

            self.write_simulation_parameters_to_pro_files()
            self.generate_load_litz_approximation_parameters()

            prepare_simulation_time = time.time() - start_time

            start_time = time.time()
            self.simulate()
            real_simulation_time = time.time() - start_time

            start_time = time.time()
            logging_time = time.time() - start_time
            self.calculate_average_files()
            self.calculate_and_write_time_domain_log()  # TODO: reuse center tapped
            if show_fem_simulation_results:
                if self.visualization_mode == VisualizationMode.Final:
                    self.visualize()
                elif self.visualization_mode == VisualizationMode.Post:
                    self.live_visualization_2d()
            if show_rolling_average:
                self.get_rolling_average(window_size=rolling_avg_window_size)

            return generate_electro_magnetic_mesh_time, prepare_simulation_time, real_simulation_time, logging_time
        else:
            self.mesh.generate_electro_magnetic_mesh()
            self.excitation_time_domain(current_list=current_period_vec, time_list=time_period_vec,
                                        number_of_periods=number_of_periods, plot_interpolation=plot_interpolation)
            self.write_simulation_parameters_to_pro_files()
            self.generate_load_litz_approximation_parameters()
            self.simulate()
            self.calculate_average_files()
            self.calculate_and_write_time_domain_log()  # TODO: reuse center tapped

            if show_fem_simulation_results:
                if self.visualization_mode == VisualizationMode.Final:
                    self.visualize()
                elif self.visualization_mode == VisualizationMode.Post:
                    self.live_visualization_2d()
            if show_rolling_average:
                self.get_rolling_average(window_size=rolling_avg_window_size)

    def electrostatic_simulation(self, voltage: list[list[float]] = None, charge: list[list[float]] = None, core_voltage: float = None,
                                 ground_outer_boundary: bool = False, plot_interpolation: bool = False,
                                 show_fem_simulation_results: bool = True, benchmark: bool = False, save_to_excel_file: bool = False):
        """
        Start an electrostatic ONELAB simulation.

        :param voltage: Voltage is a list of list, indicating a voltage of each turn in every winding.
        :type voltage: list[list[float]].
        :param charge: Charge is a list of list, indicating a voltage of each turn in every winding.
        :type charge: list[list[float]].
        :param core_voltage: assign a voltage to the core
        :type core_voltage: float
        :param ground_outer_boundary: default to false
        :type ground_outer_boundary: bool
        :param plot_interpolation: Plot interpolation for the used material between the given data from the material database
        :type plot_interpolation: bool
        :param show_fem_simulation_results: Set to True to show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        :param save_to_excel_file: Save the log to excel file.
        :type save_to_excel_file: bool
        """
        # Check if the voltage list is valid
        # Check if the voltage or charge is provided as a single list
        if isinstance(voltage, list) and all(isinstance(v, (int, float)) for v in voltage):
            raise ValueError("The 'voltage' parameter should be a list of lists, with each inner list representing voltages for each turn in a winding.")

        if isinstance(charge, list) and all(isinstance(q, (int, float)) for q in charge):
            raise ValueError("The 'charge' parameter should be a list of lists, with each inner list representing charges for each turn in a winding.")

        if benchmark:
            start_time = time.time()
            self.mesh.generate_electro_magnetic_mesh()
            generate_electro_magnetic_mesh_time = time.time() - start_time

            start_time = time.time()
            self.excitation_electrostatic(voltage=voltage, charge=charge, core_voltage=core_voltage,
                                          ground_outer_boundary=ground_outer_boundary, plot_interpolation=plot_interpolation)
            self.check_create_empty_material_log()
            self.write_simulation_parameters_to_pro_files()
            prepare_simulation_time = time.time() - start_time

            start_time = time.time()
            self.simulate()
            real_simulation_time = time.time() - start_time

            start_time = time.time()
            self.calculate_and_write_electrostatic_log()
            # Convert the log JSON file to Excel
            if save_to_excel_file:
                json_file_path = self.file_data.electrostatic_results_log_path
                output_excel_path = os.path.splitext(json_file_path)[0] + ".xlsx"
                ff.json_to_excel(json_file_path, output_excel_path)
                logger.info(f"Data has been successfully written to {output_excel_path}")
            logging_time = time.time() - start_time
            if self.visualization_mode == VisualizationMode.Final:
                if show_fem_simulation_results:
                    self.visualize()

            return generate_electro_magnetic_mesh_time, prepare_simulation_time, real_simulation_time, logging_time
        else:
            self.mesh.generate_electro_magnetic_mesh()
            self.excitation_electrostatic(voltage=voltage, charge=charge, core_voltage=core_voltage,
                                          ground_outer_boundary=ground_outer_boundary, plot_interpolation=plot_interpolation)
            self.write_simulation_parameters_to_pro_files()
            self.simulate()
            self.calculate_and_write_electrostatic_log()
            # Convert the log JSON file to Excel
            if save_to_excel_file:
                json_file_path = self.file_data.electrostatic_results_log_path
                output_excel_path = os.path.splitext(json_file_path)[0] + ".xlsx"
                ff.json_to_excel(json_file_path, output_excel_path)
                logger.info(f"Data has been successfully written to {output_excel_path}")

            if self.visualization_mode == VisualizationMode.Final:
                if show_fem_simulation_results:
                    self.visualize()

        logger.info(f"The electrostatic results are stored here: {self.file_data.electrostatic_results_log_path}")

    def excitation_sweep(self, frequency_list: list, current_list_list: list, phi_deg_list_list: list, show_last_fem_simulation: bool = False,
                         excitation_meshing_type: ExcitationMeshingType = None, skin_mesh_factor: float = 0.5, visualize_before: bool = False,
                         save_png: bool = False, color_scheme: dict = ff.colors_femmt_default, colors_geometry: dict = ff.colors_geometry_femmt_default,
                         inductance_dict: dict = None, core_hyst_loss: list[float] | np.ndarray = None, perform_saturation_pre_check: bool = True
                         ) -> None:
        """
        Perform a sweep simulation for frequency-current pairs.

        Both values can be passed in lists of the same length. The mesh is only created ones (fast sweep)!

        :Example Code for Inductor:

        >>> import femmt as fmt
        >>> fs_list = [0, 10000, 30000, 60000, 100000, 150000]
        >>> amplitude_list_list = [[10], [2], [1], [0.5], [0.2], [0.1]]
        >>> phase_list_list = [[0], [10], [20], [30], [40], [50]]
        >>> geo.excitation_sweep(frequency_list=fs_list, current_list_list=amplitude_list_list,
        >>>     phi_deg_list_list=phase_list_list)

        :Example Code for Transformer with 2 windings:

        >>> import femmt as fmt
        >>> fs_list = [0, 10000, 30000, 60000, 100000, 150000]
        >>> amplitude_list_list = [[10, 2], [2, 1], [1, 0.5], [0.5, 0.25], [0.2, 0.1], [0.1, 0.05]]
        >>> phase_list_list = [[0, 170], [10, 180], [20, 190], [30, 200], [40, 210], [50, 220]]
        >>> geo.excitation_sweep(frequency_list=fs_list, current_list_list=amplitude_list_list,
        >>>     phi_deg_list_list=phase_list_list)

        :param frequency_list: Frequency in a list
        :type frequency_list: list
        :param current_list_list: current amplitude, must be a list in a list, see example!
        :type current_list_list: list
        :param phi_deg_list_list: phase in degree, must be a list in a list, see example!
        :type phi_deg_list_list: list
        :param show_last_fem_simulation: shows last simulation in gmsh if set to True
        :type show_last_fem_simulation: bool
        :param visualize_before: show generated mesh before the simulation is run
        :type visualize_before: bool
        :param color_scheme: colorfile (definition for red, green, blue, ...)
        :type color_scheme: dict
        :param colors_geometry: definition for e.g. core is gray, winding is orange, ...
        :type colors_geometry: dict
        :param save_png: True to save a .png
        :type save_png: bool
        :param inductance_dict: result dictionary from get_inductances()-function
        :type inductance_dict: dict
        :param core_hyst_loss: list with hysteresis list. If given, the hysteresis losses in this function be overwritten in the result log.
        :type core_hyst_loss: list
        :param excitation_meshing_type: MeshOnlyLowestFrequency / MeshOnlyHighestFrequency / MeshEachFrequency
        :type excitation_meshing_type: ExcitationMeshingType
        :param skin_mesh_factor: Define the fineness of the mesh
        :type skin_mesh_factor: float
        :param perform_saturation_pre_check: True to perform the saturation pre check (default)
        :type perform_saturation_pre_check: bool
        """
        # negative currents are not allowed and lead to wrong simulation results. Check for this.
        # this message appears before meshing and before simulation
        # there is another ValueError rising inside excitation()-method for safety (but after meshing).
        for current_list in current_list_list:
            for current in current_list:
                if current < 0:
                    raise ValueError("Negative currents are not allowed. Use the phase + 180 degree to generate a negative current.")

        # frequencies = frequencies or []
        # currents = currents or []
        # phi = phi or []
        if show_last_fem_simulation:
            self.plot_fields = "standard"
        else:
            self.plot_fields = False

        self.check_create_empty_material_log()

        # If one conductor is solid and no meshing type is given then change the meshing type to MeshEachFrequency
        # In case of litz wire, only the lowest frequency is meshed (frequency indecent due to litz-approximation)
        if excitation_meshing_type is None:
            for winding in self.windings:
                if winding.conductor_type == ConductorType.RoundSolid:
                    excitation_meshing_type = ExcitationMeshingType.MeshEachFrequency
                    break
                if winding.conductor_type == ConductorType.RoundLitz:
                    excitation_meshing_type = ExcitationMeshingType.MeshOnlyLowestFrequency

        if excitation_meshing_type == ExcitationMeshingType.MeshEachFrequency:
            for count_frequency, _ in enumerate(frequency_list):
                self.high_level_geo_gen(frequency=frequency_list[count_frequency], skin_mesh_factor=skin_mesh_factor)
                self.mesh.generate_hybrid_mesh(color_scheme, colors_geometry, visualize_before=visualize_before, save_png=save_png)
                self.mesh.generate_electro_magnetic_mesh()

                self.excitation(frequency=frequency_list[count_frequency], amplitude_list=current_list_list[count_frequency],
                                phase_deg_list=phi_deg_list_list[count_frequency], perform_saturation_pre_check=perform_saturation_pre_check)
                self.write_simulation_parameters_to_pro_files()
                self.generate_load_litz_approximation_parameters()
                self.simulate()
        else:
            if excitation_meshing_type == ExcitationMeshingType.MeshOnlyHighestFrequency:
                self.high_level_geo_gen(frequency=max(frequency_list), skin_mesh_factor=skin_mesh_factor)
            elif excitation_meshing_type == ExcitationMeshingType.MeshOnlyLowestFrequency:
                self.high_level_geo_gen(frequency=min(frequency_list), skin_mesh_factor=skin_mesh_factor)
            else:
                raise Exception(f"Unknown excitation meshing type {excitation_meshing_type}")
            self.mesh.generate_hybrid_mesh(color_scheme, colors_geometry, visualize_before=visualize_before, save_png=save_png)
            self.mesh.generate_electro_magnetic_mesh()

            for count_frequency, _ in enumerate(range(0, len(frequency_list))):
                self.excitation(frequency=frequency_list[count_frequency], amplitude_list=current_list_list[count_frequency],
                                phase_deg_list=phi_deg_list_list[count_frequency], perform_saturation_pre_check=perform_saturation_pre_check)
                self.write_simulation_parameters_to_pro_files()
                self.generate_load_litz_approximation_parameters()
                self.simulate()
                # self.visualize()
        self.write_and_calculate_common_log(inductance_dict=inductance_dict)
        self.calculate_and_write_freq_domain_log(number_frequency_simulations=len(frequency_list), current_amplitude_list=current_list_list,
                                                 frequencies=frequency_list, phase_deg_list=phi_deg_list_list, core_hyst_losses=core_hyst_loss,
                                                 inductance_dict=inductance_dict)
        self.log_reluctance_and_inductance()
        if show_last_fem_simulation:
            self.write_simulation_parameters_to_pro_files()
            self.visualize()
        logger.info(f"The electromagnetic results are stored here: {self.file_data.e_m_results_log_path}")

    def component_study(self, time_current_vectors: list[list[list[float]]], fft_filter_value_factor: float = 0.01):
        """
        Full study for the component: inductance values and losses.

        :param time_current_vectors: ....
        :type time_current_vectors: list[list[list[float]]]
        :param fft_filter_value_factor: Factor to filter frequencies from the fft. E.g. 0.01 [default] removes all
            amplitudes below 1 % of the maximum amplitude from the result-frequency list
        :type fft_filter_value_factor: float

        """
        # winding losses
        frequency_current_phase_deg_list = []

        # collect simulation input parameters from time_current_vectors
        hyst_loss_amplitudes = []
        hyst_loss_phases_deg = []
        hyst_frequency = 1 / (time_current_vectors[0][0][-1])
        for time_current_vector in time_current_vectors:
            # collect winding losses simulation input parameters
            [frequency_list, amplitude, phi_rad] = ff.fft(time_current_vector, mode='time', filter_value_factor=fft_filter_value_factor)
            phi_deg = np.rad2deg(phi_rad)
            frequency_current_phase_deg_list.append([frequency_list, amplitude, phi_deg])

            # collect hysteresis loss simulation input parameters
            hyst_loss_amplitudes.append(fr.max_value_from_value_vec(time_current_vector[1])[0])
            hyst_loss_phases_deg.append(fr.phases_deg_from_time_current(time_current_vector[0], time_current_vector[1])[0])

        # check if all frequency vectors include the same frequencies
        for count in range(len(frequency_current_phase_deg_list) - 1):
            if not np.array_equal(frequency_current_phase_deg_list[count][0], frequency_current_phase_deg_list[count + 1][0]):
                raise ValueError("Frequency vectors for different currents are not the same!")

        # transfer format from fft()-output to excitation_sweep()-input
        current_list_list = []
        phi_deg_list_list = []
        for count_frequency, _ in enumerate(frequency_list):
            currents_single_frequency = []
            phi_deg_single_frequency = []
            for count_current, _ in enumerate(time_current_vectors):
                currents_single_frequency.append(frequency_current_phase_deg_list[count_current][1][count_frequency])
                phi_deg_single_frequency.append(frequency_current_phase_deg_list[count_current][2][count_frequency])
            current_list_list.append(currents_single_frequency)
            phi_deg_list_list.append(phi_deg_single_frequency)

        # get the inductance
        inductance_dict = self.get_inductances(I0=1, op_frequency=hyst_frequency, skin_mesh_factor=1)

        # calculate hysteresis losses
        # use a single simulation
        self.generate_load_litz_approximation_parameters()
        self.excitation(frequency=hyst_frequency, amplitude_list=hyst_loss_amplitudes,
                        phase_deg_list=hyst_loss_phases_deg, plot_interpolation=False)  # frequency and current
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped
        # [p_hyst] = self.load_result(res_name="p_hyst")

        # read the log of the transformer losses
        log = self.read_log()

        # find out the number of core parts, init core part losses with zeros
        number_of_core_parts = len(log["single_sweeps"][0]['core_parts'])
        p_hyst_core_parts = np.zeros(number_of_core_parts)

        for core_part in range(1, number_of_core_parts + 1):
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss
        # Now, p_hyst_core_parts includes the full transformer losses.

        # calculate the winding losses
        self.excitation_sweep(frequency_list, current_list_list, phi_deg_list_list, inductance_dict=inductance_dict, core_hyst_loss=p_hyst_core_parts)

    def stacked_core_study_excitation(self, time_current_vectors: list[list[list[float]]], transfer_ratio_n: float,
                                      plot_waveforms: bool = False, fft_filter_value_factor: float = 0.01) -> dict:
        """
        Generate the current waveforms needed for the stacked_core_study().

        Note the counting arrow system from the documentation to define the time_current_vectors.
        The transfer_ratio_n is used to neglect the transformer loss part when the hysteresis loss part of the inductor is calculated.

        :param time_current_vectors: time-current vectors for primary and secondary, e.g. [[time, current_prim], [time, current_sec]]
        :type time_current_vectors: list[list[list[float]]]
        :param plot_waveforms: True to watch the pre-calculated waveforms
        :type plot_waveforms: bool
        :param fft_filter_value_factor: Factor to filter frequencies from the fft. E.g. 0.01 [default] removes all
            amplitudes below 1 % of the maximum amplitude from the result-frequency list
        :type fft_filter_value_factor: float
        :param transfer_ratio_n: transformer transfer ratio n
        :type transfer_ratio_n: float
        :return: dictionary with frequencies/currents/phases for hysteresis and winding loss calculation
        :rtype: dict
        """
        stacked_core_study_excitation = {
            "hysteresis": {
                "frequency": None,
                "transformer": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                },
                "choke": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                }
            },
            "linear_losses": {
                "frequencies": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            }
        }

        # Hysteresis Loss Excitation
        hyst_frequency, hyst_current_amplitudes, hyst_phases_deg = ff.hysteresis_current_excitation(time_current_vectors)
        stacked_core_study_excitation["hysteresis"]["frequency"] = hyst_frequency

        i_1 = hyst_current_amplitudes[0] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_phases_deg[0]))
        i_2 = hyst_current_amplitudes[1] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_phases_deg[1]))

        i_mag_sine_primary_from_sines = i_1 + i_2 / transfer_ratio_n

        if plot_waveforms:
            plt.plot(time_current_vectors[0][0], i_1, label="i_1 sine peak reconstruction for hyst. losses", color='red', linestyle='--')
            plt.plot(time_current_vectors[0][0], time_current_vectors[0][1], label='i_1 original', color='red')
            plt.plot(time_current_vectors[0][0], i_2, label="i_2 sine peak reconstruction for hyst. losses", color='blue', linestyle='--')
            plt.plot(time_current_vectors[1][0], time_current_vectors[1][1], label='i_1 original', color='blue')
            plt.xlabel("time / s")
            plt.ylabel("current / A")
            plt.title("hysteresis peak amplitudes")
            plt.grid()
            plt.legend()
            plt.show()

        # calculate hysteresis losses in the xfmr
        # calculate the peak of the magnetisation current
        i_mag_original_primary = time_current_vectors[0][1] + time_current_vectors[1][1] / transfer_ratio_n
        i_mag_sine_primary_from_original_frequency, i_mag_sine_primary_from_original_amplitude, i_mag_sine_primary_from_original_phase_deg = (
            ff.hysteresis_current_excitation([[time_current_vectors[0][0], i_mag_original_primary]]))

        if plot_waveforms:
            # calculate the i_mag on the secondary side
            i_mag_sec_sine_reconstructed = i_mag_sine_primary_from_original_amplitude[0] * np.cos(
                time_current_vectors[0][0] * 2 * np.pi * i_mag_sine_primary_from_original_frequency - np.deg2rad(i_mag_sine_primary_from_original_phase_deg[0]))
            plt.plot(time_current_vectors[0][0], i_mag_original_primary, color='red', label='Original i_mag')
            plt.plot(time_current_vectors[0][0], i_mag_sec_sine_reconstructed, color='red', linestyle='--', label="Reconstructed sine wave i_mag")

            plt.plot(time_current_vectors[0][0], i_mag_sine_primary_from_sines, label='i_mag sine primary from sines')
            plt.xlabel("time / s")
            plt.ylabel("current / A")
            plt.title("Magnetization current on primary side")
            plt.grid()
            plt.legend()
            plt.show()

        xfmr_scale = i_mag_sine_primary_from_original_amplitude[0] / np.max(i_mag_sine_primary_from_sines)
        stacked_core_study_excitation["hysteresis"]["transformer"]["current_amplitudes"] = list(np.array(hyst_current_amplitudes) * xfmr_scale)
        stacked_core_study_excitation["hysteresis"]["transformer"]["current_phases_deg"] = hyst_phases_deg

        # create the currents that are needed for the hysteresis loss simulation in the choke
        # To get the inductor part losses only, currents of the transformer are set to the same value with a phase shift of 180 degree.
        # This results in no transformer flux and therefore in no transformer hysteresis losses
        choke_hyst_excitation_amplitudes = hyst_current_amplitudes
        choke_hyst_excitation_amplitudes[1] = choke_hyst_excitation_amplitudes[0] * transfer_ratio_n
        stacked_core_study_excitation["hysteresis"]["choke"]["current_amplitudes"] = choke_hyst_excitation_amplitudes
        stacked_core_study_excitation["hysteresis"]["choke"]["current_phases_deg"] = [0, 180]

        # Linear Loss Excitation
        frequency_list, current_list_list, phi_deg_list_list = ff.time_current_vector_to_fft_excitation(time_current_vectors, fft_filter_value_factor)

        stacked_core_study_excitation["linear_losses"]["frequencies"] = list(frequency_list)
        stacked_core_study_excitation["linear_losses"]["current_amplitudes"] = current_list_list
        stacked_core_study_excitation["linear_losses"]["current_phases_deg"] = phi_deg_list_list

        return stacked_core_study_excitation

    def stacked_core_study(self, number_primary_coil_turns: int, time_current_vectors: list[list[list[float]]],
                           plot_waveforms: bool = False, fft_filter_value_factor: float = 0.01) -> None:
        """
        Comprehensive component analysis for the 2 winding stacked transformers with dedicated choke.

        The result log contains inductance values and hysteresis losses.

        :param number_primary_coil_turns: number of primary coil turns. Needed due to a special trick to get the transformer losses without effect of the choke
        :type number_primary_coil_turns: int
        :param time_current_vectors: time-current vectors for primary and secondary, e.g. [[time, current_prim], [time, current_sec]]
        :type time_current_vectors: list[list[list[float]]]
        :param plot_waveforms: True to watch the pre-calculated waveforms
        :type plot_waveforms: bool
        :param fft_filter_value_factor: Factor to filter frequencies from the fft. E.g. 0.01 [default] removes all
            amplitudes below 1 % of the maximum amplitude from the result-frequency list
        :type fft_filter_value_factor: float
        """
        hyst_frequency, _, _ = ff.hysteresis_current_excitation(time_current_vectors)
        # get the inductance
        inductance_dict = self.get_inductances(I0=1, skin_mesh_factor=1, op_frequency=hyst_frequency, silent=self.is_onelab_silent)

        study_excitation = self.stacked_core_study_excitation(time_current_vectors, plot_waveforms=plot_waveforms,
                                                              fft_filter_value_factor=fft_filter_value_factor, transfer_ratio_n=inductance_dict["n_conc"])

        # Initialize the hysteresis losses with zero
        # Note: To calculate the hysteresis losses, two steps are performed:
        #       * transformer loss calculation (therefore, the current in the inductor is set to zero).
        #       * inductor loss calculation

        p_hyst_core_parts = [0, 0, 0, 0, 0]

        # From here, the hysteresis of transformer is calculated
        ps_primary_coil_turns = [150000 + i for i in range(number_primary_coil_turns)]
        self.overwrite_conductors_with_air(ps_primary_coil_turns)
        # note: as the top inductor part has been overwritten with air, and a special hysteresis loss only waveform is introduced in the core,
        # the reluctance model pre-check does not consider this and treats the circuit like a normal stacked transformer. Therefore, the
        # saturation check needs to be disabled!
        self.excitation(frequency=study_excitation["hysteresis"]["frequency"],
                        amplitude_list=study_excitation["hysteresis"]["transformer"]["current_amplitudes"],
                        phase_deg_list=study_excitation["hysteresis"]["transformer"]["current_phases_deg"], plot_interpolation=False,
                        perform_saturation_pre_check=False)
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped

        # read the log of the transformer losses
        log = self.read_log()
        for core_part in [1, 2, 3, 4]:
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss
        # Now, p_hyst_core_parts includes the full transformer losses.

        # From here on, inductor losses are calculated
        # Therefore, the first done overwrite of inductor conductors is restored
        # do not perform the reluctance model pre-check, as the pre-check considers a full stacked transformer, but here,
        # a special case is given, as the top windings do not exist.
        self.overwrite_air_conductors_with_conductors(list(np.array(ps_primary_coil_turns) + 1000000))
        self.excitation(frequency=study_excitation["hysteresis"]["frequency"], amplitude_list=study_excitation["hysteresis"]["choke"]["current_amplitudes"],
                        phase_deg_list=study_excitation["hysteresis"]["choke"]["current_phases_deg"], plot_interpolation=False,
                        perform_saturation_pre_check=False)
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped

        # read the log of the inductor losses
        log = self.read_log()
        for core_part in [3, 4, 5]:
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss
        # p_hyst_core_parts includes now the transformer losses and the inductor losses

        # calculate the winding losses # TODO: avoid meshing twice
        # Note: As the result log is now re-written, the before calculated p_hyst_core_parts is added into this
        # result-log also the inductance dict is externally inserted into the final result log.
        # The final result log is written after this simulation
        # winding loss simulation only: turn off the saturation pre check
        self.excitation_sweep(study_excitation["linear_losses"]["frequencies"], study_excitation["linear_losses"]["current_amplitudes"],
                              study_excitation["linear_losses"]["current_phases_deg"], inductance_dict=inductance_dict, core_hyst_loss=p_hyst_core_parts,
                              perform_saturation_pre_check=False)

    def stacked_core_center_tapped_pre_study(self, time_current_vectors: list[list[list[float]]], plot_waveforms: bool = False,
                                             fft_filter_value_factor: float = 0.01) -> dict:
        """
        Generate the current waveforms needed for the stacked_core_center_tapped_study().

        As magnetizing currents are often non-sinusoidal, some corrections in the simulation current waveforms are needed. This function
        calculates the new current waveforms for the center tapped study to get inductance values and so on.

        :param time_current_vectors: time-current vectors for primary and secondary, e.g. [[time, current_prim], [time, current_sec]]
        :type time_current_vectors: list[list[list[float]]]
        :param plot_waveforms: True to watch the pre-calculated waveforms
        :type plot_waveforms: bool
        :param fft_filter_value_factor: Factor to filter frequencies from the fft. E.g. 0.01 [default] removes all
            amplitudes below 1 % of the maximum amplitude from the result-frequency list
        :type fft_filter_value_factor: float
        :return: new current waveform vector
        :rtype: dict

        return dict:
        center_tapped_study_excitation = {
            "hysteresis": {
                "frequency": None,
                "transformer": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                },
                "choke": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                }
            },
            "linear_losses": {
                "frequencies": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            }
        }

        """
        def split_hysteresis_loss_excitation_center_tapped(hyst_frequency: list, hyst_loss_amplitudes: list, hyst_loss_phases_deg: list):
            """
            Split the last winding (2nd) peak current into half and add a 3rd winding with the same value.

            :param hyst_frequency: list with the fundamental frequency of core losses
            :type hyst_frequency: list
            :param hyst_loss_amplitudes: amplitudes for all windings in a list
            :type hyst_loss_amplitudes: list
            :param hyst_loss_phases_deg: phases in degree for all windings in a list
            :type hyst_loss_phases_deg: list
            """
            hyst_loss_amplitudes[-1] = hyst_loss_amplitudes[-1] / 2
            hyst_loss_amplitudes.append(hyst_loss_amplitudes[-1])
            hyst_loss_phases_deg.append(hyst_loss_phases_deg[-1])
            return hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg

        def split_time_current_vectors_center_tapped(time_current_vectors: list[list[list[float]]]):
            """
            Split the given time-current vectors (primary and a common secondary) into primary, secondary and tertiary current.

            :param time_current_vectors: e.g. [[time_vec, i_primary_vec], [time_vec, i_secondary_vec]]
            :type time_current_vectors: list[list[list[float]]]
            """
            positive_secondary_current = np.copy(time_current_vectors[1][1])
            positive_secondary_current[positive_secondary_current < 0] = 0
            negative_secondary_current = np.copy(time_current_vectors[1][1])
            negative_secondary_current[negative_secondary_current > 0] = 0

            center_tapped_time_current_vectors = [time_current_vectors[0],
                                                  [time_current_vectors[1][0], positive_secondary_current],
                                                  [time_current_vectors[1][0], negative_secondary_current]]

            if plot_waveforms:
                plt.plot(time_current_vectors[1][0], negative_secondary_current, label="negative_secondary_current")
                plt.plot(time_current_vectors[1][0], positive_secondary_current, label="positive_secondary_current")
                plt.plot(time_current_vectors[0][0], time_current_vectors[0][1], label="primary_current")
                plt.xlabel("time / s")
                plt.ylabel("current / A")
                plt.grid()
                plt.legend()
                plt.show()

            return center_tapped_time_current_vectors

        stacked_center_tapped_study_excitation = {
            "hysteresis": {
                "frequency": None,
                "transformer": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                },
                "choke": {
                    "current_amplitudes": None,
                    "current_phases_deg": None
                }
            },
            "linear_losses": {
                "frequencies": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            }
        }

        # Hysteresis Loss Excitation
        time_current_vectors[1][1] = time_current_vectors[1][1] * (-1)
        hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg = ff.hysteresis_current_excitation(time_current_vectors)
        hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg = split_hysteresis_loss_excitation_center_tapped(
            hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg)
        stacked_center_tapped_study_excitation["hysteresis"]["frequency"] = hyst_frequency

        if plot_waveforms:
            i_1 = hyst_loss_amplitudes[0] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[0]))
            i_2 = hyst_loss_amplitudes[1] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[1]))
            plt.plot(time_current_vectors[0][0], i_1, label="i_1")
            plt.plot(time_current_vectors[0][0], i_2, "-", label="i_2")
            plt.xlabel("time / s")
            plt.ylabel("current / A")
            plt.grid()
            plt.legend()
            plt.show()

        # calculate hysteresis losses in the xfmr
        xfmr_scale = 1.7
        stacked_center_tapped_study_excitation["hysteresis"]["transformer"]["current_amplitudes"] = list(np.array(hyst_loss_amplitudes) * xfmr_scale)
        stacked_center_tapped_study_excitation["hysteresis"]["transformer"]["current_phases_deg"] = hyst_loss_phases_deg

        # calculate hysteresis losses in the choke
        choke_hyst_loss_amplitudes = hyst_loss_amplitudes
        choke_hyst_loss_amplitudes[1] = choke_hyst_loss_amplitudes[0] * 7
        choke_hyst_loss_amplitudes[2] = choke_hyst_loss_amplitudes[0] * 7
        stacked_center_tapped_study_excitation["hysteresis"]["choke"]["current_amplitudes"] = choke_hyst_loss_amplitudes
        stacked_center_tapped_study_excitation["hysteresis"]["choke"]["current_phases_deg"] = [0, 180, 180]

        # Linear Loss Excitation
        time_current_vectors = split_time_current_vectors_center_tapped(time_current_vectors)
        frequency_list, current_list_list, phi_deg_list_list = ff.time_current_vector_to_fft_excitation(time_current_vectors, fft_filter_value_factor)

        if plot_waveforms:
            i_1 = hyst_loss_amplitudes[0] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[0]))
            i_2 = hyst_loss_amplitudes[1] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[1]))
            i_3 = hyst_loss_amplitudes[2] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[2]))
            plt.plot(time_current_vectors[0][0], i_1, label="i_1")
            plt.plot(time_current_vectors[0][0], i_2, "-", label="i_2")
            plt.plot(time_current_vectors[0][0], i_3, "--", label="i_3")
            plt.xlabel("time / s")
            plt.ylabel("current / A")
            plt.grid()
            plt.legend()
            plt.show()

        stacked_center_tapped_study_excitation["linear_losses"]["frequencies"] = list(frequency_list)
        stacked_center_tapped_study_excitation["linear_losses"]["current_amplitudes"] = current_list_list
        stacked_center_tapped_study_excitation["linear_losses"]["current_phases_deg"] = phi_deg_list_list

        return stacked_center_tapped_study_excitation

    def stacked_core_center_tapped_study(self, center_tapped_study_excitation: dict, number_primary_coil_turns: int = None,
                                         non_sine_hysteresis_correction: bool = False) -> None:
        """
        Comprehensive component analysis for center tapped transformers with dedicated choke.

        :param non_sine_hysteresis_correction: True to enable the non-sinusoidal hysteresis correction factor
        :type non_sine_hysteresis_correction: bool
        :param center_tapped_study_excitation: Dictionary with frequencies and currents
        :type center_tapped_study_excitation: dict
        :param number_primary_coil_turns: number of primary coil turns. Needed due to a special trick to get the transformer losses without effect of the choke
        :type number_primary_coil_turns: int
        """

        def factor_triangular_hysteresis_loss_iGSE(D, alpha):
            nominator = 2 * (D ** (1 - alpha) + (1 - D) ** (1 - alpha))
            theta = np.linspace(0, 2 * np.pi, 100)
            integrant = np.abs(np.cos(theta)) ** alpha
            denominator = np.pi ** (alpha - 1) * np.trapz(integrant, x=theta)
            return nominator / denominator

        # get the inductance
        inductance_dict = self.get_inductances(I0=1, skin_mesh_factor=1, op_frequency=center_tapped_study_excitation["hysteresis"]["frequency"],
                                               silent=self.is_onelab_silent)

        # Initialize the hysteresis losses with zero
        # Note: To calculate the hysteresis losses, two steps are performed:
        #       * transformer loss calculation (therefore, the current in the inductor is set to zero).
        #       * inductor loss calculation

        p_hyst_core_parts = [0, 0, 0, 0, 0]

        # From here, the hysteresis of transformer is calculated
        ps_primary_coil_turns = [150000 + i for i in range(number_primary_coil_turns)]
        self.overwrite_conductors_with_air(ps_primary_coil_turns)
        self.excitation(frequency=center_tapped_study_excitation["hysteresis"]["frequency"],
                        amplitude_list=center_tapped_study_excitation["hysteresis"]["transformer"]["current_amplitudes"],
                        phase_deg_list=center_tapped_study_excitation["hysteresis"]["transformer"]["current_phases_deg"], plot_interpolation=False)
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped

        # read the log of the transformer losses
        log = self.read_log()
        for core_part in [1, 2, 3, 4]:
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss
        # Now, p_hyst_core_parts includes the full transformer losses.

        if non_sine_hysteresis_correction:
            pass
            # Correct the hysteresis loss for the triangular shaped flux density waveform
            # alpha_from_db, beta_from_db, k_from_db = mdb.MaterialDatabase(ff.silent).get_steinmetz(
            # temperature=self.core.material.temperature, material_name=self.core.material.material, datasource="measurements",
            # datatype=mdb.MeasurementDataType.Steinmetz, measurement_setup="LEA_LK",interpolation_type="linear")
            # p_hyst_core_parts = factor_triangular_hysteresis_loss_iGSE(D=0.5, alpha=alpha_from_db) * p_hyst_core_parts

        # From here on, inductor losses are calculated
        # Therefore, the first done overwrite of inductor conductors is restored
        self.overwrite_air_conductors_with_conductors(list(np.array(ps_primary_coil_turns) + 1000000))
        self.excitation(frequency=center_tapped_study_excitation["hysteresis"]["frequency"],
                        amplitude_list=center_tapped_study_excitation["hysteresis"]["choke"]["current_amplitudes"],
                        phase_deg_list=center_tapped_study_excitation["hysteresis"]["choke"]["current_phases_deg"], plot_interpolation=False)
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()  # TODO: reuse center tapped

        # read the log of the inductor losses
        log = self.read_log()
        for core_part in [3, 4, 5]:
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss
        # p_hyst_core_parts includes now the transformer losses and the inductor losses

        # calculate the winding losses # TODO: avoid meshing twice
        # Note: As the result log is now re-written, the before calculated p_hyst_core_parts is added into this
        # result-log also the inductance dict is externally inserted into the final result log.
        # The final result log is written after this simulation
        self.excitation_sweep(center_tapped_study_excitation["linear_losses"]["frequencies"],
                              center_tapped_study_excitation["linear_losses"]["current_amplitudes"],
                              center_tapped_study_excitation["linear_losses"]["current_phases_deg"],
                              inductance_dict=inductance_dict, core_hyst_loss=p_hyst_core_parts)

    def two_chamber_transformer_center_tapped_pre_study(self, time_current_vectors: list[list[list[float]]], plot_waveforms: bool = False,
                                                        fft_filter_value_factor: float = 0.01) -> dict:
        """
        Generate the current waveforms needed for the two_chamber_transformer_center_tapped_study().

        As magnetizing currents are often non-sinusoidal, some corrections in the simulation current waveforms are needed. This function
        calculates the new current waveforms for the two chamber center tapped study to get inductance values and so on.

        :param time_current_vectors: time-current vectors for primary and secondary, e.g. [[time, current_prim], [time, current_sec]]
        :type time_current_vectors: list[list[list[float]]]
        :param plot_waveforms: True to watch the pre-calculated waveforms
        :type plot_waveforms: bool
        :param fft_filter_value_factor: Factor to filter frequencies from the fft. E.g. 0.01 [default] removes all
            amplitudes below 1 % of the maximum amplitude from the result-frequency list
        :type fft_filter_value_factor: float
        :return: new current waveform vector
        :rtype: dict

        return dict:
        two_chamber_center_tapped_study_excitation = {
            "hysteresis": {
                "frequency": None,
                    "current_amplitudes": None,
                    "current_phases_deg": None
            },
            "linear_losses": {
                "frequencies": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            }
        }
        """
        def split_hysteresis_loss_excitation_center_tapped(hyst_frequency: list, hyst_loss_amplitudes: list, hyst_loss_phases_deg: list):
            """
            Split the last winding (2nd) peak current into half and add a 3rd winding with the same value.

            :param hyst_frequency: list with the fundamental frequency of core losses
            :type hyst_frequency: list
            :param hyst_loss_amplitudes: amplitudes for all windings in a list
            :type hyst_loss_amplitudes: list
            :param hyst_loss_phases_deg: phases in degree for all windings in a list
            :type hyst_loss_phases_deg: list
            """
            hyst_loss_amplitudes[-1] = hyst_loss_amplitudes[-1] / 2
            hyst_loss_amplitudes.append(hyst_loss_amplitudes[-1])
            hyst_loss_phases_deg.append(hyst_loss_phases_deg[-1])
            return hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg

        def split_time_current_vectors_center_tapped(time_current_vectors: list[list[list[float]]]):
            """
            Split the given time-current vectors (primary and a common secondary) into primary, secondary and tertiary current.

            :param time_current_vectors: e.g. [[time_vec, i_primary_vec], [time_vec, i_secondary_vec]]
            :type time_current_vectors: list[list[list[float]]]
            """
            positive_secondary_current = np.copy(time_current_vectors[1][1])
            positive_secondary_current[positive_secondary_current < 0] = 0
            negative_secondary_current = np.copy(time_current_vectors[1][1])
            negative_secondary_current[negative_secondary_current > 0] = 0

            center_tapped_time_current_vectors = [time_current_vectors[0],
                                                  [time_current_vectors[1][0], positive_secondary_current],
                                                  [time_current_vectors[1][0], negative_secondary_current]]

            if plot_waveforms:
                plt.plot(time_current_vectors[1][0], negative_secondary_current, label="negative_secondary_current")
                plt.plot(time_current_vectors[1][0], positive_secondary_current, label="positive_secondary_current")
                plt.plot(time_current_vectors[0][0], time_current_vectors[0][1], label="primary_current")
                plt.xlabel("time / s")
                plt.ylabel("current / A")
                plt.grid()
                plt.legend()
                plt.show()

            return center_tapped_time_current_vectors

        two_chamber_center_tapped_study_excitation = {
            "hysteresis": {
                "frequency": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            },
            "linear_losses": {
                "frequencies": None,
                "current_amplitudes": None,
                "current_phases_deg": None
            }
        }
        # Hysteresis Loss Excitation
        # time_current_vectors[1][1] = time_current_vectors[1][1] * (-1)
        hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg = ff.hysteresis_current_excitation(time_current_vectors)
        hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg = split_hysteresis_loss_excitation_center_tapped(
            hyst_frequency, hyst_loss_amplitudes, hyst_loss_phases_deg)
        two_chamber_center_tapped_study_excitation["hysteresis"]["frequency"] = hyst_frequency
        two_chamber_center_tapped_study_excitation["hysteresis"]["current_amplitudes"] = hyst_loss_amplitudes
        two_chamber_center_tapped_study_excitation["hysteresis"]["current_phases_deg"] = hyst_loss_phases_deg

        # Linear Loss Excitation
        time_current_vectors = split_time_current_vectors_center_tapped(time_current_vectors)
        frequency_list, current_list_list, phi_deg_list_list = ff.time_current_vector_to_fft_excitation(time_current_vectors, fft_filter_value_factor)

        if plot_waveforms:
            i_1 = hyst_loss_amplitudes[0] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[0]))
            i_2 = hyst_loss_amplitudes[1] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[1]))
            i_3 = hyst_loss_amplitudes[2] * np.cos(time_current_vectors[0][0] * 2 * np.pi * hyst_frequency - np.deg2rad(hyst_loss_phases_deg[2]))
            plt.plot(time_current_vectors[0][0], i_1, label="i_1")
            plt.plot(time_current_vectors[0][0], i_2, "-", label="i_2")
            plt.plot(time_current_vectors[0][0], i_3, "--", label="i_3")
            plt.xlabel("time / s")
            plt.ylabel("current / A")
            plt.grid()
            plt.legend()
            plt.show()

        two_chamber_center_tapped_study_excitation["linear_losses"]["frequencies"] = list(frequency_list)
        two_chamber_center_tapped_study_excitation["linear_losses"]["current_amplitudes"] = current_list_list
        two_chamber_center_tapped_study_excitation["linear_losses"]["current_phases_deg"] = phi_deg_list_list

        return two_chamber_center_tapped_study_excitation

    def two_chamber_transformer_center_tapped_study(self, two_chamber_center_tapped_study_excitation: dict) -> None:
        """
        Comprehensive component analysis for two chamber center tapped transformers with defined stray inductance.

        :param two_chamber_center_tapped_study_excitation: Dictionary with frequencies and currents
        :type two_chamber_center_tapped_study_excitation: dict
        """
        # get the inductance
        inductance_dict = self.get_inductances(I0=1, skin_mesh_factor=1, op_frequency=two_chamber_center_tapped_study_excitation["hysteresis"]["frequency"],
                                               silent=self.is_onelab_silent)

        # calculate hysteresis losses
        # use a single simulation
        self.excitation(frequency=two_chamber_center_tapped_study_excitation["hysteresis"]["frequency"],
                        amplitude_list=two_chamber_center_tapped_study_excitation["hysteresis"]["current_amplitudes"],
                        phase_deg_list=two_chamber_center_tapped_study_excitation["hysteresis"]["current_phases_deg"], plot_interpolation=False)
        self.write_simulation_parameters_to_pro_files()
        self.generate_load_litz_approximation_parameters()
        self.simulate()
        self.calculate_and_write_freq_domain_log()

        # read the log of the transformer losses
        log = self.read_log()

        # find out the number of core parts, init core part losses with zeros
        number_of_core_parts = len(log["single_sweeps"][0]['core_parts'])
        p_hyst_core_parts = np.zeros(number_of_core_parts)

        for core_part in range(1, number_of_core_parts + 1):
            core_part_hyst_loss = log['single_sweeps'][0]['core_parts'][f'core_part_{core_part}']['hyst_losses']
            p_hyst_core_parts[core_part - 1] += core_part_hyst_loss

        self.excitation_sweep(two_chamber_center_tapped_study_excitation["linear_losses"]["frequencies"],
                              two_chamber_center_tapped_study_excitation["linear_losses"]["current_amplitudes"],
                              two_chamber_center_tapped_study_excitation["linear_losses"]["current_phases_deg"], 
                              inductance_dict=inductance_dict, core_hyst_loss=p_hyst_core_parts)

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -
    # Reluctance
    def calculate_core_reluctance(self):
        """Calculate the core reluctance."""
        length = []
        core_parts_reluctance = []
        core_parts_top_reluctance = []
        core_parts_bot_reluctance = []
        core_parts_middle_reluctance = []
        sorted_midpoints = sorted(self.air_gaps.midpoints, key=lambda x: x[1]) if self.air_gaps.midpoints else []

        if self.core.geometry.core_type == CoreType.Single:

            # If no air gaps, calculate reluctance for the whole left part
            if not sorted_midpoints:
                core_part_length = self.core.geometry.window_h
                core_part_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_part_length, self.core.material.mu_r_abs)
                core_parts_reluctance.append(core_part_reluctance)
                length.append(core_part_length)
            else:
                # Calculate the subpart lengths and reluctance
                # subpart 1: bot left part
                core_bot_upper_center_leg_length = sorted_midpoints[0][1] + self.core.geometry.window_h / 2 - sorted_midpoints[0][2] / 2
                length.append(core_bot_upper_center_leg_length)
                core_bot_upper_center_leg_reluctance = fr.core_part_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter,
                                                                                                 core_bot_upper_center_leg_length, self.core.material.mu_r_abs)
                core_parts_reluctance.append(core_bot_upper_center_leg_reluctance)
                # append this also to the bottom part reluctance for the integrated transformer
                core_parts_bot_reluctance.append(core_bot_upper_center_leg_reluctance)
                # subpart 2: top left part
                core_lower_center_leg_length = self.core.geometry.window_h / 2 - sorted_midpoints[-1][1] - sorted_midpoints[-1][2] / 2
                length.append(core_lower_center_leg_length)
                core_lower_center_leg_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_lower_center_leg_length,
                                                                   self.core.material.mu_r_abs)
                core_parts_reluctance.append(core_lower_center_leg_reluctance)
                # append this also to the bottom part reluctance for the integrated transformer
                core_parts_top_reluctance.append(core_lower_center_leg_reluctance)
                # loop over the intermediate segments between air gaps
                for i in range(len(sorted_midpoints) - 1):
                    air_gap_1_position = sorted_midpoints[i][1]
                    air_gap_1_height = sorted_midpoints[i][2]
                    air_gap_2_position = sorted_midpoints[i + 1][1]
                    air_gap_2_height = sorted_midpoints[i + 1][2]
                    core_part_length = air_gap_2_position - air_gap_2_height / 2 - (air_gap_1_position + air_gap_1_height / 2)
                    # Dynamic Radius Calculation based on the current segment
                    if self.stray_path and i + 2 == self.stray_path.start_index + 2:
                        # First part (center leg section). It can be handled as an inner corner
                        s_1 = (self.core.geometry.core_inner_diameter / 2) - (self.core.geometry.core_inner_diameter / (2 * np.sqrt(2)))
                        core_inner_stray = (np.pi / 4) * (s_1 + (core_part_length / 2))
                        core_inner_stray_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_inner_stray, self.core.material.mu_r_abs)

                        # second part (outer leg). It can be handled as outer corner
                        s_2 = np.sqrt(((self.core.geometry.r_inner ** 2) + (self.core.geometry.r_outer ** 2)) / 2) - self.core.geometry.r_inner
                        core_outer_stray_length = (np.pi / 4) * (s_2 + (core_part_length / 2))
                        core_outer_stray_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_outer_stray_length,
                                                                      self.core.material.mu_r_abs) * 2
                        # third part (window section). it can be handled as winding window section
                        radius_center_leg = self.core.geometry.core_inner_diameter / 2
                        radius_window_section = self.stray_path.length - radius_center_leg
                        core_window_stray_reluctance = fr.r_core_top_bot_radiant(self.core.geometry.core_inner_diameter, radius_window_section,
                                                                                 self.core.material.mu_r_abs, core_part_length)
                        # total
                        core_part_reluctance = core_inner_stray_reluctance + core_outer_stray_reluctance + core_window_stray_reluctance
                        core_parts_reluctance.append(core_part_reluctance)
                        # append this to the middle part for the integrated transformer
                        core_parts_middle_reluctance.append(core_part_reluctance)

                    else:
                        core_part_radius = self.core.geometry.core_inner_diameter / 2
                        core_part_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_part_length, self.core.material.mu_r_abs)
                        core_parts_reluctance.append(core_part_reluctance)
                        length.append(core_part_length)
                        # Add this condition to check if the segment is over the stray path
                        if self.stray_path and i >= self.stray_path.start_index + 1:
                            core_parts_top_reluctance.append(core_part_reluctance)
                        else:
                            core_parts_bot_reluctance.append(core_part_reluctance)

            # core_part3: bottom and top mid-subpart. It has the inner, outer corners and winding window section
            # The area of the inner, and outer corners (top and bottom) is approximated by taking the mean cross-sectional area
            # The length over the area of the winding window section will be approximated to log(r_inner/core_inner_diameter/2) / 2 *pi * core_inner_diameter/4
            # This is taken from Appendix B of book "E. C. Snelling. Soft Ferrites, Properties and Applications. 2nd edition. Butterworths, 1988"
            # inner corners
            s_1 = (self.core.geometry.core_inner_diameter / 2) - (self.core.geometry.core_inner_diameter / (2 * np.sqrt(2)))
            length_inner_corner = (np.pi / 4) * (s_1 + (self.core.geometry.core_inner_diameter / 8))
            inner_corner_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, length_inner_corner, self.core.material.mu_r_abs) * 2
            # outer corners
            s_2 = np.sqrt(((self.core.geometry.r_inner ** 2) + (self.core.geometry.r_outer ** 2)) / 2) - self.core.geometry.r_inner
            length_outer_corner = (np.pi / 4) * (s_2 + (self.core.geometry.core_inner_diameter / 8))
            outer_corner_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, length_outer_corner, self.core.material.mu_r_abs) * 2
            # corners reluctance
            corner_reluctance = inner_corner_reluctance + outer_corner_reluctance
            # winding window
            length_window = self.core.geometry.window_w
            core_top_bot_mid_reluctance = (fr.r_core_top_bot_radiant(self.core.geometry.core_inner_diameter, length_window,
                                           self.core.material.mu_r_abs, self.core.geometry.core_inner_diameter / 4) * 2)
            core_part3_reluctance = corner_reluctance + core_top_bot_mid_reluctance
            # if it is integrated transformer, half will be to the top part and half to the bottom part
            if self.stray_path:
                core_parts_top_reluctance.append(core_part3_reluctance / 2)
                core_parts_bot_reluctance.append(core_part3_reluctance / 2)
            # total reluctance
            core_parts_reluctance.append(core_part3_reluctance)
            # total length
            core_part3_length = length_inner_corner + length_outer_corner + length_window
            length.append(core_part3_length)

            # subpart 4: right subpart (outer leg)
            if self.stray_path:  # Integrated transformer
                start_index = self.stray_path.start_index
                core_part4_radius_eff = np.sqrt(self.core.geometry.r_outer ** 2 - self.core.geometry.r_inner ** 2)

                # Segment above the stray path (top)
                air_gap_top_position = sorted_midpoints[start_index + 1][1] + self.core.geometry.window_h / 2
                air_gap_top_height = sorted_midpoints[start_index + 1][2]
                core_part4_top_length = self.core.geometry.window_h - air_gap_top_position + air_gap_top_height / 2
                core_part4_top_reluctance = fr.r_core_round(core_part4_radius_eff * 2, core_part4_top_length, self.core.material.mu_r_abs)
                core_parts_top_reluctance.append(core_part4_top_reluctance)
                length.append(core_part4_top_length)

                # Segment below the stray path (bottom)
                air_gap_bot_position = sorted_midpoints[start_index][1] + self.core.geometry.window_h / 2
                air_gap_bot_height = sorted_midpoints[start_index][2]
                core_part4_bot_length = air_gap_bot_position + air_gap_bot_height / 2
                core_part4_bot_reluctance = fr.r_core_round(core_part4_radius_eff * 2, core_part4_bot_length, self.core.material.mu_r_abs)
                core_parts_bot_reluctance.append(core_part4_bot_reluctance)
                length.append(core_part4_bot_length)

                # Adjust for the core part
                core_part4_total_reluctance = core_part4_top_reluctance + core_part4_bot_reluctance
                core_part4_total_length = core_part4_top_length + core_part4_bot_length
                core_parts_reluctance.append(core_part4_total_reluctance)
                length.append(core_part4_total_length)
            else:
                core_tablet_length = self.core.geometry.window_h
                core_part4_radius_eff = np.sqrt(self.core.geometry.r_outer ** 2 - self.core.geometry.r_inner ** 2)
                core_tablet_incl_corners_reluctance = fr.r_core_round(core_part4_radius_eff * 2, core_tablet_length, self.core.material.mu_r_abs)
                core_parts_reluctance.append(core_tablet_incl_corners_reluctance)
                length.append(core_tablet_length)

            # Total
            core_top_reluctance = np.sum(core_parts_top_reluctance)
            core_bot_reluctance = np.sum(core_parts_bot_reluctance)
            core_middle_reluctance = np.sum(core_parts_middle_reluctance)
            core_reluctance = np.sum(core_parts_reluctance)
            total_length = np.sum(length)
            return (core_reluctance, core_parts_reluctance, core_top_reluctance, core_parts_top_reluctance, core_bot_reluctance, core_parts_bot_reluctance,
                    core_middle_reluctance, core_parts_middle_reluctance, total_length)

        # Stacked core
        elif self.core.geometry.core_type == CoreType.Stacked:
            # Core parts lie in the center leg (bottom window)

            # core: upper center leg in the bottom window
            core_bot_upper_center_leg_length = self.core.geometry.window_h_bot / 2 - sorted_midpoints[0][2] / 2
            length.append(core_bot_upper_center_leg_length)
            core_bot_upper_center_leg_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_bot_upper_center_leg_length,
                                                                   self.core.material.mu_r_abs)
            core_parts_bot_reluctance.append(core_bot_upper_center_leg_reluctance)
            core_parts_reluctance.append(core_bot_upper_center_leg_reluctance)

            # core: lower center leg in the bottom window
            core_lower_center_leg_length = self.core.geometry.window_h_bot / 2 - sorted_midpoints[0][2] / 2
            length.append(core_lower_center_leg_length)
            core_lower_center_leg_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_lower_center_leg_length,
                                                               self.core.material.mu_r_abs)
            core_parts_bot_reluctance.append(core_lower_center_leg_reluctance)
            core_parts_reluctance.append(core_lower_center_leg_reluctance)

            # core: center leg in the top window
            core_part3_length = self.core.geometry.window_h_top - sorted_midpoints[1][2]
            length.append(core_part3_length)
            core_part3_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_part3_length, self.core.material.mu_r_abs)
            core_parts_top_reluctance.append(core_part3_reluctance)
            core_parts_reluctance.append(core_part3_reluctance)

            # core corners
            # In stacked core, there are inner corners, outer corners , and window sections above and below the bottom and top windows
            # So it is multiplied by 3
            # inner corners
            s_1 = (self.core.geometry.core_inner_diameter / 2) - (self.core.geometry.core_inner_diameter / (2 * np.sqrt(2)))  # formula checked: OK
            length_inner_corner = (np.pi / 4) * (s_1 + (self.core.geometry.core_inner_diameter / 8))  # formula checked: OK
            cross_section_inner_corner = np.pi * self.core.geometry.core_inner_diameter ** 2 / 4  # formula checked: OK
            inner_corner_reluctance = length_inner_corner / (self.core.material.mu_r_abs * mu_0 * cross_section_inner_corner) * 3

            # outer corners
            s_2 = np.sqrt((self.core.geometry.r_inner ** 2 + self.core.geometry.r_outer ** 2) / 2) - self.core.geometry.r_inner  # formula checked: OK
            length_outer_corner = (np.pi / 4) * (s_2 + (self.core.geometry.core_inner_diameter / 8))  # formula checked: OK
            cross_section_outer_corner = np.pi / 2 * (2 * self.core.geometry.r_inner * self.core.geometry.core_inner_diameter / 4 + \
                                                      self.core.geometry.r_outer ** 2 - self.core.geometry.r_inner ** 2)  # formula checked: OK
            outer_corner_reluctance = length_outer_corner / (self.core.material.mu_r_abs * mu_0 * cross_section_outer_corner) * 3

            # corners reluctance
            corner_reluctance = inner_corner_reluctance + outer_corner_reluctance
            # winding window
            length_window = self.core.geometry.window_w
            core_top_bot_mid_reluctance = (fr.r_core_top_bot_radiant(self.core.geometry.core_inner_diameter, length_window,
                                           self.core.material.mu_r_abs, self.core.geometry.core_inner_diameter / 4) * 3)
            core_tablet_incl_corners_reluctance = corner_reluctance + core_top_bot_mid_reluctance  # this is 3 times the tablet!
            # top , bot, and middle parts
            core_parts_top_reluctance.append(core_tablet_incl_corners_reluctance / 3)
            core_parts_bot_reluctance.append(core_tablet_incl_corners_reluctance / 3)
            core_parts_middle_reluctance.append(core_tablet_incl_corners_reluctance / 3)
            # total reluctance
            core_parts_reluctance.append(core_tablet_incl_corners_reluctance)
            # single tablet length
            core_tablet_length = length_inner_corner + length_outer_corner + length_window
            length.append(core_tablet_length)

            # core: outer leg in the bottom core
            core_bot_outer_leg_length = self.core.geometry.window_h_bot
            core_bot_outer_leg_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_bot_outer_leg_length, self.core.material.mu_r_abs)
            core_parts_bot_reluctance.append(core_bot_outer_leg_reluctance)
            core_parts_reluctance.append(core_bot_outer_leg_reluctance)
            length.append(core_bot_outer_leg_length)

            # core: outer leg in the top core
            core_top_outer_leg_length = self.core.geometry.window_h_top
            core_top_outer_leg_reluctance = fr.r_core_round(self.core.geometry.core_inner_diameter, core_top_outer_leg_length, self.core.material.mu_r_abs)
            core_parts_top_reluctance.append(core_top_outer_leg_reluctance)
            core_parts_reluctance.append(core_top_outer_leg_reluctance)
            length.append(core_top_outer_leg_length)

            # reluctance sums for top, bot, middle
            core_top_reluctance = np.sum(core_parts_top_reluctance)
            core_bot_reluctance = np.sum(core_parts_bot_reluctance)
            core_middle_reluctance = np.sum(core_parts_middle_reluctance)

            # statistics
            core_reluctance = np.sum(core_parts_reluctance)
            total_length = np.sum(length)
            return (core_reluctance, core_parts_reluctance, core_top_reluctance, core_parts_top_reluctance, core_bot_reluctance, core_parts_bot_reluctance,
                    core_middle_reluctance, core_parts_middle_reluctance, total_length)

    def air_gaps_reluctance(self):
        """
        Calculate the air-gap reluctance for a single simulation with single/multiple air-gaps.

        Method is according to the following paper:
        ["A Novel Approach for 3D Air Gap Reluctance Calculations" - J. Mühlethaler, J.W. Kolar, A. Ecklebe]

        Its calculation for multiple air-gap is based on superposition.
        That is, multiple air-gap's reluctance is calculated by taking one at a time and then adding them together (like in superposition theorem)
        """
        # List to store reluctance for each air gap
        air_gaps_reluctance = []
        air_gap_radial_reluctance = []
        air_gaps_top_reluctance = []
        air_gaps_bot_reluctance = []
        # Handle the radial air gap (Type C) if the stray path is present
        if self.stray_path:
            start_index = self.stray_path.start_index
            tablet_height = 0
            if 0 <= start_index < len(self.air_gaps.midpoints) - 1:
                air_gap_1_position = self.air_gaps.midpoints[start_index][1]
                air_gap_1_height = self.air_gaps.midpoints[start_index][2]
                air_gap_2_position = self.air_gaps.midpoints[start_index + 1][1]
                air_gap_2_height = self.air_gaps.midpoints[start_index + 1][2]
                tablet_height = air_gap_2_position - air_gap_2_height / 2 - (air_gap_1_position + air_gap_1_height / 2)
            airgap_height = self.core.geometry.r_inner - self.stray_path.length
            radial_reluctance = fr.r_air_gap_tablet_cyl(tablet_height, airgap_height, self.core.geometry.core_inner_diameter, self.core.geometry.window_w)
            air_gap_radial_reluctance.append(radial_reluctance)
            air_gaps_reluctance.append(radial_reluctance)
        # Other air gaps (Type A and Type B)
        for idx, air_gap in enumerate(self.air_gaps.midpoints):
            # height of airgap
            height = air_gap[2]
            # Initialize
            core_height_upper = 0
            core_height_lower = 0
            # If the core is single
            if self.core.geometry.core_type == CoreType.Single:
                position = air_gap[1] + self.core.geometry.window_h / 2
                # upper and lower core parts of the air gap
                core_height_upper = self.core.geometry.window_h - position - (height / 2)
                core_height_lower = position - (height / 2)

                core_height_upper = max(core_height_upper, 0)
                core_height_lower = max(core_height_lower, 0)

                # Ensure core heights are not zero
                if core_height_upper == 0 and core_height_lower == 0:
                    raise ValueError("Both core_height_upper and core_ height_lower cannot be zero simultaneously")
                # If stray path, the air gaps above and below the stray path are Type B (round_inf)
                if self.stray_path and self.stray_path.start_index <= idx < self.stray_path.start_index + 2:
                    # Handle air gaps around the stray path
                    if idx == self.stray_path.start_index:
                        reluctance = fr.r_air_gap_round_inf(height, self.core.geometry.core_inner_diameter, core_height_lower)
                        air_gaps_bot_reluctance.append(reluctance)
                        air_gaps_reluctance.append(reluctance)
                    elif idx == self.stray_path.start_index + 1:
                        reluctance = fr.r_air_gap_round_inf(height, self.core.geometry.core_inner_diameter, core_height_upper)
                        air_gaps_top_reluctance.append(reluctance)
                        air_gaps_reluctance.append(reluctance)
                else:
                    # If there is no stray path (not integrated transformer), but the airgap is at corner (not fully presented yet)
                    if core_height_upper == 0 or core_height_lower == 0:
                        reluctance = fr.r_air_gap_round_inf(height, self.core.geometry.core_inner_diameter, core_height_lower + core_height_upper)
                        if idx >= self.stray_path.start_index + 1:
                            air_gaps_top_reluctance.append(reluctance)
                        else:
                            air_gaps_bot_reluctance.append(reluctance)
                        air_gaps_reluctance.append(reluctance)
                    else:
                        reluctance = fr.r_air_gap_round_round(height, self.core.geometry.core_inner_diameter, core_height_upper, core_height_lower)
                        if self.stray_path and idx >= self.stray_path.start_index + 1:
                            air_gaps_top_reluctance.append(reluctance)
                        else:
                            air_gaps_bot_reluctance.append(reluctance)
                        air_gaps_reluctance.append(reluctance)
            # iIf the core is stacked
            elif self.core.geometry.core_type == CoreType.Stacked:
                # air gap in the bottom window
                if air_gap == self.air_gaps.midpoints[0]:
                    position = air_gap[1] + self.core.geometry.window_h_bot / 2
                    core_height_upper = self.core.geometry.window_h_bot - position - (height / 2)
                    core_height_lower = position - (height / 2)
                # air gap in the top window
                elif air_gap == self.air_gaps.midpoints[1]:
                    core_height_upper = self.core.geometry.window_h_top - height
                    core_height_lower = 0

                core_height_upper = max(core_height_upper, 0)
                core_height_lower = max(core_height_lower, 0)

                # Ensure core heights are not zero
                if core_height_upper == 0 and core_height_lower == 0:
                    raise ValueError("Both core_height_upper and core_height_lower cannot be zero simultaneously")

                # Calculate reluctance based on whether core heights are zero
                if core_height_upper == 0 or core_height_lower == 0:
                    reluctance = fr.r_air_gap_round_inf(height, self.core.geometry.core_inner_diameter, core_height_lower + core_height_upper)
                    air_gaps_top_reluctance.append(reluctance)
                else:
                    reluctance = fr.r_air_gap_round_round(height, self.core.geometry.core_inner_diameter, core_height_upper, core_height_lower)
                    air_gaps_bot_reluctance.append(reluctance)

                air_gaps_reluctance.append(reluctance)

        total_airgap_reluctance = np.sum(air_gaps_reluctance)
        total_airgap_top_reluctance = np.sum(air_gaps_top_reluctance)
        total_airgap_bot_reluctance = np.sum(air_gaps_bot_reluctance)
        total_air_gap_radial_reluctance = np.sum(air_gap_radial_reluctance)

        return (total_airgap_reluctance, air_gaps_reluctance, total_airgap_top_reluctance, air_gaps_top_reluctance, total_airgap_bot_reluctance,
                air_gaps_bot_reluctance, total_air_gap_radial_reluctance, air_gap_radial_reluctance)

    def stray_window_reluctance(self, core_angle: float):
        """Calculate the stray window reluctance.

        Applicability is limited to one horizontal Virtual Winding Window at the bottom and two horizontal Virtual Winding Windows at the top.

        :param core_angle: Angle of the core window
        :type core_angle: float
        :return: Reluctance of the stray window
        :rtype: float
        """
        window_w = self.core.geometry.window_w
        window_h = self.core.geometry.window_h
        core_inner_diameter = self.core.geometry.core_inner_diameter
        x_center = np.array([])
        y_center = np.array([])
        winding_width = np.array([])
        winding_height = np.array([])
        # TODO Extension to other Winding Window splits.
        x_center = np.append(x_center, (self.winding_windows[0].virtual_winding_windows[2].right_bound + \
                                        self.winding_windows[0].virtual_winding_windows[2].left_bound)/2 - core_inner_diameter/2 - window_w/2)
        x_center = np.append(x_center, (self.winding_windows[0].virtual_winding_windows[1].right_bound + \
                                        self.winding_windows[0].virtual_winding_windows[0].left_bound) / 2 - core_inner_diameter / 2 - window_w / 2)
        y_center = np.append(y_center, (self.winding_windows[0].virtual_winding_windows[2].bot_bound + \
                                        self.winding_windows[0].virtual_winding_windows[2].top_bound) / 2)
        y_center = np.append(y_center, (self.winding_windows[0].virtual_winding_windows[1].bot_bound + \
                                        self.winding_windows[0].virtual_winding_windows[1].top_bound) / 2)
        winding_width = np.append(winding_width, np.abs(self.winding_windows[0].virtual_winding_windows[2].right_bound - \
                                                        self.winding_windows[0].virtual_winding_windows[2].left_bound))
        winding_width = np.append(winding_width, np.abs(self.winding_windows[0].virtual_winding_windows[1].right_bound - \
                                                        self.winding_windows[0].virtual_winding_windows[0].left_bound))
        winding_height = np.append(winding_height, np.abs(np.abs(self.winding_windows[0].virtual_winding_windows[2].top_bound - \
                                                                 self.winding_windows[0].virtual_winding_windows[2].bot_bound)))
        winding_height = np.append(winding_height, np.abs(np.abs(self.winding_windows[0].virtual_winding_windows[1].top_bound - \
                                                                 self.winding_windows[0].virtual_winding_windows[1].bot_bound)))

        winding_sign_array = np.array([1, -1])
        return fr.r_stray_window(window_w, window_h, core_inner_diameter, x_center, y_center, winding_width, winding_height, winding_sign_array, core_angle)

    def log_reluctance_and_inductance(self) -> dict:
        """
        Log the reluctance calculations for each part of the core and air gaps.

        The log will include:
        - Reluctance for each core part.
        - Reluctance for each air gap.
        - Reluctance for top, bottom, and middle sections (if stray path or stacked core).
        - Total reluctance for the core.
        - Total reluctance for the air gaps.
        - Overall total reluctance.
        - Inductance matrix.
        """
        reluctance_log = {}

        # log core reluctance and log each part
        (total_core_reluctance, core_part_reluctance, core_top_reluctance, core_part_top_reluctances, core_bot_reluctance, core_part_bot_reluctances,
         core_middle_reluctance, core_parts_middle_reluctance, total_length) = self.calculate_core_reluctance()

        if not (self.stray_path or self.core.geometry.core_type == CoreType.Stacked):
            reluctance_log["core_sections"] = []
            for i, rel in enumerate(core_part_reluctance):
                reluctance_log["core_sections"].append({"core_part": i, "reluctance": rel})
            reluctance_log["total_core_reluctance"] = total_core_reluctance
        else:
            reluctance_log["core_top_sections"] = []
            reluctance_log["core_bottom_sections"] = []
            reluctance_log["core_middle_sections"] = []

            for i, rel in enumerate(core_part_top_reluctances):
                reluctance_log["core_top_sections"].append({"core_top_part": i, "reluctance": rel})
            reluctance_log["total_core_top_reluctance"] = core_top_reluctance

            for i, rel in enumerate(core_part_bot_reluctances):
                reluctance_log["core_bottom_sections"].append({"core_bottom_part": i, "reluctance": rel})
            reluctance_log["total_core_bottom_reluctance"] = core_bot_reluctance

            for i, rel in enumerate(core_parts_middle_reluctance):
                reluctance_log["core_middle_sections"].append({"core_middle_part": i, "reluctance": rel})
            reluctance_log["total_core_middle_reluctance"] = core_middle_reluctance

            # Sum up the top, bottom, and middle reluctances
            reluctance_log["total_core_reluctance"] = core_top_reluctance + core_bot_reluctance + core_middle_reluctance

        # log air gap reluctance and log each part
        (total_air_gap_reluctance, air_gaps_reluctance, total_airgap_top_reluctance, air_gaps_top_reluctance, total_airgap_bot_reluctance,
         air_gaps_bot_reluctance, total_air_gap_radial_reluctance, air_gap_radial_reluctance) = self.air_gaps_reluctance()

        if not (self.stray_path or self.core.geometry.core_type == CoreType.Stacked):
            reluctance_log["air_gaps"] = []
            for i, rel in enumerate(air_gaps_reluctance):
                reluctance_log["air_gaps"].append({"air_gap": i, "reluctance": rel})
            reluctance_log["total_air_gap_reluctance"] = total_air_gap_reluctance
        else:
            reluctance_log["air_gaps_top"] = []
            reluctance_log["air_gaps_bottom"] = []
            reluctance_log["air_gaps_radial"] = []

            for i, rel in enumerate(air_gaps_top_reluctance):
                reluctance_log["air_gaps_top"].append({"air_gap_top_part": i, "reluctance": rel})
            reluctance_log["total_air_gap_top_reluctance"] = total_airgap_top_reluctance

            for i, rel in enumerate(air_gaps_bot_reluctance):
                reluctance_log["air_gaps_bottom"].append({"air_gap_bottom_part": i, "reluctance": rel})
            reluctance_log["total_air_gap_bottom_reluctance"] = total_airgap_bot_reluctance

            for i, rel in enumerate(air_gap_radial_reluctance):
                reluctance_log["air_gaps_radial"].append({"air_gap_radial_part": i, "reluctance": rel})
            reluctance_log["total_air_gap_reluctance"] = total_airgap_top_reluctance + total_airgap_bot_reluctance + total_air_gap_radial_reluctance

        # Calculate overall total reluctance
        reluctance_log["overall_total_reluctance"] = reluctance_log["total_core_reluctance"] + reluctance_log["total_air_gap_reluctance"]

        # Log the inductance matrix from reluctance
        inductance_matrix = self.get_inductance_from_reluctance()

        # Convert the inductance matrix into a labeled dictionary
        inductance_dict = {}
        num_windings = inductance_matrix.shape[0]

        for i in range(num_windings):
            for j in range(num_windings):
                label = f"L{i + 1}{j + 1}"
                inductance_dict[label] = inductance_matrix[i, j]

        # Add this dictionary to the log
        reluctance_log["inductance_matrix_from_reluctance"] = inductance_dict

        # Save the reluctance log as a JSON file
        with open(self.file_data.reluctance_log_path, "w+", encoding='utf-8') as outfile:
            json.dump(reluctance_log, outfile, indent=2, ensure_ascii=False)

    def set_saturation_threshold(self, saturation_threshold: float = 0.7):
        """
        Set the reluctance model simulation limit.

        :param saturation_threshold: Value of saturation limit based on the material saturation flux density
        :type  saturation_threshold: float
        """
        self._saturation_threshold = saturation_threshold

    def get_saturation_threshold(self) -> bool:
        """
        Provide the saturation threshold for calculation.

        :return: Value of the saturation threshold
        :rtype:  float
        """
        return self._saturation_threshold

    def reluctance_model_pre_check(self, saturation_threshold: float = 0.7):
        """
        Check for possible saturation and consistency of measurement data with simulation results.

        :param saturation_threshold: Threshold for saturation (default is 70%).
        :type saturation_threshold: float
        """
        # Reluctance
        (core_reluctance, core_part_reluctance, core_top_reluctance, core_parts_top_reluctance, core_bot_reluctance, core_parts_bot_reluctance,
         core_middle_reluctance, core_parts_middle_reluctance, total_length) = self.calculate_core_reluctance()
        (total_airgap_reluctance, airgap_reluctance, total_airgap_top_reluctance, air_gaps_top_reluctance, total_airgap_bot_reluctance, air_gaps_bot_reluctance,
         total_air_gap_radial_reluctance, air_gap_radial_reluctance) = self.air_gaps_reluctance()
        # Single core and no stray path
        if self.core.geometry.core_type == CoreType.Single and not self.stray_path:
            # Calculate the total reluctance
            reluctance = core_reluctance + total_airgap_reluctance

            # Calculate MMF (Magneto-motive Force)
            total_mmf = 0
            for winding_number in range(len(self.windings)):
                turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)
                total_mmf += self.current[winding_number] * turns

            # Calculate Flux (Φ = MMF / Reluctance)
            total_flux = total_mmf / reluctance
            # Area
            core_cross_sectional_area = self.calculate_core_cross_sectional_area()

            # Magnetic flux density
            b_field = total_flux / core_cross_sectional_area

            # # Check for saturation and raise error if B-field exceeds threshold
            if abs(b_field) > saturation_threshold * self.core.material.b_sat:
                raise ValueError(f"Core saturation detected! B-field ({abs(b_field)} T) exceeds {saturation_threshold * 100}% of the saturation flux density"
                                 f" ({self.core.material.b_sat} T)."
                                 f"frequency: {self.frequency}"
                                 f"Currents: {self.current}"
                                 f"Phases: {self.phase_deg}"
                                 )

            logger.info(f"Reluctance model pre-check:\n"
                        f"    B-field: {b_field:.4f} T\n"
                        f"    Flux: {total_flux:.4f} Wb\n"
                        f"    Total Reluctance: {reluctance:.6e} A/Wb")

        else:
            # single core with stray path or stacked core
            if len(self.windings) == 2:
                if self.core.geometry.core_type == CoreType.Single and self.stray_path:
                    # Values for the reluctance matrix
                    r1 = core_top_reluctance + core_middle_reluctance + total_airgap_top_reluctance + total_air_gap_radial_reluctance
                    r2 = -1 * (core_middle_reluctance + total_air_gap_radial_reluctance)
                    r3 = -1 * (core_middle_reluctance + total_air_gap_radial_reluctance)
                    r4 = core_bot_reluctance + core_middle_reluctance + total_airgap_bot_reluctance + total_air_gap_radial_reluctance
                # stacked core
                elif self.core.geometry.core_type == CoreType.Stacked:
                    # Values for the reluctance matrix
                    r1 = core_top_reluctance + core_middle_reluctance + total_airgap_top_reluctance
                    r2 = -1 * core_middle_reluctance
                    r3 = -1 * core_middle_reluctance
                    r4 = core_bot_reluctance + core_middle_reluctance + total_airgap_bot_reluctance

                # Values for the winding matrix
                # Initialize
                N_11 = 0
                N_12 = 0
                N_21 = 0
                N_22 = 0
                vww_index = 0
                # Iterate over each winding window and virtual winding window to get the turns in the top and bot vww for every winding
                for ww in self.winding_windows:
                    for vww in ww.virtual_winding_windows:
                        for index, _ in enumerate(self.windings):
                            if vww_index == 0:
                                N_11 += vww.turns[index]
                            elif vww_index == 1:
                                N_12 += vww.turns[index]
                            elif vww_index == 2:
                                N_21 += vww.turns[index]
                            elif vww_index == 3:
                                N_22 += vww.turns[index]
                            vww_index += 1
                # Winding matrix
                winding_matrix = np.array([
                    [N_11, N_12],
                    [N_21, N_22]
                ])
                # Values for the current matrix
                i_1 = self.current[0]
                i_2 = self.current[1]

                # Reluctance matrix
                reluctance_matrix = np.array([
                    [r1, r2],
                    [r3, r4]
                ])
                # Current matrix. Takes no phase into account, everything is assumed with 180° phase shift.
                # The definition of currents i_1 and i_2 is same with the reluctance model basics from dissertation L. Keuck.
                # no factor '-1' needed in the reluctance model WHEN neglecting the phase information!
                current_matrix = np.array([
                    [i_1],
                    [i_2]
                ])
                # Calculate flux matrix
                flux_matrix = fr.calculate_flux_matrix(reluctance_matrix, winding_matrix, current_matrix)
                logger.info(f"Reluctance model pre-check {flux_matrix=}")
                # Extract flux values from the flux matrix
                flux_top = flux_matrix[0, 0]
                flux_bot = flux_matrix[1, 0]

                # Calculate the middle flux
                flux_middle = flux_top - flux_bot
                # Area
                core_cross_sectional_area = self.calculate_core_cross_sectional_area()

                # Calculate magnetic flux densities. For the saturation check, it is enough to check this in the center leg
                # as the flux would lead to different flux density in the tablet parts.
                # Note: Do not calculate losses, this will result in incorrect calculations!
                b_field_top = flux_top / core_cross_sectional_area
                b_field_bot = flux_bot / core_cross_sectional_area
                b_field_middle = flux_middle / core_cross_sectional_area

                if abs(b_field_top) > saturation_threshold * self.core.material.b_sat:
                    raise ValueError(f"Core saturation detected in top section! B-field ({abs(b_field_top)} T) exceeds "
                                     f"{saturation_threshold * 100}% of the saturation flux density ({self.core.material.b_sat} T). "
                                     f"Frequency: {self.frequency}, "
                                     f"Currents: {np.abs(self.current)}, "
                                     f"Phases: {self.phase_deg}."
                                     )

                if abs(b_field_bot) > saturation_threshold * self.core.material.b_sat:
                    raise ValueError(f"Core saturation detected in bottom section! B-field ({abs(b_field_bot)} T) exceeds "
                                     f"{saturation_threshold * 100}% of the saturation flux density ({self.core.material.b_sat} T). "
                                     f"Frequency: {self.frequency}, "
                                     f"Currents: {np.abs(self.current)}, "
                                     f"Phases: {self.phase_deg}."
                                     )

                if abs(b_field_middle) > saturation_threshold * self.core.material.b_sat:
                    raise ValueError(f"Core saturation detected in middle section! B-field ({abs(b_field_middle)} T) exceeds "
                                     f"{saturation_threshold * 100}% of the saturation flux density ({self.core.material.b_sat} T). "
                                     f"Frequency: {self.frequency}, "
                                     f"Currents: {np.abs(self.current)}, "
                                     f"Phases: {self.phase_deg}."
                                     )

                logger.info(f"B-field Top: {b_field_top:.4f} T")
                logger.info(f"B-field Bottom: {b_field_bot:.4f} T")
                logger.info(f"B-field Middle: {b_field_middle:.4f} T")
            else:
                # 2 windings in the upper core part is not supported.
                if self.core.geometry.core_type == CoreType.Stacked or self.stray_path:
                    # Raise a warning if there are more than 2 windings in a stacked core with stray path
                    raise Warning("Warning: More than two windings detected in a stacked core with a stray path. "
                                  "This configuration is not fully supported.")

        logger.info("Reluctance model pre-check passed.")

    def get_inductance_from_reluctance(self):
        """
        Calculate the inductance matrix from the reluctance values of the core and air gaps.

        Returns: The inductance matrix calculated from the reluctance values.
        """
        # Reluctance
        (core_reluctance, core_part_reluctance, core_top_reluctance, core_parts_top_reluctance, core_bot_reluctance, core_parts_bot_reluctance,
         core_middle_reluctance, core_parts_middle_reluctance, total_length) = self.calculate_core_reluctance()
        (total_airgap_reluctance, airgap_reluctance, total_airgap_top_reluctance, air_gaps_top_reluctance, total_airgap_bot_reluctance,
         air_gaps_bot_reluctance,
         total_air_gap_radial_reluctance, air_gap_radial_reluctance) = self.air_gaps_reluctance()
        # Single core Inductance (no stray path)
        if self.core.geometry.core_type == CoreType.Single and not self.stray_path:
            # Calculate the total reluctance
            reluctance = core_reluctance + total_airgap_reluctance
            # Initialize the inductance matrix
            num_windings = len(self.windings)
            inductance_matrix = np.zeros((num_windings, num_windings))
            # Calculate self-inductance and mutual inductance
            for i in range(num_windings):
                if self.windings[i].parallel:
                    turns_i = 1  # For parallel windings, the effective turns is considered as 1
                else:
                    turns_i = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, i)

                for j in range(num_windings):
                    if self.windings[j].parallel:
                        turns_j = 1  # For parallel windings, the effective turns is considered as 1
                    else:
                        turns_j = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, j)

                    if i == j:
                        # Self-inductance
                        inductance_matrix[i, j] = (turns_i ** 2) / reluctance
                    else:
                        # Mutual inductance
                        inductance_matrix[i, j] = (turns_i * turns_j) / reluctance
            logger.info(f"Inductance Matrix from reluctance: {inductance_matrix}")
            return inductance_matrix
        else:
            # Initialize the inductance matrix
            num_windings = len(self.windings)
            inductance_matrix = np.zeros((num_windings, num_windings))
            # top and bot reluctance
            top_reluctance = core_top_reluctance + total_airgap_top_reluctance + core_middle_reluctance + total_air_gap_radial_reluctance
            bot_reluctance = core_bot_reluctance + total_airgap_bot_reluctance + core_middle_reluctance + total_air_gap_radial_reluctance
            # Initialize arrays to store the number of turns in the top and bottom windows for each winding
            turns_top = [0] * num_windings
            turns_bottom = [0] * num_windings
            # stacked core
            if self.core.geometry.core_type == CoreType.Stacked:
                # Distribute turns across the top and bottom windows based on their order
                for ww_index, ww in enumerate(self.winding_windows):
                    for vww in ww.virtual_winding_windows:
                        # Aggregate the turns for each winding based on its position in the list
                        for index, turns in enumerate(vww.turns):
                            if ww_index == 0:  # First window is the top
                                turns_top[index] += turns
                            elif ww_index == 1:  # Second window is the bottom
                                turns_bottom[index] += turns
            # single core with stray path
            elif self.core.geometry.core_type == CoreType.Single and self.stray_path:
                vww_index = 0
                for ww in self.winding_windows:
                    for vww in ww.virtual_winding_windows:
                        for index in range(num_windings):
                            if vww_index == 0:
                                turns_top[index] += vww.turns[index]
                            elif vww_index == 1:
                                turns_bottom[index] += vww.turns[index]
                        vww_index += 1
            # Calculate self-inductance and mutual inductance
            for i in range(num_windings):
                # Handling turns for parallel windings
                if self.windings[i].parallel:
                    turns_i_top = 1 if turns_top[i] > 0 else 0
                    turns_i_bottom = 1 if turns_bottom[i] > 0 else 0
                else:
                    turns_i_top = turns_top[i]
                    turns_i_bottom = turns_bottom[i]

                for j in range(num_windings):
                    if self.windings[j].parallel:
                        turns_j_top = 1 if turns_top[j] > 0 else 0
                        turns_j_bottom = 1 if turns_bottom[j] > 0 else 0
                    else:
                        turns_j_top = turns_top[j]
                        turns_j_bottom = turns_bottom[j]

                    if i == j:
                        # Self-inductance
                        inductance_matrix[i, j] = (turns_i_top ** 2 / top_reluctance) + (turns_i_bottom ** 2 / bot_reluctance)
                    else:
                        # Mutual inductance
                        inductance_matrix[i, j] = (turns_i_top * turns_j_top / top_reluctance) + (turns_i_bottom * turns_j_bottom / bot_reluctance)
            logger.info(f"Inductance Matrix from reluctance: {inductance_matrix}")
            return inductance_matrix

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -
    # Post-Processing --- Capacitance extraction---
    def get_capacitance_of_inductor_component(self, freq_for_mesh: float = 0.0, show_visual_outputs: bool = False, show_equivalent_circuit: bool = False,
                                              plot_interpolation: bool = False, show_fem_simulation_results: bool = False, benchmark: bool = False,
                                              save_to_excel: bool = False):
        """
        Needed for finding parasitic capacitance of an inductor. A represent the first turn, B represents the last turn. e represents the core.

        A--.------.---A
           |      |
           |      |
           |      c1
           |      |
           |      |
        B--|------.---B
           |      |
           c2     c3
           |      |
        E--.-----.----E

        :param freq_for_mesh: the frequency is used here for generating the mesh
        :type freq_for_mesh: float = 0.0
        :param show_visual_outputs: show the electrostatic model before simulation
        :type show_visual_outputs: bool, optional
        :param show_equivalent_circuit: show the equivalent circuit of inductor
        :type show_equivalent_circuit: bool
        :param plot_interpolation: if True, plot the interpolation between the provided values for the material.
        :type plot_interpolation: bool
        :param show_fem_simulation_results: if True, show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        :param save_to_excel: save the result to excel file.
        :type save_to_excel: bool
        """
        potentials = ff.get_defined_potentials("inductor")
        m = ff.generate_voltage_matrix("inductor", potentials)  # 3×3 matrix

        # 2️⃣ Run simulations and collect energies
        energies = []
        self.simulation_type = SimulationType.ElectroStatic

        num_turns = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, 0)

        for idx, (A, B, E) in enumerate(potentials):
            voltages = [ff.distribute_potential_linearly(A, B, num_turns)]
            self.create_model(freq=freq_for_mesh, pre_visualize_geometry=show_visual_outputs, save_png=False, skin_mesh_factor=0.5)

            self.electrostatic_simulation(voltage=voltages, core_voltage=E, ground_outer_boundary=False, plot_interpolation=plot_interpolation,
                                          show_fem_simulation_results=show_fem_simulation_results, benchmark=benchmark, save_to_excel_file=save_to_excel)

            with open(self.file_data.electrostatic_results_log_path, "r") as f:
                energy = json.load(f)["energy"]["stored_component"]
            logger.info(f" → Stored Electrostatic Energy (case {idx + 1}): {energy:.4e} J")
            energies.append(energy)

        # 3️⃣ Solve for capacitance
        c_vec = ff.solve_capacitance(m, np.array(energies))
        logger.info("--- Capacitance Results ---")
        labels = ["C(A‑B)", "C(A‑0)", "C(B‑0)"]

        for lbl, val in zip(labels, c_vec):
            logger.info(f"{lbl}: {val:.4e} F")

        # 4️⃣ Compute total C_AB
        c_ab, c_ae, c_be = c_vec
        c_ab_stray = c_ab + (c_ae * c_be) / (c_ae + c_be)
        logger.info(f"→ C_AB (incl. parasitic): {c_ab_stray:.4e} F")

        if show_equivalent_circuit:
            d = ff.draw_capacitive_equivalent_circuit_of_inductor(c_vec)
            d.draw()
            os.makedirs(self.file_data.e_m_values_folder_path, exist_ok=True)
            figure_path = os.path.join(self.file_data.e_m_values_folder_path, "capacitive_equivalent_circuit_of_inductor.pdf")
            d.save(figure_path)
            logger.info(f"Equivalent circuit saved to {figure_path}")

        return c_vec

    def get_stray_capacitance_of_inductor_component(self, freq_for_mesh: float = 0.0, show_visual_outputs: bool = False, plot_interpolation: bool = False,
                                                    show_fem_simulation_results: bool = True, benchmark: bool = False, save_to_excel: bool = False):
        """
        Compute the stray (parasitic) capacitance of an inductor via a single electrostatic simulation.

        Assumes a 1V potential applied across the windings. The effect of the core is ignored.

        :param freq_for_mesh: the frequency is used here for generating the mesh
        :type freq_for_mesh: float = 0.0
        :param show_visual_outputs: show the electrostatic model before simulation
        :type show_visual_outputs: bool, optional
        :param plot_interpolation: if True, plot the interpolation between the provided values for the material.
        :type plot_interpolation: bool
        :param show_fem_simulation_results: if True, show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        :param save_to_excel: save the result to excel file.
        :type save_to_excel: bool
        """
        # Define terminal voltages for the simulation
        v_a = 1
        v_b = 0

        # Set the simulation type to ElectroStatic
        self.simulation_type = SimulationType.ElectroStatic

        # Number of turns (assumes one winding)
        winding_index = 0
        num_turns = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, winding_index)

        # Linear voltage distribution from V_A to V_B across the turns
        winding_voltages = [v_a - (v_a - v_b) * j / (num_turns - 1) for j in range(num_turns)]

        # Format the voltages for FEMMT
        voltages = [winding_voltages]
        self.create_model(freq=freq_for_mesh, pre_visualize_geometry=show_visual_outputs, save_png=False, skin_mesh_factor=0.5)
        # Run the electrostatic FEM simulation
        self.electrostatic_simulation(voltage=voltages, core_voltage=None, ground_outer_boundary=False, plot_interpolation=plot_interpolation,
                                      show_fem_simulation_results=show_fem_simulation_results, benchmark=benchmark, save_to_excel_file=save_to_excel)

        # Retrieve stored electrostatic energy from the log
        log_path = self.file_data.electrostatic_results_log_path
        with open(log_path, "r", encoding='utf-8') as f:
            log = json.load(f)
        energy = log["energy"]["stored_component"]

        logger.info(f"  → Stored Electrostatic Energy: {energy:.4e} J")

        # Compute stray capacitance using: C = 2W / (V^2), with V = 1V ⇒ C = 2W
        c_ab_stray = 2 * energy

        logger.info("\n--- Capacitance Results ---")
        logger.info(f"→ Total C_AB: {c_ab_stray:.4e} F")

        return c_ab_stray

    def get_capacitance_of_transformer(self, freq_for_mesh: float = 0.0, c_meas_open: float | None = None,
                                       c_meas_short: float | None = None, measured_capacitances: tuple | list | None = None,
                                       flip_the_sec_terminal: bool = False, show_visual_outputs: bool = False, show_equivalent_circuit: bool = False,
                                       plot_interpolation: bool = False, show_fem_simulation_results: bool = False, benchmark: bool = False,
                                       save_to_excel: bool = False, show_plot_comparison: bool = True):
        r"""
        Get 10 parasitic capacitance of a transformer.

        Perform 10 electrostatic simulations and calculate the 10 parasitic capacitance through W = 0.5 CV^2.

        A--.------.-----c4--------.------.------C
           |      |  \          / |      |
           |      |    c5   c6    |      |
           |      c1     \/       c2     |
           |      |     /    \    |      |
           |      |  /         \  |      |
        B--|------.-----c3--------.------|------D
           |      |               |      |
           c7     c8              c10    c9
           |      |               |      |
        E--.-----.-----------------------.------E

        The result can be compared to the results obtain from the measurement.

        :param freq_for_mesh: the frequency is used here for generating the mesh
        :type freq_for_mesh: float = 0.0
        :param c_meas_open: measured open-circuit capacitance provided by the user.
        :type c_meas_open: float
        :param c_meas_short: measured short-circuit capacitance provided by the user.
        :type c_meas_short: float
        :param measured_capacitances: measured 10 capacitances provided by the user.
        :type measured_capacitances: float
        :param flip_the_sec_terminal: flip the terminal C and D of the secondary.
        :type flip_the_sec_terminal: bool
        :param show_visual_outputs: show the electrostatic model before simulation
        :type show_visual_outputs: bool, optional
        :param show_equivalent_circuit: show the equivalent circuit of transformer
        :type show_equivalent_circuit: bool
        :param plot_interpolation: if True, plot the interpolation between the provided values for the material.
        :type plot_interpolation: bool
        :param show_fem_simulation_results: if True, show the simulation results after the simulation has finished
        :type show_fem_simulation_results: bool
        :param benchmark: Benchmark simulation (stop time). Defaults to False.
        :type benchmark: bool
        :param save_to_excel: save the result to excel file.
        :type save_to_excel: bool
        :param show_plot_comparison: compare between the simulation and measurement results.
        :type show_plot_comparison: bool
        """
        potentials = ff.get_defined_potentials('transformer')
        m = ff.generate_voltage_matrix("transformer", potentials, flip_the_sec_terminal)

        w_e = []  # Electrostatic energies for each case
        # Set the simulation type to ElectroStatic before running the open-circuit simulations
        self.simulation_type = SimulationType.ElectroStatic
        # Get number of turns for both windings
        num_turns_w1 = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, 0)
        num_turns_w2 = ff.get_number_of_turns_of_winding(self.winding_windows, self.windings, 1)
        # Run electrostatic simulation
        for i, (A, B, C, D) in enumerate(potentials):
            # Interpolate voltages across both windings
            voltages_winding_1 = ff.distribute_potential_linearly(A, B, num_turns_w1)
            voltages_winding_2 = ff.distribute_potential_linearly(C, D, num_turns_w2)
            # Run electrostatic simulation
            self.create_model(freq=freq_for_mesh, pre_visualize_geometry=show_visual_outputs, save_png=False, skin_mesh_factor=0.5)
            self.electrostatic_simulation(voltage=[voltages_winding_1, voltages_winding_2], core_voltage=0, ground_outer_boundary=False,
                                          plot_interpolation=plot_interpolation, show_fem_simulation_results=show_fem_simulation_results,
                                          benchmark=benchmark, save_to_excel_file=save_to_excel)
            # Read energy log
            log_path = self.file_data.electrostatic_results_log_path
            with open(log_path, "r", encoding="utf-8") as f:
                log = json.load(f)
                energy = log["energy"]["stored_component"]

            logger.info(f"  → Stored Electrostatic Energy (Scenario {i + 1}): {energy:.4e} J")
            w_e.append(energy)

        c_vec = ff.solve_capacitance(m, np.array(w_e))
        logger.info("\n--- Capacitance Coefficients (Transformer) ---")
        for idx, c_val in enumerate(c_vec):
            logger.info(f"C[{idx + 1}]: {c_val:.4e} F")

        # ------------------------------------------------------------------
        # 0) internal mapping of the 10 connection sums
        # ------------------------------------------------------------------
        if measured_capacitances is not None:
            ff.compare_and_plot_connection_capacitance_of_transformer(c_vec, measured_capacitance=measured_capacitances, show_plot=show_plot_comparison)
        # ------------------------------------------------------------------
        # 1) open circuit capacitance
        # ------------------------------------------------------------------
        c_sim_open = ff.get_open_circuit_capacitance(c_vec=c_vec, num_turns_w1=num_turns_w1, num_turns_w2=num_turns_w2)
        logger.info(f"\n→ Calculated Open Capacitance (C_sim_open): {c_sim_open:.4e} F")
        # ------------------------------------------------------------------
        # 2) short circuit capacitance
        # ------------------------------------------------------------------
        c_sim_short = ff.get_short_circuit_capacitance(c_vec=c_vec)
        logger.info(f"\n→ Calculated short Capacitance (C_sim_short): {c_sim_short:.4e} F")

        # comparison
        if show_plot_comparison and (c_meas_open is not None or c_meas_short is not None):
            ff.plot_open_and_short_comparison(c_sim_open, c_sim_short, c_meas_open, c_meas_short)

        # show equivalent circuit
        if show_equivalent_circuit:
            d = ff.draw_capacitive_equivalent_circuit_of_transformer(c_vec)
            d.draw()
            os.makedirs(self.file_data.e_m_values_folder_path, exist_ok=True)
            figure_path = os.path.join(self.file_data.e_m_values_folder_path, "capacitive_equivalent_circuit_of_transformer.pdf")
            d.save(figure_path)
            logger.info(f"Equivalent circuit saved to {figure_path}")

        return c_vec

    def get_inductances(self, I0: float, op_frequency: float = 0, skin_mesh_factor: float = 1,
                        visualize_last_fem_simulation: bool = False, silent: bool = False, compare_with_inductance_from_reluctance: bool = False):
        """
        Get inductance values for 2- and 3-winding transformer.

        Perform 'open' simulations with input current for each winding and calculates the inductance matrix and the primary concentrated equivalent circuit.

        * 2 winding transformer:
            - inductance matrix: L_1_1, L_2_2 and M
            - primary concentrated equivalent circuits: n_conc, L_s_conc and L_h_conc

        * 3 winding transformer
            - inductance matrix: L_1_1, L_2_2, L_3_3, M_12, M_13 and M_23
            - Stray Inductance with 'Turns Ratio' n as 'Transformation Ratio' n2 and n3: L_s1, L_s2, L_s3 and L_h

        :param visualize_last_fem_simulation: Show last FEM simulation result. Defaults to False.
        :type visualize_last_fem_simulation: bool
        :param skin_mesh_factor: Skin-depth mesh factor used for geometry generation and the excitation sweep.
        :type skin_mesh_factor: float
        :param I0: exciting peak current in A. For all transformers, this value is used in all windings.
        :type I0: float
        :param op_frequency: operating frequency in Hz
        :type op_frequency: float
        :param silent: True for not terminal output
        :type silent: bool
        :param compare_with_inductance_from_reluctance: False default
        :type silent: bool
        """
        if len(self.windings) == 1:
            raise NotImplementedError("For inductor, this function will not be implemented. "
                                      "See 'flux_over_current' in 'log_electro_magnetic.json' ")

        else:
            # Data-generation with FEM simulations
            self.high_level_geo_gen(frequency=op_frequency, skin_mesh_factor=skin_mesh_factor)
            frequencies, currents, phases = ff.create_open_circuit_excitation_sweep(I0, len(self.windings), op_frequency)
            self.excitation_sweep(frequency_list=frequencies, current_list_list=currents, phi_deg_list_list=phases,
                                  show_last_fem_simulation=visualize_last_fem_simulation, skin_mesh_factor=skin_mesh_factor,
                                  perform_saturation_pre_check=False)

            # Post-Processing
            log = self.read_log()
            self_inductances = ff.get_self_inductances_from_log(log)
            flux_linkages = ff.get_flux_linkages_from_log(log)
            coupling_matrix = ff.get_coupling_matrix(flux_linkages)
            mean_coupling_factors = ff.get_mean_coupling_factors(coupling_matrix)
            inductance_matrix = ff.get_inductance_matrix(self_inductances, mean_coupling_factors, coupling_matrix)

            if not silent:
                ff.visualize_self_inductances(self_inductances, flux_linkages)
                ff.visualize_self_resistances(self_inductances, flux_linkages, op_frequency)
                ff.visualize_flux_linkages(flux_linkages)
                # visualize_coupling_factors(coupling_matrix)
                ff.visualize_mean_coupling_factors(mean_coupling_factors)
                # visualize_mean_mutual_inductances(inductance_matrix)
                # visualize_mutual_inductances(self_inductances, coupling_matrix)
                ff.visualize_inductance_matrix(inductance_matrix)
                # Read the inductance matrix from the log file
            if compare_with_inductance_from_reluctance:
                # Extract the real part of the inductance matrix using the existing visualization function
                inductance_matrix = np.array(inductance_matrix)
                inductance_matrix_real = inductance_matrix.real

                # Read the inductance matrix from the log file
                log_file_path = self.file_data.reluctance_log_path

                if os.path.exists(log_file_path):
                    with open(log_file_path, 'r') as f:
                        log_data = json.load(f)

                    # Dynamically create the inductance matrix from the log data
                    inductance_matrix_log = np.zeros((len(self.windings), len(self.windings)))
                    for i in range(len(self.windings)):
                        for j in range(len(self.windings)):
                            label = f"L{i + 1}{j + 1}"
                            inductance_matrix_log[i, j] = log_data["inductance_matrix_from_reluctance"].get(label, 0)

                    # Print the inductance matrix from reluctance
                    logger.info("\nInductance Matrix from Reluctance Calculation:")
                    ff.visualize_inductance_matrix(inductance_matrix_log)

                    # Prepare data for plotting
                    labels = []
                    fem_values = []
                    reluctance_values = []
                    relative_errors = []
                    for i in range(len(self.windings)):
                        for j in range(len(self.windings)):
                            label = f"L{i + 1}{j + 1}"
                            labels.append(label)
                            fem_value = inductance_matrix_real[i, j]
                            reluctance_value = inductance_matrix_log[i, j]
                            fem_values.append(fem_value)
                            reluctance_values.append(reluctance_value)

                            # Calculate the relative error in percentage
                            if reluctance_value != 0:
                                relative_error = ((reluctance_value - fem_value) / fem_value) * 100
                                relative_errors.append(relative_error)

                    # Plot the inductance values
                    plt.figure(figsize=(10, 6))
                    plt.scatter(labels, fem_values, color='blue', label='get_Inductance')
                    plt.scatter(labels, reluctance_values, color='red', label='get_inductance_from_reluctance')
                    plt.title('Comparison of Inductance Values (get_inductance vs get_inductance_from_reluctance)')
                    plt.xlabel('Inductance Label')
                    plt.ylabel('Inductance (H)')
                    plt.legend()
                    plt.grid(True)
                    plt.show()

                    # Plot relative error
                    # differences = np.array(fem_values) - np.array(reluctance_values)
                    plt.figure(figsize=(10, 6))
                    # plt.bar(labels, relative_errors, color='purple')
                    plt.scatter(labels, relative_errors, color='purple', s=100, label='Relative Error (%)')
                    plt.title('Relative error get_inductance and get_inductance_from_reluctance Values')
                    plt.xlabel('Inductance Label')
                    plt.ylabel('Relative Error (%)')
                    plt.grid(True)
                    plt.show()

                else:
                    logger.info(f"Log file not found at {log_file_path}. Skipping comparison.")

        if len(self.windings) == 2:
            # Self inductances. Only real parts are taken into account, this is for the LOSSLESS equivalent circuit.
            self.L_1_1 = self_inductances[0].real
            self.L_2_2 = self_inductances[1].real

            # Main/Counter Inductance
            self.M = inductance_matrix[0][1].real

            # Mean coupling factor
            k = mean_coupling_factors[0][1]

            # Stray Inductance concentrated on Primary Side
            self.n_conc = self.M / self.L_2_2
            self.L_s_conc = (1 - k ** 2) * self.L_1_1
            self.L_h_conc = self.M ** 2 / self.L_2_2

            logger.info(f"\n"
                        f"Lossless T-ECD (primary side concentrated):\n"
                        f"[Under-determined System: n := M / L_2_2  -->  L_s2 = L_2_2 - M / n = 0]\n"
                        f"    - Transformation Ratio: n\n"
                        f"    - (Primary) Stray Inductance: L_s1\n"
                        f"    - Primary Side Main Inductance: L_h\n"
                        f"n := M / L_2_2 = k * Sqrt(L_1_1 / L_2_2) = {self.n_conc}\n"
                        f"L_s1 = (1 - k^2) * L_1_1 = {self.L_s_conc}\n"
                        f"L_h = M^2 / L_2_2 = k^2 * L_1_1 = {self.L_h_conc}"
                        )

            inductance = TransformerInductance(l_h_conc=self.L_h_conc, l_s_conc=self.L_s_conc, n_conc=self.n_conc,
                                               M=self.M, L_1_1=self.L_1_1, L_2_2=self.L_2_2,)
            return dataclasses.asdict(inductance)

        if len(self.windings) == 3:
            # Self inductances. Only real parts are taken into account, this is for the LOSSLESS equivalent circuit.
            self.L_1_1 = self_inductances[0].real
            self.L_2_2 = self_inductances[1].real
            self.L_3_3 = self_inductances[2].real

            # Main/Counter Inductance
            self.M_12 = inductance_matrix[0][1].real
            self.M_13 = inductance_matrix[0][2].real
            self.M_23 = inductance_matrix[1][2].real

            # Stray Inductance with 'Turns Ratio' n as 'Transformation Ratio' n2 and n3
            self.L_s1 = self.L_1_1 - (self.M_12 * self.M_13) / self.M_23
            self.L_s2 = self.L_2_2 - (self.M_12 * self.M_23) / self.M_13
            self.L_s3 = self.L_3_3 - (self.M_13 * self.M_23) / self.M_12
            self.L_h = (self.M_12 * self.M_13) / self.M_23
            self.n_12 = np.sqrt(self.L_1_1 / self.L_2_2)  # self.M_13 / self.M_23
            self.n_13 = np.sqrt(self.L_1_1 / self.L_3_3)  # self.M_12 / self.M_23
            self.n_23 = np.sqrt(self.L_2_2 / self.L_3_3)

            # Shortcut Inductances
            self.L_s12 = self.L_s1 + self.n_12 ** 2 * self.L_s2
            self.L_s13 = self.L_s1 + self.n_13 ** 2 * self.L_s3
            self.L_s23 = self.L_s2 + (self.n_13 / self.n_12) ** 2 * self.L_s3

            logger.info(f"\n"
                        f"Lossless T-ECD (Lh on primary side):\n"
                        f"    - Primary Side Stray Inductance: L_s1\n"
                        f"    - Secondary Side Stray Inductance: L_s2\n"
                        f"    - Tertiary Side Stray Inductance: L_s3\n"
                        f"    - Transformation Ratio with respect to the primary and the Secondary: n2\n"
                        f"    - Transformation Ratio with respect to the primary and the Tertiary: n3\n"
                        f"    - Primary Side Main Inductance: L_h\n"
                        f"L_s1 = L_1_1 - M_12 * M_13 / M_23 = {self.L_s1}\n"
                        f"L_s2 = L_2_2 - M_12 * M_23 / M_13 = {self.L_s2}\n"
                        f"L_s3 = L_3_3 - M_13 * M_23 / M_12 = {self.L_s3}\n"
                        f"n_12 = np.sqrt(self.L_1_1/self.L_2_2) = {self.n_12}\n"
                        f"n_13 = np.sqrt(self.L_1_1/self.L_3_3) = {self.n_13}\n"
                        f"n_23 = np.sqrt(self.L_2_2/self.L_3_3) = {self.n_23}\n"
                        f"L_h = M_12 * M_13 / M_23 = {self.L_h}\n\n"
                        f"Shortcut Inductances L_snm measured on winding n with short applied to winding m\n"
                        f"L_s12 = L_s1 + n_12**2 * L_s2 = {self.L_s12}\n"
                        f"L_s13 = L_s1 + n_13**2 * L_s3 = {self.L_s13}\n"
                        f"L_s23 = L_s2 + (n_13/n_12)**2 * L_s3 = {self.L_s23}\n"
                        )

            inductances = ThreeWindingTransformerInductance(M_12=self.M_12, M_13=self.M_13, M_23=self.M_23,
                                                            L_s1=self.L_s1, L_s2=self.L_s2, L_s3=self.L_s3,
                                                            L_h=self.L_h,
                                                            n_12=self.n_12, n_13=self.n_13, n_23=self.n_23,
                                                            L_s12=self.L_s12, L_s13=self.L_s13, L_s23=self.L_s23)
            # self.compare_and_plot_inductance_matrices()
            return dataclasses.asdict(inductances)

    def write_electro_magnetic_parameter_pro(self):
        """
        Write materials and other parameters to the "Parameter.pro" file.

        This file is generated by python and is read by gmsh to hand over some parameters.

        Source for the parameters is the MagneticComponent object.
        """
        text_file = open(os.path.join(self.file_data.electro_magnetic_folder_path, "Parameter.pro"), "w")

        # Magnetic Component Type
        if self.component_type == ComponentType.Inductor:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        if self.component_type == ComponentType.Transformer:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        if self.component_type == ComponentType.IntegratedTransformer:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        if self.simulation_type == SimulationType.FreqDomain:
            text_file.write("Flag_Freq_Domain = 1;\n")
            text_file.write("Flag_Time_Domain = 0;\n")
            text_file.write("Flag_Static = 0;\n")
            if self.visualization_mode == VisualizationMode.Stream or self.visualization_mode == VisualizationMode.Post:
                text_file.write("Flag_Stream_Visualization = 1;\n")
            else:
                text_file.write("Flag_Stream_Visualization = 0;\n")

        if self.simulation_type == SimulationType.TimeDomain:
            text_file.write("Flag_Time_Domain = 1;\n")
            text_file.write("Flag_Freq_Domain = 0;\n")
            text_file.write("Flag_Static = 0;\n")
            # Needed for visualization
            if self.visualization_mode == VisualizationMode.Stream:
                text_file.write("Flag_Stream_Visualization = 1;\n")
            else:
                text_file.write("Flag_Stream_Visualization = 0;\n")
        if self.simulation_type == SimulationType.ElectroStatic:
            text_file.write("Flag_Static = 1;\n")
            text_file.write("Flag_Freq_Domain = 0;\n")
            text_file.write("Flag_Time_Domain = 0;\n")

        # Frequency
        text_file.write("Freq = %s;\n" % self.frequency)
        text_file.write(f"delta = {self.delta};\n")
        # time domain parameters
        if self.simulation_type == SimulationType.TimeDomain:
            text_file.write(f"T = {self.time_period};\n")
            text_file.write(f"time0 = {self.initial_time};\n")
            text_file.write(f"timemax = {self.max_time};\n")
            text_file.write(f"NbStepsPerPeriod = {self.nb_steps_per_period};\n")
            text_file.write(f"NbSteps = {self.nb_steps};\n")
            text_file.write(f"delta_t = {self.step_time};\n")
            time_values_str = ', '.join(map(str, self.time))
            text_file.write(f"TimeList = {{{time_values_str}}};\n")  # TimeList is interpolated with current lists in the solver

        # Conductor specific definitions
        for winding_number in range(len(self.windings)):
            # -- Control Flags --
            if self.flag_excitation_type == 'current':
                text_file.write("Flag_ImposedVoltage = 0;\n")
            if self.flag_excitation_type == 'voltage':
                text_file.write("Flag_ImposedVoltage = 1;\n")
            if self.windings[winding_number].conductor_type == ConductorType.RoundLitz:
                text_file.write(f"Flag_HomogenisedModel_{winding_number + 1} = 1;\n")
            else:
                text_file.write(f"Flag_HomogenisedModel_{winding_number + 1} = 0;\n")

            # -- Geometry --
            # Core Parts
            text_file.write(f"nCoreParts = {len(self.mesh.plane_surface_core)};\n")

            turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)

            if self.windings[winding_number].parallel:
                text_file.write(f"NbrCond_{winding_number + 1} = 1;\n")
                text_file.write(f"AreaCell_{winding_number + 1} = {self.windings[winding_number].a_cell * turns};\n")
            else:
                text_file.write(f"NbrCond_{winding_number + 1} = {turns};\n")
                text_file.write(f"AreaCell_{winding_number + 1} = {self.windings[winding_number].a_cell};\n")

            # relative permittivity
            # Turn insulation is not implemented yet for RectangularSolid
            # Or if the turn insulation is not drawn
            if self.windings[winding_number].conductor_type == ConductorType.RectangularSolid or not self.insulation.turn_ins:
                text_file.write(f"er_turns_insulation_{winding_number + 1} = 1.0;\n")
            else:
                text_file.write(f"er_turns_insulation_{winding_number + 1} = {self.insulation.er_turn_insulation[winding_number]};\n")

            # For stranded Conductors:
            # text_file.write(f"NbrstrandedCond = {self.turns};\n")  # redundant
            if self.windings[winding_number].conductor_type == ConductorType.RoundLitz:
                text_file.write(f"NbrStrands_{winding_number + 1} = {self.windings[winding_number].n_strands};\n")
                text_file.write(f"Fill_{winding_number + 1} = {self.windings[winding_number].ff};\n")
                # ---
                # Litz Approximation Coefficients were created with 4 layers
                # That's why here a hard-coded 4 is implemented
                # text_file.write(f"NbrLayers{num+1} = {self.n_layers[num]};\n")
                text_file.write(f"NbrLayers_{winding_number + 1} = 4;\n")

            text_file.write(f"Rc_{winding_number + 1} = {self.windings[winding_number].conductor_radius};\n")

            # -- Excitation --
            # Imposed current, current density or voltage
            if self.flag_excitation_type == 'current':

                if self.simulation_type == SimulationType.FreqDomain:
                    text_file.write(f"Val_EE_{winding_number + 1} = {abs(self.current[winding_number])};\n")
                if self.simulation_type == SimulationType.TimeDomain:
                    current_values_str = ', '.join(map(str, self.current[winding_number]))
                    text_file.write(f"CurrentList_{winding_number + 1} = {{{current_values_str}}};\n")
                    text_file.write(f"Val_EE_{winding_number + 1} = 1;\n")

                text_file.write(f"Phase_{winding_number + 1} = {np.deg2rad(self.phase_deg[winding_number])};\n")
                text_file.write(f"Parallel_{winding_number + 1} = {int(self.windings[winding_number].parallel is True)};\n")

            if self.flag_excitation_type == 'current_density':
                text_file.write(f"Val_EE_{winding_number + 1} = {self.current_density[winding_number]};\n")
                raise NotImplementedError

            logger.info(f"Cell surface area: {self.windings[winding_number].a_cell}, "
                        f"Reduced frequency: {self.red_freq[winding_number]}")

            if self.red_freq[winding_number] > self.max_reduced_frequency and self.windings[winding_number].conductor_type == ConductorType.RoundLitz:
                # TODO: Allow higher reduced frequencies
                logger.info(f"Litz Coefficients only implemented for X<={self.max_reduced_frequency}")
                raise Warning("Reduced frequency exceeds limit for Litz Coefficients.")
            # Reduced Frequency
            text_file.write(f"Rr_{winding_number + 1} = {self.red_freq[winding_number]};\n")

            # Material Properties
            # Conductor Material
            text_file.write(f"sigma_winding_{winding_number + 1} = {self.windings[winding_number].cond_sigma};\n")

        # Nature Constants
        text_file.write("mu0 = 4.e-7 * Pi;\n")
        text_file.write("nu0 = 1 / mu0;\n")
        text_file.write(f"e0 = {epsilon_0};\n")
        if self.insulation.er_layer_insulation is not None:
            text_file.write(f"er_layer_insulation = {self.insulation.er_layer_insulation};\n")
        else:
            text_file.write("er_layer_insulation = 1.0;\n")
        text_file.write(f"er_bobbin = {self.insulation.er_bobbin};\n")

        # Core Material
        text_file.write(f"mur = {self.core.material.mu_r_abs};\n")  # mur is predefined to a fixed value
        if self.core.material.permeability_type == PermeabilityType.FromData:
            text_file.write("Flag_Permeability_From_Data = 1;\n")  # mur is predefined to a fixed value
        else:
            text_file.write("Flag_Permeability_From_Data = 0;\n")  # mur is predefined to a fixed value
        if self.core.material.permeability_type == PermeabilityType.FixedLossAngle:
            # Real part of complex permeability
            text_file.write(f"mur_real = {self.core.material.mu_r_abs * np.cos(np.deg2rad(self.core.material.phi_mu_deg))};\n")
            # Imaginary part of complex permeability
            text_file.write(f"mur_imag = {self.core.material.mu_r_abs * np.sin(np.deg2rad(self.core.material.phi_mu_deg))};\n")
            # loss angle for complex representation of hysteresis loss
            text_file.write("Flag_Fixed_Loss_Angle = 1;\n")
        else:
            text_file.write("Flag_Fixed_Loss_Angle = 0;\n")  # loss angle for complex representation of hysteresis loss

        # Complex (equivalent) conductivity
        self.core.material.complex_conductance = \
            self.core.material.dc_conductivity + complex(0, 1) * 2 * np.pi * self.frequency * self.core.material.complex_permittivity
        if self.core.material.complex_conductance != 0 and self.core.material.complex_conductance is not None:
            text_file.write("Flag_Conducting_Core = 1;\n")
            text_file.write(f"sigma_core_real = {self.core.material.complex_conductance.real};\n")
            text_file.write(f"sigma_core_imag = {self.core.material.complex_conductance.imag};\n")
        else:
            text_file.write("Flag_Conducting_Core = 0;\n")

        text_file.close()

    def write_electro_static_parameter_pro(self):
        """
        Write the needed parameters to the "Electrostatic_Parameter.pro" file.

        This file is generated by python and is read by gmsh to hand over some parameters.
        """
        text_file = open(os.path.join(self.file_data.electro_magnetic_folder_path, "Electrostatic_Parameter.pro"), "w")

        # component types
        if self.component_type == ComponentType.Inductor:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        if self.component_type == ComponentType.Transformer:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        if self.component_type == ComponentType.IntegratedTransformer:
            text_file.write("Number_of_Windings = {};\n".format(len(self.windings)))

        text_file.write("Flag_Static = 1;\n")

        if self.visualization_mode == VisualizationMode.Stream or self.visualization_mode == VisualizationMode.Post:
            text_file.write("Flag_Stream_Visualization = 1;\n")
        else:
            text_file.write("Flag_Stream_Visualization = 0;\n")

        # Airgap number
        text_file.write("n_airgaps = {};\n".format(len(self.air_gaps.midpoints)))

        # Conductor specific definitions
        for winding_number in range(len(self.windings)):
            # -- Geometry --
            # Core Parts
            text_file.write(f"nCoreParts = {len(self.mesh.plane_surface_core)};\n")

            turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)

            if self.windings[winding_number].parallel:
                text_file.write(f"NbrCond_{winding_number + 1} = 1;\n")
                text_file.write(f"AreaCell_{winding_number + 1} = {self.windings[winding_number].a_cell * turns};\n")
            else:
                text_file.write(f"NbrCond_{winding_number + 1} = {turns};\n")
                text_file.write(f"AreaCell_{winding_number + 1} = {self.windings[winding_number].a_cell};\n")

            # relative permittivity
            # Turn insulation is not implemented yet for RectangularSolid
            # Or if the turn insulation is not drawn
            if self.windings[winding_number].conductor_type == ConductorType.RectangularSolid or not self.insulation.turn_ins:
                text_file.write(f"er_turns_insulation_{winding_number + 1} = 1.0;\n")
            else:
                text_file.write(f"er_turns_insulation_{winding_number + 1} = {self.insulation.er_turn_insulation[winding_number]};\n")

            # For stranded Conductors:
            # text_file.write(f"NbrstrandedCond = {self.turns};\n")  # redundant
            if self.windings[winding_number].conductor_type == ConductorType.RoundLitz:
                raise Exception("RoundLitz conductor type not yet implemented for electrostatic simulation")

            # could be needed in future
            text_file.write(f"Rc_{winding_number + 1} = {self.windings[winding_number].conductor_radius};\n")

            if self.voltage is not None:
                text_file.write("Flag_voltage = 1;\n")
                text_file.write("Flag_charge = 0;\n")
                turns = self.voltage[winding_number]
                for turn_index, voltage_value in enumerate(turns):
                    text_file.write(f"Voltage_{winding_number + 1}_{turn_index + 1} = {voltage_value};\n")
            elif self.charge is not None:
                text_file.write("Flag_charge = 1;\n")
                text_file.write("Flag_voltage = 0;\n")
                turns = self.charge[winding_number]
                for turn_index, charge_value in enumerate(turns):
                    text_file.write(f"Charge_{winding_number + 1}_{turn_index + 1} = {charge_value};\n")

            if self.v_core is not None:
                text_file.write("v_core = {};\n".format(self.v_core))
                text_file.write("Flag_excite_core = 1;\n")
            else:
                text_file.write("Flag_excite_core = 0;\n")

            if self.v_ground_out_boundary == 0:
                text_file.write("Flag_ground_OutBoundary = 1;\n")
                text_file.write("v_ground_OutBoundary = 0;\n")
            else:
                text_file.write("Flag_ground_OutBoundary = 0;\n")

        # Nature Constants
        text_file.write(f"e0 = {epsilon_0};\n")
        text_file.write(f"er_core= {self.core.material.eps_r};\n")
        if self.insulation.er_layer_insulation is not None:
            text_file.write(f"er_layer_insulation = {self.insulation.er_layer_insulation};\n")
        else:
            text_file.write("er_layer_insulation = 1.0;\n")
        text_file.write(f"er_bobbin = {self.insulation.er_bobbin};\n")
        text_file.close()

    def write_electro_magnetic_post_pro(self):
        """
        Write field solutions into the given folder structure.

        If self.plot_fields == 'standard', all fields are stored for a later error search.
        """
        text_file = open(os.path.join(self.file_data.electro_magnetic_folder_path, "postquantities.pro"), "w")

        # This is needed because the f string cant contain a \ in {}
        backslash = "\\"

        text_file.write(f"DirRes = \"{self.file_data.results_folder_path.replace(backslash, '/')}/\";\n")
        text_file.write(f"DirResFields = \"{self.file_data.e_m_fields_folder_path.replace(backslash, '/')}/\";\n")
        text_file.write(f"DirResVals = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/\";\n")
        text_file.write(f"DirResValsCore = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/core_parts/\";\n")
        text_file.write(f"DirResValsCapacitance = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Capacitance/\";\n")
        for i in range(1, len(self.windings) + 1):
            text_file.write(f"DirResValsWinding_{i} = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Winding_{i}/\";\n")
            text_file.write(f"DirResValsCharge_{i} = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Winding_{i}/Charges/\";\n")
            text_file.write(f"DirResValsVoltage_{i} = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Winding_{i}/Voltages/\";\n")
            text_file.write(
                f"DirResValsCapacitanceFromQV_{i} = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Winding_{i}/Capacitance_From_QV/\";\n")
            turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=i - 1)
            # Write directories for each turn within the respective capacitance folder
            for turn in range(1, turns + 1):
                text_file.write(f"DirResValsTurn_{turn} = \"{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Capacitance/Turn_{turn}/\";\n")
            # text_file.write(f"DirResValsSecondary = \
            # "{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Secondary/\";\n")
            # text_file.write(f"DirResValsTertiary = \
            # "{self.file_data.e_m_values_folder_path.replace(backslash, '/')}/Tertiary/\";\n")
        text_file.write(f"DirResCirc = \"{self.file_data.e_m_circuit_folder_path.replace(backslash, '/')}/\";\n")
        text_file.write(f"OptionPos = \"{self.file_data.results_folder_path.replace(backslash, '/')}/option.pos\";\n")
        text_file.write(f"DirStrandCoeff = \"{self.file_data.e_m_strands_coefficients_folder_path.replace(backslash, '/')}/\";\n")

        # visualization
        if self.plot_fields == "standard":
            text_file.write("Flag_show_standard_fields = 1;\n")
        else:
            text_file.write("Flag_show_standard_fields = 0;\n")

        text_file.close()

    def calculate_and_write_freq_domain_log(self, number_frequency_simulations: int = 1, current_amplitude_list: list = None, phase_deg_list: list = None,
                                            frequencies: list = None, core_hyst_losses: list[float] = None, inductance_dict: list | None = None):
        """
        Read back the results from the .dat result files created by the ONELAB simulation client.

        Stores the results in a result dictionary (JSON log file).

        This file includes:
         * results (losses, ...) of the simulation
         * geometry parameters of the given simulation
         * optional parameters can be added to the log, like the inductance values or the core hysteresis losses from external simulations

        An inductance dictionary is optional, in case of get_inductance() has been calculated before. In this case,
        the get_inductance()-results can be given to this function to be included into the result-log.

        In case of separate calculated hysteresis losses (e.g. triangular magnetization current), this value can be
        given as a parameter and will overwrite the hysteresis-loss result.

        :param number_frequency_simulations: Number of sweep iterations that were done before. For a single simulation sweep_number = 1
        :type number_frequency_simulations: int
        :param current_amplitude_list: Current values of the sweep iterations. Not needed for single simulation
        :type current_amplitude_list: list
        :param phase_deg_list: Phase in degree list for frequency sweeps. Not needed for single simulation
        :type phase_deg_list: list
        :param frequencies: frequencies values of the sweep iterations. Not needed for single simulation
        :type frequencies: list
        :param core_hyst_losses: Optional core hysteresis losses value from another simulation. If a value is given, the external value is used in
            the result-log. Otherwise, the hysteresis losses of the fundamental frequency is used
        :type core_hyst_losses: list[float]
        :param inductance_dict: Given inductance dictionary to write to the result log.
        :type inductance_dict: dict
        """
        fundamental_index = 0  # index of the fundamental frequency

        log_dict = {"single_sweeps": [], "total_losses": {}, "simulation_settings": {}}

        for single_simulation in range(0, number_frequency_simulations):
            # create dictionary sweep_dict with 'Winding' as a list of m=n_windings winding_dicts.
            # Single values, received during one of the n=sweep_number simulations, are added as 'core_eddy_losses' etc.
            sweep_dict = {}

            # Frequencies
            if number_frequency_simulations > 1:
                # sweep_simulation -> get frequencies from passed currents
                sweep_dict["f"] = frequencies[single_simulation]
                fundamental_index = np.argmin(np.ma.masked_where(np.array(frequencies) == 0, np.array(frequencies)))
            else:
                # single_simulation -> get frequency from instance variable
                sweep_dict["f"] = self.frequency

            # Winding names are needed to find the logging path
            winding_name = ["Winding_" + str(i) for i in range(1, len(self.windings) + 1)]

            for winding_number in range(len(self.windings)):

                # Create empty winding dictionary
                # create dictionary winding_dict with 'turn_losses' as list of the j=number_turns turn losses.
                # Single values related to one winding are added as 'winding_losses' etc.
                winding_dict = {"turn_losses": [],
                                "flux": [],
                                "flux_over_current": [],
                                "V": []}

                turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)

                winding_dict["number_turns"] = turns

                # Currents
                if number_frequency_simulations > 1:
                    # sweep_simulation -> get currents from passed currents. Complex current needs to be created from amplitude and phase
                    complex_current_phasor = complex(
                        current_amplitude_list[single_simulation][winding_number] * np.cos(np.deg2rad(phase_deg_list[single_simulation][winding_number])),
                        current_amplitude_list[single_simulation][winding_number] * np.sin(np.deg2rad(phase_deg_list[single_simulation][winding_number])))

                    # complex_current_phasor = current_amplitude_list[single_simulation][winding_number]
                else:
                    # single_simulation -> get current from instance variable
                    complex_current_phasor = self.current[winding_number]

                # Store complex value as list in json (because json is not natively capable of complex values)
                winding_dict["I"] = [complex_current_phasor.real, complex_current_phasor.imag]

                # Case litz: Load homogenized results
                if self.windings[winding_number].conductor_type == ConductorType.RoundLitz:
                    winding_dict["winding_losses"] = self.load_result(res_name=f"j2H_{winding_number + 1}",
                                                                      last_n=number_frequency_simulations)[single_simulation]
                    for turn in range(0, winding_dict["number_turns"]):
                        winding_dict["turn_losses"].append(self.load_result(res_name=winding_name[winding_number] + f"/Losses_turn_{turn + 1}",
                                                                            last_n=number_frequency_simulations)[single_simulation])

                # Case Solid: Load results, (pitfall for parallel windings results are only stored in one turn!)
                else:
                    winding_dict["winding_losses"] = self.load_result(res_name=f"j2F_{winding_number + 1}",
                                                                      last_n=number_frequency_simulations)[single_simulation]
                    if self.windings[winding_number].parallel:
                        winding_dict["turn_losses"].append(self.load_result(res_name=winding_name[winding_number] + f"/Losses_turn_{1}",
                                                                            last_n=number_frequency_simulations)[single_simulation])
                    else:
                        for turn in range(0, winding_dict["number_turns"]):
                            winding_dict["turn_losses"].append(self.load_result(res_name=winding_name[winding_number] + f"/Losses_turn_{turn + 1}",
                                                                                last_n=number_frequency_simulations)[single_simulation])

                # Voltage
                winding_dict["V"].append(self.load_result(res_name=f"Voltage_{winding_number + 1}", part="real",
                                                          last_n=number_frequency_simulations)[single_simulation])
                winding_dict["V"].append(self.load_result(res_name=f"Voltage_{winding_number + 1}", part="imaginary",
                                                          last_n=number_frequency_simulations)[single_simulation])
                complex_voltage_phasor = complex(winding_dict["V"][0], winding_dict["V"][1])

                if complex_current_phasor == 0 or sweep_dict["f"] == 0:  # if-statement to avoid div by zero error
                    winding_dict["flux_over_current"] = [0.0, 0.0]
                else:
                    winding_dict["flux_over_current"].append((complex_voltage_phasor / (complex(0, 1)*2*np.pi*complex_current_phasor*sweep_dict["f"])).real)
                    winding_dict["flux_over_current"].append((complex_voltage_phasor / (complex(0, 1)*2*np.pi*complex_current_phasor*sweep_dict["f"])).imag)

                # Flux
                winding_dict["flux"].append(self.load_result(res_name=f"Flux_Linkage_{winding_number + 1}",
                                                             last_n=number_frequency_simulations)[single_simulation])
                winding_dict["flux"].append(self.load_result(res_name=f"Flux_Linkage_{winding_number + 1}", part="imaginary",
                                                             last_n=number_frequency_simulations)[single_simulation])

                # Power
                # using 'winding_dict["V"][0]' to get first element (real part) of V.
                # Use winding_dict["I"][0] to avoid typeerror
                # As FEMMT uses peak pointers, and the power needs to be halved.
                # i_rms * u_rms = i_peak / sqrt(2) * u_peak / sqrt(2) = i_peak * u_peak / 2
                # Note: For DC-values (frequency = 0), RMS value is same as peak value and so, halve is not allowed.
                if sweep_dict["f"] == 0.0:
                    # Power calculation for DC values.
                    winding_dict["P"] = (complex_voltage_phasor * complex_current_phasor.conjugate()).real
                    winding_dict["Q"] = (complex_voltage_phasor * complex_current_phasor.conjugate()).imag
                else:
                    # Power calculation for all other AC values
                    winding_dict["P"] = (complex_voltage_phasor * complex_current_phasor.conjugate() / 2).real
                    winding_dict["Q"] = (complex_voltage_phasor * complex_current_phasor.conjugate() / 2).imag
                winding_dict["S"] = np.sqrt(winding_dict["P"] ** 2 + winding_dict["Q"] ** 2)

                sweep_dict[f"winding{winding_number + 1}"] = winding_dict

            # Core losses TODO: Choose between Steinmetz or complex core losses
            sweep_dict["core_eddy_losses"] = self.load_result(res_name="CoreEddyCurrentLosses", last_n=number_frequency_simulations)[single_simulation]
            sweep_dict["core_hyst_losses"] = self.load_result(res_name="p_hyst", last_n=number_frequency_simulations)[single_simulation]

            # Core Part losses
            # If there are multiple core parts, calculate losses for each part individually
            # the core losses are calculated by summing the eddy and hyst losses

            sweep_dict["core_parts"] = {}
            for core_part in range(0, len(self.mesh.plane_surface_core)):
                sweep_dict["core_parts"][f"core_part_{core_part + 1}"] = {}
                sweep_dict["core_parts"][f"core_part_{core_part + 1}"]["eddy_losses"] = \
                    self.load_result(res_name=f"core_parts/CoreEddyCurrentLosses_{core_part + 1}",
                                     last_n=number_frequency_simulations)[single_simulation]
                sweep_dict["core_parts"][f"core_part_{core_part + 1}"]["hyst_losses"] = self.load_result(res_name=f"core_parts/p_hyst_{core_part + 1}",
                                                                                                         last_n=number_frequency_simulations)[single_simulation]
                # finding the total losses for every core_part
                eddy = sweep_dict["core_parts"][f"core_part_{core_part + 1}"]["eddy_losses"]
                hyst = sweep_dict["core_parts"][f"core_part_{core_part + 1}"]["hyst_losses"]
                sweep_dict["core_parts"][f"core_part_{core_part + 1}"][f"total_core_part_{core_part + 1}"] = eddy + hyst

            # Sum losses of all windings of one single run
            sweep_dict["all_winding_losses"] = sum(sweep_dict[f"winding{d + 1}"]["winding_losses"] for d in range(len(self.windings)))

            log_dict["single_sweeps"].append(sweep_dict)

        # Total losses of excitation sweep
        # Sum losses of all sweep runs. For core losses just use hyst_losses of the fundamental frequency.
        # Also needed as excitation for steady state thermal simulations

        # Single Windings
        for winding_number in range(len(self.windings)):
            # Number of turns per conductor
            turns = 0
            for ww in self.winding_windows:
                for vww in ww.virtual_winding_windows:
                    for conductor in vww.windings:
                        if conductor.winding_number == winding_number:
                            turns += vww.turns[conductor.winding_number]

            log_dict["total_losses"][f"winding{winding_number + 1}"] = {
                "total": sum(sum(log_dict["single_sweeps"][d][f"winding{winding_number + 1}"]["turn_losses"]) for d in range(len(log_dict["single_sweeps"]))),
                "turns": []
            }
            if self.windings[winding_number].parallel:
                log_dict["total_losses"][f"winding{winding_number + 1}"]["turns"].append(
                    sum(log_dict["single_sweeps"][d][f"winding{winding_number + 1}"]["turn_losses"][0] for d in range(len(log_dict["single_sweeps"]))))
            else:
                for turn in range(0, turns):
                    log_dict["total_losses"][f"winding{winding_number + 1}"]["turns"].append(
                        sum(log_dict["single_sweeps"][d][f"winding{winding_number + 1}"]["turn_losses"][turn] for d in range(len(log_dict["single_sweeps"]))))

        # Winding (all windings)
        log_dict["total_losses"]["all_windings"] = sum(log_dict["single_sweeps"][d]["all_winding_losses"] for d in range(len(log_dict["single_sweeps"])))

        # Core
        log_dict["total_losses"]["eddy_core"] = sum(log_dict["single_sweeps"][d]["core_eddy_losses"] for d in range(len(log_dict["single_sweeps"])))

        if isinstance(core_hyst_losses, list) or isinstance(core_hyst_losses, np.ndarray):
            # overwrite the hysteresis losses for each core part
            # Note: This generation MUST BE before summing up the total core losses
            # 1. set all hysteresis losses for all frequencies to zero
            # 2. write the external given core_hyst_losses to the fundamental frequency
            for single_simulation in range(0, number_frequency_simulations):
                if single_simulation == fundamental_index:
                    for core_part in range(len(self.mesh.plane_surface_core)):
                        log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"]["hyst_losses"] = core_hyst_losses[core_part]
                        log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"][
                            f"total_core_part_{core_part + 1}"] = core_hyst_losses[core_part] + log_dict[
                            "single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"]["eddy_losses"]
                    log_dict["single_sweeps"][single_simulation]["core_hyst_losses"] = sum(core_hyst_losses)
                else:
                    for core_part in range(len(self.mesh.plane_surface_core)):
                        log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"]["hyst_losses"] = 0
                        log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"][
                            f"total_core_part_{core_part + 1}"] = log_dict["single_sweeps"][single_simulation][
                            "core_parts"][f"core_part_{core_part + 1}"]["eddy_losses"]
                    log_dict["single_sweeps"][single_simulation]["core_hyst_losses"] = 0
            log_dict["total_losses"]["hyst_core_fundamental_freq"] = sum(core_hyst_losses)
        elif core_hyst_losses is not None:
            raise ValueError("External core hysteresis losses are given in non-List format")
        else:
            log_dict["total_losses"]["hyst_core_fundamental_freq"] = log_dict["single_sweeps"][fundamental_index]["core_hyst_losses"]

        # In the total losses calculation, individual core part losses are also accounted for
        for core_part in range(len(self.mesh.plane_surface_core)):
            log_dict["total_losses"][f"total_core_part_{core_part + 1}"] = 0
            log_dict["total_losses"][f"total_eddy_core_part_{core_part + 1}"] = 0
            log_dict["total_losses"][f"total_hyst_core_part_{core_part + 1}"] = 0

        # sweep through all frequency simulations and sum up the core_part_x losses
        for single_simulation in range(0, number_frequency_simulations):
            for core_part in range(len(self.mesh.plane_surface_core)):
                log_dict["total_losses"][f"total_core_part_{core_part + 1}"] += log_dict["single_sweeps"][
                    single_simulation]["core_parts"][f"core_part_{core_part + 1}"][f"total_core_part_{core_part + 1}"]
                log_dict["total_losses"][f"total_eddy_core_part_{core_part + 1}"] += \
                    log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"]["eddy_losses"]
                log_dict["total_losses"][f"total_hyst_core_part_{core_part + 1}"] += \
                    log_dict["single_sweeps"][single_simulation]["core_parts"][f"core_part_{core_part + 1}"]["hyst_losses"]

        # Total losses of inductive component according to single or sweep simulation
        log_dict["total_losses"]["core"] = log_dict["total_losses"]["hyst_core_fundamental_freq"] + log_dict["total_losses"]["eddy_core"]

        log_dict["total_losses"]["total_losses"] = log_dict["total_losses"]["hyst_core_fundamental_freq"] + \
            log_dict["total_losses"]["eddy_core"] + log_dict["total_losses"]["all_windings"]

        # final_log_dict: freq dict + common dict
        common_log_dict = self.write_and_calculate_common_log(inductance_dict=inductance_dict)
        final_log_dict = {**log_dict, **common_log_dict}
        # ====== save data as JSON ======
        with open(self.file_data.e_m_results_log_path, "w+", encoding='utf-8') as outfile:
            json.dump(final_log_dict, outfile, indent=2, ensure_ascii=False)

    def calculate_and_write_time_domain_log(self, inductance_dict: list | None = None):
        """
        Process and log the results of time domain simulations.

        :param inductance_dict: Given inductance dictionary to write to the result log.
        :type inductance_dict: dict

        Reads back the results from the simulation output files and stores them in a JSON format.
        The log includes detailed information about each time step of the simulation, as well as average and total losses.
        The logged information includes:
        - Time step-specific data such as current (I), voltage (V), and flux for each winding.
        - Average losses, including core eddy and hysteresis losses.
        - Total losses for the entire simulation.
        - Additional core part losses if multiple core parts are present.

        The method also combines this time domain-specific data with common simulation data (like simulation settings) generated
        by the write_and_calculate_common_log method.
        """
        # log_dict = {"time_steps": []}
        log_dict = {"time_domain_simulation": [], "average_losses": {}, "total_losses": {}}
        # Flatten the self.time
        # Winding names are needed to find the logging path
        winding_name = ["Winding_" + str(i) for i in range(1, len(self.windings) + 1)]
        # flat_time = [item for sublist in self.time for item in sublist]

        # Some important parameters in log file
        Time_domain_data_dict = {}
        Time_domain_data_dict["f"] = self.frequency
        Time_domain_data_dict["T"] = self.time_period
        Time_domain_data_dict["Timemax"] = self.max_time
        Time_domain_data_dict["number_of_steps"] = self.nb_steps
        Time_domain_data_dict["dt"] = self.step_time
        log_dict["time_domain_simulation"].append(Time_domain_data_dict)

        # time_step_n log
        # in every time_step_n, there are windings log such that I, V, Flux are shown in every winding (winding1, winding2, .. )
        for t in range(0, self.nb_steps):
            time_step_dict = {"windings": {}}

            for winding_num in range(len(self.windings)):
                winding_dict = {"number_turns": 0, "flux": [], "V": []}

                # Number of turns
                turns = 0
                for ww in self.winding_windows:
                    for vww in ww.virtual_winding_windows:
                        for conductor in vww.windings:
                            if conductor.winding_number == winding_num:
                                turns += vww.turns[conductor.winding_number]

                winding_dict["number_turns"] = turns

                # voltage
                voltage = self.load_result(res_name=f"Voltage_{winding_num + 1}", res_type="value", average=False)
                winding_dict["V"] = voltage[t]

                # Flux
                flux = self.load_result(res_name=f"Flux_Linkage_{winding_num + 1}", res_type="value", average=False)
                winding_dict["flux"] = flux[t]

                # Current
                winding_dict["I"] = self.current[winding_num][t] if winding_num < len(self.current) and t < len(self.current[winding_num]) else None

                time_step_dict["windings"][f"winding{winding_num + 1}"] = winding_dict
            log_dict["time_domain_simulation"].append({f"step_{t + 1}": time_step_dict})

            # average CoreEddyLosses
            log_dict["average_losses"]["core_eddy_losses"] = self.load_result(res_name="CoreEddyCurrentLosses", average=True)
            log_dict["average_losses"]["core_hyst_losses"] = [0]  # until the hysteresis losses are correctly defined in time_domain

            # Core Part losses
            if len(self.mesh.plane_surface_core) > 1:
                log_dict["average_losses"]["core_parts"] = {}
                for i in range(0, len(self.mesh.plane_surface_core)):
                    log_dict["average_losses"]["core_parts"][f"core_part_{i + 1}"] = {}

                    # Load Eddy Current Losses for the core part
                    eddy = self.load_result(res_name=f"core_parts/CoreEddyCurrentLosses_{i + 1}", average=True)
                    log_dict["average_losses"]["core_parts"][f"core_part_{i + 1}"]["eddy_losses"] = eddy

                    # Load Hysteresis Losses for the core part
                    # hyst = self.load_result(res_name=f"core_parts/p_hyst_{i + 1}", average=True)
                    hyst = 0
                    log_dict["average_losses"]["core_parts"][f"core_part_{i + 1}"]["hyst_losses"] = hyst

                    # Calculate the total losses for every core part
                    log_dict["average_losses"]["core_parts"][f"core_part_{i + 1}"][f"total_core_part_{i + 1}"] = eddy[0] + hyst

            else:
                # if there is only one core part
                log_dict["average_losses"]["core_parts"] = {}
                log_dict["average_losses"]["core_parts"]["core_part_1"] = {}
                # Assuming you have already loaded core_eddy_losses and core_hyst_losses somewhere above in the code
                total_loss = log_dict["average_losses"]["core_eddy_losses"] + log_dict["average_losses"]["core_hyst_losses"]
                log_dict["average_losses"]["core_parts"]["core_part_1"]["total_core_part_1"] = total_loss[0]

            # average winding losses, turns_losses, current, voltage, power losses, etc.
            for winding_num in range(len(self.windings)):
                losses_dict = {
                    "turn_losses": [],
                    "winding_losses": [],
                    "flux_over_current": [],
                    "average_current": [],
                    "average_voltage": [],
                    "rms_current": [],
                    "rms_voltage": [],
                    "P": [],
                    "S": [],
                    "Q": []
                }
                # Number of turns
                turns = 0
                for ww in self.winding_windows:
                    for vww in ww.virtual_winding_windows:
                        for conductor in vww.windings:
                            if conductor.winding_number == winding_num:
                                turns += vww.turns[conductor.winding_number]

                losses_dict["number_turns"] = turns

                # current_average for every winding
                # if winding_num < len(self.average_currents):
                losses_dict["average_current"] = [self.average_currents[winding_num]]
                losses_dict["rms_current"] = [self.rms_currents[winding_num]]
                # voltage_average for every winding
                # losses_dict["average_voltage"].append(self.load_result(res_name=f"Voltage_{winding_num + 1}", res_type="value", average=True))
                losses_dict["average_voltage"] = self.load_result(res_name=f"Voltage_{winding_num + 1}", res_type="value", average=True)
                # rms_voltage for every winding
                # rms_voltage for every winding
                losses_dict["rms_voltage"] = self.load_result(res_name=f"Voltage_{winding_num + 1}", res_type="value", rms=True)

                # compute average power for every winding
                losses_dict["P"] = losses_dict["average_current"][0] * losses_dict["average_voltage"][0]
                # compute apparent power for every winding
                losses_dict["S"] = losses_dict["rms_current"][0] * losses_dict["rms_voltage"][0]
                # Compute reactive power for every winding using the square roots of S and P
                losses_dict["Q"] = np.sqrt(abs(losses_dict["S"] ** 2 - losses_dict["P"] ** 2))

                # Flux over Current
                losses_dict["flux_over_current"] = self.load_result(res_name=f"L_{winding_num + 1}_{winding_num + 1}", res_type="value", average=True)

                # losses_averages
                if self.windings[winding_num].conductor_type == ConductorType.RoundLitz:
                    losses_dict["winding_losses"] = self.load_result(res_name=f"j2H_{winding_num + 1}", res_type="value", average=True)

                    if losses_dict["winding_losses"]:
                        losses_dict["winding_losses"] = losses_dict["winding_losses"][0]

                    for turn in range(0, losses_dict["number_turns"]):
                        turn_loss = self.load_result(res_name=f"{winding_name[winding_num]}/Losses_turn_{turn + 1}", average=True)
                        losses_dict["turn_losses"].append(turn_loss[0])

                # Case Solid: Load results, (pitfall for parallel windings results are only stored in one turn!)
                else:
                    losses_dict["winding_losses"] = self.load_result(res_name=f"j2F_{winding_num + 1}", average=True)

                    if losses_dict["winding_losses"]:
                        losses_dict["winding_losses"] = losses_dict["winding_losses"][0]

                    if self.windings[winding_num].parallel:
                        turn_loss = self.load_result(res_name=winding_name[winding_num] + f"/Losses_turn_{1}", average=True)
                        losses_dict["turn_losses"].append(turn_loss[0])

                    else:
                        for turn in range(0, losses_dict["number_turns"]):  # loop need to be checked
                            turn_loss = self.load_result(res_name=winding_name[winding_num] + f"/Losses_turn_{turn + 1}", average=True)

                            losses_dict["turn_losses"].append(turn_loss[0])

                log_dict["average_losses"][f"winding{winding_num + 1}"] = {
                    "winding_losses": losses_dict["winding_losses"],
                    "turn_losses": losses_dict["turn_losses"],
                    "flux_over_current": losses_dict["flux_over_current"],
                    "average_current": losses_dict["average_current"],
                    "average_voltage": losses_dict["average_voltage"],
                    "P": losses_dict["P"],
                    "S": losses_dict["S"],
                    "Q": losses_dict["Q"]
                }

                # Winding (all windings)
                log_dict["total_losses"]["all_windings_losses"] = sum(winding_info["winding_losses"] for winding_info in log_dict["average_losses"].values() if
                                                                      "winding_losses" in winding_info)
                # cores
                log_dict["total_losses"]["eddy_core"] = log_dict["average_losses"]["core_eddy_losses"][0] + log_dict["average_losses"]["core_hyst_losses"][0]
                log_dict["total_losses"]["hyst_core_fundamental_freq"] = 0  # it is here 0 until the hysteresis losses can be defined correctly in the solver
                log_dict["total_losses"]["core"] = log_dict["total_losses"]["hyst_core_fundamental_freq"] + log_dict["total_losses"]["eddy_core"]
                # core part losses
                if len(self.mesh.plane_surface_core) > 1:
                    for i in range(len(self.mesh.plane_surface_core)):
                        log_dict["total_losses"][f"total_core_part_{i + 1}"] = \
                            log_dict["average_losses"]["core_parts"][f"core_part_{i + 1}"][f"total_core_part_{i + 1}"][0]
                if len(self.mesh.plane_surface_core) == 1:
                    log_dict["total_losses"]["total_core_part_1"] = log_dict["average_losses"]["core_parts"]["core_part_1"]["total_core_part_1"]

                log_dict["total_losses"]["total_losses"] = (log_dict["total_losses"]["hyst_core_fundamental_freq"] + log_dict["total_losses"][
                    "eddy_core"] + log_dict["total_losses"]["all_windings_losses"])

        common_log_dict = self.write_and_calculate_common_log(inductance_dict=inductance_dict)
        final_log_dict = {**log_dict, **common_log_dict}
        with open(self.file_data.e_m_results_log_path, "w+", encoding='utf-8') as outfile:
            json.dump(final_log_dict, outfile, indent=2, ensure_ascii=False)

    def write_and_calculate_common_log(self, inductance_dict: dict = None):
        """
        Compiles common logging information for simulation results into a dictionary.

        :param inductance_dict: Optional dictionary containing inductance values to be included in the log.
        :type inductance_dict: dict, optional
        :return: A dictionary containing the compiled common logging information.
        :rtype: dict
        """
        log_dict = {"simulation_settings": {}}
        # ---- Introduce calculations for writing the misc-dict into the result-log ----
        wire_type_list = []
        for winding_number in self.windings:
            wire_type_list.append(winding_number.conductor_type.name)

        single_strand_cross_section_list = []
        for winding_number in self.windings:
            if winding_number.strand_radius:
                single_strand_cross_section = winding_number.strand_radius ** 2 * np.pi
                single_strand_cross_section_list.append(single_strand_cross_section)
            else:
                single_strand_cross_section_list.append(None)

        wire_weight_list = self.calculate_wire_weight()
        core_weight = self.calculate_core_weight()

        # ---- Miscellaneous ----
        log_dict["misc"] = {
            "core_2daxi_volume": self.calculate_core_volume(),  # self.calculate_core_volume(),
            "core_2daxi_total_volume": self.calculate_core_volume_with_air(),
            "core_2daxi_weight": core_weight,
            "wire_lengths": self.calculate_wire_lengths(),
            "wire_volumes": self.calculate_wire_volumes(),
            "wire_weight": wire_weight_list,
            "core_cost": ff.cost_function_core(core_weight, core_type="ferrite"),
            "winding_cost": ff.cost_function_winding(wire_weight_list=wire_weight_list, wire_type_list=wire_type_list,
                                                     single_strand_cross_section_list=single_strand_cross_section_list),
            "total_cost_incl_margin": ff.cost_function_total(core_weight, core_type="ferrite", wire_weight_list=wire_weight_list, wire_type_list=wire_type_list,
                                                             single_strand_cross_section_list=single_strand_cross_section_list)
        }

        # ---- Print current configuration ----
        log_dict["simulation_settings"] = MagneticComponent.encode_settings(self)
        if isinstance(inductance_dict, dict):
            log_dict["inductances"] = inductance_dict

        return log_dict

    def calculate_and_write_electrostatic_log(self):
        """
        Extract data from the electrostatic simulation and write it into a log file.

        This file includes:
         * charge
         * energy stored in air and component
         * average voltages on the core
         * calculated capacitance between winding turns and between different windings
        """
        log_dict = {"charges": {}, "energy": {}, "average_voltages": {}, "capacitances": {}}

        # Extract charge and energy
        values_folder = self.file_data.e_m_values_folder_path

        log_dict["charges"] = self.load_result("charge_Air", res_type="value", last_n=1)[0]
        log_dict["energy"]["stored_air"] = self.load_result("Energy_Stored_Air", res_type="value", last_n=1)[0]
        log_dict["energy"]["stored_core"] = self.load_result("Energy_Stored_Core", res_type="value", last_n=1)[0]
        log_dict["average_voltages"]["core"] = self.load_result("Avg_Core_voltage", res_type="circuit", last_n=1)[0]
        log_dict["energy"]["stored_component"] = self.load_result("Energy_Stored_Component", res_type="value", last_n=1)[0]

        # Extract capacitance data
        capacitance_folder = os.path.join(values_folder, "Capacitance")
        log_dict["capacitances"] = {"within_winding": {}, "between_windings": {}, "between_turns_core": {}}

        for winding_number in range(len(self.windings)):
            if self.windings[winding_number].parallel:
                turns = 1
            else:
                turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)
            winding_name = f"Winding_{winding_number + 1}"
            log_dict["capacitances"]["within_winding"][winding_name] = {}

            # Capacitance between turns within the same winding
            for turn1 in range(1, turns + 1):
                turn_key = f"Turn_{turn1}"
                if turn_key not in log_dict["capacitances"]["within_winding"][winding_name]:
                    log_dict["capacitances"]["within_winding"][winding_name][turn_key] = {}
                for turn2 in range(1, turns + 1):
                    if turn1 != turn2:
                        capacitance_key = f"C_{winding_number + 1}_{min(turn1, turn2)}_{max(turn1, turn2)}"
                        capacitance_file_path = os.path.join(capacitance_folder, f"Turn_{min(turn1, turn2)}", capacitance_key)
                        capacitance_value = self.load_result(res_name=capacitance_file_path, res_type="value", last_n=1)[0]
                        log_dict["capacitances"]["within_winding"][winding_name][turn_key][f"to_Turn_{turn2}"] = capacitance_value

        # Capacitance between turns in different windings
        for winding1 in range(len(self.windings)):
            winding1_name = f"Winding_{winding1 + 1}"
            log_dict["capacitances"]["between_windings"][winding1_name] = {}
            for winding2 in range(len(self.windings)):
                if winding1 == winding2:
                    continue
                if self.windings[winding1].parallel:
                    turns1 = 1
                else:
                    turns1 = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding1)
                if self.windings[winding2].parallel:
                    turns2 = 1
                else:
                    turns2 = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding2)
                winding2_name = f"Winding_{winding2 + 1}"
                log_dict["capacitances"]["between_windings"][winding1_name][winding2_name] = {}

                for turn1 in range(1, turns1 + 1):
                    turn1_key = f"Turn_{turn1}"
                    if turn1_key not in log_dict["capacitances"]["between_windings"][winding1_name][winding2_name]:
                        log_dict["capacitances"]["between_windings"][winding1_name][winding2_name][turn1_key] = {}
                    for turn2 in range(1, turns2 + 1):
                        capacitance_key = f"C_Cross_{winding1 + 1}_{turn1}_{winding2 + 1}_{turn2}"
                        capacitance_file_path = os.path.join(capacitance_folder, f"Turn_{turn1}", capacitance_key)
                        capacitance_value = self.load_result(res_name=capacitance_file_path, res_type="value", last_n=1)[0]
                        log_dict["capacitances"]["between_windings"][winding1_name][winding2_name][turn1_key][f"to_Turn_{turn2}"] = capacitance_value

                        # Adding symmetric capacitance value
                        if winding2_name not in log_dict["capacitances"]["between_windings"]:
                            log_dict["capacitances"]["between_windings"][winding2_name] = {}
                        if winding1_name not in log_dict["capacitances"]["between_windings"][winding2_name]:
                            log_dict["capacitances"]["between_windings"][winding2_name][winding1_name] = {}
                        if f"Turn_{turn2}" not in log_dict["capacitances"]["between_windings"][winding2_name][winding1_name]:
                            log_dict["capacitances"]["between_windings"][winding2_name][winding1_name][f"Turn_{turn2}"] = {}
                        log_dict["capacitances"]["between_windings"][winding2_name][winding1_name][f"Turn_{turn2}"][f"to_Turn_{turn1}"] = capacitance_value

        # Capacitance between each turn and the core
        for winding_number in range(len(self.windings)):
            winding_name = f"Winding_{winding_number + 1}"
            log_dict["capacitances"]["between_turns_core"][winding_name] = {}
            if self.windings[winding_number].parallel:
                turns = 1
            else:
                turns = ff.get_number_of_turns_of_winding(winding_windows=self.winding_windows, windings=self.windings, winding_number=winding_number)
            for turn in range(1, turns + 1):
                turn_key = f"Turn_{turn}"
                capacitance_key = f"C_{winding_number + 1}_{turn}_Core"
                capacitance_file_path = os.path.join(capacitance_folder, f"Turn_{turn}", capacitance_key)
                capacitance_value = self.load_result(res_name=capacitance_file_path, res_type="value", last_n=1)[0]
                log_dict["capacitances"]["between_turns_core"][winding_name][turn_key] = capacitance_value

        # ====== save data as JSON ======
        with open(self.file_data.electrostatic_results_log_path, "w+", encoding='utf-8') as outfile:
            json.dump(log_dict, outfile, indent=2, ensure_ascii=False)

    def read_log(self) -> dict:
        """
        Read results from electromagnetic simulation.

        :return: Logfile as a dictionary
        :rtype: dict
        """
        with open(self.file_data.e_m_results_log_path, "r") as fd:
            content = json.loads(fd.read())
            log = content

        return log

    def log_coordinates_description(self) -> None:
        """
        Log a coordinates-based geometry description.

        Currently, implemented for inductor with round conductors only!

        Following lists are created according to sketch in documentation.
        - p_outer
        - p_ww
        - p_air_gap_center
        - p_cond_center
        Following pairs of lists need to match each other in their order.
        - p_air_gap_center and distances_air_gap
        - p_cond_center and radius_cond
        """
        coordinates_dict = {
            "core_type": "",
            "p_outer": [],
            "p_ww": [],
            "p_air_gap_center": [],
            "lengths_air_gap": []
        }

        if self.core.geometry.core_type == CoreType.Stacked:
            coordinates_dict["core_type"] = "Stacked"

        if self.core.geometry.core_type == CoreType.Single:
            coordinates_dict["core_type"] = "Single"

        # Obtain coordinates data from component
        coordinates_dict["p_outer"] = self.two_d_axi.p_outer[:, :2].tolist()  # cut last 2 columns (z coordinate and mesh accuracy)
        coordinates_dict["p_outer"][0][0], coordinates_dict["p_outer"][2][0] = 0, 0  # 2d axi symmetric: description only of right half
        # Obtain airgap center points and length
        # Single core
        if self.core.geometry.core_type == CoreType.Single:
            coordinates_dict["p_ww"] = self.two_d_axi.p_window[4:, :2].tolist()  # cut first 4 rows (left winding window) and last 2 columns ("-")
            coordinates_dict["p_air_gap_center"], coordinates_dict["lengths_air_gap"] = \
                ff.convert_air_gap_corner_points_to_center_and_distance(self.two_d_axi.p_air_gaps.tolist())  # transform to center points and extract heights
        # Stacked core
        elif self.core.geometry.core_type == CoreType.Stacked:
            coordinates_dict["p_ww"] = {
                "bot": self.two_d_axi.p_window_bot[:, :2].tolist(),  # cut last 2 columns (bot window)
                "top": self.two_d_axi.p_window_top[:, :2].tolist()  # cut last 2 columns (top window)
            }
            for _, midpoint in enumerate(self.two_d_axi.air_gaps.midpoints):
                # extract the midpoint (center position) for the current air gap
                center_x = midpoint[0]
                center_y = midpoint[1]
                # Length of the current air gap
                length = midpoint[2]
                # Combine the center position and height into a single dictionary
                coordinates_dict["p_air_gap_center"].append([center_x, center_y])
                coordinates_dict["lengths_air_gap"].append(length)

        if self.stray_path:  # Stray length
            coordinates_dict["stray_length"] = self.stray_path.length

        # for the conductors, the coordinates have to be obtained somewhere else...
        for index, winding in enumerate(self.windings):
            # Round conductors
            if winding.conductor_type in [ConductorType.RoundLitz, ConductorType.RoundSolid]:
                coordinates_dict[f"p_cond_center_{index + 1}"] = self.two_d_axi.p_conductor[index][::5].tolist()
                coordinates_dict[f"radius_cond_{index + 1}"] = self.two_d_axi.p_conductor[index][0, 0] - self.two_d_axi.p_conductor[index][1, 0]
            # Rectangular conductors
            elif winding.conductor_type == ConductorType.RectangularSolid:
                coordinates_dict[f"p_cond_center_{index + 1}"] = \
                    [self.two_d_axi.p_conductor[index][i].tolist() for i in range(4, len(self.two_d_axi.p_conductor[index]), 5)]
                coordinates_dict[f"thickness_{index + 1}"] = self.two_d_axi.p_conductor[index][1, 0] - self.two_d_axi.p_conductor[index][0, 0]

        # ====== save data as JSON ======
        with open(self.file_data.coordinates_description_log_path, "w+", encoding='utf-8') as outfile:
            json.dump(coordinates_dict, outfile, indent=2, ensure_ascii=False)

    def check_create_empty_material_log(self):
        """
        Check if log_material.json is available. If not available, create an empty one.

        The log_material.json stores the material data used for the simulation.
        """
        if not os.path.exists(self.file_data.material_log_path):
            material_dict = {}
            with open(self.file_data.material_log_path, "w+", encoding='utf-8') as outfile:
                json.dump(material_dict, outfile, indent=2, ensure_ascii=False)

    def log_material_properties(self) -> None:
        """
        Log material properties.

        Read material properties from core_materials_temp.pro and write results to log_material.json.
        Reading the .pro files ensures that the real simulation input data is logged.
        """
        # only write the log of the material in case of a core_materials_temp.pro exists.
        # e.g. it does not exist in case of a fixed loss angle (custom material).
        if os.path.exists(os.path.join(self.file_data.electro_magnetic_folder_path, "core_materials_temp.pro")):
            # read permeability data from core_materials_temp.pro file
            with open(os.path.join(self.file_data.electro_magnetic_folder_path, "core_materials_temp.pro"), "r") as file:
                for no_line, line in enumerate(file):
                    if no_line == 2:
                        magnetic_flux_density = ast.literal_eval("[" + line[7:-4] + "]")
                    if no_line == 3:
                        permeability_real = ast.literal_eval("[" + line[13:-4] + "]")
                    if no_line == 4:
                        permeability_imag = ast.literal_eval("[" + line[13:-4] + "]")

            with open(self.file_data.material_log_path, "r") as fd:
                material_dict = json.loads(fd.read())

            # Frequency/Temperature in operation point
            material_dict[f"T_{self.core.material.temperature}__f_{self.frequency}"] = {
                "sigma_core_real": self.core.material.complex_conductance.real,
                "sigma_core_imag": self.core.material.complex_conductance.imag,
                "magnetic_flux_density": magnetic_flux_density,
                "permeability_real": permeability_real,
                "permeability_imag": permeability_imag
            }

            # ====== save data as JSON ======
            with open(self.file_data.material_log_path, "w+", encoding='utf-8') as outfile:
                json.dump(material_dict, outfile, indent=2, ensure_ascii=False)

    def read_thermal_log(self) -> dict:
        """
        Read results from electromagnetic simulation.

        :return: Logfile as a dictionary
        :rtype: dict
        """
        with open(os.path.join(self.file_data.results_folder_path, "results_thermal.json"), "r") as fd:
            content = json.loads(fd.read())
            log = content

        return log

    def visualize(self):
        """
        Show simulation results.

        - a post simulation viewer
        - allows to open ".pos"-files in gmsh
        - For example current density, ohmic losses or the magnetic field density can be visualized
        """
        # ---------------------------------------- Visualization in gmsh ---------------------------------------

        logger.info("\n---\nVisualize fields in GMSH front end:\n")

        # gmsh.initialize()
        epsilon = 1e-9

        # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        # Colors
        # gmsh.option.setColor([(2, 1)], 50, 50, 50)
        # gmsh.option.setColor([(2, 2)], 0, 0, 230)
        # gmsh.option.setColor([(2, 3)], 150, 150, 0)
        # gmsh.option.setColor([(2, 4)], 150, 150, 0)
        # gmsh.option.setColor([(2, 5)], 150, 150, 0)
        # gmsh.option.setColor([(2, 6)], 150, 150, 0)
        # gmsh.option.setColor([(2, 7)], 150, 150, 0)
        # gmsh.option.setNumber("Mesh.SurfaceFaces", 1)
        # gmsh.option.setNumber("Mesh.ColorCarousel", 1)
        # gmsh.option.setNumber("Mesh.LabelType", 1)

        # Mesh
        gmsh.option.setNumber("Mesh.SurfaceEdges", 0)

        if self.simulation_type == SimulationType.FreqDomain:
            view = 0
            
            if any(self.windings[i].conductor_type != ConductorType.RoundLitz for i in range(len(self.windings))):
                # Ohmic losses (weighted effective value of current density)
                gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2F_density.pos"))
                gmsh.option.setNumber(f"View[{view}].ScaleType", 2)
                gmsh.option.setNumber(f"View[{view}].RangeType", 2)
                gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
                gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{view}].NbIso", 40)
                gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
                logger.info(gmsh.option.getNumber(f"View[{view}].Max"))
                view += 1

            if any(self.windings[i].conductor_type == ConductorType.RoundLitz for i in range(len(self.windings))):
                # Ohmic losses (weighted effective value of current density)
                gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2H_density.pos"))
                gmsh.option.setNumber(f"View[{view}].ScaleType", 2)
                gmsh.option.setNumber(f"View[{view}].RangeType", 2)
                gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
                gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
                gmsh.option.setNumber(f"View[{view}].NbIso", 40)
                view += 1

            # Magnetic flux density
            gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "Magb.pos"))
            gmsh.option.setNumber(f"View[{view}].ScaleType", 1)
            gmsh.option.setNumber(f"View[{view}].RangeType", 1)
            gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
            gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
            gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
            gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
            gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
            gmsh.option.setNumber(f"View[{view}].NbIso", 40)
            view += 1

        if self.simulation_type == SimulationType.ElectroStatic:
            # Visualization for electrostatic simulations
            view = 0

            # Potentials
            if any(self.windings[i].conductor_type != ConductorType.RoundLitz for i in range(len(self.windings))):
                gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "Potential.pos"))
                gmsh.option.setNumber(f"View[{view}].ScaleType", 1)
                gmsh.option.setNumber(f"View[{view}].RangeType", 2)
                gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
                gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{view}].NbIso", 40)
                gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
                view += 1

                # Potential on core
                gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "Voltage_Core_Map.pos"))
                gmsh.option.setNumber(f"View[{view}].ScaleType", 1)
                gmsh.option.setNumber(f"View[{view}].RangeType", 2)
                gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
                gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{view}].NbIso", 40)
                gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
                view += 1

            # Electric Field
            gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "MagE.pos"))
            gmsh.option.setNumber(f"View[{view}].ScaleType", 2)
            gmsh.option.setNumber(f"View[{view}].RangeType", 2)
            gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
            gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
            gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
            gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
            gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
            gmsh.option.setNumber(f"View[{view}].NbIso", 40)
            gmsh.option.setNumber(f"View[{view}].ShowTime", 0)

            view += 1

            # Stored energy
            # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "We.pos"))
            # gmsh.option.setNumber(f"View[{view}].ScaleType", 2)
            # gmsh.option.setNumber(f"View[{view}].RangeType", 2)
            # gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
            # gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
            # gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
            # gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
            # gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
            # gmsh.option.setNumber(f"View[{view}].NbIso", 40)
            # gmsh.option.setNumber(f"View[{view}].ShowTime", 0)

            view += 1

            # Displacement Field
            gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "MagD.pos"))
            gmsh.option.setNumber(f"View[{view}].ScaleType", 2)
            gmsh.option.setNumber(f"View[{view}].RangeType", 2)
            gmsh.option.setNumber(f"View[{view}].SaturateValues", 1)
            gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
            gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
            gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
            gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
            gmsh.option.setNumber(f"View[{view}].NbIso", 40)
            gmsh.option.setNumber(f"View[{view}].ShowTime", 0)
            view += 1

        if self.simulation_type == SimulationType.TimeDomain:
            # merge view files
            gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'j2F_density.pos'))
            gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'j2H_density.pos'))
            gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'Magb.pos'))

            v = gmsh.view.getTags()
            # We set some options for each post-processing view:

            if any(self.windings[i].conductor_type != ConductorType.RoundLitz for i in range(len(self.windings))):
                # Ohmic losses (weighted effective value of current density)
                # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2F_density.pos"))
                gmsh.option.setNumber(f"View[{v[0]}].ScaleType", 2)
                gmsh.option.setNumber(f"View[{v[0]}].RangeType", 3)
                gmsh.option.setNumber(f"View[{v[0]}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{v[0]}].CustomMin", gmsh.option.getNumber(f"View[{v[0]}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{v[0]}].CustomMax", gmsh.option.getNumber(f"View[{v[0]}].Max"))
                gmsh.option.setNumber(f"View[{v[0]}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{v[0]}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{v[0]}].NbIso", 40)
                gmsh.option.setNumber(f"View[{v[0]}].ShowTime", 4)
                gmsh.option.setNumber(f"View[{v[0]}].TimeStep", 1)
                gmsh.option.setNumber(f"View[{v[0]}].Time", 1)
                gmsh.option.setNumber(f"View[{v[0]}].NbTimeStep", 1)

                if any(self.windings[i].conductor_type == ConductorType.RoundLitz for i in range(len(self.windings))):
                    # Ohmic losses (weighted effective value of current density)
                    # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2H_density.pos"))
                    gmsh.option.setNumber(f"View[{v[1]}].ScaleType", 2)
                    gmsh.option.setNumber(f"View[{v[1]}].RangeType", 3)
                    gmsh.option.setNumber(f"View[{v[1]}].SaturateValues", 1)
                    gmsh.option.setNumber(f"View[{v[1]}].CustomMin", gmsh.option.getNumber(f"View[{v[1]}].Min") + epsilon)
                    gmsh.option.setNumber(f"View[{v[1]}].CustomMax", gmsh.option.getNumber(f"View[{v[1]}].Max"))
                    gmsh.option.setNumber(f"View[{v[1]}].ColormapNumber", 1)
                    gmsh.option.setNumber(f"View[{v[1]}].IntervalsType", 2)
                    gmsh.option.setNumber(f"View[{v[1]}].NbIso", 40)
                    gmsh.option.setNumber(f"View[{v[1]}].ShowTime", 4)
                    gmsh.option.setNumber(f"View[{v[1]}].TimeStep", 1)
                    gmsh.option.setNumber(f"View[{v[1]}].Time", 1)
                    gmsh.option.setNumber(f"View[{v[1]}].NbTimeStep", 1)

                # Magnetic flux density
                # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "Magb.pos"))
                gmsh.option.setNumber(f"View[{v[2]}].ScaleType", 1)
                gmsh.option.setNumber(f"View[{v[2]}].RangeType", 3)
                gmsh.option.setNumber(f"View[{v[2]}].CustomMin", gmsh.option.getNumber(f"View[{v[2]}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{v[2]}].CustomMax", gmsh.option.getNumber(f"View[{v[2]}].Max"))
                gmsh.option.setNumber(f"View[{v[2]}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{v[2]}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{v[2]}].ShowTime", 4)
                gmsh.option.setNumber(f"View[{v[2]}].NbIso", 40)
                gmsh.option.setNumber(f"View[{v[2]}].TimeStep", 1)
                gmsh.option.setNumber(f"View[{v[2]}].Time", 1)
                gmsh.option.setNumber(f"View[{v[2]}].NbTimeStep", 1)

        """
        # Vector Potential
        gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "raz.pos"))
        gmsh.option.setNumber(f"View[{view}].ScaleType", 1)
        gmsh.option.setNumber(f"View[{view}].RangeType", 1)
        gmsh.option.setNumber(f"View[{view}].CustomMin", gmsh.option.getNumber(f"View[{view}].Min") + epsilon)
        gmsh.option.setNumber(f"View[{view}].CustomMax", gmsh.option.getNumber(f"View[{view}].Max"))
        gmsh.option.setNumber(f"View[{view}].ColormapNumber", 1)
        gmsh.option.setNumber(f"View[{view}].IntervalsType", 2)
        gmsh.option.setNumber(f"View[{view}].NbIso", 40)
        view += 1
        """

        gmsh.fltk.run()
        # gmsh.finalize()

    def live_visualization_2d(self):
        """
        Show live visualization of the time-domain simulation results.

        - a post simulation viewer
        - allows to open ".pos"-files in gmsh
        - For example current density, ohmic losses or the magnetic field density can be visualized
        """
        logger.info("\n---\nVisualize fields in GMSH front end:\n")
        gmsh.initialize()
        epsilon = 1e-9

        # merge view files
        gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'j2F_density.pos'))
        gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'j2H_density.pos'))
        gmsh.merge(os.path.join(self.file_data.e_m_fields_folder_path, 'Magb.pos'))
        # to show the magnetic field in space and time step, merge b_grid, if it is existed
        b_grid = os.path.join(self.file_data.e_m_fields_folder_path, "b_grid.pos")
        has_b_grid = os.path.exists(b_grid)
        if has_b_grid:
            gmsh.merge(b_grid)

        # Show the GUI:
        if '-nopopup' not in sys.argv:
            gmsh.fltk.initialize()

        v = gmsh.view.getTags()
        if len(v) == 0:
            logger.info("No .pos views found in:", self.file_data.e_m_fields_folder_path)
            gmsh.finalize()
            return
        # We set some options for each post-processing view:
        # Mesh
        gmsh.option.setNumber("Mesh.SurfaceEdges", 0)

        if any(self.windings[i].conductor_type != ConductorType.RoundLitz for i in range(len(self.windings))):
            # Ohmic losses (weighted effective value of current density)
            # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2F_density.pos"))
            gmsh.option.setNumber(f"View[{v[0]}].ScaleType", 2)
            gmsh.option.setNumber(f"View[{v[0]}].RangeType", 3)
            gmsh.option.setNumber(f"View[{v[0]}].SaturateValues", 1)
            gmsh.option.setNumber(f"View[{v[0]}].CustomMin", gmsh.option.getNumber(f"View[{v[0]}].Min") + epsilon)
            gmsh.option.setNumber(f"View[{v[0]}].CustomMax", gmsh.option.getNumber(f"View[{v[0]}].Max"))
            gmsh.option.setNumber(f"View[{v[0]}].ColormapNumber", 1)
            gmsh.option.setNumber(f"View[{v[0]}].IntervalsType", 2)
            gmsh.option.setNumber(f"View[{v[0]}].NbIso", 40)
            gmsh.option.setNumber(f"View[{v[0]}].ShowTime", 4)
            gmsh.option.setNumber(f"View[{v[0]}].TimeStep", 1)
            gmsh.option.setNumber(f"View[{v[0]}].Time", 1)
            gmsh.option.setNumber(f"View[{v[0]}].NbTimeStep", 1)

            if any(self.windings[i].conductor_type == ConductorType.RoundLitz for i in range(len(self.windings))):
                # Ohmic losses (weighted effective value of current density)
                # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "j2H_density.pos"))
                gmsh.option.setNumber(f"View[{v[1]}].ScaleType", 2)
                gmsh.option.setNumber(f"View[{v[1]}].RangeType", 3)
                gmsh.option.setNumber(f"View[{v[1]}].SaturateValues", 1)
                gmsh.option.setNumber(f"View[{v[1]}].CustomMin", gmsh.option.getNumber(f"View[{v[1]}].Min") + epsilon)
                gmsh.option.setNumber(f"View[{v[1]}].CustomMax", gmsh.option.getNumber(f"View[{v[1]}].Max"))
                gmsh.option.setNumber(f"View[{v[1]}].ColormapNumber", 1)
                gmsh.option.setNumber(f"View[{v[1]}].IntervalsType", 2)
                gmsh.option.setNumber(f"View[{v[1]}].NbIso", 40)
                gmsh.option.setNumber(f"View[{v[1]}].ShowTime", 4)
                gmsh.option.setNumber(f"View[{v[1]}].TimeStep", 1)
                gmsh.option.setNumber(f"View[{v[1]}].Time", 1)
                gmsh.option.setNumber(f"View[{v[1]}].NbTimeStep", 1)

            # Magnetic flux density
            # gmsh.open(os.path.join(self.file_data.e_m_fields_folder_path, "Magb.pos"))
            gmsh.option.setNumber(f"View[{v[2]}].ScaleType", 1)
            gmsh.option.setNumber(f"View[{v[2]}].RangeType", 3)
            gmsh.option.setNumber(f"View[{v[2]}].CustomMin", gmsh.option.getNumber(f"View[{v[2]}].Min") + epsilon)
            gmsh.option.setNumber(f"View[{v[2]}].CustomMax", gmsh.option.getNumber(f"View[{v[2]}].Max"))
            gmsh.option.setNumber(f"View[{v[2]}].ColormapNumber", 1)
            gmsh.option.setNumber(f"View[{v[2]}].IntervalsType", 2)
            gmsh.option.setNumber(f"View[{v[2]}].ShowTime", 4)
            gmsh.option.setNumber(f"View[{v[2]}].NbIso", 40)
            gmsh.option.setNumber(f"View[{v[2]}].TimeStep", 1)
            gmsh.option.setNumber(f"View[{v[2]}].Time", 1)
            gmsh.option.setNumber(f"View[{v[2]}].NbTimeStep", 1)

        if has_b_grid:
            bgrid_view = v[-1]  # last merged
            gmsh.view.option.setString(bgrid_view, "Name", "B_field...")
            gmsh.view.option.setNumber(bgrid_view, "Axes", 1)
            gmsh.view.option.setNumber(bgrid_view, "IntervalsType", 2)
            gmsh.view.option.setNumber(bgrid_view, "Type", 2)  # graph mode
            gmsh.view.option.setNumber(bgrid_view, "AutoPosition", 0)
            gmsh.view.option.setNumber(bgrid_view, "PositionX", 50)
            gmsh.view.option.setNumber(bgrid_view, "PositionY", 50)
            gmsh.view.option.setNumber(bgrid_view, "Width", 350)
            gmsh.view.option.setNumber(bgrid_view, "Height", 250)

        # Configure views for 2D
        for vt in v:
            gmsh.view.option.setNumber(vt, "IntervalsType", 2)  # color shading
            gmsh.view.option.setNumber(vt, "ShowScale", 1)  # colorbar
            gmsh.view.option.setNumber(vt, "Visible", 1)  # ensure visible

        # Animate through time steps
        frames = int(gmsh.view.option.getNumber(v[0], "NbTimeStep"))
        t = 0
        while gmsh.fltk.isAvailable():
            for vt in v:
                gmsh.view.option.setNumber(vt, "TimeStep", t)
            gmsh.graphics.draw()
            time.sleep(0.2)  # seconds per frame
            t = (t + 1) % frames
        if '-nopopup' not in sys.argv:
            gmsh.fltk.run()
        gmsh.finalize()

    def get_loss_data(self, last_n_values: int, loss_type: str = 'litz_loss'):
        """
        Return the last n values from the chosen loss type logged in the result folder.

        :param last_n_values: _description_
        :type last_n_values: int
        :param loss_type: _description_, defaults to 'litz_loss'
        :type loss_type: str, optional
        """
        loss_file = None
        # Loss file location
        if loss_type == 'litz_loss':
            loss_file = 'j2H.dat'
        if loss_type == 'solid_loss':
            loss_file = 'j2F.dat'
        # Read the logged losses corresponding to the frequencies
        with open(os.path.join(self.file_data.e_m_values_folder_path, loss_file), newline='') as fd:
            reader = csv.reader(fd)
            data = list(reader)
        return data[-last_n_values:-1] + [data[-1]]

    def get_rolling_average(self, window_size):
        """
        Compute the rolling average for each result file and plots the original data.

        :param window_size: The size of the rolling window for calculating the average.
        :type window_size: int
        """

        def rolling_calculation(res_name: str, res_path: str):
            time_steps = []
            data = []
            # Reading data from the file
            with open(os.path.join(res_path, f"{res_name}.dat")) as fd:
                lines = fd.readlines()
            # Extracting time steps and data values from the file
            for line in lines:
                line_values = line.split()
                if len(line_values) == 2:
                    time_steps.append(float(line_values[0]))
                    data.append(float(line_values[1]))
            # Error handling: Raising error if window size is greater than the number of data points
            if window_size > len(data):
                raise ValueError("The window size should not be greater than the total number of data points.")
            # Creating a pandas DataFrame and computing the rolling average
            df = pd.DataFrame({'data': data})
            df['rolling_avg'] = df['data'].rolling(window_size, min_periods=1).mean()
            rolling_averages = df['rolling_avg'].tolist()

            # Plotting data with rolling average
            plt.figure(figsize=(10, 5))
            plt.plot(time_steps, data, label='Original Data')
            plt.plot(time_steps, rolling_averages, label=f'Rolling Average (Window Size: {window_size})')
            plt.xlabel('Time')
            plt.ylabel(res_name)
            plt.title(f'{res_name} with Rolling Average')
            plt.legend()
            plt.grid(True)
            plt.show()

        result_types = ["value"]  # can be extended as needed
        # Looping through each result type to process the files
        for res_type in result_types:
            res_path = self.file_data.e_m_values_folder_path if res_type == "value" else self.file_data.e_m_circuit_folder_path
            # some files are not needed for calculation /for ex. average files, so they are excluded
            all_files = os.listdir(res_path)
            dat_files = [file for file in all_files if file.endswith('.dat') and not file.endswith('_average.dat') and not file.endswith('_rms.dat')]

            for dat_file in dat_files:
                res_name = dat_file.replace('.dat', '')
                rolling_calculation(res_name, res_path)
            # Processing files in the winding-specific subdirectories, if they exist
            for index, _ in enumerate(self.windings, start=1):
                winding_folder_path = os.path.join(res_path, f"Winding_{index}")
                # some files are not needed for calculation /for ex. average files in sub winding files, so they are excluded
                if os.path.isdir(winding_folder_path):
                    winding_files = os.listdir(winding_folder_path)
                    winding_dat_files = [file for file in winding_files if file.endswith('.dat') and not file.endswith('_average.dat')]

                    for winding_dat_file in winding_dat_files:
                        res_name = winding_dat_file.replace('.dat', '')
                        rolling_calculation(res_name, winding_folder_path)

    def calculate_average_files(self):
        """
        Find the average value of all .dat files within the 'value' directory and each 'Winding_n' subdirectory.

        - For each .dat file, the method reads the time steps and corresponding data points.
        - Computes the average value by dividing the integral by the total duration of the time steps.
        - Writes the average value to a new file with the same base name as the input file but with an '_average.dat' suffix.
        - Repeats the same process for all .dat files within each 'Winding_n' subdirectory.
        - the method also calculates the RMS value and writes it to a new file with an '_rms.dat' suffix.
        - The output from this method is a set of new files containing the computed average and RMS values.
        - These files are saved in the same directory as the original data files.
        """
        result_types = ["value"]
        for res_type in result_types:
            res_path = self.file_data.e_m_values_folder_path if res_type == "value" else None
            # .dat files inside the 'value' directory
            all_files = os.listdir(res_path)
            dat_files = [file for file in all_files if file.endswith('.dat')]
            # finding the average of every .dat files inside the 'value' directory
            for dat_file in dat_files:
                res_name = dat_file.replace('.dat', '')
                time_steps = []
                data = []
                # Reading data from the file
                with open(os.path.join(res_path, f"{res_name}.dat")) as fd:
                    lines = fd.readlines()
                # Extracting time steps and data values from the file
                for line in lines:
                    line_values = line.split()
                    if len(line_values) == 2:
                        time_steps.append(float(line_values[0]))
                        data.append(float(line_values[1]))
                # finding the integral, and then calculating the average (integral(data)/T)
                integral = ff.calculate_quadrature_integral(time_steps, data)
                average = ff.calculate_average(integral, time_steps)
                # write average files
                output_filename = os.path.join(res_path, f"{res_name}_average.dat")

                # writing files for average values
                with open(output_filename, 'w') as file:
                    file.write(str(average))
                # finding the rms only for voltage_\d+.dat file, like (voltage_1, voltage_2 and so on)
                if re.match(r'Voltage_\d+', res_name):
                    integral_squared = ff.calculate_squared_quadrature_integral(time_steps, data)
                    rms = ff.calculate_rms(integral_squared, time_steps)
                    rms_output_filename = os.path.join(res_path, f"{res_name}_rms.dat")
                    with open(rms_output_filename, 'w') as file:
                        file.write(str(rms))

            # 'Winding_n' subdirectory (Winding_1, Winding_2, ...etc)
            for index, _ in enumerate(self.windings, start=1):
                winding_folder_path = os.path.join(res_path, f"Winding_{index}")
                # .dat files inside 'Winding_n' subdirectory
                if os.path.isdir(winding_folder_path):
                    winding_files = os.listdir(winding_folder_path)
                    winding_dat_files = [file for file in winding_files if file.endswith('.dat')]
                    # finding the average of every .dat files inside 'Winding_n' subdirectory
                    for winding_dat_file in winding_dat_files:
                        res_name = winding_dat_file.replace('.dat', '')
                        time_steps = []
                        data = []
                        # Reading data from the file
                        with open(os.path.join(winding_folder_path, f"{res_name}.dat")) as fd:
                            lines = fd.readlines()
                        # Extracting time steps and data values from the file
                        for line in lines:
                            line_values = line.split()
                            if len(line_values) == 2:
                                time_steps.append(float(line_values[0]))
                                data.append(float(line_values[1]))
                        # finding the integral, and then calculating the average (integral(data)/T)
                        integral = ff.calculate_quadrature_integral(time_steps, data)
                        average = ff.calculate_average(integral, time_steps)
                        # write average files
                        output_filename = os.path.join(winding_folder_path, f"{res_name}_average.dat")
                        # writing files for average values
                        with open(output_filename, 'w') as file:
                            file.write(str(average))

        # finding the average and RMS of current to use in log function
        for num in range(len(self.windings)):
            if self.current[num]:
                # sum the currents for every winding
                sum_current = sum(self.current[num])
                # finding the average of current for every winding and add it to list to use it in write_log function
                average = sum_current / len(self.current[num])
                self.average_currents.append(average)
                # find the rms for current [sqrt(integral(data)²/T]
                squared_integral = ff.calculate_squared_quadrature_integral(self.time, self.current[num])
                # finding the rms of current for every winding and add it to list to use it in write_log function
                i_rms = ff.calculate_rms(squared_integral, self.time)
                self.rms_currents.append(i_rms)

    def load_result(self, res_name: str, res_type: str = "value", last_n: int = 1, part: str = "real",
                    position: int = 0, average: bool = False, rms: bool = False):
        """
        Load the "last_n" parameters from a result file of the scalar quantity "res_name".

        Either the real or imaginary part can be chosen.

        :param part: "real" or "imaginary" part can be chosen
        :param res_name: name of the quantity
        :param res_type: type of the quantity: "value" or "circuit"
        :param last_n: Number of parameters to be loaded
        :param position:
        :return: last_n entries of the chosen result file
        :rtype: list
        :param average: average result or not, defined false
        :type average: bool
        :param rms: rms result or not, defined false
        :type rms: bool
        """
        if res_type == "value":
            res_path = self.file_data.e_m_values_folder_path
        elif res_type == "circuit":
            res_path = self.file_data.e_m_circuit_folder_path
        else:
            raise ValueError(f"Invalid res_type: {res_type}")

        if self.simulation_type == SimulationType.FreqDomain or self.simulation_type == SimulationType.ElectroStatic:

            with open(os.path.join(res_path, f"{res_name}.dat")) as fd:
                lines = fd.readlines()[-last_n:]
                if part == "real":
                    result = [float(line.split(sep=' ')[1 + 2 * position + 1]) for n, line in enumerate(lines)]
                if part == "imaginary":
                    result = [float(line.split(sep=' ')[2 + 2 * position + 1]) for n, line in enumerate(lines)]

        elif self.simulation_type == SimulationType.TimeDomain:

            if average:
                with open(os.path.join(res_path, f"{res_name}_average.dat")) as fd:
                    line = fd.readline().strip()
                    result = [float(line)]

            elif rms:
                with open(os.path.join(res_path, f"{res_name}_rms.dat")) as fd:
                    line = fd.readline().strip()
                    result = [float(line)]
            else:
                # time_steps = []
                # Initializing
                data = []
                with open(os.path.join(res_path, f"{res_name}.dat")) as fd:
                    lines = fd.readlines()
                    for line in lines:
                        line_values = line.split()
                        if len(line_values) == 2:
                            # time_steps.append(float(line_values[0]))
                            data.append(float(line_values[1]))

                result = list(zip(data))  # Returns list of (time, data) pairs

        return result

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -
    # Litz Approximation [internal methods]
    def generate_load_litz_approximation_parameters(self):
        """
        Determine the litz-approximation coefficients.

        Check if litz-approximation parameters exists. In case of non-existing litz-parameters for the certain litz, the litz parameters are generated directly
        """
        for num in range(len(self.windings)):
            if self.windings[num].conductor_type == ConductorType.RoundLitz:
                # ---
                # Litz Approximation Coefficients were created with 4 layers
                # That's why here a hard-coded 4 is implemented
                # if os.path.isfile(self.path +
                # f"/Strands_Coefficients/coeff/pB_RS_la{self.windings[num].ff}_{self.n_layers[num]}layer.dat"):
                if os.path.exists(os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "coeff", f"pB_RS_la{self.windings[num].ff}_4layer.dat")):
                    logger.info("Coefficients for stands approximation are found.")

                else:
                    # Rounding X to fit it with corresponding parameters from the database
                    X = self.red_freq[num]
                    X = np.around(X, decimals=3)
                    logger.info(f"Rounded Reduced frequency X = {X}")
                    self.create_strand_coeff(num)

    def create_strand_coeff(self, winding_number: int) -> None:
        """
        Create the initial strand coefficients for a certain litz wire.

        This function comes into account in case of the litz-coefficients are not known so far. After generating the litz-coefficients,
        the results are stored to avoid a second time-consuming strand coefficients generation.

        This function sends commands via text-file to gmsh to generate the strand coefficients. The onelab (gmsh) client is generated in a new instance.

        :param winding_number: Winding number
        :type winding_number: int
        """
        logger.info("\nPre-Simulation\n"
                    "-----------------------------------------\n"
                    "Create coefficients for strands approximation\n")

        text_file = open(os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "PreParameter.pro"), "w")

        # Litz Approximation Coefficients are created with 4 layers
        # That's why here a hard-coded 4 is implemented
        # text_file.write(f"NbrLayers = {self.n_layers[num]};\n")
        text_file.write("NbrLayers = 4;\n")
        text_file.write(f"Fill = {self.windings[winding_number].ff};\n")
        text_file.write(f"Rc = {self.windings[winding_number].strand_radius};\n")  # double named!!! must be changed
        text_file.close()
        cell_geo = os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "cell.geo")

        verbose = "-verbose 1" if self.is_onelab_silent else "-verbose 5"

        # Run gmsh as a sub client
        gmsh_client = os.path.join(self.file_data.onelab_folder_path, "gmsh")
        self.onelab_client.runSubClient("myGmsh", gmsh_client + " " + cell_geo + " -2 " + verbose)

        modes = [1, 2]  # 1 = "skin", 2 = "proximity"
        reduced_frequencies = np.linspace(0, self.max_reduced_frequency, int(self.max_reduced_frequency*4)+1)  # must be even
        for mode in modes:
            for rf in reduced_frequencies:
                # -- Pre-Simulation Settings --
                text_file = open(os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "PreParameter.pro"), "w")
                text_file.write(f"Rr_cell = {rf};\n")
                text_file.write(f"Mode = {mode};\n")
                # Litz Approximation Coefficients are created with 4 layers
                # That's why here a hard-coded 4 is implemented
                # text_file.write(f"NbrLayers = {self.n_layers[num]};\n")
                text_file.write("NbrLayers = 4;\n")
                text_file.write(f"Fill = {self.windings[winding_number].ff};\n")
                text_file.write(f"Rc = {self.windings[winding_number].strand_radius};\n")  # double named!!! must be changed
                text_file.close()

                # get model file names with correct path
                input_file = os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "cell_dat.pro")
                cell = os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "cell.pro")

                # Run simulations as sub clients
                mygetdp = os.path.join(self.file_data.onelab_folder_path, "getdp")
                self.onelab_client.runSubClient("myGetDP", mygetdp + " " + cell + " -input " + input_file + " -solve MagDyn_a " + verbose)

        # Formatting stuff
        # Litz Approximation Coefficients are created with 4 layers
        # That's why here a hard-coded 4 is implemented
        # files = [self.path + f"/Strands_Coefficients/coeff/pB_RS_la{self.windings
        # [num].ff}_{self.n_layers[num]}layer.dat",
        #         self.path + f"/Strands_Coefficients/coeff/pI_RS_la{self.windings
        #         [num].ff}_{self.n_layers[num]}layer.dat",
        # self.path + f"/Strands_Coefficients/coeff/qB_RS_la{self.windings
        #         [num].ff}_{self.n_layers[num]}layer.dat",
        # self.path + f"/Strands_Coefficients/coeff/qI_RS_la{self.windings[
        #         num].ff}_{self.n_layers[num]}layer.dat"]

        coeff_folder = os.path.join(self.file_data.e_m_strands_coefficients_folder_path, "coeff")
        if not os.path.isdir(coeff_folder):
            os.mkdir(coeff_folder)

        files = [os.path.join(coeff_folder, f"pB_RS_la{self.windings[winding_number].ff}_4layer.dat"),
                 os.path.join(coeff_folder, f"pI_RS_la{self.windings[winding_number].ff}_4layer.dat"),
                 os.path.join(coeff_folder, f"qB_RS_la{self.windings[winding_number].ff}_4layer.dat"),
                 os.path.join(coeff_folder, f"qI_RS_la{self.windings[winding_number].ff}_4layer.dat")]
        for i in range(0, 4):
            with fileinput.FileInput(files[i], inplace=True) as file:
                for line in file:
                    print(line.replace(' 0\n', '\n'), end='')

        # Corrects pB coefficient error at 0Hz
        # Must be changed in future in cell.pro
        for i in range(0, 4):
            with fileinput.FileInput(files[i], inplace=True) as file:
                for line in file:
                    print(line.replace(' 0\n', ' 1\n'), end='')

    #  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -  -
    # FEMM [alternative Solver]
    def femm_reference(self, freq: float, current: float, sign: bool = None, non_visualize: int = 0, mesh_size: float = 0.0, mesh_size_conductor: float = 0.0):
        """
        Allow reference simulations with the 2D open source electromagnetic FEM tool FEMM.

        Helpful to validate changes (especially in the Prolog Code).
        Blockprop <--> Group Convention:
                                            Ferrite := 0
                                            Air := 1
                                            Winding 1 := 2
                                            Winding 2 := 3
                                            ...
                                            Winding n := n+1

        :param sign:
        :type sign:
        :param non_visualize: Open FEMM or not
        :type non_visualize: int
        :param freq: Frequency in Hz
        :type freq: float
        :param current: Current in A
        :type current: float
        :param mesh_size: Mesh size
        :type mesh_size: float
        :param mesh_size_conductor: Conductor mesh size
        :type mesh_size_conductor: float
        """
        automesh = 1 if mesh_size == 0.0 else 0
        automesh_conductor = 1 if mesh_size_conductor == 0.0 else 0

        if os.name == 'nt':
            ff.install_pyfemm_if_missing()
            if not self.femm_is_imported:
                globals()["femm"] = __import__("femm")
                self.femm_is_imported = True
        else:
            raise Exception('You are using a computer that is not running windows. '
                            'This command is only executable on Windows computers.')

        self.file_data.create_folders(self.file_data.femm_folder_path)

        sign = sign or [1]

        if sign is None:
            sign = [1, 1]

        # == Pre Geometry ==
        self.high_level_geo_gen()

        # == Init ==
        femm.openfemm(non_visualize)
        femm.newdocument(0)
        femm.mi_probdef(freq, 'meters', 'axi', 1.e-8, 0, 30)

        # == Materials ==

        logger.info(f"{self.core.material.permeability_type=}, {self.core.material.complex_conductance.real=}")
        if self.core.material.permeability_type == PermeabilityType.FixedLossAngle:
            femm.mi_addmaterial('Ferrite', self.core.material.mu_r_abs, self.core.material.mu_r_abs, 0, 0, self.core.material.complex_conductance.real / 1e6,
                                0, 0, 1, 0, self.core.material.phi_mu_deg, self.core.material.phi_mu_deg)
        elif self.core.material.permeability_type == PermeabilityType.RealValue:
            femm.mi_addmaterial('Ferrite', self.core.material.mu_r_abs, self.core.material.mu_r_abs, 0, 0, self.core.material.complex_conductance.real / 1e6,
                                0, 0, 1, 0, self.core.material.phi_mu_deg, self.core.material.phi_mu_deg)
        else:
            femm.mi_addmaterial('Ferrite', self.core.material.mu_r_abs, self.core.material.mu_r_abs, 0, 0, self.core.material.complex_conductance.real / 1e6,
                                0, 0, 1, 0, 0, 0)
        femm.mi_addmaterial('Air', 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0)

        for i in range(0, len(self.windings)):
            if self.windings[i].conductor_type == ConductorType.RoundLitz:
                femm.mi_addmaterial('Litz', 1, 1, 0, 0, self.windings[i].cond_sigma / 1e6, 0, 0, 1, 5, 0, 0, self.windings[i].n_strands,
                                    2 * 1000 * self.windings[i].strand_radius)  # type := 5. last argument
                logger.info(f"Number of strands: {self.windings[i].n_strands}")
                logger.info(f"Diameter of strands in mm: {2 * 1000 * self.windings[i].strand_radius}")
            if self.windings[i].conductor_type == ConductorType.RoundSolid or self.windings[i].conductor_type == ConductorType.RectangularSolid:
                femm.mi_addmaterial('Copper', 1, 1, 0, 0, self.windings[i].cond_sigma / 1e6, 0, 0, 1, 0, 0, 0, 0, 0)

        # == Circuit ==
        # coil as seen from the terminals.
        for i in range(len(self.windings)):
            femm.mi_addcircprop('Winding' + str(i + 1), current[i] * sign[i], int(not self.windings[i].parallel))

        # == Geometry ==
        # Add core
        if self.air_gaps.number == 0:
            femm.mi_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.mi_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.mi_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.mi_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.mi_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.mi_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.mi_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.mi_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_outer[2, 1])
        elif self.air_gaps.number > 0:
            femm.mi_drawline(0, self.two_d_axi.p_air_gaps[0, 1],
                             self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1])
            femm.mi_drawline(self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.mi_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.mi_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.mi_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.mi_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1])
            femm.mi_drawline(self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1],
                             0, self.two_d_axi.p_air_gaps[2, 1])
            femm.mi_drawline(0, self.two_d_axi.p_air_gaps[2, 1],
                             0, self.two_d_axi.p_outer[2, 1])
            femm.mi_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.mi_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.mi_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.mi_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_air_gaps[0, 1])
        else:
            raise Exception("Negative air gap number is not allowed")
        # Add Coil

        # femm.mi_drawrectangle(self.two_d_axi.p_window[4, 0]+self.insulation.core_cond,
        # self.two_d_axi.p_window[4, 1]+self.component.insulation.core_cond,
        # self.two_d_axi.p_window[7, 0]-self.insulation.core_cond,
        # self.two_d_axi.p_window[7, 1]-self.insulation.core_cond)
        #
        # femm.mi_addblocklabel(self.two_d_axi.p_window[7, 0]-2*self.insulation.core_cond,
        # self.two_d_axi.p_window[7, 1]-2*self.insulation.core_cond)
        #
        # femm.mi_selectlabel(self.two_d_axi.p_window[7, 0]-2*self.insulation.core_cond,
        # self.two_d_axi.p_window[7, 1]-2*self.insulation.core_cond)
        #
        # femm.mi_setblockprop('Copper', 0, 1, 'icoil', 0, 0, 1)
        #
        # femm.mi_clearselected()

        for num in range(len(self.windings)):
            if self.windings[num].conductor_type in [ConductorType.RoundLitz, ConductorType.RoundSolid]:
                for i in range(0, int(self.two_d_axi.p_conductor[num].shape[0] / 5)):
                    # 0: center | 1: left | 2: top | 3: right | 4.bottom
                    femm.mi_drawarc(self.two_d_axi.p_conductor[num][5 * i + 1][0], self.two_d_axi.p_conductor[num][5 * i + 1][1],
                                    self.two_d_axi.p_conductor[num][5 * i + 3][0], self.two_d_axi.p_conductor[num][5 * i + 3][1],
                                    180, 2.5)
                    femm.mi_addarc(self.two_d_axi.p_conductor[num][5 * i + 3][0], self.two_d_axi.p_conductor[num][5 * i + 3][1],
                                   self.two_d_axi.p_conductor[num][5 * i + 1][0], self.two_d_axi.p_conductor[num][5 * i + 1][1],
                                   180, 2.5)
                    femm.mi_addblocklabel(self.two_d_axi.p_conductor[num][5 * i][0],
                                          self.two_d_axi.p_conductor[num][5 * i][1])
                    femm.mi_selectlabel(self.two_d_axi.p_conductor[num][5 * i][0],
                                        self.two_d_axi.p_conductor[num][5 * i][1])

                    winding_name = 'Winding' + str(num + 1)
                    if self.windings[num].conductor_type == ConductorType.RoundLitz:
                        femm.mi_setblockprop('Litz', automesh_conductor, mesh_size_conductor, winding_name, 0, num + 2, 1)
                    else:
                        femm.mi_setblockprop('Copper', automesh_conductor, mesh_size_conductor, winding_name, 0, num + 2, 1)

                    femm.mi_clearselected()
            elif self.windings[num].conductor_type == ConductorType.RectangularSolid:
                for i in range(0, int(self.two_d_axi.p_conductor[num].shape[0] / 5)):
                    # 0: left_bottom | 1: right_bottom | 2: left_top | 3: right_top | 4: center
                    left_bottom = self.two_d_axi.p_conductor[num][5 * i]
                    right_bottom = self.two_d_axi.p_conductor[num][5 * i + 1]
                    left_top = self.two_d_axi.p_conductor[num][5 * i + 2]
                    right_top = self.two_d_axi.p_conductor[num][5 * i + 3]
                    center = self.two_d_axi.p_conductor[num][5 * i + 4]
                    femm.mi_drawline(left_bottom[0], left_bottom[1], right_bottom[0], right_bottom[1])
                    femm.mi_drawline(right_bottom[0], right_bottom[1], right_top[0], right_top[1])
                    femm.mi_drawline(right_top[0], right_top[1], left_top[0], left_top[1])
                    femm.mi_drawline(left_top[0], left_top[1], left_bottom[0], left_bottom[1])
                    femm.mi_addblocklabel(center[0], center[1])
                    femm.mi_selectlabel(center[0], center[1])

                    winding_name = 'Winding' + str(num + 1)
                    femm.mi_setblockprop('Copper', automesh_conductor, mesh_size_conductor, winding_name, 0, num + 2, 1)

                    femm.mi_clearselected()
            else:
                raise Exception(f"FEMM Simulation not possible since ConductorType "
                                f"{self.windings[num].conductor_type} is not implemented")

        # Define an "open" boundary condition using the built-in function:
        femm.mi_makeABC()
        """
        # Alternative BC
        region_add = 1.1

        femm.mi_drawrectangle(0, region_add*self.two_d_axi.p_outer[0][1], region_add*self.two_d_axi.p_outer[3][0], 
        region_add*self.two_d_axi.p_outer[3][1])
        # mi_addboundprop('Asymptotic', 0, 0, 0, 0, 0, 0, 1 / (mu_0 * bound.width), 0, 2); % Mixed
        femm.mi_addboundprop('Asymptotic', 0, 0, 0, 0, 1, 50, 0, 0, 1)
        femm.mi_selectsegment(region_add*self.two_d_axi.p_outer[3][0], region_add*self.two_d_axi.p_outer[3][1])
        femm.mi_setsegmentprop('Asymptotic', 1, 1, 0, 0)
        """

        # == Labels/Designations ==

        # Label for core
        femm.mi_addblocklabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.mi_selectlabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.mi_setblockprop('Ferrite', automesh, mesh_size, '<None>', 0, 0, 0)
        femm.mi_clearselected()

        # Labels for air
        if self.air_gaps.number == 0:
            femm.mi_addblocklabel(self.two_d_axi.r_inner - 0.0001, 0)
            femm.mi_selectlabel(self.two_d_axi.r_inner - 0.001, 0)
            femm.mi_setblockprop('Air', automesh, mesh_size, '<None>', 0, 1, 0)
            femm.mi_clearselected()
        else:
            femm.mi_addblocklabel(0.001, 0)
            femm.mi_selectlabel(0.001, 0)
            femm.mi_setblockprop('Air', automesh, mesh_size, '<None>', 0, 1, 0)
            femm.mi_clearselected()
        femm.mi_addblocklabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        femm.mi_selectlabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        femm.mi_setblockprop('Air', automesh, mesh_size, '<None>', 0, 1, 0)
        femm.mi_clearselected()

        # Now, the finished input geometry can be displayed.
        femm.mi_zoomnatural()
        femm.mi_saveas(os.path.join(self.file_data.femm_folder_path, 'coil.fem'))
        femm.mi_analyze()
        femm.mi_loadsolution()

        # == Log results ==
        self.write_femm_log()

        """
        # If we were interested in the flux density at specific positions,
        # we could inquire at specific points directly:
        b0 = femm.mo_getb(0, 0)
        logger.info('Flux density at the center of the bar is %g T' % np.abs(b0[1]))
        b1 = femm.mo_getb(0.01, 0.05)
        logger.info(f"Flux density at r=1cm, z=5cm is {np.abs(b1[1])} T")

        # The program will report the terminal properties of the circuit:
        # current, voltage, and flux linkage
        vals = femm.mo_getcircuitproperties('icoil')


        # [i, v, [Phi]] = MOGetCircuitProperties["icoil"]

        # If we were interested in inductance, it could be obtained by
        # dividing flux linkage by current
        L = 1000 * np.abs(vals[2]) / np.abs(vals[0])
        logger.info('The self-inductance of the coil is %g mH' % L)

        # Or we could, for example, plot the results along a line using
        zee = []
        bee = []
        for n in range(-100, 101):
            b = femm.mo_getb(0.01, n)
            zee.append(n)
            bee.append(b[1])

        plt.plot(zee, bee)
        plt.ylabel('Flux Density, Tesla')
        plt.xlabel('Distance along the z-axis, mm')
        plt.title('Plot of flux density along the axis')
        plt.show()
        """
        # When the analysis is completed, FEMM can be shut down.
        # femm.closefemm()

    def write_femm_log(self):
        """Write logfile for FEMM, another open source tool for FEM simulations."""
        if os.name == 'nt':
            ff.install_pyfemm_if_missing()
            if not self.femm_is_imported:
                globals()["femm"] = __import__("femm")
                self.femm_is_imported = True
        else:
            raise Exception('You are using a computer that is not running windows. '
                            'This command is only executable on Windows computers.')

        file = open(self.file_data.femm_results_log_path, 'w+', encoding='utf-8')

        log = {}

        # logger.info(hyst_loss)
        # tmp = femm.mo_getcircuitproperties('Primary')
        # logger.info(tmp)
        # self.tot_loss_femm = 0.5 * tmp[0] * tmp[1]
        # logger.info(self.tot_loss_femm)

        # Write Circuit Properties
        # log["Circuit Properties"] = femm.mo_getcircuitproperties('Primary')

        # Write Hysteresis Losses
        femm.mo_groupselectblock(0)
        log["Hysteresis Losses"] = femm.mo_blockintegral(3)
        femm.mo_clearblock()

        # Primary Winding circuit Properties
        # circuit_properties_primary = femm.mo_getcircuitproperties('Primary')
        # log["Primary Current"] = circuit_properties_primary[0]
        # log["Primary Voltage"] = [circuit_properties_primary[1].real, circuit_properties_primary[1].imag]
        # log["Primary Flux"] = [circuit_properties_primary[2].real, circuit_properties_primary[2].imag]
        # log["Primary Self Inductance"] = [circuit_properties_primary[2].real / circuit_properties_primary[0],
        #                                  circuit_properties_primary[2].imag / circuit_properties_primary[0]]
        # log["Primary Mean Power"] = [0.5 * circuit_properties_primary[1].real * circuit_properties_primary[0],
        #                             0.5 * circuit_properties_primary[1].imag * circuit_properties_primary[0]]
        for i in range(len(self.windings)):
            circuit_properties = femm.mo_getcircuitproperties('Winding' + str(i + 1))
            log["Winding" + str(i + 1) + " Current"] = circuit_properties[0]
            log["Winding" + str(i + 1) + " Voltage"] = [circuit_properties[1].real, circuit_properties[1].imag]
            log["Winding" + str(i + 1) + " Flux"] = [circuit_properties[2].real, circuit_properties[2].imag]
            if circuit_properties[0] != 0:
                log["Winding" + str(i + 1) + " Self Inductance"] = [circuit_properties[2].real / circuit_properties[0],
                                                                    circuit_properties[2].imag / circuit_properties[0]]
            else:
                log["Winding" + str(i + 1) + " Self Inductance"] = [0, 0]
            log["Winding" + str(i + 1) + " Mean Power"] = [0.5 * circuit_properties[1].real * circuit_properties[0],
                                                           0.5 * circuit_properties[1].imag * circuit_properties[0]]

            # Obtain winding losses for each winding
            femm.mo_groupselectblock(i + 2)
            log["Winding" + str(i + 1) + " Losses"] = femm.mo_blockintegral(6).real
            femm.mo_clearblock()

        json.dump(log, file, indent=2, ensure_ascii=False)
        file.close()

    def femm_reference_electrostatic(self, voltages: list[list[float]], ground_core: bool = False, ground_outer_boundary: bool = False, non_visualize: int = 0,
                                     mesh_size: float = 0.0, mesh_size_conductor: float = 0.0, save_to_excel_file: bool = False,
                                     compare_femmt_to_femm: bool = False) -> None:
        """
        Set up a reference electrostatic simulation using FEMM.

        :param voltages: A list of voltages to be applied to each winding.
        :type voltages: list[list[float]]
        :param ground_core: Ground core.
        :type ground_core: bool
        :param ground_outer_boundary: Grounding outer boundary.
        :type ground_outer_boundary: bool
        :param non_visualize: Flag to control visualization.
        :param mesh_size: Mesh size for general areas.
        :param mesh_size_conductor: Mesh size specifically for conductors.
        :param save_to_excel_file: Save the log to excel file.
        :type save_to_excel_file: bool
        :param compare_femmt_to_femm: compare file logs between FEMMT and FEMM in excel form.
        :type compare_femmt_to_femm: bool
        """
        automesh = 1 if mesh_size == 0.0 else 0
        automesh_conductor = 1 if mesh_size_conductor == 0.0 else 0

        if os.name == 'nt':
            ff.install_pyfemm_if_missing()
            if not self.femm_is_imported:
                globals()["femm"] = __import__("femm")
                self.femm_is_imported = True
        else:
            raise Exception('This command is only executable on Windows computers.')

        self.file_data.create_folders(self.file_data.femm_folder_path)

        # Ensure voltages is a list
        if not isinstance(voltages, list):
            voltages = [voltages]

        # == Initialize FEMM ==
        femm.openfemm(non_visualize)
        femm.newdocument(1)  # 1 is for electrostatics

        # Proper use of required parameters
        femm.ei_probdef('meters', 'axi', 1e-8, 0, 30)  # units, type, precision, depth, and minangle

        # == Materials ==
        # Define materials with proper relative permittivity and volume charge density
        femm.ei_addmaterial('Air', 1, 1, 0, )

        # Core material
        core_permittivity = 5000  # Value for core material permittivity
        femm.ei_addmaterial('CoreMaterial', core_permittivity, core_permittivity, 0)

        # Insulation
        insulation_permittivity = 5.5
        femm.ei_addmaterial('InsulationMaterial', insulation_permittivity, insulation_permittivity, 0)

        # Conductor material
        femm.ei_addmaterial('Copper', 1, 1, 0)

        # == Geometry ==
        # Add core
        if self.air_gaps.number == 0:
            femm.ei_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.ei_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.ei_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.ei_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.ei_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.ei_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.ei_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.ei_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_outer[2, 1])
        elif self.air_gaps.number > 0:
            femm.ei_drawline(0, self.two_d_axi.p_air_gaps[0, 1],
                             self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1])
            femm.ei_drawline(self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.ei_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.ei_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.ei_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.ei_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1])
            femm.ei_drawline(self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1],
                             0, self.two_d_axi.p_air_gaps[2, 1])
            femm.ei_drawline(0, self.two_d_axi.p_air_gaps[2, 1],
                             0, self.two_d_axi.p_outer[2, 1])
            femm.ei_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.ei_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.ei_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.ei_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_air_gaps[0, 1])
        else:
            raise Exception("Negative air gap number is not allowed")

        # Add Insulation
        if self.insulation.bobbin_dimensions:
            if self.insulation.max_aspect_ratio == 0:
                # If no aspect ratio is set insulations will not be drawn
                return
            else:
                insulation_delta = self.mesh_data.c_window / self.insulation.max_aspect_ratio

                # Handle the insulation delta for electrostatic transformer
                # top - bot
                bobbin_h = self.insulation.bobbin_window_h
                insulation_delta_top_bot = (self.core.window_h - bobbin_h) / 2
                # left
                bobbin_inner_diameter = self.insulation.bobbin_inner_diameter / 2
                core_inner_diameter = self.core.core_inner_diameter / 2
                insulation_delta_left = bobbin_inner_diameter - core_inner_diameter
            # Useful points for insulation creation
            left_x = self.core.core_inner_diameter / 2 + insulation_delta_left
            top_y = self.core.window_h / 2 - insulation_delta_top_bot
            right_x = self.core.r_inner - insulation_delta
            bot_y = -self.core.window_h / 2 + insulation_delta_top_bot

            # Useful lengths
            left_iso_width = self.insulation.core_cond[2] - insulation_delta - insulation_delta
            top_iso_height = self.insulation.core_cond[0] - insulation_delta - insulation_delta
            right_iso_width = self.insulation.core_cond[3] - insulation_delta - insulation_delta
            bot_iso_height = self.insulation.core_cond[1] - insulation_delta - insulation_delta

            # Left insulation
            femm.ei_drawline(left_x, top_y - top_iso_height - insulation_delta,
                             left_x + left_iso_width, top_y - top_iso_height - insulation_delta)
            femm.ei_drawline(left_x + left_iso_width, top_y - top_iso_height - insulation_delta,
                             left_x + left_iso_width, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(left_x + left_iso_width, bot_y + bot_iso_height + insulation_delta,
                             left_x, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(left_x, bot_y + bot_iso_height + insulation_delta,
                             left_x, top_y - top_iso_height - insulation_delta)

            # top insulation
            femm.ei_drawline(left_x, top_y,
                             right_x, top_y)
            femm.ei_drawline(right_x, top_y,
                             right_x, top_y - top_iso_height)
            femm.ei_drawline(right_x, top_y - top_iso_height,
                             left_x, top_y - top_iso_height)
            femm.ei_drawline(left_x, top_y - top_iso_height,
                             left_x, top_y)

            # right insulation
            femm.ei_drawline(right_x - right_iso_width, top_y - top_iso_height - insulation_delta,
                             right_x, top_y - top_iso_height - insulation_delta)
            femm.ei_drawline(right_x, top_y - top_iso_height - insulation_delta,
                             right_x, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(right_x, bot_y + bot_iso_height + insulation_delta,
                             right_x - right_iso_width, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(right_x - right_iso_width, bot_y + bot_iso_height + insulation_delta,
                             right_x - right_iso_width, top_y - top_iso_height - insulation_delta)
            # bot insulation
            femm.ei_drawline(left_x, bot_y + bot_iso_height,
                             right_x, bot_y + bot_iso_height)
            femm.ei_drawline(right_x, bot_y + bot_iso_height,
                             right_x, bot_y)
            femm.ei_drawline(right_x, bot_y,
                             left_x, bot_y)
            femm.ei_drawline(left_x, bot_y,
                             left_x, bot_y + bot_iso_height)
        else:
            if self.insulation.max_aspect_ratio == 0:
                # If no aspect ratio is set insulations will not be drawn
                return
            else:
                insulation_delta = self.mesh_data.c_window / self.insulation.max_aspect_ratio

            # Useful points for insulation creation
            left_x = self.core.core_inner_diameter / 2 + insulation_delta
            top_y = self.core.window_h / 2 - insulation_delta
            right_x = self.core.r_inner - insulation_delta
            bot_y = -self.core.window_h / 2 + insulation_delta

            # Useful lengths
            left_iso_width = self.insulation.core_cond[2] - insulation_delta - insulation_delta
            top_iso_height = self.insulation.core_cond[0] - insulation_delta - insulation_delta
            right_iso_width = self.insulation.core_cond[3] - insulation_delta - insulation_delta
            bot_iso_height = self.insulation.core_cond[1] - insulation_delta - insulation_delta

            # Left insulation
            femm.ei_drawline(left_x, top_y - top_iso_height - insulation_delta,
                             left_x + left_iso_width, top_y - top_iso_height - insulation_delta)
            femm.ei_drawline(left_x + left_iso_width, top_y - top_iso_height - insulation_delta,
                             left_x + left_iso_width, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(left_x + left_iso_width, bot_y + bot_iso_height + insulation_delta,
                             left_x, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(left_x, bot_y + bot_iso_height + insulation_delta,
                             left_x, top_y - top_iso_height - insulation_delta)

            # top insulation
            femm.ei_drawline(left_x, top_y,
                             right_x, top_y)
            femm.ei_drawline(right_x, top_y,
                             right_x, top_y - top_iso_height)
            femm.ei_drawline(right_x, top_y - top_iso_height,
                             left_x, top_y - top_iso_height)
            femm.ei_drawline(left_x, top_y - top_iso_height,
                             left_x, top_y)

            # right insulation
            femm.ei_drawline(right_x - right_iso_width, top_y - top_iso_height - insulation_delta,
                             right_x, top_y - top_iso_height - insulation_delta)
            femm.ei_drawline(right_x, top_y - top_iso_height - insulation_delta,
                             right_x, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(right_x, bot_y + bot_iso_height + insulation_delta,
                             right_x - right_iso_width, bot_y + bot_iso_height + insulation_delta)
            femm.ei_drawline(right_x - right_iso_width, bot_y + bot_iso_height + insulation_delta,
                             right_x - right_iso_width, top_y - top_iso_height - insulation_delta)
            # bot insulation
            femm.ei_drawline(left_x, bot_y + bot_iso_height,
                             right_x, bot_y + bot_iso_height)
            femm.ei_drawline(right_x, bot_y + bot_iso_height,
                             right_x, bot_y)
            femm.ei_drawline(right_x, bot_y,
                             left_x, bot_y)
            femm.ei_drawline(left_x, bot_y,
                             left_x, bot_y + bot_iso_height)

        # Now select the segments to assign zero voltage for core
        if ground_core:
            boundary_segments = [
                # Segments for the core and winding, including the two horizontal air gap lines
                (0, self.two_d_axi.p_air_gaps[0, 1], self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1]),
                (self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1], self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1]),
                (self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1], self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1]),
                (self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1], self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1]),
                (self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1], self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1]),
                (self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1], self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1]),
                (self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1], 0, self.two_d_axi.p_air_gaps[2, 1]),
            ]

            for segment in boundary_segments:
                x_start, y_start, x_end, y_end = segment
                femm.ei_selectsegment((x_start + x_end) / 2, (y_start + y_end) / 2)
                femm.ei_addboundprop('ZeroVoltage', 0, 0, 0, 0, 0)
                femm.ei_setsegmentprop('ZeroVoltage', 0, 1, 0, 1, '<None>')
                femm.ei_clearselected()

        if ground_outer_boundary:
            # Now ground the outer boundary lines
            outer_boundary_segments = [
                # Left bottom vertical segment
                # (0, self.two_d_axi.p_outer[0, 1], 0, self.two_d_axi.p_air_gaps[0, 1]),
                # bottom horizontal segment
                (self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1], 0, self.two_d_axi.p_outer[0, 1]),
                # right vertical segment
                (self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1], self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1]),
                # top horizontal segment
                (0, self.two_d_axi.p_outer[2, 1], self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1]),
                # Left top vertical segment
                # (0, self.two_d_axi.p_outer[0, 3], 0, self.two_d_axi.p_air_gaps[2, 2])
            ]

            for segment in outer_boundary_segments:
                x_start, y_start, x_end, y_end = segment
                femm.ei_selectsegment((x_start + x_end) / 2, (y_start + y_end) / 2)  # Select the segment by its midpoint
                femm.ei_addboundprop('Ground', 0, 0, 0, 0, 0)  # Add boundary property for grounding
                femm.ei_setsegmentprop('Ground', 0, 1, 0, 1, '<None>')  # Set segment property to apply grounding
                femm.ei_clearselected()

        turn_index = 0  # Initialize the turn index for tracking
        # Iterate through each winding
        for winding_index, winding_voltages in enumerate(voltages):
            # Calculate the number of turns for the current winding
            num_turns = int(self.two_d_axi.p_conductor[winding_index].shape[0] / 5)

            if len(winding_voltages) != num_turns:
                raise ValueError(f"Mismatch between the number of turns and voltages for winding {winding_index + 1}")

            # Iterate through each turn in the winding
            for i in range(num_turns):
                # Draw arcs for the conductor (turn)
                femm.ei_drawarc(self.two_d_axi.p_conductor[winding_index][5 * i + 1][0], self.two_d_axi.p_conductor[winding_index][5 * i + 1][1],
                                self.two_d_axi.p_conductor[winding_index][5 * i + 3][0], self.two_d_axi.p_conductor[winding_index][5 * i + 3][1],
                                180, 2.5)
                femm.ei_addarc(self.two_d_axi.p_conductor[winding_index][5 * i + 3][0], self.two_d_axi.p_conductor[winding_index][5 * i + 3][1],
                               self.two_d_axi.p_conductor[winding_index][5 * i + 1][0], self.two_d_axi.p_conductor[winding_index][5 * i + 1][1],
                               180, 2.5)
                # Calculate the center and radius for selecting the conductor turn
                x_center = self.two_d_axi.p_conductor[winding_index][5 * i][0]
                y_center = self.two_d_axi.p_conductor[winding_index][5 * i][1]
                radius = x_center - self.two_d_axi.p_conductor[winding_index][5 * i + 1][0]
                # Select all entities within the circular region around the conductor center
                femm.ei_selectcircle(x_center, y_center, radius, 4)

                conductor_name = f'Turn{turn_index + 1}'
                femm.ei_setarcsegmentprop(2.5, '<None>', 0, turn_index + 5, conductor_name)
                femm.ei_clearselected()

                # Add a block label at the center of the conductor turn
                femm.ei_addblocklabel(x_center, y_center)

                # Select the block label and apply conductor properties
                femm.ei_selectlabel(x_center, y_center)

                # Assign conductor properties with a unique name and apply voltage
                femm.ei_addconductorprop(conductor_name, winding_voltages[i], 0, 1)

                # Set block properties, using a unique group for each conductor
                femm.ei_setblockprop('Copper', automesh_conductor, mesh_size_conductor, turn_index + 5)

                # Clear selection to ensure no overlap in label assignments
                femm.ei_clearselected()

                # Increment the turn index for the next iteration
                turn_index += 1

        # Define an open boundary condition for electrostatics
        if not ground_outer_boundary and not ground_core:
            femm.ei_makeABC(5, 0.5, 0.0, 0.0, 1)
        else:
            femm.ei_makeABC()
        # femm.ei_makeABC(5, 0.5, 0.0, 0.0, 1)

        # == Labels/Designations ==
        # Label for core
        femm.ei_addblocklabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.ei_selectlabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.ei_setblockprop('CoreMaterial', automesh, mesh_size, 1)
        femm.ei_clearselected()

        # Labels for air inside the core
        if self.air_gaps.number == 0:
            femm.ei_addblocklabel(self.two_d_axi.r_inner - 0.0001, 0)
            femm.ei_selectlabel(self.two_d_axi.r_inner - 0.001, 1)
            femm.ei_setblockprop('Air', automesh, mesh_size, 2)
            femm.ei_clearselected()
        else:
            femm.ei_addblocklabel(0.001, 0)
            femm.ei_selectlabel(0.001, 0)
            femm.ei_setblockprop('Air', automesh, mesh_size, 2)
            femm.ei_clearselected()

        # Add a block label for the outer region to define it as 'Air'
        femm.ei_addblocklabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        femm.ei_selectlabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        femm.ei_setblockprop('Air', automesh, mesh_size, 3)  # Assign 'Air' as the material
        femm.ei_clearselected()

        # Add Block Labels for Insulation
        if self.insulation.flag_insulation:
            # Calculate positions for insulation block labels
            left_insulation_label_x = left_x + left_iso_width / 2
            left_insulation_label_y = (top_y - top_iso_height - insulation_delta + bot_y + bot_iso_height + insulation_delta) / 2

            top_insulation_label_x = (left_x + right_x) / 2
            top_insulation_label_y = top_y - top_iso_height / 2

            right_insulation_label_x = right_x - right_iso_width / 2
            right_insulation_label_y = (top_y - top_iso_height - insulation_delta + bot_y + bot_iso_height + insulation_delta) / 2

            bot_insulation_label_x = (left_x + right_x) / 2
            bot_insulation_label_y = bot_y + bot_iso_height / 2

            # Add and set block properties for each insulation region
            # Left insulation
            femm.ei_addblocklabel(left_insulation_label_x, left_insulation_label_y)
            femm.ei_selectlabel(left_insulation_label_x, left_insulation_label_y)
            femm.ei_setblockprop('InsulationMaterial', automesh, mesh_size, 4)
            femm.ei_clearselected()

            # Top insulation
            femm.ei_addblocklabel(top_insulation_label_x, top_insulation_label_y)
            femm.ei_selectlabel(top_insulation_label_x, top_insulation_label_y)
            femm.ei_setblockprop('InsulationMaterial', automesh, mesh_size, 4)
            femm.ei_clearselected()

            # Right insulation
            femm.ei_addblocklabel(right_insulation_label_x, right_insulation_label_y)
            femm.ei_selectlabel(right_insulation_label_x, right_insulation_label_y)
            femm.ei_setblockprop('InsulationMaterial', automesh, mesh_size, 4)
            femm.ei_clearselected()

            # Bottom insulation
            femm.ei_addblocklabel(bot_insulation_label_x, bot_insulation_label_y)
            femm.ei_selectlabel(bot_insulation_label_x, bot_insulation_label_y)
            femm.ei_setblockprop('InsulationMaterial', automesh, mesh_size, 4)
            femm.ei_clearselected()

        # Save, analyze, and load the solution
        femm.ei_zoomnatural()
        femm.ei_saveas(os.path.join(self.file_data.femm_folder_path, 'coil_electrostatic.FEE'))
        femm.ei_analyze()
        femm.ei_loadsolution()

        # Log results
        self.write_femm_electrostatic_log(voltages)
        # Convert the log JSON file to Excel
        if save_to_excel_file:
            json_file_path = self.file_data.femm_results_log_path
            output_excel_path = os.path.splitext(json_file_path)[0] + ".xlsx"
            ff.json_to_excel(json_file_path, output_excel_path)
        # Compare .xlsx files between FEMMT and FEMM.
        if compare_femmt_to_femm:
            femmt_excel_path = os.path.splitext(self.file_data.electrostatic_results_log_path)[0] + ".xlsx"
            femm_excel_path = os.path.splitext(self.file_data.femm_results_log_path)[0] + ".xlsx"
            comparison_output_directory = os.path.dirname(self.file_data.electrostatic_results_log_path)
            comparison_output_path = os.path.join(comparison_output_directory, "comparison_results.xlsx")
            ff.compare_excel_files(femmt_excel_path, femm_excel_path, comparison_output_path)
            logger.info(f"Comparison data for all sheets has been successfully written to {comparison_output_path}")

    def write_femm_electrostatic_log(self, voltages):
        """
        Write log file for electrostatic simulation to compute capacitance based on stored energy.

        :param voltages: A list of voltages to be applied to each winding.
        :type voltages: List of List
        """
        if os.name == 'nt':
            ff.install_pyfemm_if_missing()
            if not self.femm_is_imported:
                globals()["femm"] = __import__("femm")
                self.femm_is_imported = True
        else:
            raise Exception('This command is only executable on Windows computers.')

        file = open(self.file_data.femm_results_log_path, 'w+', encoding='utf-8')

        log_dict = {"charges": {}, "energy": {}, "average_voltages": {}, "capacitances": {}}

        # Select air inside the core
        femm.eo_groupselectblock(2)
        # Get stored energy in the air inside the core (0 represents stored energy)
        stored_energy_air = femm.eo_blockintegral(0)
        log_dict["energy"]["stored_air"] = stored_energy_air[0]
        femm.eo_clearblock()

        # Select the core
        femm.eo_groupselectblock(1)
        stored_energy_core = femm.eo_blockintegral(0)
        log_dict["energy"]["stored_core"] = stored_energy_core[0]
        femm.eo_clearblock()

        # select insulation
        # if self.insulation.flag_insulation:
        #     femm.eo_groupselectblock(4)
        #     stored_energy_insulation = femm.eo_blockintegral(0)
        #     log_dict["energy"]["stored_bobbin"] = stored_energy_insulation[0]
        #     femm.eo_clearblock()

        # select the core
        femm.eo_groupselectblock(1)
        # Select air inside the core
        femm.eo_groupselectblock(2)
        stored_energy = femm.eo_blockintegral(0)
        # select insulation
        if self.insulation.flag_insulation:
            femm.eo_groupselectblock(4)

        # Select all turn groups across all windings
        for winding_index, _ in enumerate(voltages):
            num_turns = int(self.two_d_axi.p_conductor[winding_index].shape[0] / 5)
            base_turn_group = winding_index * num_turns
            for turn_number in range(5, 5 + num_turns):
                turn_group = base_turn_group + turn_number
                femm.eo_groupselectblock(turn_group)

        stored_energy_component = femm.eo_blockintegral(0)
        log_dict["energy"]["stored_component"] = stored_energy_component[0]
        femm.eo_clearblock()

        # If stored_energy is a list, take the first element
        if isinstance(stored_energy, list):
            stored_energy = stored_energy[0]

        log_dict["energy"]["stored_component"] = stored_energy

        # === Calculate Average Voltage in Core ===
        # Define points within the core to sample voltage values
        core_points = [
            # Bottom boundary points
            (self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1]),
            (self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1]),
            # Top boundary points
            (self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1]),
            (self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1]),
            # Left boundary points
            (self.two_d_axi.p_air_gaps[0, 0], self.two_d_axi.p_air_gaps[0, 1]),
            (self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1]),
            # Right boundary points
            (self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1]),
            (self.two_d_axi.p_air_gaps[2, 0], self.two_d_axi.p_air_gaps[2, 1]),
            # (self.two_d_axi.p_window[4, 0] + 0.001, self.two_d_axi.p_window[4, 1] + 0.001),
            # (self.two_d_axi.p_window[6, 0] - 0.001, self.two_d_axi.p_window[6, 1] - 0.001)
            (0, self.two_d_axi.p_outer[1, 1]),
            (self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[1, 1]),
            (self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1]),
            (0, self.two_d_axi.p_outer[3, 1])
        ]

        total_voltage = 0
        num_points = len(core_points)

        # Sum the voltages at each sampled point
        for (x, y) in core_points:
            voltage = femm.eo_getv(x, y)  # Directly get the voltage at the point
            if voltage is not None:
                total_voltage += voltage

        # Calculate average voltage in the core
        average_voltage_core = total_voltage / num_points
        log_dict["average_voltages"] = {}
        log_dict["average_voltages"]["core"] = average_voltage_core
        # Calculate capacitance between each pair of turns using the stored energy and voltage differences
        capacitance_within = {}

        # Iterate through each winding
        for w1_index, winding_voltages in enumerate(voltages):
            winding_name = f"Winding_{w1_index + 1}"
            capacitance_within[winding_name] = {}

            # Capacitance within the same winding
            for i, voltage1 in enumerate(winding_voltages):
                turn_name = f"Turn_{i + 1}"
                capacitance_within[winding_name][turn_name] = {}

                for j, voltage2 in enumerate(winding_voltages):
                    if i != j:
                        voltage_difference = abs(voltage2 - voltage1)

                        if voltage_difference == 0:
                            if stored_energy == 0:
                                capacitance_within[winding_name][turn_name][f"to_Turn_{j + 1}"] = float('NaN')
                            else:
                                capacitance_within[winding_name][turn_name][f"to_Turn_{j + 1}"] = float('Infinity')
                        else:
                            capacitance = 2 * stored_energy / (voltage_difference ** 2)
                            capacitance_within[winding_name][turn_name][f"to_Turn_{j + 1}"] = capacitance

        # # Capacitance between different windings
        capacitance_between = {}
        for w1_index in range(len(voltages)):
            for w2_index in range(w1_index + 1, len(voltages)):
                winding1_voltages = voltages[w1_index]
                winding2_voltages = voltages[w2_index]
                winding1_name = f"Winding_{w1_index + 1}"
                winding2_name = f"Winding_{w2_index + 1}"

                if winding1_name not in capacitance_between:
                    capacitance_between[winding1_name] = {}
                if winding2_name not in capacitance_between[winding1_name]:
                    capacitance_between[winding1_name][winding2_name] = {}

                # Calculate capacitance between every pair of turns from different windings
                for i, voltage1 in enumerate(winding1_voltages):
                    turn1_name = f"Turn_{i + 1}"
                    if turn1_name not in capacitance_between[winding1_name][winding2_name]:
                        capacitance_between[winding1_name][winding2_name][turn1_name] = {}

                    for j, voltage2 in enumerate(winding2_voltages):
                        turn2_name = f"Turn_{j + 1}"
                        voltage_difference = abs(voltage2 - voltage1)

                        if voltage_difference == 0:
                            if stored_energy == 0:
                                capacitance_between[winding1_name][winding2_name][turn1_name][f"to_{turn2_name}"] = float('NaN')
                            else:
                                capacitance_between[winding1_name][winding2_name][turn1_name][f"to_{turn2_name}"] = float('Infinity')
                        else:
                            capacitance = 2 * stored_energy / (voltage_difference ** 2)
                            capacitance_between[winding1_name][winding2_name][turn1_name][f"to_{turn2_name}"] = capacitance

                            # Add reciprocal capacitance for symmetry
                            if winding2_name not in capacitance_between:
                                capacitance_between[winding2_name] = {}
                            if winding1_name not in capacitance_between[winding2_name]:
                                capacitance_between[winding2_name][winding1_name] = {}
                            if turn2_name not in capacitance_between[winding2_name][winding1_name]:
                                capacitance_between[winding2_name][winding1_name][turn2_name] = {}
                            capacitance_between[winding2_name][winding1_name][turn2_name][f"to_{turn1_name}"] = capacitance

        # Capacitance between each turn and the core
        capacitance_between_turns_core = {}
        for winding_index, winding_voltages in enumerate(voltages):
            winding_name = f"Winding_{winding_index + 1}"
            capacitance_between_turns_core[winding_name] = {}

            for i, voltage in enumerate(winding_voltages):
                turn_name = f"Turn_{i + 1}"
                voltage_difference = abs(voltage - average_voltage_core)
                if voltage_difference == 0:
                    capacitance_between_turns_core[winding_name][turn_name] = float('NaN') if stored_energy == 0 else float('Infinity')
                else:
                    capacitance = 2 * stored_energy / (voltage_difference ** 2)
                    capacitance_between_turns_core[winding_name][turn_name] = capacitance

        log_dict["capacitances"]["within_winding"] = capacitance_within
        log_dict["capacitances"]["between_windings"] = capacitance_between
        log_dict["capacitances"]["between_turns_core"] = capacitance_between_turns_core

        # Write to file
        json.dump(log_dict, file, indent=2, ensure_ascii=False)
        file.close()

        logger.info(f"Electrostatic capacitance log saved to: {self.file_data.femm_results_log_path}")

    @staticmethod
    def calculate_point_average(x1: float, y1: float, x2: float, y2: float) -> tuple[float, float]:
        """
        Calculate the middle point between two given points.

        :param x1: Point1 x
        :type x1: float
        :param y1: Point1 y
        :type y1: float
        :param x2: Point2 x
        :type x2: float
        :param y2: Point2 y
        :type y2: float
        :return: Average Point x, y
        :rtype: float, float
        """
        # TODO Move to femmt_functions
        return (x1 + x2) / 2, (y1 + y2) / 2

    def femm_thermal_validation(self, thermal_conductivity_dict: dict, boundary_temperature: dict, case_gap_top: float,
                                case_gap_right: float, case_gap_bot: float):
        """
        Create a thermal model in femm and simulates it with the given thermal conductivities.

        :param thermal_conductivity_dict: dict containing conductivities for air, winding, case, core
        :type thermal_conductivity_dict: dict
        :param boundary_temperature: dict containing temperatures on boundary lines
        :type boundary_temperature: dict
        :param case_gap_top: Length top case
        :type case_gap_top: float
        :param case_gap_right: Length right case
        :type case_gap_right: float
        :param case_gap_bot: Length bot case
        :type case_gap_bot: float
        """
        # Optional usage of FEMM tool by David Meeker
        # 2D Mesh and FEM interfaces (only for Windows machines)
        if os.name == 'nt':
            ff.install_pyfemm_if_missing()
            if not self.femm_is_imported:
                globals()["femm"] = __import__("femm")
                self.femm_is_imported = True
        else:
            raise Exception('You are using a computer that is not running windows. '
                            'This command is only executable on Windows computers.')

        # Get paths
        femm_model_file_path = os.path.join(self.file_data.femm_folder_path, "thermal-validation.FEH")

        self.file_data.create_folders(self.file_data.femm_folder_path)

        # Extract losses
        losses = read_results_log(self.file_data.e_m_results_log_path)

        # Extract wire_radii
        wire_radii = [winding.conductor_radius for winding in self.windings]

        # == Init ==
        femm.openfemm(0)
        femm.newdocument(2)
        femm.hi_probdef("meters", "axi", 1.e-8, 0)

        # == Materials ==
        # Core
        k_core = thermal_conductivity_dict["core"]
        q_vol_core = losses["core"] / self.calculate_core_volume()
        # c_core = 0.007
        c_core = 0

        # Air
        k_air = thermal_conductivity_dict["air"]
        q_vol_air = 0
        # c_air = 1004.7
        c_air = 0

        # Wire
        k_wire = thermal_conductivity_dict["winding"]
        # c_wire = 385
        c_wire = 0

        # Case
        k_case = thermal_conductivity_dict["case"]["top"]  # Does not matter when the regions all have the same thermal conductivity.
        q_vol_case = 0
        # c_case = 0.01
        c_case = 0

        # Air gap
        k_air_gap = thermal_conductivity_dict["air_gaps"]
        q_vol_air_gap = 0
        c_air_gap = 0

        # Setup winding list
        winding_losses_list = []
        for i in range(1, 10):
            key = f"winding{i}"
            inner_winding_list = []
            if key in losses:
                for winding in losses[key]["turns"]:
                    inner_winding_list.append(winding)
            winding_losses_list.append(inner_winding_list)

        # Setup materials
        femm.hi_addmaterial('Core', k_core, k_core, q_vol_core, c_core)
        femm.hi_addmaterial('Air', k_air, k_air, q_vol_air, c_air)
        femm.hi_addmaterial('Air Gaps', k_air_gap, k_air_gap, q_vol_air_gap, c_air_gap)
        wire_distances = self.get_wire_distances()

        # Check the type of conductor for this winding
        for winding_index, winding in enumerate(winding_losses_list):
            for i in range(len(winding)):
                # Add a new material to FEMM with Litz conductor properties
                femm.hi_addmaterial(f'Wire_{winding_index}_{i}', k_wire, k_wire, calculate_heat_flux_round_wire(winding[i], wire_radii[winding_index],
                                                                                                                wire_distances[winding_index][i]), c_wire)
        femm.hi_addmaterial('Case', k_case, k_case, q_vol_case, c_case)

        # Add boundary condition
        femm.hi_addboundprop("Boundary", 0, boundary_temperature, 0, 0, 0, 0)
        femm.hi_addboundprop("NeumannBoundary", 1, 0, 0, 0, 0, 0)

        # == Geometry ==
        self.high_level_geo_gen()
        # Add core
        if self.air_gaps.number == 0:
            femm.hi_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.hi_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.hi_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.hi_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.hi_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.hi_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.hi_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.hi_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_outer[2, 1])
        elif self.air_gaps.number > 0:
            femm.hi_drawline(0, self.two_d_axi.p_air_gaps[0, 1],
                             self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1])
            femm.hi_drawline(self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1],
                             self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1])
            femm.hi_drawline(self.two_d_axi.p_window[4, 0], self.two_d_axi.p_window[4, 1],
                             self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1])
            femm.hi_drawline(self.two_d_axi.p_window[5, 0], self.two_d_axi.p_window[5, 1],
                             self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1])
            femm.hi_drawline(self.two_d_axi.p_window[7, 0], self.two_d_axi.p_window[7, 1],
                             self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1])
            femm.hi_drawline(self.two_d_axi.p_window[6, 0], self.two_d_axi.p_window[6, 1],
                             self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1])
            femm.hi_drawline(self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1],
                             0, self.two_d_axi.p_air_gaps[2, 1])
            femm.hi_drawline(0, self.two_d_axi.p_air_gaps[2, 1],
                             0, self.two_d_axi.p_outer[2, 1])
            femm.hi_drawline(0, self.two_d_axi.p_outer[2, 1],
                             self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1])
            femm.hi_drawline(self.two_d_axi.p_outer[3, 0], self.two_d_axi.p_outer[3, 1],
                             self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1])
            femm.hi_drawline(self.two_d_axi.p_outer[1, 0], self.two_d_axi.p_outer[1, 1],
                             0, self.two_d_axi.p_outer[0, 1])
            femm.hi_drawline(0, self.two_d_axi.p_outer[0, 1],
                             0, self.two_d_axi.p_air_gaps[0, 1])

            # In order for the simulation to work the air_gap must be closed:
            femm.hi_drawline(0, self.two_d_axi.p_air_gaps[0, 1], 0, self.two_d_axi.p_air_gaps[2, 1])

            # Close air gap to separate from air
            femm.hi_drawline(self.two_d_axi.p_air_gaps[1, 0], self.two_d_axi.p_air_gaps[1, 1],
                             self.two_d_axi.p_air_gaps[3, 0], self.two_d_axi.p_air_gaps[3, 1])
        else:
            raise Exception("Negative air gap number is not allowed")

        # Add case
        femm.hi_drawline(0, self.two_d_axi.p_outer[2, 1],
                         0, self.two_d_axi.p_outer[2, 1] + case_gap_top)  # Top left line
        femm.hi_drawline(0, self.two_d_axi.p_outer[2, 1] + case_gap_top,
                         self.two_d_axi.p_outer[3, 0] + case_gap_right, self.two_d_axi.p_outer[3, 1] + case_gap_top)  # Top line
        femm.hi_drawline(self.two_d_axi.p_outer[3, 0] + case_gap_right, self.two_d_axi.p_outer[3, 1] + case_gap_top,
                         self.two_d_axi.p_outer[1, 0] + case_gap_right, self.two_d_axi.p_outer[1, 1] - case_gap_bot)  # Right line
        femm.hi_drawline(self.two_d_axi.p_outer[1, 0] + case_gap_right, self.two_d_axi.p_outer[1, 1] - case_gap_bot,
                         0, self.two_d_axi.p_outer[0, 1] - case_gap_bot)  # Bottom line
        femm.hi_drawline(0, self.two_d_axi.p_outer[0, 1] - case_gap_bot,
                         0, self.two_d_axi.p_outer[0, 1])  # Bottom right line

        # Create boundary
        # femm.hi_selectsegment(*self.calculatePointAverage(0, self.two_d_axi.p_outer[2, 1], 0,
        # self.two_d_axi.p_outer[2, 1] + caseGapTop))
        femm.hi_selectsegment(*MagneticComponent.calculate_point_average(0, self.two_d_axi.p_outer[2, 1] + case_gap_top,
                                                                         self.two_d_axi.p_outer[3, 0] + case_gap_right,
                                                                         self.two_d_axi.p_outer[3, 1] + case_gap_top))
        femm.hi_setsegmentprop("NeumannBoundary", 0, 1, 0, 2, "<None>")
        femm.hi_clearselected()

        femm.hi_selectsegment(*MagneticComponent.calculate_point_average(self.two_d_axi.p_outer[3, 0] + case_gap_right,
                                                                         self.two_d_axi.p_outer[3, 1] + case_gap_top,
                                                                         self.two_d_axi.p_outer[1, 0] + case_gap_right,
                                                                         self.two_d_axi.p_outer[1, 1] - case_gap_bot))
        femm.hi_selectsegment(*MagneticComponent.calculate_point_average(self.two_d_axi.p_outer[1, 0] + case_gap_right,
                                                                         self.two_d_axi.p_outer[1, 1] - case_gap_bot, 0,
                                                                         self.two_d_axi.p_outer[0, 1] - case_gap_bot))
        # femm.hi_selectsegment(*self.calculatePointAverage(0, self.two_d_axi.p_outer[0, 1] - caseGapBot,
        # 0, self.two_d_axi.p_outer[0, 1]))
        femm.hi_setsegmentprop("Boundary", 0, 1, 0, 2, "<None>")
        femm.hi_clearselected()

        # Add case material
        material_x, material_y = self.calculate_point_average(0, self.two_d_axi.p_outer[2, 1], 0, self.two_d_axi.p_outer[2, 1] + case_gap_top)
        femm.hi_addblocklabel(material_x + 0.001, material_y)
        femm.hi_selectlabel(material_x + 0.001, material_y)
        femm.hi_setblockprop('Case', 1, 0, 0)
        femm.hi_clearselected()

        # Add Coil
        for num in range(len(self.windings)):
            for i in range(0, int(self.two_d_axi.p_conductor[num].shape[0] / 5)):
                # 0: center | 1: left | 2: top | 3: right | 4.bottom
                femm.hi_drawarc(self.two_d_axi.p_conductor[num][5 * i + 1][0], self.two_d_axi.p_conductor[num][5 * i + 1][1],
                                self.two_d_axi.p_conductor[num][5 * i + 3][0], self.two_d_axi.p_conductor[num][5 * i + 3][1],
                                180, 2.5)
                femm.hi_addarc(self.two_d_axi.p_conductor[num][5 * i + 3][0], self.two_d_axi.p_conductor[num][5 * i + 3][1],
                               self.two_d_axi.p_conductor[num][5 * i + 1][0], self.two_d_axi.p_conductor[num][5 * i + 1][1],
                               180, 2.5)
                femm.hi_addblocklabel(self.two_d_axi.p_conductor[num][5 * i][0],
                                      self.two_d_axi.p_conductor[num][5 * i][1])
                femm.hi_selectlabel(self.two_d_axi.p_conductor[num][5 * i][0],
                                    self.two_d_axi.p_conductor[num][5 * i][1])
                if num == 0:
                    femm.hi_setblockprop(f'Wire_{num}_{i}', 1, 0, 1)
                if num == 1:
                    femm.hi_setblockprop(f'Wire_{num}_{i}', 1, 0, 1)
                femm.hi_clearselected()

        # Define an "open" boundary condition using the built-in function:
        # femm.hi_makeABC()

        # == Labels/Designations ==
        # Label for air and air gap
        if self.air_gaps.number == 0:
            femm.hi_addblocklabel(self.two_d_axi.r_inner - 0.0001, 0)
            femm.hi_selectlabel(self.two_d_axi.r_inner - 0.001, 0)
            femm.hi_setblockprop('Air', 1, 0, 0)
            femm.hi_clearselected()
        else:
            femm.hi_addblocklabel(self.two_d_axi.r_inner - 0.0001, 0)
            femm.hi_selectlabel(self.two_d_axi.r_inner - 0.001, 0)
            femm.hi_setblockprop('Air', 1, 0, 0)
            femm.hi_clearselected()
            femm.hi_addblocklabel(0.001, 0)
            femm.hi_selectlabel(0.001, 0)
            femm.hi_setblockprop('Air Gaps', 1, 0, 0)
            femm.hi_clearselected()

        # Label for core
        femm.hi_addblocklabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.hi_selectlabel(self.two_d_axi.p_outer[3, 0] - 0.001, self.two_d_axi.p_outer[3, 1] - 0.001)
        femm.hi_setblockprop('Core', 1, 0, 0)
        femm.hi_clearselected()

        # Not needed when the core is the boundary
        # femm.hi_addblocklabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        # femm.hi_selectlabel(self.two_d_axi.p_outer[3, 0] + 0.001, self.two_d_axi.p_outer[3, 1] + 0.001)
        # femm.hi_setblockprop('Air', 1, 0, 0)
        # femm.hi_clearselected()

        # Now, the finished input geometry can be displayed.
        femm.hi_zoomnatural()
        femm.hi_saveas(femm_model_file_path)
        femm.hi_analyze()
        femm.hi_loadsolution()
        input()  # So the window stays open
        # femm.closefemm()

    @staticmethod
    def encode_settings(o) -> dict:
        """
        Encode the magnetic component in a dictionary.

        :param o: Magnetic component containing the model.
        :type o: MagneticComponent
        :return: Model encodes as dictionary
        :rtype: dict
        """
        content = {
            "simulation_name": o.simulation_name,
            "date": datetime.today().strftime('%Y-%m-%d %H:%M:%S'),
            "component_type": o.component_type.name,
            "working_directory": o.file_data.working_directory,
            "core": o.core.to_dict(),
            "winding_windows": [ww.to_dict() for ww in o.winding_windows],
        }

        if o.air_gaps is not None:
            content["air_gaps"] = o.air_gaps.to_dict()

        if o.insulation is not None:
            content["insulation"] = o.insulation.to_dict()

        if o.stray_path is not None:
            content["stray_path"] = o.stray_path.__dict__

        return content

    @staticmethod
    def decode_settings_from_log(log_file_path: str, working_directory: str = None, verbosity: Verbosity = Verbosity.Silent):
        """
        Read the given log and returns the magnetic component from the log.

        :param log_file_path: Path to the log file
        :type log_file_path: str
        :param working_directory: If the working directory shall be a different from the log file enter a new one here, defaults to None
        :type working_directory: str, optional
        :param verbosity: Set the verbosity to choose your destination. E.g. ToConsole or ToFile
        :type verbosity: femmt.Verbosity
        :return: Magnetic component containing the model
        :rtype: MagneticComponent
        """
        if not os.path.isfile(log_file_path):
            raise Exception(f"File {log_file_path} does not exists or is not a file!")

        with open(log_file_path, "r") as fd:
            content = json.load(fd)
            settings = content["simulation_settings"]

        if settings is not None:
            cwd = working_directory if working_directory is not None else settings["working_directory"]
            geo = MagneticComponent(component_type=ComponentType[settings["component_type"]], working_directory=cwd, onelab_verbosity=verbosity)

            settings["core"]["loss_approach"] = LossApproach[settings["core"]["loss_approach"]]
            core_type = settings["core"]["core_type"]
            if core_type == CoreType.Single:
                core_dimensions = SingleCoreDimensions(core_inner_diameter=settings["core"]["core_inner_diameter"], window_w=settings["core"]["window_w"],
                                                       window_h=settings["core"]["window_h"], core_h=settings["core"]["core_h"])

            elif core_type == CoreType.Stacked:
                core_dimensions = StackedCoreDimensions(core_inner_diameter=settings["core"]["core_inner_diameter"], window_w=settings["core"]["window_w"],
                                                        window_h_bot=settings["core"]["window_h_bot"], window_h_top=settings["core"]["window_h_top"])
                # ToDo: core_h not implemented yet.
                # core_h=settings["core"]["core_h"])
            else:
                raise ValueError("unknown core_type for decoding from result_log.")

            if settings["core"]["material_model_type"] == CoreMaterialType.Linear:
                core_material = LinearComplexCoreMaterial(mu_r_abs=settings["core"]["mu_r_abs"], phi_mu_deg=settings["core"]["phi_mu_deg"],
                                                          dc_conductivity=settings["core"]["dc_conductivity"], eps_r_abs=settings["core"]["eps_r_abs"],
                                                          phi_eps_deg=settings["core"]["phi_eps_deg"])

            elif settings["core"]["material_model_type"] == CoreMaterialType.Imported:
                core_material = ImportedComplexCoreMaterial(material=settings["core"]["material"], temperature=settings["core"]["temperature"],
                                                            permeability_datasource=settings["core"]["permeability_datasource"],
                                                            permeability_datatype=settings["core"]["permeability_datatype"],
                                                            permeability_measurement_setup=settings["core"]["permeability_measurement_setup"],
                                                            permittivity_datasource=settings["core"]["permittivity_datasource"],
                                                            permittivity_datatype=settings["core"]["permittivity_datatype"],
                                                            permittivity_measurement_setup=settings["core"]["permittivity_measurement_setup"])

            core = Core(core_type=settings["core"]["core_type"], core_dimensions=core_dimensions, material=core_material,
                        detailed_core_model=settings["core"]["correct_outer_leg"])
            geo.set_core(core)

            if "air_gaps" in settings:
                air_gaps = AirGaps(AirGapMethod[settings["air_gaps"]["method"]], core)
                for air_gap in settings["air_gaps"]["air_gaps"]:
                    air_gaps.add_air_gap(AirGapLegPosition[air_gap["leg_position"]], air_gap["height"], air_gap["position_value"], )
                geo.set_air_gaps(air_gaps)

            if "insulation" in settings:
                insulation = Insulation()
                insulation.add_core_insulations(*settings["insulation"]["core_insulations"])
                insulation.add_winding_insulations(settings["insulation"]["inner_winding_insulations"])
                geo.set_insulation(insulation)

            if "stray_path" in settings:
                stray_path = StrayPath(**settings["stray_path"])
                geo.set_stray_path(stray_path)

            new_virtual_winding_windows = []
            winding_windows = settings["winding_windows"]
            for winding_window in winding_windows:
                virtual_winding_windows = winding_window["virtual_winding_windows"]
                for vww in virtual_winding_windows:
                    turns = vww["turns"]
                    conductors = []
                    for winding in vww["windings"]:
                        winding_number = winding["winding_number"]
                        conductor = Conductor(winding["winding_number"], material=ConductorMaterial[winding["material"]], temperature=winding["temperature"])
                        conductor_type = ConductorType[winding["conductor_type"]]
                        if conductor_type == ConductorType.RectangularSolid:
                            conductor.set_rectangular_conductor(winding["thickness"])
                        elif conductor_type == ConductorType.RoundLitz:
                            # 3 of 4 wire preferences are allowed, so fill-factor is set to None,
                            # even the value is known from the log.
                            conductor.set_litz_round_conductor(winding["conductor_radius"], winding["number_strands"], winding["strand_radius"], None,
                                                               ConductorArrangement[winding["conductor_arrangement"]])
                        elif conductor_type == ConductorType.RoundSolid:
                            conductor.set_solid_round_conductor(winding["conductor_radius"], ConductorArrangement[winding["conductor_arrangement"]])
                        else:
                            raise Exception(f"Unknown conductor type {conductor_type.name}")

                        conductors.append(conductor)

                    new_vww = VirtualWindingWindow(vww["bot_bound"], vww["top_bound"], vww["left_bound"], vww["right_bound"])
                    winding_type = WindingType[vww["winding_type"]]
                    if winding_type == WindingType.Single:
                        logger.info("Winding Type Single")
                        winding_scheme = WindingScheme[vww["winding_scheme"]] if vww["winding_scheme"] is not None else None
                        wrap_para_type = WrapParaType[vww["wrap_para"]] if vww["wrap_para"] is not None else None
                        alignment = Align[vww["alignment"]] if vww["alignment"] is not None else None
                        placing_strategy = ConductorDistribution[vww["placing_strategy"]] if vww["placing_strategy"] is not None else None
                        zigzag = vww["zigzag"] if vww["zigzag"] is not None else None
                        foil_vertical_placing_strategy = FoilVerticalDistribution[vww["foil_vertical_placing_strategy"]] if \
                            vww["foil_vertical_placing_strategy"] is not None else None
                        foil_horizontal_placing_strategy = FoilHorizontalDistribution[vww["foil_horizontal_placing_strategy"]] if \
                            vww["foil_horizontal_placing_strategy"] is not None else None
                        new_vww.set_winding(conductor=conductors[0], turns=turns[winding_number], winding_scheme=winding_scheme, alignment=alignment,
                                            placing_strategy=placing_strategy, zigzag=zigzag, wrap_para_type=wrap_para_type,
                                            foil_vertical_placing_strategy=foil_vertical_placing_strategy,
                                            foil_horizontal_placing_strategy=foil_horizontal_placing_strategy)
                        logger.info(turns[0])
                    elif winding_type == WindingType.TwoInterleaved:
                        new_vww.set_interleaved_winding(conductors[0], turns[0], conductors[1], turns[1],
                                                        InterleavedWindingScheme[vww["winding_scheme"]], vww["winding_insulation"])
                    else:
                        raise Exception(f"Winding type {winding_type} is not implemented")
                    new_virtual_winding_windows.append(new_vww)

            winding_window = WindingWindow(core, insulation)
            winding_window.virtual_winding_windows = new_virtual_winding_windows
            geo.set_winding_windows([winding_window])

            return geo

        raise Exception(f"Couldn't extract settings from file {log_file_path}")

    def draw_component_mask(self, pixels_per_mm: int = 5) -> None:
        """
        Draw a component mask image from FEMMT geometry data.

        :param pixels_per_mm: Pixel density used when the original aspect ratio is preserved.
        :type pixels_per_mm: int
        """
        logger.info("Generate component drawing.")

        def sort_points_clockwise(points: np.ndarray) -> np.ndarray:
            """
            Sort a set of 2D points in clockwise order around their center.

            :param points: Array of 2D points with shape (N, 2).
            :type points: np.ndarray
            :return: Points sorted in clockwise order.
            :rtype: np.ndarray
            """
            center = np.mean(points, axis=0)
            angles = np.arctan2(points[:, 1] - center[1], points[:, 0] - center[0])
            return points[np.argsort(angles)]

        def draw_polygon(coordinates: np.ndarray, gray_value: int) -> None:
            """
            Draw a filled polygon on the image using gray scale.

            :param coordinates: List of (x, y) coordinates representing the polygon vertices.
            :type coordinates: list of tuple
            :param gray_value: Gray scale value to fill the polygon with (0–255).
            :type gray_value: int
            """
            pixels = [to_pixel(x, y) for x, y in coordinates]
            draw.polygon(pixels, fill=gray_value)

        def to_pixel(x: int, y: int) -> tuple[int, int]:
            """
            Convert real-world coordinates (x, y) to pixel coordinates for image rendering.

            :param x: X-coordinate in real-world units.
            :type x: int
            :param y: Y-coordinate in real-world units.
            :type y: int
            :return: Corresponding pixel coordinates as (x_pixel, y_pixel).
            :rtype: tuple[int, int]
            """
            x_pixel = int((x - min_x) * scale_x)
            y_pixel = int((y - min_y) * scale_y)
            return x_pixel, height_pixel - y_pixel

        with open(self.file_data.coordinates_description_log_path, "r") as file:
            data_coordinates = json.load(file)

        with open(self.file_data.e_m_results_log_path, "r") as file:
            data_e_m_result_log = json.load(file)

        # Data extraction
        p_outer = [tuple(p) for p in data_coordinates["p_outer"]]

        # Sort points clockwise
        p_outer_sorted = sort_points_clockwise(np.array(p_outer))

        p_air_gap_center = [tuple(p) for p in data_coordinates.get("p_air_gap_center", [])]
        lengths_air_gap = data_coordinates.get("lengths_air_gap", [])

        p_cond_center_1 = [tuple(p[:2]) for p in data_coordinates.get("p_cond_center_1", [])]
        radius_cond_1 = data_coordinates.get("radius_cond_1", 0)

        p_cond_center_2 = [tuple(p[:2]) for p in data_coordinates.get("p_cond_center_2", [])]
        radius_cond_2 = data_coordinates.get("radius_cond_2", 0)

        if self.core.geometry.core_type == CoreType.Single:
            thickness_core_insulation = list(data_e_m_result_log["simulation_settings"]["insulation"]["core_insulations"])
            p_ww = [tuple(p) for p in data_coordinates["p_ww"]]
            p_ww_sorted = sort_points_clockwise(np.array(p_ww))
            # Determine limits
            all_x = np.concatenate([p_outer_sorted[:, 0], p_ww_sorted[:, 0]])
            all_y = np.concatenate([p_outer_sorted[:, 1], p_ww_sorted[:, 1]])
            min_x, max_x = all_x.min(), all_x.max()
            min_y, max_y = all_y.min(), all_y.max()
            pixels_per_unit = pixels_per_mm * FACTOR_MM_TO_M  # mm → m
            width_pixel = int((max_x - min_x) * pixels_per_unit)
            height_pixel = int((max_y - min_y) * pixels_per_unit)
            scale_x = scale_y = pixels_per_unit

            mask = Image.new("L", (width_pixel, height_pixel), 0)
            draw = ImageDraw.Draw(mask)

            # 1. Core
            draw_polygon(p_outer_sorted, 50)

            # 2. Core Insulation
            (x0, y0), (x1, y1), (x2, y2), (x3, y3) = p_ww
            t_top, t_bottom, t_left, t_right = thickness_core_insulation
            core_insulation_bot = np.array([
                (x2 + t_left, y2 - t_top), (x3 - t_right, y2 - t_top),
                (x3 - t_right, y1 + t_bottom), (x2 + t_left, y1 + t_bottom)
            ])

            # 3. Air Gaps
            for center, length in zip(p_air_gap_center, lengths_air_gap, strict=False):
                x, y = center
                half_length = length / 2

                right_bound = p_ww[0][0]
                left_bound = 0

                pixel_right, _ = to_pixel(right_bound, 0)
                pixel_left, _ = to_pixel(left_bound, 0)
                _, py_top = to_pixel(0, y - half_length)
                _, py_bottom = to_pixel(0, y + half_length)

                draw.polygon([
                    (pixel_right, py_top), (pixel_right, py_bottom),
                    (pixel_left, py_bottom), (pixel_left, py_top)
                ], fill=150)

            # 4. Winding window
            draw_polygon(p_ww_sorted, 0)

            draw_polygon(core_insulation_bot, 100)

        elif self.core.geometry.core_type == CoreType.Stacked:
            stacked_core_correction = (data_e_m_result_log["simulation_settings"]["core"]["window_h_top"] + \
                                       data_e_m_result_log["simulation_settings"]["core"]["core_inner_diameter"] / 4)

            p_outer_sorted[2][1] = p_outer_sorted[2][1] + stacked_core_correction
            p_outer_sorted[3][1] = p_outer_sorted[3][1] + stacked_core_correction

            thickness_core_insulation_top = list(data_e_m_result_log["simulation_settings"]["insulation"]["top_section_core_insulations"])
            thickness_core_insulation_bot = list(data_e_m_result_log["simulation_settings"]["insulation"]["top_section_core_insulations"])
            p_ww_top = [tuple(p) for p in data_coordinates["p_ww"]["top"]]
            p_ww_bot = [tuple(p) for p in data_coordinates["p_ww"]["bot"]]
            p_ww_sorted_top = sort_points_clockwise(np.array(p_ww_top))
            p_ww_sorted_bot = sort_points_clockwise(np.array(p_ww_bot))
            # Determine limits
            all_x = np.concatenate([p_outer_sorted[:, 0], p_ww_sorted_top[:, 0]])
            all_y = np.concatenate([p_outer_sorted[:, 1], p_ww_sorted_bot[:, 1]])
            min_x, max_x = all_x.min(), all_x.max()
            min_y, max_y = all_y.min(), all_y.max()

            pixels_per_unit = pixels_per_mm * FACTOR_MM_TO_M  # mm → m
            width_pixel = int((max_x - min_x) * pixels_per_unit)
            height_pixel = int((max_y - min_y) * pixels_per_unit)
            scale_x = scale_y = pixels_per_unit

            mask = Image.new("L", (width_pixel, height_pixel), 0)
            draw = ImageDraw.Draw(mask)

            # 1. Core
            draw_polygon(p_outer_sorted, 50)

            # 2. Core Insulation
            (x0, y0), (x1, y1), (x2, y2), (x3, y3) = p_ww_bot
            t_top, t_bottom, t_left, t_right = thickness_core_insulation_bot
            core_insulation_bot = np.array([
                (x2 + t_left, y2 - t_top), (x3 - t_right, y2 - t_top),
                (x3 - t_right, y1 + t_bottom), (x2 + t_left, y1 + t_bottom)
            ])

            # 2. Core Insulation
            (x0, y0), (x1, y1), (x2, y2), (x3, y3) = p_ww_top
            t_top, t_bottom, t_left, t_right = thickness_core_insulation_top
            core_insulation_top = np.array([
                (x2 + t_left, y2 - t_top), (x3 - t_right, y2 - t_top),
                (x3 - t_right, y1 + t_bottom), (x2 + t_left, y1 + t_bottom)
            ])

            # Draw Winding window (fully fills the winding window)
            draw_polygon(p_ww_sorted_bot, 0)
            draw_polygon(p_ww_sorted_top, 0)

            # Draw core insulation (fully fill the core insulation window)
            draw_polygon(core_insulation_bot, 100)
            draw_polygon(core_insulation_top, 100)

            # 3. Air Gaps
            for center, length in zip(p_air_gap_center, lengths_air_gap, strict=False):
                x, y = center
                half_length = length / 2

                right_bound = p_ww_bot[0][0]
                left_bound = 0

                pixel_right, _ = to_pixel(right_bound, 0)
                pixel_left, _ = to_pixel(left_bound, 0)
                _, py_top = to_pixel(0, y - half_length)
                _, py_bottom = to_pixel(0, y + half_length)

                draw.polygon([
                    (pixel_right, py_top), (pixel_right, py_bottom),
                    (pixel_left, py_bottom), (pixel_left, py_top)
                ], fill=150)

        # 5. Conductors type 1
        for cx, cy in p_cond_center_1:
            cx_pixel, cy_pixel = to_pixel(cx, cy)
            rx = int(radius_cond_1 * scale_x)
            ry = int(radius_cond_1 * scale_y)
            draw.ellipse([cx_pixel - rx, cy_pixel - ry, cx_pixel + rx, cy_pixel + ry], fill=200)

        # 6. Conductors type 2
        for cx, cy in p_cond_center_2:
            cx_pixel, cy_pixel = to_pixel(cx, cy)
            rx = int(radius_cond_2 * scale_x)
            ry = int(radius_cond_2 * scale_y)
            draw.ellipse([cx_pixel - rx, cy_pixel - ry, cx_pixel + rx, cy_pixel + ry], fill=255)

        mask.save(self.file_data.geometry_figure)
