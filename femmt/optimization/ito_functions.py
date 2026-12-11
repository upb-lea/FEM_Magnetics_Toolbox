"""Functions for the integrated transformer optimization."""
# python libraries
import shutil
import os
import inspect
from copy import copy
from functools import wraps

from filelock import FileLock, Timeout

import femmt
# 3rd party libraries

# femmt libraries
from femmt.optimization.ito_dtos import *
import femmt.functions_reluctance as fr
import femmt.functions as ff
import femmt as fmt


def exclusive_fem_workspace(simulation):
    """Reject overlapping FEM calls using the same canonical working directory.

    Hold the OS-backed lock throughout workspace preparation, result cleanup,
    meshing, solver execution and result reading. The lock file stays outside
    the results directory so cleanup cannot remove it. Its presence alone does
    not mean the workspace is locked; the OS releases the lock on process exit.
    This does not make Gmsh or concurrent calls in different directories thread-safe.

    :param simulation: FEM entrypoint accepting a fem_input DTO as its first argument.
    :return: Wrapped FEM entrypoint with exclusive workspace access.
    """
    @wraps(simulation)
    def wrapped(fem_input, *args, **kwargs):
        working_directory = os.path.realpath(os.path.abspath(fem_input.working_directory))
        os.makedirs(working_directory, exist_ok=True)
        lock = FileLock(os.path.join(working_directory, ".femmt_simulation.lock"))
        try:
            lock.acquire(timeout=0)
        except Timeout as exc:
            raise RuntimeError(
                f"FEM working directory is already in use: {working_directory}. "
                "Use a different working directory for each concurrent simulation."
            ) from exc
        try:
            # Do not mutate the caller's DTO; anchor all paths before simulate() changes cwd.
            local_input = copy(fem_input)
            local_input.working_directory = working_directory
            return simulation(local_input, *args, **kwargs)
        finally:
            lock.release()

    return wrapped


def _copy_electro_magnetic_necessary_files(src_folder: str, dest_folder: str):
    """
    Appropriately run parallel simulations since some GetDP files are changed in every simulation instance.

    Inner function, should not be used directly by the user.

    :param src_folder: Path to the base electro_magnetic folder
    :type src_folder: str
    :param dest_folder: Path to the folder where the necessary files shall be stored. The "new" electro_magnetic folder
        for the corresponding simulation.
    :type dest_folder: str
    """
    files = ["fields.pro", "ind_axi_python_controlled.pro", "solver.pro", "values.pro"]

    for file in files:
        from_path = os.path.join(src_folder, file)
        to_path = os.path.join(dest_folder, file)
        shutil.copy(from_path, to_path)


def prepare_fem_process_workspace(working_directory: str) -> tuple[str, str]:
    """Prepare process-local solver files and return their paths.

    Mutable GetDP inputs and generated strand coefficients must live beside
    the process's FEM results, not in FEMMT's shared package directory.

    :param working_directory: working directory
    :type working_directory: str
    """
    electro_magnetic_source = os.path.abspath(os.path.join(
        os.path.dirname(os.path.abspath(__file__)), os.pardir, "electro_magnetic"))
    electro_magnetic_directory = os.path.join(working_directory, "electro_magnetic")
    strands_source = os.path.join(electro_magnetic_source, "Strands_Coefficients")
    strands_directory = os.path.join(electro_magnetic_directory, "Strands_Coefficients")
    ready_marker = os.path.join(electro_magnetic_directory, ".femmt_workspace_ready")

    os.makedirs(electro_magnetic_directory, exist_ok=True)
    if not os.path.isfile(ready_marker):
        _copy_electro_magnetic_necessary_files(electro_magnetic_source, electro_magnetic_directory)
        shutil.copytree(strands_source, strands_directory, dirs_exist_ok=True)
        with open(ready_marker, "w", encoding="utf-8") as marker_file:
            marker_file.write("ready\n")

    return electro_magnetic_directory, strands_directory


def dto_list_to_vec(dto_list: list[ItoSingleResultFile]) -> tuple:
    """
    Brings a list of dto-objects to two lists.

    Use case is to bring the pareto-front into two vectors for further calculations

    :param dto_list: list of ItoSingleResultFile-DTOs
    :type dto_list: list[ItoSingleResultFile]

    """
    x_pareto_vec = np.asarray([dto.core_2daxi_total_volume for dto in dto_list])
    y_pareto_vec = np.asarray([dto.total_loss for dto in dto_list])

    sort_indices = np.argsort(x_pareto_vec)
    return x_pareto_vec[sort_indices], y_pareto_vec[sort_indices]


def set_up_folder_structure(working_directory: str) -> WorkingDirectories:
    """
    Set up the folder structure for the integrated transformer optimization.

    :param working_directory: working directory
    :type working_directory: str
    :return: working directories as a DTO
    :rtype: WorkingDirectories
    """
    if working_directory is None:
        caller_filename = inspect.stack()[1].filename
        working_directory = os.path.join(os.path.dirname(caller_filename), "integrated_transformer_optimization")

    # generate new and empty working directory
    if not os.path.exists(working_directory):
        os.makedirs(working_directory)

    working_directories = WorkingDirectories(
        fem_working_directory=os.path.join(working_directory, '00_femmt_simulation'),
        reluctance_model_results_directory=os.path.join(working_directory, "01_reluctance_model_results"),
        fem_simulation_results_directory=os.path.join(working_directory, "02_fem_simulation_results"),
        fem_simulation_filtered_results_directory=os.path.join(working_directory, "02_fem_simulation_results_filtered"),
        fem_thermal_simulation_results_directory=os.path.join(working_directory, "03_fem_thermal_simulation_results"),
        fem_thermal_filtered_simulation_results_directory=os.path.join(working_directory,
                                                                       "03_fem_thermal_simulation_results_filtered"),
    )

    os.makedirs(working_directories.fem_working_directory, exist_ok=True)

    # generate 50 folders for 50 possible parallel calculations
    number_of_processes = 50

    for process_number in list(range(1, number_of_processes+1)):
        single_process_directory = os.path.join(working_directories.fem_working_directory, f"process_{process_number}")
        os.makedirs(single_process_directory, exist_ok=True)

    electro_magnetic_folder_general = os.path.abspath(os.path.join(os.path.dirname(
        os.path.abspath(__file__)), os.pardir, "electro_magnetic"))
    strands_coefficients_folder_general = os.path.join(electro_magnetic_folder_general, "Strands_Coefficients")

    if not os.path.isdir(working_directory):
        os.mkdir(working_directory)

    for process_number in list(range(1, number_of_processes+1)):
        # Setup necessary files and directories
        single_process_directory = os.path.join(working_directories.fem_working_directory, f"process_{process_number}")
        electro_magnetic_directory_single_process = os.path.join(single_process_directory, "electro_magnetic")
        strands_coefficients_directory_single_process = os.path.join(electro_magnetic_directory_single_process,
                                                                     'Strands_Coefficients')
        if not os.path.isdir(single_process_directory):
            os.mkdir(single_process_directory)
        if not os.path.isdir(electro_magnetic_directory_single_process):
            os.mkdir(electro_magnetic_directory_single_process)
        if not os.path.isdir(strands_coefficients_directory_single_process):
            os.mkdir(strands_coefficients_directory_single_process)

        _copy_electro_magnetic_necessary_files(electro_magnetic_folder_general,
                                               electro_magnetic_directory_single_process)
        shutil.copytree(strands_coefficients_folder_general, strands_coefficients_directory_single_process,
                        dirs_exist_ok=True)

    os.makedirs(working_directories.fem_simulation_results_directory, exist_ok=True)
    os.makedirs(working_directories.fem_simulation_filtered_results_directory, exist_ok=True)
    os.makedirs(working_directories.reluctance_model_results_directory, exist_ok=True)
    os.makedirs(working_directories.fem_thermal_simulation_results_directory, exist_ok=True)
    os.makedirs(working_directories.fem_thermal_filtered_simulation_results_directory, exist_ok=True)

    return working_directories


def integrated_transformer_fem_simulation_from_result_dto(config_dto: ItoSingleInputConfig,
                                                          dto: ItoSingleResultFile,
                                                          fem_working_directory: str,
                                                          fundamental_frequency: float,
                                                          i_peak_1: float,
                                                          i_peak_2: float,
                                                          phase_deg_1: float,
                                                          phase_deg_2: float,
                                                          visualize: bool = False):
    """
    FEM simulation for the integrated transformer from a result DTO.

    :param config_dto: configuration DTO (data transfer object)
    :type config_dto: ItoSingleInputConfig
    :param dto: data transfer object to simulate
    :type dto: ItoSingleResultFile
    :param fem_working_directory: working directory (very useful for parallel simulations)
    :type fem_working_directory: str
    :param fundamental_frequency: fundamental frequency in Hz
    :type fundamental_frequency: float
    :param i_peak_1: peak current of winding 1
    :type i_peak_1: float
    :param i_peak_2: peak current of winding 2
    :type i_peak_2: float
    :param phase_deg_1: phase in degree of winding 1
    :type phase_deg_1: float
    :param phase_deg_2: phase in degree of winding 2
    :type phase_deg_2: float
    :param visualize: True to visualize the results
    :type visualize: bool
    """
    # 1. chose simulation type
    geo = fmt.MagneticComponent(component_type=fmt.ComponentType.IntegratedTransformer,
                                working_directory=fem_working_directory,
                                onelab_verbosity=femmt.Verbosity.Silent)

    window_h = dto.window_h_bot + dto.window_h_top + dto.core_inner_diameter / 4

    core_dimensions = fmt.dtos.SingleCoreDimensions(core_inner_diameter=dto.core_inner_diameter,
                                                    window_w=dto.window_w,
                                                    window_h=window_h,
                                                    core_h=window_h + dto.core_inner_diameter / 2)

    core_material = fmt.ImportedComplexCoreMaterial(
        material=dto.core_material,
        temperature=config_dto.temperature,
        permeability_datasource=config_dto.material_data_sources.permeability_datasource,
        permittivity_datasource=config_dto.material_data_sources.permittivity_datasource,
    )
    core = fmt.Core(core_type=fmt.CoreType.Single,
                    core_dimensions=core_dimensions,
                    material=core_material)

    geo.set_core(core)

    table_length = dto.core_inner_diameter / 2 + dto.window_w - dto.air_gap_middle
    # 2.1 set stray path parameters
    stray_path = fmt.StrayPath(start_index=0,
                               length=table_length)
    geo.set_stray_path(stray_path)

    # Note: bot air gap needs to be subtracted, top air gap needs to be added
    air_gap_top_position_percent = \
        (dto.window_h_bot + dto.core_inner_diameter / 4 + dto.air_gap_top / 2) / window_h * 100
    air_gap_bot_position_percent = (dto.window_h_bot - dto.air_gap_bot / 2) / window_h * 100

    # 3. set air gap parameters
    air_gaps = fmt.AirGaps(fmt.AirGapMethod.Percent, core)
    air_gaps.add_air_gap(fmt.AirGapLegPosition.CenterLeg, dto.air_gap_bot, air_gap_bot_position_percent)
    air_gaps.add_air_gap(fmt.AirGapLegPosition.CenterLeg, dto.air_gap_top, air_gap_top_position_percent)
    geo.set_air_gaps(air_gaps)

    # 4. set insulations
    insulation = fmt.Insulation()
    insulation.add_top_section_core_insulations(
        config_dto.insulations.iso_window_top_core_top,
        config_dto.insulations.iso_window_top_core_bot,
        config_dto.insulations.iso_window_top_core_left,
        config_dto.insulations.iso_window_top_core_right,
    )
    insulation.add_bottom_section_core_insulations(
        config_dto.insulations.iso_window_bot_core_top,
        config_dto.insulations.iso_window_bot_core_bot,
        config_dto.insulations.iso_window_bot_core_left,
        config_dto.insulations.iso_window_bot_core_right,
    )
    insulation.add_winding_insulations([
        [config_dto.insulations.iso_primary_to_primary, config_dto.insulations.iso_primary_to_secondary],
        [config_dto.insulations.iso_primary_to_secondary, config_dto.insulations.iso_secondary_to_secondary],
    ])
    geo.set_insulation(insulation)

    # 5. create winding window and virtual winding windows (vww)
    # For an integrated transformer it is not necessary to set horizontal and vertical split factors
    # since this is determined by the stray_path
    winding_window = fmt.WindingWindow(core, insulation, stray_path, air_gaps)
    top, bot = winding_window.split_window(fmt.WindingWindowSplit.HorizontalSplit)

    # 6. set conductor parameters
    primary_litz = ff.litz_database()[dto.litz_wire_name_1]
    secondary_litz = ff.litz_database()[dto.litz_wire_name_2]

    winding1 = fmt.Conductor(0, fmt.ConductorMaterial.Copper)
    winding1.set_litz_round_conductor(primary_litz["conductor_radii"], primary_litz["strands_numbers"],
                                      primary_litz["strand_radii"], None, fmt.ConductorArrangement.Square)

    winding2 = fmt.Conductor(1, fmt.ConductorMaterial.Copper)
    winding2.set_litz_round_conductor(secondary_litz["conductor_radii"], secondary_litz["strands_numbers"],
                                      secondary_litz["strand_radii"], None, fmt.ConductorArrangement.Square)

    # 7. add conductor to vww and add winding window to MagneticComponent
    top.set_interleaved_winding(winding1, dto.n_p_top, winding2, dto.n_s_top,
                                fmt.InterleavedWindingScheme.HorizontalAlternating)
    bot.set_interleaved_winding(winding1, dto.n_p_bot, winding2, dto.n_s_bot,
                                fmt.InterleavedWindingScheme.HorizontalAlternating)
    geo.set_winding_windows([winding_window])

    # 8. start simulation with given frequency, currents and phases
    geo.create_model(freq=fundamental_frequency, pre_visualize_geometry=visualize)
    geo.single_simulation(freq=fundamental_frequency,
                          current=[i_peak_1, i_peak_2],
                          phi_deg=[phase_deg_1, phase_deg_2],
                          show_fem_simulation_results=visualize)

    return geo


def integrated_transformer_fem_simulations_from_result_dtos(config_dto: ItoSingleInputConfig,
                                                            simulation_dto_list: list[ItoSingleResultFile],
                                                            visualize: bool = False,
                                                            ):
    """
    FEM simulation for the integrated transformer from a result DTO.

    :param config_dto: configuration DTO (data transfer object)
    :type config_dto: ItoSingleInputConfig
    :param simulation_dto_list: List of simulation DTOs to perform the FEM simulation
    :type simulation_dto_list: list[ItoSingleResultFile]
    :param visualize: True to visualize the results
    :type visualize: bool
    """
    ito_target_and_fixed_parameters_dto = fmt.optimization.IntegratedTransformerOptimization.calculate_fix_parameters(
        config_dto)

    time_extracted, current_extracted_1_vec = fr.time_vec_current_vec_from_time_current_vec(
        config_dto.time_current_1_vec)
    time_extracted, current_extracted_2_vec = fr.time_vec_current_vec_from_time_current_vec(
        config_dto.time_current_2_vec)
    fundamental_frequency = int(1 / time_extracted[-1])

    phase_deg_1, phase_deg_2 = fr.phases_deg_from_time_current(time_extracted, current_extracted_1_vec,
                                                               current_extracted_2_vec)
    i_peak_1, i_peak_2 = fr.max_value_from_value_vec(current_extracted_1_vec, current_extracted_2_vec)

    for count, dto in enumerate(simulation_dto_list):
        print(f"FEM simulation {count} of {len(simulation_dto_list)}")
        try:
            integrated_transformer_fem_simulation_from_result_dto(
                config_dto=config_dto,
                dto=dto,
                fem_working_directory=ito_target_and_fixed_parameters_dto.working_directories.fem_working_directory,
                fundamental_frequency=fundamental_frequency,
                i_peak_1=i_peak_1,
                i_peak_2=i_peak_2,
                phase_deg_1=phase_deg_1,
                phase_deg_2=phase_deg_2,
                visualize=visualize)

            source_json_file = os.path.join(
                ito_target_and_fixed_parameters_dto.working_directories.fem_working_directory,
                "results", "log_electro_magnetic.json")
            destination_json_file = os.path.join(
                ito_target_and_fixed_parameters_dto.working_directories.fem_simulation_results_directory,
                f'case_{dto.case}.json')

            shutil.copy(source_json_file, destination_json_file)

        except Exception as e:
            print(f"Exception: {e}")


def integrated_transformer_fem_thermal_simulations_from_result_dtos(
        config_dto: ItoSingleInputConfig, simulation_dto_list: list[ItoSingleResultFile],
        visualize: bool = False):
    """
    Thermal FEM simulation for the integrated transformer from a result DTO.

    :param config_dto: configuration DTO (data transfer object)
    :type config_dto: ItoSingleInputConfig
    :param simulation_dto_list: List of simulation DTOs to perform thermal FEM simulation
    :type simulation_dto_list: list[ItoSingleResultFile]
    :param visualize: True to visualize the results
    :type visualize: bool
    """
    ito_target_and_fixed_parameters_dto = fmt.optimization.IntegratedTransformerOptimization.calculate_fix_parameters(
        config_dto)

    time_extracted, current_extracted_1_vec = fr.time_vec_current_vec_from_time_current_vec(
        config_dto.time_current_1_vec)
    time_extracted, current_extracted_2_vec = fr.time_vec_current_vec_from_time_current_vec(
        config_dto.time_current_2_vec)
    fundamental_frequency = int(1 / time_extracted[-1])

    phase_deg_1, phase_deg_2 = fr.phases_deg_from_time_current(time_extracted, current_extracted_1_vec,
                                                               current_extracted_2_vec)
    i_peak_1, i_peak_2 = fr.max_value_from_value_vec(current_extracted_1_vec, current_extracted_2_vec)

    for dto in simulation_dto_list:
        try:
            geo = integrated_transformer_fem_simulation_from_result_dto(
                config_dto=config_dto,
                dto=dto,
                fem_working_directory=ito_target_and_fixed_parameters_dto.working_directories.fem_working_directory,
                fundamental_frequency=fundamental_frequency,
                i_peak_1=i_peak_1,
                i_peak_2=i_peak_2,
                phase_deg_1=phase_deg_1,
                phase_deg_2=phase_deg_2,
                visualize=visualize)

            thermal_conductivity_dict = {
                "air": 0.122,  # potting epoxy resign
                "case": {
                    "top": 0.122,
                    "top_right": 0.122,
                    "right": 0.122,
                    "bot_right": 0.122,
                    "bot": 0.122
                },
                "core": 5,  # ferrite
                "winding": 0.517,  # copper
                "air_gaps": 1.57,
                "insulation": 1.57
            }

            case_gap_top = 0.0004
            case_gap_right = 0.001
            case_gap_bot = 0.005

            case_temperature = 60

            boundary_temperatures = {
                "value_boundary_top": case_temperature,
                "value_boundary_top_right": case_temperature,
                "value_boundary_right_top": case_temperature,
                "value_boundary_right": case_temperature,
                "value_boundary_right_bottom": case_temperature,
                "value_boundary_bottom_right": case_temperature,
                "value_boundary_bottom": case_temperature
            }

            boundary_flags = {
                "flag_boundary_top": 0,
                "flag_boundary_top_right": 0,
                "flag_boundary_right_top": 1,
                "flag_boundary_right": 1,
                "flag_boundary_right_bottom": 1,
                "flag_boundary_bottom_right": 1,
                "flag_boundary_bottom": 1
            }

            # color_scheme = fmt.colors_ba_jonas
            # colors_geometry = fmt.colors_geometry_ba_jonas
            color_scheme = fmt.colors_ba_jonas
            colors_geometry = fmt.colors_geometry_draw_only_lines

            geo.thermal_simulation(thermal_conductivity_dict, boundary_temperatures, boundary_flags, case_gap_top,
                                   case_gap_right,
                                   case_gap_bot, show_thermal_simulation_results=visualize,
                                   pre_visualize_geometry=False, color_scheme=color_scheme,
                                   colors_geometry=colors_geometry)

            source_json_file = os.path.join(
                ito_target_and_fixed_parameters_dto.working_directories.fem_working_directory, "results",
                "results_thermal.json")
            destination_json_file = os.path.join(
                ito_target_and_fixed_parameters_dto.working_directories.fem_thermal_simulation_results_directory,
                f'case_{dto.case}.json')

            shutil.copy(source_json_file, destination_json_file)
        except Exception:
            pass
