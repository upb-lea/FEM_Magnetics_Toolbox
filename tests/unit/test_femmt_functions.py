"""Contains Unittests for some sub-functions of FEMMT."""
import pytest
import femmt
import femmt.functions as femmt_functions
import numpy as np

def test_fft():
    """Unittest to calculate the FFT of a given waveform."""
    example_waveform = np.array([[0, 1.34, 3.14, 4.48, 6.28], [-175.69, 103.47, 175.69, -103.47, -175.69]])

    out = femmt.fft(example_waveform, plot='no', mode='rad', f0=25000, title='FFT input current')
    out_f_test = np.array([25013., 75039., 125065., 175091., 275143., ])
    out_x_test = np.array([169.6, 26.8, 3., 5.4, 2.])
    out_phi_test = np.array([-2.5, 2.8, -2.5, -3.1, -2.7])
    np.testing.assert_allclose(out[0], out_f_test, rtol=1e-3)
    np.testing.assert_allclose(out[1], out_x_test, rtol=3e-2)
    np.testing.assert_allclose(out[2], out_phi_test, atol=0.04)

    out = femmt.fft(example_waveform, plot='no', mode='rad', f0=25000, title='FFT input current', filter_type='harmonic', filter_value_harmonic=3)
    out_f_test = np.array([0., 25013., 50026.])
    out_x_test = np.array([0.2, 169.6, 0.2])
    out_phi_test = np.array([3.1, -2.5, 1.8])
    np.testing.assert_allclose(out[0], out_f_test, rtol=1e-3)
    np.testing.assert_allclose(out[1], out_x_test, rtol=2e-1, atol=0.005)
    np.testing.assert_allclose(out[2], out_phi_test, atol=0.05)

    with pytest.raises(ValueError):
        femmt.fft(example_waveform, mode='deg')
        femmt.fft(example_waveform, mode='rad')
        femmt.fft(example_waveform, mode='not_allowed_mode')


@pytest.mark.parametrize("mode", ["rad", "deg"])
def test_fft_does_not_modify_input(mode: str) -> None:
    """Check that FFT mode conversion leaves the caller's waveform unchanged.

    :param mode: Input time-axis mode, either radians or degrees.
    :type mode: str
    """
    period = 2 * np.pi if mode == "rad" else 360
    waveform = np.array([[0, period / 4, period / 2, 3 * period / 4, period], [1, 0, -1, 0, 1]], dtype=float)
    original_waveform = waveform.copy()

    first_result = femmt.fft(waveform, mode=mode, f0=25000)
    second_result = femmt.fft(waveform, mode=mode, f0=25000)

    np.testing.assert_array_equal(waveform, original_waveform)
    np.testing.assert_allclose(first_result, second_result)


def test_electrostatic_excitation_clears_inactive_input() -> None:
    """Check that voltage and charge excitation states are mutually exclusive."""
    component = object.__new__(femmt.MagneticComponent)
    component.windings = [object()]
    component.voltage = [None]
    component.charge = []

    component.excitation_electrostatic(charge=[[1e-9]])
    assert component.voltage is None
    assert component.charge == [[1e-9]]

    component.excitation_electrostatic(voltage=[[12.0]])
    assert component.charge is None
    assert component.voltage == [[12.0]]


def test_integrated_transformer_requires_both_core_insulations():
    """Integrated-transformer insulation must be specified for both sections."""
    component = object.__new__(femmt.MagneticComponent)
    component.component_type = femmt.ComponentType.IntegratedTransformer
    component.simulation_type = femmt.SimulationType.FreqDomain
    insulation = femmt.Insulation()
    insulation.add_top_section_core_insulations(1e-3, 1e-3, 1e-3, 1e-3)

    with pytest.raises(Exception, match="top and bottom core sections"):
        component.set_insulation(insulation)


def test_electrostatic_insulation_requires_bobbin_dimensions():
    """Electrostatic setup must reject insulation without bobbin dimensions."""
    component = object.__new__(femmt.MagneticComponent)
    component.component_type = femmt.ComponentType.Inductor
    component.simulation_type = femmt.SimulationType.ElectroStatic
    insulation = femmt.Insulation()
    insulation.add_winding_insulations([[1e-3]])

    with pytest.raises(Exception, match="bobbin parameters"):
        component.set_insulation(insulation)


def test_air_gap_overlap_is_rejected():
    """Overlapping manual air-gap intervals must be rejected."""
    air_gaps = femmt.AirGaps(femmt.AirGapMethod.Manually, None)
    air_gaps.add_air_gap(femmt.AirGapLegPosition.CenterLeg, height=2e-3, position_value=0.0)

    with pytest.raises(ValueError, match="overlaps"):
        air_gaps.add_air_gap(femmt.AirGapLegPosition.CenterLeg, height=2e-3, position_value=0.5e-3)


def test_time_current_vector_to_fft_excitation():
    """Unittest to calculate the excitation sweep parameters for a given waveform vector."""
    example_waveform_1 = np.array([[0, 1.34e-3, 3.14e-3, 4.48e-3, 6.28e-3], [-175.69, 103.47, 175.69, -103.47, -175.69]])
    example_waveform_2 = np.array([[0, 1.34e-3, 3.14e-3, 4.48e-3, 6.28e-3], [175.69, -103.47, -175.69, 103.47, 175.69]])

    frequency_list, current_list_list, phi_deg_list_list = femmt.time_current_vector_to_fft_excitation(
        [example_waveform_1, example_waveform_2], fft_filter_value_factor=0.01)

    assert frequency_list == pytest.approx([159, 477, 795, 1113, 1749], rel=1e-3)
    current_result_list_list = [[169.5, 169.5], [26.7, 26.7], [2.96, 2.96], [5.41, 5.41], [1.95, 1.95]]
    phase_deg_result_list_list = [[-141.929, 38.070], [160.372, -19.627], [-143.702, 36.297], [-178.106, 1.89], [-156.705, 23.29]]
    for count, _ in enumerate(current_list_list):
        assert current_list_list[count] == pytest.approx(current_result_list_list[count], rel=4e-3)
        assert phi_deg_list_list[count] == pytest.approx(phase_deg_result_list_list[count], rel=3e-3)


def test_time_current_vector_to_fft_excitation_aligns_union_of_frequencies(
        monkeypatch: pytest.MonkeyPatch) -> None:
    """Check that input spectra are aligned to their complete frequency union.

    :param monkeypatch: Fixture used to provide deterministic FFT spectra.
    :type monkeypatch: pytest.MonkeyPatch
    :return: None
    :rtype: None
    """
    def fake_fft(waveform: np.ndarray, **kwargs: object) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return predetermined FFT spectra based on the waveform's first current sample.

        :param waveform: Test waveform represented as time and current rows.
        :type waveform: np.ndarray
        :param kwargs: FFT options accepted by the function being patched.
        :type kwargs: object
        :return: Frequency bins, amplitudes, and phases in radians.
        :rtype: tuple[np.ndarray, np.ndarray, np.ndarray]
        """
        if waveform[1][0] == 1:
            return np.array([50, 100, 150]), np.array([1, 2, 3]), np.array([0, np.pi / 2, np.pi])
        return np.array([50, 150]), np.array([5, 7]), np.array([np.pi / 4, -np.pi / 4])

    monkeypatch.setattr(femmt_functions, "fft", fake_fft)
    waveform_1 = np.array([[0, 1], [1, 1]])
    waveform_2 = np.array([[0, 1], [2, 2]])

    frequencies, currents, phases = femmt.time_current_vector_to_fft_excitation([waveform_1, waveform_2])

    assert frequencies == pytest.approx([50, 100, 150])
    assert currents == [[1, 5], [2, 0], [3, 7]]
    np.testing.assert_allclose(phases, [[0, 45], [90, 0], [180, -45]])

def test_find_common_frequencies():
    """Unittest to figure out common frequencies in different current waveforms."""
    frequency_1 = [50, 100, 150, 200]
    frequency_2 = [50, 100, 150, 170, 200]
    amplitude_1 = [1, 2, 3, 4]
    amplitude_2 = [5, 6, 7, 8, 9]
    phase_1 = [10, 20, 30, 40]
    phase_2 = [50, 60, 70, 80, 90]

    out = femmt.find_common_frequencies(frequency_1, amplitude_1, phase_1, frequency_2, amplitude_2, phase_2)
    common_f = [50, 100, 150, 200]
    common_a = [[1, 5], [2, 6], [3, 7], [4, 9]]
    common_phase = [[10, 50], [20, 60], [30, 70], [40, 90]]
    out_test = [common_f, common_a, common_phase]
    assert out == out_test

def test_cost_function_core():
    """Unittest to calculate the material cost of a core."""
    assert femmt.cost_function_core(1, "ferrite") == 5.5
    assert femmt.cost_function_core(1.25, "ferrite") == 6.875
    assert femmt.cost_function_core(1.25, "nanocristalline") == 28.75


def test_phases_deg_from_time_current():
    """Unittest to calculate the phase angle from a given current waveform."""
    time_vec = [0, 1, 2, 3, 4]
    current_1 = [0, 1, 3, 2, 1]
    current_2 = [0, 2, 1, 3, 2]

    phase_deg_1, phase_deg_2 = femmt.phases_deg_from_time_current(time_vec, current_1, current_2)

    assert phase_deg_1 == 180
    assert phase_deg_2 == 270

def test_max_value_from_value_vec():
    """Unittest to return the maximum value from given current waveforms."""
    current_1 = [0, 1, 3, 2, 1]
    current_2 = [0, 2, 1, 3, 2]

    max_1, max_2 = femmt.max_value_from_value_vec(current_1, current_2)

    assert max_1 == 3
    assert max_2 == 3


def test_cost_function_winding():
    """Unittest to calculate the material cost of a winding."""
    assert femmt.cost_function_winding([0.1], [femmt.ConductorType.RoundSolid.name]) == [4.7]
    assert femmt.cost_function_winding([0.1, 0.9], [femmt.ConductorType.RoundSolid.name, femmt.ConductorType.RectangularSolid.name]) == [4.7, 35.1]
    single_strand_cross_section_75um = (75e-6 / 2) ** 2 * np.pi
    assert femmt.cost_function_winding([0.1], [femmt.ConductorType.RoundLitz.name], [single_strand_cross_section_75um]) == [pytest.approx(7, rel=1e-3)]


def test_cost_function_total():
    """Unittest to calculate the material cost of the total magnetic component."""
    assert femmt.cost_function_total(1.25, "ferrite", [0.1, 0.9], [femmt.ConductorType.RoundSolid.name, femmt.ConductorType.RectangularSolid.name]) == \
           pytest.approx(62.233, rel=1e-3)


def test_reluctance():
    """Unittests for several air gap structures."""
    core_inner_diameter = 0.045
    single_air_gap_total_hight = 0.0002
    core_hight = 0.01
    tablet_hight = 0.01
    window_w = 0.02

    r_gap_round_round = femmt.r_air_gap_round_round(single_air_gap_total_hight, core_inner_diameter, core_hight, core_hight)
    assert r_gap_round_round == pytest.approx(97100, rel=1e-3)

    r_gap_round_inf = femmt.r_air_gap_round_inf(single_air_gap_total_hight, core_inner_diameter, core_hight)
    assert r_gap_round_inf == pytest.approx(94983, rel=1e-3)

    r_gap_tablet_cylinder = femmt.r_air_gap_tablet_cyl(tablet_hight, single_air_gap_total_hight, core_inner_diameter, window_w)
    assert r_gap_tablet_cylinder == pytest.approx(51694, rel=1e-3)

    r_gap_tablet_cylinder_real = femmt.r_air_gap_tablet_cyl_no_2d_axi(tablet_hight, single_air_gap_total_hight, core_inner_diameter, window_w)
    assert r_gap_tablet_cylinder_real == pytest.approx(82517, rel=1e-3)


def test_volume():
    """Unittest to calculate the volume of a core."""
    window_h = 0.03
    window_w = 0.011
    core_inner_diameter = 0.02
    assert femmt.calculate_core_2daxi_total_volume(core_inner_diameter, window_h, window_w) == pytest.approx(6.798406502368311e-05, rel=1e-3)


def test_rms_current_calculation():
    """Unittest to calculate an RMS current."""
    time_current = [[0, 0.5e-6, 2.5e-6, 3e-6, 5e-6], [16.55, -10.55, -16.55, 10.55, 16.55]]
    assert femmt.i_rms(time_current) == pytest.approx(12.779756127041967, rel=1e-3)

def test_winding_resistance_calculation_solid():
    """Unittest to calculate the winding resistance for solid wires."""
    core_inner_diameter = 20e-3
    window_w = 0.05
    turns_count = 20
    conductor_radius = 1e-3
    material = "Copper"
    temperature = 25
    calculated_winding_resistance = femmt.resistance_solid_wire(core_inner_diameter, window_w, turns_count, conductor_radius, material, temperature)

    assert calculated_winding_resistance == pytest.approx(0.02251034482758622, rel=1e-3)

def test_calculate_inductance_matrix():
    """Unittest to calculate the inductance matrix from equivalent circuit parameters."""
    l_s_target_value = 85e-6
    l_h_target_value = 850e-6
    n_target_value = 3.1

    inductance_matrix = femmt.calculate_inductance_matrix_from_ls_lh_n(l_s_target_value, l_h_target_value, n_target_value)

    assert inductance_matrix[0] == pytest.approx([0.000935, 0.00027419354838709674], rel=1e-3)
    assert inductance_matrix[1] == pytest.approx([0.00027419354838709674, 8.844953173777314e-05], rel=1e-3)

def test_conductivity_temperature():
    """Unittest for calculating the material conductivity at any temperature."""
    temperature = 100

    copper_sigma_100_degree_calculated = femmt.conductivity_temperature("Copper", temperature)
    aluminum_sigma_100_degree_calculated = femmt.conductivity_temperature("Aluminum", temperature)

    assert copper_sigma_100_degree_calculated == pytest.approx(4.4874e7, rel=1e-3)
    assert aluminum_sigma_100_degree_calculated == pytest.approx(2.8627e7, rel=1e-3)

def test_skin_depth():
    """Unittest for calculating the skin depth."""
    skin_depth_calculated = femmt.calc_skin_depth(100000, 'Copper', 25)
    assert skin_depth_calculated == pytest.approx(0.00020898067849388921, rel=1e-3)

def test_voltage_matrix_flipped_secondary():
    """Unittest to check that a flipped secondary is the same as exchanged potentials at C and D."""
    potentials = femmt_functions.get_defined_potentials("transformer")
    exchanged = [[a, b, d, c] for a, b, c, d in potentials]

    np.testing.assert_allclose(femmt_functions.generate_voltage_matrix("transformer", potentials, flip_the_sec_terminal=True),
                               femmt_functions.generate_voltage_matrix("transformer", exchanged))
    # a = 1 V and c = 1 V, after the flip d = 1 V
    np.testing.assert_allclose(femmt_functions.generate_voltage_matrix("transformer", [[1, 0, 1, 0]], flip_the_sec_terminal=True),
                               [[1, -1, 1, 1, 0, 0, 1, 0, 0, 1]])

@pytest.mark.parametrize("num_turns_w1, num_turns_w2", [(10, 10), (20, 5), (5, 20)])
def test_open_circuit_capacitance(num_turns_w1: int, num_turns_w2: int):
    """
    Unittest to compare the open-circuit capacitance with the energy in the equivalent circuit.

    :param num_turns_w1: number of turns of the first winding
    :type num_turns_w1: int
    :param num_turns_w2: number of turns of the second winding
    :type num_turns_w2: int
    """
    c_vec = np.array([5, 7, 11, 3, 2, 13, 17, 1, 4, 6])  # pF
    # Voltages for v1 = 1 V and v2 = num_turns_w2 / num_turns_w1, plus the floating potentials of the terminals B and D
    v2 = num_turns_w2 / num_turns_w1
    v, v_b, v_d = femmt_functions.generate_voltage_matrix("transformer", [[1, 0, v2, 0], [1, 1, 0, 0], [0, 0, 1, 1]])
    floating = np.array([v_b, v_d])
    # B and D settle where the stored energy is at its minimum
    potentials = np.linalg.solve(floating @ np.diag(c_vec) @ floating.T, -floating @ (c_vec * v))
    expected = np.sum(c_vec * (v + potentials @ floating) ** 2)

    assert femmt_functions.get_open_circuit_capacitance(c_vec, num_turns_w1, num_turns_w2) == pytest.approx(expected)
