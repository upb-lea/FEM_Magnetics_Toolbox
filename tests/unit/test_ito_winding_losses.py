"""Regression tests for secondary losses in both integrated-transformer windows."""
from types import SimpleNamespace

import numpy as np
import pytest

from femmt.optimization import ito


@pytest.fixture
def reluctance_model_case(monkeypatch):
    """Provide a reluctance input with deterministic loss and air-gap helpers."""
    proximity_calls = []
    resistance_calls = []

    def resistance(*args, **kwargs):
        resistance_calls.append((args, kwargs))
        return float(args[2])

    def proximity(**kwargs):
        proximity_calls.append(kwargs)
        return 1 + kwargs["number_turns"] * kwargs["frequency"] / 100

    monkeypatch.setattr(ito.fr, "calculate_reluctance_matrix", lambda *args: np.eye(2))
    monkeypatch.setattr(ito.fr, "calculate_flux_matrix", lambda *args: np.zeros((2, 3)))
    monkeypatch.setattr(ito.fr, "r_core_round", lambda *args: 0.0)
    monkeypatch.setattr(ito.fr, "r_core_top_bot_radiant", lambda *args: 0.0)
    monkeypatch.setattr(ito.optimize, "brentq", lambda *args, **kwargs: (0.001, None))
    monkeypatch.setattr(ito.fr, "resistance_solid_wire", resistance)
    monkeypatch.setattr(ito.fr, "calc_proximity_factor_air_gap", lambda **kwargs: 1.0)
    monkeypatch.setattr(ito.fr, "calc_proximity_factor", proximity)

    litz = {"strands_numbers": 100, "strand_radii": 0.00005, "conductor_radii": 0.0005}
    inputs = SimpleNamespace(
        core_inner_diameter=0.02,
        window_w=0.01,
        window_h_top=0.03,
        window_h_bot=0.02,
        turns_1_top=1,
        turns_1_bot=1,
        turns_2_top=3,
        turns_2_bot=2,
        target_inductance_matrix=np.eye(2),
        current_extracted_vec_1=np.zeros(3),
        current_extracted_vec_2=np.zeros(3),
        material_complex_mu_r=SimpleNamespace(material_mu_r_abs=2000),
        time_extracted_vec=np.array([0.0, 0.005, 0.01]),
        fundamental_frequency=100.0,
        temperature=60.0,
        magnet_material_model=lambda *args: (0.0, None),
        litz_dict_1=litz,
        litz_dict_2=litz,
        litz_wire_name_1="primary",
        litz_wire_name_2="secondary",
        fft_frequency_list_1=[100.0],
        fft_amplitude_list_1=[2.0],
        fft_frequency_list_2=[100.0, 200.0],
        fft_amplitude_list_2=[2.0, 4.0],
        insulations=SimpleNamespace(
            iso_window_top_core_top=0.003,
            iso_window_top_core_bot=0.004,
            iso_window_top_core_left=0.001,
            iso_window_bot_core_top=0.001,
            iso_window_bot_core_bot=0.002,
            iso_window_bot_core_left=0.001,
            iso_primary_to_primary=0.0001,
        ),
    )
    return inputs, proximity_calls, resistance_calls


@pytest.mark.parametrize("turns_top, turns_bot", [(3, 2), (0, 2), (3, 0), (0, 0)])
def test_secondary_losses_include_both_windows(reluctance_model_case, turns_top, turns_bot):
    """Each occupied window contributes losses at every secondary harmonic."""
    inputs, proximity_calls, resistance_calls = reluctance_model_case
    inputs.turns_2_top = turns_top
    inputs.turns_2_bot = turns_bot

    output = ito.IntegratedTransformerOptimization.ReluctanceModel.single_reluctance_model_simulation(inputs)

    expected_loss = sum(
        (1 + turns * frequency / 100) * turns * 0.5 * amplitude ** 2
        for turns in (turns_top, turns_bot)
        for frequency, amplitude in zip(inputs.fft_frequency_list_2, inputs.fft_amplitude_list_2)
    )
    assert output.winding_2_loss == pytest.approx(expected_loss)
    assert output.p_loss == pytest.approx(output.p_hyst + output.winding_1_loss + expected_loss)
    assert [args[2] for args, _ in resistance_calls[-2:]] == [turns_top, turns_bot]
    assert all(kwargs["temperature"] == inputs.temperature for _, kwargs in resistance_calls)

    expected_calls = [
        (turns, height, iso_top, iso_bot, frequency)
        for frequency in inputs.fft_frequency_list_2
        for turns, height, iso_top, iso_bot in (
            (turns_top, 0.03, 0.003, 0.004),
            (turns_bot, 0.02, 0.001, 0.002),
        )
        if turns > 0
    ]
    assert [
        (call["number_turns"], call["window_h"], call["iso_core_top"], call["iso_core_bot"], call["frequency"])
        for call in proximity_calls
    ] == expected_calls
    assert all(call["temperature"] == inputs.temperature for call in proximity_calls)


def test_flux_density_peaks_include_negative_and_endpoint_samples(reluctance_model_case, monkeypatch):
    """Peak magnitudes must not lose negative extrema or the last time sample."""
    inputs, _, _ = reluctance_model_case
    flux_densities = np.array([[0.1, -0.3, -0.7], [0.2, 0.1, 0.8]])
    cross_section = np.pi * (inputs.core_inner_diameter / 2) ** 2
    monkeypatch.setattr(ito.fr, "calculate_flux_matrix", lambda *args: flux_densities * cross_section)

    output = ito.IntegratedTransformerOptimization.ReluctanceModel.single_reluctance_model_simulation(inputs)

    assert output.b_max_top == pytest.approx(0.7)
    assert output.b_max_bot == pytest.approx(0.8)
    assert output.b_max_middle == pytest.approx(1.5)