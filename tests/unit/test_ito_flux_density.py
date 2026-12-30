"""Regression tests for the material-dependent ITO flux-density limit."""
from dataclasses import asdict
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import optuna
import pytest

from femmt.optimization import ito
from femmt.optimization.optuna_femmt_parser import OptunaFemmtParser


@pytest.fixture
def material_database(monkeypatch):
    """Provide the current material database API without loading material data."""
    database = Mock()
    database.get_datasheet_information.return_value = 0.5
    monkeypatch.setattr(
        ito.IntegratedTransformerOptimization.ReluctanceModel, "_get_material_database", lambda: database)
    return database


@pytest.fixture
def objective_case(monkeypatch, material_database):
    """Provide an objective with mocked geometry data and reluctance results."""
    trial = Mock()
    trial.suggest_categorical.side_effect = lambda name, choices: choices[0]
    trial.suggest_int.side_effect = lambda name, low, high: low
    config = SimpleNamespace(
        core_name_list=["test-core"],
        n_1_top_min_max_list=[1, 1],
        n_1_bot_min_max_list=[1, 1],
        n_2_top_min_max_list=[1, 1],
        n_2_bot_min_max_list=[1, 1],
        litz_wire_list_1=["test-wire"],
        litz_wire_list_2=["test-wire"],
        material_list=["chosen-material"],
        temperature=60.0,
        insulations=SimpleNamespace(**{
            name: 0.0001
            for name in (
                "iso_window_top_core_top", "iso_window_top_core_bot",
                "iso_window_top_core_left", "iso_window_top_core_right",
                "iso_window_bot_core_top", "iso_window_bot_core_bot",
                "iso_window_bot_core_left", "iso_window_bot_core_right",
                "iso_primary_to_primary", "iso_secondary_to_secondary", "iso_primary_to_secondary",
            )
        }),
    )
    fixed = Mock(
        material_name_list=["chosen-material", "other-material"],
        material_complex_mu_r_list=[2000.0, 3000.0],
        magnet_hub_model_list=[Mock(), Mock()],
    )
    output = SimpleNamespace(
        b_max_top=0.1, b_max_bot=0.2, b_max_middle=0.3,
        p_hyst=1.0, p_hyst_top=0.2, p_hyst_bot=0.3, p_hyst_middle=0.5,
        l_top_air_gap=0.0001, l_bot_air_gap=0.0002, l_middle_air_gap=0.0003,
        volume=0.001, p_loss=3.0, winding_1_loss=1.0, winding_2_loss=1.0,
    )
    simulate = Mock(return_value=output)
    monkeypatch.setattr(ito.ff, "core_database", lambda: {
        "test-core": {"core_inner_diameter": 0.02, "window_w": 0.01, "window_h": 0.04},
    })
    monkeypatch.setattr(ito.ff, "litz_database", lambda: {"test-wire": {"conductor_radii": 0.0005}})
    monkeypatch.setattr(ito.IntegratedTransformerOptimization.ReluctanceModel, "single_reluctance_model_simulation", simulate)
    return trial, config, fixed, output, simulate


@pytest.mark.parametrize("peaks, accepted", [
    ((0.49, 0.2, 0.3), True),
    ((0.5, 0.5, 0.5), True),
    ((0.401, 0.0, 0.0), True),
    ((-0.5, 0.0, 0.0), True),
    ((0.501, 0.0, 0.0), False),
    ((0.0, 0.501, 0.0), False),
    ((0.0, 0.0, 0.501), False),
    ((-0.501, 0.0, 0.0), False),
    ((np.nan, 0.0, 0.0), False),
    ((0.0, np.inf, 0.0), False),
    ((0.0, 0.0, -np.inf), False),
])
def test_objective_enforces_selected_material_flux_limit(objective_case, material_database, peaks, accepted):
    """All three regions must respect the chosen material's 0.5 T saturation limit."""
    trial, config, fixed, output, simulate = objective_case
    output.b_max_top, output.b_max_bot, output.b_max_middle = peaks

    result = ito.IntegratedTransformerOptimization.ReluctanceModel.objective(trial, config, fixed)

    simulate.assert_called_once()
    assert simulate.call_args.args[0].material_mu_r_abs == fixed.material_complex_mu_r_list[0]
    material_database.get_datasheet_information.assert_called_once_with(
        material="chosen-material", attribute=ito.mdb.DatasheetAttribute.SaturationFluxDensity100)
    if accepted:
        assert result == (output.volume, output.p_loss)
    else:
        assert np.all(np.isnan(result))


@pytest.mark.parametrize("saturation", [0.0, -0.5, np.nan, np.inf])
def test_objective_rejects_invalid_saturation_flux_density(objective_case, material_database, saturation):
    """Invalid material saturation data must not silently disable the limit."""
    trial, config, fixed, _, simulate = objective_case
    material_database.get_datasheet_information.return_value = saturation

    with pytest.raises(ValueError, match="saturation flux density"):
        ito.IntegratedTransformerOptimization.ReluctanceModel.objective(trial, config, fixed)

    simulate.assert_not_called()


def test_objective_rejects_missing_material_data(objective_case):
    """An unknown material must not reuse the last material in the list."""
    trial, config, fixed, _, simulate = objective_case
    fixed.material_name_list = fixed.material_name_list[1:]
    fixed.material_complex_mu_r_list = fixed.material_complex_mu_r_list[1:]

    with pytest.raises(ValueError, match="No material data found"):
        ito.IntegratedTransformerOptimization.ReluctanceModel.objective(trial, config, fixed)

    simulate.assert_not_called()


def test_objective_selects_matching_permeability_and_loss_model(objective_case, material_database):
    """Selecting a later material must use its own numeric permeability and model."""
    trial, config, fixed, output, simulate = objective_case
    config.material_list = ["other-material"]

    result = ito.IntegratedTransformerOptimization.ReluctanceModel.objective(trial, config, fixed)

    assert result == (output.volume, output.p_loss)
    simulation_input = simulate.call_args.args[0]
    assert simulation_input.material_name == "other-material"
    assert simulation_input.material_mu_r_abs == 3000.0
    assert simulation_input.magnet_material_model is fixed.magnet_hub_model_list[1]
    material_database.get_datasheet_information.assert_called_once_with(
        material="other-material", attribute=ito.mdb.DatasheetAttribute.SaturationFluxDensity100)


@pytest.mark.parametrize("fixed_core", [True, False])
def test_objective_results_round_trip_through_storage_and_parser(objective_case, tmp_path, fixed_core):
    """Stored fixed-core and free-geometry trials retain every result DTO field."""
    _, config, fixed, output, simulate = objective_case
    if not fixed_core:
        config.core_name_list = None
        config.core_inner_diameter_min_max_list = [0.02, 0.02]
        config.window_w_min_max_list = [0.01, 0.01]
        config.window_h_top_min_max_list = [0.004, 0.02]
        config.window_h_bot_min_max_list = [0.005, 0.03]
    output.winding_1_loss = 0.75
    output.winding_2_loss = 1.25
    storage = f"sqlite:///{tmp_path / 'ito.sqlite3'}"
    study = optuna.create_study(storage=storage, directions=["minimize", "minimize"])
    study.optimize(
        lambda trial: ito.IntegratedTransformerOptimization.ReluctanceModel.objective(trial, config, fixed),
        n_trials=1,
    )
    frozen = optuna.load_study(study_name=study.study_name, storage=storage).trials[0]

    result = OptunaFemmtParser.parse(frozen)

    simulation_input = simulate.call_args.args[0]
    cross_section = np.pi * (simulation_input.core_inner_diameter / 2) ** 2
    assert asdict(result) == {
        "case": frozen.number,
        "air_gap_top": output.l_top_air_gap,
        "air_gap_bot": output.l_bot_air_gap,
        "air_gap_middle": output.l_middle_air_gap,
        "n_p_top": 1, "n_p_bot": 1, "n_s_top": 1, "n_s_bot": 1,
        "window_h_top": simulation_input.window_h_top,
        "window_h_bot": simulation_input.window_h_bot,
        "window_w": 0.01,
        "core_material": "chosen-material",
        "core_inner_diameter": 0.02,
        "litz_wire_name_1": "test-wire", "litz_wire_name_2": "test-wire",
        "flux_top_max": output.b_max_top * cross_section,
        "flux_bot_max": output.b_max_bot * cross_section,
        "flux_stray_max": output.b_max_middle * cross_section,
        "flux_density_top_max": output.b_max_top,
        "flux_density_bot_max": output.b_max_bot,
        "flux_density_stray_max": output.b_max_middle,
        "p_hyst": output.p_hyst,
        "litz_wire_loss_1": 0.75, "litz_wire_loss_2": 1.25,
        "core_2daxi_total_volume": output.volume,
        "total_loss": output.p_loss,
    }
    assert frozen.user_attrs["winding_losses"] == 2.0
    if fixed_core:
        assert "core_inner_diameter" not in frozen.params
        assert "window_w" not in frozen.params
    else:
        assert result.window_h_top == 0.004
        assert result.window_h_bot == 0.005