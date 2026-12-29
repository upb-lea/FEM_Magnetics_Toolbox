"""Compatibility tests for legacy and incomplete ITO trial results."""
from dataclasses import asdict
from types import SimpleNamespace

import pytest

from femmt.optimization.optuna_femmt_parser import OptunaFemmtParser


@pytest.fixture
def legacy_trial():
    """Provide the original parser's complete parameter and attribute schema."""
    return SimpleNamespace(
        number=12,
        values=[0.001, 3.0],
        params={
            "n_p_top": 4, "n_p_bot": 3, "n_s_top": 2, "n_s_bot": 1,
            "window_h_top": 0.012, "window_h_bot": 0.013, "window_w": 0.014,
            "core_inner_diameter": 0.015,
            "material": "test-material",
            "primary_litz_wire": "primary-wire", "secondary_litz_wire": "secondary-wire",
        },
        user_attrs={
            "air_gap_top": 0.0001, "air_gap_bot": 0.0002, "air_gap_middle": 0.0,
            "flux_top_max": 0.00001, "flux_bot_max": 0.00002, "flux_stray_max": 0.00003,
            "flux_density_top_max": 0.1, "flux_density_bot_max": 0.2, "flux_density_stray_max": 0.3,
            "p_hyst": 1.0,
            "primary_litz_wire_loss": 0.0, "secondary_litz_wire_loss": 2.0,
        },
    )


def test_parser_preserves_legacy_schema_and_zero_values(legacy_trial):
    """Legacy material/wire names and valid zero-valued results remain readable."""
    result = OptunaFemmtParser.parse(legacy_trial)

    assert asdict(result) == {
        "case": 12,
        "air_gap_top": 0.0001, "air_gap_bot": 0.0002, "air_gap_middle": 0.0,
        "n_p_top": 4, "n_p_bot": 3, "n_s_top": 2, "n_s_bot": 1,
        "window_h_top": 0.012, "window_h_bot": 0.013, "window_w": 0.014,
        "core_inner_diameter": 0.015,
        "core_material": "test-material",
        "litz_wire_name_1": "primary-wire", "litz_wire_name_2": "secondary-wire",
        "flux_top_max": 0.00001, "flux_bot_max": 0.00002, "flux_stray_max": 0.00003,
        "flux_density_top_max": 0.1, "flux_density_bot_max": 0.2, "flux_density_stray_max": 0.3,
        "p_hyst": 1.0,
        "litz_wire_loss_1": 0.0, "litz_wire_loss_2": 2.0,
        "core_2daxi_total_volume": 0.001, "total_loss": 3.0,
    }


@pytest.mark.parametrize("source, key", [
    ("params", "window_h_bot"),
    ("user_attrs", "air_gap_middle"),
    ("user_attrs", "primary_litz_wire_loss"),
])
def test_parser_reports_missing_fields_instead_of_fabricating_results(legacy_trial, source, key):
    """Missing geometry and separate losses cannot be replaced by made-up values."""
    del getattr(legacy_trial, source)[key]

    with pytest.raises(ValueError, match=f"Trial 12.*{key}"):
        OptunaFemmtParser.parse(legacy_trial)


@pytest.mark.parametrize("values", [None, [], [0.001], [0.001, 3.0, 4.0]])
def test_parser_requires_two_objective_values(legacy_trial, values):
    """A trial without both volume and loss is not a complete ITO result."""
    legacy_trial.values = values

    with pytest.raises(ValueError, match="two objective values"):
        OptunaFemmtParser.parse(legacy_trial)