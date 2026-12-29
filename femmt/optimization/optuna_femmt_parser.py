"""Parser between optuna and femmt optimization."""
# python libraries

# 3rd party libraries
import optuna

# femmt libraries
from femmt.optimization.ito_dtos import *


class OptunaFemmtParser:
    """Parser to bring optuna results to ItoSingleResultFile format."""

    @staticmethod
    def parse(frozen_trial: optuna.trial.FrozenTrial) -> ItoSingleResultFile:
        """Parse the optuna trial to ItoSingleResultFile.

        :param frozen_trial: frozen trial (by optuna)
        :type frozen_trial: optuna.trial.FrozenTrial
        :raises ValueError: If required result fields or the two objective values are missing.
        """
        if frozen_trial.values is None or len(frozen_trial.values) != 2:
            raise ValueError(f"Trial {frozen_trial.number} must contain two objective values (volume and loss).")

        def get_value(*keys):
            """Read legacy or current keys, including calculated geometry attributes."""
            for key in keys:
                for source in (frozen_trial.user_attrs, frozen_trial.params):
                    if key in source:
                        return source[key]
            raise ValueError(
                f"Trial {frozen_trial.number} is missing required field {keys[0]!r} "
                f"(accepted keys: {', '.join(keys)}). Re-simulation is required for incomplete results."
            )

        return ItoSingleResultFile(
            case=frozen_trial.number,
            # geometry parameters
            air_gap_top=get_value("air_gap_top", "l_top_air_gap"),
            air_gap_bot=get_value("air_gap_bot", "l_bot_air_gap"),
            air_gap_middle=get_value("air_gap_middle", "l_middle_air_gap"),
            n_p_top=get_value("n_p_top"),
            n_p_bot=get_value("n_p_bot"),
            n_s_top=get_value("n_s_top"),
            n_s_bot=get_value("n_s_bot"),
            window_h_top=get_value("window_h_top"),
            window_h_bot=get_value("window_h_bot"),
            window_w=get_value("window_w"),
            core_material=get_value("material", "material_name"),
            core_inner_diameter=get_value("core_inner_diameter"),
            litz_wire_name_1=get_value("primary_litz_wire", "litz_name_1"),
            litz_wire_name_2=get_value("secondary_litz_wire", "litz_name_2"),

            # reluctance model results
            flux_top_max=get_value("flux_top_max"),
            flux_bot_max=get_value("flux_bot_max"),
            flux_stray_max=get_value("flux_stray_max"),
            flux_density_top_max=get_value("flux_density_top_max", "b_max_top"),
            flux_density_bot_max=get_value("flux_density_bot_max", "b_max_bot"),
            flux_density_stray_max=get_value("flux_density_stray_max", "b_max_middle"),
            p_hyst=get_value("p_hyst"),
            litz_wire_loss_1=get_value("primary_litz_wire_loss", "winding_1_loss"),
            litz_wire_loss_2=get_value("secondary_litz_wire_loss", "winding_2_loss"),
            core_2daxi_total_volume=frozen_trial.values[0],
            total_loss=frozen_trial.values[1],
        )
