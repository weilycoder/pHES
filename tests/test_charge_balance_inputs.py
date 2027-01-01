import math
import unittest

from pHES.constraints import (
    validate_charge_balance_constraints,
    validate_constraints,
)
from pHES.models import Phase, Reaction, Species


def neutral_model():
    return {
        "species": {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
            "HA": Species(0),
            "A⁻": Species(-1),
            "Na⁺": Species(1),
        },
        "reactions": {"dissociation": Reaction(1e-5, {"HA": -1, "H⁺": 1, "A⁻": 1})},
        "phases": {"water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})},
        "initial_amounts": {
            "water": math.inf,
            "Na⁺": 0.1,
            "A⁻": 0.1,
            "HA": 0.1,
        },
    }


class ChargeBalanceInputTests(unittest.TestCase):
    def test_neutral_closed_model_keeps_all_species_unknown(self):
        model = neutral_model()
        constraints = validate_charge_balance_constraints(**model)

        self.assertEqual(
            set(constraints.unknown_species),
            {"H⁺", "OH⁻", "HA", "A⁻", "Na⁺"},
        )
        self.assertEqual(constraints.excess_phases, ("water",))
        self.assertEqual(constraints.finite_phases, ())

    def test_homogeneous_reaction_must_conserve_charge(self):
        model = neutral_model()
        model["reactions"]["leak"] = Reaction(1.0, {"A⁻": -1, "HA": 1})

        with self.assertRaisesRegex(
            ValueError, "Reaction 'leak' is not charge-balanced: net charge 1"
        ):
            validate_charge_balance_constraints(**model)

    def test_dissolution_reaction_must_conserve_charge(self):
        model = neutral_model()
        model["phases"]["charged solid"] = Phase(
            1.0, {"charged solid": -1, "Na⁺": 1}
        )
        model["initial_amounts"]["charged solid"] = 0.0

        with self.assertRaisesRegex(
            ValueError,
            "Dissolution reaction for phase 'charged solid' is not charge-balanced",
        ):
            validate_charge_balance_constraints(**model)

    def test_excess_phase_must_be_neutral(self):
        model = neutral_model()
        model["phases"]["charged reservoir"] = Phase(
            1.0, {"charged reservoir": -1, "Na⁺": 1}
        )
        model["initial_amounts"]["charged reservoir"] = math.inf

        with self.assertRaisesRegex(
            ValueError,
            "Dissolution reaction for phase 'charged reservoir' is not charge-balanced",
        ):
            validate_charge_balance_constraints(**model)

    def test_initial_finite_amounts_must_be_neutral(self):
        model = neutral_model()
        model["initial_amounts"]["Na⁺"] = 0.2

        with self.assertRaisesRegex(
            ValueError,
            "Initial finite amounts are not electrically neutral.*declare all counterions",
        ):
            validate_charge_balance_constraints(**model)

    def test_initial_charge_allows_float_roundoff(self):
        species = {
            "Na⁺": Species(1),
            "K⁺": Species(1),
            "A⁻": Species(-1),
        }
        initial_amounts = {"Na⁺": 0.1, "K⁺": 0.2, "A⁻": 0.3}

        validate_charge_balance_constraints(species, {}, {}, initial_amounts)

    def test_ordinary_constraints_do_not_apply_charge_checks(self):
        species = {"H⁺": Species(1), "A": Species(0)}
        reactions = {"leak": Reaction(1.0, {"A": -1, "H⁺": 1})}
        initial_amounts = {"H⁺": 0.1, "A": 0.0}

        constraints = validate_constraints(
            species, reactions, {}, initial_amounts, fixed_species="H⁺"
        )

        self.assertEqual(constraints.unknown_species, ("A",))


if __name__ == "__main__":
    unittest.main()
