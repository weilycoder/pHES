import math
import unittest
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable
from pHES.parser import EquilibriumInput, Phase, Reaction, Species
from pHES.solver import EquilibriumSolver


def equilibrium(species, variable, phases=None, reactions=None, initial_amounts=None):
    # The solver only relies on these attributes; parser tests cover file loading.
    return cast(
        EquilibriumInput,
        SimpleNamespace(
            species=species,
            reactions={} if reactions is None else reactions,
            phases={} if phases is None else phases,
            initial_amounts={} if initial_amounts is None else initial_amounts,
            independent_variable=variable,
        ),
    )


class IndependentVariableTests(unittest.TestCase):
    def test_any_declared_species_can_be_selected(self):
        model = equilibrium(
            {"A": Species(0)},
            IndependentVariable("A", "pA", (3.0, 3.0, 1.0)),
            initial_amounts={"A": 0.1},
        )
        state = EquilibriumSolver(model).solve_at(3.0)
        self.assertEqual(state.variable, "pA")
        self.assertAlmostEqual(state.concentrations["A"], 1e-3, places=15)

    def test_poh_fixes_hydroxide_and_solves_hydrogen_from_water(self):
        species = {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
        }
        phases = {
            "water": Phase(
                1e-14,
                {"water": -1, "H⁺": 1, "OH⁻": 1},
            )
        }
        model = equilibrium(
            species,
            IndependentVariable("OH⁻", "pOH", (3.0, 3.0, 1.0)),
            phases,
            initial_amounts={"water": float("inf")},
        )
        state = EquilibriumSolver(model).solve_at(3.0)
        self.assertEqual(state.variable, "pOH")
        self.assertEqual(state.value, 3.0)
        self.assertAlmostEqual(state.concentrations["OH⁻"], 1e-3, places=15)
        self.assertTrue(
            math.isclose(state.concentrations["H⁺"], 1e-11, rel_tol=1e-12)
        )

    def test_poh_without_water_uses_inferred_conservation(self):
        species = {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
            "HA": Species(0),
            "A-": Species(-1),
        }
        reactions = {"Ka": Reaction(1e-5, {"HA": -1, "H⁺": 1, "A-": 1})}
        model = equilibrium(
            species,
            IndependentVariable("OH⁻", "pOH", (7.0, 7.0, 1.0)),
            reactions=reactions,
            initial_amounts={"HA": 0.1},
        )
        state = EquilibriumSolver(model).solve_at(7.0)
        self.assertTrue(
            math.isclose(
                state.concentrations["HA"] + state.concentrations["A-"],
                0.1,
                rel_tol=1e-9,
            )
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["H⁺"] * state.concentrations["A-"]
                / state.concentrations["HA"],
                1e-5,
                rel_tol=1e-8,
            )
        )


if __name__ == "__main__":
    unittest.main()
