import math
import unittest

from pHES.grid import IndependentVariable
from pHES.parser import Adjuster, Phase, Reaction, Species
from pHES.solver import EquilibriumSolver
from tests.fixtures import solver_input


class IndependentVariableTests(unittest.TestCase):
    def test_any_declared_species_can_be_selected_and_adjusted(self):
        model = solver_input(
            {"A": Species(0)},
            {"A": 0.1},
            variable=IndependentVariable("A", "pA", (0.0, 2.0, 0.5)),
            adjusters={
                "decrease": Adjuster("A-add", {"A": 1}),
            },
        )
        state = EquilibriumSolver(model).solve_at(0.5)
        self.assertEqual(state.variable, "pA")
        self.assertEqual(state.value, 0.5)
        self.assertAlmostEqual(state.concentrations["A"], 10.0**-0.5, places=14)
        self.assertEqual(state.adjuster, "A-add")
        self.assertTrue(
            math.isclose(state.dose, 10.0**-0.5 - 0.1, rel_tol=1e-10)
        )

    def test_poh_adjusts_hydroxide_and_solves_hydrogen_from_water(self):
        species = {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
            "Na⁺": Species(1),
        }
        phases = {
            "water": Phase(
                1e-14,
                {"water": -1, "H⁺": 1, "OH⁻": 1},
            )
        }
        model = solver_input(
            species,
            {"water": float("inf")},
            phases=phases,
            variable=IndependentVariable("OH⁻", "pOH", (0.0, 14.0, 0.5)),
            adjusters={
                "decrease": Adjuster("NaOH", {"Na⁺": 1, "OH⁻": 1}),
            },
        )
        state = EquilibriumSolver(model).solve_at(3.0)
        self.assertEqual(state.variable, "pOH")
        self.assertEqual(state.value, 3.0)
        self.assertAlmostEqual(state.concentrations["OH⁻"], 1e-3, places=15)
        self.assertTrue(
            math.isclose(state.concentrations["H⁺"], 1e-11, rel_tol=1e-12)
        )
        self.assertEqual(state.adjuster, "NaOH")

    def test_poh_without_water_uses_inferred_conservation(self):
        species = {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
            "HA": Species(0),
            "A-": Species(-1),
            "Na⁺": Species(1),
        }
        reactions = {"Ka": Reaction(1e-5, {"HA": -1, "H⁺": 1, "A-": 1})}
        model = solver_input(
            species,
            {"HA": 0.1},
            reactions=reactions,
            variable=IndependentVariable("OH⁻", "pOH", (0.0, 14.0, 0.5)),
            adjusters={
                "decrease": Adjuster("NaOH", {"Na⁺": 1, "OH⁻": 1}),
            },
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

    def test_solve_at_rejects_a_side_without_an_adjuster(self):
        model = solver_input(
            {"A": Species(0)},
            {"A": 0.1},
            variable=IndependentVariable("A", "pA", (0.0, 2.0, 0.5)),
        )
        with self.assertRaisesRegex(ValueError, "No decrease adjuster is configured"):
            EquilibriumSolver(model).solve_at(0.5)

    def test_solve_at_never_substitutes_the_closed_state_for_an_unreachable_target(
        self,
    ):
        model = solver_input(
            {"H⁺": Species(1), "OH⁻": Species(-1), "Cl⁻": Species(-1)},
            {"H⁺": 0.1, "Cl⁻": 0.1, "water": float("inf")},
            phases={
                "water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})
            },
            variable=IndependentVariable("H⁺", "pH", (0.0, 14.0, 1.0)),
            adjusters={
                "increase": Adjuster("HCl", {"H⁺": 1, "Cl⁻": 1}),
            },
        )
        solver = EquilibriumSolver(model)
        initial = solver.solve_initial()
        with self.assertRaisesRegex(
            ValueError, "No non-negative dose of increase adjuster 'HCl' reaches"
        ):
            solver.solve_at(12.0)
        self.assertAlmostEqual(initial.concentrations["H⁺"], 0.1, places=10)


if __name__ == "__main__":
    unittest.main()
