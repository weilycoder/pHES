import math
import unittest
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable
from pHES.parser import Adjuster, EquilibriumInput, Phase, Species
from pHES.solver import EquilibriumSolver
from tests.fixtures import H2A_INPUT, parse_input


def equilibrium(
    species,
    initial_amounts,
    reactions=None,
    phases=None,
    variable=None,
    adjusters=None,
):
    return cast(
        EquilibriumInput,
        SimpleNamespace(
            species=species,
            reactions={} if reactions is None else reactions,
            phases={} if phases is None else phases,
            initial_amounts=initial_amounts,
            independent_variable=variable
            or IndependentVariable("H⁺", "pH", (0.0, 2.0, 0.5)),
            adjusters={} if adjusters is None else adjusters,
        ),
    )


class ExplicitAdjusterTests(unittest.TestCase):
    def test_each_scan_point_uses_only_the_reagent_for_its_side(self):
        solver = EquilibriumSolver(parse_input(H2A_INPUT))
        initial = solver.solve_initial()
        states = solver.solve()

        for value, state in states.items():
            if math.isclose(value, initial.value, rel_tol=1e-12, abs_tol=0.0):
                self.assertIsNone(state.adjuster)
                self.assertEqual(state.dose, 0.0)
                continue
            self.assertGreater(state.dose, 0.0)
            if value < initial.value:
                self.assertEqual(state.adjuster, "HCl")
            else:
                self.assertEqual(state.adjuster, "NaOH")

    def test_result_exposes_reagent_name_and_dose_aliases(self):
        solver = EquilibriumSolver(parse_input(H2A_INPUT))
        state = solver.solve_at(7.0)
        self.assertEqual(state.adjuster, "NaOH")
        self.assertEqual(state.adjuster_name, "NaOH")
        self.assertEqual(state.reagent, "NaOH")
        self.assertEqual(state.reagent_name, "NaOH")
        self.assertGreater(state.dose, 0.0)
        self.assertEqual(state.adjuster_amount, state.dose)
        self.assertEqual(state.reagent_amount, state.dose)

    def test_solve_at_the_closed_coordinate_returns_zero_dose(self):
        solver = EquilibriumSolver(parse_input(H2A_INPUT))
        initial = solver.solve_initial()
        state = solver.solve_at(initial.value)
        self.assertEqual(state, initial)
        self.assertIsNone(state.adjuster)
        self.assertEqual(state.dose, 0.0)

    def test_configured_side_with_a_negative_dose_requirement_truncates(self):
        model = equilibrium(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "Cl⁻": Species(-1),
            },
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
        states = solver.solve()
        self.assertEqual(list(states), [initial.value])
        with self.assertRaisesRegex(ValueError, "No non-negative dose"):
            solver.solve_at(2.0)

    def test_configured_side_without_a_physical_positive_dose_truncates(self):
        model = equilibrium(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "Cl⁻": Species(-1),
                "Na⁺": Species(1),
            },
            {"H⁺": 0.1, "Cl⁻": 0.1, "water": float("inf")},
            phases={
                "water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})
            },
            variable=IndependentVariable("H⁺", "pH", (0.0, 2.0, 0.5)),
            adjusters={
                "decrease": Adjuster("NaOH", {"Na⁺": 1, "OH⁻": 1}),
            },
        )
        solver = EquilibriumSolver(model)
        initial = solver.solve_initial()
        states = solver.solve()
        self.assertEqual(list(states), [initial.value])
        with self.assertRaisesRegex(
            ValueError,
            "No non-negative dose of decrease adjuster 'NaOH' reaches",
        ):
            solver.solve_at(0.0)

    def test_an_underdetermined_adjuster_model_is_a_structural_error(self):
        model = equilibrium(
            {"A": Species(0), "B": Species(0)},
            {"A": 0.1, "B": 0.0},
            variable=IndependentVariable("A", "pA", (0.0, 2.0, 0.5)),
            adjusters={
                "decrease": Adjuster("B-add", {"B": 1}),
            },
        )
        with self.assertRaisesRegex(
            ValueError, "Insufficient independent equilibrium constraints"
        ):
            EquilibriumSolver(model)

    def test_reagent_counterion_participates_in_precipitation(self):
        model = equilibrium(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "Ag⁺": Species(1),
                "NO₃⁻": Species(-1),
                "Cl⁻": Species(-1),
            },
            {
                "Ag⁺": 0.1,
                "NO₃⁻": 0.1,
                "AgCl(s)": 0.0,
                "water": float("inf"),
            },
            phases={
                "AgCl(s)": Phase(
                    1e-10, {"AgCl(s)": -1, "Ag⁺": 1, "Cl⁻": 1}
                ),
                "water": Phase(
                    1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1}
                ),
            },
            variable=IndependentVariable("H⁺", "pH", (0.0, 7.0, 0.5)),
            adjusters={
                "decrease": Adjuster("HCl", {"H⁺": 1, "Cl⁻": 1}),
            },
        )
        state = EquilibriumSolver(model).solve_at(3.0)
        solid = state.phases["AgCl(s)"]
        self.assertEqual(solid.status, "present")
        assert solid.amount is not None
        self.assertGreater(solid.amount, 0.0)
        self.assertAlmostEqual(solid.saturation_index, 0.0, places=8)
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag⁺"] + solid.amount,
                0.1,
                rel_tol=1e-9,
            )
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["Cl⁻"] + solid.amount,
                state.dose,
                rel_tol=1e-9,
            )
        )
        self.assertAlmostEqual(state.concentrations["H⁺"], 1e-3, places=12)

    def test_closed_origin_supplies_only_excess_phase_conservation(self):
        model = equilibrium(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "Cl⁻": Species(-1),
                "Na⁺": Species(1),
            },
            {"H⁺": 0.1, "Cl⁻": 0.1, "water": float("inf")},
            phases={
                "water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})
            },
            variable=IndependentVariable("H⁺", "pH", (0.0, 14.0, 1.0)),
            adjusters={
                "decrease": Adjuster("HCl", {"H⁺": 1, "Cl⁻": 1}),
                "increase": Adjuster("NaOH", {"Na⁺": 1, "OH⁻": 1}),
            },
        )
        solver = EquilibriumSolver(model)
        initial = solver.solve_initial()
        states = solver.solve()
        self.assertIn(initial.value, states)
        self.assertIn(0.0, states)
        self.assertIn(14.0, states)
        for state in states.values():
            charge = sum(
                model.species[name].charge * concentration
                for name, concentration in state.concentrations.items()
            )
            self.assertLess(abs(charge), 1e-12)


if __name__ == "__main__":
    unittest.main()
