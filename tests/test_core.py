import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pHES.grid import IndependentVariable, point_count
from pHES.models import Adjuster, Phase, Reaction, Species
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver, EquilibriumState, PhaseState
from pHES.visualizer import plot_speciation
from tests.example_outputs import (
    example_input_paths,
    example_output_sha256,
    read_example_output_hashes,
)
from tests.fixtures import (
    EXAMPLES_DIRECTORY,
    finite_amount,
    net_charge,
    parse_input,
    solver_input,
)


class CoreParserTests(unittest.TestCase):
    def test_strict_input_schema_and_charge_balance(self):
        text = (
            '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1},"Na⁺":{"charge":1}},'
            '"reactions":[],"phases":{},'
            '"initial_amounts":{"H⁺":0.1,"OH⁻":0.1,"Na⁺":0.0},'
            '"independent_variable":{"species":"H⁺","grid":[0.0,14.0,0.1]},'
            '"adjusters":{"increase":{"name":"NaOH","additions":{"Na⁺":1,"OH⁻":1}}},'
            '"display":{"log":["H⁺","OH⁻"],"linear":[]}}'
        )
        neutral = text
        equilibrium = parse_input(neutral)
        self.assertEqual(equilibrium.display, {"log": ("H⁺", "OH⁻"), "linear": ()})

        for invalid in ('"pH":[0.0,14.0,1.0]', '"extra":1'):
            with self.subTest(invalid=invalid):
                old = ',"display":{"log":["H⁺","OH⁻"],"linear":[]}'
                candidate = neutral.replace(old, "")[:-1] + "," + invalid + "}"
                with self.assertRaises(ValueError):
                    parse_input(candidate)

    def test_adjuster_and_variable_validation(self):
        text = (
            '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1},"Na⁺":{"charge":1},"Cl⁻":{"charge":-1}},'
            '"reactions":[],"phases":{},'
            '"initial_amounts":{"H⁺":0.1,"OH⁻":0.0,"Na⁺":0.0,"Cl⁻":0.1},'
            '"independent_variable":{"species":"H⁺","grid":[0.0,2.0,0.5]},'
            '"adjusters":{"increase":{"name":"NaOH","additions":{"Na⁺":1}}}}'
        )
        with self.assertRaisesRegex(ValueError, "not charge-balanced"):
            parse_input(text)

        text = text.replace('"additions":{"Na⁺":1}', '"additions":{"Na⁺":1,"OH⁻":1}')
        equilibrium = parse_input(text)
        self.assertEqual(equilibrium.independent_variable.species, "H⁺")

    def test_grid_limit_and_nonfinite_values(self):
        self.assertEqual(point_count(0.0, 9999.0, 1.0), 10_000)
        with self.assertRaisesRegex(ValueError, "at most 10000"):
            point_count(0.0, 10000.0, 1.0)

        text = (
            '{"species":{"A":{"charge":0}},"reactions":[],"phases":{},'
            '"initial_amounts":{"A":NaN},'
            '"independent_variable":{"species":"A","grid":[0.0,1.0,0.1]}}'
        )
        with self.assertRaisesRegex(ValueError, "finite"):
            parse_input(text)


class CoreSolverTests(unittest.TestCase):
    def test_closed_origin_and_no_adjuster(self):
        equilibrium = parse_input(
            '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1}},'
            '"reactions":[],"phases":{"water":{"k":1e-14,'
            '"nu":{"water":-1,"H⁺":1,"OH⁻":1}}},'
            '"initial_amounts":{"water":"inf"},'
            '"independent_variable":{"species":"H⁺","grid":[6.0,8.0,0.5]}}'
        )
        solver = EquilibriumSolver(equilibrium)
        initial = solver.solve_initial()
        states = solver.solve()
        self.assertAlmostEqual(initial.value, 7.0, places=8)
        self.assertEqual(states, {initial.value: initial})
        self.assertAlmostEqual(initial.concentrations["H⁺"], 1e-7, places=15)
        self.assertAlmostEqual(initial.concentrations["OH⁻"], 1e-7, places=15)

    def test_closed_point_outside_grid_is_always_retained(self):
        model = solver_input(
            {"A": Species(0)},
            {"A": 0.1},
            variable=IndependentVariable("A", "pA", (2.0, 4.0, 1.0)),
            adjusters={"increase": Adjuster("A-add", {"A": 1})},
        )
        solver = EquilibriumSolver(model)
        initial = solver.solve_initial()
        states = solver.solve()
        self.assertIn(initial.value, states)
        self.assertAlmostEqual(initial.concentrations["A"], 0.1, places=12)

    def test_homogeneous_reaction_and_zero_source(self):
        model = solver_input(
            {"A": Species(0), "B": Species(0)},
            {"A": 0.1},
            reactions=[Reaction(1.0, {"A": -1, "B": 1})],
        )
        state = EquilibriumSolver(model).solve_initial()
        self.assertTrue(math.isclose(state.concentrations["A"], 0.05, rel_tol=1e-12))
        self.assertTrue(math.isclose(state.concentrations["B"], 0.05, rel_tol=1e-12))

        model = solver_input({"A": Species(0), "B": Species(0)}, {"A": 0.0})
        state = EquilibriumSolver(model).solve_initial()
        self.assertLess(state.concentrations["A"], 1e-100)
        self.assertLess(state.concentrations["B"], 1e-100)

    def test_finite_and_excess_phases(self):
        species = {"Ag+": Species(1), "Cl-": Species(-1)}
        phase = Phase(1.8e-10, {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1})
        finite = solver_input(species, {"AgCl(s)": 0.01}, phases={"AgCl(s)": phase})
        state = EquilibriumSolver(finite).solve_initial()
        solid = state.phases["AgCl(s)"]
        self.assertGreater(finite_amount(solid), 0.0)
        self.assertAlmostEqual(solid.saturation_index, 0.0, places=8)

        excess = solver_input(
            species,
            {"AgCl(s)": float("inf")},
            phases={"AgCl(s)": phase},
        )
        state = EquilibriumSolver(excess).solve_initial()
        solid = state.phases["AgCl(s)"]
        self.assertEqual(solid.status, "excess")
        self.assertIsNone(solid.amount)
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"] * state.concentrations["Cl-"],
                1.8e-10,
                rel_tol=1e-8,
            )
        )

    def test_zero_initial_phase_can_precipitate(self):
        phase = Phase(1.8e-10, {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1})
        model = solver_input(
            {"Ag+": Species(1), "Cl-": Species(-1), "Na+": Species(1)},
            {"Ag+": 0.01, "Cl-": 0.02, "Na+": 0.01, "AgCl(s)": 0.0},
            phases={"AgCl(s)": phase},
        )
        solid = EquilibriumSolver(model).solve_initial().phases["AgCl(s)"]
        self.assertEqual(solid.status, "present")
        self.assertGreater(finite_amount(solid), 0.0)

    def test_explicit_adjuster_sides_and_reachability(self):
        model = solver_input(
            {"H⁺": Species(1), "OH⁻": Species(-1), "Cl⁻": Species(-1)},
            {"H⁺": 0.1, "Cl⁻": 0.1, "water": float("inf")},
            phases={"water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})},
            variable=IndependentVariable("H⁺", "pH", (0.0, 14.0, 1.0)),
            adjusters={"increase": Adjuster("HCl", {"H⁺": 1, "Cl⁻": 1})},
        )
        solver = EquilibriumSolver(model)
        initial = solver.solve_initial()
        states = solver.solve()
        self.assertEqual(list(states), [initial.value])
        with self.assertRaisesRegex(ValueError, "No non-negative dose"):
            solver.solve_at(2.0)

    def test_poh_and_arbitrary_selected_species(self):
        species = {"H⁺": Species(1), "OH⁻": Species(-1), "Na⁺": Species(1)}
        model = solver_input(
            species,
            {"water": float("inf")},
            phases={"water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})},
            variable=IndependentVariable("OH⁻", "pOH", (0.0, 14.0, 0.5)),
            adjusters={"decrease": Adjuster("NaOH", {"Na⁺": 1, "OH⁻": 1})},
        )
        state = EquilibriumSolver(model).solve_at(3.0)
        self.assertAlmostEqual(state.concentrations["OH⁻"], 1e-3, places=15)
        self.assertTrue(math.isclose(state.concentrations["H⁺"], 1e-11, rel_tol=1e-10))

    def test_charge_balance_and_structural_validation(self):
        species = {
            "H⁺": Species(1),
            "OH⁻": Species(-1),
            "HA": Species(0),
            "A⁻": Species(-1),
            "Na⁺": Species(1),
        }
        model = solver_input(
            species,
            {"water": float("inf"), "Na⁺": 0.1, "A⁻": 0.1, "HA": 0.1},
            reactions=[Reaction(1e-5, {"HA": -1, "H⁺": 1, "A⁻": 1})],
            phases={"water": Phase(1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1})},
        )
        state = EquilibriumSolver(model).solve_initial()
        self.assertLess(abs(net_charge(species, state)), 1e-12)


class CoreVisualizerTests(unittest.TestCase):
    def test_structured_and_plain_results(self):
        states = {
            1.0: EquilibriumState(
                1.0,
                "pH",
                {"A": 0.1},
                {"solid": PhaseState("present", 0.2, 0.0)},
            ),
            2.0: EquilibriumState(
                2.0,
                "pH",
                {"A": 0.01},
                {"solid": PhaseState("absent", 0.0, -1.0)},
            ),
        }
        figure, axes = plot_speciation(
            states, display={"log": ("A", "solid"), "linear": ()}
        )
        try:
            self.assertEqual(axes.get_xlabel(), "pH")
            self.assertEqual(len(axes.lines), 2)
        finally:
            plt.close(figure)

        figure, axes = plot_speciation({7.0: {"A": 0.1}}, xlabel="pH")
        try:
            self.assertEqual([line.get_label() for line in axes.lines], ["A"])
            self.assertEqual(axes.get_xlabel(), "pH")
        finally:
            plt.close(figure)

    def test_initial_marker_and_invalid_selection(self):
        states = {
            7.0: EquilibriumState(7.0, "pH", {"A": 0.1}, {}),
            8.0: EquilibriumState(8.0, "pH", {"A": 0.01}, {}),
        }
        initial = EquilibriumState(7.5, "pH", {"A": 0.05}, {})
        figure, axes = plot_speciation(states, initial_state=initial)
        try:
            markers = [line for line in axes.lines if line.get_linestyle() == "--"]
            self.assertEqual(len(markers), 1)
        finally:
            plt.close(figure)

        with self.assertRaisesRegex(ValueError, "no finite amount"):
            plot_speciation(
                {
                    7.0: EquilibriumState(
                        7.0,
                        "pH",
                        {"A": 0.1},
                        {"water": PhaseState("excess", None, 0.0)},
                    )
                },
                display=["water"],
            )


class CoreCliAndExampleTests(unittest.TestCase):
    def test_cli_reports_errors_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json5"
            path.write_text("[]", encoding="utf-8")
            with patch("sys.argv", ["pHES", str(path)]), patch("sys.stderr"):
                with self.assertRaises(SystemExit) as raised:
                    from pHES.__main__ import main

                    main()
                self.assertEqual(raised.exception.code, 2)

    def test_example_output_hashes(self):
        saved = read_example_output_hashes()
        input_paths = example_input_paths()
        self.assertEqual(set(saved), {path.name for path in input_paths})
        for input_path in input_paths:
            with self.subTest(example=input_path.name):
                states = EquilibriumSolver(EquilibriumInput(input_path)).solve()
                self.assertEqual(example_output_sha256(states), saved[input_path.name])

    def test_caco3_example_has_split_display_groups(self):
        equilibrium = EquilibriumInput(EXAMPLES_DIRECTORY / "CaCO3.json5")
        self.assertIn("CaCO3(s)", equilibrium.display["linear"])
        self.assertIn("Ca²⁺", equilibrium.display["log"])
