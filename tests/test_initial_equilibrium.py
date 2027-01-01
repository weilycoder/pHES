import math
import tempfile
import unittest
from pathlib import Path
from typing import cast
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from pHES.__main__ import main
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation
from tests.fixtures import CACO3_INPUT, H2A_INPUT, parse_input

BOTH_ADJUSTERS = (
    '{"decrease":{"name":"HCl","additions":{"H⁺":1,"Cl⁻":1}},'
    '"increase":{"name":"NaOH","additions":{"Na⁺":1,"OH⁻":1}}}'
)


def acid_input(
    *,
    amount: float = 0.1,
    grid: tuple[float, float, float] = (0.0, 2.0, 0.5),
    variable: str = "H⁺",
    label: str = "pH",
    mark: object | None = None,
    adjusters: str | None = None,
) -> str:
    mark_field = "" if mark is None else f',"mark_initial":{mark}'
    adjuster_field = "" if adjusters is None else f',"adjusters":{adjusters}'
    return (
        '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1},'
        '"Cl⁻":{"charge":-1},"Na⁺":{"charge":1}},"reactions":{},'
        '"phases":{"water":{"k":1e-14,'
        '"nu":{"water":-1,"H⁺":1,"OH⁻":1}}},'
        f'"initial_amounts":{{"H⁺":{float(amount)!r},"Cl⁻":{float(amount)!r},'
        '"water":"inf"},'
        f'"independent_variable":{{"species":"{variable}","label":"{label}",'
        f'"grid":[{grid[0]!r},{grid[1]!r},{grid[2]!r}]}}'
        f"{mark_field}{adjuster_field}}}"
    )


def parse_text(text: str) -> EquilibriumInput:
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "input.json5"
        path.write_text(text, encoding="utf-8")
        return EquilibriumInput(path)


class InitialMarkerInputTests(unittest.TestCase):
    def test_mark_initial_is_an_optional_strict_boolean(self):
        self.assertFalse(parse_text(acid_input()).mark_initial)
        self.assertTrue(parse_text(acid_input(mark="true")).mark_initial)
        self.assertFalse(parse_text(acid_input(mark="false")).mark_initial)
        for value in ("1", '"true"', "null"):
            with self.subTest(value=value), self.assertRaises(TypeError):
                parse_text(acid_input(mark=value))


class InitialEquilibriumTests(unittest.TestCase):
    def test_closed_state_is_always_the_origin_of_the_results(self):
        equilibrium = parse_text(
            acid_input(grid=(0.1, 2.1, 0.4), adjusters=BOTH_ADJUSTERS)
        )
        solver = EquilibriumSolver(equilibrium)
        initial = solver.solve_initial()
        scan = solver.solve()

        self.assertAlmostEqual(initial.value, 1.0, places=10)
        self.assertIn(initial.value, scan)
        self.assertIs(scan[initial.value], initial)
        self.assertIsNone(initial.adjuster)
        self.assertEqual(initial.dose, 0.0)
        self.assertLess(initial.value, min(
            value for value in scan if value > initial.value
        ) if any(value > initial.value for value in scan) else math.inf)
        self.assertAlmostEqual(initial.concentrations["H⁺"], 0.1, places=10)
        self.assertAlmostEqual(initial.concentrations["Cl⁻"], 0.1, places=10)
        charge = sum(
            equilibrium.species[name].charge * concentration
            for name, concentration in initial.concentrations.items()
        )
        self.assertLess(abs(charge), 1e-12)

        at_two = solver.solve_at(2.0)
        self.assertEqual(at_two.adjuster, "NaOH")
        self.assertGreater(at_two.dose, 0.0)
        charge = sum(
            equilibrium.species[name].charge * concentration
            for name, concentration in at_two.concentrations.items()
        )
        self.assertLess(abs(charge), 1e-12)

    def test_no_configured_adjuster_returns_only_the_closed_point(self):
        solver = EquilibriumSolver(parse_text(acid_input(grid=(0.0, 14.0, 0.5))))
        initial = solver.solve_initial()
        scan = solver.solve()
        self.assertEqual(len(scan), 1)
        self.assertIn(initial.value, scan)
        self.assertEqual(scan[initial.value].dose, 0.0)

    def test_missing_side_is_silently_truncated(self):
        only_decrease = (
            '{"decrease":{"name":"HCl","additions":{"H⁺":1,"Cl⁻":1}}}'
        )
        solver = EquilibriumSolver(
            parse_text(
                acid_input(
                    grid=(0.0, 2.0, 0.5),
                    adjusters=only_decrease,
                )
            )
        )
        initial = solver.solve_initial()
        scan = solver.solve()
        self.assertTrue(all(value <= initial.value for value in scan))
        self.assertIn(0.0, scan)
        self.assertNotIn(2.0, scan)

    def test_initial_state_reports_the_configured_variable(self):
        equilibrium = parse_text(
            acid_input(variable="OH⁻", label="pOH", grid=(0.0, 14.0, 0.5))
        )
        initial = EquilibriumSolver(equilibrium).solve_initial()

        self.assertEqual(initial.variable, "pOH")
        self.assertAlmostEqual(initial.value, 13.0, places=10)
        self.assertAlmostEqual(initial.concentrations["H⁺"], 0.1, places=10)

    def test_pure_water_with_no_finite_solute_reaches_neutrality(self):
        equilibrium = parse_text(
            '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1}},'
            '"reactions":{},'
            '"phases":{"water":{"k":1e-14,'
            '"nu":{"water":-1,"H⁺":1,"OH⁻":1}}},'
            '"initial_amounts":{"water":"inf"},'
            '"independent_variable":{"species":"H⁺","label":"pH",'
            '"grid":[0.0,14.0,0.1]}}'
        )
        initial = EquilibriumSolver(equilibrium).solve_initial()

        self.assertAlmostEqual(initial.value, 7.0, places=8)
        self.assertAlmostEqual(initial.concentrations["H⁺"], 1e-7, places=15)
        self.assertAlmostEqual(initial.concentrations["OH⁻"], 1e-7, places=15)

    def test_h2a_example_marks_its_closed_initial_ph(self):
        equilibrium = parse_input(H2A_INPUT)
        self.assertTrue(equilibrium.mark_initial)
        initial = EquilibriumSolver(equilibrium).solve_initial()

        self.assertAlmostEqual(initial.value, 3.688820203486302, places=8)

    def test_initial_state_equilibrates_finite_phases_and_remains_neutral(self):
        equilibrium = parse_input(CACO3_INPUT)
        initial = EquilibriumSolver(equilibrium).solve_initial()

        self.assertEqual(initial.variable, "pH")
        self.assertGreater(initial.value, 9.0)
        self.assertLess(initial.value, 10.0)
        solid = initial.phases["CaCO3(s)"]
        self.assertEqual(solid.status, "present")
        assert solid.amount is not None
        self.assertTrue(
            math.isclose(
                solid.amount + initial.concentrations["Ca²⁺"],
                0.01,
                rel_tol=1e-9,
            )
        )
        charge = sum(
            equilibrium.species[name].charge * concentration
            for name, concentration in initial.concentrations.items()
        )
        self.assertLess(abs(charge), 1e-12)

    def test_initial_coordinate_may_lie_outside_the_configured_grid(self):
        cases = (
            (0.003, (0.0, 3.0, 1.1)),
            (0.1, (2.0, 14.0, 1.0)),
        )
        for amount, grid in cases:
            with self.subTest(amount=amount, grid=grid):
                equilibrium = parse_text(
                    acid_input(
                        amount=amount,
                        grid=grid,
                        adjusters=BOTH_ADJUSTERS,
                    )
                )
                solver = EquilibriumSolver(equilibrium)
                initial = solver.solve_initial()
                scan = solver.solve()
                self.assertIn(initial.value, scan)
                self.assertNotEqual(initial.value, 0.0)
                if amount == 0.003:
                    self.assertGreater(initial.value, 2.2)
                else:
                    self.assertLess(initial.value, 2.0)
                    self.assertIn(2.0, scan)
                for value, state in scan.items():
                    if value == initial.value:
                        self.assertEqual(state.dose, 0.0)
                    else:
                        self.assertGreater(state.dose, 0.0)


class InitialMarkerVisualizationTests(unittest.TestCase):
    def test_plot_marks_initial_state_without_changing_the_results(self):
        equilibrium = parse_text(
            acid_input(grid=(0.1, 2.1, 0.4), adjusters=BOTH_ADJUSTERS)
        )
        solver = EquilibriumSolver(equilibrium)
        scan = solver.solve()
        initial = solver.solve_initial()
        result_count = len(scan)

        figure, axes = plot_speciation(scan, initial_state=initial)
        try:
            lines = cast(list[Line2D], list(axes.lines))
            markers = [
                line
                for line in lines
                if line.get_linestyle() == "--"
                and all(
                    math.isclose(value, initial.value, rel_tol=0.0, abs_tol=1e-12)
                    for value in cast(tuple[float, ...], line.get_xdata())
                )
            ]
            self.assertEqual(len(markers), 1)
            legend = axes.get_legend()
            self.assertIsNotNone(legend)
            assert legend is not None
            legend_labels = [text.get_text() for text in legend.get_texts()]
            self.assertFalse(
                any(label.startswith("Initial ") for label in legend_labels)
            )
            self.assertEqual(len(scan), result_count)
            self.assertIn(initial.value, scan)
        finally:
            plt.close(figure)

    def test_plot_does_not_add_a_redundant_vertical_line_for_a_single_point(self):
        equilibrium = parse_text(acid_input())
        solver = EquilibriumSolver(equilibrium)
        scan = solver.solve()
        self.assertEqual(len(scan), 1)
        figure, axes = plot_speciation(scan, initial_state=solver.solve_initial())
        try:
            labels = [cast(str, line.get_label()) for line in axes.lines]
            self.assertFalse(any(label.startswith("Initial pH = ") for label in labels))
        finally:
            plt.close(figure)

    def test_plot_rejects_an_initial_state_outside_the_plotted_range(self):
        equilibrium = parse_text(
            acid_input(
                grid=(0.0, 2.0, 0.5),
                mark="true",
                adjusters=BOTH_ADJUSTERS,
            )
        )
        solver = EquilibriumSolver(equilibrium)
        initial = solver.solve_initial()
        results = {2.0: solver.solve_at(2.0), 3.0: solver.solve_at(3.0)}

        with self.assertRaisesRegex(ValueError, "outside the plotted pH range"):
            plot_speciation(results, initial_state=initial)

    def test_plot_rejects_an_initial_state_with_a_different_variable(self):
        equilibrium = parse_text(
            acid_input(grid=(0.0, 2.0, 0.5), adjusters=BOTH_ADJUSTERS)
        )
        solver = EquilibriumSolver(equilibrium)
        results = solver.solve()
        initial = EquilibriumSolver(
            parse_text(
                acid_input(variable="OH⁻", label="pOH", grid=(0.0, 14.0, 0.5))
            )
        ).solve_initial()

        with self.assertRaisesRegex(ValueError, "does not match"):
            plot_speciation(results, initial_state=initial)


class InitialMarkerCliTests(unittest.TestCase):
    def test_cli_passes_the_closed_initial_state_to_the_plot(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(
                acid_input(
                    grid=(0.0, 2.0, 0.5),
                    mark="true",
                    adjusters=BOTH_ADJUSTERS,
                ),
                encoding="utf-8",
            )
            with (
                patch("pHES.__main__.plot_speciation") as plot,
                patch("pHES.__main__.plt.show"),
            ):
                main([str(path)])

        initial = plot.call_args.kwargs["initial_state"]
        self.assertIsNotNone(initial)
        assert initial is not None
        self.assertAlmostEqual(initial.value, 1.0, places=10)
        self.assertEqual(initial.variable, "pH")
        self.assertIn(initial.value, plot.call_args.args[0])

    def test_cli_omits_the_initial_marker_without_mark_initial(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(acid_input(), encoding="utf-8")
            with (
                patch("pHES.__main__.plot_speciation") as plot,
                patch("pHES.__main__.plt.show"),
            ):
                main([str(path)])

        self.assertIsNone(plot.call_args.kwargs["initial_state"])

    def test_cli_still_plots_the_closed_state_outside_the_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(
                acid_input(amount=0.003, grid=(0.0, 3.0, 1.1), mark="true"),
                encoding="utf-8",
            )
            with (
                patch("pHES.__main__.plot_speciation") as plot,
                patch("pHES.__main__.plt.show") as show,
            ):
                main([str(path)])

        results = plot.call_args.args[0]
        self.assertEqual(len(results), 1)
        initial = plot.call_args.kwargs["initial_state"]
        self.assertIsNotNone(initial)
        assert initial is not None
        self.assertAlmostEqual(initial.value, 2.52287874528, places=8)
        show.assert_called_once()


if __name__ == "__main__":
    unittest.main()
