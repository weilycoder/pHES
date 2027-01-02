import math
import tempfile
import unittest
from pathlib import Path
from typing import cast
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure, SubFigure
from matplotlib.legend import Legend

from pHES.__main__ import main
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver, EquilibriumState, PhaseState
from pHES.visualizer import plot_speciation
from tests.fixtures import EXAMPLES_DIRECTORY

H2A_EXAMPLE = EXAMPLES_DIRECTORY / "H2A.json5"
H2A_POH_EXAMPLE = EXAMPLES_DIRECTORY / "H2A_pOH.json5"


def only_figure_legend(figure: Figure) -> Legend:
    if len(figure.legends) != 1:
        raise AssertionError("Expected exactly one figure legend")
    return figure.legends[0]


def only_axis_legend(axes: Axes) -> Legend:
    legend = axes.get_legend()
    if legend is None:
        raise AssertionError("Expected a legend on each plotted axis")
    return legend


def states_with_phases() -> dict[float, EquilibriumState]:
    return {
        1.0: EquilibriumState(
            1.0,
            "pH",
            {"A": 0.1},
            {
                "solid": PhaseState("present", 0.2, 0.0),
                "trace": PhaseState("present", 1e-14, 0.0),
                "empty": PhaseState("exhausted", 0.0, -1.0),
                "water": PhaseState("excess", None, 0.0),
            },
        ),
        2.0: EquilibriumState(
            2.0,
            "pH",
            {"A": 0.01},
            {
                "solid": PhaseState("absent", 0.0, -1.0),
                "trace": PhaseState("present", 5e-15, 0.0),
                "empty": PhaseState("absent", 0.0, -1.0),
                "water": PhaseState("excess", None, 0.0),
            },
        ),
    }


class VisualizerTests(unittest.TestCase):
    def test_plot_uses_aqueous_concentrations_from_structured_states(self):
        states = EquilibriumSolver(EquilibriumInput(H2A_EXAMPLE)).solve()
        figure, axes = plot_speciation(states, log_scale=False)
        self.assertEqual(
            len(axes.lines), len(next(iter(states.values())).concentrations)
        )
        labels = [line.get_label() for line in axes.lines]
        self.assertIn("H⁺", labels)
        self.assertIn("OH⁻", labels)
        self.assertIn("H₂A", labels)
        plt.close(figure)

    def test_plot_still_accepts_plain_concentration_mappings(self):
        results = {7.0: {"A": 0.1}}
        figure, axes = plot_speciation(results)
        self.assertEqual([line.get_label() for line in axes.lines], ["A"])
        self.assertEqual(axes.get_xlabel(), "Independent variable")
        plt.close(figure)

    def test_plot_uses_the_independent_variable_label(self):
        states = EquilibriumSolver(EquilibriumInput(H2A_POH_EXAMPLE)).solve()
        figure, axes = plot_speciation(states)
        self.assertEqual(axes.get_xlabel(), "pOH")
        plt.close(figure)

    def test_explicit_xlabel_overrides_inferred_label(self):
        results = {7.0: {"A": 0.1}}
        figure, axes = plot_speciation(results, xlabel="pOH")
        self.assertEqual(axes.get_xlabel(), "pOH")
        plt.close(figure)

    def test_plot_with_axes_in_a_subfigure_returns_the_root_figure(self):
        root_figure = plt.figure(layout="constrained")
        subfigure = root_figure.subfigures(1, 1)
        assert isinstance(subfigure, SubFigure)
        axes = subfigure.subplots()
        figure, returned_axes = plot_speciation({7.0: {"A": 0.1}}, ax=axes)
        self.assertIs(figure, root_figure)
        self.assertIs(returned_axes, axes)
        plt.close(root_figure)

    def test_plot_only_draws_the_configured_species_in_order(self):
        states = EquilibriumSolver(EquilibriumInput(H2A_EXAMPLE)).solve()
        figure, axes = plot_speciation(states, display=("HA⁻", "H₂A"))
        self.assertEqual([line.get_label() for line in axes.lines], ["HA⁻", "H₂A"])
        plt.close(figure)

    def test_plot_filters_plain_concentration_mappings(self):
        results = {7.0: {"A": 0.1, "B": 0.2}}
        figure, axes = plot_speciation(results, display=["B"])
        self.assertEqual([line.get_label() for line in axes.lines], ["B"])
        plt.close(figure)

    def test_plot_finite_phase_amounts_on_the_left_log_axis(self):
        figure, axes = plot_speciation(
            states_with_phases(),
            display=["solid", "A", "trace", "empty"],
        )
        try:
            self.assertEqual(len(figure.axes), 1)
            self.assertEqual(axes.get_yscale(), "log")
            self.assertEqual(
                axes.get_ylabel(),
                "Concentration or phase amount (mol L⁻¹) · log scale",
            )
            self.assertEqual(
                [line.get_label() for line in axes.lines],
                ["solid", "A", "trace", "empty"],
            )
            solid = cast(tuple[float, ...], axes.lines[0].get_ydata())
            trace = cast(tuple[float, ...], axes.lines[2].get_ydata())
            empty = cast(tuple[float, ...], axes.lines[3].get_ydata())
            self.assertEqual(solid[0], 0.2)
            self.assertEqual(solid[1], 5e-15)
            self.assertTrue(math.isnan(solid[2]))
            solid_x = cast(tuple[float, ...], axes.lines[0].get_xdata())
            self.assertEqual(solid_x[1], 1.0 + 1e-12)
            self.assertEqual(trace[0], 1e-14)
            self.assertEqual(trace[1], 5e-15)
            self.assertTrue(all(math.isnan(amount) for amount in empty))
            legend = only_figure_legend(figure)
            self.assertEqual(
                [text.get_text() for text in legend.get_texts()],
                ["solid", "A", "trace", "empty"],
            )
        finally:
            plt.close(figure)

    def test_phase_cutoff_draws_vertical_edges_on_both_sides(self):
        amounts = (0.0, 0.2, 0.0)
        states = {
            float(index): EquilibriumState(
                float(index),
                "pH",
                {"A": 0.05},
                {"solid": PhaseState("present", amount, 0.0)},
            )
            for index, amount in enumerate(amounts, start=1)
        }
        figure, axes = plot_speciation(states, display=["solid", "A"])
        try:
            phase_x = tuple(cast(tuple[float, ...], axes.lines[0].get_xdata()))
            phase_y = tuple(cast(tuple[float, ...], axes.lines[0].get_ydata()))
            self.assertEqual(
                phase_x,
                (
                    1.0,
                    2.0 - 1e-12,
                    2.0,
                    2.0 + 1e-12,
                    3.0,
                ),
            )
            self.assertTrue(math.isnan(phase_y[0]))
            self.assertEqual(phase_y[1:4], (0.05, 0.2, 0.05))
            self.assertTrue(math.isnan(phase_y[4]))
            aqueous_x = cast(tuple[float, ...], axes.lines[1].get_xdata())
            aqueous_y = cast(tuple[float, ...], axes.lines[1].get_ydata())
            self.assertEqual(tuple(aqueous_x), (1.0, 2.0, 3.0))
            self.assertEqual(tuple(aqueous_y), (0.05, 0.05, 0.05))
        finally:
            plt.close(figure)

    def test_phase_cutoff_keeps_smallest_nonzero_value_without_extra_edge(self):
        figure, axes = plot_speciation(states_with_phases(), display=["trace", "empty"])
        try:
            trace_x = cast(tuple[float, ...], axes.lines[0].get_xdata())
            trace_y = cast(tuple[float, ...], axes.lines[0].get_ydata())
            empty_x = cast(tuple[float, ...], axes.lines[1].get_xdata())
            empty_y = cast(tuple[float, ...], axes.lines[1].get_ydata())
            self.assertEqual(tuple(trace_x), (1.0, 2.0))
            self.assertEqual(trace_y[0], 1e-14)
            self.assertEqual(trace_y[1], 5e-15)
            self.assertEqual(tuple(empty_x), (1.0, 2.0))
            self.assertTrue(all(math.isnan(value) for value in empty_y))
        finally:
            plt.close(figure)

    def test_phase_cutoff_uses_only_selected_data(self):
        states = states_with_phases()
        figure, axes = plot_speciation(states, display=["solid", "A"])
        try:
            solid = cast(tuple[float, ...], axes.lines[0].get_ydata())
            self.assertEqual(solid[1], 0.01)
            self.assertTrue(math.isnan(solid[2]))
            self.assertEqual(states[2.0].phases["trace"].amount, 5e-15)
        finally:
            plt.close(figure)

    def test_phase_cutoff_with_only_one_positive_amount_keeps_it(self):
        figure, axes = plot_speciation(states_with_phases(), display=["solid"])
        try:
            solid_x = cast(tuple[float, ...], axes.lines[0].get_xdata())
            solid_y = cast(tuple[float, ...], axes.lines[0].get_ydata())
            self.assertEqual(tuple(solid_x), (1.0, 2.0))
            self.assertEqual(solid_y[0], 0.2)
            self.assertTrue(math.isnan(solid_y[1]))
        finally:
            plt.close(figure)

    def test_phase_cutoff_with_no_positive_selected_values_keeps_zeros_hidden(self):
        states = {
            value: EquilibriumState(
                value,
                "pH",
                {"A": 0.0},
                {"solid": PhaseState("absent", 0.0, -1.0)},
            )
            for value in (1.0, 2.0)
        }
        figure, axes = plot_speciation(states, display=["solid", "A"], log_scale=False)
        try:
            solid_x = cast(tuple[float, ...], axes.lines[0].get_xdata())
            solid_y = cast(tuple[float, ...], axes.lines[0].get_ydata())
            self.assertEqual(tuple(solid_x), (1.0, 2.0))
            self.assertTrue(all(math.isnan(value) for value in solid_y))
        finally:
            plt.close(figure)

    def test_plot_always_uses_the_full_quantity_label_on_the_log_axis(self):
        figure, axes = plot_speciation(states_with_phases(), display=["A"])
        try:
            self.assertEqual(len(figure.axes), 1)
            self.assertEqual(
                axes.get_ylabel(),
                "Concentration or phase amount (mol L⁻¹) · log scale",
            )
        finally:
            plt.close(figure)

    def test_plot_phase_amount_cutoff_also_applies_without_log_scale(self):
        figure, axes = plot_speciation(
            states_with_phases(),
            display=["A", "solid"],
            log_scale=False,
        )
        try:
            self.assertEqual(axes.get_yscale(), "linear")
            solid = cast(tuple[float, ...], axes.lines[1].get_ydata())
            self.assertEqual(solid[1], 0.01)
            self.assertTrue(math.isnan(solid[2]))
        finally:
            plt.close(figure)

    def test_plot_phase_amounts_keep_a_single_initial_marker(self):
        states = states_with_phases()
        initial = EquilibriumState(
            1.5,
            "pH",
            {"A": 0.05},
            {
                "solid": PhaseState("present", 0.1, 0.0),
                "trace": PhaseState("present", 1e-14, 0.0),
                "empty": PhaseState("present", 0.1, 0.0),
                "water": PhaseState("excess", None, 0.0),
            },
        )
        figure, axes = plot_speciation(
            states,
            display=["A", "solid"],
            initial_state=initial,
        )
        try:
            markers = [line for line in axes.lines if line.get_linestyle() == "--"]
            self.assertEqual(len(markers), 1)
            legend = only_figure_legend(figure)
            self.assertEqual(
                [text.get_text() for text in legend.get_texts()],
                ["A", "solid"],
            )
        finally:
            plt.close(figure)

    def test_plot_phase_amounts_reject_mixed_result_types(self):
        for coordinate in (0.0, 3.0):
            with self.subTest(coordinate=coordinate):
                results = cast(
                    dict[float, EquilibriumState | dict[str, float]],
                    states_with_phases(),
                )
                results[coordinate] = {"A": 0.1}
                figure, axes = plt.subplots()
                try:
                    with self.assertRaisesRegex(TypeError, "structured"):
                        plot_speciation(
                            results,
                            display=["A", "solid"],
                            ax=axes,
                        )
                finally:
                    plt.close(figure)

    def test_plot_rejects_phase_amounts_without_results(self):
        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(ValueError, "without plotted results"):
                plot_speciation({}, display=["solid"], ax=axes)
        finally:
            plt.close(figure)

    def test_plot_phase_names_require_structured_results(self):
        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(KeyError, "not present"):
                plot_speciation(
                    {7.0: {"A": 0.1}},
                    display=["solid"],
                    ax=axes,
                )
        finally:
            plt.close(figure)

    def test_plot_rejects_missing_and_excess_phases(self):
        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(KeyError, "missing"):
                plot_speciation(
                    states_with_phases(),
                    display=["missing"],
                    ax=axes,
                )
        finally:
            plt.close(figure)

        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(ValueError, "no finite amount"):
                plot_speciation(
                    states_with_phases(),
                    display=["water"],
                    ax=axes,
                )
        finally:
            plt.close(figure)

    def test_plot_rejects_a_configured_species_missing_from_results(self):
        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(KeyError, "missing"):
                plot_speciation({7.0: {"A": 0.1}}, display=["missing"], ax=axes)
        finally:
            plt.close(figure)

    def test_cli_passes_the_configured_display_to_plot(self):
        text = (
            '{"species":{"A":{"charge":0}},'
            '"reactions":[],'
            '"phases":{"P":{"k":0.1,"nu":{"P":-1,"A":1}}},'
            '"initial_amounts":{"P":0.2},'
            '"display":{"log":["A"],"linear":["P"]},'
            '"independent_variable":{"species":"A","grid":[1.0,1.0,1.0]}}'
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(text, encoding="utf-8")
            with (
                patch("pHES.__main__.plot_speciation") as plot,
                patch("pHES.__main__.plt.show"),
            ):
                main([str(path)])
        self.assertEqual(
            plot.call_args.kwargs["display"],
            {"log": ("A",), "linear": ("P",)},
        )


if __name__ == "__main__":
    unittest.main()
