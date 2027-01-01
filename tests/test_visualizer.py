import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import SubFigure

from pHES.__main__ import main
from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation
from tests.fixtures import EXAMPLES_DIRECTORY

H2A_EXAMPLE = EXAMPLES_DIRECTORY / "H2A.json5"
H2A_POH_EXAMPLE = EXAMPLES_DIRECTORY / "H2A_pOH.json5"


class VisualizerTests(unittest.TestCase):
    def test_plot_uses_aqueous_concentrations_from_structured_states(self):
        states = EquilibriumSolver(EquilibriumInput(H2A_EXAMPLE)).solve()
        figure, axes = plot_speciation(states, log_scale=False)
        self.assertEqual(len(axes.lines), len(next(iter(states.values())).concentrations))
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
        figure, axes = plot_speciation(states, species=("HA⁻", "H₂A"))
        self.assertEqual(
            [line.get_label() for line in axes.lines], ["HA⁻", "H₂A"]
        )
        plt.close(figure)

    def test_plot_filters_plain_concentration_mappings(self):
        results = {7.0: {"A": 0.1, "B": 0.2}}
        figure, axes = plot_speciation(results, species=["B"])
        self.assertEqual([line.get_label() for line in axes.lines], ["B"])
        plt.close(figure)

    def test_plot_rejects_a_configured_species_missing_from_results(self):
        figure, axes = plt.subplots()
        try:
            with self.assertRaisesRegex(KeyError, "missing"):
                plot_speciation({7.0: {"A": 0.1}}, species=["missing"], ax=axes)
        finally:
            plt.close(figure)

    def test_cli_passes_the_configured_display_species_to_plot(self):
        text = (
            '{"species":{"A":{"charge":0},'
            '"H⁺":{"charge":1}},"reactions":{},'
            '"phases":{},"initial_amounts":{"A":0.1},'
            '"display_species":["A"],'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(text, encoding="utf-8")
            with (
                patch("pHES.__main__.plot_speciation") as plot,
                patch("pHES.__main__.plt.show"),
            ):
                main([str(path)])
        self.assertEqual(plot.call_args.kwargs["species"], ("A",))


if __name__ == "__main__":
    unittest.main()
