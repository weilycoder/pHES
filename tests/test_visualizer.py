import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation

EXAMPLE = "examples/H2A.json5"


class VisualizerTests(unittest.TestCase):
    def test_plot_uses_aqueous_concentrations_from_structured_states(self):
        states = EquilibriumSolver(EquilibriumInput(EXAMPLE)).solve()
        figure, axes = plot_speciation(states, log_scale=False)
        self.assertEqual(len(axes.lines), len(next(iter(states.values())).concentrations))
        labels = [line.get_label() for line in axes.lines]
        self.assertIn("H+", labels)
        self.assertIn("OH-", labels)
        self.assertIn("H2A", labels)
        plt.close(figure)

    def test_plot_still_accepts_plain_concentration_mappings(self):
        results = {7.0: {"A": 0.1}}
        figure, axes = plot_speciation(results)
        self.assertEqual([line.get_label() for line in axes.lines], ["A"])
        self.assertEqual(axes.get_xlabel(), "Independent variable")
        plt.close(figure)

    def test_plot_uses_the_independent_variable_label(self):
        states = EquilibriumSolver(
            EquilibriumInput("examples/H2A_pOH.json5")
        ).solve()
        figure, axes = plot_speciation(states)
        self.assertEqual(axes.get_xlabel(), "pOH")
        plt.close(figure)

    def test_explicit_xlabel_overrides_inferred_label(self):
        results = {7.0: {"A": 0.1}}
        figure, axes = plot_speciation(results, xlabel="pOH")
        self.assertEqual(axes.get_xlabel(), "pOH")
        plt.close(figure)


if __name__ == "__main__":
    unittest.main()
