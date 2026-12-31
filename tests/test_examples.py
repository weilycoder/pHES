import math
import unittest

from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver


class ExampleTests(unittest.TestCase):
    def test_water_acid_example(self):
        state = EquilibriumSolver(EquilibriumInput("examples/H2A.json5")).solve_at(7.0)
        self.assertEqual(state.phases["water"].status, "excess")
        self.assertAlmostEqual(state.concentrations["H+"], 1e-7, places=15)
        self.assertAlmostEqual(state.concentrations["OH-"], 1e-7, places=15)
        self.assertTrue(
            math.isclose(
                sum(
                    state.concentrations[name]
                    for name in ("H2A", "HA-", "A2-")
                ),
                0.1,
                rel_tol=1e-10,
            )
        )

    def test_finite_calcium_carbonate_example_changes_with_ph(self):
        states = EquilibriumSolver(
            EquilibriumInput("examples/CaCO3.json5")
        ).solve()
        low_ph = states[4.0]
        high_ph = states[10.0]

        self.assertEqual(low_ph.phases["CaCO3(s)"].status, "exhausted")
        self.assertEqual(low_ph.phases["CaCO3(s)"].amount, 0.0)
        self.assertLess(low_ph.phases["CaCO3(s)"].saturation_index, -1.0)
        self.assertAlmostEqual(low_ph.concentrations["Ca2+"], 0.01, places=10)

        solid = high_ph.phases["CaCO3(s)"]
        self.assertEqual(solid.status, "present")
        self.assertGreater(solid.amount, 0.0)
        self.assertAlmostEqual(solid.saturation_index, 0.0, places=8)
        self.assertLess(high_ph.concentrations["Ca2+"], 0.01 / 10)
        self.assertTrue(
            math.isclose(
                high_ph.concentrations["Ca2+"] + solid.amount,
                0.01,
                rel_tol=1e-9,
            )
        )
        for state in (low_ph, high_ph):
            total_carbon = sum(
                state.concentrations[name]
                for name in ("H2CO3", "HCO3-", "CO3^2-")
            )
            self.assertTrue(
                math.isclose(
                    total_carbon + state.phases["CaCO3(s)"].amount,
                    0.01,
                    rel_tol=1e-9,
                )
            )
            self.assertEqual(state.phases["water"].status, "excess")


if __name__ == "__main__":
    unittest.main()
