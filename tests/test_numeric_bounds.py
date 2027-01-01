import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable, point_count
from pHES.parser import EquilibriumInput, Phase, Reaction, Species
from pHES.solver import EquilibriumSolver

DEFAULT_VARIABLE = IndependentVariable("H⁺", "pH", (7.0, 7.0, 1.0))


def make_equilibrium(
    species,
    reactions,
    initial_amounts,
    phases=None,
    variable=DEFAULT_VARIABLE,
):
    species = dict(species)
    if variable.species not in species:
        species[variable.species] = Species(
            1 if variable.species == "H⁺" else 0
        )
    # The solver only relies on these attributes; parser tests cover file loading.
    return cast(
        EquilibriumInput,
        SimpleNamespace(
            species=species,
            reactions=reactions,
            phases={} if phases is None else phases,
            initial_amounts=initial_amounts,
            independent_variable=variable,
        ),
    )


class NumericBoundsTests(unittest.TestCase):
    def parse_with(self, replacement):
        text = (
            '{"species":{"A":{"charge":0},'
            '"H⁺":{"charge":1}},'
            '"reactions":{},"phases":{},"initial_amounts":{"A":1.0},'
            '"independent_variable":{"species":"H⁺","grid":[0.0,14.0,1.0]}}'
        ).replace(*replacement)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(text, encoding="utf-8")
            return EquilibriumInput(path)

    def test_sample_limit_is_checked_before_allocating(self):
        with self.assertRaisesRegex(ValueError, "at most 10000 points"):
            self.parse_with(('"grid":[0.0,14.0,1.0]', '"grid":[0.0,14.0,1e-12]'))
        self.assertEqual(point_count(0.0, 9999.0, 1.0), 10_000)
        with self.assertRaisesRegex(ValueError, "at most 10000 points"):
            point_count(0.0, 10_000.0, 1.0)

    def test_nonfinite_inputs_are_rejected(self):
        cases = [
            ('"initial_amounts":{"A":1.0}', '"initial_amounts":{"A":NaN}'),
            ('"initial_amounts":{"A":1.0}', '"initial_amounts":{"A":Infinity}'),
            ('"grid":[0.0,14.0,1.0]', '"grid":[0.0,14.0,NaN]'),
            ('"grid":[0.0,14.0,1.0]', '"grid":[0.0,Infinity,1.0]'),
            ('"reactions":{}', '"reactions":{"K":{"k":NaN,"nu":{"A":1}}}'),
        ]
        for old, new in cases:
            with self.subTest(value=new), self.assertRaisesRegex(ValueError, "finite"):
                self.parse_with((old, new))

    def test_large_and_small_positive_amounts(self):
        for total in (1e50, 1e-50, 1e100, 1e-100):
            with self.subTest(total=total):
                equilibrium = make_equilibrium(
                    {"A": Species(0), "B": Species(0)},
                    {"K": Reaction(1.0, {"A": -1, "B": 1})},
                    {"A": total},
                )
                concentrations = EquilibriumSolver(equilibrium).solve_initial().concentrations
                self.assertTrue(
                    math.isclose(
                        concentrations["A"] + concentrations["B"],
                        total,
                        rel_tol=1e-12,
                    )
                )
                self.assertTrue(
                    math.isclose(concentrations["A"], total / 2, rel_tol=1e-12)
                )

    def test_coupled_extreme_species(self):
        equilibrium = make_equilibrium(
            {"A": Species(0), "B": Species(0)},
            {"K": Reaction(1e-100, {"A": -1, "B": 1})},
            {"A": 1e50},
        )
        concentrations = EquilibriumSolver(equilibrium).solve_initial().concentrations
        self.assertTrue(
            math.isclose(
                concentrations["A"] + concentrations["B"], 1e50, rel_tol=1e-12
            )
        )
        self.assertTrue(
            math.isclose(
                math.log(concentrations["B"]) - math.log(concentrations["A"]),
                math.log(1e-100),
                abs_tol=1e-8,
            )
        )

    def test_finite_phase_extreme_inventory_and_solubility(self):
        phase = Phase(
            1.8e-20,
            {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1},
        )
        species = {
            "Ag+": Species(1),
            "Cl-": Species(-1),
        }
        for total in (1e30, 1e-30):
            with self.subTest(total=total):
                equilibrium = make_equilibrium(
                    species, {}, {"AgCl(s)": total}, {"AgCl(s)": phase}
                )
                state = EquilibriumSolver(equilibrium).solve_initial()
                phase_state = state.phases["AgCl(s)"]
                if total > 1e-10:
                    self.assertEqual(phase_state.status, "present")
                    amount = phase_state.amount
                    assert amount is not None
                    self.assertTrue(
                        math.isclose(
                            state.concentrations["Ag+"] + amount,
                            total,
                            rel_tol=1e-8,
                        )
                    )
                    self.assertAlmostEqual(
                        state.concentrations["Ag+"] * state.concentrations["Cl-"],
                        1.8e-20,
                        delta=1.8e-20 * 1e-8,
                    )
                else:
                    self.assertEqual(phase_state.status, "exhausted")
                    self.assertEqual(phase_state.amount, 0.0)
                    self.assertLess(phase_state.saturation_index, -10.0)
                    self.assertTrue(
                        math.isclose(state.concentrations["Ag+"], total, rel_tol=1e-12)
                    )

    def test_excess_phase_without_finite_inventory_at_extreme_constants(self):
        species = {
            "Ag+": Species(1),
            "Cl-": Species(-1),
        }
        for k in (1e-100, 1.8e-10, 1e100):
            with self.subTest(k=k):
                phase = Phase(k, {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1})
                equilibrium = make_equilibrium(
                    species, {}, {"AgCl(s)": float("inf")}, {"AgCl(s)": phase}
                )
                state = EquilibriumSolver(equilibrium).solve_initial()
                self.assertEqual(state.phases["AgCl(s)"].status, "excess")
                self.assertIsNone(state.phases["AgCl(s)"].amount)
                self.assertTrue(
                    math.isclose(
                        state.concentrations["Ag+"] * state.concentrations["Cl-"],
                        k,
                        rel_tol=1e-8,
                    )
                )


if __name__ == "__main__":
    unittest.main()
