import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from pHES.parser import EquilibriumInput, Reaction, Species, ph_point_count
from pHES.solver import EquilibriumSolver


def make_equilibrium(species, reactions, total):
    return SimpleNamespace(
        species=species,
        reactions=reactions,
        totals={"A": total},
        kw=1e-14,
        ph=(7.0, 7.0, 1.0),
    )


class NumericBoundsTests(unittest.TestCase):
    def parse_with(self, replacement):
        text = (
            '{"species":{"A":{"charge":0,"components":{"A":1}}},'
            '"reactions":{},"totals":{"A":1.0},"Kw":1e-14,'
            '"pH":[0.0,14.0,1.0]}'
        ).replace(*replacement)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(text, encoding="utf-8")
            return EquilibriumInput(path)

    def test_sample_limit_is_checked_before_allocating(self):
        with self.assertRaisesRegex(ValueError, "at most 10000 points"):
            self.parse_with(('"pH":[0.0,14.0,1.0]', '"pH":[0.0,14.0,1e-12]'))
        self.assertEqual(ph_point_count(0.0, 9999.0, 1.0), 10_000)
        with self.assertRaisesRegex(ValueError, "at most 10000 points"):
            ph_point_count(0.0, 10_000.0, 1.0)

    def test_nonfinite_inputs_are_rejected(self):
        cases = [
            ('"Kw":1e-14', '"Kw":NaN'),
            ('"Kw":1e-14', '"Kw":Infinity'),
            ('"totals":{"A":1.0}', '"totals":{"A":NaN}'),
            ('"pH":[0.0,14.0,1.0]', '"pH":[0.0,14.0,NaN]'),
            ('"pH":[0.0,14.0,1.0]', '"pH":[0.0,Infinity,1.0]'),
            ('"reactions":{}', '"reactions":{"K":{"k":NaN,"nu":{}}}'),
        ]
        for old, new in cases:
            with self.subTest(value=new), self.assertRaisesRegex(ValueError, "finite"):
                self.parse_with((old, new))

    def test_large_and_small_positive_totals(self):
        for total in (1e50, 1e-50):
            with self.subTest(total=total):
                equilibrium = make_equilibrium(
                    {"A": Species(0, {"A": 1}), "B": Species(0, {"A": 1})},
                    {"K": Reaction(1.0, {"A": -1, "B": 1})},
                    total,
                )
                concentrations = EquilibriumSolver(equilibrium).solve_at(7.0)
                self.assertTrue(
                    math.isclose(sum(concentrations.values()), total, rel_tol=1e-8)
                )
                self.assertTrue(
                    math.isclose(concentrations["A"], total / 2, rel_tol=1e-8)
                )

    def test_coupled_extreme_species(self):
        equilibrium = make_equilibrium(
            {"A": Species(0, {"A": 1}), "B": Species(0, {"A": 1})},
            {"K": Reaction(1e-100, {"A": -1, "B": 1})},
            1e50,
        )
        concentrations = EquilibriumSolver(equilibrium).solve_at(7.0)
        self.assertTrue(math.isclose(sum(concentrations.values()), 1e50, rel_tol=1e-8))
        self.assertTrue(
            math.isclose(
                math.log(concentrations["B"]) - math.log(concentrations["A"]),
                math.log(1e-100),
                abs_tol=1e-8,
            )
        )


if __name__ == "__main__":
    unittest.main()
