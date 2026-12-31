import contextlib
import io
import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from pHES.__main__ import main
from pHES.parser import Reaction, Species
from pHES.solver import EquilibriumSolver


def model(species, reactions, totals):
    return SimpleNamespace(
        species=species,
        reactions=reactions,
        totals=totals,
        kw=1e-14,
        ph=(7.0, 7.0, 1.0),
    )


class SolverInputTests(unittest.TestCase):
    def test_zero_total_returns_exact_zero(self):
        equilibrium = model({"A": Species(0, {"A": 1})}, {}, {"A": 0.0})
        solver = EquilibriumSolver(equilibrium)
        self.assertEqual(solver.solve_at(7.0), {"A": 0.0})
        self.assertEqual(solver.solve(), {7.0: {"A": 0.0}})

    def test_zero_total_with_independent_positive_component(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1}), "B": Species(0, {"B": 1})},
            {"K": Reaction(5e6, {"H+": -1, "B": 1})},
            {"A": 0.0, "B": 0.5},
        )
        self.assertEqual(
            EquilibriumSolver(equilibrium).solve_at(7.0), {"A": 0.0, "B": 0.5}
        )

    def test_zero_total_in_positive_equilibrium_is_rejected(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1}), "B": Species(0, {"A": 1})},
            {"K": Reaction(1.0, {"A": -1, "B": 1})},
            {"A": 0.0},
        )
        with self.assertRaisesRegex(ValueError, "zero-total species"):
            EquilibriumSolver(equilibrium)

    def test_species_without_reaction_is_rejected(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1}), "B": Species(0, {})},
            {}, {"A": 0.1},
        )
        with self.assertRaisesRegex(
            ValueError, "without reaction constraints: A, B"
        ):
            EquilibriumSolver(equilibrium)

    def test_species_with_mass_balance_but_no_reaction_is_rejected(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1}), "B": Species(0, {"A": 1})},
            {"K": Reaction(1.0, {"H+": -1, "A": 1})},
            {"A": 0.1},
        )
        with self.assertRaisesRegex(ValueError, "without reaction constraints: B"):
            EquilibriumSolver(equilibrium)

    def test_component_without_mass_balance_is_rejected(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1})},
            {"K": Reaction(1.0, {"H+": -1, "A": 1})},
            {"A": 0.1, "B": 0.0},
        )
        with self.assertRaisesRegex(ValueError, "without species in mass balance: B"):
            EquilibriumSolver(equilibrium)

    def test_fixed_ion_does_not_supply_mass_balance(self):
        equilibrium = model(
            {"H+": Species(1, {"B": 1}), "A": Species(0, {"A": 1})},
            {"K": Reaction(1e6, {"H+": -1, "A": 1})},
            {"A": 0.1, "B": 0.1},
        )
        with self.assertRaisesRegex(ValueError, "without species in mass balance: B"):
            EquilibriumSolver(equilibrium)

    def test_fixed_ions_need_no_explicit_reaction(self):
        equilibrium = model(
            {
                "H+": Species(1, {}),
                "OH-": Species(-1, {}),
                "A": Species(0, {"A": 1}),
            },
            {"K": Reaction(1e6, {"H+": -1, "A": 1})},
            {"A": 0.1},
        )
        self.assertAlmostEqual(EquilibriumSolver(equilibrium).solve_at(7.0)["A"], 0.1)

    def test_reaction_constrained_species_is_allowed(self):
        equilibrium = model(
            {"A": Species(0, {"A": 1}), "B": Species(0, {})},
            {"K": Reaction(2.0, {"A": -1, "B": 1})},
            {"A": 0.1},
        )
        concentrations = EquilibriumSolver(equilibrium).solve_at(7.0)
        self.assertTrue(math.isclose(concentrations["B"], 0.2, rel_tol=1e-8))

    def test_cli_reports_missing_file_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "missing.json5"
            self.assert_cli_error(path, "missing.json5")

    def test_cli_reports_invalid_root_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json5"
            path.write_text("[]", encoding="utf-8")
            self.assert_cli_error(path, "input root")

    def test_cli_reports_invalid_json_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.json5"
            path.write_text("{", encoding="utf-8")
            self.assert_cli_error(path, "bad.json5")

    def test_cli_reports_solver_error_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unconstrained.json5"
            path.write_text(
                '{"species":{"A":{"charge":0,"components":{"A":1}},'
                '"B":{"charge":0,"components":{}}},"reactions":{},'
                '"totals":{"A":0.1},"Kw":1e-14,"pH":[7.0,7.0,1.0]}',
                encoding="utf-8",
            )
            self.assert_cli_error(path, "without reaction constraints: A, B")

    def assert_cli_error(self, path, message):
        stderr = io.StringIO()
        with (
            contextlib.redirect_stderr(stderr),
            self.assertRaises(SystemExit) as exit_info,
        ):
            main([str(path)])
        self.assertEqual(exit_info.exception.code, 2)
        self.assertIn(message, stderr.getvalue())
        self.assertNotIn("Traceback", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
