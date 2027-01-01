import contextlib
import io
import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from typing import cast

from pHES.__main__ import main
from pHES.grid import IndependentVariable
from pHES.parser import Adjuster, EquilibriumInput, Phase, Reaction, Species
from pHES.solver import EquilibriumSolver

DEFAULT_VARIABLE = IndependentVariable("H⁺", "pH", (7.0, 7.0, 1.0))


def model(
    species,
    reactions=None,
    phases=None,
    initial_amounts=None,
    variable=DEFAULT_VARIABLE,
    adjusters=None,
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
            reactions={} if reactions is None else reactions,
            phases={} if phases is None else phases,
            initial_amounts={} if initial_amounts is None else initial_amounts,
            independent_variable=variable,
            adjusters={} if adjusters is None else adjusters,
        ),
    )


class SolverInputTests(unittest.TestCase):
    def test_inert_species_is_determined_by_its_initial_amount(self):
        equilibrium = model({"A": Species(0)}, initial_amounts={"A": 0.1})
        state = EquilibriumSolver(equilibrium).solve_initial()
        self.assertAlmostEqual(state.concentrations["A"], 0.1, places=10)
        self.assertEqual(state.phases, {})
        self.assertIsNone(state.adjuster)
        self.assertEqual(state.dose, 0.0)

    def test_species_with_no_source_goes_to_the_numerical_zero_limit(self):
        equilibrium = model(
            {"A": Species(0), "B": Species(0)},
            initial_amounts={"A": 0.0},
        )
        concentrations = EquilibriumSolver(equilibrium).solve_initial().concentrations
        self.assertLess(concentrations["A"], 1e-100)
        self.assertLess(concentrations["B"], 1e-100)

    def test_unconnected_species_are_independent_pools(self):
        equilibrium = model(
            {"A": Species(0), "B": Species(0)},
            initial_amounts={"A": 0.1},
        )
        concentrations = EquilibriumSolver(equilibrium).solve_initial().concentrations
        self.assertAlmostEqual(concentrations["A"], 0.1, places=10)
        self.assertLess(concentrations["B"], 1e-100)

    def test_homogeneous_reaction_defines_the_conserved_total(self):
        equilibrium = model(
            {"A": Species(0), "B": Species(0)},
            {"K": Reaction(1.0, {"A": -1, "B": 1})},
            initial_amounts={"A": 0.1},
        )
        concentrations = EquilibriumSolver(equilibrium).solve_initial().concentrations
        self.assertAlmostEqual(concentrations["A"], 0.05, places=10)
        self.assertAlmostEqual(concentrations["B"], 0.05, places=10)

    def test_reaction_cannot_reference_a_pure_phase(self):
        equilibrium = model(
            {"A": Species(0)},
            {"K": Reaction(1.0, {"P": -1, "A": 1})},
            {"P": Phase(1.0, {"P": -1, "A": 1})},
            {"P": 0.1},
        )
        with self.assertRaisesRegex(ValueError, "involves pure phases: P"):
            EquilibriumSolver(equilibrium)

    def test_phase_formula_is_inferred_from_its_dissolution_reaction(self):
        equilibrium = model(
            {"Ag+": Species(1), "Cl-": Species(-1)},
            phases={
                "AgCl(s)": Phase(
                    1e-10,
                    {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1},
                )
            },
            initial_amounts={"AgCl(s)": 0.1},
        )
        state = EquilibriumSolver(equilibrium).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "present")
        self.assertAlmostEqual(state.concentrations["Ag+"], 1e-5, places=12)
        self.assertAlmostEqual(state.concentrations["Cl-"], 1e-5, places=12)
        amount = phase.amount
        assert amount is not None
        self.assertTrue(math.isclose(amount, 0.1 - 1e-5, rel_tol=1e-12))

    def test_phase_needs_minus_one_dissolution_coefficient(self):
        equilibrium = model(
            {"A": Species(0)},
            phases={"P": Phase(1.0, {"P": -2, "A": 2})},
            initial_amounts={"P": 0.1},
        )
        with self.assertRaisesRegex(ValueError, "coefficient -1"):
            EquilibriumSolver(equilibrium)

    def test_phase_needs_an_aqueous_participant(self):
        equilibrium = model(
            {},
            phases={"P": Phase(1.0, {"P": -1})},
            initial_amounts={"P": 0.1},
        )
        with self.assertRaisesRegex(ValueError, "at least one aqueous species"):
            EquilibriumSolver(equilibrium)

    def test_adjuster_can_make_the_independent_species_enter_mass_action(self):
        equilibrium = model(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "HA": Species(0),
                "A-": Species(-1),
                "Cl-": Species(-1),
            },
            {"Ka": Reaction(1e-5, {"HA": -1, "H⁺": 1, "A-": 1})},
            {
                "water": Phase(
                    1e-14, {"water": -1, "H⁺": 1, "OH⁻": 1}
                )
            },
            {"HA": 0.1, "water": float("inf")},
            adjusters={
                "decrease": Adjuster("HCl", {"H⁺": 1, "Cl-": 1}),
            },
        )
        state = EquilibriumSolver(equilibrium).solve_at(2.0)
        self.assertEqual(state.adjuster, "HCl")
        self.assertGreater(state.dose, 0.0)
        self.assertAlmostEqual(state.concentrations["H⁺"], 1e-2, places=15)
        self.assertTrue(
            math.isclose(
                state.concentrations["A-"], 0.1 * 1e-5 / (1e-5 + 1e-2), rel_tol=1e-9
            )
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["HA"], 0.1 * 1e-2 / (1e-5 + 1e-2), rel_tol=1e-9
            )
        )

    def test_water_phase_is_not_required_to_determine_hydroxide(self):
        equilibrium = model(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "HA": Species(0),
                "A-": Species(-1),
            },
            {"Ka": Reaction(1e-5, {"HA": -1, "H⁺": 1, "A-": 1})},
            initial_amounts={"HA": 0.1},
        )
        state = EquilibriumSolver(equilibrium).solve_initial()
        self.assertLess(state.concentrations["OH⁻"], 1e-100)
        self.assertTrue(
            math.isclose(
                state.concentrations["HA"] + state.concentrations["A-"],
                0.1,
                rel_tol=1e-9,
            )
        )

    def test_incompatible_enforced_equilibria_are_not_accepted(self):
        equilibrium = model(
            {"A": Species(0)},
            phases={
                "P": Phase(1.0, {"P": -1, "A": 1}),
                "Q": Phase(2.0, {"Q": -1, "A": 1}),
            },
            initial_amounts={"P": float("inf"), "Q": float("inf")},
        )
        with self.assertRaisesRegex(RuntimeError, "No feasible constrained equilibrium"):
            EquilibriumSolver(equilibrium).solve_initial()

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

    def test_cli_reports_unneutral_input_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unneutral.json5"
            path.write_text(
                '{"species":{"H⁺":{"charge":1},"A⁻":{"charge":-1}},'
                '"reactions":{},"phases":{},'
                '"initial_amounts":{"H⁺":0.1,"A⁻":0.0},'
                '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}',
                encoding="utf-8",
            )
            self.assert_cli_error(path, "not electrically neutral")

    def test_cli_reports_solver_error_without_traceback(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "infeasible.json5"
            path.write_text(
                '{"species":{"A":{"charge":0}},'
                '"reactions":{},'
                '"phases":{"P":{"k":1.0,"nu":{"P":-1,"A":1}},'
                '"Q":{"k":2.0,"nu":{"Q":-1,"A":1}}},'
                '"initial_amounts":{"P":"inf","Q":"inf"},'
                '"independent_variable":{"species":"A","grid":[7.0,7.0,1.0]}}',
                encoding="utf-8",
            )
            self.assert_cli_error(path, "No feasible constrained equilibrium")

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
