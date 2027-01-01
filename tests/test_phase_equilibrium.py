import math
import unittest
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable
from pHES.parser import Adjuster, EquilibriumInput, Phase, Species
from pHES.solver import EquilibriumSolver, PhaseState

KSP_AGCL = 1.8e-10
DEFAULT_VARIABLE = IndependentVariable("H⁺", "pH", (7.0, 7.0, 1.0))


def equilibrium(
    species,
    initial_amounts,
    phases=None,
    reactions=None,
    variable=DEFAULT_VARIABLE,
    adjusters=None,
):
    species = dict(species)
    if variable.species not in species:
        species[variable.species] = Species(1 if variable.species == "H⁺" else 0)
    # The solver only relies on these attributes; parser tests cover file loading.
    return cast(
        EquilibriumInput,
        SimpleNamespace(
            species=species,
            reactions={} if reactions is None else reactions,
            phases={} if phases is None else phases,
            initial_amounts=initial_amounts,
            independent_variable=variable,
            adjusters={} if adjusters is None else adjusters,
        ),
    )


def finite_amount(phase: PhaseState) -> float:
    if phase.amount is None:
        raise AssertionError("Expected a finite phase amount")
    return phase.amount


def silver_chloride_species():
    return {
        "Ag+": Species(1),
        "Cl-": Species(-1),
    }


def silver_chloride_phase(k=KSP_AGCL):
    return Phase(
        k,
        {"AgCl(s)": -1, "Ag+": 1, "Cl-": 1},
    )


class FinitePhaseTests(unittest.TestCase):
    def test_insufficient_solid_fully_dissolves_and_equality_disappears(self):
        total = 1e-6
        model = equilibrium(
            silver_chloride_species(),
            {"AgCl(s)": total},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "exhausted")
        self.assertEqual(phase.amount, 0.0)
        self.assertLess(phase.saturation_index, -5.0)
        self.assertTrue(math.isclose(state.concentrations["Ag+"], total, rel_tol=1e-12))
        self.assertTrue(math.isclose(state.concentrations["Cl-"], total, rel_tol=1e-12))

    def test_saturated_solid_remains_with_the_balance_determined_residue(self):
        total = 0.01
        model = equilibrium(
            silver_chloride_species(),
            {"AgCl(s)": total},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "present")
        self.assertGreater(finite_amount(phase), 0.0)
        self.assertAlmostEqual(phase.saturation_index, 0.0, places=8)
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"] + finite_amount(phase),
                total,
                rel_tol=1e-10,
            )
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"] * state.concentrations["Cl-"],
                KSP_AGCL,
                rel_tol=1e-9,
            )
        )

    def test_zero_initial_solid_can_precipitate(self):
        model = equilibrium(
            {"Ag+": Species(1), "Cl-": Species(-1), "Na+": Species(1)},
            {"Ag+": 0.01, "Cl-": 0.02, "Na+": 0.01, "AgCl(s)": 0.0},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "present")
        self.assertGreater(finite_amount(phase), 0.0)
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"] + finite_amount(phase),
                0.01,
                rel_tol=1e-9,
            )
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["Cl-"] + finite_amount(phase),
                0.02,
                rel_tol=1e-9,
            )
        )

    def test_finite_residue_can_exceed_the_initial_solid_amount(self):
        model = equilibrium(
            silver_chloride_species(),
            {"Ag+": 0.02, "Cl-": 0.02, "AgCl(s)": 0.001},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "present")
        self.assertGreater(finite_amount(phase), 0.001)
        self.assertAlmostEqual(phase.saturation_index, 0.0, places=8)

    def test_exact_dissolution_boundary_has_zero_residue_and_zero_saturation_index(
        self,
    ):
        total = math.sqrt(KSP_AGCL)
        model = equilibrium(
            silver_chloride_species(),
            {"AgCl(s)": total},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "exhausted")
        self.assertEqual(phase.amount, 0.0)
        self.assertAlmostEqual(phase.saturation_index, 0.0, places=8)

    def test_finite_phase_with_zero_inventory_and_no_source_is_absent(self):
        model = equilibrium(
            silver_chloride_species(),
            {"AgCl(s)": 0.0},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "absent")
        self.assertEqual(phase.amount, 0.0)
        self.assertLess(phase.saturation_index, -100.0)
        self.assertLess(state.concentrations["Ag+"], 1e-100)
        self.assertLess(state.concentrations["Cl-"], 1e-100)


class ExcessPhaseTests(unittest.TestCase):
    def test_excess_phase_supplies_material_without_a_finite_inventory(self):
        model = equilibrium(
            silver_chloride_species(),
            {"AgCl(s)": float("inf")},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "excess")
        self.assertIsNone(phase.amount)
        self.assertAlmostEqual(phase.saturation_index, 0.0, places=8)
        self.assertAlmostEqual(
            state.concentrations["Ag+"], math.sqrt(KSP_AGCL), places=12
        )
        self.assertAlmostEqual(
            state.concentrations["Cl-"], math.sqrt(KSP_AGCL), places=12
        )

    def test_excess_phase_common_ion_is_not_exhausted(self):
        model = equilibrium(
            {"Ag+": Species(1), "Cl-": Species(-1), "X-": Species(-1)},
            {"AgCl(s)": float("inf"), "Ag+": 0.01, "X-": 0.01},
            {"AgCl(s)": silver_chloride_phase()},
        )
        state = EquilibriumSolver(model).solve_initial()
        phase = state.phases["AgCl(s)"]
        self.assertEqual(phase.status, "excess")
        self.assertAlmostEqual(
            state.concentrations["Ag+"] - state.concentrations["Cl-"],
            0.01,
            places=10,
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"] * state.concentrations["Cl-"],
                KSP_AGCL,
                rel_tol=1e-8,
            )
        )

    def test_excess_phase_ignores_totals_added_along_its_own_direction(self):
        results = []
        for extra in (0.0, 0.005):
            model = equilibrium(
                {"Ag+": Species(1), "Cl-": Species(-1), "X-": Species(-1)},
                {
                    "AgCl(s)": float("inf"),
                    "Ag+": 0.01 + extra,
                    "Cl-": extra,
                    "X-": 0.01,
                },
                {"AgCl(s)": silver_chloride_phase()},
            )
            state = EquilibriumSolver(model).solve_initial()
            results.append(state.concentrations)
        for name in ("Ag+", "Cl-"):
            self.assertTrue(
                math.isclose(results[0][name], results[1][name], rel_tol=1e-10)
            )


class CoupledPhaseTests(unittest.TestCase):
    def test_adjuster_driven_exhaustion_and_reactivation(self):
        model = equilibrium(
            {
                "H⁺": Species(1),
                "OH⁻": Species(-1),
                "Mg2+": Species(2),
                "Cl-": Species(-1),
                "Na+": Species(1),
            },
            {
                "water": float("inf"),
                "Mg(OH)2(s)": 0.01,
            },
            {
                "water": Phase(
                    1e-14,
                    {"water": -1, "H⁺": 1, "OH⁻": 1},
                ),
                "Mg(OH)2(s)": Phase(
                    1e-11,
                    {"Mg(OH)2(s)": -1, "Mg2+": 1, "OH⁻": 2},
                ),
            },
            variable=IndependentVariable("H⁺", "pH", (8.0, 12.0, 0.5)),
            adjusters={
                "decrease": Adjuster("HCl", {"H⁺": 1, "Cl-": 1}),
                "increase": Adjuster("NaOH", {"Na+": 1, "OH⁻": 1}),
            },
        )
        states = EquilibriumSolver(model).solve()
        for ph in (8.0, 8.5, 9.0):
            phase = states[ph].phases["Mg(OH)2(s)"]
            self.assertEqual(phase.status, "exhausted")
            self.assertEqual(phase.amount, 0.0)
            self.assertLess(phase.saturation_index, -1.0)
            self.assertAlmostEqual(states[ph].concentrations["Mg2+"], 0.01, places=9)
            self.assertTrue(
                math.isclose(
                    states[ph].concentrations["OH⁻"],
                    1e-14 / (10.0**-ph),
                    rel_tol=1e-9,
                )
            )
        for ph in (10.0, 10.5, 11.0, 11.5, 12.0):
            phase = states[ph].phases["Mg(OH)2(s)"]
            self.assertEqual(phase.status, "present")
            self.assertGreater(finite_amount(phase), 0.0)
            self.assertAlmostEqual(phase.saturation_index, 0.0, places=8)
            self.assertTrue(
                math.isclose(
                    states[ph].concentrations["Mg2+"] + finite_amount(phase),
                    0.01,
                    rel_tol=1e-9,
                )
            )
            self.assertEqual(states[ph].phases["water"].status, "excess")
            self.assertTrue(
                math.isclose(
                    states[ph].concentrations["H⁺"] * states[ph].concentrations["OH⁻"],
                    1e-14,
                    rel_tol=1e-8,
                )
            )

    def test_two_finite_phases_share_a_metal(self):
        model = equilibrium(
            {
                "Ag+": Species(1),
                "Cl-": Species(-1),
                "Br-": Species(-1),
            },
            {
                "Ag+": 0.03,
                "Cl-": 0.01,
                "Br-": 0.02,
                "AgCl(s)": 0.0,
                "AgBr(s)": 0.0,
            },
            {
                "AgCl(s)": silver_chloride_phase(),
                "AgBr(s)": Phase(
                    5e-13,
                    {"AgBr(s)": -1, "Ag+": 1, "Br-": 1},
                ),
            },
        )
        state = EquilibriumSolver(model).solve_initial()
        for name in ("AgCl(s)", "AgBr(s)"):
            self.assertEqual(state.phases[name].status, "present")
            self.assertAlmostEqual(state.phases[name].saturation_index, 0.0, places=8)
        self.assertTrue(
            math.isclose(
                state.concentrations["Ag+"]
                + finite_amount(state.phases["AgCl(s)"])
                + finite_amount(state.phases["AgBr(s)"]),
                0.03,
                rel_tol=1e-9,
            )
        )
        for component, solid in (("Cl-", "AgCl(s)"), ("Br-", "AgBr(s)")):
            self.assertTrue(
                math.isclose(
                    state.concentrations[component]
                    + finite_amount(state.phases[solid]),
                    model.initial_amounts[component],
                    rel_tol=1e-9,
                )
            )

    def test_initially_empty_phases_that_are_undersaturated_stay_absent(self):
        model = equilibrium(
            {
                "Ag+": Species(1),
                "Cl-": Species(-1),
                "Br-": Species(-1),
                "Na+": Species(1),
            },
            {
                "Ag+": 0.01,
                "Cl-": 0.01,
                "Br-": 1e-9,
                "Na+": 1e-9,
                "AgCl(s)": 0.0,
                "AgBr(s)": 0.0,
            },
            {
                "AgCl(s)": silver_chloride_phase(),
                "AgBr(s)": Phase(
                    5e-13,
                    {"AgBr(s)": -1, "Ag+": 1, "Br-": 1},
                ),
            },
        )
        state = EquilibriumSolver(model).solve_initial()
        self.assertEqual(state.phases["AgCl(s)"].status, "present")
        self.assertEqual(state.phases["AgBr(s)"].status, "absent")
        self.assertLess(state.phases["AgBr(s)"].saturation_index, -1.0)


if __name__ == "__main__":
    unittest.main()
