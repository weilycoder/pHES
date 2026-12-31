import tempfile
import unittest
from pathlib import Path

from pHES.parser import EquilibriumInput, Phase, Species
from pHES.solver import EquilibriumSolver

WATER_PHASE = (
    '"water":{"k":1e-14,"components":{},"nu":{"water":-1,"H+":1,"OH-":1}}'
)


def base_input(*, phases='{}', amounts='{"A":0.1}'):
    return (
        '{"species":{"A":{"charge":0,"components":{"A":1}}},'
        '"reactions":{},'
        f'"phases":{phases},"initial_amounts":{amounts},'
        '"pH":[7.0,7.0,1.0]}'
    )


class ParserTests(unittest.TestCase):
    def parse(self, text):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json5"
            path.write_text(text, encoding="utf-8")
            return EquilibriumInput(path)

    def test_old_totals_and_kw_are_rejected_with_migration_message(self):
        for old in ('"totals":{"A":0.1},"Kw":1e-14', '"totals":{"A":0.1}', '"Kw":1e-14'):
            with self.subTest(old=old):
                text = (
                    '{"species":{"A":{"charge":0,"components":{"A":1}}},'
                    '"reactions":{},'
                    + old
                    + ',"pH":[7.0,7.0,1.0]}'
                )
                with self.assertRaisesRegex(ValueError, "no longer supported"):
                    self.parse(text)

    def test_initial_amounts_use_the_species_and_phase_namespace(self):
        equilibrium = self.parse(base_input())
        self.assertEqual(equilibrium.initial_amounts, {"A": 0.1})

    def test_all_phases_need_an_explicit_initial_amount(self):
        text = base_input(
            phases='{"P":{"k":2.0,"components":{"A":1},"nu":{"P":-1,"A":1}}}'
        )
        with self.assertRaisesRegex(ValueError, "Missing initial amounts for phases: P"):
            self.parse(text)

    def test_initial_amount_must_reference_a_declared_entry(self):
        with self.assertRaisesRegex(ValueError, "unknown species or phase"):
            self.parse(base_input(amounts='{"A":0.1,"missing":0.2}'))

    def test_initial_amount_type_is_strict(self):
        with self.assertRaises(TypeError):
            self.parse(base_input(amounts='{"A":1}'))
        with self.assertRaisesRegex(ValueError, "finite and non-negative"):
            self.parse(base_input(amounts='{"A":-0.1}'))

    def test_inf_string_is_only_allowed_on_a_phase(self):
        with self.assertRaisesRegex(ValueError, "Only a pure phase"):
            self.parse(base_input(amounts='{"A":"inf"}'))
        with self.assertRaisesRegex(ValueError, "finite float"):
            self.parse(base_input(amounts='{"A":"infinite"}'))
        with self.assertRaisesRegex(ValueError, "finite and non-negative"):
            self.parse(base_input(amounts='{"A":Infinity}'))

    def test_component_free_species_cannot_have_an_initial_amount(self):
        text = (
            '{"species":{"H+":{"charge":1,"components":{}}},'
            '"reactions":{},"phases":{},"initial_amounts":{"H+":0.0},'
            '"pH":[7.0,7.0,1.0]}'
        )
        with self.assertRaisesRegex(ValueError, "Species without components"):
            self.parse(text)

    def test_solvent_must_be_infinite_and_unique(self):
        with self.assertRaisesRegex(ValueError, "must have infinite initial amount"):
            self.parse(base_input(phases=f"{{{WATER_PHASE}}}", amounts='{"A":0.1,"water":1.0}'))
        with self.assertRaisesRegex(ValueError, "At most one solvent phase"):
            self.parse(
                base_input(
                    phases=(
                        f"{{{WATER_PHASE},"
                        '"other":{"k":1e-12,"components":{},"nu":{"other":-1,"H+":1,"OH-":1}}}'
                    ),
                    amounts='{"A":0.1,"water":"inf","other":"inf"}',
                )
            )

    def test_water_phase_requires_declared_ions(self):
        text = base_input(phases=f"{{{WATER_PHASE}}}", amounts='{"A":0.1,"water":"inf"}')
        with self.assertRaisesRegex(ValueError, "references unknown species: H\\+, OH-"):
            EquilibriumSolver(self.parse(text))

    def test_water_phase_replaces_kw_parameter(self):
        text = (
            '{"species":{"H+":{"charge":1,"components":{}},'
            '"OH-":{"charge":-1,"components":{}},'
            '"HA":{"charge":0,"components":{"A":1}},'
            '"A-":{"charge":-1,"components":{"A":1}}},'
            '"reactions":{"Ka":{"k":1e-5,"nu":{"HA":-1,"H+":1,"A-":1}}},'
            f'"phases":{{{WATER_PHASE}}},'
            '"initial_amounts":{"HA":0.1,"water":"inf"},"pH":[7.0,7.0,1.0]}'
        )
        state = EquilibriumSolver(self.parse(text)).solve_at(7.0)
        self.assertAlmostEqual(state.concentrations["OH-"], 1e-7, places=15)
        self.assertEqual(state.phases["water"].status, "excess")

    def test_phase_definitions_are_strictly_typed_and_non_negative(self):
        with self.assertRaises(TypeError):
            Phase(1, {"A": 1}, {"P": -1, "A": 1})
        with self.assertRaisesRegex(ValueError, "non-negative"):
            Phase(1.0, {"A": -1}, {"P": -1, "A": 1})
        with self.assertRaisesRegex(ValueError, "non-negative"):
            Species(0, {"A": -1})

    def test_unknown_root_keys_are_rejected(self):
        text = base_input()[:-1] + ',"extra":1.0}'
        with self.assertRaisesRegex(ValueError, "Unexpected keys"):
            self.parse(text)


if __name__ == "__main__":
    unittest.main()
