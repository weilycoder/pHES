import math
import unittest
from typing import Any

from pHES.parser import Phase, Reaction, Species
from pHES.solver import EquilibriumSolver
from tests.fixtures import parse_input

WATER_PHASE = '"water":{"k":1e-14,"nu":{"water":-1,"H⁺":1,"OH⁻":1}}'


def base_input(*, phases="{}", amounts='{"A":0.1}'):
    return (
        '{"species":{"A":{"charge":0},"H⁺":{"charge":1}},'
        '"reactions":[],'
        f'"phases":{phases},"initial_amounts":{amounts},'
        '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
    )


class ParserTests(unittest.TestCase):
    @staticmethod
    def with_display(text, value):
        return text[:-1] + f',"display":{value}}}'

    def test_old_totals_and_kw_are_rejected_with_migration_message(self):
        for old in (
            '"totals":{"A":0.1},"Kw":1e-14',
            '"totals":{"A":0.1}',
            '"Kw":1e-14',
        ):
            with self.subTest(old=old):
                text = (
                    '{"species":{"A":{"charge":0}},'
                    '"reactions":[],'
                    + old
                    + ',"independent_variable":{"species":"A","grid":[7.0,7.0,1.0]}}'
                )
                with self.assertRaisesRegex(ValueError, "no longer supported"):
                    parse_input(text)

    def test_initial_amounts_use_the_species_and_phase_namespace(self):
        equilibrium = parse_input(base_input())
        self.assertEqual(equilibrium.initial_amounts, {"A": 0.1})

    def test_all_phases_need_an_explicit_initial_amount(self):
        text = base_input(phases='{"P":{"k":2.0,"nu":{"P":-1,"A":1}}}')
        with self.assertRaisesRegex(
            ValueError, "Missing initial amounts for phases: P"
        ):
            parse_input(text)

    def test_initial_amount_must_reference_a_declared_entry(self):
        with self.assertRaisesRegex(ValueError, "unknown species or phase"):
            parse_input(base_input(amounts='{"A":0.1,"missing":0.2}'))

    def test_initial_amount_type_is_strict(self):
        with self.assertRaises(TypeError):
            parse_input(base_input(amounts='{"A":1}'))
        with self.assertRaisesRegex(ValueError, "finite and non-negative"):
            parse_input(base_input(amounts='{"A":-0.1}'))

    def test_inf_string_is_only_allowed_on_a_phase(self):
        with self.assertRaisesRegex(ValueError, "Only a pure phase"):
            parse_input(base_input(amounts='{"A":"inf"}'))
        with self.assertRaisesRegex(ValueError, "finite float"):
            parse_input(base_input(amounts='{"A":"infinite"}'))
        with self.assertRaisesRegex(ValueError, "finite and non-negative"):
            parse_input(base_input(amounts='{"A":Infinity}'))

    def test_any_species_can_have_a_finite_initial_amount(self):
        text = base_input(amounts='{"A":0.1,"H⁺":0.0}')
        equilibrium = parse_input(text)
        self.assertEqual(equilibrium.initial_amounts, {"A": 0.1, "H⁺": 0.0})

    def test_reactions_are_anonymous_and_keep_array_order(self):
        text = base_input().replace(
            '"reactions":[]',
            '"reactions":[{"k":1.0,"nu":{"A":-1}},{"k":2.0,"nu":{"A":1}}]',
        )

        reactions = parse_input(text).reactions

        self.assertEqual(
            [(reaction.k, reaction.nu) for reaction in reactions],
            [(1.0, {"A": -1}), (2.0, {"A": 1})],
        )

    def test_parser_requires_charge_conserving_reactions(self):
        text = (
            '{"species":{"A⁻":{"charge":-1},"B":{"charge":0},"H⁺":{"charge":1}},'
            '"reactions":[{"k":1.0,"nu":{"A⁻":-1,"B":1}}],'
            '"phases":{},"initial_amounts":{"A⁻":0.0},'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )
        with self.assertRaisesRegex(
            ValueError, "Reaction #1 is not charge-balanced: net charge 1"
        ):
            parse_input(text)

    def test_parser_requires_neutral_phase_reactions(self):
        text = (
            '{"species":{"A⁻":{"charge":-1},"H⁺":{"charge":1}},'
            '"reactions":[],'
            '"phases":{"P":{"k":1.0,"nu":{"P":-1,"A⁻":1}}},'
            '"initial_amounts":{"P":0.0},'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )
        with self.assertRaisesRegex(
            ValueError,
            "Dissolution reaction for phase 'P' is not charge-balanced",
        ):
            parse_input(text)

    def test_parser_requires_neutral_initial_amounts(self):
        text = (
            '{"species":{"A⁻":{"charge":-1},"H⁺":{"charge":1}},'
            '"reactions":[],"phases":{},'
            '"initial_amounts":{"H⁺":0.1,"A⁻":0.0},'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )
        with self.assertRaisesRegex(
            ValueError,
            "Initial finite amounts are not electrically neutral.*declare all counterions",
        ):
            parse_input(text)

    def test_parser_accepts_a_charge_balanced_salt(self):
        text = (
            '{"species":{"H⁺":{"charge":1},"OH⁻":{"charge":-1},'
            '"HA":{"charge":0},"A⁻":{"charge":-1},"Na⁺":{"charge":1}},'
            '"reactions":[{"k":1e-5,"nu":{"HA":-1,"H⁺":1,"A⁻":1}}],'
            '"phases":{"water":{"k":1e-14,"nu":{"water":-1,"H⁺":1,"OH⁻":1}}},'
            '"initial_amounts":{"HA":0.1,"A⁻":0.1,"Na⁺":0.1,"water":"inf"},'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )

        equilibrium = parse_input(text)

        self.assertEqual(equilibrium.initial_amounts["Na⁺"], 0.1)
        EquilibriumSolver(equilibrium)

    def test_any_phase_amount_classifies_the_phase(self):
        text = base_input(
            phases=(
                f"{{{WATER_PHASE},"
                '"other":{"k":1e-12,"nu":{"other":-1,"H⁺":1,"OH⁻":1}}}'
            ),
            amounts='{"A":0.1,"water":1.0,"other":"inf"}',
        )
        equilibrium = parse_input(text)
        self.assertEqual(equilibrium.initial_amounts["water"], 1.0)
        self.assertEqual(equilibrium.initial_amounts["other"], float("inf"))

    def test_water_phase_requires_a_declared_hydroxide(self):
        text = base_input(
            phases=f"{{{WATER_PHASE}}}", amounts='{"A":0.1,"water":"inf"}'
        )
        with self.assertRaisesRegex(ValueError, "references unknown species: OH⁻"):
            EquilibriumSolver(parse_input(text))

    def test_water_phase_replaces_kw_parameter(self):
        text = (
            '{"species":{"H⁺":{"charge":1},'
            '"OH⁻":{"charge":-1},'
            '"HA":{"charge":0},'
            '"A-":{"charge":-1}},'
            '"reactions":[{"k":1e-5,"nu":{"HA":-1,"H⁺":1,"A-":1}}],'
            f'"phases":{{{WATER_PHASE}}},'
            '"initial_amounts":{"HA":0.1,"water":"inf"},'
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}}'
        )
        state = EquilibriumSolver(parse_input(text)).solve_initial()
        self.assertAlmostEqual(
            state.concentrations["H⁺"] * state.concentrations["OH⁻"],
            1e-14,
            places=22,
        )
        self.assertTrue(
            math.isclose(
                state.concentrations["HA"] + state.concentrations["A-"],
                0.1,
                rel_tol=1e-9,
            )
        )
        self.assertEqual(state.phases["water"].status, "excess")

    def test_adjusters_default_to_no_configured_sides(self):
        self.assertEqual(parse_input(base_input()).adjusters, {})
        empty = base_input()[:-1] + ',"adjusters":{}}'
        self.assertEqual(parse_input(empty).adjusters, {})

    def test_adjusters_parse_name_and_positive_integer_additions(self):
        text = base_input().replace(
            '"H⁺":{"charge":1}', '"H⁺":{"charge":1},"Cl⁻":{"charge":-1}'
        )
        text = text[:-1] + (
            ',"adjusters":{"decrease":{"name":"HCl",'
            '"additions":{"H⁺":1,"Cl⁻":1}},"increase":{"name":"NaA",'
            '"additions":{"A":2}}}}'
        )
        adjusters = parse_input(text).adjusters
        self.assertEqual(adjusters["decrease"].name, "HCl")
        self.assertEqual(adjusters["decrease"].additions, {"H⁺": 1, "Cl⁻": 1})
        self.assertEqual(adjusters["increase"].name, "NaA")
        self.assertEqual(adjusters["increase"].additions, {"A": 2})

    def test_adjusters_are_strictly_validated(self):
        cases = [
            (
                ('"adjusters":{"acid":{"name":"HCl",' '"additions":{"H⁺":1}}}'),
                "Unexpected keys in adjusters definition: acid",
            ),
            (
                '"adjusters":{"decrease":{"additions":{"A":1}}}',
                "needs name",
            ),
            (
                '"adjusters":{"decrease":{"name":"HCl"}}',
                "needs additions",
            ),
            (
                (
                    '"adjusters":{"decrease":{"name":"HCl",'
                    '"additions":{"A":1},"extra":1}}'
                ),
                "Unexpected keys in decrease adjuster definition: extra",
            ),
            (
                '"adjusters":{"decrease":{"name":" ","additions":{"A":1}}}',
                "must not be empty",
            ),
            (
                '"adjusters":{"decrease":{"name":"Empty","additions":{}}}',
                "must not be empty",
            ),
            (
                '"adjusters":{"decrease":{"name":"Bad","additions":{"missing":1}}}',
                "unknown aqueous species",
            ),
            (
                '"adjusters":{"decrease":{"name":"Bad","additions":{"A":0}}}',
                "positive integers",
            ),
            (
                '"adjusters":{"decrease":{"name":"Bad","additions":{"A":-1}}}',
                "positive integers",
            ),
            (
                '"adjusters":{"decrease":{"name":"Bad","additions":{"A":1.0}}}',
                "adjuster addition coefficient",
            ),
            (
                (
                    '"adjusters":{"decrease":{"name":"Same","additions":{"A":1}},'
                    '"increase":{"name":"Same","additions":{"A":1}}}'
                ),
                "Adjuster names must be unique: Same",
            ),
        ]
        for fields, message in cases:
            with self.subTest(message=message):
                text = base_input()[:-1] + "," + fields + "}"
                with self.assertRaisesRegex((ValueError, TypeError), message):
                    parse_input(text)

    def test_adjuster_additions_cannot_name_pure_phases(self):
        text = base_input(
            phases='{"P":{"k":2.0,"nu":{"P":-1,"A":1}}}',
            amounts='{"A":0.1,"P":0.0}',
        )[:-1] + (',"adjusters":{"decrease":{"name":"Padd","additions":{"P":1}}}}')
        with self.assertRaisesRegex(ValueError, "not a phase"):
            parse_input(text)

    def test_adjuster_unit_dose_must_be_electrically_neutral(self):
        text = base_input()[:-1] + (
            ',"adjusters":{"decrease":{"name":"H","additions":{"H⁺":1}}}'
        )
        text = text + "}"
        with self.assertRaisesRegex(
            ValueError, "Adjuster 'decrease'.*not charge-balanced: net charge 1"
        ):
            parse_input(text)

    def test_removed_component_fields_are_rejected(self):
        species = base_input().replace(
            '"A":{"charge":0}', '"A":{"charge":0,"components":{"A":1}}'
        )
        with self.assertRaisesRegex(
            ValueError, "Unexpected keys in species definition: components"
        ):
            parse_input(species)
        phase = base_input(
            phases='{"P":{"k":2.0,"components":{"A":1},"nu":{"P":-1,"A":1}}}'
        )
        with self.assertRaisesRegex(
            ValueError, "Unexpected keys in phase definition: components"
        ):
            parse_input(phase)

    def test_record_definitions_are_strictly_typed(self):
        with self.assertRaises(TypeError):
            Phase(1, {"P": -1, "A": 1})
        invalid_charge: Any = 0.0
        with self.assertRaises(TypeError):
            Species(invalid_charge)
        with self.assertRaises(TypeError):
            Reaction(1, {"A": -1, "B": 1})
        with self.assertRaisesRegex(ValueError, "nonzero"):
            Reaction(1.0, {"A": 0})

    def test_unknown_root_keys_are_rejected(self):
        text = base_input()[:-1] + ',"extra":1.0}'
        with self.assertRaisesRegex(ValueError, "Unexpected keys"):
            parse_input(text)

    def test_old_root_ph_grid_is_not_accepted(self):
        text = base_input().replace(
            '"independent_variable":{"species":"H⁺","grid":[7.0,7.0,1.0]}',
            '"pH":[7.0,7.0,1.0]',
        )
        with self.assertRaisesRegex(ValueError, "unexpected keys in input file: pH"):
            parse_input(text)

    def test_independent_variable_label_is_derived_or_explicit(self):
        text = base_input().replace(
            '"species":"H⁺","grid"', '"species":"H⁺","label":"acidity","grid"'
        )
        variable = parse_input(text).independent_variable
        self.assertEqual(variable.label, "acidity")
        self.assertEqual(variable.species, "H⁺")

        variable = parse_input(
            '{"species":{"OH⁻":{"charge":-1}},'
            '"reactions":[],"phases":{},"initial_amounts":{},'
            '"independent_variable":{"species":"OH⁻","grid":[0.0,14.0,1.0]}}'
        ).independent_variable
        self.assertEqual(variable.label, "pOH")

    def test_independent_variable_species_must_be_declared(self):
        missing = base_input().replace('"species":"H⁺"', '"species":"OH⁻"')
        with self.assertRaisesRegex(ValueError, "not declared"):
            parse_input(missing)

        selected = base_input().replace('"species":"H⁺"', '"species":"A"')
        self.assertEqual(
            parse_input(selected).independent_variable.species,
            "A",
        )

    def test_independent_variable_definition_is_strict(self):
        cases = [
            (
                '"species":"H⁺","grid":[7.0,7.0,1.0]',
                '"grid":[7.0,7.0,1.0]',
                "needs species",
            ),
            (
                '"species":"H⁺","grid":[7.0,7.0,1.0]',
                '"species":"H⁺"',
                "needs grid",
            ),
            (
                '"species":"H⁺","grid":[7.0,7.0,1.0]',
                '"species":"H⁺","grid":[7.0,7.0,1.0],"extra":1',
                "Unexpected keys",
            ),
            (
                '"species":"H⁺","grid":[7.0,7.0,1.0]',
                '"species":"H⁺","label":"","grid":[7.0,7.0,1.0]',
                "must not be empty",
            ),
        ]
        for old, new, message in cases:
            with self.subTest(message=message):
                text = base_input().replace(old, new)
                with self.assertRaisesRegex(ValueError, message):
                    parse_input(text)

    def test_display_defaults_to_all_declared_species(self):
        equilibrium = parse_input(base_input())
        self.assertEqual(
            equilibrium.display,
            {"log": ("A", "H⁺"), "linear": ()},
        )

    def test_display_keeps_species_and_finite_phases_in_scale_groups(self):
        text = base_input(
            phases=(
                '{"P":{"k":2.0,"nu":{"P":-1,"A":1}},'
                '"Q":{"k":2.0,"nu":{"Q":-1,"A":1}}}'
            ),
            amounts='{"A":0.1,"P":0.0,"Q":0.1}',
        )
        equilibrium = parse_input(
            self.with_display(text, '{"log":["Q","A"],"linear":["P"]}')
        )
        self.assertEqual(
            equilibrium.display,
            {"log": ("Q", "A"), "linear": ("P",)},
        )

    def test_display_must_reference_declared_species_or_finite_phases(self):
        text = base_input(
            phases=(
                '{"P":{"k":2.0,"nu":{"P":-1,"A":1}},'
                '"Q":{"k":2.0,"nu":{"Q":-1,"A":1}}}'
            ),
            amounts='{"A":0.1,"P":0.0,"Q":"inf"}',
        )
        cases = [
            ("{}", ValueError, "at least one"),
            ('{"log":[]}', ValueError, "at least one"),
            ('{"log":["A","A"]}', ValueError, "duplicates: A"),
            ('{"log":["A"],"linear":["A"]}', ValueError, "duplicates: A"),
            ('"A"', TypeError, "display"),
            ('["A"]', TypeError, "display"),
            ('{"log":[1]}', TypeError, "display name"),
            (
                '{"log":["missing"]}',
                ValueError,
                "not a declared species or pure phase",
            ),
            ('{"linear":["Q"]}', ValueError, "excess phase"),
            ('{"log":["A"],"other":["P"]}', ValueError, "Unexpected keys"),
        ]
        for value, exception, message in cases:
            with self.subTest(value=value), self.assertRaisesRegex(exception, message):
                parse_input(self.with_display(text, value))

    def test_legacy_display_fields_are_not_accepted(self):
        for field in ("display_species", "display_phases"):
            with self.subTest(field=field):
                text = base_input()[:-1] + f',"{field}":["A"]}}'
                with self.assertRaisesRegex(ValueError, "Unexpected keys"):
                    parse_input(text)


if __name__ == "__main__":
    unittest.main()
