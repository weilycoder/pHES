import unittest

from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from tests.example_outputs import (
    example_input_paths,
    example_output_sha256,
    read_example_output_hashes,
)
from tests.fixtures import EXAMPLES_DIRECTORY


class ExampleOutputTests(unittest.TestCase):
    def test_example_output_hashes_match_saved_sha256_digests(self):
        saved = read_example_output_hashes()
        input_paths = example_input_paths()
        self.assertEqual(set(saved), {path.name for path in input_paths})

        for input_path in input_paths:
            with self.subTest(example=input_path.name):
                states = EquilibriumSolver(EquilibriumInput(input_path)).solve()
                actual = example_output_sha256(states)
                self.assertEqual(
                    actual,
                    saved[input_path.name],
                    f"{input_path.name} output hash differs from the saved "
                    "SHA-256 digest; review the change and regenerate with "
                    "poetry run python -m tests.example_outputs",
                )

    def test_calcium_carbonate_example_configures_display(self):
        equilibrium = EquilibriumInput(EXAMPLES_DIRECTORY / "CaCO3.json5")
        self.assertEqual(
            equilibrium.display,
            {
                "log": ("Ca²⁺", "H₂CO₃", "HCO₃⁻", "CO₃²⁻"),
                "linear": ("CaCO3(s)",),
            },
        )


if __name__ == "__main__":
    unittest.main()
