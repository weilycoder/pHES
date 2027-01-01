import tempfile
from pathlib import Path
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable
from pHES.parser import EquilibriumInput, Species
from pHES.solver import EquilibriumState, PhaseState

DEFAULT_VARIABLE = IndependentVariable("H⁺", "pH", (7.0, 7.0, 1.0))

H2A_INPUT = """
{
  "species": {
    "H⁺": { "charge": 1 },
    "OH⁻": { "charge": -1 },
    "H₂A": { "charge": 0 },
    "HA⁻": { "charge": -1 },
    "A²⁻": { "charge": -2 },
    "Cl⁻": { "charge": -1 },
    "Na⁺": { "charge": 1 },
  },
  "reactions": {
    "Ka1": { "k": 4.2e-07, "nu": { "H₂A": -1, "H⁺": 1, "HA⁻": 1 } },
    "Ka2": { "k": 5.6e-11, "nu": { "HA⁻": -1, "H⁺": 1, "A²⁻": 1 } },
  },
  "phases": {
    "water": {
      "k": 1.0e-14,
      "nu": { "water": -1, "H⁺": 1, "OH⁻": 1 },
    },
  },
  "initial_amounts": {
    "H₂A": 0.1,
    "Cl⁻": 0.001,
    "Na⁺": 0.001,
    "water": "inf",
  },
  "display_species": ["H₂A", "HA⁻", "A²⁻"],
  "adjusters": {
    "decrease": {
      "name": "HCl",
      "additions": { "H⁺": 1, "Cl⁻": 1 },
    },
    "increase": {
      "name": "NaOH",
      "additions": { "Na⁺": 1, "OH⁻": 1 },
    },
  },
  "mark_initial": true,
  "independent_variable": {
    "species": "H⁺",
    "label": "pH",
    "grid": [0.0, 14.0, 0.1],
  },
}
"""

H2A_POH_INPUT = """
{
  "species": {
    "H⁺": { "charge": 1 },
    "OH⁻": { "charge": -1 },
    "H₂A": { "charge": 0 },
    "HA⁻": { "charge": -1 },
    "A²⁻": { "charge": -2 },
    "Cl⁻": { "charge": -1 },
    "Na⁺": { "charge": 1 },
  },
  "reactions": {
    "Ka1": { "k": 4.2e-7, "nu": { "H₂A": -1, "H⁺": 1, "HA⁻": 1 } },
    "Ka2": { "k": 5.6e-11, "nu": { "HA⁻": -1, "H⁺": 1, "A²⁻": 1 } },
  },
  "phases": {
    "water": {
      "k": 1.0e-14,
      "nu": { "water": -1, "H⁺": 1, "OH⁻": 1 },
    },
  },
  "initial_amounts": {
    "H₂A": 0.1,
    "Cl⁻": 0.001,
    "Na⁺": 0.001,
    "water": "inf",
  },
  "display_species": ["H₂A", "HA⁻", "A²⁻"],
  "adjusters": {
    "decrease": {
      "name": "NaOH",
      "additions": { "Na⁺": 1, "OH⁻": 1 },
    },
    "increase": {
      "name": "HCl",
      "additions": { "H⁺": 1, "Cl⁻": 1 },
    },
  },
  "independent_variable": {
    "species": "OH⁻",
    "label": "pOH",
    "grid": [0.0, 14.0, 0.1],
  },
}
"""

CACO3_INPUT = """
{
  "species": {
    "H⁺": { "charge": 1 },
    "OH⁻": { "charge": -1 },
    "Ca²⁺": { "charge": 2 },
    "H₂CO₃": { "charge": 0 },
    "HCO₃⁻": { "charge": -1 },
    "CO₃²⁻": { "charge": -2 },
    "Cl⁻": { "charge": -1 },
    "Na⁺": { "charge": 1 },
  },
  "reactions": {
    "Ka1": { "k": 4.3e-7, "nu": { "H₂CO₃": -1, "H⁺": 1, "HCO₃⁻": 1 } },
    "Ka2": { "k": 4.7e-11, "nu": { "HCO₃⁻": -1, "H⁺": 1, "CO₃²⁻": 1 } },
  },
  "phases": {
    "CaCO3(s)": {
      "k": 3.3e-9,
      "nu": { "CaCO3(s)": -1, "Ca²⁺": 1, "CO₃²⁻": 1 },
    },
    "water": {
      "k": 1.0e-14,
      "nu": { "water": -1, "H⁺": 1, "OH⁻": 1 },
    },
  },
  "initial_amounts": {
    "CaCO3(s)": 0.01,
    "water": "inf",
  },
  "display_species": ["Ca²⁺", "H₂CO₃", "HCO₃⁻", "CO₃²⁻"],
  "adjusters": {
    "decrease": {
      "name": "HCl",
      "additions": { "H⁺": 1, "Cl⁻": 1 },
    },
    "increase": {
      "name": "NaOH",
      "additions": { "Na⁺": 1, "OH⁻": 1 },
    },
  },
  "independent_variable": {
    "species": "H⁺",
    "label": "pH",
    "grid": [4.0, 10.0, 0.1],
  },
}
"""


def parse_input(text: str) -> EquilibriumInput:
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "input.json5"
        path.write_text(text, encoding="utf-8")
        return EquilibriumInput(path)


def solver_input(
    species,
    initial_amounts=None,
    *,
    reactions=None,
    phases=None,
    variable=None,
    adjusters=None,
):
    """Build the subset of EquilibriumInput that the solver reads."""
    variable = DEFAULT_VARIABLE if variable is None else variable
    species = dict(species)
    if variable.species not in species:
        species[variable.species] = Species(1 if variable.species == "H⁺" else 0)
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


def finite_amount(phase: PhaseState) -> float:
    if phase.amount is None:
        raise AssertionError("Expected a finite phase amount")
    return phase.amount


def net_charge(species, state: EquilibriumState) -> float:
    return sum(
        species[name].charge * concentration
        for name, concentration in state.concentrations.items()
    )
