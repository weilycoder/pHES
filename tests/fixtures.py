import tempfile
from pathlib import Path
from types import SimpleNamespace
from typing import cast

from pHES.grid import IndependentVariable
from pHES.parser import EquilibriumInput, Species
from pHES.solver import EquilibriumState, PhaseState

DEFAULT_VARIABLE = IndependentVariable("H⁺", "pH", (7.0, 7.0, 1.0))
EXAMPLES_DIRECTORY = Path(__file__).resolve().parents[1] / "examples"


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
            reactions=[] if reactions is None else reactions,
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
