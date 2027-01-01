"""Derive the material conservation laws and phase classes of a model."""

import math
from dataclasses import dataclass

import numpy as np

from .models import Phase, Reaction, Species


@dataclass(frozen=True)
class EquilibriumConstraints:
    unknown_species: tuple[str, ...]
    species_formula: np.ndarray
    phase_formula: np.ndarray
    inventory: np.ndarray
    inventory_scale: np.ndarray
    finite_phases: tuple[str, ...]
    excess_phases: tuple[str, ...]


def validate_constraints(
    species: dict[str, Species],
    reactions: dict[str, Reaction],
    phases: dict[str, Phase],
    initial_amounts: dict[str, float],
    fixed_species: str | None = None,
) -> EquilibriumConstraints:
    """Validate the reaction network and derive its conserved material space.

    The formula matrix is a basis of the right nullspace of all homogeneous
    and dissolution stoichiometry. Formula vectors of the fixed species and of
    every excess phase are open directions, so those rows are projected out of
    the material balances.
    """
    collisions = set(species) & set(phases)
    if collisions:
        raise ValueError(
            "Names cannot be both species and phases: " + ", ".join(sorted(collisions))
        )
    if fixed_species is not None and fixed_species not in species:
        raise ValueError(
            f"Independent variable species is not declared: {fixed_species!r}"
        )

    for name, reaction in reactions.items():
        bad_phases = set(reaction.nu) & set(phases)
        if bad_phases:
            raise ValueError(
                f"Reaction {name!r} involves pure phases: "
                f"{', '.join(sorted(bad_phases))}; use their dissolution reactions"
            )
        missing = set(reaction.nu) - set(species)
        if missing:
            raise ValueError(
                f"Reaction {name!r} references unknown species: "
                f"{', '.join(sorted(missing))}"
            )

    finite_phases: list[str] = []
    excess_phases: list[str] = []
    for name, phase in phases.items():
        if name not in initial_amounts:
            raise ValueError(f"Missing initial amount for phase {name!r}")
        amount = initial_amounts[name]
        if type(amount) is not float or (not math.isfinite(amount) and amount != math.inf):
            raise ValueError(f"Invalid initial amount for phase {name!r}")
        if amount < 0:
            raise ValueError(f"Initial amount for phase {name!r} must be non-negative")
        if not phase.nu:
            raise ValueError(f"Phase {name!r} needs a dissolution reaction")
        if phase.nu.get(name, 0) != -1:
            raise ValueError(
                f"Phase {name!r} must have coefficient -1 in its own dissolution reaction"
            )
        other_phases = set(phase.nu) & set(phases) - {name}
        if other_phases:
            raise ValueError(
                f"Dissolution reaction for phase {name!r} involves other phases: "
                f"{', '.join(sorted(other_phases))}"
            )
        missing = set(phase.nu) - set(species) - {name}
        if missing:
            raise ValueError(
                f"Phase {name!r} references unknown species: "
                f"{', '.join(sorted(missing))}"
            )
        if not any(s in species for s in phase.nu):
            raise ValueError(
                f"Phase {name!r} dissolution reaction needs at least one aqueous species"
            )
        if amount == math.inf:
            excess_phases.append(name)
        else:
            finite_phases.append(name)

    for name, amount in initial_amounts.items():
        if name not in species and name not in phases:
            raise ValueError(f"Initial amount refers to unknown species or phase: {name!r}")
        if name in species:
            if type(amount) is not float or not math.isfinite(amount) or amount < 0:
                raise ValueError(
                    "A dissolved initial amount must be a finite non-negative float"
                )

    species_names = tuple(species)
    phase_names = tuple(phases)
    names = species_names + phase_names
    index = {name: i for i, name in enumerate(names)}
    total_count = len(names)

    stoichiometry = np.zeros(
        (len(reactions) + len(phases), total_count), dtype=float
    )
    for row, reaction in enumerate(reactions.values()):
        for name, coefficient in reaction.nu.items():
            stoichiometry[row, index[name]] = coefficient
    for offset, phase in enumerate(phases.values(), start=len(reactions)):
        for name, coefficient in phase.nu.items():
            stoichiometry[offset, index[name]] = coefficient

    if stoichiometry.shape[0] == 0:
        formula = np.eye(total_count, dtype=float)
    else:
        _, singular_values, right_vectors = np.linalg.svd(
            stoichiometry, full_matrices=True
        )
        tolerance = (
            float(np.max(singular_values)) * 1e-12
            if singular_values.size
            else 0.0
        )
        rank = int(np.sum(singular_values > tolerance))
        formula = right_vectors[rank:, :].T

    conservation_count = formula.shape[1]
    open_rows = [
        formula[index[name]]
        for name in (
            *((fixed_species,) if fixed_species is not None else ()),
            *excess_phases,
        )
    ]
    if conservation_count == 0:
        projection = np.empty((0, 0), dtype=float)
    elif not open_rows:
        projection = np.eye(conservation_count, dtype=float)
    else:
        open_directions = np.column_stack(open_rows)
        _, singular_values, right_vectors = np.linalg.svd(
            open_directions.T, full_matrices=True
        )
        tolerance = (
            float(np.max(singular_values)) * 1e-12
            if singular_values.size
            else 0.0
        )
        rank = int(np.sum(singular_values > tolerance))
        projection = right_vectors[rank:, :].T

    formula = formula @ projection
    for name in (
        *((fixed_species,) if fixed_species is not None else ()),
        *excess_phases,
    ):
        formula[index[name]] = 0.0

    finite_amounts = np.zeros(total_count, dtype=float)
    for name, amount in initial_amounts.items():
        if math.isfinite(amount):
            finite_amounts[index[name]] = amount
    inventory = formula.T @ finite_amounts
    inventory_scale = np.abs(formula).T @ finite_amounts

    return EquilibriumConstraints(
        unknown_species=tuple(
            name for name in species if name != fixed_species
        ),
        species_formula=formula[: len(species_names)],
        phase_formula=formula[len(species_names) :],
        inventory=inventory,
        inventory_scale=inventory_scale,
        finite_phases=tuple(finite_phases),
        excess_phases=tuple(excess_phases),
    )
