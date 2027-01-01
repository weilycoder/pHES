"""Validate conservation and determine the material constraints of a model."""

import math
from dataclasses import dataclass

import numpy as np

from .models import Phase, Reaction, Species

H_PLUS = "H+"


@dataclass(frozen=True)
class EquilibriumConstraints:
    components: tuple[str, ...]
    unknown_species: tuple[str, ...]
    zero_species: frozenset[str]
    inventory: np.ndarray
    nullspace: np.ndarray
    finite_phases: tuple[str, ...]
    possible_finite_phases: tuple[str, ...]
    excess_phases: tuple[str, ...]
    solvent_phases: tuple[str, ...]


def _formula_matrix(
    names: tuple[str, ...],
    records: dict[str, Species] | dict[str, Phase],
    component_index: dict[str, int],
) -> np.ndarray:
    matrix = np.zeros((len(names), len(component_index)), dtype=float)
    for row, name in enumerate(names):
        for component, count in records[name].components.items():
            matrix[row, component_index[component]] = count
    return matrix


def validate_constraints(
    species: dict[str, Species],
    reactions: dict[str, Reaction],
    phases: dict[str, Phase],
    initial_amounts: dict[str, float],
    fixed_species: str | None = None,
) -> EquilibriumConstraints:
    """Check structural validity and compute inventories and open directions.

    The returned nullspace contains the component directions that excess phases
    cannot change. Only those projected balances are conserved.
    """
    collisions = set(species) & set(phases)
    if collisions:
        raise ValueError(
            "Names cannot be both species and phases: " + ", ".join(sorted(collisions))
        )
    if fixed_species is not None:
        if fixed_species not in species:
            raise ValueError(
                f"Independent variable species is not declared: {fixed_species!r}"
            )
        if species[fixed_species].components:
            raise ValueError(
                "Independent variable species cannot contain components: "
                f"{fixed_species!r}"
            )

    components: dict[str, None] = {}
    for record in (*species.values(), *phases.values()):
        components.update(dict.fromkeys(record.components))
    component_names = tuple(components)
    component_index = {name: i for i, name in enumerate(component_names)}
    component_count = len(component_names)

    for name, record in species.items():
        if name == H_PLUS and record.components:
            raise ValueError("H+ cannot contain components")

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
        for component in component_names:
            net = sum(
                coefficient * species[s].components.get(component, 0)
                for s, coefficient in reaction.nu.items()
            )
            if net != 0:
                raise ValueError(
                    f"Reaction {name!r} does not conserve component {component!r}"
                )

    finite_phases: list[str] = []
    excess_phases: list[str] = []
    solvent_phases: list[str] = []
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
        for component in component_names:
            produced = sum(
                coefficient * species[s].components.get(component, 0)
                for s, coefficient in phase.nu.items()
                if s != name
            )
            if produced != phase.components.get(component, 0):
                raise ValueError(
                    f"Dissolution reaction for phase {name!r} does not conserve "
                    f"component {component!r}"
                )

        if amount == math.inf:
            if phase.components:
                excess_phases.append(name)
            else:
                solvent_phases.append(name)
        else:
            if not phase.components:
                raise ValueError(
                    f"Solvent phase {name!r} must have infinite initial amount"
                )
            finite_phases.append(name)

    if len(solvent_phases) > 1:
        raise ValueError("At most one solvent phase (empty components) is supported")

    for name, amount in initial_amounts.items():
        if name not in species and name not in phases:
            raise ValueError(f"Initial amount refers to unknown species or phase: {name!r}")
        if name in species:
            if type(amount) is not float or not math.isfinite(amount) or amount < 0:
                raise ValueError(
                    "A dissolved initial amount must be a finite non-negative float"
                )
            if not species[name].components and amount != 0:
                raise ValueError(f"Species without components cannot have an initial amount: {name!r}")

    inventory = np.zeros(component_count, dtype=float)
    for name, amount in initial_amounts.items():
        if amount == math.inf or amount == 0:
            continue
        record = phases[name] if name in phases else species[name]
        for component, count in record.components.items():
            index = component_index[component]
            inventory[index] += amount * count
        if not np.all(np.isfinite(inventory)):
            raise ValueError("Initial component inventories overflow floating-point range")

    excess_names = tuple(excess_phases)
    excess_formula = _formula_matrix(excess_names, phases, component_index)
    excess_support = np.any(excess_formula > 0, axis=0) if excess_names else np.zeros(component_count, dtype=bool)
    available = (inventory > 0) | excess_support
    unavailable = {name for name, value in zip(component_names, available) if not value}

    zero_species = frozenset(
        name
        for name, record in species.items()
        if name != fixed_species
        and any(component in unavailable for component in record.components)
    )

    for name, reaction in reactions.items():
        forbidden = zero_species & set(reaction.nu)
        if forbidden:
            raise ValueError(
                f"Reaction {name!r} involves species that cannot be present: "
                f"{', '.join(sorted(forbidden))}"
            )

    for name in (*excess_names, *solvent_phases):
        forbidden = zero_species & set(phases[name].nu)
        if forbidden:
            raise ValueError(
                f"Phase {name!r} equilibrium involves species that cannot be present: "
                f"{', '.join(sorted(forbidden))}"
            )

    possible_finite: list[str] = []
    for name in finite_phases:
        phase = phases[name]
        has_unavailable = any(component in unavailable for component in phase.components)
        has_zero_species = bool(zero_species & set(phase.nu))
        if not has_unavailable and not has_zero_species:
            possible_finite.append(name)
        elif initial_amounts[name] > 0:
            raise ValueError(
                f"Finite phase {name!r} has a positive initial amount but its "
                "dissolution reaction involves unavailable components or species"
            )

    unknown_species = tuple(
        name
        for name in species
        if name != fixed_species and name not in zero_species
    )

    if component_count == 0:
        nullspace = np.empty((0, 0), dtype=float)
    elif excess_names:
        _, singular_values, right_vectors = np.linalg.svd(
            excess_formula, full_matrices=True
        )
        tolerance = (
            float(np.max(singular_values)) * 1e-12 if singular_values.size else 0.0
        )
        rank = int(np.sum(singular_values > tolerance))
        nullspace = right_vectors[rank:, :].T
    else:
        nullspace = np.eye(component_count, dtype=float)

    return EquilibriumConstraints(
        components=component_names,
        unknown_species=unknown_species,
        zero_species=zero_species,
        inventory=inventory,
        nullspace=nullspace,
        finite_phases=tuple(finite_phases),
        possible_finite_phases=tuple(possible_finite),
        excess_phases=excess_names,
        solvent_phases=tuple(solvent_phases),
    )
