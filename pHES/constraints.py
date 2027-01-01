"""Derive the material conservation laws and phase classes of a model."""

import math
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from .models import Adjuster, Phase, Reaction, Species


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
    reactions: list[Reaction],
    phases: dict[str, Phase],
    initial_amounts: dict[str, float],
) -> EquilibriumConstraints:
    """Validate the reaction network and derive its conserved material space.

    The formula matrix is a basis of the right nullspace of all homogeneous
    and dissolution stoichiometry. Formula vectors of every excess phase are
    open directions, so those rows are projected out of the material balances.
    No aqueous species is fixed or open; explicit reagent additions supply the
    material needed to move an aqueous concentration away from the closed
    equilibrium.
    """
    collisions = set(species) & set(phases)
    if collisions:
        raise ValueError(
            "Names cannot be both species and phases: " + ", ".join(sorted(collisions))
        )

    for ordinal, reaction in enumerate(reactions, start=1):
        bad_phases = set(reaction.nu) & set(phases)
        if bad_phases:
            raise ValueError(
                f"Reaction #{ordinal} involves pure phases: "
                f"{', '.join(sorted(bad_phases))}; use their dissolution reactions"
            )
        missing = set(reaction.nu) - set(species)
        if missing:
            raise ValueError(
                f"Reaction #{ordinal} references unknown species: "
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
        if (
            name in species
            and (type(amount) is not float or not math.isfinite(amount) or amount < 0)
        ):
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
    for row, reaction in enumerate(reactions):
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
        for name in excess_phases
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
    for name in excess_phases:
        formula[index[name]] = 0.0

    finite_amounts = np.zeros(total_count, dtype=float)
    for name, amount in initial_amounts.items():
        if math.isfinite(amount):
            finite_amounts[index[name]] = amount
    inventory = formula.T @ finite_amounts
    inventory_scale = np.abs(formula).T @ finite_amounts

    return EquilibriumConstraints(
        unknown_species=tuple(species),
        species_formula=formula[: len(species_names)],
        phase_formula=formula[len(species_names) :],
        inventory=inventory,
        inventory_scale=inventory_scale,
        finite_phases=tuple(finite_phases),
        excess_phases=tuple(excess_phases),
    )


def validate_charge_balance(
    species: dict[str, Species],
    reactions: list[Reaction],
    phases: dict[str, Phase],
    initial_amounts: dict[str, float],
    adjusters: dict[str, Adjuster] | None = None,
) -> None:
    """Validate the charge consistency of parsed model records.

    Every homogeneous and dissolution reaction must conserve charge, each pure
    phase is treated as neutral, each unit dose of an explicit adjuster must be
    neutral, and finite initial additions must have zero net charge. Unknown
    participants are left for the structural validator to report, so this check
    can run before reactions and phases have been fully validated.
    """
    declared_species = set(species)
    for ordinal, reaction in enumerate(reactions, start=1):
        if not set(reaction.nu) <= declared_species:
            continue
        net_charge = sum(
            coefficient * species[participant].charge
            for participant, coefficient in reaction.nu.items()
        )
        if net_charge:
            raise ValueError(
                f"Reaction #{ordinal} is not charge-balanced: net charge {net_charge}"
            )

    for name, phase in phases.items():
        participants = set(phase.nu) - {name}
        if not participants <= declared_species:
            continue
        net_charge = sum(
            coefficient * species[participant].charge
            for participant, coefficient in phase.nu.items()
            if participant in participants
        )
        if net_charge:
            raise ValueError(
                f"Dissolution reaction for phase {name!r} is not charge-balanced: "
                f"net aqueous charge {net_charge}"
            )

    for side, adjuster in (adjusters or {}).items():
        if not set(adjuster.additions) <= declared_species:
            continue
        net_charge = sum(
            coefficient * species[participant].charge
            for participant, coefficient in adjuster.additions.items()
        )
        if net_charge:
            raise ValueError(
                f"Adjuster {side!r} ({adjuster.name!r}) additions are not "
                f"charge-balanced: net charge {net_charge}; declare all "
                "counterions explicitly"
            )

    charge_terms = [
        Fraction(species[name].charge) * Fraction.from_float(amount)
        for name, amount in initial_amounts.items()
        if name in species
    ]
    net_charge = sum(charge_terms, start=Fraction())
    gross_charge = sum((abs(term) for term in charge_terms), start=Fraction())
    if abs(net_charge) > gross_charge * Fraction(1, 10**12):
        relative_charge = float(net_charge / gross_charge)
        raise ValueError(
            "Initial finite amounts are not electrically neutral: net charge is "
            f"{relative_charge:.6g} of the total absolute charge; declare all "
            "counterions explicitly"
        )


def validate_charge_balance_constraints(
    species: dict[str, Species],
    reactions: list[Reaction],
    phases: dict[str, Phase],
    initial_amounts: dict[str, float],
) -> EquilibriumConstraints:
    """Validate inputs and derive closed-system, electrically neutral constraints.

    The ordinary structural validation runs first. No aqueous species is fixed,
    so its formula direction remains in the material balances; only excess phases
    open formula directions. Charge consistency is then checked for reactions,
    neutral pure phases, and finite initial additions. The returned constraints
    describe this closed system; the solver's initial-equilibrium path performs
    the numerical solve.
    """
    constraints = validate_constraints(
        species,
        reactions,
        phases,
        initial_amounts,
    )
    validate_charge_balance(species, reactions, phases, initial_amounts)
    return constraints
