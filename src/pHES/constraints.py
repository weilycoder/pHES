"""Check the structural constraints of an equilibrium system."""

from .models import Reaction, Species

H_PLUS = "H+"
OH_MINUS = "OH-"


def validate_constraints(
    species: dict[str, Species],
    reactions: dict[str, Reaction],
    totals: dict[str, float],
) -> tuple[set[str], list[str]]:
    """Return forced-zero species and remaining unknowns after validation."""
    zero_components = {component for component, total in totals.items() if total == 0}
    if any(
        item.components.get(component, 0) < 0
        for item in species.values()
        for component in zero_components
    ):
        raise ValueError("Zero-total components require non-negative species counts")
    zero_species = {
        name
        for name, item in species.items()
        if name not in (H_PLUS, OH_MINUS)
        and any(item.components.get(component, 0) > 0 for component in zero_components)
    }
    unknowns = [
        name
        for name in species
        if name not in (H_PLUS, OH_MINUS) and name not in zero_species
    ]
    known_species = set(species) | {H_PLUS, OH_MINUS}

    for name, reaction in reactions.items():
        if reaction.k <= 0:
            raise ValueError(f"Reaction {name!r} must have a positive k")
        missing = set(reaction.nu) - known_species
        if missing:
            raise ValueError(
                f"Reaction {name!r} references unknown species: "
                f"{', '.join(sorted(missing))}"
            )
        forced = {item for item in zero_species if reaction.nu.get(item, 0)}
        if forced:
            raise ValueError(
                f"Reaction {name!r} involves zero-total species: "
                f"{', '.join(sorted(forced))}; positive equilibrium requires nonzero concentrations"
            )

    without_reaction = [
        name
        for name in unknowns
        if not any(reaction.nu.get(name, 0) for reaction in reactions.values())
    ]
    if without_reaction:
        raise ValueError(
            "Species without reaction constraints: " + ", ".join(without_reaction)
        )
    without_mass_balance = [
        component
        for component in totals
        if not any(
            species[name].components.get(component, 0)
            for name in (*unknowns, *zero_species)
        )
    ]
    if without_mass_balance:
        raise ValueError(
            "Components without species in mass balance: "
            + ", ".join(without_mass_balance)
        )
    return zero_species, unknowns
