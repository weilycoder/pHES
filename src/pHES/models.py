"""Validated aqueous species, homogeneous reactions, and pure phases."""

import math
from typing import Any, Literal


def require_type[T](
    value: Any,
    expected: type[T],
    label: str,
    art: Literal["a", "an"] | None = None,
) -> T:
    art = art or ("an" if expected.__name__[0].lower() in "aeiou" else "a")
    if type(value) is not expected:
        raise TypeError(
            f"Expected {label} to be {art} {expected.__name__}, got {type(value).__name__}"
        )
    return value


def require_finite_positive(value: float, label: str) -> float:
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{label} must be finite and positive")
    return value


def _stoichiometry(nu: dict[str, int]) -> dict[str, int]:
    return {
        require_type(k, str, "species name"): require_type(
            v, int, "stoichiometric coefficient"
        )
        for k, v in require_type(nu, dict, "stoichiometric coefficients").items()
        if v != 0
    }


class Species:
    """An aqueous species. Charge is validated but not used by the solver."""

    def __init__(self, charge: int):
        self.charge = require_type(charge, int, "charge")


class Reaction:
    """A homogeneous reaction in aqueous solution."""

    def __init__(self, k: float, nu: dict[str, int]):
        self.k = require_finite_positive(
            require_type(k, float, "reaction equilibrium constant"),
            "Reaction equilibrium constant",
        )
        self.nu = _stoichiometry(nu)
        if not self.nu:
            raise ValueError("A reaction must have a nonzero stoichiometric coefficient")


class Phase:
    """A pure phase with unit activity and one dissolution reaction."""

    def __init__(self, k: float, nu: dict[str, int]):
        self.k = require_finite_positive(
            require_type(k, float, "phase equilibrium constant"),
            "Phase equilibrium constant",
        )
        self.nu = _stoichiometry(nu)
