"""Validated species and reaction input records."""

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


class Species:
    def __init__(self, charge: int, components: dict[str, int]):
        self.charge = require_type(charge, int, "charge")
        self.components = {
            require_type(k, str, "component name"): require_type(
                v, int, "component count"
            )
            for k, v in require_type(components, dict, "components").items()
        }

        if "H+" in self.components:
            raise ValueError("Species cannot contain H+ as a component")
        if "OH-" in self.components:
            raise ValueError("Species cannot contain OH- as a component")

    @property
    def composition(self) -> set[str]:
        return set(self.components.keys())


class Reaction:
    def __init__(self, k: float, nu: dict[str, int]):
        self.k = require_finite_positive(
            require_type(k, float, "reaction equilibrium constant"),
            "Reaction equilibrium constant",
        )
        self.nu = {
            require_type(k, str, "species name"): require_type(
                v, int, "stoichiometric coefficient"
            )
            for k, v in require_type(nu, dict, "stoichiometric coefficients").items()
        }
