"""Validate and size the sampling grid for the independent variable."""

import math
from dataclasses import dataclass

MAX_VARIABLE_POINTS = 10_000


@dataclass(frozen=True)
class IndependentVariable:
    """The negative base-10 log of one declared species concentration."""

    species: str
    label: str
    grid: tuple[float, float, float]


def default_variable_label(species: str) -> str:
    if species == "H⁺":
        return "pH"
    if species == "OH⁻":
        return "pOH"
    return f"p{species}"


def point_count(
    minimum: float,
    maximum: float,
    step: float,
    *,
    label: str = "independent variable",
) -> int:
    if not all(math.isfinite(value) for value in (minimum, maximum, step)):
        raise ValueError(f"{label} minimum, maximum and step must be finite")
    if minimum > maximum:
        raise ValueError(f"Minimum {label} cannot be greater than maximum {label}")
    if step <= 0:
        raise ValueError(f"{label} step must be positive")
    span = maximum - minimum
    if not math.isfinite(span) or span / step + 1e-9 >= MAX_VARIABLE_POINTS:
        raise ValueError(
            f"{label} grid must contain at most {MAX_VARIABLE_POINTS} points"
        )
    return math.floor(span / step + 1e-9) + 1
