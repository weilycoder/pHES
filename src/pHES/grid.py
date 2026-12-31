"""Validate and size the requested pH sampling grid."""

import math

MAX_PH_POINTS = 10_000


def ph_point_count(ph_min: float, ph_max: float, ph_step: float) -> int:
    if not all(math.isfinite(value) for value in (ph_min, ph_max, ph_step)):
        raise ValueError("pH minimum, maximum and step must be finite")
    if ph_min > ph_max:
        raise ValueError("Minimum pH cannot be greater than maximum pH")
    if ph_step <= 0:
        raise ValueError("pH step must be positive")
    span = ph_max - ph_min
    if not math.isfinite(span) or span / ph_step + 1e-9 >= MAX_PH_POINTS:
        raise ValueError(f"pH grid must contain at most {MAX_PH_POINTS} points")
    return math.floor(span / ph_step + 1e-9) + 1
