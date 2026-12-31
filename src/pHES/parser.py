import math

import pyjson5

from .grid import MAX_PH_POINTS, ph_point_count
from .models import Reaction, Species, require_finite_positive, require_type


class EquilibriumInput:
    def __init__(self, input_file: str):
        with open(input_file, "r", encoding="utf-8") as f:
            data = pyjson5.loads(f.read())
        require_type(data, dict, "input root")

        self.species: dict[str, Species] = {
            require_type(k, str, "species name"): Species(**v)
            for k, v in require_type(data.pop("species"), dict, "species").items()
        }
        self.reactions: dict[str, Reaction] = {
            require_type(k, str, "reaction name"): Reaction(**v)
            for k, v in require_type(data.pop("reactions"), dict, "reactions").items()
        }
        self.totals: dict[str, float] = {
            require_type(k, str, "component name"): require_type(
                v, float, "total concentration"
            )
            for k, v in require_type(data.pop("totals"), dict, "totals").items()
        }
        if any(not math.isfinite(total) or total < 0 for total in self.totals.values()):
            raise ValueError("Total concentrations must be finite and non-negative")
        missing = {
            c for s in self.species.values() for c in s.composition
        } - self.totals.keys()
        if missing:
            raise ValueError(
                f"Missing totals for components: {', '.join(sorted(missing))}"
            )

        self.kw = require_finite_positive(
            require_type(data.pop("Kw"), float, "water dissociation constant"),
            "Kw",
        )

        ph_set = require_type(data.pop("pH"), list, "pH")
        if len(ph_set) != 3:
            raise ValueError("pH must be [minimum, maximum, step]")
        ph_min = require_type(ph_set[0], float, "minimum pH")
        ph_max = require_type(ph_set[1], float, "maximum pH")
        ph_step = require_type(ph_set[2], float, "pH step size")
        ph_point_count(ph_min, ph_max, ph_step)
        self.ph = (ph_min, ph_max, ph_step)

        if data:
            raise ValueError(f"Unexpected keys in input file: {', '.join(data.keys())}")
