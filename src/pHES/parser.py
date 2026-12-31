import math

import pyjson5

from .grid import ph_point_count
from .models import Phase, Reaction, Species, require_type


class EquilibriumInput:
    def __init__(self, input_file: str):
        with open(input_file, "r", encoding="utf-8") as f:
            data = pyjson5.loads(f.read())
        require_type(data, dict, "input root")

        legacy = [key for key in ("totals", "Kw") if key in data]
        if legacy:
            raise ValueError(
                f"Legacy fields {', '.join(legacy)} are no longer supported; "
                "use initial_amounts and explicit phases, including a solvent phase for water"
            )

        self.species: dict[str, Species] = {
            require_type(k, str, "species name"): Species(
                **require_type(v, dict, "species definition")
            )
            for k, v in require_type(data.pop("species"), dict, "species").items()
        }
        self.reactions: dict[str, Reaction] = {
            require_type(k, str, "reaction name"): Reaction(
                **require_type(v, dict, "reaction definition")
            )
            for k, v in require_type(data.pop("reactions"), dict, "reactions").items()
        }
        self.phases: dict[str, Phase] = {
            require_type(k, str, "phase name"): Phase(
                **require_type(v, dict, "phase definition")
            )
            for k, v in require_type(data.pop("phases"), dict, "phases").items()
        }
        collisions = set(self.species) & set(self.phases)
        if collisions:
            raise ValueError(
                "Names cannot be both species and phases: "
                + ", ".join(sorted(collisions))
            )

        raw_amounts = require_type(
            data.pop("initial_amounts"), dict, "initial amounts"
        )
        self.initial_amounts: dict[str, float] = {}
        for name, value in raw_amounts.items():
            require_type(name, str, "initial amount name")
            if name not in self.species and name not in self.phases:
                raise ValueError(f"Initial amount refers to unknown species or phase: {name!r}")
            if type(value) is str:
                if value != "inf":
                    raise ValueError(
                        f"Initial amount for {name!r} must be a finite float or \"inf\""
                    )
                if name not in self.phases:
                    raise ValueError(
                        f"Only a pure phase can have an infinite initial amount: {name!r}"
                    )
                amount = math.inf
            else:
                require_type(value, float, "initial amount")
                if not math.isfinite(value) or value < 0:
                    raise ValueError(
                        "Initial amounts must be finite and non-negative floats, or \"inf\" for a phase"
                    )
                if name in self.species and not self.species[name].components:
                    raise ValueError(
                        f"Species without components cannot have an initial amount: {name!r}"
                    )
                amount = value
            self.initial_amounts[name] = amount

        missing = [
            name
            for name, phase in self.phases.items()
            if name not in self.initial_amounts
        ]
        if missing:
            raise ValueError(
                "Missing initial amounts for phases: " + ", ".join(missing)
            )

        solvent = [name for name, phase in self.phases.items() if not phase.components]
        if len(solvent) > 1:
            raise ValueError("At most one solvent phase (empty components) is supported")
        for name in solvent:
            if self.initial_amounts[name] != math.inf:
                raise ValueError(f"Solvent phase {name!r} must have infinite initial amount")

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
