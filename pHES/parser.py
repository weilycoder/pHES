import math
from os import PathLike

import pyjson5

from .constraints import validate_charge_balance
from .grid import IndependentVariable, default_variable_label, point_count
from .models import Adjuster, Phase, Reaction, Species, require_type

_MISSING = object()


def _parse_grid(raw: object, label: str) -> tuple[float, float, float]:
    grid = require_type(raw, list, f"{label} grid")
    if len(grid) != 3:
        raise ValueError(f"{label} grid must be [minimum, maximum, step]")
    minimum = require_type(grid[0], float, f"minimum {label}")
    maximum = require_type(grid[1], float, f"maximum {label}")
    step = require_type(grid[2], float, f"{label} step size")
    point_count(minimum, maximum, step, label=label)
    return minimum, maximum, step


class EquilibriumInput:
    def __init__(self, input_file: str | PathLike[str]):
        with open(input_file, "r", encoding="utf-8") as f:
            data = pyjson5.loads(f.read())
        require_type(data, dict, "input root")

        legacy = [key for key in ("totals", "Kw") if key in data]
        if legacy:
            raise ValueError(
                f"Legacy fields {', '.join(legacy)} are no longer supported; "
                "use initial_amounts and explicit phases, including an excess phase for water"
            )

        self.species: dict[str, Species] = {}
        for name, value in require_type(data.pop("species"), dict, "species").items():
            require_type(name, str, "species name")
            definition = require_type(value, dict, "species definition")
            unexpected = set(definition) - {"charge"}
            if unexpected:
                raise ValueError(
                    "Unexpected keys in species definition: "
                    + ", ".join(sorted(unexpected))
                )
            self.species[name] = Species(**definition)

        self.reactions: list[Reaction] = []
        for value in require_type(data.pop("reactions"), list, "reactions"):
            definition = require_type(value, dict, "reaction definition")
            unexpected = set(definition) - {"k", "nu"}
            if unexpected:
                raise ValueError(
                    "Unexpected keys in reaction definition: "
                    + ", ".join(sorted(unexpected))
                )
            self.reactions.append(Reaction(**definition))

        self.phases: dict[str, Phase] = {}
        for name, value in require_type(data.pop("phases"), dict, "phases").items():
            require_type(name, str, "phase name")
            definition = require_type(value, dict, "phase definition")
            unexpected = set(definition) - {"k", "nu"}
            if unexpected:
                raise ValueError(
                    "Unexpected keys in phase definition: "
                    + ", ".join(sorted(unexpected))
                )
            self.phases[name] = Phase(**definition)
        collisions = set(self.species) & set(self.phases)
        if collisions:
            raise ValueError(
                "Names cannot be both species and phases: "
                + ", ".join(sorted(collisions))
            )

        raw_amounts = require_type(data.pop("initial_amounts"), dict, "initial amounts")
        self.initial_amounts: dict[str, float] = {}
        for name, value in raw_amounts.items():
            require_type(name, str, "initial amount name")
            if name not in self.species and name not in self.phases:
                raise ValueError(
                    f"Initial amount refers to unknown species or phase: {name!r}"
                )
            if type(value) is str:
                if value != "inf":
                    raise ValueError(
                        f'Initial amount for {name!r} must be a finite float or "inf"'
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
                        'Initial amounts must be finite and non-negative floats, or "inf" for a phase'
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

        self.adjusters: dict[str, Adjuster] = {}
        raw_adjusters = data.pop("adjusters", _MISSING)
        if raw_adjusters is not _MISSING:
            adjusters = require_type(raw_adjusters, dict, "adjusters")
            unexpected = set(adjusters) - {"decrease", "increase"}
            if unexpected:
                raise ValueError(
                    "Unexpected keys in adjusters definition: "
                    + ", ".join(sorted(unexpected))
                )
            for side in ("decrease", "increase"):
                if side not in adjusters:
                    continue
                self.adjusters[side] = self._parse_adjuster(side, adjusters[side])
            names = [adjuster.name for adjuster in self.adjusters.values()]
            duplicates = sorted({name for name in names if names.count(name) > 1})
            if duplicates:
                raise ValueError(
                    "Adjuster names must be unique: " + ", ".join(duplicates)
                )

        if "independent_variable" not in data:
            unexpected = ", ".join(sorted(data))
            message = "Input must define independent_variable"
            if unexpected:
                message += f"; unexpected keys in input file: {unexpected}"
            raise ValueError(message)
        raw_variable = require_type(
            data.pop("independent_variable"), dict, "independent variable definition"
        )
        unexpected = set(raw_variable) - {"species", "label", "grid"}
        if unexpected:
            raise ValueError(
                "Unexpected keys in independent variable definition: "
                + ", ".join(sorted(unexpected))
            )
        if "species" not in raw_variable:
            raise ValueError("Independent variable definition needs species")
        species = require_type(
            raw_variable.pop("species"), str, "independent variable species"
        )
        if species not in self.species:
            raise ValueError(
                f"Independent variable species is not declared: {species!r}"
            )
        label = require_type(
            raw_variable.pop("label", default_variable_label(species)),
            str,
            "independent variable label",
        )
        if not label.strip():
            raise ValueError("Independent variable label must not be empty")
        if "grid" not in raw_variable:
            raise ValueError("Independent variable definition needs grid")
        grid = _parse_grid(raw_variable.pop("grid"), label)
        self.independent_variable = IndependentVariable(
            species=species, label=label, grid=grid
        )

        raw_display = data.pop("display", _MISSING)
        if raw_display is _MISSING:
            self.display = {"log": tuple(self.species), "linear": ()}
        else:
            display = require_type(raw_display, dict, "display")
            unexpected = set(display) - {"log", "linear"}
            if unexpected:
                raise ValueError(
                    "Unexpected keys in display definition: "
                    + ", ".join(sorted(unexpected))
                )
            parsed = {
                scale: self._parse_display_entries(display.get(scale, []), scale)
                for scale in ("log", "linear")
            }
            names = parsed["log"] + parsed["linear"]
            if not names:
                raise ValueError("Display must contain at least one species or phase")
            duplicates = sorted({name for name in names if names.count(name) > 1})
            if duplicates:
                raise ValueError(
                    "Display contains duplicates: " + ", ".join(duplicates)
                )
            self.display = parsed

        self.mark_initial = require_type(
            data.pop("mark_initial", False), bool, "mark_initial"
        )

        if data:
            raise ValueError(f"Unexpected keys in input file: {', '.join(data.keys())}")

        validate_charge_balance(
            self.species,
            self.reactions,
            self.phases,
            self.initial_amounts,
            self.adjusters,
        )

    def _parse_display_entries(self, raw: object, scale: str) -> tuple[str, ...]:
        display = require_type(raw, list, f"display {scale}")
        for name in display:
            require_type(name, str, "display name")
            if name not in self.species and name not in self.phases:
                raise ValueError(
                    f"Display entry is not a declared species or pure phase: {name!r}"
                )
            if name in self.phases and math.isinf(self.initial_amounts[name]):
                raise ValueError(f"Display contains an excess phase: {name!r}")
        return tuple(display)

    def _parse_adjuster(self, side: str, raw: object) -> Adjuster:
        definition = require_type(raw, dict, f"{side} adjuster")
        unexpected = set(definition) - {"name", "additions"}
        if unexpected:
            raise ValueError(
                f"Unexpected keys in {side} adjuster definition: "
                + ", ".join(sorted(unexpected))
            )
        if "name" not in definition:
            raise ValueError(f"{side} adjuster definition needs name")
        name = require_type(definition["name"], str, f"{side} adjuster name")
        if "additions" not in definition:
            raise ValueError(f"{side} adjuster definition needs additions")
        raw_additions = require_type(
            definition["additions"], dict, f"{side} adjuster additions"
        )
        additions: dict[str, int] = {}
        for species_name, coefficient in raw_additions.items():
            require_type(species_name, str, "adjuster addition species")
            if species_name not in self.species:
                if species_name in self.phases:
                    raise ValueError(
                        f"{side} adjuster additions must use aqueous species, "
                        f"not a phase: {species_name!r}"
                    )
                raise ValueError(
                    f"{side} adjuster additions reference unknown aqueous "
                    f"species: {species_name!r}"
                )
            value = require_type(coefficient, int, "adjuster addition coefficient")
            if value <= 0:
                raise ValueError(
                    "Adjuster addition coefficients must be positive integers"
                )
            additions[species_name] = value
        return Adjuster(name=name, additions=additions)
