import math

import numpy as np
from scipy.optimize import least_squares

from .constraints import H_PLUS, OH_MINUS, validate_constraints
from .grid import ph_point_count
from .parser import EquilibriumInput

MIN_LOG_CONCENTRATION = -700.0
MAX_LOG_CONCENTRATION = 700.0


class EquilibriumSolver:
    def __init__(self, equilibrium: EquilibriumInput):
        self.equilibrium = equilibrium
        if equilibrium.kw <= 0:
            raise ValueError("Kw must be positive")

        self._zero_species, self.unknowns = validate_constraints(
            equilibrium.species, equilibrium.reactions, equilibrium.totals
        )
        reactions = list(equilibrium.reactions.items())
        species_count = len(self.unknowns)
        self._reaction_a = np.array(
            [[r.nu.get(name, 0) for name in self.unknowns] for _, r in reactions],
            dtype=float,
        ).reshape((len(reactions), species_count))
        self._reaction_log_k = np.array(
            [math.log(r.k) for _, r in reactions], dtype=float
        )
        self._reaction_h = np.array(
            [r.nu.get(H_PLUS, 0) for _, r in reactions], dtype=float
        )
        self._reaction_oh = np.array(
            [r.nu.get(OH_MINUS, 0) for _, r in reactions], dtype=float
        )

        components = list(equilibrium.totals)
        self._totals = np.array(
            [equilibrium.totals[c] for c in components], dtype=float
        )
        if np.any(self._totals < 0):
            raise ValueError("Total concentrations must be non-negative")
        self._total_scales = np.where(self._totals > 0, self._totals, 1.0)
        self._mass_a = np.array(
            [
                [
                    equilibrium.species[name].components.get(component, 0)
                    for name in self.unknowns
                ]
                for component in components
            ],
            dtype=float,
        ).reshape((len(components), species_count))

    def ph_values(self) -> list[float]:
        ph_min, ph_max, ph_step = self.equilibrium.ph
        count = ph_point_count(ph_min, ph_max, ph_step)
        return [ph_min + i * ph_step for i in range(count)]

    def solve_at(self, ph: float) -> dict[str, float]:
        concentrations, _ = self._solve(ph, self._initial_guess())
        return concentrations

    def solve(self) -> dict[float, dict[str, float]]:
        results: dict[float, dict[str, float]] = {}
        x: np.ndarray | None = None
        for ph in self.ph_values():
            try:
                concentrations, x = self._solve(
                    ph, x if x is not None else self._initial_guess()
                )
            except RuntimeError:
                concentrations, x = self._solve(ph, self._initial_guess())
            results[ph] = concentrations
        return results

    def _solve(self, ph: float, x0: np.ndarray) -> tuple[dict[str, float], np.ndarray]:
        if not self.unknowns:
            if float(np.max(np.abs(self._residual(x0, ph)), initial=0.0)) > 1e-8:
                raise RuntimeError(f"Failed to converge at pH {ph}")
            return {
                name: 0.0
                for name in self.equilibrium.species
                if name in self._zero_species
            }, x0

        result = least_squares(
            lambda x: self._residual(x, ph),
            x0,
            method="trf",
            bounds=(MIN_LOG_CONCENTRATION, MAX_LOG_CONCENTRATION),
            xtol=1e-12,
            ftol=1e-12,
            gtol=1e-12,
            max_nfev=2000,
        )
        residual = self._residual(result.x, ph)
        if not np.all(np.isfinite(residual)) or float(np.max(np.abs(residual))) > 1e-8:
            raise RuntimeError(f"Failed to converge at pH {ph}")

        solved = {name: float(np.exp(result.x[i])) for i, name in enumerate(self.unknowns)}
        concentrations = {
            name: 0.0 if name in self._zero_species else solved[name]
            for name in self.equilibrium.species
            if name not in (H_PLUS, OH_MINUS)
        }
        return concentrations, result.x

    def _residual(self, x: np.ndarray, ph: float) -> np.ndarray:
        log_h = -ph * math.log(10.0)
        log_oh = math.log(self.equilibrium.kw) - log_h
        rhs = self._reaction_log_k - (
            self._reaction_h * log_h + self._reaction_oh * log_oh
        )
        equilibrium_residual = self._reaction_a @ x - rhs
        mass_residual = (self._mass_a @ np.exp(x) - self._totals) / self._total_scales
        return np.concatenate((equilibrium_residual, mass_residual))

    def _initial_guess(self) -> np.ndarray:
        guess = np.empty(len(self.unknowns))
        for i, name in enumerate(self.unknowns):
            components = self.equilibrium.species[name].components
            scales = [
                self.equilibrium.totals[c] / n for c, n in components.items() if n > 0
            ]
            if scales:
                concentration = min(scales)
                guess[i] = (
                    math.log(concentration)
                    if concentration > 0
                    else math.log(1e-300)
                )
            else:
                guess[i] = 0.0
            if not MIN_LOG_CONCENTRATION < guess[i] < MAX_LOG_CONCENTRATION:
                raise ValueError(
                    f"Initial concentration for {name!r} is outside solver range"
                )
        return guess
