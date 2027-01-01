"""Solve aqueous equilibria with finite pure phases, reservoirs, and solvent ionization."""

import itertools
import math
from collections import deque
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import least_squares

from .constraints import EquilibriumConstraints, validate_constraints
from .grid import point_count
from .parser import EquilibriumInput

MIN_LOG_CONCENTRATION = -700.0
MAX_LOG_CONCENTRATION = 700.0
ACCEPTANCE_TOLERANCE = 1e-8
SATURATION_TOLERANCE = 1e-8
PHASE_AMOUNT_RELATIVE_TOLERANCE = 1e-10
EXHAUSTIVE_ACTIVE_SET_LIMIT = 10


@dataclass(frozen=True)
class PhaseState:
    """The equilibrium state of one declared pure phase.

    ``amount`` is the residual amount per litre of solution for a finite phase
    and ``None`` for an always-present excess phase. Saturation indices use
    natural logarithms. An absent finite phase may have a positive index within
    the numerical saturation tolerance.
    """

    status: Literal["present", "exhausted", "absent", "excess"]
    amount: float | None
    saturation_index: float | None


@dataclass(frozen=True)
class EquilibriumState:
    """Aqueous concentrations and pure-phase states at one coordinate value."""

    value: float
    variable: str
    concentrations: dict[str, float]
    phases: dict[str, PhaseState]


class EquilibriumSolver:
    def __init__(self, equilibrium: EquilibriumInput):
        self.equilibrium = equilibrium
        self.variable = equilibrium.independent_variable
        self.variable_label = self.variable.label
        self._fixed_species = self.variable.species
        self._constraints: EquilibriumConstraints = validate_constraints(
            equilibrium.species,
            equilibrium.reactions,
            equilibrium.phases,
            equilibrium.initial_amounts,
            fixed_species=self._fixed_species,
        )
        self.unknowns = list(self._constraints.unknown_species)
        self._unknown_index = {name: i for i, name in enumerate(self.unknowns)}
        self._component_index = {
            name: i for i, name in enumerate(self._constraints.components)
        }
        self._possible = list(self._constraints.possible_finite_phases)
        self._always_saturated = [
            *self._constraints.excess_phases,
            *self._constraints.solvent_phases,
        ]
        self._inventory = self._constraints.inventory
        self._nullspace = self._constraints.nullspace
        self._build_arrays()

        finite_count = len(self._possible)
        if finite_count <= EXHAUSTIVE_ACTIVE_SET_LIMIT:
            self._sufficient_sets: set[frozenset[str]] | None = set()
            for size in range(finite_count + 1):
                for names in itertools.combinations(self._possible, size):
                    active = frozenset(names)
                    if self._is_structurally_sufficient(active):
                        self._sufficient_sets.add(active)
            if not self._sufficient_sets:
                raise ValueError(
                    "Insufficient independent equilibrium constraints for every possible "
                    "finite-phase state; add reactions, independent initial amounts, or phases"
                )
        else:
            self._sufficient_sets = None

    def _build_arrays(self) -> None:
        species = self.equilibrium.species
        reactions = self.equilibrium.reactions
        phases = self.equilibrium.phases
        component_count = len(self._constraints.components)
        unknown_count = len(self.unknowns)

        self._species_formula = np.zeros(
            (unknown_count, component_count), dtype=float
        )
        for row, name in enumerate(self.unknowns):
            for component, count in species[name].components.items():
                self._species_formula[row, self._component_index[component]] = count

        reaction_items = list(reactions.items())
        self._reaction_a = np.zeros((len(reaction_items), unknown_count), dtype=float)
        self._reaction_fixed = np.zeros(len(reaction_items), dtype=float)
        self._reaction_log_k = np.zeros(len(reaction_items), dtype=float)
        for row, (_, reaction) in enumerate(reaction_items):
            for name, coefficient in reaction.nu.items():
                if name == self._fixed_species:
                    self._reaction_fixed[row] = coefficient
                else:
                    self._reaction_a[row, self._unknown_index[name]] = coefficient
            self._reaction_log_k[row] = math.log(reaction.k)

        self._phase_a: dict[str, np.ndarray] = {}
        self._phase_fixed: dict[str, float] = {}
        self._phase_log_k: dict[str, float] = {}
        self._phase_formula = np.zeros(
            (len(self._possible), component_count), dtype=float
        )
        for name, phase in phases.items():
            coefficients = np.zeros(unknown_count, dtype=float)
            for participant, coefficient in phase.nu.items():
                if participant == name:
                    continue
                if participant == self._fixed_species:
                    self._phase_fixed[name] = coefficient
                elif participant in self._unknown_index:
                    coefficients[self._unknown_index[participant]] = coefficient
            self._phase_a[name] = coefficients
            self._phase_fixed.setdefault(name, 0.0)
            self._phase_log_k[name] = math.log(phase.k)

        for row, name in enumerate(self._possible):
            for component, count in phases[name].components.items():
                self._phase_formula[row, self._component_index[component]] = count

    def _structural_matrix(self, active: frozenset[str]) -> np.ndarray:
        """Jacobian pattern with respect to log concentrations and phase amounts."""
        unknown_count = len(self.unknowns)
        active_names = [name for name in self._possible if name in active]
        phase_count = len(active_names)
        saturated = [*self._always_saturated, *active_names]

        top = np.zeros(
            (
                len(self.equilibrium.reactions) + len(saturated),
                unknown_count + phase_count,
            )
        )
        top[: len(self.equilibrium.reactions), :unknown_count] = self._reaction_a
        for offset, name in enumerate(saturated, start=len(self.equilibrium.reactions)):
            top[offset, :unknown_count] = self._phase_a[name]

        balance_rows = self._nullspace.shape[1]
        bottom = np.zeros((balance_rows, unknown_count + phase_count))
        bottom[:, :unknown_count] = self._nullspace.T @ self._species_formula.T
        for index, name in enumerate(active_names):
            row = self._possible.index(name)
            bottom[:, unknown_count + index] = (
                self._nullspace.T @ self._phase_formula[row]
            )
        return np.vstack((top, bottom))

    def _is_structurally_sufficient(self, active: frozenset[str]) -> bool:
        matrix = self._structural_matrix(active)
        columns = matrix.shape[1]
        if columns == 0:
            return True
        rank = int(np.linalg.matrix_rank(matrix))
        return rank == columns

    def _has_sufficient_constraints(self, active: frozenset[str]) -> bool:
        if self._sufficient_sets is not None:
            return active in self._sufficient_sets
        return self._is_structurally_sufficient(active)

    def variable_values(self) -> list[float]:
        minimum, maximum, step = self.variable.grid
        count = point_count(minimum, maximum, step, label=self.variable_label)
        return [minimum + i * step for i in range(count)]

    def solve_at(self, value: float) -> EquilibriumState:
        """Solve one coordinate value without reusing a previous solution."""
        state, _, _ = self._solve_point(value, None, ())
        return state

    def solve(self) -> dict[float, EquilibriumState]:
        """Solve the full grid, reusing each solution as the next initial guess."""
        results: dict[float, EquilibriumState] = {}
        previous_warm: dict[str, float] | None = None
        previous_active: tuple[str, ...] = ()
        for value in self.variable_values():
            try:
                state, previous_warm, previous_active = self._solve_point(
                    value, previous_warm, previous_active
                )
            except RuntimeError:
                state, previous_warm, previous_active = self._solve_point(value, None, ())
            results[value] = state
        return results

    def _default_guess(self, value: float, active: frozenset[str]) -> np.ndarray:
        values: list[float] = []
        for name in self.unknowns:
            scales = [
                self._inventory[self._component_index[component]] / count
                for component, count in self.equilibrium.species[name].components.items()
                if self._inventory[self._component_index[component]] > 0
            ]
            value = math.log(min(scales)) if scales else -20.0
            if not MIN_LOG_CONCENTRATION < value < MAX_LOG_CONCENTRATION:
                raise ValueError(
                    f"Initial concentration for {name!r} is outside solver range"
                )
            values.append(value)
        for name in self._possible:
            if name not in active:
                continue
            scales = [
                self._inventory[self._component_index[component]] / count
                for component, count in self.equilibrium.phases[name].components.items()
                if count > 0 and self._inventory[self._component_index[component]] > 0
            ]
            value = math.log(min(scales)) if scales else -20.0
            if not MIN_LOG_CONCENTRATION < value < MAX_LOG_CONCENTRATION:
                raise ValueError(f"Initial amount for phase {name!r} is outside solver range")
            values.append(value)
        return np.array(values, dtype=float)

    def _guess(
        self,
        value: float,
        active: frozenset[str],
        warm: dict[str, float] | None,
    ) -> np.ndarray:
        values = self._default_guess(value, active)
        if warm is None:
            return values
        for i, name in enumerate(self.unknowns):
            if name in warm:
                values[i] = warm[name]
        offset = len(self.unknowns)
        for j, name in enumerate(name for name in self._possible if name in active):
            if name in warm:
                values[offset + j] = warm[name]
        return values

    def _residual_function(self, value: float, active: frozenset[str]):
        unknown_count = len(self.unknowns)
        active_names = [name for name in self._possible if name in active]
        saturated = [*self._always_saturated, *active_names]
        log_fixed = -value * math.log(10.0)
        formula = (
            self._phase_formula[
                [self._possible.index(name) for name in active_names]
            ]
            if active_names
            else np.zeros((0, len(self._constraints.components)))
        )
        column_norms = np.abs(self._nullspace.T)
        fixed_scales = column_norms @ np.abs(self._inventory)

        def residual(x: np.ndarray) -> np.ndarray:
            log_concentrations = x[:unknown_count]
            concentrations = np.exp(log_concentrations)
            amounts = np.exp(x[unknown_count:]) if active_names else np.zeros(0)
            reaction_terms = (
                self._reaction_a @ log_concentrations
                + self._reaction_fixed * log_fixed
            )
            saturation_terms = np.array(
                [
                    self._phase_a[name] @ log_concentrations
                    + self._phase_fixed[name] * log_fixed
                    - self._phase_log_k[name]
                    for name in saturated
                ],
                dtype=float,
            )
            aqueous_material = self._species_formula.T @ concentrations
            phase_material = (
                formula.T @ amounts
                if active_names
                else np.zeros(len(self._constraints.components))
            )
            numerator = self._nullspace.T @ (
                aqueous_material + phase_material - self._inventory
            )
            terms = column_norms @ (
                np.abs(self._inventory) + aqueous_material + phase_material
            )
            # Fixed inventory scales avoid a vanishing gradient when a large
            # finite amount collapses towards zero. Zero-inventory directions
            # have no such amount; their residual is scaled by present terms.
            fixed = fixed_scales > 0
            balance_terms = np.empty_like(numerator)
            balance_terms[fixed] = numerator[fixed] / fixed_scales[fixed]
            balance_terms[~fixed] = numerator[~fixed] / np.maximum(
                terms[~fixed], np.finfo(float).tiny
            )
            return np.concatenate(
                (reaction_terms - self._reaction_log_k, saturation_terms, balance_terms)
            )

        return residual

    def _solve_equality(
        self,
        value: float,
        active: frozenset[str],
        warm: dict[str, float] | None,
    ) -> tuple[np.ndarray, dict[str, float]] | None:
        residual = self._residual_function(value, active)
        warm_guess = self._guess(value, active, warm)
        default_guess = self._guess(value, active, None)
        attempts = [warm_guess]
        if not np.array_equal(warm_guess, default_guess):
            attempts.append(default_guess)
        for initial in attempts:
            if not np.all(np.isfinite(residual(initial))):
                continue
            try:
                result = least_squares(
                    residual,
                    initial,
                    method="trf",
                    bounds=(MIN_LOG_CONCENTRATION, MAX_LOG_CONCENTRATION),
                    xtol=1e-12,
                    ftol=1e-12,
                    gtol=1e-12,
                    max_nfev=4000,
                )
            except (ValueError, np.linalg.LinAlgError):
                continue
            final_residual = residual(result.x)
            if not np.all(np.isfinite(final_residual)):
                continue
            if (
                float(np.max(np.abs(final_residual), initial=0.0))
                > ACCEPTANCE_TOLERANCE
            ):
                continue
            unknown_count = len(self.unknowns)
            active_names = [name for name in self._possible if name in active]
            values = {
                name: float(result.x[i]) for i, name in enumerate(self.unknowns)
            }
            values.update(
                {
                    name: float(result.x[unknown_count + i])
                    for i, name in enumerate(active_names)
                }
            )
            return np.array(result.x, dtype=float), values
        return None

    def _saturation_index_from_vector(
        self, name: str, value: float, x: np.ndarray
    ) -> float:
        unknown_count = len(self.unknowns)
        log_fixed = -value * math.log(10.0)
        return float(
            self._phase_a[name] @ x[:unknown_count]
            + self._phase_fixed[name] * log_fixed
            - self._phase_log_k[name]
        )

    def _solve_point(
        self,
        value: float,
        warm: dict[str, float] | None,
        previous_active: tuple[str, ...],
    ) -> tuple[EquilibriumState, dict[str, float], tuple[str, ...]]:
        finite = self._possible
        previous = frozenset(name for name in previous_active if name in finite)
        queue: deque[frozenset[str]] = deque(
            [previous, frozenset(), frozenset(finite)]
        )
        seen: set[frozenset[str]] = set()
        attempted: list[str] = []

        def inspect(
            active: frozenset[str],
        ) -> tuple[
            frozenset[str] | None,
            tuple[np.ndarray, dict[str, float]] | None,
            list[frozenset[str]],
        ]:
            seen.add(active)
            if not self._has_sufficient_constraints(active):
                attempted.append(
                    "structurally insufficient active phases " + str(sorted(active))
                )
                neighbours = [
                    active | {name} for name in finite if name not in active
                ]
                if active:
                    neighbours.extend(active - {name} for name in active)
                return None, None, neighbours
            solution = self._solve_equality(value, active, warm)
            if solution is None:
                attempted.append(
                    "no converged equality solution for " + str(sorted(active))
                )
                return None, None, []
            x, values = solution
            missing = [
                name
                for name in finite
                if name not in active
                and self._saturation_index_from_vector(name, value, x)
                > SATURATION_TOLERANCE
            ]
            unknown_count = len(self.unknowns)
            concentrations = np.exp(x[:unknown_count])
            amounts = np.exp(x[unknown_count:])
            aqueous_material = self._species_formula.T @ concentrations
            scale = max(
                float(np.max(np.abs(self._inventory), initial=0.0)),
                float(np.max(aqueous_material, initial=0.0)),
                float(np.max(amounts, initial=0.0)),
                np.finfo(float).tiny,
            )
            vanished = [
                name
                for i, name in enumerate(name for name in finite if name in active)
                if amounts[i] <= PHASE_AMOUNT_RELATIVE_TOLERANCE * scale
            ]
            if not missing and not vanished:
                return active, (x, values), []
            neighbours: list[frozenset[str]] = []
            for name in missing:
                neighbours.append(active | {name})
            for name in vanished:
                neighbours.append(active - {name})
            if missing:
                neighbours.append(active | set(missing))
            if vanished:
                neighbours.append(active - set(vanished))
            if missing or vanished:
                neighbours.append((active - set(vanished)) | set(missing))
            return None, None, neighbours

        while queue:
            active = queue.popleft()
            if active in seen:
                continue
            feasible, solution, neighbours = inspect(active)
            if feasible is not None and solution is not None:
                x, values = solution
                return self._build_state(value, feasible, x), values, tuple(
                    name for name in finite if name in feasible
                )
            queue.extend(neighbours)

        if len(finite) <= EXHAUSTIVE_ACTIVE_SET_LIMIT:
            for size in range(len(finite) + 1):
                for names in itertools.combinations(finite, size):
                    active = frozenset(names)
                    if active in seen:
                        continue
                    feasible, solution, _ = inspect(active)
                    if feasible is not None and solution is not None:
                        x, values = solution
                        return self._build_state(value, feasible, x), values, tuple(
                            name for name in finite if name in feasible
                        )

        detail = attempted[-1] if attempted else "no phase assemblage was checked"
        raise RuntimeError(
            f"No feasible constrained equilibrium at {self.variable_label} "
            f"{value}: {detail}"
        )

    def _build_state(
        self, value: float, active: frozenset[str], x: np.ndarray
    ) -> EquilibriumState:
        species = self.equilibrium.species
        phases = self.equilibrium.phases
        unknown_count = len(self.unknowns)
        log_fixed = -value * math.log(10.0)

        concentrations: dict[str, float] = {}
        for name in species:
            if name == self._fixed_species:
                try:
                    concentrations[name] = math.exp(log_fixed)
                except OverflowError:
                    concentrations[name] = math.inf
            elif name in self._unknown_index:
                concentrations[name] = float(math.exp(x[self._unknown_index[name]]))
            else:
                concentrations[name] = 0.0

        phase_states: dict[str, PhaseState] = {}
        possible = set(self._possible)
        for name in phases:
            if name not in self._constraints.finite_phases:
                saturation_index = self._saturation_index_from_vector(name, value, x)
                phase_states[name] = PhaseState("excess", None, saturation_index)
                continue
            if name in active:
                index = self._possible.index(name)
                amount = float(math.exp(x[unknown_count + index]))
                saturation_index = self._saturation_index_from_vector(name, value, x)
                phase_states[name] = PhaseState("present", amount, saturation_index)
                continue
            saturation_index = (
                self._saturation_index_from_vector(name, value, x)
                if name in possible
                else None
            )
            initial = self.equilibrium.initial_amounts[name]
            status: Literal["absent", "exhausted"] = (
                "exhausted" if initial > 0 else "absent"
            )
            phase_states[name] = PhaseState(status, 0.0, saturation_index)

        return EquilibriumState(
            value=value,
            variable=self.variable_label,
            concentrations=concentrations,
            phases=phase_states,
        )
