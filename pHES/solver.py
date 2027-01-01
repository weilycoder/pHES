"""Solve aqueous equilibria with finite pure phases and excess-phase reservoirs."""

import itertools
import math
from collections import deque
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import least_squares

from .constraints import (
    EquilibriumConstraints,
    validate_charge_balance_constraints,
    validate_constraints,
)
from .grid import point_count
from .parser import EquilibriumInput

MIN_LOG_CONCENTRATION = -700.0
MAX_LOG_CONCENTRATION = 700.0
ACCEPTANCE_TOLERANCE = 1e-8
SATURATION_TOLERANCE = 1e-8
PHASE_AMOUNT_RELATIVE_TOLERANCE = 1e-10
EXHAUSTIVE_ACTIVE_SET_LIMIT = 10
ZERO_INVENTORY_SCALE = 1e-150
ZERO_MATERIAL_GUESS = -400.0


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
    saturation_index: float


@dataclass(frozen=True)
class EquilibriumState:
    """Aqueous concentrations and pure-phase states at one coordinate value."""

    value: float
    variable: str
    concentrations: dict[str, float]
    phases: dict[str, PhaseState]


class _EquilibriumEngine:
    """Solve one equality and complementarity system for a fixed constraint set."""

    def __init__(
        self,
        equilibrium: EquilibriumInput,
        constraints: EquilibriumConstraints,
        *,
        fixed_species: str | None,
        variable_label: str,
    ):
        self.equilibrium = equilibrium
        self._constraints = constraints
        self.variable_label = variable_label
        self._fixed_species = fixed_species
        self.unknowns = list(self._constraints.unknown_species)
        self._unknown_index = {name: i for i, name in enumerate(self.unknowns)}
        self._possible = list(self._constraints.finite_phases)
        self._always_saturated = list(self._constraints.excess_phases)
        self._inventory = self._constraints.inventory
        self._inventory_scale = self._constraints.inventory_scale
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
        unknown_count = len(self.unknowns)

        species_index = {name: i for i, name in enumerate(species)}
        self._species_formula = self._constraints.species_formula[
            [species_index[name] for name in self.unknowns]
        ]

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
        phase_index = {name: i for i, name in enumerate(phases)}
        self._phase_formula = self._constraints.phase_formula[
            [phase_index[name] for name in self._possible]
        ]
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

        balance_rows = self._inventory.shape[0]
        bottom = np.zeros((balance_rows, unknown_count + phase_count))
        bottom[:, :unknown_count] = self._species_formula.T
        for index, name in enumerate(active_names):
            row = self._possible.index(name)
            bottom[:, unknown_count + index] = self._phase_formula[row]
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

    def _initial_log_guess(
        self, formula_row: np.ndarray, initial_amount: float
    ) -> float:
        candidates: list[float] = []
        if math.isfinite(initial_amount) and initial_amount > 0:
            candidates.append(math.log(initial_amount))
        for coefficient, scale in zip(formula_row, self._inventory_scale):
            if abs(coefficient) > 1e-12 and scale > 0:
                candidates.append(math.log(scale / abs(coefficient)))
        if candidates:
            return min(candidates)
        if np.any(np.abs(formula_row) > 1e-12):
            return ZERO_MATERIAL_GUESS
        return -20.0

    def _default_guess(
        self, value: float | None, active: frozenset[str]
    ) -> np.ndarray:
        values: list[float] = []
        for index, name in enumerate(self.unknowns):
            initial_amount = self.equilibrium.initial_amounts.get(name, 0.0)
            value = self._initial_log_guess(
                self._species_formula[index], initial_amount
            )
            if not MIN_LOG_CONCENTRATION < value < MAX_LOG_CONCENTRATION:
                raise ValueError(
                    f"Initial concentration for {name!r} is outside solver range"
                )
            values.append(value)
        for index, name in enumerate(self._possible):
            if name not in active:
                continue
            initial_amount = self.equilibrium.initial_amounts.get(name, 0.0)
            value = self._initial_log_guess(
                self._phase_formula[index], initial_amount
            )
            if not MIN_LOG_CONCENTRATION < value < MAX_LOG_CONCENTRATION:
                raise ValueError(f"Initial amount for phase {name!r} is outside solver range")
            values.append(value)
        return np.array(values, dtype=float)

    def _fixed_log_concentration(self, value: float | None) -> float:
        if self._fixed_species is None:
            return 0.0
        if value is None:
            raise ValueError("A fixed-species solve requires an independent variable value")
        return -value * math.log(10.0)

    def _guess(
        self,
        value: float | None,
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

    def _residual_function(
        self, value: float | None, active: frozenset[str]
    ):
        unknown_count = len(self.unknowns)
        active_names = [name for name in self._possible if name in active]
        saturated = [*self._always_saturated, *active_names]
        log_fixed = self._fixed_log_concentration(value)
        formula = (
            self._phase_formula[
                [self._possible.index(name) for name in active_names]
            ]
            if active_names
            else np.zeros((0, self._inventory.shape[0]))
        )
        fixed_scales = self._inventory_scale
        fixed = fixed_scales > 0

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
                else np.zeros(self._inventory.shape[0])
            )
            numerator = aqueous_material + phase_material - self._inventory
            terms = (
                np.abs(self._species_formula).T @ concentrations
                + np.abs(formula).T @ amounts
            )
            # Fixed inventory scales avoid a vanishing gradient when a large
            # finite amount collapses towards zero. Directions without any
            # finite material use their present material terms plus a small
            # floor, allowing zero-concentration limits without pruning.
            balance_terms = np.empty_like(numerator)
            balance_terms[fixed] = numerator[fixed] / fixed_scales[fixed]
            balance_terms[~fixed] = numerator[~fixed] / (
                terms[~fixed] + ZERO_INVENTORY_SCALE
            )
            return np.concatenate(
                (reaction_terms - self._reaction_log_k, saturation_terms, balance_terms)
            )

        return residual

    def _solve_equality(
        self,
        value: float | None,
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
            if initial.size == 0:
                final_residual = residual(initial)
                if (
                    np.all(np.isfinite(final_residual))
                    and float(np.max(np.abs(final_residual), initial=0.0))
                    <= ACCEPTANCE_TOLERANCE
                ):
                    return np.array([], dtype=float), {}
                continue
            try:
                result = least_squares(
                    residual,
                    initial,
                    method="trf",
                    bounds=(MIN_LOG_CONCENTRATION, MAX_LOG_CONCENTRATION),
                    xtol=1e-15,
                    ftol=1e-15,
                    gtol=1e-15,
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
        self, name: str, value: float | None, x: np.ndarray
    ) -> float:
        unknown_count = len(self.unknowns)
        log_fixed = self._fixed_log_concentration(value)
        return float(
            self._phase_a[name] @ x[:unknown_count]
            + self._phase_fixed[name] * log_fixed
            - self._phase_log_k[name]
        )

    def _solve_point(
        self,
        value: float | None,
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
        if value is None:
            location = "for the closed system with no added acid or base"
        else:
            location = f"at {self.variable_label} {value}"
        raise RuntimeError(
            f"No feasible constrained equilibrium {location}: {detail}"
        )

    def _build_state(
        self, value: float | None, active: frozenset[str], x: np.ndarray
    ) -> EquilibriumState:
        species = self.equilibrium.species
        phases = self.equilibrium.phases
        unknown_count = len(self.unknowns)
        log_fixed = self._fixed_log_concentration(value)

        concentrations: dict[str, float] = {}
        if self._fixed_species is None:
            if value is None:
                variable_species = self.equilibrium.independent_variable.species
                value = -x[self._unknown_index[variable_species]] / math.log(10.0)
            for name in species:
                concentrations[name] = float(math.exp(x[self._unknown_index[name]]))
        else:
            for name in species:
                if name == self._fixed_species:
                    try:
                        concentrations[name] = math.exp(log_fixed)
                    except OverflowError:
                        concentrations[name] = math.inf
                elif name in self._unknown_index:
                    concentrations[name] = float(
                        math.exp(x[self._unknown_index[name]])
                    )
                else:
                    concentrations[name] = 0.0

        phase_states: dict[str, PhaseState] = {}
        for name in phases:
            saturation_index = self._saturation_index_from_vector(name, value, x)
            if name in self._constraints.excess_phases:
                phase_states[name] = PhaseState("excess", None, saturation_index)
                continue
            if name in active:
                index = self._possible.index(name)
                amount = float(math.exp(x[unknown_count + index]))
                phase_states[name] = PhaseState("present", amount, saturation_index)
                continue
            initial = self.equilibrium.initial_amounts[name]
            status: Literal["absent", "exhausted"] = (
                "exhausted" if initial > 0 else "absent"
            )
            phase_states[name] = PhaseState(status, 0.0, saturation_index)

        assert value is not None
        return EquilibriumState(
            value=value,
            variable=self.variable_label,
            concentrations=concentrations,
            phases=phase_states,
        )


class EquilibriumSolver(_EquilibriumEngine):
    """Solve the configured external-variable scan or the closed initial system."""

    def __init__(self, equilibrium: EquilibriumInput):
        self.equilibrium = equilibrium
        self.variable = equilibrium.independent_variable
        self._fixed_species = self.variable.species
        constraints = validate_constraints(
            equilibrium.species,
            equilibrium.reactions,
            equilibrium.phases,
            equilibrium.initial_amounts,
            fixed_species=self._fixed_species,
        )
        super().__init__(
            equilibrium,
            constraints,
            fixed_species=self._fixed_species,
            variable_label=self.variable.label,
        )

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

    def solve_initial(self) -> EquilibriumState:
        """Solve the single closed-system equilibrium with no added acid or base."""
        state = _ClosedSystemSolver(self.equilibrium).solve()
        coordinates = self.variable_values()
        minimum, maximum = coordinates[0], coordinates[-1]
        tolerance = 1e-12 * max(1.0, abs(minimum), abs(maximum))
        if state.value < minimum - tolerance or state.value > maximum + tolerance:
            raise ValueError(
                f"Initial {state.variable} {state.value:g} is outside the scanned "
                f"{self.variable_label} range [{minimum:g}, {maximum:g}]"
            )
        return state


class _ClosedSystemSolver(_EquilibriumEngine):
    def __init__(self, equilibrium: EquilibriumInput):
        constraints = validate_charge_balance_constraints(
            equilibrium.species,
            equilibrium.reactions,
            equilibrium.phases,
            equilibrium.initial_amounts,
        )
        super().__init__(
            equilibrium,
            constraints,
            fixed_species=None,
            variable_label=equilibrium.independent_variable.label,
        )

    def solve(self) -> EquilibriumState:
        state, _, _ = self._solve_point(None, None, ())
        return state
