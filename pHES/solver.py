"""Solve aqueous equilibria with finite pure phases and explicit adjusters."""

import itertools
import math
from collections import deque
from collections.abc import Iterator
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import least_squares, linprog

from .constraints import (
    EquilibriumConstraints,
    validate_charge_balance_constraints,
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
COORDINATE_RELATIVE_TOLERANCE = 1e-9
_DOSE_KEY = "__pHES_dose__"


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
    """Aqueous concentrations and pure-phase states at one coordinate value.

    ``adjuster`` is the display name of the reagent used to reach this state,
    or ``None`` for the closed zero-dose equilibrium. ``dose`` is the added
    amount of that reagent per litre of solution and is zero at the closed
    equilibrium.
    """

    value: float
    variable: str
    concentrations: dict[str, float]
    phases: dict[str, PhaseState]
    adjuster: str | None = None
    dose: float = 0.0

    @property
    def adjuster_name(self) -> str | None:
        return self.adjuster

    reagent = reagent_name = adjuster_name

    @property
    def adjuster_amount(self) -> float:
        return self.dose

    reagent_amount = adjuster_amount


class _EquilibriumEngine:
    """Solve one equality and complementarity system for a fixed constraint set."""

    def __init__(
        self,
        equilibrium: EquilibriumInput,
        constraints: EquilibriumConstraints,
        *,
        fixed_species: str | None,
        variable_label: str,
        reagent: dict[str, int] | None = None,
        adjuster_name: str | None = None,
    ):
        self.equilibrium = equilibrium
        self._constraints = constraints
        self.variable_label = variable_label
        self._fixed_species = fixed_species
        self._uses_dose = reagent is not None
        self._adjuster_name = adjuster_name
        self.unknowns = [
            name
            for name in self._constraints.unknown_species
            if name != self._fixed_species
        ]
        self._unknown_index = {name: i for i, name in enumerate(self.unknowns)}
        self._possible = list(self._constraints.finite_phases)
        self._always_saturated = list(self._constraints.excess_phases)
        self._inventory = self._constraints.inventory
        self._inventory_scale = self._constraints.inventory_scale
        self._build_arrays(reagent)

        if len(self._possible) <= EXHAUSTIVE_ACTIVE_SET_LIMIT:
            self._sufficient_sets = {
                active
                for active in self._active_sets()
                if self._is_structurally_sufficient(active)
            }
            if not self._sufficient_sets:
                raise ValueError(
                    "Insufficient independent equilibrium constraints for every possible "
                    "finite-phase state; add reactions, independent initial amounts, or phases"
                )
        else:
            self._sufficient_sets = None

    def _active_sets(self) -> Iterator[frozenset[str]]:
        for size in range(len(self._possible) + 1):
            for names in itertools.combinations(self._possible, size):
                yield frozenset(names)

    def _build_arrays(self, reagent: dict[str, int] | None) -> None:
        species = self.equilibrium.species
        reactions = self.equilibrium.reactions
        phases = self.equilibrium.phases
        unknown_count = len(self.unknowns)
        balance_rows = self._inventory.shape[0]

        species_index = {name: i for i, name in enumerate(species)}
        self._species_formula = self._constraints.species_formula[
            [species_index[name] for name in self.unknowns]
        ]
        if self._fixed_species is None:
            self._fixed_formula = np.zeros(balance_rows, dtype=float)
        else:
            self._fixed_formula = self._constraints.species_formula[
                species_index[self._fixed_species]
            ].copy()

        self._reaction_a = np.zeros((len(reactions), unknown_count))
        self._reaction_fixed = np.zeros(len(reactions))
        self._reaction_log_k = np.zeros(len(reactions))
        for row, reaction in enumerate(reactions):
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

        self._reagent_formula = np.zeros(balance_rows, dtype=float)
        self._reagent_abs = np.zeros(balance_rows, dtype=float)
        self._reagent_additions: dict[str, int] = dict(reagent or {})
        for name, coefficient in self._reagent_additions.items():
            row = self._constraints.species_formula[species_index[name]]
            self._reagent_formula += row * coefficient
            self._reagent_abs += np.abs(row) * coefficient

    def _structural_matrix(self, active: frozenset[str]) -> np.ndarray:
        """Jacobian pattern with respect to log concentrations, amounts, and dose."""
        unknown_count = len(self.unknowns)
        active_names = [name for name in self._possible if name in active]
        phase_count = len(active_names)
        columns = unknown_count + phase_count + int(self._uses_dose)
        saturated = [*self._always_saturated, *active_names]

        reaction_count = len(self.equilibrium.reactions)
        top = np.zeros((reaction_count + len(saturated), columns))
        top[:reaction_count, :unknown_count] = self._reaction_a
        for offset, name in enumerate(saturated, start=reaction_count):
            top[offset, :unknown_count] = self._phase_a[name]

        balance_rows = self._inventory.shape[0]
        bottom = np.zeros((balance_rows, columns))
        bottom[:, :unknown_count] = self._species_formula.T
        dose_column = unknown_count + phase_count
        if self._uses_dose:
            bottom[:, dose_column] = self._reagent_formula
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

    def _guess(
        self,
        active_names: tuple[str, ...],
        formula: np.ndarray,
        reference: EquilibriumState | None,
        value: float | None,
    ) -> np.ndarray:
        def initial_log(
            name: str, row: np.ndarray, amount: float | None, kind: str
        ) -> float:
            if amount is not None and 0 < amount < math.inf:
                log_amount = math.log(amount)
                if MIN_LOG_CONCENTRATION < log_amount < MAX_LOG_CONCENTRATION:
                    return log_amount
            guess = self._initial_log_guess(
                row, self.equilibrium.initial_amounts.get(name, 0.0)
            )
            if not MIN_LOG_CONCENTRATION < guess < MAX_LOG_CONCENTRATION:
                raise ValueError(f"Initial {kind} {name!r} is outside solver range")
            return guess

        concentrations = reference.concentrations if reference else {}
        values = [
            initial_log(name, row, concentrations.get(name), "concentration for")
            for name, row in zip(self.unknowns, self._species_formula)
        ]
        unseeded: list[int] = []
        for name, row in zip(active_names, formula):
            phase = reference.phases.get(name) if reference else None
            amount = phase.amount if phase else None
            guess = initial_log(name, row, amount, "amount for phase")
            if (amount is None or amount <= 0) and guess < -100.0:
                unseeded.append(len(values))
            values.append(guess)

        if self._uses_dose:
            dose_log = self._default_dose_log(value, formula, np.array(values))
            for name, coefficient in self._reagent_additions.items():
                index = self._unknown_index.get(name)
                if index is not None:
                    values[index] = max(values[index], dose_log + math.log(coefficient))
            for index in unseeded:
                values[index] = dose_log
            values.append(dose_log)
        return np.array(values, dtype=float)

    def _default_dose_log(
        self, value: float | None, formula: np.ndarray, logs: np.ndarray
    ) -> float:
        if value is None:
            raise ValueError("A dose solve requires an independent variable value")
        fixed_concentration = self._fixed_concentration(
            self._fixed_log_concentration(value)
        )
        concentrations = np.exp(logs[: len(self.unknowns)])
        material = (
            self._species_formula.T @ concentrations
            + self._fixed_formula * fixed_concentration
        )
        if len(formula):
            material += formula.T @ np.exp(logs[len(self.unknowns) :])
        difference = material - self._inventory
        denominator = float(self._reagent_formula @ self._reagent_formula)
        magnitude = 1e-6
        if math.isfinite(denominator) and denominator > 1e-300:
            estimate = float(self._reagent_formula @ difference) / denominator
            if math.isfinite(estimate) and estimate != 0:
                magnitude = abs(estimate)
        magnitude = min(
            max(magnitude, math.exp(MIN_LOG_CONCENTRATION)),
            math.exp(MAX_LOG_CONCENTRATION),
        )
        return math.log(magnitude)

    def _fixed_log_concentration(self, value: float | None) -> float:
        if self._fixed_species is None:
            return 0.0
        if value is None:
            raise ValueError(
                "A fixed-species solve requires an independent variable value"
            )
        return -value * math.log(10.0)

    def _fixed_concentration(self, log_fixed: float) -> float:
        if self._fixed_species is None:
            return 0.0
        try:
            return math.exp(log_fixed)
        except OverflowError:
            return math.inf

    def _residual_function(
        self,
        value: float | None,
        active_names: tuple[str, ...],
        formula: np.ndarray,
        dose_sign: int,
    ):
        unknown_count = len(self.unknowns)
        saturated = [*self._always_saturated, *active_names]
        log_fixed = self._fixed_log_concentration(value)
        fixed_concentration = self._fixed_concentration(log_fixed)

        def residual(x: np.ndarray) -> np.ndarray:
            log_concentrations = x[:unknown_count]
            concentrations = np.exp(log_concentrations)
            amounts = np.exp(x[unknown_count : unknown_count + len(active_names)])
            reaction_terms = (
                self._reaction_a @ log_concentrations + self._reaction_fixed * log_fixed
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
            aqueous_material = (
                self._species_formula.T @ concentrations
                + self._fixed_formula * fixed_concentration
            )
            numerator = aqueous_material + formula.T @ amounts - self._inventory
            terms = (
                np.abs(self._species_formula).T @ concentrations
                + np.abs(self._fixed_formula) * abs(fixed_concentration)
                + np.abs(formula).T @ amounts
            )
            balance_scales = self._inventory_scale
            if self._uses_dose:
                dose = dose_sign * math.exp(x[-1])
                dose_scale = abs(dose) * self._reagent_abs
                numerator -= dose * self._reagent_formula
                terms += dose_scale
                balance_scales = balance_scales + dose_scale
            # A base scale that contains either finite initial material or the
            # reagent dose avoids a vanishing gradient when a large amount
            # collapses towards zero. Directions without any such scale use
            # their present material terms plus a small floor.
            scales = np.where(
                balance_scales > 0, balance_scales, terms + ZERO_INVENTORY_SCALE
            )
            balance_terms = numerator / scales
            return np.concatenate(
                (reaction_terms - self._reaction_log_k, saturation_terms, balance_terms)
            )

        return residual

    def _solve_equality(
        self,
        value: float | None,
        active_names: tuple[str, ...],
        warm: dict[str, float] | None,
        dose_sign: int,
        reference_state: EquilibriumState | None,
    ) -> tuple[np.ndarray, dict[str, float]] | None:
        formula = self._phase_formula[
            [self._possible.index(name) for name in active_names]
        ]
        residual = self._residual_function(value, active_names, formula, dose_sign)
        default_guess = self._guess(active_names, formula, reference_state, value)
        names = [*self.unknowns, *active_names]
        if self._uses_dose:
            names.append(_DOSE_KEY)
        attempts = [default_guess]
        if warm is not None:
            attempts.insert(
                0,
                np.array([warm.get(name, v) for name, v in zip(names, default_guess)]),
            )
        else:
            for shift in (math.log(2.0), math.log(10.0)):
                variant = default_guess.copy()
                if variant.size:
                    variant[: -1 if self._uses_dose else None] -= shift
                attempts.append(variant)
        if self._uses_dose and warm is None:
            for seed in (-20.0, 0.0, 20.0):
                variant = default_guess.copy()
                variant[-1] = seed
                attempts.append(variant)
        unique_attempts: list[np.ndarray] = []
        for attempt in attempts:
            if not any(
                np.array_equal(attempt, existing) for existing in unique_attempts
            ):
                unique_attempts.append(attempt)
        for initial in unique_attempts:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                initial_residual = residual(initial)
            if not np.all(np.isfinite(initial_residual)):
                continue
            if initial.size == 0:
                if (
                    np.max(np.abs(initial_residual), initial=0.0)
                    <= ACCEPTANCE_TOLERANCE
                ):
                    return initial, {}
                continue
            try:
                with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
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
            except ValueError, np.linalg.LinAlgError:
                continue
            if np.max(np.abs(result.fun), initial=0.0) <= ACCEPTANCE_TOLERANCE:
                return result.x, dict(zip(names, map(float, result.x), strict=True))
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
        *,
        dose_sign: int = 1,
        reference_state: EquilibriumState | None = None,
    ) -> tuple[EquilibriumState, dict[str, float], tuple[str, ...]]:
        finite = self._possible
        previous = frozenset(name for name in previous_active if name in finite)
        queue: deque[frozenset[str]] = deque([previous, frozenset(), frozenset(finite)])
        seen: set[frozenset[str]] = set()
        detail = "no phase assemblage was checked"

        # Explore neighbours first, then enumerate any remaining small-system sets.
        def candidates() -> Iterator[frozenset[str]]:
            while queue:
                yield queue.popleft()
            if len(finite) <= EXHAUSTIVE_ACTIVE_SET_LIMIT:
                yield from self._active_sets()

        for active in candidates():
            if active in seen:
                continue
            seen.add(active)
            if not self._has_sufficient_constraints(active):
                detail = f"structurally insufficient active phases {sorted(active)}"
                queue.extend(active | {name} for name in finite if name not in active)
                queue.extend(active - {name} for name in active)
                continue
            active_names = tuple(name for name in finite if name in active)
            solution = self._solve_equality(
                value, active_names, warm, dose_sign, reference_state
            )
            if solution is None:
                detail = f"no converged equality solution for {sorted(active)}"
                continue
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
            amounts = np.exp(x[unknown_count : unknown_count + len(active_names)])
            aqueous_material = self._species_formula.T @ concentrations
            scale = max(
                float(np.max(np.abs(self._inventory), initial=0.0)),
                float(np.max(aqueous_material, initial=0.0)),
                float(np.max(amounts, initial=0.0)),
                np.finfo(float).tiny,
            )
            vanished = [
                name
                for i, name in enumerate(active_names)
                if amounts[i] <= PHASE_AMOUNT_RELATIVE_TOLERANCE * scale
            ]
            if not missing and not vanished:
                return (
                    self._build_state(value, active_names, x, dose_sign),
                    values,
                    active_names,
                )
            queue.extend(active | {name} for name in missing)
            queue.extend(active - {name} for name in vanished)
            if missing:
                queue.append(active | set(missing))
            if vanished:
                queue.append(active - set(vanished))
            if missing and vanished:
                queue.append((active - set(vanished)) | set(missing))

        if value is None:
            location = "for the closed system with no added acid or base"
        else:
            location = f"at {self.variable_label} {value}"
        raise RuntimeError(f"No feasible constrained equilibrium {location}: {detail}")

    def _build_state(
        self,
        value: float | None,
        active_names: tuple[str, ...],
        x: np.ndarray,
        dose_sign: int = 1,
    ) -> EquilibriumState:
        species = self.equilibrium.species
        phases = self.equilibrium.phases
        unknown_count = len(self.unknowns)
        if value is None:
            variable_species = self.equilibrium.independent_variable.species
            value = -x[self._unknown_index[variable_species]] / math.log(10.0)
        assert value is not None
        concentrations = {
            name: (
                self._fixed_concentration(self._fixed_log_concentration(value))
                if name == self._fixed_species
                else math.exp(x[self._unknown_index[name]])
            )
            for name in species
        }

        phase_states: dict[str, PhaseState] = {}
        active_amounts = {
            name: float(math.exp(x[unknown_count + i]))
            for i, name in enumerate(active_names)
        }
        for name in phases:
            saturation_index = self._saturation_index_from_vector(name, value, x)
            if name in self._constraints.excess_phases:
                phase_states[name] = PhaseState("excess", None, saturation_index)
                continue
            if name in active_amounts:
                amount = active_amounts[name]
                phase_states[name] = PhaseState("present", amount, saturation_index)
                continue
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
            adjuster=self._adjuster_name,
            dose=dose_sign * math.exp(x[-1]) if self._uses_dose else 0.0,
        )

    def _materially_reachable_with_positive_dose(self, value: float) -> bool:
        """Return false only when non-negative material balances are impossible.

        This linear relaxation allows every aqueous species and finite phase to
        take any non-negative amount. Homogeneous reactions and excess phases
        that fix a single unknown species concentration are substituted exactly;
        the remaining mass action is ignored. Infeasibility is therefore a proof
        that no physical equilibrium exists at the target with a non-negative
        dose of this reagent.
        """
        if not self._uses_dose or self._inventory.shape[0] == 0:
            return True
        log_fixed = self._fixed_log_concentration(value)
        try:
            fixed_concentration = math.exp(log_fixed)
        except OverflowError:
            return True
        right_hand_side = self._inventory - self._fixed_formula * fixed_concentration
        log_constraints: dict[int, list[float]] = {}
        excess = (self.equilibrium.phases[name] for name in self._always_saturated)
        for reaction in itertools.chain(self.equilibrium.reactions, excess):
            # The phase itself and the fixed species are not aqueous unknowns.
            participants = [name for name in reaction.nu if name in self._unknown_index]
            if len(participants) != 1:
                continue
            name = participants[0]
            fixed = (
                reaction.nu.get(self._fixed_species, 0)
                if self._fixed_species is not None
                else 0
            )
            log_value = (math.log(reaction.k) - fixed * log_fixed) / reaction.nu[name]
            if math.isfinite(log_value):
                log_constraints.setdefault(self._unknown_index[name], []).append(
                    log_value
                )

        fixed_unknown: dict[int, float] = {}
        for index, log_values in log_constraints.items():
            first = log_values[0]
            tolerance = 1e-8 * max(1.0, abs(first))
            if not all(abs(log_value - first) <= tolerance for log_value in log_values):
                continue
            if first >= 709.0:
                continue
            concentration = math.exp(first)
            if concentration > 0:
                fixed_unknown[index] = concentration

        free_indices = [
            index for index in range(len(self.unknowns)) if index not in fixed_unknown
        ]
        for index, concentration in fixed_unknown.items():
            right_hand_side = (
                right_hand_side - self._species_formula[index] * concentration
            )
        matrix = np.column_stack(
            (
                self._species_formula[free_indices].T,
                self._phase_formula.T,
                -self._reagent_formula,
            )
        )
        try:
            result = linprog(
                np.zeros(matrix.shape[1]),
                A_eq=matrix,
                b_eq=right_hand_side,
                bounds=(0, None),
                method="highs",
            )
        except ValueError:
            return True
        return result.status != 2

    def _signed_dose_is_feasible(
        self,
        value: float,
        dose_sign: int,
        reference_state: EquilibriumState | None,
    ) -> bool:
        try:
            self._solve_point(
                value,
                None,
                (),
                dose_sign=dose_sign,
                reference_state=reference_state,
            )
        except RuntimeError:
            return False
        return True


class EquilibriumSolver:
    """Solve the closed equilibrium and reachable explicit-adjuster points."""

    def __init__(self, equilibrium: EquilibriumInput):
        self.equilibrium = equilibrium
        self.variable = equilibrium.independent_variable
        self.adjusters = getattr(equilibrium, "adjusters", None) or {}
        constraints = validate_charge_balance_constraints(
            equilibrium.species,
            equilibrium.reactions,
            equilibrium.phases,
            equilibrium.initial_amounts,
        )
        self._constraints = constraints
        self._closed_engine = _EquilibriumEngine(
            equilibrium,
            constraints,
            fixed_species=None,
            variable_label=self.variable.label,
        )
        self._adjuster_engines: dict[str, _EquilibriumEngine] = {}
        for side in ("decrease", "increase"):
            adjuster = self.adjusters.get(side)
            if adjuster is None:
                continue
            self._adjuster_engines[side] = _EquilibriumEngine(
                equilibrium,
                constraints,
                fixed_species=self.variable.species,
                variable_label=self.variable.label,
                reagent=adjuster.additions,
                adjuster_name=adjuster.name,
            )
        self._initial_state: EquilibriumState | None = None

    def variable_values(self) -> list[float]:
        minimum, maximum, step = self.variable.grid
        count = point_count(minimum, maximum, step, label=self.variable.label)
        return [minimum + i * step for i in range(count)]

    def _same_coordinate(self, first: float, second: float) -> bool:
        return abs(first - second) <= COORDINATE_RELATIVE_TOLERANCE * max(
            1.0, abs(first), abs(second)
        )

    def _side(self, value: float, initial: EquilibriumState) -> str:
        return "decrease" if value < initial.value else "increase"

    def _unreachable_message(
        self, side: str, value: float, initial: EquilibriumState
    ) -> str:
        adjuster = self.adjusters.get(side)
        if adjuster is None:
            return (
                f"No {side} adjuster is configured to reach "
                f"{self.variable.label} {value:g} from the closed-system "
                f"value {initial.value:g}"
            )
        return (
            f"No non-negative dose of {side} adjuster {adjuster.name!r} reaches "
            f"{self.variable.label} {value:g} from the closed-system value "
            f"{initial.value:g}"
        )

    def solve_at(self, value: float) -> EquilibriumState:
        """Solve one coordinate value, or raise if it is unreachable."""
        if not math.isfinite(value):
            raise ValueError("Independent variable value must be finite")
        initial = self.solve_initial()
        if self._same_coordinate(value, initial.value):
            return initial
        side = self._side(value, initial)
        engine = self._adjuster_engines.get(side)
        if engine is None or not engine._materially_reachable_with_positive_dose(value):
            raise ValueError(self._unreachable_message(side, value, initial))
        try:
            state, _, _ = engine._solve_point(
                value,
                None,
                (),
                reference_state=initial,
            )
        except RuntimeError as exc:
            if engine._signed_dose_is_feasible(value, -1, initial):
                raise ValueError(
                    self._unreachable_message(side, value, initial)
                ) from exc
            raise
        return state

    def solve(self) -> dict[float, EquilibriumState]:
        """Solve the closed state and silently truncate confirmed limits."""
        initial = self.solve_initial()
        results: dict[float, EquilibriumState] = {initial.value: initial}
        grid = self.variable_values()
        for side, engine in self._adjuster_engines.items():
            points = reversed(grid) if side == "decrease" else iter(grid)
            warm: dict[str, float] | None = None
            previous_active: tuple[str, ...] = ()
            for value in points:
                if self._side(value, initial) != side or self._same_coordinate(
                    value, initial.value
                ):
                    continue
                if not engine._materially_reachable_with_positive_dose(value):
                    break
                try:
                    state, warm, previous_active = engine._solve_point(
                        value,
                        warm,
                        previous_active,
                        reference_state=initial,
                    )
                except RuntimeError:
                    if engine._signed_dose_is_feasible(value, -1, initial):
                        break
                    raise
                results[value] = state
        return {value: results[value] for value in sorted(results)}

    def solve_initial(self) -> EquilibriumState:
        """Solve the closed equilibrium with no reagent addition."""
        if self._initial_state is None:
            state, _, _ = self._closed_engine._solve_point(None, None, ())
            self._initial_state = state
        return self._initial_state


class _ClosedSystemSolver:
    """Compatibility wrapper around the closed zero-dose equilibrium."""

    def __init__(self, equilibrium: EquilibriumInput):
        constraints = validate_charge_balance_constraints(
            equilibrium.species,
            equilibrium.reactions,
            equilibrium.phases,
            equilibrium.initial_amounts,
        )
        self._engine = _EquilibriumEngine(
            equilibrium,
            constraints,
            fixed_species=None,
            variable_label=equilibrium.independent_variable.label,
        )

    def solve(self) -> EquilibriumState:
        state, _, _ = self._engine._solve_point(None, None, ())
        return state
