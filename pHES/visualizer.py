import math
from collections.abc import Mapping, Sequence

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure, SubFigure

from .solver import EquilibriumState


def _cutoff_edge_coordinate(value: float, neighbor: float) -> float:
    edge = value + (neighbor - value) * 1e-12
    return math.nextafter(value, neighbor) if edge == value else edge


def plot_speciation(
    results: Mapping[float, EquilibriumState | Mapping[str, float]],
    *,
    display: Sequence[str] | None = None,
    ax: Axes | None = None,
    log_scale: bool = True,
    xlabel: str | None = None,
    initial_state: EquilibriumState | None = None,
) -> tuple[Figure, Axes]:
    if ax is None:
        figure = plt.figure(layout="constrained")
        ax = figure.add_subplot()
    else:
        figure = ax.figure
        if isinstance(figure, SubFigure):
            figure = figure.figure

    variable_values = sorted(results)
    inferred_label = "Independent variable"
    structured_results = False
    selected_phases: list[str] = []
    if variable_values:
        point_types = {
            isinstance(results[value], EquilibriumState) for value in variable_values
        }
        if len(point_types) != 1:
            raise TypeError(
                "Results must contain either only structured EquilibriumState objects "
                "or only plain concentration mappings"
            )
        first = results[variable_values[0]]
        structured_results = isinstance(first, EquilibriumState)
        if structured_results:
            assert isinstance(first, EquilibriumState)
            inferred_label = first.variable
            concentrations = first.concentrations
            if display is None:
                selected_names = list(concentrations)
            else:
                selected_names = list(display)
                missing: list[str] = []
                excess: list[str] = []
                for name in selected_names:
                    if name in concentrations:
                        continue
                    if name not in first.phases:
                        missing.append(name)
                        continue
                    for value in variable_values:
                        point = results[value]
                        assert isinstance(point, EquilibriumState)
                        if name not in point.phases:
                            missing.append(name)
                            break
                        if point.phases[name].amount is None:
                            excess.append(name)
                            break
                    else:
                        selected_phases.append(name)
                if missing:
                    raise KeyError(
                        "Display names not present in results: " + ", ".join(missing)
                    )
                if excess:
                    raise ValueError(
                        "Excess phases have no finite amount to plot: "
                        + ", ".join(excess)
                    )
        else:
            assert not isinstance(first, EquilibriumState)
            concentrations = first
            selected_names = list(concentrations) if display is None else list(display)
            missing = [name for name in selected_names if name not in concentrations]
            if missing:
                raise KeyError("Species not present in results: " + ", ".join(missing))

        phase_amount_cutoff = math.inf
        if selected_phases:
            for value in variable_values:
                point = results[value]
                for name in selected_names:
                    if name in selected_phases:
                        assert isinstance(point, EquilibriumState)
                        sample = point.phases[name].amount
                    else:
                        aqueous = (
                            point.concentrations
                            if isinstance(point, EquilibriumState)
                            else point
                        )
                        sample = aqueous[name]
                    if sample is not None and 0 < sample < phase_amount_cutoff:
                        phase_amount_cutoff = sample

        marker = "o" if len(variable_values) == 1 else None
        for name in selected_names:
            if name in selected_phases:
                amounts: list[float] = []
                for value in variable_values:
                    point = results[value]
                    assert isinstance(point, EquilibriumState)
                    amount = point.phases[name].amount
                    assert amount is not None
                    amounts.append(amount)
                phase_x: list[float] = []
                phase_y: list[float] = []
                for index, (value, amount) in enumerate(zip(variable_values, amounts)):
                    visible = amount >= phase_amount_cutoff
                    if (
                        visible
                        and amount > phase_amount_cutoff
                        and index > 0
                        and amounts[index - 1] < phase_amount_cutoff
                    ):
                        phase_x.append(
                            _cutoff_edge_coordinate(value, variable_values[index - 1])
                        )
                        phase_y.append(phase_amount_cutoff)
                    phase_x.append(value)
                    phase_y.append(amount if visible else math.nan)
                    if (
                        visible
                        and amount > phase_amount_cutoff
                        and index + 1 < len(amounts)
                        and amounts[index + 1] < phase_amount_cutoff
                    ):
                        phase_x.append(
                            _cutoff_edge_coordinate(value, variable_values[index + 1])
                        )
                        phase_y.append(phase_amount_cutoff)
                ax.plot(
                    phase_x,
                    phase_y,
                    label=name,
                    marker=marker,
                )
            else:
                values = []
                for value in variable_values:
                    point = results[value]
                    aqueous = (
                        point.concentrations
                        if isinstance(point, EquilibriumState)
                        else point
                    )
                    values.append(aqueous[name])
                ax.plot(
                    variable_values,
                    values,
                    label=name,
                    marker=marker,
                )
    if display is not None and not variable_values:
        raise ValueError("Cannot apply a display selection without plotted results")

    if initial_state is not None:
        if not variable_values:
            raise ValueError("Cannot mark an initial state without plotted results")
        if structured_results and initial_state.variable != inferred_label:
            raise ValueError(
                f"Initial state variable {initial_state.variable!r} does not match "
                f"the plotted variable {inferred_label!r}"
            )
        minimum, maximum = variable_values[0], variable_values[-1]
        tolerance = 1e-12 * max(1.0, abs(minimum), abs(maximum))
        if (
            initial_state.value < minimum - tolerance
            or initial_state.value > maximum + tolerance
        ):
            raise ValueError(
                f"Initial {initial_state.variable} {initial_state.value:g} is outside "
                f"the plotted {inferred_label} range [{minimum:g}, {maximum:g}]"
            )
        if not (
            len(variable_values) == 1
            and math.isclose(
                variable_values[0],
                initial_state.value,
                rel_tol=1e-12,
                abs_tol=0.0,
            )
        ):
            ax.axvline(
                initial_state.value,
                color="0.35",
                linestyle="--",
                linewidth=1.2,
                label="_nolegend_",
            )

    ax.set_xlabel(inferred_label if xlabel is None else xlabel)
    ax.set_ylabel(
        "Concentration or phase amount (mol L⁻¹)"
        if selected_phases
        else "Concentration"
    )
    if log_scale:
        ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.3)
    if variable_values and ax.get_legend_handles_labels()[0]:
        ax.legend()

    return figure, ax
