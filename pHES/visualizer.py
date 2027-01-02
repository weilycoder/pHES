import math
from collections.abc import Mapping, Sequence

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure, SubFigure
from matplotlib.lines import Line2D

from .solver import EquilibriumState


def _cutoff_edge_coordinate(value: float, neighbor: float) -> float:
    edge = value + (neighbor - value) * 1e-12
    return math.nextafter(value, neighbor) if edge == value else edge


def _axis_label(
    names: tuple[str, ...],
    selected_phases: Sequence[str],
    scale: str,
    *,
    force_phase_amount: bool = False,
) -> str:
    quantity = (
        "Concentration or phase amount (mol L⁻¹)"
        if force_phase_amount or any(name in selected_phases for name in names)
        else "Concentration"
    )
    return f"{quantity} · {scale} scale"


def _legend_heading(title: str) -> Line2D:
    return Line2D([], [], color="none", linestyle="none", label=title)


def _display_groups(
    display: Mapping[str, Sequence[str]] | Sequence[str],
    log_scale: bool,
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    if isinstance(display, Mapping):
        unexpected = set(display) - {"log", "linear"}
        if unexpected:
            raise ValueError(
                "Unexpected keys in display definition: "
                + ", ".join(sorted(unexpected))
            )
        return tuple(display.get("log", ())), tuple(display.get("linear", ()))
    if log_scale:
        return tuple(display), ()
    return (), tuple(display)


def plot_speciation(
    results: Mapping[float, EquilibriumState | Mapping[str, float]],
    *,
    display: Mapping[str, Sequence[str]] | Sequence[str] | None = None,
    ax: Axes | None = None,
    log_scale: bool = True,
    xlabel: str | None = None,
    initial_state: EquilibriumState | None = None,
) -> tuple[Figure, Axes]:
    if ax is None:
        figure = plt.figure(figsize=(8.4, 6.0), layout="constrained")
        ax = figure.add_subplot()
    else:
        figure = ax.figure
        if isinstance(figure, SubFigure):
            figure = figure.figure

    variable_values = sorted(results)
    inferred_label = "Independent variable"
    structured_results = False
    selected_phases: list[str] = []
    log_names: tuple[str, ...] = ()
    linear_names: tuple[str, ...] = ()
    linear_axis: Axes | None = None
    log_handles: list[Line2D] = []
    linear_handles: list[Line2D] = []
    legend_handles: list[Line2D] = []
    legend_labels: list[str] = []
    explicit_scale_groups = isinstance(display, Mapping)
    if display is not None:
        log_names, linear_names = _display_groups(display, log_scale)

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
                if log_scale:
                    log_names = tuple(concentrations)
                else:
                    linear_names = tuple(concentrations)
            selected_names = list(log_names) + list(linear_names)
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
                    "Excess phases have no finite amount to plot: " + ", ".join(excess)
                )
        else:
            assert not isinstance(first, EquilibriumState)
            concentrations = first
            if display is None:
                if log_scale:
                    log_names = tuple(concentrations)
                else:
                    linear_names = tuple(concentrations)
            selected_names = list(log_names) + list(linear_names)
            missing = [name for name in selected_names if name not in concentrations]
            if missing:
                raise KeyError("Species not present in results: " + ", ".join(missing))

        phase_amount_cutoff = math.inf
        if selected_phases:
            cutoff_names = (
                log_names if explicit_scale_groups else log_names + linear_names
            )
            for value in variable_values:
                point = results[value]
                for name in cutoff_names:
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
        color_cycle = plt.rcParams["axes.prop_cycle"].by_key().get("color", [])
        color_index = 0

        def next_color() -> str | None:
            nonlocal color_index
            if not color_cycle:
                return None
            color = color_cycle[color_index % len(color_cycle)]
            color_index += 1
            return color

        def plot_series(
            axis: Axes,
            names: tuple[str, ...],
            cutoff: bool,
        ) -> list[Line2D]:
            lines: list[Line2D] = []
            for name in names:
                color = next_color()
                if name in selected_phases:
                    amounts: list[float] = []
                    for value in variable_values:
                        point = results[value]
                        assert isinstance(point, EquilibriumState)
                        amount = point.phases[name].amount
                        assert amount is not None
                        amounts.append(amount)
                    if not cutoff:
                        lines.extend(
                            axis.plot(
                                variable_values,
                                amounts,
                                label=name,
                                marker=marker,
                                color=color,
                            )
                        )
                        continue
                    phase_x: list[float] = []
                    phase_y: list[float] = []
                    for index, (value, amount) in enumerate(
                        zip(variable_values, amounts)
                    ):
                        visible = amount >= phase_amount_cutoff
                        if (
                            visible
                            and amount > phase_amount_cutoff
                            and index > 0
                            and amounts[index - 1] < phase_amount_cutoff
                        ):
                            phase_x.append(
                                _cutoff_edge_coordinate(
                                    value, variable_values[index - 1]
                                )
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
                                _cutoff_edge_coordinate(
                                    value, variable_values[index + 1]
                                )
                            )
                            phase_y.append(phase_amount_cutoff)
                    lines.extend(
                        axis.plot(
                            phase_x,
                            phase_y,
                            label=name,
                            marker=marker,
                            color=color,
                        )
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
                    lines.extend(
                        axis.plot(
                            variable_values,
                            values,
                            label=name,
                            marker=marker,
                            color=color,
                        )
                    )
            return lines

        if log_names:
            ax.set_yscale("log")
        if linear_names:
            if log_names:
                linear_axis = ax.twinx()
                linear_axis.set_yscale("linear")
            else:
                ax.set_yscale("linear")
        if not log_names and not linear_names:
            ax.set_yscale("log" if log_scale else "linear")

        if log_names:
            log_handles = plot_series(ax, log_names, cutoff=True)
        if linear_names:
            linear_handles = plot_series(
                linear_axis if linear_axis is not None else ax,
                linear_names,
                cutoff=not explicit_scale_groups,
            )

        if not (log_handles and linear_handles):
            legend_handles.extend(log_handles)
            legend_handles.extend(linear_handles)
            if log_handles:
                legend_labels.extend(log_names)
            if linear_handles:
                legend_labels.extend(linear_names)

        if log_names:
            ax.set_ylabel(
                _axis_label(log_names, selected_phases, "log", force_phase_amount=True)
            )
        elif linear_names:
            ax.set_ylabel(_axis_label(linear_names, selected_phases, "linear"))
        else:
            ax.set_ylabel(
                _axis_label((), selected_phases, "log", force_phase_amount=True)
                if log_scale
                else _axis_label((), selected_phases, "linear")
            )
        if linear_axis is not None:
            linear_axis.set_ylabel(_axis_label(linear_names, selected_phases, "linear"))
    else:
        ax.set_yscale("log" if log_scale else "linear")
        ax.set_ylabel(
            _axis_label((), (), "log", force_phase_amount=True)
            if log_scale
            else _axis_label((), (), "linear")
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
    ax.grid(True, which="both", alpha=0.3)

    if log_handles and linear_handles:
        assert linear_axis is not None
        for axis, title, handles, names, anchor_x in (
            (
                ax,
                "Left axis — log",
                log_handles,
                log_names,
                0.15,
            ),
            (
                linear_axis,
                "Right axis — linear",
                linear_handles,
                linear_names,
                0.85,
            ),
        ):
            legend = axis.legend(
                [_legend_heading(title), *handles],
                [title, *names],
                loc="upper center",
                bbox_to_anchor=(anchor_x, -0.05),
                fontsize=8,
            )
            legend.get_texts()[0].set_fontweight("bold")
    elif legend_handles:
        figure.legend(
            legend_handles,
            legend_labels,
            loc="outside lower center",
            fontsize=8,
        )

    return figure, ax
