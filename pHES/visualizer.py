from collections.abc import Mapping, Sequence

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure, SubFigure

from .solver import EquilibriumState


def plot_speciation(
    results: Mapping[float, EquilibriumState | Mapping[str, float]],
    *,
    species: Sequence[str] | None = None,
    ax: Axes | None = None,
    log_scale: bool = True,
    xlabel: str | None = None,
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
    if variable_values:
        first = results[variable_values[0]]
        if isinstance(first, EquilibriumState):
            inferred_label = first.variable
        concentrations = (
            first.concentrations if isinstance(first, EquilibriumState) else first
        )
        if species is None:
            selected_species = list(concentrations)
        else:
            selected_species = list(species)
            missing = [name for name in selected_species if name not in concentrations]
            if missing:
                raise KeyError(
                    "Species not present in results: " + ", ".join(missing)
                )
        marker = "o" if len(variable_values) == 1 else None
        for name in selected_species:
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

    ax.set_xlabel(inferred_label if xlabel is None else xlabel)
    ax.set_ylabel("Concentration")
    if log_scale:
        ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.3)
    if variable_values:
        ax.legend()

    return figure, ax
