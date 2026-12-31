from collections.abc import Mapping

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from .solver import EquilibriumState


def plot_speciation(
    results: Mapping[float, EquilibriumState | Mapping[str, float]],
    *,
    ax: Axes | None = None,
    log_scale: bool = True,
) -> tuple[Figure, Axes]:
    if ax is None:
        figure, ax = plt.subplots(layout="constrained")
    else:
        figure = ax.figure

    ph_values = sorted(results)
    if ph_values:
        first = results[ph_values[0]]
        concentrations = (
            first.concentrations if isinstance(first, EquilibriumState) else first
        )
        species = list(concentrations)
        marker = "o" if len(ph_values) == 1 else None
        for name in species:
            values = []
            for ph in ph_values:
                point = results[ph]
                aqueous = (
                    point.concentrations
                    if isinstance(point, EquilibriumState)
                    else point
                )
                values.append(aqueous[name])
            ax.plot(
                ph_values,
                values,
                label=name,
                marker=marker,
            )

    ax.set_xlabel("pH")
    ax.set_ylabel("Concentration")
    if log_scale:
        ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.3)
    if ph_values:
        ax.legend()

    return figure, ax
