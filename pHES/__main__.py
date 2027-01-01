import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pyjson5

from pHES.parser import EquilibriumInput
from pHES.solver import EquilibriumSolver
from pHES.visualizer import plot_speciation


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pHES",
        description="Simulate and plot chemical equilibria over a configured independent variable.",
    )
    parser.add_argument("input_file", type=Path, metavar="FILE", help="input file")
    return parser


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        equilibrium = EquilibriumInput(args.input_file)
        solver = EquilibriumSolver(equilibrium)
        results = solver.solve()
        initial_state = (
            solver.solve_initial() if equilibrium.mark_initial else None
        )
    except (
        OSError,
        UnicodeError,
        pyjson5.Json5DecoderException,
        KeyError,
        TypeError,
        ValueError,
        RuntimeError,
    ) as exc:
        parser.error(f"{args.input_file}: {exc}")
    plot_speciation(
        results,
        species=equilibrium.display_species,
        initial_state=initial_state,
    )
    plt.show()


if __name__ == "__main__":
    main()
