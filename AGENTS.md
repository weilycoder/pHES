# AGENTS.md

This file gives coding agents and automated contributors the working rules for this repository. Read it before changing code, inputs, or documentation.

## Project overview

pHES is a small Python package that solves pH-dependent aqueous speciation equilibria. For each pH on a requested grid, it combines reaction mass-action equations with component mass balances, then plots the resulting species concentrations. The public entry point is the `pHES` module under `src/pHES/`.

## Documentation synchronization (required)

Documentation is part of the definition of done for every change, not a follow-up task. Read `README.md` and this file before editing, and review both again before finishing.

- Every change that affects users or contributors must update the relevant documentation in the same change set. This includes changes to behavior, numerical methods or bounds, defaults, validation and error messages, input/output formats, CLI or Python API, examples, dependencies, supported environment, tests, project layout, or development workflow.
- `README.md` is the Chinese user-facing guide; `AGENTS.md` is the English guide for coding agents and contributors. Update each file whose audience or content is affected. If a fact is documented in both files, update both.
- Keep documented commands, field names, examples, formulas, file paths, and stated limitations consistent with the implementation. If an example in the documentation changes, run it or verify it by a test where practical.
- A behavior change is incomplete while either document is known to be stale. Do not report the task as finished without resolving that staleness. A purely internal refactor with no documented-effect still requires a docs review, though it may need no text change.
- In the final summary, state which documentation files were updated, or explicitly state that you reviewed them and no update was needed.

## Environment and commands

- Python **3.15 or newer** is required; the code uses modern syntax such as PEP 695 type parameters.
- Use **Poetry** for the environment and dependencies. Dependencies are NumPy, SciPy, Matplotlib, and pyjson5, with version ranges in `pyproject.toml`.
- Install from the repository root:

  ```powershell
  poetry install
  ```

- Run the test suite from the repository root:

  ```powershell
  poetry run python -m unittest discover -s tests -v
  ```

- Run the sample simulation (this opens a Matplotlib window):

  ```powershell
  poetry run python -m pHES examples/H2A.json5
  ```

- Run only one test module while iterating, for example:

  ```powershell
  poetry run python -m unittest tests.test_numeric_bounds -v
  ```

Run the relevant tests after changing behavior. For API or plotting changes, also exercise the sample or a small temporary input with the Matplotlib `Agg` backend so the check does not require a display. Do not claim a check passed unless it was actually run.

## Architecture

| File | Responsibility |
| --- | --- |
| `src/pHES/models.py` | `Species` and `Reaction` input records; strict type checks and finite/positive scalar checks. |
| `src/pHES/parser.py` | `EquilibriumInput`: read UTF-8 JSON5, validate the root schema and cross-field requirements, and build records. |
| `src/pHES/grid.py` | `ph_point_count`: validate the pH range and step and enforce the 10,000-point limit before allocation. |
| `src/pHES/constraints.py` | `validate_constraints`: identify forced-zero species, choose numerical unknowns, and reject uncovered reactions/components. |
| `src/pHES/solver.py` | `EquilibriumSolver`: assemble residual equations and solve each pH point with `scipy.optimize.least_squares`. |
| `src/pHES/visualizer.py` | `plot_speciation`: plot concentration against pH using Matplotlib. |
| `src/pHES/__main__.py` | argparse CLI: load input, solve, plot, and report expected errors without a traceback. |
| `tests/` | Standard-library `unittest` regression tests. |

Data flows from `EquilibriumInput` to `EquilibriumSolver`, then to either `plot_speciation` or CLI display. Keep validation close to the layer that owns it, and preserve the separation between parsing, structural validation, numerics, and presentation.

## Model and invariants

Preserve these semantics when editing the solver unless the task explicitly changes the model:

- `H+` and `OH-` are built-in fixed species. At each pH, `[H+] = 10^(-pH)` and `[OH-] = Kw / [H+]`. They are excluded from numerical unknowns and from returned concentration dictionaries. Explicit declarations in `species` are optional, but are allowed.
- A species' `components` cannot use `H+` or `OH-` as component names. Component counts and reaction stoichiometric coefficients are integers. In `nu`, positive coefficients are products and negative coefficients are reactants.
- The solver enforces mass-action equations for every reaction and component mass balances for every entry in `totals`. It does **not** enforce electroneutrality. `Species.charge` is validated and stored but currently does not enter any equation. This omission is intentional: pH is an input varied by adding an inert acid or base, which introduces counterions that are not modeled or plotted, so the modeled species alone need not be electroneutral. Future commits may introduce calibration or baseline points for systems to which no pH-adjusting reagent has been added; `charge` is the field intended for such future calculations, but no charge-based equation or calibration behavior exists yet. Do not add an unrestricted charge-balance equation to the general solver; any future use of `charge` must account for unmodeled titrant ions and the calibration-point design.
- Every non-fixed species that remains an unknown must have a nonzero coefficient in at least one reaction. Every component in `totals` must occur in at least one non-fixed species; fixed ions do not satisfy that coverage rule.
- Input components must all have totals. A zero total forces every non-fixed species containing that component to exact zero and removes it from the numerical unknowns. Any reaction with a nonzero coefficient for such a zero-total species is rejected. Zero-total species do not themselves require a reaction. Reject negative species counts on zero-total components.
- All input scalar checks use the actual JSON runtime type, not loose numeric coercion: integer fields must be `int`, floating fields must be `float` (so `1` is not accepted where `1.0` is required), and booleans are not accepted as numbers.
- The solver optimizes natural-log concentrations bounded by `[-700, 700]`. Initial guesses whose log concentration is not strictly inside that interval raise `ValueError`. A solve is accepted only when all residuals are finite and their maximum absolute value is at most `1e-8`.
- `EquilibriumSolver.solve()` reuses the previous pH solution as the next initial guess and retries a failed point once from the default guess. `solve_at(ph)` solves only that point with the default guess.
- The pH grid contains `floor((max - min) / step + 1e-9) + 1` points, capped at 10,000. It includes the maximum only when it lies on the step grid.

## Input and error behavior

- Input files are UTF-8 JSON5. The root object must contain exactly `species`, `reactions`, `totals`, `Kw`, and `pH`; missing or unexpected keys are errors. JSON5 comments and trailing commas are supported.
- `pH` must be a three-item list of floats. `Kw` and reaction `k` must be finite and positive; total concentrations must be finite and non-negative. pH values, totals, `Kw`, and constants must be finite. Component counts and stoichiometric coefficients are integers and may be negative or zero in general; for a zero-total component, a negative species count is rejected.
- Validation failures in the library should be explicit `ValueError`, `TypeError`, or `KeyError` exceptions where consistent with current code. The CLI catches expected input, parsing, and solve failures and converts them to argparse errors: exit code `2`, message on stderr, and no traceback. Do not broadly catch unrelated programming errors in the CLI.
- When changing a validation rule, update the Chinese `README.md`, the relevant regression tests, and `examples/H2A.json5` if the accepted format changes.

## Code and documentation conventions

- Match the existing small, typed, straightforward Python style. Use four spaces, keep functions focused, and prefer existing standard-library/SciPy facilities over new dependencies.
- Keep code-facing text, identifiers, exception messages, and docstrings in English. Follow the mandatory documentation synchronization rules above for both this file and `README.md`.
- Keep `src/pHES/__init__.py` minimal unless the task explicitly calls for a public re-export API; current callers import concrete modules such as `pHES.parser`, `pHES.solver`, and `pHES.visualizer`.
- Do not hand-edit generated artifacts: `__pycache__/`, `*.pyc`, `dist/`, or build output. Remove local caches only when needed for troubleshooting, not as part of a feature change.
- Do not change dependency ranges, the package build configuration, or the Poetry source unless required by the task.

## Testing expectations

- Add focused `unittest` regression tests for every behavior change, especially input validation, zero-total handling, pH limits, solver bounds, and CLI error output.
- Existing tests use temporary directories and UTF-8 files for parser/CLI cases. For successful CLI tests, avoid opening a real plotting window by patching the plotting/display boundary, or test the solver and visualizer APIs directly.
- Numerical tests should use relative tolerances where concentrations are extreme and absolute tolerances for log-space identities or residuals. Cover both large and small positive totals when changing scaling or residual logic.
- Before finishing, review the full diff, check that documentation reflects it, run the relevant checks, and confirm `git status`. Report only changes actually made and which docs were updated or reviewed. Do not commit, push, or rewrite history unless explicitly asked.
