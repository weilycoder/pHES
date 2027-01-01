# AGENTS.md

This file gives coding agents and automated contributors the working rules for this repository. Read it before changing code, inputs, or documentation.

## Project overview

pHES is a small Python package that solves aqueous and pure-phase equilibria over a configured independent variable. For each coordinate value on a requested grid, it combines reaction mass-action equations, pure-phase saturation conditions, and component balances derived from finite initial additions. The independent variable is the negative base-10 log of one declared, component-free aqueous species; choosing `H+` gives pH and choosing `OH-` gives pOH. Finite phases may dissolve completely or precipitate; initially infinite phases are always-present reservoirs. Water ionization is an explicit excess solvent phase, not a built-in `Kw` relation. An optional display configuration limits which declared aqueous species are plotted without changing the solved model. The public entry point is the `pHES` module under `src/pHES/`.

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

- Run the full test suite from the repository root:

  ```powershell
  poetry run python -m unittest discover -s tests -v
  ```

- Run the sample simulation (this opens a Matplotlib window):

  ```powershell
  poetry run python -m pHES examples/H2A.json5
  ```

- Run the pH-dependent finite-solid sample:

  ```powershell
  poetry run python -m pHES examples/CaCO3.json5
  ```

- Run the pOH-coordinate sample:

  ```powershell
  poetry run python -m pHES examples/H2A_pOH.json5
  ```

- Run only one test module while iterating, for example:

  ```powershell
  poetry run python -m unittest tests.test_numeric_bounds -v
  ```

`tests.test_*` imports work when the repository root is on `sys.path`; if a test module was changed, also run it through discovery. Run the relevant tests after changing behavior. For API or plotting changes, exercise the sample or a small temporary input with the Matplotlib `Agg` backend so the check does not require a display. Do not claim a check passed unless it was actually run.

## Architecture

| File | Responsibility |
| --- | --- |
| `src/pHES/models.py` | `Species`, `Reaction`, and `Phase` input records; strict type checks, finite/positive constants, non-negative component counts, and removal of zero coefficients from dictionaries. |
| `src/pHES/parser.py` | `EquilibriumInput`: read UTF-8 JSON5, enforce the exact root schema, parse strict field types, `initial_amounts`, the optional display-species subset, and the `independent_variable` definition, and reject unsupported root fields. |
| `src/pHES/grid.py` | `IndependentVariable` and `point_count`: hold the selected species, display label, and grid; validate the grid and enforce the 10,000-point limit before allocation. |
| `src/pHES/constraints.py` | `validate_constraints`: enforce component conservation and the component-free fixed species requirement, compute finite inventories and unavailable species, identify finite and excess phases, and compute the conserved component nullspace open directions cannot change. Returns an `EquilibriumConstraints` record. |
| `src/pHES/solver.py` | `EquilibriumSolver`: hold the selected fixed species, build structural Jacobian patterns and reject underdetermined states, search candidate finite-phase active sets, solve each equality system with `scipy.optimize.least_squares`, check complementarity, and return `EquilibriumState`/`PhaseState`. |
| `src/pHES/visualizer.py` | `plot_speciation`: plot all or a selected subset of aqueous concentrations against the configured independent variable, accepting structured states or plain mappings. |
| `src/pHES/__main__.py` | argparse CLI: load input, solve, plot the configured species subset, and report expected errors without a traceback. |
| `tests/` | Standard-library `unittest` regression tests. |

Data flows from `EquilibriumInput` through validation and constraint reduction into `EquilibriumSolver`, then to structured states consumed by `plot_speciation` or CLI display. Keep validation close to the layer that owns it and preserve the separation between parsing, structural validation, numerics, and presentation.

## Input schema

- Input files are UTF-8 JSON5. The root object must contain `species`, `reactions`, `phases`, `initial_amounts`, and `independent_variable`; it may also contain `display_species`. Missing required or unexpected keys are errors; the former root `pH` field is not accepted. JSON5 comments and trailing commas are supported.
- `display_species` is an optional non-empty array of unique, declared aqueous species names. It selects and orders the concentration curves shown by the CLI, and may omit declared species that do not need to be plotted. Pure-phase names are rejected. When omitted, all declared aqueous species are displayed. This field affects presentation only: solving still uses every declared species, and `EquilibriumState.concentrations` still contains every declared aqueous species.
- `independent_variable` must be an object with exactly `species`, `grid`, and optionally `label`. `species` names a declared aqueous species whose `components` must be empty; component-bearing species are not supported as the independent variable. `grid` is `[minimum, maximum, step]`, with three finite floats, non-decreasing bounds, a positive step, and at most 10,000 grid points. `label` is an optional non-empty string used for the axis and diagnostics. When omitted, it is `pH` for `H+`, `pOH` for `OH-`, and `p` plus the species name otherwise. The label does not change the model: the coordinate is always `-log10` of the selected species concentration.
- `species` maps aqueous species names to `{charge: int, components: object}`. Component names cannot be `H+` or `OH-`. `reactions` maps names to `{k: float, nu: object}`. `phases` maps pure-phase names to `{k: float, components: object, nu: object}`. Species and phase names share one namespace and cannot collide.
- Component counts are integers and must be non-negative. Stoichiometric coefficients are integers and may be positive or negative; zero coefficients are discarded. A homogeneous reaction needs at least one nonzero coefficient and must conserve every modeled component. A phase's own coefficient in its dissolution reaction must be exactly `-1`; it may reference no other phase, must include at least one aqueous participant, and the aqueous stoichiometry must reproduce the phase's `components` formula. Every pure phase needs an explicit initial amount, including zero.
- `initial_amounts` maps a declared species or phase name to a finite non-negative float (amount per litre of solution) or, only for a pure phase, the exact string `"inf"`. Integer literals are not accepted where a float is required. Inf is not a large number and never enters arithmetic as one. An aqueous species without components, including `H+` and `OH-`, cannot be given an initial amount.
- A phase with empty `components` is a solvent phase, not a material solid. It must have infinite initial amount. At most one solvent phase is supported. Its dissolution reaction must conserve modeled components; a solvent phase cannot supply unbounded tracked material. To model water autoionization, declare `H+`, `OH-`, and an excess water phase with the appropriate `k`. The solvent phase carries the water equilibrium constant; the root schema has no `Kw` key.
- All scalar checks use the actual JSON runtime type, not loose numeric coercion: integer fields must be `int`, floating fields must be `float`, and booleans are not accepted as numbers. Grid values, amounts, and constants must be finite.
- Validation failures in the library should be explicit `ValueError`, `TypeError`, or `KeyError` where consistent with current code. The CLI catches expected input, parsing, and solve failures and converts them to argparse errors: exit code `2`, message on stderr, no traceback. Do not broadly catch unrelated programming errors in the CLI.
- When changing a validation rule, update the Chinese `README.md`, the relevant regression tests, and the example inputs if the accepted format changes.

## Model and invariants

Preserve these semantics unless the task explicitly changes the model:

- The independent variable fixes exactly one declared species `S` with empty `components`: at coordinate `x`, its log concentration is `-x ln(10)`. `S` is excluded from numerical unknowns and does not count toward component inventories. Choosing `S = H+` gives pH; choosing `S = OH-` gives pOH. A declared `H+` must still have empty components, and a component-free fixed species cannot supply tracked material. Do not add an implicit `H+` concentration or `Kw` relation when another species is selected, and do not allow component-bearing species to be selected without an explicit model change for their material contribution.
- `OH-` has no built-in concentration or `Kw` relation. If it is not the selected fixed species, it is an ordinary declared aqueous unknown. Without a water phase or another relation it must be determined by reactions and constraints, or the model is underdetermined. The same applies to `H+` when `OH-` is selected. No implicit species are injected into reactions.
- A species' `components` cannot use `H+` or `OH-` as component names. Every modeled component moves only through component-conserving homogeneous reactions and phase dissolution reactions. A fixed independent-variable species has no components and therefore cannot generate material from the coordinate.
- Pure-phase activities are one and are omitted from mass-action quotients. For a phase dissolution constant `k`, define `SI = ln(Q/k)` over aqueous participants. A finite phase has residual amount `n >= 0`, must satisfy `SI <= 0`, and must satisfy `n * SI = 0`. It is present when `n > 0`, exhausted/absent when `n = 0`; when absent its saturation equality disappears and it may be undersaturated. A zero initial amount does not forbid precipitation. Residual `n` is not bounded above by the initial solid amount: total finite inventory bounds all forms together, so more solid can precipitate than was initially present.
- An excess (infinite) phase has no amount unknown, is always present, and always satisfies `SI = 0`. It opens every component direction in its formula vector. The solver must conserve only combinations orthogonal to the span of excess-phase formulas; do not keep per-component totals fixed for components an excess phase can supply. Do not approximate an excess phase by a huge finite amount.
- A solvent phase has an empty formula and is a special excess phase: it supplies no tracked components and imposes only its saturation equality. It is not included in component masses. An excess phase with a non-empty formula supplies or absorbs tracked material and therefore removes its directions from the conserved inventory.
- Finite inventory `B` is computed exclusively from `initial_amounts`: each finite initial dissolved species or finite initial phase contributes amount times its component counts. At equilibrium `B = A c + F n` for aqueous concentrations `c` and finite residual phase amounts `n`, restricted to the conserved nullspace if excess phases exist. The input supplies no separate component-total table, and `n` is not bounded by `n_initial`.
- A component with no positive finite source and no excess supply is unavailable. Non-fixed species containing it are forced to exact zero and removed from unknowns. This is direction-aware: a component supplied by an excess phase is available even when all finite initial inputs for it are zero, so `B_c = 0` does not imply zero concentration for that component.
- Every accepted finite-phase state must satisfy all saturation inequalities, not just least-squares residual tolerances for equalities. Check candidate active sets structurally before numerically. Inert dissolved species may be allowed without a reaction when mass balances determine them; appearing in a reaction is not a general requirement for a species.
- The solver does **not** enforce electroneutrality. `Species.charge` is validated and stored but does not enter any equation. This omission is intentional: the independent variable is an input varied by adding an inert acid or base or another unmodeled reservoir, which introduces counterions not modeled or plotted, and excess phases can introduce additional unmodeled ions. An unrestricted charge-balance equation is not part of the general solver; using `charge` must account for unmodeled titrant ions and the calibration-point design.

## Numerical invariants

- Optimize natural logarithms of aqueous concentrations and active finite-phase residual amounts, each bounded by `[-700, 700]`. Default guesses whose log values are not strictly inside that interval raise `ValueError`. A positive log phase amount enforces a non-negative physical amount.
- Structural sufficiency is checked with the Jacobian pattern with respect to log variables and phase amounts. A candidate finite-phase active set is underdetermined if the structural matrix does not have full column rank. For up to 10 possible finite phases, all active sets are enumerated at construction and at least one sufficient set must exist; larger systems are checked per candidate during solving. A structurally full-rank system can still be overconstrained or infeasible; that is a runtime solve failure, not proof of sufficiency.
- For each candidate active set, solve homogeneous mass actions, saturation equalities for always-present and active phases, and independent projected component balances. Inactive finite phases contribute only their inequality checks. Switch candidates when an absent phase has `SI > 1e-8` or a present finite amount falls to `1e-10` of the maximum inventory/aqueous material/phase scale; that latter candidate is treated as exhausted and rechecked without the phase. Bound phase amounts by `exp(700)` as all other log variables.
- A solve is accepted only when all equality residuals are finite and their absolute maximum is at most `1e-8`. Balance residuals with positive finite inventory use a fixed inventory scale (avoiding vanishing gradients when a large amount collapses); zero-inventory directions use their present material terms. The residual formulation is relative to these scales.
- Along the independent-variable grid, reuse the previous equality solution as an initial guess and retry a failed point from scratch. `solve_at(value)` solves only that point with default initial guesses. Candidate search must consider phase exhaustion and activation, not only local warm-start continuation.
- The grid contains `floor((max - min) / step + 1e-9) + 1` points, capped at 10,000. It includes the maximum only when it lies on the step grid.

## Output and presentation

- `solve_at(value)` returns an `EquilibriumState`; `solve()` returns `{coordinate value: EquilibriumState}`. `EquilibriumState.value` is the coordinate value and `EquilibriumState.variable` is the configured label. `EquilibriumState.concentrations` contains all declared aqueous species, including declared `H+` and `OH-` (the selected fixed species therefore appears at its imposed concentration). `EquilibriumState.phases` contains all declared phases.
- `PhaseState.status` is `present` (finite positive residual), `exhausted` (finite initial amount was positive, residual now zero), `absent` (finite initial amount zero, residual zero), or `excess` (infinite reservoir, `amount is None`). `saturation_index` is natural-log `ln(Q/k)`, or `None` when an unavailable species makes it undefined for an absent finite phase. Do not report an amount for an excess or solvent phase. Report boundary states with zero residual.
- `plot_speciation` consumes structured states or plain concentration mappings and plots all species by default. Its keyword-only `species` argument accepts a sequence of names to plot in that order; a name absent from the first result raises `KeyError`. The CLI passes `EquilibriumInput.display_species`, so it honors the input's optional display subset. Structured states supply the x-axis label from `state.variable`; plain mappings default to `Independent variable` and accept an explicit `xlabel`. Pure phases are not concentration curves.

## Code and documentation conventions

- Match the existing small, typed, straightforward Python style. Use four spaces, keep functions focused, and prefer existing standard-library/SciPy facilities over new dependencies.
- Keep code-facing text, identifiers, exception messages, and docstrings in English. Follow the mandatory documentation synchronization rules above for both this file and `README.md`.
- Keep `src/pHES/__init__.py` minimal unless the task explicitly calls for a public re-export API; current callers import concrete modules such as `pHES.parser`, `pHES.solver`, and `pHES.visualizer`.
- Do not hand-edit generated artifacts: `__pycache__/`, `*.pyc`, `dist/`, or build output. Remove local caches or test figures only when needed for troubleshooting, not as part of a feature change.
- Do not change dependency ranges, the package build configuration, or the Poetry source unless required by the task.

## Testing expectations

- Add focused `unittest` regression tests for every behavior change, especially input validation, independent-variable selection and pH/pOH parity, phase exhaustion/boundary conditions, excess-phase conservation, water ionization, zero/unavailable components, structural underdetermination, and CLI error output.
- Existing tests use temporary directories and UTF-8 files for parser/CLI cases. For successful CLI tests, avoid opening a real plotting window by patching the plotting/display boundary, or test the solver and visualizer APIs directly.
- Numerical tests should use relative tolerances where concentrations are extreme and absolute tolerances for log-space identities or residuals. Cover both large and small finite amounts and constants when changing scaling, phase residual logic, or saturation checks.
- Before finishing, review the full diff, check that documentation reflects it, run the relevant checks, and confirm `git status`. Report only changes actually made and which docs were updated or reviewed. Do not commit, push, or rewrite history unless explicitly asked.
