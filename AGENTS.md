# AGENTS.md

This file gives coding agents and automated contributors the working rules for this repository. Read it before changing code, inputs, or documentation.

## Project overview

pHES is a small Python package that solves aqueous and pure-phase equilibria over a configured independent variable. For each coordinate value on a requested grid, it combines reaction mass-action equations, pure-phase saturation conditions, and material balances derived from conservation laws inferred from all homogeneous and dissolution stoichiometry and from finite initial additions. The independent variable is the negative base-10 log of any declared aqueous species; choosing `H⁺` gives pH and choosing `OH⁻` gives pOH. Finite phases may dissolve completely or precipitate; initially infinite phases are always-present reservoirs. The formula vectors of the fixed species and of every excess phase are open directions and are projected out of the material balances. Water ionization is an explicit excess phase, not a built-in `Kw` relation, and solvent phases have no separate input classification. An optional display configuration limits which declared aqueous species are plotted without changing the solved model. An optional `mark-initial` field additionally solves the single closed-system equilibrium obtained from the initial additions with no added acid or base and marks its independent-variable coordinate on the plot. The public entry point is the `pHES` module under `pHES/`.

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

- Run the linter from the repository root before every commit; all checks must pass:

  ```powershell
  poetry run ruff check .
  ```

- Run the type checker from the repository root; it must report no errors:

  ```powershell
  poetry run pyright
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
| `pHES/models.py` | `Species`, `Reaction`, and `Phase` input records; strict type checks, finite/positive constants, and removal of zero coefficients from stoichiometry dictionaries. |
| `pHES/parser.py` | `EquilibriumInput`: read UTF-8 JSON5 from a string or path-like input, enforce the exact root and record schemas, parse strict field types, `initial_amounts`, the optional display-species subset, the optional `mark-initial` boolean, and the `independent_variable` definition, reject unsupported root fields, and run the shared charge-consistency check before returning. |
| `pHES/grid.py` | `IndependentVariable` and `point_count`: hold the selected species, display label, and grid; validate the grid and enforce the 10,000-point limit before allocation. |
| `pHES/constraints.py` | `validate_constraints`: validate the reaction network and phase records, derive the formula matrix from the right nullspace of all homogeneous and dissolution stoichiometry, project away fixed-species and excess-phase formula directions, compute finite inventories and their scales, and identify finite and excess phases. Returns an `EquilibriumConstraints` record. `validate_charge_balance` requires charge-conserving homogeneous and dissolution reactions, neutral pure phases, and finite initial additions with zero net charge; the parser calls it. `validate_charge_balance_constraints` calls ordinary validation with no fixed species and then the same charge check; `solve_initial()` uses it for the closed initial system. |
| `pHES/solver.py` | `EquilibriumSolver`: solve the configured external-variable grid, one scan point, or the closed-system initial balance via `solve_initial()`; a shared engine holds either the selected fixed species or no fixed species, builds structural Jacobian patterns and rejects underdetermined active sets, searches candidate finite-phase active sets, solves each equality system with `scipy.optimize.least_squares`, checks complementarity, and returns `EquilibriumState`/`PhaseState`. |
| `pHES/visualizer.py` | `plot_speciation`: plot all or a selected subset of aqueous concentrations against the configured independent variable, accepting structured states or plain mappings, and optionally draw the vertical initial-state marker. |
| `pHES/__main__.py` | argparse CLI: load input, solve, optionally solve and mark the closed initial state, plot the configured species subset, and report expected errors without a traceback. |
| `tests/` | Standard-library `unittest` regression tests. |

Data flows from `EquilibriumInput` through validation and conservation reduction into `EquilibriumSolver`, then to structured states consumed by `plot_speciation` or CLI display. Keep validation close to the layer that owns it and preserve the separation between parsing, structural validation, numerics, and presentation.

## Input schema

- Input files are UTF-8 JSON5. The root object must contain `species`, `reactions`, `phases`, `initial_amounts`, and `independent_variable`; it may also contain `display_species` and `mark-initial`. Missing required or unexpected keys are errors; the former root `pH` field is not accepted. JSON5 comments and trailing commas are supported.
- `display_species` is an optional non-empty array of unique, declared aqueous species names. It selects and orders the concentration curves shown by the CLI, and may omit declared species that do not need to be plotted. Pure-phase names are rejected. When omitted, all declared aqueous species are displayed. This field affects presentation only: solving still uses every declared species, and `EquilibriumState.concentrations` still contains every declared aqueous species.
- `mark-initial` is an optional boolean with default `false`. When `true`, the program solves one closed-system equilibrium from the finite `initial_amounts`, with no added acid or base, and marks that state's selected independent-variable coordinate on the concentration plot. `false` and omission do not perform the extra solve. The JSON type must be boolean, not a number or string.
- `independent_variable` must be an object with exactly `species`, `grid`, and optionally `label`. `species` names any declared aqueous species. `grid` is `[minimum, maximum, step]`, with three finite floats, non-decreasing bounds, a positive step, and at most 10,000 grid points. `label` is an optional non-empty string used for the axis and diagnostics. When omitted, it is `pH` for `H⁺`, `pOH` for `OH⁻`, and `p` plus the species name otherwise. The label does not change the model: the coordinate is always `-log10` of the selected species concentration.
- `species` maps aqueous species names to `{charge: int}`. `reactions` maps names to `{k: float, nu: object}`. `phases` maps pure-phase names to `{k: float, nu: object}`. Species and phase names share one namespace and cannot collide. The old `components` field is no longer part of the schema; unexpected keys in species, reaction, or phase definitions are rejected.
- Stoichiometric coefficients are integers and may be positive or negative; zero coefficients are discarded. A homogeneous reaction needs at least one nonzero coefficient and may use any declared aqueous species. A phase's own coefficient in its dissolution reaction must be exactly `-1`; it may reference no other phase and must include at least one aqueous participant. Every pure phase needs an explicit initial amount, including zero.
- `initial_amounts` maps a declared species or phase name to a finite non-negative float (amount per litre of solution) or, only for a pure phase, the exact string `"inf"`. Integer literals are not accepted where a float is required. Inf is not a large number and never enters arithmetic as one. Any declared aqueous species may be given a finite initial amount, including the selected independent-variable species. In the ordinary scan, the fixed-species formula direction is open, so a finite initial amount supplied for that species does not enter the projected balances; the closed initial solve includes all finite initial amounts.
- Any phase with initial amount `"inf"` is an excess phase: it is always present, always satisfies its saturation equality, and opens its inferred formula direction. There is no separate solvent flag or one-solvent limit. To model water autoionization, declare `H⁺`, `OH⁻`, and an excess water phase with the appropriate `k`. The water phase carries the water equilibrium constant; the root schema has no `Kw` key.
- All scalar checks use the actual JSON runtime type, not loose numeric coercion: integer fields must be `int`, floating fields must be `float`, and booleans are not accepted as numbers. Grid values, amounts, and constants must be finite.
- After parsing and schema validation, `EquilibriumInput` requires the input to be charge-consistent even though the ordinary scan does not apply an electroneutrality equation. Every homogeneous reaction and phase dissolution reaction must have zero net participant charge, with every pure phase treated as neutral. The sum of `charge * initial_amount` over finite aqueous initial amounts must be zero relative to the sum of absolute terms within a `1e-12` relative tolerance, so missing counterions are errors and are never synthesized. The charge check skips unknown reaction or phase participants so the structural validator can report those unchanged; `EquilibriumSolver` still performs that structural validation.
- Validation failures in the library should be explicit `ValueError`, `TypeError`, or `KeyError` where consistent with current code. The CLI catches expected input, parsing, and solve failures and converts them to argparse errors: exit code `2`, message on stderr, no traceback. Do not broadly catch unrelated programming errors in the CLI.
- When changing a validation rule, update the Chinese `README.md`, the relevant regression tests, and the example inputs if the accepted format changes.

## Model and invariants

Preserve these semantics unless the task explicitly changes the model:

- In the scan, the independent variable fixes exactly one declared aqueous species `S`: at coordinate `x`, its log concentration is `-x ln(10)`. `S` is excluded from numerical unknowns, and its formula direction is open, so it does not enter the projected material balances. Choosing `S = H⁺` gives pH; choosing `S = OH⁻` gives pOH. Any declared aqueous species may be selected. Do not add an implicit `H⁺` concentration or `Kw` relation when another species is selected.
- `solve_initial()` computes the single closed-system equilibrium from the finite initial additions, with no added acid or base and no fixed aqueous species. Every declared aqueous species is a numerical unknown, the selected coordinate species' finite initial amount is part of its inventory, and only excess-phase formula directions are open. The returned coordinate is `-log10` of the selected species concentration in that equilibrium; it is not imposed as an external condition and is not inserted into the scan grid or results. The independent-variable label still gives the coordinate's meaning. Reject the initial coordinate with `ValueError` when it lies outside the actual first-to-last scanned grid points (not merely the configured `grid[1]`).
- `OH⁻` has no built-in concentration or `Kw` relation. If it is not selected as the fixed species, it is an ordinary declared aqueous unknown determined by the reaction network, phases, and inferred material balances. The same applies to `H⁺` when `OH⁻` is selected. No implicit species are injected into reactions.
- Let `S` be the stoichiometric matrix whose rows are all homogeneous reactions and all phase dissolution reactions and whose columns are all declared species and phases. The formula matrix `N` is a basis of the right nullspace of `S`. No component list is supplied by the input; conservation laws follow from the equations. Formula vectors of the fixed species and of every excess phase are open directions. The solver projects them out and balances only combinations orthogonal to their span. With `P` the projected formula matrix and `m0` the vector of finite initial amounts, the finite inventory is `B = P^T m0`, and equilibrium satisfies `P^T m = B` for current aqueous concentrations and active finite-phase amounts.
- Pure-phase activities are one and are omitted from mass-action quotients. For a phase dissolution constant `k`, define `SI = ln(Q/k)` over aqueous participants. A finite phase has residual amount `n >= 0`, must satisfy `SI <= 0`, and must satisfy `n * SI = 0`. It is present when `n > 0`, exhausted/absent when `n = 0`; when absent its saturation equality disappears and it may be undersaturated. A zero initial amount does not forbid precipitation. Residual `n` is not bounded above by the initial solid amount: total finite inventory bounds all forms together, so more solid can precipitate than was initially present.
- An excess (infinite) phase has no amount unknown, is always present, and always satisfies `SI = 0`. It opens every inferred formula direction in its formula vector. The solver conserves only combinations orthogonal to the span of excess-phase and fixed-species formula vectors. Do not approximate an excess phase by a huge finite amount. Multiple excess phases are allowed; formula directions they share are removed only once.
- Finite inventory `B` is computed exclusively from finite `initial_amounts`: each finite initial dissolved species or finite initial phase contributes its projected formula vector times its amount. The input supplies no separate component-total table, and `n` is not bounded by `n_initial`.
- There is no component-availability or zero-concentration pruning. Every non-fixed aqueous species (every aqueous species in the closed initial solve) is a numerical unknown, regardless of whether it has a finite source or appears in a reaction. Species with no source approach zero through the log-concentration lower bound rather than being removed or forced to exact zero. Reactions and phases may reference such species. No nonnegative or integer component basis is required.
- Every accepted finite-phase state must satisfy all saturation inequalities, not just least-squares residual tolerances for equalities. Check candidate active sets structurally before numerically. Inert dissolved species may be allowed without a reaction when inferred material balances determine them; appearing in a reaction is not a general requirement for a species.
- The ordinary scan does **not** enforce electroneutrality. `Species.charge` is validated, stored, and used by the parser's charge-consistency check, but it does not enter any solved equation. The independent variable still represents an external condition varied by adding an inert acid or base or another unmodeled reservoir, which introduces counterions not modeled or plotted. An unrestricted charge-balance equation is not part of the scan solver; the input checks require the initial additions and reaction network to be charge-consistent and do not require every intermediate scanned state to be neutral.
- The closed initial solve uses the no-fixed-species constraints. Because the input is charge-consistent with neutral pure phases and excess phases, charge neutrality lies in the retained inferred formula space and is enforced by the material balances along with the other conserved quantities. Do not add a duplicate electroneutrality equation to those balances.
- `validate_charge_balance` implements the parser's charge check. `validate_charge_balance_constraints` calls `validate_constraints` with `fixed_species=None`, so every aqueous species remains an unknown and only excess phases open formula directions, then applies the same charge check and returns the constraints. `solve_initial()` uses these constraints; the functions themselves do not solve the closed system or change the scan solver.

## Numerical invariants

- Optimize natural logarithms of all non-fixed aqueous concentrations and active finite-phase residual amounts, each bounded by `[-700, 700]`; the closed initial solve has no fixed species and therefore takes every aqueous concentration as a log unknown. Default guesses whose log values are not strictly inside that interval raise `ValueError`. A positive log phase amount enforces a non-negative physical amount.
- Structural sufficiency is checked with the Jacobian pattern with respect to log variables and phase amounts. A candidate finite-phase active set is underdetermined if the structural matrix does not have full column rank. For up to 10 finite phases, all active sets are enumerated at construction and at least one sufficient set must exist; larger systems are checked per candidate during solving. A structurally full-rank system can still be overconstrained or infeasible; that is a runtime solve failure, not proof of sufficiency.
- For each candidate active set, solve homogeneous mass actions, saturation equalities for always-present and active phases, and independent projected material balances. Inactive finite phases contribute only their inequality checks. Switch candidates when an absent phase has `SI > 1e-8` or a present finite amount falls to `1e-10` of the maximum inventory/aqueous material/phase scale; that latter candidate is treated as exhausted and rechecked without the phase. Bound phase amounts by `exp(700)` as all other log variables.
- Default guesses use finite initial amounts and the absolute finite-material scale of each balance direction. When a nonzero formula row has no finite material scale and no positive initial amount, the species or active phase starts at log value `-400`; rows with no material formula and no positive initial amount start at `-20`. The guess is checked against the strict log bounds.
- A solve is accepted only when all equality residuals are finite and their absolute maximum is at most `1e-8`. Balance residuals with a positive finite-material scale use that fixed scale, avoiding vanishing gradients when a large amount collapses. Directions with no finite material scale use their present absolute material terms plus a fixed `1e-150` floor, so zero-concentration limits can be approached without removing species from the unknown vector.
- Along the independent-variable grid, reuse the previous equality solution as an initial guess and retry a failed point from scratch. `solve_at(value)` solves only that point with default initial guesses. Candidate search must consider phase exhaustion and activation, not only local warm-start continuation.
- `solve_initial()` searches the finite-phase candidates for one closed state and does not warm-start from any scan coordinate. It must reject initial coordinates outside the actual scanned range and must not modify the scan results.
- The grid contains `floor((max - min) / step + 1e-9) + 1` points, capped at 10,000. It includes the maximum only when it lies on the step grid.

## Output and presentation

- `solve_at(value)` returns an `EquilibriumState`; `solve()` returns `{coordinate value: EquilibriumState}`. `EquilibriumState.value` is the coordinate value and `EquilibriumState.variable` is the configured label. `EquilibriumState.concentrations` contains all declared aqueous species, including declared `H⁺` and `OH⁻` (in the scan the selected fixed species therefore appears at its imposed concentration). `EquilibriumState.phases` contains all declared phases. `solve_initial()` also returns an `EquilibriumState`; its `value` is `-log10` of the selected species in the closed equilibrium, and its concentrations and phases come from that equilibrium.
- `PhaseState.status` is `present` (finite positive residual), `exhausted` (finite initial amount was positive, residual now zero), `absent` (finite initial amount zero, residual zero), or `excess` (infinite reservoir, `amount is None`). `saturation_index` is natural-log `ln(Q/k)` and is always numeric for a returned state, because every declared aqueous species has a numeric concentration. Do not report an amount for an excess phase. Report boundary states with zero residual.
- `plot_speciation` consumes structured states or plain concentration mappings and plots all species by default. Its keyword-only `species` argument accepts a sequence of names to plot in that order; a name absent from the first result raises `KeyError`. The CLI passes `EquilibriumInput.display_species`, so it honors the input's optional display subset. Structured states supply the x-axis label from `state.variable`; plain mappings default to `Independent variable` and accept an explicit `xlabel`. Pure phases are not concentration curves. The keyword-only `initial_state` accepts the returned closed-system `EquilibriumState` and draws a vertical dashed line at `initial_state.value`; it must not add a scan entry. Reject a marker outside the first-to-last plotted coordinates, an empty result set, or a marker variable label that disagrees with structured results. The marker is a legend entry such as `Initial pH = 3.689 (no added acid/base)`. The function returns the root `Figure`; when given an `Axes` inside a Matplotlib `SubFigure`, it returns that subfigure's root figure. The CLI solves and passes the initial state only when `mark-initial` is `true`, and reports its range failure as exit code `2` without a traceback.

## Code and documentation conventions

- Match the existing small, typed, straightforward Python style. Use four spaces, keep functions focused, and prefer existing standard-library/SciPy facilities over new dependencies.
- Keep code-facing text, identifiers, exception messages, and docstrings in English. Follow the mandatory documentation synchronization rules above for both this file and `README.md`.
- Keep `pHES/__init__.py` minimal unless the task explicitly calls for a public re-export API; current callers import concrete modules such as `pHES.parser`, `pHES.solver`, and `pHES.visualizer`.
- Do not hand-edit generated artifacts: `__pycache__/`, `*.pyc`, `dist/`, or build output. Remove local caches or test figures only when needed for troubleshooting, not as part of a feature change.
- Do not change dependency ranges, the package build configuration, or the Poetry source unless required by the task.

## Testing expectations

- Add focused `unittest` regression tests for every behavior change, especially input validation, removal of the `components` schema, independent-variable selection and pH/pOH parity, inferred conservation laws and open directions of fixed species and excess phases, closed initial equilibria including finite phases and charge neutrality, the actual scanned-range marker check, plotting the marker without adding a scan point, phase exhaustion/boundary conditions, numerical zero-concentration limits, charge-check acceptance and rejection, preservation of the ordinary scan model, and CLI error output.
- Existing tests use temporary directories and UTF-8 files for parser/CLI cases. For successful CLI tests, avoid opening a real plotting window by patching the plotting/display boundary, or test the solver and visualizer APIs directly.
- Keep tests self-contained: put the input data they need inside the test suite (for shared JSON5 inputs, use `tests/fixtures.py`) instead of reading files under `examples/`. The example files are user-facing samples and may change independently.
- Numerical tests should use relative tolerances where concentrations are extreme and absolute tolerances for log-space identities or residuals. Cover both large and small finite amounts and constants when changing scaling, phase residual logic, or saturation checks.
- Before finishing, review the full diff, check that documentation reflects it, run `poetry run ruff check .`, `poetry run pyright`, and the relevant tests, and confirm `git status`. A commit must not be created unless `poetry run ruff check .` and `poetry run pyright` pass. Report only changes actually made and which docs were updated or reviewed. Do not commit, push, or rewrite history unless explicitly asked.
