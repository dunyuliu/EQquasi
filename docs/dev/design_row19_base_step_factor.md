# Design note: base-step factor option (row 19, option A)

Status: proposal, not built, nothing landed. Owner decision on row 19 is
pending; this note lets a "yes" be acted on at once. Evidence: row 19
paragraphs of 2026-12-06 (`runs/20261206_c58_dt/full_table.csv`).

## Problem in one line

The time loop's base step `dt = min(0.5*dx/vpmax, 0.5*400/vpmax)`
(`src/read_input.f90:440`) is fixed. Rupture steps are quantised to it
(`max(dtq, int8(dtev/dtq)*dtq)`, `src/solveTimeLoopPETScDD.f90:905` in the
scratch split build), so on the full bp7 event the shipped loop's peak slip
rate is 7.6% below RK45, moment and station slip 0.35% and 0.31% low, onset
within 2e-4 s. The error halves with the factor (first order): factor 0.25
gives -3.8% (half step) and -1.9% (quarter step at 0.125).

## Proposal

New parameter `par.dt_cfl_factor`, default `0.5` (today's value, so every
existing case is bit-identical and no reference changes).

- Where it enters: only `src/read_input.f90:440`, replacing both literal
  `0.5d0` in the `min`. The scratch split showed the effect sits in the
  rupture-step quantisation; the nucleation hold (`:700`) and first step use
  the same `dt`, and measured no effect at these digits, so one variable is
  enough. A later split into hold and quantisation factors is not proposed.
- Plumbing, same pattern as `xi_gamma`: `scripts/defaultParameters.py`
  (default and comment; `docs/user/parameters.md` is regenerated, never
  hand-edited), `scripts/case.setup` (validation, one `model.txt` keyword
  written only when the value differs from 0.5, so existing `model.txt` files
  stay byte-identical), the `model.txt` reader in `src/`, `docs/user/running-a-case.md`
  and `troubleshooting.md` (new exit code).
- Version: src change, new parameter: minor bump (1.27.0), in the same PR.

## What must be refused (hard failures, no fallback)

- Not finite, or `<= 0`: refused in `case.setup` and in the reader.
- `> 0.5`: the loop is not validated above the CFL factor it ships with.
- `time_integrator = 2` (RK45) with a non-default factor: RK45 chooses its own
  step, the value would be silently ignored (same refusal pattern as
  `xi_gamma`).
- A malformed keyword line in `model.txt`: nonzero exit, never a default.

## Tests

1. Default unchanged: `case.setup` on a shipped compset writes a `model.txt`
   without the new keyword; the existing gold tiers pass unmodified
   (fast tier and `e2e_fast`; the gate is `tests/release_gate.sh`).
2. Refusals: unit tests of `case.setup` for NaN, 0, negative, 0.6, and for
   `time_integrator = 2` with 0.25; a reader test for a malformed line.
3. Triggering smoke: bp7 25 m, 2.0 s window, solver 4, factor 0.25 against
   the shipped factor. Asserts step count rises (913 to 1737 in the window),
   peak V moves toward RK45 (1.2037e-1 to 1.2530e-1, RK45 1.3021e-1), and the
   factor 0.5 run reproduces the existing reference to the digit.
4. Checkpoint round trip carries nothing new; the existing checkpoint test
   gets one case at factor 0.25 to prove the resumed run keeps the same step.
5. Performance recorded beside correctness: steps and wall (full bp7 event:
   1358 / 58 s at 0.5, 3661 / 217 s at 0.125).

## Not decided here (owner)

Whether any gold set is regenerated at a smaller factor, or the default is
changed, or RK45 is promoted: each changes existing results and stays with
the owner. This option only makes the choice available and measurable.

Undo: revert the PR; the default path is untouched.
