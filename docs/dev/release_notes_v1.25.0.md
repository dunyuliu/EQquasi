# EQquasi v1.25.0 — 2026-12-03

Minor release (a new parameter, default off). Covers every untagged `src/` version since v1.24.15: **1.24.16, 1.24.17, 1.24.18 and 1.25.0** (rule 21c; `git log v1.24.15..<sha> -G'EQQUASI_VERSION *=' -- src/globalvar.f90` lists exactly these four bumps: `4bfabf3`, `3e2bf0e`, `d6c9de9`, `13b3b32`). Tag target: the squash-merge commit of the release-notes PR on top of master `5a50dac`; against `5a50dac` it differs only in this file and four data READMEs (provenance wording, below).

## Behaviour a user can see

- **1.24.16, Newton safeguard (#309).** A nodal solve that has not converged after `ivmax/2` halvings now takes a log-space step before the cap. A node that used to hit the iteration-cap abort may now converge; every other run is unchanged.
- **1.24.17, creeping-zone mass weighting (#310).** Where the two sides of a creeping-zone node have unequal mass (dipping faults, any fault with unequal masses across it), the zone now slides at `load_slip_rate`; results for those cases change. The kink reference (`data/bp5.qdc.kink.2000`) moved: dipping-half creep is 0.66 to 0.99 of its earlier value (figure from the owner brief, measured by the #310 gate). Vertical, symmetric faults are unchanged. The reference was regenerated under rule 8b (owner decision, board row 1, conductor 50).
- **1.24.18, station velocity divides by the step taken (#277).** The `srfst` velocity columns were divided by the next proposed step, not the step taken, so on forced steps (capped or nucleation steps) the old velocities were wrong by up to 1e6 (bp7 nucleation about 1e7). Time and displacement are unchanged (bp5, dip90 and bp1002 bit-equal; bp7 cycle0 within 3.6e-18 relative; out-of-plane columns of bp7 differ by up to 1.2e-10 of the column maximum, the multi-rank noise floor). The `srfst_strk*` files of six references (bp5 fast and cycle0, dip90, bp7 fast and cycle0, bp1002 cycle0) were regenerated under rule 8b (owner decision, option A, board row conductor 50 and 51; provenance in each data README).
- **1.25.0, `par.checkpoint_every` (#313).** New parameter, default 0 (off): a mid-cycle checkpoint and resume. Nothing changes unless it is above 0. Once `case.setup` regenerates `run.sh`, a run resumes from a checkpoint left in `scratch/`; a leftover checkpoint with `checkpoint_every = 0` aborts with code 1.
- Tests only: #294 (full-cycle metric functions with unit tests), #297 earlier; docs #311 (run-to-run reproducibility).

## Gate evidence

- Full tier (`tests/release_gate.sh`) on `2a16cd4` (stack of #294 and #313): `runs/20261203_c51_gate_stack_2a16cd4/status.txt` reads `done PASS` (clone, build and fast rc 0; e2e_full rc 0 at 15:44:53): 163 passed, 11 skipped. All 11 skips are one reason: no reference at `data/test.bp1002.qdc.zone.2500/cycle0` (open row; the reference is the next item on the board).
- The tree gated (`8b96d37a`) equals master `13b3b32`'s tree; `git diff --stat 8b96d37a master -- . ':!PATHWAY_FORWARD.md'` is empty at `5a50dac`. **The full-tier gate was not rerun on the tag SHA**: it differs from the gated tree only in board files, this file and four data READMEs, none read by any test, so the gate stands; on the tag SHA CI and the stranger clone are run and recorded on the Release page.
- CI on `13b3b32`: run 47210250675, success. CI on the tag SHA and the stranger clone (`runs/20261203_c52_stranger/`): on the Release page, because a note cannot hold the run id of the commit that contains it.
- No performance claim is made by this release.

## Audit

Read-only code audit of `v1.24.15..5a50dac` (src, scripts, tests, data), independent code auditor, 2026-12-03: **0 blockers, 0 majors**, three minors and one low. Quoted:

- Minor, `src/netcdf_io.f90` checkpoint module and `src/solveTimeLoopPETSc.f90:503`: docs say checkpointing works with solvers 1 and 2; the resume tests cover solver 1, one rank, bp5 only. Under solver 2's warm start the previous KSP solution is not saved, so resume is not exact there. Cause read from code, not run.
- Minor, provenance: five data READMEs and the #277 test docstring say "fixed 1.24.13"; the fix shipped as 1.24.18. Fixed in this release for the four READMEs; the test docstring (`tests/regression/test_station_velocity_reference.py:2`) stays (a test file, not touched by a release).
- Minor, same READMEs: "wrong whenever the step varied" understates the bug: the bp7 fast reference uses a constant step yet its velocity changed from 4.17e-17 to 5.0e-10, because the old divisor was the uncapped next-step proposal and the nucleation and `dtmax` caps (`solveTimeLoopMUMPS.f90:103-109`) never applied to it.
- Low, `tests/regression/test_station_velocity_reference.py:28` re-adds a `sys.path.insert` that #297 removed elsewhere; `tests/regression/test_creeping_zone_rate.py` only greps the source, no test runs the creeping-zone rate.
- Auditor's answer on regenerated references: only those the commits name; time and displacement columns recomputed bit-equal or within 3.6e-18.

## Audit findings and fixes

Applied here: README version wording (4 files). Open follow-ups, not fixed: the minors above except the README wording; friction law 2 is not covered by the checkpoint guard (no config sets it); resume at more than one rank on solvers 1 and 2 is unverified; `readfric` (`src/read_input.f90:395-491`) has no caller, so `fric.txt` is never read (owner question on the board); issue 270 stays parked until 2026-12-30.

## Files added / removed

Added: this file. Removed: none.
