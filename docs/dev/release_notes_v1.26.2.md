# EQquasi v1.26.2 — 2026-12-05

Minor release (a new option, default off). Covers every untagged `src/` version since v1.25.0: **1.26.1 and 1.26.2** (rule 21c; `git log v1.25.0..c815fd8 -G'EQQUASI_VERSION *=' -- src/globalvar.f90` lists exactly two bumps: `99dd4fc` 1.26.1, `37197cb` 1.26.2; no 1.26.0 was ever committed). Tag target: the squash-merge commit of the release-notes PR on top of master `c815fd8`; against `c815fd8` it differs only in this file.

## Behaviour a user can see

- **RK45 adaptive time integrator (1.26.1, #326).** New option `par.time_integrator = 2` (default 1, unchanged). Parameters `par.rk_rtol`, `par.rk_atol_slip`, `par.rk_atol_state`, `par.rk_safety`; `par.tmax` is honoured (default 0, off). Documented in `docs/user/parameters.md` and `docs/user/running-a-case.md`. Needs a binary built with PETSc; tests for it skip only on a binary built without PETSc.
- **Dead `readfric` removed (1.26.2, #328).** `fric.txt` is not an input; nothing called the reader. A contract test (`tests/contract/test_no_fric_txt_reader.py`) locks that. `case.setup` now always writes the `time_integrator 1` and `tmax 0.0` lines to `model.txt`; `read_input` defaults them to 1 and 0 and backspaces when they are absent, so older `model.txt` files still read.
- **bp1002 zone reference lock (#322).** First reference for `test.bp1002.qdc.zone.2500` (101 steps, 1 rank, regression lock), `data/test.bp1002.qdc.zone.2500/cycle0`; this closes the open row that skipped 11 tests in v1.25.0.
- Docs and tests only: #330 (code 508 also follows a non-compressive starting-step trial), #331 (RK45 traction-count assert matches its claim; fric.txt guards cannot pass vacuously). Board-only PRs: #321, #323, #324, #325, #327, #329.
- Default path unchanged: with `time_integrator = 1` and `tmax = 0` every `src/` and `scripts/` hunk is gated off, comment-only, or deletes code nothing called.

## Performance (measured once, unaudited)

One row, bp5 coarse, shared and contended host: value 1 took 150 steps, 300 operator products, 0.0087 s/step; RK45 took 21 steps, 128 products, 0.0159 s/step. Agreement at 5 s: |log10| ratio of peak slip rate 0.0071. No other performance claim is made.

## Gate evidence

- Full tier (`tests/release_gate.sh`: clone, build, fast, full e2e, machine conda-linux) PASS, 0 skips, on three heads:
  - `698dbdd` (RK45): `runs/20261205_c53_gate_698dbdd/status.txt` `done PASS`; fast 444 passed; full 181 passed (4:02:35).
  - `e92403a` (readfric deletion): `runs/20261205_c53_gate_e92403a/status.txt` `done PASS`; fast 447 passed; full 181 passed (3:58:39).
  - `1535d24` (tests only): `runs/20261205_c53_gate_1535d24/status.txt` `done PASS`; fast 448 passed; full 181 passed (4:01:14).
- `git diff --stat 1535d24 c815fd8` is one file, `docs/user/running-a-case.md` (3 insertions, 2 deletions, #330), which no test reads, so the full-tier gate stands for `c815fd8`. **The full tier was not rerun on `c815fd8` or on the tag SHA.** CI and the stranger clone are run on those and recorded on the Release page.
- CI on `c815fd8`: run 47566400531 (Automatic Testing of EQquasi); its conclusion and the stranger clone (`runs/20261205_c53_stranger/`) are on the Release page, because a note cannot hold the result of the commit that contains it.

## Audit

Read-only release audit of `v1.25.0..37197cb`, independent code auditor, 2026-12-05. Quoted: "0 BLOCKER, 0 MAJOR, 3 MINOR, 1 advisory. Every src/ and scripts/ hunk leaves the default path (time_integrator = 1, tmax = 0) unchanged: each is gated by time_integrator == 2, tmax > 0, rkTrialFlag, is comment-only, or deletes code nothing called (readfric); the exception is case.setup, which now always writes the time_integrator 1 and tmax 0.0 lines to model.txt (read_input defaults 1 and 0, backspaces when absent). Minor 1 test_benchmarks.py:2030 weak traction assert; minor 2 running-a-case.md:88 vs solveTimeLoopPETScDD.f90:1966 starting-step trial; minor 3 test_no_fric_txt_reader.py guards could pass vacuously; advisory: RK45 tests skip only on a binary built without PETSc. docs/user/parameters.md matches defaultParameters.py for time_integrator, tmax and the four rk_* names; no machine-local paths or personal names."

Not covered by that audit: RK45 numerics (a separate code audit of head `2159049` found 0 blockers and 0 majors; its minors were fixed in `698dbdd`), the bp1002 zone data, board PR text.

Delta audit of `37197cb..c815fd8` (the two commits after the range above, which fix its three minors), independent auditor, 2026-12-05: "0 blocker, 0 major, 0 minor"; both commits fix all three minors (`tests/e2e/test_benchmarks.py:2033-2034`, `docs/user/running-a-case.md:88-90`, `tests/contract/test_no_fric_txt_reader.py:16-20`), touch no `src/` or `scripts/` file, add no skip. The auditor did not rerun the e2e test and built no binary; `tests/contract/test_no_fric_txt_reader.py` gave 4 passed.

## Audit findings and fixes

Applied: all three minors (docs #330, tests #331). Nothing applied in this release beyond this file.

## Open issues (judgment calls, not fixed)

- (a) A non-finite RK45 trial stage still aborts with code 514 instead of rejecting the step.
- (b) The PETSc test hook `-eq_rk_plant_508` is outside the four agreed parameter names (owner question).
- (c) The `fric_*` module variables are never set (`readfric` had no caller) yet are written to and compared in checkpoints as uninitialised values for friction laws 1, 3, 4, 5. Unchanged by this release; a follow-up board row.
- (d) The RK45 defaults were calibrated on a spring-slider and a bp5 coarse short run only (`rk_safety` on the slider alone; bp5 at the defaults only in the e2e test).

## Files added / removed

Added: this file. Removed in the range: `readfric` and its `fric.txt` reader lines in `src/read_input.f90`. Added in the range: `data/test.bp1002.qdc.zone.2500/cycle0/` (with README).

## Trend since v1.25.0

- Full tier: v1.25.0 note 163 passed, 11 skipped; now 181 passed, 0 skipped (better). Fast tier at the last gated head: 448 passed.
- Tracked text lines, `git diff --shortstat v1.25.0..c815fd8 -- '*.md' '*.sh' '*.py' '*.f90'`: 17 files, 1507 insertions, 111 deletions. Growth is the RK45 solver path (`src/solveTimeLoopPETScDD.f90`), its docs and tests; a leanness pass is deferred.
- Not measured: `tests/check.sh` and `evals/run.sh` do not exist in this repository; CI green-on-first-try rate was not computed.
