# EQquasi v1.26.3 — 2026-12-06

Patch release. Covers every untagged `src/` version since v1.26.2: **1.26.3 only** (rule 21c; `git log v1.26.2..a834ae4 -G'EQQUASI_VERSION *=' -- src/globalvar.f90` lists exactly one bump: `24e25af` 1.26.3, #334). Tag target: the squash-merge commit of the release-notes PR on top of master `a834ae4`; against `a834ae4` it differs only in this file.

## Behaviour a user can see

- **Checkpoints no longer carry 22 never-set variables (1.26.3, #334).** The module variables `fric_rsf_*`, `fric_tp_*`, `fric_ww`, `fric_w`, `fric_ini_sliprate` (declared in `src/globalvar.f90`) and their `ckp_ad` calls in `ckp_consts` (`src/netcdf_io.f90`) are removed. Their only setter, `readfric`, was deleted in 1.26.2, so checkpoints for friction laws 1, 3, 4, 5 wrote and compared uninitialised values. Kept: `fric_pc_L`, `fric_sw_*`. Files written by 1.26.3 lack the 22 attributes; files that carry them still read, because `ckp_ad` read mode (`src/netcdf_io.f90:138-144`) fetches only the attribute name it is walking. Tests (e2e_fast, `tests/e2e/test_benchmarks.py`): `test_checkpoint_omits_never_set_fric_constants` and `test_checkpoint_with_old_fric_constants_still_resumes`. A checkpoint written by a version before 1.26.3 is still rejected by the version check (`src/netcdf_io.f90:293-295`); see open issue 1.
- **Eight per-node time-stepping reference sets (#335, #336), data only.** `data/xigamma.*`: bp5, bp5 dip 90, bp5 kink (#336), bp7, bp8 GS, bp1002, stepover, stepover with normal stress. Each records a run pair (constant xi against per-node `par.xi_gamma`, cap 0.1). They are **regression locks and comparison tables, not validations**: no independent oracle, status "MEASURED once, unaudited" in each README.
- **Caveat on `data/xigamma.test.stepover.qdc.con.1000`.** Its recorded event at 1.3e7 s is a start-up transient of the oversized first step (xi 0.1 from a non-steady initial state), not a nucleation; constant xi 0.1 reproduces it (README of that set; #339). Do not read the set as evidence for or against phasing out constant xi.
- Docs, data and tests only apart from #334: board PRs #337, #338, #340, #341, #342; #339 (stepover finding and README onset text). No `scripts/` or `compset/` change in the range.
- Default path: `git diff --stat v1.26.2..a834ae4 -- src` touches only `src/globalvar.f90` (variables nothing set, version) and `src/netcdf_io.f90` (their checkpoint calls).

## Performance

no performance claim. #334 measured none; the only timing in the range is board text, host shared, not a benchmark.

## Gate evidence (all "measured once, unaudited" unless quoting a status file)

- Full tier (`tests/release_gate.sh`: clone, build, fast, full e2e, machine conda-linux) on three heads, each `done PASS`, 0 skipped in the pytest summary line:
  - `66058f4` (#334 merge head): `runs/20261205_c54_gate_66058f4/status.txt` `done PASS`; fast 448 passed; full 183 passed (4:07:12).
  - `7cae99d`: `runs/20261205_c54_gate_7cae99d/status.txt` `done PASS`; fast 456 passed; full 183 passed (4:08:02).
  - `b08f517` (#336 merge head): `runs/20261205_c54_gate_b08f517/status.txt` `done PASS`; fast 457 passed; full 183 passed (4:04:46).
- `git diff --stat b08f517 a834ae4 -- src scripts tests` is empty; the two files that differ are `PATHWAY_FORWARD.md` and `data/xigamma.test.stepover.qdc.con.1000/README.md`, which no test reads, so the full-tier gate stands for `a834ae4`. **The full tier was not rerun on `a834ae4` or on the tag SHA.**
- CI on `a834ae4` and the stranger clone (`runs/20261206_c57_stranger/`) are run on that SHA; the CI run id and both conclusions are on the Release page, because a note cannot hold the result of the commit that contains it.

## Audit

Code audit of `v1.26.2..a834ae4` (the whole tag range), independent auditor, 2026-12-06: verdict PASS to tag, 0 blocker, 0 major, 2 minor (carried over, open below). Findings: the 22 variables removed in #334 are assigned nowhere (only commented-out lines in `src/meshgen.f90:304-325` mention them) and every `src/` file declares `implicit none`; the e2e diff adds code and changes no existing assert (no loosened tolerance, no skip, no stub comparison); the 8 data sets each carry README, params.txt and comparison.csv, no symlinks, no absolute paths; `tests/contract/test_xigamma_sets.py` 9 of 9 passed on an extracted copy; the step-over caveat is stated correctly in its README. An earlier audit of `v1.26.2..20c51b4` had returned 0 blocker, 0 major, 3 minor (conductor 54 hand-off on the board); this one re-verified them against a834ae4. The auditor did not build or run e2e; the gate evidence is above.

The tail `20c51b4..a834ae4` is covered by that audit (docs, board, the 8th data set, one line in `tests/contract/test_xigamma_sets.py`).

## Audit findings and fixes

Applied: none in this release beyond this file. Fixed earlier, outside the audit's range: minor 3 (PR #339).

## Open issues (judgment calls, not fixed)

1. `tests/e2e/test_benchmarks.py:1883`: the test name says a pre-1.26.3 checkpoint resumes, but a 1.26.2 checkpoint is rejected by the version check (`src/netcdf_io.f90:293-295`); the test proves only that extra attributes are ignored. Rename or reword.
2. `src/netcdf_io.f90:170`: comment wrong; `fric_sw_fs`, `fric_sw_fd`, `fric_sw_D0` are also never set (declared `src/globalvar.f90:159`, checkpointed `src/netcdf_io.f90:199-201`). Dropping them is a src change, forcing a version bump and a new full gate: follow-up PR.
3. Stepover README onset wording (`data/xigamma.test.stepover.qdc.con.1000/README.md`): fixed in #339, listed for completeness.
4. Python `par.fric_*` in every compset and `scripts/defaultParameters.py` have no Fortran consumer; kept, documented as unused.
5. The shipped loop's fixed base step dt = 0.5*dx/vpmax is the error source in the bp7 rupture window (board row 19: peak V 8% low, first order in the step; every reference set comes from that loop). Owner decision pending: regenerate gold, switch to RK45, or accept and state.
6. Carried from v1.26.2: non-finite RK45 trial stage aborts with code 514; the hook `-eq_rk_plant_508` is outside the four agreed parameter names.

## Files added / removed

Added: `data/xigamma.*` (8 directories, listed above) and `tests/contract/test_xigamma_sets.py` entries for them; this file. Removed: the 22 module variables and their checkpoint entries.

## Trend since v1.26.2

- Full tier: v1.26.2 note 181 passed, 0 skipped; now 183 passed, 0 skipped (better, two more tests). Fast tier at the last gated head: 457 passed (v1.26.2: 448).
- Tracked text lines, `git diff --shortstat v1.26.2..a834ae4 -- '*.md' '*.sh' '*.py' '*.f90'`: 13 files, 361 insertions, 40 deletions (growth is mostly set READMEs and a data-set contract test; a leanness pass is deferred).
- Not measured: `tests/check.sh` and `evals/run.sh` do not exist in this repository; CI green-on-first-try rate was not computed.
