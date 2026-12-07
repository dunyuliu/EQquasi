# EQquasi v1.26.4 — 2026-12-07

Patch release. Covers every untagged `src/` version since v1.26.3: **1.26.4 only** (rule 21c; `git log v1.26.3..f2331e2 -G'EQQUASI_VERSION *=' -- src/globalvar.f90` lists exactly one bump: `f2331e2` 1.26.4, #346). Tag target: master `f2331e2` (the #346 squash-merge), not the commit of this notes PR.

## Behaviour a user can see

- **Checkpoints no longer carry three more never-set variables (1.26.4, #346).** `fric_sw_fs`, `fric_sw_fd`, `fric_sw_D0` (declared in `src/globalvar.f90`) and their three `ckp_ad` calls under `friclaw == 1` in `ckp_consts` (`src/netcdf_io.f90`) are removed; nothing set or read them. The `ckp_consts` comment is corrected to match. A checkpoint written by another version is refused by the existing version check, so a 1.26.3 checkpoint does not resume under 1.26.4 (unchanged contract).
- **One test reworded (#346).** `test_checkpoint_with_old_fric_constants_still_resumes` is now `test_checkpoint_ignores_extra_attributes_on_resume` (`tests/e2e/test_benchmarks.py`): it proves that extra attributes in a current-version checkpoint are ignored, and its docstring says it does not show that an older checkpoint resumes. Closes both minors left open in the v1.26.3 notes.
- Board-only PRs #344, #345, #347, #348: `PATHWAY_FORWARD.md` text, no code. No `scripts/`, `compset/` or `data/` change in the range.
- `git diff --shortstat v1.26.3..f2331e2 -- src scripts tests compset data`: 3 files changed, 7 insertions, 12 deletions.

## Performance

No performance claim. The change removes three scalars and three checkpoint writes; no s/step or memory was measured for it. The only timing is the gate's full e2e stage (3:59:06 on a shared host, not a benchmark).

## Gate evidence ("measured once, unaudited" unless quoting a status file)

- Full tier (`tests/release_gate.sh`: clone, build, fast, full e2e, machine conda-linux) ran on the #346 head `3514c78`: `runs/20261206_c58_gate/out/status.txt` reads `build rc=0`, `fast rc=0`, `e2e_full rc=0`, `done PASS`; fast tier 457 passed, full e2e tier 183 passed (3:59:06), 0 skipped in the summary lines.
- Gate question: `git diff --stat 3514c78 f2331e2` lists one file, `PATHWAY_FORWARD.md` (+17 lines); the tree hashes differ only by that file. Nothing but docs differs between the gated tree and the tag SHA, and no test reads the board, so the full tier was **not rerun** on `f2331e2`; the gate stands for it by tree equality outside `PATHWAY_FORWARD.md`.
- CI on `f2331e2` and the stranger clone (README followed from an empty directory under `env -i` with an empty HOME) are run on that SHA; their run ids, conclusions and exit codes are on the Release page, because a note cannot hold the result of the commit that contains it. The first push run on `f2331e2` (47812244385) was cancelled by the push-concurrency group when the next master push landed (not a test failure); it was re-run once with no competing run in the group.

## Audit

Code audit of `v1.26.3..f2331e2` (the whole tag range), independent auditor, 2026-12-07, quoted: "Verdict: no blockers. PR #346 is clean and v1.26.4 is clear to release on this audit. I found 0 critical, 0 medium, 2 low and 1 advisory." Its findings, quoted in substance:

- Low: the board says the Python `par.fric_*` parameters are kept and "documented as unused", but no such note exists; user docs still describe `fric_sw_fs/fd/D0` as "friclaw == 1, slip weakening" (`docs/user/parameters.md:181-187`, `scripts/defaultParameters.py:195-198`, `PATHWAY_FORWARD.md:1620`). True before the range too; `case.setup` never wrote them.
- Low: no test covers the 1.26.4 removal; `CKP_DROPPED` lists only the 22 names of 1.26.3 and the stub checkpoint uses friclaw 3 (`tests/e2e/test_benchmarks.py:1859-1879`).
- Advisory, suspected and not verified: the friclaw 1/2 branch is empty (`src/faulting.f90:143`); whether input reading rejects friclaw 1 was not checked (rule 2). Pre-existing, outside the range.
- Info: the removed Fortran names are gone from `src/`; checkpoint write and read stay symmetric through the single `ckp_consts` routine; rule 4 and rule 5 hold; version bumped in the same PR as the `src/` change; 28 compset and `data/` `user_defined_params.py` files still set `par.fric_sw_* = 0`, harmless, and the `data/` copies are read-only (rule 8).

## Audit findings and fixes

Applied: none in this release beyond this file. Deferred, all judgment calls (below).

## Open issues (judgment calls, not fixed)

1. `docs/user/parameters.md:181-187` still documents `fric_sw_*` as slip weakening; the file is generated, so the fix goes through its generator, not a hand edit.
2. No test pins the 1.26.4 removal (`CKP_DROPPED` stops at 1.26.3).
3. Whether input reading rejects friclaw 1 (`src/faulting.f90:143`, empty branch): unchecked, owner or code audit.
4. Python `par.fric_*` in every compset and `scripts/defaultParameters.py` have no Fortran consumer; kept.
5. Carried from v1.26.3: base-step choice (board row 19, owner decision), and the non-finite RK45 trial stage abort (code 514) with its out-of-list hook `-eq_rk_plant_508`.

## Files added / removed

Added: this file. Removed: the three module variables and their checkpoint entries.

## Trend since v1.26.3

- Full tier: 183 passed, 0 skipped (v1.26.3 note: 183); fast tier 457 passed (v1.26.3: 457). Unchanged.
- Tracked text lines, `git diff --shortstat v1.26.3..f2331e2 -- '*.md' '*.sh' '*.py' '*.f90'`: 4 files, 34 insertions, 12 deletions (growth is board text; a leanness pass is deferred).
- Not measured: `tests/check.sh` and `evals/run.sh` do not exist in this repository; CI green-on-first-try rate was not computed.
