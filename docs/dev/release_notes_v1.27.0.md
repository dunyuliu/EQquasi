# EQquasi v1.27.0 — 2026-12-08

Minor release (new optional input parameter, default behaviour unchanged). Covers every untagged `src/` version since v1.26.4: **1.27.0 only** (rule 21c; `git log v1.26.4..e7597e1 -G'EQQUASI_VERSION *=' -- src/globalvar.f90` lists one bump: `e7597e1`, #361). Tag target: master `e7597e1` (the #361 squash-merge), not the commit of this notes PR.

## Behaviour a user can see

- **New parameter `par.dt_cfl_factor`, default 0.5 (1.27.0, #361).** It scales the base time step of the existing time loop: `dt = min(f*dx/vpmax, f*400/vpmax)`. Allowed range: finite, greater than 0 and at most 0.5; larger or non-finite values stop the run, and it is refused together with the RK45 integrator (which has its own step control). `case.setup` writes a `dt_cfl_factor` line to `model.txt` only when the value differs from 0.5; `runInfo.json` records the factor.
- **The default reproduces existing results.** How that was shown, and its limit: (1) the code audit below read the old expression `0.5d0*dx/vpmax` (v1.26.4 `src/read_input.f90:440`) against the new one (`src/read_input.f90:463`), same operation order, 0.5 exact in binary, gfortran builds without `-ffast-math`; (2) a default case's `model.txt` is byte-identical to before; (3) the full tier passed against the unchanged references. There was **no separate bit-for-bit run** of old against new binary, and the ifort build (machine ls6) was not examined.
- **Gate script (#354).** `tests/release_gate.sh` writes `e2e_full parked <time>` before waiting for the heavy lock and `e2e_full running <time>` once it holds it; a contract test covers the order.
- Board-only PRs in the range: `PATHWAY_FORWARD.md`, `docs/dev/design_row19_base_step_factor.md`, release notes of v1.26.4; user docs `docs/user/{parameters,running-a-case,troubleshooting}.md` carry the new parameter (generated file untouched by hand).

## Performance

No default-path performance claim. Per-factor cost, measured once and unaudited (`runs/20261208_c61_dtmeas/table.csv`, binary of #361): bp7 full event 1358 / 2179 / 3661 steps at factor 0.5 / 0.25 / 0.125 against 455 for RK45; step count scales as 1/factor. Accuracy table and the base-step decision are on board row 19; the default stays 0.5 (owner decision).

## Gate evidence

- Full tier (`tests/release_gate.sh`, machine conda-linux) on the #361 head `dc74a49`: `runs/20261207_c61_gate_dc74a49/g/status.txt` reads `build rc=0`, `fast rc=0`, `e2e_full rc=0`, `done PASS`; fast tier 482 passed, 184 deselected (1:53); full e2e tier 184 passed (4:05:27); `grep -ci skipped` on the three logs: 0.
- Gate question: `git diff --stat dc74a49 e7597e1` lists no file (identical trees, squash). `git diff --name-only e7597e1 87a82fb` lists `PATHWAY_FORWARD.md` only. No test reads the board, so the full tier was **not rerun** on the tag SHA; the tier stands on tree identity.
- CI on `e7597e1`: run 48001369095, conclusion success. The stranger clone (README followed from an empty directory under `env -i`, empty HOME) is run on the tag SHA; its result is on the Release page.

## Audit

Code audit of `v1.26.4..87a82fb` (read-only, independent auditor, 2026-12-08), quoted: "Overall verdict: PASS. No BLOCKER or MAJOR." The default 0.5 gives the same time step as before (by reading the code, not by running both binaries); the gate fails loudly; 1.27.0 is consistent; the new path is tested at 0.25 and 0.5 with real binary runs; no new skip or loosened tolerance. Findings, all MINOR:

- `tests/contract/test_dt_cfl_factor.py:69-72`: solver rejection of a bad factor (`stop 515`) is only checked by counting the stop in the source.
- `src/makefile:141` (ls6, ifort): bit-identity of the default not shown there.
- `tests/e2e/test_benchmarks.py:584-586`: the halving check assumes the floor `dt` is hit in the first 101 steps of both runs; it cannot pass if the code is wrong.
- `src/read_input.f90:325`: a read error other than end-of-file is treated as "line absent" (same as neighbouring keywords).
- `src/read_input.f90:365`: the log prints the factor as `F6.3`; `runInfo.json` keeps full precision.

## Audit findings and fixes

Applied: none beyond this file. Deferred: the five MINOR items above (judgment calls).

## Open issues

1. The five MINOR audit items above.
2. Whether the base step should change by default (accuracy at 0.5: bp7 peak slip rate about -7.6 % against RK45): owner decision, board row 19; no default changes here.
3. The gate runs the e2e stage after a failed build or fast tier (audit note, outside the range).

## Files added / removed

Added: this file. Removed: none.
