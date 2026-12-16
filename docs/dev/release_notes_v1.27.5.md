# EQquasi v1.27.5 — 2026-12-16

Patch release (internal refactor, behaviour-preserving). Covers every untagged `src/` version since v1.27.0: **1.27.1, 1.27.2, 1.27.3, 1.27.4 and 1.27.5** (rule 21c). The check, `git log v1.27.0..1e56f60 --oneline -G'EQQUASI_VERSION *=' -- src/globalvar.f90`, lists five bumps:

```
1e56f60 Refactor step 3d: RK45 procedures and ddFltForward become module procedures (v1.27.5) (#386)
4ede336 Refactor step 3c: slip-to-traction operator and fault-pair helpers become module ddS2tOperator procedures (v1.27.4) (#384)
6438469 Refactor step 3b: slip-to-traction helpers that call no host procedure become module ddS2tOperator (v1.27.3) (#382)
a6748bf Refactor step 3a: output writers of the distributed loop become module ddOutputWriters (v1.27.2) (#380)
dd6dc95 Refactor step 2: shared output and summary blocks across the three time loops (v1.27.1) (#377)
```

Tag target: master `1e56f6067925eafcb72cc98d471d2da1f3d82303` (the #386 squash-merge), not the commit of this notes PR.

## Behaviour a user can see

None. No parameter, default, output file, reference result or document for users changed. The five versions move code only:

- **1.27.1 (#377, step 2).** The step-tail `globaldat` lines, the netCDF schedule conditions, the PROGRESS line, the RUN SUMMARY body and the run-metadata, exit-reason and WARNING logic are shared by the three time loops as routines in `src/onFaultHelpers.f90`.
- **1.27.2 (#380, step 3a).** The nine output writers of the distributed loop become module `ddOutputWriters`.
- **1.27.3 (#382, step 3b).** The slip-to-traction helpers that call no host procedure become module `ddS2tOperator`.
- **1.27.4 (#384, step 3c).** The slip-to-traction operator and the fault-pair helpers join `ddS2tOperator`.
- **1.27.5 (#386, step 3d).** The RK45 procedures `rkRhs`, `rkStep`, `rkFinish` become module `ddRK45`; `ddFltForward` joins `ddS2tOperator`.

Board-only PRs in the range (`PATHWAY_FORWARD.md`, research notes under `docs/dev/`) are not part of the code.

## Performance

Measured by the step gates on a shared host, paired back to back, new over base s/step. **MEASURED, not a quiet-host timing.** Setup, s/step and memory per step (board headings `Row 1, refactor step 2`, `3a` to `3d` in `PATHWAY_FORWARD.md`):

| Step | s/step, new over base | Factorization | Peak RSS |
|---|---|---|---|
| 2 (1.27.1) | 1 rank, solver 3: 0.974 (bp5), 0.975 (bp1002), 0.978 (bp7), 1.000 (bp8); 4 ranks 0.86 to 1.09, inside the baseline's own spread | within 5 % | within 4 % |
| 3a (1.27.2) | bp5 np4 0.978, 0.992; bp7 np4 0.990, 1.009 | within 1 % | within 1.2 % |
| 3b (1.27.3) | solver 4 1 rank: bp5 0.963, 0.965; bp7 0.933, 0.944; bp5 4 ranks 1.080, 1.184 (unresolved at the step; settled in 3c: median 0.82, bp7 median 1.07, inside the baseline spread) | within 0.6 % | within 0.6 % |
| 3c (1.27.4) | bp5 np4 0.846, 1.143 (inside the baseline spread); bp5 1 rank 0.944, 0.889; bp7 1 rank 0.962, 0.967 | within 3.4 % | within 0.7 % |
| 3d (1.27.5) | RK45 bp5 np1 0.907, 0.901; bp7 np1 0.994, 0.998; bp7 np4 0.997, 0.982 (RK45 bp5 4 ranks 0.679, 0.980 and solver 4 bp5 4 ranks 0.958, 1.274 are host noise by the board's reading) | within 1 % | within 0.3 % |

Full-tier timing on the tag SHA: e2e tier 3:59:41 against 4:05:27 in v1.27.0's gate; fast tier 1:52 against 1:53 (different host load; not a performance claim). No slowdown is shown; no speed-up is claimed.

## Gate evidence

- Full tier (`tests/release_gate.sh`, machine conda-linux, `GATE_LOCK` `scratch/locks/heavy.lock`) on exactly `1e56f60`: `runs/20261215_release_1.27.5_gate_1e56f60/g/status.txt` reads `clone head 1e56f6067925eafcb72cc98d471d2da1f3d82303`, `build rc=0`, `fast rc=0`, `e2e_full parked 14:24:31`, `e2e_full running 14:24:32`, `e2e_full rc=0` (18:24:15), `done PASS`. Fast tier: 482 passed, 184 deselected (1:52). Full e2e tier: 184 passed, 482 deselected, 3 warnings (3:59:41). `grep -ci skipped` on `build.log`, `fast.log`, `e2e_full.log`: 0, 0, 0.
- CI on `1e56f60`: run 49637014449, attempt 2, conclusion success (`gh run view 49637014449 --json conclusion,attempt,headSha` read `success`, `2`, `1e56f6067925eafcb72cc98d471d2da1f3d82303`). Attempt 1 was cancelled by the concurrency group when the next push arrived; attempt 2 is the rerun on the same SHA.
- Gate question: the full tier and CI ran on `1e56f60`, the tag target. This notes PR is a docs-only commit on top of it and is not the tag target; the board commit between them (`14c62ca`, #387) changes `PATHWAY_FORWARD.md` only, which no test reads for the code.
- The stranger clone (README followed from an empty directory under `env -i`, empty HOME, machine conda-linux) is run on `1e56f60`; its result is on the Release page.

## Not run

- Quiet-host timing (all performance numbers above are shared-host).
- The `stoptag` and `eqquasi_mode == 2` exit paths: audited by reading only.
- The ifort (ls6) build.
- The wide BP8 model.
- The RK45 trial-stage abort hook `-eq_rk_plant_508`, beyond `e2e_fast`.
- Multi-rank bit-reproducibility: multi-rank runs are not reproducible run to run, also in v1.27.0; the multi-rank comparisons are at tolerance 1e-9 file by file, not byte for byte.

## Audit

Two independent read-only code audits that together cover `v1.27.0..1e56f60` (rule 21a, 21c), quoted.

**(A) `v1.27.0..a6748bf` (#377, #380), read in full:** "Overall verdict: PASS. I found no behaviour change in either PR, only three MINOR issues." The `stoptag` (`itStep-1 < nstep`) and `eqquasi_mode == 2` warning branches are identical to v1.27.0; the helpers are identical line for line; the nine writer bodies match; no new `SAVE`; the retargeted tests are no weaker (run-summary test 1 loop to 3 loops, mode-2 test 2 to 3 loops).

- A1 `tests/contract/test_io_contracts.py:116`: the `globaldat` bounds test scans only `solveTimeLoopMUMPS.f90` (now 0 `globaldat` writes) and `library_output.f90`, so an out-of-range write in `recordStepGlobaldat` (`src/onFaultHelpers.f90:265-277`) would not be caught.
- A2 `src/onFaultHelpers.f90:299-300`: the comment says callers limit PROGRESS to rank 0, but `solveTimeLoopPETSc.f90:770` and `solveTimeLoopMUMPS.f90:255` check only `mod(it,100)==0` (runtime unchanged from v1.27.0; the comment is wrong).
- A3 `runs/20261215_refactor_step3a/np1_identity.sh:6`: does not ignore `# date=` lines, so `np1_identity.txt` reports `differing=20` while all 20 bp8 files differ only in the date line.

**(B) `a6748bf..1e56f60` (#382, #384, #386), read in full, `diff -w` of all 16 moved bodies:** "Overall verdict: PASS. No BLOCKER or MAJOR. Every moved procedure is behaviour-identical to its old contained body at a6748bf." Moved bodies changed only in headers (use-only lists, argument declarations, local scratch) and call sites gaining arguments; no statement dropped or reordered; no MPI collective or flush moved; argument order checked at `src/solveTimeLoopPETScDD.f90:2383, 2453, 2515, 2601-2606`; lower bounds of `lbase`, `allLoc`, `locFlt`, `beIdx`, `beEs`, `rloc`, `uloc`, `rkK` start at 1; `stoptag` is a `globalvar`, so `if (clip) stoptag = 1` in `rkStep` still reaches the host checks; no fallback, placeholder, swallowed error or test change.

- B1 (evidence only) `runs/20261215_refactor_step3d/compare_1e-9.txt`: stopped with `FileNotFoundError` at `cmpall/test.bp8.qdc.gs.10.ti2_s4_np4_a/result/cycle0/` (the RK45 bp8 case aborts 511 by design in 1.27.0 too), so the bp8 4-rank rows were never compared in that file. **Resolved:** the comparator was rerun with a guard for a missing result directory (read-only on the data): `runs/20261215_refactor_step3d/compare_1e-9_rerun.txt`, 17 base cases, every row 0 failing files at 1e-9 and 0 new-only failures. Its two bp8 rows read `test.bp8.qdc.gs.10_s3_np4_a | 38 | 17,0 | 38,0 | 17,0 | 0 [] | 0` and `test.bp8.qdc.gs.10_s4_np4_a | 38 | 17,0 | 38,0 | 17,0 | 0 [] | 0` (38 files each, 17 byte-identical, 0 failing).

## Audit findings and fixes

Applied: none beyond this file. Deferred: A1, A2, A3 (MINOR, judgment calls, none a rule violation); B1 resolved by the rerun above. No `src/` or test file is edited by this release.

## Open issues

1. A1: extend the `globaldat` bounds test to `src/onFaultHelpers.f90`.
2. A2: correct the PROGRESS comment at `src/onFaultHelpers.f90:299-300` (or limit the call to rank 0; that would be a behaviour change, owner's call).
3. A3: make `runs/20261215_refactor_step3a/np1_identity.sh` ignore `# date=` lines (evidence script, untracked output).
4. Everything under "Not run" above.

## Files added / removed

Added: this file and its line in `docs/dev/README.md`. Removed: none.
