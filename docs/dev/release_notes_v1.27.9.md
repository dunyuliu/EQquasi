# EQquasi v1.27.9 — 2026-12-17

Patch release (internal refactor, behaviour-preserving). Covers every untagged `src/` version since v1.27.5: **1.27.6, 1.27.7, 1.27.8 and 1.27.9** (rule 21c). The check, `git log v1.27.5..2228421 --oneline -G'EQQUASI_VERSION *=' -- src/globalvar.f90`, lists four bumps:

```
322c478 Refactor step 5: solver 2 calls the default driver's KSP chain, solve and statistics (v1.27.9) (#400)
81cb3fb Refactor step 4c: polymorphic driver, factor contract documented (v1.27.8) (#397)
6406702 Refactor step 4b: after-factor, solve, traction and solve-statistics bindings (v1.27.7) (#393)
0626d14 Refactor step 4a: abstract driver type with the default driver, setup bindings (v1.27.6) (#391)
```

Tag target: master `2228421bf78ebf30d96c4f611dcd3486dd4603c5` (#402, a board-only commit on top of the #400 squash), not the commit of this notes PR.

## Behaviour a user can see

None. No parameter, default, output file, reference result or document for users changed. The four versions move code behind a solver-driver type in `src/solveTimeLoopPETScDD.f90`:

- **1.27.6 (#391, step 4a).** Abstract driver type `ddDriverBase` with the default driver `ddDriverDefault` (KSPPREONLY + PCCHOLESKY + MUMPS); seven setup bindings: options, matrix setup, after-assembly, KSP setup, guard, labels, teardown.
- **1.27.7 (#393, step 4b).** Four per-step bindings: after-factor, solve, traction, solve statistics.
- **1.27.8 (#397, step 4c).** The time loop's driver becomes `class(ddDriverBase), allocatable`, so an extension's overrides are reachable; the factor contract (the after-factor binding returns the handle as an argument) is documented.
- **1.27.9 (#400, step 5).** Solver 2 (`src/solveTimeLoopPETSc.f90`) calls the default driver's KSP setup, solve and solve statistics in place of its own copies; its guard (CG with GAMG at rtol <= 1e-12 admitted) is unchanged. `src/makefile` gains one prerequisite inside the conda-linux PETSc object list; the build without PETSc is untouched.

Board-only PRs in the range (`PATHWAY_FORWARD.md`, research notes under `docs/dev/`) are not part of the code.

## Evidence for the solver 2 CG + GAMG path

No gate case runs solver 2 with `-ksp_type cg -pc_type gamg` (known minor item 22g below). The step 5 change was measured inert on that path (`par.solver = 2`, `-ksp_type cg -pc_type gamg -ksp_rtol 1e-12`, `test.bp5.qdc.2000`, 1.27.8 against 1.27.9, `runs/20261216_r6_s2gamg/`, MEASURED by the research round 6): 5 of 5 runs rc 0; 1 rank 35 of 35 files of `result/cycle0` byte-identical, mean KSP iterations per solve 13.68 in both; 4 ranks 35 files, 0 fail at 1e-9, 0 new-only failures.

## Performance

Measured by the step gates on a shared host, new over base, ratio of s/step (board headings `Row 1, refactor step 4a`, `4b`, `4c`, `5` and `research round 5` in `PATHWAY_FORWARD.md`). **MEASURED, not a quiet-host timing.**

| Step | s/step, new over base | Factorization | Peak RSS |
|---|---|---|---|
| 4a (1.27.6) | over 1.27.0, `test.bp5.qdc.2000`: solver 3 np1 0.987, np4 0.967; solver 4 np1 0.957, np4 0.965 | within 2 % | within 0.7 % |
| 4b (1.27.7) | over 1.27.6: solver 3 np1 0.998, np4 1.019 (three pairs); solver 4 np1 0.993, np4 1.004 and 0.993 | within 1.5 % | within 1.5 % |
| 4c (1.27.8) | over 1.27.7: solver 3 np1 0.997, np4 0.950; solver 4 np1 1.004; solver 4 np4 1.077 unpinned (spread 30 %), re-measured pinned 0.9996 (spread 0.3 %, research round 5) | not re-recorded | not re-recorded |
| 5 (1.27.9) | over 1.27.8, pinned `taskset -c 8-11`: solver 2 np4 1.003, np1 1.002 (rerun); solver 3 np4 about 1.00; solver 4 np4 0.98 and 0.957 (load about 20, solver 4 untouched) | not re-recorded | not re-recorded |

Full-tier timing on the tag SHA: e2e tier 4:09:47 against 3:59:41 in v1.27.5's gate, fast tier 1:52 against 1:52. The host load differed (16 to 21 at this gate's start against near idle), so this is not a performance claim. The stranger-clone run of `bp5.qdc.2000` (3 ranks, unpinned, load about 19) took 0.7501 s/step against 0.6506 in v1.27.5's stranger run (load 0.2). Both runs took 4483 steps. Factorization took 5.34 s against 5.295 s. No slowdown is shown; no speed-up is claimed.

## Gate evidence

- Full tier (`tests/release_gate.sh`, machine conda-linux, `GATE_LOCK` `scratch/locks/heavy.lock`, launched under a shared `scratch/heavy.lock` and a 28800 s wall cap) on exactly `2228421`. `runs/20261217_release_1.27.9_gate_2228421/g/status.txt` reads `clone head 2228421bf78ebf30d96c4f611dcd3486dd4603c5`, `build rc=0`, `fast rc=0`, `e2e_full rc=0` (02:05:33) and `done PASS`.
  - Fast tier: 482 passed, 184 deselected (1:52).
  - Full e2e tier: 184 passed, 482 deselected, 3 warnings (4:09:47).
  - `grep -ci skipped` on `build.log`, `fast.log` and `e2e_full.log` gives 0, 0, 0.
- CI on `2228421`: run 49971007151, attempt 1, conclusion success (`gh run view 49971007151 --json conclusion,attempt,headSha`).
- Stranger clone of `2228421`, `README.md` followed from an empty directory under `env -i` with an empty HOME (`scratch/stranger_1.27.9/stranger.log`):
  - Conda env create took 222 s. As in v1.27.5, the env was created with an explicit prefix, because the host's base already has an `eqquasi-petsc` env.
  - `bash install.eqquasi.sh -m conda-linux` took 57 s, then `source install.eqquasi.sh`.
  - `create.newcase mycase bp5.qdc.2000`, then `./case.setup` (1 s).
  - `bash run.sh` exited `rc=0` in 3373 s: 4483 steps, 0.7501 s/step, factorization 5.34 s. Peak RSS was 1109532 kB, from `/usr/bin/time -v` on `run.sh` (the largest single process, not a maximum over rank files).
  - A first attempt stopped at `install.eqquasi.sh:55` (`MACH: unbound variable`). The test script's own `set -u` had leaked into the sourced install script; a new user's shell has no `set -u`. That attempt is kept at `scratch/stranger_1.27.9_try1_harness_nounset`, and the rerun started again from a fresh clone.
- The gate question: CI, the full tier and the stranger clone all ran on `2228421`, the tag target. This notes PR is a docs and board commit on top of it and is not the tag target.

## Not run

- Quiet-host timing beyond the pinned rows above.
- The ifort (ls6) build.
- The wide BP8 model.
- The `stoptag` and `eqquasi_mode == 2` exit paths: audited by reading only.
- A PETSc call-trace diff (call order checked by reading the diffs and by the one-rank byte identity of every step).
- Multi-rank bit-reproducibility: multi-rank runs are not reproducible run to run, also in v1.27.0; multi-rank comparisons are at tolerance 1e-9 file by file.

## Audit

One read-only code audit of `v1.27.5..2228421` (rule 21a, 21c), quoted verbatim:

> VERDICT: PASS
> BLOCKER 0, MAJOR 0, MINOR 3
>
> MINOR tests/contract/test_mumps_workspace_setting.py:46 — Since step 4a moved the KSP chain into `defaultSetupKSP`, this check for the distributed loop passes on file layout alone: the function's body sits above the loop's `KSPSetUp`, and no test checks that the loop calls `drv%setupKSP` (the only `drv%` pattern under tests/ is solver 2's, line 63). Quoted: `("src/solveTimeLoopPETScDD.f90", r"call\s+KSPSetUp\s*\(\s*ksp"),`
>
> MINOR tests/contract/test_mumps_workspace_setting.py:64 — Confirmed: the solver 2 test pins the `setupKSP` call before `KSPSetUp`, but not which driver type is allocated at src/solveTimeLoopPETSc.f90:408 (`allocate(ddDriverDefault :: drv)`). Quoted: `setup_at = _pos(code, r"call\s+KSPSetUp\s*\(\s*ksp", bound)`
>
> MINOR src/solveTimeLoopPETScDD.f90:1761 — Confirmed: the comment calls `Fmm` an out argument while the interface declares it `intent(inout)`. Quoted: `! Factor contract: the after-factor binding returns the factor handle as an out argument`
>
> INFO src/solveTimeLoopPETScDD.f90 (defaultSolve) — Confirmed it changes nothing at runtime: on a negative reason, `kspIts = 0` is never read, because both loops call `MPI_ABORT` on `kspReason%v < 0` before `recordSolve` (src/solveTimeLoopPETSc.f90:626, distributed loop line 2805). Quoted: `if (kspReason%v < 0) return`
>
> Claim checks (read from the diff of each squash commit):
> - **Same PETSc calls, order, arguments and aborts:** each removed block reappears unchanged inside its binding.
>   - Solver 2 no longer calls `KSPGetIterationNumber` after the convergence check. It now runs inside `solve`, only when the solve converged, so the converged path makes the same calls and the abort path makes none.
>   - The RK45 module (`ddRK45`) has no changes in the range.
> - **Build without PETSc:** untouched. `OBJ_PETSC = solveTimeLoopPETSc.o solveTimeLoopPETScDD.o` is set only in the conda-linux branch of src/makefile, so the new prerequisite has no effect on other machines.
> - **Allocate/deallocate:** each `allocate(ddDriverDefault :: drv)` has a `deallocate(drv)` before finalize (src/solveTimeLoopPETSc.f90:771, distributed loop line 3010). Neither routine returns early, the other exits are `MPI_ABORT`, and the `nnzD`/`nnzO` allocations are freed inside `defaultSetupMatrix`.
> - **Version:** `EQQUASI_VERSION` moved `'1.27.5'` to `'1.27.9'`, and each of the 4 squashes (0626d14, 6406702, 81cb3fb, 322c478) changes src/globalvar.f90.
> - **Other commits:** board/docs only. `git diff --stat v1.27.5..2228421` lists only src/, the contract test, PATHWAY_FORWARD.md and docs/dev/ (research rounds 3–6, release_notes_v1.27.5.md, README.md), and every src/ and test change falls inside the four squashes.
>
> Nothing was written or committed.

The MINOR at line 46 was re-read against the source by the conductor (the parametrize entry at lines 45-47 names only the `KSPSetUp` pattern). No finding is a BLOCKER or MAJOR, so the release proceeds; the three MINOR items are listed below.

## Known minor items (board row 22, open)

1. 22a: `tests/contract/test_io_contracts.py:116` does not scan `recordStepGlobaldat` in `src/onFaultHelpers.f90` for the globaldat bounds check.
2. 22b: the PROGRESS comment at `src/onFaultHelpers.f90:299-300` says the caller gates to rank 0; the callers do not.
3. 22c: the untracked evidence script `runs/20261215_refactor_step3a/np1_identity.sh` does not ignore `# date=` lines.
4. 22d: `src/solveTimeLoopPETScDD.f90` (`ddS2tBuild`) declares `pz0 = 0, pone = 1` with initialisers (implicit SAVE; no effect on results today).
5. 22e: the 4-rank RK45 bp7 row of the refactor gate needs the replicate-noise treatment the bp5 row has (the 1e-9 bar sits inside the same-binary spread).
6. 22f: `tests/contract/test_mumps_workspace_setting.py:64` checks solver 2's `drv%setupKSP` call but not the driver type allocated at `src/solveTimeLoopPETSc.f90:408`.
7. 22g: no gate case runs solver 2 with CG and GAMG (see the evidence section above).
8. New in this audit (not yet a board item): `tests/contract/test_mumps_workspace_setting.py:46` passes for the distributed loop on file layout alone; no test checks that the loop calls `drv%setupKSP`.
9. The comment at `src/solveTimeLoopPETScDD.f90:1761` calls `Fmm` an out argument beside `intent(inout)` (wording only).
