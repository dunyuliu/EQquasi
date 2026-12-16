# Research -- after refactor step 4c -- 2026-12-16 (round 5)

Fifth note of the campaign (owner paragraph "Owner, same day 16:40 CST",
2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Round 4 is
`research_2026-12-16_round4.md`; its routes table stands, this note records
what moved. It lands no code. Written by a fresh researcher from the round 4
seed.

## Budget and goal, as read

No budget stated: self-paced until the goal is met or no route is left,
under the limits on row 1. Goal: the refactor toward one PETSc loop first
(owner "1a", steps 2 to 5; end state (h) returns to the owner). Read here
as: one cheap measurement by the researcher where it discriminates, one
build slice dispatched at a time, nothing on the wide BP8 model.

## Since the last note

1. **Step 4c landed** (pull request 397, squash `81cb3fb`, v1.27.8, not
   tagged; board pull request 398). Its board entry is "Row 1, refactor
   step 4c".
2. **Step 4c read against the source by this note** (`git show 81cb3fb`,
   `src/solveTimeLoopPETScDD.f90`):
   - The change is what the entry says: the declaration at line 2153 is
     `class(ddDriverBase), allocatable :: drv`, allocated as
     `ddDriverDefault` at line 2573 before the first binding call and
     deallocated after `drv%teardown` at line 3009; 9 lines added, 2
     removed, plus the version.
   - All eleven bindings of `ddDriverBase` are deferred (lines 1775 to
     1785) and all eleven are called through `drv%` in the loop (lines
     2574 to 3009), so an extension must supply every one and none is
     dead.
   - Calls through the driver inside the time loop: three per step
     (`solve`, `recordSolve`, `traction`, lines 2804, 2811, 2865). An
     indirect call costs nanoseconds; a step of the timed case costs 35 ms
     at four ranks. Dispatch itself is therefore about 1e-7 of a step and
     cannot be the 7.7 % of the entry's weakest row; only a change in
     inlining or code layout could, and the one-rank rows (0.997, 1.004)
     show none.
   - INHERITED, not re-read: the four-rank comparator, fast tier,
     `e2e_fast`, the audit, CI.
3. **Quiet-host repeat of the weakest timing row** (MEASURED by this note;
   `runs/20261216_r5_s4np4_quiet/`, script `timing.sh`, `bash -n` before
   launch; `test.bp5.qdc.2000`, solver 4, 4 ranks, alternating pairs of
   the two evidence binaries, one run at a time, ranks unbound; rule fixed
   in the script before the runs: a regression only if the ratio of
   medians exceeds 1.03 and the two ranges do not overlap):

| binary | n | s/step, in run order | minimum | median | maximum |
|---|---|---|---|---|---|
| 1.27.7 | 6 | 0.0436, 0.0446, 0.0404, 0.0551, 0.0403, 0.0340 | 0.0340 | 0.0420 | 0.0551 |
| 1.27.8 | 6 | 0.0449, 0.0471, 0.0409, 0.0547, 0.0503, 0.0441 | 0.0409 | 0.0460 | 0.0547 |

   Ratio of medians 1.096, of means 1.094; paired ratios 1.030, 1.057,
   1.013, 0.993, 1.250, 1.300. The ranges overlap, so by the fixed rule
   this is not a regression. That rule was lenient, and this note does not
   rest on it: the same binary spans 0.034 to 0.055 (60 %) with no other
   user job on the host (`top` at 13:14 showed this run's four ranks and
   one system daemon near half a core; the one-minute load in
   `timing.load` is this batch's own previous run, so the "contended"
   label written into the script was mis-specified and is not used). The
   spread therefore comes from the unbound ranks, not from other users,
   and the unpinned row cannot resolve a few percent. Pooled with the
   conductor's five pairs (1.237, 1.257, 1.024, 1.196, 0.751 from its
   entry), 9 of 11 paired ratios are above 1 (two-sided sign test 0.065;
   pairs are not independent of the placement modes). Reading: a shift of
   5 to 10 % on this one row is neither shown nor excluded by unpinned
   runs.

   **Pinned repeat** (MEASURED by this note;
   `runs/20261216_r5_s4np4_pinned/`, the same script with the driver under
   `taskset -c 8,9,10,11`, four cores of one NUMA node, affinity of the
   four ranks checked with `taskset -cp`; rule fixed in the script before
   the runs: SHIFT if the ratio of medians exceeds 1.03 and the ranges do
   not overlap, NO SHIFT if it is within 0.97 to 1.03, otherwise
   UNRESOLVED):

| binary | n | s/step, in run order | minimum | median | maximum |
|---|---|---|---|---|---|
| 1.27.7 | 6 | 0.07881, 0.07872, 0.07868, 0.07860, 0.07861, 0.07881 | 0.07860 | 0.07870 | 0.07881 |
| 1.27.8 | 6 | 0.07861, 0.07861, 0.07866, 0.07867, 0.07869, 0.07923 | 0.07861 | 0.07867 | 0.07923 |

   Ratio of medians 0.9996: NO SHIFT. The spread of one binary is 0.3 %
   (0.8 % with the one high run of 1.27.8), against 30 to 60 % unpinned.
   Factorization 4.65 to 4.70 s and peak RSS 1,400 to 1,412 MB per rank in
   both. Step 4c carries no measurable cost on this row, and the question
   is closed; step 5 can stack on it.

   Two side results of the same runs, not followed here: (i) on four
   adjacent cores of one NUMA node the step costs 0.0787 s, about twice
   the unpinned 0.034 to 0.055 s, so this case is bound by memory or cache
   placement and the unpinned spread is the scheduler moving ranks between
   placements; (ii) a pinned timing separates two binaries at well under
   1 % with six pairs in half an hour, which the unpinned rows of steps 4a
   to 4c could not do.


4. **What step 5 has left, read from the source.** The design line (2026-11-18,
   `docs/dev/board_history.md` line 988) is "the distributed loop is the
   one loop; solvers 1 and 2 keep their files and call the shared
   routines".
   - Solver 1 (`src/solveTimeLoopMUMPS.f90`, 279 lines) already calls the
     shared routines of step 2 (`writeRunMetadata`, `writeProgressLine`,
     `recordStepGlobaldat`, `printRunSummary`, `initOnFaultKinematics`).
     It has no PETSc call and is the loop of the build without PETSc (rule
     17a), so it cannot use the driver module. For solver 1, step 5 was
     reached by step 2.
   - Solver 2 (`src/solveTimeLoopPETSc.f90`, 816 lines) still carries its
     own copy of three things the driver now owns: the KSP chain (lines
     403 to 439, the same calls in the same order as `defaultSetupKSP`,
     comments apart), the solve with its reason and iteration count (lines
     650 to 673, as `defaultSolve`), and the iteration statistics (lines
     689 to 692, as `defaultRecordSolve`, there under `me == 0`). Its
     guard is not a copy: it also admits CG with GAMG at a tolerance of
     1e-12 or tighter (line 488), so it stays in the file.
   - So step 5 is a small slice: solver 2 calls three default bindings.
     Not checked here: whether `solveTimeLoopPETSc.f90` can `use ddDriver`
     in every machine's object list (`src/makefile`), and whether any gate
     case runs solver 2 with CG and GAMG (a search of `tests/` and
     `compset/` for that option pair found none).
5. **PETSc documentation opened** for the Schur route:
   `MatFactorSetSchurIS` (page for PETSc 3.26.2) names MUMPS and MKL
   PARDISO as the only packages and says nothing on more than one process.
   It does not show that the parallel restriction read from the source in
   round 3 has been lifted; round 3's reading stands.
6. Owner decision 1 (the wide BP8 model) is unanswered; nothing ran on it.

## Routes

| Route | Why it should work here | Evidence | Cost | Risk | Kill criterion | Cheapest discriminating step |
|---|---|---|---|---|---|---|
| A. Continue: refactor step 5 (solver 2 calls the default driver's KSP setup, solve and statistics) | the three blocks are copies by this note's reading; solver 2 is in the one-rank byte gate | point 4 | one small `src/` pull request, v1.27.9 | the driver module may not be linkable from that file on every machine; CG with GAMG has no gate case | a one-rank byte difference on a solver 2 case that one fix attempt does not remove; a failed link without PETSc; per-step time more than 3 % over 1.27.8 outside the spread | a `diff` of the call sequences and the makefile object order, before any edit |
| B. Schur opt-in build path as the second driver | the seam now takes an override; the spike measured the build 10 to 19 times cheaper on the code's matrix (rounds 1, 2, INHERITED) | branch `spike-s2t-schur`, row 20 | one `src/` pull request, minor version, one option name stated on row 20 before use | second matrix and factor; 30 GB dense operator on rank 0 at the wide size; changes the operator's round-off, so default stays off | opt-in off is not byte-identical at one rank; opt-in on fails issue 270's check or the comparator at the tier bar | port the spike's diff onto 1.27.8 as an override and run bp5 at one rank |
| C. Release 1.27.6 to 1.27.8 now | step 4 is closed, which was round 4's condition | rule 21c | one release slice with its audit | a second release follows within a day if step 5 lands | the audit of `v1.27.5..` finds a BLOCKER | none needed |
| D. Rows 21 and 22 (RK45 measurements, minor items) | fillers beside a gate | rows | small | none | per row | per row |
| E. Outside the current approach: reach "one loop" through the PETSc options database (solver 1 becomes the PETSc loop with Cholesky and MUMPS chosen by option) in place of more shared Fortran | it is the owner's end state (h) | owner, 2026-11-13 | removes a loop; changes what `par.solver = 1` means and the build without PETSc that CI uses | results of solver 1 against solver 2 agree at a tolerance, not by bytes (INHERITED, the tier comparator) | owner's word | owner decision 2 below |

"Continue as is" is route A.

## Ranking and reasons

1. **A, step 5, now.** It is the last step the owner's "1a" covers, it is
   small by the source reading, and finishing it puts end state (h) in
   front of the owner with the refactor complete. Its first act is a
   reading that can end it for free.
2. **C, one release for 1.27.6 to 1.27.9, right after step 5.** One audit
   of `v1.27.5..` in place of two a day apart; no user-visible change is
   waiting on a tag.
3. **B, the Schur opt-in path**, after the release, so the first change
   with an option name starts from a tagged, behaviour-identical base.
4. D as fillers. E is the owner's (decision 2).

What would reverse this: the step 5 reading showing the blocks are not
copies or the module cannot be used from solver 2's file (then step 5
closes as reached by step 2, with the reason, and B moves to rank 1 after
the release); an owner answer on decision 1 or 2.

## Recommendation

1. Step 5, one gated behaviour-preserving pull request, v1.27.9: solver 2
   calls the default driver's `setupKSP`, `solve` and `recordSolve`; its
   guard, matrix assembly and scatter stay. Solver 1 is untouched. The
   gate adds a solver 2 case at four ranks to the comparator set, since the
   set has solver 2 at one rank only.
2. Gate script: the case list becomes a parameter of the copied script and
   `bash -n` runs before every launch (the script died on a syntax error
   before the RK45 set at steps 4a and 4c). It stays under `runs/`; no new
   tracked file.
3. Timing rows of a refactor gate run pinned (`taskset -c` on a fixed core
   list around the driver, affinity checked once), alternating pairs; the
   unpinned row stays as the user-facing number only.
4. Then the release, then the Schur opt-in path with the factor contract
   switched to option B there.

## Owner decisions open

1. (From round 1, unanswered.) Measuring the Schur build on the wide BP8
   model (estimated peak 350 to 400 GB of 1,007 GB for about 15 minutes;
   dense operator 30 GB on rank 0): A) here, alone on the host and sized
   first (recommended); B) on Vista; C) not at all.
2. (New, for when step 5 lands.) End state (h), "mumps is a choice of
   petsc": A) keep the native MUMPS loop for now and take the Schur opt-in
   path next (recommended: the native loop is the only loop of the build
   without PETSc, which CI builds); B) retire the native loop now, making
   `par.solver = 1` an alias of the PETSc loop, with the tolerance-level
   difference measured first; C) keep both loops permanently and close row
   1's end state.

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| Reading the 1.077 of step 4c's solver 4, four-rank row as a dispatch cost | three indirect calls per 35 ms step; pinned ratio 0.9996 | points 2 and 3 |
| Settling that row with an unpinned repeat on a quiet host | same-binary spread 60 % with no other user job; ratio 1.096 with overlapping ranges decides nothing | point 3 |
| Labelling a run contended from the one-minute load before it | the load was the batch's own previous run | point 3 |
| Step 5 as work on solver 1 | it has no PETSc call and already uses the shared routines | point 4 |
| A parallel Schur factor serving the solves as well, from the current documentation | the page does not state it | point 5 |

## Open questions a reviewer would attack

- The pinned result holds for one placement (four adjacent cores of one
  NUMA node), one case and one rank count; other placements were not
  timed. Why that placement is twice as slow was not investigated (cache
  and memory bandwidth are a guess, not a measurement).
- Step 5's three blocks were compared by reading call lists, not by a
  `diff`; the conductor's first act is that `diff`.
- Solver 2 with CG and GAMG appears to have no gate case; step 5 moves the
  solve it uses.
- From round 4, still untested: the offset of 1.27.0 against the newer
  binaries in the RK45 bp7 four-rank replicates (permutation test on the
  18 existing runs, row 22e).
- NOT RUN at step 4c and not run here: ifort build, wide BP8 model,
  stoptag and `eqquasi_mode == 2` exit paths, a PETSc call-trace diff.

## Seed for the next researcher and the next slice

Cheapest discriminating step first.

1. Read the step 5 conductor's report. If its first reading ended the
   slice, record step 5 as reached by step 2 and move to the release.
2. Judge step 5 by: the one-rank byte identity of the solver 2 cases, the
   four-rank solver 2 row, the CI build (the link without PETSc), and the
   per-step time of solver 2 against 1.27.8.
3. Then dispatch the release slice (1.27.6 to 1.27.9, rule 21c names each),
   then the Schur opt-in slice.
- State at this note: master `c2a95fc` plus this note's pull request;
  v1.27.8 on master, last tag `v1.27.5`; zero work pull requests open; a
  step 5 conductor is dispatched with this note.
- Worktrees to reap once nothing cites them: refactor-step4a,
  refactor-step4b, refactor-step4c (this note's timing used 4b and 4c as
  `EQQUASIROOT`; binaries are under `runs/`), board-step4b, board-step4c,
  research-r3-board, research-r4-board, research-r5-board after merge.
  Kept: refactor-step2, spike-s2t-schur, board-row20, research-r1-board,
  research-r2-board, owner-relays-3.
- Conductors here end near 50 tool calls: targeted reads, one blocking
  wait per recorded PID, at most two runs at once, timing alone on the
  host.

## Sources

- PETSc manual page `MatFactorSetSchurIS`, PETSc 3.26.2,
  https://petsc.org/release/manualpages/Mat/MatFactorSetSchurIS/ (opened
  2026-12-16).
- Evidence: `runs/20261216_refactor_step4c/`,
  `runs/20261216_r5_s4np4_quiet/` (gitignored, main checkout); `git show
  81cb3fb`; `src/solveTimeLoopPETSc.f90`, `src/solveTimeLoopMUMPS.f90`,
  `src/solveTimeLoopPETScDD.f90` at `c2a95fc`.
