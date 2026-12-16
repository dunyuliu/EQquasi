# Research -- what to work on after v1.27.5 -- 2026-12-16 (round 3)

Third note of the campaign started by the owner paragraph "Owner, same day
16:40 CST" (2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Rounds 1 and 2 are
`research_2026-12-14_round1.md` and `research_2026-12-15_round2.md`; their
routes tables stand, this note records only what moved. It lands no code.
The last section is the seed for the next slice.

## Budget and goal, as read (unchanged)

No budget stated: self-paced until the goal is met or no route is left,
under the limits on row 1 (the 2026-12-02 not-delegated list; one work pull
request open at a time; shared host sized before every job). Goal: the
refactor toward one PETSc loop first (owner "1a", 2026-12-14 16:39 CST,
steps 2 to 5; end state (h) returns to the owner), then the board's other
stuck items. Round 3 changed three things, so the campaign goes on.

## Since the last note

1. **Refactor step 3 is complete and v1.27.5 is released.** INHERITED from
   the board entries "Row 1, refactor step 3a" to "3d" and "Row 1, release
   v1.27.5", not re-audited by this note: one-rank output byte-identical
   apart from version and date headers; four-rank 1e-9 comparator clean
   except the RK45 bp5 fault files, which differ run to run in the 1.27.0
   baseline too (4 of 6 baseline pairs); release gate 482 fast and 184 full
   e2e passed, 0 skips; two release audits with no blocker or major, three
   minor items on row 22. Gap carried forward: step timings were 0.85 to 1.2
   of baseline on a loaded host; no quiet-host timing of 1.27.5 against
   1.27.0 exists.
2. **A further minor audit item, checked against the source by this note.**
   `src/solveTimeLoopPETScDD.f90:718` (in `ddS2tBuild`) declares
   `pz0 = 0, pone = 1` with initialisers, which gives both the SAVE
   attribute. Read at master `3dbd99d`: the only other uses are as actual
   arguments at lines 841, 843 and 851 (`MatCreateAIJ`, `MatSetValues`); no
   assignment to either. No effect on results as long as that holds.
   Proposed as row 22d.
3. **The rank-dependent triangle of the Schur complement is explained by
   the PETSc source** (read this round, not run; PETSc 3.25.5,
   `src/mat/impls/aij/mpi/mumps/impl/imumps.c`):
   - At one rank a Cholesky factor asks MUMPS for the lower triangle by
     columns (`ICNTL(19) = 2`, about line 2717). At more than one rank it
     asks for the centralized form (`ICNTL(19) = 1`, line 2709), which is
     stored by rows, and the numeric phase then transposes the dense array
     in place (lines 2556 to 2559). That is the "lower at 1 rank, upper at
     4, 8 and 16" of row 20: a storage rule, not a defect, and it can be
     coded as a rule (rank count 1: lower; otherwise: upper) in place of a
     comparison.
   - `MatFactorCreateSchurComplement` returns a symmetrised full copy at
     any rank count (same file, the routine after `MatFactorSetSchurIS`).
     It costs a second dense array on rank 0 (30 GB more on the wide box),
     so it suits the small cases and a hand fill of the other triangle
     suits the wide one.
   - A factor carrying a Schur index set refuses solves at more than one
     rank ("Parallel Schur complements not yet supported from PETSc", lines
     1976 and 2149), and a distributed Schur complement is refused too
     (line 2712). So round 1's open question is answered for this PETSc
     version: one factorization cannot serve both the operator and the
     solves in parallel. The spike's second matrix and separate factor
     (`git diff master...spike-s2t-schur`: `MatGetFactor` on a second
     matrix, `MatFactorSetSchurIS`, `MatFactorGetSchurComplement`) are
     required, not a shortcut to remove, and the dense operator on rank 0
     cannot be avoided through PETSc.
4. **Row 20 is unchanged** (branch `spike-s2t-schur`, head `d4d5a8a`,
   unmerged). **Owner decision 1 is still unanswered.** Host at this note
   (`uptime`, `free -g`, 04:11 CST): load 0.22 on 64 cores, 759 GB
   available of 1,007.

## Routes: what moved

| Route | Round 2 | Now | Why |
|---|---|---|---|
| Refactor steps 4 and 5 | rank 1 (step 3 next) | rank 1, step 4 next | committed scope, owner's stated order; step 3 done |
| S1 Schur build, opt-in path | rank 2, after step 3c | rank 2, after step 4's setup half | the Schur path needs its own matrix and factor (point 3), which is the part of the loop step 4 puts behind the driver; landing it first makes step 4 move two build paths |
| S1 on the wide box | owner decision 1 | owner decision 1 | unchanged; nothing runs before the answer |
| T2 experiment (row 21) | rank 4 | rank 3 as a filler | measurement only; fits beside a gate while the host is quiet |
| Row 22 minor items | not open | rank 4 | P3; 22b and 22d touch `src/` and can ride a later `src/` pull request |
| S2 one operator file | rank 3 | rank 5 | waits on S1 landing |
| S0, T1, S3 | dropped / 5 / 7 | unchanged | nothing new |

"Continue as is" is the first row: the refactor in the design's order.

Why step 4 before the Schur path, tested against the project's own record:
the owner chose the refactor over the build speed-up on 2026-12-14; the
design's binding list (`docs/dev/board_history.md`, "REFACTOR DESIGN",
2026-11-18) has options, matrix, KSP, guard and after-factor bindings,
written before the Schur spike existed; the spike shows a build path needs
to create a second matrix and factor, so the binding list must be checked
against the spike diff before step 4 is coded. That check is a read, costs
no build, and is the first step of the seed.

What would reverse the ranking: step 4's setup half failing byte identity
at one rank with no one-attempt fix (the design's risk 3: inlining across
type-bound calls under `-O3`) stops the refactor for a design round and
puts the Schur opt-in path first, landed in today's code shape; an owner
answer "A" or "B" on decision 1 puts the wide measurement ahead of
everything but an open gate.

## Recommendation

1. Now: refactor step 4, split in two, setup half first (4a: the driver
   type with only the default driver; options, matrix, after-assembly, KSP,
   guard, labels and teardown behind bindings). The per-step half (4b:
   solve, traction pair, diagnostics, after-factor) follows as its own pull
   request. Decided under the 2026-12-02 delegation (order of work and the
   split). Options: A) step 4 as one pull request; B) two halves (chosen);
   C) the Schur opt-in path first. Reason: step 3 was split the same way
   and every sub-pull-request held byte identity; the file is 3,124 lines.
   Undo: merge the halves into one branch.
2. Before any step 4 code: a quiet-host timing of 1.27.0 against 1.27.5
   (closes the gap of point 1 and is step 4's "before").
3. Then the Schur opt-in build path as a driver override (default
   unchanged; option name stated on row 20 before use; sign `-1`; triangle
   by the rule of point 3; issue 270's check rerun on it).
4. Row 21's four RK45 runs beside a gate, only while the host has room.
5. Row 22: 22a to the test owner and 22c as a rerun when a slot is free;
   22b and 22d ride the next `src/` pull request that is not under a byte
   gate of its own, or their own small one.

## Owner decisions open

1. (From round 1, unanswered.) Measuring the Schur build on the wide BP8
   box (estimated peak 350 to 400 GB of this host's 1,007 GB for about 15
   minutes; dense operator 30 GB on rank 0): A) here, alone on the host and
   sized first (recommended; 759 GB were free at this note); B) on Vista;
   C) not at all.

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| Dropping the spike's second assembly and factor to save memory | the Schur factor refuses parallel solves in PETSc 3.25.5 | `imumps.c` lines 1976, 2149 |
| A distributed Schur complement to avoid 30 GB on rank 0 | refused by the PETSc interface | `imumps.c` line 2712 |
| Landing the Schur path before step 4 | it adds a second build path to the code step 4 moves | spike diff, 312 added lines in `src/solveTimeLoopPETScDD.f90` |

## Open questions a reviewer would attack

- Point 3 is a source read of one PETSc version; the triangle rule is
  confirmed by row 20's measurements at 1, 4, 8 and 16 ranks only.
- The step 3 numbers are inherited and the timing is contended.
- Type-bound calls in the time loop are new style for this code; whether
  they cost time per step is unmeasured until 4b.
- The MUMPS users' guide was still not opened; the storage rule is taken
  from PETSc's use of it.

## Seed for the next slice

- State at this note: master `3dbd99d` plus this note's pull request; tag
  `v1.27.5` on `1e56f60`; zero work pull requests open; nothing running;
  kept worktrees `refactor-step2`, `spike-s2t-schur`, `board-row20`,
  `research-r1-board`, `research-r2-board`, `owner-relays-3` stay.
- One workflow conductor, one slice: refactor step 4a. In this order,
  cheapest first:
  1. Read, no build: the design paragraph "REFACTOR DESIGN" in
     `docs/dev/board_history.md` (the "Seam" and "Staged steps" sentences
     only), then `git diff master...spike-s2t-schur -- src` (312 lines).
     Write down which bindings the Schur path would override. If the
     design's list cannot hold a second matrix and factor, amend the list
     on the board before coding (delegation: names inside the design).
  2. Quiet-host timing, before any code: 1.27.0 baseline binary
     (`runs/20261214_refactor_step2/bin_baseline`) against
     `bin/eqquasi-1.27.5`, `test.bp5.qdc.2000` at 1 and 4 ranks, solver 3
     and solver 4, one at a time, load from `uptime` before and after each.
     Label any run with load above 2 as contended.
  3. Code 4a in a worktree: the driver type and the default driver live in
     `src/solveTimeLoopPETScDD.f90` (no new file), under the same
     `HAVE_PETSC` guard as the loop so the build without PETSc still links
     (rule 17a). Setup bindings only; the per-step solve is untouched.
  4. Gate as for step 3: drivers and baseline in
     `runs/20261214_refactor_step2/` (`drive.sh`, `compare.py`,
     `np1_identity.sh`, with the date-line strip of row 22c applied to a
     copy, not to the cited script), byte identity at one rank, 1e-9 at
     four ranks (RK45 bp5 fault files judged against the recorded
     run-to-run noise, `runs/20261215_refactor_step3d/rk_np4_noise.txt`),
     fast tier, local `e2e_fast` with `MACHINE=conda-linux`, CI, code audit
     before landing, version bump, timing after against step 2 above.
  5. Kill: a one-rank byte difference that one bisect-and-fix attempt does
     not remove. Stop, record it on the board, hand back.
- Host: sized before every job (`uptime`, `free -g`, `df -h .`), at most
  two runs at once, each wait one blocking call on the PID recorded at
  launch (`timeout <s> tail --pid=<pid> -f /dev/null`), never a search by
  process name. A specialist silent for an hour is stopped and its work
  taken over or re-dispatched.
- Read before dispatching the slice after this one: the board entries
  "Row 1, research round 3", the step 4a entry the conductor writes, and
  rows 20 to 22.

## Sources

- PETSc 3.25.5, `src/mat/impls/aij/mpi/mumps/impl/imumps.c`, fetched
  2026-12-16 from
  https://gitlab.com/petsc/petsc/-/raw/v3.25.5/src/mat/impls/aij/mpi/mumps/impl/imumps.c
  (lines cited above; read by search for the Schur lines, not in full).
- Not reached: the MUMPS users' guide text for ICNTL(19) (two searches
  returned PETSc pages only).
- No other new literature this round; round 1's list stands.
- Evidence in the repository: `runs/20261215_s2t_schur/`,
  `runs/20261215_refactor_step3d/`, branch `spike-s2t-schur`.
