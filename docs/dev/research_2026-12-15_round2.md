# Research -- what to work on after v1.27.0 -- 2026-12-15 (round 2)

Second note of the campaign started by the owner paragraph "Owner, same day
16:40 CST" (2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Round 1 is
`research_2026-12-14_round1.md`; read its routes table first, this note
only records what moved. This note lands no code. It is also the seed for
whoever continues the campaign: the last section says what to dispatch next.

## Budget and goal, as read (unchanged)

Self-paced, no end date, under the limits on row 1. Goal: the board's stuck
items, the refactor toward one PETSc loop first. Stop when the goal is met or
two rounds change nothing. Round 2 changed two things, so the campaign goes
on.

## Since the last note

1. **Refactor step 2 landed** (pull request 377, master `dd6dc95`, version
   1.27.1, not tagged). INHERITED from the board entry "Row 1, refactor step
   2 (2026-12-15)", not re-audited here: 346 one-rank result files over 10
   cases, 326 byte-identical and 20 differing only in the version header
   line; 0 failing files at 4 ranks under the 1e-9 comparator; fast tier 482
   passed; local `e2e_fast` 141 passed and 1 failed with `MACHINE` unset,
   passing on rerun with it set. Seen in the merged diff and not examined:
   two contract tests changed with the source
   (`tests/contract/test_bp8_output_format.py`,
   `tests/contract/test_io_contracts.py`), and the audit's one advisory says
   a PETSc build with 64-bit indices would no longer compile. Both belong in
   the next audit's scope.
2. **The Schur-complement build passed both kill criteria on EQquasi's own
   matrix** (row 20, steps (i) and (ii); spike branch `spike-s2t-schur`,
   head `d4d5a8a`, not for merge). Result lines re-read by this note from
   `runs/20261215_s2t_schur/` (the `EQ_S2T_SCHUR` and `EQ_S2T built sec`
   lines); one run each, host load 1.8 to 10, so seconds are not quiet-host:

| case | ranks | columns | largest difference / largest entry | solve build, s | Schur symbolic + numeric, s | solve / Schur | MUMPS MB, Schur / ordinary | triangle read |
|---|---|---|---|---|---|---|---|---|
| `test.bp5.qdc.2000` | 1 | 11,346 | 8.39e-16 | 346.6 | 1.39 + 22.20 | 14.7 | 2,544 / 1,679 | lower |
| `test.bp5.qdc.2000` | 4 | 11,346 | 8.39e-16 | 168.2 | 1.37 + 7.51 | 18.9 | 4,156 / 2,017 | upper |
| `test.bp8.qdc.gs.10` | 8 | 2,646 | 7.49e-16 | 2.73 | 0.10 + 0.15 | 10.7 | 594 / 471 | upper |

   The second assembly adds 0.03 to 1.0 s (the `EQ_S2T_SCHUR_ASM` lines) and
   is not in the Schur column. The solve-built operator equals minus the
   MUMPS Schur complement (`rel_scale = -1`). The difference is normalised by
   the largest entry of the operator, so it bounds the large entries tightly
   and the small ones only in absolute terms. Memory while the Schur
   factorization runs: 1.26 to 2.06 times the ordinary factorization (the
   model benchmark of round 1 said 1.5 to 1.8).

   Reading: the route is kept. Against the kill criteria: difference under
   1e-9 with an exact sign relation (pass); Schur time 5.3 to 9.3 % of the
   solve build, bar one third (pass). The gain is 11 to 19 times on these
   three runs (n = 3: direction and size only), below the 21 to 26 of the
   model matrix and rising with the column count.

   Not measured: the wide BP8 box (owner decision 1 of round 1, unanswered);
   more than 8 ranks; a quiet host; a time loop that runs on the
   Schur-built operator; issue 270's proportionality check on it.

## Routes: what moved

| Route (round 1 name) | Round 1 | Now | Why |
|---|---|---|---|
| Refactor steps 2 to 5 | rank 1 | rank 1, step 2 done | committed scope; next is step 3, first sub-PR (output writers) |
| S1 Schur build | rank 2, model evidence only | rank 2, measured on the code's matrix | both kill criteria passed |
| S0 runtime batch size | rank 6 | dropped unless S1 dies on the wide box | a 13 to 21 % lever against a 10 to 19 times one |
| S2 one operator file for all rank counts | rank 3 | rank 3 | unchanged; S1 returns the operator whole on rank 0, which is the natural place to write one file |
| T2 experiment (row 21), T1, S3 | ranks 4, 5, 7 | unchanged | nothing new |

## Recommendation

1. Now: refactor step 3, first sub-PR (output writers), one gated
   behaviour-preserving pull request.
2. After step 3's slip-to-traction sub-PR: land the Schur build as an
   opt-in build path (default unchanged, so existing cases reproduce; its
   option name stated on row 20 before use under the 2026-12-02 delegation;
   the sign and the rank-dependent triangle handled explicitly; issue 270's
   check rerun on it). Making it the default changes results at round-off
   and is the owner's decision, to be put with the wide-box numbers.
3. Row 21's four RK45 runs fit beside a refactor gate only if the host has
   room; they are measurement only.
4. Release: 1.27.1 is internal only; batch it with the step 3 versions in
   one release that names each (rule 21c), unless the owner wants it tagged
   now.

What would reverse this: the wide-box Schur run exceeding the sized memory or
losing its gain puts S0 and S3's offline rank scan back; a step 3 sub-PR
that cannot hold byte identity at one rank stops the refactor for a design
round.

## Owner decisions open

1. (From round 1, unanswered.) Measuring the Schur build on the wide BP8 box
   (estimated peak 350 to 400 GB of this host's 1,007 GB for about 15
   minutes; dense operator 30 GB on rank 0): A) here, alone on the host and
   sized first; the mid-size condition is now met by the gs.10 run
   (recommended); B) on Vista; C) not at all.

## Seed for the next slice

- State at this note: master `5eebd7e` plus this note's pull request; zero
  work pull requests open; nothing running; worktrees `refactor-step2`,
  `spike-s2t-schur`, `board-row20`, `research-r1-board` are kept (binaries
  and evidence were built from them).
- Next dispatch: one workflow conductor, one slice: refactor step 3, first
  sub-PR. Scope: the output writers of the distributed loop's contained
  block in `src/solveTimeLoopPETScDD.f90` (`ddColsToFile`, `ddWriteNodal`,
  `ddWriteMeshFiles`, `ddIOCheck`, `ddTextRecords`, `ddProfSetup`,
  `ddWriteProf`, `ddWriteCplot`, `ddProfLines`) become module procedures
  with their host-shared variables passed or held in a state type; the
  design's stated risk is a missed host variable that compiles silently
  because `globalvar` has a same-named global. Gate as for step 2: the
  baseline and drivers in `runs/20261214_refactor_step2/` (`drive.sh`,
  `compare.py`, `np1_identity.sh`, baseline binary in `bin_baseline`),
  byte identity at one rank, 1e-9 at four ranks, fast tier, local
  `e2e_fast` with `MACHINE=conda-linux`, CI, code audit before landing
  (with the two items of point 1 above in its scope), version bump,
  performance before and after. Conductors run out of context near 50
  tool calls: targeted reads, one specialist at a time, one blocking wait
  on a recorded PID.
- Read before dispatching: the rule card, the board entries "Row 1,
  research round 1 (2026-12-14)", "Row 1, refactor step 2 (2026-12-15)",
  "Row 20, Schur spike step (i)", and rows 20 and 21.

## Sources

No new literature this round; round 1's list stands. Evidence:
`runs/20261215_s2t_schur/` and `runs/20261214_refactor_step2/` of the main
checkout.
