# Research -- after refactor steps 4a and 4b -- 2026-12-16 (round 4)

Fourth note of the campaign (owner paragraph "Owner, same day 16:40 CST",
2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Round 3 is
`research_2026-12-16_round3.md`; its routes table stands, this note records
what moved. It lands no code. It is also the hand-off to a fresh researcher:
the writer of this note is at its context limit. No new literature search
was made this round.

## Budget and goal, as read (unchanged)

No budget stated: self-paced until the goal is met or no route is left,
under the limits on row 1. Goal: the refactor toward one PETSc loop first
(owner "1a", steps 2 to 5; end state (h) returns to the owner).

## Since the last note

1. **Step 4a landed** (pull request 391, squash `0626d14`, v1.27.6, not
   tagged). Re-read by this note: `runs/20261216_refactor_step4a/np1_identity.txt`
   (381 files, 361 byte-identical, 20 version-header only, 0 differing) and
   the timing table of the board entry (1.27.6 over 1.27.0 between 0.957
   and 1.017 per step, one run each, quiet host). INHERITED, not re-read:
   four-rank comparator, fast tier, `e2e_fast`, two audits. Its kill
   criterion did not fire.
2. **Step 4b landed as a partial cut** (pull request 393, squash `6406702`,
   v1.27.7, not tagged). Bound: after-factor, solve, traction, solve
   statistics. Not bound: the RK45 solve, the solver 4 slip-to-traction
   branch, diagnostics beyond the solve statistics. Two open audit items
   (`runs/20261216_refactor_step4b/audit_open_items.md`, read by this note):
   the loop's driver variable is a fixed concrete type, so an override is
   unreachable; the driver does not own the factor, it fills the loop's
   handle. Both are accurate and are the remaining step 4 work, not a
   behaviour defect.
3. **A gate flag on RK45 bp7 at four ranks was examined before stacking.**
   MEASURED by this note from existing result folders: the two files failing
   the 1e-9 comparator were `fltst_strk100dp000.txt` and
   `fltst_strk100dp100.txt` (one column, rows 96 to 100 of 101, a few 1e-9
   relative), not the fault NetCDF files as first recorded; the one-rank
   run of the same case is byte-identical. With two runs per binary the
   pattern (1.27.7 against the others failing 6 of 8 pairs, 1.27.6 against
   1.27.0 0 of 4) did not separate noise from a four-rank-only shift.
4. **Replicates settled step 4b's part** (conductor's measurement,
   `runs/20261216_rk_bp7_np4_noise/analysis.txt`, the summary lines re-read
   by this note; 6 runs per binary, rule fixed before the runs):

| pairs | n | median | maximum | failing 1e-9 |
|---|---|---|---|---|
| within 1.27.0 | 15 | 1.51e-9 | 5.58e-9 | 5 |
| within 1.27.6 | 15 | 2.82e-9 | 5.66e-9 | 8 |
| within 1.27.7 | 15 | 1.67e-9 | 3.65e-9 | 2 |
| 1.27.0 against 1.27.6 | 36 | 2.69e-9 | 5.76e-9 | 18 |
| 1.27.0 against 1.27.7 | 36 | 2.60e-9 | 5.78e-9 | 23 |
| 1.27.6 against 1.27.7 | 36 | 1.71e-9 | 5.96e-9 | 13 |

   Reading: NOISE by the fixed rule, and step 4b is cleared on a second
   ground the rule did not use: 1.27.6 against 1.27.7 (the step 4b change
   alone) is as close as either binary is to itself. The same binary fails
   itself at 1e-9 in 15 of 45 pairs, so the 1e-9 bar is inside this case's
   run-to-run spread and a single pair cannot gate it.

   Not settled, stated plainly: 1.27.0 sits farther from both newer
   binaries (medians 2.6e-9 to 2.7e-9) than its own spread (1.51e-9) or
   theirs against each other (1.71e-9). The pairs share runs, so the counts
   are not independent and no test was made. If real, it is an offset of
   about 1e-9 relative that entered between 1.27.0 and 1.27.6, at four
   ranks only, of the size of the same-binary spread. It does not block:
   the one-rank byte gate held at every step. The cheap check is a
   permutation test on the 18 existing runs (no new run).
   Also not checked: whether the two station files are one series written
   twice (their statistics are identical to three digits); the NetCDF files
   and other station files of the replicate set.
5. **Row 22e** (the replicate rule for this gate row) was proposed by the
   conductor for the owner. Decided here under the 2026-12-02 delegation:
   accepted and open. Options: A) accept (chosen); B) carry it to the owner
   as a question. Reason: it is a gate procedure, changes no user result,
   and is the treatment the RK45 bp5 row already has. Undo: delete 22e.
6. Row 20 and owner decision 1 (the wide BP8 box) are unchanged.

## Routes: what moved

| Route | Round 3 | Now | Why |
|---|---|---|---|
| Refactor step 4, remainder ("4c") | 4b next | rank 1 | driver variable made substitutable, the factor contract decided, RK45 solve and remaining diagnostics bound; needs a dynamic-dispatch timing |
| Refactor step 5 | after step 4 | rank 2, after 4c | one loop, solvers 1 and 2 calling the shared routines |
| S1 Schur opt-in path | after 4a | rank 3, after 4c | an override is unreachable until 4c; landing it in today's shape is the fallback if 4c is killed |
| Rows 21, 22 | fillers | unchanged | 22e accepted; the permutation test of point 4 joins row 22e's command |
| S2, S0, T1, S3 | unchanged | unchanged | nothing new |

"Continue as is" is the first row.

## Recommendation

1. Now: step 4c, one gated pull request, version 1.27.8. Order inside it,
   cheapest first: (a) a timing spike on a scratch branch that changes only
   the declaration to a polymorphic driver and nothing else, bp5 dx 2000 m,
   solver 3 and solver 4, 1 and 4 ranks, alone on the host, against 1.27.7,
   plus the one-rank byte check; (b) only if (a) passes, the factor
   contract and the remaining bindings.
   Kill criteria: per-step time more than 3 % above 1.27.7 outside the
   run-to-run spread, or a one-rank byte difference that one fix attempt
   does not remove. On a kill the driver stays a concrete type selected at
   compile time, the Schur path lands in today's shape, and the design
   returns to the owner with the numbers.
2. Factor contract, decided under the 2026-12-02 delegation: keep the
   handle as an out argument of the after-factor binding and document it.
   Options: A) out argument (chosen); B) a driver-owned factor component
   with a getter. Reason: smallest change, already byte-identical, and a
   Schur driver can return its own factor through it; B is taken when a
   second driver needs it. Undo: switch to B in the pull request that adds
   the second driver.
3. Then step 5, then the Schur opt-in path as a driver override.
4. No release yet: 1.27.6 to 1.27.8 batch into one release after step 4
   closes (rule 21c), unless the owner wants a tag now.

What would reverse this: the dynamic-dispatch spike failing its timing or
byte check (then the fallback above); an owner answer on decision 1.

## Owner decisions open

1. (From round 1, unanswered.) Measuring the Schur build on the wide BP8
   box (estimated peak 350 to 400 GB of 1,007 GB for about 15 minutes;
   dense operator 30 GB on rank 0): A) here, alone on the host and sized
   first (recommended); B) on Vista; C) not at all.

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| Reading the bp7 flag as the two fault files | the failing files were two station text files | this note's pair listing; board entry "Row 1, step 4b check" |
| Judging a four-rank RK45 row by one pair at 1e-9 | the same binary fails itself in 15 of 45 pairs | `analysis.txt` |
| Calling step 4b a change from two runs per binary | 6 runs per binary put 1.27.6 against 1.27.7 inside the same-binary spread | `analysis.txt` |

## Open questions a reviewer would attack

- The offset of 1.27.0 against the newer binaries (point 4) is untested.
- The fixed rule compared against the largest within-binary median, which
  made it lenient; the second ground above is what clears step 4b.
- Step 4b's bindings are unreachable by an override until 4c; whether the
  seam fits a real second driver is unproven until the Schur path uses it.
- Build without PETSc (rule 17a): the 4b entry's line on it was not
  re-read by this note.

## Seed for the next researcher and the next slice

- State: master `68555d6` plus this note's pull request; v1.27.7 on
  master, last tag `v1.27.5`; zero work pull requests open; nothing
  running. Worktrees kept: refactor-step2, refactor-step4a, refactor-step4b
  (cited binaries), spike-s2t-schur, board-row20, board-step4b,
  research-r1-board to research-r4-board, owner-relays-3.
- A conductor for step 4c is dispatched with this note. The next
  researcher reads its report first, then the board entries "Row 1,
  refactor step 4a", "4b", "step 4b check" and whatever 4c wrote, and
  keeps, switches or drops by the kill criteria above.
- Conductors here end near 50 tool calls; the three of this round took 29
  to 48. Brief with targeted reads, one blocking wait per recorded PID,
  at most two runs at once, timing alone on the host.

## Sources

No literature this round. Evidence: `runs/20261216_refactor_step4a/`,
`runs/20261216_refactor_step4b/`, `runs/20261216_rk_bp7_np4_noise/`,
`scratch/r3/rkcmp.py` (all gitignored, main checkout).
