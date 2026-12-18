# Research -- row 21 after the failed launch -- 2026-12-18 (round 7)

Seventh note of the campaign (owner paragraph "Owner, same day 16:40 CST",
2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Round 6 is
`research_2026-12-17_round6.md` with its five addenda on row 1; its routes
table stands except where this note says otherwise. It lands no code.
Written by a fresh researcher (the host rebooted on 2026-12-17 at 17:12 and
every agent and job died).

## Budget and goal, as read

No budget stated: self-paced until the goal is met or no route is left,
under the limits on row 1 (no major bump, nothing over 200 GB or 12 h per
run without the owner). Row 21 is the last route inside the delegation
that needs no owner decision; this note re-plans it. One conductor at a
time, one work pull request open at a time.

## Since the last note

1. Landed since round 6 began (INHERITED from the board and `git log`, not
   re-run): v1.27.9 tagged; the Schur opt-in driver `-eq_s2t_schur`
   (v1.28.0, pull request 405), its guard (v1.28.1, 407) and per-node guard
   (v1.28.2, 409; projected 2.2 to 3.1 times the measured growth, never
   below); tests 22a 22f 22g 22h (411), the gate-harness check (413), the
   machine-local path scan (415). 1.28.0 to 1.28.2 are untagged.
2. **Row 21 launched and failed** (MEASURED here from its logs,
   `runs/20261217_row21_rk45/`, gitignored, main checkout). Both bp7
   dx 10 m runs (default and tight tolerance, binary 1.28.2, solver 4,
   2 ranks) started 16:14 on 2026-12-17 (`DONE.txt`) and were still in the
   slip-to-traction column build when the host rebooted at 17:12: last
   progress line `EQ_S2T_PROG ... 252 1913 2.71192E+03 61206 30300`
   (`bp7d10_def/case/log/cycle0.log`), 10.6 s per batch of 32 columns. No
   `rc=` line was written. Neither bp5 run started.
3. **The launch could not have finished even without the reboot.** At the
   measured rate the default build alone takes 1913 x 10.6 = about
   20,300 s, above the 14,400 s cap at `row21.sh:24`. The row's sizing
   (board, row 21, "Sizing and wall cap") scaled the factorization and the
   step cost from the dx 25 m logs and left the column build out: ncol is
   61206 against 10086 for the bp7 test case (x6.1), and each column solve
   is also dearer on the x7.7 mesh. Lesson: for `solver = 4` the operator
   build is a separate phase that scales as ncol times the solve cost; a
   sizing names it.
4. **The step cost is probably under-sized too** (estimate, not measured).
   Each RK45 stage applies the dense operator, ncol^2 = 3.7e9 entries
   (30 GB of doubles) at dx 10 m, 37 times the dx 25 m case; at memory
   bandwidth this is of order 1 s per stage on 2 ranks, so several seconds
   per attempted step against the row's 2.1 to 3.0 s. The first run below
   measures it before the bp7 cap is set.
5. **The Schur build path, measured at small ncol** (MEASURED by the
   driver slice, `runs/20261217_s2t_schur_driver/dev/{off,on}/*/log/cycle0.log`,
   `EQ_S2T built sec`, read here):

| case | ncol | ranks | default build s | Schur build s | ratio |
|---|---|---|---|---|---|
| test.bp5.qdc.2000 | 11346 | 1 | 306.6 | 28.7 | 10.7 |
| test.bp5.qdc.2000 | 11346 | 4 | 158.5 | 12.1 | 13.1 |
| test.bp7.qdc.a.10 | 10086 | 4 | 163.6 | 11.2 | 14.6 |
| test.bp8.qdc.gs.10 | 2646 | 4 | 4.1 | 0.53 | 7.7 |

   Ranks barely help the default build (1 to 4 ranks: 1.9 times), so more
   ranks is not the remedy. Extrapolating the Schur build to ncol 61206 is
   uncertain: x37 (ncol^2, assembly-bound) to x224 (ncol^3, the dense update
   into the fault front) from 11 to 29 s, so about 400 to 6,500 s, every
   case below the default's 20,300 s. Rank 0 holds the dense Schur
   complement and the operator: 2 x ncol^2 x 8 B = 60 GB at dx 10 m,
   about 33 GB at bp5 dx 1000 m (ncol about 45,000, four times the
   dx 2000 m case; estimate).

## Routes

| Route | Why it should work here | Evidence | Cost | Risk | Kill criterion | Cheapest discriminating step |
|---|---|---|---|---|---|---|
| A. Continue as launched (default build, cap 14,400 s) | none: it is the baseline | point 3 | about 5.6 h of build per bp7 run before the first step | certain cap hit | already met: build > cap | none needed |
| B. Row 21 with `-eq_s2t_schur`, bp5 dx 1000 m default first as the calibration run, bp7 sized from it | the build is 8 to 15 times cheaper at small ncol; the guard sizes rank 0 before the dense phases; both arms of each pair use the same build, so the within-pair comparison row 21 needs is like with like | point 5; row 20 guard entry | 4 runs; the bp5 calibration run measures the Schur build time, the guard's projection and the s/step at ncol about 45,000 | the Schur update scales worse than ncol^3; rank 0 memory; the option is not yet decided by the owner (decision 3) | bp5 Schur build over 3,600 s, or a guard projection over 150 GB on bp5, or a bp7 projected wall over 12 h (then owner) | the bp5 dx 1000 m default run alone, its `EQ_S2T built sec`, guard line and accepted-step wall |
| C. Default build at more ranks (8 to 16) | splits the column solves | point 5: 1 to 4 ranks only 1.9 times | about 3 times faster at best, so about 2 h of build per bp7 run, and a larger factor footprint per rank | rank scaling flattens; memory times ranks | build over 7,200 s at 8 ranks | one bp5 dx 1000 m build at 8 ranks |
| D. Outside the current approach: bound the explicit step analytically instead of running at dx 10 m | the RK45 stability limit scales with the largest eigenvalue of the operator, about mu/dx, so it tightens 2.5 times from dx 25 m to 10 m; if the dx 25 m rupture steps sit more than 2.5 times below that bound, dx 10 m cannot reach it | round 1's linearisation (`research_2026-12-14_round1.md`, route T2) | a power iteration on the dx 25 m operator plus the rupture-time dtau/dV; script work, no long run | the linearisation omits state evolution; answers only "can the bound bite", not row 21's measured done-criterion | ratio under 2.5 (then the run is needed anyway) | power iteration on the bp7 dx 25 m operator |
| E. Release 1.28.0 to 1.28.2 (rule 21c) | minor versions are unattended under rule 21 | board | one release slice | publishes an option the owner may withdraw | owner decision 3 | owner decision 3 |
| F. Row 22 test items (22p, 22s to 22u, 22w to 22aa, 22ac) | small, tests only | row 22 | one tests-only slice beside a gate | a gate sweep is a third heavy job beside row 21 (rule 15: two runs) | per item | per item |

"Continue as is" is route A.

## Ranking and reasons

1. **B.** It is the only route that delivers row 21's done-criterion
   (rejection fraction and median rupture step of four runs) inside the
   12 h per-run limit, and the bp5 calibration run turns both unknowns of
   points 4 and 5 into measurements before the dearer bp7 runs are sized.
   Using the option for a measurement decides nothing about keeping it;
   its result is evidence for owner decision 3.
2. **D** as the fallback if B's kill fires on the build: it is cheap and
   needs no dx 10 m run, but it cannot close row 21 as written.
3. **C**: measured rank scaling of the default build is too flat.
4. **F** after row 21's runs (host rule 15); **E** waits on owner decision 3.

What would reverse this: the bp5 Schur build over 3,600 s or a projection
over 150 GB (go to D); a bp7 projected wall over 12 h or a run over 200 GB
(owner decision, D meanwhile); the owner reverting the option (decision 3)
before the runs (C becomes first).

## Recommendation: the re-planned row 21 slice

- New output directory `runs/20261218_row21_rk45_schur/`; the failed
  directory stays as evidence. Same binary 1.28.2, solver 4, 2 ranks,
  `par.time_integrator = 2`, tolerances and windows as on row 21.
- `PETSC_OPTIONS="-eq_s2t_schur -eq_s2t_schur_max_gb 150"` exported in the
  driver and written to its log (rule 24c). The explicit limit keeps each
  run under the owner's 200 GB line whatever else is on the host; 150 GB
  is about 2.5 times the 60 GB dense estimate, within the guard's measured
  over-count of 2.2 to 3.1.
- Order, sequential gates:
  1. bp5 dx 1000 m default, alone. Cap 14,400 s. Kill if `EQ_S2T built sec`
     has not printed by 3,600 s. Record: guard line, build seconds, peak
     RSS per rank (rule 23), median wall per accepted step, rc.
  2. bp7 caps from step 1: build scaled by (61206 / ncol_bp5)^3, step
     wall by (61206 / ncol_bp5)^2 times the bp7 step counts on row 21,
     cap = 2 times that projection, written on the row before launch
     (rule 24a). Over 12 h: stop, owner decision.
  3. bp5 tight beside bp7 default (two runs, rule 15) only if both guard
     limits fit under 0.5 x MemAvailable at launch; else one at a time.
  4. bp7 tight last.
- Evidence: `python3 -I runs/20261214_research_r1/rk45_logs.py` over the
  four logs; rejection fraction and median rupture step per run on row 21.

## Owner decisions open

Unchanged, not acted on: 1 wide BP8 Schur measurement; 2 end state (h);
3 keep or revert the Schur option (pull request 405); 4 placeholder for the
machine-local path left in `CLAUDE.md`, a dev note and board history. No
new decision. Row 21's Schur runs, if they complete, are new evidence for
decision 3 (the option made a production-resolution measurement feasible
that the default build could not finish in 12 h of setup plus stepping).

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| Relaunching row 21 as it was | the build alone exceeds the cap | point 3 |
| More ranks for the default build | 1.9 times from 1 to 4 ranks | point 5 table |

## Open questions a reviewer would attack

- The Schur build time at ncol 45,000 to 61,000 is extrapolated over a
  factor of 4 to 6 in ncol from one size; the bp5 run measures it.
- The Schur build changes round-off against the default build; row 21
  compares only within each pair, both arms on the same build, and round
  1's dx 2000 m and 25 m figures were on the default build (a changed
  variable when the tables are read side by side).
- The guard has run on one node only and over-counts (22p); the explicit
  150 GB limit is a budget, not a measurement.

## Seed for the next researcher

- Read the row 21 conductor's report: step 1's build seconds and s/step
  decide whether B continues or D starts.
- State at this note: master `6d90718` plus this note's pull request;
  last tag `v1.27.9`; 1.28.0 to 1.28.2 untagged; one conductor dispatched
  with this note for the row 21 slice.
- Kept worktrees: refactor-step2, spike-s2t-schur, board-row20,
  research-r1-board, research-r2-board, owner-relays-3, row21-rk45 (holds
  the 1.28.2 binary row 21 runs); to reap after merge: research-r7-board.

## Sources

- No new literature; the question is a sizing error, answered from logs.
- Evidence: `runs/20261217_row21_rk45/` (`row21.sh`, `DONE.txt`,
  `bp7d10_def/case/log/cycle0.log`); `runs/20261217_s2t_schur_driver/dev/`;
  row 21 and row 20 entries of `PATHWAY_FORWARD.md`.
