# Research -- after refactor step 5 -- 2026-12-17 (round 6)

Sixth note of the campaign (owner paragraph "Owner, same day 16:40 CST",
2026-12-14, row 1 of `PATHWAY_FORWARD.md`). Round 5 is
`research_2026-12-16_round5.md`; its routes table stands except where this
note says otherwise. It lands no code. Written by a fresh researcher from
the round 5 seed.

## Budget and goal, as read

No budget stated: self-paced until the goal is met or no route is left,
under the limits on row 1. The owner's "1a" (refactor steps 2 to 5) is now
met; end state (h) is the owner's (decision 2 of round 5). What is left
inside the delegation is the plan the board already records after step 5:
one release for 1.27.6 to 1.27.9, then the Schur opt-in path as a second
driver with the default unchanged (row 20). Read here as: one cheap
measurement by the researcher where it discriminates, one build slice
dispatched at a time, nothing on the wide BP8 model.

## Since the last note

1. **Step 5 landed** (pull request 400, squash `322c478`, v1.27.9, not
   tagged; board pull request 401). Its board entry is "Row 1, refactor
   step 5". The conductor's gate, timing, audit and CI figures are
   INHERITED here, not re-run, except point 2.
2. **The step 5 coverage gap, measured** (MEASURED by this note;
   `runs/20261216_r6_s2gamg/`, script `spike.sh`, `bash -n` before launch).
   Step 5 moved the solve that solver 2 also uses with CG and GAMG, and no
   gate case runs that pair. Case `test.bp5.qdc.2000`, `par.solver = 2`,
   `PETSC_OPTIONS="-ksp_type cg -pc_type gamg -ksp_rtol 1e-12"` (the guard
   admits this pair at that tolerance only). Binaries 1.27.8 (md5
   `ce6423c2...`, `runs/20261216_refactor_step4c/bin_new/`) and 1.27.9 (md5
   `bfa75b4c...`, `runs/20261216_refactor_step5/bin_new/`), each run from a
   checkout at its own commit (`81cb3fb`, `322c478`); 1 rank (one run
   each) and 4 ranks (1.27.8 a and b, 1.27.9 a), ranks unbound, host load
   17 to 23 from other users. Rule fixed in the script before launch: PASS
   if every run exits 0, the one-rank result files are byte-identical
   apart from version and date headers, and the four-rank 1e-9 comparator
   (`runs/20261214_refactor_step2/compare.py`) shows no new-only failure.

| Check | Result |
|---|---|
| Exit codes | 5 of 5 runs rc 0 |
| 1 rank, `result/cycle0` (35 files, `runInfo.json` excluded) | 35 byte-identical, no header difference either |
| 1 rank, mean KSP iterations per solve | 13.68 in both |
| 4 ranks, 1e-9 | 35 files; a-b 14 byte-identical, 0 fail; new-a 14, 0 fail; new-b 14, 0 fail; new-only 0 |

   PASS: step 5 does not change what solver 2 computes with CG and GAMG.
   This measures the change; it does not make the path covered by a gate
   case, which stays open (row 22, below). Side figure, not a timing (host
   loaded, unpinned): CG and GAMG cost 5.2 to 6.5 s per step at one rank
   against 1.07 for the direct solve of the same case (step 5 entry), so
   CG and GAMG are still slower here (row 1's summary says the same).
3. **The new MINOR** (step 5 audit): `tests/contract/test_mumps_workspace_setting.py:64`
   checks that solver 2 calls `setupKSP` but not that it allocates
   `ddDriverDefault` (`src/solveTimeLoopPETSc.f90:408`). It belongs with
   the minor audit items on row 22. So does the coverage gap of point 2.
4. Owner decisions 1 (Schur build on the wide BP8 model) and 2 (end state
   (h)) are unanswered. Nothing in this note acts on either.

## Routes

| Route | Why it should work here | Evidence | Cost | Risk | Kill criterion | Cheapest discriminating step |
|---|---|---|---|---|---|---|
| A. Continue: one release covering 1.27.6 to 1.27.9 (rule 21c) | steps 2 to 5 are landed and gated; no tag since v1.27.5; the step 5 coverage gap is measured clean (point 2) | step 5 entry; point 2 | one release slice: audit of `v1.27.5..`, full release gate on the exact SHA, CI, stranger clone | the audit finds something the four per-step audits missed across the joined range | a BLOCKER or MAJOR in the `v1.27.5..` audit, or a release-gate failure that one fix does not remove | the audit of `v1.27.5..HEAD`, before any gate run |
| B. Schur opt-in build path as the second driver (row 20) | the driver seam takes an override; the spike measured the build 10 to 19 times cheaper on the code's matrix (rounds 1 and 2, INHERITED) | branch `spike-s2t-schur`, row 20 | one `src/` pull request, minor version, the option name stated on row 20 before use | second matrix and factor; dense operator on rank 0; different round-off, so default stays off | opt-in off is not byte-identical at one rank; opt-in on fails issue 270's check or the comparator at the tier bar | port the spike's diff onto 1.27.9 as an override and run bp5 at one rank |
| C. A gate case for solver 2 with CG and GAMG, plus the contract test fix, before the release | closes row 22's two new items so the release audits a covered tree | point 2 (measured clean), point 3 | tests only, one pull request, about 10 min of e2e per run of the case at one rank | adds a slow case (5 s per step) to a tier; the step itself is already measured inert | none needed: it is a coverage choice, not a correctness question | none: point 2 already answered the correctness question |
| D. Rows 21 and 22 as fillers | beside a gate | rows | small | none | per row | per row |
| E. Outside the current approach: reach "one loop" through the PETSc options database (end state (h)) | the owner's stated end state | owner, 2026-11-13 | changes what `par.solver = 1` means and the build without PETSc that CI uses | results agree at a tolerance, not by bytes | owner's word | owner decision 2 of round 5 |

"Continue as is" is route A.

## Ranking and reasons

1. **A, the release, now.** It was round 5's second rank, conditional on
   step 5; step 5 landed with its gate and its one uncovered path is now
   measured byte-identical at one rank (point 2). No later route needs to
   wait on anything else, and the next `src/` change (B) should start from
   a tagged base.
2. **B, the Schur opt-in path**, right after the tag.
3. **C as row 22 items, not as a gate in front of the release.** Point 2
   settled the correctness question; what is left is test design, which
   the test owner can take with 22a in one tests-only pull request.
4. D as fillers; E is the owner's.

What would reverse this: a BLOCKER or MAJOR in the `v1.27.5..` audit (then
fix first, B waits); an owner answer on decision 2 choosing B there (retire
the native loop), which would put that work ahead of the Schur path.

## Recommendation

1. Dispatch one release slice for v1.27.9 covering 1.27.6, 1.27.7, 1.27.8
   and 1.27.9 (rule 21c names each): read-only code audit of
   `v1.27.5..<release SHA>` quoted in the notes; full release gate on that
   exact SHA; green CI on that SHA; stranger clone; annotated tag; never
   move a tag. The release notes cite point 2 as the evidence for the
   solver 2 CG and GAMG path and list row 22's open items as known minor
   items.
2. Row 22 gains two items (opened by the rules owner): the contract test
   MINOR of point 3 and the CG and GAMG gate case of point 2.
3. Then the Schur opt-in slice (route B).

## Owner decisions open

Unchanged from round 5: decision 1 (Schur build on the wide BP8 model;
recommended A, here, alone on the host and sized first) and decision 2
(end state (h); recommended A, keep the native MUMPS loop for now and take
the Schur opt-in path next). No new decision.

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| Holding the release for a CG and GAMG gate case | the change is measured byte-identical on that path at one rank and inside 1e-9 at four; the case is test design, not a blocker | point 2 |
| Running the spike from the main checkout as `EQQUASIROOT` | `case.setup` names the binary from that tree's `src/globalvar.f90` and reads its `bin/*.cfg`; a checkout per commit with the binary copied into its ignored `bin/` was needed (first launch failed at setup, no run lost) | `runs/20261216_r6_s2gamg/` |

## Open questions a reviewer would attack

- Point 2 is one case (bp5), one tolerance (1e-12), 1 and 4 ranks; other
  cases and tighter tolerances with CG and GAMG were not run.
- The audits of steps 4a to 5 each covered one step; the joined range has
  had no single audit (the release slice's first act).
- NOT RUN, carried from step 5: ifort build, wide BP8 model, stoptag and
  `eqquasi_mode == 2` exit paths, PETSc call-trace diff.
- From round 4, still untested: the offset of 1.27.0 in the RK45 bp7
  four-rank replicates (row 22e).

## Seed for the next researcher and the next slice

Cheapest discriminating step first.

1. Read the release conductor's report. If the `v1.27.5..` audit found a
   BLOCKER or MAJOR, the fix is the next slice and B waits.
2. If v1.27.9 is tagged, dispatch the Schur opt-in slice (route B): first
   act, port the spike's diff onto the tag as a driver override and run bp5
   at one rank with the option off (byte identity) and on (issue 270's
   check).
3. Row 22's new items go to the test owner as one tests-only pull request
   beside a gate, never in front of one.
- State at this note: master `8a5fb30` plus this note's pull request;
  v1.27.9 on master, last tag `v1.27.5`; zero work pull requests open; a
  release conductor is dispatched with this note.
- Worktrees: kept refactor-step2, spike-s2t-schur, board-row20,
  research-r1-board, research-r2-board, owner-relays-3; to reap after
  merge: board-step5, research-r6-board. The spike's checkouts at
  `81cb3fb` and `322c478` were removed after the run; its outputs are under
  `runs/20261216_r6_s2gamg/`.
- Conductors here end near 50 tool calls: targeted reads, one blocking
  wait per recorded PID, at most two runs at once, timing alone on the
  host.

## Sources

- No new literature this round; the question was internal (a coverage gap
  of a behaviour-preserving change), answered by measurement.
- Evidence: `runs/20261216_r6_s2gamg/` (gitignored, main checkout:
  `spike.sh`, `base/`, `new/`, `metrics.csv` in each); step 5 entry and
  `runs/20261216_refactor_step5/`; `git show 322c478`.
