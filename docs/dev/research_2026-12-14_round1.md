# Research -- what to work on after v1.27.0 -- 2026-12-14 (round 1)

Research campaign started by the owner paragraph "Owner, same day 16:40 CST"
(2026-12-14) on row 1 of `PATHWAY_FORWARD.md`. This note lands no code.
Fresh measurements are marked MEASURED and live in
`runs/20261214_research_r1/` of the main checkout; everything else is
INHERITED from the board and is a hypothesis until rerun.

## Budget and goal, as read

- Budget: none stated, so self-paced until the goal is met or no route is
  left, under the limits already on row 1 (no major bump, publish or moved
  tag; no results-changing default; no reference regeneration; one work pull
  request open at a time; shared host sized before every job; Vista ceiling
  150 SU; rows 3 and 4 stay paused).
- Goal: the board's stuck, open-question and twice-failed items: row 1's
  refactor toward one PETSc loop (committed scope, first), the cost of the
  slip-to-traction operator, time integration through rupture, multi-rank
  reproducibility, issue 270.
- Stop rule: the goal is met, or two rounds change nothing.

## Since the last note

There is no earlier research note. Master is `de864a5`, release v1.27.0, no
work pull request open, nothing running. Three things the record states that
this round's reading or measurement changes:

1. **RK45 does not reject 13 to 21 % of its steps at the released settings.**
   MEASURED from the logs on disk (`rk45_logs.py`, `rk45_logs.txt`): the
   full-event runs of 2026-12-05 to 2026-12-08 reject 1.7 % (bp7, dx 25 m,
   455 accepted, 8 rejected), 1.9 % and 1.6 % (bp5, dx 2000 m, 617/12 and
   747/12), 0.2 % and 0.6 % at the tight tolerance. The 13 to 23 % figures
   belong to the prototype runs of 2026-11-24 (`runs/20261124_c42_rk45/`),
   before the controller was calibrated. The 22 to 46 % figures are the
   spring-slider unit case, which is stiff by construction.
2. **The RK45 rupture step is set by accuracy, not by stability, on those
   cases.** MEASURED, same script: median accepted step while Vmax > 1e-2 m/s
   is 0.0529 s (default tolerance) against 0.0331 s (tight) on bp5 and
   1.81 ms against 1.30 ms on bp7; the median error norm is 0.3, not pinned
   at 1. A stability-limited explicit step would not move with the
   tolerance. So no "stiffness penalty" is shown on bp5 or bp7 at these
   resolutions. Not measured: production resolution (bp7 dx 10 m, bp5 dx
   1000 m) and a well-resolved fault, where the explicit bound
   h <~ C (eta + a sigma / V) dx / mu (this note's own linearisation, not
   checked by a mathematician) tightens.
3. **The Schur-complement build of the operator was closed on a reading, not
   on its falsifier.** `docs/dev/board_history.md` (proposal of conductor 18,
   closure of 2026-11-17): closed because "the free-dof MUMPS factor cannot
   give it without a refactorization". That is true and is not a reason: a
   second factorization, of the matrix that contains the fault dofs, with the
   fault dofs as the Schur set, returns S = K_cc - K_cf K_ff^-1 K_fc by
   definition. MEASURED on a model matrix (below): it costs about 2.3
   ordinary factorizations and replaces every column solve.

## Schur-complement model benchmark (MEASURED, not EQquasi's matrix)

`runs/20261214_research_r1/schur_bench.c`, `run_bench.sh`, `bench_small.txt`,
`bench_mid.txt`, `bench_tri.txt`. Standalone program against the project's
PETSc 3.25.5 and its MUMPS, Open MPI with the launcher flags of
`bin/eqquasi-1.27.0.cfg`, one thread per rank, host cotopaxi (shared).
Matrix: n^3 nodes, 3 dofs each, 27-point stencil with 3 x 3 blocks (the
sparsity of trilinear hexahedral elasticity), SPD. Fault set: two adjacent
whole planes (a split-node pair), ns = 6 n^2 dofs, so ns / N^(2/3) = 2.9
(the wide BP8 box: 61,206 / 3.52M^(2/3) = 2.6). "Solves" is the time of 64
dense right-hand sides through `MatMatSolve` on the factor of K_ff, scaled
to ns columns; "Schur" is the numeric factorization with
`MatFactorSetSchurIS`.

| n | N | ns | ranks | factor K_ff, s | ns solves (est.), s | Schur factorization, s | solves / Schur | MUMPS MB, plain / Schur | load |
|---|---|---|---|---|---|---|---|---|---|
| 32 | 98,304 | 6,144 | 1 | 2.98 | 83.4 | 6.46 | 12.9 | 603 / 918 | 4 to 7 |
| 32 | 98,304 | 6,144 | 4 | 0.95 | 52.5 | 2.02 | 26.0 | 836 / 1,401 | 4 to 7 |
| 48 | 331,776 | 13,824 | 4 | 7.67 | 442.1 | 18.31 | 24.1 | 3,868 / 7,127 | 5 to 9 |
| 48 | 331,776 | 13,824 | 8 | 5.05 | 238.9 | 11.31 | 21.1 | 4,422 / 7,898 | 7 |
| 64 | 786,432 | 24,576 | 8 | 25.27 | 1,222.4 | 57.74 | 21.2 | 13,675 / 24,954 | contended |
| 64 | 786,432 | 24,576 | 16 | 14.28 | 806.4 | 33.94 | 23.8 | 15,416 / 27,087 | contended |

Reading (six runs, one each, n < 10: direction and size only): the Schur
factorization takes 2.1 to 2.4 times the ordinary one and 1.5 to 1.8 times
its MUMPS memory, and is 21 to 26 times cheaper than the column solves from
4 ranks up; the ratio does not fall with n (both terms grow like n^6 for a
whole-plane fault). The two n = 64 rows ran while another project's job
loaded the host (load 26 to 38), so their seconds are upper bounds; both
arms of a row ran back to back.

Correctness: three columns of S against K_cc e_j - K_cf K_ff^-1 K_fc e_j
agree to 2.2e-16 absolute (1e-17 relative) at 1, 4, 8 and 16 ranks.

Two facts an implementer needs, both MEASURED here:
- PETSc 3.25.5 accepts the Schur set in parallel only when every index of
  the index set lives on rank 0 (the library carries the message "MUMPS
  distributed parallel Schur complements not yet supported from PETSc");
  the dense S comes back whole on rank 0 (30 GB on the wide box).
- Only one triangle of the returned S is valid, and which one changes with
  the rank count: the lower triangle at 1 rank, the upper at 4, 8 and 16.
  The other triangle holds unrelated numbers of the same size.

Extrapolation to the wide box (INHERITED inputs: build by solves 6,700 to
8,282 s at 32 ranks, ordinary factorization about 190 s at 32 ranks, 12 GB
per rank at 16 ranks): Schur factorization about 440 s, MUMPS memory about
1.8 times the ordinary factorization while it runs, plus 30 GB on rank 0.
A hypothesis: the model matrix has no graded far-field mesh and no
constrained far-field dofs.

## Literature (each opened unless marked)

- Uphoff, C., May, D. A., Gabriel, A.-A. (2023). A discontinuous Galerkin
  method for sequences of earthquakes and aseismic slip on multiple faults
  using unstructured curvilinear grids. Geophys. J. Int. 233, 586-626.
  doi:10.1093/gji/ggac467. Volume code with an optional discrete Green's
  function (the slip-to-traction map), "evaluated and checkpoint once in a
  pre-computation stage"; one solve per fault basis function, called
  embarrassingly parallel; 0.8 h to build against 1.5 h to integrate on one
  mesh, 1.1 d against 0.9 d on the finest. Time stepping: adaptive explicit
  Runge-Kutta from PETSc/TS (Bogacki-Shampine 3(2), Dormand-Prince 5(4)),
  absolute tolerance 1e-12; 963,676 steps with 45,474 rejections (4.7 %).
  No compression of the operator and no Schur-complement build.
- Ozawa, S., Ida, A., Hoshino, T., Ando, R. Large-scale earthquake sequence
  simulations on 3D nonplanar faults using the boundary element method
  accelerated by lattice H-matrices. arXiv:2110.12165 (journal version not
  opened). H-matrices by adaptive cross approximation, admissibility eta = 2,
  memory 8 % of dense at N = 16,000 and 0.7 % at N = 400,000; event timing
  shifts by 5 yr between tolerance 1e-2 and 1e-3 and 0.5 yr between 1e-3 and
  1e-4, and the text cites a case that needed 1e-8. Time stepping: embedded
  Runge-Kutta 5(4) with error control.
- Levitt, J., Martinsson, P.-G. (2024). Randomized compression of
  rank-structured matrices accelerated with graph coloring. J. Comput. Appl.
  Math., 116044. doi:10.1016/j.cam.2024.116044 (arXiv:2205.03406, text read
  to its section 4; the experiments of section 5 not read). Builds an
  H-matrix from products with the operator and its transpose only: about
  2 chi k log N products, chi <= 6^d (36 for a surface), against 8^d for the
  peeling algorithm of Lin, Lu and Ying (2011, not opened).
- Levitt, J., Martinsson, P.-G. Linear-complexity black-box randomized
  compression of rank-structured matrices. arXiv:2205.02990 (search summary
  only): weakly admissible structure, O(k) products.
- Jiang, J., et al. (2022). Community-driven code comparisons for
  three-dimensional dynamic modeling of sequences of earthquakes and
  aseismic slip. J. Geophys. Res. Solid Earth 127(3), e2021JB023519
  (abstract only): ten groups agree at small enough cells and large enough
  domains; no per-code time-stepping table was reached.
- Lapusta, N., Rice, J. R., Ben-Zion, Y., Zheng, G. (2000). J. Geophys. Res.
  105(B10), 23765-23789 (search summary only): the step rule xi Dc / V comes
  from a stability analysis; this is the default loop's lineage.
- Abdulle, A. (2002), fourth-order Chebyshev methods (ROCK4); Abdulle and
  Medovikov (2001), ROCK2 (search summaries only): explicit, stability
  interval growing like the square of the stage count on the negative real
  axis.
- Not reached: the MUMPS users' guide (ICNTL(19), ICNTL(30)); the PETSc
  source of the MUMPS Schur interface (read from the installed library's
  messages and from the benchmark instead).

## Routes

Operator build (slip to traction, `par.solver = 4`):

| Route | Why it should work here | Evidence | Cost | Risk | Kill criterion | Cheapest discriminating experiment |
|---|---|---|---|---|---|---|
| S0 continue: batch size as a runtime option | fewer, larger batches | INHERITED: width 32 was the fastest sparse width, 13 to 21 % gain; ICNTL(27), ICNTL(20), BLR gave nothing | one small `src/` PR, one option name | gain inside noise | under 10 % outside the baseline spread on bp5 | none needed before S1 is known |
| S1 Schur complement from one factorization | S is by definition the Schur complement of the matrix that holds the fault dofs; MUMPS forms it inside the factorization | MEASURED on a model: 21 to 26 times cheaper than solves, exact to 1e-17 | one spike slice (no PR), then one `src/` PR after refactor step 3 | 30 GB on rank 0; 1.5 to 1.8 times factor memory while it runs; EQquasi's matrix may order worse than the model | operator off the solve-built one by more than 1e-9 relative; or Schur time over a third of the solve build on gs10; or sized wide peak over 60 % of free host memory | spike build path on `test.bp5.qdc.2000` at 1 and 4 ranks: operator entries against today's build, and both build times |
| S2 one operator file for every rank count and cycle | the operator depends on mesh and material only; the volume codes build once and checkpoint | Uphoff et al. 2023; INHERITED: the saved operator loads only at its own rank count | one `src/` PR, a file-format statement on the row | format churn | a reload at another rank count that differs from a rebuild above round-off | save at 4 ranks, load at 1 and 8, compare 400 steps |
| S3 hierarchical compression of S (outside the current family) | off-diagonal blocks of an elastic kernel are low rank | Ozawa et al.: 8 % of dense at N = 16,000; Levitt and Martinsson: built from products only | large (new dependency or new module), accuracy below the gate's 1e-9 bar is where the published gains are | the gate bar; thousands of products still needed; saves 30 GB of about 200 | block ranks at 1e-10 give under 3 times compression on a saved bp5 operator | offline rank scan of a saved dense operator, no solver code |

Time integration:

| Route | Why | Evidence | Cost | Risk | Kill criterion | Cheapest discriminating experiment |
|---|---|---|---|---|---|---|
| T0 continue: default loop, `par.dt_cfl_factor`, RK45 as options | owner's decision of 2026-12-08 | INHERITED table on row 19 | none | none | not applicable | not applicable |
| T1 widen RK45's coverage (later cycles, more benchmarks) | the measured limit of RK45 is where it runs (first cycle, bp 5 and 7, solver 4), not its rejections | MEASURED: 0.2 to 2.3 % rejections, error-controlled rupture steps | `src/` PRs after refactor step 3 moves the integrator | state carried across cycles | a second-cycle RK45 event that disagrees with the first-cycle physics beyond the tolerance study | read which state the cycle hand-over needs; no run |
| T2 stabilised explicit (Chebyshev family) or implicit-explicit integrator (outside the current family) | removes an explicit stability bound if one binds | none on this code: the bound does not bind on the measured cases | large | builds an integrator for a problem not shown | at production resolution the rupture step moves with the tolerance and rejections stay under 5 % | bp7 at dx 10 m and bp5 at dx 1000 m, RK45 at two tolerances, first event only |

Other open items: multi-rank runs not bit-reproducible (no route found; the
1-rank reference policy stands; source not opened this round); issue 270
(parked to 2026-12-30; note that S1 changes the operator's round-off, so the
issue's proportionality check is rerun on any S1 build).

## Ranking and recommendation

1. **Refactor steps 2 to 5 (committed scope), in the design's order, with two
   amendments.** (a) Retake the step 0 baseline first: it was taken on 1.24.5
   for solver 3 only, and `src/solveTimeLoopPETScDD.f90` has since grown from
   about 1,430 to 2,888 lines (slip to traction, RK45, checkpoint, `tmax`),
   so the baseline must cover solver 4, `par.time_integrator = 2` and a
   checkpoint case at v1.27.0, and the design's line numbers are stale.
   (b) Split step 3 (state type, contained procedures become module
   procedures) into one PR per concern: output writers, slip to traction,
   RK45; the contained block is now about 1,640 lines against 570 when the
   design was written, and step 3 was already the design's highest risk.
   Step 2 stays first: it is small and exercises the gate.
2. **S1 as a spike between refactor PRs** (a spike branch has no pull
   request). It is the one route with a measured order-of-magnitude gain and
   it answers the owner's "optimize the slip to traction" (2026-11-18).
3. S2 after S1 lands. 4. T2's experiment, measurement only. 5. T1 after
   refactor step 3. 6. S0 only if S1 dies. 7. S3 parked with its offline
   experiment.

What would reverse the ranking: S1 over a third of the solve build on gs10,
or an operator mismatch, puts S0 and S3's rank scan ahead of it; T2's
experiment showing a tolerance-independent rupture step puts T2 ahead of T1.

## Tried and rejected this round

| Approach | Why | Evidence |
|---|---|---|
| "RK45 pays a 13 to 21 % rejection penalty" as the open question | prototype-era figure; released settings reject 0.2 to 2.3 % | `rk45_logs.txt` |
| Reading the Schur build as falsified | the closure cited no measurement; a second factorization gives S | `bench_tri.txt` |
| Checking a parallel Schur complement by its largest entry | the unused triangle holds unrelated numbers | `bench_small.txt` against `bench_tri.txt` |

## Open questions a reviewer would attack

- The benchmark matrix is a model; the ratio on EQquasi's matrix is unknown
  until the spike runs.
- One run per row; the n = 64 rows are contended.
- The explicit-stability bound in "Since the last note" is this note's own
  linearisation.
- Whether one factorization can serve both the Schur complement and the
  time loop's solves was not tested (PETSc refuses parallel solves on a
  factor that carries a Schur set, by its message text; not exercised).
