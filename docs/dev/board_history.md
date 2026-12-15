# Board history

Closed rows and superseded sections of `PATHWAY_FORWARD.md`, moved here
verbatim on 2026-10-08 so the board holds only open work (one home per fact).
Paths in this text predate the 2026-10-08 renames: `testsys/` is now `tests/`,
`script/` is `scripts/`, `reference/` is `data/`.

---

## Parked 2026-10-09 (owner: "bp8 submitted and good for now")

1. [ ] **BP8-PW reference.** Decide it against the CRESCENT comparison; both
   10 m entries (EQquasi 1.21.0) were uploaded 2026-10-07. Check first: an
   immediate same-binary rerun differed by up to ~8 % at the 4 on-axis
   stations (same ranks, `OMP_NUM_THREADS=1`, `src/porepressure.f90`).
2. [ ] **BP8 convergence statement (optional).** On the wide box the residual
   vs Kim shrinks with cell size (along depth: -18 % at 50 m, -13 % at 10 m);
   domain size is converged (< 1 %). A 25 m wide-box run (~2 h, 8 ranks)
   would give a third point.

---


## 55-HOUR AUTONOMOUS QUEUE — started 2026-08-14 17:00, user back Monday

Read this first on wake-up. Update in place; close items by deleting them.

### Standing rules
- **Read `PROJECT_RULES.md`'s action card before staging and before adding any
  file, name or parameter.** Every rule broken here was already written when it
  was broken. The card is 20 lines at the top of that file.
- Host is **knox** (64 cores). Check `uptime`; at most 2-3 runs at 3 ranks;
  wait above load 56. cotopaxi is a different machine and unreachable from here.
- **Never rebuild while a multi-cycle run is in flight** (rule 9). run.sh
  invokes `eqquasi-<version>` afresh each cycle, so a mid-run rebuild splits
  the dataset. Wait for a gap, or bump the version so the filename differs.
- Background commands inherit a stale cwd. Always `cd` to an absolute path
  inside the command.
- Never `pkill -f <pattern>` matching the issuing shell. Kill by PID via
  `readlink /proc/<pid>/cwd`.
- `gh` is not on PATH: use `/home/staff/dliu/bin/gh`.
- Two runs of the same binary are never byte-identical (MPI reduction order,
  1e-15 to 1e-21). Compare numerically, never by hash.

### Queue

1. [x] **Release: v1.15.1, CI GREEN (run 31858202391).** Recorded honestly:
   victor cut v1.15.0 on a master that was already red (rule 17 breach -- the
   workflow PATH still exported the deleted scripts/), and his audit found the
   caps read violated rule 4: on a pre-caps model.txt with faultgeom it
   consumed fault 1's geometry line (data/bp1002.qdc.2500's file parsed to
   min_norm=-60000 Pa). v1.15.1 fixes the PATH, reads the caps record whole
   (backspace when it is faultgeom, loud stop 8 when malformed), runs
   checkNormalStressCaps every cycle instead of cold start only, and stops on
   missing restart inputs. Verified live both ways. All four live runs carry
   the caps line; eqquasi-1.14.0 untouched. v1.15.0's tag stands, superseded.

2. [~] **Runs.** bp1002_stepover/multicycle_20_knox ENDED AT 9 OF 20 CYCLES
   on the stop-508 physics guard: effective normal stress went non-compressive
   (+0.60 MPa) at x = -2.5 km, z = 0 -- fault A's interior tip at the free
   surface, facing the step-over -- 87 yr into cycle 9. This is the
   documented idealization (untapered VW inner tips); four through-going
   events (c2 15.08 m, c4 12.05, c6 12.56, c8 7.34, declining) progressively
   unclamped the tip. The 9-cycle dataset STANDS; fixing it means tapering
   the tips, a model change for the user. Kink dtcap verdict: 5 cycles,
   1369 yr, flat 1.173e-9 through the epoch where uncapped dtmax=0 spiked to
   98 m/s -- uncapped adaptive dt manufactured those spikes; a default cap is
   a solver-behaviour change, USER'S CALL. dip90 control: bend exonerated
   (3 physical cycles). kink600: c0-c1 coherent, 0 swings, but every cycle
   hits the nstep=10000 cap; gracefully stopped after the in-flight cycle to
   free the box for the e2e tier.
   Live science runs as of 2026-08-15 (knox; never restart/stop/rebuild):
   - `scratch/bp1002caps.sci` — bp1002.qdc.caps.2500, eqquasi-1.15.1 (launched
     before the 1.16.0 bump; runInfo.json is authoritative), nstep=30000,
     C_normal_stress_caps=1 (it wrote the pre-flag two-value caps line, so
     caps were in fact OFF for its whole life -- see the finding below).
     Cycle 0 matches the uncapped baseline on step count
     and peak Vmax to displayed precision (3821 steps, peak 0.8458) — caps
     inert while sigma_n stays in [-25.6, -18.7] MPa. THE question: does it
     pass cycle 9, where the uncapped run died on stop-508 (+0.60 MPa at
     fault A's tip)?
   - `scratch/bp5kink.sci` — bp5.qdc.kink.2000, eqquasi-1.15.1. Cycle 0 matches
     `data/bp5.qdc.kink.2000` on step count and peak Vmax to displayed precision
     (4876 steps, peak 1.168).
   - `scratch/kink600.sci` — liu2020.qdc.kink.600, eqquasi-1.15.1, nstep raised;
     cycle 0 in flight. First event nucleated 2026-08-15 ~10:45.
   Prior knox/cotopaxi datasets that STAND (do not delete):
   `scratch/bp1002_stepover/multicycle_20_knox` (9 cycles to stop-508),
   `scratch/liu2020.kink.10cyc` (dx=600 coherent), `scratch/kink.dc014.dx1200`
   (dtcap control), `scratch/liu2020.kink.10cyc.dx1200` (negative control).

3. [x] **Full e2e tier at HEAD -- green 2026-09-24** (theo4, conda-linux,
   eqquasi-1.18.2/1.18.3). Full run: `10 failed, 58 passed, 24 skipped in
   14722.33s`; all 10 traced to the harness, not the solver: 9 were
   test.bp5.qdc.dip90.2000, whose case.setup could not find
   generateFaultInterface because testsys/e2e/cases.py put the pre-rename
   `scripts/` on PATH (CI masks it by exporting `script/` itself); 1 was
   test_clean_build run with MACHINE unset. After the PATH fix, from a clean
   PATH without script/: `8 passed, 3 skipped` for exactly those tests. The
   full tier is now periodic (rule 3), so this row stays closed until the
   next scheduled run.

4. [x] **Five pre-par compset ported** (values untouched, dy/dz paired --
   the contract test caught the old files never set them). UNVERIFIED: no
   oracle. Surfaced+fixed: generateFaultInterface wrote geometry to the case
   root while the solver reads input/ (latent since v1.13, ungated because
   test.bp5.qdc.dip90.2000 is orphaned); rough tables renamed to the read name.
   Was: **The five broken compset.** bp1001.fdc.250, bp1001.fdc.rough.250,
   bp1001.qdc.rough.250, liu2020.fdc.planar.300, liu2020.fdc.rough.250 declare
   bare module-level variables instead of the `par` object, so `case.setup`
   dies on `NameError: name 'par' is not defined`. Porting them is safe to
   attempt ONLY as far as making them run; none has a reference, so a port
   cannot be verified and must not be blessed. If a port runs, say explicitly
   that it is unverified.

5. [x] **fric() index revamp DONE** -- 46 named slots in globalvar.f90 +
   defaultParameters.py, 371 Fortran sites + 9 Python writes renamed, registry
   table in defaultParameters, rule 5 rewritten. Gated on e2e_fast (23 green)
   and 218 fast tests; full tier was green immediately before. Was:
   **fric() index revamp** — named constants in one place, applied
   everywhere, plus an index -> meaning -> unit -> writer table. Must be one
   pass: naming at some call sites only creates a fourth source of truth on
   top of rule 5's three. Rule 5 needs rewriting when it lands.

6. [x] **Per-fault peak slip rate.** Landed PR #30 (`f05080a`). Additive, no
   re-bless: `global.dat` stays as is; both solver loops now also write
   `peak_sliprate_per_fault.dat` (time, then one peak-V column per fault) via
   one shared write site; `plotPeakSliprateTime.py` plots per fault from it.
   victor-reyes audit found a Medium bug -- BP8's extra t=0 row would crash
   the plot script -- fixed and re-verified before merge. References gained
   the file additively (rule 8/8a): `test.stepover.qdc.con.1000`'s README
   records max over the two fault columns equal to `global.dat` column 2
   exactly, worst diff 1.8e-13 of scale.

7. [x] **Orthogonal zoning experiment.** Landed PR #31 (`271b654`). Owner
   decision: hold VW AREA fixed, not fraction -- the same absolute VW patch on
   each segment, same distance from the step-over, only segment length varies
   (57.5 km vs 102.5 km). New compset `bp1002.qdc.zone.2500` + `test.` twin +
   register rows (rule 7). 3 cycles run: A alone (5.01 m) -> B alone (4.84 m)
   -> both faults 16.15 m, through-going -- but that third cycle hit
   `nstep=10000` exactly, a truncated lower bound, not a clean physical exit.
   Same alternate-then-join pattern as the symmetric `bp1002.qdc.2500` case's
   own 5-cycle history, arguing the pattern is not a pure symmetry artifact.
   Gate: none, UNVERIFIED, no reference (new experiment). Open, not resolved
   here: this project's `fault.*.nc` `slips`-field maxima and the `cplot`
   rupture-time column disagree on what counts as a "joint" rupture (see row
   16).

8. [x] **P2 -- Move the solver to PETSc, then optimize.** User decision
   2026-09-23. Landed 2026-09-24, PRs #17 (1c710df, v1.18.0), #18
   (bfc9782, v1.18.1), #19 (eb8c540, v1.18.2), all merged to master with
   CI green.
   (a) parity: new src/solveTimeLoopPETSc.f90 beside the untouched
   solveTimeLoopMUMPS.f90. Gate is `-pc_type cholesky
   -pc_factor_mat_solver_type mumps`, not `-pc_type lu` as originally
   planned here -- PETSc 3.25.5 hardcodes mumps->sym=0 for LU regardless
   of MAT_SPD (read from PETSc source and confirmed via `-ksp_view`: LU
   silently factorized the upper-triangular-only input as an unsymmetric
   matrix, a different linear system, not roundoff). Bit-exact parity
   verified on test.bp5.qdc.2000 and test.stepover.qdc.1000 (ntotft>1).
   (b) CG+GAMG: works and is numerically correct, not merely guarded.
   Needed a real fix along the way -- Amat originally stored only the
   upper triangle (correct for MUMPS-Cholesky's SYM=1 convention, silently
   wrong for a real MatMult); now stores both triangles, with the
   original Cholesky path re-verified bit-exact afterward. Correctness
   is enforced by a whitelist (`KSPPREONLY+PCCHOLESKY` OR `KSPCG+PCGAMG`
   with `ksp_rtol<=1e-12`, the only tolerance actually verified) that
   MPI_ABORTs on anything else, including CG+GAMG at PETSc's own
   untested default rtol.
   (c) scaling: full speed table, 3 solvers x ranks 1/2/4/8, on
   test.bp5.qdc.2000 -- 12/12 MATCH. CG+GAMG scales BETTER in relative
   terms than MUMPS (4.93x vs 1.94x over ranks 1->8) but stays
   absolutely slower at every rank count at this problem size (~25k
   equations). A larger case, bp1002.qdc.2500 (127k equations, 2
   faults), was swept at 8/16/24 ranks (one socket): no crossover
   through 24 ranks. A clean, fully isolated (no other job on the host)
   full-cycle A/B at 8 ranks gives the least-confounded numbers to date:
   native MUMPS 0.443 s/step (wall 1700 s), CG+GAMG 0.614 s/step (wall
   2351 s, avg 9.76 KSP iterations/solve) -- CG+GAMG **1.39x slower**,
   confirming the qualitative conclusion above, not reversing it. An
   earlier reading that CG+GAMG might be faster over a full cycle
   (0.963 vs 0.677 s/step) was a measurement artifact, not a finding: a
   `kill` that was believed to have stopped a paired MUMPS run did not
   (OpenMPI 5's PRRTE runtime can outlive the killed `prterun` launcher
   process), so that MUMPS number ran contended with several unrelated
   jobs for its full ~2h span (measured inflation 2.17x versus the
   clean rerun); the CG+GAMG number in that same comparison was itself
   ~10% contention-inflated by a partial overlap with an unrelated test
   run. liu2020.qdc.kink.300 (the third case named in the original
   plan) was never run for this sweep -- test.bp5.qdc.2000 and
   bp1002.qdc.2500 only. A real, smaller, non-contention effect was also
   found: CG's iteration count is highest early in a cycle (11-13,
   observed via the new per-100-step PROGRESS logging from PR #19) and
   settles to a steady 9 for most of the interseismic period, so a
   short truncated run modestly overstates CG's true full-cycle average
   cost -- distinct from, and much smaller than, the contention effect.
   (d) GPU: not attempted. theo4 (this session's host) has no GPU, and
   the conda-forge PETSc 3.25.5 build used throughout is CPU-only.
   Stopped here per the original plan's own instruction.
   Also landed along the way (PR #19, owner request): enhanced log
   reporting -- per-100-step PROGRESS lines in both solver loops (the
   tool that produced the phase-dependent iteration finding above),
   MUMPS INFOG(1) error checking (first-ever edit to
   solveTimeLoopMUMPS.f90, additive only, re-verified bit-exact after),
   and run.sh capturing per-cycle stdout+stderr with signal decoding on
   failure.
   Done when: a committed table of per-step solve time vs ranks exists
   for two of the three originally-named cases (not liu2020.qdc.kink.300)
   and the parity check (PETSc-Cholesky vs native MUMPS, not PETSc-LU as
   originally written here) agrees to MPI-noise level -- both true. Not
   fully done against the letter of the original plan (3 cases, and (d)
   was in scope); closing this row as landed with the two gaps stated
   plainly above rather than leaving it open pending the unlikely event
   the owner wants liu2020.qdc.kink.300 swept too or a GPU host provisioned.

9. [x] **P2 -- Lighter CI, local sweep.** User decision 2026-09-23. CI
   keeps fast suite + build + two 101-step smokes (test.bp5, stepover for
   rule 12); the e2e fast tier (BP8's 8000-step row alone is ~13 min) and
   the full tier move to a local sweep on the 48-64-core hosts, with the
   pytest summary line + host + binary version required in the PR.
   Rule 17 is amended in the same change. Done when: CI wall time < 6 min
   on a code PR and the rule text says who runs which gate.
   Landed PR #15, merged ba73294, 2026-09-24 03:33:54Z. CI check `build`
   on ba73294: completed/success (`gh api .../commits/ba73294/check-runs`).
   Rule 3/17 text amended in the same PR.

10. [x] **BP8 Peaceman-well** -- landed #22 (v1.18.3) as `par.fluid_src = 2`
   on the bp8 compset, spec values Q0 = 0.0015, r_well = 0.05 (2026-08-13
   revision); 30-day run clean, peak well-cell p 14.3 MPa. Follow-up is row 15.

### Owner decisions, 2026-09-24 ("go as recommended for all")

11. [x] **kink300 caps.** Landed PR #29 (`adaa492`). `par.max_norm =
   -100.0e6` set on `liu2020.qdc.kink.300` (the paper's value). Native-MUMPS
   vs CG+GAMG A/B at 3 ranks on this dx=300 mesh: CG+GAMG ~7.7x slower.
   **Caveat, state plainly**: the measurement ran with 3-4 other missions'
   jobs concurrently on the host (each on its own dedicated core via
   `--bind-to none`, not the severe core-oversubscription bug measured
   earlier that day, but not a clean isolated benchmark either). The
   qualitative direction is very likely robust (effect size two orders larger
   than the ~2.17x contention-artifact scale this project has previously
   measured), but the precise 7.7x ratio is directional, not confirmed
   isolated -- this was corrected as a PR comment on #29 after an initial
   overclaim of "fully isolated." Re-measuring alone is left for the owner to
   request if the precise ratio matters.
12. [x] **dtmax.** Landed PR #27 (`3a93bbe`, EQquasi 1.19.1). No global
   default change (would shift every reference). `case.setup` gained
   `report_dtmax_criterion()` (advisory only: warns when `dtmax = 0` or
   `taudot*dtmax > xi*a*sigma_min`, printing the criterion value);
   `liu2020.qdc.kink.300`, `liu2020.qdc.kink.600` and `bp5.qdc.kink.2000` got
   explicit `par.dtmax`. `bp5.qdc.kink.2000` (xi=0.015) genuinely violates the
   criterion at any dtmax -- reported, not fixed, owner's call. victor-reyes
   audited: pass with notes.
13. [x] **Constraining twin.** Landed PR #26 (`e7de22a`). Initial shear in
   `test.stepover.qdc.con.1000` now follows `sign(par.far_vel_load)` (was
   magnitude-only, the KNOWN FLAG since 2026-08-15), so the left-lateral case
   starts near steady state. Reference re-blessed (rule-8 exception,
   owner-approved, not a precedent), recorded in
   `data/test.stepover.qdc.con.1000/README.md`: binary eqquasi-1.19.0,
   cycle0 101 steps, V decays 1.0e-9 -> 8.07e-10 (was -> 6.0e-10), a smaller
   transient consistent with starting nearer steady state, not perfectly flat.
14. [x] **En-echelon compset.** Landed PR #28 (`d77f554`). Added the
   collaborator's `enechelon.qdc.gap4.1000` compset, unverified, no
   reference, register row added (rule 7). Fixed two stale comments: step
   sense is RESTRAINING (verified from the loading-rate sign in
   `solveTimeLoopMUMPS.f90`), not "releasing" as originally written; core
   size is ~56x12 km (22.1x4.7 h*), not the stale "50x10 km, 19.7x3.9 h*".
   Telling the original author is the owner's, not done here.
15. [x] **BP8 submission -- uploaded 2026-10-07** (deadline 2026-10-15).
   GS and PW at 10 m, EQquasi 1.21.0, fault box +-500 m in an x/z +-1500,
   y +-2000 m domain (enlarging_ratio_xz 1.2); listed on CRESCENT as
   `dliu_eqquasi-1-21-0-10m` (bp8-qd-GS) and `dliu_eqquasi-1-21-0-10m-pw`
   (bp8-qd-PW). vs Kim (HBI): GS slip -6 to -14 %, PW source slip -7 %;
   pressures and late slip rates match. Domain converged at 50 m (y
   +-2000..8000, x/z +-1500..3000: < 1 %); the residual shrinks with dx
   (depth -18 % at 50 m, -13 % at 10 m) -- FEM convergence, not boundaries.
   Follow-ups moved to "Known open": the PW reference decision and the
   unexplained ~8 % same-binary rerun spread at 4 PW stations.
16. [x] **Tapered-tip step-over.** Landed PR #32 (`c572d01`). New compset
   `bp1002.qdc.caps.taper.2500` -- 5 km VW->VS taper at the interior
   step-over tips (every prior bp1002 compset left these fully untapered). 5
   cycles run: strict A,B,A,B,A alternation, overlap-stress trajectory within
   ~1 MPa of the untapered baseline at every cycle -- a **clean NEGATIVE
   result**: the taper as designed shows no measurable effect over 5 cycles
   (the kill criterion the mission was briefed with was exactly this
   comparison, and it was met). Neither run reached the -10 MPa cap by cycle
   4, so this is a negative result over the cycles actually run, not proof
   the taper never matters. Caveat inherited, not resolved: the untapered
   baseline it's compared against (`bp1002caps.sci`) had caps later found to
   be inert (see the caps finding below), so the comparison is against
   uncapped physics, not caps-on vs. caps-on-tapered. Also flagged, not
   resolved by this row or row 7: this project's `fault.*.nc` `slips`-field
   maxima and the `cplot` rupture-time column disagree on what counts as a
   "joint" rupture.
17. [x] **Housekeeping.** Stale `.claude/worktrees/bp8-pw` worktree reaped
   (worktree removed, local branch deleted) -- no PR, direct action.
   Confirmed still absent: `.claude/worktrees/` is empty and `git worktree
   list` shows no `bp8-pw` entry.

18. [x] **P2 -- root layout per zofia template.** PROJECT_RULES.md rule 22
   added 2026-10-07, whitelisting the tracked repo root. 2026-10-08, owner
   OK: `testsys/` -> `tests/`, `script/` -> `scripts/`, `reference/` ->
   `data/` (git mv, one PR, EQquasi 1.21.2); `evals/` and `docs/dev/` added;
   worktrees now in `.claude/worktrees/<topic>`, new runs in
   `runs/<YYYYMMDD>_<slug>/` (rule 14). Existing campaign data stays in
   `scratch/`. `CLAUDE.md` created 2026-10-07. Evidence: `python3 -m pytest -q
   tests/contract/test_root_layout.py`. Re-check: next time the root gains or
   loses a tracked entry.

Versions landed today: EQquasi 1.19.0 (PR #25) -> 1.19.1 (PR #27, row 12) ->
1.20.0 (PR #33, rows 6/7/14/16, released on green CI as v1.20.0) -> 1.20.1
pending (row 15 patch bump, not yet merged as of this write-up).

### Known open, not queued
- BP8-PW reference: decide against the CRESCENT comparison now that both are
  uploaded; first check the ~8 % same-binary rerun spread at the 4 on-axis
  stations (same ranks, OMP_NUM_THREADS=1, porepressure.f90).
- `src/globalvar.f90` has one comment reading `scripts/case.setup`, left stale
  because correcting it would invalidate the binary three live runs are using.
- 243 `.DS_Store` files across `$HOME`, none in this repo any more.
- `test.bp5.qdc.dip90.2000` and `test.stepover.qdc.1000` are regression variants with no
  e2e row -- orphaned.

### Landed during the revamp, worth remembering
- **Implicit interfaces bite character arguments too.** Passing
  `trim(inputDir)//"name.nc"` to an external subroutine whose dummy is
  `character(len=50)` hands over a temporary of the expression's own length;
  with no interface block the callee still reads 50 bytes and appends 22 bytes
  of adjacent memory to the path. Symptom was a netCDF "No such file or
  directory" on `input/on_fault_vars_input.nca  0 <junk>`. Assign into a
  fixed-length local first. The same file already warned about this for
  allocatable dummies -- it applies to character dummies as well.

### Caps finding, 2026-08-15/16 (bp1002caps)

`scratch/bp1002caps.sci` ran ten cycles believing caps were on. They were not:
its `model.txt` carried the two-value pre-flag caps line, so the flag stayed
0, and `capsActive` also required `C_elastic == 1` -- two hidden conditions.
Effective normal stress walked -22.0 -> -10.1 -> -0.01 MPa across c0-c9 in
the 5 km overlap zone, at the free surface, on BOTH faults: at c9 the
least-compressive node is fault 2's at x = +2500 m (-0.01 MPa) and fault
1's at x = -2500 m (-0.11 MPa), dip index 8 (z = 0). The run stopped on
the physics guard in cycle 10 at (x = +2500 m, z = 0), sigma_bar = +4.92
MPa, sigma_bar_0 = -12.64 MPa -- the opposite end of that overlap from the
uncapped run's failure at x = -2500 m. Both faults span the overlap
(A: -60 to +2.5 km, B: -2.5 to +60 km), so name the node by coordinate and
fault index, not by "the tip". It DID pass cycle 9, where the
uncapped run died, but with caps inert that difference is binary version
(1.15.1 vs 1.14.0) plus chaotic divergence, not the caps.

v1.17.1 replaces the gates with one explicit flag, prints the caps state at
startup, and `case.setup` warns when a multi-fault or non-planar case runs
without caps. `scratch/bp1002caps2.sci` is the honest experiment (binary eqquasi-1.17.0;
that file was rebuilt once, 4 minutes into the run, with a message-text
change only -- no numerical difference, recorded here rather than hidden;
the merged version is 1.17.1 so no later build touches the path it uses):
forked from
cycle 5 -- the last cycle whose sigma_n is still inside [-40, -10] -- with
caps genuinely on. Forking later is refused by the stop-7 guard, correctly:
clamping an already-drifted state would break steady state.

### Known open, from today
- [CLOSED v1.16.0] Hardcoded normal-stress caps. Parameterised as
  `min_norm`/`max_norm` with ONE explicit switch `par.C_normal_stress_caps`
  (v1.17.0; was `enforce_norm_caps` with a hidden `C_elastic` gate; default 0 —
  caps off unless a compset opts in; the old implicit rough_fault coupling is
  gone, legacy files get a printed NOTE, malformed caps lines stop loudly).
  Of the kink compset only `liu2020.qdc.kink.600` sets the paper's -100 MPa;
  `liu2020.qdc.kink.300` and `bp5.qdc.kink.2000` enable caps but inherit the
  -40 MPa default — flagged for the user, not changed unattended. History
  below in the reproduction note stands as written.

- **Reproducing Liu, Duan & Luo (2020), EQquasi half.** Paper at
  `scratch/liu2020.kink/paper/Liu_Duan_Luo_2020_GJI.pdf`. Read pp. 1-8; the
  appendix and switch criterion (pp. 9-12) matter only for the coupled EQsimu
  loop, not the EQquasi-only compset.

  Table 1: FS 60 km, FD 30 km, VW ~45 km long x 11.4 km wide, V_min 1e-12,
  Vs 3464, Vp 6000, rho 2670, V0 1e-6, mu0 0.6, b 0.011, a 0.007, sigma_n
  -50 MPa, tau 30 MPa, L 11 mm, dx 300 m, dt_min 0.025 s.

  §3.5 initial stress: uniform regional field sigma_1 = -80 MPa, sigma_3 =
  -20 MPa at 45 deg to the left segment, giving shear 30 MPa / normal -50 MPa
  there; the right segment, rotated 10 deg, gets normal -60.26 MPa and shear
  set to 33 MPa for consistency. Starts from uniform slip rate 1e-9 m/s at
  steady state.

  §3.3 friction: a, b depth-dependent multilinear per Lapusta & Liu (2009);
  b reduced where |x| > 23 km and where |z| > 17.5 km or |z| < 4 km; L = 11 mm
  rising linearly to 27 mm between 4 km depth and the free surface.

  §3.2 EQquasi domain: x, y -30..30 km, z -30..0 km (NOT EQdyna's 120x120x60);
  y boundaries driven at +/-9.513e-10 m/s giving ~1e-9 m/s creep; other faces
  free; dx 300 m uniform in x, z, enlarged 1.3x in y beyond 1.2 km.

  **§3.4 resolution.** The paper requires `h*/W_seis < 1` and
  `Lambda_0/dx > 2.3`, and reports 0.8674 and 2.5163 at dx = 300 m.
  Lambda_0/dx scales as 1/dx, so 600 m gives 1.26 and 1200 m gives 0.63 --
  both below the criterion. Real, and it would matter for a rupture front.

  **It is NOT what made the smoke test blow up.** An earlier version of this
  note blamed resolution; that was wrong. The trace says otherwise: step 1 is
  correct at 1.17e-9 m/s, step 2 jumps 14 orders of magnitude in moment rate,
  and time then freezes -- a one-step instability from a steady creeping
  initial condition, which under-resolution does not produce.

  The caps do. `user_defined_params.py` computes initial shear from
  `shear_steady_state()` at sigma_n = -50 MPa; `faulting.f90` then clamps
  sigma_n to -40 MPa on the first evaluation and never recomputes shear. The
  first snapshot shows effective normal stress spanning exactly 40.00 to
  50.00 MPa and tau/sigma reaching 0.785 against mu0 = 0.6. With a = 0.007,
  RSF turns that into V/V_ss = exp(0.15/0.007) ~ 2e9, which takes 1e-9 m/s to
  ~2 m/s in one step -- exactly what step 2 did. The caps do not merely
  disagree with the paper; they destroy the compset's own initial condition.

  BLOCKER DEAD (2026-08-15): the 2^31/64-bit-MUMPS claim was a derived
  estimate never confronted with a solver error. Measured on knox: 32-bit
  MUMPS factorizes 6.05e9 reals (liu2020.fdc.planar.300) and 6.6e9
  (bp1001.fdc.250) with INFOG(1)=0 -- MUMPS 5.x uses 8-byte offsets for the
  real factor array regardless of intsize64. dx = 300 runs today;
  `scratch/kink300.sci` (case-local max_norm=-100e6) is the live attempt.
  dtmax mechanism also closed the same day: the dc014 spikes were 265-day
  strides x 2.9 MPa/yr = 3.2 a-sigma per stride on a fault perched at
  tau/sigma = mu_ss(creep); kink600 is safe by construction (Dc-scaled
  25.5-day ceiling = 0.58 a-sigma). Decision criterion for the dtmax
  default: taudot * dtmax <~ xi * a*sigma_min (owner's call).
- [CLOSED — see queue item 5] fric() index revamp landed (46 named slots,
  registry table in defaultParameters.py, rule 5 rewritten).
- [FIXED] Multi-fault station output. It was worse than "faults 2+ get
  none": the unopened unit 51 was still *written to*, so Fortran connected it
  to a default `fort.51` and every fault-2+ station appended there,
  interleaved. BP1002 asks for six stations and three produced nothing
  usable. Fault 1 keeps the plain SEAS name; faults 2+ take an `ft<N>_` tag.
  CONSEQUENCE CLOSED 2026-08-14: `data/bp1002.qdc.2500` now carries the three
  `fltst_ft2_*` files. Added additively after all 19 pre-existing entries
  compared equal at v1.13.0, so nothing was re-blessed to accommodate the
  fix.
- Utilities report the GLOBAL peak in `peak_slip_rate_vs_time`, so which
  segment ruptured is invisible. NOT a plotting fix: `global.dat` column 2 is
  a single `maxval` over all faults, computed in `solveTimeLoopMUMPS.f90`.
  Per-fault peaks mean writing per-fault columns, and columns 5-7 of
  global.dat are currently zeros that every benchmark reference has recorded
  -- filling them fails the e2e comparison for bp5, bp7 and bp1002 until all
  of them are re-blessed. That is a judgement call on an output format, so it
  is left for the user rather than done unattended.
  (The `accumulatedSlip` half of this item was stale: `plotAccumulated`
  already takes `--fault`.)
- [FIXED] `plotOnFaultVars`' depth axis now names the domain floor when the
  fault does not reach it.
- [FIXED] Reference provenance. Each README now records the version that
  produced its numbers (bp1002 1.11.0, bp5 1.7.2, bp7 1.7.0, bp8 1.6.0) and
  the date current code was confirmed to reproduce them. The version gap was
  never staleness -- the full tier passes against all of them -- it was the
  absence of a record, which is what makes a future divergence datable.
- Every pre-existing case in `scratch/` can no longer RESUME: the solver
  hard-stops without the case's own `input/` and `scratch/` subfolders. Deliberate, and narrower than
  it sounds -- verified 2026-08-14 that the utilities still READ the old flat
  layout, `plotPeakSliprateTime.py cycle0 cycle1` and `plotAccumulated
  --fault 1` both included, because cycle discovery tries `result/cycle*`,
  then `cycle*`, then `Q*`. So old results stay analysable; only continuing a
  run needs the new layout.

  No migration script, on purpose: recreating a case is `create.newcase` +
  `case.setup` + copying the last cycle's `*.r.nc` pair into `scratch/` with
  the right `currentcycle.txt`, and a script for that would be a new file
  (rule 1) standing between the user and three commands they can check.
- The orthogonal zoning experiment (VW per segment, not global |x|) is still
  the thing that would make the step-over margin claim isolated rather than
  merely supported. QUANTIFIED 2026-08-14 -- see data/bp1002.qdc.2500/README.md.
  The current geometry is symmetric about x = 0, so both segments get
  identical zoning (36.3% VW each); whatever selects the rupturing segment is
  not a zoning difference between them. But the A/B experiment confounds
  three variables at once: shortening 62.5 -> 40 km also took VW from 36% to
  49-56% and removed the non-RSF ends (15.4% -> 0%), and its two segments are
  not even zoned alike (A 49.0%, B 55.6%) because that geometry is not
  symmetric about the step-over.

  NOT STARTED: it needs a new compset (rule 1 -- flag before creating), and
  the design decision is what to hold fixed. Holding VW *fraction* fixed and
  holding VW *area* fixed are different experiments and answer different
  questions; that is the user's call, not a default.

---

## 0. State of play

Multi-fault support is real but young. The engine, the mesh generator and the
on-fault input path are all neutral to `ntotft`, and a two-fault step-over runs
end to end. Three multi-fault bugs have been found so far — accumulator
aliasing, uninitialised output slabs, and a fault plane falling between mesh
lines — and **every one of them was found by running a new case, not by the
test suite**. That is the single most important fact on this page. See item 3.

BP8 conforms to the 2026-08-12 benchmark description. The over-determined
initial condition that cost days is resolved, in favour of what we already
shipped. What remains open on BP8 is ours, not the spec's: the results are not
converged in domain size.

---

## 1. Submission — BP8-QD-GS and BP8-QD-PW at 50 m

Ship the coarse pair for a quick platform view, with the convergence caveat
stated. Steps: resample profiles onto the 81-node 10 m grid required by section
4.3 (`scripts/resampleBP8Profiles.py`), validate (`scripts/checkBP8Submission`),
package as `dliu_eqquasi-<version>-50m.zip`.

The 10 m production entry waits on item 2. There is no point spending 25 hours
of wall clock refining a mesh whose size we cannot yet defend.

## 2. Close the BP8 convergence question

Edge/centre slip ratio moves with domain extent far more than with resolution,
and straddles the Kim (HBI) reference rather than converging on it:

| x,z extent | y extent | slip(0,0) | slip(−200) | edge/ctr |
|---|---|---|---|---|
| ±500  | ±500  | 37.31 | 21.99 | 0.589 |
| ±1500 | ±500  | 36.90 | 19.52 | 0.529 |
| ±500  | ±2000 | 38.33 | 29.66 | 0.774 |
| Kim   | —     | ~38   | ~21   | 0.553 |

Two sweeps in flight: x/z extent at ±1000 and ±3000, and the time-step factor
`xi` at 0.4 / 0.1 / 0.05 against the current 0.2. Note `xi` sets
Δt = ξ·D_RS/V (`faulting.f90`), not a CFL condition — cell size does not enter,
so refining `dx` does not shrink the step.

Watch for: `fxmin/fxmax` and `fzmin/fzmax` set **both** the elastic domain and
the fault extent. At ±500 the fault cuts edge-to-edge through the model and the
boundary sits 100 m outside Ω_f (800 × 800 m). Widening x/z adds locked fault,
not new frictional area, which is the intended approximation to an unbounded
medium — but it is an approximation, and it is the thing being tested.

If ±3000 lands near ±1500, we have a converged answer and the 10 m run is
worth it. If it keeps drifting, refining is wasted and something structural
needs finding first.

## 3. Multi-fault in the gate set — DONE (v1.11.0/v1.12.0)

`bp1002.qdc.2500` has a reference (`data/bp1002.qdc.2500/cycle0/`), a row in
`tests/e2e/cases.py`, and a physical invariant in
`tests/unit/test_physical_invariants.py` asserting the seed lands on fault 0
and only fault 0. `PROJECT_RULES.md` rule 12 cites a check that exists.

It sits in the **full** tier, not every-push CI: 3821 steps, ~2600 s on 3
ranks against a GitHub runner's four cores. So the fast tier still has no
`ntotft > 1` case. That gap is costed and recorded, not forgotten.

It earned its place immediately. Two defects surfaced only because this case
existed: the fault plane clamped across the whole model
(`meshgen.f90`/`mesh4num.f90` tagging on y alone, 1222 of 1528 nodes per
plane frozen), and two of three requested stations silently matching no node.
Both were invisible to every single-fault benchmark.

## 5. Step-over science — answered, and the answer is conditional

Run and re-run. The result moved three times, which is itself the finding:
the first two answers were artefacts.

1. Rupture appeared **not** to cross. Artefact: the clamped fault plane
   (item 3) manufactured +25 MPa of normal-stress change.
2. With the mesh fixed, rupture **crossed** in cycle 0, both segments slipping
   ~9.4 m. But that geometry left ~51 % of each segment velocity-weakening
   with thin margins.
3. Rebuilt on BP5's box and BP5's zoning (62.5 km segments, VW 1062 km²
   against VS 1412 km², near BP5's own ratio), cycle 0 does **not** cross.

The multicycle sequence is what settles it. Five cycles of the v1.12.0
geometry:

| cycle | interval | peak V | slip A | slip B | |
|---|---|---|---|---|---|
| 0 | — | 0.846 | 4.99 m | 0.03 m | A alone |
| 1 | 0.06 yr | 0.899 | 0.92 m | 4.88 m | B alone |
| 2 | 478 yr | 0.347 | 15.08 m | 15.08 m | **through-going** |
| 3 | 0.003 yr | 0.023 | 1.59 m | 0.00 m | small, A only |
| 4 | 54 yr | 0.371 | 2.23 m | 5.02 m | B-dominated |

**The step-over is a conditional barrier.** It stops a rupture arriving with
cycle 0's stress state and does not stop one arriving after 478 years of
loading. Nothing drawn from cycle 0 alone describes the system.

Still open, and the reason the margin claim is supported but not isolated:
the VW extent is written in global `|x|`, so zoning and segment geometry are
not independent variables — moving the segments changes what the rule does to
them. A clean experiment defines VW relative to each segment.

Also open on this case:

- The interior tips facing across the step-over are velocity-weakening and
  untapered. That drove effective normal stress to zero and STOP 508 by cycle
  3 in the pre-v1.11.0 geometry. It has not recurred in five cycles of the
  current one, but it is an idealisation, not a result.

## 5b. Mid-cycle resume is not possible

`fault.r.nc` carries 12 variables -- shear stress (strike, dip), effective
normal stress, slip rate, state, state-normal, and the six master/slave
velocity components -- but not accumulated slip, and simulated `time` is never
restored: it initialises to 0 and accumulates via `time = time + dtev1`
(`solveTimeLoopMUMPS.f90:72`).

That is correct for its intended use. A *cycle* restart legitimately resets the
clock and the slip accumulator, since output is per-cycle in `Q0/`, `Q1/`,
`Q2/`, and it is the stress and state carrying over that make the next cycle
physical.

But a run that hits `nstep` mid-cycle cannot be resumed. Stress and state
continue correctly while time and slip both reset to zero, so an event ends up
split across two files that cannot be concatenated -- the second file's `t = 0`
is not the first file's end, and its slip starts from nothing. Until this is
fixed, `nstep` must be large enough to reach the slip-rate exit in one run.

Adding `time` and `slips`/`slipd` to the restart file, restored when
`icstart > 1`, would fix it and would also let a long run survive a box reboot.

## 6. Known limits, named rather than hidden

- `porepressure.f90` indexes `nftnd(1)` — no fluid injection on a multi-fault
  model, so BP8-style problems remain single-fault.
- `case.setup` writes one station list to every fault, so a multi-fault case
  gets the same station coordinates on each. Fault 2+ stations DO exist now
  (v1.13.0); they are named `fltst_ft<N>_*` because the coordinates are
  fault-local and would otherwise collide.
- The post-processing utilities report the **global** peak slip rate, so
  which segment ruptured is invisible in `peak_slip_rate_vs_time`. On a
  step-over that is the question being asked. Not fixable in the plotting:
  `global.dat` column 2 is a single `maxval` over all faults
  (`solveTimeLoopMUMPS.f90`), so it needs new columns and a re-bless of every
  reference. (`plotAccumulated` already takes `--fault`.)
- ~~`plotOnFaultVars`' depth axis gives no indication of the domain's~~
  FIXED v1.13.0: the label names the domain floor when the fault stops short.
- The references were blessed at four different versions (bp1002 1.11.0,
  bp5 1.7.2, bp7 1.7.0, bp8 1.6.0), so no two are same-binary comparable
  (rule 11). Each README now records its version and the date current code
  was confirmed to reproduce it; the gap was never staleness, since the full
  tier passes against all of them.
- A kink (bent-fault) compset for Liu et al. (2020) is paused in the worktree
  `/home/utig5/dliu/eqquasi.kink`, branch `kink-geometry`, uncommitted. The
  geometry generator is verified in the file and in the solved mesh; dx = 300 m
  (the paper's) runs -- the 64-bit-MUMPS claim is dead, see the blocker
  note above. dx = 600 m runs.
- `func_lib.f90`'s `insert_rough_fault` is single-fault by construction.
- Kim's state variable sits flat at log₁₀θ ≈ 2.8 where ours grows. The aging
  law cannot produce flat, and with the slip law dropped from BP8 on
  2026-08-06 this is unexplained. It is the one question still worth putting to
  Kim — the two spec gaps that were in the draft email (over-determined initial
  condition, missing Poisson's ratio) are both closed by the 2026-08-12
  revision.
- Shared subroutines with `allocatable` or `pointer` dummies need an explicit
  `interface` block in every caller. This codebase uses external subroutines
  with no module wrapper, so an implicit interface silently corrupts the
  descriptor under gfortran and surfaces as a segfault inside the callee.

## Row 5: EQquasi/EQdyna coupled-restart dz != dx dip misalignment (closed 2026-10-12)

Resolved via the loud-fail path, not the `dz`-indexing fix: `src/netcdf_io.f90`
now writes a `dip_node_spacing` global attribute (the writer's `dx`) into
`fault.r.nc` and checks it on restart read, stopping with a named-file,
named-value error when a coupled restart's dip-axis spacing doesn't match
(PR #61, v1.21.3). `src/netcdf_io.f90:164,195,527,593` still index the dip
(z) coordinate with `dx`, not `dz` -- a `dz != dx` coupled restart is now a
loud stop instead of a silent misalignment, but no `dz`-aware re-indexing was
written and no `dz != dx` coupled two-fault cycle has been run. EQdyna's own
writer does not yet emit `dip_node_spacing`, so every coupled restart
(including `dz == dx` ones) will stop loudly until that side adds the
attribute -- a follow-up for the EQdyna-side session, not this repo.

## Row 2: FEniCSx feasibility spike (closed 2026-10-12)

All three questions answered in `docs/dev/fenicsx_feasibility_2026-10-09.md`
(updated with Q3 2026-10-12): split-node RSF works cleanly in dolfinx (Q1);
P2 elements do not close the BP8-vs-Kim depth gap, that residual is
EQquasi-specific and routed to row 3 (Q2); FEniCSx's precomputed-Green's-
matrix RSF step is ~225-1600x cheaper per step than EQquasi's full-volume
FEM step, but on a much smaller fault-only linear problem with no
host-exclusive measurement and a steep, excluded precompute cost (Q3).
Verdict: **no-go on a port**, both for the depth-gap motivation and for the
step-cost gap (the latter is algorithmic -- precomputed dense operator for a
planar quasi-static fault -- not a language/library win that transfers to
EQquasi's general case). The precomputed-matrix idea is carried forward as a
scaling idea for row 1 (PETSc scaling), not as port justification.

---

## Row 1 measurement history, 2026-11-14 to 2026-11-18 (archived 2026-11-18)

Moved verbatim from `PATHWAY_FORWARD.md` at c83b771 (row 1 after its design block, and the conductor 24 to conductor 30 dated entries). The owner paragraphs and open items stayed on the board under "Owner paragraphs and open items kept from the archived range". Paths and line numbers in this text are those of c83b771.

### Part 1: board lines 402-1075 (State 2026-11-14 to the full `e2e` tier on the stack head)

   **State, 2026-11-14** (MEASURED, not VERIFIED; no independent oracle).
   (e) stack, nothing merged, held on the owner's answer for `par.solver = 3`
   and `src/solveTimeLoopPETScDD.f90`: #76 (v1.24.0) <- #77 <- #82 <- #83
   <- #85 (v1.24.4: coverage of z and corner blocks, the well path, an abort;
   `nsmp` padding zeroed). #85 own gate at 81629ad from a fresh clone: fast
   287 passed, `-m e2e_fast` 53 passed / 21 skipped (data absence in the
   reference), CI run 43583429026 success. (g) `MATIS` + `PCBDDC`, spike only (draft PR #87, not for merge): see below.
   Evidence, binary eqquasi-1.24.3 (`dd-2c` ae7e3b1), host cotopaxi, NOT
   exclusive (1-min load 4.1-32.9 before each run, all users, rank-0
   `cpu_time`; `runs/20261114_row1-evidence/table.csv`, `matrix.out`,
   `load.log`). bp1002 101 steps, time loop s; wide = 10 m BP8 wide, 10 steps,
   s/step; solver 1 native MUMPS, solver 3 distributed loop:
   | case | ranks | s1 | s3 | max RSS per rank GB, s1 / s3 |
   |---|---|---|---|---|
   | bp1002 | 8 | 66.5 | 20.2 | 0.64 / 0.49 |
   | bp1002 | 16 | 65.6 | 18.6 | 0.56 / 0.33 |
   | bp1002 | 32 | 64.2 | 14.5 | 0.44 / 0.21 |
   | wide | 8 | 14.80 | 11.01 | 25.7 / 21.0 |
   | wide | 16 | 11.58 | 9.01 | 16.7 / 11.9 |
   | wide | 32 | 9.43 | 6.36 | 11.2 / 6.9 |
   Single rank, solver 3: bp1002 56.9 s loop, 1.95 GB; wide 101.3 GB, 62 s/step
   over 3 steps, factorization 3269 s. (f): the largest rank holds 21 / 12 /
   7 % of the single-rank total on wide at 8 / 16 / 32 ranks (25 / 17 / 11 %
   on bp1002 at 0.49 / 0.33 / 0.21 of 1.95 GB), so no rank holds the whole
   problem; the sum over ranks is 1.5-1.8x the single-rank total (150 / 176
   / 185 GB), the factors' fill grows with ranks. Peak RSS is the process
   total (MUMPS factors dominate), the mesh-only share is not separated.
   Not at the target: wide solver 3 at 32 ranks is 6.36 s/step against
   <= 5 s, on a loaded host. bp1002 solver 1 is flat in rank count (66.5 /
   65.6 / 64.2); solver 3 falls 28 % over 4x ranks but a conductor's earlier
   run of the same case measured 13.7 / 13.5 / 13.1 at lower load (`runs/20261113_baseline/`, binary 1.22.0), so the
   rank-count trend is not established. What dominates bp1002 at 8 ranks:
   KSPSolve is 93.7 % of the solver 3 time loop (`runs/20261114_prof/results.txt`; 95 % was the wide 8-rank share). A
   host-exclusive repeat is needed before any scaling claim.
   (g) BDDC spike (CG + `PCBDDC`, MUMPS local and coarse solves, `-eq_mat_is`,
   branch `dd-3g-spike2` 7b77221; an earlier run was void: the `MATIS` map was
   on `PETSC_COMM_SELF`, BDDC saw no interface and stopped at iteration 1).
   Repaired probe, control: relative residual 7.5e-09 / 5.8e-13 at rtol 1e-8 /
   1e-12, solution within 5.3e-10 / 3.7e-14 of the MUMPS solve at the same
   step. bp1002, 8 ranks, 101 steps: 27 / 41 iterations per solve (flat over
   all 202 solves), 3.17 / 3.71 s/step against 0.15-0.18 for MUMPS (17-25x
   slower), setup 1.0 s against 3.3 s, parity to MUMPS 5.6e-07 (rtol 1e-8) and
   1.0e-11 (1e-12) on the fault, station and cplot files, step count and
   peak-slip-rate step identical, no event inside 101 steps. 10 m BP8 wide,
   16 ranks, 3 steps, rtol 1e-8 (`runs/20261114_bddc-wide/`): BDDC 74
   iterations per solve, 339.7 s/step against 7.18 s/step for MUMPS (~47x
   slower), setup 60 s against 359.6 s, peak RSS of the largest rank 6.9 against
   11.9 GB; parity on wide not checked. Host not exclusive (load 7-22). So
   BDDC with these options does not beat MUMPS at either size: its gain is
   setup time and memory, its cost is ~0.06 s (bp1002) to ~2.3 s (wide, corrected
   2026-11-14: 149 iterations per step, two solves) per CG iteration; untested: tuned BDDC options (coarse space, local solvers,
   vertex/edge primal sets), more ranks.
   Mesh-only memory (stage 2 per-rank mesh), solver 3 on wide at 16 ranks:
   peak RSS after mesh setup 90.8 MB for the largest rank, 1.44 GB summed,
   against 11.9 GB per rank at the end: factors are >99 % of the footprint.
   **2026-11-14, fourth conductor** (MEASURED, indicative: host load 4-43 on
   every wide run; binary 1.24.4 of `dd-3g-spike2`, solver 3, no code change,
   runtime PETSc options only; no `par.` parameter).
   Where a step goes (`-eq_profile`, branch `dd-prof` eabe30a, spike, not for
   merge; `runs/20261114_prof/`): KSPSolve (the MUMPS forward/back solve) is
   87-95 % of the loop on bp1002 and on wide at 8/16/32 ranks; output 2-9 %,
   RHS vector assembly 1-2 %, friction + fault ghost exchange <= 2 % (imbalance
   up to 10x, still small), pore pressure ~0. Solve speed-up 8 -> 32 ranks is
   only 1.85x (wide MatSolve 6.06 / 4.34 / 3.27 s). BDDC, wide, 16 ranks: 2.29 s
   per CG iteration, of which local Neumann solve 1.07 s, local Dirichlet 0.88 s
   (MUMPS triangular solves), coarse solve 0.001 s, MatMult 0.08 s.
   MUMPS block-low-rank compression inside the PETSc direct solve
   (`-mat_mumps_icntl_35 1 -mat_mumps_cntl_7 <eps>`; `runs/20261114_blr-wide*`,
   wide, 3 steps, s/step / factorization s / peak RSS largest rank GB):
   | ranks | variant | s/step | factor s | GB |
   |---|---|---|---|---|
   | 16 | none | 8.32 | 344 | 12.2 |
   | 16 | BLR 1e-8 | 3.59 | 156 | 9.5 |
   | 16 | BLR 1e-6 | 2.69 | 129 | 9.7 |
   | 16 | BLR 1e-4 | 2.58 | 120 | 8.5 |
   | 32 | none | 7.55 | 242 | 6.9 |
   | 32 | BLR 1e-6 | 3.25 | 151 | 5.2 |
   | 32 | BLR 1e-4 | 2.47 | 135 | 5.0 |
   Ordering and threads do not help: METIS 8.11 s/step (= none), PORD 13.0 and
   26.5 GB, 8 ranks x 2 threads 12.8 s/step. Parity against the uncompressed
   run on the same binary: wide, 3 steps, worst relative difference over
   `cplot_EQquasi.txt` 1.4e-13 (1e-8), 4.6e-11 (1e-6), but 3 aseismic steps barely
   test it (the `fltst` log10 slip-rate column differs 2.1e-3 / 3.9e-3, its floor
   value is -20 against -30: a sentinel, excluded; audit 2026-11-14). `test.bp5.qdc.2000`, 8 ranks, 4483 steps to the stop tag (an event
   is included; `runs/20261114_blr-small/`): 1e-8 worst 4.5e-8, step count and
   time column identical; 1e-6 worst 5.7e-6 (`global.dat`), same step count and
   time column; 1e-4 worst 3.4e-3 and 4486 steps against 4483: REJECTED. bp1002
   101 steps: 1e-8 3e-11, 1e-6 4.6e-8, 1e-4 5.7e-6. So at the 5 s target: wide
   at 16 and at 32 ranks is below 5 s with BLR 1e-8 or 1e-6 at 16 ranks and 1e-6 at 32 (no 32-rank 1e-8 run; indicative, loaded
   host), the loop is still ~flat from 16 to 32 ranks. Not done: parity of BLR
   against the gold compsets through `-m e2e_fast` (needs a solver 3 gate case
   with these options), a wide run long enough to include slip-rate change, a
   host-exclusive repeat. Reaching the options in production needs the owner's
   answer on `par.solver = 3` (the options act on the PETSc loops only; native
   `par.solver = 1` has its own MUMPS controls).
   **BLR against the gold, 2026-11-14 09:31** (`runs/20261114_gate-blr/`, the
   `e2e_fast` reference tests unchanged, `par.solver = 3` forced in a throwaway
   branch, binary 1.24.4 of `dd-2d` 81629ad, 4-rank compsets, host load 3-12):
   exact solver 3: 39 passed, 21 skipped (data absence: no summary.json,
   section 4.3 profiles, offfault, perfault in the references), rc 0.
   BLR 1e-8: 21 failed / 18 passed, rc 1; BLR 1e-6: 32 failed / 7 passed,
   rc 1. Failures are at the gate's rtol 1e-9 in cplot, global, onfault,
   offfault, perfault, profile, restart and snapshot categories (e.g. a fltst column 1.115424e-05
   against 1.1154279e-05), i.e. the compressed solve differs from the gold at
   the level of its own tolerance, not at round-off. So BLR is NOT verified:
   it does not pass the gold comparator, and loosening that tolerance is not
   mine to do. Open, owner's call: what parity tolerance an approximate solve
   is held to (the row's own text: "within a stated tolerance, shown not to
   move event times"); the bp5 event run above shows event steps and times
   unmoved at 1e-8 and 1e-6.
   Long wide run (`runs/20261114_blr-widelong/`, 16 ranks, 200 steps = 1e5 s,
   slip rate rises from 1.3e-12 at step 3 to 1.479e-07 m/s; load before each
   run 3.7-5.1, own 16 ranks bring it to ~19, so near-quiet): none 5.52 s/step
   (setup 336 s), BLR 1e-8 2.87 (140 s), BLR 1e-6 2.48 (133 s); max slip rate
   at the end identical to 7 digits (1e-8) and 6 digits (1e-6, 1.47935e-07);
   worst difference over `cplot_EQquasi.txt` against none 3.3e-9 (1e-8), 6.8e-7
   (1e-6); `fltst` floor sentinel 1.1e-4 / 1.3e-4. Speedup 1.9-2.2x at 200 steps, smaller than the 2.3x / 3.1x (1e-8 / 1e-6) of 3 steps (the
   first steps' solves were cheaper to compress or the load differed).
   **BDDC tuning, 2026-11-14 fifth conductor** (MEASURED, indicative; spike
   binary 1.24.4 of `dd-3g-spike2`, runtime PETSc options only;
   `runs/20261114_bddc-tune/`, total 1-min load 6-13 before each bp1002 run).
   bp1002, 8 ranks, 11 steps = 22 solves, rtol 1e-8, exact MUMPS local and
   coarse solves, all converged on reason 2; MUMPS reference 0.15-0.18 s/step
   = 1.7-2.0 s per 11 steps:
   | variant | iterations per solve | time loop s | setup s |
   |---|---|---|---|
   | default | 27 | 29.5 | 1.03 |
   | + rigid-body near-null space (`-eq_near_null`) | 16 | 17.5 | 1.08 |
   | + faces, edges, vertices primal | 25 | 26.1 | 1.05 |
   | + deluxe scaling | 27 | 39.9 | 2.45 |
   | near-null + deluxe | 16 | 22.4 | 2.54 |
   | near-null + faces/edges/vertices | 15 | 15.7 | 1.09 |
   | default, 16 ranks | 37 | 23.2 | 0.45 |
   | default, 32 ranks | KSP reason -8 (indefinite PC) at step 1, run aborts | | |
   | near-null + adaptive threshold 5 | `PCSetUp_BDDC` error (`bddc.c:1528`), rc 56 | | |
   Best variant is ~8x slower than MUMPS on bp1002. Wide, 16 ranks, 3 steps,
   near-null + faces/edges/vertices: 31 iterations per solve (74 with default
   options), 125.9 s/step, setup 61.9 s, 2.02 s per iteration, against 339.7
   (default BDDC) and 7.18 (MUMPS), i.e. 17.5x slower. Why it cannot win with
   exact local solves: one iteration applies a local Neumann and a local
   Dirichlet triangular solve (~2 s on wide at 16 ranks) and one MUMPS solve of
   the whole system costs ~3.6 s, so BDDC would need fewer than two iterations
   per solve. Verdict: BDDC with direct local solves is measured negative for
   time per step at both sizes; its gains are setup time (62 s against 360 s)
   and memory. Remaining levers (inexact local solves, more ranks above the
   32-rank breakdown) are untested and unlikely to change this bound.
   Setup is built once and reused: `PCSetUp` 1, `KSPSetUp` 1, `PCApply` 151
   over 2 solves (`-log_view`, `runs/20261114_prof/bp8.qdc.gs.10.wide_s3_np16_bddc`;
   `KSPSetUp` is called once before the loop, `solveTimeLoopPETScDD.f90:680` at
   7b77221). Independent re-derivation of the 2026-11-14 clean 64-rank pair, ICNTL(14) test and 200-step pair against `runs/`: setup of the clean pair is `runInfo.json` 7.4 / 169.6 s (8.1 / 182.1 were `EQ_WALL`), exact 64-rank loops 22.8-25.1 s, station-failure wording; the other figures recompute. Independent re-derivation of every figure above in this row
   against `runs/`, 2026-11-14: corrections folded in place (a mixed-up 95 %,
   17x as 17-25x, 362 s as 359.6 s, no 32-rank BLR 1e-8 run, parity metric
   named, load ranges, 3x as 2.3x / 3.1x, gate categories and time).
   **`KSPConvergedReason = -11` (`PCSETUP_FAILED`) at the first solve, 8-rank
   BP8**: 1 of 11 runs reported, 0 of 40 in `runs/20261114_ksp-stress/`. Not
   reproduced. Closes when `KSPSetUp` reads the MUMPS INFOG(1)/(2) on failure
   (the native loop does, `solveTimeLoopMUMPS.f90:60,153`) so a recurrence names
   its cause, or on 60 clean runs; until then it stays an open observation.
   **Slip-to-traction operator, sizing only (2026-11-14, arithmetic from the
   run logs, NOT a measurement)**: fault elements 7,440 (bp1002) and 53,868
   (10 m BP8 wide), so about 15 k and 108 k slip unknowns (two components per
   fault node). Dense operator 15 k^2 x 8 B = 1.8 GB (bp1002), 108 k^2 x 8 B =
   93 GB (wide; ~6 GB per rank at 16 ranks, half that symmetric or in float32).
   Build cost is one volume solve per unknown: 108 k x ~3.6 s (a MUMPS solve on
   wide, 16 ranks) = ~108 h one rank-group, unless batched (`MatMatSolve`),
   whose per-right-hand-side throughput is the one number not yet measured.
   Per step: one matvec streaming the matrix, ~0.6 s at an assumed 160 GB/s
   against 7.18 s now, i.e. ~10x if the build is paid. bp1002 gains ~5x at
   most (0.03 s matvec against 0.15 s). Feasible in memory, open in build time;
   **Correction, 2026-11-14 (independent audit; `src/meshgen.f90:637`)**: "Fault
   elements (et=2)" are the volume hexes within 2*dy of the fault, not fault
   quads, so 7,440 and 53,868 are not fault sizes. Slip unknowns are two per
   fault node: wide has 10,201 split nodes (6,561 "fault nodes in Omega_f"),
   i.e. ~20.4 k (13.1 k) unknowns, bp1002 594 nodes, ~1.2 k. Re-derived (arithmetic,
   not measured): dense operator 3.3 GB on wide (not 93 GB), build at 0.231 s per
   right-hand side ~4,700 s (not 6.9 h), break-even ~650 steps (not 3,800). The
   15 k / 108 k / 93 GB / 6.9 h / 3,800-step figures in this paragraph and the
   next rest on the element count and are void. The 7.18 s/step baseline has no
   run behind it (measured wide MUMPS at 16 ranks: 6.9-7.0 s/step).
   **Measured 2026-11-14** (`runs/20261114_matmat/`, spike branch `spike-mm`, not
   merge-bound, binary 1.24.4 plus a timer; PETSc `MatMatSolve` on the MUMPS
   Cholesky factor, dense random right-hand sides, `-eq_spike_log -eq_matmat 32`,
   host load 15 after launch, indicative). Wide, 16 ranks: 1 column 4.41 s, 8
   columns 3.41 s (0.426 s each), 32 columns 7.40 s (**0.231 s each**); the
   1-column call is the first solve and includes warm-up. bp1002, 8 ranks: 0.0636
   s, 0.0127 s each (8), 0.0083 s each (32). So the build for wide is 108 k x
   0.231 s = ~25,000 s = ~6.9 h at 16 ranks (bp1002: 15 k x 0.0083 = ~2 min),
   not the ~108 h of the arithmetic above; sparse fault-only right-hand sides
   and more columns per call are untested and may lower it. Break-even against
   7.18 s/step with a ~0.6 s matvec (assumed, not measured): ~3,800 steps. The
   matvec, the dense memory (93 GB) and whether the operator is valid under the
   moving-load terms are still not measured.


   **Plain Krylov, subdomain-direct, exact substructuring (2026-11-14;
   `runs/20261114_krylov*`, spike branch `spike-mm` ddd36b2, not merge-bound,
   indicative: host load 13-21 during runs).** Owner lines: plain CG/GMRES; direct
   solves per subdomain under an outer iteration; factorize once. MEASURED
   (same-script re-run), not VERIFIED. K is symmetric to round-off (`-eq_check_sym`).
   - bp1002, 8 ranks: CG+GAMG with rigid-body near-null space is the best plain
     Krylov, 2.6-3.1x slower than MUMPS (loop 4.4-5.2 s against 1.7 s), 0.32 GB against 0.50 GB peak, setup 0.97 s
     against 3.23 s. Jacobi and block-Jacobi+ICC are slower still. CG breaks
     down only in the BDDC inexact variants (KSP -8), where GMRES with right
     preconditioning was used instead.
   - GAMG+near-null+previous-step guess, bp1002 11 steps (22 solves; "3 steps" was wrong): 10.2 iterations per
     solve (max 11), relative residual 9e-9, at 16 ranks (loop 2.46 s, setup
     0.54 s, peak RSS 200 MB per rank; unit confirmed: `rss.*` is GNU `time -f %M`, kB, and agrees with the in-code line, 478,760 kB against 470.5 MB, 2026-11-14) and 32 ranks (loop 1.33
     s, setup 0.34 s, 140 MB). Worst parity against exact at 16 and 32 ranks 1.9e-8
     (netCDF `disp` and `fault` fields, relative to the field maximum; 5e-11 was
     wrong), 2.5e-10 over the text files (`srfst_*`).
   - **Wide, 16 ranks, 3 steps:** exact MUMPS setup 337 s, loop 20.8 s (6.9
     s/step), peak RSS 12.1 GB per rank; GAMG CG setup 10.6 s, loop 97.4 s
     (32 s/step, 4.7x slower), 63 iterations per solve (max 67), 2.5 GB per rank
     (4.8x less), relative residual 9e-9; worst-case parity against exact over the 33 compared files of
     `result/cycle0` (per file max|a-b| / max|a|; log10 slip-rate column of the `fltst`
     files excluded, floor sentinel; 3 aseismic steps): text and `.dat` files
     <= 4.1e-15, `fltst` <= 6.7e-19, netCDF fields 6.6e-9 to 1.1e-7 (`fault.00001.nc`
     `shear_dip`, `disp.00001.nc` `disp`; the worst `fault` file is 1.75e-8, `fault.00003.nc` and `fault.r.nc`), i.e. 1e-7 against the gold gate's 1e-9, so
     GAMG CG at rtol 1e-8 would not pass the comparator either.
     Conclusion: the iterative route trades 4.7x time for 4.8x memory and a
     30x shorter setup; it does not beat MUMPS on time at 3.5 M equations.
   - Subdomain-direct (CG, block Jacobi / additive Schwarz, exact MUMPS blocks,
     bp1002 8 ranks): factorized once (`-log_view`: setup 1, apply per
     iteration); a single block pass leaves residual 3.6e-2 / 3.1e-1 / 7.1e-2
     (per variant); one-level variants need a coarse space (iteration counts grow
     with block count). Not measured: wide, and a slip-rate-change case (the
     11-step bp1002 runs are aseismic).
   - Inexact BDDC local solves (GMRES, BLR 1e-4, ICC, ILU, GAMG): none beats
     exact local solves; BLR 1e-4 15 iterations in 22 s, ICC/ILU 69 iterations in
     16-18 s; np32 fails (-8) and adaptive threshold errors at `bddc.c:1528`.
   - **CONDUCTOR 15, 2026-11-16 20:10 CST (autopilot; owner direction "keep proposing, keep exploring. 3 days budget. go", row 1 (g)). Budget read as wall clock 2026-11-16 16:20 to 2026-11-19 16:20 CST, bounded in practice by 100 tool calls per conductor; scope = the solver lines on this row; the 1e-9 comparator is the bar; proposals are written here before they run. Owner-held and not started: a merge-bound single-precision preconditioner (rule 1), `par.solver = 3` and the new source file, default ICNTL(14), everything under (h).**
    *Independent audit of #124-#127 figures (quantitative-claim auditor, 8 tool calls, read-only, 2026-11-16 20:09):* every ratio, memory figure, iteration count and file count recomputes from `runs/20261116_c14-*` (wide-alt 1.142 / 1.231, setup 0.536 / 0.426, 33 of 33 twice by `cmp_c11.py`; bp5 1.308, 120 of 120; wide-tight and 1e-12 rows; run order of the alternating batch is exa, spfa, exb, spfb by `runInfo.json` mtime). Corrected in the text above: the 6.9 s/step wide exact figure was unsourced (measured 6.06 at load 13, so the wide s2t break-even is 2,333 steps at 6.06, 2,049 at 6.9); the bp5 1.31x pair is sequential, not alternating; the 298-step solve-only break-even does not reproduce (293 / 389). Noted, not changed: wide-alt single slows 1.63x and exact 1.52x between the two load levels; bp5 `ex2` against `spf` is 2 of 120 (the same two files), only `ex` against `ex2` is 0 of 120; the s2t operator is exact for the fault, not for the six off-fault displacement files. `harvest.py` has no baseline name for `exa`/`exb`, so the wide-alt counts come from `cmp_c11.py` directly (re-run by the auditor, 33 of 33 twice). My re-run of the wide 1e-12 pair: `compared 33 fail 1` (`fltst_strk+000dp+000.dat`, 3 of 451 entries outside 2e-6), as the row states. No test pins any of these ratios (route to the test architect when a landing needs it).
    *Proposals, written before they run (all spike binary `spike-blr` 7d469dc, runtime options only, no code change, not merge-bound; each same-batch, alternating, one `heavy.lock` hold per run; host load recorded per run, so ratios are indicative):*
    1. **Single-precision factor at 32 and 64 ranks on wide** (`scratch/bench/c15/np.sh`, `runs/20261116_c15-np/`, 40 steps, rtol 1e-14, Fischer 2 / 10): 32 ranks exact / single pairs twice; 64 ranks single at default ICNTL(14) twice (does halved workspace lift the `-11` that hit 5 of 6 exact runs?), exact and single at ICNTL(14) = 100 twice; then 16 ranks single + BLR (ICNTL(35) = 1, CNTL(7) = 1e-8) against exact twice. Question: does rank scaling and the 64-rank failure change, and does BLR on the single-precision factor cut memory further without breaking 1e-9. Falsifier: any file failing 1e-9, or a `-11` at 64 ranks with single.
    2. **Fischer guess sweep** (`scratch/bench/c15/fsweep.sh`, `runs/20261116_c15-fsweep/`, bp1002, 8 ranks, 101 steps, single-precision MUMPS preconditioner, rtol 1e-14): no Fischer, model 1 sizes 2 / 4 / 10, model 2 sizes 4 / 10 / 20 / 40, exact control first, middle, last. Question: smallest guess size that holds iterations near 1 and the comparator at 0 of 25.
    3. **Slip-to-traction follow-up on `spike-s2t`** (6475482): an output-step solve for the six off-fault displacement files so all 25 bp1002 files compare, then a wide build with dense-operator memory and build time measured (replaces the arithmetic break-even). Dispatch to a specialist after batch 1 frees the host.
    4. Hand-built 3-step version stays last (owner order on this row).
    *Conductor 15 hand-off, 2026-11-16 20:40 CST (stopped after a context summary, 22 tool calls; times from `date`, state from git, PRs and `ps` only; a fresh conductor is requested).* Landed: #127 (69a9a21), #128 (cb8f879, audit corrections and proposals 1-4 above). CORRECTION by conductor 16, 2026-11-16 20:41 CST: the batch-A statement written here by conductor 15 (running) was false at merge; batch A was killed at 20:40 when conductor 15 stopped (it was a child of her session). Completed: `runs/20261116_c15-np/` e32a, e32b, s32a (see `matrix.out`; host load 38-74, only alternating pairs count). Relaunched DETACHED by conductor 16 at 20:41 CST: `scratch/bench/c15/driver.sh` PID 3479524 (ppid 1) running the remainder of `np.sh` (s32b, 64-rank, BLR 16) then `fsweep.sh` (batch B, `runs/20261116_c15-fsweep/`); `DONE` file per directory on finish; the scripts now live in the main `scratch/bench/c15/`. Budget read by conductor 16: 2026-11-16 16:20 to 2026-11-19 16:20 CST. Next step: when `DONE` exists in each directory, harvest with `cmp_c11.py` (baseline names `e32a`, `e64ia`, ... differ from `harvest.py`'s `_ex`), write the tables on this row, check the 64-rank default-ICNTL(14) runs for `-11` in `log/cycle0.log`. Proposal 3 branch `spike-s2t-2` 79c8fa6 (spike, not for merge; worktree `.claude/worktrees/agent-a1448e25e7231dcf8`; porting-specialist report, unaudited): 10 insertions in `src/solveTimeLoopPETScDD.f90`; `compared 25 fail 0` at 1e-9 on bp1002 8 ranks 101 steps (`runs/20261116_c15-s2t/*_v2s2t`, `*_v2ex`); but the stations record every step, so the full solve runs every step and the loop is 9.67 s against exact 16.41 s (`EQ_WALL`), not the 3.26 s of the 19-of-25 version; the recovery (station rows in the dense operator) and the wide build measurement are not done; the report also found `ddS2tBuild` leaving a nonzero `uloc` (fixed in that commit, step-1 station velocity). Re-check the comparator line and both `runInfo.json` before quoting any of it. Conductor 16, 2026-11-16: independent read-only audit of 79c8fa6 (code auditor): comparator rerun `compared 25 fail 0 rtol 1e-09` is real, no fallback; the 9.67 s vs 16.41 s is one solve per step against two (`allocated(dout)` forces a full solve each step), build 40.2 s outside `EQ_WALL`. Follow-up `spike-s2t-3` 4f513b9 (porting specialist; spike, not for merge; worktree `.claude/worktrees/agent-ac1e90238e672c9bb`; UNAUDITED, audit dispatched): station rows added to the dense operator, version 1.24.6; reported comparator `compared 25 fail 0 rtol 1e-09`, 2 KSP solves (steps 1 and 101) against 202, `EQ_WALL` loop 5.66 s vs 13.07 s exact (back to back, load 67-89, indicative), build 49.0 s outside the loop figure, in-run operator-vs-solve worst relative difference about 2.5e-15 traction, 5e-16 displacement; non-station free-node `cons` stale between full steps (reported, not checked). Next: audit verdict, then the wide (bp8) build measurement (dense-operator memory and build time). AUDIT of 4f513b9 (code auditor, read-only, 2026-11-16): comparator rerun `compared 25 fail 0 rtol 1e-09` against both the 1.24.5 and 1.24.6 exact runs, largest column-scaled difference 2.9e-13: the pass is real. BLOCKER F1 (`solveTimeLoopPETScDD.f90:887-889`, `:1057-1068`): a stop on a non-output step writes `disp`/`disp.r.nc`/`fault.r.nc` from stale free-node values (the gate never reaches it: both runs end at step 101, a full step); fix in `spike-s2t-4` 6449009 (`.or. stoptag == 1`, version 1.24.7). MAJOR: the 5.66 s loop figure excludes the 49.0 s build, so 101 steps cost about 58 s against about 16 s exact (break-even about 670 steps); the in-run check runs only at steps 1 and 101 and checks column assembly, not time stepping; suspected free-node `consv` zeroed on skipped steps (`:1030-1036`, no visible effect, fault pairs likely constrained). Gate gap: no test stops on a non-output step. F1 retest in `runs/20261116_s2t4-f1/` is VACUOUS (`par.mode = 2`, `exit_slip_rate = 1.02e-9` stopped at step 1, `EQ_WALL` steps = 1; comparator `compared 21 fail 0` means nothing for F1). Wide build at 32 ranks (`runs/20261116_s2t4-wide/`, the porting specialist's worktree): `rc=124` at the 7000 s runcase timeout with no `EQ_S2T built` line and no progress print, so the build takes more than 1.9 h at 32 ranks against 49 s for bp1002 (3564 columns), and the wide dense operator is unmeasured; the e32a baseline is 683 s wall, kspsolve 371.6 s over 40 steps. Next (dispatched, spike-s2t-5): a sensitive F1 retest and a per-batch progress line with a 12-batch wide probe to extrapolate build time and operator bytes per rank. WIDE PROBE, 2026-11-17 (conductor 16; binary 1.24.8 = 6449009 + a per-batch `EQ_S2T_PROG` line, uncommitted in the worktree `.claude/worktrees/agent-a63de7651de39cf07`, `runs/20261116_s2t5-wide/`; host load 90-100, indicative): the build is killed by the 2400 s timeout (`rc=124`) after 391 of 1913 batches; `ncol` = 61206, 32 columns per batch, 32 ranks (rank 0 owns no fault rows, `nr` = 0); 2718.8 s elapsed at batch 391, 3.3 s per batch over the last three, so the build is about 2.1 h at 32 ranks (about 6.9 s per batch averaged, 3.7 h if that rate held: the range is the load). Dense operator, ESTIMATE not measured: 6 x 6561 fault rows x 61206 columns x 8 B = about 19 GB over all ranks, against e32a's 181 GB summed peak RSS (+10%); the measured peak RSS is owed. Loop saving: e32a is 385 s over 40 steps, 9.6 s per step, so break-even is about 800 steps. PROPOSAL, written before running: a full wide s2t run at 32 ranks, 40 steps, `-eq_s2t_build`, to measure the build, peak RSS and the `compared N fail 0 rtol 1e-09` line against e32a; cost one 2.5-3 h slot on the heavy lock (`runs/20261116_s2t5-widefull/`, queued behind batch A, `timeout 21600`); the F1 stop-step retest is still open (mode-2 slip rate 3e-2 at step 1 and 3e-1 at step 21 means a stop at steps 40-60 may be unreachable on bp1002). CORRECTION 2026-11-17 02:00 CST (conductor 16): the probe was not killed by its 2400 s timeout (that killed only the shell; the MPI job kept the heavy lock) but ran on until `runcase.sh`'s own 7000 s timeout; the log ends at batch 986 of 1913 at 6785 s (`runs/20261116_s2t5-wide/`, the porting specialist's worktree; avg 6.9 s per batch, 5.4 s early, 11.5 s over batches 300-600, 4.5 s over 600-900; host load 90-100). So the build is about 3.6 h at 32 ranks (13,200 s at the run average), not 2.1 h; the 2.1 h figure above rested on a 3-batch rate and is withdrawn. No `EQ_S2T built` line yet, so no comparator, RSS or operator-size figure. The proposed full wide run is queued DETACHED (`scratch/c17/go_wide_long.sh` in that worktree, PID 3057725, ppid 1): it waits for the batch-A driver (3479524) and the requeued stop-step bisect (2258661; its first copy timed out waiting for the lock, 7200 s, and ran nothing) to exit, then runs `runs/20261117_s2t5-widelong/` with a 12 h limit (`runcase_long.sh`, 36000 s inside). BATCH A HARVEST, 2026-11-17 02:50 CST (conductor 16; `runs/20261116_c15-np/`, `DONE` present, `scratch/bench/c15/cmp_all.sh` re-prints the comparator lines; wide bp8, 40 steps, `EQ_WALL` loop s / kspsolve s / max rank RSS GB; host load 40-100, loops contaminated, same-config pairs differ up to 2x so only memory and the comparator count): 32 ranks: e32a 385.0/371.6/6.81; e32b INVALID (killed with conductor 15, log ends at `EQ_TOL`, no `result/`); s32a 365.7/357.8/3.58; s32b 713.2/701.3/3.65 (2x its twin: load); comparator vs e32a: s32a `compared 33 fail 0 rtol 1e-09`, s32b `compared 33 fail 0 rtol 1e-09`; memory 0.53x exact. 64 ranks: e64ia 419.5/407.2/4.56, e64ib 384.3/372.6/4.59 (exact vs exact: `compared 33 fail 0`); s64ia (ICNTL(14)=100) 1610/1590/2.47, comparator `fail 0`; s64ib (ICNTL(14)=100) 529.0/519.9/2.44 and s64db (default ICNTL(14)) 487.8/478.4/2.23: BOTH FAIL the comparator, 1 of 451 entries of `fltst_strk+000dp+000.dat` outside rtol 2e-6 (row 38 column 5, -29.9702 vs -30 and -29.9583 vs -30, against e64ia/e64ib); s64da (default ICNTL(14)) ABORTED (`rc=1`, `run.log` shows the prterun abort, no `-11` or `ICNTL` string in `run.log`, so the cause is not identified: the same options as s64db, which completed). So the single-precision preconditioner passes 4 of 6 wide runs at 1e-9 and fails the comparator in 2 of 3 completed 64-rank runs: not a bit-reliable candidate at 64 ranks, and no tolerance is bumped. 16 ranks, single-precision plus BLR (`-mat_mumps_icntl_35 1 -mat_mumps_cntl_7 1e-8`): e16a 175.0/168.4/11.90, b16a 120.8/115.5/5.28; e16b 178.4/170.1/11.97, b16b 140.1/134.7/5.35; comparator `compared 33 fail 0 rtol 1e-09` for both pairs; memory 0.44x exact, loop 0.69x and 0.79x (load-contaminated; MEASURED, not VERIFIED: no independent oracle). Stop-step bisect: its first requeue also ran nothing (variables not exported into the `bash -c`; renamed `BIS_DONE.empty_unexported_vars_20261117`); a fixed chain `scratch/c17/go_chain.sh` (PID 3133306, ppid 1; in `.claude/worktrees/agent-a63de7651de39cf07`) runs the bisect after the batch-B driver exits, then the long wide s2t run (supersedes the PID 3057725 waiter, stopped). Batch B (Fischer sweep) finished at 02:38, see below. BATCH B HARVEST AND F1 RETEST, 2026-11-17 (conductor 16; `scratch/bench/c15/cmp_fs.sh` re-prints the sweep): Fischer sweep, bp1002 8 ranks 101 steps, single-precision MUMPS PC, rtol 1e-14, `runs/20261116_c15-fsweep/` (`DONE`; host load 40-100): ALL 11 runs `compared 25 fail 0 rtol 1e-09` against ex1. Loop s / kspsolve s: exact ex1 14.04/12.42, ex2 11.71/10.40, ex3 11.72/10.38 (exact-vs-exact spread about 20%); single-precision without Fischer 29.07/27.75 (2.2x exact); Fischer model 1 size 2/4/10: 14.78/13.38, 14.31/13.14, 13.78/12.66; model 2 size 4/10/20/40: 15.67/14.23, 14.38/13.23, 14.85/13.61, 14.04/12.90. Reading: Fischer is what makes the single-precision PC viable on bp1002 (about 2x over no guess); model and size change the loop by less than the exact-vs-exact spread; no setting beats exact; the iteration-count column of `EQ_KSP` was not read, time only. F1 stop-step retest (bisect `runs/20261116_s2t5/` in the specialist worktree `.claude/worktrees/agent-a63de7651de39cf07`, mode 2 with `exit_slip_rate` 4e-2/6e-2/1e-1/2e-1 stops at step 2/2/2/11; 2e-1 stops at step 11, off an output step): s2t at 4f513b9 (1.24.6, built in `.claude/worktrees/agent-ac1e90238e672c9bb`) gives `disp.00011.nc`/`disp.r.nc` differing from the exact run in 163584 of 176607 entries, max 1.353e-02 against field scale 3.074e-02 (rel 4.402e-01), and `cmp_c11.py` reports the two files failing at 1e-9: F1 CONFIRMED as a wrong-output bug; s2t with the F1 fix (1.24.8, `spike-s2t-5` working tree, uncommitted) gives `compared 25 fail 0 rtol 1e-09` and 0 of 176607 differing entries in `disp.00011.nc` and `disp.r.nc` (nodal diff by `scratch/c17/nodal_diff.py`, which loads the netCDF values; `cmp_c11.py` does compare the `.nc` files). F1 is closed on the spike; the fix is a 1-line condition and would need the gate test (stop on a non-output step, `exit_slip_rate` 2e-1 on bp1002, 101 steps) if the operator ever becomes merge-bound (owner decision).
  - **CONDUCTOR 17, 2026-11-17 05:35 CST (autopilot; same owner direction as conductor 15, "keep proposing, keep exploring. 3 days budget. go"). Budget read as wall clock 2026-11-16 16:20 to 2026-11-19 16:20 CST, 100 tool calls per conductor; scope = the solver lines on this row; the 1e-9 comparator is the bar; proposals are written here before they run; owner-held and not started: merge-bound single-precision preconditioner, `par.solver = 3` and its new source file, default ICNTL(14), everything under (h).**
    *Wide slip-to-traction long run ABORTED after the build (carried from conductor 16, who left it off the board; log lines re-read by conductor 17, MEASURED, spike `spike-s2t-5` 437a372, binary 1.24.8, not for merge; `.claude/worktrees/agent-a63de7651de39cf07/runs/20261117_s2t5-widelong/`).* 32 ranks, 40 steps, `bp8.qdc.gs.10` wide: the operator build finished (`EQ_S2T built sec ncol nbat 9.78079E+03 61206 1913` in `log/cycle0.log`; 61,206 columns, 1913 batches of 32; dense S is 61,206^2 x 8 B = 30.0 GB over all ranks), then step 1 aborted rc=1 at `solveTimeLoopPETScDD.f90:1567` (`ddS2tApply`): `EQ_S2T: no far-field constrained dof with a prescribed velocity`; `rc.txt` wall 9978 s, host load 28-39. Cause (read from code): `ddS2tW` returns `-far_load_rate` / `far_norm_load_vel` for the far-field codes, the wide case has `par.far_vel_load = 0.0` and `par.far_norm_load_vel = 0.0` (BP8: no tectonic loading, slip driven by injection), so `wv` is 0 at every dof, `amin > amax` stays at its +/-huge initial values, and the check aborts instead of taking alpha = 0. No comparator, operator-size or RSS figure exists for this run: the per-rank `rss.*` files are empty (0 bytes), because `MPI_ABORT` kills `/usr/bin/time` before it writes, so the RSS wrapper records nothing on any aborted run. Third wide build lost (the earlier two: a shell-only timeout, an inner timeout in the run script).
    *Proposal (written before running; conductor 17).* (1) Spike fix A in `ddS2tApply`: if no far-field dof has a prescribed velocity and `max(abs(far_load_rate), abs(far_norm_load_vel)) == 0`, set `amin = amax = 0` (alpha = 0, the `s2tC` term drops out); the proportionality check keeps its second clause (`zmax`, any non-zero far-field displacement outside the velocity pattern still aborts, with `scale = 0` so any non-zero value trips it). With non-zero loading and no matching dof the abort stays. (2) Spike change B, so a later failure never costs the build again: `-eq_s2t_dump <prefix>` writes each rank's `s2tS`, `s2tC`, `s2tSu`, `s2tCu` (stream, with a header of nprocs, rank, nr, ncol, nst, numnp) after the build; `-eq_s2t_load <prefix>` reads them back in place of the build loop and aborts on any header mismatch (no silent fallback to a rebuild). The factorization is still done each run (331-344 s at 16 ranks); only the 2.7 h build is skipped. (3) Proof on a SMALL case before any wide rerun: `bp8.qdc.gs.10` with `par.dx` 50 m (the minDc comment says 50 m is the measured-free resolution), 8 ranks, 40 steps, zero far-field loading as in the wide case: run (a) exact path, (b) `-eq_s2t_build -eq_s2t_dump`, (c) `-eq_s2t_build -eq_s2t_load` on (b)'s files, all on the same new binary; pass = (b) and (c) rc 0 with the `EQ_S2T built` line, (b) and (c) 33 of 33 (or the file count) against (a) at 1e-9 by `cmp_c11.py` (the off-fault displacement files are exact only where the previous round fixed them, see the `spike-s2t` paragraph; failures there are reported by file), (c) setup shorter than (b). (4) Timeout layers of the wide launch (`go_wide_long.sh`, `runcase_long.sh`): `flock -w 3600` (waiting for the lock only), `timeout 43200` outer, `timeout 36000` inner, no hidden third layer; both `timeout` calls run without `--foreground`, so they signal the whole process group, and the abort path does not leave a rank behind (checked: no `eqquasi` process on the host at 05:28). RSS: the `/usr/bin/time` wrapper records nothing on an abort, so the wide rerun's launch script adds a sampler (every 60 s, max and sum of the ranks' `VmHWM` from `/proc`), started and killed by the script itself. (5) Only then the wide rerun with dump enabled (about 2.7 h on the heavy lock).
    *Item 4, the quiet window (host load 7.7 at 05:28):* `scratch/bench/c17/go.sh` (PID 3484798, ppid 1, started 05:30) holds the heavy lock for clean alternating wide pairs at 16 ranks then 32 ranks, 40 steps, order e s b b s e (e = exact, s = single-precision + Fischer 2/10, b = single-precision + BLR 1e-8 + Fischer 2/10, rtol 1e-14), `runs/20261117_c17-timing/` (`order.txt` has start time and load per run, `DONE_16`, `DONE_32` on finish). Results go on this row after harvest.
    *Cleanup:* `c16-board` worktree and local `board-c16-1`..`-7` removed (PRs #130-#136 merged; no `board-c16-*` branch on the remote).
    *Owed items from conductor 16, answered from the logs and files by conductor 17 (MEASURED / read from code; `runs/20261116_c15-np/`, `runs/20261117_...` none new).* (1) **`s64da` abort (64 ranks, single-precision, default workspace):** it IS the `-11`: `run.log:44` and `log/cycle0.log` read `Linear solve did not converge due to DIVERGED_PC_FAILED iterations 0` / `PC failed due to FACTOR_OUTMEMORY` / `KSPConvergedReason = -11 at step 1 iiTag 0`, rc=1, wall 200 s (conductor 16's "no `-11` in its log" was a grep miss). It is the same MUMPS workspace failure as the row's 64-rank cure section; `s64db` (same options) passed, and both `-mat_mumps_icntl_14 100` runs (`s64ia`, `s64ib`) passed, so it is intermittent at the default and cured by the workspace option as before. (2) **The one failing `fltst_strk+000dp+000.dat` entry at 64 ranks:** `s64ib` against `e64ib`: `slip_rate_3` (the log10 column) row 38 is -30.0 in the exact run (the floor) and -29.9702 in the single-precision run; that is the only entry over 2e-6 in that file. The out-of-plane columns (`slip_3` 1e-31 to 1e-28, `shear_stress_3` 1e-21 to 1e-20) are round-off level in every run and differ between two EXACT runs (`e64ia` against `e64ib`: 40 of 41 rows over 2e-6 in each), so the miss is a noise-level component crossing the clamp at -30, not a precision defect of the solve; the 32-rank pairs have no log10-column miss. Not a gate-tier statement: the comparator treats the log10 column at its own rtol with no floor. (3) **`EQ_KSP` columns** (`solveTimeLoopPETScDD.f90:906`): step, iiTag, KSP iterations, converged reason (2 = CONVERGED_RTOL), solve wall s, norm b, norm x, true residual norm of b - K x. `scratch/bench/c13/harvest.py` reads field 4 (iterations; its figures stand); `scratch/bench/c15/cmp_fs.sh` sums fields 5 and 6, which are the REASON (2 per solve) and the wall time, so its `sum_col5` is not an iteration count (the board has no `sum_col5` text; whether the #136 sweep table used it was not checked beyond that grep). (4) **Independent check of single-precision + BLR 1e-8 + Fischer at 16 ranks** (`b16a`, `b16b` against `e16a`, `e16b`, wide, 40 steps; loads 27-77, indicative): peak RSS largest rank 5.28 / 5.35 GB against 11.90 / 11.97 (0.44x, 0.45x), summed 78.4 / 77.0 against 172.9 / 175.6 GB (0.45x, 0.44x), setup (`factorization_seconds`) 89.7 / 88.4 against 307.3 / 308.2 s (0.29x), loop 120.7 / 140.0 against 174.9 / 177.8 s (0.69x, 0.79x; not a clean ratio, see the timing batch). Independent oracle (own `netCDF4` read, not `cmp_c11.py`; max over every float variable of max abs difference over the exact run's max abs): `e16b` against `b16b` 1.4e-11, `e16a` against `e16b` 3.2e-11 (the exact-against-exact floor); `e16a` against `b16a` 1.7e-9, all of it in `disp.00001.nc` (field max 2.5e-10 m, worst entry 4.3e-19 m absolute), everything else 3.2e-11 or less. `cmp_c11.py` passes that same pair at 1e-9 and at 1e-10 (33 of 33), so its scaling is not max-normalised; the two measures disagree on the step-1 file. Provenance flag: the final `disp.r.nc` max-difference value 3.1738508e-11 is shared by `e16a` against `e16b` and `e16a` against `b16a` because `e16b`, `b16a`, `b16b` hold the same entry bit for bit (-6.207235420108148e-11) and `e16a` is the odd one out (-6.207236113997538e-11); checked entry by entry, not a wrong-file read. Not a VERIFIED row: same-script, same host, no external oracle.
    *Small-case proof DONE, 2026-11-17 06:10 CST (MEASURED, spike `spike-s2t-6` af1c7aa, 1.24.9, not for merge; `.claude/worktrees/agent-a5856fe88ede14a44/runs/20261117_c17-small/`; `bp8.qdc.gs.10`, dx 50 m, 8 ranks, 40 steps, zero far-field loading, solver 3):* (a) exact, (b) `-eq_s2t_build -eq_s2t_dump`, (c) `-eq_s2t_build -eq_s2t_load` all rc 0; (b) and (c) 33 of 33 files against (a) at 1e-9 (`cmp_c11.py`); `EQ_S2T built` 6.569 s for 2,646 columns (83 batches) against 0.0093 s on load. Fix A therefore passes the case that aborted the wide run (the same zero-loading condition), and the dump/load round trip reproduces the exact result. Not shown: that the dump survives 32 ranks at 61,206 columns (30 GB); a header mismatch abort was not triggered by any test (the load path aborts by design, untested). The test case is small enough that the heavy lock was free for it between batches.
    *Wide slip-to-traction rerun QUEUED (proposal step 5):* `scratch/bench/c17/go_wide6.sh` (PID 3576576, ppid 1) waits on the heavy lock behind the 32-rank timing batch, then runs spike-s2t-6 at 32 ranks, 40 steps, wide, `-eq_s2t_dump` into `runs/20261117_c17-widelong/op.*`, with a 60 s `ps` RSS sampler (`rss_samples.txt`: time, ranks, max kB, sum kB) and `DONE` on finish; layers `flock -w 14400`, `timeout 43200`, inner `timeout 36000`. Expected about 2.7 h of build + loop.
    *Timing pairs at 16 ranks, wide, 40 steps (MEASURED, `runs/20261117_c17-timing/`, order e s b b s e, load before 5.7-23.0 at the first run then 20-23 with about 7 foreign processes; all 6 pass 33 of 33 at 1e-9 against `e1_16`):* setup s / loop s / peak GB largest rank / summed GB / KSP iterations per solve: e1 301.6 / 174.7 / 11.93 / 175.2 / 1.00; s2 (single + Fischer 2/10, rtol 1e-14) 180.4 / 237.5 / 6.27 / 92.8 / 1.66; b3 (single + BLR 1e-8 + Fischer) 90.9 / 140.0 / 5.34 / 78.8 / 1.66; b4 89.5 / 109.3 / 5.47 / 78.2 / 1.65; s5 198.3 / 303.1 / 6.31 / 95.5 / 1.66; e6 325.2 / 166.7 / 11.98 / 175.1 / 1.00. Memory and setup are stable across repeats (BLR 0.45x peak, 0.29x setup; single + Fischer 0.52x peak, 0.57-0.66x setup). The loop is NOT: identical variants differ by 28 % at flat load (b 140.0 against 109.3 s; s 237.5 against 303.1 s), so single + Fischer is 1.4-1.8x the exact loop and BLR 0.63-0.84x of it, and the earlier 1.14-1.23x for single + Fischer is not reproduced; the spread was not explained (not tested: core placement, memory-bandwidth neighbours). 32-rank pairs running (`DONE_32` on finish).
    *Timing pairs at 32 ranks, wide, 40 steps (MEASURED, `runs/20261117_c17-timing/`, same script, order e s b b s e, 06:10-06:35 CST, load before 19 then 38 with about 6 foreign processes beside our 32 ranks; all 6 pass 33 of 33 at 1e-9 against `e1_32`):* setup s / loop s (s per step) / peak GB largest rank / summed GB / iterations per solve: e1 191.5 / 131.0 (3.28) / 6.89 / 186.3 / 1.00; s2 109.9 / 167.8 (4.20) / 3.65 / 100.3 / 1.66; b3 68.4 / 74.4 (1.86) / 3.02 / 83.5 / 1.65; b4 70.1 / 80.1 (2.00) / 2.95 / 82.6 / 1.66; s5 110.1 / 149.4 (3.74) / 3.65 / 100.8 / 1.66; e6 181.7 / 139.3 (3.48) / 6.73 / 186.3 / 1.00. Here the repeats agree (loop within 8 % for s, 8 % for b, 6 % for e), unlike 16 ranks. Against the mean of the two exact runs (loop 135.2 s, setup 186.6 s, peak 6.81 GB, summed 186.3 GB): single + BLR + Fischer loop 0.57x (0.55-0.59x), setup 0.37x, peak 0.44x, summed 0.45x; single + Fischer alone loop 1.17x (1.07-1.28x), setup 0.59x, peak 0.54x, summed 0.54x. Reading: at 32 ranks, 40 aseismic steps (1.66 iterations per solve; an event phase with more iterations is not covered), single-precision + BLR 1e-8 + Fischer passes the 1e-9 comparator in both runs and is about 1.7x faster per step than exact with 0.44x the per-rank memory; the row's target (wide <= 5 s/step at 32 ranks) is met by exact itself in these runs (3.3-3.5 s/step), so the earlier 7.1 s/step exact figure at 32 ranks is a load-biased or event-phase figure, not reproduced; this is MEASURED, same script, same host, not VERIFIED (no external oracle). The 16-rank row above stays as measured (the 28 % spread there was not explained). The wide slip-to-traction rerun started at the end of this batch (`runs/20261117_c17-widelong/`).
    *Wide slip-to-traction run COMPLETED, 2026-11-17 06:42-08:59 CST (MEASURED, spike `spike-s2t-6` af1c7aa, 1.24.9, not for merge; `runs/20261117_c17-widelong/`; 32 ranks, 40 steps, rc 0, wall 8567 s, load 35-37).* Fix A works at scale: no abort. Operator build 8282 s (`EQ_S2T built` 8.28193E+03, 61,206 columns, 1913 batches), dump 28 GB on disk (`op.*`; only 9 of 32 ranks own fault rows: 8 files of 1.6 GB, 1 of 3.0 GB, the other 23 files empty-sized). `EQ_WALL`: setup 196.9 s, loop 83.5 s (2.08 s/step), kspsolve 4.6 s; `runInfo.json` time loop 83.4 s, factorization 190.2 s. Memory (largest rank / summed): `rss.*` files 9.99 GB / 216.4 GB, the 60 s sampler (`rss_samples.txt`, 142 samples) 9.98 GB / 215.7 GB, against exact 6.73-6.89 / 186.3 (1.47x, 1.16x). **Comparator: 32 of 33 pass, 1 fails against both exact runs (`e1_32`, `e6_32`):** `fltst_strk+000dp+000.dat`, 2 of 451 entries over 2e-6, worst row 40 column 5 (`slip_rate_3`, log10): -29.82838 against -30, the same out-of-plane noise column / floor clamp as the 64-rank single-precision miss above; the six off-fault `disp` files pass. Under the 1e-9 bar this is a failure, reported as such. **Load test at scale** (`-eq_s2t_load`, same 32 ranks, 281 s wall, `runs/20261117_c17-widelong/..._s2tload`): rc 0, `EQ_S2T built sec 2.37770E+00 ... nbat 0` (28 GB read in 2.4 s; the files were written 10 minutes earlier, so likely page cache, not a cold read), 33 of 33 against the build run at 1e-9 (same single miss against exact), `EQ_WALL` setup 185.3 s, loop 89.3 s; so the dump/load round trip works at 61,206 columns, and a later failure no longer costs the 2.3 h build. **Decomposition from `EQ_WALL` (kspsolve column, same logs):** exact loop 131.1 / 139.5 s of which kspsolve 126.1 / 134.0 s (96 %, non-solve 0.13 s/step); single + BLR + Fischer 74.6 / 80.3 s of which 70.8 / 76.4; so the solve IS the loop for those, and the slip-to-traction loop (83.5 s, solve 4.6 s) spends 78.9 s, 1.97 s per step, in the operator application and the friction/pressure work it does not share with exact (0.13 s/step there): the operator application is therefore the cost, about 15x the exact path's non-solve time. Cause NOT measured (candidates: the dense row block of the 9 owning ranks, up to 3.0 GB streamed per solve with two solves per step, Fortran `matmul` not BLAS, the `MPI_Allgatherv` of 61,206 values); not tested. Break-even against exact: 8282 s / (3.38 - 2.08 s) about 6,400 steps; against single + BLR + Fischer (1.93 s/step mean) none at the measured apply cost. **Verdict, as measured:** negative on wide as built (1 of 33 files fail, 1.47x peak memory, no gain over single + BLR + Fischer); not closed, because the apply cost is unmeasured and the solve share would drop from about 70 s to 4.6 s per 40 steps if the apply were cheap.
    *Proposal (written before running; conductor 17): time the apply.* Spike `spike-s2t-7` (from af1c7aa): MPI_Wtime accumulators in `ddS2tApply` around (i) the `MPI_Allgatherv`, (ii) the `matmul(s2tS, s2tGall)` (and the station `matmul`), (iii) the rest of the apply, printed once at exit as `EQ_S2T_APPLY allgatherv matmul other max-over-ranks sum-over-ranks`, plus `EQ_S2T_APPLY_CALLS`; no other change. Run: the wide load case above (`-eq_s2t_load`, 281 s, 32 ranks, 40 steps, heavy lock), compare 33 of 33 to the build run unchanged. Decision: if matmul on the 9 owning ranks is over 60 % of the 1.97 s/step, the next spike replaces it with a BLAS `dgemv` on a row-balanced layout (rows redistributed over all ranks); if the Allgatherv dominates, a segmented gather. Pass bar unchanged: 1e-9 comparator, the log10 floor miss reported by file.
  - **CONDUCTOR 18, 2026-11-17 09:25 CST (autopilot; same owner direction, "keep proposing, keep exploring. 3 days budget. go"). Budget read as wall clock 2026-11-16 16:20 to 2026-11-19 16:20 CST, 100 tool calls per conductor; scope = the solver lines on this row; proposals are written here before they run; the 1e-9 comparator is the bar. Owner-held and not started: merge-bound single-precision (+ BLR) preconditioner, `par.solver = 3` and its new source file, default ICNTL(14), everything under (h).**
    *Apply timers on the wide load run, MEASURED 2026-11-17 09:06-09:11 CST (spike `spike-s2t-7` 5b6f407, 1.24.10, not for merge; `runs/20261117_c17-widetimers/`; 32 ranks, 40 steps, `-eq_s2t_load`; rc 0; `cmp_c11.py` against the build run `runs/20261117_c17-widelong/..._s2t`: `compared 33 fail 0 rtol 1e-09`).* `EQ_S2T_APPLY` (80 calls, max over ranks / sum over ranks, s): Allgatherv 0.0754 / 2.108; `matmul` 72.18 / 616.7; other 0.718 / 12.60; `EQ_WALL` loop 83.5 s, setup 188.7 s, kspsolve 5.15 s. So the dense `matmul` on the owning ranks is 72.2 of 83.5 s (86 %, above the 60 % bar), the gather is 0.09 %: it is 0.90 s per call for up to 6,936 rows x 61,206 x 8 B = 3.4 GB, about 3.8 GB/s on one core. The sum is 8.5x the max, so the work sits on about 9 ranks (the 9 non-empty `op.*` files); spread over 32 ranks the same matmul would be about 19 s. The `EQ_S2T_APPLY_ROWS` line reads `0 6936 16` (min, max rows, count of ranks flagged on); 16 against the 9 files was not reconciled. Conductor 17's decision rule therefore selects the dgemv + row-balanced layout.
    *Item (a) of the suggested order, "where the 2 s/step floor comes from", is answered from existing logs, no run:* for exact and for single + BLR + Fischer the non-solve time is 0.13 s/step (96 % of the loop is `kspsolve`, c17 decomposition above), so the floor of those options IS the linear solve (1.77 s/step for single + BLR + Fischer at 32 ranks); the 2 s/step of the slip-to-traction operator is the apply (above), a different floor. No per-phase timer run is queued for it.
    *Proposals, written before they run (conductor 18), in rank order:* **1. Batch B** (`scratch/bench/c18_batchB.sh`, `runs/20261117_c18-batchB/`, binary `spike-blr` 7d469dc, runtime options only, no code change, not merge-bound; each run one `heavy.lock` hold, `DONE` on finish; order in `order.txt` with start time and load): single-precision MUMPS + BLR + Fischer 2/10 at rtol 1e-14 beyond 40 aseismic steps. (B1) bp5 event run, 8 ranks, 5000 steps (the 4,483-step event case where single-precision alone needed rtol 1e-14), order e b b e (e exact, b single + BLR 1e-8 + Fischer). (B3) BLR tolerance sweep, wide, 32 ranks, 40 steps: b at CNTL(7) 1e-8 (twice, first and last), exact once, 1e-6, 1e-4. (B2) wide at 64 ranks, 40 steps: exact at ICNTL(14) = 100 twice, b at the default ICNTL(14) twice, b at 100 once. Questions: does b hold 1e-9 through events (iterations per solve, any file out); where does the BLR tolerance stop paying (loop, memory, iterations); does b survive the 64-rank workspace `-11` at the default. Falsifier: any file over 1e-9 outside the known `fltst_strk+000dp+000.dat` log10 floor column (reported by file whatever its cause), a `-11` with b, or b slower than the same-batch exact. Same-batch controls only; host load recorded, so ratios are indicative. **2. Slip-to-traction apply spike** (`spike-s2t-8` from 5b6f407, dispatched to the porting specialist; spike, not for merge): replace the `matmul` calls in `ddS2tApply` by BLAS `dgemv` (conda OpenBLAS, one thread per rank), then redistribute the loaded rows over all ranks so each owns about 1,913 rows (an MPI row exchange at load; the dump layout stays), keeping the `EQ_S2T_APPLY` timers; pass = the wide load run (about 5 min) at 33 of 33 against the build run and a `matmul` max below 25 s. Stated limit: this cuts the 1.97 s/step apply, not the 8,282 s build, so the break-even against exact (about 6,400 steps) moves only to about 4,000 steps if the apply reaches 0.5 s/step; it is worth running only because the spike is cheap. **3.** Further slip-to-traction spikes (build time itself) only after 1 and 2 are read.
    *Independent audit of the #139-#141 figures DONE (quantitative-claim auditor, 18 tool calls, read-only, 2026-11-17 09:20):* 26 of 29 claims recompute from the run directories (timing pairs at 16 and 32 ranks, widelong build run, load round trip, apply timers; `cmp_c11.py` re-run for every variant, `compared 33 fail 0`, and `compared 33 fail 1` for the slip-to-traction run against both exact runs). Corrections: (1) the 32-rank single + Fischer repeat spread is 12.3 % (167.8 against 149.4 s), not "within 8 %"; (2) the widelong 60 s sampler peak is 10.01 GB (max of the max column over 142 samples), not 9.98; (3) "single + Fischer loop 1.07-1.28x" is against single exact runs, against the mean of the two exact runs it is 1.105-1.242 (mean 1.17x stands); (4) the 16-rank `e1_16` pass is a self-comparison, so five of the six 16-rank passes are evidence; (5) "1.77 s/step for single + BLR + Fischer" is b3 only (b4 1.91, mean 1.84). Not sourced: the 2.7 h estimate and "likely page cache" (inference). No test pins any of these ratios (route to the test architect when a landing needs it).
    *Apply spike DONE, 2026-11-17 09:37 CST (MEASURED, spike `spike-s2t-8` c5e0dc6, 1.24.11, not for merge; `.claude/worktrees/agent-ab350cc87f32099db`; porting specialist's report, my re-run of the wide gate; `runs/20261117_c18-wide8/`, wide load run, 32 ranks, 40 steps, same `op.*` files, rc 0, wall 232 s).* Change: `matmul` replaced by `dgemv`; dense rows redistributed evenly over all ranks after build or load (1,912-1,913 rows each; `MPI_Alltoallv`), result gathered with `MPI_Allgatherv`; 104 insertions in `src/solveTimeLoopPETScDD.f90`. Small case (dx 50 m, 8 ranks): 33 of 33 for the dump and the load run against exact. **Wide: `compared 33 fail 0 rtol 1e-09` against both exact runs (`e1_32`, `e6_32`)**, i.e. the log10 floor miss of the 5b6f407 binary is gone here (against the build run of the old binary 1 of 33, the same `fltst_strk+000dp+000.dat` entry, -29.82838 against -30; the changed summation order moved a noise-level value across the clamp, so this is not evidence of a precision gain). Timers (max / sum over ranks, s): Allgatherv 10.96 / 193.9; `dgemv` 15.16 / 369.8 (was `matmul` 72.18 / 616.7, 4.8x lower max, pass bar 25 s); other 1.03 / 17.3. `EQ_WALL`: loop 26.5 s (0.66 s/step; was 83.5 s, 2.08), setup 196.7 s, kspsolve 24.3 s (was 5.15 s; the timer's content was not examined). Break-even against exact (3.385 s/step, mean of `e1_32`, `e6_32`): 8282 / (3.385 - 0.66) = about 3,040 steps (was 6,400); against single + BLR + Fischer (1.935 s/step mean of b3, b4): 8282 / (1.935 - 0.66) = about 6,500 steps. The 8,282 s build, 1.47x peak memory and the dense-S storage are unchanged. Left: the result `Allgatherv` is now 10.96 s max (collective wait included, split not measured); the station block `s2tSu` is replicated on every rank. Next on slip-to-traction (proposal 3 of the order): only the build time is worth a spike; proposal written when batch B is read.
    *Batch B DONE, 2026-11-17 09:12-10:52 CST (MEASURED, `runs/20261117_c18-batchB/`, spike binary `spike-blr` 7d469dc, runtime options only; 14 runs, all rc 0; host load before each run 12-71, so loop ratios are indicative; setup, memory and iterations are stable; harvest `scratch/c18/harvest.py`, comparator `cmp_c11.py` at 1e-9, peak and summed GB from `rss.*`).* b = single-precision MUMPS + BLR CNTL(7) 1e-8 + Fischer 2/10 + CG rtol 1e-14; e = exact. **Comparator: every b run (and `e4_bp5`, `e2_64` against their first exact run) is `compared N fail 0`: bp5 120 of 120, wide 33 of 33 at 32 and 64 ranks, including the log10 floor column.** No `-11` and no abort in any run. **B1, bp5 event run, 8 ranks, 5000 steps (4,483 steps, 8,966 solves):** loop e 751.3 / 598.4 s (the two exact controls differ by 26 %, load 12 to 31), b 658.6 / 672.5 s, so b is 0.97-1.12x of the exact mean 674.8 s (neutral, not faster); setup e 3.49, b 2.77-2.79 s; peak 0.56 / 0.53 GB exact, 0.35 / 0.34 GB b (0.63x), summed 3.7-3.8 against 2.5-2.6 GB; iterations per solve 1.0 exact, 1.247 b (max 3), so the event phase does not break b (the earlier single-precision-alone miss at rtol 1e-12 is not reproduced at 1e-14 with BLR + Fischer). **B3, BLR tolerance sweep, wide, 32 ranks, 40 steps** (setup s / loop s / peak GB / summed GB / iterations per solve, max): exact 186.1 / 127.8 / 6.88 / 186.5 / 1.0; b 1e-8 (first, last) 67.9, 67.1 / 71.3, 72.5 / 3.16, 2.97 / 82.8, 82.7 / 1.65, 4; 1e-6 62.1 / 74.0 / 2.93 / 77.7 / 1.81, 4; 1e-4 55.4 / 118.1 / 2.68 / 74.4 / 4.15, 12. Reading: loosening past 1e-6 buys 0.93x memory and 0.9x setup and costs a 1.6x loop (iterations 4.15, max 12), 1e-6 is level with 1e-8 on loop (1.04x), so 1e-8 stays the working tolerance; b 1e-8 against exact: loop 0.56x, setup 0.36x, peak 0.43-0.46x, summed 0.44x (the c17 32-rank figures reproduce). **B2, wide, 64 ranks, 40 steps** (host load 36-71, oversubscribed by our own 64 ranks plus about 6 foreign processes, so loops are not clean): exact (ICNTL(14) = 100) 176.6 / 183.9 s setup, 252.1 / 271.9 s loop, peak 4.47-4.48 GB, summed 249.7 / 250.9 GB; b at the default ICNTL(14) twice 63.0 / 64.5 s setup, 237.3 / 260.2 s loop, peak 2.25 / 2.26 GB, summed 97.0 / 96.4 GB, both rc 0 and no `-11` (the exact default hit `-11` in 5 of 6 earlier 64-rank runs; here the exact runs used 100 and were not run at the default); b at ICNTL(14) = 100 66.9 s / 282.1 s, peak 2.25 GB, summed 114.7 GB (+19 % memory, no benefit seen). b against the exact mean at 64 ranks: setup 0.35x, loop 0.95x (range 0.87-1.04x), peak 0.50x, summed 0.39x. The single-precision factor at the default workspace did not fail at 64 ranks in 2 of 2 runs (single-precision `s64da` earlier hit `-11` once in 4, so 2 of 2 is no proof). The 64-rank loop is slower than the 32-rank b loop (72 s) because of the load, not a measured scaling result. None of the falsifiers fired; this is MEASURED, same script and host, not VERIFIED (no external oracle).
    *Proposals, written before they run (conductor 18, 11:00 CST).* **1. Batch C, long wide run** (`scratch/bench/c18_batchC.sh`, `runs/20261117_c18-batchC/`, spike-blr 7d469dc, runtime options only): wide, 32 ranks, 400 steps, order e b b e (b = single + BLR 1e-8 + Fischer 2/10, rtol 1e-14), one heavy-lock hold per run, about 70 min. Question: does b hold 1e-9 and about 1.7 iterations per solve over ten times more aseismic steps, and does the loop ratio stay near 0.56x (the Fischer history, the injection ramp). Falsifier: any file over 1e-9, iterations per solve drifting up, or b slower than the same-batch exact. **2. Slip-to-traction build-time spike** (`spike-s2t-9` from c5e0dc6, porting specialist; spike, not for merge): the build is 8,282 s = 0.135 s per column at 32 ranks (batch 32, `nbat0` in `ddS2tBuild`); the prior MatMatSolve measurement (16 ranks, 32 columns 0.231 s each, 8 columns 0.426 s each) shows throughput still rising with width, and sparse right-hand sides were never tried. Change: batch width as an option `-eq_s2t_nbat` (32 default; 128, 256 tried), `-eq_s2t_maxbat N` (stop after N batches, a timing-only mode that prints seconds per batch), and MUMPS ICNTL(27) / sparse-RHS ICNTL(20) through `PETSC_OPTIONS` only; pass bar on the small case (dx 50 m, 8 ranks): operator and 33 of 33 files unchanged at 1e-9 for each width; then I time seconds per column on wide at 32 ranks (a few batches per width, about 4 minutes each with the heavy lock). Target: a build under about 3,000 s, which would put the break-even against exact near 1,200 steps. Stated limit: a faster build leaves the 1.47x peak memory and the dense S storage; this is the only slip-to-traction line left with a large lever.
    *Batch C DONE, 2026-11-17 10:54-12:11 CST (MEASURED, `runs/20261117_c18-batchC/`, spike-blr 7d469dc; wide, 32 ranks, 400 steps, order e b b e, all rc 0, load 37-38 so loops are indicative; b = single + BLR 1e-8 + Fischer 2/10, rtol 1e-14).* Loop e 1131.7 / 1266.2 s (the two exact runs differ by 12 %), b 841.9 / 841.6 s: **0.70x of the exact mean (1199 s)**, 0.74x and 0.67x of the two; setup 194 / 187 against 67.7 / 67.6 s (0.36x); peak 6.88 / 6.83 against 3.14 / 3.00 GB per rank (0.44x); summed 184 / 187 against 83.6 / 83.6 GB; iterations per solve 1.0 exact, 1.87 b overall and 2.03 in the second half (it was 1.65 at 40 steps, max 4: drifts up slowly). **Comparator, 1e-9: 3 of 35 files FAIL in every pair, including exact against exact.** `fltst_strk+000dp+000.dat`, `fltst_strk+000dp+200.dat`, `fltst_strk+000dp-200.dat`, column 5 (log10 slip rate) only; failing entries of 4,411: b2 against `e1` 665 / 421 / 410, b3 against `e1` 667 / 415 / 410, `e4` against `e1` (EXACT against EXACT, same code, same options) 662 / 418 / 343, b2 against b3 660 / 421 / 424; the worst rows are values near -22 to -30 (floor and noise). The other 32 files pass in all six pairs. Reading: at 400 steps the log10 out-of-plane column is not reproducible between two identical exact runs, so the 1e-9 bar is not met by ANY pair on this case and the b-against-exact misses are no larger than the exact-against-exact misses (662 / 418 / 343); this is reported as a comparator FAIL, not a pass, and the cause (run-to-run reduction order on a noise-level quantity) was not tested; the 40-step runs (all 33 of 33, including exact against exact `e6_32`) did not show it. **OPEN OWNER DECISION (comparator bar, test methodology; not taken here): exact against exact fails the same 3 of 35 files at 400 steps, so the 1e-9 comparator cannot certify any variant on this case at this length; options are a floor or an absolute tolerance for the log10 slip-rate column, or a 40-step bar only. Until decided, every 400-step result above is a comparator FAIL, not a pass.**
    *Slip-to-traction build-time spike, small-case gate and wide timing (MEASURED, spike `spike-s2t-9` 62b7ec5, 1.24.12, not for merge; `-eq_s2t_nbat`, `-eq_s2t_maxbat`; `runs/20261117_c18-wide9/`, `.claude/worktrees/agent-ac3edc83598d4a2c7/runs/20261117_s2t9-small/`).* Small case (dx 50 m, 8 ranks, 40 steps): 33 of 33 at 1e-9 against exact for widths 32, 128, 256. Wide, 32 ranks, steady seconds per batch from `EQ_S2T_PROG` increments, per column and projected over 61,206 columns: width 32 0.1595 (first repeat) and 0.1267 s/col (second), 9,764 and 7,756 s; width 128 0.1439 (8,809 s); width 128 with ICNTL(27) = 64 0.1226 (7,505 s); width 256 0.1362 (8,338 s); width 512 0.1369 (8,379 s). **Falsified: batch width and ICNTL(27) do not lower the per-column cost** (all within 0.123-0.160 s/col; the two repeats at width 32 differ by 26 %, more than any width effect; the full 8,282 s build is 0.135 s/col, in the same band), so the MUMPS multi-RHS solve is linear in the number of right-hand sides here, and the target of a build under about 3,000 s (0.05 s/col) is not reachable by these two knobs. Not tried: sparse right-hand sides (MUMPS ICNTL(20), PETSc `MatMatTransposeSolve` with a sparse AIJ right-hand side).
    *Proposal, written before it runs (conductor 18, 12:55 CST): Schur-complement build, `spike-s2t-10`.* The operator needs the fault-dof block of the inverse of K (or its inverse); MUMPS can return a Schur complement on a chosen dof set from ONE factorization (ICNTL(19); PETSc `MatFactorSetSchurIS` before the factorization, `MatFactorGetSchurComplement` after), dense 61,206 x 61,206 x 8 B = 30 GB over 32 ranks (as large as the operator already held), at the cost of about one factorization (190 s) plus the dense Schur step, against 8,282 s of 61,206 solves. Spike (porting specialist, from c5e0dc6, build-only mode, not for merge): (1) on the small case (dx 50 m, 8 ranks, 40 steps, zero far-field loading) read what the operator is (`ddS2tBuild`: which right-hand sides, which rows are read) and state the relation between the old dense operator and the Schur complement of K on the fault dofs (equal, negative, or inverse of each other; if it is an inverse, a dense inversion of a 61k matrix is needed and the proposal is costed again before any wide run); (2) if a direct relation holds, a `-eq_s2t_schur` build path that fills `s2tS` (and the station rows) from the Schur complement, with the same dump format, so the time loop and the load path are unchanged; pass = the small case 33 of 33 at 1e-9 against exact and the operator entries against the old build (max relative difference quoted); (3) only then the wide timing (Schur step on 61,206 dofs, 32 ranks, heavy lock; 30 GB plus the MUMPS factor memory, so the peak per rank is checked against the host before launch). Falsifier: no direct relation, a Schur result off the old operator by more than 1e-9 relative in the fault rows, or a wide peak above the host memory.
    *Schur-complement build, `spike-s2t-10`: FALSIFIED as proposed, not built (porting specialist, spike branch, no commits past 62b7ec5; read-only analysis of the spike code `src/solveTimeLoopPETScDD.f90` lines 1317-1348 and 1367-1422; UNAUDITED; conductor 19, 2026-11-17 13:00 CST).* The slip-to-traction operator is a Schur-type map, not the fault block of K^-1: its left factor uses only `et==2` elements and its right factor `et` 2 and 3; the MUMPS factor covers free dofs only, so a Schur complement on the fault dofs from the existing factorization does not give it, and the station rows still need K_ff^-1 K_fp. A direct Schur build therefore needs a second, larger unsymmetric factorization (about double the factor memory) plus a dense Schur of about 30 GB: no saving over the 8,282 s column build is shown, and the memory cost rises above the 1.47x already measured. One check left open: whether `et==3` elements touch the constrained fault nodes (it would change which columns the left factor needs). PARKED until that check is read; the build-width spike (`spike-s2t-9`) stays the only measured build-time lever. Not run, nothing in `runs/`.
    *AUDIT of the batch C and build-width figures, 2026-11-17 (code-audit specialist, read-only, re-derived from `runs/20261117_c18-batchC/` and `runs/20261117_c18-wide9/`; conductor 19 relays).* MATCH: all 12 comparator failing-entry counts, 3 of 35 files failing in every pair including exact against exact, iterations 1.0 exact / 1.871 b overall, wide9 seconds per column at widths 32/128/256/512 (0.1595, 0.1439, 0.1362, 0.1372 against the board's 0.1369; width 512 runs at an effective 511), loop and setup within 0.6 s. CORRECTIONS: (1) the board's 'column 5 (log10 slip rate) only' is WRONG: in `fltst_strk+000dp+000.dat` (exact `e4` against `e1`) column 5 fails in 350 entries and column 7 (`shear_stress_3`, linear) in 312, so the exact-against-exact noise is not confined to the log10 floor column and a floor on column 5 alone would not clear the bar (this changes the open owner decision on the comparator bar: it must cover column 7 too); (2) the b2 loop ratio 0.67x is 0.665 (0.66x), b second-half iterations 2.02 not 2.03; (3) RSS GB figures (6.88/6.83, 3.14/3.00, 184/187, 83.6) equal raw MB x 1.024/1000, a non-standard conversion: raw peak MB are 6720.9/6666.8 against 3066.8/2933.5 (6.7/6.7 vs 3.1/2.9 GB), summed 179,960/182,428 against 81,674/81,623 MB, and the peak ratio is 0.456 (b2/e1), 0.440 (b3/e4), 0.448 on means (board 0.44x). Hazard: the `EQ_S2T_PROG` header prints inline with the first data row; parse with care.
    *Wide 400-step exact-vs-exact noise, in physical terms (MEASURED by conductor 19, 2026-11-17 13:50 CST, from `runs/20261117_c18-batchC/` only, no new run; script and output kept outside the repo; pairs `e1`/`e4` exact-exact, `e1`/`b2` and `b2`/`b3` with b = single + BLR + Fischer).* The failing columns are the OUT-OF-PLANE components, which are numerically zero in this problem. Column 5 (`slip_rate_3`, log10): the whole column peaks at 1e-20 m/s (the in-plane `slip_rate_2` is a different column); in `fltst_strk+000dp+000.dat` exact-exact differs by up to 7.5 decades of log10 but the largest LINEAR difference is 6.0e-23 m/s (0.6 % of the column's 1e-20 peak), b-exact 8.1e-23, b-b 8.8e-23 m/s; for the two +-200 files exact-exact is 0.03-0.06 decades and 1.2e-29 to 2.9e-29 m/s, b-exact 0.6-1.05 decades and 7.7e-29 to 2.1e-28 m/s, b-b 0.7-1.5 decades and 2.7e-28 to 3.8e-28 m/s: **b-exact and b-b are LARGER than exact-exact on the two +-200 files (about 10x in linear terms, all below 4e-28 m/s)** and the same size on the centre file, so the earlier statement that b misses are 'no larger' than exact-exact holds for the centre file and counts, not for the +-200 magnitude; first rows over 1e-9 of the peak: centre file t = 2.2e4 s (row 45, value -29.86), +-200 files t = 8.8e4 to 9.2e4 s (rows 176-185, values near the -30 floor). Column 7 (`shear_stress_3`): largest absolute difference 4e-15 MPa (exact-exact), 4.2e-15 (b-exact), 7.4e-15 (b-b) on the centre file against an in-plane stress scale of 14.6 MPa (2.7e-16 to 5.1e-16 of it, machine precision), and below 1e-15 MPa on the +-200 files; by my own scale (14.6 MPa) NO entry exceeds 1e-9 in column 7, so the comparator's 312 column-7 failures come from its per-column scale (column group and sibling scale in `cases.compare_series`), not from a physical difference: I did not recompute that scale, so which entries it flags and why is not measured. Caveat: rows are output records, not steps (402 rows for 400 steps); times are the record time. **For the owner's bar decision:** at 400 steps the exact-exact miss is a miss on quantities of 1e-20 m/s and 1e-15 MPa; a bar that is absolute in these two out-of-plane columns (about 1e-12 m/s in slip rate, 1e-9 MPa in stress, or the comparator scale fixed to the in-plane column) would pass every pair, and none of this was tried in the comparator.
    *Proposals, written before they run (conductor 19, 2026-11-17 13:55 CST; the invoking session asked for both).* **1. bp5 event run: ALREADY DONE, no new run.** Batch B B1 (`runs/20261117_c18-batchB/test.bp5.qdc.2000_s3_np8_{e1,b2,b3,e4}_bp5`, order e b b e, 5000 steps, 8 ranks, two exact controls) re-compared by conductor 19 with `cmp_c11.py` at 1e-9: `e1`-`e4` (exact-exact), `e1`-`b2`, `e1`-`b3`, `b2`-`b3` ALL `compared 120 fail 0`. So on bp5 over a full event, b differs from exact by no more than exact differs from exact (zero files over 1e-9 in every pair). **Batch D, long bp1002 (new, the second case):** `scratch/bench/c19_batchD.sh`, `runs/20261117_c19-batchD/`, binary `spike-blr` 7d469dc, runtime options only, not merge-bound; `test.bp1002.qdc.zone.2500`, 8 ranks, 5000 steps, order e b b e (b = single + BLR 1e-8 + Fischer 2/10, rtol 1e-14), one `heavy.lock` hold each (`timeout 7000`), detached, `DONE` on finish, about 1 h. Pass bar, per file and column: b-exact and b-b misses not larger than the exact-exact (`e1`-`e4`) misses, counted by `cmp_c11.py` and, for any failing `.dat`, by column in absolute and relative terms as in the paragraph above; falsifier: a file failing in b-exact that passes in exact-exact, or a miss in an in-plane column (anything other than `slip_rate_3`, `shear_stress_3`). Same-batch controls only; loop ratios indicative (host load recorded in `order.txt`).
    **2. Sparse right-hand-side build, slip-to-traction operator** (`spike-s2t-11` from `spike-s2t-9` 62b7ec5, porting specialist; spike, not for merge). The build RHS blocks are unit vectors (one nonzero per column), but `ddS2tBuild` hands MUMPS a dense block; try `MatMatTransposeSolve` with a sparse transposed RHS (MUMPS ICNTL(20) sparse RHS, ICNTL(27) blocking), keeping `-eq_s2t_nbat`; gate first on the small case (dx 50 m, 8 ranks, 40 steps): operator and 33 of 33 files at 1e-9 against exact at each width; then seconds per column on wide at 32 ranks over a few batches (about 4 minutes each, heavy lock, against the same-day width-32 and 256 rates 0.127-0.160 and 0.136 s per column). Target: below 0.08 s per column (build under about 5,000 s). Falsifier: no gain over 0.136 s per column, or a changed operator. Stated limit: this cannot touch the 1.47x memory.
    *Batch D DONE, 2026-11-17 13:13-14:00 CST (MEASURED, `runs/20261117_c19-batchD/`, spike-blr 7d469dc; bp1002, 8 ranks, order e b b e, all rc 0, each stopped at 3880 steps (7760 solves); host load 5-28, loop ratios indicative; harvest script outside the repo).* **Comparator at 1e-9: `compared 101 fail 0` in all four pairs** (`e1`-`e4` exact-exact, `e1`-`b2`, `e1`-`b3`, `b2`-`b3`): the single-precision + BLR + Fischer run misses nothing, no more than exact-exact, so the pass bar holds and the in-plane falsifier did not fire; the out-of-plane columns that fail on wide do not fail on this case. Loop (`EQ_WALL`) e 445.9 / 439.8 s, b 467.7 / 468.1 s: **b is 1.05x SLOWER** than the exact mean (442.9 s), so the speed falsifier ('b slower than the same-batch exact') FIRED on this small case; kspsolve 392.2 / 390.4 vs 426.1 / 426.5 s; iterations per solve 1.00 exact, 1.214 b. Memory (peak per rank / summed, MB): exact 476.4-477.5 / 3,409-3,443, b 307.6-313.6 / 2,267-2,272 (0.65x, 0.66x). Reading: with bp5 (120 of 120 over 5000 steps, e1/e4/b2/b3 re-run by conductor 19) and bp1002 here, the preconditioner holds 1e-9 through a full event on both small cases, at 0.65x memory and no speed gain on them; the speed gain exists only on wide (0.70x at 400 steps). MEASURED, not VERIFIED (no independent oracle).
    *Sparse right-hand-side build, `spike-s2t-11` 3e8fb71 (spike, not for merge; version 1.24.13; pushed to `origin/spike-s2t-11`; porting specialist built it, conductor 19 ran the gate with `scratch/bench/c19_sparse_gate.sh`, `scratch/bench/c19_wide11.sh`; UNAUDITED).* `-eq_s2t_sparse` (default off) gathers the unit-vector RHS nonzeros to rank 0 (PETSc 3.25.5 `MatMatTransposeSolve_MUMPS` reads only rank 0's diagonal block, `imumps.c` about 2201-2214) and calls `MatMatTransposeSolve`. Small gate (dx 50 m, 8 ranks, 40 steps, 2,646 columns, `.claude/worktrees/agent-ae1f587c2b409b336/runs/20261117_s2t11-small/`): `compared 33 fail 0` at 1e-9 for widths 32 and 128, against both the exact run and the dense s2t run of spike 9; build 5.47 s (sparse) against 6.42 / 6.59 s dense at width 32 / 128 (different load); the operator dump itself was NOT compared, only the outputs. Wide timing (`runs/20261117_c19-wide11/`, 32 ranks, seconds per column over 5 batches at 32 and 3 at 256, order d s s d s, host load 34-36, so indicative): dense 32 0.1309, sparse 32 0.1037 and 0.1135, sparse 256 0.1224, dense 256 0.1478: **sparse is 13-21 % faster, not the 0.08 target** (0.136 s per column becomes about 0.11, a build of about 6,700 s instead of 8,282 s); the serial rank-0 gather was not timed separately. Verdict: falsifier 'no gain over 0.136' not met (small gain), target missed; the break-even against exact moves from about 6,400 to about 5,100 steps by arithmetic (not measured); wide operator equality and the full wide comparator are not run.
    *Source of the exact-vs-exact noise on wide (MEASURED by conductor 19, 2026-11-17, from `runs/20261117_c18-batchC/` `e1` against `e4`, byte comparison and full-precision reads; no new run).* The noise is confined to the out-of-plane components and starts at the FIRST output: in `fltst_strk+000dp+000.dat` (401 rows) columns 2, 4, 6, 8-11 (`slip_2`, `slip_rate_2`, `shear_stress_2`, pore pressure, Darcy velocities, state) are bitwise IDENTICAL for all 400 steps and `global.dat`, the six other `fltst` files, `slip_2_*`, `shear_stress_2_*`, `pore_pressure_*` and `tdyna.txt` are byte-identical; only `slip_3` (column 3, differs from row 1, t = 500 s, 400 of 401 rows), `shear_stress_3` (column 7, from row 1, 396 rows) and `slip_rate_3` (column 5, from row 44, 350 rows) differ, plus the `disp`/`fault` netCDF files, `slip_3_*`, `shear_stress_3_*` and the station files. So there is no growth into the in-plane physics: the in-plane response is reproduced bit for bit between two exact runs while the out-of-plane quantities, which are zero in exact arithmetic (peak 1e-20 m/s, 1e-15 MPa above), carry run-to-run rounding noise from step 1. The same non-reproducibility is present at 8 ranks on the small cases: exact `e1` against `e4` are byte-identical in 48 of 101 files (bp1002, batch D) and 53 of 120 (bp5, batch B), the differing files being the late `fault.*.nc` and `cplot_*` outputs (first `fault.00301.nc` on bp1002, `fault.00201.nc` on bp5), all of which pass at 1e-9. Likely cause (NOT tested): non-deterministic reduction or pivot ordering in the parallel MUMPS factorization/solve or in MPI reductions, acting on a field that is analytically zero, rather than physical amplification (amplification would show in the in-plane columns, which are identical). **Proposal, written before it runs (conductor 19): the cheap separating test** `scratch/bench/c19_repro.sh`, `runs/20261117_c19-repro/`, spike-blr 7d469dc exact path, bp1002 small, 101 steps, each case twice back to back: 1 rank (MUMPS sequential, no parallel reduction order) and 8 ranks; light lock, about 10 minutes in all. Reading: 1 rank byte-identical twice while 8 ranks are not = the noise is parallel reduction/pivot order (cause confirmed, not physical); 1 rank also differs = a source of non-determinism that is not parallelism (threading, uninitialised memory), which would be a defect to hunt; 8 ranks identical at 101 steps = the divergence needs more steps and the test is inconclusive. For the owner's bar decision this fixes the reading: a fixed floor or scale on the two out-of-plane columns removes a pure rounding artifact, and no in-plane column needs a loosened bar.
    *Proposal, written before any launch (conductor 19, 2026-11-17 14:30 CST), NOT LAUNCHED: wide event run for single-precision + BLR + Fischer.* Wide has never been run through an event (400 aseismic steps at most). Exact on wide costs about 3.0 s per step (1199 s over 400 steps, `e1`/`e4`), b about 2.1 s per step (842 s). The step at which wide reaches an event is NOT known (bp1002 stopped at 3880 steps, bp5 at 4483); if it is of that order, 4,000 steps cost about 12,000 s (3.3 h) per exact run and 8,400 s (2.3 h) per b run, so e b e is about 8.9 h and e b b e about 11.3 h on the 32-rank heavy lock: **over the 6 h line, so it is not launched without the owner's go-ahead on this row.** Cheaper first step (proposed, not run): one exact wide run with a slip-rate stop (`exit_slip_rate`, as in the F1 retest) to measure the step count to the first event, then size the pairs; 3.3 h if the event is at 4,000 steps. Pass bar when run: b against exact no more than `e1`-`e4` per file and column, and the in-plane columns identical in the sense of the paragraph above.
    *Repro test DONE, 2026-11-17 14:18-14:23 CST (MEASURED, `runs/20261117_c19-repro/`, `bytecmp.txt`; spike-blr 7d469dc exact path, bp1002 small, 101 steps, each case twice back to back, load 2-6; driver `scratch/bench/c19_repro.sh`).* **1 rank: 25 of 25 result files byte-identical between the two runs. 8 ranks: 13 of 25 differ** (`cplot_*` x3, `fltst_*` x6 including the in-plane station files, `global.dat`, `p1output.txt`, `p2output.txt`, `peak_sliprate_per_fault.dat`), so at 8 ranks even in-plane output is not bitwise reproducible by 101 steps (the wide in-plane identity above is a property of that file set, not a general one). Reading: the run-to-run noise is created by parallelism (reduction or pivot order across ranks), is absent in the sequential run, and is not threading or uninitialised memory; this CONFIRMS the likely cause for exact-vs-exact at 1e-9 comparator misses on a rounding-level quantity, not tested further (which reduction is not isolated). For the owner's bar decision: the comparator cannot be satisfied by run-to-run repeats of exact on out-of-plane columns at 400 steps wide, and on bp1002 8 ranks the bytes differ by 101 steps while 1e-9 holds; the open choice is a floor or fixed scale on `slip_rate_3` and `shear_stress_3` (see the physical sizes above), not a loosened in-plane bar.
    *Closed by code read, 2026-11-17 (code-audit specialist, read-only; conductor 19): `et==3` and the Schur row.* `et==3` elements touch NO fault node: `src/meshgen.f90:444` (et 1), `:500-501` (et 2 where `|ycoor - fault_y| < 2*dy`), `:523-525` (et 3 only beyond the far-field bounds `:82-83`, never overwriting et 2); the only layers with a node on a fault plane are the two next to it, both et 2 (`src/func_lib.f90:161-169`); fault rows of the boundary list come from et 2 only (`src/solveTimeLoopPETScDD.f90:607-622`, spike). Consequence: the operator is K_cc - K_cf K_ff^-1 K_fc and the free-dof MUMPS factor cannot give it without a refactorization (ICNTL(19) needs the fault dofs inside the factored matrix), so the spike-s2t-10 Schur build is CLOSED as falsified (the parked check is answered); the only route from the existing factor is solves against K_ff, which `MatMatSolve` already does.
    *Correction, 2026-12-14 (research round 1): the closure above rests on a code read, not on a measurement of its falsifier. A second factorization of the matrix that holds the fault dofs, with the fault dofs as the Schur set, returns the operator; a model-matrix benchmark (`runs/20261214_research_r1/bench_tri.txt`, note `docs/dev/research_2026-12-14_round1.md`) found it 21 to 26 times cheaper than the column solves and exact to 1e-17. The Schur build is reopened as row 20 of `PATHWAY_FORWARD.md`; the closure text above stays as written.*
    *Independent audit of #148/#149 figures and of `spike-s2t-11` 3e8fb71 (code-audit specialist, read-only, 2026-11-17).* Code: no reachable defect in the sparse gather (indexing `Bt(kk,dof)`, tail batch, per-batch frees, preallocation, int4 counts safe at 61,206 x 256 for a unit-vector RHS); no silent fallback, `-eq_s2t_sparse` opt-in with `CHKERRA`; the default path is numerically the same as 62b7ec5 but not byte-identical (version 1.24.13 in headers and `runInfo.json`); tail columns are solved then skipped (waste, not error); the serial rank-0 `MatSetValues` is untimed; a non-MUMPS factor behaviour and 64-bit PETSc indices not checked. Figures: every batch D and wide11 figure matches; two rounding items: b/exact loop is 1.057 (1.06x, board says 1.05x) and the dense wide build at 0.136 s per column is 8,324 s (8,282 s needs 0.1353). The 3880-step stop is the exit criterion (`par.bp = 5`, max slip rate at or below `exit_slip_rate = 1e-3` for `hang_time = 1e5` s after the rupture), not the 5000 cap; the exact stop time is not logged.
    *Conductor 19 hand-off, 2026-11-17 14:30 CST (stopped at the tool-call cap, 80 by my count; times from `date`).* Landed #145-#150 (this PR is #151 candidate, auto-merge). No job running, `heavy.lock` free. Open, in order: (a) the owner decision on the comparator bar (the numbers above: out-of-plane columns only, 1e-20 m/s and 1e-15 MPa, parallel-reduction noise); (b) wide event run, NOT launched, over 6 h, needs the owner's go-ahead (first measure steps to the first event with an `exit_slip_rate` stop, 3.3 h if at 4,000 steps); (c) `spike-s2t-11` stays a spike (13-21 % faster column build, not merge-bound, branch on origin); (d) rules owner is owed these lessons: hidden inner timeouts; orphaned MPI jobs holding the heavy lock after a shell-only kill; unexported variables in `bash -c`; a false 'running' claim on the board; MPI_ABORT leaving RSS files empty; a long batch on the heavy lock starving spike agents' small gates; the `EQ_S2T_PROG` inline-header parsing hazard; a board claim ('column 5 only') that an independent audit overturned, so an audit of every noise or comparator claim before the owner decision. Worktrees still kept: `agent-ae1f587c2b409b336` (spike-s2t-11, 1.24.13 binary), `c19-board3` (this PR, reap after merge), the older spike worktrees.
    *Conductor 20 start, 2026-11-17 14:28 CST (proposals written before launch; times from `date`).* Budget reading: the owner's 2026-11-16 "keep proposing, keep exploring. 3 days budget" is read as budget to 2026-11-19 16:20 CST; scope is the solver lines on this row (g); new proposals are written here before they run; spike and measurement work is covered, merge-bound code is not; the 1e-9 comparator stays the bar. Held for the owner and not touched: the comparator bar for the out-of-plane columns, merge-bound single-precision (+ BLR), `par.solver = 3` and its new file (stack #76, #77, #82, #83, #85), default ICNTL(14), everything under (h), the cluster test. #151 landed as 05414eb. **Proposal 1 (launching on this row's push): wide event probe.** One exact wide run, `bp8.qdc.gs.10` wide template, 32 ranks, spike-blr 7d469dc exact path (`-eq_spike_log` only), `par.exit_slip_rate = 1e-3` m/s, `par.fluid_tend = 1e12` s (so the time stop cannot fire first), `par.nstep = 6500`; **explicit wall cap 21,600 s (6 h)**, set in the driver (`INNER_TO`, a copy of `runcase_blr.sh` whose inner timeout is no longer the hidden 7000 s) inside an outer `timeout 22000`; heavy lock, detached; driver `scratch/bench/c20_probe.sh`, output `runs/20261117_c20-widevent/` (`DONE` on finish). Expected 3.0-3.4 s per step, so 6,500 steps is above the cap on purpose: the run ends at the event or at the cap, whichever is first, and the step count and slip-rate trace at the end are what is reported. If it reaches an event inside the cap, the follow-up (single precision + BLR + Fischer against two exact controls through the event, estimate written here first) runs only if under about 12 h. **Proposal 2 (light lock, bp1002 small, 101 steps, 8 ranks, runtime options only, defaults untouched): can exact be made byte-reproducible at 8 ranks?** Four MUMPS option sets, each run twice back to back with a byte comparison (driver `scratch/bench/c20_repro.sh`, `runs/20261117_c20-repro/bytecmp.txt`): k1 sequential analysis with METIS (ICNTL(28)=1, ICNTL(7)=5); k2 = k1 and no ScaLAPACK root (ICNTL(13)=1); k3 = sequential analysis with AMD, no ScaLAPACK, no scaling (ICNTL(8)=0), no permutation (ICNTL(6)=0); k4 = k2 with CNTL(1)=0 (fixed pivoting threshold). Control already measured (conductor 19): defaults give 13 of 25 files different. A knob set that gives 25 of 25 is a candidate, not a change: it also needs its cost on wide before the owner's comparator decision. These small runs overlap the probe in time (8 ranks beside 32), so the probe timing is indicative.
    *Reproducibility knobs DONE, 2026-11-17 14:29-14:45 CST (MEASURED, `runs/20261117_c20-repro/`, `bytecmp.txt`, `bytecmp2.txt`, `bytecmp3.txt`; spike-blr 7d469dc exact path, bp1002 small, 101 steps, each case twice back to back, runtime options only, light lock; loads 36-44 because the wide probe ran beside, so no timing is claimed; drivers `scratch/bench/c20_repro.sh`, `c20_repro2.sh`, `c20_repro3.sh`).* **No tested knob gives byte-identical exact runs at 8 ranks: every set leaves 14 of 25 result files different (11 identical), as the defaults do (conductor 19 counted 13 of 25 at defaults; same files, one more here).** Sets: k1 sequential analysis + METIS (ICNTL(28)=1, ICNTL(7)=5); k2 = k1 + no ScaLAPACK root (ICNTL(13)=1); k3 = sequential analysis + AMD, no ScaLAPACK, no scaling (ICNTL(8)=0), no permutation (ICNTL(6)=0); k4 = k2 + CNTL(1)=0 (fixed pivoting threshold); k5 = k3 + `OMPI_MCA_coll=basic,self,libnbc` (rank-ordered linear collectives); k6 = defaults + the same collectives; k7 = `-pc_factor_mat_solver_type superlu_dist` at defaults (same 11/14; whether the exact path consumes that option was not checked). A first attempt with `coll=basic,self` aborted at start (rc 14, non-blocking collectives missing), moved to `failed_r2/`. The knobs DO reach MUMPS (a 2-rank `-options_left` + ICNTL(4)=2 run, `_o5`/`_o0` in the same directory: "(7) Ordering option effectively used = 5" against 0, integer space for factors 1,936,989 against 2,348,247), so this is not a no-op test. **Localisation: the difference is already there at 2 ranks (11 of 25 identical, n2) and 4 ranks (12 of 25, n4), while 1 rank is byte-identical (conductor 19).** Size: the differing values sit at 1e-16 to 4e-14 of the column maximum in `fltst` files (mostly the out-of-plane columns 3, 5, 7 of the station files; column 4 of `fltst_ft2_strk000dp010` shows the same 3.7608e-14 in three unrelated pairs (k5, k6, and k2a against the conductor-19 baseline), read as the same two discrete states, not a wrong-file read, since the pairs are different directories). A two-rank sum is a single commutative add, so rank-ordered collectives cannot be the cause at 2 ranks; the remaining candidate is MUMPS's asynchronous (dynamic) scheduling of the parallel factorisation and solve, which has no option set through PETSc that was found here (stated as recalled, the MUMPS guide was not opened). Consequence for the owner's comparator decision: at any rank count above 1, an exact-versus-exact comparison carries this noise floor, so the bar cannot be byte identity; nothing changed, no default touched. Not tried: one MUMPS process with threaded BLAS (would give up the rank parallelism), a static-mapping build of MUMPS.
    *Proposal 3, written before it runs (conductor 20, 2026-11-17 14:46 CST), spike branch only: time the serial rank-0 right-hand-side load in `spike-s2t-11` on wide.* The `-eq_s2t_sparse` path builds the sparse RHS block on rank 0 only (`solveTimeLoopPETScDD.f90` near line 1438) and that load was never timed separately from the solve (board: 13-21 % faster column build). A specialist adds a timer around the RHS load alone, printing an `EQ_S2T_RHSLOAD` line (seconds, columns, ranks), on a new spike branch `spike-s2t-12` from 3e8fb71, version bumped, small-case gate on the light lock only; no merge. The wide measurement (32 ranks, `-eq_s2t_build -eq_s2t_sparse -eq_s2t_maxbat 3 -eq_s2t_nbat 256`) then runs on the heavy lock after the wide probe has released it (not before: one 32-rank job at a time).
    *Wide probe interim, CORRECTED 2026-11-17 15:52 CST (live, not yet a result; `runs/20261117_c20-widevent/`, driver `scratch/bench/c20_probe.sh`, PID 544184 ppid 1, started 14:28:44).* CORRECTION: the interim written at 14:45 (peak slip rate 4.4e-5 rising from 3.1e-7) read the last columns of the `EQ_KSP` lines, which are `nrmB nrmX nrmR` (`solveTimeLoopPETScDD.f90` line 906), as slip rate; they are residual and solution norms, so that statement was false. From the `PROGRESS` lines (Vmax): step 200 1.48e-7 m/s (t 1.0e5 s, dt 676 s), 400 1.61e-7, 600 1.23e-7, 800 8.7e-8, 1000 3.8e-8, 1200 2.5e-8, 1400 2.0e-8, step 1600 1.65e-8 m/s (t 7.9e5 s = 9.1 days, dt 6,062 s, 2.88 s per step). Max slip rate peaked near step 400 and is DECAYING, 5 orders of magnitude below the 1e-3 stop; whether an event comes inside nstep 6500 / the 21,600 s cap is not known. The wall cap stands.
    *Proposal 4, written before any Vista job is submitted (conductor 20, 2026-11-17 18:20 CST): scale test on Vista (TACC, CPU partition `gg`, 144 cores per node) under the allocation the owner named (code deliberately not recorded here; owner decision of 2026-11-17 on this row, commit 97a23bd). Question to answer with measurements, the owner's: "just need more cores to scale?"* **Build** (spike branch only, from `spike-blr` 7d469dc, a copy of the build recipe adapted to the Vista modules; real-double PETSc with MUMPS must be found by `module spider`, else PETSc is built under `$SCRATCH`; build and run under `$SCRATCH`, never `/work`; heavy compiles in a batch or `idev` job, not on the login node beyond what TACC permits). A `vista` machine target in `install.eqquasi.sh` is merge-bound and OWNER-HELD (rule 1): not added to any merge-bound branch. **Correctness first:** bp1002 small at 8 ranks, exact, against the local exact result with the 1e-9 comparator; in-plane columns must pass; the out-of-plane noise columns (known 1e-16 to 4e-14 relative, rows above) are reported separately, not as a pass or fail. **Ladder on wide** (`bp8.qdc.gs.10`, 40 aseismic steps each, wide template): exact MUMPS and b (single precision + BLR 1e-8 + Fischer 2/10, rtol 1e-14, runtime options only) at 32, 64, 144 ranks (one node) and 288, 576 ranks (2 and 4 nodes); `-mat_mumps_icntl_14 100` from 64 ranks up. Recorded per run: setup, s/step, peak RSS per rank, and for exact the factor and the per-step solve phases separately, plus assembly/RHS, so the answer separates factorisation, triangular solves and assembly. Wide results are also compared to the local 32-rank exact (`runs/20261117_c18-batchC/` `e1`) at 1e-9 in-plane. **Report:** strong-scaling efficiency by phase against the 32-rank rung, and the rung where more ranks stop helping. **SU budget:** the `gg` charge rate must be confirmed from the TACC Vista user guide BEFORE the first submit; if it is charged per node-hour (1 SU per node-hour assumed here, unconfirmed), the ladder is about 9 node-hours per solver at a quarter to half an hour each, so about 10 SU for both solvers plus build and the correctness case, about 30 SU with a 3x margin; **hard ceiling 150 SU for the whole test** unless the owner raises it; if the rate is per core-hour or the estimate exceeds 150 SU, nothing is submitted and the owner is asked. The running SU tally is kept in the job log (`runs/`), not on this board. Spike scope: no merge-bound code, no default changed, no allocation code in any commit, PR or file in the repo.
    *Conductor 20 hand-off, 2026-11-17 18:18 CST (stopped at the tool-call cap, about 80 on the coordinator's count; times from `date`, state from `ps`, git and PRs).* Landed: #151-#155, #157 (rules 24-25, 11c, 23a-b in #153; reproducibility result; corrected probe trace; Vista proposal). Owner decisions after this row's proposals: promotion stays with the owner (commit 7ea0fdd); "promote 1" (commit f2892eb, PR #158): `par.solver = 3` and `src/solveTimeLoopPETScDD.f90` agreed, stack #76, #77, #82, #83, #85 lands through gated merges in stack order, not a default change, not retiring solver 1 or 2, nothing under (h), no other option promoted; **the stack landing was NOT started by this conductor**. **Wide event probe, STILL RUNNING:** `scratch/bench/c20_probe.sh` PID 544184 (ppid 1), started 14:28:44, last line step 4800, t 0.23905E+07 s, dt 0.12362E+05 s, Vmax 0.80890E-08 m/s; no event; Vmax peaked near step 400 (1.6e-7 m/s) and has been flat at about 8e-9 since step 4400; ends at `nstep` 6500 (about 19:35) or the 21,600 s cap (20:28), `runs/20261117_c20-widevent/DONE` on finish; harvest: final step, Vmax, `PROGRESS` trace, Seconds per step; report "no event reached" if so; the full-comparison estimate is written only if an event came. **Queued:** `scratch/bench/c20_wide12.sh` PID 609517 (ppid 1), waiting on the heavy lock for the wide RHS-load timing (spike-s2t-12 d78d822, 1.24.14 binary in worktree agent-a6be87c1c2e159cba, sparse then dense, `runs/20261117_c20-wide12/`, `DONE`); the driver sets inner and outer timeouts (3600 s, 3700 s). **Vista:** proposal 4 above is merged (#157); recon (read-only, 9 tool calls): `gg` charges 0.33 SU per node-hour (TACC Vista docs, "Production Queues"; billed nodes x max(wall h, 0.25) x rate), partition up, `mumps/5.8.0` and `netcdf/4.9.2` modules exist; **CORRECTION of that recon: the sources DO need PETSc** (`solveTimeLoopPETScDD.f90`, 61 PETSc references; the local binary links conda PETSc 3.25.5 with MUMPS and scalapack), so the build needs a real-double PETSc with MUMPS in single and double precision (module if one fits, else PETSc 3.25 under `$SCRATCH` with `--download-mumps --download-scalapack` in a batch job; exact-only first if single precision cannot be had, said on this row), from spike-blr 7d469dc as branch `spike-vista-1`. A build specialist (agent id ac0ff35e5270be83c, dispatched 18:15 with the corrected brief, stop at 30 tool calls) may still be running or may have stopped with Vista job ids in its report: **check it before dispatching another** (collision: the Vista `$SCRATCH` build directory and the SU tally `runs/20261118_vista/su_tally.txt`); the allocation code is in the specialist's brief only and never in the repo; hard ceiling 150 SU; ladder order exact then single-precision + BLR + Fischer, GAMG CG only if SUs and time remain; no new spike lines outside the owner's ranking. **Rules lessons:** landed (#153). Worktrees kept: `agent-a6be87c1c2e159cba` (1.24.14 binary the queued run needs), `c20-board` (this branch), the listed older spike worktrees; reap `c20-board` after this PR merges.
    *Conductor 21, 2026-11-17 19:40 CST (tool calls 1-77 of 100; times from `date`, state from `gh`, `ps`, `git`).* **Stack landed in order, each on green CI of its own head (rule book method `--squash`):** #76 (76a0ca1, runs 43541576770 and 43541576780), #77 (49b1ecb, 44207459331 and 44207459168), #160 (271b21f, 44209672563 and 44209672401; replaces #82, which GitHub auto-closed when #77's merge deleted its base branch, and cannot be reopened after a force-push: retarget the next PR to master before deleting a base), #83 (ceebc6d, 44213402682 and the paired run), #85 (6d0c9a0, 44214274926 and the paired run); #158 and #159 (aaf427d, run 44208708427) are the board PRs. Master is 6d0c9a0, `EQQUASI_VERSION` 1.24.4, last tag v1.22.0. Landing script and logs: `runs/20261117_c21-landing/`. **Not a default change; solvers 1 and 2 stay; nothing under (h); the option is called "distributed direct".** Rule 3a note for the next gate: an earlier full tier forced solver 3 by a throwaway one-line edit (`dict(over, solver=3)` in `tests/e2e/test_benchmarks.py` `run_case`), no test option does it.
    *Release cycle (owner 2026-11-17 "/release to lock this promotion", full tier, full cycle), state:* **(1) Audit, done on 6d0c9a0.** Code audit (read-only): 0 BLOCKER, 0 MAJOR, 7 new MINOR, previous 9: 2 fixed, 1 changed, 6 hold; report in `runs/20261117_c21-release/audit_code.md` (quote it in the release note). Rules audit: V1/V2 Major (the fast-tier test skips with no binary and CI runs the fast tier before the build and never reads skips; rule 3a's grep for the word "binary" misses "no bin/eqquasi-..."), V3, V4 Minor, V5 Major by omission (`runInfo.json` lacks memory, SHA, compiler, MPI, PETSc and MUMPS versions, binding, load; `src/library_output.f90:672-700`); six rules unenforceable as written; report in `runs/20261117_c21-release/audit_rules.md`. **(2) Fix, in flight:** #162 `fix-dd-netcdf-inc` (src/makefile:200, `${NETCDF_INC}` missing on the distributed direct compile rule; breaks every machine whose netCDF is not beside PETSc; reproduced on Vista; v1.24.5; merge watcher PID 1478322, ppid 1, `scratch/_logs/watch162.out`); #161 `fix-skip-gate` (the skip gate: binary-absent skip fails, CI order, `tests/skip_gate.py` with allow-list of one entry, a PETSc-less build; my brief had also allow-listed the missing gfortran and MPI-wrapper skips, which contradicts rule 3a, so I removed those at f44fb5e and followed the rule book; audit done (`runs/20261117_c21-release/audit_pr161.md`): 1 MAJOR, `tests/skip_gate.py:53` reads only the last log line for the skip-count check, so trailing output disables it (reproduced); 4 MINOR (allow-listed "built without PETSc" text also covers a missing binary at `tests/e2e/test_benchmarks.py:384-387`; the allow-list header contradicts rule 3a on absent reference data, which the gate now fails at `test_benchmarks.py:80,97,126,162,176` and CI may go red on; `-rs` drops the FAILED short summary; CLAUDE.md needs a build-first note). Next: a fresh test-owner agent fixes the MAJOR and the missing-binary and data-absence MINORs on `fix-skip-gate` (CI result of f44fb5e decides the data-absence question), re-audit of that delta only, then merge by hand with `gh run watch <id> --exit-status && gh pr merge 161 --repo <origin> --squash --delete-branch`). V5 and a perf-record rule are proposals below, not code yet. **(3) Refactor and (4) release: not started** (refactor design goes on this row before code, after the release; tag through the release engineer with the audit quoted).
    *Proposal 5 (rule 1; for the owner, not landed): rule 26, "every performance record carries memory, scaling, per-step speed and its machine".* Result fields: seconds per step (`runInfo.json` `seconds_per_step`, steps completed, factorization kept separate), memory per rank (maximum over non-empty `rss.*` rank files, plus the sum), scaling (two or more rank counts, or "no scaling claim"; speedups are paired ratios). Provenance fields, borrowed from the EQdyna rules 6 and 6a (read-only checkout): git SHA of a clean tree and version, host, CPU model, logical cores, installed memory, compiler, MPI, PETSc and MUMPS versions, `par.solver` (3 named "distributed direct"), `PETSC_OPTIONS`, ranks, threads per rank, binding or CPU list (placement packed or spread), host load before and after, repeat count and range; an absolute figure from a shared host is labelled contended. Check: a harvest script refuses a figure with a missing field, and `runInfo.json` gains the missing fields (V5; a src change, one specialist, after the owner agrees). Until then every record under `runs/` states those fields in a `provenance.txt` (`scratch/_logs/provenance.sh <out> <binary> <ranks> <binding>` writes them; uncommitted helper, a new committed script is a rule 1 proposal). No new file or parameter in EQquasi is added by this proposal.
    *Wide event probe, harvested (c20 proposal 1; `runs/20261117_c20-widevent/`, PID 544184 exited 19:32:27 rc=0, 6500 steps in 18,219 s wall):* exact distributed direct (solver 3), wide 10 m BP8 gs, 32 ranks, one rank per core, host load 2.27 before and 38.86 after (shared, so the s/step is contended), AMD EPYC 7532 32-core, 64 logical cores (`runInfo.json`). Final step 6500, t 3.2405e6 s, **max slip rate (the `Vmax` column of the `PROGRESS` lines) 8.52e-9 m/s: no event reached** (stop threshold 1e-3 m/s; Vmax peaked at 2.46e-7 m/s early and stayed near 8e-9 m/s from step 4400); `runInfo.json`: 2.771 s/step, factorization 188.8 s, peak per-rank value in the `rss.*` files 6,849,112 as written (units as the harness writes them, 32 files). Estimate of the full comparison cost is not written (no event). `c20_wide12.sh` (PID 609517, ppid 1) took the heavy lock at about 19:33 (`runcase_c20w.sh` PID 1481761); output `runs/20261117_c20-wide12/`, `DONE` on finish, harvest it next.
    *Conductor 22, 2026-11-18 (state at master bee60f1, v1.24.5): #162 (edaac9e) and #161 (bee60f1, skip gate reworked: count read from the anchored summary line, data-absence skips reported under rule 3a, missing binary fails) merged on green CI (runs 44216372495, 44217953810). Delta audit 6d0c9a0..bee60f1 (`runs/20261117_c21-release/audit_delta.md`): 0 blocker, 1 MAJOR, 2 minor. The MAJOR is for the owner: skips with reason "no reference at ..." (`tests/e2e/test_benchmarks.py:80`, 10 in the full tier, the pending bp1002 zone gold) are not on `tests/skip_allowlist.txt`, so `tests/skip_gate.py` exits 1 on a full-tier log although rule 3a says absent reference data is reported, not failed; no allowlist line was added (exemption is the owner's).*
    *Release gate on bee60f1, MEASURED (`runs/20261117_c21-release/{full_A,full_B}.out`, host cotopaxi, AMD EPYC 7532, 64 logical cores, shared): arm A plain 90 passed, 45 skipped, 0 failed, 3:14:55; arm B `par.solver = 3` forced (throwaway edit, reverted) 90 passed, 45 skipped, 0 failed, 1:40:42. The 45 skips are 35 data-absence on the allowlist and the 10 zone-gold ones above. Complete cycles against gold with solver 3 (arm B, `exit_reason` stoptag, `runInfo.json`): bp5 2000 m 4483 steps, 2 ranks, 0.414 s/step, factorization 7.1 s; bp1002 2500 m 3821 steps, 3 ranks, 0.174 s/step, 4.2 s; bp5 kink 4876 steps, 2 ranks, 0.409 s/step, 7.2 s.*
    *Metric table, MEASURED, same-script, contended host (load 6 to 13 with a foreign 100% process; `runs/20261118_c22-metrics/{metrics.csv,provenance.txt}`, 1.24.5 bee60f1, 300 steps, unbound ranks, `rss.*` per rank, no scaling claim beyond these rank counts). s/step at 8 ranks, solver 1 / 2 / 3: bp5 (204,228 equations) 0.534 / 0.564 / 0.129; bp1002 (127,221) 0.452 / 0.454 / 0.098. Peak RSS per rank, max / sum over ranks (MB), bp5: solver 1 684 / 3453, solver 2 926 / 4058, solver 3 607 / 3643; bp1002: 531 / 2820, 594 / 3071, 383 / 2818. Solver 3 ladder (ranks: s/step, max RSS MB, sum MB), bp5: 2: 0.426, 1233, 2382; 4: 0.193, 760, 2775; 8: 0.129, 607, 3643; 16: 0.0877, 343, 4449 (2 to 16 ranks: 4.9x for 8x cores, 61% efficiency); bp1002: 2: 0.241, 897, 1747; 4: 0.142, 574, 2089; 8: 0.0977, 383, 2818; 16: 0.0571, 292, 3715 (4.2x, 53%). Not a VERIFIED row: same-script, shared host. Wide not run in the table (build 2 to 3.6 h at 32 ranks; the 32-rank s2t probes of the spike took 0.118 and 0.144 s per column under load 39, `runs/20261117_c20-wide12/`, harvested).*
    *Release v1.24.5, DONE 2026-11-18 (tag object cf660eb, peels to bee60f1, https://github.com/dunyuliu/EQquasi/releases/tag/v1.24.5; CI run 44218684950 `success` on bee60f1; audits quoted: `audit_code.md` + `audit_delta.md`; release body is the note, copy in `scratch/_logs/rn_v1.24.5.md`).* Stranger clone (`scratch/stranger_v1.24.5/`, `env -i`, empty HOME): `bash install.eqquasi.sh -m conda-linux` built `bin/eqquasi-1.24.5`, `create.newcase` and `case.setup` ran, fast tier 302 passed, 135 deselected, 0 skipped. Two limits, stated: (1) the README's `conda env create -f environment.yml` failed on this host with "prefix already exists" (`eqquasi-petsc` exists), so it was proven in a scratch prefix and the build ran in the existing env, as CLAUDE.md prescribes; (2) `bash run.sh` (about 51 min) was not run in the clone. Open for the owner: the skip-gate exemption (10 zone-gold skips), rule 26, V5 `runInfo.json` fields (a src change), the delta MINORs. Not VERIFIED: no independent oracle beyond gold at matched resolution for the metric table. Next: refactor design on this row (owner: after the release), Vista ladder when job 1150265 starts.
    *Vista (scale test, branch `spike-blr` worktree stays spike-only):* PETSc 3.25.5 (real, double, MUMPS in c, d, s, z precisions with scalapack, metis, parmetis, ptscotch, openblas) is built under `$SCRATCH/eqq_vista/petsc-prefix` (job 1150242, 9 min, FAILED only at `netcdf.mod` in the EQquasi compile, the #162 defect). Rebuild job 1150265 (partition `gg`, 1 node, 2 h limit) was submitted 18:46 and was still pending (Priority) at 19:36; the script `build_vista.sh` there patches the makefile after extraction, so it stays valid until #162 lands; then rebuild from the landed master commit (the ladder starts from master, not the spike). The previous build agent (ac0ff35e5270be83c) left no live process or job. The allocation code is only in `$HOME/.eq_alloc` on Vista and on the `sbatch -A` line. Ladder (bp1002 at 8 ranks against local with the 1e-9 comparator, wide at 32/64/144/288/576, 40 steps) not started. Spent so far: 0 SUs run (build job pending).
    *Owned at this hand-off (verify with `ps -o pid,ppid,args -p`):* PID 609517 and its flock 609523 (wide12), watcher PID 1478322 (#162), Vista job 1150265, agent a9c46d31de635714c (audit of #161), worktrees `gate-rel` (binary 1.24.4 built from 6d0c9a0, tier script `runs/20261117_c21-release/gate_rel.sh` was stopped before it took the lock because the final commit will include #161 and #162: rebuild on the final master and rerun both arms, A plain and B with solver 3 forced, under `flock .../heavy.lock`), `c21-restack`, `c21-board2` (branch of #162), `c21-161`, `c21-hand`, the agent worktrees of the three finished specialists. Wake: none armed. Next for the successor, in order: merge #162 (watch), audit verdict on #161 and merge, restart the gate on the final master, harvest wide12, Vista rebuild and first ladder rung, the three-metric table for solvers 1, 2, 3 on bp5 and bp1002 (8 ranks), release cycle steps 2-4 and the stranger clone, refactor design on this row.
    *Conductor 23, 2026-11-18 01:40 CST (tool calls about 20): #165 merged as f93da64 (CI run 44258192968 `success` after a rerun: the first attempt hung 18 min in "Install dependencies" on the hosted runner, as did the master run 44257031416 for #164's merge commit; both were cancelled and rerun, the master rerun was still in its smokes at merge time and is not yet read). Vista: job 1150265 cancelled (queue `gg`, 1 core, 2 h, PENDING Priority about 7 h; `sbatch --test-only` gave start estimates `gg` 2026-11-20 04:26, `gh` 2026-11-19 11:44, `gh-dev` 2026-11-18 03:36 for 1 core and 1.5 h; 242 jobs pending and 64 running in `gg`, so this was the queue, not the request); the PETSc prefix is already built and the EQquasi compile needs one core for under an hour, so job 1150931 (same script, `-p gh-dev`, 1 h, `$SCRATCH/eqq_vista/build_vista_dev.sh`) replaces it, scheduler estimate 02:06 CST. The `gh`/`gh-dev` nodes are the same Grace aarch64 CPU as `gg`; the ladder rungs that need 144 ranks on one node need `gg` (144 cores per node; `gh` has 72), whose start estimate is beyond this run's budget, so those rungs may only be reachable across two `gh` nodes (the 288/576 rungs likewise). SUs spent: 0 so far. Housekeeping: worktrees `gate-rel` (case outputs under its `scratch/` were gate scratch, not cited by any board path), `c21-restack` (5 commits, abandoned; tip of branch `c21-restack-tmp` was 4bad7f1, deleted), `c21-board2`, `c21-161` (branch `c21-fix-skip-gate` kept: 2 commits superseded by #161), `c21-hand`, `c22-board` reaped; local branches `fix-dd-netcdf-inc`, `board-c21-1`, `board-c22-2` deleted after their PRs merged. Refactor design: below.*
    *Conductor 23, 2026-11-18: REFACTOR DESIGN for the owner (design only; no code written; read-only code read of master f9b6811 by a design specialist, claims below re-checked by me against the cited lines). Reading of the owner's 2026-11-17 text: one distributed direct time loop that new solver options plug into, behaviour-preserving, no new user-facing name.*
    **What a solver option needs from the loop** (from the spike diffs against master): (1) options read at the start of setup (`PetscOptions*`); (2) setup in three sub-steps: matrix (type AIJ or MATIS, local-to-global map, preallocation, `src/solveTimeLoopPETScDD.f90:455-471`), post-assembly (near-null space, after :533), KSP/PC (types, PC calls, `KSPSetFromOptions`, :537-549); (3) a guard that accepts or refuses a KSP/PC pair, plus the labels written to `runInfo.json` (:557-564); (4) access to the factor after `KSPSetUp` (the `MatMatSolve` timer and the slip-to-traction operator); (5) per step: warm start, `KSPSolve`, convergence check, iteration count (:635-662); the slip-to-traction branch replaces the solve AND the traction pair (`ddBoundFtKu`, :703), so a solve-only interface is not enough; (6) diagnostics (residual probe, `EQ_KSP`/`EQ_WALL` lines); (7) teardown that destroys what the option created (:849-860; the spikes leak theirs). Correction to my brief: `spike-blr` 7d469dc holds MATIS+BDDC, plain KSP, per-tag warm start, symmetry check and a `MatMatSolve` timer, not single precision or BLR; those are runtime PETSc/MUMPS options (board line 274) that master's guard refuses (:557-562: only KSPPREONLY + PCCHOLESKY).
    **Duplicated today** (line ranges; MUMPS / PETSc / distributed loop): step head 78-109 / 537-568 / 587-613 (about 30 lines identical but the rank guard); `ndout` history 111-126 / 570-585 / 617-633; solution gather by `iiTag` 165-183 / 670-688 / 681-701; step tail incl. 7 identical `globaldat` lines 197-213 / 702-718 / 740-756; netCDF schedule 215-232 / 720-737 / 758-773; PROGRESS line 237-244 / 744-755 / 775-786; RUN SUMMARY + `output_run_metadata` about 45 lines each 250-292 / 761-802 / 801-847; solve-failure abort 153-160 / 630-637 / 651-656. About 190 of the 218 body lines of the solver-1 loop recur in the solver-2 loop. Hidden coupling (verified): `solveTimeLoopMUMPS.f90` also holds `exitCriteria` (:296), `getScalarOnFaultQuant` (:362), `bound_load` (:372), `bound_ft_ku` (:464), `initOnFaultKinematics` (:518), called by solvers 2 and 3 (distributed loop :437, :440, :613); retiring or renaming that file breaks them until the helpers move. The distributed loop's `contains` block (:862-1434) shares host variables (`nBE`, `beEl`, `beEs`, `fvec`, `parr`, `nLocF`, `uloc`) that are not arguments.
    **Seam.** The toolchain allows it (gfortran, `-cpp`, no `-std` flag; the code already uses F2008 `newunit`); the code has no derived types or procedure pointers today, so this is new style, to be accepted by the owner. Shape: (a) a module holding the one time loop (the distributed form), owning step head and tail, output schedule, PROGRESS, RUN SUMMARY, the `iiTag` gather and the five shared helpers, and mentioning no PETSc type; (b) an abstract driver type with deferred bindings: options, setup-matrix, after-assembly, setup-KSP, guard, after-factor, solve-tag, traction-tag (default `ddBoundFtKu`), diagnostics, labels, teardown; the default driver is today's KSPPREONLY + PCCHOLESKY + MUMPS byte for byte; a new option extends it and overrides only what it needs; (c) a state type that holds what the contained procedures share through the host today. Setup of ownership and numbering (:124-408) is not solver-specific and stays outside the driver.
    **Staged steps** (each gated on the result gate and the three metrics before and after; a step that changes any output bit is bisected against the step-0 baseline and never gets a tolerance bump). Step 0, no code: solver 3 at master on `test.bp5.qdc.2000`, `test.bp1002.qdc.zone.2500`, `test.bp7.qdc.a.10`, `test.bp8.qdc.gs.10` and the 8- and 12-rank `z_and_corner_blocks` cases, ranks 1, 4, 8: store all output files and metrics as the bit-level baseline (the tier's own comparator, `tests/e2e/test_benchmarks.py:423-427` DD_RTOL 1e-10, DD_DISP_RTOL 1e-6 against solver 2, is looser than "identical", so it cannot be the refactor gate alone). Step 1: move the five helpers into a new or existing module (purely internal; `src/makefile` object lists per machine). Step 2: share the output/summary blocks across the three loops (purely internal; MUMPS loop keeps its own format; stdout minus times and `runInfo.json` byte-diffed). Step 3: state type, contained procedures become module procedures (purely internal; highest risk: a missed host variable compiles silently if `globalvar` has a same-named global). Step 4: abstract driver with only the default driver; matrix, KSP chain, guard and per-step solve behind bindings (purely internal). Step 5: the distributed loop is the one loop; solvers 1 and 2 keep their files and call the shared routines (purely internal). Step 6, owner-held: first real option as a driver extension (MATIS/BDDC or slip-to-traction), because it brings option names. Gate for steps 1-5: bit-identical output files vs step 0, `-m e2e_fast`, the fast tier, the `test_distributed_loop_matches_petsc_loop` e2e group, and the metrics: peak RSS per rank and summed (`ddPeakRSSkB`, already printed), s/step at 2/4/8/16 ranks (`runInfo.json` `seconds_per_step`, bp5 and bp1002 baselines in the metric table above), factorization seconds; machine cotopaxi (2 x AMD EPYC 7532, 64 logical cores, shared; load recorded) plus the PETSc, MUMPS, compiler and MPI versions in the provenance file (gap from the release records, closed in step 0 without a new committed file).
    **Risks:** (1) `itag` and the `globalvar` arrays are read by `ddBoundLoad`/`ddBoundFtKu`, so moving blocks must not reorder their reads and writes; (2) PETSc object lifetime: `l2g` belongs to `xvec` (:423), `bvec` and `Amat` borrow it; a MATIS driver needs a world-communicator copy (the ghosted Vec's map is on `PETSC_COMM_SELF`); every collective call (`KSPSetUp`, `KSPSolve`, `MatAssembly`) stays on all ranks (the rank-0 loop hung once on an `if (me==0)` guard, `solveTimeLoopPETSc.f90:513-517`); (3) bit-identity: MAX/MIN reductions are exact, SUM reductions (`totMomRate`) keep call order and communicator, and cross-module inlining under `-O3` can change last digits inside a rank; equation numbering is not touched (it is why solver 3 differs from solver 2 at round-off); (4) the makefile has per-machine object lists and `HAVE_PETSC` guards, so a new module file goes on every branch and non-PETSc machines must still link. Not run: no test or build was run for this design. Next: step 0 baseline needs a heavy-lock slot on cotopaxi; code only after the owner has seen this on master (purely internal steps 1-5 may start after that, adding no name).*
    *Proposal 5, written before any ladder job is submitted (conductor 23, 2026-11-18 01:50 CST; amends Proposal 4 where the measurements since differ).* **Facts found today:** (1) charge rates from the TACC Vista guide: `gg` 0.33, `gh` 1.0, `gh-dev` 1.0 SU per node-hour, billed per node with a 0.25 h minimum per job, so a job costs nodes x max(hours, 0.25) x rate; (2) the `gg` queue is unreachable inside this run: 242 pending, 64 running, `sbatch --test-only` start estimate 2026-11-20 04:26 for one core; `gh` 2026-11-19 11:44 for one node; `gh-dev` (limits: 8 nodes, 2 h, 1 running and 3 submitted jobs per user) starts within minutes to two hours; (3) a GH node has 72 cores (one Grace CPU), a GG node 144 cores; the wide model at 32 ranks sums to about 180 GB peak RSS locally (`runs/20261117_c18-batchC/`), more than one GH node holds, so no wide rung fits on one GH node; (4) the first two Vista builds failed for build-script reasons only: 1150242 on the `netcdf.mod` defect (#162, fixed on master), 1150931 because the Vista makefile block of the spike had no `OBJ_PETSC`/`PETSC_DEFINE` and no scotch/esmumps libraries (the link stopped at `esmumpsv`); fixed in the Vista-only build script (job 1150956 pending), nothing merge-bound. **Plan:** one 8-node `gh-dev` allocation, 2 h, runs the rungs serially on subsets of its nodes (`$SCRATCH/eqq_vista/ladder`, script `runs/20261118_vista/ladder_job.sh`, no allocation code in it): bp1002 at 8 ranks on one node (300 steps, against the local solver-3 result of the c22 metric table at 1e-9, in-plane columns pass or fail, out-of-plane columns reported apart); wide, 40 steps, exact distributed direct (solver 3) at 32 ranks (4 nodes x 8), 64 (4 x 16), 144 (4 x 36), 288 (4 x 72), 576 (8 x 72); the one-node 144-rank rung of Proposal 4 is dropped because only `gg` has 144-core nodes (reported as a deviation, to be run if a `gg` slot opens before the budget ends). Layouts spread ranks over 4 nodes at the low rungs to stay under the node memory, which is a change of node count between rungs, stated in the table; the node memory is recorded from `free -g` in the job (not yet known; the first line of `run/hardware.txt` and each rung's start line). Matched local reference: wide 40 steps, solver 3, 32 ranks, cotopaxi (`runs/20261118_vista/local/wide40_np32`), run under the heavy lock; Vista rungs are compared to it at 1e-9 in-plane. Recorded per rung: factorization, assembly and per-step solve separately, peak RSS per rank and summed, strong-scaling efficiency against the 32-rank rung, machine and hardware in the EQdyna layout (`run/hardware.txt`: nodes, CPU, memory, kernel, modules, PETSc and MUMPS versions). **SU budget:** the ladder allocation is at most 8 nodes x 2 h x 1.0 = 16 SU; two build jobs so far cost under 1 SU each (1150931 ran 19 s: 0.25 h minimum); expected total under 20 of the 150 ceiling; the tally is in the job log, not here. A rung that runs out of memory or time is void, logged, and not retried at a different shape without a new proposal. **Not in this run unless time remains:** the single-precision + BLR + Fischer arm (it needs the spike's guard bypass, so it is spike-tarball only; one more allocation of at most 16 SU).*
    *Conductor 24, 2026-11-18 02:23 CST (tool calls about 30; budget read as wall clock to 2026-11-19 16:20 CST, the SU ceiling of 150 is separate; times from `date`, state from `ps`, `sacct` and `gh`).* **#168 merged** (579510d). **Release-notes provenance corrected in place** (GitHub release v1.24.5, notes only, tag still `cf660eb` on `refs/tags/v1.24.5`, never moved): read from the binary (`ldd`, `readelf -p .comment`: `GCC: (conda-forge gcc 15.3.0-5) 15.3.0`) and from the env (`mpirun --version` Open MPI 5.0.10, `conda list`: petsc 3.25.5 real, mumps-mpi 5.8.2, openmpi 5.0.10, gfortran 15.3.0; libgfortran 16.2.0 at run time), `bin/eqquasi-1.24.5.cfg` gives `--bind-to none --mca btl self,sm --mca pml ob1`. The metric table's machine line now names that toolchain and carries a dated correction line; the numbers are unchanged. The wrong labels came from `runs/20261118_c22-metrics/provenance.txt`, which printed the system PATH compilers (Ubuntu gfortran 11.4.0) because its script did not activate the env; that file is left as recorded. The board itself carried the error only in the conductor 23 hand-off, which already says so. Worktree `agent-a07d3a48124b0f9b0` (locked, branch `worktree-agent-a07d3a48124b0f9b0` at 6d0c9a0): status clean, 6d0c9a0 is contained in `origin/board-c21-1`, no board or log line cites it; not mine, left in place (locked). **Vista:** build 1150956 COMPLETED in 22 s (PETSc prefix already built; source md5 of `solveTimeLoopPETScDD.f90`, `globalvar.f90`, `read_input.f90` equal to bee60f1; binary `eqquasi-1.24.5`, `ldd` shows no missing library, GCC 14.2, Open MPI 5.0.5, netCDF 4.9.2, PETSc 3.25.5 and its MUMPS), BUILD_OK printed. The detached chain did not submit: its `grep -c BUILD_OK` counts 2 (the `+ echo BUILD_OK` trace line and the echo) and tested for 1, so it exited with "no BUILD_OK" (a defect in a local-only script, no SU lost). **Ladder submitted by hand at 02:20 CST, job 1150984** (`gh-dev`, 8 nodes, 2 h, at most 16 SU, `runs/20261118_vista/ladder_job.sh`); detached harvest PID 2275470 (`scratch/_logs/vista_harvest.sh`) copies finished rungs to `runs/20261118_vista/ladder_out/`. Queue choice, from the TACC Vista guide (fetched today): `gh-dev` and `gh` are Grace-Hopper nodes, 72 Grace cores each, 1 SU per node-hour (`gh-dev`: 8 nodes, 2 h cap, 1 running and 3 submitted jobs), `gg` is Grace-Grace, 144 cores, 0.33 SU per node-hour; the ladder runs CPU-only on the Grace cores of the GH nodes (the solver has no GPU code, the Hopper GPUs idle) because `gg` has no start inside the budget (estimate 2026-11-20 for one core, outside 2026-11-19 16:20), so the SU rate seen is 3x what `gg` would cost and the 144-core one-node rung is not reachable. **Refactor step-0 gaps closed, MEASURED** (`runs/20261118_step0/rerun/`, `step0b.sh`, `compare.py`, comparison tables `compare_pass1.csv` and `compare_pass2.csv`; same binary md5, same env, same host cotopaxi, contended, heavy lock): (1) all 12 baseline cases rerun: at 1 rank every result file is byte-identical to the baseline except `runInfo.json` (run timestamp and timings), 35 of 36, 28 of 29, 35 of 36 and 38 of 39 files for bp5, bp1002 zone, bp7 and bp8; at 4 and 8 ranks they are not: 13 to 26 files differ per case (text outputs and the `disp` and `fault` variables of the `.nc` files), largest difference per file class: station and cplot text columns 1e-11 to 1e-19 absolute except `cplot_EQquasi.txt` at 9.8e-4 absolute (column scale not checked) and `global.dat` at 5e2 to 8e2 on entries of size 1e18 (1e-16 relative), `.nc` data 1e-17 to 1e-39 absolute. (2) The z-and-corner cases of the design: bp1002 zone at 12 ranks (blocks (x, y, z) = 3, 2, 2, read from its log), twice (a, b): factorization 2.74 and 2.71 s, 0.0975 and 0.0896 s per step, peak RSS 430 and 418 MB per rank max, 4097 and 4092 MB summed; bp8 gs.10 with the PW well (`par.fluid_src = 2`, `par.fluid_q0 = 0.0015`, "well index" line printed, 8 ranks) twice: factorization 0.178 and 0.177 s, 0.00805 and 0.00812 s per step, 94 MB per rank max, 712 and 716 MB summed. a versus b differ in 15 of 29 and 23 of 39 files respectively at the same scale as above. The bp7 and bp8 gs 8-rank layouts of that test are the existing np8 cases. **What "identical" can mean for the refactor gate** (the bar is the owner's): the same binary on the same input already differs from itself from 2 ranks up, so a byte gate holds only at 1 rank (all files except `runInfo.json`); at 2 ranks and up the usable gates are the 1e-9 comparator (the observed rerun-to-rerun spread above is 6 orders of magnitude under it) or a bound set from the spread above. The 1 rank gate alone does not exercise halo exchange or block corners; the 4, 8 and 12 rank cases would be gated on the comparator against the step-0 outputs. The void first pass of the PW arm (my script split a space-containing argument, rows `CREATE_FAIL`, `EXTRA_EDIT_FAIL`) is kept in `rerun/void_space_split/`.
    *Proposal 7, written before it runs (conductor 24, 2026-11-18 02:52 CST): full wide slip-to-traction build with the sparse right-hand side, 32 ranks, 40 steps (spike measurement, not for merge; the F1 stop-step finding stays open and is not exercised by 40 steps).* Binary `spike-s2t-12` d78d822 (1.24.14, worktree `agent-a6be87c1c2e159cba`), `scratch/bench/c24_s2tfull.sh`, output `runs/20261118_c24-s2tfull/`, options `-eq_spike_log -eq_s2t_build -eq_s2t_sparse -eq_s2t_nbat 32` (width 32 was the fastest sparse width measured, 0.104 to 0.114 s per column on a contended host). Build estimate: 61206 columns x about 0.11 s = about 6,700 s (1.9 h) at 32 ranks, plus the 40 steps; one heavy-lock hold, inner cap 21600 s. Outputs compared at 1e-9 with `scratch/bench/cmp_c11.py` against the matched exact solver-3 reference `runs/20261118_vista/local/wide40_np32` (1.24.5, same parameters except the binary; the compared-file count and fail count printed as is). Recorded: build seconds, seconds per step, peak RSS per rank and summed (`rank_rss.sh` wrapper), machine cotopaxi 2 x EPYC 7532, host load before and after (contended, so indicative). Falsifiers: any file over 1e-9, build over 3 h, or peak RSS summed above 1.5x the exact reference. Break-even against exact moves by arithmetic only until this lands.*
    *Proposal 6, written before it runs (conductor 24, 2026-11-18 02:23 CST), after the exact ladder is harvested: single precision + BLR + Fischer on Vista as a spike measurement.* The spike-blr runtime options (single-precision MUMPS preconditioner, BLR 1e-8, Fischer 2/10, rtol 1e-14) are refused by master's guard at `solveTimeLoopPETScDD.f90:557-562`, so the build is the spike tarball (`spike-blr` 7d469dc, the Vista makefile block as for the exact build), runtime options only, nothing merge-bound. One allocation of at most 16 SU, wide 40 steps at 32 and 144 ranks (the two rungs with a local matched reference or a Vista exact rung), compared at 1e-9 to the same-allocation exact rung of the ladder; recorded as for the ladder (factorization, per-step solve, peak RSS per rank and summed, iterations per solve, machine and hardware). Falsifier: any file over 1e-9, iterations per solve above 3, or the variant slower than the exact rung of the same node count. Not started before 1150984 is harvested and its SUs are tallied.
    *Conductor 23 hand-off, 2026-11-18 02:10 CST (tool calls about 75; master 4d85f01 after #165, #166, #167; times from `date`, state from `ps` and `squeue`).* **Local matched reference for the Vista wide rungs, MEASURED** (`runs/20261118_vista/local/wide40_np32`, solver 3, bp8.qdc.gs.10 wide params of `runs/20261117_c18-batchC/`, 40 steps, 32 ranks, binary 1.24.5 built from f93da64 whose src equals bee60f1; cotopaxi, load 5.8 before and 38 after, shared): 3,523,272 equations, factorization 192.9 s, 5.45 s/step, time loop 218.1 s, peak RSS 6499 MB largest rank and 177,630 MB summed, rc 0, wall 7:11; outputs `result/cycle0/{disp,fault}.{00001,00040}.nc` (tar copy `runs/20261118_vista/ladder/ref_wide40_np32.tgz`). **Refactor step 0 baseline, MEASURED** (`runs/20261118_step0/{metrics.csv,provenance.txt}` plus the 12 case dirs with all outputs, solver 3 confirmed by the `KSP rtol` summary line, rc 0 in all 12, load 6 to 9 before each; same host and binary; single runs, shared host). s/step, factorization s, peak RSS MB largest rank / summed, at 1 / 4 / 8 ranks: bp5 2000 m (101 steps) 0.658, 0.198, 0.125 s; 11.9, 4.7, 3.4 s; 2103/2103, 774/2786, 550/3666. bp1002 zone 2500 (101 steps) 0.567, 0.187, 0.107; 11.8, 5.3, 3.1; 1900/1900, 714/2641, 471/3400. bp7 a.10 (101 steps) 0.629, 0.246, 0.152; 11.7, 4.5, 3.2; 2009/2009, 668/2618, 478/3542. bp8 gs.10 (200 steps) 0.0417, 0.0157, 0.00792; 0.39, 0.21, 0.17; 205/205, 113/432, 97/696. Gaps, stated: the `z_and_corner_blocks` cases of the design are not in it; no same-binary rerun yet to prove the outputs are reproducible bit for bit (a refactor gate of "identical" needs that first); the first attempt of the script ran solver 1 (my `sed` expected one space in `par.solver = `, the test compsets align it), was voided and moved to `runs/20261118_step0/void_solver1_run/`, and the script now fails a case whose summary lacks `KSP rtol`. **Provenance finding (closes the version gap, not a new file):** `runs/20261118_step0/provenance.txt` records what the conda env that builds and runs the binary has: PETSc 3.25.5 (conda-forge real), Open MPI 5.0.10, GNU Fortran 15.3.0, libnetcdf 4.10.1, scalapack 2.2.0, openblas; the c22 metric table's `provenance.txt` printed gfortran 11.4.0 and Open MPI 4.1.1 (the system PATH, outside the env) and "petsc/mumps unset", so those two lines of the release metric table name the wrong toolchain until the owner or a later record corrects them (the table's numbers stand; the label is the error). **Vista, state:** build job 1150956 PENDING on `gh-dev` (start estimate slid from 02:06 to 03:05 CST); a detached watcher (`scratch/_logs/vista_chain.sh`, log `scratch/_logs/vista_chain.log`) submits the ladder allocation once on BUILD_OK (Proposal 5 is on master, so that condition holds), or logs why not. Amendments to Proposal 5, before any ladder job runs: the 288-rank rung runs on 8 nodes x 36 ranks (4 x 72 would put an estimated 100 GB or more on a GH node of about 116 GB, unmeasured); the job script stops after the first rung if bp1002 at 8 ranks does not exit 0, so a bad build costs about 2 SU, not 16. SU tally: 1150265 cancelled pending (0), 1150931 failed in 19 s (0.25 h minimum, 0.25 SU), 1150956 pending; total under 1 of 150. Case tarball, ladder script and the Vista build script are in `$SCRATCH/eqq_vista/ladder` and `$SCRATCH/eqq_vista/build_vista_dev.sh`. CI: master run for e4340be (#166) `success` (44260867527); the runs for f9b6811 and f93da64 show `cancelled` (the first was cancelled by me after it hung in "Install dependencies", the second by the next push); 4d85f01 (#167) `success` (44261967785). **Design agent:** completed, its worktree none (read-only). **Owned:** PID 2209123 (vista_chain.sh, ppid 1); Vista job 1150956 and, once submitted, the ladder job; worktrees `c23-read` (detached f93da64, holds the 1.24.5 binary the local reference and step 0 used; keep until the refactor baseline is done) and `c23-board`; no agent alive. Wake: none armed. **Next for the successor, in order:** (1) read `scratch/_logs/vista_chain.log`; if the build failed, read `eqv_build.<id>.out` on Vista and fix the Vista-only script; (2) when the ladder job finishes, copy each `run/<rung>/case/{log,result/cycle0/*.nc,runInfo.json}` back, compare against the local reference at 1e-9 in-plane with the project's comparator, harvest the table onto this row; (3) the owner reads the refactor design; steps 1 to 5 start only after it is on master AND seen, step 0 needs the same-binary rerun and the `z_and_corner_blocks` cases first; (4) `gh-dev` start times are the only wait, so re-check `squeue` before any other plan.*
  - **CONDUCTOR 14, 2026-11-16 (autopilot; owner direction 'keep proposing, keep exploring', 3-day budget, board commit d54addf; tolerance bar 1e-9 per 0d9923b). Owner-readable paragraph first, then the measurements. Tool calls so far: ~45.**
     *Verdict on the 3-step (exact substructuring) solve, for the owner.* It is exact and passes the 1e-9 comparator (bp1002 25/25, bp5 120/120, gs10 33/33), and it does not beat exact MUMPS: on bp1002 at 8-32 ranks it needs 3.4-4.1x the memory (peak per rank 3.6-4.1x, summed 3.4-4.0x), 2.3-3.6x the setup and 1.7-2.3x the loop time; on gs10 at 16 ranks 4.6x peak memory (20.7 against 4.47 GB), 4.1x summed (261 against 63 GB), 3.3x setup (268 against 81 s), 1.6x loop (4.45 against 2.71 s per step). Every cheaper variant tried (BLR on the interface, deluxe scaling, two-level BDDC) closed negative or gained 5-40 % of the gap only. The one remaining lever is a hand-built version (MUMPS native Schur complement per rank plus a dense parallel factorization of the interface): by the estimate on this row it would sit at about 1.4x exact memory and 6x exact setup, so it could win only on loop-time scaling at 64 or more ranks where exact MUMPS stops scaling; cost: new source of 300-500 lines on a spike branch, about one specialist-day, and no memory gain. I do not recommend it before the two measured routes below are exhausted. Numbers re-derived from the raw run files by an independent audit this run; the corrections it found are applied in place above (marked 'Corrected').
     *Independent numeric audit of the conductor-13 blocks (2026-11-16, read-only, 24 tool calls):* all 36 setup/loop/peak/summed cells of the BLR table, the step-1 matrix sizes, the step-3 table and the failing-file counts re-derive from `table.csv` and the case logs; 11 text discrepancies, all corrected in the blocks above (BLR on bp1002 does compress the Schur factor by 13.5 %, 86.5 % kept, not 100 %; ratio ranges; `-log_view` percentages are of run time, not of setup; the 8.77 M entries are the largest rank; gs10 BLR figures are `EQ_WALL`, the controls `runInfo.json`; two-level BDDC '20-25x' is against all-primal, 31-37x against exact). The 1.4x / 6x / 86 GB / 8 min estimates are arithmetic from the sizes: interface 76,992 dofs, dense triangle 76,992^2 x 8 B / 2 = 23.7 GB (1.5 GB per rank at 16 ranks), Cholesky n^3/3 = 1.5e14 flop, 8 min assuming about 20 Gflop/s per rank (assumed, not measured). No test pins these figures to the raw files (gap noted).
     *GAMG levers on gs10, 16 ranks, 3 steps, rtol 1e-8 (`runs/20261116_c13-gamg-opts/`, harvest `scratch/bench/c13/harvest.py`, MEASURED, load 20-24):* base GAMG 43.5 iterations per solve, loop 40.4 s, peak 1.44 GB; two smoother sweeps 43.5 its, 47.3 s (no gain); strength threshold 0.01 40.2 its, 41.0 s (no gain); threshold 0.05 27.7 its but loop 73.2 s, setup 160 s, peak 4.13 GB (worse); aggressive coarsening off: aborts at step 1, `DIVERGED_PC_FAILED` / `SUBPC_ERROR` (KSP -11, `log/cycle0.log` line 41-43); hypre BoomerAMG with nodal coarsening 6 and rigid-body interpolation (variant 3): SEGV in all 16 ranks at step 1 (`log/cycle0.log` line 31). So none of those levers cuts the iteration count into a time gain; the iterations per solve are not what the next two routes attack.
     *Fischer guess and single-precision MUMPS preconditioner, bp1002, 8 ranks, 101 steps (202 solves; the exact run ends at max slip rate 5.66e-2 m/s), CG on the true residual, same-script, same binary (spike 7d469dc, 1.24.4), comparator `cmp_c11.py` 25 files at 1e-9, MEASURED; loop = `runInfo.json` time_loop_seconds, setup = `EQ_WALL`; peak GB largest rank / summed GB; host load at launch in brackets (64 cores, 28 users, so timings are indicative; each batch has its own same-load exact control):*
     | batch | variant | its per solve (max) | setup s | loop s | peak / summed GB | files failing |
     |---|---|---|---|---|---|---|
     | 1 (load 16-17), rtol 1e-10 | exact MUMPS (control) | 1 | 3.19 | 12.08 | 0.50 / 3.43 | 0 |
     | | GAMG, last-solution guess per tag | 9.63 (12) | 0.94 | 36.42 | 0.32 / 2.36 | 3 |
     | | GAMG, Fischer model 1 size 6 | 1.96 (12) | 0.97 | 9.92 | 0.32 / 2.36 | 10 |
     | | GAMG, Fischer model 2 size 10 | 2.01 (12) | 0.94 | 10.43 | 0.32 / 2.36 | 4 |
     | | same, no per-tag guess | 2.01 (12) | 0.96 | 12.48 | 0.32 / 2.36 | 4 |
     | 2 (load 49-51) | exact MUMPS (control) | 1 | 3.25 | 13.84 | 0.48 / 3.47 | 0 |
     | rtol 1e-12 | GAMG, last-solution guess | 12.21 (14) | 0.96 | 51.55 | 0.32 / 2.36 | 0 |
     | | GAMG, Fischer 1 / 6 | 3.48 (14) | 0.97 | 18.18 | 0.32 / 2.36 | 1 |
     | | GAMG, Fischer 2 / 10 | 3.38 (14) | 0.95 | 18.73 | 0.32 / 2.36 | 1 |
     | rtol 1e-14 | **GAMG, Fischer 1 / 6** | 5.23 (17) | 0.97 | 26.11 | 0.32 / 2.36 | **0** |
     | 3 (load 48-49), rtol 1e-12 | exact MUMPS (control) | 1 | 3.25 | 13.49 | 0.50 / 3.47 | 0 |
     | | **MUMPS single precision Cholesky as the CG preconditioner** (`-pc_precision single`) | 2.01 (3) | 2.55 | 21.25 | 0.33 / 2.25 | 0 |
     | | **same plus Fischer 2 / 10** | 1.06 (3) | 2.33 | 14.44 | 0.33 / 2.24 | **0** |
     *Reading (a reading from the table, one host, one case; not the owner's words).* (1) The previous-solution reuse the board had (guess per tag) leaves GAMG at 10-12 iterations; a Fischer projection onto the last 6-10 solutions cuts that to 2-5 at the same tolerance, because K is constant and consecutive right-hand sides are nearly collinear. At the tolerance that passes (1e-14) GAMG with Fischer is 1.9x exact in loop (26.1 against 13.8 s), 3.4x shorter in setup and 1.5x smaller in peak memory (0.32 against 0.48 GB), and without Fischer at 1e-12 it is 3.7x (51.6 s); so Fischer is worth about 2x of the gap and does not close it on bp1002 at 8 ranks. (2) A single-precision exact factor under CG with Fischer passes the comparator at 1e-12 (0 of 25, 1.06 iterations per solve), costs 1.07x exact in loop (14.44 against 13.49 s), is 0.72x in setup, and holds 0.66x the peak and 0.65x the summed memory (0.33 against 0.50 GB; 2.24 against 3.47 GB). It is the first variant on this row that matches exact in time and beats it in memory while passing the 1e-9 comparator. Its limit here: single-precision solves are not faster than double at this size (without Fischer it needs 2 iterations and 21.3 s), so the gain is memory only. PETSc 3.25.5 in `eqquasi-petsc` exposes it at run time (`PETSC_HAVE_MUMPS_MIXED_PRECISION`; `-pc_precision single`), no source change. (3) hypre BoomerAMG with default settings on bp1002 (8 ranks, rtol 1e-10, per-tag guess): 28-29 iterations per solve and about 9.5 s per solve (46 of 101 steps in 833 s, loop never finished; I stopped it by `kill` of its recorded timeout and prterun PIDs, 16:53 CST to free the lock); about 50x slower than GAMG there. (4) Not shown: whether (2) keeps its advantage where the factor memory is large (wide: exact 12.1 GB per rank) and over an event-resolving run (bp5, 4483 steps); both are queued, below. Exact control repeats: setup 3.19-3.25 s and loop 12.1-13.8 s across the three batches at load 16-51 (the loop varies 14 % with load; the setups agree to 2 % because they are in the same code path).
     *Event run and wide, single-precision MUMPS preconditioner + Fischer 2/10 at rtol 1e-12 (same driver and comparator, MEASURED 2026-11-16 17:37-17:51, load 46-56, indicative; `runs/20261116_c14-bp5-event/`, `runs/20261116_c14-wide-single/`).* bp5, 8 ranks, 5000 steps (event run), exact against single+Fischer: setup 3.69 / 2.59 s, loop 810 / 564 s (0.70x; loads 48 / 56), 1 / 0.83 iterations per solve (max 3), peak 0.57 / 0.41 GB (0.72x), summed 3.73 / 2.50 GB, **2 of 120 files fail** (`srfst_strk000st016dp-010.txt`, `srfst_strk000st032dp000.txt`: 4 and 5 of 31,381 entries outside the station tolerance, values near 1e-7 to 1e-8; cause not tested, tighter rtol not yet run). Wide, 16 ranks, 40 steps (aseismic: final max slip rate 9.3e-11 m/s, so no event), exact against single+Fischer: setup 479 / 227 s (0.47x), loop 461.5 / 574.1 s (1.24x; 11.5 against 14.4 s per step, loads 50 / 46 so both are slower than the 6.06 s/step measured at load 13 (wide-alt exact a; the 6.9 s/step quoted before was unsourced, audit 2026-11-16)), 1 / 1.38 iterations per solve (max 3), **peak 11.8 / 6.61 GB per rank (0.56x), summed 175.5 / 93.6 GB (0.53x)**, **1 of 33 files fails** (`fltst_strk+000dp+000.dat`, 3 of 451 entries, row 32 column 5: -29.20 against -30.x, the log10 slip-rate column at its floor value; earlier board comparisons excluded that column by hand, the comparator does not, and I have not exempted it). Reading (not the owner's words): the single-precision factor halves memory and setup at wide for a 1.24x loop, is faster than exact on the bp5 event run, and misses the 1e-9 comparator by 1-2 files in the two cases, in near-zero entries; whether a tighter rtol clears them is the next run (bp5, rtol 1e-14; wide is a 25-minute run). *bp5 event run, tighter tolerance and GAMG, MEASURED 2026-11-16 18:00-18:51 (`runs/20261116_c14-bp5-event/` second exact control and GAMG, `runs/20261116_c14-bp5-tight/`; load 47-56).* Single-precision MUMPS + Fischer 2/10 at **rtol 1e-14: 0 of 120 files fail**, 1.25 iterations per solve (max 3), setup 2.55 s against 3.49 s, loop 852.7 s against 652.0 s for the exact control run made after it at the same load (47-48; sequential, not alternating; 1.31x), peak 0.35 against 0.53 GB (0.66x), summed 2.49 against 3.76 GB (0.66x). So the 2 files that failed at 1e-12 clear at 1e-14; at 1e-12 the loop was 564 s against exact 810 s (first control) and 765 s (second control, 3.78 s setup, 0 of 120 fail), the exact loop alone varying 652-810 s across four runs at load 47-56 (24 %), so loop ratios from 0.70x to 1.31x across tolerance and control are inside the load noise only partly: a same-load pair at one tolerance (exact beside 1e-14) reads 1.31x, and I take that as the figure to quote. GAMG CG + Fischer 1/6 at 1e-14: 5.02 iterations per solve (max 17), setup 1.31 s, loop 1302.7 s (1.7-2.0x exact, 1.6-1.7x against the 765-810 s controls), peak 0.35 / summed 2.68 GB, 1 of 120 files fail. Reading (not the owner's words): on the event run the single-precision factor passes the comparator at 1e-14, halves nothing in time but cuts memory to 0.66x at 1.3x the loop time, and GAMG is both slower and still misses one file; the wide run at 1e-14 follows.
     *Wide, 16 ranks, 40 steps, single-precision MUMPS + Fischer 2/10 at rtol 1e-14, MEASURED 2026-11-16 18:55-19:16 (`runs/20261116_c14-wide-tight/`, `gamg8.sh`; the exact control ran after it, load 43.7 before the single run, 55.6 before the exact).* **0 of 33 files fail** (`cmp_c11.py`; the `fltst` floor-column miss at 1e-12 is gone), 1.66 iterations per solve (max 4), setup 206.7 s against 487.8 s (0.42x), peak 6.28 against 11.66 GB per rank (0.54x), summed 93.0 against 176.6 GB (0.53x), loop 247.2 s against 425.3 s. The loop figure is not usable as a ratio: the two runs had different loads, and the single-precision run at 1e-12 on the same case took 574 s at load 46 (and the exact 461.5 s at load 50), so the same configuration class ranges 247-574 s at similar load with 1.4-1.7 iterations per solve in both; I cannot separate the solver from host contention here, and a same-load repeat with the exact run beside it (alternating, not in sequence) is needed before any wide speed claim. What the table does support at wide: the exact memory halves (0.53-0.54x), the setup more than halves, and the 1e-9 comparator passes 33 of 33 at 1e-14 and 32 of 33 at 1e-12. Combined with bp5 (120 of 120 at 1e-14, memory 0.66x, loop 1.31x on a same-batch pair) this makes single-precision MUMPS under CG with Fischer the variant on this row that passes the bar at about half the exact memory at wide; it needs no source change in the solver library, but in EQquasi it is a spike flag (`-eq_plain_ksp`, `-eq_guess_per_tag`) behind `par.solver = 3`, so a merge-bound form needs the owner's agreement on `par.solver` (rule 1) and a test that triggers the path.
     *Wide, same-load repeat, alternating exact and single-precision + Fischer 2/10 at 1e-14, MEASURED 2026-11-16 19:20-20:05 (`runs/20261116_c14-wide-alt/`, `gamg9.sh`; 16 ranks, 40 steps; loop s / load before):* exact a 242.5 / 13.3, single a 276.9 / 25.3, exact b 367.6 / 41.4, single b 452.5 / 53.4. Setup 367.9 / 197.3 s and 459.9 / 196.1 s (single 0.54x and 0.43x), peak 12.08 / 6.53 and 12.30 / 6.28 GB (0.54x, 0.51x), summed 175.5 / 94.4 and 176.0 / 93.4 GB (0.54x, 0.53x), 1.66 iterations per solve (max 4), 0 of 33 files fail in both single runs. **Loop: single is 1.14x (a) and 1.23x (b) the exact run beside it**, each single run starting at a load 12 higher than its exact partner, so the ratio is biased against it; both solvers slow down 1.5x between load 13-25 and 41-53. The 0.58x reading in the previous paragraph was a load artifact and is withdrawn: single-precision MUMPS + Fischer at wide costs about 1.1-1.25x exact in loop time, 0.4-0.5x in setup and 0.5x in memory, and passes 33 of 33 at 1e-14 twice.
     *Slip-to-traction operator, spike (owner not asked beforehand; I run it as a spike on the reading that 'keep exploring' covers it, and tell the owner here), bp1002, 8 ranks, 101 steps, MEASURED, spike branch `spike-s2t` 6475482 on origin (+293 lines in `src/solveTimeLoopPETScDD.f90`, version 1.24.5 in its worktree, not merge-bound), `runs/20261116_c14-s2t/`, load 48-50.* Design: with `-eq_s2t_build` the dense operator S (traction on the fault from the constrained displacements) is built once by `MatMatSolve` on the MUMPS factor, 3,564 columns (6 per split-node pair, 594 pairs: three components on each of two nodes, not the 1.2 k the board's sizing assumed) plus one column for the far-field term (alpha times a fixed pattern; the path checks to 1e-12 each step that the far field really has that form, and never fired), distributed by rows; each step then does an `Allgatherv` of the 3,564 slip values and a local matmul instead of the KSP solve and `ddBoundFtKu`. The exact path is linear in the constrained displacements (tags 0 and 1 are the same operator), not affine. Parity against exact (`cmp_c11.py`, 25 files, 1e-9): the 19 fault-side files pass; the 6 that fail (`disp.00001.nc`, `disp.00101.nc`, `disp.r.nc`: 0.6 / 0.49 of the field scale; three `srfst_*` station files) fail because the s2t path never solves for free-node displacement (`cons(free)` stays 0): not a defect in S, a missing output solve; a merge-bound version would run one exact solve at each output step. Timing: build 35.69 s (0.0100 s per column, outside the loop); loop 3.256 s (0.0322 s/step; apply 0.0021 s/step) against exact 14.58 s (0.1443 s/step; KSPSolve 0.1240 s/step; the exact run carried `-eq_spike_log`, whose residual MatMult and norms the s2t path skips, so the solve-only figure is cleaner); **break-even 318 steps (the earlier 298 solve-only does not reproduce: 293 with the apply time, 389 with the s2t loop per step)** on bp1002. Wide, arithmetic only (mine, not measured): 6 x 10,201 split nodes = 61.2 k columns; at the measured 0.231 s per column (wide, 16 ranks, 32 columns per call, board above) the build is about 14,100 s (3.9 h), and the break-even against 6.9 s/step is about 2,000-2,400 steps for an apply of 0-1 s per step (the apply and the dense memory, 61 k columns by the number of traction rows, about 15 GB if three per pair, an assumption, are not measured). So the operator pays back inside one event-resolving run (bp5 4,483 steps) on bp1002 and would at wide only for runs of several thousand steps or repeated runs on one mesh and moduli. Why it matters against the solver lines: it is exact (the same factor), so no tolerance question arises.
     *Proposals, written before running, ranked by expected gain over cost (suggestions from the invoking session and my own sizing, not owner decisions; checked against what this row rules out: none repeats a rejected lever).* (1) Single-precision MUMPS preconditioner + Fischer at wide and on bp5: gain up to about 0.65x memory at exact-level time; cost two runs, already queued; ranked first because it needs no source. (2) Slip-to-traction operator with an output-step solve for free-node displacement and a wide build: gain 4.7x per step on bp1002 and about 3-7x projected at wide at a one-time build of hours; cost one specialist-day to add the output solve and a MatMatSolve build that stores only the fault rows; ranked second, exact, and the only variant that attacks the time-loop cost rather than the memory. (3) Fischer settings sweep (size, model) on the GAMG line and on (1) at a tolerance 1e-11 to 1e-13 across the 202 solves: gain below 2x on GAMG (floor about 2 iterations); cost minutes per run; ranked third. (4) Krylov recycling or deflation beyond Fischer: not tried; this build lists `KSPHPDDM` types and `PCDEFLATION`; expected gain over Fischer small (Fischer already reaches 1-2 iterations with the single-precision factor), so not run. (5) Hand-built exact 3-step with a dense interface factorization: new source, 300-500 lines, about one specialist-day, memory 1.4x exact (estimate), only a time-scaling gain at 64+ ranks; ranked last, held until (1)-(2) say the time loop at high rank counts is the remaining problem.
   - **3-step line, conductor 13, 2026-11-16 (autopilot, owner direction 7a115a5, tolerance 0d9923b); step 1: what the coarse problem is, step 2: BLR. MEASURED, same-script runs, spike `spike-sub` 7d469dc (binary eqquasi-1.24.4 built after the last source change, tree clean), not merge-bound; hosts shared, load 5-20, timings indicative; evidence `runs/20261116_c13-diag/`, `_c13-blr-bp1002/` (`table.csv`), `_c13-blr-gs10/`, harness `scratch/bench/c13/`.**
     *Step 1, what the interface problem is* (`-ksp_view`, MUMPS `ICNTL(4)=2`, `-log_view`, bp1002, 8 ranks, 3 steps). The coarse matrix is assembled sparse, not dense: type `mpiaij`, 12,924 rows, 70.1 M nonzeros against 167 M for a full matrix (42 % filled), factorized by parallel MUMPS Cholesky into 50.5 M entries (60 % of a dense triangle, 0.40 GB of factor entries; MUMPS internal data 3.4 GB summed (allocated total `INFOG(19)` 3.419 GB; `INFOG(17)` is the 3,412 MB estimate), 0.65 GB on the largest rank, `INFOG(18)`). It is block-dense: each subdomain's interface (2.8-3.5 k dofs) is one fully coupled block, and the global matrix is their union. On gs10 (16 ranks) the same: 76,992 rows, 1.26 G nonzeros against 5.93 G (21 %), factor 860 M entries (29 % of dense), MUMPS internal 70 GB summed. So "dense" is right for the factor (the fill is 29-60 % of a full triangle) and wrong for the assembled input (21-42 %); a sparse input does not make the factorization sparse here because the Schur complement has no sparsity inside a subdomain's interface. Local solves: Dirichlet and Neumann are two factorizations of the same interior matrix (largest rank: order 18,972, 8.77 M factor entries each; local orders 18.1-19.0 k and 7.9-8.8 M entries across ranks; interior 18.1-19.0 k, interface 2.8-3.5 k per rank, one subdomain per rank, all interface dofs primal). Setup is 11.8 s on bp1002 at 8 ranks (`-log_view`): local Schur by one multi-right-hand-side `MatMatSolve` 4.5 s, `PCBDDCCorr` (coarse basis) 5.1 s, coarse setup 3.9 s (coarse MUMPS factor 3.3 s, `MatConvert` MATIS to MPIAIJ 2.5 s); these three nest or overlap and sum to 13.5 s, more than the 11.8 s setup, and their `-log_view` percentages (29, 33, 24 %) are of total run time, so they are not shares of the setup (38, 43, 33 % of it). Memory: the coarse factor (and its MPIAIJ input) is not the whole of it. gs10: peak RSS 20.7 GB on the largest rank, 262.8 GB summed (exact 4.5 and 63.3), of which the coarse MUMPS factor is 70 GB; the rest (about 190 GB) is outside the coarse factor and consistent with the dense per-rank coarse-basis block, interior order 115-120 k times 7.3-12.1 k primal columns times 8 B (about 7-12 GB per rank), which exists whenever every interface dof is primal; that attribution is a reading (the buffers were not instrumented), the control would be a run with fewer primal dofs. Consequence for the options: (a) BLR can only touch the 70 GB of coarse factor; (b)/(c) are about the coarse factor and the primal count.
     *Step 2, BLR* (bp1002, 11 steps, CG rtol 1e-12 on the true residual; setup s / loop s / peak GB largest rank / summed GB; ex = exact MUMPS solver 3, ap = all-primal; comparator = `cmp_c11.py`, 25 files, 1e-9). np 8: ex 3.09 / 1.65 / 0.48 / 3.44; ap 11.13 / 2.76 / 1.98 / 13.63 (1 iteration, 0 fail); coarse BLR 1e-8 13.37 / 5.66 / 2.01 / 14.27 (2 iterations, 0 fail); coarse BLR 1e-4 12.86 / 11.56 / 1.97 / 14.15 (5 iterations, 0 fail). np 16: ex 2.27 / 0.99 / 0.33 / 4.57; ap 6.45 / 2.23 / 1.19 / 16.40; BLR 1e-8 7.82 / 4.01 / 1.38 / 16.07 (2 its, 0 fail); BLR 1e-4 7.18 / 8.11 / 1.24 / 16.57 (5 its, 1 of 25 fails, `disp.00001.nc` 3.8e-9: rtol 1e-12 is not tight enough there, the displacement amplification noted below). np 32: ex 1.81 / 0.98 / 0.20 / 5.94; ap 4.14 / 1.94 / 0.76 / 19.88; BLR 1e-8 5.11 / 2.53 / 0.84 / 21.44 (2 its); BLR 1e-4 4.95 / 4.49 / 0.96 / 20.25 (5 its, 0 fail). **Coarse BLR gives no memory: MUMPS reports effective entries of 86.5 % of the theoretical count on bp1002 (`INFOG(35)` 43.6 M against `INFOG(29)` 50.5 M) and 95.0 % on gs10 (816.6 M of 859.9 M), so the Schur factor compresses 5-13 % at 1e-8, and the summed RSS is unchanged or up (np 16 BLR 1e-8 is 2 % down, the other seven cells up); it costs 1.3-4.2x in loop time against all-primal (BLR solve phase plus the extra iterations).** (Corrected 2026-11-16 by the numeric audit: this paragraph first read 100.0 % for bp1002, which is the theoretical-count line, and 2-4x.) gs10, 16 ranks, 3 steps, coarse BLR 1e-8 (BLR timings are `EQ_WALL`, the ap and ex figures are `runInfo.json`; the two differ by under 1 %): setup 309.9 s (ap 268.4, ex 80.8), loop 20.3 s (6.8 s/step; ap 4.45, ex 2.71), 2 iterations per solve, peak 20.72 GB largest rank and 262.8 GB summed (ap 20.68 and 261.2, ex 4.47 and 63.3), 33 of 33 files pass (host load 11 before, 20 after). BLR on the local solves (Dirichlet and Neumann, as for the earlier non-all-primal BDDC): CG aborts with `KSPConvergedReason = -8` (indefinite preconditioner) at step 1 at BLR 1e-8 and 1e-10 on bp1002 (8 ranks; the same -8 at 16 and 32 ranks at 1e-8, with and without coarse BLR, all 8 failing logs read); 1e-12 runs (1 iteration, 0 fail) with no memory change (peak 2.00 GB, summed 13.79 against 13.63) and loop 3.26 s against 2.76 (local compression not read from MUMPS statistics); 1e-8 with GMRES runs (2 iterations, 0 fail) at 8.66 s loop against 2.76. Reading under the owner's tolerance: every BLR setting that passes needs 2-5 outer iterations and is slower and no smaller than all-primal. Step 2 closes negative: BLR on the interface does not close the gap to exact MUMPS (peak 3.6-4.1x and summed 3.4-4.0x memory, setup 2.3-3.6x, loop 1.7-2.3x for all-primal on this table (the 2026-11-14 11-step table below gives 3.1-4.1x, 2-3.7x, 1.7-2.9x); BLR leaves memory unchanged and adds loop time). Not verified: no independent audit yet, no tuning of the MUMPS BLR cluster parameters (`ICNTL(38)`, `CNTL(7)` only), one host.
   - **3-step line, conductor 13, 2026-11-16: step 3 (runtime-option levers) and the verdict so far; GAMG line, source reading and proposals written before running. MEASURED, same-script, bp1002 11 steps, host load 13-33 (indicative), `runs/20261116_c13-levers/table.csv`.**
     *Deluxe scaling* (`-pc_bddc_use_deluxe_scaling`, 8 ranks, same batch as its all-primal control): setup 10.34 against 10.89 s, loop 2.04 against 2.57 s, peak 1.86 against 1.98 GB, summed 12.74 against 13.64 GB, 1 iteration, 0 of 25 fail: a 5-20 % gain, no change of verdict. *Two-level BDDC* (`-pc_bddc_levels 1`, the interface problem solved by a second BDDC with MUMPS local solves, which is the run-time form of a hierarchical interface factorization; rtol 1e-12, 0 of 25 fail in all three): 16 ranks ratio 4: 25 iterations, setup 32.1 s, loop 33.8 s, summed 11.67 GB; 32 ranks ratio 4: 41 iterations, 25.1 s, 32.6 s, 12.63 GB; 32 ranks ratio 8: 24 iterations, 53.8 s, 33.4 s, 13.70 GB; against all-primal 16 / 32 ranks: setup 5.98 / 3.88 s, loop 1.69 / 1.32 s, summed 16.41 / 21.30 GB, and exact 2.23 / 1.77 s, 1.07 / 0.91 s, 4.56 / 5.95 GB. So it saves 29-41 % of memory against all-primal, stays 2.1-2.6x above exact in memory, and is 20-25x slower in loop than all-primal (31-37x than exact; it iterates on the interface). Not a route to the bar. *Dense ScaLAPACK Cholesky for the coarse problem* (`-pc_bddc_coarse_pc_factor_mat_solver_type scalapack`): aborts, "MatSolverType scalapack does not support matrix type mpiaij"; the coarse matrix type is not reachable by an option (`-pc_bddc_coarse_mat_type` is not read), so it needs source that builds the interface matrix itself (spike only, see below).
     *Where the line stands (a reading from the measured sizes, with an estimate where marked).* Exact MUMPS already eliminates the interfaces sparsely inside one nested-dissection tree. One-level substructuring replaces that by a factor of the full interface: on gs10 at 16 ranks that factor alone is 860 M entries (6.9 GB of entries, 70 GB of MUMPS memory summed) against 63 GB for all of exact MUMPS. A hand-built exact version (MUMPS native Schur complement per rank, `ICNTL(19)`, then a dense ScaLAPACK Cholesky of the 76,992-order interface) would hold about 1.2 GB local dense Schur plus 1.2 GB local factors plus 3 GB of the interface per rank, about 86 GB summed against 63 (an estimate, 1.4x exact), and the dense factorization is 1.5e14 flop (about 8 min at 16 ranks, 6x the exact setup; estimate). So at 8-32 ranks no variant tested or sized reaches exact MUMPS in memory or setup, and the per-step time stays 1.7-2.9x slower (all-primal) or worse. The line's possible gain is time scaling at rank counts where exact stops scaling (exact loop is flat from 16 ranks, board above), not memory; what that needs is a hand-built spike (new source, estimated 300-500 lines: local MUMPS Schur, interface assembly, interface factorization, three-phase solve, on a spike branch only) and a rank count of 64 or more to show a crossing; a merge-bound version would additionally need rule 1 agreement on `par.solver` and PETSc. Proposal, not run: build that spike only if the owner wants the time-scaling question answered; expected gain: loop time at 64+ ranks, no memory gain; cost: one specialist dispatch, about a day. Considered and rejected: more BLR (no compression at 1e-8, 95-100 % of entries kept); fewer subdomains than ranks (MATIS takes one subdomain per rank, source change in PETSc's use, and the interface only shrinks as the rank count falls toward exact MUMPS itself); sharing the Dirichlet and Neumann factorizations (identical matrices, 1.55 of 13.6 GB on bp1002 at 8 ranks, a 11 % ceiling, and PETSc has no option for it).
     *GAMG line, near-null space per fault side: the hypothesis does not apply as stated (source read by the mesh specialist, 8 calls, my spot check of the compset lines).* K has no term tying the two copies of a split node (the fault enters only through the right-hand side), but each fault is a finite planar patch: bp1002 faults A and B span z from 0 to -20 km in a domain to -60 km and have x tips inside the mesh (`compset/test.bp1002.qdc.zone.2500/user_defined_params.py:93-94,110-112`), and the nodes just outside a patch are single, so the sides are tied around the tips and below. No block moves rigidly on its own, K is SPD with the boundary-constrained dofs removed, and bp1002 has two faults at y = 0 and -5 km with overlapping x, so a side rule is ambiguous; a hard half-space cut would put a jump through intact material (a high-energy vector, not near-null). Not tested: a smooth-weighted per-side mode, which is a different transform from the one proposed and for which there is no evidence. The 63 iterations on gs10 and wide against 10 on bp1002 are the same on both (board above), which points at mesh grading and anisotropy (element size 10 m at the fault to km far away) rather than at the near-null space. Proposal, run next (options only, gs10 at 16 ranks as the proxy since its iteration count equals wide's, 3 steps, rtol 1e-8, same base as the earlier GAMG runs; `runs/20261116_c13-gamg-opts/`): strength threshold 0.01 and 0.05, aggressive coarsening off, two smoother sweeps, and hypre BoomerAMG with nodal coarsening and the rigid-body near-null space; expected gain: iterations 63 down toward 30-40 if grading is the cause (a guess); cost: one batch of about 7 short runs; then the best at wide 16 ranks at rtol 1e-14 against 58-74 iterations. Rejected: reuse of the previous step's solution (already in).
   - **Exact 3-step substructuring, MEASURED 2026-11-14** (spike branch
     `spike-sub` 7d469dc, one flag, not merge-bound; host load 6-14, indicative).
     Runtime route: `-eq_mat_is -eq_all_primal` makes every interface dof a BDDC
     primal vertex (`PCBDDCSetPrimalVerticesLocalIS`), so the coarse problem is the
     whole interface Schur complement, factorized once by MUMPS, with exact local
     solves (MUMPS) and CG: 1 iteration per solve, relative residual 1.2-1.3e-15
     in all 8 runs. bp1002, 11 steps, exact solver 3 beside it (same binary 1.24.4,
     `runs/20261114_substruct/`); setup s / time loop s / peak RSS GB per rank:
     | ranks | interface dofs | exact | substructuring | worst diff from exact |
     |---|---|---|---|---|
     | 4 | 6,600 | 5.40 / 2.51 / 0.73 | 19.9 / 7.19 / 2.29 | 1.3e-15 |
     | 8 | not logged (<= 3,492 per rank) | 3.07 / 1.43 / 0.48 | 10.9 / 2.89 / 1.98 | 1.3e-15 |
     | 16 | 17,793 | 2.22 / 0.97 / 0.33 | 6.20 / 2.12 / 1.09 | 2.0e-19 |
     | 32 | 26,433 | 1.84 / 1.02 / 0.20 | 3.87 / 1.76 / 0.76 | 7.5e-16 |
     (worst diff: per-file max|a-b| / max|a| over `result/cycle0`; identical digits at 4 and 8
     ranks are the same last-printed-digit flip of `global.dat`, the two files differ.)
     So it costs 2-3.7x setup, 1.7-2.9x time loop and 3.1-4.1x memory against exact
     MUMPS on bp1002, and it is exact. **Gold gate** (`e2e_fast` reference tests,
     comparator unchanged, `par.solver = 3` forced in throwaway branch `gate-sub`
     b57a6a1, `runs/20261114_gate-sub/`, `runInfo.json` shows the spike path ran): 39
     passed, 21 skipped (data absence, six reasons: no summary.json, section 4.3
     profiles, offfault, perfault, profile, restart files), rc 0, 894 s: it passes at
     1e-9, where BLR failed 21 and 32 and exact solver 3 has 0 failures. Only 4-rank
     compsets. Wide not run: interface ~183-192 k dofs (audit estimates, not the 170 k
     above), dense Schur 270-295 GB plus its factor, and the build needs one local
     solve per interface dof (~170 k x 0.23 s ~ 11 h at 16 ranks); not an
     unattended run. Mid-size feasibility (`bp8.qdc.gs.10`, 16 ranks) is queued: see
     the session log.
   - **Substructuring on an event-resolving run (bp5, 4483 steps, 8 ranks), MEASURED 2026-11-14** (`runs/20261114_substruct-bp5/`, spike binary, same script): exact MUMPS setup 3.4 s, loop 577 s, kspsolve 516 s; `-eq_mat_is -eq_all_primal` setup 8.0 s, loop 1202 s (2.1x slower), kspsolve 1139 s. Per-file worst max|a-b|/max|a| over the 120 compared files, no variable excluded: 3.9e-11 (`fault.03001.nc` `slipn`; 4.6e-14 under the consolidated table's metric, which drops variables with max < 1e-16), so the iterative-in-name solve still carries ~1e-11 drift over 4483 steps, far below the 1e-9 comparator. Peak RSS (GNU time, largest of the 8 ranks, kB): exact 520,616, all-primal 1,236,568 (2.4x; corrected 2026-11-14: the first-posted 491,348 and 1,091,204, ratio 2.2x, were rank 7's, not the maximum). GAMG CG on bp5 (harvested 2026-11-14 12:20, same dir, same script): setup 1.0 s, loop 1500.8 s (2.6x exact at load 5.8, 1.9x exact at load 25.7, 799 s; GAMG ran at load 19.2), 6.8 KSP iterations per solve (max 12), peak RSS 0.35 GB per rank (1.5x less than exact), worst per-file difference 1.5e-7 (`fault.02601.nc` `vzm`, float32 floor), 116 of 120 files fail the comparator: inexact, as on bp1002 and wide. The subdomain-direct runs are still queued (sub4). MEASURED (same-script re-run), not VERIFIED.
   - **gs10 (`bp8.qdc.gs.10`, 1.96 M equations), 16 ranks, 3 steps, exact vs
     all-primal substructuring, MEASURED 2026-11-14 12:00** (`runs/20261114_substruct-gs10/`,
     spike binary, load 11-12 before each run, both rc 0, `DONE` present): setup 80.8 s
     against 268.4 s (3.3x), loop 8.1 s against 13.3 s (2.71 against 4.45 s/step, 1.6x), peak RSS
     of the largest rank 4.47 against 20.68 GB (4.6x), summed over ranks (`rss.*`) 63.3 against
     261.2 GB (4.1x); 1 CG iteration per solve; interface N_Gamma = 76,992 dofs (sum of
     `EQ_PRIMAL` owned-shared over ranks), so a dense N_Gamma x N_Gamma matrix is 47 GB.
     The same-comparator check below passes 33 of 33 files (worst per-file difference
     4.3e-10). Substructuring is feasible at 2 M equations and loses on every column.
   - **Why all-primal substructuring costs more memory than global MUMPS** (diagnostic,
     `runs/20261114_substruct-mem/`, bp1002, 8 ranks, 3 steps, MUMPS `ICNTL(4)=2` on the
     BDDC solvers; host load 13-14, memory is not load-sensitive; MEASURED, partial
     attribution). Exact: one global factor, 2,914 MB in total (INFOG(17)) of 3,432 MB summed
     peak RSS (`rss.*`; the in-code `Peak RSS` line reads 3,377, 13,314, 1,931 and 489.5 MB, a different counter). All-primal, same case: 16 local factorizations, two per rank (read as the Neumann and
     Dirichlet solvers, each of local order 18.1-19.0 k (MUMPS `JOB, N, NNZ` lines of `run.log`: 18,135 to 18,972), 89-100 MB each, 1.55 GB in total),
     plus one coarse factorization of the whole interface Schur complement, order 12,924,
     3,412 MB in total (645 MB estimated on the largest rank): the coarse factor alone is
     larger than the entire global factor, and the local factors come on top of it. Dense
     local Schur blocks (sum of n_loc^2 x 8 B) add 0.7 GB here and 12.8 GB on gs10. Summed
     peak RSS is 13,634 MB (largest rank 1,977 MB against 498 MB); the factors above are
     about 5.0 GB, the dense local Schur 0.7 GB, and ~8.0 GB (58 %) is not attributed (MUMPS
     work arrays above the factor size, coarse-matrix assembly copies; not measured). Why it
     is structural (a reading; the control that would test it, wide-box Schur order against global fill, was not run): MUMPS' elimination tree already is a multilevel substructuring, with
     the interfaces eliminated sparsely as separators; the all-primal route flattens it
     into one level, factorizes the interior once per subdomain twice over and the
     interface as one dense-blocked problem whose order grows with rank count (bp1002:
     12.9 k at 8 ranks, 17.8 k at 16, 26.4 k at 32; memory ratio all-primal / exact
     3.1, 4.1, 3.3, 3.8x at 4, 8, 16, 32 ranks).
   - **Does any variant change the verdict at these sizes without new merge-bound code?
     No.** What the spike binary can reach by runtime options: fewer primal dofs (BDDC
     default, near-null, faces/edges/vertices): memory 0.40-0.41 GB against 0.50 on bp1002
     and 6.9 against 11.9 GB on wide, but 9-49x slower and not exact; GAMG CG: 4.8x less
     memory on wide, 2.6-4.7x slower, not exact; MUMPS BLR on the global solve: 2-3x faster,
     ~20 % less memory, fails the gold comparator; subdomain-direct under CG: 16-19x slower
     on bp1002 (table). BLR inside the all-primal local and coarse solves was not run; it
     would make the solve inexact, the property that is the only thing substructuring
     buys over GAMG or BDDC. What would change the memory side is a multilevel or
     compressed Schur factorization, which is new code (and re-implements what MUMPS does).
     Plainly: at 0.2 to 2 M equations and 4-32 ranks, exact substructuring is 1.6-2.9x
     slower in the loop, 2-3.7x slower in setup and 2.4-4.6x larger than exact global
     MUMPS, and is exact; wide is out of reach. Among exact options (passing the
     comparator against the exact run) MUMPS is the fastest and smallest; among inexact
     ones only BLR is faster than MUMPS, and it does not pass the gold comparator.
   - **Consolidated comparison, 2026-11-14 12:15** (MEASURED, same-script re-runs, not
     VERIFIED; written by script from `runInfo.json`, `rss.*` and `result/cycle0`, csv
     parse-checked; each row cites its run directory, "not run" means no run exists;
     the rows tagged running fill in when their `DONE` lands). Definitions: setup =
     `factorization_seconds`, loop = `time_loop_seconds` of `runInfo.json` (rows
     elsewhere in this row quote the in-code `EQ_WALL` line, up to 5 % different, 3.5-4.6 % on the 32-rank bp1002 loops); peak
     RSS = largest `rss.*` over ranks (GNU time `%M`, kB / 1e6); worst diff = per-file
     max|a-b| / max|a| against the exact run of the same family over text, `.dat` and
     netCDF files, log10 slip-rate columns of `fltst` and netCDF variables with max
     < 1e-16 (symmetry-noise dip components) excluded; netCDF is float32, so 6e-8 to
     1.2e-7 is one to two ulps (GAMG and both BDDC rows on wide read 1.1e-7 alike for
     that reason: a quantization floor, not a solver error figure); the earlier text-only
     figures in this row (BLR 1.4e-13, 4.6e-11 on `cplot`) are a different, weaker metric.
     Comparator vs exact = `compare_series` / `compare_netcdf` of `tests/e2e/cases.py` at
     1e-9 between the run and its exact run (all files except mesh and json). Gold
     comparator column = the `e2e_fast` reference tests with `par.solver = 3` forced, per
     option on the 4-rank compsets, not on the row's own case (`runs/20261114_gate-blr/`,
     `runs/20261114_gate-sub/`). Load = 1-minute load before the run: bp5 exact is 799 s
     at load 25.7 and 573 s at load 5.8, so timings compare within a case family only.
     Subdomain-direct setup reads ~0: the block factorizations run inside the first
     solve and are counted in the loop.

     | case | option | run dir (under runs/20261114_) | setup s | loop s | peak RSS GB per rank | KSP its/solve | worst diff from exact | comparator vs exact run | gold comparator (e2e_fast, solver 3) | load before |
     |---|---|---|---|---|---|---|---|---|---|---|
     | bp1002, 8 ranks, 11 steps | exact MUMPS | krylov/test.bp1002.qdc.zone.2500_s3_np8_exact | 3.23 | 1.7 (0.153/step, 11 st) | 0.50 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 12.02 |
     | bp1002, 8 ranks, 11 steps | BLR 1e-8, 1e-6 | not run: at 11 steps; see the 101-step case | not run | not run | not run | not run | not run | not run | not run | not run |
     | bp1002, 8 ranks, 11 steps | all-primal substructuring | substruct/test.bp1002.qdc.zone.2500_s3_np8_allprimal | 10.90 | 2.9 (0.261/step, 11 st) | 1.98 | 1.0 | 1.5e-19 | 25/25 files pass | yes: 39 passed, gate-sub | 6.88 |
     | bp1002, 8 ranks, 11 steps | GAMG CG | krylov/test.bp1002.qdc.zone.2500_s3_np8_gamgg | 0.97 | 4.4 (0.401/step, 11 st) | 0.32 | 10.5 | 1.9e-08 | 12 of 25 files fail | not run | 13.27 |
     | bp1002, 8 ranks, 11 steps | subdomain-direct CG, 16 blocks | krylov2/test.bp1002.qdc.zone.2500_s3_np8_bj16 | 0.00 | 26.8 (2.435/step, 11 st) | 0.14 | 144.4 | 3.7e-08 | 15 of 25 files fail | not run | 13.45 |
     | bp1002, 8 ranks, 11 steps | subdomain-direct CG, 16 blocks (rerun) | subdirect/test.bp1002.qdc.zone.2500_s3_np8_bj16 | 0.01 | 31.3 (2.843/step, 11 st) | 0.23 | 66.5 | 1.9e-08 | 14 of 25 files fail | not run | 13.07 |
     | bp1002, 8 ranks, 11 steps | subdomain-direct CG, 64 blocks | subdirect/test.bp1002.qdc.zone.2500_s3_np8_bj64 | 0.01 | 27.5 (2.500/step, 11 st) | 0.17 | 107.7 | 7.5e-08 | 14 of 25 files fail | not run | 11.61 |
     | bp1002, 16 ranks, 11 steps | subdomain-direct CG, 1 block per rank | subdirect/test.bp1002.qdc.zone.2500_s3_np16_bj16r | 0.00 | 15.7 (1.425/step, 11 st) | 0.14 | 66.0 | 1.9e-08 | 14 of 25 files fail | not run | 11.77 |
     | bp1002, 8 ranks, 11 steps | BDDC default | bddc-tune/test.bp1002.qdc.zone.2500_s3_np8_base | 1.03 | 29.4 (2.675/step, 11 st) | 0.40 | 27.0 | 1.5e-08 | 13 of 25 files fail | not run | 2.82 |
     | bp1002, 8 ranks, 11 steps | BDDC near-null + faces/edges/vertices | bddc-tune/test.bp1002.qdc.zone.2500_s3_np8_nn_fev | 1.09 | 15.7 (1.428/step, 11 st) | 0.41 | 15.0 | 9.3e-09 | 12 of 25 files fail | not run | 10.83 |
     | bp1002, 8 ranks, 101 steps | exact MUMPS | blr-small/test.bp1002.qdc.zone.2500_s3_np8_base | 3.43 | 19.2 (0.191/step, 101 st) | 0.50 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 20.05 |
     | bp1002, 8 ranks, 101 steps | BLR 1e-8 | blr-small/test.bp1002.qdc.zone.2500_s3_np8_blr8 | 3.76 | 20.5 (0.203/step, 101 st) | 0.48 | 1.0 | 1.5e-08 | 13 of 25 files fail | no: 21 failed, gate-blr | 22.42 |
     | bp1002, 8 ranks, 101 steps | BLR 1e-6 | blr-small/test.bp1002.qdc.zone.2500_s3_np8_blr6 | 3.06 | 13.7 (0.136/step, 101 st) | 0.47 | 1.0 | 1.0e-06 | 21 of 25 files fail | no: 32 failed, gate-blr | 24.29 |
     | bp1002, 8 ranks, 101 steps | BLR 1e-4 (rejected) | blr-small/test.bp1002.qdc.zone.2500_s3_np8_blr4 | 2.69 | 9.4 (0.093/step, 101 st) | 0.43 | 1.0 | 2.0e-04 | 23 of 25 files fail | not run | 25.13 |
     | bp1002, 8 ranks, 101 steps | all-primal, GAMG CG, subdomain-direct, BDDC | not run: not run at 101 steps | not run | not run | not run | not run | not run | not run | not run | not run |
     | bp5 event run, 8 ranks, 4483 steps | exact MUMPS (BLR family, load 25.7) | blr-small/test.bp5.qdc.2000_s3_np8_base | 3.72 | 799.4 (0.178/step, 4483 st) | 0.55 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 25.69 |
     | bp5 event run, 8 ranks, 4483 steps | BLR 1e-8 | blr-small/test.bp5.qdc.2000_s3_np8_blr8 | 3.69 | 850.9 (0.190/step, 4483 st) | 0.55 | 1.0 | 1.2e-07 | 115 of 120 files fail | no: 21 failed, gate-blr | 22.20 |
     | bp5 event run, 8 ranks, 4483 steps | BLR 1e-6 | blr-small/test.bp5.qdc.2000_s3_np8_blr6 | 4.10 | 786.3 (0.175/step, 4483 st) | 0.54 | 1.0 | 4.6e-05 | 118 of 120 files fail | no: 32 failed, gate-blr | 25.49 |
     | bp5 event run, 8 ranks, 4483 steps | BLR 1e-4 (rejected: 4486 steps) | blr-small/test.bp5.qdc.2000_s3_np8_blr4 | 2.91 | 380.8 (0.085/step, 4486 st) | 0.52 | 1.0 | n/a (MISSING disp.04483.nc) | not comparable (4486 steps vs reference) | not run | 13.37 |
     | bp5 event run, 8 ranks, 4483 steps | exact MUMPS (substructuring family, load 5.8) | substruct-bp5/test.bp5.qdc.2000_s3_np8_exact | 3.44 | 573.0 (0.128/step, 4483 st) | 0.52 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 5.82 |
     | bp5 event run, 8 ranks, 4483 steps | all-primal substructuring | substruct-bp5/test.bp5.qdc.2000_s3_np8_allprimal | 8.02 | 1198.2 (0.267/step, 4483 st) | 1.24 | 1.0 | 4.6e-14 | 120/120 files pass | yes: 39 passed, gate-sub | 17.43 |
     | bp5 event run, 8 ranks, 4483 steps | GAMG CG | substruct-bp5/test.bp5.qdc.2000_s3_np8_gamgg | 1.04 | 1500.8 (0.335/step, 4483 st) | 0.35 | 6.8 | 1.5e-07 | 116 of 120 files fail | not run | 19.22 |
     | bp5 event run, 8 ranks, 4483 steps | subdomain-direct, BDDC | not run: not run on bp5 | not run | not run | not run | not run | not run | not run | not run | not run |
     | gs10 (bp8.qdc.gs.10), 16 ranks, 3 steps | exact MUMPS | substruct-gs10/bp8.qdc.gs.10_s3_np16_exact | 80.78 | 8.1 (2.708/step, 3 st) | 4.47 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 12.32 |
     | gs10 (bp8.qdc.gs.10), 16 ranks, 3 steps | all-primal substructuring | substruct-gs10/bp8.qdc.gs.10_s3_np16_allprimal | 268.41 | 13.3 (4.450/step, 3 st) | 20.68 | 1.0 | 4.3e-10 | 33/33 files pass | yes: 39 passed, gate-sub | 11.35 |
     | gs10 (bp8.qdc.gs.10), 16 ranks, 3 steps | BLR, GAMG CG, subdomain-direct, BDDC | not run: not run on gs10 | not run | not run | not run | not run | not run | not run | not run | not run |
     | wide (10 m BP8), 16 ranks, 3 steps | exact MUMPS | krylov4/bp8.qdc.gs.10.wide_s3_np16_exact | 331.26 | 20.6 (6.881/step, 3 st) | 12.07 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 13.27 |
     | wide (10 m BP8), 16 ranks, 3 steps | BLR 1e-8 | blr-wide/bp8.qdc.gs.10.wide_s3_np16_blr8 | 156.38 | 10.8 (3.585/step, 3 st) | 9.52 | 1.0 | 4.4e-07 | 13 of 33 files fail | no: 21 failed, gate-blr | 16.74 |
     | wide (10 m BP8), 16 ranks, 3 steps | BLR 1e-6 | blr-wide/bp8.qdc.gs.10.wide_s3_np16_blr6 | 128.59 | 8.1 (2.690/step, 3 st) | 9.66 | 1.0 | 1.6e-04 | 15 of 33 files fail | no: 32 failed, gate-blr | 17.02 |
     | wide (10 m BP8), 16 ranks, 3 steps | all-primal substructuring | not run: not run: dense Schur 270-295 GB, ~11 h build (sizing) | not run | not run | not run | not run | not run | not run | not run | not run |
     | wide (10 m BP8), 16 ranks, 3 steps | GAMG CG | krylov4/bp8.qdc.gs.10.wide_s3_np16_gamgg | 10.61 | 97.2 (32.416/step, 3 st) | 2.54 | 63.0 | 1.1e-07 | 9 of 33 files fail | not run | 21.47 |
     | wide (10 m BP8), 16 ranks, 3 steps | subdomain-direct CG, 1 block per rank | subdirect/bp8.qdc.gs.10.wide_s3_np16_bj_wide | 0.00 | 1000.6 (333.5/step, 3 st) | 3.36 | 229.3 | 1.1e-07 | 9 of 33 files fail | not run | 13.53 |
     | wide (10 m BP8), 16 ranks, 3 steps | BDDC default | bddc-wide/bp8.qdc.gs.10.wide_s3_np16_bddc | 60.19 | 1019.2 (339.720/step, 3 st) | 6.95 | 74.2 | 1.1e-07 | 9 of 33 files fail | not run | 20.86 |
     | wide (10 m BP8), 16 ranks, 3 steps | BDDC near-null + faces/edges/vertices | bddc-tune/bp8.qdc.gs.10.wide_s3_np16_nnfev | 61.91 | 377.6 (125.883/step, 3 st) | 6.97 | 31.0 | 1.1e-07 | 9 of 33 files fail | not run | 9.82 |
     | wide (10 m BP8), 16 ranks, 200 steps | exact MUMPS | blr-widelong/bp8.qdc.gs.10.wide_s3_np16_base | 335.57 | 1103.4 (5.517/step, 200 st) | 11.66 | 1.0 | reference | reference | yes: 39 passed, gate-blr | 4.17 |
     | wide (10 m BP8), 16 ranks, 200 steps | BLR 1e-8 | blr-widelong/bp8.qdc.gs.10.wide_s3_np16_blr8 | 140.30 | 573.9 (2.869/step, 200 st) | 9.53 | 1.0 | 5.4e-07 | 15 of 33 files fail | no: 21 failed, gate-blr | 3.70 |
     | wide (10 m BP8), 16 ranks, 200 steps | BLR 1e-6 | blr-widelong/bp8.qdc.gs.10.wide_s3_np16_blr6 | 132.91 | 495.6 (2.478/step, 200 st) | 9.25 | 1.0 | 2.0e-04 | 19 of 33 files fail | no: 32 failed, gate-blr | 5.10 |
     | wide (10 m BP8), 16 ranks, 200 steps | all-primal, GAMG CG, subdomain-direct, BDDC | not run: not run at 200 steps | not run | not run | not run | not run | not run | not run | not run | not run |

   - **GAMG CG tuning on bp1002, 16 ranks, 11 steps, MEASURED 2026-11-14 (runtime options only)**
     (`runs/20261114_scaling/`, spike binary, CG on the unpreconditioned norm, `-eq_near_null`;
     exact at 16 ranks: setup 2.19 s, loop 0.94 s, 0.33 GB per rank; comparator = the table's,
     25 files). Setup is `-ksp_view`-confirmed to be GAMG V-cycle, 4 levels, aggressive coarsening
     on level 0 and 1 smoothing step in the prolongator. Block size 3 and the rigid-body near-null space
     are not printed by `-ksp_view`: they are set at `src/solveTimeLoopPETSc.f90:199` and `:354`, and the
     effect is shown by the control without `-eq_near_null` (8 ranks): 78.0 iterations per solve
     against 10.5 with it. Timings below ran at load 4.4 to 9.2 rising through the sequence (one
     1-minute figure per run, 1-2 s loops), so iterations, the load-independent figure, carry the
     comparison; loops are indicative.

     | variant | KSP its/solve (max) | setup s | loop s | peak RSS GB per rank | worst diff from exact | files failing |
     |---|---|---|---|---|---|---|
     | reference (rtol 1e-8) | 10.2 (11) | 0.53 | 2.13 | 0.200 | 1.9e-08 | 13 of 25 |
     | rtol 1e-6 | 7.3 (8) | 0.55 | 1.42 | 0.200 | 5.4e-07 | 21 of 25 |
     | rtol 1e-10 | 13.2 (14) | 0.54 | 2.17 | 0.200 | 3.8e-09 | 3 of 25 |
     | aggregation threshold 0.02 | 10.2 (11) | 0.79 | 2.32 | 0.165 | 1.9e-08 | 13 of 25 |
     | unsmoothed aggregation (`-pc_gamg_agg_nsmooths 0`) | 22.0 (25) | 0.42 | 3.40 | 0.198 | 1.1e-07 | 16 of 25 |
     | Richardson + SOR smoothers | 8.3 (9) | 0.54 | 1.64 | 0.201 | 1.1e-07 | 16 of 25 |
     | 2 smoother iterations | 10.2 (11) | 0.53 | 1.68 | 0.202 | 1.9e-08 | 13 of 25 |
     | coarse equation limit 1000 | 10.2 (11) | 0.60 | 1.72 | 0.200 | 1.9e-08 | 13 of 25 |

     Reading: only the tolerance and the smoother change the iteration count; the threshold, a second
     smoothing step and the coarse limit leave it at 10.2. Even rtol 1e-10 (13.2 iterations) leaves
     3 of 25 files above the gold comparator's 1e-9, so passing it needs a tighter rtol than any run here
     (iterations rise 1.5 per decade of rtol, 7.3 / 10.2 / 13.2 at 1e-6 / 1e-8 / 1e-10; whether 1e-11 or 1e-12 passes the comparator is not run and not estimated): the cost of
     exactness looks small in iterations, and is not shown in wall time. The two 1.1e-7 rows are float32-floor `slip_rate` differences, not a
     convergence figure (the residual tolerance is the same as the reference). Exact 0.94 s loop
     against GAMG 1.4-3.4 s: GAMG is slower at this size in every variant. Wide tuning and the
     scaling curve are running (`runs/20261114_scaling/`).
   - **Strong scaling of GAMG CG against exact MUMPS on wide, 3 steps, MEASURED 2026-11-14 12:50**
     (`runs/20261114_scaling/`, spike binary, rtol 1e-8, same options at every rank count; exact
     from existing runs of the same case: 8 and 32 ranks `prof/`, 16 ranks `krylov4/`; host load
     shown, it was 10-20 and other sessions' jobs ran beside every run, so absolute times are
     indicative and the curve shape is the finding). s/step = loop / 3; s per iteration =
     kspsolve / (6 x iterations per solve): 2 CG solves per step, 6 `KSP Object` blocks per 3-step
     log (corrected 2026-11-14 audit; first posted with one solve per step, 2x too high); kspsolve
     is the in-code `EQ_WALL` line, loop and setup are `runInfo.json`.

     | ranks | option | setup s | loop s | s/step | its/solve (min-max) | s per iteration | peak RSS GB per rank | load before |
     |---|---|---|---|---|---|---|---|---|
     | 8 | GAMG CG | 18.5 | 138.7 | 46.2 | 63.0 (60-67) | 0.361 | 4.80 | 10.11 |
     | 8 | exact MUMPS | 640.4 | 38.2 | 12.7 | 1 | n/a | 20.91 | n/a |
     | 16 | GAMG CG | 10.6 | 98.4 | 32.8 | 63.0 (60-67) | 0.255 | 2.54 | 16.49 |
     | 16 | exact MUMPS | 331.3 | 20.6 | 6.9 | 1 | n/a | 12.07 | 13.27 |
     | 32 | GAMG CG | 5.5 | 55.4 | 18.5 | 63.2 (61-67) | 0.142 | 1.35 | 19.89 |
     | 32 | exact MUMPS | 255.6 | 21.2 | 7.1 | 1 | n/a | 6.79 | n/a |
     | 64 | both | not run: load1 was 30.8 at 12:47 (other sessions), 64 ranks would oversubscribe the 64 cores | | | | | | |

     Reading: GAMG CG scales and MUMPS does not. From 8 to 32 ranks GAMG's loop falls 2.5x (63 %
     parallel efficiency, ranks^-0.66; s per iteration halves per doubling, the iteration count stays
     at 63 so the cost is the work per iteration, not convergence), setup 3.4x, memory per rank 3.5x;
     exact's loop falls 38.2 to 20.6 s and then stays flat (21.2 s at 32), its setup
     falls 2.5x. The GAMG/exact loop ratio is 3.6x, 4.8x, 2.6x at 8, 16, 32 ranks. Extrapolating
     GAMG's ranks^-0.66 against exact's flat ~21 s puts the crossing near 140 ranks (an
     extrapolation from three noisy points, anchored at the 32-rank point: 139; a 3-point fit gives 147; not a measurement; the exact 16-rank baseline is 20.6 s in `krylov4/`, a second run `20261114_prof/` np16 gave 27.8 s, so "flat" rests on one of two 16-rank runs), beyond this node; GAMG's setup
     advantage (5.5 s against 255.6 s) is already 47x at 32 ranks and memory 5x, but the solve is
     inexact (9 of 33 files fail at 8 and 32 ranks, worst 1.1e-7, float32 floor) and over a 200-step
     run the loop, not setup, dominates (exact wide at 16 ranks: loop 1103 s for 200 steps), so the
     verdict at this size and rank count is unchanged. The 64-rank point, measured twice (matched-load block below),
     does not test the extrapolation: GAMG's loop does not fall past 32 ranks on this node.
   - **GAMG CG tuning on wide, 16 ranks, 3 steps, and the iteration-count control, MEASURED
     2026-11-14 13:05** (`runs/20261114_scaling/`, rtol 1e-8 unless stated, comparator = the table's,
     33 files; exact at 16 ranks: loop 20.6 s; load before each run 16-29 (13.7 for the gs10 control), so iterations carry the
     comparison and loops are indicative):

     | variant | its/solve (min-max) | setup s | loop s | peak RSS GB per rank | worst diff from exact | files failing |
     |---|---|---|---|---|---|---|
     | reference | 63.0 (60-67) | 10.6 | 98.4 | 2.54 | 1.1e-07 | 9 of 33 |
     | rtol 1e-6 | 42.2 (40-46) | 9.9 | 62.7 | 2.54 | 1.3e-06 | 15 of 33 |
     | rtol 1e-10 | 83.5 (81-87) | 9.9 | 122.6 | 2.54 | 3.4e-08 | 6 of 33 |
     | aggregation threshold 0.02 | 60.5 (58-64) | 42.9 | 133.5 | 2.34 | 1.1e-07 | 9 of 33 |
     | unsmoothed aggregation | 93.0 (90-97) | 7.2 | 125.8 | 2.54 | 1.1e-07 | 9 of 33 |
     | Richardson + SOR smoothers | 35.2 (34-37) | 10.0 | 80.8 | 2.54 | 1.1e-07 | 9 of 33 |

     Same ordering as on bp1002: the smoother (SOR, 1.8x fewer iterations) and the tolerance move the
     iteration count (about 10 iterations per decade of rtol here, 42.2 / 63.0 / 83.5, against 1.5 on bp1002); the threshold only
     raises setup (4x) and unsmoothed aggregation raises iterations 1.5x. No tolerance tested reaches
     the gold comparator (rtol 1e-10: 6 of 33 files still fail). SOR smoothers scale with ranks the same way:
     35.2, 35.2, 35.3 iterations at 8, 16, 32 ranks (rank-independent), loop 115.6 (load 28), 80.8, 50.7 s
     against the reference 138.7, 98.4, 55.4 s (SOR 8 to 32 ranks: 2.3x, ranks^-0.60; same ~140-rank
     crossing against exact's flat ~21 s, an extrapolation).
     **Matched-load pairs, wide, 3 steps, 2026-11-14 13:07-13:24** (MEASURED, indicative; `runs/20261114_matched/`,
     `scratch/bench/sub8.sh`, spike binary, GAMG CG with Richardson+SOR smoothers rtol 1e-8 run
     immediately before exact MUMPS, same case and rank count, one heavy-lock hold; loop = `runInfo.json`
     `time_loop_seconds`, RSS = maximum over rank files, load = 1-minute load before the run, which at 32
     and 16 ranks still contains the previous run of the pair; other jobs of the host owner, about 4
     cores, ran beside every run):

     | ranks | GAMG CG (SOR) setup / loop s | its/solve | RSS GB | load | exact setup / loop s | RSS GB | load | loop ratio |
     |---|---|---|---|---|---|---|---|---|
     | 16 | 9.7 / 60.4 | 35.2 (34-37) | 2.54 | 14.96 | 330.1 / 19.5 | 12.28 | 18.76 | 3.1x |
     | 32 | 5.4 / 40.5 | 35.3 (34-38) | 1.36 | 25.66 | 194.0 / 16.2 | 6.81 | 29.56 | 2.5x |
     | 64 | 8.3 / 52.2 (4.60); repeat `..._g64b` 8.3 / 47.1 (load 4.81; foreign jobs on the host not checked) | 37.2 (36-39) | 0.78 | 4.60 | first run aborted (-11, see below); rerun `e64b` 177.9 / 25.1 | 3.77 | 18.84 | 1.9x vs the repeat (47.1 / 25.1) |
     | 64, clean pair 2026-11-14 14:51-14:57 (`runs/20261114_clean64/`, `g64c`, `e64c`; load 4.77 before GAMG) | 7.4 / 50.7 | 37.2 (36-39) | 0.78 | 4.77 | 169.6 / 24.3 (ICNTL(14)=100, INFOG(1)=0) | 5.06 | 44.1 (contains the GAMG run) | 2.1x |

     Reading: 16 to 32 ranks GAMG's loop falls 1.49x (ranks^-0.58) against exact's 1.20x; at 64 ranks GAMG's
     loop does not fall: 52.2, 47.1 and 50.7 s in three runs (the last two started at load 4.8; all three above the
     32-rank 40.5 s, 1.16-1.29x). The 64-rank run has no spare core on this 64-core node (the host owner's other jobs, about 4
     cores, share cores with it, and a bulk-synchronous run waits for its slowest rank), so the 64-rank point is
     a node-saturated result, reproduced in three runs, not a clean scaling point; whether foreign cores were
     busy during `g64c` was not recorded. Exact's loop, same node: 19.5 s (16 ranks), 16.2 s (32), 22.8-25.1 s (64: e64c, e64b, w1-w3), so exact also slows from 32 to 64 ranks, by 1.5x; the GAMG to exact loop ratio at 64 ranks is 2.1x against 2.5x at 32. Earlier unmatched SOR 32-rank figure was 50.7 s at
     load 18-28; this run 40.5 s: run-to-run spread on this node is of order 25 %. Crossing re-derived from the
     matched 16/32 pair, an extrapolation: with exact flat at 16.2 s it is near 32 x (40.5/16.2)^(1/0.576) = 157
     ranks (the unmatched estimate was 139); if exact keeps falling at its measured -0.26 exponent the
     ratio shrinks only as ranks^-0.31 and the crossing is near 600 ranks. Either way it is beyond this 64-core
     node. A test would need a cluster run at 256 to 512 ranks (4 to 8 nodes of 64 cores, low-latency
     interconnect, exclusive nodes): GAMG needs about 0.15-0.26 GB per rank at those counts (measured per-rank RSS fell 1.87x 16 to 32 and
     1.74x 32 to 64 ranks; 1.74x per doubling extrapolated), exact MUMPS 6.8 GB per rank at 32 and 3.8 GB
     at 64 (e64b) with a setup of 178-330 s repeated; and the exact 64-rank runs at the default ICNTL(14) abort with `-11` in five of six tries (MUMPS -9 read in four of them; below). SOR accuracy against exact:
     see the 200-step block below.
     **`KSPConvergedReason = -11` reproduced at 64 ranks, exact MUMPS, wide; cause read: MUMPS INFOG(1) = -9**
     (2026-11-14; `runs/20261114_matched/..np64_e64` and `runs/20261114_minus11/..np64_r1` to `r4`; MUMPS
     ICNTL(4)=2 in r1-r4, default in e64). `log/cycle0.log` reads `par.solver=3: KSPSolve did NOT converge
     (KSPConvergedReason = -11) at step 1 iiTag 0`, then `MPI_ABORT`, rc 1, 117-147 s wall, no `runInfo.json`.
     Five `-11` aborts in six exact 64-rank runs at the default ICNTL(14) (the sixth, `..._e64b`, load 18.8, passed: setup 177.9 s,
     loop 25.1 s, RSS 3.77 GB). The MUMPS code was read in four of the five, r1-r4 only (ICNTL(4)=2): `run.log` prints, once
     per run, `** ERROR RETURN ** FROM DMUMPS INFO(1)= -9` with `On return from DMUMPS, INFOG(2)=` 4,799,232 / 8,804,430 /
     5,913,752 / 6,650,676 (and `INFO(2)` equal to that value on the failing rank), and on the other 63 ranks
     `INFO(1)= -1` with `INFO(2)` = 48 (r1, r3, r4) or 0 (r2). On those 63 ranks -1 means "an error occurred on another
     process" and `INFO(2)` is that process's rank (48, 0, 48, 48), not a quantity: it is constant over 63 ranks and
     small, which fits a rank id and cannot be a size. The MUMPS user guide could not be opened here (the conda env ships
     headers only; the guide URLs tried returned 404), so the meaning of -1 and of -9 (main internal work array too small,
     INFOG(2) the size short, cure a larger ICNTL(14)) is from the guide as recalled, not re-read; the log pattern above
     is the only local evidence. `..._e64` ran at the default print level: its logs hold no `INFO(1)` line, only the `-11`,
     so it is a fifth `-11` with its MUMPS code unread, not a fifth -9.
     So the failure is factorization workspace (ICNTL(14), default 20 % over the symbolic estimate) at 64-way
     parallelism, not a PETSc setup defect; whether the earlier single 8-rank sighting (1 of 11, then 0 of 100)
     had the same cause is unknown, its codes were never printed. Load before the failing runs was 35-68
     (their own predecessor included) and 18.8 before the one that passed: a reading, not a controlled
     comparison. Test of the cure, `-mat_mumps_icntl_14 100` (with ICNTL(4)=2) at 64 ranks, `runs/20261114_minus11/..np64_w1` to `w3`: all three passed (rc 0 in `rc.txt`; MEASURED 2026-11-14 14:46-14:55 CST, `DONE_w` present): loop 24.5 / 23.3 / 22.8 s (`runInfo.json`; `EQ_WALL` setup 191.9 / 179.9 / 183.5 s, e64b by the same field 189.6 s: the 177.9 and 179.6 s figures above came from another timer not re-identified), max-rank RSS 4.50 / 4.99 / 4.49 GB against e64b 3.77 GB (+19 to +32 %), MUMPS INFOG(1) = 0 in each. Against the default ICNTL(14): 0 of 3 failed with 100, 5 of 6 failed at default (4 of 4 with the same ICNTL(4)=2); Fisher exact one-sided p about 0.05, and load was 44-68 before the ICNTL(14)=100 runs against 35-68 before the failing ones, so it is a strong indication, not a controlled proof. Cause (with the guide caveat above) and runtime cure: factorization workspace at 64-way parallelism, `-mat_mumps_icntl_14 100`; cost about +20-30 % rank memory. The earlier 8-rank sighting is not shown to be the same cause: its code was never printed, and 0 of 100 later 8-rank runs failed at the default. The
     board's first closing condition (KSPSetUp reading INFOG(1)/(2) on failure, code in
     `solveTimeLoopMUMPS.f90`-style) is not done: the codes above came from ICNTL(4)=2 printing, not from code.
     **Slip-rate change, GAMG CG (SOR, rtol 1e-8, previous-step initial guess), wide, 32 ranks, 200 steps,
     MEASURED 2026-11-14** (`runs/20261114_event/bp8.qdc.gs.10.wide_s3_np32_ev32`, `-ksp_monitor`; rc 0,
     load 62.9 before (my own preceding runs) and 35.6 after, loop 2035.7 s = 10.2 s/step, setup 5.5 s).
     Iterations per solve counted from the monitor's iteration-0 resets: 400 solves = 2 per step x 200,
     mean 27.28 (agrees with `runInfo.json` `ksp_iterations_mean` 27.275), range 25-38. By 20-step block:
     32.15, 29.35, 28.3, 27.4, 27.0, 26.25, 26.0, 26.0, 25.3, 25.0 (re-counted from `run.log` 2026-11-14: 400 solves, mean 27.275, range 25-38; first block holds the maximum). The max
     slip rate of this case rises from 1e-12 to 1.479e-7 m/s in these 200 steps (final value identical to
     0.1479348E-06 in the exact 200-step run of `runs/20261114_blr-widelong/..np16_base`: different run
     directories, ranks (32 against 16) and solvers, so not a wrong-file read; the comparator below is the
     second statistic), so the 200 steps do cross five orders of magnitude of slip rate, and iterations per
     solve fall with the warm start rather than rising: there is no iteration growth through the change at
     this sampling (a per-step slip-rate trajectory was not recorded; `log/cycle0.log` prints it at
     output steps only; the run is aseismic-to-accelerating, not an event with rupture). Output against the
     exact baseline (repo comparator, `compare_series` / `compare_netcdf`, rtol 1e-9, 33 compared files):
     13 of 33 fail; worst per-file max|a-b|/max|a| 1.1e-4 (`fltst_strk+000dp+000.dat`, and 1.0e-7 to 3e-8
     for netCDF `disp`/`fault` fields: float32 floor). Most station-file failures are entries near zero
     (first message: row 200 column 7, `2.466e-10` against the reference; two files fail on non-zero values, see the matched-pair table below), not diagnosed
     further. So the SOR variant is inexact over 200 steps as it is over 3, and not by a margin that the
     tolerance of the gold gate covers.
     Slip-rate-change summary (200 steps, wide, 32 ranks, MEASURED 2026-11-14 15:11-15:41 CST, matched pair back to back,
     `runs/20261114_event2/`, `scratch/bench/sub13.sh`; the earlier unmatched `..._ev32` and 16-rank `np16_base` runs
     are superseded by it):

     | solver | its/solve through the change | setup / loop s | s/step (loop / 200) | host load before | accuracy against the exact run of the same ranks |
     |---|---|---|---|---|---|
     | GAMG CG (SOR), `ev32b` | 27.275 mean, 25-38 (identical to `ev32`'s count, a deterministic solve; loops differ, 2035.7 s there, so not a wrong-file read) | 5.6 / 1747.7 | 8.74 | 67.9 | 13 of 36 compared files fail (rtol 1e-9 netCDF, 2e-6 station files); worst netCDF 1.1e-7 of field scale (`disp.00001.nc`, float32 floor), station files fail mostly on near-zero entries (`fltst_strk+000dp+000`, row 200, column 7: 2.466e-10 against 4.19e-17; `srfst` rows 166 and 199, column 4; `cplot_EQquasi.txt` row 5099, column 6) and two at 5.7e-4 to 1.4e-3 relative on non-zero values (`fltst_strk+200dp+000` row 106, `fltst_strk-200dp+000` row 166, column 7) |
     | exact MUMPS (ICNTL(14)=100), `ex32` | 1 (preonly) | 191.8 / 725.8 | 3.63 | 36.5 (contains the GAMG run's tail) | reference |

     Loop ratio 2.4x (GAMG slower), against 2.5x in the 3-step matched pair at 32 ranks: no change in the ratio through the
     slip-rate rise (1e-12 to 1.5e-7 m/s), where GAMG's iterations per solve fall from 32.15 to 25.0 per 20-step block.
     Exact's setup is 191.8 s against GAMG's 5.6 s, but at 5.1 s/step less in the loop (8.74 - 3.63) exact is ahead
     after 37 steps, so GAMG does not win on total time past that. Comparator: `compare_series`/`compare_netcdf` of
     `tests/e2e/cases.py` on `result/cycle0`, one-off script, not committed.

     **Why wide needs 63 iterations and bp1002 10:** not wide-specific. The control `bp8.qdc.gs.10`
     (1.96 M equations, no enlarged box) at 16 ranks takes 64.0 iterations per solve (62-67), the same
     as wide's 63.0; GAMG CG on it: setup 5.6 s against 80.8 s exact, loop 49.3 s against 8.1 s (6.1x),
     RSS 1.44 against 4.47 GB, worst diff 1.1e-07, 9 of 33 files fail. The AMG hierarchy has 5 levels on
     wide against 4 on bp1002 with operator complexity ~1.15 on both, so the growth is not coarse-grid
     cost; what separates bp1002 (163 k equations, 10 iterations) from the BP8 meshes is size or the
     BP8 fault geometry, which these two points cannot separate (a mesh-refinement series of one geometry
     would; not run). Not examined: the near-null space quality on fault split nodes.
   - **Tight tolerances pass; BLR as a CG preconditioner does not win (2026-11-14, conductor 11; MEASURED, indicative, host load 6-12 before each bp1002 run; spike binary `spike-sub` 7d469dc, rebuilt in a fresh worktree, runtime options only: `-eq_plain_ksp -ksp_type cg -eq_guess_per_tag`, `-pc_type cholesky` with MUMPS and `-mat_mumps_icntl_35 1 -mat_mumps_cntl_7 <eps>` for BLR, `-pc_type gamg` with near-null and SOR for GAMG).** Comparator: the table's, run against an exact run of the same binary, rtol 1e-9 on every compared file; NOT the `e2e_fast` gold gate, which was not run on these options. bp1002, 8 ranks, 101 steps (`runs/20261114_blr-pc/`, `runs/20261114_gamg-tight/`; exact beside them: setup 3.21 s, loop 11.42 s, 0.494 GB per rank):
     | option | KSP its/solve (max) | setup s | loop s | peak RSS GB per rank | files failing (of 25) |
     |---|---|---|---|---|---|
     | BLR 1e-8 PC, CG rtol 1e-12 | 2.00 (2) | 3.32 | 21.4 | 0.501 | 0 |
     | BLR 1e-6 PC, CG rtol 1e-12 | 2.18 (3) | 2.81 | 23.5 | 0.463 | 0 |
     | BLR 1e-4 PC, CG rtol 1e-12 | 4.21 (5) | 2.47 | 31.8 | 0.445 | 0 |
     | BLR 1e-4 PC, CG rtol 1e-10 | 3.32 (4) | 2.53 | 24.9 | 0.440 | 5 (worst 3.8e-9, `disp`) |
     | GAMG CG (SOR) rtol 1e-11 | 11.12 (13) | 0.95 | 40.9 | 0.319 | 0 |
     | GAMG CG (SOR) rtol 1e-12 | 12.21 (14) | 0.94 | 44.2 | 0.319 | 0 |
     So the two cheap "not run" items on GAMG CG are answered at this size: rtol 1e-11 and 1e-12 pass the 1e-9 comparator (rtol 1e-10 failed 3 of 25 on 11 steps at 16 ranks, a different case); and BLR 1e-4, which fails as a direct solve, passes as a preconditioner under tight CG. Neither is faster than exact on bp1002 (loops 1.9-2.8x and 3.6-3.9x exact). Wide, 16 ranks, 10 steps (`runs/20261114_blr-pc-wide/`, host load 12-22, ICNTL(14)=100 throughout): exact setup 317.7 s, loop 53.2 s (5.32 s/step), 13.46 GB; BLR 1e-8 PC, CG rtol 1e-12: setup 139.6 s, loop 54.1 s (5.41 s/step), 2.00 its/solve, 10.99 GB, 3 of 33 files fail (worst 1.4e-8 of field scale, `disp.00001.nc`); BLR 1e-6: setup 116.0 s, loop 77.4 s (7.74 s/step), 3.70 its, 10.65 GB, 2 of 33 fail (worst 1.2e-8). So no loop speedup on wide: two iterations of a solve that is 1.9x faster than exact is parity, and it does not pass 1e-9 there (netCDF `disp` at 1e-8 of field scale, below the float32 one-ulp floor of 6e-8 but above the comparator). Gains are setup (2.3-2.7x) and 18-21 % memory. GAMG CG at tight rtol on wide, the near-null space on fault split nodes, and the gold gate on these options were not run.
     **Controls on the wide BLR-PC result, 2026-11-14 16:30 (conductor 11, MEASURED; coordinator's suggestions).** (1) Noise floor: exact against exact on wide passes the same comparator, 33 of 33 files at 1e-9, for a same-rank rerun (`krylov4` against `blr-wide`, 16 ranks, 3 steps) and across rank counts (16 against 32, `blr-wide` against `blr-wide2`); at 200 steps (16 against 32 ranks, `blr-widelong` base against `event2` ex32) the netCDF files pass and only three `fltst` `.dat` log10 slip-rate columns fail (the comparator applies rtol 2e-6 to series files; worst -26.095 against the floor sentinel -30 at row 132, column 5; the column the consolidated table excludes). So the comparator floor on wide is below 1e-9 and the 1.4e-8 `disp` differences are solver error. (2) Stopping test: the runs already used `-ksp_norm_type unpreconditioned`; `-ksp_monitor_true_residual` (`runs/20261114_blr-pc-wide2/`, wide, 16 ranks, 3 steps, BLR 1e-8 PC) shows the monitored and true residuals identical, and at CG rtol 1e-12 (2 iterations, ||r||/||b|| 4.0e-13 at step 1) `disp.00001.nc` still differs from exact by 1.388e-8 of field scale (1 of 33 files fail), i.e. a relative residual of 4e-13 leaves a displacement error ~3e4 times larger (an ill-conditioning amplification, read from these two numbers, not a measured condition number). At rtol 1e-15 (3 iterations, 1.0e-18) 33 of 33 files pass. So BLR-preconditioned CG on wide can pass the 1e-9 comparator, at one more iteration: loop 25.5 s (rtol 1e-15, 3 iterations) against 17.8 s (rtol 1e-12, 2 iterations) for the 3 steps (host load not controlled), i.e. 8.5 s/step against exact 5.3 s/step at 10 steps, so it still does not beat exact on time. This also changes how "GAMG CG at rtol 1e-12 passes on bp1002" reads for wide: a tolerance that passes on one case is not evidence for another, and GAMG CG on wide was not run below rtol 1e-10 (6 of 33 failing) until the next paragraph. (3) Per application: `EQ_WALL` kspsolve over the 10-step wide runs, 20 solves: exact 49.9 s = 2.50 s per application; BLR 1e-8 PC 51.3 s over 40 applications = 1.28 s per application (1.95x cheaper, matching the direct BLR 5.52 against 2.87 s/step, 1.92x). The tie of 5.41 against 5.32 s/step is therefore the iteration count (2), not a slower BLR application; the gain over exact is setup and memory only.
     **GAMG CG on wide at tight rtol, 2026-11-14 16:55 (conductor 11, MEASURED, indicative; `runs/20261114_gamg-wide-tight/`, spike binary, 16 ranks, 3 steps, near-null + Richardson/SOR + previous-step guess, `-ksp_norm_type unpreconditioned`; compared with the 3-step exact run `20261114_blr-wide/..np16_base` at the table's comparator, 33 files).** rtol 1e-12: 58.0 iterations per solve (max 60), setup 10.0 s, loop 122.4 s (load 5.2), 2 of 33 files fail (`disp.00003.nc`, `disp.r.nc`, worst 8.4e-9 of field scale); rtol 1e-14: 68.7 (70), loop 149.8 s (load 17.8), 0 of 33 fail; rtol 1e-15: 74.2 (76), loop 160.2 s (load 18.9), 0 of 33 fail; peak RSS 2.54 GB per rank in all three (exact 12.1-13.5 GB). So an iterative solve passes the 1e-9 comparator on wide at rtol 1e-14, at 41-50 s/step against exact 5.3-6.9 s/step (7-9x slower; two exact baselines exist, 6.0-6.4x against 8.32 s/step and 7.3-7.8x against 6.88, see conductor 12 below), setup 10 s against 318-336 s and 4.8x less memory; the two tolerances that pass differ by one decade from the one that fails, consistent with the displacement amplification above. Not verified: that the pass holds over 200 steps or through the slip-rate rise, the gold gate on these options, any rank count other than 16.
     Stack check, 2026-11-14 16:30: #76, #77, #82, #83, #85 show MERGEABLE and CLEAN with CI success (`gh pr view`); #87 is a draft spike with CI success. None needed a rebase.
   - Open (2026-11-14 12:15): `-11` 60-run batch FINISHED 2026-11-14 12:34, 60 of 60 clean (`runs/20261114_ksp-stress2/results.txt`: `rc=0`, `rc=0` in all 60 (an abort returns rc 1, as the 64-rank sighting did; the `-11` text goes to `log/cycle0.log`, which the batch's grep on the run log did not read), 60 of 60 logs read `INFOG(1) = 0` and none negative (re-checked 2026-11-14 with the pattern `INFOG\(1\) *= *-`; the batch script's own INFOG pattern had no space before `=` and could not match); `ALLDONE` in `rc`; binary 1.24.4, 8 ranks, `test.bp8.qdc.gs.10`, 3 steps, solver 3, MUMPS ICNTL(4)=3): the row's second closing condition (60 clean runs) is met; with the 0 of 40 earlier and 1 of 11 reported, the `-11` stays an unreproduced single observation (closing the row is the board owner's); sub4 and the bp5 GAMG CG run are harvested (table rows; 12:35). Wide subdomain-direct, 1 block per rank (`runs/20261114_subdirect/`, MEASURED, host load 13.5, indicative): setup ~0, loop 1000.6 s against 20.6 s exact (48x slower), 229 CG iterations per solve (max 247), peak RSS 3.36 against 12.07 GB per rank (3.6x less), worst difference 1.1e-7 (`disp.00001.nc`, float32 floor), 9 of 33 files fail: it loses on time by a wider margin than GAMG CG (97 s) and is inexact. bp1002 at 16 ranks: loop 15.7 s against 0.94 s exact (16.7x), 66 iterations, 14 of 25 fail.
     **Conductor 12, 2026-11-14 16:55 CST (MEASURED where marked; the rest read from source, not run).**
     *Full `e2e` tier on the stack head* (`dd-2d` c0a3160, `par.solver = 3` forced, `scratch/bench/gate_full.sh`): running since 16:40, result not in yet; it goes on the board in the next PR with counts and failures by name. Nothing is pushed to the stack branches until it ends.
     *Code audit of the full stack diff (`origin/master...origin/dd-2d`), desk read only, nothing built or run: no BLOCKER, no MAJOR, 9 MINOR (line numbers on `dd-2d`).* (1) `docs/user/parameters.md:131` and `scripts/defaultParameters.py:161` say "no bp 8" for solver 3, but bp 8 runs and is tested. (2) `faulting.f90` stops 501/502 and the solver-2-without-PETSc stop (`eqquasi.f90:~103`) became `MPI_ABORT`: exit status now comes from the launcher (behaviour change on solvers 1/2). (3) `nsmp = 0` (`eqquasi.f90:~303`) makes the padding columns of `eqquasi.mesh.nsmp.nc` 0 instead of uninitialised when faults differ in size (output change on solvers 1/2). (4) The solver-3 restart path (`netcdf_io.f90:~671/761/805`) is run by no test; every DD test starts at cycle 0. (5) Every solver-3 test skips on a binary built without PETSc. (6) `tests/e2e/test_benchmarks.py:~33-35` detects PETSc through `ldd`: a statically linked PETSc reads as absent and every DD test skips. (7) The pure-Python comparator tests (`test_benchmarks.py:~807-883`) are marked `e2e_fast`, so neither the fast tier nor CI runs them (an existing owner question: move them to `tests/unit`). (8) The 4-byte node-count guard at `solveTimeLoopPETScDD.f90:128` runs after the counts are already made in 4-byte integers. (9) `netcdf_io.f90:~356-365` zero-fills each `fault.*.nc` with many separate `nf90_put_var` calls per snapshot (cost, not correctness). Found clean: collectives and deadlocks, fault-node ownership and halo exchange, node numbering, integer overflow at 3.6 M equations (the first 4-byte limit is the MPI-IO write count past 4.17 M owned fault nodes on one rank), solvers 1/2 otherwise unchanged, build without PETSc, version 1.24.4. Not read: `faulting.f90` outside the hunks, the `exitCriteria` body, the profile-output routines, `solveTimeLoopPETSc.f90`. Plan after the tier result: fix 1, 7 (as far as the owner question allows: a marker change in an existing file, not a new file) and 8 on the owning branches in existing files, re-gate; the rest wait for the owner.
     *How a user passes `-mat_mumps_icntl_14 100` on the merge-bound solver 2/3 paths today (read from source, the merge-bound binary not run with it):* through the PETSc options database, with no source change. `PetscInitialize(PETSC_NULL_CHARACTER, ...)` (`solveTimeLoopPETSc.f90:126`, `solveTimeLoopPETScDD.f90:109`) reads `PETSC_OPTIONS`, `~/.petscrc` and `./.petscrc`; `KSPSetFromOptions` runs after `PCFactorSetMatSolverType(..., MATSOLVERMUMPS)` (`:428`, `:549`), so the MUMPS options are read at factorization. `export PETSC_OPTIONS="-mat_mumps_icntl_14 100"` before `bash run.sh` is enough on one node (the generated `run.sh` passes the launcher the inherited environment; for several nodes add `-x PETSC_OPTIONS` through `MPIRUN_ARGS`). The solver-2 whitelist guard (`solveTimeLoopPETSc.f90:~449-472`) rejects other KSP/PC type combinations, not MUMPS control parameters. Every ICNTL(14) run on this row used exactly that route (`PETSC_OPTIONS` set from `SPIKE_OPTS` in `scratch/bench/runcase_sub.sh:8`, spike binary). `docs/user/` does not mention it (docs gap, owner's call whether to document). A default ICNTL(14) in the source stays the existing owner question above.
     *Independent audit of #114's wide GAMG table (quantitative-claim auditor, 19 tool calls; logs read, comparator re-run on the 33 files):* iterations per solve (58.0/60, 68.7/70, 74.2/76), setup 10.0 s, loops 122.4/149.8/160.2 s, host loads, 2/0/0 of 33 failing (`disp.00003.nc`, `disp.r.nc`, 8.4e-9), RSS 2.54 GB and the 4.8x memory ratio all recompute. The EXACT baseline figures did not: against the stated baseline `20261114_blr-wide/..np16_base` (`runInfo.json` `time_loop_seconds` 24.96 s over 3 steps, 343.6 s setup, 12.25 GB per rank) the correct numbers are 8.32 s/step, setup 343.6 s, 12.25 GB; the board's exact figures came from a different exact run of the same case (`krylov4/..np16_exact`: 6.88 s/step, setup 331.3 s, 12.07 GB, table row above; conductor 12 first reported no matching file, wrongly, and corrected here on re-reading the table). Corrected reading: the two passing runs are 49.9 s/step (rtol 1e-14) and 53.4 s/step (1e-15), so 6.0x and 6.4x slower than exact on wide at 16 ranks (the failing rtol 1e-12 run, 40.8 s/step, is 4.9x), setup 10 s against 343.6 s, memory 4.8x less. Also: the 41-50 s/step range spanned 1e-12 to 1e-14 and included the failing run; the repo's `CATEGORIES` has no `disp.*` entry, so `pytest` alone would not compare the two files that fail at 1e-12 and the 33-file harness that produced the table is not in the repo; the GAMG `runInfo.json` records `preonly`/`cholesky` although the solves were CG (the log's `EQ_KSP` lines are the evidence of the solver used); RSS is `rss.*` kB/1000, the log's largest rank reads 2.42 GiB. Whether the exact wide 3-step runs elsewhere on this row (5.3-6.9 s/step) are other loads or other rank counts was not traced; the ratio is 6.0-6.4x against `blr-wide/..np16_base` (8.32 s/step) and 7.3-7.8x against `krylov4/..np16_exact` (6.88 s/step); two exact runs of one case differ by 21 % in loop time, so read it as 6-8x.
     **Full `e2e` tier on the stack head, 2026-11-14 18:22 CST (conductor 12, MEASURED; `runs/20261114_gate-full/{full.out,junit.xml,full.rc,log.txt}`, `scratch/bench/gate_full.sh`).** `dd-2d` c0a3160 (worktree detached there, binary built from it, host `cotopaxi`, `MACHINE=conda-linux`), `par.solver = 3` forced through a throwaway edit of `tests/e2e/test_benchmarks.py` in that worktree, `python3 -m pytest -q -rs -m e2e tests`: rc 0 (`full.rc`), 90 passed, 45 skipped, 0 failed, 0 errors, 287 deselected, 6098 s (16:40:35-18:22:14). Skips by reason (`-rs`): 10 x no reference at `data/test.bp1002.qdc.zone.2500/cycle0` (that gold does not exist anywhere: `tests/e2e/cases.py:96` records the case as pending its reference, so these ten are not exercised, not a provisioning artifact; `data/` in the main checkout and the worktree list the same nine directories); 1 no restart files, 4 no offfault, 8 no perfault, 9 no profile files, 4 no summary.json, 9 no section 4.3 profiles, each "this reference holds none" for the category in that gold; none is a missing PETSc or a missing binary. The tier ran with solver 3 forced, so it exercises the DD path on every case it has a gold for; solver 1/2 on the stack head are covered by CI's tier, not by this run. Docs-only commit 0bc146b (audit item 1: "no bp 8" removed from `docs/user/parameters.md` and `scripts/defaultParameters.py`) was then pushed to `dd-2d`; no `src/` change, so this result stands for it. Audit item 7 cannot be done by a marker change: `tests/conftest.py:111` adds the tier marker from the directory, so only moving the comparator tests under `tests/unit` (a new file, owner) takes them out of the e2e tier; item 8 needs a `src/` version bump and a restack of #76/#77/#82/#83/#85, not worth it before the owner decides on the stack. Both listed for the owner with items 2-6 and 9.

### Part 2: board lines 1129-1508 (conductor 24 to conductor 30 entries)

### Row 1, conductor 24 interim harvest and hand-off (2026-11-18, interim, not closed)

Vista (aarch64 Grace, 72 cores and 117 GB per node, gcc 14.2, Open MPI 5.0.5, PETSc 3.25.5 with MUMPS, binding `--map-by ppr:N:node:PE=1 --bind-to core`), wide case, solver 3. State: MEASURED, one run per rung, not yet compared at 1e-9.

| ranks | result | factorization | s/step | peak RSS largest rank / summed |
|---|---|---|---|---|
| 32 (4 nodes, diag job) | passed | 354.8 s | 1.136 | 7113 MB / 190,275 MB |
| 64 | MUMPS failure, KSP -11 | n/a | n/a | n/a |
| 144 | passed, default ICNTL(14)=35 | 87.2 s | 0.5864 | 2294 MB / 253,362 MB |
| 288, 576 | MUMPS failure, KSP -11 | n/a | n/a | n/a |

Strong-scaling efficiency against 32 ranks, 144 ranks: 1.136/0.5864 = 1.94x speedup on 4.5x ranks, 43 %. Summed memory grows 190 to 253 GB. bp1002 at 8 ranks on Vista: 0.0427 s/step. Local reference for the wide case: `runs/20261118_vista/local/wide40_np32` (5.45 s/step on a contended host).

Diagnoses, from logs only (no file:line yet):
1. Ladder 1, wide at 32/64/144 ranks died with `free(): invalid next size`: Open MPI 5.0.5 `prterun` crashes when given `--host` with 4 hosts; works with 8 hosts or no `--host`. Fix: drop `--host`.
2. Ladder 1 and 2, wide at 288/576 (and 64): KSP -11. With `-mat_mumps_icntl_4 2` the 288-rank diagnostic shows INFO(1) = -9 (workspace too small) on one rank at ICNTL(14)=35. Raising ICNTL(14) is the fix under test.
3. Script lesson: ladder 2 retried on a grep for -9, but MUMPS prints nothing unless ICNTL(4) >= 1, so the retry never fired. Ladder 3 sets ICNTL(4)=1 and retries unconditionally at ICNTL(14)=100 then 250.
4. Chain-script lessons: `grep -c BUILD_OK` counted the `set -x` trace line as well (2 instead of 1); a watcher ran `gh pr view` outside a git repo.


Hand-off, for a fresh conductor:
- Vista job 1151045 (`runs/20261118_vista/ladder3_job.sh`: np64, np288, np576, ICNTL(4)=1, ICNTL(14)=100 then 250). Results under `$SCRATCH/eqq_vista/ladder_diag/run/*_r3` (rc.a*.txt, run.log under case/). Harvest each rung, fill the table, compute efficiency, add hardware from `ladder_diag/run/hardware.txt`. SU spent so far about 8 of 150, ladder 3 about 2 more.
- Local full wide slip-to-traction run, PID 2368801, `runs/20261118_c24-s2tfull/`, via `scratch/bench/c24_s2tfull.sh`; build was at batch 598 of 1913 at 2201 s (3.7 s/batch), expected build end about 05:10 on 2026-11-18 then 40 steps; `DONE` and `cmp_vs_exact.txt` appear on finish. Proposal 7 falsifiers: any file over 1e-9, build over 3 h, summed peak RSS over 1.5x the exact reference.
- 1e-9 comparisons owed: every wide Vista rung against the local reference with `cmp_c11.py`; bp1002 (8 ranks, Vista) against the c22 solver-3 result.
- Proposal 6 (single precision + BLR + Fischer on Vista) not started; waits on the ladder harvest and an SU tally.
- Ask the rules specialist to draft rules from lessons 3 and 4 and the launcher crash.
- Worktrees to keep: c23-read, c23-board, c24-board, owner-relays-2, spike-blr, gate-full, lapusta-xi and the agent-* worktrees listed in the session log; agent-a07d3a48124b0f9b0 is locked.

### Row 1, conductor 25: Vista ladder harvest, comparator verdicts, two open questions (2026-11-18 04:10 CST; MEASURED once each, not closed)

Machine: Vista (TACC), GH nodes used CPU-only (72 Neoverse-V2 cores, 117 GB, 9 NUMA domains), gcc 14.2.0, Open MPI 5.0.5, PETSc 3.25.5 with MUMPS, netcdf 4.9.2, binary 1.24.5 solver 3, `--map-by ppr:<ppn>:node:PE=1 --bind-to core`, no `--host`. Job 1151045 (8 nodes, 6 min 16 s) finished: np64, np288, np576 all rc=0 with `-mat_mumps_icntl_4 1 -mat_mumps_icntl_14 100`; the ICNTL(14)=250 retry never ran (not needed). Evidence: `runs/20261118_vista/vista_rungs/` (tarball `c25_all.tgz`, md5 3933cace99cb8c8debe008a84db4ff83, copied over the control socket and the md5 matched on both ends; per-rung `run*.log`, `rc*.txt`, `result/cycle0`, mesh files excluded).

Rungs, wide (BP8 GS wide, 1,231,276 nodes, 40 steps, exact distributed direct), one run each, not repeated. Factorization s / time loop s / s per step (loop over 40) / largest-rank peak RSS MB / summed MB / layout; ICNTL(14) is 35 (default) at 32 and 144, 100 at 64, 288, 576, so memory is not like for like:

| ranks | nodes x ppn | factorization | loop | s/step | peak rank | summed | ICNTL(14) |
|---|---|---|---|---|---|---|---|
| 32 | 4 x 8 | 354.8 | 45.45 | 1.136 | 7113 | 190275 | 35 |
| 64 | 4 x 16 | 153.9 | 31.91 | 0.798 | 4638 | 260228 | 100 |
| 144 | 4 x 36 | 87.2 | 23.46 | 0.586 | 2294 | 253362 | 35 |
| 288 | 8 x 36 | 59.3 | 21.42 | 0.535 | 2235 | 374793 | 100 |
| 576 | 8 x 72 | 50.0 | 21.83 | 0.546 | 2279 | 513511 | 100 |

Efficiency against the 32-rank rung (speedup / ranks ratio): factorization 64: 1.15, 144: 0.90, 288: 0.66, 576: 0.39; loop 64: 0.71, 144: 0.43, 288: 0.24, 576: 0.12. This is NOT a clean strong-scaling curve: ranks per node change 8, 16, 36, 36, 72, nodes change 4 to 8 at 288, and ICNTL(14) differs. Read it as: factorization keeps improving to 576 ranks (7.1x for 18x ranks), the per-step loop stops improving past 288 (0.535 against 0.546 s). Assembly and solve are not timed separately by this binary (it logs factorization, time loop, per step only); the split needs a `-log_view` rerun. bp1002, 8 ranks, 1 node: factorization 2.56 s, 0.0427 s/step.

Comparator (`scratch/bench/cmp_c11.py`, 1e-9, 25 or 33 files):
- bp1002 8 ranks Vista against the local solver-3 8-rank result `runs/20261118_c22-metrics/bp1002.qdc.2500_s3_np8`: `compared 25 fail 0` (cross-architecture, aarch64 against x86). This one passes.
- wide, every rung against the local 32-rank reference `runs/20261118_vista/local/wide40_np32`: FAIL at the 1e-9 bar (4 to 6 of 33 files; also against the Vista 32-rank rung). Causes read from the files, each rung:
  1. `cplot_EQquasi.txt` and `cplot_ruptarea_trac_slip.txt` have NUL-byte holes (same file size, NUL runs; NULs 43690 to 1322522 per file, none in bp1002) on every multi-node rung, persisting on disk when counted on the Vista login node. `$SCRATCH` on Vista is NFSv3 with `nconnect=8`. Only rank 0 writes these (`writeResults`, `src/eqquasi.f90:301`). Cause of the holes not established (an NFS write artifact is the hypothesis; no control run on node-local disk). The intact rows (7544 to 10113 of 10201) match the reference to at most 1.1e-13 of column scale, all 16 columns, every row key found.
  2. `disp.00001.nc` (float32): worst 2.4e-8 of the component scale, 1.4e-8 to 2.4e-8 in all rungs, identical across ranks (np32 and np144 give the same worst entries), so architecture, not scaling; `disp.00040.nc`: 1.0e-9 to 3.7e-9.
  3. `fltst_strk+000dp+000.dat`: in-plane columns 0.0 difference at every row; only the out-of-plane columns differ: slip_3 (1e-27 scale), shear_stress_3 (1e-19) and slip_rate_3 in log10 (reference exactly -30, i.e. floor, Vista -29.0 to -29.9 from step 30: roundoff 1e-29 m/s displayed in log space). This is the owner's open out-of-plane comparator-bar item.
  So the wide rungs are timings that completed, with in-plane output matching to roundoff, not passes at the 1e-9 bar. They are not called VERIFIED or passing here.


SU: two readings, both stated. (a) Elapsed node-hours: jobs 1150984, 1151010, 1151018, 1151045 held 8 nodes for 2:01, 7:56, 5:46, 6:16 = 2.9 node-hours plus about 0.02 for builds, about 3 SU at 1 SU per node-hour. (b) With a 0.25 h minimum charge per job (coordinator's reading, from `sacct`: four 8-node `gh-dev` jobs plus three small 1-node jobs that ran): 4 x 8 x 0.25 = 8 plus about 0.75 = about 8.75 SU. I did not read the TACC guide this run, so which reading it supports is unverified; the ceiling is tracked on reading (b), about 9 spent of 150, until the guide or the allocation balance settles it.

Proposal 8 (written before it runs, needs no owner action; amended from my first draft of 36 ranks per node on 1, 2, 4, 8 nodes, because the 32-rank rung already holds 190 GB summed and one 117 GB node cannot hold np36): comparable layouts on 4 and 8 nodes, all at ICNTL(4)=1, ICNTL(14)=100, one attempt each under a 1500 s timeout, no `--host`. 4 nodes: np32 (8 per node), np144 (36), np288 (72), with the existing np64 (16) r3 rung gives ranks 32, 64, 144, 288 on fixed 4 nodes at one ICNTL(14); 8 nodes: np144 (18 per node) new, np288 (36) and np576 (72) existing r3. Plus np144 4 x 36 on `$WORK` (Lustre) as the control for the NUL-hole hypothesis (the `$SCRATCH` filesystem is NFS), and np144 4 x 36 with `-log_view` for the assembly and solve split. Script `runs/20261118_vista/ladder4/ladder4_job.sh`, about 20 min on 8 nodes, about 3 SU of the 150 ceiling (rate assumption as above). Proposal 6 (single precision, BLR, Fischer) stays queued behind it.


### Row 1, conductor 25: full wide slip-to-traction harvest and hand-off (2026-11-18 05:30 CST; MEASURED once, same script, not VERIFIED)

Run `runs/20261118_c24-s2tfull/` (script `scratch/bench/c24_s2tfull.sh`, rc=0 at 05:10:45 CST, `DONE`, `cmp rc=0`): wide BP8 GS, 32 ranks, 40 steps, slip-to-traction operator built in full (ncol 61206, 1913 batches of 32 columns, sparse right-hand sides, rank 0 owns no fault rows), binary 1.24.5 spike path. Machine: cotopaxi, 2 x AMD EPYC 7532 (64 cores), 1007 GB RAM, shared; gfortran 15.3.0 (conda-forge), Open MPI 5.0.10, PETSc 3.25.5 (MUMPS), 32 ranks. Host load 5.3 at start, 38.2 at end (shared, so timings are indicative).

- Build: 6870.5 s for 61206 columns = 0.1122 s per column (3.59 s per batch of 32); the operator is built once per mesh and fault, the 40-step loop reuses it.
- Loop: 31.43 s, 0.786 s/step (40 steps). Exact reference, same case and ranks, `runs/20261118_vista/local/wide40_np32`: 218.1 s, 5.45 s/step (load 5.8 to 38.3). Ratio 6.9x per step; break-even against that reference at 6870 / (5.45 - 0.786) = about 1470 steps (against the 3.3-3.5 s/step exact batches: 6870 / (3.4 - 0.786) = about 2600 steps). Factorization line of the log: 228.3 s (the exact factorization is still done in setup).
- Memory: peak RSS at the end, largest rank 10571 MB, summed 231906 MB (rank files: max 10824 MB, sum 237303 MB, last sample); after mesh setup 74.8 MB largest, 2370 MB summed. Exact local reference peaks are about 6.8 GB largest rank, 186 GB summed (timing-pairs text above), so the operator costs about 1.55x the largest rank and 1.25x the sum.
- Correctness: comparator `cmp_c11.py` at 1e-9 against the exact local reference: `compared 33 fail 0`. In-run self-check against the exact solve: step 1 max traction difference 1.28e-12 (scale 1.10e2), step 40 6.58e-10 (scale 3.64e4, 1.8e-14 relative), displacement 1.24e-23 (scale 7.5e-9). Same architecture as the reference, so none of the Vista cross-architecture issues apply.
- Reading: the full operator reproduces the exact solve to roundoff on wide at 32 ranks and turns a 5.45 s step into 0.786 s after a 1.9 h one-time build; it pays only for runs of more than about 1500 steps, and it is a spike line (owner promotion required). Scaling with cores of this run is not measured (one rank count).

HAND-OFF, conductor 25 (harness count 72 tool calls; times from `date`, state from git and the files above):
- Still owns: Vista job 1151093 (ladder 4, Proposal 8, script `runs/20261118_vista/ladder4/ladder4_job.sh`, 8 nodes, 50 min limit), PENDING on `gh-dev`, start estimated 07:50 CST; the coordinator is watching it. On start or end: harvest `$SCRATCH/eqq_vista/ladder4/run/*` (rc.txt, run.log; rung E is under `$WORK/eqq_ladder4/run`), copy back over the control socket, run `cmp_c11.py` against `runs/20261118_vista/local/wide40_np32` and against the Vista 32-rank rung, count NULs in the cplot files of rung E (Lustre) against B (NFS), read the `-log_view` rung F for the assembly and solve split, extend the scaling table, board PR.
- Proposal 6 (single precision, BLR, Fischer on Vista) not started; runs only after the ladder 4 harvest.
- No wake armed by me; the coordinator wakes the next conductor.
- Worktrees mine: `c23-read` (holds the 1.24.5 binary; ladder 4 cases were built from it). Reaped: `c24-board`, `c23-board`, `c25-scrub`, `c25-board`.

### Row 1, conductor 26: budget reading and Proposal 9 (2026-11-18 05:45 CST; proposal, written before it runs)

Budget read: owner "3 days budget" of 2026-11-16 ends 2026-11-19 16:20 CST (about 34 h left); the binding limit is 100 tool calls, so long jobs go detached under the heavy lock and are harvested by poll. Scope: the solver lines on this row; the owner items stay the owner's. Master 62a4763 (#175 merged, CI success). Vista job 1151093 (ladder 4) still PENDING, watched by the invoking session.

Proposal 9 (local, host cotopaxi, 2 x EPYC 7532, 64 cores, 1007 GB; load 5.8 at 05:38; gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5; every case records load and MemAvailable before and after; each case waits for load1 < 12, max 30 min):
- 9a, quiet-host exact wide reruns (`scratch/bench/c26_exact.sh`, runs in `runs/20261118_c26-exact/`): binary 1.24.5 (`c23-read`), wide BP8 GS, 40 steps, solver 3, no options: two back-to-back 32-rank runs (a, b) and one 16-rank run (c). Question: is the 5.45 s/step of the 2026-11-18 reference a load artifact (3.3-3.5 s/step in the 2026-11-17 batches)? Falsifier: a quiet-load run at or above 5 s/step means the 3.3-3.5 figure is the stale one and the s2t ratio needs restating. Also gives the exact 16 to 32 rank scaling point on one binary. About 25 min.
- 9b, s2t scaling and operator reuse (`scratch/bench/c26_s2t16.sh`, `runs/20261118_c26-s2t16/`): spike binary 1.24.14 (d78d822, spike, not for merge), wide, 16 ranks, `-eq_s2t_build -eq_s2t_sparse -eq_s2t_nbat 32 -eq_s2t_dump <prefix>`; then a second run with `-eq_s2t_load <prefix>` at 16 ranks (the dump is per rank, so it is rank-count specific). Measures: build time at 16 against 6870 s at 32 ranks, loop s/step at 16 against 0.786 at 32, peak RSS per rank and summed, dump size on disk, load time against build time, comparator at 1e-9 against the 32-rank exact reference for both runs. Expected build 3.5-4 h (estimate from 6870 s at 32 ranks with linear scaling; unmeasured). Queued behind 9a on the heavy lock. Falsifiers: any file over 1e-9; load run slower than 10 min; summed RSS above 1.5x the exact reference. No 64-rank s2t run: free memory (235 GB at 05:38) is below its summed footprint plus margin on a shared host.
- Nothing merge-bound; no source change; scripts are scratch helpers (rule 1 proposal is this paragraph).

### Row 1, conductor 26: Proposal 9a harvest, quiet-host exact wide reruns (2026-11-18 06:15 CST; MEASURED, same script, not VERIFIED)

Runs `runs/20261118_c26-exact/` (`scratch/bench/c26_exact.sh`, `harvest.txt` from `scratch/bench/c26_harvest.py`, `DONE`, all rc=0). Machine cotopaxi, 2 x AMD EPYC 7532 (64 cores), 1007 GB, gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5 (MUMPS), binary 1.24.5, solver 3 (preonly Cholesky, 1 KSP iteration), wide BP8 GS, 3,523,272 equations, 40 steps, `OMP_NUM_THREADS=1`, ranks unbound (OS places). Load1 before the run: a 5.24, b 10.72 (decaying tail of a: my own 32 ranks), c 11.36 (tail of b). MemAvailable 360 GB.

| run | ranks | factorization s | loop s | s/step | peak rank MB | summed MB | wall s |
|---|---|---|---|---|---|---|---|
| a | 32 | 184.2 | 109.9 | 2.748 | 6677 | 181515 | 298 |
| b | 32 | 193.1 | 113.6 | 2.841 | 6723 | 180662 | 311 |
| c | 16 | 320.9 | 170.4 | 4.261 | 11549 | 168706 | 528 |

Comparator `cmp_c11.py` 1e-9: a against the 2026-11-18 reference, b against it, and c against a: `compared 33 fail 0` each. Exact 16 to 32 ranks: factorization 1.74x, per step 1.55x (efficiency 0.87, 0.78); a against b differ 3.4 % (same binary, back to back).

Reading, three statements the earlier text must not keep:
1. The quiet-host exact figure for wide at 32 ranks is 2.75-2.84 s/step, not 5.45 (the 2026-11-18 reference, `runs/20261118_vista/local/wide40_np32`) and not 3.3-3.5 (the 2026-11-17 batches, which ran at load 40-100). The reference's 5.45 s/step is unexplained: its `load_after` of 38.3 is not evidence of foreign load, because the 1-minute load average at the end of a 32-rank run includes the run's own 32 runnable ranks (my runs: 5.24 to 37.31 and 10.72 to 37.83 with nothing else of ours running). A mid-run foreign job is the untested remaining cause.
2. The slip-to-traction ratio against exact, with the matched quiet figure: 2.75-2.84 / 0.786 = 3.5-3.6x per step, not 6.9x; break-even 6870 / (2.80 - 0.786) = about 3400 steps, not about 1470 (the s2t loop's own load was 5.3 before, so it is the comparable condition). The 0.786 s/step is still one run.
3. Comparator pass of a, b, c against the old reference means that reference's output is right at 1e-9 even though its timing was slow.
Not done: 64-rank exact (summed footprint near 260 GB against 235 GB free at 05:38 on a shared host). The load gate in my scripts (load1 < 12) reads a figure that includes my own previous run; it only delayed starts, no run was contaminated that I can show.

HAND-OFF, conductor 26 (06:25 CST, harness count 48 tool calls; state from git, `ps`, files): master has #176 (Proposal 9) and #177 (9a harvest, CI run 44302197305 success).
- Still owns: PID 2663360 (`scratch/_logs/c26_chain.sh`, ppid 1) running `scratch/bench/c26_s2t16.sh`: 9b build+dump at 16 ranks started 06:12:52 (1.24.14 PIDs live, 16 ranks, `EQ_S2T_PROG` batch 13 of 1913 at 77 s, about 5.6 s per batch at the start, so about 3 h, ETA about 09:30 CST, indicative), then the load-only run, then comparators; `runs/20261118_c26-s2t16/DONE` on finish; the load-only run is the quiet repeat of the loop. Harvest: `python3 -I scratch/bench/c26_harvest.py runs/20261118_c26-s2t16/bp8*_build runs/20261118_c26-s2t16/bp8*_load`, `cmp_build.txt`, `cmp_load.txt`, `op/` size (`order.txt`), `EQ_S2T built` and load-time lines in each `run.log`; falsifiers are in Proposal 9. Delete `op/` after harvest only if disk is wanted (about 19 GB estimate).
- Ladder 4 (Vista job 1151093) untouched by me: still the invoking session's watch; harvest steps are conductor 25's hand-off above. Proposal 6 stays behind it.
- Worktrees mine: `c23-read` (1.24.5 binary, used by 9a), `c26-board`. No wake armed by me; the invoking session wakes the next step.

### Row 1, conductor 26: Vista ladder 4 harvest (Proposal 8), NUL-hole control, -log_view split (2026-11-18 07:10 CST; MEASURED once each, same script, not VERIFIED)

Job 1151093 (`gh-dev`, 8 nodes, 16:34 elapsed, COMPLETED 0:0; six rungs, all rc=0, `runs/20261118_vista/ladder4/`, results tarball md5 37e67ffcce6e72408ae1ded7e0464473 matched on both ends, extracted under `results/{nfs_scratch,lustre_work}`; `harvest4.txt`, `cmp4.txt`). Machine: Vista (TACC) GH nodes used CPU-only (72 Neoverse-V2 cores, 117 GB per node), nodes c642-002..092, gcc 14.2.0, Open MPI 5.0.5, netcdf 4.9.2, PETSc 3.25.5 with MUMPS, binary 1.24.5 solver 3, `--map-by ppr:<ppn>:node:PE=1 --bind-to core`, `OMP_NUM_THREADS=1`; `$SCRATCH` is NFS (v3), `$WORK` is Lustre. Wide BP8 GS, 40 steps; every rung ICNTL(4)=1, ICNTL(14)=100, one attempt, no repeats (indicative).

| rung | nodes x ppn | ranks | fs | factorization s | loop s | s/step | peak rank MB | summed MB |
|---|---|---|---|---|---|---|---|---|
| A | 4 x 8 | 32 | NFS | 353.2 | 44.03 | 1.101 | 8992 | 225326 |
| B | 4 x 36 | 144 | NFS | 87.1 | 23.80 | 0.595 | 3044 | 305071 |
| C | 4 x 72 | 288 | NFS | 63.9 | 23.51 | 0.588 | 2222 | 373807 |
| D | 8 x 18 | 144 | NFS | 86.2 | 22.19 | 0.555 | 2787 | 302022 |
| E | 4 x 36 | 144 | Lustre | 88.1 | 25.53 | 0.638 | 2721 | 304550 |
| F | 4 x 36 | 144 | NFS, -log_view | 88.4 | 23.61 | 0.590 | 2774 | 307502 |

Fixed 4 nodes, one ICNTL(14) (A, B, C): ranks x4.5 and x9 give factorization speedup 4.05x and 5.53x (efficiency 0.90, 0.61) and per-step speedup 1.85x and 1.87x (efficiency 0.41, 0.21): per-step time stops improving past 144 ranks (0.595 against 0.588 s) while factorization still gains; summed memory grows 1.35x and 1.66x over A. Layout at 144 ranks (B 4 x 36 against D 8 x 18): same factorization (87.1 against 86.2 s), 7 % faster steps on 8 nodes (0.555 against 0.595), single runs, B against F (identical configuration) differ 0.8 %.

`-log_view` (rung F, 144 ranks, 116.6 s total): MatCholFctrNum 68.1 s (58 %) + MatCholFctrSym 20.4 s (17 %) = factorization 76 %; MatSolve 80 calls (2 per step) 20.15 s = 17 % of the run, 0.252 s per solve, 85 % of the 23.6 s loop; the rest of the loop (assembly, time-step bookkeeping, output) about 3.5 s, 0.09 s/step; MatAssembly under 0.1 s. The per-step cost at scale is the two distributed triangular solves, which is why more ranks stop helping.

NUL-hole control: rung E (same case as B, on Lustre) has 0 NUL bytes in `cplot_EQquasi.txt` and `cplot_ruptarea_trac_slip.txt`, against B 277046 / 178750, A 95090 / 26130, C 612174 / 85800, D 980918 / 36660, F 1082948 / 103480 on NFS (files all of full size 5243314 / 1326130). So the holes occur on the NFS runs and not on Lustre, at every multi-node rank count including 32; the filesystem is the supported cause, still only one Lustre run and no single-node large-file control. Whether the output path should sync or write elsewhere stays the owner's (owner item 1 above).

Comparator (`cmp_c11.py`, 1e-9, against the local 32-rank quiet-host-era reference `runs/20261118_vista/local/wide40_np32`, now itself confirmed by 9a): NFS rungs `compared 33 fail 6` (the 2 cplot files, `disp.00001.nc`, `disp.00040.nc` and `disp.r.nc`, `fltst_strk+000dp+000.dat`); Lustre rung E `compared 33 fail 4`: the cplot files pass, the other four remain: `disp.00001.nc` 1.39e-8 of scale, `disp.00040.nc` and `disp.r.nc` 1.0e-9, `fltst` out-of-plane 8 of 451 entries (NFS rungs 6-21 of 451). The 4 remaining failures are cross-architecture float32 and out-of-plane roundoff (owner items 2, 3), not scaling or filesystem. These rungs are therefore not passes at 1e-9.

SU: job 1151093 elapsed 16:34 on 8 nodes = 2.2 node-hours (`sacct` CPUTimeRAW 572544 s over 72 x 8 cores). Reading (a), elapsed node-hours: about 3 + 2.2 = 5.2 spent of 150; reading (b), 0.25 h minimum per job: about 8.75 + 2.2 = about 11 of 150. Still unverified which reading TACC applies.

HAND-OFF, conductor 26, second (06:58 CST, harness count 81 tool calls; state from `ps`, `squeue`, git). Correction: the ladder 4 section's header time "07:10 CST" should read 06:40 CST (written before the host clock showed it).
- Proposal 6 SUBMITTED on Vista (inside the 16 SU cap in Proposal 6; worst case about 3.2 SU): build job 1151356 (`$SCRATCH/eqq_vista/build_blr.sh`: spike-blr 7d469dc tree plus the Vista makefile block taken from the exact build's makefile, version 1.24.4, output `$SCRATCH/eqq_vista/eqq_blr/bin/eqquasi-1.24.4`, PETSc prefix reused; tarball md5 0295cf1307e930106aea234c9a9d6061) then job 1151359 (`p6_job.sh`, `--dependency=afterok:1151356`, 4 nodes, 45 min limit): 4 rungs on wide, 40 steps, ICNTL(4)=1, ICNTL(14)=100: S (single-precision MUMPS PC + CG + Fischer 2/10, rtol 1e-14) and B (S + BLR 1e-8) at np32 (4 x 8) and np144 (4 x 36); the same options as local `scratch/bench/c15/np.sh`. Both PENDING on `gh-dev` at 06:50; scripts and cases in `runs/20261118_vista/proposal6/` (cases made by the spike-blr scripts, 1.24.4 in `run.sh`). Harvest: `$SCRATCH/eqq_vista/p6/run/{S,B}_*/` (`rc.txt`, `run.log`, `result/cycle0`; tar excluding `eqquasi.mesh.*` as for ladder 4), compare with `cmp_c11.py` at 1e-9 against the exact ladder 4 rung of the same layout (`results/nfs_scratch/A*` np32, `B*` np144, note NFS NUL holes in cplot files, use the Lustre-era reading) and against `runs/20261118_vista/local/wide40_np32`; falsifiers in Proposal 6: any file over 1e-9 beyond the known float32 `disp` and out-of-plane items, more than 3 iterations per solve (`ksp_converged_reason` lines), slower than the exact rung (A 1.101 s/step, B 0.595 s/step, factorization 353.2 and 87.1 s). If the build fails read `eqv_blrbuild.1151356.out`; an old-input or makefile mismatch is the likeliest cause. SU: add the two jobs' `sacct` elapsed x nodes to the tally (readings a and b above).
- 9b (local s2t at 16 ranks) unchanged: PID 2663360 alive 06:41, `EQ_S2T_PROG` batch 238 of 1913 at 1359 s (about 5.7 s per batch, ETA about 09:15 CST); the CI of #179 was slow (self-hosted load suspected, unverified), merges lag.
- Tool calls reached 81 of 100: the next conductor (fresh) harvests 9b and Proposal 6; the invoking session wakes it. No wake armed by me.

### Row 1, conductor 27: budget reading, Proposal 9b harvest, Proposal 10 (2026-11-18 09:50 CST; 9b MEASURED once, same script, not VERIFIED; 10 is a proposal, written before it runs)

Budget read: owner "3 days budget" of 2026-11-16 ends 2026-11-19 16:20 CST (about 30 h left); the binding limit is 100 tool calls, so long jobs go detached under the heavy lock and are harvested by poll. Scope: the solver lines on this row; the owner items stay the owner's. Master 33a5bf6 (#180).

9b harvest (`runs/20261118_c26-s2t16/`, `DONE`, both runs rc=0, order.txt). Machine cotopaxi, 2 x AMD EPYC 7532 (64 cores), 1007 GB, gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5 (MUMPS), spike binary 1.24.14 (d78d822, not for merge), wide BP8 GS, 3,523,272 equations, 16 ranks, 40 steps, solver 3, `-eq_s2t_build -eq_s2t_sparse -eq_s2t_nbat 32`. Host load1 11.4 before the build run, 16.0 before the load run, 21.3-21.8 after both (foreign jobs present throughout; 9a was quiet-er: 5.2-11.4 before).

| quantity | 16 ranks, build + dump | 16 ranks, load-only | 32 ranks build (6870 s, 0.786 s/step, Proposal 9) | exact, quiet (9a) |
|---|---|---|---|---|
| operator build s | 10658.7 (0.1741 s/column, 1913 batches) | 48.8 read (`EQ_S2T load read`, `EQ_S2T built sec`) | 6870 (0.1122 s/column) | none |
| setup (factorization) s, `EQ_WALL` | 332.0 | 316.2 | n/a here | 320.9 (16), 184-193 (32) |
| loop s / s/step (40 steps) | 35.47 / 0.887 | 45.34 / 1.133 | 0.786 | 170.4 / 4.261 (16); 2.75-2.84 (32) |
| `EQ_S2T_APPLY` 80 calls s (first column of the line) | 11.82 | 22.15 | n/a | n/a |
| peak rank MB / summed MB (end of run line) | 17211 / 224147 | 17757 / 222640 | n/a | 11549 / 168706 (16); 6677-6723 / 181515 (32) |
| sampled peak (60 s `ps`) rank / summed MB | 15973 / 204044 | 15975 / 193927 | n/a | n/a |
| run wall s | 11031 | 419 | n/a | 528 (16) |
| comparator `cmp_c11.py` 1e-9 against the 32-rank exact reference | `compared 33 fail 0` | `compared 33 fail 0` | | |

Operator dump: `op/w16.00000x`, 16 files, 28 GB (`order.txt`), per-rank sizes 2.9 MB (8 of 16 ranks hold almost none) to 5.1 GB; gitignored. The load run's built-in check lines: step 1 `maxdiff_traction` 1.49e-12 of 1.10e2, step 40 4.77e-10 of 3.64e4 (1.3e-14 relative), displacement 2.5e-23 of 7.5e-9.

Falsifiers of Proposal 9, answered:
1. Any file over 1e-9: NO, both runs 33 of 33 pass against the exact 32-rank reference (cross rank count and cross method).
2. Load run slower than 10 min: NO, wall 419 s; operator read 48.8 s against the 10658.7 s build (218x).
3. Summed RSS above 1.5x the exact reference: NO, 224147 / 168706 = 1.33x at 16 ranks (1.23x against the 32-rank 181515); peak rank 17211 / 11549 = 1.49x, at the edge of that factor per rank.
Expected build 3.5-4 h: measured 2.96 h, better than the estimate.

Readings (single runs; the host was contended, load 11-22):
1. Build scaling 16 to 32 ranks: 10658.7 / 6870 = 1.55x, efficiency 0.78 (the exact factorization scaled 1.74x, per step 1.55x on 9a). Per column 0.174 against 0.112 s.
2. Per step 16 ranks: 0.887 s (build run) and 1.133 s (load run): the two runs differ 28 % with the same operator, same ranks, same binary; the `EQ_S2T_APPLY` total doubles (11.8 to 22.2 s) while the rest of the loop (23.7 against 23.2 s) does not. Cause not established (operator read from disk versus built in memory; NUMA or page placement; foreign load 16 against 11 at the start). Against exact 16-rank 4.261: 4.8x (build run), 3.8x (load run); 32 ranks: 3.5-3.6x (Proposal 9a reading).
3. Break-even restated against the quiet exact figures: 16 ranks, build run: (10658.7 + 332.0 - 320.9) / (4.261 - 0.887) = about 3160 steps; 32 ranks: 6870 / (2.80 - 0.786) = about 3400 steps (Proposal 9a). With the saved operator at 16 ranks the cost is the read plus setup difference: (316.2 + 48.8 - 320.9) / (4.261 - 1.133) = about 14 steps, so any run that reuses a dump of the same mesh, rank count and file pays back inside 14 steps; the dump is per rank count and holds only for an unchanged mesh and material (not verified against a changed case; the loader's guard is not read here).
4. Memory cost of s2t is 1.33x summed (224 against 169 GB at 16 ranks) with the dump costing 28 GB on disk; the factor still dominates the setup (316 s), the operator build is the whole wall in the first run.

Proposal 10 (local, host cotopaxi, same stack; `scratch/bench/c27_s2t16b.sh`, runs in `runs/20261118_c27-s2t16b/`; nothing merge-bound, no source change, scratch helper): reuse the 16-rank dump `runs/20261118_c26-s2t16/op/w16` (not modified: load only reads) with the spike binary 1.24.14. Queue behind the heavy lock, each case waits for load1 < 12 (max 30 min):
- 10a, repeatability of the load-only per-step time: two more 40-step load runs at 16 ranks (`_loadr1`, `_loadr2`). Question: is the load run's 1.133 s/step or the build run's 0.887 the typical figure, and does `EQ_S2T_APPLY` move with it. Falsifier: either run over 1e-9 against the exact 32-rank reference, or a spread over 15 % between the two (then the 28 % gap is host noise and the 0.786-0.887 figures carry the same uncertainty).
- 10b, longer horizon: a 400-step load run at 16 ranks (`_load400`) and a 400-step exact 16-rank run (binary 1.24.5, `c23-read`, `_exact400`), comparator at 1e-9 of the s2t run against the exact one (the same comparator, 33 files). Question: do the 40-step conclusions (1e-9 pass, 3.8-4.8x per step) hold at 10x the steps, and does s/step drift over the run. Falsifier: any file over 1e-9 at 400 steps; s/step over steps 41-400 more than 15 % off the first 40; exact 400 steps taking over 2.5 h (timeout 9600 s). Expected about 7 min (load400, at 1.1 s/step) and about 35 min (exact400) plus setup; the 400-step case writes its own output under the run folder (about 50 MB, no gitignored data from other runs touched).
- No rank-count change (the dump is per rank), no 64-rank run (memory), no other s2t options; promotion of any option stays the owner's.

### Row 1, conductor 27: Proposal 10 harvest, operator reuse and 400 steps (2026-11-18 10:40 CST; MEASURED once each, same script, not VERIFIED)

Runs `runs/20261118_c27-s2t16b/` (`scratch/bench/c27_s2t16b.sh`, `DONE`, all four runs rc=0, order.txt, cmp_*.txt). Same machine and stack as 9b (cotopaxi, 2 x EPYC 7532, 64 cores, 1007 GB, gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5 MUMPS, solver 3, wide BP8 GS, 16 ranks); s2t runs use spike binary 1.24.14 (d78d822) with `-eq_s2t_load runs/20261118_c26-s2t16/op/w16`, exact run binary 1.24.5. Host load1 before/after each run: r1 5.3 / 21.2, r2 12.8 / 21.3, load400 14.1 / 21.4, exact400 17.7 / 19.9 (foreign jobs present; `load_after` includes the run's own 16 ranks). MemAvailable 371 GB at start.

| run | steps | setup (factorization) s | operator read s | loop s | s/step | peak rank / summed MB (end of run) | wall s |
|---|---|---|---|---|---|---|---|
| s2t load r1 | 40 | 322.2 | 6.2 | 40.38 | 1.009 | 17767 / 220536 | 377 |
| s2t load r2 | 40 | 316.7 | 3.3 | 61.68 | 1.542 | 17570 / 222019 | 390 |
| s2t load 400 | 400 | 331.2 | not extracted | 244.95 | 0.612 | 17458 / 221544 | 587 |
| exact 400 | 400 | 296.4 | none | 1566.8 | 3.917 | 11786 / 174466 | 1907 |
(9b for reference: load 40 steps 1.133 s/step, read 48.8 s; build run 0.887 s/step.)

Comparator (`cmp_c11.py`, 1e-9): r1 and r2 against the 32-rank exact reference: `compared 33 fail 0` each. load400 against exact400: `compared 35 fail 3`, the three files `fltst_strk+000dp{+000,+200,-200}.dat`, all in out-of-plane columns. I diffed `fltst_strk+000dp+000.dat` column by column (401 rows): the in-plane columns (Time, Slip_2, Slip_rate_2, Shear_stress_2, Pore_pressure, Darcy, State) have maxdiff exactly 0 over 401 rows; the differing columns are Slip_3 (scale 1.0e-18 m, maxdiff 1.3e-18), Shear_stress_3 (scale 4.7e-15 MPa, maxdiff 1.0e-14) and Slip_rate_3 (log10 m/s, floored at -30, maxdiff 8.1, first row 46). The in-plane `cplot` slip and rupture files, `disp` files and the other 30 files pass at 1e-9 after 400 steps. This is the out-of-plane roundoff class already known at 40 steps on the Vista cross-architecture runs (owner item 3, the comparator bar for out-of-plane files), here between two methods, and it is not claimed to be a pass: the falsifier "any file over 1e-9 at 400 steps" fires formally for 3 of 35 files. No same-method control (exact against exact at another rank count at 400 steps) was run, so whether exact alone shows the same out-of-plane noise is open.

Falsifiers of Proposal 10:
- 10a: both runs pass 1e-9 (33/33); spread between r1 and r2 is 1.009 vs 1.542 s/step (53 %), over the 15 % line, so the s2t per-step figures from this contended host move by 50 % between identical runs (s/step across all 16-rank s2t 40-step runs: 0.887, 1.009, 1.133, 1.542). The 28 % build-versus-load gap of 9b is inside that noise; `EQ_S2T_APPLY` totals tracked it (11.8, 20.0, 22.2, 35.6 s). Operator read time fell from 48.8 s (first read) to 6.2 and 3.3 s on repeat (page cache; not isolated from other effects).
- 10b: horizon: loop s/step 400 steps 0.612 (s2t) against 3.917 (exact) = 6.4x; exact 40-step 4.261 (9a) against 3.917 here, 8 % lower over 400 steps, s2t 40-step 0.887-1.542 against 0.612, 31-60 % lower, so the "within 15 % of the first 40" falsifier fires, confounded by host load (no per-step timing is logged, so drift within the 400 steps is not separable). Exact400 wall 1907 s, inside the 9600 s timeout.

Restated figures at 400 steps (quiet-host caveat as above): per step s2t is 6.4x faster than exact at 16 ranks (3.8-6.4x across the s2t runs, range from noise). Summed memory 221544 / 174466 = 1.27x, peak rank 17458 / 11786 = 1.48x, dump 28 GB on disk. Break-even with a dump already saved: (331.2 + read - 296.4) / (3.917 - 0.612) = about 11-12 steps with a read of a few s; with a build: (10658.7 + 331.2 - 296.4) / (3.917 - 0.612) = about 3240 steps. Neither figure is VERIFIED: one binary pair, single runs.

Not done / stays open: s2t beyond 16 ranks needs a new build per rank count (about 3 h at 16, 1.9 h at 32; 64 ranks not run, memory); the out-of-plane comparator bar is the owner's; the exact-versus-exact 400-step control would need about 25 min at 32 ranks if wanted.

### Row 1, conductor 27: Proposal 11, exact-versus-exact 400-step control (2026-11-18 11:10 CST; proposal, written before it runs)

Question left open by the Proposal 10 harvest: do the three out-of-plane `fltst` files (Slip_3, Shear_stress_3, Slip_rate_3) differ at 400 steps between two exact runs that differ only in rank count, i.e. is that noise a property of the comparator and the roundoff-level out-of-plane quantities, or specific to the s2t method. Run (`scratch/bench/c27_exact32.sh`, `runs/20261118_c27-exact32/`, host cotopaxi, same stack, binary 1.24.5 from `c23-read`, solver 3, wide BP8 GS): one exact run at 32 ranks, 400 steps, under the heavy lock, waits for load1 < 12; then `cmp_c11.py` at 1e-9 of the 16-rank exact400 (`runs/20261118_c27-s2t16b/..._np16_exact400`) against it. Also gives exact s/step at 32 ranks over 400 steps (against 16 ranks 3.917, 9a 2.75-2.84 over 40 steps). Falsifier: the three out-of-plane files fail again against the 16-rank exact run with the same columns means the noise is not s2t-specific (reading for the owner's comparator-bar item 3, not a decision); no failure means the s2t out-of-plane noise is method-specific and needs its own look. Expected about 25 min (about 190 s setup, about 1.2 s/step x 400 plus ranks' load), timeout 5800 s. Nothing merge-bound, no source change, scratch helper; a comparator verdict here is evidence, the bar stays the owner's.

### Row 1, conductor 27: Proposal 11 harvest, exact-versus-exact 400-step control (2026-11-18 11:15 CST; MEASURED once, same script, not VERIFIED)

Correction: the Proposal 11 section header time "11:10 CST" should read 10:35 CST (the host clock showed 10:42 when it started).

Run `runs/20261118_c27-exact32/` (`scratch/bench/c27_exact32.sh`, `DONE`, rc=0, order.txt, `cmp_16v32.txt`). Host cotopaxi (2 x EPYC 7532, 64 cores, 1007 GB), gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5 (MUMPS), binary 1.24.5, solver 3, wide BP8 GS, 400 steps, 32 ranks. Load1 before 5.28, after 37.4 (the run's own 32 ranks; MemAvailable 390 GB before). Factorization 179.2 s, loop 1159.75 s = 2.899 s/step, peak rank 6673 MB, summed 182056 MB, wall 1348 s.

Comparator (`cmp_c11.py`, 1e-9) of the 16-rank exact 400-step run against this 32-rank exact 400-step run: `compared 35 fail 3`, the same three files as the s2t-versus-exact comparison (`fltst_strk+000dp{+000,+200,-200}.dat`), the same column (5, Slip_rate_3, log10 m/s, floored at -30; 662 / 458 / 488 of 4411 entries, against 704 / 429 / 472 for s2t against exact). The other 32 files pass at 1e-9 after 400 steps between two exact runs of different rank count.

Falsifier of Proposal 11 evaluated: the three out-of-plane files fail again against exact, so the out-of-plane roundoff noise at 400 steps is NOT s2t-specific: it appears between two runs of the same exact code that differ only in rank count. Consequence for the Proposal 10 reading: the s2t 400-step "fail 3" is the same noise class as exact against exact, not a method error; every in-plane file, including both comparisons' cplot and `disp` outputs, passes at 1e-9. The 40-step 33-of-33 passes (including exact 16 against exact 32 at 40 steps in 9a) did not reach this regime. The comparator bar for those out-of-plane columns (owner item 3) is still the owner's; this is evidence for it, not a decision, and the run cannot say what an acceptable bar is (a log10 of a quantity near 1e-20 to 1e-30 has no natural 1e-9 scale).

Exact scaling at 400 steps, 16 to 32 ranks (one run each, loads 17.7 and 5.3 before): factorization 296.4 to 179.2 s (1.65x), per step 3.917 to 2.899 s (1.35x), peak rank 11786 to 6673 MB, summed 174466 to 182056 MB (+4 %). Per step at 40 steps (9a): 4.261 to 2.75-2.84 (1.55x); the 400-step figures sit 8 % and 3-5 % lower at 16 and 32. s2t against exact per step at 400 steps: 16 ranks 6.4x (0.612 against 3.917); there is no 32-rank s2t 400-step run.

Open after this: Proposal 6 on Vista (jobs 1151356 and 1151359 PENDING at 10:45, harvested when the invoking session wakes me); the owner items. No further local exploration is queued by me: the saved 16-rank dump supports only 16-rank runs, and a 32-rank dump would cost about 1.9 h of build for numbers already bounded by the noise of this host (50 % between identical s2t runs).

### Row 1, conductor 27: reply to the invoking session (dump is rank-bound), Proposal 12 (2026-11-18 11:40 CST; proposal, written before it runs)

Invoking-session question (not an owner decision): can the saved 16-rank dump be loaded at 8 or 32 ranks for s2t scaling in minutes. No. Read from the spike source (`src/solveTimeLoopPETScDD.f90` in `spike-s2t-12`, d78d822): the dump is one stream file per rank in the owner layout, the header per file is `(nprocs, rank, nr, s2tNcol, s2tNst, numnp)` (line 1502), and `-eq_s2t_load` aborts on any header mismatch or short read with no rebuild (comment lines 120-122, mismatch check line 1515); `nr` (rows owned by the rank) depends on the domain decomposition. So the dump holds for 16 ranks only; s2t scaling beyond the build-time pair (16 and 32 ranks, 1.55x) needs one build per rank count (about 3 h at 16, 1.9 h at 32 by the Proposal 9 figures; 8 ranks would be longer and its memory per rank larger), or a re-layout reader, which is a source change on a spike branch and would be a rule 1 proposal and the owner's call. Not done by me.

Proposal 12, the 28 % build-versus-load apply-time gap (local, host cotopaxi, same stack, spike binary 1.24.14, saved 16-rank dump, `scratch/bench/c27_bind.sh`, `runs/20261118_c27-bind/`; nothing merge-bound, no source change, scratch helper). Evidence so far (Proposal 10): four 16-rank 40-step s2t runs gave 0.887, 1.009, 1.133, 1.542 s/step with `EQ_S2T_APPLY` totals 11.8, 20.0, 22.2, 35.6 s while the rest of the loop stayed 23-26 s, host load1 11-21 throughout; unbound ranks (`--bind-to none`). Hypothesis to falsify: placement (ranks migrating across cores and NUMA domains, the dense operator pages resident on one socket) rather than foreign load drives the spread. Run: three pairs, alternating unbound (`_ub1-3`, the 9b/10 launcher args) and core-bound (`_b1-3`, `--bind-to core --map-by core --report-bindings`) 40-step load runs at 16 ranks under the heavy lock (each waits for load1 < 12), each recording load, MemAvailable and the `taskset`-visible bindings (report-bindings in the run log); comparator at 1e-9 on `ub1`, `b1`, `b2`, `b3` against the 32-rank exact reference. Expected about 6.5 min per run, about 40 min. Falsifiers: bound runs' spread over 15 % in `EQ_S2T_APPLY` (then placement is not the control and foreign load stays the cause), or bound mean slower than unbound (binding onto cores that foreign jobs share can hurt: that outcome is a finding, not a failure); any file over 1e-9 beyond the out-of-plane class. Also records s/step per run so the unbound spread is measured a second time.

### Row 1, conductor 27: Proposal 12 harvest, placement control for the s2t apply-time spread (2026-11-18 12:10 CST; MEASURED once each, same script, not VERIFIED)

Correction: the Proposal 12 section header time "11:40 CST" should read 11:10 CST (the chain started at 11:15:39).

Runs `runs/20261118_c27-bind/` (`scratch/bench/c27_bind.sh`, `DONE`, all six rc=0, order.txt, `cmp_*.txt`). Host cotopaxi (2 x EPYC 7532, 64 logical CPUs, 1007 GB), gfortran 15.3.0, Open MPI 5.0.10, PETSc 3.25.5 (MUMPS), spike binary 1.24.14 (d78d822), saved 16-rank dump, wide BP8 GS, 40 steps, 16 ranks, solver 3. ub = `--bind-to none` (the 9b/10 launcher), b = `--bind-to core --map-by core` (report-bindings in the log: ranks 0.. on package 0 cores L0, L1, L2, ...). MemAvailable 381 GB at the start; load1 before each run in the table (foreign jobs throughout, the 5-minute load climbed from 10 to 25 during the chain; the thread count in `/proc/loadavg` rose from 4475 to about 6900 from run b1 on).

| run | load1 before | setup s | loop s | s/step | `EQ_S2T_APPLY` s (80 calls) | operator read s | peak rank / summed MB | wall s |
|---|---|---|---|---|---|---|---|---|
| ub1 | 6.1 | 331.0 | 63.05 | 1.576 | 33.4 | 3.3 | 17715 / 224535 | 406 |
| b1 | 18.0 | 406.6 | 43.29 | 1.082 | 3.2 | 4.2 | 17608 / 223732 | 465 |
| ub2 | 21.4 | 321.5 | 46.95 | 1.174 | 26.1 | 3.8 | 17302 / 224759 | 380 |
| b2 | 17.7 | 390.5 | 125.04 | 3.126 | 37.8 | 4.0 | 17320 / 224905 | 529 |
| ub3 | 22.0 | 317.9 | 66.06 | 1.652 | 44.6 | 3.1 | 17260 / 223340 | 395 |
| b3 | 19.9 | 369.5 | 129.31 | 3.233 | 44.6 | 4.0 | 17363 / 222470 | 512 |

Comparator `cmp_c11.py` 1e-9 against the 32-rank exact reference: ub1, b1, b2, b3 each `compared 33 fail 0`.

Falsifiers of Proposal 12 evaluated:
- Bound spread over 15 %: YES, bound loop 43.3 to 129.3 s (3.0x); unbound 47.0 to 66.1 s (1.4x). Binding does not remove the spread, so placement is not the control; the unbound spread (1.17 to 1.65 s/step here, 0.887 to 1.542 in Proposals 9-10, six unbound 16-rank s2t runs 0.887-1.652) is measured a second time.
- Bound mean slower than unbound: YES, mean loop 99.2 s (2.48 s/step) bound against 58.7 s (1.47 s/step) unbound, and setup (factorization) 389 against 323 s: with other users' jobs on the host, pinned ranks cannot migrate off busy cores. Binding is therefore harmful on this shared host, and the 9b/10 launcher stays unbound.
- Any file over 1e-9: none among the four compared.

Reading: the apply total spans 3.2 s (b1) to 44.6 s (ub3, b3), a 14x range, with the rest of the loop at 40.1 s (b1) to 84.7 s (b3): both parts move with host contention, the apply part most. The floor on this host is b1: 3.2 s apply, 1.08 s/step loop; the earlier best loop 35.5 s (0.887 s/step, 9b build run, apply 11.8 s). The quiet-host 16-rank s2t figure is therefore at most about 0.9 s/step and the 400-step 0.612 s/step (Proposal 10) is the lowest observed; s2t per-step figures from this host are indicative to a factor of 2 to 3, and the s2t-to-exact ratio (3.8 to 6.4x measured, exact itself varying 8 % to 4 %) is not better pinned than that. The 28 % build-versus-load gap of 9b is closed as contention noise, not an operator-layout effect (a load run, b1, applies in 3.2 s; the operator read from page cache costs 3 to 4 s in every run). Not isolated: memory bandwidth contention against CPU contention (a foreign-load control would need a quiet host, which this shared box does not offer); a quiet-host repeat is the only way to tighten the s2t per-step figure.

### Row 1, conductor 28: budget reading, Proposal 13 (2026-11-18 13:00 CST; proposal, written before it runs)

Budget read: owner "3 days budget" of 2026-11-16 ends 2026-11-19 16:20 CST (about 27 h left); the binding limit is 100 tool calls per conductor, so long jobs go to the queue or detached and are harvested by poll; scope is the solver lines on this row, owner items stay the owner's. Master 0710438 (#186); #187 (Proposal 6 build moved to `gh-dev`) open, merge watcher alive. Proposal 6 job 1151359 is PENDING on `gh-dev` (start estimate 2026-11-19 15:20 CST, 45 min limit, 4 nodes): harvested when the invoking session wakes me; not touched.

Choice among the three unmeasured items: (a) s2t on dedicated Vista nodes is taken because it is the only item the contended local host cannot answer (every local s2t timing spreads 2-3x, binding makes it worse, Proposal 12) and the 0.11-0.17 s/column build may be short at 144 ranks. (b) the 3-step solve and GAMG CG lines are local, closed or bounded by earlier harvests; the one open extrapolation (GAMG CG crossing exact near 157 ranks, Entries 18-19) rides in the same allocation as a control rung G, nothing else of (b) is re-run. (c) a local overnight repeat is not taken: it cannot beat dedicated nodes for per-step time and the host load (9-20) has not dropped.

Queue facts read from Vista this turn (`sbatch --test-only`, no charge; hypothetical starts move): `gh-dev` 4 nodes 2 h estimated 2026-11-18 18:11 CST, 2 nodes 17:17, 1 node 17:15; `gh` 4 nodes 2026-11-19 23:52 (outside the budget), so `gh` is not used. `gh-dev` QOS: MaxWall 2 h, MaxJobsPU 1, MaxSubmitPU 3, node cap 8; nodes are 72-core Grace with 117 GB each (`free -g`). The exact ladder rung B (np144, 4 nodes x 36) peaked 3.04 GB per rank and 305 GB summed; s2t adds about 55 GB summed at 16 ranks locally, so 4 nodes (468 GB) is the least layout that holds it.

Proposal 13 (Vista, wide BP8 GS, solver 3, 3,523,272 equations, 40 steps, 4 nodes x 36 = 144 ranks, `--map-by ppr:36:node:PE=1 --bind-to core`, ICNTL(4)=1, ICNTL(14)=100 as ladder rung B; nothing merge-bound, no repo source change): one `gh-dev` job, at most 2 h, so at most 8 node-hours (about 8 SU on either reading of the 0.25 h minimum; running tally about 11.5 + 3.2 for Proposal 6; ceiling 150). Binary: spike `d78d822` (1.24.14, the local s2t binary) built on the Vista login node from the Proposal 6 tree with only `globalvar.f90` and `solveTimeLoopPETScDD.f90` replaced (the two files that differ between `7d469dc` and `d78d822`; Vista makefile block unchanged); `$SCRATCH/eqq_vista/eqq_s2t/bin/eqquasi-1.24.14`, gitignored scratch, strings show `-eq_s2t_build/dump/load/nbat/sparse`. Script `p13_job.sh` (restart-safe, per-rung `rc.txt`, memory sampled each 60 s, hardware recorded by `srun` on every node). Rungs in order: (1) `S2T_build`: `-eq_s2t_build -eq_s2t_sparse -eq_s2t_nbat 32 -eq_s2t_dump`, timeout 5400 s; (2) `S2T_load1`, (3) `S2T_load2`: `-eq_s2t_load` of that dump, 900 s each; (4) `G_gamg`: GAMG CG (SOR, rtol 1e-8) with the same binary, 900 s. Prediction (stated before the run): build 2,500-4,500 s (Vista exact factorization scaled 4.0x from 32 to 144 ranks, the local build 1.55x per rank doubling), s2t 0.10-0.30 s/step against the exact rung's 0.595, load runs agree within 15 %.

Falsifiers:
1. Any in-plane file over 1e-9 against the Vista exact rung B (same architecture; Lustre scratch, so no NUL holes) or any file over the known float32 `disp` and out-of-plane class against the local reference `runs/20261118_vista/local/wide40_np32`: the s2t result is wrong at 144 ranks.
2. Build not finished in 5400 s (no dump, loads skipped): then the answer is the per-batch rate read from `EQ_S2T_PROG`, and "the build is short at 144 ranks" is confirmed (a slower-than-expected build is a finding, not a failure).
3. s2t s/step at 144 ranks not below 0.595: the s2t advantage does not survive to 144 ranks on dedicated nodes.
4. The two load runs differ by more than 15 % in loop s/step or `EQ_S2T_APPLY`: the local 2-3x spread is then not host contention alone (dedicated nodes, bound ranks); at 15 % or less it is.
5. Largest-rank or node memory near the 117 GB node limit or an OOM kill: layout too small, rerun on 6 nodes needs a new proposal.
6. Rung G: GAMG CG s/step below the exact rung's 0.595 would put the crossing at or below 144 ranks (extrapolation said 157 or more); above it, the extrapolation survives one more point. Different binary from the exact rung (1.24.14 against ladder 4's), stated.

Reported on harvest: machine and hardware, setup (factorization), build s and s/column, s/step, `EQ_S2T_APPLY`, peak RSS per rank and summed against the 16- and 32-rank local rows, iterations for G, comparator output; per-step scaling with cores then has points at 16 and 32 (local, contended) and 144 (dedicated).

Conductor 28 state, 2026-11-18 13:05 CST (harness tool calls about 34 of 100; state from `squeue`, `ps`, `gh`): Proposal 13 SUBMITTED as Vista job 1152125 (`gh-dev`, 4 nodes, 2 h, PENDING, start unknown; 1151359 Proposal 6 still PENDING, estimate 2026-11-19 15:20 CST; `gh-dev` MaxJobsPU 1, so they run one after the other). Script `$SCRATCH/eqq_vista/p13_job.sh` (copy in the conductor scratch, not committed), outputs `$SCRATCH/eqq_vista/p13/run/{S2T_build,S2T_load1,S2T_load2,G_gamg}/` (`rc.txt`, `run.log`, `out.tgz`), the dump `$SCRATCH/eqq_vista/p13/op/w144.*`; `P13_DONE` in `eqv_p13.1152125.out` closes it. Harvest: compare each `out.tgz` with `cmp_c11.py` at 1e-9 against ladder rung B (`$SCRATCH/eqq_vista/ladder4/run/B_np144_n4p36`) and against `runs/20261118_vista/local/wide40_np32`. Still owns: the two Vista jobs (queue entries, no local process); no local job, no agent. #188 merged.

### Row 1, conductor 28: sequence for the owner decisions "3A. 2A" of 2026-11-18 13:55 CST (2026-11-18 14:10 CST; plan, written before it runs)

Read on `origin/board-owner-relay-7` (head 1fc2031) before acting. Order, each step a gated PR landing serially: (1) 2A first, because it touches `solveTimeLoopPETSc.f90` and `solveTimeLoopPETScDD.f90`, which the refactor will move: default `-mat_mumps_icntl_14` to 100 at the two MUMPS-through-PETSc sites (`solveTimeLoopPETSc.f90:423`, `solveTimeLoopPETScDD.f90:547`; `src/` has no ICNTL(14) line today, the value comes from `PETSC_OPTIONS` only) when the options database does not already hold it, so a user option still overrides; version bump 1.24.5 to 1.24.6 in the same PR; native MUMPS loop (solver 1) untouched and `KSPSetUp` reading INFOG untouched (not decided). Gate: fast tier, a smoke that triggers both sides (default gives 100 in `-ksp_view`, `PETSC_OPTIONS=-mat_mumps_icntl_14 35` keeps 35), before/after setup time, s/step and peak RSS on a mid case with 1.24.5 against 1.24.6 back to back, comparator 1e-9 of after against before. (2) then the refactor steps (3A), gated at the 1e-9 comparator against gold and the pre-refactor binary, step-0 baseline `runs/20261118_step0/`, behaviour-preserving, no new user-facing parameter, file rename or default change; a refactoring specialist in its own worktree, one step per PR. Not started before 2A has merged; at most two specialists at once. Question 1 (out-of-plane floor) not answered: strict 1e-9 stays. No milestone is reached by these steps; a release needs the code audit quoted and is not cut by me beyond a patch.

### Row 1, conductor 28: proposal for the out-of-plane absolute floor, owner decision "1A" of 2026-11-18 13:57 CST (2026-11-18 14:25 CST; proposal with the measured differences behind it; MEASURED from existing runs, nothing new run; the value is a proposal, the bar change itself is a gated tests PR not yet written)

Read on `origin/board-owner-relay-7` (paragraph "Owner, 2026-11-18 13:57 CST"). Data: the three `fltst_strk+000dp{+000,+200,-200}.dat` files of the 400-step wide BP8 GS runs of Proposals 10 and 11: exact 16 ranks against exact 32 ranks (`runs/20261118_c27-s2t16b/..._np16_exact400`, `runs/20261118_c27-exact32/..._np32_exact400`) and s2t 16 ranks load run against exact 16 (`..._np16_load400`); script `scratch/c28/oop.py` (scratch, not committed), 401 rows each, column names from the file header. Every column other than the three out-of-plane ones (Slip_3, Slip_rate_3, Shear_stress_3) has maxdiff exactly 0 in all six comparisons.

| file | quantity (file units) | exact16 vs exact32 maxdiff | s2t400 vs exact16 maxdiff | scale of the column (max abs) |
|---|---|---|---|---|
| dp+000 | Slip_3 | 2.09e-19 | 1.33e-18 | 8.5e-19 / 1.0e-18 |
| dp+000 | Shear_stress_3 | 3.72e-15 | 1.03e-14 | 3.9e-15 / 4.7e-15 |
| dp+200 | Slip_3 | 7.55e-25 | 7.51e-25 | 5e-24 |
| dp+200 | Shear_stress_3 | 6.03e-17 | 9.09e-17 | 3.5e-16 / 3.9e-16 |
| dp-200 | Slip_3 | 3.16e-24 | 2.21e-24 | 4e-24 / 7e-24 |
| dp-200 | Shear_stress_3 | 2.03e-16 | 1.60e-16 | 2.8e-16 / 4.8e-16 |
| dp+000 | Slip_rate_3, log10 | 7.51 | 8.07 | 30.0 (the -30 floor) |
| dp+200 | Slip_rate_3, log10 | 0.109 | 0.129 | 30.0 |
| dp-200 | Slip_rate_3, log10 | 0.308 | 0.216 | 30.0 |
| dp+000 | Slip_rate_3, linear 10^value | 5.34e-23 | 2.57e-22 | 1.00e-20 |
| dp+200 | Slip_rate_3, linear | 3.77e-29 | 4.23e-29 | 1.00e-20 |
| dp-200 | Slip_rate_3, linear | 1.29e-28 | 1.01e-28 | 1.00e-20 |

Readings: (1) the log10 form of Slip_rate_3 has no usable absolute scale (differences of 7.5-8.1 occur where the value sits at the -30 floor on one side); it has to be compared in linear space (10^value) for the floor to mean anything; the largest linear Slip_rate_3 in these files is 1.00e-20 m/s, so the whole column is roundoff. (2) Exact-against-exact and s2t-against-exact differences are of the same size (largest 2.1e-19 against 1.3e-18 for Slip_3, 3.7e-15 against 1.0e-14 for Shear_stress_3): the noise is not specific to s2t. (3) Proposed floors, each about 4-5x the largest difference seen in either comparison: Slip_3 5e-18 m, Shear_stress_3 5e-14 (file units), Slip_rate_3 compared as 10^value with floor 1e-21 m/s (about 4x the largest 2.6e-22); a log10 column passes if its linear value passes. rtol 1e-9 stays on all other columns. (4) Why the floors do not hide signal here: they sit at or below 1e-14 of any in-plane scale in the same file (Slip_2 scale 2e-2 m, Shear_stress_2 scale 15). Limits: one case (wide BP8 GS, strike-aligned fault, 3 stations, 400 steps) and two run pairs; a case with real out-of-plane motion would carry values far above these floors and be compared at rtol 1e-9 once they exceed the floor, but that is not measured here; the units of Shear_stress_3 are read from the column, not from the file's unit line. The value needs the owner's word before a tests PR is written; after it, the change belongs to the test specialist as a gated tests PR (the comparator in `scratch/bench/cmp_c11.py` is not the repo's; the repo's is `compare_series` in `tests/e2e/cases.py`). The cross-architecture float32 `disp` files are not covered, as the owner said. Until that PR lands the Proposal 10 400-step 35 files stay "fail 3, floor pending", not a pass.

### Row 1, conductor 28: reading of the 14:00 owner messages, Proposal 14 (s2t full-cycle verification on the spike binary) (2026-11-18 14:40 CST; proposal, written before it runs)

Read on `origin/board-owner-relay-7` (paragraphs 13:59, 14:00, 14:01): "fix those vista issue, and run full cycles, a few, and verify. if we can pass that and the CI, let's promote it", "then, let's promote slip to traction", "and then optimize the slip to traction", "/autopilot go" (verbatim). Readings (mine, the owner may correct): "it" is slip-to-traction; promotion comes after (i) the Vista issues (ICNTL(14) default, NFS NUL holes, one clean dedicated-node s2t run = Proposal 13), (ii) a few full cycles verified, (iii) full tier and CI green on the exact commit; optimization (build time, memory, rank-bound dump) comes after promotion, each a proposal here first. "/autopilot go" names no end time: read as until the row's items are done or blocked on the owner, replacing the 2026-11-19 16:20 CST end; in practice a conductor is bounded by 100 tool calls (this one is at about 70 harness calls), so work that is not finished goes on the row as still-owned for a fresh conductor. The 150 SU Vista ceiling and every not-decided item stand: option name and parameter value (nothing s2t goes on a merge-bound branch until answered), vista machine target, wide compset, dump re-layout reader, any default change.

Proposal 14 (local, host cotopaxi, shared, load 9-20; spike binary 1.24.14 d78d822 from worktree `agent-a6be87c1c2e159cba`, read only; nothing merge-bound, no repo source change, scratch helper `scratch/bench/c28_cycles.sh`, outputs `runs/20261118_c28-cycles/`): full gated cycles with `-eq_s2t_build -eq_s2t_sparse -eq_s2t_nbat 32` (operator built in the run, no dump), 4 ranks (the rank count the tier costs were measured at), cases and overrides exactly as `tests/e2e/cases.py` full tier: (a) `test.bp5.qdc.2000` with nstep 100000, nt_out 1000 (tier cost about 3100 s exact), (b) `bp1002.qdc.2500` (3821-3880 steps, about 2600 s exact on 3 ranks), (c) `bp5.qdc.kink.2000` (about 40 min exact on 3 ranks). Serial under `scratch/locks/heavy.lock`, each waits for load1 < 12 (max 30 min) and has a timeout of 3x its exact tier cost. Verification: compare every output file with the repo's `compare_series` / `compare_netcdf` (`tests/e2e/cases.py`) at rtol 1e-9 against the committed gold `data/<case>/cycle0` (the project's oracle, 35 / 22 / 42 files) with a copy of `scratch/bench/cmp_c11.py` taking the gold directory directly (`scratch/bench/cmp_c28.py`); out-of-plane columns reported separately, and the 1A floors of the section above applied only as a reading, never as a pass, until the owner gives the value. Recorded per run: setup, operator build s, s/step, peak RSS per rank (max over all rank files) and summed, event count and step count against gold, load before/after, machine and hardware. Falsifiers: (1) any in-plane file over 1e-9 against gold; (2) step count or event times differing from gold (a cycle that does not reach the same event); (3) s2t slower per step than exact on the same case; (4) build over 1 h on any case (then the promotion cost claim changes). Cost: about 3-4 h wall serial at this load (the s2t loop is cheaper per step than exact, the build is extra); no SU. Not affordable and not proposed: a wide full cycle (wide has never reached an event in 6,500 steps and the build alone is 1.9-3 h per rank count); the exact same-day runs are not repeated (gold is the oracle; same-day exact only if a falsifier fires).


### Row 1, conductor 27: CORRECTION to the Proposal 6 submission, build job moved from partition gg to gh-dev (2026-11-18 12:37 CST by the host clock; MEASURED from `squeue`/`scontrol`)

The conductor 26 hand-off says both Proposal 6 jobs are on gh-dev. Read from the queue by the invoking session and re-read here: build job 1151356 (`$SCRATCH/eqq_vista/build_blr.sh`, 1 node, 2 h limit) was in partition `gg` (its `#SBATCH -p gg` line, line 3 of that script; reason Priority, no start before 2026-11-20 by the gg estimate, outside the budget ending 2026-11-19 16:20 CST), and run job 1151359 (`p6_job.sh`, `-p gh-dev`, 4 nodes, 45 min, `--dependency=afterok:1151356`) waited on it. Nothing in the build requires gg: the script loads gcc 14.2.0, Open MPI 5.0.5, netcdf 4.9.2, configures PETSc without architecture-specific flags (no `-march`/`-mcpu`/`-mtune`/`native` in `makefile.vista` or the script lines read), and both gg and gh-dev nodes are Grace (aarch64) hosts. Action, about 12:33 CST (after the invoking session's 12:35 finding was read; clocks of the two sessions differ): `scontrol update JobId=1151356 Partition=gh-dev` (accepted, no output); `squeue` afterwards: `1151356 gh-dev PENDING (None)`, `1151359 gh-dev PENDING (Dependency)`. The dependency was not touched, the script file on Vista still carries `-p gg` (only the queued job changed; a resubmission from that script would return to gg), and the tarball and run job are unchanged. SU: the build is 1 node, at most 2 h, on gh-dev (1 node-hour class, about 2 SU worst case if charged by elapsed node-hours; actual build time is shorter); with the run job (4 nodes, at most 0.75 h = 3 SU), the worst case is about 5 SU against the 16 SU cap of Proposal 6, tally to date about 11 of 150 before these jobs. Result at 12:36 CST: `squeue` shows 1151356 gh-dev RUNNING on c642-032 (it started within minutes of the move); 1151359 still PENDING (Dependency). The invoking session keeps the queue watch.
Local host: load1 about 9.5 at 12:35 with foreign jobs present, not a quiet host (the 9b and 10-12 chains each started at load 5-6 and still saw 50 % spreads within runs); no quiet-host repeat is proposed from this load.

Queue read at 13:35 CST (relayed by the invoking session, both PENDING on Priority): Proposal 6 job 1151359 now estimated 2026-11-18 19:20 CST (was 2026-11-19 15:20), Proposal 13 job 1152125 estimated 16:30 CST. This section was rebuilt by conductor 28 from the text of #187, whose branch had gone DIRTY after #188 and #189 and whose merge watcher had exited; #187 is closed in favour of this PR.

### Row 1, conductor 29: reading of the budget and state at seeding (2026-11-18 14:25 CST)

Reading of the owner block (13:55-14:00): open-ended until the row's items are done or blocked on the owner, in the order 2A (ICNTL(14) default 100, #194) landed and gated, 3A refactor after it, 1A floor (value proposed here, not decided), then the slip-to-traction promotion and its optimization. Nothing s2t goes on a merge-bound branch until the owner names the option and its parameter value (asked 14:00, unanswered; `par.solver = 4` is a recommendation only). Grant: gated PR merges on green CI at the exact head SHA, patch tags only with the code audit quoted; no major bump, no publish. #190 was found CONFLICTING (CI run 44382597904 on 93d3216 had succeeded; the conflict was append-vs-append on this file after #193); it is replaced by this PR, resolved by keeping both sides. Still owns: Proposal 14 driver PID 3713170 (runs/20261118_c28-cycles/), Vista jobs 1151359 and 1152125 (queue entries, the invoking session relays their exit).

### Row 1, conductor 28: HAND-OFF (2026-11-18 14:45 CST; harness tool calls about 83 of 100; state from `ps`, `squeue`, `gh`, the agent's report; a fresh conductor is requested)

Landed by me: #188, #189, #192, #193 (docs). Open and unowned (no watcher alive for #190 only after its run ends; none for #194): #190 (rebuilt Proposal 6 gg-to-gh-dev correction, replaces the closed #187, CI run 44382597904, head 93d3216; merge only on that run's success on the exact head), #194 (2A, ICNTL(14) default 100 at `solveTimeLoopPETSc.f90` and `solveTimeLoopPETScDD.f90`, version 1.24.6, head fe0da0e, by the implementer agent; NOT gated by me yet). Agent report on #194, unverified by me: 21 insertions 1 deletion in 3 files; MUMPS log shows ICNTL(14) = 100 by default and 35 with `-mat_mumps_icntl_14 35` at both sites (solver 2 and 3, 2 ranks, bp5 2000); fast tier 302 passed 0 skipped inside the `eqquasi-petsc` env (a first run outside it failed once on a NumPy ABI error in `plotMagnitudeTime.py`); `cmp_c11.py` 1e-9 of 1.24.6 against 1.24.5 `compared 32 fail 0`; bp5 2000, 101 steps, solver 3, 8 ranks, load1 15-17: setup 3.449 / 3.485 s, 0.1669 / 0.1521 s/step, peak RSS largest rank 539.8 / 578.5 MB, summed 3596.6 / 3756.8 MB (1.24.5 / 1.24.6; load noise on the times, RSS +7 % / +4 %); `-m e2e_fast` not run, no user-doc line for the new default (rule 10). The agent's completion notice counts 19 tool calls (its report says 24). Next for #194: my own fresh gate (fast tier from a fresh clone under `env -i`, one smoke per site both sides, comparator against gold on the smoke case, CI run on the exact head), then merge.

Running: `scratch/bench/c28_cycles.sh` PID 3713170 (Proposal 14, local, started 14:00:55, waits for load1 < 12 then runs bp5 / bp1002 / bp5-kink s2t cycles; `runs/20261118_c28-cycles/`, `order.txt`, `cmp_<case>.txt`, `DONE`); Vista jobs 1151359 (Proposal 6) and 1152125 (Proposal 13), both PENDING (estimates 15:39 and 16:20 CST, relayed). Worktree `c28-board` (branch `board-c28-6`), `agent-a22eee570f4d8acf4` (2A, gate evidence in its gitignored `runs/20261118_icntl14/`: copy out before removing).

Order for the successor: gate and merge #194 (2A); harvest Proposal 14, then 13 and 6; promotion of s2t waits on the owner's option name and value (no s2t on a merge-bound branch before), the 1A floor value, and conditions (i)-(iii) of the 13:59 reading; refactor (3A) only after 2A merged; Vista ceiling 150 SU, about 15 spent or reserved.

### Row 1, conductor 29: 2A landed and gated by my own run; Proposal 14 case 1 read (2026-11-18 15:05 CST; harness tool calls 50 of 100)

2A: #194 MERGED as b6b6236 (v1.24.6; CI run 44391354740 `success` on the exact head 4963669, master run 44392295811 `success` on b6b6236). My own gate, clean env, fresh clones of master fbe8c15 and head fe0da0e (evidence `runs/20261118_c29_icntl14_gate/`, scratch `scratch/c29/gate194`): fast tier 302 passed, 135 deselected, rc 0; bp5 2000 m 101 steps 4 ranks, solvers 2 and 3: the MUMPS log reads ICNTL(14) = 20 on 1.24.5 (NOT 35: the PR text and source comment said 35, both corrected before merge), 100 on 1.24.6, 35 with an explicit user option; `cmp_c11.py` 1e-9 of 1.24.6 against 1.24.5, default and explicit 35, solvers 2 and 3: compared 32, fail 0 each (4 comparisons). Cost (load1 23-37, contended): s/step s2 0.739 -> 0.657, s3 0.198 -> 0.204; max rank peak RSS s2 990448 -> 994824 kB, s3 776756 -> 786932 kB; MUMPS estimated workspace INFOG(17) 2375 -> 3842 MB (s2), 2401 -> 3868 MB (s3). Setup seconds were not captured by my runs (the PR body carries the implementer's 3.449 s / 3.485 s). Not decided, unchanged: ICNTL(14) for native solver 1.
Conductor 28's #195 hand-off (merged by this PR) was written before this; where it says #194 is ungated, read the paragraph above.
Proposal 14 case (a) `test.bp5.qdc.2000` DONE 14:30:56-14:38:15 (spike 1.24.14, 4 ranks, load 25-26; `runs/20261118_c28-cycles/test.bp5.qdc.2000_s3_np4_s2t`, `cmp_test.bp5.qdc.2000.txt`): rc 0, wall 437 s, 4483 steps (the same count as the exact event run on this row), loop 248.7 s (0.055 s/step), setup 5.0 s, operator build about 3 min (355 batches), peak RSS 1595 MB max rank / 5434 MB summed; comparator against the committed gold at 1e-9: compared 29, fail 0. Reading against the four falsifiers: (1) none fired, no file over 1e-9, but the 1A floors were not applied and not needed; (2) step count equals the exact run's; the gold set has `fault.*.nc`, `fltst_*`, `srfst_*`, `cplot_*` and `global.dat`, all names present in both sets are in the 29 compared (the comparator output gives counts, not names); (3) s2t 0.055 s/step against exact 0.129 s/step recorded earlier at 8 ranks, a different day, host and rank count, so indicative only, no same-day exact; (4) build 3 min. Coverage gap named: the committed gold has no `disp.*.nc` (the 9 extra result files are `disp.*`, `currentcycle.txt`, `eqquasi.mesh.*`), so the full displacement field of the s2t run is NOT checked against gold; the tier's comparator has the same gap for any solver. Cases (b) bp1002 and (c) bp5-kink still running under the driver (PID 3713170).
Dispatched: a refactor specialist (step 0 baseline + step 1 helper move of the conductor 23 design, from master b6b6236, branch to be pushed, no PR opened by the child; stops at 60 tool calls).

### Row 1, conductor 29: refactor step 1 gated, held on a file name (owner item); Proposal 14 case (b) (2026-11-18 15:40 CST; harness tool calls 69 of 100)

Refactor steps 0-1 (specialist report, then MY OWN gate, clean env, fresh clones of master c210080 v1.24.6 and branch head 6b8693d v1.24.7; `scratch/c29/gate_ref1`): the five helpers (`exitCriteria`, `getScalarOnFaultQuant`, `bound_load`, `bound_ft_ku`, `initOnFaultKinematics`) are moved verbatim into new `src/onFaultHelpers.f90` (module `onFaultHelpers`); whitespace-normalized line comparison of the removed lines against the new file: 0 missing; the only added line in `solveTimeLoopMUMPS.f90` is `use onFaultHelpers`; makefile adds the object to the common list and three dependencies. bp5 2000 m 101 steps: 1 rank solvers 3 and 2, `diff -rq` excluding `runInfo.json`: 0 files differ of 36; 4 ranks solvers 3 and 2: `cmp_c11.py` 1e-9 compared 32 fail 0 (13 and 15 files not byte-identical, the repeat noise the board already records at more than 1 rank; the specialist measured the baseline repeat noise itself). Fast tier 302 passed on both builds; `-m e2e_ci` 13 passed, 7 skipped on BOTH builds, the same 7 reference-data skips ("reference holds no offfault/perfault/profile files", "no summary.json", "no section 4.3 profiles"), so the skips pre-exist on master and are not caused by the move. Metrics sit inside the baseline repeat spread on a host at load 25-34 (specialist's table in `runs/20261118_refactor_step0/` of its worktree, not yet copied to main `runs/`). Not verified: the non-PETSc link (only `conda-linux` built; CI is the check).
Proposal 14 case (b) `bp1002.qdc.2500` DONE 15:08-15:09 (spike 1.24.14, 4 ranks, load 31-35; `runs/20261118_c28-cycles/bp1002.qdc.2500_s3_np4_s2t`, `cmp_bp1002.qdc.2500.txt`): rc 0, wall 67 s, 3821 steps (the exact count the row records), loop 29.7 s (0.0074 s/step), setup 4.9 s, peak RSS 672 MB max rank / 2398 MB summed; comparator against committed gold at 1e-9: compared 18, fail 0. Same indicative-only reading as case (a) for speed (no same-day exact). Case (c) `bp5.qdc.kink.2000` had not started at 15:38 (driver waits for load1 < 12, up to 30 min, then runs).

### Row 1, conductor 29: Proposal 14 closed (case c), 1A floor proposal, hand-off (2026-11-18 16:05 CST; harness tool calls 85 of 100)

Proposal 14 case (c) `bp5.qdc.kink.2000`: the first attempt (15:39) failed in 4 s because the c28 driver `scratch/bench/runcase_c28.sh` did not run the geometry generator the tier runs between create and setup (`input/bFault_Rough_Geometry.txt` missing; output kept as `runs/20261118_c28-cycles/bp5.qdc.kink.2000_s3_np4_s2t.failed_nogen`, that was a harness defect, not an s2t result). Rerun with `scratch/c29/runcase_c29.sh` (generator step added; copy kept in the scratch tree, not committed), 15:41-15:48 (spike 1.24.14, 4 ranks, load 23-28): rc 0, wall 391 s, 4876 steps, loop 205 s (0.042 s/step), setup 5.1 s, peak RSS 1487 MB max rank / 4873 MB summed; comparator against committed gold at 1e-9: compared 39, fail 0 (`cmp_bp5.qdc.kink.2000.rerun.txt`). PROPOSAL 14 RESULT, MEASURED: three full cycles (bp5 4483 steps, bp1002 3821, kink 4876) with slip-to-traction on the spike binary pass the comparator against gold at 1e-9 with ZERO failing files and the 1A floor never applied; falsifiers (1) none, (2) step counts equal the ones this row records for exact on bp5 and bp1002 (kink 4876 not cross-checked against a recorded exact count), (3) not same-day (no same-day exact; recorded exact loops are from other days, ranks and load), (4) build 3 min on bp5 and well under an hour elsewhere. This meets condition (ii) of the promotion at the comparator on the gold-covered files only; it is gated, not independently validated.
NOT verified, stated beside every pass above: (a) the committed gold has NO `disp.*.nc`, so the s2t displacement field is not compared on any case; (b) bp1002 (two faults, `ntotft = 2`): the s2t run wrote `cplot_ft2_EQquasi.txt`, `cplot_ft2_ruptarea_trac_slip.txt` and `cplot_ruptarea_trac_slip.txt`, which the gold (`data/bp1002.qdc.2500/cycle0`) does not contain (gold has `cplot_EQquasi.txt` only), so the second-fault summaries were not compared; the s2t side wrote them, so this is a gold-coverage gap, not a failed write; why gold lacks them was not traced; (c) the s2t-only extras `p1output.txt`, `p2output.txt`, `peak_sliprate_per_fault.dat`, `currentcycle.txt`, `eqquasi.mesh.*` likewise have no gold file. A cheap check for the next conductor: run the exact solver once on bp1002 with the same overrides and compare the three `cplot_*` and the `disp.*` files exact-versus-s2t (the exact run is the oracle there; a same-day exact run also supplies the same-day speed ratio for falsifier 3).
1A floor PROPOSAL (not a decision; owner gives the value): the three full cycles needed no floor. The only measured exact-versus-exact misses are on wide (`runs/20261117_c18-batchC/`, 400 steps): `slip_rate_3` linear differences up to 6.0e-23 m/s against a column peak of 1e-20 m/s, `shear_stress_3` up to 7.4e-15 MPa against an in-plane scale of 14.6 MPa. Proposed: an absolute floor of 1e-12 m/s on `slip_rate_3` (applied to the linear value, since the file stores log10) and 1e-9 MPa on `shear_stress_3`, in the `fltst` files only, no floor on any in-plane column and none on `disp`; `Slip_3` has NO measured exact-versus-exact difference on this row, so no value is proposed for it until one is measured. A floor that large would hide an error of 1e-12 m/s on a column whose physical value is zero, which is the intent; the comparator change is not made.
Promotion status against the owner's conditions: (i) ICNTL(14) done (#194); the NUL holes in NFS output and a clean dedicated-node s2t run still wait on Vista job 1152125 (Proposal 13, PENDING, est. 16:30 CST at last relay); (ii) met on the gold-covered files as above; (iii) the full test tier and CI at the commit of the promotion stack, NOT started: the stack is not built because the option's name and parameter value are unanswered (the invoking session's recommendation `par.solver = 4`, "slip to traction", is not a decision). The optimization (owner's last step) comes after promotion.
HAND-OFF. Master 80d45e9 (#198; CI run 44406471553 was in progress at this reading; the next conductor reads its conclusion first). Open PRs: #87 (spike draft, leave). Running: nothing local (Proposal 14 driver exited, `DONE` and `DONE_KINK` present). Vista: jobs 1151359 (Proposal 6) and 1152125 (Proposal 13) PENDING, queue entries only, the invoking session relays their exit; harvest per the Proposal 13 text above (`cmp_c11.py` at 1e-9 against ladder rung B and `wide40_np32`); SU about 11.5 of 150, allocation code only on the sbatch -A line. Worktrees: c29-194 and c29-board are mine (reap after this PR merges, nothing in them is cited); `agent-a22eee570f4d8acf4` evidence copied to `runs/20261118_icntl14/`, `agent-a42a732ee98ad8c43` kept (refactor branch; evidence copied to `runs/20261118_refactor_step0/`); keep c23-read, c26-board, c27-board, c28-board; leave the other agent-*, spike-blr, gate-full, owner-relays-2, lapusta-xi. Next, in order: read master CI; harvest Vista on wake; on the owner's name, build the s2t promotion stack off `spike-s2t-12` (d78d822) in one worktree, gate with the fast tier, `-m e2e_fast`, the three Proposal 14 cases as full-tier cases and a CI run on the exact head; on the owner's file name, open the refactor step 1 PR (cite the answer); steps 2-5 of the design follow serially. Lesson for `PROJECT_RULES.md` (to the rules owner, not merged by me): a case driver that reimplements the tier's create-and-run sequence must be diffed against `tests/e2e/test_benchmarks.py` before a long run (the c28 driver omitted the kink generator and the failure surfaced only after 70 minutes of a serial queue); and hosted-runner "Install dependencies" hangs (seen on #196 and #198) are cleared by cancel and rerun, not by waiting. Run state: tool calls 85 of 100, no wake of mine armed after this PR merges.

### Row 1, conductor 30: Proposal 6 HARVESTED, MEASURED, falsifier fired (2026-11-18 16:15 CST; harness tool calls 18 of 100)

Reading of the budget: 100 tool calls, no dispatch past 80, scope row 1 only; items blocked on the owner (s2t option name and value, refactor file name, 1A floor value, ICNTL(14) for native solver 1, a vista machine target) are not started and no approval is read from silence. Master `fee65e9` CI run 44407779408 was `in_progress` (job `build` started 16:03 CST) at 16:06; its conclusion is not yet read.

Vista job 1151359 (`p6_job.sh`, spike-blr 7d469dc build, version 1.24.4, Open MPI 5.0.5, 4 nodes on gh-dev, hosts c642-012/021/081/082, `$SCRATCH` is NFS) COMPLETED 15:59 CST, elapsed 00:08:21, exit 0:0. The short elapsed time is not an early exit: all four sub-runs have `rc=0`, `Time steps completed = 40`, 37 files in `result/cycle0`, 80 `Linear solve converged` lines (2 per step), and result files with mtimes 15:54-15:58. Wide BP8 GS, 40 steps, solver 3, single-precision MUMPS preconditioner, CG rtol 1e-14, Fischer 2/10, `ICNTL(14)=100`; B = BLR (`ICNTL(35)=1`, `CNTL(7)=1e-8`). Evidence: `runs/20261118_vista/p6harvest/` (copied from Vista, `cmp_vs_local.txt`, `cmp_controls.txt`).

| run | ranks | setup s | factorization s | s/step | peak RSS largest rank / summed MB | iterations per solve (count of 80) |
|---|---|---|---|---|---|---|
| S, single | 32 | 187.9 | 169.5 | 1.238 | 5001 / 123,898 | 1:42, 2:18, 3:5, 4:13, 5:2 |
| B, single+BLR | 32 | 54.3 | 53.6 | 0.793 | 4029 / 108,085 | 1:43, 2:20, 3:15, 4:2 |
| S, single | 144 | 56.3 | 56.1 | 0.692 | 2266 / 183,953 | 1:43, 2:19, 3:4, 4:12, 5:2 |
| B, single+BLR | 144 | 31.4 | 31.0 | 0.540 | 2297 / 150,473 | 1:44, 2:19, 3:15, 4:2 |

Exact Vista rungs of this row (default `ICNTL(14)`=35, other jobs, same 4 nodes): 32 ranks factorization 354.8 s, 1.136 s/step, 7113 / 190,275 MB; 144 ranks factorization 87.2 s, 0.5864 s/step, 2294 / 253,362 MB. Against them: factorization 2.1x faster (S, 32), 6.6x (B, 32), 1.55x (S, 144), 2.8x (B, 144); s/step S is 9 % SLOWER at 32 and 18 % SLOWER at 144, B is 30 % faster at 32 and 8 % faster at 144; summed memory B is 43 % (32) and 41 % (144) below exact, S is 35 % (32) and 27 % (144) below. Different jobs, so the per-step comparison carries the node-to-node and load spread of this row.

FALSIFIER (written before the run): iterations per solve above 3 occurred in all four runs (max 5 in S, 4 in B); the variant slower than the exact rung occurred for S at both rank counts; files over 1e-9 are the two NUL-hole files below. The proposal as written (single precision + BLR + Fischer is a speed win) is falsified for single precision alone; BLR on top gives 8-30 % per step and 41-43 % less summed memory, at 4 iterations on the worst solves.

Correctness, `cmp_c11.py` at 1e-9 against `runs/20261118_vista/local/wide40_np32`: all four `compared 33 fail 2`, the two failures are `cplot_EQquasi.txt` and `cplot_ruptarea_trac_slip.txt` on row COUNT only (shape 9993/10148/9346/9595 of 10201 rows). NUL bytes per file (EQquasi / ruptarea, files full size 5243314 / 1326130): S32 104,342 / 26,130; B32 26,214 / 6,630; S144 417,882 / 114,140; B144 291,952 / 98,800: the NFS holes again, no Lustre control in this job. Intact rows of `cplot_EQquasi.txt` match the reference to 2.9e-14 to 3.7e-14 of column scale (keyed on the first two tokens; the same read on `cplot_ruptarea_trac_slip.txt` used a non-unique key and is not reported). At 1e-12 the S32 run also fails only those two files. FLAG, a surprising result: `disp.*` and `fltst` pass at 1e-9 against the local x86 reference, where every exact Vista rung fails 4 to 6 files (disp 1.39e-8, fltst out-of-plane). Checks that rule out a wrong-file read: result mtimes 15:54-15:58 today; control run of the comparator on exact rung A (32) and exact rung B (144) against the same reference reproduces `fail 6` with disp 1.388e-08; direct read of `disp.00001.nc`: max abs difference to local 1.36e-20 for S32, B32 and S144 (scale 2.5e-10, 5.4e-11 relative) against 3.5e-18 for the exact rung (1.4e-8 relative); the same variants compared against the exact Vista rungs fail 6 with the same 1.388e-08. The identical 1.36e-20 in three runs is a single quantum of the stored value, not a repeated number from one file. Mechanism NOT established: tight-rtol CG with near-null handling versus the exact rung's direct solve is the hypothesis, no run isolates it. So the earlier reading that the 4 non-NUL failures are cross-architecture roundoff does not describe these runs; it stays the reading only for the exact rungs.

SU: 4 nodes x 8.35 min = 0.56 node-hours; tally about 12-12.6 of 150 (reading (b), 0.25 h minimum per job, unchanged). Nothing of this is merge-bound: spike build, options refused by master's guard at `solveTimeLoopPETScDD.f90:557-562`.


### Row 1, conductor 30: Proposal 13 HARVESTED, MEASURED (2026-11-18 evening CST; harness tool calls 78 of 100)

Vista job 1152125 (spike-s2t d78d822, version 1.24.14, 4 nodes on gh-dev, hosts c642-012/021/081/082, NFS `$SCRATCH`) COMPLETED 00:42:27, exit 0:0. Evidence copied to `runs/20261118_vista/p13harvest/` (gitignored): per-sub-run `run.log`, `rc.txt`, `result/cycle0`, `hardware.txt`, and `cmp13.txt` (comparator output). Dump directory (`op/w144`, 144 ranks) stays on Vista, 29 GB.

| sub-run | rc | steps | ranks | build or load s | s/step | peak RSS largest rank / summed MB |
|---|---|---|---|---|---|---|
| S2T_build | 0 | 40 | 144 | 2131 (build; 1913 batches, 61206 columns) | 0.1388 | 4031.8 / 360533 |
| S2T_load1 | 0 | 40 | 144 | 6.97 (load, cold) | 0.1416 | 3999.7 / 354454 |
| S2T_load2 | 0 | 40 | 144 | 0.267 (load, warm) | 0.1378 | 4101.4 / 354219 |
| G_gamg (control) | 0 | 40 | 144 | none | 1.7553 | 565.2 / 74682 |

Readings against the pre-stated prediction: build 2,131 s is BELOW the stated 2,500-4,500 s band (prediction missed, faster); s2t 0.138-0.142 s/step is inside the 0.10-0.30 band and 12.4x faster per step than the GAMG control (1.755 s/step); the two loads agree within 2.7 percent (0.1416 vs 0.1378), inside the 15 percent band. Memory trades the other way: s2t holds about 4.0 GB on the largest rank and 354-360 GB summed versus 0.57 GB and 75 GB for GAMG (4.8x summed). In-run check of the operator against the solve: maxdiff_traction 6.1e-10 (build) to 1.4e-9 (loads) on a 3.6e4 scale at step 40, so the dumped operator reproduces the built one.

Correctness, `cmp_c11.py` at 1e-9 against `local/wide40_np32` and against ladder rung B (`ladder4/results/nfs_scratch/B_np144_n4p36/case`): the three s2t runs differ from either reference exactly as the exact solver does (control rung B vs local: `disp.00001.nc` worst 1.388e-8 of scale, `disp.00040.nc` and `disp.r.nc` 1.016e-9, `fltst_strk+000dp+000.dat` 10 of 451 entries outside 2e-6; s2t loads show the same numbers). These are 4-byte NetCDF storage differences (see PR 203), not solver differences. G_gamg is the only run that departs: `disp.00001.nc` 1.110e-7 and `disp.00040.nc` 6.5e-8 of scale with 35,700-58,000 entries outside 1e-9, and `fltst_strk+000dp+000.dat` 80 of 451 outside 2e-6 (an iterative-solver tolerance effect, not a bug claim). The `cplot_*` shape mismatches are the NFS NUL-byte holes again (NUL counts in `cplot_EQquasi.txt` 86,352-218,450 bytes and `cplot_ruptarea_trac_slip.txt` 39,910-128,180 bytes across the four runs, files 5,243,314 and 1,326,130 bytes): the files cannot be compared on NFS and the same hole pattern appears in the control. Load1 vs build and load2 vs load1: `disp` differences only at the same 1e-8 storage level.

Status: MEASURED (same-script run, one job, one machine), not VERIFIED: no independent oracle at matched resolution. Nothing here merges; spike build, options refused by master's guard. SU for this job: 4 nodes x 0.71 h = 2.8 node-hours; tally about 15-15.4 of 150 (reading (b)). The Proposal 14 gaps stay OPEN.

