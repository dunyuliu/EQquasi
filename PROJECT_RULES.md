# EQquasi Project Rules

Twenty-five rules, each earned by an incident in this repository. Rule numbers are
cited from `tests/`, `scripts/defaultParameters.py`, `src/read_input.f90` and
commit messages, so they are never reused or renumbered.

## Before you act

Read this card. It is the whole rule book at the moment of action; everything
below it is the record of why.

| | |
|---|---|
| 1 | New file, name, or parameter? Say so and get agreement **first**. |
| 2 | Missing input fails loudly. No default, no skip, no warn-and-proceed. A solve that reaches its iteration cap aborts (2b). |
| 3 | Per-PR gate: CI green + victor-reyes audit + LOCAL `-m e2e_fast`, evidence posted. Full `-m e2e` runs weekly (owner may relax to monthly), not per-PR. A skip in the gate is a failure, and a reference-file skip must match the board's recorded reason and count (3a); the audit runs before the PR lands (3b). |
| 4 | `model.txt` / `stations.txt` / `fric.txt`: **append** a field, never insert. |
| 5 | New `fric()` slot: constant in globalvar.f90 AND defaultParameters.py + table row. |
| 6 | New benchmark = new `if (bp == N)` block. Never edit an existing one. |
| 7 | New compset: `compset/<bench>.<mode>[.<var>].<dx>[.<desc>]/` (test twin: `test.` prefix only) + a row in `compset/README.md`. |
| 8 | `data/<compset name>/` is read-only and only grows. Every gold file needs a reader. A replacement needs a written owner approval and a provenance README (8b). |
| 9 | Build claims are hypotheses until run **on the target host**. `MACHINE` is required. The full-tier gate is `tests/release_gate.sh` (9a). |
| 10 | Docs move with the code, in the same commit. |
| 11 | Comparing two runs? Check both `runInfo.json` versions first. Rows agreeing to 3+ digits while a controlled variable changed: investigate, not a result (11a). Relaxed comparator column: audit the others (11b). Audit every noise or comparator claim before the owner relies on it (11c). |
| 12 | The gate must keep an `ntotft > 1` case. |
| 13 | No `if (ntotft == 1)` branching. `nint` is shadowed. Watch implicit interfaces. |
| 14 | Work only inside this folder: worktrees in `.claude/worktrees/<topic>`, runs in `runs/<YYYYMMDD>_<slug>/`, temp in `scratch/`; move run data out before removing a worktree. Stage explicit paths — **never** `git add -A`. A dispatch brief states its file scope; diff a returning branch against it before merge (14a). Evidence files go to `runs/` of the main checkout, never only inside an agent worktree (14b). |
| 15 | Shared 64-core box: check `uptime`, ≤2 runs, wait above load 56. `flock <lock> timeout N cmd`, never `timeout` around `flock`; shared-lock holders are bounded (15a); lock waiters are not FIFO (15b); `< /dev/null` on launching loops, `tail --pid` to wait (15c). |
| 16 | A subagent's or audit's finding is a hypothesis. Check the source. Before escalating: re-derive against file:line, a dimensional check, and against already-passing gates (16a). |
| 17 | CI is the clean-machine gate (fast suite + build + the two `e2e_fast` smokes); full `-m e2e` is periodic, not CI's job. A `src/` change must also link without PETSc (17a); workflows pin `python-version` (17b); land with `gh api` + `gh run watch`, not `gh pr edit` or auto-merge (17c). |
| 18 | Every compset must create, run, **and** post-process. |
| 19 | Change params → `case.setup` → `run.sh`. Never call the binary directly. |
| 20 | "Plot" = five figures, fixed order. Per fault, or say which fault. |
| 21 | Release = green CI on the exact master SHA → victor-reyes audit of `last-tag..commit` quoted in the release note (or "audit waived by owner") → stranger-clone gate → annotated tag → push → `gh release create --verify-tag --latest`, one action. Patch/minor unattended; major is the owner's. A release covering several untagged versions names each (21c). |
| 22 | Root is a whitelist (rule 22): only the listed top-level entries, no tracked file over 10 MB. |
| 23 | A quoted figure names its source file and counting rule: resource = maximum over all rank files; float32 parity states its floor. An empty `rss.*` is absent, not zero (23a); parse `EQ_S2T_PROG` with its inline header handled (23b). |
| 24 | Long launch: grep the driver chain for `timeout` first, one wall cap recorded on the board row (24a); kill by recorded process group (a `timeout` child has its own), check the lock (24b); `export` what children read, log it (24c); a batch over ~2 h declares itself (24d). |
| 25 | "Running" on the board quotes a live `ps` line and an advancing log mtime, this turn (25a). A gate that could not run is NOT RUN, never green (25b). |

Two habits that would have caught most violations of the above: read the file
list a commit prints before pushing it, and re-read this card before staging.

## Index

1. [Minimal changes; no new files until necessary](#1-minimal-changes-no-new-files-until-necessary)
2. [No silent fallbacks, swallowed errors, or placeholder data](#2-no-silent-fallbacks-swallowed-errors-or-placeholder-data)
3. [The regression gate is the release gate](#3-the-regression-gate-is-the-release-gate)
4. [model.txt is a positional contract](#4-modeltxt-is-a-positional-contract)
5. [fric()/on_fault_vars magic indices have one authoritative source](#5-friconfaultvars-magic-indices-have-one-authoritative-source)
6. [New bp values are additive branches](#6-new-bp-values-are-additive-branches)
7. [New compset: naming, placement, and registration](#7-new-compset-naming-placement-and-registration)
8. [Reference results are read-only, only grow, and every file has a reader](#8-reference-results-are-read-only-only-grow-and-every-file-has-a-reader)
9. [Build/environment claims must be verified on the target host](#9-buildenvironment-claims-must-be-verified-on-the-target-host)
10. [Docs move with the code, in the same change](#10-docs-move-with-the-code-in-the-same-change)
11. [Compare like with like](#11-compare-like-with-like)
12. [The regression gate must include a multi-fault case](#12-the-regression-gate-must-include-a-multi-fault-case)
13. [Known Fortran landmines must not recur](#13-known-fortran-landmines-must-not-recur)
14. [Shared-checkout discipline](#14-shared-checkout-discipline)
15. [Operational safety on the shared compute host](#15-operational-safety-on-the-shared-compute-host)
16. [A finding is a hypothesis until checked against source](#16-a-finding-is-a-hypothesis-until-checked-against-source)
17. [CI is the gate, not the local suite](#17-ci-is-the-gate-not-the-local-suite)
18. [The whole workflow must work for every example](#18-the-whole-workflow-must-work-for-every-example)
19. [Drive runs through the workflow, never the binary directly](#19-drive-runs-through-the-workflow-never-the-binary-directly)
20. [“Plot” means a fixed set of five figures](#20-plot-means-a-fixed-set-of-five-figures)
21. [A release is a tag plus its Release page, and the unattended grant](#21-a-release-is-a-tag-plus-its-release-page-and-the-unattended-grant)
22. [The root is a whitelist, not a preference](#22-the-root-is-a-whitelist-not-a-preference)
23. [A quoted figure names its source and its counting rule](#23-a-quoted-figure-names-its-source-and-its-counting-rule)
24. [A long launch has one wall cap, a killable process group, and exported inputs](#24-a-long-launch-has-one-wall-cap-a-killable-process-group-and-exported-inputs)
25. [A status claim is a fresh observation, and a gate that did not run says so](#25-a-status-claim-is-a-fresh-observation-and-a-gate-that-did-not-run-says-so)

## How these rules overlap

Rules 3, 12, 17, 18 and 19 are one family — what counts as verified — cited
separately because they were learned separately. 3 is what the gate consists
of; 12 that it must contain a multi-fault case; 17 that CI, not the local
suite, is the verdict; 18 that the whole workflow must run; 19 that a run must
go through it. Rules 4 and 5 are the other pair: both are "a contract with one
authoritative source", 4 for a file format, 5 for magic indices.

---

## 1. Minimal changes; no new files until necessary

Smallest edit that solves the problem. Fold new logic into the file that owns
the concern — a new `bp == 8` block goes in the existing chain in
`src/faulting.f90`, not a new source file. Never refactor unrelated code in the
same change.

The same applies to **names**. A new variable, parameter or constant is a new
thing to keep consistent: reuse one, or inline the value, before inventing a
name. `par` carries a schema (`scripts/defaultParameters.py`); a key not in
that schema is not a parameter however well it reads.

*Incidents.* A pore-pressure feature that also reorganized `globalvar.f90`
made the diff impossible to bisect against the gate. The kink compset was
written with `par.kinkAngleDeg`/`par.kinkX` hung off `par`, unflagged; they
worked only because the generator read them with `getattr(..., default)` — the
schema never knew them. Violated four times on 2026-08-14 alone.

**Apply**: before adding a file OR a name, say so and get agreement. Never
introduce either as a side effect of doing something else.

---

## 2. No silent fallbacks, swallowed errors, or placeholder data

Missing input, binary, or config fails loudly. No substituted default, no
skipped step, no warn-and-proceed.

**2a. Silent degradation is the same violation, not a lesser one.** A
multi-fault mesh whose fault plane fell between mesh lines got zero nodes and
ran on. A guard that clamps and continues is worse than one that stops: the
run produces numbers.

*Incident.* `install.eqquasi.sh`'s malformed `[ $MACHINE == "local"]` test and
a workflow line that discarded `pytest -m e2e`'s exit code both made a broken
branch look green. Both fixed; `tests/contract/test_release_gate.py` now
guards the exit-code path.

**2b. A numerical solve that reaches its iteration cap stops the run.** An
iterative solve inside the time loop (the nodal Newton solve at
`src/faulting.f90`) that reaches its cap aborts with the node, the residual and
the step; it never prints a warning and continues.

*Check.* `grep -n 'WARNING' src/faulting.f90` finds no `write` inside the
cap-reached block (that block tests `.not. newton_converged`, not `iv`, and
calls `MPI_ABORT` code 509);
`tests/e2e/test_benchmarks.py::test_newton_iteration_cap_aborts_with_node_residual_and_step`
plants a case that hits the cap and asserts exit status 253 (509 mod 256) and
the message.

*Incident.* The Newton cap abort landed in v1.24.12 (c392cc4); before it the
cap was not a stop condition.

---

## 3. The regression gate is the release gate

`data/test.bp5.qdc.2000/`, `data/test.bp5.qdc.dip90.2000/`, `data/test.bp7.qdc.a.10/`, `data/test.bp8.qdc.gs.10/`
and `data/bp1002.qdc.2500/` are the safety net.

**Per-PR gate (owner decision, 2026-09-23):** merging any change to
`src/*.f90` or `scripts/defaultParameters.py`/`case.setup` requires all three:

1. CI green (the GitHub Actions `build` check — see rule 17).
2. A `victor-reyes` audit of the final diff.
3. A LOCAL run of the fast + `e2e_fast` tiers by whoever lands the PR, with
   the pytest summary line, host, and binary version pasted into the PR
   body/comment as evidence:

```
python3 -m pytest tests/               # unit + contract + regression, ~1 min
python3 -m pytest -m e2e_fast tests/   # 101-step smokes, ~18 min
```

The full `-m e2e` tier (`tests/e2e/`, ~92 tests, ~3 h) is **no longer a
per-PR gate**. It runs periodically instead — weekly by default, and the
owner may relax it to monthly:

```
python3 -m pytest -m e2e tests/   # builds and runs the benchmarks, ~3 h
```

This does not weaken rule 12: `e2e_fast` already carries
`test.stepover.qdc.1000` (`ntotft > 1`), so the multi-fault guarantee stays in
the per-PR gate even though the full tier moved to a schedule.

A gate only counts if it **stops** the commit. Chaining the test run with `;`
instead of `&&` let a red suite through on 2026-08-14.

**3a. In the gate, a skip is a failure.** A gate worktree with no built binary
skips the contract test that needs it, and the summary line reads as a pass
(2026-11-14, a gate worktree without `bin/eqquasi-<version>`). Provisioning is
the gate-runner's job, not an excuse: build the binary in the gate worktree
(rule 9) before the run, then read the summary's skip count and the reason of
every skip. Evidence posted to a PR lists each skip reason; a skip whose reason
is "no binary" or any missing tool of the runner's own makes the run void, not
green. A skip caused by an absent reference file is accepted only when the
evidence lists, per reason text, the reference path or category and the count,
and the count equals the number recorded on the board row for that tier; a new
reason text, a new category or a larger count is a failure. Check:
`python3 -m pytest -q -rs -m "not e2e" tests | grep -ci 'binary'` reads 0.
Tier: judgment on the reasons; the grep is the mechanical proxy. The
reference-skip clause is mechanical by design (the skip-gate test compares
reason and count against a recorded list), but `tests/contract/test_skip_gate.py`
still allowlists by reason substring only, so it is a norm until that test
compares category and count.

**3b. The audit runs before a board PR lands, not after.** Board rows quoting
figures (row 1, 2026-11-14) were merged and then audited; the audits found
wrong figures corrected afterwards (#94 and #96: "3-4x" was 2.6-3.1x, "3 steps"
was 11; the later table: bp5 RSS read from rank 7, a mixed counter, wrong file
counts, fixed in #99). A PR that adds or changes a quantitative
board claim is audited (rule 3's `victor-reyes`, or the quantitative-claim
auditor) on its final diff before the squash-merge, and the PR body names the
audit and its verdict. Check: `gh pr view <N> --json comments,body` shows the
verdict dated before `mergedAt`. Tier: mechanical per PR, by reading dates.

---

## 4. model.txt is a positional contract

`case.setup`'s `create_model_input_file` writes fixed-order lines;
`read_input.f90`'s `readmodel` reads them back positionally with unlabeled
`read(1002,*)`. `stations.txt` and `fric.txt` follow the same convention.

A new field is **appended after the last existing write/read pair on both
sides**, never inserted — an insertion shifts every field after it and both
sides "succeed" while reading garbage into the wrong variable.

Optional trailing blocks (per-fault `faultgeom`) are read with `iostat`, so
append scalars **before** them: 13 of 16 compset write no faultgeom, and their
faultgeom read would swallow a scalar placed after it.

**Check**: `tests/contract/test_io_contracts.py` counts writes against reads.

---

## 5. fric()/on_fault_vars slots are named, and the registry is the authority

`fric(slot, node, fault)` slots carry names now, defined twice with the SAME
names and numbers: `src/globalvar.f90` (Fortran `integer, parameter ::
FR_RSF_A = 9`, ...) and `scripts/defaultParameters.py` (Python module level),
which also holds the full slot -> meaning -> unit -> writer table. Slots 1-5
stay numeric: their meaning depends on `friclaw`.

- **Adding a slot**: pick an unused number from the table, add the constant to
  BOTH files and a table row, and use the name at every new site.
- **Never repurpose a slot number** -- it silently corrupts every compset
  still writing the old meaning.
- **Compsets may use raw integers** (they are user-facing configuration); the
  table is what a raw integer is checked against. Do not "helpfully" rename
  inside compset as a side effect of other work (rule 1).
- The netCDF variable-name mapping in `case.setup`'s
  `netcdf_write_on_fault_vars` and `src/netcdf_io.f90` remains the third
  surface that must agree; it now reads in names on both sides.

*History*: until 2026-08-15 every slot was a bare integer at ~370 call
sites; the revamp renamed them in one pass, gated on the full e2e tier
(references compared at their usual tolerances) precisely because a partial
renaming would have created a fourth source of truth.

**Route**: a slot added to one file but not the other -> the compiler or
ImportError catches the named form; a mismatched NUMBER between the two
constant lists is the dangerous one -> `lars-eriksson`.

**Tier**: judgment for additions; the named form makes drift loud where the
bare integers were silent.
---

## 6. New bp values are additive branches

A new benchmark adds a new `if (bp == N) then ... endif` adjacent to the
existing ones — never modify the body of an existing `bp == 5`/`7`/`8` block,
and never change the default path.

This is what makes rule 3's gate meaningful: if new work can only add branches,
a passing regression run is proof the two are independent rather than
coincidence. Rule 13a makes the same argument for `ntotft`.

**Apply**: `git diff` should show 0 modified lines inside existing `bp`
blocks.

---

## 7. New compset: naming, placement, and registration

- **Production**: `compset/<benchmark>.<mode>[.<variant>].<dx_m>[.<description>]/`
  (grammar frozen 2026-08-15, user-approved; full statement in
  `compset/README.md`), plus a row in the register table there.
- **CI regression**: same grammar with a `test.` prefix as the ONLY
  difference (`test.bp5.qdc.2000` ↔ `bp5.qdc.2000`), smaller (cut `nstep`),
  added to `tests/e2e/cases.py`, reference under `data/<compset name>/`
  (reference dirs are named for the compset that produced them).

`create.newcase` does **not** validate the name — it does `os.listdir` and
`shutil.copy`. The register is documentation, not an allowlist, so keep it
accurate rather than relying on it to reject typos. It records what gates each
compset, its oracle and where it was published; a compset with no gate is
unverified and must say so.

---

## 8. Reference results are read-only, only grow, and every file has a reader

- Never edit or regenerate a gold file as a side effect of unrelated work.
- A new gold file is committed only after you have personally read the
  comparison verdict. The first reference for a benchmark is unverified by
  definition — say so in the commit rather than implying zero-diff history.
- Re-blessing is **additive**: compare every pre-existing entry first, and
  only add what is new. If an existing file differs, stop and investigate.

**8a. Every reference artifact needs a test that reads it.** Gold nothing
asserts on is dead weight masquerading as a safety net.
`tests/contract/test_reference_gold_is_referenced.py` enforces this.

**8b. An owner-approved regeneration is the only permitted replacement.** A
reference file may be replaced rather than added only when the owner has
approved it in writing on a board row; the commit message carries the row
number, a provenance README beside the file names the source run directory,
version, md5 of source and of the copy, and the replaced file's previous md5.
Check: every path the PR diff lists as modified under `data/` appears in a
provenance README in the same diff. Tier: mechanical once a test reads the
diff; norm until then. (Origin: the liu2020 regeneration, PR 245, which rule 8's
"re-blessing is additive" had no clause for.)

---

## 9. Build/environment claims must be verified on the target host

- `src/makefile` hardcodes `mpif90.openmpi` and `-lscalapack-openmpi`, which
  are Debian `update-alternatives` names. On a host without them only bare
  `mpif90` exists. Run `which mpif90.openmpi mpirun.openmpi` first.
- **`MACHINE` is required**; bare `make` fails by design. Do not export a
  default to make a build succeed on a host you have not checked.
- `install.eqquasi.sh` has no `utig` branch — `MACHINE=utig` falls through
  every case, setting no `LD_LIBRARY_PATH`. It works on cotopaxi by accident
  and fails on knox with a missing `libscalapack.so`.
- **Never rebuild while a multi-cycle run is in flight.** `run.sh` invokes the
  versioned binary afresh each cycle, so a mid-run rebuild splits the dataset
  across two builds under one version number. Cost a restart on 2026-08-14.

**9a. The gate script is checked in and exports `MACHINE`.** The full-tier gate
runs from `tests/release_gate.sh`, which sets `MACHINE` explicitly, builds the
binary in the gate clone before pytest (rule 3a), and writes `status.txt` with
each stage's exit code. A gate run from any other script is not a gate.
Incident: the gates on `65a8435` (2026-11-19) and `71f6c8d` (2026-11-23) left
`MACHINE` unset, so `install.eqquasi.sh` defaulted to `-m ubuntu` and the
install test failed at `dmumps_struc.h`; a re-run with `MACHINE=conda-linux`
was green. Check: `tests/contract/test_release_gate.py` asserts the script
exists and contains `MACHINE=`. Tier: mechanical.

---

## 10. Docs move with the code, in the same change

When a compset, script, or file is added, moved, or renamed, `README.md`'s
matching section changes in the same commit — and a pre-existing typo one line
above your edit gets fixed while you are there.

---

## 11. Compare like with like

Three ways a comparison here has produced a wrong conclusion:

- **Different binaries.** A BP8 "resolution regression" was chased for hours
  before `runInfo.json` showed v1.4.5 against v1.4.8. Read both runs'
  `runInfo.json` before trusting any diff.
- **More than one variable.** The step-over A/B experiment was read as
  isolating segment length; shortening the segments also moved VW from 36% to
  49–56% and removed the non-RSF ends.
- **Hashes where tolerances belong.** Two runs of the same binary on identical
  inputs are never byte-identical — MPI reduction ordering gives 1e-15 to
  1e-21. Only a numeric comparator can answer "did this change anything".

**11a. Rows that agree across variants while a controlled variable changed are
a flag, not a result.** A BDDC probe stopped on an absolute tolerance at
iteration 1 and so gave the identical wrong parity for `rtol` 1e-8 and 1e-12;
the table looked like robustness. When two or more variants differ in a
tolerance or option and their rows agree to 3+ digits, first read each
variant's own log for the iteration count and the stop reason; the table is not
evidence until those differ the way the variable should make them differ.
Check: per variant, `grep -iE 'iterations|converged|reason' <log>`, with the
control variable and its effect on the count recorded beside the table.

**11b. A comparator relaxation needs an audit of everything it did not
relax.** Judging a column against its vector scale instead of per entry is a
change to the pass definition for that column only; before it merges, a
check (test or script, named in the PR) must show every other column still
fails on its exact tolerance, e.g. by perturbing each by one tolerance unit
and seeing it fail. Without that, the relaxation is a widened gate.

**11c. An audit of every noise or comparator claim precedes an owner decision
that relies on it.** A board claim that the exact-vs-exact comparator misses
were "column 5 only" was overturned by an independent audit; the failing
entries were the out-of-plane columns (conductor 19 hand-off, board row 1,
2026-11-17; the audit and the physical-terms re-measurement are the paragraphs
above that hand-off). The owner moves a comparator bar on the strength of such
claims, so an unaudited one is a hypothesis (rule 16). Before a PR or hand-off
asks the owner to move a comparator bar, the claim is audited per column and
per file by the quantitative-claim auditor or `victor-reyes` (rule 3b's form),
and the ask names the audit and its verdict. Check:
`gh pr view <N> --json comments,body` shows the verdict dated before the ask.
Tier: judgment (advisory); the mechanical part is the dated verdict.

---

## 12. The regression gate must include a multi-fault case

Every `test.bp*` compset has `ntotft = 1`. Three multi-fault bugs were found by
hand; none by the gate, because nothing in it exercised `ntotft > 1`.
`bp1002.qdc.2500` now carries this, with a reference, an e2e row, and a
physical invariant asserting the seed lands on fault 0 only.

It sits in the **full** tier, not every-push, because the event is 3821 steps
and ~2600 s on 3 ranks. So every-push CI still has no multi-fault case — a
known, costed gap recorded beside the row in `tests/e2e/cases.py`.

---

## 13. Known Fortran landmines must not recur

Guarded by `tests/regression/test_code_convention_landmines.py`:

- **13a. No `if (ntotft == 1) ... else ...` branching.** The fault-node engine
  was made `ntotft`-neutral so that `ntotft = 1` exercises the identical path
  `ntotft > 1` does. A branch here leaves the multi-fault path unexercised —
  the same failure rule 12 guards from the gate side.
- **13b. `nint` is not the intrinsic.** `globalvar.f90` declares
  `integer, parameter :: nint = 8`, shadowing it. Use `int(x + 0.5d0)`.
- **13c. Implicit interfaces bite character arguments.** Passing
  `trim(dir)//"name.nc"` to an external subroutine whose dummy is
  `character(len=50)` hands over a temporary of the expression's length; the
  callee still reads 50 bytes and appends adjacent memory to the path. Assign
  into a fixed-length local first.
- **13d. Hardcoded physics constants.** `faulting.f90` carried normal-stress
  caps as literals that silently overrode any compset reaching that branch.
  Physics thresholds belong in `model.txt`, not in source.

---

## 14. Shared-checkout discipline

- **Work in your own `git worktree`**, never `git checkout` a branch in the
  shared checkout. Branching in place has put two commits on another agent's
  branch. Worktrees live under the gitignored `.claude/worktrees/<topic>`
  (`git worktree add .claude/worktrees/<topic> -b <branch>`). Before
  2026-10-08 they lived under `scratch/wt-<topic>`.
- **Work only inside this repo folder** (owner rule, 2026-09-25). New runs go
  in `runs/<YYYYMMDD>_<slug>/`; logs and temp files go in `scratch/`; never
  in `$HOME` or beside the checkout. All three locations are gitignored.
  Campaign data already under `scratch/` stays there, because the board
  cites those paths; only new runs go in `runs/` (2026-10-08). The only
  writes outside are the ones the owner named: the slides repo, the consilium inbox, and the global papercuts log.
- **Move run data out before `git worktree remove`.** It deletes gitignored
  files too, so a run left inside a worktree goes with it. *2026-09-25:* the
  row 7 and row 16 runs (3 and 5 cycles) were lost this way; their numbers
  survive only in PRs #31 and #32.
- **Stage explicit paths, never `git add -A` / `git add .`.** `git status`
  first, then `git add <path> <path>`.
- **Read the file list the commit prints.** A path you did not intend to touch
  is the signal.
- **Machine-local state gets a `.gitignore` entry the first time it appears.**
  The `-A` rule is judgment and will be broken again; an ignore entry cannot
  be.

*Incident.* On 2026-08-03 `git add -A` swept `.claude/scheduled_tasks.lock` —
a session id, pid and process start time — into a commit about the README, and
from there into a public repo with forks, where a history rewrite cannot
retract it.

**14a. A dispatch brief states the scope; a return gets diffed against it
before merge.** Dispatching a subagent into a worktree does not exempt it
from this rule — state the intended file scope in the dispatch brief itself
(e.g. "touch only `unit_slip_test.py` and the board row"), and before
considering a returning branch for merge or review, diff its commits against
that stated scope:

```
git diff --stat <base>..<branch>
```

Any file outside the stated scope is a `git add -A` violation to investigate,
not content to fold in — reject or re-stage down to scope, never merge
around it.

*Incident (2026-10-12).* A `lars-eriksson` dispatch scoped to one unit-slip
verification script (`lars-unit-slip-audit`) committed 61 unrelated files —
old release-note stubs, PR-body drafts, sweep scripts, a stale board doc —
almost certainly via `git add -A` inside its worktree. The brief never stated
the intended scope, and nothing required the conductor to diff the returning
commit against it; the mismatch surfaced only by chance, while deciding
whether to merge an already-rejected branch. No secrets were among the 61
files this time (checked before deleting the branch) — this rule's own
`.claude/scheduled_tasks.lock` incident above is the case where there were.

**How to apply**: name the intended file scope in every dispatch brief; before
merging — or even reading for content — a subagent's branch, run the `git
diff --stat` above and treat anything outside scope as a stop, not a drive-by
cleanup.

**Tier**: mechanical — `git diff --stat <base>..<branch>` against the stated
scope is a yes/no check a human or future tool can run.

**14b. Evidence files have a destination outside any agent worktree.** A brief
that asks for evidence files names a destination under
`runs/<YYYYMMDD>_<slug>/` of the main checkout (or a committed path); the agent
writes there directly, and the conductor lists the destination before accepting
the report. Evidence that exists only inside an agent worktree is treated as not
kept. Incident (conductor 37, 2026-11-23, 19:40): an agent worktree was removed
and took its gitignored metrics CSVs and scripts with it. Check: the conductor
runs `ls -l --time-style=full-iso` on the destination. Tier: norm.

---

## 15. Operational safety on the shared compute host

Work runs on shared 64-core boxes (`cotopaxi`, `knox`). All simulation
artifacts belong under `runs/` (gitignored, rule 14). Check `uptime` before launching;
at most two of your runs at once at 3 ranks; **wait if load is above ~56**
rather than adding to it. A long run is not more urgent than someone else's
interactive session.

Three shell footguns, each of which has cost a run:

- **`pkill -f <pattern>` can match the issuing shell** and kill it. Kill by
  PID, found with `readlink /proc/<pid>/cwd`.
- **Background commands inherit a stale cwd.** Always `cd` to an absolute path
  inside the command.
- **Killed runs leave NFS `.nfs*` files.** Kill the ranks, wait, then `rm -rf`.

**15a. `timeout` goes inside `flock`; a lock holder is bounded.** Write
`flock <lock> timeout N cmd`, never `timeout N flock <lock> cmd`: a timeout
around a waiting `flock` expires while queued and reports a failure the command
never had (2026-11-13, once). Check:
`grep -rnE 'timeout[^|;&]*flock' scripts tests .github` returns nothing.
Holding a shared lock is bounded too: a gate that waits on
`scratch/locks/heavy.lock` assumes its holder finishes in bounded time, and a
single-core run of about an hour held it for 60 minutes and starved a parallel
job (2026-11-13). Runs of at most 8 ranks and under a minute take
`scratch/locks/light.lock`; anything long or single-core runs outside the heavy
lock, or last. The holder states its expected duration when it takes the lock.

**15b. Lock waiters are not FIFO; schedule around it.** `flock` wakes an
arbitrary waiter, so on one lock a queued batch can be starved by later
arrivals, and a long job can starve a queued batch of short ones (2026-11-14:
a queue of long and short jobs on `heavy.lock` starved the short ones, and the
bp1002 scaling block was moved to the light lock). Do not rely on arrival
order. Put short jobs (rule 15a's light-lock class) on `light.lock`, run a long
job outside the heavy lock or last, and never queue a batch of unrelated lengths
on one lock. A batch that must run in order is one script that takes the lock
once per item in that order, not several waiters. Tier: judgment; the record is
the run's start times in its own log against the order submitted.

**15c. Launching loops and waiting on a PID.** Every `while read` loop that
launches a job ends `done < file` and gives each launched command
`< /dev/null`: a command that reads stdin (`create.newcase`, `ssh`, `mpirun`)
swallows the rest of the loop's input and the loop stops after the first item
while the script goes on to write `DONE` (2026-11-14: one case ran, `DONE` was
written). The harness moves a foreground command over 180 s to the background,
so wait on a recorded PID with
`timeout 170 tail --pid=<pid> -f /dev/null`, repeated, never a `sleep` poll or
a `ps` loop. Check: `grep -nE 'while +read' scripts scratch/bench` lines each
show `< /dev/null` on the launching command (judgment on the match; the
mechanical part is the grep listing). A `DONE` marker is written only after the
item count is compared with the input's line count.

---

## 16. A finding is a hypothesis until checked against source

An audit reported a "critical" friction-law drift where the code was in fact
correct; an agent's nucleation-length estimate was off by 33×. A finding —
including one in this file, or from the process this file describes — is
evidence to go check, not a conclusion to act on. Verify against the cited
source before it drives a fix or a rule change.

This cuts both ways: a subagent caught two claims in a release brief that were
mine and wrong, both belonging to the previous release.

**16a. Check a finding against three cheap tests before escalating it.** A
finding's own derivation script or working is not the source — re-derive it
against the cited `file:line` before trusting a mismatch. Before escalating,
run what's cheap:

- **Re-derivation.** Open the exact lines the finding cites and transcribe the
  formula or logic again, term by term, against the finding's own script or
  claim — not against its summary of itself.
- **Dimensional / sanity check.** Does the full expression, taken from source,
  resolve to the quantity it claims to be (units, sign, order of magnitude)?
- **Consistency against gates already passing.** If the claimed defect were
  real at the size claimed, would a benchmark that is currently green fail?
  If not, the finding does not survive contact with evidence already in hand.

A finding that fails any of these three is refuted, not escalated.

*Incident (2026-10-12).* A dispatched audit (`lars-eriksson`) reported a
"critical," ~200x wrong-sign traction bug at `src/faulting.f90:121`. Its own
verification script dropped the dominant numerator term of the formula it was
checking: re-reading `src/faulting.f90:112-128` directly showed the "missing"
term is the inertial/compatibility term that *is* the split-node method
(Day/Dalguer-style two-node fault coupling), not an extraneous factor. A
dimensional check on the real formula (mass^2 x velocity/time, and mass x
force, over mass x area) resolves to Pa — consistent with a traction, which
contradicted the claim. A 200x, wrong-sign error at that line would have
failed BP5 and BP1002 outright, not left them green at a -18% depth
discrepancy in BP8 alone — neither check had been run before the finding was
escalated. This was the fourth `lars-eriksson` finding on the same bug hunt
rejected after a source check (board row 3).

**How to apply**: before acting on or escalating any finding — including one
from a subagent dispatched specifically to find bugs — run the three checks
above against the cited `file:line`, not against the finding's own script or
summary.

**Tier**: judgment — no single command runs all three; each is a reasoning
step performed against named source lines.

---

## 17. CI is the clean-machine gate, not the full regression tier

**Mechanical since 2026-08-15**: `master` has branch protection requiring the
`build` check; force-push and deletion are blocked server-side. Work happens
on a branch, opens a PR (the workflow runs on `pull_request`), and merges
only when the check is green. Tags are created only on green master commits.
Admin pushes can still bypass (enforce_admins is off) -- that is a bypass to
be used never, not a workflow.

**Owner decision, 2026-09-23**: CI's job is the fast suite, the build, and the
two `e2e_fast` 101-step smokes — a clean-machine check, run on every push. It
is no longer where the full `-m e2e` tier runs; that tier moved to a periodic
schedule (weekly default, owner may relax to monthly) and is not a per-PR
requirement (see rule 3). The numerics gate for a given PR is the LOCAL
`e2e_fast` sweep rule 3 requires, with its evidence posted to the PR.

A red CI run stops work. Do not commit, tag or release on top of one. Check
after pushing: `gh run list --limit 5`, and `gh run view <id> --log-failed`
when red. `gh` is not on PATH on these hosts — use its full path.

**17a. A `src/` change is not gated until the non-PETSc object set links.** CI
builds `-m ubuntu` without PETSc, so a symbol defined only in a PETSc-only
object (`OBJ_PETSC` in `src/makefile`) breaks CI while the local `conda-linux`
gate stays green. Before calling a `src/` change gated, either the head SHA has
a green CI `build`, or the non-PETSc build links locally:
`make OBJ_PETSC= PETSC_DEFINE= PETSC_LIB= PETSC_INC=` in `src/`, exit 0.

**17b. Workflows pin the Python version.** No floating `python-version: '3.x'`;
every `setup-python` step names the same minor `test.yml` pins. Check:
`grep -rn "python-version" .github/workflows` shows one value, a pinned minor,
on every line. (`docs.yml` floated until 2026-11-14.)

**17c. Landing mechanics on this repo.** `gh pr edit` fails here (Projects-classic
GraphQL error): edit a PR body with
`gh api -X PATCH repos/<owner>/<repo>/pulls/N -F body=@file`. Auto-merge is not
enabled, so the landing command is
`gh run watch <id> --exit-status && gh pr merge <N> --squash --delete-branch`,
run as its own foreground or background command, not inside a backgrounded
subshell (the harness reports that subshell's exit early, before the merge).
Check: `gh pr view <N> --json state` reads `MERGED`.

*Incident, 2026-08-12.* CI went red on the `mfault` merge and stayed red
through five tagged releases because the local suite was green and nobody
looked. The merge added a `nid_fault` dimension to every on-fault netCDF
write, so runs produced `(1, nz, nx)` against gold's `(nz, nx)`.

*Incident, 2026-08-14.* CI was red from v1.12.0 onward because the Build step
asserted `test -x bin/eqquasi`, an unversioned name that stopped existing when
binaries became versioned. It died before the e2e tier ran at all.

---

## 18. The whole workflow must work for every example

Create the case, run it, post-process it. All three must work for **every**
compset in `compset/`, and above all for the runs frozen under `data/`.
A gold reference nobody can regenerate or plot is a file, not a reference.

- `create.newcase <dir> <compset>` then `./case.setup` produces a runnable case
- the solver runs to its own exit criterion, **not a step cap** — a cycle that
  ends at `nstep` is truncated, and its slip is a lower bound
- every post-processing utility runs and produces a figure, or says clearly
  why not (BP8 is aseismic; an empty rupture-time plot is the right answer)

**Check**: `tests/contract/test_utilities_run_on_every_reference.py`.

---

## 19. Drive runs through the workflow, never the binary directly

Change `user_defined_params.py`, then `./case.setup`, then `bash run.sh`. Do
not invoke `mpirun ... bin/eqquasi` by hand.

`run.sh` owns the cycle loop: it writes `currentcycle.txt`, fetches the restart
pair from `result/cycleN-1`, runs the solver at the case root, and packages
`scratch/` into `result/cycleN` only on a zero exit. Calling the solver
directly skips all of it.

*Incident, 2026-08-12.* The BP5 full-cycle gold was produced by running the
binary directly, so its output landed flat in the case root and no utility
could read it.

---

## 20. “Plot” means a fixed set of five figures

When the user says **"plot"** with no qualification, produce these five, in
this order, and show them:

| # | tool | scope |
|---|---|---|
| 1 | `plotRuptureTime.py` | per cycle |
| 2 | `plotPeakSliprateTime.py` | all cycles |
| 3 | `plotOnFaultVars` | per cycle |
| 4 | `plotAccumulated` | all cycles |
| 5 | `plotStations.py` | per cycle |

Every tool taking `--fault` runs once per fault and both figures are shown: a
single-fault figure from a two-fault model claims half the model did nothing,
and that must be stated, not implied by omission.

Choosing which figures to show after seeing the numbers is how a result gets
talked into existence. The set is fixed in advance so the same five appear
whether they support the story or not.

**Reading accumulated slip**: the profile crosses VW, VS and the non-RSF creep
region, so a plane-wide maximum is not the earthquake — on BP1002 the largest
number in the file is imposed creep at |x| > 50 km. Restrict to VW before
quoting coseismic slip.

## 21. A release is a tag plus its Release page, and the unattended grant

**Unattended scope (owner decision, 2026-09-24).** The conductor may merge its
own PRs to `master` once the rule-3 gate is met, and may cut **patch and minor**
releases there without asking. Not granted: a major bump, a force-updated or
deleted tag, a package publish.

The sequence, in order:

1. The version bump rides in the PR it describes: `EQQUASI_VERSION` in
   `src/globalvar.f90` is the single source. Patch = fix, tooling, docs;
   minor = a new capability (solver, option, compset, utility); major = owner.
2. After the squash-merge, CI green on that exact SHA
   (`gh run list --commit <sha>`). Never tag before, never over red (rule 17).
3. **Audit or waiver, quoted in the release note (rule 21a).** Before the
   notes file is written, either a `victor-reyes` audit of `last-tag..commit`
   exists and is quoted in it, or the notes say the literal words
   `audit waived by owner`. One or the other, every release, no exceptions.
4. **Stranger-clone gate (rule 21b).** Clone the pushed SHA fresh into an
   empty directory, follow `README.md` from scratch, run the documented
   install and the documented first command. A failure here blocks the
   release — fix and restart the sequence from step 2.
5. `git tag -a vX.Y.Z <sha> -m "<one-line summary>"`, `git push origin vX.Y.Z`,
   and the very next command
   `gh release create vX.Y.Z --verify-tag --latest --notes-file <notes>`.
   Tag push and Release page are one action; never split them.
6. `gh release view vX.Y.Z` shows it as Latest.

*Incident, 2026-09-24.* v1.13.0 through v1.18.3 were pushed as tags only, so
the repo's Latest release stayed on v1.3.2, 379 commits behind, until the
owner noticed. The 34 missing pages were backfilled from the tag messages.

**21a. No tag without a quoted audit or an explicit waiver.** The release
note for every tag must quote a `victor-reyes` audit covering
`last-tag..commit`, or say "audit waived by owner" — never neither, and never
an audit for a different range standing in for this one.

**Rationale**: an unaudited release is indistinguishable from an audited one
once it has a Release page; the silence has to be visible in the note itself,
not just in whoever remembers to have asked.

**Incident (2026-10-11)**: consilium issue #128 ("owner fix 1A") flagged that
rule 21's sequence named CI and the tag but never named the audit step or
required it to appear in the note, so a release could (and had the latent
ability to) ship with no audit and no record of why.

**How to apply**: do not draft `--notes-file` until you have one of the two
strings to put in it. No audit yet → run it or get the waiver first; neither
is optional.

**21b. Stranger-clone gate before the tag.** After the audit/waiver step and
before `git tag`, clone the pushed commit into a directory with no prior
checkout, environment, or cached state, and follow `README.md` start to
finish: the documented install, then the documented first command. Treat any
failure — a missing instruction, a wrong path, a command that only worked
because of local state — as a release blocker, not a follow-up.

**Rationale**: every other step in this sequence is run by someone who
already has the repo built and the environment set up; nothing in it catches
a README that silently stopped matching the repo.

**Incident (2026-10-11)**: consilium issue #128, same finding as 21a — the
sequence had no step that exercised the repo the way a new user or a fresh
CI runner would, so a broken install path would not surface until someone
outside the project hit it.

**How to apply**: budget the clone-and-follow pass as part of the release,
not as optional polish; a stranger-clone failure restarts the sequence at
step 2, after the fix lands through its own gated PR.

**21c. A release that covers several unreleased versions** quotes one audit of
`last-tag..commit` and names every version it covers in the note; no `src/`
version in that range stays untagged. Incident: v1.24.10 and v1.24.11 were never
tagged separately, one release covered both; rule 21a already requires the
audit of `last-tag..commit`. Check:
`git log <last-tag>..<sha> -S'EQQUASI_VERSION' -- src/globalvar.f90` lists each
bump, and each version appears in the note. Tier: mechanical per release, by
reading the two lists.

## 22. The root is a whitelist, not a preference

Owner decision, 2026-10-07; names aligned to the starter template 2026-10-08.
The tracked repo root holds exactly these entries, no others:

| entry | job |
|---|---|
| `README.md` | user-facing: what this is, install, run a case |
| `CLAUDE.md` | agent-facing working doc: build, test, traps; points to this book and the board, repeats neither |
| `PATHWAY_FORWARD.md` | the board: open items, priority, re-check date |
| `PROJECT_RULES.md` | this rule book |
| `LICENSE` | -- |
| `environment.yml`, `install.eqquasi.sh`, `install.mumps.sh`, `ubuntu.env.setup.sh`, `make.scripts.executable.sh` | install/bootstrap entry points -- project-specific, no starter-set slot |
| `pytest.ini` | test-runner config |
| `archive/` | retired code (e.g. the Aztec solver, rule 13's dead-code finding) |
| `compset/` | case templates + `compset/README.md`'s register (rule 7) |
| `data/` | read-only gold data (rule 8) |
| `docs/` | `docs/user/` ships the MkDocs site; `docs/dev/` is the developer index |
| `evals/` | agent eval fixtures (none yet) |
| `scripts/` | Python entry points |
| `src/` | Fortran source |
| `tests/` | the gate |
| `.github/` | CI workflow |
| `.gitignore` | tool config |

`bin/` (the built binary), `mumps` (a symlink to an external checkout),
`.claude/` (worktrees under `.claude/worktrees/`), `runs/` and `scratch/`
(rule 14) are gitignored and so never appear in `git ls-tree`; the check
below only ever sees tracked names and does not need to special-case them.

**Why `scripts/`, `tests/` and `data/`.** This repo renamed `scripts/` ->
`script/` and `tests/` -> `testsys/` in `aa5bbcd` ("Rename scripts to script
and tests to testsys"), and kept them here on 2026-10-07. That rename was
reverted on 2026-10-08 at the owner's request, and `reference/` became
`data/`, so the root matches the starter template. `aa5bbcd`'s reason for
`testsys` -- `test` shadows the stdlib package -- does not apply to `tests`.
Commit messages before 2026-10-08 still use the old names.

**No tracked file over 10 MB.** The unit is MiB (10485760 bytes, the guard in
`tests/contract/test_root_layout.py`). The largest tracked file today is
`data/liu2020.qdc.kink.600/cycle0/disp.10000.nc` at 6,346,312 bytes
(`git ls-tree -r -l master`, 2026-11-23) -- under the limit, so this is a ceiling, not yet a problem; the check guards it
so a future gold file doesn't cross it silently.

*Rationale.* An uncurated root is how a second status board, a second rule
book, or a stray debug script accumulates silently -- each one a fact that can
now be wrong in two places. Same argument as rule 1 ("fold into the file that
owns the concern"), applied at root scope instead of file scope.

**How to apply**: before adding anything at the repo root, check this table
first. Not on it -> fold the content into an existing entry, or raise it here
as a new row -- same process as rule 1 for a new name or parameter.

**Check**: `tests/contract/test_root_layout.py` diffs `git ls-tree
--name-only HEAD` against this table's entries and fails on any addition or
removal, and fails on any tracked file over 10 MB. A `tidy()` step in the same
file prints -- and does not fail on -- worktrees under `.claude/worktrees/` (or
left under `scratch/`), merged local branches, and `runs/` and `scratch/`
entries nothing in `PATHWAY_FORWARD.md` cites.

## 23. A quoted figure names its source and its counting rule

Owner-visible figures on the board and in PRs were wrong or mixed in five
separate ways on 2026-11-14, each found by audit after landing (rule 3b). Each
way is now a requirement:

- **Resources are the maximum over all ranks.** A per-run memory or time figure
  is the maximum over every `rss.*` rank file of that run, never one file: the
  bp5 RSS of 491,348 / 1,091,204 kB was rank 7's, the maximum is 520,616 /
  1,236,568 kB (2.4x, not 2.2x). Say "maximum over N rank files", or "sum" if
  summed.
- **Float32 parity states its floor.** netCDF output is float32, so any
  solver whose true error exceeds about 1e-9 shows 6e-8 to 1.2e-7 per file
  (one to two ulps). A parity figure over float32 files states that floor and
  the comparator's own pass/fail beside the number; a value at the floor says
  nothing about the solver. Dip components below 1e-16 (symmetry noise) are
  excluded or named.
- **Two counters: name the one.** When a figure exists in two counters (the
  in-code MB line against the `rss.*` file, `EQ_WALL` against `runInfo.json`),
  the quote names which it read, and the two are never mixed in one row
  (gs10: 63.33 GB `rss.*` against 61.9 in-code).
- **A denominator states the rule that counts it.** "N of M files" gives the
  rule: compared files are `result/cycle0` minus `eqquasi.mesh.*` and
  `runInfo.json` (25 bp1002, 120 bp5, 33 gs10 and wide); "779 items" had no
  rule and "32 of 32" was 33 of 33.

Rule 16 applies to every inherited figure of this kind.

**23a. An empty rank file is absent, not zero.** `MPI_ABORT` kills
`/usr/bin/time` before it writes, so every `rss.*` of an aborted run is 0 bytes
(wide slip-to-traction run, board row 1, 2026-11-17: no RSS figure exists for
it). A harvest checks every rank file is non-empty before quoting a memory
figure and prints "absent (aborted)" otherwise. Check:
`find <run> -name 'rss.*' -size 0` prints nothing for a run whose figure is quoted.

**23b. `EQ_S2T_PROG` prints its header inline with the first data row.** The
audit of batch C found the hazard (board row 1, 2026-11-17: "parse with care");
a parser that treats line 1 as a pure header or pure data drops or corrupts a
batch. Safe form: split the header token off line 1 and keep its data, then
assert parsed rows equal `grep -c EQ_S2T_PROG log/cycle0.log`. The exact header
text is not quoted on the board; verify the form against a log before relying
on this check. Tier: mechanical once the harvest asserts the count.

**Check**: judgment, a reader recomputes the figure from the cited run
directory with a script that reads every rank file. Mechanical proxy: the board
row cites the run directory (`runs/<date>_<slug>/`), which must exist.

---

## 24. A long launch has one wall cap, a killable process group, and exported inputs

Four mechanisms have each cost a long run or a lock. Each is written for the
mechanism that failed, not for launches in general.

**24a. A wall cap is set in one place and recorded.** A driver that wraps its
job in its own `timeout N` makes the outer cap a lie. Board row 1 records two
wide builds lost to it (2026-11-16 and 17): `rc=124` at "the 7000 s runcase
timeout", and "an inner timeout in the run script". Conductor 19's
copy-of-`runcase_blr.sh` case is the same mechanism, but that script is not
named on the board (not found). Before any launch over 30 minutes:
`grep -nE '\btimeout\b' <driver> <every script it calls>`; each hit is either
the single cap, equal to what the board row records, or removed. The row
records the cap and its source `file:line`. Rule 15a still holds: the cap sits
inside `flock`. Tier: mechanical (the grep); that the row records it is judgment.

**24b. Kill a job by its recorded process group, then confirm.** A shell-only
kill leaves `mpirun` and the solver ranks alive, still holding the
`heavy.lock` file descriptor they inherited, so the next launch waits on a
dead batch. Board row 1 records batch A killed when its conductor stopped (it
was a child of her session), and the conductor 19 hand-off lists "orphaned MPI
jobs holding the heavy lock after a shell-only kill"; the PIDs and times are
not on the board (not found). Launch detached in its own group (`setsid`),
record the PID, kill with `kill -- -<pgid>`; then `ps -o pid,pgid,args -g
<pgid>` lists nothing and `flock -n <lock> true` exits 0 before any relaunch.
Killing the driver's group does not reach the solver when `timeout` runs it:
`timeout` puts its child in its own process group, so record and kill that
group too (or run `timeout --foreground`), and confirm no rank survives
(row 21 conductor finding). Never `pkill -f` (rule 15). Tier: mechanical.

**24c. Export what children read, and log the effective value.** Variables not
`export`ed are invisible inside `bash -c` and `flock ... bash -c` children, so a
driver ran its defaults: the stop-step bisect requeue "ran nothing (variables
not exported into the `bash -c`)" and its marker was renamed
`BIS_DONE.empty_unexported_vars_20261117` (board row 1, 2026-11-17). A driver
`export`s every variable a child reads, and the child's first log line prints
the values it received. Check: each `grep -n 'bash -c' <driver>` hit is paired
with an `export` of every variable in its quoted command. Tier: judgment on
the pairing, mechanical for the listing.

**24d. A batch over ~2 h declares itself.** Rules 15a and 15b already bound
lock holders and forbid relying on arrival order; this adds the declaration. A
batch expected over 2 h on `heavy.lock` writes a board row with start, expected
end and the window it leaves, or small gates take `light.lock` meanwhile.
Evidence: `docs/dev/SESSION_LOG_20261113_dd_ownership.md` entry 4 (a one-core
hour-long run starved the spike); the 2026-11-17 starvation of spike agents'
small gates is in the conductor 19 hand-off only, without detail (not found).
Tier: norm (advisory); proxy: the row's declared window against the `flock`
start times in the run's own log.

---

## 25. A status claim is a fresh observation, and a gate that did not run says so

**25a. "Running" is quoted from a live process, this turn.** Conductor 15's
board row said batch A was running; conductor 16 corrected it, because the
batch had been killed with its parent session at 20:40 CST (board row 1,
"CORRECTION by conductor 16", 2026-11-16). A "running", "queued" or "in
progress" claim on the board or in a hand-off quotes, from the same turn,
`ps -o pid,lstart,args -p <pid>` and the `ls -l --time-style=full-iso` of a
log whose mtime is later than the claim's own start. No such lines: write "not
verified running". Rule 12's command-per-claim applies. Tier: mechanical per
claim at the time it is written; not checkable afterwards.

**25b. A gate that could not run is reported NOT RUN.** A specialist whose gate
scripts were all refused by the permission guard must not report green or omit
the gate. The brief states the allowed form for scripts up front (an inline
command, or a script path the guard permits); the gate is runnable inside the
sandbox rules; a refused or unrunnable gate is reported as `NOT RUN: <reason>`
and counts as a failure under rule 3a. The refusal incident itself is not on
the board or in the session log (not found); this sub-rule is written from the
dispatching brief. Tier: norm (advisory); proxy: rule 3a's grep on posted
evidence for "refused" and "NOT RUN".

---

*History and the full incident record live in git. `PATHWAY_FORWARD.md` holds
open items and the work queue.*
