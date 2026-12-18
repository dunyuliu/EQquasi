"""End-to-end: run each case, compare every reference file, SUCCESS or FAIL.

Replaces five per-benchmark files (~950 lines) that differed only in a compset
name, a few parameter overrides and which reference to diff against -- and had
each grown its own comparison logic, so BP8 got full-array diffs and BP5 got
none, for no reason beyond which file was edited last.

A case is defined by the files its reference holds. `cases.manifest()` sorts
them into categories, and each category has one comparison method:

    snapshot  fault.0*.nc        netcdf, per fault, relative to each variable
    restart   fault.r.nc         netcdf
    onfault   fltst_strk*        full series diff
    offfault  srfst_strk*        full series diff
    global    global.dat/.csv    full series diff
    profile   *_strike/_depth    full series diff  (BP8 only writes these)
    cplot     cplot_EQquasi.*    full series diff
    scalars   summary.json       the named values that reference calls important

Nothing here names a benchmark to decide what to check, so a new benchmark is a
row in `cases.CASES` plus a reference directory.

    pytest -m e2e_ci tests/      what CI runs on every push: two 101-step
                                 smokes (test.bp5.qdc.2000,
                                 test.stepover.qdc.1000 for rule 12)
    pytest -m e2e_fast tests/    the periodic/local sweep: every fast case,
                                 101-step and BP8's 8000-step alike, plus the
                                 clean build
    pytest -m e2e tests/         adds the full tiers (a full BP5 cycle, etc.)
"""

import json
import os
import re
import shutil
import subprocess

import pytest

from conftest import ROOT
import cases as C

pytestmark = pytest.mark.e2e

WORK_ROOT = os.path.join(str(ROOT), "scratch")

# The two fast cases CI itself runs on every push (owner decision 2026-09-23,
# PATHWAY_FORWARD.md row 9): a plain BP5 smoke, and the project's only
# ntotft > 1 case in the gate (rule 12). Everything else under e2e_fast --
# including BP8's ~8000-step case, ~13 min alone -- moves to the
# periodic/local sweep and is never selected by CI.
CI_FAST_NAMES = {"test.bp5.qdc.2000", "test.stepover.qdc.1000"}


def _marks(c):
    if c[4] != "fast":
        return []
    marks = [pytest.mark.e2e_fast]
    if c[0] in CI_FAST_NAMES:
        marks.append(pytest.mark.e2e_ci)
    return marks


ALL = [pytest.param(c, marks=_marks(c)) for c in C.CASES]
IDS = [C.case_id(c) for c in C.CASES]

# Cases with no reference directory yet skip at run time ("no reference at
# ..."). Empty: every case has a reference. A case without one that is not
# listed here is an error at collection.
PENDING_REFERENCE = set()


def holding(cases, holds):
    """Cases whose reference holds what a check reads, chosen at collection.

    A case whose reference lacks it is deselected, not skipped, so a skip in
    these tests means a defect. A missing reference directory raises, except
    for PENDING_REFERENCE cases, which stay selected and skip in _run.
    """
    out = []
    for c in cases:
        ref_dir = C.reference_dir(c[0], c[3])
        if not os.path.isdir(ref_dir):
            if c[0] in PENDING_REFERENCE:
                out.append(c)
                continue
            raise RuntimeError(f"case {C.case_id(c)} has no reference at "
                               f"{ref_dir}")
        if holds(ref_dir):
            out.append(c)
    return out


def category_params(categories, cases=None):
    """One param per (case, category) the reference holds. A category that no
    case holds is not dropped: it becomes one param that fails by name, so a
    deleted category cannot make its test vanish at collection."""
    out = []
    for cat in categories:
        held = [pytest.param(c, cat, marks=_marks(c), id=f"{cat}-{C.case_id(c)}")
                for c in holding(C.CASES if cases is None else cases,
                                 lambda d, cat=cat: bool(C.category_files(d, cat)))]
        out += held or [pytest.param(None, cat, id=f"{cat}-no-reference-holds-it",
                                      marks=[pytest.mark.e2e_fast, pytest.mark.e2e_ci])]
    return out


def file_params(holds, cases=None):
    return [pytest.param(c, marks=_marks(c), id=C.case_id(c))
            for c in holding(C.CASES if cases is None else cases, holds)]


@pytest.fixture(scope="session")
def runs():
    """One run per case, shared across the checks that read it."""
    return {}


def _run(runs, case):
    cid = C.case_id(case)
    if cid not in runs:
        name, compset, over, ref, _ = case
        ref_dir = C.reference_dir(name, ref)
        if not os.path.isdir(ref_dir):
            if name not in PENDING_REFERENCE:
                pytest.fail(f"case {cid} has no reference at {ref_dir}")
            pytest.skip(f"no reference at {ref_dir}")
        runs[cid] = (C.run_case(compset, over,
                                os.path.join(WORK_ROOT, f"e2e.{cid}")), ref_dir)
    return runs[cid]


@pytest.mark.parametrize("case,category", category_params(
    [c for c in C.CATEGORIES if c != "scalars"]))
def test_category_matches_reference(runs, case, category):
    """Compare every reference file in one category, and report each by name.

    Reported per file rather than as a single verdict: "bp5 failed" sends you
    looking, "fltst_strk000dp010.txt: max|diff| = 3.1e-04 at column 6" does not.
    """
    assert case is not None, f"no reference holds any {category} files"
    run_dir, ref_dir = _run(runs, case)
    files = C.category_files(ref_dir, category)
    assert files, f"{C.case_id(case)}: reference holds no {category} files"

    compare = C.COMPARATORS[C.CATEGORIES[category][1]]
    lines, failed = [], False
    for g in files:
        name = os.path.basename(g)
        r = C.counterpart(ref_dir, run_dir, name)
        if r is None:
            lines.append(f"FAIL    {name}: not produced by the run")
            failed = True
            continue
        try:
            ok, msg = compare(g, r)
        except Exception as exc:                      # a comparator that dies
            ok, msg = False, f"{type(exc).__name__}: {exc}"
        lines.append(f"{'SUCCESS' if ok else 'FAIL   '} {name}: {msg}")
        failed |= not ok

    report = "\n".join(lines)
    print(f"\n{C.case_id(case)} / {category}\n{report}")
    assert not failed, f"\n{C.case_id(case)} / {category}\n{report}"


@pytest.mark.parametrize("case", file_params(
    C.holds_resolved_event,
    [c for c in C.CASES if c[0] not in PENDING_REFERENCE]))
def test_full_cycle_metrics_match_reference(runs, case):
    """Event onset, end, peak, moment and coseismic slip against the reference,
    at the measured class `cases.D6_TOLERANCES` (derivation in cases.py).

    Selected by what the reference holds (a resolved event), so a skip here is
    a defect; the comparison runs on the same marks as the file comparisons.
    """
    run_dir, ref_dir = _run(runs, case)
    ref = C.full_cycle_metrics(ref_dir)
    run = C.full_cycle_metrics(run_dir)
    ok, msg = C.compare_full_cycle_metrics(ref, run)
    print(f"\n{C.case_id(case)} / full-cycle metrics: {msg}")
    assert ok, f"{C.case_id(case)} full-cycle metrics: {msg}"


def _summary_has_checks(ref_dir):
    """Whether summary.json names a value test_summary_scalars_match reads."""
    s = C.load_summary(ref_dir)
    if not s:
        return False
    return (("run" in s and "steps" in s["run"])
            or ("event" in s and "peak_Vmax_m_s" in s["event"])
            or any(st.startswith(("+", "-")) and isinstance(v, dict)
                   and ("slip_mm" in v or "p_late_MPa" in v)
                   for st, v in s.items()))


@pytest.mark.parametrize("case", file_params(_summary_has_checks))
def test_summary_scalars_match(runs, case):
    """summary.json is where a reference states what it considers important."""
    run_dir, ref_dir = _run(runs, case)
    s = C.load_summary(ref_dir)
    assert s, f"{C.case_id(case)}: reference has no summary.json"

    lines, failed = [], False

    def check(label, got, want, rel=1e-4):
        nonlocal failed
        # Absolute floor: peak slip rate is legitimately ~0 before nucleation,
        # and a pure relative test on zero can never pass.
        ok = abs(got - want) <= abs(want) * rel + 1e-12
        lines.append(f"{'SUCCESS' if ok else 'FAIL   '} {label}: "
                     f"{got:.6g} vs {want:.6g}")
        failed |= not ok

    if "run" in s and "steps" in s["run"]:
        info = json.load(open(os.path.join(run_dir, "runInfo.json")))
        check("steps", info["steps_completed"], s["run"]["steps"], rel=0.02)
    if "event" in s and "peak_Vmax_m_s" in s["event"]:
        # global.dat column 2 is LINEAR m/s for bp != 8; only the BP8 writer
        # applies dlog10. Do not exponentiate it.
        g = C.read_any(os.path.join(run_dir, "global.dat"))
        check("peak slip rate", float(g[:, 1].max()),
              s["event"]["peak_Vmax_m_s"], rel=1e-3)

    for st, vals in s.items():
        if not st.startswith(("+", "-")) or not isinstance(vals, dict):
            continue
        r = C.counterpart(ref_dir, run_dir, f"fltst_strk{st}.dat")
        if not r:
            continue
        a = C.read_any(r)
        if "slip_mm" in vals:
            check(f"{st} slip (mm)", a[-1, 1] * 1000, vals["slip_mm"])
        if "p_late_MPa" in vals and a.shape[1] > 7:
            check(f"{st} late p (MPa)", a[-1, 7], vals["p_late_MPa"])

    assert lines, f"{C.case_id(case)}: summary.json holds nothing this checks"
    report = "\n".join(lines)
    print(f"\n{C.case_id(case)} / scalars\n{report}")
    assert not failed, f"\n{C.case_id(case)} / scalars\n{report}"


@pytest.mark.parametrize("case", file_params(
    lambda d: bool(C.category_files(d, "profile"))))
def test_output_is_uploadable(runs, case):
    """A result must also pass the submission validator, not merely match.

    Only meaningful where the section 4.3 profiles exist, which is BP8.
    """
    run_dir, ref_dir = _run(runs, case)
    assert C.category_files(ref_dir, "profile"), (
        f"{C.case_id(case)}: reference holds no section 4.3 profiles")

    out = os.path.join(WORK_ROOT, f"e2e.sub.{C.case_id(case)}")
    subprocess.run(["python3", os.path.join(str(ROOT), "scripts",
                                            "resampleBP8Profiles.py"),
                    run_dir, out], check=True, stdout=subprocess.DEVNULL)
    v = subprocess.run(["python3", os.path.join(str(ROOT), "scripts",
                                                "checkBP8Submission"), out],
                       capture_output=True, text=True)
    print("\n" + v.stdout[-1500:])
    assert v.returncode == 0, "checkBP8Submission rejected the run"


@pytest.mark.e2e_fast
def test_restart_rejects_mismatched_dip_spacing():
    """PATHWAY_FORWARD.md row 5: a coupled restart's dip spacing must equal dx.

    EQdyna writes fault.dyna.r.nc (copied to fault.r.nc by run.sh) in
    EQquasi's multi-fault restart layout, indexing the dip axis with its own
    dz; EQquasi's own mesh never has an independent dz (src/mesh4num.f90,
    src/meshgen.f90, src/func_lib.f90 all set dz = dx by construction), so
    netcdf_read_on_fault_restart (src/netcdf_io.f90) indexes the same axis
    with dx. A dz != dx coupled restart would silently misalign the fault
    grid along dip: same (nfxMax, nfzMax, ntotft) shape either way, so no
    existing shape check catches it. netcdf_write_on_fault now stamps a
    "dip_node_spacing" global attribute and netcdf_read_on_fault_restart
    checks it before using infile2 (PROJECT_RULES.md rule 2).

    This exercises the real Fortran code path (rule 3): a fresh istart=2
    case, with result/cycle0 pre-seeded from a genuine cycle-0 run's
    fault.r.nc -- untouched for the pass case, with the attribute edited for
    the fail case -- then `bash run.sh` runs cycle 2 for real, which reads
    scratch/fault.r.nc via netcdf_read_on_fault_restart exactly as a true
    second cycle would (src/eqquasi.f90's checkAndReport, icstart > 1).
    Pre-seeding result/cycle0 before the case's first run.sh call is not the
    "inputs frozen after a cycle exists" door in scripts/case.setup: that
    guards against re-running case.setup, not against what run.sh's own
    cycle loop finds on disk.
    """
    netCDF4 = pytest.importorskip("netCDF4")
    compset = "test.stepover.qdc.1000"

    seed_dir = C.run_case(compset, {"istart": 1, "iend": 1},
                          os.path.join(WORK_ROOT, "e2e.restart_guard_seed"))
    seed_fault_r = os.path.join(seed_dir, "fault.r.nc")
    assert os.path.isfile(seed_fault_r), f"no fault.r.nc produced at {seed_dir}"

    with netCDF4.Dataset(seed_fault_r) as d:
        assert "dip_node_spacing" in d.ncattrs(), (
            f"{seed_fault_r} carries no dip_node_spacing attribute; "
            "netcdf_write_on_fault should stamp it (src/netcdf_io.f90)")
        seeded_spacing = float(d.getncattr("dip_node_spacing"))

    def seed_and_run(name, mutate):
        workdir = os.path.join(WORK_ROOT, f"e2e.{name}")
        e = C.env()
        shutil.rmtree(workdir, ignore_errors=True)
        subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                       cwd=str(ROOT), env=e, check=True, capture_output=True)
        C.apply_overrides(os.path.join(workdir, "user_defined_params.py"),
                          {"istart": 2, "iend": 2})
        subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True,
                       capture_output=True)
        seeded_cycle0 = os.path.join(workdir, "result", "cycle0")
        os.makedirs(seeded_cycle0, exist_ok=True)
        seeded_fault_r = os.path.join(seeded_cycle0, "fault.r.nc")
        shutil.copy(seed_fault_r, seeded_fault_r)
        mutate(seeded_fault_r)
        os.makedirs(os.path.join(workdir, "log"), exist_ok=True)
        log_path = os.path.join(workdir, "log", "run.log")
        with open(log_path, "w") as log:
            r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e,
                               stdout=log, stderr=subprocess.STDOUT)
        return r.returncode, open(log_path).read()

    # (a) the genuine, unmutated restart file: dz == dx by construction, so
    # this must still succeed exactly as it did before the guard existed.
    rc_ok, log_ok = seed_and_run("restart_guard_ok", lambda p: None)
    assert rc_ok == 0, (
        f"a genuine, unmutated restart file was rejected: exit {rc_ok}\n"
        f"{log_ok[-3000:]}")

    # (b) a mismatched dip_node_spacing: what a coupled EQdyna restart with
    # dz != dx looks like once EQdyna stamps the same attribute.
    def corrupt(path):
        with netCDF4.Dataset(path, "r+") as d:
            d.setncattr("dip_node_spacing", seeded_spacing * 1.5)

    rc_bad, log_bad = seed_and_run("restart_guard_mismatch", corrupt)
    assert rc_bad != 0, "a mismatched dip-axis spacing did not fail loudly"
    assert "dip-axis node spacing" in log_bad and "does not match" in log_bad, (
        f"failed, but not with the expected message:\n{log_bad[-3000:]}")

    # (c) a restart with no dip_node_spacing attribute, as written by an older
    # EQquasi version: the message must name that cause and the remedy.
    def strip(path):
        with netCDF4.Dataset(path, "r+") as d:
            d.delncattr("dip_node_spacing")

    rc_none, log_none = seed_and_run("restart_guard_unstamped", strip)
    assert rc_none != 0, "a restart without dip_node_spacing did not fail loudly"
    for needle in ("carries no", "older EQquasi version", "setncattr", "single-precision"):
        assert needle in log_none, (
            f"missing-attribute message lacks {needle!r}:\n{log_none[-3000:]}")


@pytest.mark.e2e_fast
def test_mat_het_constant_field_equals_uniform_material():
    """par.mat_het (v1.22.0) feeds a position-dependent shear modulus to the
    element stiffness (src/meshgen.f90), the fault's radiation damping and
    creeping-zone traction (src/faulting.f90) and the CFL step
    (src/read_input.f90). A field that is constant everywhere -- wavelengths
    of 1e15 m, a box larger than the model -- must therefore reproduce a
    uniform model with that same mu bit for bit. It caught a CFL step still
    using the background vp: 1e-3 relative error after 60 steps.
    """
    netCDF4 = pytest.importorskip("netCDF4")
    compset = "test.bp5.qdc.2000"
    tail = {
        "const": "par.nstep = 60\n"
                 "par.mat_het = dict(amp=4e9, lx=1e15, lz=1e15, z0=0.0, "
                 "box=(1e9, 1e9, 1e9))\n",
        "unif": "par.nstep = 60\n"
                "_mu = par.rou*par.vs**2 + 4e9\n"
                "_r = par.vp/par.vs\n"
                "par.vs = (_mu/par.rou)**0.5\n"
                "par.vp = _r*par.vs\n",
    }
    out = {}
    for name, extra in tail.items():
        workdir = os.path.join(WORK_ROOT, f"e2e.mat_het_{name}")
        e = C.env()
        shutil.rmtree(workdir, ignore_errors=True)
        subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                       cwd=str(ROOT), env=e, check=True, capture_output=True)
        with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
            f.write(extra)
        subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True,
                       capture_output=True)
        assert os.path.exists(os.path.join(workdir, "input", "mat_het.txt")) == (name == "const")
        r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e,
                           capture_output=True, text=True)
        assert r.returncode == 0, f"{name}: run.sh exit {r.returncode}\n{r.stdout[-3000:]}"
        out[name] = os.path.join(workdir, "result", "cycle0", "fault.00060.nc")

    with netCDF4.Dataset(out["const"]) as a, netCDF4.Dataset(out["unif"]) as b:
        for v in ("shear_strike", "slip_rate", "state_variable"):
            assert (a[v][:] == b[v][:]).all(), f"{v} differs between a constant mat_het field and the uniform model"


@pytest.mark.e2e_fast
def test_newton_iteration_cap_aborts_with_node_residual_and_step():
    """A Newton-Raphson solve that reaches its iteration cap (src/faulting.f90,
    ivmax) stops the run (v1.24.12, MPI_Abort code 509) and names the node, the
    residual, the time step, the predictor/corrector pass and the fault index.
    Before, it printed a WARNING and carried on with the unconverged slip rate
    (owner decision, board row 1, D4 (i)).

    Planted case: test.stepover.qdc.con.1000 with the rate-and-state parameter
    a (on_fault_vars column 9) set to 0.0008 at the velocity-weakening nodes.
    Below about 8.5e-4 the asinh prefactor overflows to Inf there, so the
    residual is NaN at step 1 and the loop can never meet the 1e-10 exit test,
    with or without the v1.24.16 safeguard. The cap abort is therefore
    exercised through the NaN route; the finite-residual stall is covered by
    test_newton_safeguard_converges_where_halving_failed. The run must exit
    with status 253 (code 509 mod 256) and the message at step 1, pass 0,
    fault index 1, node (-38500, -16000), residual NaN, and must not print the
    old warning.
    """
    compset = "test.stepover.qdc.con.1000"
    workdir = os.path.join(WORK_ROOT, "e2e.newton_cap")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write("m = par.on_fault_vars[..., 9] < 0.01\n"
                "par.on_fault_vars[..., 9][m] = 0.0008\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True,
                       text=True, timeout=900)
    out = r.stdout + r.stderr
    assert r.returncode != 0, "a Newton solve at its iteration cap did not stop the run"
    # MPI_Abort(509): the OS keeps 8 bits of an exit status, so run.sh
    # (exit $status) and the launcher hand the harness 509 % 256 = 253.
    assert r.returncode == 509 % 256, f"expected exit 253 (MPI_Abort 509 mod 256), got {r.returncode}"
    assert "NEWTON-RAPHSON DID NOT CONVERGE" in out, out[-3000:]
    assert "iteration cap reached, ivmax =" in out, "message lacks the cap"
    assert re.search(r"time step index\s*=\s*1\b", out), "message lacks the time step"
    assert re.search(r"itag\s*=\s*0\b", out), "message lacks the predictor pass 0"
    assert re.search(r"fault index ift\s*=\s*1\b", out), "message lacks fault index 1"
    assert re.search(r"node \(x,z\) location\s*=\s*-38500\.0*\s+-16000\.0*", out), "message lacks the node"
    assert re.search(r"residual \(MPa\)\s*=\s*NaN\b", out), "residual is not the planted NaN"
    assert "WARNING, Newton-Raphson reaches" not in out, "old warn-and-proceed text is back"


@pytest.mark.e2e_fast
def test_newton_safeguard_converges_where_halving_failed():
    """v1.24.16 repaired the Newton safeguard in src/faulting.f90: after
    ivmax/2 iterations a step that leaves the bracket (vtmp <= 0) is replaced
    by the log-space Newton step, which decreases monotonically to the root.
    The first ivmax/2 iterations keep the old halving bit for bit.

    Planted case: test.stepover.qdc.con.1000 with par.xi = 0.2 and
    par.xi_gamma = pi/4. On v1.24.15 it aborts at the Newton iteration cap
    (exit 253, "NEWTON-RAPHSON DID NOT CONVERGE" printed at
    src/faulting.f90:~327) at node (-13500, -11000), fault index 619. On
    v1.24.16 that node's Newton solve converges.

    The test passes iff the run does NOT abort at the Newton cap (exit is not
    253 and the string "NEWTON-RAPHSON DID NOT CONVERGE" is absent from the
    output) AND it ends with exit 0, or with exit 252 (508 mod 256) plus the
    "EFFECTIVE NORMAL STRESS IS NO LONGER COMPRESSIVE" banner. Anything else
    fails. On v1.24.16 this case later aborts at fault index 783, node
    (-5500, -15000), with that 508 abort: a separate, physical abort of this
    planted case, accepted here. Accepting it means the cap node converged; it
    does not prove the run completes.
    """
    import math
    compset = "test.stepover.qdc.con.1000"
    workdir = os.path.join(WORK_ROOT, "e2e.newton_safeguard")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(f"par.xi = 0.2\npar.xi_gamma = {math.pi / 4!r}\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True,
                       text=True, timeout=900)
    out = r.stdout + r.stderr
    assert r.returncode != 509 % 256, f"Newton iteration cap abort (exit 253)\n{out[-3000:]}"
    assert "NEWTON-RAPHSON DID NOT CONVERGE" not in out, out[-3000:]
    if r.returncode != 0:
        assert r.returncode == 508 % 256, f"run.sh exit {r.returncode}\n{out[-3000:]}"
        assert "EFFECTIVE NORMAL STRESS IS NO LONGER COMPRESSIVE" in out, out[-3000:]


@pytest.mark.e2e_fast
def test_xi_gamma_per_node_step_runs_and_matches_eq15():
    """par.xi_gamma (v1.23.0) runs the per-node time-step factor of Lapusta et
    al. (2000), eq. 15, in src/faulting.f90 -- the real Fortran path, not a
    source-string pin (PR #72 audit, MAJOR).

    test.bp5.qdc.2000 with the cap par.xi raised to 0.5 (its own 0.015 sits
    below every node's eq. 15 value, so the cap would mask the feature) is run
    for 3 steps with xi_gamma = 0 and with xi_gamma = pi/4 from the same state.
    Step 2 is the first step past the base dt: the constant run takes
    dt = 0.5 L/V, the per-node run dt = xi_node L/V at the governing node, so
    their ratio must equal min over velocity-weakening nodes of
    eq. 15 / 0.5 (here 0.18-0.20), up to EQquasi's rounding of dt down to a
    multiple of the base step. A per-node path that is off gives ratio 1.

    Then xi_gamma = 1e-4 makes every velocity-weakening cell larger than h*:
    the run must stop with code 13 and its message, within the timeout, i.e.
    through MPI_Abort rather than a rank-local stop that leaves the others hung.
    """
    import math
    import sys
    import numpy as np
    from defaultParameters import lapusta_xi
    compset, cap, gamma = "test.bp5.qdc.2000", 0.5, math.pi / 4

    def run(name, extra, timeout=900):
        workdir = os.path.join(WORK_ROOT, f"e2e.xi_gamma_{name}")
        e = C.env()
        shutil.rmtree(workdir, ignore_errors=True)
        subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                       cwd=str(ROOT), env=e, check=True, capture_output=True)
        with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
            f.write(f"par.nstep = 3\npar.xi = {cap}\n" + extra)
        subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
        r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True,
                           text=True, timeout=timeout)
        return workdir, r

    w_off, r_off = run("off", "")
    w_on, r_on = run("on", f"par.xi_gamma = {gamma!r}\n")
    for w, r in ((w_off, r_off), (w_on, r_on)):
        assert r.returncode == 0, f"{w}: run.sh exit {r.returncode}\n{r.stdout[-3000:]}"
    assert "per-node xi" in r_on.stdout and "per-node xi" not in r_off.stdout

    t = {k: np.loadtxt(os.path.join(w, "result", "cycle0", "global.dat"), usecols=(0,))
         for k, w in (("off", w_off), ("on", w_on))}
    dt = {k: np.diff(v) for k, v in t.items()}
    base = min(dt["off"].min(), dt["on"].min())
    assert dt["off"][0] > 2 * base, "step 2 of the constant run is still at the base dt"
    ratio = dt["on"][0] / dt["off"][0]

    # eq. 15 at every velocity-weakening node of this compset (uniform mu, sigma, b).
    sys.path.insert(0, w_on)
    from user_defined_params import par  # the case's own parameters
    sys.path.remove(w_on)
    v = par.on_fault_vars[0]
    mu = par.rou * par.vs ** 2
    xs = [lapusta_xi(gamma * mu / par.dx * L, a * abs(s), b * abs(s), cap)
          for a, b, L, s in zip(v[..., 9].ravel(), v[..., 10].ravel(), v[..., 11].ravel(), v[..., 7].ravel())
          if a < b]
    tol = 2 * base / dt["off"][0]
    assert min(xs) / cap - tol <= ratio <= max(xs) / cap + tol, (
        f"per-node/constant step ratio {ratio:.4f} outside eq. 15 range "
        f"[{min(xs) / cap:.4f}, {max(xs) / cap:.4f}] +- {tol:.4f}")

    w_bad, r_bad = run("abort", "par.xi_gamma = 1e-4\n", timeout=600)
    assert r_bad.returncode != 0, "xi_gamma = 1e-4 (cells larger than h*) did not fail"
    assert "lapusta_xi: no stable step" in r_bad.stdout + r_bad.stderr


@pytest.mark.e2e_fast
def test_dt_cfl_factor_halves_base_step():
    """par.dt_cfl_factor = 0.25 halves the base step against the default 0.5.

    test.bp5.qdc.2000, 101 steps, 2 ranks: the smallest time-step in
    global.dat is the base dt; it must halve (the real Fortran path in
    read_input.f90, not a source pin)."""
    import numpy as np

    def run(name, extra):
        workdir = os.path.join(WORK_ROOT, f"e2e.dtcfl_{name}")
        e = C.env()
        shutil.rmtree(workdir, ignore_errors=True)
        subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, "test.bp5.qdc.2000"],
                       cwd=str(ROOT), env=e, check=True, capture_output=True)
        with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
            f.write("par.nstep = 101\n" + extra)
        subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
        r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True,
                           text=True, timeout=900)
        assert r.returncode == 0, f"{name}: run.sh exit {r.returncode}\n{r.stdout[-3000:]}"
        t = np.loadtxt(os.path.join(workdir, "result", "cycle0", "global.dat"), usecols=(0,))
        info = json.load(open(os.path.join(workdir, "result", "cycle0", "runInfo.json")))
        return np.diff(t).min(), info["dt_cfl_factor"]

    (base, f_base), (half, f_half) = run("default", ""), run("quarter", "par.dt_cfl_factor = 0.25\n")
    assert f_base == 0.5 and f_half == 0.25, f"runInfo dt_cfl_factor {f_base!r}, {f_half!r}"
    assert abs(half / base - 0.5) < 1e-6, f"base step {base!r} -> {half!r}, ratio {half / base:.6f}"


def _binary_has_petsc():
    exe = C.installed_binary()
    if exe is None:
        pytest.fail("no built bin/eqquasi-<version>: build it (rule 3a); "
                    "a missing binary is a failure, not a skip")
    r = subprocess.run(["ldd", str(exe)], capture_output=True, text=True)
    return "libpetsc" in r.stdout


# Text outputs. A station file (fltst_, srfst_) is written by the rank that
# owns the station; cplot_, p1output and p2output by every rank, each its own
# fault nodes' lines; the rest by rank 0 from scalars every rank holds.
# compare_series takes each column's tolerance from its printed precision:
# the 7-digit columns (E15.7: srfst_ always; fltst_ and global.dat in the
# bp 8 layout) are compared at about 2e-6, not at DD_RTOL, which applies to
# the columns printed in full double precision (cplot_, p1/p2output,
# peak_sliprate_per_fault, and fltst_ and global.dat otherwise).
DD_TEXT_OUTPUTS = ("fltst_", "srfst_", "cplot_", "p1output", "p2output", "global",
                   "peak_sliprate_per_fault")
# bp 8, the section 4.3 line files (slip_2_, slip_3_, shear_stress_2_,
# shear_stress_3_ and pore_pressure_, each along strike and along depth):
# every rank records the line nodes it owns, rank 0 writes the sum.
DD_BP8_LINES = ("slip_", "shear_stress_", "pore_pressure_")
# The kinds of text output solver 2 writes for each compset of
# test_distributed_loop_matches_petsc_loop, listed from its 31-step run. A
# kind listed here that solver 2 did not write fails the test: a comparison
# over no files passes whatever solver 3 does (rule 2).
DD_EXPECTED_KINDS = {
    "test.bp5.qdc.2000": ("fltst_", "srfst_", "cplot_", "p1output", "p2output", "global", "peak_sliprate_per_fault"),
    "test.bp1002.qdc.zone.2500": ("fltst_", "srfst_", "cplot_", "p1output", "p2output", "global", "peak_sliprate_per_fault"),
    "test.bp7.qdc.a.10": ("fltst_", "srfst_", "cplot_", "p1output", "p2output", "global", "peak_sliprate_per_fault"),
    "test.bp8.qdc.gs.10": ("fltst_", "srfst_", "cplot_", "global", "peak_sliprate_per_fault", "slip_", "shear_stress_", "pore_pressure_"),
}
# The whole-mesh numbering solver 3 computes in closed form, each rank sending
# its own part: integers and grid coordinates, so equal arrays and no tolerance.
DD_MESH_FILES = ("eqquasi.mesh.coor.nc", "eqquasi.mesh.ien.nc", "eqquasi.mesh.nsmp.nc")
# disp.*.nc and fault.*.nc are stored as float64 (the solver's dp) since
# 1.24.8 and are compared at DD_RTOL like the text columns (they were float32,
# compared at 1e-6, before). A node written under another node's number moves
# the field far past it.
# The double-precision columns. Measured 2026-11-13 over 101 steps at 1, 4
# and 8 ranks: worst 1.6e-13 of a column's scale. 1e-10 leaves room for a
# different MUMPS ordering.
DD_RTOL = 1e-10
# Round-off floors of the fltst_ out-of-plane columns (owner decision, board
# row 1, 2026-11-18/19), in the un-logged units of each column: slip_3 in m,
# slip_rate_3 in m/s (the file holds its log10), shear_stress_3 in MPa. An
# entry whose two values differ by no more than the floor passes, and so does
# a log10 entry whose un-logged values both sit under it. The floors apply to
# every fltst_ comparison, the gold comparison included; no srfst_ floor, and
# no other full-cycle comparison rule (srfst_, global.dat, tolerances) changed.
# The constants live in cases.py, where compare_series applies them.
DD_STATION_FLOORS = C.STATION_FLOORS
# The largest rank's share of the whole mesh's nodes at 4 ranks. A block is a
# quarter of the cells plus one ghost line per cut direction; a rank that
# held the whole mesh would be 1.
# Measured 2026-11-13 at 4 ranks: 0.267 and 0.264 of the nodes, 0.25 of the
# elements.
DD_MAX_NODE_SHARE = 0.35


def _assert_distributed_mesh(stdout, nranks):
    """The run summary of par.solver = 3 must show the distributed loop on
    `nranks` ranks, one block each, and no rank holding the whole mesh."""
    def ints(label):
        m = re.search(re.escape(label) + r"\s*=\s*((?:\d+\s+)+)", stdout)
        assert m, f"solver 3 did not print '{label}': not the distributed loop\n{stdout[-2000:]}"
        return [int(v) for v in m.group(1).split()]

    assert ints("= MPI ranks") == [nranks]
    blocks = ints("= Blocks (x, y, z)")
    assert len(blocks) == 3 and blocks[0] * blocks[1] * blocks[2] == nranks, \
        f"blocks {blocks} do not make {nranks} ranks"
    largest, whole = ints("= Nodes on the largest rank, in the mesh")
    assert largest <= DD_MAX_NODE_SHARE * whole, \
        f"a rank holds {largest} of the mesh's {whole} nodes: the mesh is not distributed"
    largest_el, whole_el = ints("= Elements on the largest rank, in the mesh")
    assert largest_el <= DD_MAX_NODE_SHARE * whole_el, \
        f"a rank holds {largest_el} of the mesh's {whole_el} elements"
    return blocks


def _dd_profile_series(gpath, rpath):
    """compare_series for p1output and p2output (time, slip_s, slip_d, tstk,
    tdip; no header, so compare_series scales each column by its own largest
    value). On a fault where the dip traction vanishes by symmetry (bp 7) that
    column is round-off of either solver, about 2e-9 Pa beside 1.6e7 Pa of
    strike traction, and its own maximum is no scale: tdip is judged against
    the vector it is a component of, the larger of its own and tstk's maximum.
    The other columns keep their own scale; every column keeps DD_RTOL."""
    import numpy as np
    g, r = C.read_any(gpath), C.read_any(rpath)
    if g.shape != r.shape:
        return False, f"shape {r.shape} vs reference {g.shape}"
    g, r = np.atleast_2d(np.array(g, float)), np.atleast_2d(np.array(r, float))
    if g.shape[1] != 5:
        return False, f"{g.shape[1]} columns, not time, slip_s, slip_d, tstk, tdip"
    # A non-finite reference entry makes its column's scale, hence its
    # tolerance, infinite: the column would pass whatever the run holds (rule 2).
    if not np.isfinite(g).all():
        i, j = (int(k[0]) for k in np.nonzero(~np.isfinite(g)))
        return False, (f"{os.path.basename(gpath)}: reference column {j+1} holds {g[i, j]} at row {i}; "
                       f"a non-finite reference disables the column's check")
    scale = np.abs(g).max(axis=0)
    scale[4] = max(scale[4], scale[3])
    ok, nbad, idx, worst = C.compare_arrays(g, r, DD_RTOL, DD_RTOL, scale=scale)
    if not ok:
        i, j = idx
        return False, (f"{nbad} of {g.size} entries outside rtol={DD_RTOL:g}; worst at row {i}, "
                       f"column {j+1}: {r[i, j]:.8g} vs {g[i, j]:.8g}")
    return True, f"{g.shape[0]} rows x {g.shape[1]} cols, worst diff = {worst:.1e} of the column scales"


def _dd_station_series(gpath, rpath):
    """compare_series for fltst_ (no header, so compare_series scales each
    column by its own largest value). A dip component that vanishes by
    symmetry (bp 8 at the well node, bp 7) is round-off of either solver and
    its own maximum is no scale: an entry of a dip column also passes when it
    differs by no more than DD_RTOL of the vector it is a component of, the
    largest magnitude among that vector's columns in the same file (slip:
    strike, dip; slip rate: strike or magnitude, dip, compared in m/s where
    the file holds log10; traction: strike, dip, and normal where the file
    holds it). Every other column, and a dip entry above that floor, is
    judged as compare_series judges it: its own scale and its printed
    precision (2e-6 for the 7-digit columns, DD_RTOL otherwise)."""
    import numpy as np
    g, r = C.read_any(gpath), C.read_any(rpath)
    if g.shape != r.shape:
        return False, f"shape {r.shape} vs reference {g.shape}"
    g, r = np.atleast_2d(np.array(g, float)), np.atleast_2d(np.array(r, float))
    # Columns (0-based) by column count, src/library_output.f90: the dip
    # column, the columns of its vector, whether they hold log10.
    layouts = {
        # t, slip_2, slip_3, log10 slip_rate_2, log10 slip_rate_3,
        # shear_stress_2, shear_stress_3, pore pressure, Darcy 2, 3, log10 state
        11: ((2, (1, 2), False, "slip_3"), (4, (3, 4), True, "slip_rate_3"),
             (6, (5, 6), False, "shear_stress_3")),
        # t, slip_s, slip_d, slip rate magnitude, slip rate along dip, tstk,
        # tdip, effective normal stress, log10 state
        9: ((2, (1, 2), False, "slip_3"), (4, (3, 4), False, "slip_rate_3"),
            (6, (5, 6, 7), False, "shear_stress_3")),
    }
    ncols = g.shape[1]
    if ncols not in layouts:
        return False, f"{ncols} columns: not a station layout this comparison knows"
    # A non-finite reference entry makes its column's scale, hence its
    # tolerance, infinite: the column would pass whatever the run holds. No
    # committed reference holds an inf or nan and no case documents one
    # (rg over data/), so there is no both-inf exemption (rule 2).
    if not np.isfinite(g).all():
        i, j = (int(k[0]) for k in np.nonzero(~np.isfinite(g)))
        return False, (f"{os.path.basename(gpath)}: reference column {j+1} holds {g[i, j]} at row {i}; "
                       f"a non-finite reference disables the column's check")
    col_rtol = C.column_printed_rtol(gpath, ncols, DD_RTOL)
    with np.errstate(invalid="ignore", over="ignore"):
        diff = np.abs(r - g)
        own = C._scaled_tol(g, col_rtol, DD_RTOL, np.abs(g).max(axis=0))
        bad = ~(diff <= own)
        for j, vec, log10, name in layouts[ncols]:
            lin = (lambda a: 10.0 ** a) if log10 else (lambda a: a)
            vscale = max(np.abs(lin(g[:, c])).max() for c in vec)
            # ATOL_MACHINE_NOISE (1e-18) is added here, in linear units, to the
            # dip column j only: on the log10 slip-rate column it is 1e-18 m/s,
            # the MPI-reduction noise of a rate that is zero by symmetry (cases.
            # _scaled_tol), nine orders above +-1e-27 and nine below creep.
            # The strike column never enters this `&=`; `own` judges it, in
            # log10 units, where 1e-18 is inert (test_dd_station_series_noise_
            # floor_applies_to_dip_rate_column_only).
            tol = max(DD_RTOL * vscale + C.ATOL_MACHINE_NOISE, DD_STATION_FLOORS[name])
            # No floor on a non-finite raw entry (cases.station_floor_exempt):
            # 10**-inf is 0, which would read a -inf rate as a zero rate.
            finite = np.isfinite(g[:, j]) & np.isfinite(r[:, j])
            bad[:, j] &= ~(finite & (np.abs(lin(r[:, j]) - lin(g[:, j])) <= tol))
        ratio = np.where(bad, diff / np.maximum(own, 1e-300), 0.0)
    if bad.any():
        i, j = np.unravel_index(int(np.argmax(np.nan_to_num(ratio, nan=np.inf))), g.shape)
        cols = sorted({int(c) + 1 for c in np.nonzero(bad)[1]})
        return False, (f"{int(bad.sum())} of {g.size} entries outside rtol={col_rtol[j]:g}, "
                       f"in columns {cols}; worst at row {i}, column {j+1}: "
                       f"{r[i, j]:.8g} vs {g[i, j]:.8g}")
    return True, f"{g.shape[0]} rows x {ncols} cols"


def _dd_differences(s2, s3, expected, who):
    """Every way the cycle directory `s3` of the run named `who` (e.g. "solver 3")
    differs from solver 2's `s2`,
    one line each: the text series, the mesh files and the disp and fault
    snapshots.
    A kind of output in `expected` that solver 2 did not write is itself a
    line (rule 2), and so is a file of a compared kind that only `who`
    wrote."""
    import numpy as np
    netCDF4 = pytest.importorskip("netCDF4")
    bad = []

    def pair(f):
        if not os.path.exists(os.path.join(s3, f)):
            bad.append(f"{f}: not written by {who}")
            return None
        return os.path.join(s2, f), os.path.join(s3, f)

    text_kinds = DD_TEXT_OUTPUTS + DD_BP8_LINES
    unknown = [p for p in expected if p not in text_kinds]
    assert not unknown, f"expected kinds {unknown} are not compared kinds {text_kinds}"
    for p in text_kinds:
        files = C.station_files(s2, p)
        if not files and p in expected:
            bad.append(f"{p}*: solver 2 wrote none, nothing to compare")
        if files and p not in expected:
            bad.append(f"{p}*: solver 2 wrote {len(files)}, not a kind expected of this compset")
        for f in files:
            ab = pair(f)
            if ab:
                if p in ("p1output", "p2output"):
                    ok, msg = _dd_profile_series(*ab)
                elif p == "fltst_":
                    ok, msg = _dd_station_series(*ab)
                else:
                    ok, msg = C.compare_series(*ab, rtol=DD_RTOL, floor_rtol=DD_RTOL)
                if not ok:
                    bad.append(f"{f}: {msg}")
        for f in C.station_files(s3, p):
            if f not in files:
                bad.append(f"{f}: written by {who} only")

    for f in DD_MESH_FILES:
        if not os.path.exists(os.path.join(s2, f)):
            bad.append(f"{f}: not written by solver 2, nothing to compare")
            continue
        ab = pair(f)
        if not ab:
            continue
        with netCDF4.Dataset(ab[0]) as a, netCDF4.Dataset(ab[1]) as b:
            if set(a.variables) != set(b.variables):
                bad.append(f"{f}: variables {sorted(b.variables)} vs {sorted(a.variables)}")
                continue
            for v in a.variables:
                x, y = np.asarray(a[v][:]), np.asarray(b[v][:])
                if x.shape != y.shape:
                    bad.append(f"{f}: {v} has shape {y.shape} vs {x.shape}")
                elif not np.array_equal(x, y):
                    bad.append(f"{f}: {v} differs in {int((x != y).sum())} of {x.size} entries")

    for kind in ("disp.", "fault."):
        snaps = sorted(f for f in os.listdir(s2) if f.startswith(kind) and f.endswith(".nc"))
        if not snaps:
            bad.append(f"{kind}*.nc: solver 2 wrote none, nothing to compare")
        for f in sorted(os.listdir(s3)):
            if f.startswith(kind) and f.endswith(".nc") and f not in snaps:
                bad.append(f"{f}: written by {who} only")
        for f in snaps:
            ab = pair(f)
            if ab:
                ok, msg = C.compare_netcdf(*ab, rtol=DD_RTOL, floor_rtol=DD_RTOL)
                if not ok:
                    bad.append(f"{f}: {msg}")
    return bad


@pytest.mark.e2e_fast
@pytest.mark.parametrize("compset", sorted(DD_EXPECTED_KINDS))
def test_distributed_loop_matches_petsc_loop(compset):
    """par.solver = 3 (each rank owns a block of the mesh, src/
    solveTimeLoopPETScDD.f90) solves the same system with the same MUMPS
    Cholesky as par.solver = 2, so the two must agree to round-off. Run at 4
    ranks -- blocks (2, 2, 1), which cut every fault along strike and put the
    block boundary on the fault plane -- against solver 2 at the compset's own
    rank count, 31 steps each. The two-fault compset is here for rule 12, bp 7
    for a fault whose dip components vanish by symmetry, bp 8 for the pore
    pressure every rank advances on its own fault nodes.
    Compared (_dd_differences): the text series, the mesh files in whole-mesh
    numbering, and the disp and fault snapshots -- every file solver 3 writes
    rank by rank.

    Not in e2e_ci: CI builds -m ubuntu, which has no PETSc.
    """
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2, 3 unavailable)")
    cyc, out = _dd_run_pair(compset, compset, "par.solver = 2\npar.nstep = 31\n",
                            "par.solver = 3\npar.nstep = 31\npar.HPC_ncpu = 4\n")
    _assert_distributed_mesh(out, nranks=4)
    bad = _dd_differences(cyc["s2"], cyc["s3"], DD_EXPECTED_KINDS[compset], "solver 3")
    assert not bad, "solver 3 differs from solver 2:\n" + "\n".join(bad)


def _dd_run_one(name, tag, extra):
    """One workflow run of `tag` = (compset, tag) with the parameter lines
    `extra` appended, in scratch/e2e.dd_<name>.<tag>; returns its cycle
    directory and stdout."""
    compset, tag = tag
    workdir = os.path.join(WORK_ROOT, f"e2e.dd_{name}.{tag}")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(extra)
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True,
                   capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e,
                       capture_output=True, text=True)
    assert r.returncode == 0, f"{name}: run.sh exit {r.returncode}\n{r.stdout[-3000:]}"
    return os.path.join(workdir, "result", "cycle0"), r.stdout


def _dd_run_pair(compset, tag, s2, other, second="s3"):
    """Run `compset` twice through the workflow, with the parameter lines `s2`
    and `other` appended, in scratch/e2e.dd_s2.<tag> and
    scratch/e2e.dd_<second>.<tag> (second = "s3" for solver 3, "s4" for solver 4).
    Returns the two cycle directories, keyed "s2" and `second`, and the second
    run's stdout."""
    cyc, out = {}, {}
    for name, extra in {"s2": s2, second: other}.items():
        cyc[name], out[name] = _dd_run_one(name, (compset, tag), extra)
    return cyc, out[second]


# Layouts the 4-rank test above does not reach (its blocks are (2, 2, 1)):
# id -> compset, ranks of the solver 3 run, parameter lines for both runs.
# MPI_Dims_create gives (2, 2, 2) at 8 ranks and (3, 2, 2) at 12, the 3 in
# the direction with the most cells. Solver 2 runs at 4 ranks: its result
# does not depend on the rank count, and the host is shared (rule 15).
DD_LAYOUT_CASES = {
    "bp1002.12": ("test.bp1002.qdc.zone.2500", 12, ""),
    "bp7.8": ("test.bp7.qdc.a.10", 8, ""),
    "bp8.gs.8": ("test.bp8.qdc.gs.10", 8, ""),
    # The Peaceman well of BP8-QD-PW on the GS test mesh, with Table 1's Q0
    # for PW. The well node (0, 0) is the grid point where the four in-plane
    # blocks meet.
    "bp8.pw.8": ("test.bp8.qdc.gs.10", 8, "par.fluid_src = 2\npar.fluid_q0 = 0.0015\n"),
}


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(DD_LAYOUT_CASES))
def test_distributed_loop_matches_petsc_loop_z_and_corner_blocks(case):
    """test_distributed_loop_matches_petsc_loop on the layouts it leaves out
    (PR #83 audit): more than one block along z, so the halo exchange crosses
    z; more than one block along x and along z, so four blocks meet at a line
    through the fault plane (y is its normal) and a fault node there has
    diagonal neighbours on another rank; bp 8 with its section 4.3 depth line
    (z from -400 to 400 m at x = 0), which a z boundary at z = 0 would split
    between ranks (expected from the geometry only: the code does not print
    which ranks record its slots and nothing here asserts it); and the
    fluid_src = 2 well.
    Same comparison and tolerances as the 4-rank test. The layout is read
    from the run summary: a run that fell back to one block in z fails.
    """
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2, 3 unavailable)")
    compset, nranks, extra = DD_LAYOUT_CASES[case]
    cyc, out = _dd_run_pair(compset, case,
                            "par.solver = 2\npar.nstep = 31\npar.HPC_ncpu = 4\n" + extra,
                            f"par.solver = 3\npar.nstep = 31\npar.HPC_ncpu = {nranks}\n" + extra)
    blocks = _assert_distributed_mesh(out, nranks=nranks)
    print(f"\n{case}: {nranks} ranks, blocks (x, y, z) = {tuple(blocks)}")
    assert blocks[2] > 1, f"blocks {blocks}: one block along z, no z halo exchange"
    assert blocks[0] > 1, f"blocks {blocks}: one block along x, no in-plane block corner"
    if "fluid_src = 2" in extra:
        assert "well index" in out, "fluid_src = 2 did not report its well index: not the well path"
    bad = _dd_differences(cyc["s2"], cyc["s3"], DD_EXPECTED_KINDS[compset], "solver 3")
    assert not bad, "solver 3 differs from solver 2:\n" + "\n".join(bad)


# Board 22g: the one iterative chain solver 2's whitelist admits
# (src/solveTimeLoopPETSc.f90, isCG .and. isGAMG .and. kspRtol <= 1e-12).
S2_GAMG_OPTIONS = "-ksp_type cg -pc_type gamg -ksp_rtol 1e-12"  # test_solver2_cg_gamg_matches_solver2_direct_cholesky
# Measured 2026-12-17 at 1 rank, load 48: CG+GAMG 6.1 s/step, direct 1.2 s/step
# plus 12 s factorization; 11 steps took 106 s for the pair. Fewer steps do not
# work: at 8 solver 2 writes no p1output/p2output, which DD_EXPECTED_KINDS requires.
# Wall budget 333 s for the pair (3x the 111 s worst measured, load 49): the
# board's 2 min was a target with no margin, and the CG+GAMG leg scales with
# host load. No timeout enforces it (_dd_run_one has none); e2e_fast only.
S2_GAMG_NSTEP = 11


def _summary_value(workdir, label):
    log = open(os.path.join(workdir, "log", "cycle0.log")).read()
    m = re.search(re.escape(label) + r"\s*=\s*([-+0-9.EeDd]+)", log)
    assert m, f"{workdir}: no '{label}' line in log/cycle0.log"
    return float(m.group(1).replace("D", "E").replace("d", "e"))


@pytest.mark.e2e_fast
def test_solver2_cg_gamg_matches_solver2_direct_cholesky(monkeypatch):
    """par.solver = 2 with PETSC_OPTIONS '-ksp_type cg -pc_type gamg -ksp_rtol
    1e-12' against par.solver = 2 with its default MUMPS Cholesky, both at 1
    rank on test.bp5.qdc.2000 for S2_GAMG_NSTEP steps. Same comparator and
    tolerances as the distributed-loop test (_dd_differences, DD_RTOL), its
    failure lines naming the CG+GAMG run as such. The CG+GAMG run must report its rtol
    and more than one KSP iteration per solve, so a run that ignored the
    options (a direct solve against a direct solve) fails instead of passing.

    Not in e2e_ci: CI builds -m ubuntu, which has no PETSc.
    """
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2 unavailable)")
    compset = "test.bp5.qdc.2000"
    params = f"par.solver = 2\npar.nstep = {S2_GAMG_NSTEP}\npar.HPC_ncpu = 1\n"
    cyc = {}
    monkeypatch.delenv("PETSC_OPTIONS", raising=False)
    cyc["s2"], _ = _dd_run_one("s2", (compset, "gamg.direct"), params)
    monkeypatch.setenv("PETSC_OPTIONS", S2_GAMG_OPTIONS)
    cyc["gamg"], _ = _dd_run_one("s2", (compset, "gamg.cg"), params)
    gamg_dir = os.path.dirname(os.path.dirname(cyc["gamg"]))
    rtol = _summary_value(gamg_dir, "KSP rtol")
    its = _summary_value(gamg_dir, "Avg KSP iterations/solve")
    assert rtol == 1e-12 and its > 1.0, \
        f"CG+GAMG run reports KSP rtol {rtol:g}, {its:g} iterations/solve: the options did not take effect"
    bad = _dd_differences(cyc["s2"], cyc["gamg"], DD_EXPECTED_KINDS[compset], "solver 2 CG+GAMG")
    assert not bad, "solver 2 CG+GAMG differs from solver 2 direct Cholesky:\n" + "\n".join(bad)


DD_KILL_GRACE = 30   # s a SIGKILLed process group has to close its stdout


def _kill_group_and_collect(p, grace):
    """SIGKILL p's process group and return what it printed. A member that left
    the group (its own session) keeps the pipe open and communicate() would
    block forever: past `grace` seconds that is a failure naming the pid."""
    import signal
    os.killpg(p.pid, signal.SIGKILL)
    try:
        out, _ = p.communicate(timeout=grace)
    except subprocess.TimeoutExpired:
        pytest.fail(f"process group {p.pid} still holds the output pipe {grace} s after SIGKILL: "
                    f"a member left the group and is still running")
    return out


@pytest.mark.e2e_fast
def test_distributed_abort_on_one_rank_stops_every_rank():
    """check_effective_normal (src/faulting.f90) is reached only by the rank
    that owns the unclamped fault node. Under par.solver = 3 a bare `stop`
    there would leave the other ranks blocked in the next collective; it
    calls MPI_ABORT instead. test.bp8.qdc.gs.10 at 8 ranks (the run summary
    with the block layout is printed at the end of a run, so an aborted run
    has none and the layout is not asserted here), with Q0 raised from 0.003 to 1 m^3/s: the pore pressure at the injection
    node passes the 25 MPa of initial effective normal stress in the first
    steps. The whole mpirun must then exit nonzero within the timeout, with
    the routine's own message and MPI_ABORT's error code 508 in the output.
    A run that ends cleanly, ends with another message or code, or hangs
    fails.
    """
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 3 unavailable)")
    compset, nranks = "test.bp8.qdc.gs.10", 8
    workdir = os.path.join(WORK_ROOT, "e2e.dd_abort")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(f"par.solver = 3\npar.HPC_ncpu = {nranks}\npar.fluid_q0 = 1.0\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    # Its own process group: on a hang, every rank is killed with the launcher.
    p = subprocess.Popen(["bash", "run.sh"], cwd=workdir, env=e, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        out, _ = p.communicate(timeout=600)
    except subprocess.TimeoutExpired:
        out = _kill_group_and_collect(p, DD_KILL_GRACE)
        pytest.fail(f"par.solver = 3 did not stop within 600 s: a rank-local abort hangs the job\n{out[-3000:]}")
    # run.sh echoes only the tail of a failed cycle's log; the summary and
    # the message are in the log itself.
    with open(os.path.join(workdir, "log", "cycle0.log")) as f:
        out += f.read()
    banners = out.count("EFFECTIVE NORMAL STRESS IS NO LONGER COMPRESSIVE")
    print(f"\nabort: exit {p.returncode}, the message appears {banners} time(s) in run.sh output plus log")
    assert banners >= 1, f"check_effective_normal was not reached (exit {p.returncode}):\n{out[-3000:]}"
    assert p.returncode != 0, "the run printed the abort message and still exited 0"
    assert "MPI_ABORT" in out and re.search(r"[Ee]rrorcode:?\s*508\b", out), \
        f"no MPI_ABORT with error code 508 in the output (exit {p.returncode}):\n{out[-3000:]}"


# --- par.solver = 4, slip to traction: each solver-3 case above, forced to 4 ---
# Steps 2..30 of the 31-step runs are the operator's matrix-vector product alone;
# step 1 (a disp snapshot) and step 31 (the stop step) also solve in full.
S2T_NSTEP = 31
# The operator against the solve inside the run (src/solveTimeLoopPETScDD.f90,
# ddS2tStations prints it on every full-solve step). The bound is the solver's own:
# 1e-8 of each field's largest value, floored at 1e-14 of the operator's largest
# entry (maxabs_S for the traction, maxabs_Su for the displacement, both printed
# on the check line). The floor is the owner's (2026-11-19, "go").
S2T_CHECK_RTOL = 1e-8
S2T_CHECK_FLOOR = 1e-14
S2T_CHECK_RE = (r"EQ_S2T check step maxdiff_traction maxabs_traction maxdiff_u maxabs_u maxabs_S maxabs_Su\s+"
                r"(\d+)" + r"\s+(\S+)" * 6)


def _s2t_violations(rows):
    """The check rows (step, then six floats) that exceed the solver's bound.
    This is a Python copy of the bound the solver applies (src/solveTimeLoopPETScDD.f90,
    max(S2T_CHECK_RTOL*field_max, S2T_CHECK_FLOOR*operator_max)). The Fortran
    abort on a wrong operator is tested by test_slip_to_traction_planted_operator_row_aborts."""
    bad = []
    for r in rows:
        dt_, at_, du, au, st, su = (float(v) for v in r[1:])
        bt = max(S2T_CHECK_RTOL * at_, S2T_CHECK_FLOOR * st)
        bu = max(S2T_CHECK_RTOL * au, S2T_CHECK_FLOOR * su)
        if not (dt_ <= bt and du <= bu):
            bad.append(f"step {r[0]}: operator vs solve, traction {dt_:g} (bound {bt:g}), "
                       f"displacement {du:g} (bound {bu:g})")
    return bad


def _assert_s2t_ran(cyc, nstep):  # nstep: the run's last step
    """The run of `cyc` (a cycle directory) built the operator, and its
    full-solve steps hold the first and the last step, each with the operator's
    traction and station displacement within S2T_CHECK_RTOL of the solve's.
    A run that stayed on the solve (no EQ_S2T lines) fails (rule 2)."""
    log_path = os.path.join(os.path.dirname(os.path.dirname(cyc)), "log", "cycle0.log")
    with open(log_path) as f:
        log = f.read()
    assert re.search(r"EQ_S2T built sec ncol nbat\s+\S+\s+\d+\s+\d+", log), \
        f"solver 4 did not print its operator build line: the slip-to-traction path did not run\n{log[-2000:]}"
    rows = re.findall(S2T_CHECK_RE, log)
    steps = [int(r[0]) for r in rows]
    assert 1 in steps and nstep in steps and len(steps) < nstep, \
        f"full-solve steps {steps}: want step 1 and step {nstep} and fewer than {nstep} of them (else the operator is never applied alone)"
    bad = _s2t_violations(rows)
    assert not bad, "\n".join(bad)


@pytest.mark.e2e_fast
def test_s2t_check_assert_catches_a_planted_wrong_operator():
    """Checks the Python copy of the bound (_s2t_violations), not the Fortran
    abort (that is test_slip_to_traction_planted_operator_row_aborts).
    The assert of _assert_s2t_ran on planted check rows, no run.
    Largest traction 1e6, largest S entry 1e3: relative bound 1e-8 * 1e6 = 1e-2,
    floor 1e-14 * 1e3 = 1e-11. A traction difference of 1e-5 relative (10) must
    fail, 1e-9 relative (1e-3, below the bound) must pass; with a traction zero
    by physics (largest 0) a difference of 1e-12 (below the floor) passes and 1e-9
    (above it) fails; a displacement difference of 1e-5 against largest 1 fails."""
    f = lambda *v: tuple(f"{x:e}" for x in v)
    assert _s2t_violations([("1",) + f(1e6 * 1e-5, 1e6, 0.0, 1.0, 1e3, 1.0)]), "1e-5 relative not caught"
    assert not _s2t_violations([("1",) + f(1e6 * 1e-9, 1e6, 0.0, 1.0, 1e3, 1.0)]), "1e-9 relative rejected"
    assert not _s2t_violations([("1",) + f(1e-12, 0.0, 0.0, 1.0, 1e3, 1.0)]), "floor not applied"
    assert _s2t_violations([("1",) + f(1e-9, 0.0, 0.0, 1.0, 1e3, 1.0)]), "above the floor not caught"
    assert _s2t_violations([("1",) + f(0.0, 1.0, 1.0e-5, 1.0, 1e3, 1.0)]), "displacement 1e-5 not caught"


# The solver's own abort on a wrong operator (src/solveTimeLoopPETScDD.f90,
# ddS2tStations), and its refusal of a row outside the operator.
S2T_PLANT_ABORT = ("EQ_S2T: operator disagrees with the solve beyond max(1e-8 of the field maximum, "
                   "1e-14 of the operator maximum)")
S2T_PLANTS = {
    # row 0 doubled after the build: step 1 solves in full and must stop the run.
    "row0": ("-eq_s2t_plant_row", 0, S2T_PLANT_ABORT),
    "out_of_range": ("-eq_s2t_plant_row", 1000000000,
                     "EQ_S2T: -eq_s2t_plant_row 1000000000 is outside the operator rows [0, "),
    # row 0 set to NaN after the build: the finite check of the operator product
    # S g of step 1 (which runs before the operator check's NaN flag) must stop the run.
    "nan_row0": ("-eq_s2t_plant_nan", 0, "EQ_S2T: NaN or Inf in the operator product S g, step"),
    "nan_out_of_range": ("-eq_s2t_plant_nan", 1000000000,
                         "EQ_S2T: -eq_s2t_plant_nan 1000000000 is outside the operator rows [0, "),
}


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(S2T_PLANTS))
def test_slip_to_traction_planted_operator_row_aborts(case):
    """par.solver = 4 with PETSC_OPTIONS -eq_s2t_plant_row <row>: the solver
    doubles that global row of the operator after the build, and the operator
    check of the first full-solve step (step 1) stops the run with a nonzero
    exit and the check's abort message; a row outside [0, n) stops it with the
    hook's own message before any step. -eq_s2t_plant_nan <row> sets that row to
    NaN instead: the finite check of the operator product S g stops the run at step 1.
    31 steps, 4 ranks, test.bp5.qdc.2000."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 4 unavailable)")
    option, row, message = S2T_PLANTS[case]
    workdir = os.path.join(WORK_ROOT, "e2e.dd_plant_s4." + case)
    e = C.env()
    e["PETSC_OPTIONS"] = f"{option} {row}"
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, "test.bp5.qdc.2000"],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(f"par.solver = 4\npar.nstep = {S2T_NSTEP}\npar.HPC_ncpu = 4\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=900)
    log_path = os.path.join(workdir, "log", "cycle0.log")
    out = r.stdout + r.stderr + (open(log_path).read() if os.path.exists(log_path) else "")
    assert r.returncode != 0, f"{case}: run.sh exit 0 with a planted operator row\n{out[-3000:]}"
    assert "EQ_S2T built sec" in out, f"{case}: the operator was not built\n{out[-3000:]}"
    assert message in out, f"{case}: exit {r.returncode} without '{message}'\n{out[-3000:]}"
    if case == "row0":
        assert "EQ_S2T: -eq_s2t_plant_row 0: that operator row is doubled" in out, out[-3000:]
    if case == "nan_row0":
        assert "EQ_S2T: -eq_s2t_plant_nan 0: that operator row is set to NaN" in out, out[-3000:]
        # The abort prints `it` list-directed (gfortran pads the integer), so
        # match "step" then whitespace then exactly 1.
        assert re.search(r"operator product S g, step\s+1\s*$", out, re.M), \
            f"the NaN abort did not name step 1\n{out[-3000:]}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("compset", sorted(DD_EXPECTED_KINDS))
def test_slip_to_traction_matches_petsc_loop(compset):
    """test_distributed_loop_matches_petsc_loop with par.solver = 4: same
    compsets, 4 ranks, 31 steps, same comparison at the same DD_RTOL against
    solver 2, and the operator's own check lines (_assert_s2t_ran)."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2, 4 unavailable)")
    cyc, out = _dd_run_pair(compset, "s4." + compset, "par.solver = 2\npar.nstep = 31\n",
                            "par.solver = 4\npar.nstep = 31\npar.HPC_ncpu = 4\n", second="s4")
    _assert_distributed_mesh(out, nranks=4)
    _assert_s2t_ran(cyc["s4"], S2T_NSTEP)
    bad = _dd_differences(cyc["s2"], cyc["s4"], DD_EXPECTED_KINDS[compset], "solver 4")
    assert not bad, "solver 4 differs from solver 2:\n" + "\n".join(bad)


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(DD_LAYOUT_CASES))
def test_slip_to_traction_matches_petsc_loop_z_and_corner_blocks(case):
    """test_distributed_loop_matches_petsc_loop_z_and_corner_blocks with
    par.solver = 4: the same layouts (more than one block along z and along x,
    the bp 8 well), the same comparison."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2, 4 unavailable)")
    compset, nranks, extra = DD_LAYOUT_CASES[case]
    cyc, out = _dd_run_pair(compset, "s4." + case,
                            "par.solver = 2\npar.nstep = 31\npar.HPC_ncpu = 4\n" + extra,
                            f"par.solver = 4\npar.nstep = 31\npar.HPC_ncpu = {nranks}\n" + extra,
                            second="s4")
    blocks = _assert_distributed_mesh(out, nranks=nranks)
    assert blocks[2] > 1 and blocks[0] > 1, f"blocks {blocks}: no z halo exchange or no in-plane block corner"
    _assert_s2t_ran(cyc["s4"], S2T_NSTEP)
    bad = _dd_differences(cyc["s2"], cyc["s4"], DD_EXPECTED_KINDS[compset], "solver 4")
    assert not bad, "solver 4 differs from solver 2:\n" + "\n".join(bad)


@pytest.mark.e2e_fast
def test_slip_to_traction_stop_on_a_step_that_is_not_an_output_step():
    """A run that ends on par.fluid_tend (bp 8) stops on a step that is neither
    the last of par.nstep nor one of the nt_out output steps, so only the
    `stoptag == 1` term of the full-solve condition (src/solveTimeLoopPETScDD.f90,
    s2tFull) makes the stop step solve in full. Without it the stop step's disp
    snapshot would hold the previous solve's displacement.

    The stop time is the midpoint of two step times of a solver 2 probe run;
    solver 2 and solver 4 then stop on the same step, the solver 4 log holds a
    full-solve line for it, and every file, the disp snapshot of the stop step
    included, agrees at DD_RTOL (_dd_differences)."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 2, 4 unavailable)")
    compset = "test.bp8.qdc.gs.10"
    probe, _ = _dd_run_one("s2", (compset, "s4stop.probe"), "par.solver = 2\npar.nstep = 31\n")
    times = C.read_any(os.path.join(probe, "global.dat"))[:, 0]
    tend = 0.5 * (times[13] + times[14])
    extra = f"par.nstep = 31\npar.fluid_tend = {tend!r}\n"
    cyc, out = _dd_run_pair(compset, "s4stop", "par.solver = 2\n" + extra,
                            "par.solver = 4\npar.HPC_ncpu = 4\n" + extra, second="s4")
    snaps = sorted(int(m.group(1)) for n_ in os.listdir(cyc["s2"])
                   if (m := re.fullmatch(r"disp\.(\d{5})\.nc", n_)))
    stop = snaps[-1]
    nt_out = 100
    assert 1 < stop < 31 and stop % nt_out != 1, \
        f"solver 2 stopped on step {stop}: want one that is neither the last (31) nor an output step"
    assert os.path.exists(os.path.join(cyc["s4"], f"disp.{stop:05d}.nc")), \
        f"solver 4 wrote no disp snapshot for the stop step {stop}"
    _assert_s2t_ran(cyc["s4"], stop)
    bad = _dd_differences(cyc["s2"], cyc["s4"], DD_EXPECTED_KINDS[compset], "solver 4")
    assert not bad, "solver 4 differs from solver 2 at the stop step:\n" + "\n".join(bad)


@pytest.mark.e2e_fast
def test_slip_to_traction_abort_on_one_rank_stops_every_rank():
    """test_distributed_abort_on_one_rank_stops_every_rank with par.solver = 4:
    the unclamped fault node's rank aborts inside the apply loop (the operator
    is built first), and every rank must stop with error code 508."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 4 unavailable)")
    compset, nranks = "test.bp8.qdc.gs.10", 8
    workdir = os.path.join(WORK_ROOT, "e2e.dd_abort_s4")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(f"par.solver = 4\npar.HPC_ncpu = {nranks}\npar.fluid_q0 = 1.0\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    p = subprocess.Popen(["bash", "run.sh"], cwd=workdir, env=e, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        out, _ = p.communicate(timeout=600)
    except subprocess.TimeoutExpired:
        out = _kill_group_and_collect(p, DD_KILL_GRACE)
        pytest.fail(f"par.solver = 4 did not stop within 600 s: a rank-local abort hangs the job\n{out[-3000:]}")
    with open(os.path.join(workdir, "log", "cycle0.log")) as f:
        out += f.read()
    assert "EQ_S2T built sec" in out, f"the operator was not built before the abort:\n{out[-3000:]}"
    assert "EFFECTIVE NORMAL STRESS IS NO LONGER COMPRESSIVE" in out, \
        f"check_effective_normal was not reached (exit {p.returncode}):\n{out[-3000:]}"
    assert p.returncode != 0, "the run printed the abort message and still exited 0"
    assert "MPI_ABORT" in out and re.search(r"[Ee]rrorcode:?\s*508\b", out), \
        f"no MPI_ABORT with error code 508 in the output (exit {p.returncode}):\n{out[-3000:]}"


# Unsupported combinations stop the run with a message; none falls back to another solver.
S2T_REFUSALS = {
    # (parameter lines, PETSC_OPTIONS, message, needs PETSc). The solver 5 guard
    # (src/eqquasi.f90) runs before any PETSc branch, so it is tested on every build.
    "solver5": ("par.solver = 5\n", None, "par.solver must be 1, 2, 3 or 4; got", False),
    # The message names the run's own solver (F5): a wrong value fails both.
    "krylov4": ("par.solver = 4\n", "-ksp_type cg -pc_type jacobi",
                "par.solver=4: only KSPPREONLY + PCCHOLESKY", True),
    "krylov3": ("par.solver = 3\n", "-ksp_type cg -pc_type jacobi",
                "par.solver=3: only KSPPREONLY + PCCHOLESKY", True),
    # A direct factor from another package: the operator is built by
    # MatMatTransposeSolve on the MUMPS factor, so the run must stop, not go on.
    # nonmumps4: PETSc itself refuses at KSPSetUp, before the solver's own check.
    # superlu4 (Cholesky kept, factor package replaced) is accepted by KSPSetUp and
    # reaches the check in ddS2tBuild, which names the type found. With
    # -pc_type lu the earlier PC-type guard stops the run instead.
    "nonmumps4": ("par.solver = 4\n", "-pc_factor_mat_solver_type petsc",
                  "MatSolverType petsc does not support matrix type mpiaij", True),
    "superlu4": ("par.solver = 4\n", "-pc_factor_mat_solver_type superlu_dist",
                 "EQ_S2T: the factor solver type is 'superlu_dist', not mumps", True),
    # The Schur driver's sized guard (board 22j) stops before ddS2tBuild allocates
    # the operator; the option belongs to par.solver = 4 only (board 22i).
    "schurguard4": ("par.solver = 4\n", "-eq_s2t_schur -eq_s2t_schur_max_gb 1e-6",
                    "EQ_S2T_SCHUR_GUARD: -eq_s2t_schur needs an estimated", True),
    "schur3": ("par.solver = 3\n", "-eq_s2t_schur",
               "PETSc option -eq_s2t_schur (or -eq_s2t_schur_max_gb) is set but par.solver = 3", True),
    "schur2": ("par.solver = 2\n", "-eq_s2t_schur",
               "PETSc option -eq_s2t_schur (or -eq_s2t_schur_max_gb) is set but par.solver = 2", True),
}


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(S2T_REFUSALS))
def test_slip_to_traction_unsupported_combination_fails_loudly(case):
    """par.solver = 5, and par.solver = 4 with PETSc options that replace the
    MUMPS Cholesky factor the operator is built on, end with a nonzero exit and
    the refusal's message, and write no cycle result."""
    extra, petsc_options, message, needs_petsc = S2T_REFUSALS[case]
    if needs_petsc and not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 3, 4 unavailable)")
    workdir = os.path.join(WORK_ROOT, "e2e.dd_refuse." + case)
    e = C.env()
    if petsc_options:
        e["PETSC_OPTIONS"] = petsc_options
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, "test.bp5.qdc.2000"],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(extra + "par.HPC_ncpu = 2\npar.nstep = 3\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=600)
    log_path = os.path.join(workdir, "log", "cycle0.log")
    log = open(log_path).read() if os.path.exists(log_path) else ""
    assert r.returncode != 0, f"{case}: run.sh exit 0, the combination was accepted"
    if message is not None:
        assert message in r.stdout + r.stderr + log, \
            f"{case}: exit {r.returncode} without '{message}'\n{(r.stdout + log)[-2000:]}"
    assert "EQ_S2T built sec" not in log, f"{case}: the operator was built before the refusal"


@pytest.mark.e2e_fast
def test_slip_to_traction_refused_on_a_build_without_petsc():
    """par.solver = 4 on a binary built without PETSc ends with a nonzero exit
    and the refusal message (src/eqquasi.f90), never another solver's result.
    The binary under test is the installed one when it lacks PETSc; otherwise a
    copy of src/ is built here with the PETSc define and objects removed, which
    is also the rule 17a link check (only conda-linux builds PETSc, so the
    machine is known)."""
    exe = C.installed_binary()
    if _binary_has_petsc():
        build = os.path.join(WORK_ROOT, "e2e.nopetsc_build")
        shutil.rmtree(build, ignore_errors=True)
        # Board 22ab: copy sources only. Objects left in src/ by an earlier
        # PETSc build were reused by make here (link error, or exit 139).
        shutil.copytree(ROOT / "src", build,
                        ignore=shutil.ignore_patterns("*.o", "*.mod", "eqquasi", "eqquasi-*"))
        e = C.env()
        e["MACHINE"] = "conda-linux"
        e["EQQUASIROOT"] = str(ROOT)
        r = subprocess.run(["make", "PETSC_DEFINE=", "OBJ_PETSC=", "PETSC_LIB="], cwd=build, env=e,
                           capture_output=True, text=True, timeout=1800)
        assert r.returncode == 0, "the build without PETSc failed to link:\n" + (r.stdout + r.stderr)[-3000:]
        exe = os.path.join(build, "eqquasi")
        assert "libpetsc" not in subprocess.run(["ldd", exe], capture_output=True, text=True).stdout
    workdir = os.path.join(WORK_ROOT, "e2e.dd_refuse.nopetsc4")
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, "test.bp5.qdc.2000"],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write("par.solver = 4\npar.HPC_ncpu = 2\npar.nstep = 3\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    run_sh = os.path.join(workdir, "run.sh")
    text = open(run_sh).read()
    patched = re.sub(r"eqquasi-[0-9][0-9.]* 2>&1", str(exe) + " 2>&1", text)
    assert patched != text, "run.sh names no eqquasi-<version> binary to replace"
    open(run_sh, "w").write(patched)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=600)
    log_path = os.path.join(workdir, "log", "cycle0.log")
    log = open(log_path).read() if os.path.exists(log_path) else ""
    assert r.returncode != 0, "run.sh exit 0: par.solver = 4 ran on a build without PETSc"
    assert "needs MACHINE=conda-linux" in r.stdout + r.stderr + log, \
        f"exit {r.returncode} without the refusal message\n{(r.stdout + log)[-2000:]}"
    assert "EQ_S2T built sec" not in log


# --- the comparison's own contracts: milliseconds, no run, part of the sweep ---

def _write_station_file(path, rows):
    """An 11-column fltst_ file (t, slip_2, slip_3, log10 rate_2, log10 rate_3,
    tau_2, tau_3, pore pressure, Darcy 2, 3, log10 state) in the solver's
    seven-significant-figure exponential format."""
    with open(path, "w") as f:
        for row in rows:
            f.write("".join(f"{v:21.13E}" if k == 0 else f"{v:15.6E}" for k, v in enumerate(row)) + "\n")


def _station_row(t, log_rate_strike, log_rate_dip):
    return [t, 1.0, 1.0, log_rate_strike, log_rate_dip, 1.0e6, 1.0e6, 1.0, 1.0, 1.0, -5.0]


def _station_pair(tmp_path, ref_rows, run_rows):
    g, r = str(tmp_path / "ref" / "fltst_a.txt"), str(tmp_path / "run" / "fltst_a.txt")
    for p, rows in ((g, ref_rows), (r, run_rows)):
        os.makedirs(os.path.dirname(p))
        _write_station_file(p, rows)
    return g, r


@pytest.mark.e2e_fast
@pytest.mark.parametrize("ref_value", [float("inf"), float("-inf"), float("nan")])
def test_dd_station_series_non_finite_reference_is_a_failure_naming_file_and_column(tmp_path, ref_value):
    """An inf in a reference column made its scale inf, hence its tolerance
    inf, and the column passed whatever the run held (rule 2). Here the run
    holds a finite, wildly different rate, and the reference is non-finite in
    the dip log10 slip-rate column (column 5)."""
    ref = [_station_row(1.0, -9.0, -9.0), _station_row(2.0, -9.0, ref_value)]
    run = [_station_row(1.0, -9.0, -9.0), _station_row(2.0, -9.0, -3.0)]
    g, r = _station_pair(tmp_path, ref, run)
    ok, msg = _dd_station_series(g, r)
    assert not ok and "fltst_a.txt" in msg and "column 5" in msg, f"ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
def test_dd_station_series_equal_finite_files_pass(tmp_path):
    """Control of the tests around it: identical finite files pass."""
    rows = [_station_row(1.0, -9.0, -9.0), _station_row(2.0, -8.0, -9.5)]
    g, r = _station_pair(tmp_path, rows, rows)
    ok, msg = _dd_station_series(g, r)
    assert ok, msg


@pytest.mark.e2e_fast
def test_dd_station_series_noise_floor_applies_to_dip_rate_column_only(tmp_path):
    """Both runs hold a rate of 1e-20 m/s (log10 -20 against -19.9: 2.6e-21 m/s
    apart, under the 1e-12 m/s slip_rate_3 floor). In the dip column (5) that
    is noise and passes; the same pair in the strike column (4) is a 0.1 shift
    of a log10 value, the floor does not reach it, and it fails."""
    ref = [_station_row(1.0, -20.0, -20.0), _station_row(2.0, -20.0, -20.0)]
    dip = [_station_row(1.0, -20.0, -20.0), _station_row(2.0, -20.0, -19.9)]
    strike = [_station_row(1.0, -20.0, -20.0), _station_row(2.0, -19.9, -20.0)]
    ok_dip, msg_dip = _dd_station_series(*_station_pair(tmp_path / "d", ref, dip))
    ok_strike, msg_strike = _dd_station_series(*_station_pair(tmp_path / "s", ref, strike))
    assert ok_dip, f"dip column under the floor must pass: {msg_dip}"
    assert not ok_strike and "columns [4]" in msg_strike, f"strike column must fail: {msg_strike}"


@pytest.mark.e2e_fast
def test_dd_station_series_dip_rate_above_noise_floor_fails(tmp_path):
    """The floor is 1e-12 m/s and no more: -10 against -9.9 is 2.6e-11 m/s."""
    ref = [_station_row(1.0, -20.0, -10.0), _station_row(2.0, -20.0, -10.0)]
    run = [_station_row(1.0, -20.0, -10.0), _station_row(2.0, -20.0, -9.9)]
    ok, msg = _dd_station_series(*_station_pair(tmp_path, ref, run))
    assert not ok and "columns [5]" in msg, f"ok={ok}, msg={msg!r}"


def _floor_case(tmp_path, col, ref_v, run_v, ncols=11):
    """Reference and run rows equal except column `col` (0-based) at row 1.
    The strike column of the same vector is zeroed (log10 rate: left at -9)
    so the vector's scale does not dwarf the floor under test."""
    def row(t, v):
        r = _station_row(t, -9.0, -9.0)
        if col in (2, 6):
            r[col - 1] = 0.0
        r[col] = v
        return r
    ref = [row(1.0, ref_v), row(2.0, ref_v)]
    run = [row(1.0, ref_v), row(2.0, run_v)]
    return _dd_station_series(*_station_pair(tmp_path, ref, run))


# (column, name, reference value, run value under the floor, run value above it)
_FLOOR_CASES = [
    (2, "slip_3", 0.0, 5e-16, 3e-15),
    (4, "slip_rate_3", -20.0, -13.0, -11.0),        # log10: 1e-13 and 1e-11 m/s
    (6, "shear_stress_3", 0.0, 5e-10, 3e-9),
]


@pytest.mark.e2e_fast
@pytest.mark.parametrize("col,name,ref_v,below,above", _FLOOR_CASES)
def test_dd_station_series_difference_under_floor_passes(tmp_path, col, name, ref_v, below, above):
    ok, msg = _floor_case(tmp_path, col, ref_v, below)
    assert ok, f"{name}: a difference under its floor must pass: {msg}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("col,name,ref_v,below,above", _FLOOR_CASES)
def test_dd_station_series_difference_above_floor_fails(tmp_path, col, name, ref_v, below, above):
    ok, msg = _floor_case(tmp_path, col, ref_v, above)
    assert not ok and f"column {col+1}" in msg, f"{name}: ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
def test_dd_station_series_floors_do_not_reach_in_plane_columns(tmp_path):
    """Shear_stress_2 (column 6) is in-plane. Reference 0 and run 5e-10 with
    its sibling shear_stress_3 also 0 is a difference under the 1e-9
    shear_stress_3 floor and above every other tolerance (scale 0): it must
    fail. A floor wrongly applied to column 6 would pass it."""
    ok, msg = _in_plane_below_floor_case(tmp_path)
    assert not ok and "column 6" in msg, f"ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("ref_v,run_v", [(-20.0, float("-inf")), (float("-inf"), -20.0)])
def test_dd_station_series_non_finite_log10_slip_rate_is_never_floored(tmp_path, ref_v, run_v):
    """10**-inf is 0: a -inf log10 rate in the run (or reference) against a
    -20 one is 1e-20 m/s apart in linear units, under the 1e-12 floor, and
    must still fail (cases.station_floor_exempt: no floor on a non-finite
    raw entry)."""
    ok, msg = _floor_case(tmp_path, 4, ref_v, run_v)
    assert not ok and "column 5" in msg, f"ref={ref_v}, run={run_v}: ok={ok}, msg={msg!r}"


def _in_plane_below_floor_case(tmp_path, comparator=None):
    """Columns 6 and 7 (shear_stress_2 and _3) zero in the reference; the run
    holds 5e-10 in column 6 at row 1. `comparator` is the (gpath, rpath)
    comparison, default the DD station series."""
    def row(t, v):
        r = _station_row(t, -9.0, -9.0)
        r[5], r[6] = v, 0.0
        return r
    ref = [row(1.0, 0.0), row(2.0, 0.0)]
    run = [row(1.0, 0.0), row(2.0, 5e-10)]
    return (comparator or _dd_station_series)(*_station_pair(tmp_path, ref, run))


def _series_floor_case(tmp_path, col, ref_v, run_v, fname="fltst_a.txt"):
    """compare_series (the onfault comparison) on an 11-column pair equal
    except column `col` (0-based) at row 1, built as _floor_case builds it."""
    def row(t, v):
        r = _station_row(t, -9.0, -9.0)
        if col in (2, 6):
            r[col - 1] = 0.0
        r[col] = v
        return r
    g, r = str(tmp_path / "ref" / fname), str(tmp_path / "run" / fname)
    for p, rows in ((g, [row(1.0, ref_v), row(2.0, ref_v)]), (r, [row(1.0, ref_v), row(2.0, run_v)])):
        os.makedirs(os.path.dirname(p))
        _write_station_file(p, rows)
    return C.compare_series(g, r)


@pytest.mark.e2e_fast
@pytest.mark.parametrize("col,name,ref_v,below,above", _FLOOR_CASES)
def test_compare_series_fltst_difference_under_floor_passes(tmp_path, col, name, ref_v, below, above):
    ok, msg = _series_floor_case(tmp_path, col, ref_v, below)
    assert ok, f"{name}: a difference under its floor must pass: {msg}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("col,name,ref_v,below,above", _FLOOR_CASES)
def test_compare_series_fltst_difference_above_floor_fails(tmp_path, col, name, ref_v, below, above):
    ok, msg = _series_floor_case(tmp_path, col, ref_v, above)
    assert not ok and f"column {col+1}" in msg, f"{name}: ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("ref_v,run_v", [(float("-inf"), -20.0), (float("nan"), -20.0), (-20.0, float("nan"))])
def test_compare_series_fltst_non_finite_log10_slip_rate_is_never_floored(tmp_path, ref_v, run_v):
    ok, msg = _series_floor_case(tmp_path, 4, ref_v, run_v)
    assert not ok and "column 5" in msg, f"ref={ref_v}, run={run_v}: ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
@pytest.mark.parametrize("col,name,ref_v,below,above", _FLOOR_CASES)
def test_compare_series_srfst_file_gets_no_floor(tmp_path, col, name, ref_v, below, above):
    ok, msg = _series_floor_case(tmp_path, col, ref_v, below, fname="srfst_a.txt")
    assert not ok and f"column {col+1}" in msg, f"{name}: ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
def test_compare_series_fltst_floors_do_not_reach_in_plane_columns(tmp_path):
    """As the DD test of the same name: 0 against 5e-10 in column 6, under the
    shear_stress_3 floor, must fail."""
    ok, msg = _in_plane_below_floor_case(tmp_path, C.compare_series)
    assert not ok and "column 6" in msg, f"ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
def test_compare_series_fltst_nine_column_layout_gets_the_floors(tmp_path):
    """9 columns (BP5/BP7): slip_3 is column 3, slip rate along dip (not
    logged) column 5, tstk/tdip columns 6 and 7; shear_stress_3 is column 7."""
    def write(p, v):
        os.makedirs(os.path.dirname(p))
        with open(p, "w") as f:
            for t in (1.0, 2.0):
                row = [t, 1.0, 0.0, 1.0, 0.0, 1.0e6, v if t == 2.0 else 0.0, 1.0, -5.0]
                f.write("".join(f"{x:21.13E}" if k == 0 else f"{x:15.6E}" for k, x in enumerate(row)) + "\n")
    g, r, a = (str(tmp_path / d / "fltst_n.txt") for d in ("ref", "run", "far"))
    write(g, 0.0), write(r, 5e-10), write(a, 3e-9)
    assert C.compare_series(g, r)[0] and not C.compare_series(g, a)[0]


@pytest.mark.e2e_fast
def test_kill_group_and_collect_returns_output_of_a_killed_group():
    p = subprocess.Popen(["bash", "-c", "echo before; sleep 60"], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, start_new_session=True)
    assert p.stdout.readline() == "before\n"
    _kill_group_and_collect(p, 10)
    assert p.returncode == -9, f"returncode {p.returncode}"


@pytest.mark.e2e_fast
def test_kill_group_and_collect_fails_when_a_member_escaped_the_group():
    """The launcher's child is in its own session, so killpg misses it and it
    holds the pipe: a bare communicate() after killpg waits for its 60 s."""
    import signal
    child = ("import subprocess, time; "
             "c = subprocess.Popen(['sleep', '60'], start_new_session=True); "
             "print(c.pid, flush=True); time.sleep(60)")
    p = subprocess.Popen(["python3", "-I", "-c", child], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, start_new_session=True)
    escaped = int(p.stdout.readline())
    try:
        with pytest.raises(pytest.fail.Exception, match=f"process group {p.pid} still holds"):
            _kill_group_and_collect(p, 2)
    finally:
        os.kill(escaped, signal.SIGKILL)
        p.communicate(timeout=10)


@pytest.mark.e2e_fast
@pytest.mark.parametrize("ref_value", [float("inf"), float("-inf"), float("nan")])
def test_dd_profile_series_non_finite_reference_is_a_failure_naming_file_and_column(tmp_path, ref_value):
    """Same hole as the station comparison: an inf in a reference column made
    its scale inf and the column passed whatever the run held (rule 2)."""
    import numpy as np
    g, r = str(tmp_path / "ref" / "p1output.txt"), str(tmp_path / "run" / "p1output.txt")
    for p, tdip in ((g, ref_value), (r, 1.0)):
        os.makedirs(os.path.dirname(p))
        np.savetxt(p, np.array([[1.0, 0.1, 0.0, 5.0, 0.0], [2.0, 0.2, 0.0, 6.0, tdip]]))
    ok, msg = _dd_profile_series(g, r)
    assert not ok and "p1output.txt" in msg and "column 5" in msg, f"ok={ok}, msg={msg!r}"


@pytest.mark.e2e_fast
def test_station_velocity_uses_the_step_taken():
    """Regression (1.24.13): off-fault station velocity is displacement change
    over the step actually taken.

    The solver loops reassigned dtev1 to the NEXT step's size before dividing
    the nodal displacement change by it, so with a variable step every
    free-node velocity was off by (next dt)/(this dt). A constant-dt case such
    as test.bp5.qdc.2000 at its default xi hides it, so xi is raised until the
    step grows. SEAS station files interleave displacement and velocity per
    component after the time column. The history is recorded before the step's
    own displacement is stored, so the displacement of row i is the state at
    the end of step i-1 (time t_{i-1}), and the velocity of row i must equal
    (d_i - d_{i-1}) / (t_{i-1} - t_{i-2}): the change over the step that made
    it. The unfixed solver divides by t_i - t_{i-1}, the next step. Row 1
    divides by the first step, which is t_0 (the step starts at time 0).
    Tolerance per entry: C.station_velocity_ratio (rounding-aware).
    """
    import numpy as np
    run_dir = C.run_case("test.bp5.qdc.2000",
                         {"xi": 0.5, "nstep": 101, "nt_out": 101, "HPC_ncpu": 2},
                         os.path.join(WORK_ROOT, "e2e.station_velocity"))
    files = C.station_files(run_dir, "srfst_strk")
    assert files, "run wrote no off-fault station files"
    info = json.load(open(os.path.join(run_dir, "runInfo.json")))
    print(f"\nbinary version {info['version']} (run_dir {run_dir})")
    worst, worst_norm, n_tight = 0.0, 0.0, 0
    for f in files:
        t = np.loadtxt(os.path.join(run_dir, f))[:, 0]
        assert np.diff(t).max() > 1.5 * np.diff(t).min(), \
            f"{f}: time step never varied; the test cannot see the divisor"
        w, wn, nt = C.station_velocity_ratio(os.path.join(run_dir, f))
        worst, worst_norm, n_tight = max(worst, w), max(worst_norm, wn), n_tight + nt
    print(f"station velocity / finite-difference: max |ratio - 1| = {worst:.3e}, "
          f"max |ratio - 1| / allowed = {worst_norm:.3e}, tight entries = {n_tight}")
    assert n_tight > 0, "no entry is tight enough to discriminate the divisor"
    assert worst_norm <= 1.0, \
        f"station velocity disagrees with d(disp)/dt by {worst:.3e} ({worst_norm:.2f}x allowed)"

# ---- par.checkpoint_every (v1.25.0, issue #272) -------------------------------
# A run resumed from scratch/checkpoint.r.nc must reproduce, bit for bit, the
# result/cycle0 of the same run left uninterrupted. Compset test.bp5.qdc.2000,
# one MPI rank, par.solver 1, 101 steps.

CKP_COMPSET = "test.bp5.qdc.2000"
CKP_NSTEP = 101
# Wall-clock and timestamp fields of runInfo.json; every other field must match.
CKP_RUNINFO_VOLATILE = {"run_timestamp", "time_loop_seconds", "factorization_seconds",
                        "seconds_per_step"}


def _ckp_env():
    e = C.env()
    e["OPENBLAS_NUM_THREADS"] = e["MKL_NUM_THREADS"] = "1"
    return e


def _ckp_run(cmd, cwd, timeout, log=None):
    """Run cmd in its own process group; on timeout kill the whole group (an
    MPI launcher leaves ranks behind otherwise) and fail. Returns (rc, output)."""
    import signal
    p = subprocess.Popen(cmd, cwd=cwd, env=_ckp_env(), stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        out, _ = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        p.communicate()
        pytest.fail(f"{cmd} in {cwd} exceeded {timeout} s")
    if log:
        with open(log, "w") as f:
            f.write(out)
    return p.returncode, out


def _ckp_create(name, extra):
    """New case in scratch/e2e.ckpt_<name> with par overrides `extra` appended
    to user_defined_params.py; case.setup is not run."""
    workdir = os.path.join(WORK_ROOT, f"e2e.ckpt_{name}")
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, CKP_COMPSET],
                   cwd=str(ROOT), env=C.env(), check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write("par.HPC_ncpu = 1\npar.solver = 1\n" + extra)
    return workdir


def _ckp_setup(workdir, *args):
    return _ckp_run(["python3", "./case.setup", *args], workdir, 300)


def _ckp_new(name, nstep, every):
    workdir = _ckp_create(name, f"par.nstep = {nstep}\npar.checkpoint_every = {every}\n")
    rc, out = _ckp_setup(workdir)
    assert rc == 0, f"case.setup exit {rc}\n{out[-3000:]}"
    return workdir


def _ckp_phase1(workdir, timeout=600):
    """Run the binary line of run.sh directly with scratch/currentcycle.txt = 1:
    run.sh deletes the checkpoint when a run succeeds, so it cannot make one."""
    lines = open(os.path.join(workdir, "run.sh")).read().splitlines()
    head = [l for l in lines if l.startswith(("export OMP", "MPIRUN"))]
    binl = [l for l in lines if l.startswith("  $MPIRUN ")]
    assert len(binl) == 1, f"expected one launcher line in run.sh, found {binl}"
    for d in ("scratch", "result", "log"):
        os.makedirs(os.path.join(workdir, d), exist_ok=True)
    with open(os.path.join(workdir, "scratch", "currentcycle.txt"), "w") as f:
        f.write("1\n")
    script = "\n".join(head + [binl[0].split(" 2>&1")[0]])
    return _ckp_run(["bash", "-c", script], workdir, timeout,
                    log=os.path.join(workdir, "log", "phase1.log"))


def _ckp_it(workdir):
    import netCDF4
    with netCDF4.Dataset(os.path.join(workdir, "scratch", "checkpoint.r.nc")) as d:
        return int(d.variables["ints"][0])


def _ckp_nc_diff(a, b):
    """(first differing variable or None, largest |a-b| over differing variables)."""
    import netCDF4
    import numpy as np
    first, worst = None, 0.0
    with netCDF4.Dataset(a) as x, netCDF4.Dataset(b) as y:
        x.set_auto_mask(False)
        y.set_auto_mask(False)
        if sorted(x.variables) != sorted(y.variables):
            return "variable list", float("inf")
        for v in sorted(x.variables):
            p, q = x.variables[v][...], y.variables[v][...]
            if np.array_equal(p, q):
                continue
            first = first or v
            if p.shape != q.shape or p.dtype.kind not in "fiu":
                worst = float("inf")
            else:
                dd = np.abs(p.astype(float) - q.astype(float))
                worst = max(worst, float("inf") if np.isnan(dd).any() else float(dd.max()))
    return first, worst


def _ckp_compare(ref, run, it):
    """Fail naming the first differing file and the largest absolute difference."""
    import numpy as np
    rd, wd = os.path.join(ref, "result", "cycle0"), os.path.join(run, "result", "cycle0")
    rf, wf = set(os.listdir(rd)), set(os.listdir(wd))
    snap = re.compile(r"(?:fault|disp)\.(\d+)\.nc$")
    extra = sorted(wf - rf)
    # <= it: a run that ends at step it (nstep reached) writes its step-it snapshot
    allowed = [f for f in extra if snap.match(f) and int(snap.match(f).group(1)) <= it]
    assert not (rf - wf), f"files missing from the resumed run: {sorted(rf - wf)}"
    assert extra == allowed, (f"unexpected files in the resumed run: {sorted(set(extra) - set(allowed))}; "
                              f"only step snapshots up to the checkpoint step {it} may be extra "
                              f"(allowed here: {allowed})")
    # an empty comparison passes whatever the code does (rule 2)
    need = {"global.dat", "fault.r.nc", "disp.r.nc", "fault.00101.nc", "disp.00101.nc", "runInfo.json",
            "p1output.txt", "p2output.txt", "peak_sliprate_per_fault.dat"}
    assert need <= rf, f"reference lacks {sorted(need - rf)}"
    bad = []   # (file, what, largest |diff|, or None when not a number)
    for f in sorted(rf):
        a, b = os.path.join(rd, f), os.path.join(wd, f)
        if f == "runInfo.json":
            ja, jb = json.load(open(a)), json.load(open(b))
            d = sorted(k for k in set(ja) | set(jb) if k not in CKP_RUNINFO_VOLATILE and ja.get(k) != jb.get(k))
            if d:
                bad.append((f, f"fields {d}: {[ja.get(k) for k in d]} vs {[jb.get(k) for k in d]}", None))
        elif f.endswith(".nc"):
            v, w = _ckp_nc_diff(a, b)
            if v:
                bad.append((f, f"variable {v}", w))
        else:
            ba, bb = open(a, "rb").read(), open(b, "rb").read()
            assert len(ba) > 0, f"reference {f} is empty"
            if ba != bb:
                try:
                    w = float(np.max(np.abs(np.loadtxt(a, ndmin=2) - np.loadtxt(b, ndmin=2))))
                except ValueError:
                    w = float("inf")
                bad.append((f, "bytes differ", w))
    nums = [x[2] for x in bad if x[2] is not None]
    assert not bad, (f"resumed run differs from the reference in {len(bad)} file(s); first: "
                     f"{bad[0][0]} ({bad[0][1]}); largest absolute difference "
                     f"{max(nums) if nums else 'n/a'}; all: {bad}")


@pytest.fixture(scope="module")
def ckp_reference():
    workdir = _ckp_new("ref", CKP_NSTEP, 0)
    rc, out = _ckp_run(["bash", "run.sh"], workdir, 900)
    assert rc == 0, f"reference run.sh exit {rc}\n{out[-3000:]}"
    return workdir


@pytest.mark.e2e_fast
@pytest.mark.parametrize("style", ["stop_then_nstep_raised", "sigkill"])
def test_checkpoint_resume_is_bit_identical(ckp_reference, style):
    """A cycle resumed from its mid-cycle checkpoint reproduces the
    uninterrupted run's result/cycle0 exactly (par.checkpoint_every, #272).
    stop_then_nstep_raised: a 40-step run with checkpoints every 20 ends at
    step 40; par.nstep is raised to 101 (case.setup --force, which leaves
    scratch/ alone) and run.sh resumes. sigkill: run.sh is killed (process
    group, SIGKILL) as soon as its first checkpoint appears, then rerun."""
    import signal
    import time
    if style == "stop_then_nstep_raised":
        workdir = _ckp_new("resumeA", 40, 20)
        rc, out = _ckp_phase1(workdir)
        assert rc == 0, f"phase 1 exit {rc}\n{out[-3000:]}"
        it = _ckp_it(workdir)
        assert it == 40, f"checkpoint step {it}, expected 40"
        with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
            f.write(f"par.nstep = {CKP_NSTEP}\n")
        rc, out = _ckp_setup(workdir, "--force")
        assert rc == 0, f"case.setup --force exit {rc}\n{out[-3000:]}"
        assert os.path.exists(os.path.join(workdir, "scratch", "checkpoint.r.nc")), \
            "case.setup --force removed the checkpoint"
    else:
        workdir = _ckp_new("resumeB", CKP_NSTEP, 30)
        ck = os.path.join(workdir, "scratch", "checkpoint.r.nc")
        os.makedirs(os.path.join(workdir, "log"), exist_ok=True)
        with open(os.path.join(workdir, "log", "killed.log"), "w") as logf:
            p = subprocess.Popen(["bash", "run.sh"], cwd=workdir, env=_ckp_env(), stdout=logf,
                                 stderr=subprocess.STDOUT, start_new_session=True)
            deadline = time.time() + 600
            while not os.path.exists(ck):
                if p.poll() is not None or time.time() > deadline:
                    if p.poll() is None:
                        os.killpg(p.pid, signal.SIGKILL)
                    pytest.fail(f"no checkpoint appeared (run.sh exit {p.poll()})")
                time.sleep(0.002)
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
        it = _ckp_it(workdir)
        assert 0 < it < CKP_NSTEP, f"killed run's checkpoint step {it} is not inside (0, {CKP_NSTEP})"
    rc, out = _ckp_run(["bash", "run.sh"], workdir, 900)
    assert rc == 0, f"resumed run.sh exit {rc}\n{out[-3000:]}"
    assert "resuming cycle" in out, f"run.sh did not resume:\n{out[:1500]}"
    assert not os.path.exists(os.path.join(workdir, "result", "cycle0", "checkpoint.r.nc")), \
        "checkpoint.r.nc was left in result/cycle0"
    _ckp_compare(ckp_reference, workdir, it)


@pytest.mark.e2e_fast
def test_checkpoint_resume_from_nonzero_slip_is_bit_identical(ckp_reference):
    """Resume from a checkpoint taken after the fault has slipped (step 90 of
    101), so the restored accumulated slip (slp4fri), displacement (resu) and
    stress are non-trivial, and reproduce the uninterrupted run's result/cycle0
    exactly (#272). The test first asserts those are non-zero, so it cannot
    pass on a zero-slip resume point. fltslp is not asserted: no code path
    ever assigns it, it is 0.0 at every step (measured: slp4fri max 0.288 m,
    resu max 0.043 m at step 90)."""
    import netCDF4
    import numpy as np
    workdir = _ckp_new("resumeC", 90, 30)
    rc, out = _ckp_phase1(workdir)
    assert rc == 0, f"phase 1 exit {rc}\n{out[-3000:]}"
    it = _ckp_it(workdir)
    assert it == 90, f"checkpoint step {it}, expected 90"
    with netCDF4.Dataset(os.path.join(workdir, "scratch", "checkpoint.r.nc")) as d:
        d.set_auto_mask(False)
        slip = np.asarray(d.variables["slp4fri"][...], dtype=float)
        resu = np.asarray(d.variables["resu"][...], dtype=float)
    assert slip.size > 0 and np.isfinite(slip).all() and slip.max() > 0.0, \
        f"checkpoint at step {it} has zero slip (max slp4fri = {slip.max() if slip.size else 'empty'}); not a non-zero-slip resume point"
    assert resu.size > 0 and np.isfinite(resu).all() and np.abs(resu).max() > 0.0, \
        f"checkpoint at step {it} has zero displacement (resu)"
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(f"par.nstep = {CKP_NSTEP}\n")
    rc, out = _ckp_setup(workdir, "--force")
    assert rc == 0, f"case.setup --force exit {rc}\n{out[-3000:]}"
    rc, out = _ckp_run(["bash", "run.sh"], workdir, 900)
    assert rc == 0, f"resumed run.sh exit {rc}\n{out[-3000:]}"
    assert "resuming cycle" in out, f"run.sh did not resume:\n{out[:1500]}"
    _ckp_compare(ckp_reference, workdir, it)


@pytest.mark.e2e_fast
@pytest.mark.parametrize("solver", [3, 4])
def test_checkpoint_every_refused_for_solvers_3_and_4(solver):
    workdir = _ckp_create(f"refuse{solver}", f"par.nstep = 5\npar.solver = {solver}\npar.checkpoint_every = 5\n")
    rc, out = _ckp_setup(workdir)
    assert rc != 0, f"case.setup accepted checkpoint_every with solver {solver}"
    assert "implemented for par.solver 1 and 2 only (issue #272)" in out, out[-1500:]


@pytest.fixture(scope="module")
def ckp_stub():
    """A tiny solver-1 case stopped at step 20 with its checkpoint left in scratch/."""
    workdir = _ckp_new("stub", 20, 10)
    rc, out = _ckp_phase1(workdir)
    assert rc == 0, f"stub phase 1 exit {rc}\n{out[-3000:]}"
    assert _ckp_it(workdir) == 20
    return workdir


def _ckp_copy(src, name):
    dst = os.path.join(WORK_ROOT, f"e2e.ckpt_{name}")
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(src, dst)
    return dst


CKP_DROPPED = ["fric_rsf_a", "fric_rsf_deltaa0", "fric_rsf_b", "fric_rsf_Dc", "fric_rsf_r0",
               "fric_rsf_v0", "fric_rsf_vinix", "fric_rsf_viniz", "fric_rsf_fw", "fric_rsf_vw",
               "fric_rsf_deltavw0", "fric_tp_a_th", "fric_tp_rouc", "fric_tp_lambda", "fric_tp_h",
               "fric_tp_a_hy", "fric_tp_deltaa_hy0", "fric_ww", "fric_w", "fric_ini_sliprate",
               "fric_tp_Tini", "fric_tp_pini"]


@pytest.mark.e2e_fast
def test_checkpoint_omits_never_set_fric_constants(ckp_stub):
    """1.26.3: the 22 fric_* constants nothing ever set are not written to the
    checkpoint (friclaw 3 here); fric_pc_L, which is set, still is. The
    constants are global attributes; variables are checked too."""
    import netCDF4
    assert len(CKP_DROPPED) == 22
    with netCDF4.Dataset(os.path.join(ckp_stub, "scratch", "checkpoint.r.nc")) as d:
        names = set(d.ncattrs()) | set(d.variables)
        friclaw = int(d.getncattr("friclaw")[0] if hasattr(d.getncattr("friclaw"), "__len__") else d.getncattr("friclaw"))
    assert friclaw == 3, f"stub case has friclaw {friclaw}, expected 3"
    assert "fric_pc_L" in names, "fric_pc_L missing from the checkpoint"
    assert not (names & set(CKP_DROPPED)), f"dropped names still written: {sorted(names & set(CKP_DROPPED))}"


@pytest.mark.e2e_fast
def test_checkpoint_ignores_extra_attributes_on_resume(ckp_stub):
    """A current-version checkpoint that also carries the 22 attributes dropped
    in 1.26.3 resumes: ckp_ad read mode fetches only the names it walks. This
    does NOT show that a pre-1.26.3 checkpoint resumes: the version check
    (src/netcdf_io.f90) refuses any checkpoint written by another version."""
    import netCDF4
    import numpy as np
    workdir = _ckp_copy(ckp_stub, "oldfric")
    with netCDF4.Dataset(os.path.join(workdir, "scratch", "checkpoint.r.nc"), "r+") as d:
        for nm in CKP_DROPPED:
            d.setncattr(nm, np.array([1.0e300]))
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write("par.nstep = 30\n")
    rc, out = _ckp_setup(workdir, "--force")
    assert rc == 0, f"case.setup --force exit {rc}\n{out[-3000:]}"
    rc, out = _ckp_run(["bash", "run.sh"], workdir, 600)
    assert rc == 0, f"resumed run.sh exit {rc}\n{out[-3000:]}"
    assert "resuming cycle" in out, f"run.sh did not resume:\n{out[:1500]}"


@pytest.mark.e2e_fast
def test_checkpoint_cycle_mismatch_exits_15(ckp_stub):
    import netCDF4
    import numpy as np
    workdir = _ckp_copy(ckp_stub, "mismatch")
    with netCDF4.Dataset(os.path.join(workdir, "scratch", "checkpoint.r.nc"), "r+") as d:
        assert int(np.ravel(d.getncattr("cycle"))[0]) == 1
        d.setncattr("cycle", np.array([2], dtype=np.int32))
    rc, out = _ckp_run(["bash", "run.sh"], workdir, 300)
    assert rc == 15, f"exit {rc}, expected 15\n{out[-2000:]}"
    assert "checkpoint mismatch in cycle" in out, out[-2000:]


@pytest.mark.e2e_fast
def test_checkpoint_stale_with_every_zero_aborts(ckp_stub):
    workdir = _ckp_copy(ckp_stub, "stale")
    model = os.path.join(workdir, "input", "model.txt")
    lines = open(model).read().splitlines()
    kept = [l for l in lines if not l.startswith("checkpoint_every")]
    assert len(kept) == len(lines) - 1, "model.txt has no checkpoint_every line to remove"
    with open(model, "w") as f:
        f.write("\n".join(kept) + "\n")
    # run.sh's own launcher line and flags: a plain mpirun can hang after the abort
    rc, out = _ckp_phase1(workdir, timeout=300)
    assert rc != 0, f"stale checkpoint with checkpoint_every 0 did not abort\n{out[-2000:]}"
    assert "stale checkpoint with par.checkpoint_every = 0" in out, out[-2000:]


def _ckp_edit_model_line(workdir, lineno, new):
    """Replace line `lineno` (1-based) of input/model.txt by `new`."""
    model = os.path.join(workdir, "input", "model.txt")
    lines = open(model).read().splitlines()
    lines[lineno - 1] = new
    with open(model, "w") as f:
        f.write("\n".join(lines) + "\n")


def _ckp_edit_nc_dc(workdir):
    import netCDF4
    with netCDF4.Dataset(os.path.join(workdir, "input", "on_fault_vars_input.nc"), "r+") as d:
        dc = d.variables["Dc"]
        v = dc[...]
        v[0, 0, 0] = v[0, 0, 0] * 1.01
        dc[...] = v


# (name, edit, field the refusal must name). Line numbers: model.txt as written
# by case.setup (24 nt_output_stress, 25 eqquasi_mode, 8 vp vs rho).
CKP_STALE_EDITS = [
    ("friction_Dc_input", lambda w: _ckp_edit_nc_dc(w), "onfault_input_hash"),
    ("material_rho", lambda w: _ckp_edit_model_line(w, 8, "6000.0  3464.0  2671.0"), "mat0"),
    ("nt_output_stress", lambda w: _ckp_edit_model_line(w, 24, "50"), "nt_output_stress"),
    ("eqquasi_mode", lambda w: _ckp_edit_model_line(w, 25, "2"), "eqquasi_mode"),
]


@pytest.mark.e2e_fast
@pytest.mark.parametrize("name,edit,field", CKP_STALE_EDITS, ids=[e[0] for e in CKP_STALE_EDITS])
def test_checkpoint_refused_when_constants_change(ckp_stub, name, edit, field):
    """A checkpoint written under other friction/material constants, output
    interval or run mode is refused: non-zero exit, message names the field."""
    workdir = _ckp_copy(ckp_stub, f"stale_{name}")
    sizes_before = os.path.getsize(os.path.join(workdir, "scratch", "checkpoint.r.nc"))
    edit(workdir)
    rc, out = _ckp_phase1(workdir, timeout=300)
    assert rc != 0, f"checkpoint accepted after editing {name}\n{out[-2000:]}"
    assert f"checkpoint mismatch in {field}" in out, out[-2000:]
    assert os.path.getsize(os.path.join(workdir, "scratch", "checkpoint.r.nc")) == sizes_before


@pytest.mark.e2e_fast
def test_checkpoint_nstep_may_differ_on_resume(ckp_stub):
    """Extending a run (par.nstep raised) is intended: only a note, no refusal."""
    workdir = _ckp_copy(ckp_stub, "nstep_note")
    _ckp_edit_model_line(workdir, 26, "25")
    rc, out = _ckp_phase1(workdir, timeout=300)
    assert rc == 0, out[-2000:]
    assert "note: nstep was" in out, out[-2000:]


@pytest.mark.e2e_fast
def test_rk45_integrator_runs_to_tmax_beside_the_existing_loop():
    """par.time_integrator = 2 (adaptive RK45, src/solveTimeLoopPETScDD.f90 rkStep)
    runs the C.RK45_ROW case (test.bp5.qdc.2000, par.solver = 4, dx = 4000 m, 2
    ranks) to par.tmax with the default par.rk_* tolerances, and par.time_integrator
    absent (= 1) runs the same case to the same time with the existing loop.

    Both stop on par.tmax (not on par.nstep), at the same final time; the value 1
    run prints no RK45 line; the value 2 log holds one RK45 line per accepted step
    and a summary whose accepted count is the number of global.dat rows, with at
    most 30 % of the attempts rejected. At the common final time the peak slip
    rate, the along-strike slip and the state variable of the two agree within
    C.RK45_TOL (measured there). The traction at rupture start and end
    (cplot_ruptarea_trac_slip.txt, columns 3 and 4) is recorded by value 2 at as
    many nodes as by value 1. Steps, operator products, seconds per step, set-up
    time and memory of both are printed and written to rk45_metrics.json."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 4 unavailable)")
    import math
    import netCDF4
    import numpy as np
    compset, over, lines = C.RK45_ROW
    nstep = int(re.search(r"par\.nstep = (\d+)", lines).group(1))
    log, g, nc, cp, perf = {}, {}, {}, {}, {}

    def grab(pat, text):
        m = re.search(pat, text)
        return float(m.group(1)) if m else None

    for name, extra in (("ti1", ""), ("ti2", "par.time_integrator = 2\n")):
        workdir = os.path.join(WORK_ROOT, "e2e.rk45." + name)
        e = C.env()
        shutil.rmtree(workdir, ignore_errors=True)
        subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                       cwd=str(ROOT), env=e, check=True, capture_output=True)
        udp = os.path.join(workdir, "user_defined_params.py")
        C.apply_overrides(udp, over)
        with open(udp, "a") as f:
            f.write(lines + extra)
        subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
        r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=900)
        assert r.returncode == 0, f"{name}: run.sh exit {r.returncode}\n{r.stdout[-3000:]}"
        with open(os.path.join(workdir, "log", "cycle0.log")) as f:
            log[name] = f.read()
        cyc = os.path.join(workdir, "result", "cycle0")
        g[name] = C.read_any(os.path.join(cyc, "global.dat"))
        with netCDF4.Dataset(os.path.join(cyc, "fault.r.nc")) as d:
            d.set_auto_mask(False)
            nc[name] = {v: np.asarray(d.variables[v][...], dtype=float) for v in ("slips", "state_variable")}
        cp[name] = np.loadtxt(os.path.join(cyc, "cplot_ruptarea_trac_slip.txt"), ndmin=2)
        perf[name] = {"version": json.load(open(os.path.join(cyc, "runInfo.json")))["version"],
                      "steps": len(g[name]),
                      "time_loop_s": grab(r"= Time loop\s+=\s+(\S+)", log[name]),
                      "seconds_per_step": grab(r"= Seconds per step\s+=\s+(\S+)", log[name]),
                      "factorization_s": grab(r"= Factorization\s+=\s+(\S+)", log[name]),
                      "operator_build_s": grab(r"EQ_S2T built sec\D*([0-9.Ee+-]+)", log[name]),
                      "peak_rss_mb_largest_rank": grab(r"largest rank, sum\s+=\s+(\S+)", log[name])}
    assert "RK45" not in log["ti1"], "the default integrator printed an RK45 line"
    assert "the run stops at par.tmax" in log["ti1"] and "the run stops at par.tmax" in log["ti2"]
    m = re.search(r"RK45 summary accepted=(\d+) rejected=(\d+) rejected_fraction=\s*(\S+) operator_products=(\d+) "
                  r"accepted_below_dt=(\d+)", log["ti2"])
    assert m, f"no RK45 summary in the value 2 log:\n{log['ti2'][-2000:]}"
    acc, rej, prod, below = int(m.group(1)), int(m.group(2)), int(m.group(4)), int(m.group(5))
    assert acc == len(g["ti2"]), f"RK45 accepted {acc} steps but global.dat holds {len(g['ti2'])} rows"
    assert len(re.findall(r"^RK45 step=", log["ti2"], re.M)) == len(g["ti2"])
    assert rej <= 0.3 * (acc + rej), f"{rej} of {acc + rej} attempted steps rejected"
    last = re.findall(r"^RK45 step=.*below_dt_total=(\d+)\s*$", log["ti2"], re.M)
    assert last and int(last[-1]) == below, "the per-step below_dt_total does not end at the summary's count"
    for name in ("ti1", "ti2"):
        assert len(g[name]) < nstep, f"{name}: stopped on par.nstep, not on par.tmax"
        assert abs(g[name][-1, 0] - C.RK45_TMAX) <= 1e-12 * C.RK45_TMAX, \
            f"{name}: final time {g[name][-1, 0]!r}, par.tmax {C.RK45_TMAX!r}"
    d = abs(math.log10(g["ti2"][-1, 1] / g["ti1"][-1, 1]))
    dslip = float(np.abs(nc["ti2"]["slips"] - nc["ti1"]["slips"]).max() / np.abs(nc["ti1"]["slips"]).max())
    dstate = float(np.abs(nc["ti2"]["state_variable"] - nc["ti1"]["state_variable"]).max()
                   / np.abs(nc["ti1"]["state_variable"]).max())
    ntr = {name: [int(np.count_nonzero(cp[name][:, k])) for k in (2, 3)] for name in cp}
    perf["ti1"]["operator_products"] = 2 * len(g["ti1"])
    perf["ti2"].update(operator_products=prod, accepted=acc, rejected=rej, accepted_below_dt=below)
    rec = {"tmax_s": C.RK45_TMAX, "peak_slip_rate": {n: float(g[n][-1, 1]) for n in g},
           "log10_peak_slip_rate": d, "slip": dslip, "state": dstate,
           "nodes_with_traction_at_rupture_start_end": ntr, "runs": perf}
    with open(os.path.join(WORK_ROOT, "e2e.rk45.ti2", "rk45_metrics.json"), "w") as f:
        json.dump(rec, f, indent=1)
    print("\nRK45 beside the existing loop: " + json.dumps(rec))
    assert perf["ti1"]["version"] == perf["ti2"]["version"]
    assert d <= C.RK45_TOL["log10_peak_slip_rate"], \
        (f"peak slip rate at t = {C.RK45_TMAX} s: value 1 {g['ti1'][-1, 1]!r}, value 2 {g['ti2'][-1, 1]!r}, "
         f"|log10 ratio| {d:.4f} > {C.RK45_TOL['log10_peak_slip_rate']}")
    assert dslip <= C.RK45_TOL["slip"], f"along-strike slip differs by {dslip:.4f} of its largest value"
    assert dstate <= C.RK45_TOL["state"], f"state variable differs by {dstate:.4f} of its largest value"
    # Measured (v1.26.1 and v1.26.2 gate runs): ti1 [496, 0] and ti2 [496, 0], i.e. the
    # same count at rupture start and none at rupture end in this short run. Equal
    # counts is the claim; the start count must be nonzero so 0 == 0 cannot pass.
    assert ntr["ti1"][0] > 0, f"value 1 recorded no rupture-start traction: {ntr['ti1']}"
    assert ntr["ti1"] == ntr["ti2"], \
        f"traction at rupture start/end recorded at {ntr['ti1']} nodes by value 1 and {ntr['ti2']} by value 2"


# Combinations par.time_integrator = 2 and par.tmax do not support: each stops
# with its message; none falls back to the default integrator.
# id -> (compset, parameter lines, stage that must fail, message, MPI error code or None).
RK45_REFUSALS = {
    "bp8": ("test.bp8.qdc.gs.10", "par.solver = 4\npar.time_integrator = 2\n", "run",
            "par.time_integrator = 2 (RK45) supports bp 5 and 7 only", 511),
    "solver3": ("test.bp5.qdc.2000", "par.solver = 3\npar.time_integrator = 2\n", "run",
                "par.time_integrator = 2 (RK45) needs par.solver = 4", 511),
    "tmax_solver1": ("test.bp5.qdc.2000", "par.solver = 1\npar.tmax = 1.0\n", "run",
                     "par.tmax is honoured by par.solver = 3 and 4 only", 511),
    "value3": ("test.bp5.qdc.2000", "par.solver = 4\npar.time_integrator = 3\n", "setup",
               "par.time_integrator must be 1 (existing loop) or 2 (RK45)", None),
    "xi_gamma": ("test.bp5.qdc.2000", "par.solver = 4\npar.time_integrator = 2\npar.xi_gamma = 0.25\n", "setup",
                 "par.time_integrator = 2 (RK45) does not apply par.xi_gamma", None),
}


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(RK45_REFUSALS))
def test_rk45_unsupported_combination_fails_loudly(case):
    """BP8 with par.time_integrator = 2, value 2 with a solver other than 4, and
    par.tmax with solver 1 end run.sh with a nonzero exit, the refusal's message
    and MPI error code 511, before any operator is built; a value other than 1 or
    2 is refused by case.setup. The solver's guard (src/eqquasi.f90) runs before
    any PETSc branch, so these run on every build."""
    compset, extra, stage, message, code = RK45_REFUSALS[case]
    workdir = os.path.join(WORK_ROOT, "e2e.rk45_refuse." + case)
    e = C.env()
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(os.path.join(workdir, "user_defined_params.py"), "a") as f:
        f.write(extra + "par.HPC_ncpu = 2\npar.nstep = 3\n")
    s = subprocess.run(["./case.setup"], cwd=workdir, env=e, capture_output=True, text=True)
    if stage == "setup":
        assert s.returncode != 0, f"{case}: case.setup accepted the value"
        assert message in s.stdout + s.stderr, f"{case}: case.setup failed without '{message}'\n{s.stderr[-2000:]}"
        return
    assert s.returncode == 0, f"{case}: case.setup failed\n{s.stderr[-2000:]}"
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=600)
    log_path = os.path.join(workdir, "log", "cycle0.log")
    out = r.stdout + r.stderr + (open(log_path).read() if os.path.exists(log_path) else "")
    assert r.returncode != 0, f"{case}: run.sh exit 0, the combination was accepted"
    assert message in out, f"{case}: exit {r.returncode} without '{message}'\n{out[-2000:]}"
    assert re.search(rf"[Ee]rrorcode:?\s*{code}\b", out), f"{case}: no MPI error code {code}\n{out[-2000:]}"
    assert "EQ_S2T built sec" not in out, f"{case}: the operator was built before the refusal"


# Run-time stops of par.time_integrator = 2 and the trial-stage rejection, on the
# C.RK45_ROW case. PETSC_OPTIONS -eq_rk_plant_508 <n> (test hook, rkStep): stage 4
# of attempt k is given a non-compressive effective normal stress, for every k
# that is a multiple of n (n > 0) or every k >= -n (n < 0).
# id -> (par.nstep, PETSC_OPTIONS, run must succeed, message, MPI error code or None).
RK45_PATHS = {
    # par.nstep runs out before par.tmax: an incomplete run, not a result.
    "nstep_exhausted": (5, "", False, "steps ran out at t =", 513),
    # one planted trial stage in seven: the attempt is rejected, the run completes.
    "trial_508_rejected": (2000, "-eq_rk_plant_508 7", True,
                           "RK45: step rejected, effective normal stress not compressive at a trial stage", None),
    # every attempt from the third: the step shrinks until it no longer advances the time.
    "trial_508_at_minimum_step": (2000, "-eq_rk_plant_508 -3", False, "no step size avoids it. Stopping (code 508)", 508),
    # every second attempt: half of the attempts are rejected.
    "rejected_fraction": (2000, "-eq_rk_plant_508 2", False, "attempted steps were rejected (more than 30 %)", 514),
}


@pytest.mark.e2e_fast
@pytest.mark.parametrize("case", sorted(RK45_PATHS))
def test_rk45_stops_and_trial_stage_rejection(case):
    """par.time_integrator = 2: par.nstep running out before par.tmax ends run.sh
    with a nonzero exit and code 513; a non-compressive effective normal stress at
    a trial stage rejects the attempt and the run still reaches par.tmax, without
    the code-508 banner; the same at every attempt stops with code 508 once the
    step no longer advances the time; more than 30 % of at least 50 attempts
    rejected stops with code 514."""
    if not _binary_has_petsc():
        pytest.skip("this binary was built without PETSc (par.solver = 4 unavailable)")
    nstep, options, succeeds, message, code = RK45_PATHS[case]
    compset, over, lines = C.RK45_ROW
    workdir = os.path.join(WORK_ROOT, "e2e.rk45_path." + case)
    e = C.env()
    if options:
        e["PETSC_OPTIONS"] = options
    shutil.rmtree(workdir, ignore_errors=True)
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), workdir, compset],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    udp = os.path.join(workdir, "user_defined_params.py")
    C.apply_overrides(udp, over)
    with open(udp, "a") as f:
        f.write(lines + f"par.time_integrator = 2\npar.nstep = {nstep}\n")
    subprocess.run(["./case.setup"], cwd=workdir, env=e, check=True, capture_output=True)
    r = subprocess.run(["bash", "run.sh"], cwd=workdir, env=e, capture_output=True, text=True, timeout=900)
    log_path = os.path.join(workdir, "log", "cycle0.log")
    out = r.stdout + r.stderr + (open(log_path).read() if os.path.exists(log_path) else "")
    assert message in out, f"{case}: exit {r.returncode} without '{message}'\n{out[-3000:]}"
    if succeeds:
        assert r.returncode == 0, f"{case}: run.sh exit {r.returncode}\n{out[-3000:]}"
        assert "EFFECTIVE NORMAL STRESS IS NO LONGER COMPRESSIVE" not in out, \
            f"{case}: a trial stage printed the code-508 banner"
        m = re.search(r"RK45 summary accepted=(\d+) rejected=(\d+)", out)
        assert m and int(m.group(2)) >= 1, f"{case}: no rejected step in the summary\n{out[-2000:]}"
        g = C.read_any(os.path.join(workdir, "result", "cycle0", "global.dat"))
        assert abs(g[-1, 0] - C.RK45_TMAX) <= 1e-12 * C.RK45_TMAX, f"{case}: final time {g[-1, 0]!r}"
        print(f"\n{case}: accepted {m.group(1)}, rejected {m.group(2)}")
    else:
        assert r.returncode != 0, f"{case}: run.sh exit 0\n{out[-3000:]}"
        assert re.search(rf"[Ee]rrorcode:?\s*{code}\b", out), f"{case}: no MPI error code {code}\n{out[-2000:]}"
        assert not os.path.exists(os.path.join(workdir, "result", "cycle0", "runInfo.json")), \
            f"{case}: a stopped run left a runInfo.json"
