"""Guards for the two undocumented contracts that couple Python to Fortran.

1. model.txt is positional and unlabelled: scripts/case.setup writes N lines
   and src/read_input.f90 reads them back in exactly that order. Inserting a
   line in one place and not the other silently shifts every later parameter.
   PROJECT_RULES.md rule 4.

2. The on-fault variables travel through on_fault_vars_input.nc by NAME on the
   netCDF side but land in fric(<magic index>, node, fault) on the Fortran
   side. The index mapping is duplicated with no single source of truth.
   PROJECT_RULES.md rule 5.
"""

import re

from conftest import read, strip_fortran_comments, strip_python_comments


def model_txt_write_count():
    """Number of lines scripts/case.setup writes into model.txt."""
    src = strip_python_comments(read("scripts/case.setup"))
    body = src.split("def create_model_input_file")[1].split("\ndef ")[0]
    return len(re.findall(r'f\.write\(', body))


def model_txt_read_count():
    """Number of records src/read_input.f90 reads from unit 1002."""
    src = strip_fortran_comments(read("src/read_input.f90"))
    # Anchor on the unit, not the filename: read_input.f90 opens
    # trim(inputDir)//'model.txt' since the solver reads from input/, and a
    # literal-filename split silently matched nothing after that change.
    body = src.split("unit = 1002")[1].split("close(1002)")[0]
    # Count whole-line reads too: the normal-stress caps record is consumed
    # with read(1002,'(A)') so a pre-caps model.txt can be detected without
    # eating the faultgeom line that follows (rule 4). It is still exactly
    # one record against case.setup's one caps write. backspace() would
    # OVER-count if counted -- it un-reads -- and is deliberately excluded:
    # the backspace happens only on files where the caps record is absent,
    # and this contract counts the fully-written modern file.
    return (len(re.findall(r"read\(1002,\*", body))
            + len(re.findall(r"read\(1002,'\(A\)'", body)))


def test_model_txt_write_and_read_counts_agree():
    w, r = model_txt_write_count(), model_txt_read_count()
    assert w == r, (
        f"scripts/case.setup writes {w} model.txt lines but "
        f"src/read_input.f90 reads {r}. model.txt is positional: a mismatch "
        "shifts every subsequent parameter silently."
    )


def test_netcdf_on_fault_variable_names_agree_between_writer_and_reader():
    """case.setup creates the variables; netcdf_io.f90 looks them up by name."""
    py = strip_python_comments(read("scripts/case.setup"))
    written = set(re.findall(r"createVariable\(\s*'([^']+)'", py))
    written -= {"dip", "strike"}  # coordinate variables, not on-fault fields

    f90 = strip_fortran_comments(read("src/netcdf_io.f90"))
    body = f90.split("subroutine netcdf_read_on_fault(")[1].split("end subroutine")[0]
    read_names = set(re.findall(r'nf90_inq_varid\(ncid,\s*"([^"]+)"', body))

    assert written == read_names, (
        "on_fault_vars_input.nc variable names disagree.\n"
        f"  written by case.setup but not read: {sorted(written - read_names)}\n"
        f"  read by netcdf_io.f90 but not written: {sorted(read_names - written)}"
    )


def test_fric_indices_used_by_the_reader_are_within_the_allocated_array():
    """fric is allocated as fric(100, nftmx, ntotft)."""
    alloc = read("src/eqquasi.f90")
    m = re.search(r"fric\((\d+),\s*nftmx", alloc)
    assert m, "could not find the fric allocation"
    nfric = int(m.group(1))

    used = set()
    for path in ("src/faulting.f90", "src/netcdf_io.f90", "src/library_output.f90",
                 "src/porepressure.f90", "src/meshgen.f90"):
        try:
            src = strip_fortran_comments(read(path))
        except FileNotFoundError:
            continue
        used.update(int(n) for n in re.findall(r"\bfric\((\d+)\s*,", src))

    over = sorted(i for i in used if i > nfric)
    assert not over, f"fric() indices {over} exceed the allocated first dimension {nfric}"


def test_fltsta_indices_are_within_the_allocated_array():
    """fltsta is allocated as fltsta(<n>, nstep, nonmx) and indexed by magic number."""
    alloc = read("src/eqquasi.f90")
    m = re.search(r"fltsta\((\d+),\s*nstep", alloc)
    assert m, "could not find the fltsta allocation"
    n = int(m.group(1))

    used = set()
    for path in ("src/faulting.f90", "src/library_output.f90"):
        src = strip_fortran_comments(read(path))
        used.update(int(x) for x in re.findall(r"\bfltsta\((\d+)\s*,", src))

    over = sorted(i for i in used if i > n)
    assert not over, (
        f"fltsta() indices {over} exceed the allocated first dimension {n}. "
        "Writing past it is out-of-bounds; reading past it returns garbage."
    )


def test_globaldat_indices_are_within_the_allocated_array():
    alloc = read("src/eqquasi.f90")
    m = re.search(r"globaldat\((\d+),\s*nstep", alloc)
    assert m, "could not find the globaldat allocation"
    n = int(m.group(1))

    used = set()
    for path in ("src/solveTimeLoopMUMPS.f90", "src/library_output.f90", "src/onFaultHelpers.f90"):
        src = strip_fortran_comments(read(path))
        found = {int(x) for x in re.findall(r"\bglobaldat\((\d+)\s*,", src)}
        # recordStepGlobaldat writes the per-step columns for all three loops
        # (board 22a); a scan that finds none there checks nothing.
        if path == "src/onFaultHelpers.f90":
            assert found, f"{path}: no literal globaldat(<n>, ...) index found; the step writes moved"
        used.update(found)

    over = sorted(i for i in used if i > n)
    assert not over, \
        f"globaldat() indices {over} exceed the allocated first dimension {n}"


def test_all_faulting_accumulators_are_initialised():
    """Uninitialised stack memory leaked into global.dat and the pma printout.

    faulting declares seven automatic accumulator arrays but originally zeroed
    only three. momrate_arr, momRateVW and ma_bar_ku_arr are written only inside
    the frictional branch, so every fault node in the creeping / no-slip region
    contributed whatever was on the stack to sum(momrate_arr) and
    maxval(ma_bar_ku_arr). The symptom was a constant ~-3.1e304 in global.dat
    column 3, printed as '-0.3145234+305' because E15.7 cannot hold a three
    digit exponent.

    The regression oracle cannot catch this: it only compares fault.*.nc.
    """
    src = strip_fortran_comments(read("src/faulting.f90"))
    decl = re.search(r"real \(kind = dp\) :: (ma_bar_ku_arr.*?)\n\n", src, re.S)
    assert decl, "could not find the accumulator declaration block"
    declared = {
        m.group(0).split("(", 1)[0]
        for m in re.finditer(r"\w+\((?:[^()]|\([^()]*\))*\)", decl.group(1))
        if "nftnd" in m.group(0)
    }
    assert declared, "no accumulator arrays parsed"

    body = src.split("real (kind = dp) :: ma_bar_ku_arr")[1]
    initialised = set(re.findall(r"^\s*(\w+)\s*=\s*0\.0d0\s*$", body, re.M))

    missing = declared - initialised
    assert not missing, (
        f"these faulting accumulators are never zeroed: {sorted(missing)}. "
        "Any fault node that skips the frictional branch will contribute "
        "uninitialised memory to the totals."
    )


def test_benchmark_file_parsing_is_not_reimplemented_per_script():
    """One parser for benchmark output files, in scripts/seasio.py.

    Six scripts had each grown their own "strip, skip #, try float(tok[0])" loop.
    They agreed on the load-bearing subtlety -- a data row is one whose FIRST
    token parses as a number, because field names like slip_2 and x2 contain
    digits -- but six copies is six chances to get it wrong, and one of them
    (plotDomainSweep.py) had already drifted to globbing the wrong extension.
    """
    import glob
    import os
    import re
    from conftest import ROOT

    offenders = []
    for path in glob.glob(os.path.join(str(ROOT), "scripts", "*")):
        if os.path.isdir(path) or os.path.basename(path) == "seasio.py":
            continue
        try:
            src = open(path).read()
        except (UnicodeDecodeError, IsADirectoryError):
            continue
        if "float(tok[0])" in src or re.search(r"float\([a-z]+\.split\(\)\[0\]\)", src):
            offenders.append(os.path.basename(path))
    assert not offenders, (
        f"{offenders} reimplement benchmark-file parsing; import read_table, "
        f"read_rows, read_array or read_profile from seasio instead."
    )


def test_fdc_quasi_static_phase_runs_until_rupture():
    """Mode 2 hardcoded nstep = 30000 over par.nstep: an fdc cycle that had
    not ruptured by then (a two-fault step-over, 460 simulated years) ended
    with no way to run longer, and its state went to the dynamic code as if
    it were a rupture. nstep stays a cap of at least 30000 that par.nstep
    can raise, and reaching it in mode 2 is reported in the log.
    """
    src = strip_fortran_comments(read("src/read_input.f90"))
    m = re.search(r"if \(eqquasi_mode == 2\) then\s*\n\s*nstep\s*=\s*(.*)\n", src)
    assert m, "could not locate the mode-2 nstep block in read_input.f90"
    assert re.fullmatch(r"max\(nstep,\s*\d+\)\s*", m.group(1)), \
        f"mode 2 must keep a larger input nstep, got `nstep = {m.group(1)}`"
    # The exit-reason and warning logic is shared (onFaultHelpers.writeRunMetadata, refactor step 2).
    for f in ("src/solveTimeLoopMUMPS.f90", "src/solveTimeLoopPETSc.f90", "src/solveTimeLoopPETScDD.f90"):
        assert "call writeRunMetadata(" in strip_fortran_comments(read(f)), f"{f}: must call writeRunMetadata"
    body = strip_fortran_comments(read("src/onFaultHelpers.f90")).split("'nstep_reached'")[1]
    body = body.split("end subroutine")[0]
    assert re.search(r"if \(eqquasi_mode == 2\) then\s*\n\s*write\(\*,\*\) 'WARNING",
                     body), "writeRunMetadata: mode 2 reaching nstep must warn"


def test_time_integrator_one_is_the_default_and_the_only_value_a_compset_uses():
    """par.time_integrator = 1, the loop every reference result was made with,
    stays the default at each place a default lives (defaultParameters.py, the
    Fortran module, and read_input.f90 for a model.txt without the line); no
    compset selects another value; par.tmax defaults to off. Values other than
    1 and 2 are refused by case.setup and by the solver, and value 2 refuses
    every combination it does not support instead of falling back."""
    from conftest import ROOT

    py = read("scripts/defaultParameters.py")
    assert re.search(r"^\s*time_integrator\s*=\s*1\s*(#|$)", py, re.M)
    assert re.search(r"^\s*tmax\s*=\s*0\.0\s*(#|$)", py, re.M)
    gv = strip_fortran_comments(read("src/globalvar.f90"))
    assert "integer (kind=4) :: time_integrator = 1" in gv
    assert "real (kind=dp) :: tmax = 0.0d0" in gv
    ri = strip_fortran_comments(read("src/read_input.f90"))
    body = ri.split("index(adjustl(capsLine), 'time_integrator') == 1")
    assert len(body) == 2, "read_input.f90 no longer reads a 'time_integrator' keyword line"
    assert \
        "time_integrator = 1\n" in body[0][-200:], \
        "the default before the optional model.txt line is no longer 1"
    assert "(time_integrator /= 1 .and. time_integrator /= 2)" in body[1]
    setup = strip_python_comments(read("scripts/case.setup"))
    assert "if par.time_integrator not in (1, 2):" in setup
    assert 'f.write("time_integrator  " + str(int(par.time_integrator))' in setup
    assert 'f.write("tmax  " + repr(float(par.tmax))' in setup

    users = [str(p.relative_to(ROOT)) for p in sorted((ROOT / "compset").rglob("*"))
             if p.is_file() and p.suffix in (".py", ".txt", ".md", "")
             and "time_integrator" in p.read_text(errors="replace")]
    assert not users, f"a compset sets par.time_integrator (the default must stay the only value in use): {users}"

    main = strip_fortran_comments(read("src/eqquasi.f90"))
    guard = main.split("if (time_integrator == 2 .and. (")[1].split("call MPI_ABORT(MPI_COMM_WORLD, 511, IERR)")[0]
    for cond in ("sol_op /= 4", "(bp /= 5 .and. bp /= 7)", "(friclaw /= 3 .and. friclaw /= 4)",
                 "fric_pc_L > 0.0d0", "icstart /= 1", "xi_gamma > 0.0d0"):
        assert cond in guard, f"par.time_integrator = 2 no longer refuses {cond}"
    loop = strip_fortran_comments(read("src/solveTimeLoopPETScDD.f90"))
    assert loop.count("if (time_integrator == 2) then") == 2, \
        "the RK45 branch must enter the time loop at exactly two places (the step and its record)"
    # Both integrators count their far-field accumulations into cons: the round-off
    # bound of ddS2tApply (4*eps*s2t_far_nacc, floor 1e-12) scales with the count.
    assert loop.count("s2t_far_nacc = s2t_far_nacc + 1") == 2, \
        "the existing loop and rkStep must each count one far-field accumulation per step"
    step = loop.split("subroutine rkStep")[1].split("end subroutine rkStep")[0]
    assert "s2t_far_nacc = s2t_far_nacc + 1" in step.split("rkAcc = rkAcc + 1")[1], \
        "rkStep must count the accumulation of an accepted step only"
    for other in ("src/solveTimeLoopMUMPS.f90", "src/solveTimeLoopPETSc.f90", "src/faulting.f90", "src/fric.f90"):
        assert "time_integrator" not in read(other), f"{other} must not depend on par.time_integrator"


def test_rk45_tolerances_are_parameters_with_no_compiled_default():
    """par.rk_rtol, par.rk_atol_slip, par.rk_atol_state and par.rk_safety exist in
    defaultParameters.py, are written by case.setup for par.time_integrator = 2
    (which refuses par.xi_gamma > 0 there), and are read by read_input.f90, which
    stops (510) when value 2 lacks one: the Fortran module holds no usable
    tolerance (-1 = not set). The time loop stops when par.nstep runs out before
    par.tmax (513) and when more than 30 % of the attempted steps are rejected."""
    keys = ("rk_rtol", "rk_atol_slip", "rk_atol_state", "rk_safety")
    py = read("scripts/defaultParameters.py")
    for key in keys:
        m = re.search(rf"^\s*{key}\s*=\s*([0-9.eE+-]+)\s*#", py, re.M)
        assert m and float(m.group(1)) > 0.0, f"defaultParameters.py has no positive default for par.{key}"
    setup = strip_python_comments(read("scripts/case.setup"))
    assert 'for key in ("rk_rtol", "rk_atol_slip", "rk_atol_state", "rk_safety"):' in setup
    assert "does not apply par.xi_gamma" in setup
    gv = strip_fortran_comments(read("src/globalvar.f90"))
    assert "rk_rtol = -1.0d0, rk_atol_slip = -1.0d0, rk_atol_state = -1.0d0, rk_safety = -1.0d0" in gv, \
        "the Fortran module must not hold a usable RK45 tolerance"
    loop = strip_fortran_comments(read("src/solveTimeLoopPETScDD.f90"))
    for old in ("RK45_RTOL", "RK45_ATOL_SLIP", "RK45_ATOL_STATE", "RK45_SAFETY"):
        assert old not in gv and old not in loop, f"the compiled-in constant {old} is back"
    ri = strip_fortran_comments(read("src/read_input.f90"))
    assert "(/ 'rk_rtol      ', 'rk_atol_slip ', 'rk_atol_state', 'rk_safety    ' /)" in ri
    need = ri.split("if (time_integrator == 2 .and. (minval(rkVal) <= 0.0d0 .or. rk_safety > 1.0d0)) then")
    assert len(need) == 2 and "stop 510" in need[1][:500], \
        "read_input.f90 no longer stops when par.time_integrator = 2 lacks an rk_* line"
    assert "if (time_integrator == 2 .and. tmax > 0.0d0 .and. stoptag /= 1) then" in loop
    assert "call MPI_ABORT(MPI_COMM_WORLD, 513, IERR)" in loop
    codes = [int(c) for f in ("src/solveTimeLoopPETScDD.f90", "src/eqquasi.f90", "src/faulting.f90")
             for c in re.findall(r"MPI_ABORT\(MPI_COMM_WORLD, (\d+), IERR\)", read(f), re.I)]
    assert codes and all(c % 256 for c in codes), \
        "an MPI_ABORT code that is a multiple of 256 exits with status 0: run.sh would report success"
    assert "if (rkAcc + rkRej >= 50 .and. dble(rkRej) > 0.3d0*dble(rkAcc + rkRej)) then" in loop
    chk = strip_fortran_comments(read("src/faulting.f90")).split("subroutine check_effective_normal")[1]
    assert "if (rkTrialFlag >= 1) then" in chk and "stop 508" in chk
