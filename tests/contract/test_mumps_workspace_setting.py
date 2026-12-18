"""MUMPS workspace ICNTL(14) = 100 is set in all three solver paths.

SOURCE-ORDER CHECK, NOT A RUN CHECK. It reads src/solveTimeLoopMUMPS.f90,
solveTimeLoopPETSc.f90 and solveTimeLoopPETScDD.f90 (comments stripped) and
asserts the setting exists, with value 100, at the place it can take effect:

* MUMPS path: `mumps_par%ICNTL(14) = 100` after the JOB=-1 `call DMUMPS`
  (init resets ICNTL to defaults) and before the JOB=4 factorization call.
* PETSc paths: since step 5 both loops take the KSP chain from ddDriver's
  `defaultSetupKSP` (solveTimeLoopPETScDD.f90); the second test below pins that
  solver 2 binds it before its KSPSetUp. `-mat_mumps_icntl_14` is set to '100' after
  PCFactorSetMatSolverType and before KSPSetFromOptions (which reads it),
  and KSPSetUp (the factorization) comes after.

It cannot prove the factorization used 100: a run check needs the solver to
print INFOG/ICNTL(14) (e.g. mumps_par%ICNTL(14) after JOB=4, or
-mat_mumps_icntl_14 echoed by -mat_view/-ksp_view) and a test to grep it.
That is a src/ change, so it is the owner's decision.
"""

import re

import pytest

from conftest import read, strip_fortran_comments


def _pos(code, pattern, after=0):
    m = re.compile(pattern, re.I).search(code, after)
    assert m, f"pattern not found after offset {after}: {pattern}"
    return m.start()


def test_mumps_path_sets_icntl14_after_init_and_before_factorization():
    code = strip_fortran_comments(read("src/solveTimeLoopMUMPS.f90"))
    init_job = _pos(code, r"mumps_par%JOB\s*=\s*-1\b")
    init_call = _pos(code, r"call\s+DMUMPS\s*\(\s*mumps_par\s*\)", init_job)
    setting = _pos(code, r"mumps_par%ICNTL\(14\)\s*=\s*100\b", init_call)
    fact_job = _pos(code, r"mumps_par%JOB\s*=\s*4\b", init_call)
    fact_call = _pos(code, r"call\s+DMUMPS\s*\(\s*mumps_par\s*\)", fact_job)
    assert init_call < setting < fact_job < fact_call, (
        f"order init {init_call}, ICNTL(14)=100 {setting}, JOB=4 {fact_job}, factorize {fact_call}")


@pytest.mark.parametrize("path,setup", [
    ("src/solveTimeLoopPETScDD.f90", r"call\s+KSPSetUp\s*\(\s*ksp"),
])
def test_petsc_path_sets_icntl14_100_between_solver_type_and_setup(path, setup):
    code = strip_fortran_comments(read(path))
    solver = _pos(code, r"call\s+PCFactorSetMatSolverType\s*\(\s*pc\s*,\s*MATSOLVERMUMPS")
    setting = _pos(code, r"call\s+PetscOptionsSetValue\s*\([^)]*'-mat_mumps_icntl_14'\s*,\s*'100'", solver)
    from_opts = _pos(code, r"call\s+KSPSetFromOptions\s*\(\s*ksp", setting)
    setup_at = _pos(code, setup, from_opts)
    assert solver < setting < from_opts < setup_at, (
        f"{path}: order solver type {solver}, icntl_14=100 {setting}, "
        f"KSPSetFromOptions {from_opts}, KSPSetUp {setup_at}")


def test_solver2_binds_the_driver_ksp_chain_before_kspsetup():
    """Solver 2 holds no KSP chain of its own: it calls the driver's setupKSP, which the test above orders."""
    code = strip_fortran_comments(read("src/solveTimeLoopPETSc.f90"))
    assert not re.search(r"call\s+PCFactorSetMatSolverType|call\s+KSPCreate|'-mat_mumps_icntl_14'", code, re.I)
    # The chain bound is ddDriverDefault's (board 22f): another driver type
    # allocated into drv would carry another KSP chain past the check above.
    kinds = re.findall(r"allocate\s*\(\s*(\w+)\s*::\s*drv\s*\)", code, re.I)
    # Board 22s: Fortran names are case-insensitive, so compare as the findall matched.
    assert [k.lower() for k in kinds] == ["dddriverdefault"], \
        f"drv allocated as {kinds}, expected exactly ['ddDriverDefault'] (any case)"
    alloc = _pos(code, r"allocate\s*\(\s*ddDriverDefault\s*::\s*drv\s*\)")
    bound = _pos(code, r"call\s+drv%setupKSP\s*\(\s*Amat\s*,\s*ksp\s*,\s*pc\s*\)", alloc)
    setup_at = _pos(code, r"call\s+KSPSetUp\s*\(\s*ksp", bound)
    assert alloc < bound < setup_at


def _enclosing_body(code, at):
    """Text of the subroutine that holds offset `at`, from its header to `at`."""
    heads = [m for m in re.finditer(r"^[ \t]*(?:recursive\s+)?subroutine\s+(\w+)", code, re.I | re.M)
             if m.start() < at]
    assert heads, f"no subroutine header before offset {at}"
    head = heads[-1]
    body = code[head.start():at]
    assert not re.search(r"\bend\s+subroutine\b", body, re.I), (
        f"offset {at} is not inside subroutine {head.group(1)} (it ended before); nesting not handled")
    return head.group(1), body


def test_distributed_loop_binds_the_driver_ksp_chain_before_its_kspsetup():
    """Board 22h: every KSPSetUp in the distributed loop file is preceded, inside
    its own subroutine, by `call drv%setupKSP(Amat, ksp, pc)`. Scoped to the
    enclosing subroutine, so a setupKSP call elsewhere in the file cannot pass it."""
    code = strip_fortran_comments(read("src/solveTimeLoopPETScDD.f90"))
    setups = [m.start() for m in re.finditer(r"call\s+KSPSetUp\s*\(\s*ksp", code, re.I)]
    assert setups, "no call KSPSetUp(ksp, ...) in src/solveTimeLoopPETScDD.f90"
    missing = []
    for at in setups:
        name, body = _enclosing_body(code, at)
        if not re.search(r"call\s+drv%setupKSP\s*\(\s*Amat\s*,\s*ksp\s*,\s*pc\s*\)", body, re.I):
            missing.append(name)
    assert not missing, f"KSPSetUp without a preceding call drv%setupKSP(Amat, ksp, pc) in: {missing}"
