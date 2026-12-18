"""Shared fixtures and helpers for the EQquasi regression suite.

These tests are static/structural: they run in seconds and need no MPI, no
MUMPS and no simulation output. They exist so that every defect found by hand
has a mechanical guard, per PROJECT_RULES.md.

Run with:  python3 -m pytest tests/ -v
"""

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent


def read(relpath):
    return (ROOT / relpath).read_text()


def compset_dirs():
    """Every compset/<name>/ directory holding a user_defined_params.py."""
    base = ROOT / "compset"
    return sorted(
        d for d in base.iterdir()
        if d.is_dir() and (d / "user_defined_params.py").is_file()
    )


def strip_fortran_comments(text):
    """Drop full-line and trailing Fortran comments, and commented-out blocks."""
    out = []
    for line in text.splitlines():
        stripped = line.lstrip()
        if stripped.startswith("!"):
            continue
        # A '!' outside a quoted string starts a comment.
        depth = None
        for i, ch in enumerate(line):
            if ch in "'\"":
                if depth is None:
                    depth = ch
                elif depth == ch:
                    depth = None
            elif ch == "!" and depth is None:
                line = line[:i]
                break
        out.append(line)
    return "\n".join(out)


def strip_python_comments(text):
    out = []
    for line in text.splitlines():
        if line.lstrip().startswith("#"):
            continue
        out.append(line)
    return "\n".join(out)


def par_attributes_read_by(script_relpath):
    """Every `par.<name>` referenced by a script, comments removed."""
    src = strip_python_comments(read(script_relpath))
    return set(re.findall(r"\bpar\.([A-Za-z_][A-Za-z0-9_]*)", src))


def load_case_params(case):
    """Execute compset/<case>/user_defined_params.py and return its `par`.

    The case files do `from defaultParameters import parameters`, which lives in
    scripts/, and they build par.on_fault_vars at import time. Executing rather
    than parsing is the point: the guard must see the array the run will
    actually use, including any values computed in the loop.
    """
    import importlib.util
    import sys

    path = ROOT / "compset" / case / "user_defined_params.py"
    if not path.is_file():
        raise FileNotFoundError(path)

    added = [str(ROOT / "scripts"), str(path.parent)]
    sys.path[:0] = added
    # A previously loaded case would otherwise be returned from the cache.
    stale = sys.modules.pop("user_defined_params", None)
    # Importing must not leave __pycache__/ behind in compset/<case>/:
    # create.newcase copies that directory's contents file by file, so a stray
    # subdirectory there aborts case creation.
    dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location("user_defined_params", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod.par
    finally:
        sys.dont_write_bytecode = dont_write
        sys.modules.pop("user_defined_params", None)
        if stale is not None:
            sys.modules["user_defined_params"] = stale
        for p in added:
            if p in sys.path:
                sys.path.remove(p)


# Board 22v: the tests that compile the solver. A sweep started from a shell
# without the build env ran 144 other cases for ~75 min before these two
# failed on src/makefile:114 (MACHINE=conda-linux with CONDA_PREFIX empty)
# and install.eqquasi.sh:86 (no $CONDA_PREFIX/bin/mpif90).
# Board 22w: each test maps to the MACHINE its compile uses. None means the
# session's $MACHINE (install.eqquasi.sh -m $MACHINE); the refusal test always
# compiles conda-linux (it builds only when the installed binary has PETSc,
# which only conda-linux builds; the check is keyed to the build it may do).
# Board 22aa: tests/contract/test_build_scripts.py pins these names against
# what pytest collects from tests/e2e, so a rename cannot disable the check.
BUILD_TESTS = {"test_install_script_produces_a_working_binary": None,
               "test_slip_to_traction_refused_on_a_build_without_petsc": "conda-linux"}
BUILD_ENV_FIX = ("export MACHINE=conda-linux; conda activate eqquasi-petsc "
                 "(from a bash script, load conda's shell hook first: see the "
                 "Build section of CLAUDE.md)")


def build_env_problems(environ, selected):
    """What the compile of each build test in `selected` would trip on, read
    from `environ`; empty when nothing is missing. A test keyed to None needs
    MACHINE (rule 9); a conda-linux compile reads an executable mpif90
    (install.eqquasi.sh tests -x) and the MUMPS header from the activated env."""
    import os
    unknown = sorted(set(selected) - set(BUILD_TESTS))
    if unknown:
        raise ValueError(f"not build tests: {unknown}; BUILD_TESTS has {sorted(BUILD_TESTS)}")
    problems = []
    machines = set()
    for name in sorted(selected):
        machine = BUILD_TESTS[name] or environ.get("MACHINE", "")
        if not machine:
            problems.append(f"MACHINE is unset ({name} builds with -m $MACHINE)")
            continue
        machines.add(machine)
    if "conda-linux" not in machines:
        return problems
    prefix = environ.get("CONDA_PREFIX", "")
    if not prefix:
        return problems + ["a selected build compiles MACHINE=conda-linux but CONDA_PREFIX "
                           "is empty (no env activated)"]
    mpif90 = os.path.join(prefix, "bin", "mpif90")
    header = os.path.join(prefix, "include", "dmumps_struc.h")
    if not os.path.exists(mpif90):
        problems.append(f"{mpif90} is missing (CONDA_PREFIX={prefix})")
    elif not os.access(mpif90, os.X_OK):
        problems.append(f"{mpif90} is not executable (CONDA_PREFIX={prefix})")
    if not os.path.exists(header):
        problems.append(f"{header} is missing (CONDA_PREFIX={prefix})")
    return problems


def pytest_collection_finish(session):
    """Stop the whole session before the first test when a build test is
    selected and its build env is missing (rule 3a: fail, never skip)."""
    import os
    import pytest
    names = {getattr(i, "originalname", None) or i.name for i in session.items}
    selected = names.intersection(BUILD_TESTS)
    if not selected:
        return
    problems = build_env_problems(os.environ, selected)
    if problems:
        pytest.exit("build env missing for " + ", ".join(sorted(selected))
                    + ": " + "; ".join(problems) + ". Fix: " + BUILD_ENV_FIX, returncode=4)


def pytest_collection_modifyitems(config, items):
    """Tag each test with the tier it lives in, so -m unit/contract/... works."""
    import pathlib as _pl
    for item in items:
        tier = _pl.Path(str(item.fspath)).parent.name
        if tier in ("unit", "contract", "regression", "e2e"):
            item.add_marker(tier)
