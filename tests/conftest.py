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
BUILD_TESTS = ("test_install_script_produces_a_working_binary",
               "test_slip_to_traction_refused_on_a_build_without_petsc")
BUILD_ENV_FIX = ("export MACHINE=conda-linux; conda activate eqquasi-petsc "
                 "(from a bash script, load conda's shell hook first: see the "
                 "Build section of CLAUDE.md and docs/user/getting-started.md)")


def build_env_problems(environ):
    """What the build tests' compile would trip on, read from `environ`; empty
    when nothing is missing. MACHINE is required (rule 9); for conda-linux the
    compile reads mpif90 and the MUMPS header from the activated env."""
    import os
    machine = environ.get("MACHINE", "")
    if not machine:
        return ["MACHINE is unset"]
    if machine != "conda-linux":
        return []
    prefix = environ.get("CONDA_PREFIX", "")
    if not prefix:
        return ["MACHINE=conda-linux but CONDA_PREFIX is empty (no env activated)"]
    need = [os.path.join(prefix, "bin", "mpif90"),
            os.path.join(prefix, "include", "dmumps_struc.h")]
    return [f"{p} is missing (CONDA_PREFIX={prefix})" for p in need if not os.path.exists(p)]


def pytest_collection_finish(session):
    """Stop the whole session before the first test when a build test is
    selected and its build env is missing (rule 3a: fail, never skip)."""
    import os
    import pytest
    names = {getattr(i, "originalname", None) or i.name for i in session.items}
    if not names.intersection(BUILD_TESTS):
        return
    problems = build_env_problems(os.environ)
    if problems:
        pytest.exit("build env missing for " + ", ".join(sorted(names.intersection(BUILD_TESTS)))
                    + ": " + "; ".join(problems) + ". Fix: " + BUILD_ENV_FIX, returncode=4)


def pytest_collection_modifyitems(config, items):
    """Tag each test with the tier it lives in, so -m unit/contract/... works."""
    import pathlib as _pl
    for item in items:
        tier = _pl.Path(str(item.fspath)).parent.name
        if tier in ("unit", "contract", "regression", "e2e"):
            item.add_marker(tier)
