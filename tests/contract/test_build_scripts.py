"""Guards for the build and install path.

Every assertion here corresponds to a defect that was hit for real while
following the README to run BP5 on a host without system MUMPS.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

from conftest import ROOT, read


def test_install_script_parses():
    """install.eqquasi.sh must at least be syntactically valid bash."""
    r = subprocess.run(["bash", "-n", str(ROOT / "install.eqquasi.sh")],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_install_script_local_branch_is_reachable():
    """`elif [ $MACHINE == "local"]` (no space before ]) made the branch dead.

    bash -n does not catch it: it parses, then fails at runtime because the
    test operand becomes the literal string `local]`. Guard the shape instead.
    """
    src = read("install.eqquasi.sh")
    assert '"local"]' not in src, \
        'missing space before "]" in the local-machine test: the branch never fires'
    assert "[!" not in src, \
        'missing space after "[": the file-existence test never fires'


def test_install_script_local_branch_actually_selects():
    """Drive the real conditional shape and confirm 'local' is selected."""
    src = read("install.eqquasi.sh")
    m = re.search(r'elif \[(.*?)\]; then\s*\n\s*MUMPS_LIB_DIR=', src)
    assert m, "could not locate the local-machine branch condition"
    cond = m.group(1)
    r = subprocess.run(
        ["bash", "-c", f'MACHINE=local; if [{cond}]; then echo HIT; else echo MISS; fi'],
        capture_output=True, text=True)
    assert r.stdout.strip() == "HIT", \
        f"local branch not selected for MACHINE=local: {r.stdout!r} {r.stderr!r}"


def test_install_script_mkdir_bin_is_idempotent():
    """`mkdir bin` failed on every rerun after the first install."""
    src = read("install.eqquasi.sh")
    assert re.search(r"\bmkdir\s+bin\b(?!\S)", src) is None or "mkdir -p bin" in src, \
        "use `mkdir -p bin` so reinstalling does not fail"
    assert "mkdir -p bin" in src


def test_install_script_reports_build_failure():
    """The install script had no `set -e`, so a failed build was silent."""
    src = read("install.eqquasi.sh")
    assert ("make ||" in src) or ("set -e" in src), \
        "a failing `make` must abort or report, not fall through to `mv`"


def test_install_script_removes_stale_objects_before_make():
    """A failed `-m local` build left netcdf_io.o (gfortran 11, netCDF-Fortran
    4.5.4); the next `-m conda-linux` install reused it against 4.6.4 and the
    binary crashed reading on_fault_vars_input.nc (issue #65).
    """
    src = read("install.eqquasi.sh")
    m = re.search(r"\n\s*cd src\n(.*?)\n\s*make \|\|", src, re.S)
    assert m, "could not locate the `cd src ... make ||` build step"
    assert re.search(r"^\s*rm -f \*\.o \*\.mod\s*$", m.group(1), re.M), \
        "remove *.o and *.mod between `cd src` and `make`"


def test_makefile_local_scalapack_comes_from_local_mumps():
    """install.mumps.sh builds ScaLAPACK/BLACS into mumps/build/local/lib.

    The `local` target pointed at the system -lscalapack-openmpi instead, which
    by definition is absent on a host that needed a local MUMPS build.
    """
    src = "\n".join(ln for ln in read("src/makefile").splitlines()
                     if not ln.lstrip().startswith("#"))
    local_block = src.split("else ifeq ($(SYSTEM), local)")[1].split("else ifeq")[0]
    assert "-lscalapack-openmpi" not in local_block, \
        "the local target must not depend on a system scalapack"
    assert "-lscalapack" in local_block and "-lblacs" in local_block


def test_makefile_mpi_wrapper_resolves_to_a_real_executable():
    """mpif90.openmpi is broken on some hosts; the makefile must not hardcode it.

    Whether a working MPI Fortran compiler exists is a property of the host, not
    of this repository, so skip where none is installed rather than reporting a
    repo defect.
    """
    import pytest
    if not (shutil.which("mpif90") or shutil.which("mpif90.openmpi")):
        pytest.skip("no MPI Fortran wrapper on this host")
    src = read("src/makefile")
    assert "MPIFC" in src, "expected a probed MPI compiler wrapper"
    m = re.search(r"MPIFC\s*:=\s*\$\(shell (.*)\)\n", src)
    assert m, "could not find the MPIFC probe"
    r = subprocess.run(["bash", "-c", m.group(1)], capture_output=True, text=True)
    picked = r.stdout.strip()
    assert picked, "MPI wrapper probe produced nothing"
    assert shutil.which(picked), f"probe picked {picked!r}, which is not on PATH"
    # And it must actually work, not merely exist.
    r2 = subprocess.run([picked, "-show"], capture_output=True, text=True)
    assert r2.returncode == 0, f"{picked} exists but fails to run: {r2.stderr}"


def test_binary_on_disk_is_built_from_the_current_source():
    """bin/eqquasi's version must match what src/globalvar.f90 declares.

    This is the fast-tier copy of the same check e2e makes before running a
    benchmark, and it is here because the e2e one only speaks after a 14-minute
    run. On 2026-08-12 a whole session of BP1002 step-over work -- runs,
    numbers quoted in a deck, and a part-generated reference -- was produced
    against a 1.7.0 binary while src declared 1.10.0, across commits that
    changed the multi-fault fault-node engine that case exercises. The e2e
    tier had been failing on exactly this and nobody read it in time.

    A stale binary is silent by construction: comparisons pass, because the
    oracle was frozen from the same stale build. Catch it in seconds, on the
    tier that runs on every push.
    """
    import pytest
    sys.path.insert(0, str(ROOT / "tests" / "e2e"))
    from cases import binary_version, declared_version, installed_binary

    declared = declared_version()
    assert declared, "EQQUASI_VERSION not found in src/globalvar.f90"
    found = installed_binary()
    if found is None:
        # Rule 3a: a skip here makes a gate run void. The tier that needs the
        # binary builds it first (CI builds before the fast tier).
        pytest.fail(f"no bin/eqquasi-{declared}: build it first "
                    f"(bash install.eqquasi.sh -m <machine>); a gate run "
                    f"without the binary is void, not green")
    binary = Path(found)

    # Share the e2e tier's implementation rather than paraphrasing it. The two
    # copies had drifted into different semantics -- one matched the version as
    # a substring, the other tokenised it; one failed on an unreadable binary,
    # the other passed silently -- so "the check passes" meant different things
    # depending on which tier you asked.
    try:
        built = binary_version(str(binary))
    except Exception as exc:
        pytest.fail(f"could not read bin/eqquasi's version ({exc}); a binary "
                    f"of unknown provenance cannot be trusted to have been "
                    f"built from this source.")
    # Source newer than binary: same version string, different code. The
    # version comparison below cannot see it.
    src_dir = ROOT / "src"
    newest = max(((f.stat().st_mtime, f.name) for f in src_dir.iterdir()
                  if f.suffix in (".f90", ".F90") or f.name == "makefile"),
                 default=(0.0, ""))
    if newest[0] and binary.stat().st_mtime < newest[0]:
        import datetime as dt
        fmt = lambda t: dt.datetime.fromtimestamp(t).strftime("%Y-%m-%d %H:%M")
        pytest.fail(
            f"bin/eqquasi was built {fmt(binary.stat().st_mtime)} but "
            f"src/{newest[1]} was modified {fmt(newest[0])}. Both report "
            f"{declared}, so comparing versions cannot detect this. "
            f"Rebuild: bash install.eqquasi.sh -m <host>")

    assert built == declared, (
        f"bin/eqquasi reports {built}, but src/globalvar.f90 declares "
        f"{declared}. Every result and reference produced from it describes "
        f"older code. Rebuild: bash install.eqquasi.sh -m <host>   "
        f"(utig, ubuntu, conda-linux, ...)")


# Board 22v: conftest stops a session that selects a build test without its
# build env, in seconds instead of after the ~75 min e2e_fast sweep.
INSTALL_TEST = "test_install_script_produces_a_working_binary"
REFUSAL_TEST = "test_slip_to_traction_refused_on_a_build_without_petsc"


def _fake_conda_prefix(tmp_path, header=True, mpif90_mode=0o755):
    (tmp_path / "bin").mkdir()
    (tmp_path / "include").mkdir()
    mpif90 = tmp_path / "bin" / "mpif90"
    mpif90.write_text("#!/bin/sh\n")
    mpif90.chmod(mpif90_mode)
    if header:
        (tmp_path / "include" / "dmumps_struc.h").write_text("")
    return str(tmp_path)


def test_build_env_check_requires_machine_for_the_install_test():
    from conftest import build_env_problems
    problems = build_env_problems({}, {INSTALL_TEST})
    assert len(problems) == 1 and problems[0].startswith("MACHINE is unset"), problems


def test_build_env_check_refuses_conda_linux_without_an_activated_env():
    from conftest import build_env_problems
    problems = build_env_problems({"MACHINE": "conda-linux"}, {INSTALL_TEST})
    assert len(problems) == 1 and "CONDA_PREFIX is empty" in problems[0], problems


def test_build_env_check_names_the_missing_mumps_header(tmp_path):
    from conftest import build_env_problems
    prefix = _fake_conda_prefix(tmp_path, header=False)
    problems = build_env_problems({"MACHINE": "conda-linux", "CONDA_PREFIX": prefix}, {INSTALL_TEST})
    assert len(problems) == 1 and problems[0].startswith(
        str(Path(prefix) / "include" / "dmumps_struc.h")), problems


def test_build_env_check_passes_an_activated_conda_env(tmp_path):
    from conftest import BUILD_TESTS, build_env_problems
    prefix = _fake_conda_prefix(tmp_path)
    assert build_env_problems({"MACHINE": "conda-linux", "CONDA_PREFIX": prefix}, set(BUILD_TESTS)) == []


def test_build_env_check_names_a_non_executable_mpif90(tmp_path):
    """Board 22z: install.eqquasi.sh tests `-x $CONDA_PREFIX/bin/mpif90`, so a
    present but non-executable mpif90 fails the build and must fail the check."""
    from conftest import build_env_problems
    prefix = _fake_conda_prefix(tmp_path, mpif90_mode=0o644)
    problems = build_env_problems({"MACHINE": "conda-linux", "CONDA_PREFIX": prefix}, {INSTALL_TEST})
    assert problems == [f"{Path(prefix) / 'bin' / 'mpif90'} is not executable (CONDA_PREFIX={prefix})"], problems


def test_build_env_check_keys_the_refusal_test_to_conda_linux_whatever_machine_says():
    """Board 22w: the refusal test compiles MACHINE=conda-linux itself, so
    MACHINE=ubuntu does not excuse a missing env."""
    from conftest import build_env_problems
    problems = build_env_problems({"MACHINE": "ubuntu"}, {REFUSAL_TEST})
    assert len(problems) == 1 and "CONDA_PREFIX is empty" in problems[0], problems


def test_build_env_check_does_not_require_machine_for_the_refusal_test(tmp_path):
    """Board 22w: the refusal test never reads MACHINE."""
    from conftest import build_env_problems
    prefix = _fake_conda_prefix(tmp_path)
    assert build_env_problems({"CONDA_PREFIX": prefix}, {REFUSAL_TEST}) == []


def test_build_env_check_does_not_check_conda_for_a_non_conda_install():
    from conftest import build_env_problems
    assert build_env_problems({"MACHINE": "ubuntu"}, {INSTALL_TEST}) == []


def test_build_env_check_refuses_a_name_that_is_not_a_build_test():
    import pytest
    from conftest import build_env_problems
    with pytest.raises(ValueError, match="not build tests"):
        build_env_problems({"MACHINE": "ubuntu"}, {"test_renamed_build"})


def test_every_build_test_name_is_collected_from_tests_e2e(tmp_path):
    """Board 22aa: conftest selects the build tests by name, so a rename would
    silently disable its env check. Collect tests/e2e for real (with an env
    that passes the check, so collection is not stopped) and require each name."""
    import os
    from conftest import BUILD_TESTS
    env = dict(os.environ, MACHINE="conda-linux", CONDA_PREFIX=_fake_conda_prefix(tmp_path))
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        "--collect-only", "-m", "e2e or not e2e",   # addopts deselects e2e
                        str(ROOT / "tests" / "e2e")],
                       cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=120)
    out = r.stdout + r.stderr
    assert r.returncode == 0, f"collecting tests/e2e exited {r.returncode}:\n{out[-2000:]}"
    collected = {ln.split("::")[-1].split("[")[0] for ln in r.stdout.splitlines() if "::" in ln}
    assert len(collected) > len(BUILD_TESTS), f"collection listed {sorted(collected)}:\n{out[-2000:]}"
    missing = sorted(set(BUILD_TESTS) - collected)
    assert not missing, f"BUILD_TESTS names not collected from tests/e2e (renamed?): {missing}"


def test_session_selecting_a_build_test_without_env_stops_before_any_test():
    """No MACHINE in the env: pytest must exit nonzero at collection with the
    fix in its message, and run nothing (the 22v sweep ran 144 cases first)."""
    import os
    env = {k: v for k, v in os.environ.items() if k not in ("MACHINE", "CONDA_PREFIX")}
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        "-m", "e2e_fast", "-k", "install_script",
                        str(ROOT / "tests" / "e2e" / "test_clean_build.py")],
                       cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=120)
    out = r.stdout + r.stderr
    assert r.returncode == 4, f"exit {r.returncode}, want 4 (pytest.exit):\n{out[-2000:]}"
    assert "MACHINE is unset" in out and "conda activate eqquasi-petsc" in out, out[-2000:]
    assert " passed" not in out and " failed" not in out, out[-2000:]


def test_session_selecting_the_refusal_test_with_machine_ubuntu_stops_naming_conda_prefix():
    """Board 22w: MACHINE=ubuntu, no env activated, only the refusal test
    selected: the session stops at collection (exit 4) naming CONDA_PREFIX.
    --collect-only still runs the check, and keeps a defeated check from
    running the refusal test itself (a build and a run, ~100 s)."""
    import os
    env = {k: v for k, v in os.environ.items() if k != "CONDA_PREFIX"}
    env["MACHINE"] = "ubuntu"
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        "--collect-only", "-m", "e2e_fast", "-k", "refused",
                        str(ROOT / "tests" / "e2e" / "test_benchmarks.py")],
                       cwd=str(ROOT), env=env, capture_output=True, text=True, timeout=120)
    out = r.stdout + r.stderr
    assert r.returncode == 4, f"exit {r.returncode}, want 4 (pytest.exit):\n{out[-2000:]}"
    assert "CONDA_PREFIX is empty" in out and REFUSAL_TEST in out, out[-2000:]
    assert " passed" not in out and " failed" not in out, out[-2000:]
