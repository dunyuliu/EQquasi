"""par.dt_cfl_factor: the base time-step CFL factor (dt = min(f*dx/vpmax, f*400/vpmax)).

Default 0.5 is today's value: case.setup writes no new model.txt line, the
Fortran default is 0.5, and the dt expression is used only in read_input.f90.
A non-default value is written as one keyword line; bad values and RK45 are
refused loudly (no fallback)."""

import os
import re
import subprocess

import pytest

from conftest import ROOT, read


def _make_case(tmp_path, extra=""):
    case = tmp_path / "case"
    e = dict(os.environ, EQQUASIROOT=str(ROOT))
    subprocess.run([str(ROOT / "scripts" / "create.newcase"), str(case), "test.bp5.qdc.2000"],
                   cwd=str(ROOT), env=e, check=True, capture_output=True)
    with open(case / "user_defined_params.py", "a") as f:
        f.write(extra)
    r = subprocess.run(["python3", "./case.setup"], cwd=case, env=e, capture_output=True, text=True)
    return case, r


def test_fortran_default_is_half_and_dt_uses_it():
    gv = re.sub(r"!.*", "", read("src/globalvar.f90"))
    assert re.search(r"dt_cfl_factor\s*=\s*0\.5d0", gv)
    ri = re.sub(r"!.*", "", read("src/read_input.f90"))
    assert "dt = min(dt_cfl_factor*dx/vpmax, dt_cfl_factor*400.0d0/vpmax)" in ri
    assert "0.5d0*dx/vpmax" not in ri
    # the factor is used for dt only in read_input.f90 (library_output.f90 only records it in runInfo.json)
    others = [p for p in (ROOT / "src").glob("*.f90")
              if p.name not in ("read_input.f90", "globalvar.f90", "library_output.f90")]
    assert not [p.name for p in others if "dt_cfl_factor" in p.read_text()]


def test_default_writes_no_keyword(tmp_path):
    case, r = _make_case(tmp_path)
    assert r.returncode == 0, r.stderr[-1500:]
    assert "dt_cfl_factor" not in (case / "input" / "model.txt").read_text()
    # explicit 0.5 is the same file
    (tmp_path / "b").mkdir()
    case2, r2 = _make_case(tmp_path / "b", "par.dt_cfl_factor = 0.5\n")
    assert r2.returncode == 0
    assert (case2 / "input" / "model.txt").read_text() == (case / "input" / "model.txt").read_text()


def test_non_default_writes_one_keyword_line(tmp_path):
    case, r = _make_case(tmp_path, "par.dt_cfl_factor = 0.25\n")
    assert r.returncode == 0, r.stderr[-1500:]
    txt = (case / "input" / "model.txt").read_text().splitlines()
    assert [l for l in txt if l.startswith("dt_cfl_factor")] == ["dt_cfl_factor  0.25"]


@pytest.mark.parametrize("extra", [
    "par.dt_cfl_factor = float('nan')\n", "par.dt_cfl_factor = float('inf')\n",
    "par.dt_cfl_factor = 0.0\n", "par.dt_cfl_factor = -0.1\n", "par.dt_cfl_factor = 0.6\n",
    "par.dt_cfl_factor = 0.25\npar.time_integrator = 2\npar.solver = 4\n",
])
def test_bad_values_refused(tmp_path, extra):
    _, r = _make_case(tmp_path, extra)
    assert r.returncode != 0
    assert "dt_cfl_factor" in r.stdout + r.stderr


def test_reader_refuses_malformed_line_with_code_515():
    ri = read("src/read_input.f90")
    assert "dt_cfl_factor" in ri and ri.count("stop 515") == 2
    assert "| 515 |" in read("docs/user/troubleshooting.md")
