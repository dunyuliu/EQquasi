"""Contract for the second reference set, data/xigamma.<compset>/ (board row 6).

The constant-xi sets under data/<compset>/ stay the default oracle and are not
touched. A data/xigamma.<compset>/ directory records one run pair at 1 rank:
the compset as shipped (ctrl) and the same compset with per-node time stepping
(par.xi_gamma = pi/4, par.xi = 0.1 as the cap, node). It holds a provenance
README.md, params.txt (the exact lines appended to user_defined_params.py) and
comparison.csv (steps, run time, simulated time, peak station slip rate, event
onset). The e2e tier does not run these sets; this test is their reader: each
set must exist, be complete, and say which version produced it.
"""

import csv
import math
import re

import pytest

from conftest import ROOT

# Sets landed so far. Adding a set means adding its name here and its
# directory in the same PR; a directory not listed fails the first test, a
# listed name without a directory fails the second.
SETS = [
    "test.stepover.qdc.1000",
    "test.bp5.qdc.2000",
    "test.bp5.qdc.dip90.2000",
    "test.bp7.qdc.a.10",
    "test.bp8.qdc.gs.10",
    "test.stepover.qdc.con.1000",
    "bp1002.qdc.2500",
    "bp5.qdc.kink.2000",
]

HEADER = ["label", "mode", "steps", "sim_time_s", "loop_s", "s_per_step",
          "peak_station_slip_rate_ms", "onset_vcross_1e-3_s", "exit_reason",
          "version", "final_max_slip_rate_ms"]
XI_GAMMA = "par.xi_gamma = 0.7853981633974483"   # pi/4


def test_every_xigamma_directory_is_listed():
    found = sorted(p.name[len("xigamma."):]
                   for p in (ROOT / "data").glob("xigamma.*") if p.is_dir())
    assert found == sorted(SETS)


@pytest.mark.parametrize("name", SETS)
def test_set_is_complete_and_readable(name):
    d = ROOT / "data" / f"xigamma.{name}"
    assert (ROOT / "data" / name).is_dir(), f"constant-xi counterpart data/{name} is missing"
    for f in ("README.md", "params.txt", "comparison.csv"):
        assert (d / f).is_file(), f"{d}/{f} is missing"
    assert not list(d.glob("*.nc")), "a netCDF snapshot in a comparison set is out of scope"

    rows = list(csv.reader((d / "comparison.csv").open()))
    assert rows[0] == HEADER
    body = {r[1]: dict(zip(HEADER, r)) for r in rows[1:]}
    assert sorted(body) == ["ctrl", "node"], "need exactly one ctrl and one node row"

    for mode, r in body.items():
        assert r["label"], mode
        assert int(r["steps"]) > 0, mode
        for k in ("sim_time_s", "loop_s", "s_per_step", "peak_station_slip_rate_ms",
                  "final_max_slip_rate_ms"):
            v = float(r[k])
            assert math.isfinite(v) and v > 0, (mode, k, r[k])
        if r["onset_vcross_1e-3_s"]:
            assert float(r["onset_vcross_1e-3_s"]) > 0
        assert r["exit_reason"], mode
    assert body["ctrl"]["version"] == body["node"]["version"]

    params = (d / "params.txt").read_text()
    node_part = params.split("[ctrl]")[1].split("[node]")
    ctrl_lines, node_lines = node_part[0], node_part[1]
    assert "par.HPC_ncpu = 1" in ctrl_lines and "par.HPC_ncpu = 1" in node_lines
    assert XI_GAMMA in node_lines and "par.xi = 0.1\n" in node_lines
    assert "xi_gamma" not in ctrl_lines

    readme = (d / "README.md").read_text()
    version = body["node"]["version"]
    assert version in readme, "README must name the binary version that produced the set"
    for field in ("source run directory", "md5"):
        assert field in readme, f"README lacks the provenance field '{field}'"
    assert re.search(r"[0-9a-f]{32}", readme), "README carries no md5"
