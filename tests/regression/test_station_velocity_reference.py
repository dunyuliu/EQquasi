"""Committed off-fault station references: velocity is d(displacement)/dt over
the step taken (1.24.13 fix, references regenerated under rule 8b).

Before the fix the solver loops divided the nodal displacement change by the
NEXT step's size, so with a variable step every free-node velocity in srfst_*
was off by (next dt)/(this dt). The three references below were frozen with
that bug (row 1 off by 1.950 on bp5 and dip90) and had no check that would
have caught it. This test needs no binary: it reads each reference's own
displacement and velocity columns and applies the same rounding-aware
comparison the e2e test uses (tests/e2e/cases.py station_velocity_ratio).

Each reference must have a varying step, otherwise the old and the new
divisor give the same file and the test could not tell them apart. The bp7
reference is the forced-step case: its step grows within the 101 steps.
"""

import glob
import os
import sys

import numpy as np
import pytest

from conftest import ROOT

sys.path.insert(0, os.path.join(str(ROOT), "tests", "e2e"))
import cases as C  # noqa: E402

REFERENCES = (
    "data/test.bp5.qdc.2000/cycle0-step101-fast",
    "data/test.bp5.qdc.dip90.2000/cycle0",
    "data/test.bp7.qdc.a.10/cycle0-step101-fast",
)


@pytest.mark.parametrize("ref", REFERENCES)
def test_reference_station_velocity_is_displacement_change_over_the_step_taken(ref):
    files = sorted(glob.glob(os.path.join(str(ROOT), ref, "srfst_strk*.txt")))
    assert files, f"{ref} holds no srfst_strk files"
    n_tight = 0
    varied = False
    for f in files:
        t = np.loadtxt(f)[:, 0]
        varied = varied or np.diff(t).max() > 1.5 * np.diff(t).min()
        worst, worst_norm, tight = C.station_velocity_ratio(f)
        assert worst_norm <= 1.0, (
            f"{f}: velocity disagrees with d(disp)/dt by {worst:.3e} "
            f"({worst_norm:.2f}x the rounding allowance)")
        n_tight += tight
    assert varied, f"{ref}: the step never varied, so the divisor is untested"
    assert n_tight > 0, f"{ref}: no entry is tight enough to tell the divisors apart"
