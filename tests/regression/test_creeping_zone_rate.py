"""The creeping zone must slide at load_slip_rate whatever the node masses are.

faulting.f90 splits a fault node pair's slip rate between its two sides by
mass: the master side takes mslav/(mmast+mslav) of it and the slave side
mmast/(mmast+mslav), so the relative rate is the slip rate itself. Through
v1.24.15 the branch that drives the creeping zone (the sides and the bottom of
the rate-and-state region) used mslav on both sides:

    slipratemast =  v_trial*mslav/(mmast+mslav)
    sliprateslav = -v_trial*mslav/(mmast+mslav)      ! wrong

which makes the relative rate 2*v_trial*mslav/(mmast+mslav). That equals
v_trial only when the two masses are equal, as on a vertical fault in a mesh
symmetric about it, so BP5, BP7 and BP8 never showed it. On a dipping fault
the masses differ and the creeping zone slid at a fraction of the loading
rate, while fault.*.nc still reported slip_rate = load_slip_rate there.
"""

import re

from conftest import read, strip_fortran_comments


def test_slip_rate_is_split_by_the_opposite_mass_on_each_side():
    src = strip_fortran_comments(read("src/faulting.f90")).replace(" ", "").lower()
    mast = re.findall(r"slipratemast=(.+)", src)
    slav = re.findall(r"sliprateslav=(.+)", src)
    assert len(mast) == len(slav) >= 2, (
        "expected a master and a slave assignment in both the frictional and "
        f"the creeping branch of faulting.f90, found {len(mast)} and {len(slav)}"
    )
    for rhs in mast:
        assert rhs == "(v_trial)*mslav/(mmast+mslav)", f"slipratemast = {rhs}"
    for rhs in slav:
        assert rhs == "-(v_trial)*mmast/(mmast+mslav)", f"sliprateslav = {rhs}"
