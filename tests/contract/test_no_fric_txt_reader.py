"""fric.txt is not an input: friction comes from on_fault_vars_input.nc.

The old `readfric` subroutine had no caller and was deleted. These guards keep
a fric.txt reader from creeping back and keep compsets from requiring the file.
"""

import re

from conftest import ROOT, compset_dirs, strip_fortran_comments


def fortran_sources():
    return sorted((ROOT / "src").glob("*.f90"))


def test_guards_see_the_sources_and_compsets():
    srcs = [p.name for p in fortran_sources()]
    assert srcs and "read_input.f90" in srcs, f"src glob found {srcs}"
    sets = [d.name for d in compset_dirs()]
    assert sets and "test.bp5.qdc.2000" in sets, f"compset_dirs found {sets}"


def test_no_readfric_in_src():
    offenders = [p.name for p in fortran_sources()
                 if re.search(r"readfric", strip_fortran_comments(p.read_text()), re.I)]
    assert not offenders, f"readfric reappeared in {offenders}"


def test_no_fric_txt_reader_in_src():
    offenders = [p.name for p in fortran_sources()
                 if re.search(r"fric\.txt", strip_fortran_comments(p.read_text()), re.I)]
    assert not offenders, f"src opens or inquires fric.txt in {offenders}"


def test_no_compset_requires_fric_txt():
    offenders = [str(p.relative_to(ROOT)) for d in compset_dirs()
                 for p in d.rglob("*")
                 if p.is_file() and (p.name == "fric.txt"
                                     or "fric.txt" in p.read_text(errors="ignore"))]
    assert not offenders, f"compset files require or ship fric.txt: {offenders}"
