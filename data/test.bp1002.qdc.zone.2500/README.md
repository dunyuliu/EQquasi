# test.bp1002.qdc.zone.2500 gold: first reference, regression lock only

First reference for the e2e case `test.bp1002.qdc.zone.2500` (ref name `cycle0`): the
BP1002 step-over with the VW patch held fixed in area and distance from the step-over
and unequal segments (A 57.5 km, B 102.5 km). **A regression lock, not validated against
any independent oracle**; no physical claim is made. Frozen under the owner's 2026-11-26
decision 3b (go as suggested).

## What it is

101 steps (`par.nstep = 101`, `par.nt_out = 100`, `par.xi = 0.015`, every parameter as
the compset ships) on **1 MPI rank** (`par.HPC_ncpu = 1`, the only override). One rank
is the documented way to generate a reference (`docs/user/running-a-case.md`: a
multi-rank run is only reproducible to round-off). The e2e harness runs the case with
override `{}`, so the gate run (3 ranks) is compared against this 1-rank reference at
the multi-rank tolerance, never bit for bit.

Step-count mismatch, flagged and not fixed: the comment in `tests/e2e/cases.py` called
this a "full" cycle at about 1.3x bp1002's cost, but the compset runs 101 steps (about
2 min on 1 rank, 5356 elements); the reference matches what the harness runs.

## Source

- Run: `runs/20261203_c52_zone/case/result/cycle0/` (29 files), 2026-12-03.
- Binary: `runs/20261203_c52_stranger/EQquasi/bin/eqquasi-1.25.0`, built from source
  commit 4cb94e1 (version 1.25.0; `runInfo.json` records it).
- `user_defined_params.py` is the run's `case/user_defined_params.py`.
- Copy rule: the same as `data/test.stepover.qdc.1000/cycle0`. Every file a comparison
  category reads is kept, plus `runInfo.json`, `tdyna.txt`, `currentcycle.txt`,
  `p1output.txt`, `p2output.txt`. 25 files copied.
- Excluded: `disp.00001.nc` (the step-101 `disp.*.nc` is the one the other 101-step
  references keep), `disp.r.nc` (whole-displacement restart, no reader),
  `eqquasi.mesh.{coor,ien,nsmp}.nc` (whole-mesh numbering, no reference comparison
  reads it). `fault.r.nc` is kept, as in every other reference.

## Provenance (rule 8)

First reference, not a replacement (rule 8b does not apply). Decided under the owner's
2026-12-02 delegation to the conductor. Undo: revert the commit that adds this
directory. The md5 of each file equals the md5 of its source file.

| file | md5 |
|---|---|
| cplot_EQquasi.txt | e66e4d925722b2ae7894bcf048d35d28 |
| cplot_ft2_EQquasi.txt | 9427e442dfeb4cd65b5b19ae80faedc8 |
| cplot_ft2_ruptarea_trac_slip.txt | aa34c712125f4a5980007542571c1565 |
| cplot_ruptarea_trac_slip.txt | d41fa90f1ccbba6520d3b54eee2a96fb |
| currentcycle.txt | b026324c6904b2a9cb4b88d6d61c81d1 |
| disp.00101.nc | 55b5cff0c44906ecfc395c117894de46 |
| fault.00001.nc | ff9a6442fa399319b2baa4b285d9dba7 |
| fault.00101.nc | be1fb7d5ed99ec07b15d18b87638b434 |
| fault.r.nc | be1fb7d5ed99ec07b15d18b87638b434 |
| fltst_ft2_strk000dp010.txt | c0ac5ae66fcdb5df205998c6b808ee57 |
| fltst_ft2_strk-002dp002.txt | d7bce1158cf076130a29aa880502b038 |
| fltst_ft2_strk002dp017.txt | ba588f2fdcdf403f5064a709fcfb6b3e |
| fltst_strk000dp010.txt | 06a6261f7b1f55d44177d14d590461a2 |
| fltst_strk-002dp002.txt | 1d9b4e8a69deaed0d038fd84c1b2ffcb |
| fltst_strk002dp017.txt | 25135f2cd1bbfd29f5836fed38a5e5d2 |
| global.dat | 87fdd51fa0470ed134aa0b32a75ec56f |
| p1output.txt | cd12d287167bab016b9d1ea0fb1450d6 |
| p2output.txt | 4dc508212418fd92c98ae06fc6f7fb1d |
| peak_sliprate_per_fault.dat | f08f48c427189fdf299601e416bfbc8a |
| runInfo.json | 2f6aabfe0289f2f0eafec84bd6fa6b9a |
| srfst_strk000st005dp000.txt | 7ea89c609c0821e95cfd3dd24d111880 |
| srfst_strk000st005dp-010.txt | af8ae0c1639a5e04e2b1c706171cb3b7 |
| srfst_strk-010st010dp000.txt | e0b4db9bfb4704e6e977aafb11cb9d19 |
| tdyna.txt | 4f5ca30f7a00d6224d1ce65765830a44 |
| user_defined_params.py | deb8d04f54392028b39dd0ce6f428016 |
