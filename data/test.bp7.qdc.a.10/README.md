# BP7-QD

SEAS benchmark problem 7, quasi-dynamic. Description:
[SEAS_BP7_May2023rev.pdf](https://strike.scec.org/cvws/seas/download/SEAS_BP7_May2023rev.pdf)

## The nucleation is prescribed, off-centre, and lives in the Fortran

This is the thing to know before reading a BP7 result, and it cost time here.

The compset (`compsets/test.bp7.qdc/user_defined_params.py`) looks perfectly
symmetric: a centred velocity-weakening disc, `radii = sqrt(x^2 + z^2) <= rad`,
uniform `Dc`, uniform initial slip rate, no seeded patch. So a result that
nucleates at (-50, -40) m rather than the origin looks like the solver breaking
symmetry — which is what I concluded, wrongly, before reading the description.

**Section 3.1 of the benchmark prescribes exactly that asymmetry.** A shear
traction perturbation is imposed from `t = 0`, smooth in space and time,

```
dtau^0(x2, x3, t) = dtau0 * G1(r) * G2(t),     r = sqrt((x2-y2)^2 + (x3-y3)^2)

G1(r) = exp( r^2 / (r^2 - Rnuc^2) )   for r < Rnuc,   0 otherwise      (31)
G2(t) = exp( (t-T)^2 / (t(t-2T)) )    for 0 < t < T,  1 for t >= T     (32)
```

with Table 1 giving

| | | |
|---|---|---|
| `dtau0` | max amplitude | 1.75 MPa |
| `Rnuc` | radius | 150 m |
| `T` | duration | 1 s |
| `(y2, y3)` | **hypocenter** | **(-50 m, -50 m)** |

The hypocenter is deliberately off-centre. A BP7 rupture that nucleates at the
origin would be wrong.

### Where it is implemented

Not in the compset — in the solver, under `bp == 7`:

| | |
|---|---|
| `src/globalvar.f90:131-133` | `nucx = -50`, `nucz = -50`, `nucdtao0 = 1.75d6`, `nucr = 150.0d0`, `nuct` |
| `src/faulting.f90:556` | `nucleation1`, equations (31) and (32) |
| `src/faulting.f90:162` | applies it, `icstart == 1` only -- the *first* rupture |
| `src/solveTimeLoopMUMPS.f90:64` | holds `dtev1 = dt` while `time < nuct`, so the 1 s ramp is resolved |
| `src/library_output.f90:337` | BP7 output |

They are compile-time constants. That is fine while they match Table 1, but it
means a reader of `user_defined_params.py` cannot see them, which is how a
specified asymmetry gets mistaken for a defect. Same shape as `hang_time` in
`solveTimeLoopMUMPS.f90`, which sets how long a cycle runs and therefore the
length of every full-cycle reference here.

**These belong in the compset, and moving them is tracked as work to do.** Until
then, a benchmark-specific treatment that lives in the source gets recorded in
that benchmark's reference README -- this section is the BP7 instance. If you
add another, write it down in the same place.

## What the reference holds

| | |
|---|---|
| `cycle0-step101-fast/` | the compset's own 101 steps. Pre-nucleation and still exactly symmetric under x- and z-reflection, since the perturbation has barely ramped. Used by `e2e_fast`. |
| `cycle0/` | the first full cycle: 1358 steps, 1.17 d, 202 of 1681 fault nodes rupturing between 0.575 and 1.675 s. |

Both produced through `create.newcase` -> `case.setup` -> `run.sh`, at
`dx = 25 m` (the benchmark suggests 10 m; this is the test resolution).
`disp.*.nc` omitted -- no comparison reads them.

The rupture is fast: 1.1 s across the whole patch, against BP5's 117 s. That is
why `plotRuptureTime.py` falls back from its fixed 5 s contour interval here --
at 5 s there would be no contour line inside the data at all.

## Symmetry, as a diagnostic

Useful when something looks wrong:

```
step    x-flip asym    z-flip asym    max|V|
 1      0.000e+00      0.000e+00      1.0e-09    <- exactly symmetric
 1001   1.473e-05      1.867e-05      3.3e-05    <- perturbation has acted
 1358   4.353e-09      4.880e-09      1.7e-08
```

Exact symmetry at step 1 and asymmetry later is the *expected* signature, not a
bug: `G2(t)` ramps the perturbation in over 1 s, so the initial condition is
symmetric and the solution is not.

Like every reference here, this is a regression lock, not a validation.


## Provenance

Blessed at **v1.7.0** (`cycle0/runInfo.json`). Confirmed still reproducible by the full e2e
tier on 2026-08-14, at the v1.13.0 workflow-revamp commit set.

The version gap is not staleness. These numbers are what current code
produces, checked every full-tier run; what was missing was any record of
which version produced them, so a future divergence could not be dated.

## Station-velocity regeneration (v1.24.18)

The `srfst_strk*.txt` files of `cycle0-step101-fast/` were replaced under rule 8b (owner decision, option A, board row conductor 50): the solver divided the nodal displacement change by the next step instead of the step taken (fixed 1.24.13, PR 277), so every free-node velocity column was wrong whenever the step varied. Displacement columns and all other files are unchanged and were not replaced.

- Source run: `scratch/e2e.test.bp7.qdc.a.10.cycle0-step101-fast/result/cycle0` (e2e run of case `test.bp7.qdc.a.10`, reference `cycle0-step101-fast`, 2 MPI ranks, fixed binary)
- Version: `1.24.18` (`scratch/e2e.test.bp7.qdc.a.10.cycle0-step101-fast/result/cycle0/runInfo.json`)

| file | previous md5 | md5 of source | md5 of copy |
|---|---|---|---|
| `srfst_strk000st200dp000.txt` | 0e19cfd2e501019a1d81a2f7d81ef111 | e74dba6ed79bdacbbc9a1d696956dd59 | e74dba6ed79bdacbbc9a1d696956dd59 |
| `srfst_strk000st400dp000.txt` | 93dafbaef886f8afc4907c328604fdea | d466b8389e5409bd75cf743bfdddd0a2 | d466b8389e5409bd75cf743bfdddd0a2 |
| `srfst_strk000st400dp300.txt` | 8d4b85c423ea4093392649cf554e6084 | bcc865b2c9cafbf0018e270021142d20 | bcc865b2c9cafbf0018e270021142d20 |
| `srfst_strk-300st400dp000.txt` | ed5974c9e588450ace9bb9826b1dcbe6 | 89865b76b63336b876a4478aec5307c5 | 89865b76b63336b876a4478aec5307c5 |
| `srfst_strk300st400dp000.txt` | ca4759c40ef644c9e02df581f02be53a | 4d30a1dce7fc776d09f2d1311b7b26d0 | 4d30a1dce7fc776d09f2d1311b7b26d0 |

## Station-velocity regeneration, full-cycle reference (v1.24.18)

The `srfst_strk*.txt` files of `cycle0/` were replaced under rule 8b (owner decision, option A, extended to the full-cycle references, board row conductor 51): the solver divided the nodal displacement change by the next step instead of the step taken (fixed 1.24.13, PR 277), so every free-node velocity column was wrong wherever the step changed. Measured on the regenerating run: time and displacement columns equal the previous file (max relative difference at most 3.6e-18), velocity equals the file's own d(displacement)/dt within 0.03 of the rounding allowance (the previous file: 950 to 1000). All other files are unchanged and were not replaced.

- Source run: `e2e.test.bp7.qdc.a.10.cycle0/result/cycle0` of the release gate `runs/20261203_c51_gate_15b8999` (2 MPI ranks)
- Version: `1.24.18` (`runInfo.json` in the source run)

| file | previous md5 | md5 of source | md5 of copy |
|---|---|---|---|
| `srfst_strk000st200dp000.txt` | 71622916c33a88bd54022891e1868e45 | 46f7a1d7d766fc1c82319012b519d1fc | 46f7a1d7d766fc1c82319012b519d1fc |
| `srfst_strk000st400dp000.txt` | 2f45fa058f9e8889c4897ae935d3d095 | 8b076e7fb9ca31776e3868c4fcb9abc2 | 8b076e7fb9ca31776e3868c4fcb9abc2 |
| `srfst_strk000st400dp300.txt` | 9e640de8a402411247b5e3544e232de7 | 99de5650bfbcf3fe5a801f101672a8ac | 99de5650bfbcf3fe5a801f101672a8ac |
| `srfst_strk-300st400dp000.txt` | 7d3e208617e31a2975979206bc705dff | c6426fa1f9834ac49dfe2dd068dc31af | c6426fa1f9834ac49dfe2dd068dc31af |
| `srfst_strk300st400dp000.txt` | 06cb3278c924870edf072e6b7b9833d6 | 1dd4ca11414bf6bb050adc8fcbf87ebc | 1dd4ca11414bf6bb050adc8fcbf87ebc |
