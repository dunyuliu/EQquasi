# Troubleshooting

## When a cycle fails

`run.sh` stops at the first failed cycle. It prints the exit status (and
the signal, for a status above 128), then the last 20 lines of
`log/cycle<N>.log`, and leaves `scratch/` as the solver left it. The full
screen output is in `log/cycle<N>.log`. Fix the cause, then:

```
rm -rf scratch
bash run.sh
```

A status above 128 means the process was killed by a signal, most often by
the system running out of memory or by a job time limit, not by the solver.

## Solver stop codes

When the solver refuses an input or meets a state it cannot continue from,
it prints a boxed message naming the problem and stops with one of these
codes. The launcher normally passes the code through as the exit status.

| code | meaning | what to do |
|---:|---|---|
| 2 | Mesh consistency check failed: node, element, fault-node or equation counts disagree between the counting and building passes. | Report it, with the case's `user_defined_params.py`. |
| 3 | No fault-adjacent elements were tagged, so every fault node would have zero mass. The model is too thin in y for this `dx`. | Reduce `dx`, or widen the model along y (`fymin`, `fymax`). |
| 4 | Either the rate-and-state box (`xminc`, `xmaxc`, `zminc`) falls outside the model, or a fault's y offset is not a whole multiple of `dy`. | Fix the box or the model bounds; or choose `dy` (the message lists valid values) or move the fault. |
| 5 | A fault's x or z bound is not a whole multiple of `dx` from the mesh origin, so its edge falls between node lines. | Fix `faultgeom` or `dx`. |
| 6 | A required input is missing: the solver was not started from a prepared case (`input/` and `scratch/`), `on_fault_vars_input.nc` or the restart file `fault.r.nc` is absent, or a declared fault ended up with zero nodes. | Run through `case.setup` and `run.sh`; for a zero-node fault, check `faultgeom` against `dx` and the domain. |
| 7 | Normal-stress caps are on and the initial normal stress lies outside them. | Widen `min_norm`/`max_norm`, move `init_norm` into range, or set `C_normal_stress_caps = 0`. |
| 8 | `model.txt` has a malformed normal-stress-caps line. | Regenerate the inputs with the current `case.setup`. |
| 9 | BP8 Peaceman well: no fault node lies within half a cell of the injection point. | Centre the fault mesh on the origin and choose a `dx` that divides the domain evenly. |
| 10 | BP8 Peaceman well: the equivalent radius is not larger than `fluid_rwell`. | Increase `dx` or decrease `fluid_rwell`. |
| 11 | `model.txt` has a malformed `enlarging_ratio_xz` line, or the value is below 1. | Set `enlarging_ratio_xz >= 1` and rerun `case.setup`. |
| 12 | BP8: the fault's node count is not a whole number of columns, so the pore-pressure stencil would use the wrong neighbours. | Check that the fault's z extent is a whole multiple of `dx`. |
| 13 | `model.txt` has a malformed `xi_gamma` line, or `xi_gamma > 0` and a fault node has no stable time step: `a*sigma <= 0`, or its cell is larger than h* = gamma*mu*Dc/((b-a)*sigma) (Lapusta et al. 2000, eq. 10). | Refine `dx`, or set `xi_gamma = 0` to use the constant `xi`. |
| 14 | `model.txt` has a malformed `checkpoint_every` line: the message reads `model.txt: expected "checkpoint_every <integer >= 0>", got: ...`. | Set `par.checkpoint_every` to an integer of 0 or more and rerun `case.setup`. |
| 15 | The checkpoint `scratch/checkpoint.r.nc` does not match this run, or cannot be read or written. The message names the cause: `checkpoint mismatch in <name>: file has <a>, this run has <b>` (cycle, `eqquasi_version`, mesh sizes, parameters), `checkpoint: <array> dim <k> is <n> in the file, <m> in this run`, `checkpoint: cannot resume past nstep: checkpoint at step <it>, par.nstep = <n>`, an output file shorter than the checkpoint recorded, or `checkpoint: netCDF error: ...`. | Resume only with the same inputs and the same binary version that wrote the checkpoint; to start over, delete `scratch/checkpoint.r.nc` (or `scratch/`). Raise `par.nstep` to at least the checkpoint's step. |
| 515 | `model.txt` has a malformed `dt_cfl_factor` line (not a number in (0, 0.5]), or one with `time_integrator = 2`. | Set `par.dt_cfl_factor` in (0, 0.5] (leave it at 0.5 for RK45) and rerun `case.setup`. |
| 501 | Zero mass at a fault node. The message prints the node's coordinates. | Check the fault geometry and mesh near that point. |
| 502 | A negative time step was computed from a negative trial slip rate: the run has become unstable at that node. | The message prints the location and the slip rate; inspect the fault state there. |
| 508 | The effective normal stress at a node is no longer compressive, so rate-and-state friction has no solution. The message prints the time, location, and stresses. | Common at the tips of step-overs, bends and rough faults. Normal-stress caps (`C_normal_stress_caps = 1`) are the regularization `case.setup` suggests. With `time_integrator = 2` a trial step that meets it is rejected and repeated smaller; the run stops only when the step can shrink no further, or at the initial or an accepted state. |
| 509 | The Newton-Raphson solve for a fault node's slip rate reached its iteration cap without meeting its residual test. The cap is the fixed constant `ivmax = 100` (`src/globalvar.f90`), not a user setting. The message prints the time-step index, the predictor (0) or corrector (1) pass `itag`, the fault index `ift`, the node location, the last trial slip rate and the residual (MPa). | Usually an unstable step: reduce the time-step factor `par.xi`, or check the fault state at that node. |
| 510 | `model.txt` has a malformed `time_integrator`, `tmax` or `rk_*` line: `time_integrator` is not 1 or 2, `tmax` is not a finite number >= 0, or `time_integrator = 2` without the four lines `rk_rtol`, `rk_atol_slip`, `rk_atol_state`, `rk_safety` (each > 0, `rk_safety` <= 1). | Fix the value in `user_defined_params.py` and rerun `case.setup`. |
| 511 | `time_integrator = 2` with a case it does not support (it needs `solver = 4`, `bp = 5` or `7`, `friclaw = 3` or `4`, `fric_pc_L = 0`, `xi_gamma = 0`, and the first cycle), or `tmax > 0` with `solver = 1` or `2`. The message names which. | Set `time_integrator = 1`, or change the case; for `tmax`, use `solver = 3` or `4`. |
| 514 | `time_integrator = 2`: the error estimate is not finite, the step size has shrunk until it no longer advances the time, or more than 30 % of at least 50 attempted steps were rejected. The message prints the time, the step size and the number of rejections. | Inspect the fault state at that time; rerun the case with `time_integrator = 1` to compare. |
| 513 | `time_integrator = 2` with `tmax > 0`: `nstep` steps ran out before `tmax` was reached, so the run is incomplete. The message prints the time reached and the accepted and rejected steps. | Raise `nstep` and rerun. |

### Other failures from the solver

* Exit status 1 after `MUMPS factorization (JOB=4) failed` or
  `MUMPS solve (JOB=3) failed`: MUMPS reported an error (printed as `INFOG(1)` and
  `INFOG(2)`), for example a singular matrix or running out of memory.
* `STOP Stopped` after a netCDF message: a netCDF read or write failed. The
  message names the file. A message that `on_fault_vars_input.nc` has no
  `nid_fault` dimension means it was written by an old `case.setup`;
  regenerate it.
* `par.solver=2 (PETSc) needs MACHINE=conda-linux` (or the same for
  `par.solver=3`): this binary was built without PETSc. Use `solver = 1`
  (MUMPS) or the conda build.
* `par.solver must be 1, 2, 3 or 4`: `solver` holds another value.
* `par.solver=3: only KSPPREONLY + PCCHOLESKY (MUMPS) is verified ...
  Refusing.` (the message names the `solver` of the run, 3 or 4): a PETSc option changed the Krylov or
  preconditioner type. Slip to traction (`solver = 4`) builds its operator on
  the MUMPS factor, so it has no other option set; remove the option.
* `EQ_S2T: ...` (`solver = 4`): the far-field displacement of the case is not
  proportional to one velocity pattern, or there is no fault pair, so the
  operator cannot stand for the solve. Use `solver = 3`. The proportionality
  tolerance is `max(1e-12, 4*eps*n)` for `n` accumulated steps (round-off in
  the far-field displacement grows with `n`), and the message prints that
  tolerance and `n`; a spread far above it is a real mismatch.
* `netcdf_read_on_fault_restart: ... carries no "dip_node_spacing" global attribute`:
  the restart file cannot be checked against this run's `dx`. Either it is a
  coupled restart (for example `fault.dyna.r.nc` from EQdyna), which must stamp
  the attribute with its own `dz`, or it was written by an older EQquasi
  version that did not stamp it (1.19.1 did not). In the second case, if the
  file was written with this run's `dx`, stamp it on a copy:
  `d = netCDF4.Dataset('fault.r.nc', 'a'); d.setncattr('dip_node_spacing', dx); d.close()`.
  Older versions also wrote single-precision files, so a run continued this
  way agrees with an all-new run only to about 1e-7.
* `EQ_S2T: operator disagrees with the solve beyond max(1e-8 of the field
  maximum, 1e-14 of the operator maximum)` (`solver = 4`): on a step that also solves in full,
  the operator's fault
  traction or station displacement differs from the solve's by more than 1e-8
  of that field's largest value, or by more than 1e-14 of the operator's largest
  entry if that is larger (the bound is the larger of the two, so the floor binds for
  any field below about 1e-6 of the operator's largest entry; measured round-off is
  about 1e-14). The
  operator is wrong for this case; report it, and run with `solver = 3`.
* `EQ_S2T: -eq_s2t_plant_row <row>: that operator row is doubled (test hook)`
  (`solver = 4`): the PETSc option `-eq_s2t_plant_row <global row>` is a test
  hook, not a setting. It doubles that row of the operator after the build so
  that the check above must stop the run; the test suite uses it to show that
  a wrong operator aborts. Remove it from `PETSC_OPTIONS` for a production run;
  a row outside the operator stops the run.
* `EQ_S2T: -eq_s2t_plant_nan <row>: that operator row is set to NaN (test hook)`
  (`solver = 4`): the PETSc option `-eq_s2t_plant_nan <global row>` is a test
  hook, not a setting. It sets that row of the operator to NaN after the build
  so that the run must stop: the finite check on the operator product S g
  aborts first, with `EQ_S2T: NaN or Inf in the operator product S g, step`
  (the check above, which compares the operator with the solver, is not the one
  that fires). The test suite uses it to show that a NaN in the operator
  aborts. Remove it from `PETSC_OPTIONS` for a production run; a row outside
  the operator stops the run.
* `EQ_S2T_SCHUR ncol=<n> rank0_dense_GB=<g>` (`solver = 4`): the PETSc option
  `-eq_s2t_schur` (opt-in, off when absent; `solver = 4` only: with `solver`
  2 or 3 the run stops with `PETSc option -eq_s2t_schur (or
  -eq_s2t_schur_max_gb) is set but par.solver = ...`; `solver = 1` does not
  start PETSc and does not read it) builds the slip-to-traction operator from one MUMPS Schur-complement
  factorization instead of one solve per fault-pair dof. The far-field column
  is still one solve, and the station rows take one solve per station dof. The
  operator agrees with the default build to round-off, not bit for bit, and the
  operator check above applies to it unchanged. Rank 0 holds the whole dense
  operator during the build, `rank0_dense_GB` = (number of fault-pair dofs)^2 x
  8 bytes (1.03 GB for `test.bp5.qdc.2000`). Set it with
  `PETSC_OPTIONS="-eq_s2t_schur"` before `bash run.sh`; `-eq_s2t_schur false`
  is the same as leaving it out with `solver = 4`.
* `EQ_S2T_SCHUR_GUARD ncol=<n> nodes=<k> projected_GB=<p> limit_GB=<l>
  source=<option|meminfo> worst_projected_GB=<wp> worst_limit_GB=<wl>
  worst_ranks=<m>` (`-eq_s2t_schur`): after the MUMPS analysis of the Schur
  factorization and before its numeric factorization and the dense operator
  are allocated, every rank projects its own growth: the dense blocks it will
  hold at once (its operator rows, the station rows, the column chunk, the
  dense station right-hand sides and solutions, its block after the
  redistribution, and on rank 0 two copies of the ncol x ncol Schur complement)
  plus MUMPS's estimate of its in-core Schur factorization data on that rank
  (`INFO(15)`). The projections are summed over the ranks of each node
  (`projected_GB` is rank 0's node, `worst_*` the node closest to or furthest
  over its limit, `worst_ranks` its rank count). The ordinary factor, the
  sparse Schur matrix and the MUMPS analysis exist before the guard and are not
  projected; the mesh is not counted either. A node over its limit stops the
  run with `EQ_S2T_SCHUR_GUARD: -eq_s2t_schur needs an estimated ... GB on a
  node of ... ranks, above the limit of ... GB`. The limit is per node:
  `-eq_s2t_schur_max_gb <GB>` if given, else half of `MemAvailable` in
  `/proc/meminfo` read on each node; if that file cannot be read the run stops
  unless `-eq_s2t_schur_max_gb` is given. `-eq_s2t_schur_max_gb` without
  `-eq_s2t_schur` stops the run. There is no fallback to the default build.
* `par.solver=3: more blocks than cells in a direction`: too many MPI ranks
  for the mesh. Lower `HPC_ncpu`.
* `par.solver=3: fault N is not one rectangle of nodes on a single interior
  y line, or shares nodes with another fault`: the distributed loop numbers
  each rank's part of the mesh in closed form, which needs every fault to be
  a full rectangle of nodes on one y line inside the model, and no two faults
  to touch. Use `solver = 1` or `2`.
* `par.solver=3: an off-fault station without exactly one owning rank`: a
  node matched to an off-fault station is owned by no rank, or by more than
  one. This is a fault in the block bookkeeping, not in the case: report it
  and use `solver = 1` or `2`.
* `par.solver=3: rank N MPI-IO failed on <file>`: a rank could not open or
  write one of the text files every rank writes its own lines of (`cplot_*`,
  `p1output.txt`, `p2output.txt`). Check that the output directory is
  writable and on a file system all ranks see.
* `par.solver=3: rank N owns M nodes of fault F, not one rectangle` or
  `par.solver=3: rank N cannot tell which rank owns each fault node for the
  pore-pressure exchange`: a rank's part of a fault is not the rectangle of
  nodes the fault snapshot (`fault.*.nc`) and the BP8 pore-pressure exchange
  between ranks assume. This is a fault in the block bookkeeping, not in the
  case: report it and use `solver = 1` or `2`.
* `ON-FAULT STATIONS REQUESTED BUT NOT FOUND`: a warning, not a stop. Some
  requested stations do not lie on a fault node; see [Output
  files](outputs.md).

## Messages from case.setup and create.newcase

* `EQQUASIROOT is not set` -- run `source install.eqquasi.sh` in the repository first.
* `no compset <name>` -- the second argument to `create.newcase` must be a
  directory under `compset/`.
* `no MPIRUN in .../bin/eqquasi-<version>.cfg` -- no binary is installed for
  the current source version. Install with
  `install.eqquasi.sh -m <machine>`.
* `this case has already run` -- `case.setup` will not regenerate the inputs
  of a case that has results. Create a new case, or pass `--force` if the
  inputs are certain to be identical.
* `generateFaultInterface failed` -- the fault-surface generator for
  `insertFaultType > 0` did not finish. Its own error is printed above; a
  missing Python module (such as matplotlib) is a common cause.

`case.setup` also prints warnings that do not stop it: a cohesive zone
narrower than one cell, a maximum time step that can overload the fault in
one step, and a non-planar or multi-fault geometry running without
normal-stress caps. Read them before starting a long run.

## Build problems

* **`Line truncated` errors in `globalvar.f90`.** The build ran with
  `MACHINE` unset, so no compiler flags were set. Build through
  `install.eqquasi.sh -m <machine>`, never a bare `make` in `src/`.
* **`dmumps_struc.h` not found (utig).** The `utig` build reads MUMPS
  headers from `mumps/build/_deps/mumps-src/include`. That folder holds
  fetched source; if it was removed, the built libraries remain but the tree
  cannot be compiled. The header must match the libraries: check the version
  in `mumps/build/CMakeCache.txt` against the `MUMPS x.y.z` string in the
  header.
* **`cannot find -lscalapack-openmpi` (utig).** The makefile falls back to
  AMD AOCL's ScaLAPACK; link its shared library, since its static
  `libscalapack.a` is not built position-independent.
* **`MACHINE=conda-linux needs an activated env`.** Run `conda activate eqquasi-petsc` first.
* **`numpy.dtype size changed`.** Use numpy 1.26 or older with the system netCDF4 package.
