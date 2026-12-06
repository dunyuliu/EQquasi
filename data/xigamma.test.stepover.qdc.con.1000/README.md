# xigamma.test.stepover.qdc.con.1000: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/test.stepover.qdc.con.1000/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/con600.ctrl` and `con600.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl ec13817a6e014d99f3963431ad593c6c, node 6be2a8b626b572c30e51f3d99522cc25
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> con600`): 32dfea110958819bfdb0cb2409375f3a
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

nstep raised to 600 in both modes (the shipped 101 stops short of the event). Per-node cap 0.1: 257 steps, ended by the stop rule at 1.31e7 s (exit `stoptag`). The stations never exceed 1e-3 m/s (peak 3.7e-6 m/s, so `onset_vcross_1e-3_s` is empty by design); the event is in whole-fault Vmax (8.4 m/s at step 2, 0.054 m/s at step 100). The stop rule (`exitCriteria`, src/onFaultHelpers.f90) keys on whole-fault Vmax: above `slipr_thres` starts the co-seismic phase, below it for 1e5 s ends the run. Constant xi (shipped 0.015): 600 steps to 4.5e9 s, nstep reached, Vmax 1.0e-9 falling to 8e-11 m/s and rising again to 9.7e-9 m/s at the end.

Controls (conductor 55, same binary, same case, `runs/20261205_c54_xigamma/c55A_const01.ctrl`, `c55B_node015.ctrl`):

- constant xi = 0.1, no per-node: step 1 and step 2 match the per-node run (t = 1.3e7 s, Vmax 1.948e-7 then 8.412 m/s). The first step is dt = xi*Dc/V0 = 1.3e7 s, 6.7 times the constant-xi 0.015 first step of 1.95e6 s; it is this step size, not the per-node rule, that produces the 8.4 m/s transient. It then ran all 600 steps with Vmax growing to 0.32 m/s at 1.3002e7 s.
- per-node at cap 0.015: identical to the shipped constant-xi run (600 steps, 4.5295e9 s, final Vmax 9.742e-9 m/s; both rows 4.5295e9 s and 9.742e-9): where the cap binds, per-node reduces to constant xi.

What this shows: the event at 1.3e7 s is a start-up transient of an oversized first step (xi 0.1 from an initial state that is not exactly steady), not a spontaneous nucleation that constant xi 0.015 steps over; constant xi 0.015 saw no event only because the run ends at nstep 600 with Vmax rising (9.7e-9 m/s), so nucleation inside 4.5e9 s is not excluded. What it does not show: whether per-node at a cap of 0.1 is more accurate than constant xi 0.1 later in the transient (they diverge after step 2: per-node decays to 2e-6 m/s and stops, constant 0.1 grows), nor any comparison with an independent oracle. The two runs are therefore not a like-for-like comparison of two time-stepping rules on one physical event; do not read this set as evidence for or against phasing out constant xi.
