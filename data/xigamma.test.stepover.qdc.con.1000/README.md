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

nstep raised to 600 in both modes (the shipped 101 stops short of the event). Per-node cap 0.1: 257 steps, one rupture (stations reach 3.7e-6 m/s peak, onset 1.30e7 s, whole-fault Vmax 0.054 m/s at step 100), ended by the stop rule at 1.31e7 s; no abort 508, which the cap-0.2 run hit at 2.6e7 s. Constant xi (shipped xi 0.015): 600 steps to 4.5e9 s with no station above 1e-3 m/s, i.e. no rupture inside that window; that it does not show the event the per-node run resolves at 1.3e7 s is an observation, the mechanism is not tested here.
