# xigamma.bp5.qdc.kink.2000: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/bp5.qdc.kink.2000/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/kink.ctrl` and `kink.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl 8c65922008ff16f9fdd7245277a780ff, node fdf2898cc769b9af7acd562e0b2ff7f3
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> kink`): 3240c6c2fa216253f4277e6dd9ead636
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

Full cycle of the kinked-surface BP5 variant (geometry generated with input/generateKinkGeometry.py before the run), both ended by the stop rule (stoptag). Constant xi (shipped): 4876 steps, 6050 s, onset of V above 1e-3 m/s at 16.97 s; per-node cap 0.1: 1688 steps, 1764 s (2.9x fewer steps, 3.4x shorter loop), onset 17.87 s (0.9 s, 5 percent later). Station peaks agree to 0.02 percent.
