# xigamma.test.bp5.qdc.2000: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/test.bp5.qdc.2000/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/bp5.ctrl` and `bp5.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl bb654858ab602b25f0aa27de1f8ce19c, node 9c3e8d839f75b94c4916a12a38bb415a
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> bp5`): f581de8f4ca6edfcb5df961412e33d9f
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

101 steps: per-node reaches 10.87 s against 3.40 s. The run is inside the first nucleation (final whole-fault maximum 0.26 m/s per-node, 0.070 m/s constant) and stations stay below 1e-8 m/s. Per-node and constant xi are different runs here, as the differing simulated time shows.
