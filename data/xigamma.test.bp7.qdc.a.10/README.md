# xigamma.test.bp7.qdc.a.10: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/test.bp7.qdc.a.10/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/bp7.ctrl` and `bp7.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl a1bbfbaf773d3ae6901fd8f659fad894, node 62964f523001166494b7b0e6cb2a68ea
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> bp7`): ef4477bc48eac34a686c73df2d59177b
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

101 steps: per-node and constant xi give identical simulated time (0.2104 s) and peaks. The cap (0.1) did not change the step sequence in this window; the cause was not isolated (the compset's own xi is 0.05).
