# xigamma.test.bp5.qdc.dip90.2000: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/test.bp5.qdc.dip90.2000/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/dip90.ctrl` and `dip90.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl 49e47834ad3848df08fed57a22511e96, node 6b614be836e25dd6c9105f87475e8a4e
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> dip90`): f08bfa0bdbc47587e98820e997e44e28
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

Same 101-step window as the vertical bp5 set. The dip-90 geometry reproduces test.bp5.qdc.2000 to the printed digits in both modes (simulated time, peaks); the run directories and runInfo.json files are distinct (md5 above), so this is two runs agreeing, not one file read twice.
