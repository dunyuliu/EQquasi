# xigamma.bp1002.qdc.2500: per-node time stepping against constant xi

Second reference set (board row 6, owner decision 2026-12-05, option A). The constant-xi set
`data/bp1002.qdc.2500/` stays the default and is untouched. This directory records one run pair at 1 rank:
`ctrl` = the compset as shipped plus the lines under `[ctrl]` in `params.txt`; `node` = the same plus
per-node stepping, `par.xi_gamma = pi/4` with `par.xi = 0.1` as the cap.

Status: MEASURED once, unaudited, no independent oracle (a regression lock and a comparison table, not a validation).

## Provenance (rule 8b)

- version: 1.26.2 (binary md5 f204d38b9a9549a7e3a128de65a078d0)
- source run directory: `runs/20261205_c54_xigamma/bp1002.ctrl` and `bp1002.node` (main checkout, gitignored)
- md5 of source runInfo.json: ctrl e6c9785b474f1cfb6193b5a9518fa7bf, node 36fe1add79be2138f22dc5e82fe42765
- md5 of comparison.csv (written by `harvest.py` in that directory; run `python3 -I harvest.py <dir> bp1002`): 0f75770ac37970fc07c1092da2e98cae
- host shared, 1 rank, `OMP_NUM_THREADS=1`; run times depend on host load and are not a benchmark.
- columns: steps and simulated time from runInfo.json; peak_station_slip_rate_ms = largest |V| in any `fltst_*` file
  (BP8: 10**column 4, along-strike component); onset = first time any station exceeds 1e-3 m/s (empty if never);
  final_max_slip_rate_ms = runInfo.json `max_slip_rate_final_m_s` (last step, whole fault).

## Reading

One coseismic event; the run starts inside the nucleation and both end by the stop rule (stoptag). Constant xi (shipped 0.015): 3821 steps, 3028 s, onset of V above 1e-3 m/s at 22.70 s; per-node cap 0.1: 1064 steps, 843 s (3.6x fewer steps and faster), onset 24.07 s (1.4 s, 6 percent later). Station peaks agree to 1e-5 relative. Seconds per step are equal to four digits (0.7924) in both runs, which have different loop times and step counts, so the ratio of loop times equals the ratio of steps.
