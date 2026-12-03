# reference/bp5.dip90

First reference for `test.bp5.qdc.dip90` (BP5 friction, dip-90 planar control
with the surface-kink generator geometry shipped statically). Regression lock,
not a verified benchmark: the numbers are checked against nothing external.

- Frozen 2026-08-15 from `work/deorphan.dip90` (created by `create.newcase`
  from the compset, `case.setup`, `bash run.sh`, unmodified).
- Binary `eqquasi-1.16.0`, knox, 2 MPI ranks (`HPC_ncpu = 2`).
- cycle0: 101 steps (nstep cap, by design for the gate), peak Vmax 0.0698 —
  the run ends mid-nucleation; that is the state the gate locks.
- This compset was orphaned (no e2e row) from 2026-08-12 to 2026-08-15; the
  `generateFaultInterface` input/-vs-root layout bug stayed latent exactly
  because nothing ran it (PATHWAY_FORWARD, queue item 4).

## Station-velocity regeneration (v1.24.18)

The `srfst_strk*.txt` files of `cycle0/` were replaced under rule 8b (owner decision, option A, board row conductor 50): the solver divided the nodal displacement change by the next step instead of the step taken (fixed 1.24.18, PR 277), so every free-node velocity column was wrong whenever the step varied. Displacement columns and all other files are unchanged and were not replaced.

- Source run: `scratch/e2e.test.bp5.qdc.dip90.2000.cycle0/result/cycle0` (e2e run of case `test.bp5.qdc.dip90.2000`, reference `cycle0`, 2 MPI ranks, fixed binary)
- Version: `1.24.18` (`scratch/e2e.test.bp5.qdc.dip90.2000.cycle0/result/cycle0/runInfo.json`)

| file | previous md5 | md5 of source | md5 of copy |
|---|---|---|---|
| `srfst_strk000st008dp000.txt` | 180e999632849f90cba64f2bdf49cf96 | 92ad7b3bb344db10a90824167c9f115a | 92ad7b3bb344db10a90824167c9f115a |
| `srfst_strk000st008dp-010.txt` | fe4b49fd45bb7b40f4656a47d366589d | 945e072634fc9866e1a923b2b844c0a5 | 945e072634fc9866e1a923b2b844c0a5 |
| `srfst_strk000st016dp000.txt` | b1dce973247a1e3e24dc0f32b2ecf399 | 42535653b2fab99299ae09af87b4f367 | 42535653b2fab99299ae09af87b4f367 |
| `srfst_strk000st016dp-010.txt` | fa380f1eff287fb4acf21318dadddbbc | d147107bb986e2141a1e856e1d2a6878 | d147107bb986e2141a1e856e1d2a6878 |
| `srfst_strk000st032dp000.txt` | 053ad2c5b26b564049cf23aebaa0aa69 | 0b540e14b4c5bb3bd43ba5a9fce90227 | 0b540e14b4c5bb3bd43ba5a9fce90227 |
| `srfst_strk000st032dp-010.txt` | 7041ad7a3605dfdf7b7975b5d5043472 | 2d129f2614b20fa1737a38c10ad66a4b | 2d129f2614b20fa1737a38c10ad66a4b |
| `srfst_strk000st048dp000.txt` | f52232897bd63605946332c862ab4254 | 94ea1f52096a27a60a81e57e769d4bbb | 94ea1f52096a27a60a81e57e769d4bbb |
| `srfst_strk-016st008dp000.txt` | 04cd8394baad94cd6c2a6df4a35cbde1 | 22bd8764e8979ad7b474e14588435d90 | 22bd8764e8979ad7b474e14588435d90 |
| `srfst_strk016st008dp000.txt` | 5dd33e08acb7aba6adce384841f32e01 | 3a753d189b8b42b9307dfc491410a496 | 3a753d189b8b42b9307dfc491410a496 |
