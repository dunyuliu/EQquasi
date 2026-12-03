# bp5.kink gold — first reference, regression lock only

Cycle 0 of `compsets/bp5.qdc.kink.2000` — the BP5 dip90 test configuration
with **only the fault surface changed** to a 10° kink at x = 0 (user-designed
control) — produced by `eqquasi-1.14.0` on knox, 2026-08-15, from
`work/kink.dip90ctrl.dx2000`.

The result this locks: under BP5 friction the rupture **crosses the bend
freely** (nucleates ~−25 km, sweeps to +30 km, no contour bunching at x = 0),
and cycles 0–2 of the source run are all physical (peaks 1.168 / 1.384 /
0.083 m/s, 0 swings). Contrast pair to BP1002, where a 5 km step-over is an
absolute seismic barrier.

First reference: a regression lock, not validated against any independent
oracle. Cycle 0 ends on the exit criterion (4876 steps, final 3.84e-6). Runs
in the e2e full tier.

## Regeneration 2026-12-02 (rule 8b, creeping-zone mass weighting, issue 308)

Replaced by the owner's 2026-12-02 delegation to the conductor (decided under the delegation; board row 1; undo: revert the commit that carries this section). Cause: `src/faulting.f90` creeping branch now shares the relative rate `v_trial` by node mass as the frictional branch does (version 1.24.17); on the dipping half of the kink (strike columns 30-60 of the 31 x 61 fault grid) the two sides have unequal node mass, so the relative rate of creeping nodes there is now `load_slip_rate` and the reference values were off by the mass ratio (at `fault.00001.nc`, 415 `vys` and 405 `vxs` nodes differ, new/previous 0.66-0.99, median 0.75). The planar half is unchanged (the diff is confined to columns 30-60). Cycle-end metrics move by about 2e-6 relative (`global.dat`).

Source run: `runs/20261202_c49_gate_620f82f/clone/scratch/e2e.bp5.qdc.kink.2000.cycle0/result/cycle0/`, binary built from commit 620f82f (version string 1.24.16, numerically the same as 1.24.17, which only changes the version line). Run by the release gate's e2e tier on conda-linux. The md5 of each source file equals the md5 of its copy here. 41 of the 43 files differ; `model.txt` and `user_defined_params.py` are the case inputs and are unchanged.

| file | previous md5 | new md5 (= source md5) |
|---|---|---|
| cplot_EQquasi.txt | db99c3b8493e7477bd1f1c8ab195353f | 52f902915f9ce64642347b11967a7744 |
| cplot_ruptarea_trac_slip.txt | e402fb250f7186ecb8002051b708570d | 8f44274444e71aa2ffff8376f5ce1d0d |
| disp.04876.nc | bd1b8eefbf0b764f0c4e40c9cfab1d79 | 04e0ee760fb6436c9f90e959526ee3ac |
| fault.00001.nc | e1805709469e06b694cb327dc3021af7 | db90c108cdb063d3c27a7ddb46aaaf8f |
| fault.00201.nc | 5e8b1ad4a691c1c9d13a6922074feda4 | 9b78d6bf77168f6bce6e22d41b6ab444 |
| fault.00401.nc | 16dfa7c5d67a04a2ef1d9396bf11c198 | b74829646fc18a254a437e57742b4910 |
| fault.00601.nc | 56cf2f3bd308b87988475794f3ceb0e9 | 4c38e5e1ee698b5ca44e6a8bc3d106c4 |
| fault.00801.nc | f5cef0baa01478bc2036f4b68a1cb6e0 | 75fc64e8d77fb888c9c1b3214cdf81bc |
| fault.01001.nc | 8533180f663d1878c8f2a9fcbff8f597 | 9acf6478223c31e42c9fabb6111583ed |
| fault.01201.nc | b9422c182a796a03728b63f3af42cd68 | ecf2407e9813f1a95d2ba04b870aea51 |
| fault.01401.nc | 9046ab76d94c5298c96706f8f79e31e0 | e9f3e915e091c23b0188ce81c1031867 |
| fault.01601.nc | 2d9e70d0401764503d076980beefffac | 77d1dfd7dc4a4b897ded5f150adfc78b |
| fault.01801.nc | e8c5b1802c2f10539cb049e4ee66f743 | 84a63118a8e42fdfb49f50ea0ee139d7 |
| fault.02001.nc | eb0a79b576fe613dabe82887a68d2c20 | 5762f66bc72000ef3b1b73b1f03c2c91 |
| fault.02201.nc | 79c0f87c8f1c2f5080e49c3ab6963103 | 35b14c6239c274685efeba6a11ff9347 |
| fault.02401.nc | 97cf050dbf2b311d2640de806bff799a | 3bb3452c9b6e889441eaa7daffafb0e3 |
| fault.02601.nc | b315adf74d4c9a4bbef72c1b9224bad9 | a07aefbfd7390769d7c259e5ffb1b54c |
| fault.02801.nc | b88a04b80351b615626f90a888985cc2 | 2cf9f4514bcc6d9d20b53c9e6372b11d |
| fault.03001.nc | 98fe0e948ee4b357ccc131a078ecbd2b | 5bd4d08291cd74acb90fac6a41660628 |
| fault.03201.nc | cee8be1b493fc2d2a55030b0b7f7e8c6 | ab077dba3bcaa9a7fce16b35e698a1a4 |
| fault.03401.nc | cb8c7b93d4681b0534e7f11454be99d7 | 895013764e59563084251c36eb4653e5 |
| fault.03601.nc | d3d1d48db658c2f12ddac84713665bb9 | b4d67d4d18aa0cc4ed23cf31147fe5dd |
| fault.03801.nc | 5ce51c31d430676ee4ba993bb4478fbf | b1a164dc6440454b8e3abb4cab8b14a6 |
| fault.04001.nc | 1b06cb9f9b6a33983cc5c1167ba0d314 | 9f0eca2cc3f8ce1841e4e33e58f9966e |
| fault.04201.nc | 7f0d61f4d4d162c527f049bfbdb1a14a | a268d6357e78a117fb6e7e87053f02ab |
| fault.04401.nc | 1b757665ed10367a9e7c7bef1083663a | 029834cf507b1a414c093d6495aef164 |
| fault.04601.nc | 7716a9e3f2613a0f527b022fd0c62119 | 53aa983380a0f38bdd9bf69430ae9a39 |
| fault.04801.nc | 72a37e0eccf09fe6d3af920e0d2921d2 | 773b0bac219f212f837f66c6f6ebdaab |
| fault.04876.nc | d77a21d7189cde1c94e1ffed29cebd6e | c5f532883e51953abbc5ba4e0e97270d |
| fault.r.nc | d77a21d7189cde1c94e1ffed29cebd6e | c5f532883e51953abbc5ba4e0e97270d |
| fltst_strk000dp000.txt | b28e98bd1b2dd51c773b5e1386dbabb7 | 63f5492d4ae8767f4ea4ed35a7b347b6 |
| fltst_strk000dp010.txt | 1910fa321ffacdf77bbc4d45129ec957 | 031a0beaf1380f54959c2b640629b56a |
| fltst_strk000dp022.txt | cc0fba7242d9233d1cceedd292845c74 | 260271f8bf51968249519f115910db92 |
| fltst_strk-016dp000.txt | 12fc1e1867f39e8140d8bafaaf13d167 | 95f83eead18d9f7104c2794b19dceb93 |
| fltst_strk016dp000.txt | 393e85039e95d5fbfaf7dc5ad7bd63b0 | 3763f3f2a5768f6396c60d01d0773fd0 |
| fltst_strk016dp010.txt | 2e8da340766afde8e3b47d4ec55e1abe | a02ceed77e69d3119840168e79eed9b5 |
| fltst_strk-024dp000.txt | 91778dead1521aedf54e44393bd4d73a | cdeca579e4b0aef68f0ed0982ddb4459 |
| fltst_strk-036dp000.txt | 3cee00542cb7c1fb2b553fc625288dc9 | 98db02bf7bc143674e6e2bf0091f0424 |
| fltst_strk036dp000.txt | 4c1253024a4bc30ce49001fd8143fc70 | d728b0b7214c5fc3258048462af5b2cc |
| global.dat | 78c7888eb08c91806a66ab3d33c277ad | c36171b17382c91aa505e3edc1fa6231 |
| runInfo.json | 2a354dbaac7aef6a428afc82dc5cee35 | aa6e5d37f0d4ba686e2491be73272cb8 |
