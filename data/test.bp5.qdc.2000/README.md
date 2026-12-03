# BP5-QD

SEAS benchmark problem 5, quasi-dynamic. Vertical strike-slip fault, rate- and
state-dependent friction with the aging law.

## The nucleation patch starts deliberately out of steady state

This is the thing to know before reading the compset, and it looks like a bug
until you see why it is not.

`compsets/bp5.qdc.2000/user_defined_params.py` seeds a patch — low `Dc`
(`par.minDc`) and a high initial slip rate of 0.03 m/s — and then sets three
quantities per node:

```python
par.on_fault_vars[0,iz,ix,46] = 0.03                       # V, in the patch
par.on_fault_vars[0,iz,ix,20] = Dc / par.creep_slip_rate   # theta, EVERYWHERE
par.on_fault_vars[0,iz,ix,8]  = shear_steady_state(..., par.on_fault_vars[0,iz,ix,46], ...)
```

The shear stress uses the node's **own** slip rate. The state variable does
not — it uses the creep rate, `1e-9` m/s, for every node including the patch.
Read side by side that looks like an oversight in one of the two lines.

**It is deliberate, and it is the mechanism.** At steady state
`theta_ss = Dc / V`. A node seeded at 0.03 m/s but given
`theta = Dc / 1e-9` is ~3e7 away from steady state for its own slip rate, and
that disequilibrium is what makes the patch accelerate. Setting
`theta = Dc / 0.03` would put the patch *at* steady state, and a patch at
steady state does not nucleate — it just keeps sliding at 0.03 m/s.

The shear line is different because shear must balance the friction the node
actually has at the rate it actually has, or the Newton solve resolves the
inconsistency in favour of the stress and drops V straight back to the creep
rate. That failure is recorded in the commit "Seed the step-over with shear
its own slip rate can sustain": the step-over compset passed `creep_slip_rate`
to `shear_steady_state`, the patch started 1.86 MPa short of the stress its
own rate needs, V collapsed at step 1, and `dtev = xi*Dc/V` jumped `dt` from
0.065 s to ~2e6 s.

So the asymmetry is correct in both directions:

| quantity | uses | why |
|---|---|---|
| shear `[..., 8]` | the node's own `V` | must balance friction at the actual rate, or V collapses |
| state `[..., 20]` | the creep rate | must be **out** of steady state, or the patch never accelerates |

`test.bp5.qdc` and `bp1002.qdc.2500` follow the same convention.

## References here

| | |
|---|---|
| `cycle0/` | the full first cycle, `full` tier |
| `cycle0-step101-fast/` | the same case stopped at step 101, every-push CI |

`summary.json` in each records what that run is expected to reproduce.

**Caveat.** These are regression locks, not validations: they detect
unintended change, and do not establish that BP5 is reproduced correctly
against the benchmark description or against other groups' submissions.


## Provenance

Blessed at **v1.7.2** (`cycle0/runInfo.json`). Confirmed still reproducible by the full e2e
tier on 2026-08-14, at the v1.13.0 workflow-revamp commit set.

The version gap is not staleness. These numbers are what current code
produces, checked every full-tier run; what was missing was any record of
which version produced them, so a future divergence could not be dated.

## Station-velocity regeneration (v1.24.18)

The `srfst_strk*.txt` files of `cycle0-step101-fast/` were replaced under rule 8b (owner decision, option A, board row conductor 50): the solver divided the nodal displacement change by the next step instead of the step taken (fixed 1.24.18, PR 277), so every free-node velocity column was wrong whenever the step varied. Displacement columns and all other files are unchanged and were not replaced.

- Source run: `scratch/e2e.test.bp5.qdc.2000.cycle0-step101-fast/result/cycle0` (e2e run of case `test.bp5.qdc.2000`, reference `cycle0-step101-fast`, 2 MPI ranks, fixed binary)
- Version: `1.24.18` (`scratch/e2e.test.bp5.qdc.2000.cycle0-step101-fast/result/cycle0/runInfo.json`)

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

## Station-velocity regeneration, full-cycle reference (v1.24.18)

The `srfst_strk*.txt` files of `cycle0/` were replaced under rule 8b (owner decision, option A, extended to the full-cycle references, board row conductor 51): the solver divided the nodal displacement change by the next step instead of the step taken (fixed 1.24.18, PR 277), so every free-node velocity column was wrong wherever the step changed. Measured on the regenerating run: time and displacement columns equal the previous file (max relative difference at most 3.6e-18), velocity equals the file's own d(displacement)/dt within 0.03 of the rounding allowance (the previous file: 950 to 1000). All other files are unchanged and were not replaced.

- Source run: `e2e.test.bp5.qdc.2000.cycle0/result/cycle0` of the release gate `runs/20261203_c51_gate_15b8999` (2 MPI ranks)
- Version: `1.24.18` (`runInfo.json` in the source run)

| file | previous md5 | md5 of source | md5 of copy |
|---|---|---|---|
| `srfst_strk000st008dp000.txt` | ccbad8747d505bab103fc3915e1f876d | 21deb6cf9264055476b03aa2460cafc7 | 21deb6cf9264055476b03aa2460cafc7 |
| `srfst_strk000st008dp-010.txt` | d9c41b72e8c306108c440a66a8467b4c | e43b11812f3df70cb65d8ecaea300ee4 | e43b11812f3df70cb65d8ecaea300ee4 |
| `srfst_strk000st016dp000.txt` | 32caabcf38819ca8e1c50f2e4a57655e | c0d89a2647740e1ad5691b753efe5978 | c0d89a2647740e1ad5691b753efe5978 |
| `srfst_strk000st016dp-010.txt` | cc50ded3d270f159aab06e299ff71c2c | a4a1795d8e60e8414ff7387324fbebaf | a4a1795d8e60e8414ff7387324fbebaf |
| `srfst_strk000st032dp000.txt` | 918902561f536ae0c1f512ed1a0a9e3d | 11537db8c0edd9e3567d5f0f9747e007 | 11537db8c0edd9e3567d5f0f9747e007 |
| `srfst_strk000st032dp-010.txt` | 6fab05edc0b84818e8e1f2fc73089601 | f5cfeeb5d4bdedca42196f9df55467ab | f5cfeeb5d4bdedca42196f9df55467ab |
| `srfst_strk000st048dp000.txt` | dc8602561425c363d730cf8cd5fe8972 | d843f833fddf0b17ab63a6851e189dd6 | d843f833fddf0b17ab63a6851e189dd6 |
| `srfst_strk-016st008dp000.txt` | 987725ba55f59f5b293069911a6b662e | 7070581cbbd9260d083b0fe12db8118c | 7070581cbbd9260d083b0fe12db8118c |
| `srfst_strk016st008dp000.txt` | a528664cd5ff0972279f7a2cf9c102f8 | 61761d3bf0a94163bad41179b931b2d1 | 61761d3bf0a94163bad41179b931b2d1 |
