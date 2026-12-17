# cmenlab sweep: tests completed (2026-12-10)

Data: `/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep/` (commit 3216623, cmenpy 2026b2,
cmenlab 2026a0; read-only). T = E − 1 in all three schedules; shifted suite with seeded per-coordinate shifts
(`shift_vectors.csv`).

| Suite | Blocks | Problem-D cells | Trials | Tests (3 pairs) |
|---|---|---|---|---|
| eng | 10 | 20 (RobotGripper excluded: copy of SCPP) | 9,450 run (incl. RGP) | 600 |
| cec | 50 | 150 | 67,500 | 4,500 |
| shifted | 60 | 66 | 29,700 | 1,980 |
| math | 60 | 219 | 98,550 | 6,570 |

All trials used exactly 50,000 NFE (checked by the benchmark owner; analyze.py asserts NFE ≤ 50,000 and that the
per-trial means equal all_metrics). Exact paired Wilcoxon (all 2^n sign flips), exact sign test for engineering pairs
with infeasible runs, Holm within suite × D × profile × pair, Friedman + Iman–Davenport, Vargha–Delaney A12.

Outputs: `results.md` (all tables, per D), `tests.csv`, `metrics.csv`, `friedman.csv`; Appendix A
(`docs/manuscript/sections/08_appendix_results.md`, 40 tables; 1,837 bold rows = 1,837 significant winners, checked
independently from tests.csv).

## Overview (pooled over D only for this note; the article reports per D)

W/T/L, first algorithm's side, Holm.

| Group | LN vs GWO, 5000×10 | LN vs GWO, all profiles | ILS vs GWO, 5000×10 | ILS vs GWO, all profiles |
|---|---|---|---|---|
| origin | 0/102/10 | 214/792/114 | 7/41/64 | 76/515/529 |
| off-origin | 0/46/8 | 49/357/134 | 24/17/13 | 283/132/125 |
| unverified | 0/33/8 | 0/348/62 | 13/23/5 | 133/254/23 |
| noisy (not evidence) | 0/12/0 | 22/94/4 | 0/0/12 | 0/11/109 |
| shifted | 0/60/6 | 8/521/131 | 38/8/20 | 386/152/122 |
| CEC2014 | 2/129/19 | 31/1250/219 | 46/74/30 | 519/776/205 |
| engineering | 0/13/7 | 0/121/79 | 1/10/9 | 55/100/45 |

Reading (to be checked by the advisor before it enters the article):
- GWO_LN wins against GWO only on origin-centred functions, and there mainly with large populations and few epochs at
  D ≥ 20 (for example 13/5/0 at 80D, 10×5000). In the confirmatory profile 5000×10 it never wins in any suite.
  Shifted, off-origin, CEC2014 and engineering: more losses than wins in every profile.
- ILSMGWO beats GWO on shifted, off-origin and CEC2014 functions in most profiles, loses on origin-centred functions
  from D = 50, and loses at high D with few epochs (shifted 120D, 10×5000: 0/3/8).
- Engineering: five problems have no feasible run by any algorithm in any profile (BPSP, HENDC1P, HENDC2P, PINBNSP,
  SCPP).

## Scale warnings (from the benchmark owner, checked here)

The tests are rank-based (signed ranks, signs, A12, Friedman on ranks), so a function's scale does not change any
outcome; only the printed means are huge. Values are finite everywhere.
- Mishra07, $(\prod x - D!)^2$: at D ≥ 50 every run of every algorithm gives the same value (std 0 at 80D), so all
  tests are ties. At 30D the runs sit within 0.8% of each other near $(30!)^2 \approx 7.0\times10^{64}$, and the 20/10
  wins/losses there are real but not meaningful progress. Already in the "unverified" group; for the advisor: keep it
  reported, or drop it at D ≥ 30 as degenerate (decide before writing, not after reading the outcome).
- Katsuura (up to 1.8e161 at 50D), Alpine02 (optimum scales as −2.808^D; unverified group), Mishra01, Mishra02 and
  XinSheYang01 (above 1e12 at 80D/120D): scale only; no rankings or means pooled across functions use raw values.
