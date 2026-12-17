# v4 run: tracking

- **Run by:** cmenlab-development, using `examples/gwo_v4.py`.
- **Code:** commit `2145c998fcd0efb26353ae9b485854f5f8696181`, branch `refactoring/cmenpy-2026b2`, not pushed. `uncommitted_changes=false`.
- **Versions:** cmenlab 2026a0, cmenpy 2026b2, opfunu-core 2026.0, enoppy-core 0.1.2.1, numpy 2.5.4, Python 3.13.15.
- **Design:**
  - Algorithms: LNGWO, GWO, ILSMGWO.
  - 30 runs, seeds 1000–1029, the same for all 3 algorithms.
  - 50,000 NFE, the 10 profiles.
  - Shift seed 2027.
- **Output:** `/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4/<suite>/<D>/E<e>xP<p>/`
  - Excel: the standard `metrics.xlsx` per block (one per profile).
  - Large data (`trajectories.csv.gz`, CSVs) is read from disk; integrity comes from `<suite>/MANIFEST.sha256`.
- **Log:** `examples_output/gwo_v4.log`
- **Checker:** `check_suite.py <suite_dir>`. It passed on the `--quick` output (2 trials, 500 NFE, 1 profile).

## Pre-run checks (2026-12-13)
- **LNGWO a(t=1):** between 1.56 and 1.99 across the 10 profiles; never 0. OK.
- **Eng re-evaluation:** 126 stored best solutions (21 × 3 × 2 seeds) re-evaluated with exact equality on fitness and CV: 0 differences. Integer rounding happens inside the problem, so it is the same for all algorithms. OK.

## Suites

| Suite | Problems | Dimensions | Blocks | Status | check_suite |
|---|---|---|---|---|---|
| eng | 21 | fixed | 10/10 | done, 43 min | PASS: 18,900 rows, 290-file manifest OK, 0 non-finite Fitness/CV |
| cec | 150 | 10/20/30/50/100 | 50/50 | done, 21,522 s (6.0 h) | PASS: 135,000 rows, manifest OK (sha da8c9a7b…), 0 non-finite |
| shifted | 66 | 10/20/30/50/80/120 | 60/60 | done, 3,742 s | PASS: 59,400 rows, manifest OK (sha 6b861bab…), 0 non-finite |
| math | 207 | 10/20/30/50/80/120 | 60/60 | done, 8,156 s | PASS: 186,300 rows, manifest OK (sha c81652af…), 0 non-finite |

## Notes
- The log shows enoppy `RuntimeWarning: divide by zero` (rwco_2020.py:87, where `x[3]` or `x[4]` = 0 at the bound). When eng arrives, check for inf/NaN in Fitness and how feasibility handles it.
- The standard export includes `friedman_rankings.csv` and `wilcoxon_analysis.csv`. They are not used as results: our analysis is paired Wilcoxon + Holm, per dimension.
- **eng (2026-12-13):**
  - `MANIFEST.sha256` sha256 = b476624f…24f5, which matches the reported value.
  - Overall feasible-trial rate: GWO 0.559, ILSMGWO 0.562, LNGWO 0.552 (descriptive only; no tests run).
  - The enoppy warnings did not produce inf or NaN anywhere in the suite.
- **Run complete (2026-12-14 05:08, log says `v4 finished`):** 180/180 blocks, 399,600 trial rows. All 4 suites PASS `check_suite`. The consolidated `sweep_metrics.xlsx` is at the root of v4.
- **Preliminary analysis (2026-12-14):** `analyze_v4.py` → `results_v4.md`, `tests_v4.csv` (13,320 tests = 4,440 cells × 3 pairs). Not yet reviewed by Opus; not in the manuscript.
