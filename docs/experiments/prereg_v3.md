# Pre-registration v3: confirmatory replication and additional GWO variants

Written 2026-12-10, before any of the runs below exist. The file is frozen once written; its sha256 is recorded in the
request sent to cmenlab-development. Any later change goes in a separate, dated amendment file and never in this one.

Background:
- The exploratory sweep of 2026-12-10, analysed in `docs/analysis/2026-12-cmenlab-sweep/` and called the "v2 data"
  here, showed that GWO_LN's gains over GWO at few epochs on origin-centred functions largely disappear on the shifted
  versions.
- That comparison was post hoc (Gate-3 findings 6 and 7). This file pre-declares the test that replicates it, a control
  that separates two explanations, and the questions put to two published variants.

## 1. Algorithms
- **LN:** GWO_LN, as run in v2 (cmenlab commit 3216623).
- **GWO:** GWO with greedy replacement, as in v2.
- **ILS:** ILSMGWO, as in v2.
- **mGWO:** Mittal et al. (2016), with the exponential decay of a. Same greedy and clipping conventions as GWO, and the
  same horizon T = E − 1.
- **I-GWO:** Nadimi-Shahraki et al. (2021), with dimension learning-based hunting. This is not IGWO by Long et al. (2018).
  Each iteration evaluates about 2N candidates, so it receives the same exact 50,000 evaluations with the profile's N
  and as many iterations as the budget allows. The run stops at exactly 50,000 evaluations.

Both new variants are implemented from the papers, not from any third-party library. The implementation is reviewed
here before any long run.

## 2. Part A: confirmatory replication (primary)
- **Functions:** the 8 functions present both unshifted and shifted in v2: Ackley01, Alpine01, ChungReynolds,
  Csendes, DixonPrice, Griewank, Salomon and Zacharov.
- **Dimensions:** D = 10, 20, 30, 50, 80, 120.
- **Versions:**
  1. Unshifted, with opfunu's own bounds.
  2. Shifted. o_d ~ U(0.8 l_d, 0.8 u_d), redrawn per coordinate, using **fresh** shift seeds (2027, D, index). These
     differ from v2's (2014, D, index).
  3. **Moved bounds.** The function is unshifted, so the optimum stays where opfunu puts it, but the box is translated:
     [l_d + 0.3 w_d, u_d + 0.3 w_d], where w_d = u_d − l_d. The optimum remains inside the box, while the origin, the
     box centre and the initial-population mean no longer coincide. If a function is not defined on the moved box, it
     is dropped and listed. Nothing is substituted for it.
- **Profiles:** 10×5000 is primary; 100×500 and 5000×10 are secondary.
- **Runs:** 30 per cell, seeds 1000–1029, shared by all algorithms, with identical initial populations within a version.
- **Budget:** exactly 50,000 evaluations, with the initial population counted.

### Primary hypothesis P1 (directional, one-sided)
- For each (function, D) cell at 10×5000, compute Δ = A12(LN vs GWO, unshifted) − A12(LN vs GWO, shifted). A12 > 0.5
  means LN is better.
- **H0:** the median of Δ is 0. **H1:** Δ > 0, i.e. LN's advantage is larger when the optimum is at the origin.
- **Test:** exact one-sided sign test over the 48 cells, with zeros dropped. α = 0.05.

### Secondary hypotheses
- **S1:** the same P1 test at 100×500 and at 5000×10. Holm across the two.
- **S2 (moved-bounds control, two-sided):** compute Δ' = A12(unshifted) − A12(moved) at 10×5000, then run an exact
  two-sided sign test. The reading is declared now:
  - Δ' ≈ 0, i.e. the gain persists when the box moves: the gain follows the coordinate origin, as in the origin term of
    eq. (11) in Section 3.
  - Δ' > 0, i.e. the gain vanishes: the gain follows the box centre and the initial-population mean.
  - Δ' < 0 has no prepared interpretation and will be reported as such.
- **S3:** per-cell outcomes. Exact paired Wilcoxon, Holm within version × D × profile × pair over the **same 8
  functions** on every side, so the family sizes are equal. A12 is reported with a bootstrap 95% CI (10,000 resamples).
- **Ties:** classified as follows.
  - *ceiling*: both algorithms reach f* within 1e-8 in all runs.
  - *floor*: neither algorithm's median final error is below the median best error of the initial population. This
    needs the init-best output from §4.
  - *unresolved*: everything else.

## 3. Part B: variants through the v2 sweep
- **Setup:** mGWO and I-GWO are run on exactly the v2 design: the same suites, the 10 profiles, 15 runs, seeds 42–56 and
  shift vectors (2014, D, index). They are compared with the v2 GWO, LN and ILS runs, provided the bit-identity check in
  §5 passes.
- **Families:** a separate Holm family for each new pair, so no v2 result changes. The 3-algorithm Friedman stays as
  published, and a 5-algorithm Friedman is added next to it.

### Pre-declared questions
For each V ∈ {mGWO, I-GWO}, against GWO:
- **Q1:** on the origin group, net wins (wins − losses) are larger at 10×5000 than at 5000×10 for at least 4 of the
  6 D. Yes or no.
- **Q2:** on the shifted suite and on CEC2014, net wins are ≤ 0 in every profile at every D. Yes or no. The number of
  violating cells is reported.
- **Q3:** Q1 and Q2 hold for V in the same direction as for LN. If so, the pattern is not specific to LN.

These questions are descriptive. They generalise the v2 observations, and they are answered as stated, whatever the
outcome.

## 4. Outputs required for every new run
- **Per-run results:** final value, the full best-so-far trajectory (NFE, best), and feasibility/CV for engineering.
- **Best of the initial population** for each run.
- **Shift and moved-bound vectors** saved as CSV.
- The commit hash and the library versions.

## 5. Integrity checks before the long runs
- Re-run one v2 block, math 30D E5000xP10, for LN, GWO and ILS at the current code. `trial_results.csv` must be
  bit-identical to v2. If it is not, the three algorithms are re-run for Part B as well.
- Run each new variant on a 2-D sphere and check its decrease and its NFE accounting.

## 6. What is not changed
The v2 data, tests, Holm families and the Gate-2 numbers are unchanged. Part A is reported as the confirmatory test of
the v2 observation. Part B is reported as an extension of the sweep.
