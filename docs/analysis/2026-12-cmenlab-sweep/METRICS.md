# GWOLN v2 analysis: metrics, groups, tests and ledger ids

Reference for co-authors and reviewers. It describes what the code does, not what it was meant to do. Sources: `analyze.py` (this folder; the source of truth for tests and groups), `docs/manuscript/ledger/build_ledger_v2.py`, `docs/manuscript/make_appendix_v2.py`, the headers of `metrics.csv`, `tests.csv`, `friedman.csv`, `matched.csv`, the cmenlab metric definitions (`cmenpylab/docs/metrics.md`) and `docs/manuscript/sections/04_experimental_design.md`. Where they disagree, the code wins and the difference is listed under "Discrepancies".

Algorithms: LNGWO (GWO_LN in the paper), ILSMGWO, GWO (greedy replacement). Pairs: LNGWO vs GWO, ILSMGWO vs GWO, ILSMGWO vs LNGWO. All three minimize.

## 1. Experimental setup in brief

- Budget: exactly 50,000 function evaluations per run, initial population included. `analyze.py` asserts `NFE <= 50,000` for every trial; `mean_nfe` is 50,000 in every row of `metrics.csv`.
- Runs: 15 per (problem, algorithm, profile); `n_trials = 15` in every row.
- Seeds: run i uses seed 42 + i, so 42 to 56. The three algorithms share the seed and therefore the initial population (the uniform initialization is the first use of the generator). Runs are paired by seed; the pairing is exact only at initialization.
- Profiles: ten, written epochs x population (E x N, E·N = 50,000): 10x5000, 25x2000, 50x1000, 100x500, 200x250, 250x200, 500x100, 1000x50, 2000x25, 5000x10. In the CSVs `epoch` is E and `pop_size` is N. A profile evolves E − 1 generations. The paper calls 5000x10 confirmatory and the other nine exploratory.
- Suites, dimensions and cells (a cell is one problem at one dimension; counts read from `metrics.csv`):

| Suite | Dimensions | Cells | Error reference |
|---|---|---|---|
| math (unshifted opfunu functions) | 10, 20, 30, 50, 80, 120 | 219 (38, 38, 37, 37, 35, 34 per D) | known or declared f* |
| shifted (11 opfunu functions with a shift) | 10, 20, 30, 50, 80, 120 | 66 (11 per D) | f* = 0 |
| cec (CEC2014, F1 to F30) | 10, 20, 30, 50, 100 | 150 (30 per D) | f* = 100k for function k |
| eng (enoppy RWCO 2020) | fixed per problem (`dimension = "fixed"`, `ndim` 2 to 48) | 20 | none (`f_global` empty) |

- A block is one suite at one dimension and one profile (engineering: one block per profile). Nothing is pooled over dimensions in any test, rank or effect size.
- Shift rule (shifted suite): f_shift(x) = f(x − o), o_d ~ U(0.8 lb_d, 0.8 ub_d) per coordinate, drawn from a generator seeded by the triple (2014, D, function index); coordinates that would put x* + o outside the bounds are redrawn. The bounds are not moved. One vector per function and dimension, shared by all algorithms and runs. Vectors are stored in `shift_vectors.csv` (columns problem, dim, coordinate, shift, x_global), written by the sweep script into the sweep output folder (`/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep/shift_vectors.csv`).
- Excluded as duplicate: `Enoppy_RobotGripperProblem_5D` (a line-for-line copy of StepConePulleyProblem, SCPP). `analyze.py` drops it from both `all_metrics.csv` and `trial_results.csv`.

## 2. Per-run and per-cell metrics

### 2.1 Rules applied before any statistic

- Snapping. For math, shifted and cec, each run's final value within 1e-8 of f* is set to f* (`snap`, tolerance `TOL = 1e-8`) before anything else in `analyze.py`. The snapped values feed the Wilcoxon tests, A12 and the `value` column (mean of the 15 snapped runs). Engineering is not snapped (`f_global` is empty). The error columns `err_*` and `success_rate_pct` in `metrics.csv` are cmenlab's own, computed from unsnapped runs (`success_rate_pct` counts |f − f*| <= 1e-8, so it agrees with snapping); the appendix additionally prints any `err_*` statistic below 1e-8 as 0.
- Raw-versus-summary check. For every problem and algorithm the mean of the raw trials in `trial_results.csv` must equal `mean` in `all_metrics.csv` (rtol 1e-6), else the script stops.
- Engineering penalized value (the stored `Fitness`, and the objective the algorithms minimize): f(x) + 1e8 · Σ max(0, c_k(x)), where c_k = g_k for inequalities and |h_k| − 1e-4 for equalities during the search. The algorithms use no other constraint handling.
- Engineering feasibility (analysis only; the single definition used): a run is feasible when CV <= 1e-6, with CV = Σ max(0, g_i) + Σ max(0, |h_j| − 1e-6). The column `Feasible` of `trial_results.csv` carries it and `Constraint_Violation` carries CV. The search tolerance (1e-4) and the feasibility tolerance (1e-6) differ on purpose.
- Engineering statistics (`best`, `median`, `mean`, `std`, `iqr`) cover all 15 runs, feasible or not. `feas_rate_pct` and `mean_cv` are the feasibility and violation summaries.

### 2.2 Columns of `metrics.csv`

One row per (problem, algorithm, profile); 13,650 rows = 455 cells x 10 profiles x 3 algorithms. N = 15 runs, f_k the final best value of run k, "minimization" throughout (`maximize` is False everywhere).

"Used where": appendix = a column printed in `08_appendix_results.md`; text = analysed or cited in the manuscript sections or ledger; not used = present in the CSV, not analysed.

| Column | Definition | Used where |
|---|---|---|
| `problem`, `algorithm`, `problem_category`, `ndim`, `n_trials` | Identifiers; `n_trials` = N = 15 | text (ids, counts) |
| `suite`, `dimension`, `epoch`, `pop_size` | Added by `analyze.py` from the folder path `<suite>/<dim>/E<e>xP<p>`; `dimension` is e.g. `10D`, or `fixed` for eng | text, appendix (blocks, tables) |
| `best` | min_k f_k | appendix (eng) |
| `worst` | max_k f_k | not used |
| `mean` | (1/N) Σ f_k | appendix (eng); also used to flag "declared f* not a lower bound" |
| `median` | median of f_k | appendix (eng); ledger `err:` for eng |
| `std` | sample standard deviation of f_k, ddof = 1 | appendix (eng) |
| `iqr` | Q0.75 − Q0.25 of f_k | not used |
| `mean_time_s` | mean wall-clock seconds per run | not used |
| `mean_nfe` | mean evaluations per run (all 50,000); checked by ledger `count:nfe` | text (budget check) |
| `f_global` | f*; empty for eng | text (error reference, snapping) |
| `err_best` | min_k abs(f_k − f*) | appendix (math, shifted, cec) |
| `err_mean` | (1/N) Σ abs(f_k − f*) | appendix |
| `err_median` | median of abs(f_k − f*) | appendix; ledger `err:` (non-eng) |
| `err_std` | sample std (ddof = 1) of abs(f_k − f*) | appendix |
| `success_rate_pct` | 100/N · #{k : abs(f_k − f*) <= 1e-8} | appendix (SR); ledger `succ:` (non-eng) |
| `auc_norm` | mean over runs of the trapezoidal area under the convergence curve, normalized: ∫ (f(t) − f_min)/(f(0) − f_min + 1e-12) dt; lower is faster anytime convergence | not used |
| `nfe_to_target` | mean NFE to first reach abs(f − f*) <= 1e-8, over successful runs; empty if none | not used (paper: no target or ERT analysis) |
| `ert` | Σ_k NFE_k^hit / N_succ, with NFE^hit the NFE at first hit (success) or the full NFE (failure); `inf` if N_succ = 0 | not used |
| `mean_diversity` | mean over epochs of the mean absolute deviation of the population from its per-dimension median | not used (paper: stored for convergence plots) |
| `final_diversity` | the same diversity at the last epoch | not used |
| `mean_exploration_pct` | mean over epochs of D(t)/D_max · 100 | not used |
| `mean_exploitation_pct` | mean over epochs of (1 − D(t)/D_max) · 100 | not used |
| `stagnation_epochs` | rounded mean over runs of the trailing epochs with no improvement of the global best beyond 1e-8 | not used |
| `pop_std_final` | mean over runs of the std of population fitness at the last epoch | not used |
| `x_err_mean` | mean over runs of ‖x_best − x*‖₂ / √D; empty if x* is unavailable | not used |
| `feas_rate_pct` | 100/N · #{k : CV_k <= 1e-6}; empty for non-eng | appendix (Feas); ledger `succ:` (eng), `feas:`; defines `eng-never` |
| `mean_cv` | (1/N) Σ CV_k; empty for non-eng | appendix (CV, eng) |
| `maximize` | sense flag (False everywhere) | not used |
| `stop_reasons` | stop reason per run set (`fe:15`: all 15 runs stopped on the evaluation budget) | not used |
| `friedman_rank`, `wilcoxon_p`, `wilcoxon_sign` | cmenlab's own ranking and Wilcoxon (scipy, normal approximation) columns | not used; `analyze.py` recomputes everything exactly |
| `group` | analysis group (Section 3) | text, appendix, ledger |
| `value` | mean of the 15 snapped runs (eng: mean penalized value, unsnapped); the quantity ranked by Friedman | text (Friedman input) |

Note on `err_*` for eng: with `f_global` empty these are empty; the ledger and appendix use `median`, `mean` and so on (penalized value) instead.

## 3. Groups

The `group` column is assigned in `analyze.py` and is identical in `metrics.csv` and `tests.csv`. Counts are cells (problem-dimension), from `metrics.csv`.

| Group | Definition | Cells |
|---|---|---|
| `origin` | math cell whose optimum is at the origin: f(0) = f* within 1e-6·max(1, abs(f*)) (label from `../2026-12-07-sweep/optima.csv`) | 112 |
| `off-origin` | math cell with f(x*) = f* but f(0) != f*; unshifted, the optimum is off the origin because of the formula | 54 |
| `unverified` | math cell where neither check confirms the declared f* | 38 |
| `noisy` | Quartic and XinSheYang01 (forced to noisy in `analyze.py`, although `optima.csv` lists XinSheYang01 as origin) | 12 |
| `degenerate` | Mishra07 at D >= 30 (30D, 50D, 80D) | 3 |
| `shifted` | the shifted suite | 66 |
| `cec` | the CEC2014 suite | 150 |
| `eng-solvable` | engineering problem with at least one feasible run by some algorithm in some profile | 15 |
| `eng-never` | engineering problem whose maximum `feas_rate_pct` over all algorithms and profiles is 0: BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D, SCPP_5D | 5 |
| `unclassified` | math cell absent from `optima.csv` (currently empty) | 0 |

The math groups sum to 219 (112 + 54 + 38 + 12 + 3). Origin has 19 functions at D = 10, 20, 30, 50 and 18 at D = 80, 120.

Why `degenerate`. Mishra07 is (∏x_i − D!)² on [−10, 10]^D. Since abs(∏x_i) <= 10^D and 10^D < D! for D >= 25, the stated f* = 0 cannot be reached inside the bounds. The rule is fixed a priori (`DEGENERATE_FROM = {"Mishra07": 30}`), independent of outcomes. The three cells are kept in the Holm family and in the appendix (marked §) but are excluded from the text counts and from the math Friedman sets. Mishra07 has no 120D cell in the data.

Other points:
- RobotGripperProblem is excluded as a duplicate of SCPP (Section 1).
- `eng-never` problems are compared by violation only (Section 4.2) and are kept out of `eng-solvable`. The appendix marks them with an asterisk.
- The appendix additionally relabels as `unverified` any math/shifted/cec cell whose mean falls below f* − 1e-6 (declared f* is not a lower bound). In the current data this changes nothing: all 18 such cells are already `unverified`. For `unverified` cells the appendix prints raw objective values and no success rate.
- Holm families are blocks, not groups (Section 4.3). Groups are reporting strata.

## 4. Statistical tests, exactly as implemented

Notation: for a pair (first, second) and one problem, x_i and y_i are the 15 snapped final values of first and second at seed i (eng: unsnapped penalized values). All comparisons are from the first algorithm's side. Smaller is better.

### 4.1 Exact Wilcoxon signed-rank (`signed_rank_exact`)

Used for every non-engineering problem, and for engineering pairs in which all 15 runs of both algorithms are feasible.

1. d_i = y_i − x_i (positive: first is better). NaN differences are dropped.
2. Zero differences are dropped; n = number of nonzero differences.
3. If n = 0, the pair is a tie: p = 1 and signed sum = 0.
4. Ranks of abs(d_i) with midranks for ties (`scipy.stats.rankdata`). Statistic S = Σ rank_i · sign(d_i).
5. p is two-sided and exact: enumerate all 2^n sign vectors s in {−1, +1}^n, compute Σ s_i · rank_i, and p = fraction with abs(sum) >= abs(S) − 1e-9. No normal approximation, no continuity correction. With n = 15 the smallest p is 2^−14.
6. `direction` = S (positive favours first); `test` = `wilcoxon`.

### 4.2 Exact sign test for engineering pairs with infeasible runs

Used when at least one run of either algorithm is infeasible (297 of the 13,650 tests, all eng). Per-seed lexicographic order, with f1, f2 the feasibility flags of seed i:

- first better at seed i: f1 and not f2; or both feasible and x_i < y_i; or both infeasible and CV_first,i < CV_second,i.
- second better: the mirror image. Anything else (including equal values) is a tie and is dropped.

With w wins and l losses, n = w + l, k = min(w, l): p = min(1, 2 · Σ_{i<=k} C(n, i) / 2^n); p = 1 if n = 0. `direction` = w − l; `test` = `sign`. Feasible-versus-infeasible beats the objective, so the sign test compares what the penalty could not.

### 4.3 Holm and W/T/L outcome

- Family: all problems of one (suite, dimension, profile, pair), i.e. `tests.groupby([suite, dimension, epoch, pair])`. Family sizes: cec 30, shifted 11, math 34 to 38, eng 20 (eng-solvable and eng-never problems share a family). Groups do not split families. No correction across profiles, dimensions, suites or pairs.
- Holm step-down: sort p ascending; adjusted p_(i) = min(1, max_{j<=i} (m − j + 1) · p_(j)), with m the family size. Stored as `p_holm`.
- Outcome (alpha = 0.05): `T` if `p_holm >= 0.05`; else `W` if `direction > 0`, else `L`. W/T/L tables count these per group, per dimension and profile ("W/T/L" is wins/ties/losses of the first algorithm). Sums over D appear only as summaries and are never presented as one test.

### 4.4 Vargha–Delaney A12

- Non-eng and all-feasible eng pairs: A12 = P(x < y) + 0.5 · P(x = y) over all 15 x 15 run pairs (NaN removed). Above 0.5 favours the first algorithm.
- Eng pairs with infeasible runs (lexicographic all-pairs version): the same formula, where "x_i better than y_j" and "worse" use the lexicographic rule of Section 4.2 on all 225 pairs (i, j): A12 = mean(better) + 0.5 · mean(neither better nor worse).
- Reported as the median over the problems of a group (ledger `a12:`), per dimension and profile.

### 4.5 Friedman ranks and Iman–Davenport (`friedman.csv`)

- Input per problem and profile: `value` (mean of the 15 snapped runs) for each algorithm.
- Non-eng ranks: `groupby(suite, dimension, epoch, problem).rank()`, average ranks for ties, rank 1 best.
- Eng ranks: sort the three algorithms by `feas_rate_pct` descending, then `value` ascending, and assign 1, 2, 3 in that order (`cumcount`; ties are not averaged).
- Sets (one row per set, dimension and profile; the column `suite` of `friedman.csv` holds the set name):
  - `origin`, `off-origin`, `shifted`, `cec`: the cells of that group;
  - `eng`: `eng-solvable` plus `eng-never` (20 problems);
  - `eng-solvable`: the 15 solvable problems.
  - `noisy`, `unverified` and `degenerate` are left out. `friedman.csv` has 250 rows (cec 50, shifted 60, origin 60, off-origin 60, eng 10, eng-solvable 10); `D` is `fixed` for eng.
- Columns `rank LN`, `rank ILS`, `rank GWO` are mean ranks over the `problems` rows (n).
- Statistic, with k = 3 algorithms and R̄_j the mean rank: χ² = 12n/(k(k+1)) · (Σ R̄_j² − k(k+1)²/4); F_ID = (n − 1)χ² / (n(k − 1) − χ²); p from the F distribution with k − 1 and (k − 1)(n − 1) degrees of freedom. NaN if n < 2 or the denominator is not positive (no NaN in the current file).

### 4.6 Matched unshifted/shifted comparison (`matched.csv`)

- Eight functions present in both the math and shifted suites: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon, Zacharov (function name = problem name with `Shifted_`, `Opfunu_` and `_<D>D` removed).
- Rows of `tests.csv` with pair LNGWO vs GWO, suite math or shifted, one of the eight functions; column `version` = `unshifted` (math) or `shifted`. 960 rows = 2 versions x 8 functions x 6 D x 10 profiles.
- No re-testing and no second Holm: `p_holm` and `outcome` are those of the original block (the math family of 34 to 38 problems or the shifted family of 11). W/T/L is counted over the eight functions, per dimension, and summed over D as a summary. The comparison is descriptive; no interaction test.

### 4.7 Bolding rule (appendix, `make_appendix_v2.py`)

An algorithm is the winner of a cell-profile row only when it has outcome W against both other algorithms (Holm-adjusted p < 0.05 in both of its pairs). Only the median and mean columns (`err_median`, `err_mean`; eng: `median`, `mean`) of the winner are bold; otherwise nothing is bold. For engineering the winner must also have the highest `feas_rate_pct` of the three algorithms and that rate must be above 0. Tables A1 onward are generated, per suite and profile; never edit them by hand.

## 5. Ledger ids (`claims_ledger_v2.json`)

`build_ledger_v2.py` reads `tests.csv`, `metrics.csv`, `friedman.csv`, `matched.csv` and writes `docs/manuscript/ledger/claims_ledger_v2.json` (44,116 entries; each `{id, value, source}`) and `ledger_v2_summary.md`. Writers cite an id in the text as `<!-- L:<id> -->`, placed after the sentence it supports; several ids may share one comment, separated by `;`.

Tokens. Profile: `<E>x<N>`, e.g. `5000x10`. Pair: `LN-GWO` (LNGWO vs GWO), `ILS-GWO` (ILSMGWO vs GWO), `ILS-LN` (ILSMGWO vs LNGWO). Group: as in Section 3. D: `10D`, ..., `fixed` for eng.

| Prefix | Example id | Meaning (value) |
|---|---|---|
| `wtl:<pair>:<group>:<D>:<profile>` | `wtl:ILS-GWO:cec:100D:1000x50` | "W/T/L" string of the Holm outcomes of that group, dimension and profile (here `17/5/8`) |
| `wtl-sum:<pair>:<group>:<profile>` | `wtl-sum:ILS-GWO:cec:1000x50` | W/T/L summed over D, one profile; summary only |
| `wtl-sum:<pair>:<group>:all` | `wtl-sum:ILS-GWO:cec:all` | W/T/L summed over D and all profiles; summary only |
| `a12:<pair>:<group>:<D>:<profile>` | `a12:ILS-GWO:cec:100D:1000x50` | median A12 of the group, rounded to 2 decimals |
| `friedman:<set>:<D>:<profile>` | `friedman:cec:10D:10x5000` | text `rank LN / rank ILS / rank GWO; F_ID = ..; p = ..`; `<set>` as in Section 4.5 |
| `feas:<algorithm>:<profile>` | `feas:GWO:1000x50` | mean `feas_rate_pct` over the 15 `eng-solvable` problems, 1 decimal |
| `eng:never-feasible` | `eng:never-feasible` | the five `eng-never` problems (names without `Enoppy_`) |
| `matched:LN-GWO:<unshifted\|shifted>:<D>:<profile>` | `matched:LN-GWO:shifted:10D:1000x50` | W/T/L of LNGWO vs GWO on the eight matched functions |
| `matched:LN-GWO:<version>:all:<profile>` | `matched:LN-GWO:shifted:all:1000x50` | the same summed over D |
| `outcome:<pair>:<problem>:<profile>` | `outcome:LN-GWO:CEC14_F10: Shifted Schwefel’s Function_100D:1000x50` | `W`, `T` or `L` for one problem; problem name exactly as in `metrics.csv` |
| `err:<algorithm>:<problem>:<profile>` | `err:LNGWO:CEC14_F1: Rotated High Conditioned Elliptic Function_100D:1000x50` | median error to f* (`err_median`, 4 significant digits); eng: median penalized value (`median`). `<algorithm>` is `LNGWO`, `ILSMGWO` or `GWO` |
| `succ:<algorithm>:<problem>:<profile>` | `succ:LNGWO:CEC14_F1: ...:1000x50` | `success_rate_pct` (% runs within 1e-8 of f*); eng: `feas_rate_pct`; 1 decimal |
| `count:cells:<suite>` | `count:cells:cec` | number of cells in the suite (150) |
| `count:cells:<group>:<D>` | `count:cells:eng-never:fixed` | cells per group and dimension |
| `count:tests`, `count:tests:sign` | `count:tests` | number of tests (13,650) and of sign tests (297) |
| `count:trials-per-cell`, `count:nfe` | `count:nfe` | 15 and 50,000 (the build asserts one distinct value for each) |

Counts by prefix in the current file: outcome 13,650; err 13,650; succ 13,650; wtl 1,200; a12 1,200; wtl-sum 297; friedman 250; matched 140; count 48; feas 30; eng 1.

The hand-written ids with an `X-` prefix (e.g. `L:X-nfe-budgets`) and the `R<profile>-...` ids in sections 00 to 07 belong to the v1 ledger (`claims_ledger.json`), not to this scheme (see Discrepancies).

## 6. Reproduction

All commands run from the repo root `/home/deal/Documents/Papers/F56-GWOLN` with `.venv/bin/python`. The sweep folder is read-only.

```bash
cd /home/deal/Documents/Papers/F56-GWOLN

# 1. analysis: argument = sweep output folder; writes metrics.csv, tests.csv, friedman.csv, matched.csv
#    next to the script and the tables on stdout (results.md)
.venv/bin/python docs/analysis/2026-12-cmenlab-sweep/analyze.py \
  /home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep \
  > docs/analysis/2026-12-cmenlab-sweep/results.md

# 2. claims ledger: writes claims_ledger_v2.json and ledger_v2_summary.md in docs/manuscript/ledger/
.venv/bin/python docs/manuscript/ledger/build_ledger_v2.py

# 3. Appendix A: complete per-test tables; optional args ANALYSIS_DIR and OUT
.venv/bin/python docs/manuscript/make_appendix_v2.py
#    default output: docs/manuscript/sections/08_appendix_results.md

# 4. figures that do not depend on sweep data (and the sweep-based ones in the same script)
.venv/bin/python docs/manuscript/figures/make_figures_v2.py
```

`analyze.py` also reads `docs/analysis/2026-12-07-sweep/optima.csv` for the math groups. `make_appendix_v2.py` needs `.agents/skills/research-article-team/scripts/results_tables.py`; `make_figures_v2.py` needs `.agents/skills/metaheuristic-paper-style/scripts/figure_style.py`.

## Discrepancies

1. Unverified count. Paper Table 4 lists 41 unverified cells (8 functions). Code gives 38, because Mishra07 at 30D, 50D and 80D is `degenerate`. The group totals still sum to 219. The paper does not yet name the `degenerate` group in Table 4.
2. Engineering exclusions. Paper 4.1.4 says PDP, PFSP and TRP are excluded for having no feasible run and that SCPP stays. The sweep holds exactly 20 engineering problems, and the code defines a different set of five never-feasible problems inside them (BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP). The paper does not mention the `eng-never` group or the `eng-solvable` (15) split.
3. Friedman details not in the paper. Paper 4.5 says ties get average ranks and engineering is ranked by feasibility then mean objective. The code uses average ranks only for non-engineering problems; engineering ranks are assigned by sort order without averaging. `eng-never` problems are ranked by mean penalized `value` (feasibility is 0 for all), not by violation. Friedman is run on two engineering sets (`eng` with 20 problems and `eng-solvable` with 15), which the paper does not describe.
4. Holm family. Paper 4.5 words it as the problems of one block, which matches the code, but the family includes every group of the suite (math 34 to 38 problems including noisy, degenerate and unverified; eng includes eng-never). The matched comparison reuses the math and shifted Holm results and is not re-corrected over the eight functions.
5. `analyze.py` docstring lists three CSV outputs; it writes four (`matched.csv` too). The ledger docstring group list omits `unclassified` (empty in the data).
6. cmenlab `metrics.md` describes cmenlab's own Wilcoxon (scipy, tie correction, normal approximation when applicable), Holm grouped by dimension and Friedman ranks by `mean`. The columns `friedman_rank`, `wilcoxon_p` and `wilcoxon_sign` in `metrics.csv` come from that and are not used; `analyze.py` replaces them with the exact tests above. cmenlab's `err_*` are computed on unsnapped runs; snapping happens only in `analyze.py`.
7. Paper 4.4 says the paper stores per-epoch means of best fitness, diversity and exploration; `metrics.csv` carries only scalar summaries (`mean_diversity`, `final_diversity`, `mean_exploration_pct`, and so on). No analysis step here uses per-epoch data.
8. Ledger citations in the manuscript. Sections 00 to 07 currently cite v1 ids (`L:R10x5000-...`, `L:X-...`, with 30 runs per cell). Those ids do not exist in `claims_ledger_v2.json`; the sections must be rewritten to the Section 5 scheme.
9. `STATUS.md` in this folder reports 9,450 engineering trials including RobotGripper; the analysis uses 20 problems (9,000 runs: 20 x 10 profiles x 3 algorithms x 15).
