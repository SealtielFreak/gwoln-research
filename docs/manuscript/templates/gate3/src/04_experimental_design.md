## 4. Experimental Design

We evaluate ILSMGWO against GWO with greedy replacement on four problem suites at ten budget profiles of one total budget, and we run an ablation of ILSMGWO's components on the same problems, seeds and profiles. Every arm receives the same budget, seeds and initial populations, and tests are computed one dimension at a time. Suites are presented shifted first, because functions whose optimum is not at the origin are the evidence that counts for a GWO variant (Section 2.4). The design does not follow the CEC protocol (Section 4.7).

### 4.1 Problems

A *function-dimension cell* is one function at one dimension. A *test* is one cell at one budget profile (Section 4.3), so each suite contributes ten tests per cell to every contrast. Table 2 summarizes the suites; each contrast has 4430 tests <!-- L:count:tests:main -->.

**Table 2.** Problem suites: source, number of function-dimension cells, dimensions, optimal value, and number of tests per contrast (cells times ten profiles).

| Suite | Source | Cells | Dimensions $D$ | $f^*$ | Tests per contrast |
|---|---|---|---|---|---|
| shifted | 11 functions with a seeded shift (Section 4.1.1) | 66 <!-- L:count:problems:shifted --> | 10, 20, 30, 50, 80, 120 | 0 | 660 <!-- L:count:cells:shifted --> |
| CEC2014 | opfunu `cec2014`, F1–F30 (Liang et al., 2013) | 150 <!-- L:count:problems:cec --> | 10, 20, 30, 50, 100 | $100k$ for function $k$ | 1500 <!-- L:count:cells:cec --> |
| unshifted math | opfunu name-based functions (Van Thieu, 2024) | 207 <!-- L:count:problems:math --> | 10, 20, 30, 50, 80, 120 | declared by the library | 2070 <!-- L:count:cells:math --> |
| engineering | enoppy RWCO 2020 problems [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]] | 20 distinct problems <!-- L:count:problems:eng --> | fixed per problem (2 to 48) | none published here | 200 <!-- L:count:cells:eng --> |

#### 4.1.1 Shifted functions

The shifted suite has 11 functions <!-- L:count:problems:shifted:10D --> at each of six dimensions. Each function is evaluated as $f_{\mathrm{sh}}(x) = f(x - o)$, where $f$ is the base function and $o \in \mathbb{R}^D$ a shift vector, in the CEC style: each coordinate is drawn as $o_d \sim U(0.8\,lb_d,\ 0.8\,ub_d)$, the optimum moves to $x^* = x^*_{\mathrm{base}} + o$, any coordinate with $x^*_d$ outside $[lb_d, ub_d]$ is redrawn until it lies inside, and $f^* = 0$. The generator is seeded with the triple (shift seed 2027, $D$, function index), so every algorithm sees the same $o$ for a given function and dimension, and the vectors for different dimensions are independent draws. They are stored in `shift_vectors.csv`. The bounds are not moved, so the suite tests sensitivity to where the optimum lies and not invariance to translation (Section 4.7).

**Table 3.** Shifted suite: base function, search domain (the same in every coordinate), and base optimum $x^*_{\mathrm{base}}$ before the shift. Eight functions come from opfunu (Van Thieu, 2024). Sphere, Rastrigin and Rosenbrock are implemented in the experiment framework, and the shift wrapper is the framework's. Every function uses the shift rule above and has $f^* = 0$.

| Base function | Search domain | Base optimum $x^*_{\mathrm{base}}$ |
|---|---|---|
| Ackley01 | $[-35, 35]^D$ | $\mathbf{0}$ |
| Alpine01 | $[-10, 10]^D$ | $\mathbf{0}$ |
| ChungReynolds | $[-100, 100]^D$ | $\mathbf{0}$ |
| Csendes | $[-1, 1]^D$ | $\mathbf{0}$ |
| DixonPrice | $[-10, 10]^D$ | nonzero, from the library |
| Griewank | $[-100, 100]^D$ | $\mathbf{0}$ |
| Rastrigin | $[-5.12, 5.12]^D$ | $\mathbf{0}$ |
| Rosenbrock | $[-30, 30]^D$ | $\mathbf{1}$ |
| Salomon | $[-100, 100]^D$ | $\mathbf{0}$ |
| Sphere | $[-100, 100]^D$ | $\mathbf{0}$ |
| Zacharov | $[-5, 10]^D$ | $\mathbf{0}$ |

Zacharov has an asymmetric box, so for it the origin is not the center of the domain even before the shift.

#### 4.1.2 CEC2014

The CEC2014 suite has 30 functions, F1 to F30, taken from the opfunu implementation of the 2014 definitions (Liang et al., 2013): three unimodal, thirteen simple multimodal, six hybrid and eight composition functions. They are shifted, and most are rotated, on the domain $[-100, 100]^D$, and $f^*_k = 100k$ for function $k$. We use the dimensions the suite defines up to 100, namely 10, 20, 30, 50 and 100, with 30 <!-- L:count:problems:cec:10D --> functions at each dimension. The budget is not the CEC budget (Section 4.3).

#### 4.1.3 Unshifted math functions, grouped by optimum location

The math suite takes the functions that opfunu provides by name, at $D = 10, 20, 30, 50, 80$ and $120$. It has 207 cells <!-- L:count:problems:math -->, with 36 <!-- L:count:problems:math:10D -->, 36 <!-- L:count:problems:math:20D -->, 35 <!-- L:count:problems:math:30D -->, 35 <!-- L:count:problems:math:50D -->, 33 <!-- L:count:problems:math:80D --> and 32 <!-- L:count:problems:math:120D --> functions at the six dimensions. Quartic and XinSheYang01 are excluded because they contain random noise terms, and Deb03 because it is NaN almost everywhere. Other cells are left out where the function cannot be used: OddSquare from $D = 30$ (its evaluation raises an error), Katsuura from $D = 80$ (overflow), Mishra07 at $D = 120$, and LennardJones at $D = 80$ and $120$ (the library returns a six-dimensional version, which the dimension filter drops).

We label each cell by where its optimum lies, evaluating the function at the origin and at the library's stated optimum (`optima.csv`). In the *origin* group, $f(\mathbf{0})$ equals the declared $f^*$ within $10^{-6}\max(1, |f^*|)$. In the *off-origin* group, $f(\mathbf{0})$ does not equal $f^*$ but $f(\mathbf{x}^*)$ does, for the library's $\mathbf{x}^*$. In the *unverified* group a declared $f^*$ exists but could not be confirmed: neither condition holds, so the declared value is not reproduced by the library's own optimum. The groups are sets of different functions, so a difference between groups is a difference between function sets, not between two versions of one function.

**Table 4.** Unshifted math suite, grouped by optimum location. Dimension ranges in parentheses show where a function has fewer than six cells.

| Group | Functions | Cells |
|---|---|---|
| origin | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura ($D \le 50$), Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum | 112 <!-- L:count:fdcells:math:origin --> |
| off-origin | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic | 54 <!-- L:count:fdcells:math:off-origin --> |
| unverified $f^*$ | Alpine02, Deb01, EggHolder, LennardJones ($D \le 50$), Mishra07 ($D \le 80$), OddSquare ($D \le 20$), Parsopoulos, Rana | 41 <!-- L:count:fdcells:math:unverified --> |

#### 4.1.4 Engineering problems

The engineering suite is the real-world constrained collection of enoppy (RWCO 2020) [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]]. The collection has 24 problems, and 21 were run. Three, PDP, PFSP and TRP, were not run, because earlier runs found no feasible point on them; we do not claim that no feasible point exists. Of the 21 run problems, RobotGripperProblem is a copy of StepConePulleyProblem (SCPP): the class bodies are identical apart from the name and a declared dimension of 7 that the framework repairs to 5, and the outcomes are identical <!-- S:eng-duplicate -->. It is excluded from all tests and counts, which leaves 20 distinct problems <!-- L:count:problems:eng --> and 200 tests per contrast <!-- L:count:cells:eng -->, and Appendix A lists it as a duplicate.

Table 5 gives each problem's definition as the library implements it. No engineering problem has an optimal value in the library (`f_global` is empty), so no error to $f^*$ is defined. The constraints were counted from the library's code, and the integer variables are those the library truncates in its evaluation.

**Table 5.** Engineering problems as run: label as in the data (`Enoppy_<label>_<D>D`), dimension $D$, numbers of inequality ($n_g$) and equality ($n_h$) constraints, integer variables as enforced by the library, range of the variable bounds (smallest and largest lower bound $l$, smallest and largest upper bound $u$; per-variable bounds are in the library) and best known objective value.

| Label | Problem | $D$ | $n_g$ | $n_h$ | Integer variables | Bounds | Best known |
|---|---|---|---|---|---|---|---|
| HENDC1P | Heat exchanger network design, case 1 | 9 | 0 | 8 | 0 | $l \in [0, 10^3]$, $u \in [10, 2\times10^6]$ | none published here |
| HENDC2P | Heat exchanger network design, case 2 | 11 | 0 | 9 | 0 | $l \in [0, 10^4]$, $u \in [0.05074, 2.05\times10^6]$ | none published here |
| HPP | Haverly's pooling problem | 9 | 2 | 4 | 0 | $l = 0$, $u \in [100, 200]$ | none published here |
| BPSP | Blending-pooling-separation problem | 38 | 0 | 32 | 0 | $l = 0$, $u \in [0.5, 150]$ | none published here |
| PINBNSP | Propane, isobutane, n-butane nonsharp separation | 48 | 0 | 38 | 0 | $l \in [0, 0.85]$, $u \in [1, 150]$ | none published here |
| OOAUP | Optimal operation of an alkylation unit | 7 | 14 | 0 | 0 | $l \in [0, 2000]$, $u \in [20, 4000]$ | none published here |
| RNDP | Reactor network design | 6 | 1 | 4 | 0 | $l \in [0, 10^{-5}]$, $u \in [1, 16]$ | none published here |
| PS01P | Process synthesis 01 | 2 | 2 | 0 | 1 | $l = 0$, $u \in [1.6, 1.99]$ | none published here |
| PSADP | Process synthesis and design | 3 | 1 | 1 | 1 | $l \in [0, 0.5]$, $u \in [1.4, 1.99]$ | none published here |
| PS02P | Process synthesis 02 | 7 | 9 | 0 | 4 | $l = 0$, $u \in [1.99, 100]$ | none published here |
| MPBP | Multi-product batch plant | 10 | 13 | 0 | 3 | $l \in [1, 250]$, $u \in [3.99, 2500]$ | none published here |
| WMSRP | Weight minimization of a speed reducer | 7 | 11 | 0 | 0 | $l \in [0.7, 17]$, $u \in [0.8, 28]$ | none published here |
| ODIRSP | Optimal design of an industrial refrigeration system | 14 | 15 | 0 | 0 | $l = 0.001$, $u = 5$ | none published here |
| CCSDP | Tension/compression spring design | 3 | 4 | 0 | 0 | $l \in [0.05, 2]$, $u \in [1.3, 15]$ | none published here |
| PVDP | Pressure vessel design | 4 | 4 | 0 | 2 | $l \in [1, 10]$, $u \in [99.99, 200]$ | none published here |
| WBDP | Welded beam design | 4 | 5 | 0 | 0 | $l \in [0.1, 0.125]$, $u \in [2, 10]$ | none published here |
| TBTDP | Three-bar truss design | 2 | 3 | 0 | 0 | $l = 0$, $u = 1$ | none published here |
| MDCBDP | Multiple disk clutch brake design | 5 | 8 | 0 | 0 | $l \in [0, 90]$, $u \in [3.99, 1000.99]$ | none published here |
| PGTDOP | Planetary gear train design optimization | 9 | 10 | 1 | 9 | $l \in [0, 48]$, $u \in [5.99, 124.99]$ | none published here |
| SCPP | Step-cone pulley | 5 | 8 | 3 | 0 | $l = 0$, $u \in [60, 90]$ | none published here |
| RobotGripperProblem | Robot gripper (duplicate of SCPP, excluded from all tests) | 5 | 8 | 3 | 0 | $l = 0$, $u \in [60, 90]$ | none published here |

In PGTDOP the library truncates every variable to an integer. The other problems with zero integer variables have no integer rule, whatever the original formulation says.

Five <!-- S:count:eng-never-tested --> of the 20 tested problems (BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP) had no feasible run for either algorithm at any profile, and 15 had a feasible run at some profile. The five stay inside the Holm families of Section 4.5 and are decided by violation rank, not tied (Section 5.4). They differ from the three problems that were not run, which were left out before the study. The duplicate RobotGripperProblem is never feasible either and is counted separately.

*What the search minimizes.* The algorithms contain no constraint-handling rule. The framework builds each problem by calling the library's class without a penalty function, so the library's default static penalty applies, and the search minimizes

$$f(x) + w \sum_k \max(0, c_k(x)), \qquad w = 10^{8}, \tag{10}$$

where $c_k$ is $g_k(x)$ for an inequality and $|h_k(x)| - 10^{-4}$ for an equality, and integer variables are truncated inside the evaluation. Feasibility enters only the analysis: for each final solution the framework computes the violation $\sum_k \max(0, g_k) + \sum_k \max(0, |h_k| - 10^{-6})$, with non-finite constraint values replaced by large finite ones, and a run is feasible when its violation is at most $10^{-6}$. The two equality tolerances differ, which is a threat to validity (Section 4.7). The framework repairs PGTDOP, whose upstream evaluation unpacks seven names from six values, and the equality constraints of SCPP and the duplicate, which the library returns as a nested array.

#### 4.1.5 Landscape figure

Figure 2 shows four functions as surfaces (a1 to a4) and contour maps (b1 to b4), with the origin marked $\times$ and the optimum $\mathbf{x}^*$ marked $\star$. Ackley01 and Griewank are drawn in two variables, with the optimum at the origin. Panels 3 and 4 are slices of $D = 10$ problems through $\mathbf{x}^*$ (coordinates 1 and 2 vary over the bounds, 3 to 10 are fixed at $\mathbf{x}^*$): the shifted Ackley01 with the shift vector used in the runs, and CEC2014 F10, the shifted Schwefel function with $f^* = 1000$.

![Figure 2. Landscapes of Ackley01 on $[-35, 35]^2$ (a1, b1) and Griewank on $[-100, 100]^2$ (a2, b2), and of two-dimensional slices through $\mathbf{x}^*$ of the shifted Ackley01 at $D = 10$ as run (a3, b3) and of CEC2014 F10 (a4, b4). Top: surfaces. Bottom: contour maps. The origin is marked $\times$, the optimum $\mathbf{x}^*$ $\star$. A slice at $D = 10$ is illustrative: it is not the function at $D = 10$, and a function at $D = 30$ or $D = 120$ is not seen in two variables.](../figures/fig_landscape.png){width=100%}

### 4.2 Algorithms and ablation variants

Section 3 gives both algorithms in full. GWO (with greedy replacement) is not the original, because Mirjalili et al. (2014) replace every wolf unconditionally. ILSMGWO also uses greedy replacement, so the comparison isolates the move, the schedule and the memory and not the replacement rule. The ablation uses five variants that run through one code path and differ in one setting each (Table 6).

**Table 6.** Ablation variants of ILSMGWO. $f_A, f_C$ are the scales of $A$ and $C$; "randc" is the truncated Cauchy sampling of Section 3.3.

| Variant | $f_A, f_C$ | Memory update | Schedule |
|---|---|---|---|
| ILSM-full | randc($M_f$) | yes | log |
| ILSM-noUpd | randc(0.5) | never | log |
| ILSM-noMem | 0.5 fixed | none | log |
| ILSM-lin | randc($M_f$) | yes | linear, $2 - 2t/T$ |
| ILSM-lin-noMem | 0.5 fixed | none | linear |

ILSM-full repeats ILSMGWO's steps and random draws exactly, and it gives the same win-tie-loss outcome as ILSMGWO from the main run in 4430 of 4430 <!-- L:check:full-vs-main --> tests. We call this comparison `full_check`. It is a reproducibility check and not a contrast.

The ablation has seven contrasts (Table 7), each first arm against second arm with counts from the first arm's side and 4430 tests <!-- L:count:tests:schedule_only -->. The identifier in the first column is the one used in the ledger and the appendix.

**Table 7.** The seven ablation contrasts. Rows 1–3 isolate the memory, rows 4–5 compare schedules, and rows 6–7 compare a variant with GWO.

| Identifier | First arm vs second arm | What it compares |
|---|---|---|
| `memory_total` | ILSM-full vs ILSM-noMem | The whole memory block (Cauchy sampling plus adaptation) against fixed $f = 0.5$. |
| `adaptation` | ILSM-full vs ILSM-noUpd | Memory updates against Cauchy sampling around a fixed 0.5. |
| `cauchy` | ILSM-noUpd vs ILSM-noMem | Cauchy sampling around 0.5, without adaptation, against fixed 0.5. |
| `schedule_mem` | ILSM-full vs ILSM-lin | Log against linear schedule, with memory. |
| `schedule_nomem` | ILSM-noMem vs ILSM-lin-noMem | Log against linear schedule, without memory. |
| `schedule_only` | ILSM-noMem vs GWO | The invariant move plus the log schedule, against GWO. It changes both the distance term and the schedule, with $f = 0.5$ fixed and no memory. |
| `invariant` | ILSM-lin-noMem vs GWO | The distance-term change under GWO's linear schedule and $f = 0.5$. |

In `invariant`, the two arms share the initialization, the linear schedule, the distributions of $A$ and $C$, the clipping, the greedy replacement and the random-number stream (ILSM-lin-noMem makes no randc draws). The only difference is the distance term, $A\,C\,|X_j - x|$ against GWO's $A\,|C X_j - x|$, so $C$ moves from the leader onto the distance. This is the cleanest contrast in the study. `schedule_only` changes the distance term and the schedule together, so we always describe it as the invariant move plus the log schedule. No arm combines GWO's own move with the log schedule, so the schedule and the move cannot be separated in this design.

### 4.3 Budget and profiles

Every run has exactly 50,000 function evaluations <!-- L:count:nfe -->, the initial population included. A profile is a pair of epochs $E$ and population size $N$ with $E \cdot N = 50{,}000$: the initial population costs $N$ evaluations and the search evolves $T = E - 1$ epochs of $N$ evaluations each. Both schedules reach $a = 0$ at $t = T$. There are 10 <!-- L:count:profiles --> profiles (Table 8).

**Table 8.** Budget profiles: epochs $E$, population size $N$ and evolved epochs $T = E - 1$.

| Profile ($E \times N$) | $T$ |
|---|---|
| $10 \times 5000$ | 9 |
| $25 \times 2000$ | 24 |
| $50 \times 1000$ | 49 |
| $100 \times 500$ | 99 |
| $200 \times 250$ | 199 |
| $250 \times 200$ | 249 |
| $500 \times 100$ | 499 |
| $1000 \times 50$ | 999 |
| $2000 \times 25$ | 1999 |
| $5000 \times 10$ | 4999 |

We run 30 independent runs per arm and cell <!-- L:count:trials -->, with seeds 1000 to 1029 <!-- S:count:seeds -->. Run $i$ uses seed $1000 + i$ for every arm, so all arms start from the same initial population and the tests are paired by seed. The pairing concerns the start only: arms that draw different numbers of random values diverge after initialization. The ablation arms and GWO share the seeds in the same way, including the two contrasts that pair an ablation arm with GWO from the main run.

ILSMGWO and GWO come from the main run, cmenlab commit `2145c99` <!-- S:count:commit:v4 -->, and the five ablation variants from the ablation run, commit `d69111f` <!-- S:count:commit:v5 -->, which has the same design, suites, profiles, seeds and shift seed. Both runs used Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1 and NumPy 2.5.4.

### 4.4 Measures

*Error and success.* For the shifted, CEC2014 and math suites the error of a run is $e = f(x_{\mathrm{best}}) - f^*$ with the declared $f^*$. Values within $10^{-8}$ of $f^*$ are set to $f^*$, the CEC convention (Liang et al., 2013), before any statistic is taken, and a run succeeds when $e \le 10^{-8}$. The exact-hit rate of a group (Section 4.1.3) is the mean over its cells of the percentage of runs that succeed. In the unverified group the declared $f^*$ is not confirmed, so error and success there are relative to a value the optimum may not attain, and the exact-hit rate is not reported for it.

*Engineering.* No $f^*$ is available (Table 5), so the measures are the share of the 30 runs that end feasible, the constraint violation of the final solution (Section 4.1.4), and the median penalized objective over the feasible runs. A problem with no feasible run has no median objective.

*Runtime.* Mean seconds per run, from the main run, is descriptive only and is not tested (Section 3.7). The runs used an Intel Core i5-12600KF, 16 logical CPUs, 31 GB RAM; 16 parallel workers (n_jobs=-1) <!-- L:count:hardware -->, so the times include contention.

*Traces.* For ILSM-full, ILSM-noUpd and ILSM-lin, the ablation run records per epoch the schedule value $a$, the success rate (the share of wolves whose child improved), the means of the sampled $f_A$ and $f_C$, and the mean, standard deviation and write pointer of $M_f$ (every epoch up to 100 epochs, then about 100 evenly spaced epochs). We summarize each run in five phases (0 to 20 %, up to 80 to 100 %), averaged over runs and, where stated, over suites. The traces answer RQ4 and are descriptive.

*Convergence curves.* Figure 3 shows the median over the 30 runs of the best-so-far error against evaluations, from the stored trajectories. Its four panels come from a fixed list in the figure script: shifted Ackley01 and Rastrigin and CEC2014 F1 and F10, all at $D = 30$, at profiles 100 × 500 and 1000 × 50. The list was fixed before the results were examined. The panels are illustrative and not representative of the suites.

The analysis is fixed-budget: all tests use the final value of each run. We do not analyze evaluations to a target, because that depends on a threshold we do not fix.

### 4.5 Statistical protocol

A *block* is one contrast, one suite, one dimension and one profile; engineering has one block per profile. Each test uses only the two arms of its contrast. The protocol follows the usual non-parametric practice (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Pairwise test.* For each cell and profile we compare the 30 final values, paired by seed, with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$ (SciPy defaults). Zero differences are dropped, and if every difference is zero the pair is a tie with $p = 1$.

*Multiplicity.* The Holm procedure (Holm, 1979) is applied within one block, across its cells. The family sizes are 11 for the shifted suite <!-- L:count:problems:shifted:10D -->, 30 <!-- L:count:problems:cec:10D --> for CEC2014, 32 to 36 for the math suite, and 20 for the engineering suite <!-- L:count:problems:eng -->. The three optimum groups of the math suite are reporting strata and not separate families, so the unverified cells and the five never-feasible engineering problems are inside the Holm family of their block. There is no correction across contrasts, suites, dimensions or profiles, so each ablation contrast is its own family (Section 4.7).

*Win, tie, loss.* From the first arm's side, a cell is a tie if the Holm-adjusted $p \ge 0.05$, and otherwise a win or a loss according to the sign of the signed-rank sum. Ties in which both arms reach $f^*$ in every one of the 30 runs (*ceiling ties*) are reported separately from inconclusive ties. A sum of wins, ties and losses over dimensions, profiles or both is a summary of per-dimension tests and not a test; we state this here and in the captions of such sums, and give the per-dimension counts wherever a claim depends on dimension.

*Effect size.* For each cell we compute the Vargha–Delaney $A_{12}$ (Vargha & Delaney, 2000) as $P(\text{first better}) + \tfrac{1}{2}P(\text{tie})$ over all $30 \times 30$ pairs of runs, on the same values the test uses. It is unpaired, so it does not use the pairing by seed, and values above 0.5 favor the first arm. We report the mean of $A_{12}$ over the cells of a suite or group, and Appendix B prints it per contrast, suite, dimension and profile. A mean of $A_{12}$ is descriptive only.

*Feasibility first.* For engineering problems the 60 runs of the two arms are ranked jointly by Deb's feasibility rules [[NEEDS-REF: Deb 2000 constraint handling]]: a feasible run beats an infeasible one, two feasible runs compare by objective, and two infeasible runs compare by violation. Ties get average ranks. The Wilcoxon test then runs on the paired ranks. A problem on which neither arm ever reaches a feasible point is therefore decided by violation, not tied. This is an analysis rule, not a selection rule: the algorithms select by the penalized objective alone (Section 4.1.4).

*Reading the tables.* Bold marks only the Holm-significant winner of a contrast. Appendix A gives every test of the main contrast, and Supplementary file S1 every paired test of every contrast, with $A_{12}$ and the adjusted $p$-value.

### 4.6 Exploratory status and scope

ILSMGWO became the focus of this paper after the main run had shown it to be the strongest of the algorithms run. No hypothesis about ILSMGWO and no confirmatory profile was registered for these data, and the ablation was added afterwards. Every analysis in this paper is therefore exploratory. We pose the four research questions of Section 1 and not hypotheses, we do not call any profile primary or confirmatory, and all ten are reported alike. An earlier variant by the authors, with a closely related log-type schedule, a non-invariant move and $C = a\,r_2$, was evaluated in the same runs, was the subject of an earlier pre-registration, and is not carried forward. The comparator in this paper is GWO with greedy replacement, and nothing else is compared with ILSMGWO outside the ablation.

### 4.7 Threats to validity

This is the one full list of limitations; other sections point to it.

*No state-of-the-art comparators.* The only comparator is GWO. ILSMGWO borrows SHADE's memory (Section 2.3), so whether a GWO-family method with a success-history memory competes with SHADE-family DE is not answered. L-SHADE, jSO, NL-SHADE-RSP and CMA-ES were not run.

*Budget.* The budget is 50,000 evaluations at every dimension, against $10^4 D$ in the CEC protocol ($10^6$ at $D = 100$). Results describe a restricted budget, and at high $D$ the early part of the search, and they cannot be compared with published CEC2014 tables. Profiles with a very large population, such as $10 \times 5000$, evolve only 9 epochs. The log schedule depends on $t$ and $T$, so a difference between profiles is a difference in budget split and in the shape of $a(t)$ at once.

*Shifted suite.* There is one shift vector per function and dimension, so a result on a function is a result for one optimum location. The bounds are not moved, so the origin, the center of the box and the mean of a uniform initial population still coincide, and the suite tests sensitivity to the optimum's location, not invariance. Seven of its eleven base functions (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) are origin-group functions of the math suite (Table 4).

*Rotation.* We run no rotation test. The ILSMGWO move is invariant to translation under the conditions of Section 3.4. Both moves are invariant to positive per-coordinate scaling, and neither is invariant to rotation. The math and shifted suites are not rotated and may favor coordinate-wise search; only CEC2014 contains rotated functions.

*Exploratory design.* The study was designed after the main run (Section 4.6). The contrasts, the tolerance of $10^{-8}$ and the grouping of the math functions are fixed by us, and any pattern we report needs a registered replication before it counts as confirmed.

*Multiplicity.* Holm correction is applied within a block and not across the seven contrasts, the ten profiles, the suites or the dimensions. Each contrast has 4430 tests <!-- L:count:tests:main -->, so some significant cells are expected by chance, and we read patterns across profiles and dimensions, not single cells.

*Memory.* We test no memory size other than $H = 6$. The Lehmer mean and the truncation of the Cauchy draw push the sampled factors upward even when no selection acts (Section 3.6), so part of any rise in $M_f$ may be drift and not learning, and no no-selection control was run.

*Statistics.* With 30 runs the power to detect small effects is limited. $A_{12}$ is unpaired and has no confidence interval. Functions in a suite are not independent samples of a population of problems, so the counts describe this set only, and family sizes differ by suite. Contrasts that pair an ablation arm with GWO from the main run rely on shared seeds and initial populations (Section 4.3).

*Math suite.* Unusable cells are left out (Section 4.1.3). The unverified group has a declared $f^*$ that the library's own optimum does not reproduce, and the optimum groups are sets of different functions, so group differences are confounded with function identity.

*Engineering.* The search and the analysis use different equality tolerances ($10^{-4}$ and $10^{-6}$), so a run can minimize the penalized objective and still be called infeasible, and a run counted as feasible can carry a small residual penalty. No sensitivity analysis on the tolerance was run. The penalty is static and feasibility enters only the analysis, so the results describe the algorithms under this penalty and not their handling of constraints. Five of the 20 problems never reached a feasible point (Section 4.1.4), and the three problems not run (PDP, PFSP, TRP) gave no feasible point in earlier runs. PGTDOP and the SCPP pair run on repaired versions. [[NEEDS-CHECK: whether the truncation of integer variables inside the library's evaluation writes back into the optimizer's own position array]]

*Implementation.* A greedy GWO is a stronger baseline than the original, and our results do not describe the original. Runtimes depend on the machine.

### 4.8 Future work not run

None of the following is reported. First, comparison with state-of-the-art methods at CEC budgets scaled with $D$: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001). Second, other GWO variants such as mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) and I-GWO (Nadimi-Shahraki et al., 2021). Third, the CEC2017 and CEC2022 suites (Awad et al., 2016; Kumar et al., 2021). Fourth, rotated versions of the math and shifted functions. Fifth, shifted suites with the bounds moved too. Sixth, other memory sizes $H$, a no-selection control for the upward drift of the memory, and a variant that combines GWO's own move with the log schedule. A registered replication of Sections 5 and 6 would also be needed to move any finding from exploratory to confirmed.

<!--
Open markers and assumptions (04_experimental_design.md, version 3)

Markers:
- [[NEEDS-REF: RWCO 2020 and enoppy]] (Table 2, 4.1.4): not in REFERENCES.
- [[NEEDS-REF: JADE, Zhang & Sanderson 2009]] is cited in Sections 1-3; Section 4.2 now points to Section 3.3 and carries no marker.
- [[NEEDS-REF: Deb 2000 constraint handling]] (4.5).
- [[NEEDS-CHECK: integer truncation write-back]] (4.7): the library truncates inside evaluate and amend_position; whether it mutates the caller's array was not tested.
- Cells per optimum group are ledger ids count:fdcells:math:*; hardware is count:hardware.
- Figure 2 (fig_landscape.png) was regenerated 2026-12-15 from the v4 shift vectors.
- The penalty handling was resolved by reading the code (4.1.4): default_penalty, w = 1e8, c_k = g_k or |h_k| - 1e-4, no extra handling in cmenlab; the author should confirm.

Assumptions:
- Tables 2-8, Figure 2 and Equation (10) are numbered globally in order of appearance.
- The convergence panel list is the fixed list CONV in make_figures_v3.py; the statement that it was fixed before the results were examined is as stated in the authors' revision notes and should be confirmed by the authors.
- Figure 3 shows medians (make_figures_v3.py takes the median of the best-so-far values over runs from trajectories.csv.gz).
- "Same seeds and initial populations for every arm" is taken from BRIEF and the design source (same seed base, uniform_init); not re-verified at the population level.
- The CEC2014 composition (3/13/6/8 types) and F10 = shifted Schwefel are standard facts about the suite, not read from the code.
- Seven shifted-suite bases are origin-group functions: Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov (Table 4); read from the group list and the shifted base-function table.
- The three math-group function lists come from optima.csv; Mishra07 at D = 30 to 80 appears there as unverified.
- The three unrun problems are the ones the sweep script lists as having no feasible point.
- The earlier-variant sentence in 4.6 is the single allowed mention (no name, no numbers).
- The exact-hit rate is not reported for the unverified group because its declared f* is unconfirmed.
-->
