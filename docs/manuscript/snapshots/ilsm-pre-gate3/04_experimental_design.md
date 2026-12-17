## 4. Experimental Design

We evaluate ILSMGWO against GWO with greedy replacement on four problem suites, at ten budget profiles of the same total number of function evaluations, and we run an ablation of ILSMGWO's components on the same problems, seeds and profiles. Every arm receives the same budget, the same seeds and the same initial populations. Tests are computed one dimension at a time, and nothing is pooled over dimensions. The suites are presented shifted first, because functions whose optimum is not at the origin are the evidence that counts for a GWO variant (Section 2.4). The design does not follow the CEC protocol, and its numbers are not comparable with published CEC2014 tables (Section 4.7).

### 4.1 Problems

Table 4.1 summarizes the suites. A *function-dimension cell* is one function at one dimension. A *test* is one function-dimension cell at one budget profile (Section 4.3), so each suite contributes ten tests per cell to every contrast.

**Table 4.1.** Problem suites: source, number of function-dimension cells, dimensions, optimal value, and number of tests per contrast (cells times ten profiles).

| Suite | Source | Cells | Dimensions $D$ | $f^*$ | Tests per contrast |
|---|---|---|---|---|---|
| shifted | 11 functions with a seeded shift (Section 4.1.1) | 66 <!-- L:count:problems:shifted --> | 10, 20, 30, 50, 80, 120 | 0 | 660 <!-- L:count:cells:shifted --> |
| CEC2014 | opfunu `cec2014`, F1–F30 (Liang et al., 2013) | 150 <!-- L:count:problems:cec --> | 10, 20, 30, 50, 100 | $100k$ for function $k$ | 1500 <!-- L:count:cells:cec --> |
| unshifted math | opfunu name-based functions (Van Thieu, 2024) | 207 <!-- L:count:problems:math --> | 10, 20, 30, 50, 80, 120 | declared by the library | 2070 <!-- L:count:cells:math --> |
| engineering | enoppy RWCO 2020 problems [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]] | 20 distinct problems <!-- L:count:problems:eng --> | fixed per problem (2 to 48) | none published here | 200 <!-- L:count:cells:eng --> |

Each contrast therefore has 4430 tests <!-- L:count:tests:main -->.

#### 4.1.1 Shifted functions

The shifted suite has 11 functions at six dimensions, 66 cells in all <!-- L:count:problems:shifted -->, and 11 functions at each dimension <!-- L:count:problems:shifted:10D -->. Each function is evaluated as $f_{\mathrm{sh}}(x) = f(x - o)$, where $f$ is the base function and $o \in \mathbb{R}^D$ a shift vector. The rule is the CEC style:

- each coordinate is drawn as $o_d \sim U(0.8\,lb_d,\ 0.8\,ub_d)$;
- the optimum moves to $x^* = x^*_{\mathrm{base}} + o$;
- any coordinate with $x^*_d$ outside $[lb_d, ub_d]$ is redrawn until it lies inside;
- the optimal value stays $f^* = 0$.

The generator is a NumPy random generator seeded with the triple (shift seed, $D$, function index), and the shift seed is 2027. It depends on nothing else, so every algorithm sees the same $o$ for a given function and dimension. The vectors for different dimensions are independent draws and not prefixes of one another. The vectors and the shifted optima are stored in `shift_vectors.csv` with the run. The bounds are not moved: the search domain of $f_{\mathrm{sh}}$ is the domain of $f$. This tests the sensitivity of an algorithm to where the optimum lies, and it does not test invariance to translation, which would also move the bounds (Section 4.7).

**Table 4.2.** Shifted suite: base function, search domain (the same in every coordinate), and base optimum $x^*_{\mathrm{base}}$ before the shift. Eight functions come from opfunu (Van Thieu, 2024). Sphere, Rastrigin and Rosenbrock are implemented in the experiment framework, and the shift wrapper is the framework's. Every function uses the shift rule above and has $f^* = 0$.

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

Zacharov has an asymmetric box, so for it the origin is not the centre of the domain even before the shift.

#### 4.1.2 CEC2014

The CEC2014 suite has 30 functions, F1 to F30, taken from the opfunu implementation of the 2014 definitions (Liang et al., 2013): three unimodal, thirteen simple multimodal, six hybrid and eight composition functions. They are shifted, and most are rotated, on the domain $[-100, 100]^D$, and $f^*_k = 100k$ for function $k$. We use the dimensions the suite defines up to 100, namely 10, 20, 30, 50 and 100, which gives 150 cells <!-- L:count:problems:cec --> with 30 <!-- L:count:problems:cec:10D --> functions at each dimension. The budget is not the CEC budget (Section 4.3).

#### 4.1.3 Unshifted math functions, grouped by optimum location

The math suite takes the functions that opfunu provides by name, at $D = 10, 20, 30, 50, 80$ and $120$. It has 207 cells <!-- L:count:problems:math -->, with 36 <!-- L:count:problems:math:10D -->, 36 <!-- L:count:problems:math:20D -->, 35 <!-- L:count:problems:math:30D -->, 35 <!-- L:count:problems:math:50D -->, 33 <!-- L:count:problems:math:80D --> and 32 <!-- L:count:problems:math:120D --> functions at the six dimensions. Cells are left out when a function cannot be used from a given dimension:

- Quartic and XinSheYang01 are excluded because they contain random noise terms;
- Deb03 is excluded at every dimension, because it is NaN almost everywhere;
- OddSquare is excluded from $D = 30$, where its evaluation raises an error;
- Katsuura is excluded from $D = 80$, where it overflows, and Mishra07 at $D = 120$;
- LennardJones is absent at $D = 80$ and $D = 120$, because the library returns a six-dimensional version there, which the dimension filter drops.

We label each cell by where its optimum lies, evaluating the function at the origin and at the library's stated optimum (`optima.csv`, built by evaluating the library's functions and not from their formulas). In the *origin* group, $f(\mathbf{0})$ equals the declared $f^*$ within $10^{-6}\max(1, |f^*|)$. In the *off-origin* group, $f(\mathbf{0})$ does not equal $f^*$ but $f(\mathbf{x}^*)$ does, for the library's $\mathbf{x}^*$. In the *unverified* group neither holds, so the declared $f^*$ is not confirmed by the library's own optimum. The labels describe the unshifted formulas. The off-origin optima lie off the origin because of the formulas, and they need not be far from it. The groups are sets of different functions, so a difference between groups is a difference between function sets, not between two versions of one function.

**Table 4.3.** Unshifted math suite, grouped by optimum location. Dimension ranges in parentheses show where a function has fewer than six cells.

| Group | Functions | Cells |
|---|---|---|
| origin | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura ($D \le 50$), Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum | 112 <!-- L:count:fdcells:math:origin --> |
| off-origin | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic | 54 <!-- L:count:fdcells:math:off-origin --> |
| unverified $f^*$ | Alpine02, Deb01, EggHolder, LennardJones ($D \le 50$), Mishra07 ($D \le 80$), OddSquare ($D \le 20$), Parsopoulos, Rana | 41 <!-- L:count:fdcells:math:unverified --> |

#### 4.1.4 Engineering problems

The engineering suite is the real-world constrained collection of enoppy (RWCO 2020) [[NEEDS-REF: RWCO 2020 real-world constrained optimization suite and the enoppy library]]. The collection has 24 problems. Twenty-one were run. Three, PDP, PFSP and TRP, were not run, because no earlier run found a feasible point on them. We do not claim that no feasible point exists. Of the 21 run problems, RobotGripperProblem is a copy of StepConePulleyProblem (SCPP): the class bodies are identical apart from the name and a declared dimension of 7 that the experiment framework repairs to 5, and the outcomes are identical <!-- S:eng-duplicate -->. It is excluded from all tests and counts, which leaves 20 distinct problems <!-- L:count:problems:eng --> and 200 tests per contrast <!-- L:count:cells:eng -->. Appendix A lists it, marked as a duplicate.

Table 4.4 gives each problem's definition as the library implements it. Dimensions are fixed by the problem, and no engineering problem has an optimal value in the library (`f_global` is empty), so the best known value is "none published here" for all of them and no error to $f^*$ is defined. We counted the inequality and equality constraints from the library's code. The integer variables are those the library truncates to integers in its evaluation.

**Table 4.4.** Engineering problems as run: label as in the data (`Enoppy_<label>_<D>D`), dimension $D$, numbers of inequality ($n_g$) and equality ($n_h$) constraints, integer variables as enforced by the library, range of the variable bounds (smallest and largest lower bound $l$, smallest and largest upper bound $u$; per-variable bounds are in the library) and best known objective value.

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

In PGTDOP the library truncates every variable to an integer, including the continuous-looking ones. For MDCBDP, WMSRP and the other problems with zero integer variables, the library enforces no integer rule, whatever the original formulation of the problem says.

Five of the 20 tested problems, BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP, had no feasible run for either algorithm at any profile <!-- S:eng-never:all -->. They remain inside the Holm families of Section 4.5 and are ranked by violation. Which problems had no feasible run at a given profile is in `eng-never:<profile>` and in Appendix A. This differs from the three problems that were not run: those were left out before the study, and these five were run and never reached a feasible point.

*What the search minimizes.* The algorithms contain no constraint-handling rule. The framework builds each problem by calling the library's class without a penalty function, so the library's default static penalty applies, and the search minimizes
$$f(x) + w \sum_k \max(0, c_k(x)), \qquad w = 10^{8},$$
where $c_k$ is $g_k(x)$ for an inequality and $|h_k(x)| - 10^{-4}$ for an equality, and integer variables are truncated inside the evaluation. Feasibility enters only the analysis. For each final solution, the framework computes the violation $\sum_k \max(0, g_k) + \sum_k \max(0, |h_k| - 10^{-6})$, with non-finite constraint values replaced by large finite ones, and a run is feasible when its violation is at most $10^{-6}$. The two equality tolerances differ ($10^{-4}$ in the search, $10^{-6}$ in the analysis), which is a threat to validity (Section 4.7). Two repairs are applied by the framework without changing the algebra: PGTDOP, whose upstream evaluation unpacks seven names from six values, and the equality constraints of SCPP and the duplicate, which the library returns as a nested array and the framework flattens.

#### 4.1.5 Landscape figure

Figure 4.1 shows four functions. Panels a1 to a4 are surfaces and panels b1 to b4 the matching contour maps, with the origin marked $\times$ and the optimum $\mathbf{x}^*$ marked $\star$. Ackley01 on $[-35, 35]^2$ and Griewank on $[-100, 100]^2$ are drawn in two variables, and their optima coincide with the origin. Panels a3, b3 and a4, b4 are two-dimensional slices of $D = 10$ problems through $\mathbf{x}^*$: coordinates 1 and 2 vary over the bounds and coordinates 3 to 10 are fixed at $\mathbf{x}^*$. Panel 3 shows the shifted Ackley01 of the shifted suite at $D = 10$, with the shift vector used in the runs (shift seed 2027), and panel 4 shows CEC2014 F10, the shifted Schwefel function with $f^* = 1000$.

![Landscapes of Ackley01 (a1, b1) and Griewank (a2, b2) in two variables, and of two-dimensional slices through $\mathbf{x}^*$ of the shifted Ackley01 at $D = 10$ as run (a3, b3) and of CEC2014 F10, shifted Schwefel with $f^* = 1000$ (a4, b4). Top: surfaces. Bottom: contour maps. The origin is marked $\times$, the optimum $\mathbf{x}^*$ $\star$. In the slices, coordinates 1 and 2 vary over the bounds and coordinates 3 to 10 are fixed at $\mathbf{x}^*$. The two-dimensional view is illustrative: a function at $D = 30$ or $D = 120$ is not seen in two variables.](../figures/fig_landscape.png)

**Figure 4.1.** Landscapes of the functions of Section 4.1. Ackley01 is nearly flat away from a narrow central funnel, and Griewank has a wide basin with regular ripples. The shifted Ackley01 slice has the shape of Ackley01 with the funnel moved off the origin and the box unchanged. CEC2014 F10 has many regularly spaced minima. A slice at $D = 10$ is not the function at $D = 10$.

### 4.2 Algorithms

All algorithms minimize over the box $[lb, ub]^D$, start from a uniform random population, clip positions to the bounds and replace a wolf by its new position only when the new position is strictly better. At epoch $t = 1, \dots, T$ the three best wolves are the leaders $X_1, X_2, X_3$, and the new position of wolf $i$ is the mean of three points $Y_j$, one per leader, clipped to the bounds. Section 3 gives the full formulation, the pseudocode and the cost per epoch. Here we state what is needed to read the design.

*GWO (with greedy replacement).* $a = 2 - 2t/T$ falls linearly from 2 to 0; for each leader $j$ and coordinate $d$, $A = a(2r_1 - 1)$, $C = 2r_2$ with $r_1, r_2 \sim U(0, 1)$, and $Y_j = X_j - A\,|C\,X_j - x_i|$. We call it GWO (with greedy replacement), not the original, because Mirjalili et al. (2014) replace every wolf unconditionally.

*ILSMGWO.* The schedule is $a = 2\,(1 - (t/T)^{\ln(t+1)})$, which depends on the absolute epoch $t$ and so on $T$ (Section 3). A memory $M_f$ of $H = 6$ slots, initialised at 0.5, supplies the scales. Wolf $i$ picks one slot $k_i$ at random and draws $f_{A,i}$ and $f_{C,i}$ independently from a truncated Cauchy distribution with location $M_f[k_i]$ and scale 0.1, redrawn while negative and capped at 1 (the same sampling as JADE and SHADE; Tanabe & Fukunaga, 2013) [[NEEDS-REF: JADE, Zhang & Sanderson 2009]]. For each leader and coordinate, $A = 2 f_A a (2r_1 - 1)$, $C = 4 f_C r_2$ and
$$Y_j = X_j - A\,C\,|X_j - x_i|.$$
After the greedy replacement, let $S$ be the set of wolves whose child improved. Their $f_A$ and $f_C$ are pooled, each with weight $w_i/2$, where $w_i = |\Delta f_i| / \sum_S |\Delta f|$ (equal weights if the sum is not finite). The next slot, at the write pointer, is set to the weighted Lehmer mean $\sum w f^2 / \sum w f$ if the denominator is positive, and the pointer then advances modulo $H$. With $f_A = f_C = 0.5$, $A$ and $C$ have GWO's distributions, but the move is still not GWO's, because the distance term differs: $A\,C\,|X_j - x|$ against $A\,|C X_j - x|$. Translation invariance of the move holds only under the conditions listed in Section 3, and the shifted suite of Section 4.1.1 does not meet them (the bounds are not moved).

*Ablation variants.* The five variants run through one code path, with one change each.

**Table 4.5.** Ablation variants of ILSMGWO. $f_A, f_C$ are the scales of $A$ and $C$; "randc" is the truncated Cauchy sampling above.

| Variant | $f_A, f_C$ | Memory update | Schedule |
|---|---|---|---|
| ILSM-full | randc($M_f$) | yes | log |
| ILSM-noUpd | randc(0.5) | never | log |
| ILSM-noMem | 0.5 fixed | none | log |
| ILSM-lin | randc($M_f$) | yes | linear, $2 - 2t/T$ |
| ILSM-lin-noMem | 0.5 fixed | none | linear |

ILSM-full repeats ILSMGWO's steps and random draws exactly, and it gives the same win-tie-loss outcome as ILSMGWO from the main run in 4430 of 4430 <!-- L:check:full-vs-main --> tests. We call this comparison `full_check`. It is a reproducibility check and not a contrast.

*Contrasts.* The ablation has seven contrasts. Each is first arm against second arm, and a win-tie-loss count is always from the first arm's side. Each has 4430 tests <!-- L:count:tests:schedule_only -->. In the text we write the contrast by its description. The identifier in the first column is the one used in the ledger and the appendix.

**Table 4.6.** The seven ablation contrasts. The first four rows isolate the memory and the schedule inside ILSMGWO, the fifth and sixth compare schedules, and the last two compare a variant with GWO.

| Identifier | First arm vs second arm | What it compares |
|---|---|---|
| `memory_total` | ILSM-full vs ILSM-noMem | The whole memory block (Cauchy sampling plus adaptation) against fixed $f = 0.5$. |
| `adaptation` | ILSM-full vs ILSM-noUpd | Memory updates against Cauchy sampling around a fixed 0.5. |
| `cauchy` | ILSM-noUpd vs ILSM-noMem | Cauchy sampling around 0.5, without adaptation, against fixed 0.5. |
| `schedule_mem` | ILSM-full vs ILSM-lin | Log against linear schedule, with memory. |
| `schedule_nomem` | ILSM-noMem vs ILSM-lin-noMem | Log against linear schedule, without memory. |
| `schedule_only` | ILSM-noMem vs GWO | The invariant move plus the log schedule, against GWO. It changes both the distance term and the schedule, with $f = 0.5$ fixed and no memory. |
| `invariant` | ILSM-lin-noMem vs GWO | The change of the distance term alone, under a linear schedule and $f = 0.5$. |

In `invariant`, the two arms share the initialisation, the linear schedule, the distributions of $A$ and $C$, the clipping, the greedy replacement and the random-number stream (ILSM-lin-noMem makes no randc draws). The only difference is the distance term: $A\,C\,|X_j - x|$ against GWO's $A\,|C X_j - x|$, so $C$ moves from the leader onto the distance. This is the cleanest contrast in the study. Because `schedule_only` changes the distance term and the schedule together, we never describe it as the effect of the schedule alone.

### 4.3 Budget and profiles

Every run has exactly 50,000 function evaluations <!-- L:count:nfe -->, and the initial population counts. A profile is a pair of epochs $E$ and population size $N$ with $E \cdot N = 50{,}000$. The initial population costs $N$ evaluations, and the search then evolves $T = E - 1$ epochs of $N$ evaluations each, so the total is exactly $E \cdot N$. Both schedules reach $a = 0$ at the last update, $t = T$. There are 10 <!-- L:count:profiles --> profiles.

**Table 4.7.** Budget profiles: epochs $E$, population size $N$ and evolved epochs $T = E - 1$.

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

We run 30 independent runs per arm and cell <!-- L:count:trials -->, with seeds 1000 to 1029 <!-- S:count:seeds -->. Run $i$ uses seed $1000 + i$ for every arm, so all arms start from the same initial population and the tests are paired by seed. The pairing concerns the start only: the random streams of arms that draw different numbers of random values diverge after initialisation, so a pair shares its starting population and not its noise afterwards. The ablation arms and GWO share the seeds in the same way, including the two contrasts that pair an arm from the ablation run with GWO from the main run.

ILSMGWO and GWO come from the main run, cmenlab commit `2145c99` <!-- S:count:commit:v4 -->. The five ablation variants come from the ablation run, commit `d69111f` <!-- S:count:commit:v5 -->, which has the same design, with the same suites, profiles, seeds and shift seed. Both runs used Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1 and NumPy 2.5.4. Budgets are not scaled with $D$ (Section 4.7).

### 4.4 Measures

*Error and success.* For the shifted, CEC2014 and math suites the error of a run is $e = f(x_{\mathrm{best}}) - f^*$ with the declared $f^*$. Values within $10^{-8}$ of $f^*$ are set to $f^*$, the CEC convention (Liang et al., 2013), before any statistic is taken, and a run succeeds when $e \le 10^{-8}$. We report medians of the final error and the success rate, the percentage of runs within $10^{-8}$ of $f^*$. For the *exact-hit rate* of the unshifted groups (Section 4.1.3) we take the mean of the success rate over the cells of a group. In the unverified group the declared $f^*$ is not confirmed, so error and success there are relative to a value the optimum may not attain, and we read them with that caveat.

*Engineering.* No $f^*$ is available (Table 4.4), so the measures are the share of the 30 runs that end feasible, the constraint violation of the final solution (Section 4.1.4), and the median penalized objective over the feasible runs. A problem with no feasible run has no median objective.

*Runtime.* Mean seconds per run, from the main run, is reported as descriptive information only. It depends on the machine and on the implementation, and it is not tested. The runs used an Intel Core i5-12600KF, 16 logical CPUs, 31 GB RAM; 16 parallel workers (n_jobs=-1) <!-- L:count:hardware -->, so runs shared the machine and the times include that contention.

*Traces.* For ILSM-full, ILSM-noUpd and ILSM-lin, the ablation run records, per epoch, the schedule value $a$, the success rate (the share of wolves whose child improved), the means of the sampled $f_A$ and $f_C$, and the mean, standard deviation and write pointer of $M_f$. Up to 100 epochs every epoch is recorded, and beyond that about 100 evenly spaced epochs including the first and the last. We summarize each run in five phases of the run (0 to 20 %, up to 80 to 100 %), averaged over runs and, where stated, over suites. The traces answer RQ4 and are descriptive.

The analysis is fixed-budget. Each run contributes its final value, and all tests use these per-run values. We do not analyze evaluations to a target or expected running time, because both depend on a threshold we do not fix. Convergence curves are means over runs per epoch, so they show no medians or bands.

### 4.5 Statistical protocol

A *block* is one contrast, one suite, one dimension and one profile; engineering has one block per profile, because its dimension is fixed per problem. Each test uses only the two arms of its contrast, so no result depends on the other algorithms. The protocol follows the usual non-parametric practice (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Pairwise test.* For each function-dimension cell and profile we compare the 30 final values, paired by seed, with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$, in the implementation of SciPy with its default settings. Zero differences are dropped. If every difference is zero, the pair is a tie and $p = 1$.

*Multiplicity.* The Holm procedure (Holm, 1979) is applied within one block, that is, within one contrast, one suite, one dimension and one profile, across the cells of that block. The family sizes are 11 for the shifted suite <!-- L:count:problems:shifted:10D -->, 30 <!-- L:count:problems:cec:10D --> for CEC2014, 32 to 36 for the math suite, depending on the dimension (Section 4.1.3), and 20 for the engineering suite <!-- L:count:problems:eng -->. The three optimum groups of the math suite are reporting strata and not separate families, so the unverified cells are inside the Holm family of their block. The five never-feasible engineering problems are inside theirs. We make no correction across contrasts, suites, dimensions or profiles. This is a stated choice, and a limitation (Section 4.7): each ablation contrast is its own family.

*Win, tie, loss.* From the first arm's side, a cell is a tie if the Holm-adjusted $p \ge 0.05$, and otherwise a win or a loss according to the sign of the signed-rank sum. We report ties in which both arms reach $f^*$ in every one of the 30 runs (*ceiling ties*) separately from the remaining, inconclusive ties. A sum of wins, ties and losses over dimensions, over profiles or over both is a summary of per-dimension tests, not a test. We give such sums for reading only and always together with the per-dimension counts.

*Effect size.* For each cell we compute the Vargha–Delaney $A_{12}$ (Vargha & Delaney, 2000) as $P(\text{first better}) + \tfrac{1}{2}P(\text{tie})$ over all $30 \times 30$ pairs of runs, on the same values the test uses. It is unpaired, and it is reported next to a paired test, so it does not use the pairing by seed. Values above 0.5 favour the first arm. We report the median over the cells of a block, per dimension and profile. A mean of $A_{12}$ over many tests is descriptive only.

*Feasibility first.* For engineering problems the 60 runs of the two arms are ranked jointly by Deb's feasibility rules [[NEEDS-REF: Deb 2000 constraint handling]]: a feasible run beats an infeasible one, two feasible runs compare by objective, and two infeasible runs compare by violation. Ties get average ranks. The Wilcoxon test then runs on the paired ranks. This is an analysis rule, not a selection rule: the algorithms select by the penalized objective alone (Section 4.1.4).

*Reading the tables.* Bold marks only the Holm-significant winner of a contrast. Appendix A gives every test with its $p$-value, adjusted $p$-value, $A_{12}$ and outcome. Section 5 and Section 6 give small per-dimension win-tie-loss tables for each contrast.

### 4.6 Exploratory status and scope

ILSMGWO became the focus of this paper after the main run had shown it to be the strongest of the algorithms run. No hypothesis about ILSMGWO and no confirmatory profile was registered for these data, and the ablation was added afterwards. Every analysis in this paper is therefore exploratory. We pose research questions and not hypotheses:

- **RQ1.** Against GWO at an equal budget of 50,000 evaluations, where does ILSMGWO win, tie and lose, per suite, dimension and budget profile? Shifted functions come first.
- **RQ2.** Does the result depend on where the optimum lies? We compare shifted, unshifted off-origin and unshifted origin-centred functions.
- **RQ3.** What does each component contribute? The seven contrasts of Table 4.6 answer this.
- **RQ4.** How do the memory value $M_f$, the sampled $f_A$ and $f_C$, and the success rate evolve over the run and across budget profiles?

We do not call any profile primary or confirmatory, and all ten are reported alike. An earlier variant by the authors, with a closely related log-type schedule, a non-invariant move and $C = a\,r_2$, was evaluated in the same runs, was the subject of an earlier pre-registration, and is not carried forward. The comparator in this paper is GWO with greedy replacement, and nothing else is compared with ILSMGWO outside the ablation. Section 7 returns to what the exploratory status means for the claims.

### 4.7 Threats to validity

*No state-of-the-art comparators.* The only comparator is GWO. ILSMGWO borrows SHADE's memory (Section 2.3), so the obvious question, whether a GWO-family method with a success-history memory competes with SHADE-family DE, is not answered. L-SHADE, jSO, NL-SHADE-RSP and CMA-ES were not run.

*Budget.* The budget is 50,000 evaluations at every dimension, against $10^4 D$ in the CEC protocol, which at $D = 100$ is $10^6$. Results describe performance under a restricted budget, and at high $D$ the early part of the search. They cannot be compared with published CEC2014 tables. Profiles with a very large population, such as $10 \times 5000$, evolve only 9 epochs, and at high $D$ they are close to random search. The log schedule depends on the absolute epoch $t$ and on $T$, so its shape changes across profiles. A difference between profiles is therefore a difference in budget split and in the shape of $a(t)$ at once.

*Shifted suite.* There is one shift vector per function and dimension, so a result on a function is a result for one optimum location. The bounds are not moved, so the origin, the centre of the box and the mean of a uniform initial population still coincide, and the suite separates origin dependence from translation only in part. It tests sensitivity to the location of the optimum, not invariance. The off-origin math group is unshifted, and its optima lie off the origin because of the formulas.

*Rotation.* We run no rotation-invariance test. The ILSMGWO move is invariant to translation under the conditions of Section 3 and to positive per-coordinate scaling, but not to rotation, and the same holds for GWO. The math and shifted suites are not rotated and may favour coordinate-wise search. Only CEC2014 contains rotated functions.

*Exploratory design.* The study was designed after the main run (Section 4.6). The choice of contrasts, the tolerance of $10^{-8}$ and the grouping of the math functions are fixed by us. Any pattern we report is a pattern in these data, and it needs a registered replication before it counts as confirmed.

*Multiplicity.* Holm correction is applied within a block and not across the seven contrasts, the ten profiles, the suites or the dimensions. Each contrast has 4430 tests <!-- L:count:tests:main -->, so some significant cells are expected by chance, and we read patterns across profiles and dimensions, not single cells.

*Memory.* We test no memory size other than $H = 6$. The weighted Lehmer mean is biased upward even when no selection acts, so part of any rise in $M_f$ may be bias and not learning, and no no-selection control was run.

*Statistics.* With 30 runs the power to detect small effects is limited. $A_{12}$ is unpaired, comes without confidence intervals, and is reported beside a paired test. Functions in a suite are not independent samples of a population of problems, so the counts describe this set of problems only. Family sizes differ by suite, so the same effect is easier to detect in some suites than in others. Tests that compare arms across the two runs rely on shared seeds and initial populations (Section 4.3).

*Math suite.* Cells with unusable functions are left out (Section 4.1.3). The unverified group has a declared $f^*$ that the library's own optimum does not reproduce. The optimum groups are sets of different functions, so group differences are confounded with function identity.

*Engineering.* The search and the analysis use different tolerances for equality constraints ($10^{-4}$ in the search, $10^{-6}$ in the analysis), so a run can minimize the penalized objective and still be called infeasible. Because the feasibility tolerance is above zero and the penalty weight is $10^{8}$, a run counted as feasible can carry a small residual penalty in its objective. We ran no sensitivity analysis on the tolerance. The penalty is static, the algorithms have no constraint-handling rule, and feasibility enters only the analysis, so engineering results describe the algorithms under this penalty and not their handling of constraints. The best known values are not available, so engineering has no error to $f^*$. Five of the 20 problems never reached a feasible point <!-- S:eng-never:all -->, and the three problems that were not run (PDP, PFSP, TRP) never gave a feasible point in earlier runs. Integer variables are truncated inside the library's evaluation, and PGTDOP and the SCPP pair run on repaired versions (Section 4.1.4). [[NEEDS-CHECK: whether the truncation of integer variables inside the library's evaluation writes back into the optimizer's own position array]] The duplicate problem, RobotGripperProblem, is excluded from all tests and counts.

*Implementation.* GWO means GWO with greedy replacement, which differs from the original in replacing a wolf only when its new position is better. ILSMGWO also uses greedy replacement, so the comparison isolates the move, the schedule and the memory and not the replacement rule. A greedy GWO is a stronger baseline than the original, and our results do not describe the original.

*Runtime.* Runtimes are descriptive and depend on the machine.

### 4.8 Future work not run

None of the following is reported in this paper. First, comparison with state-of-the-art methods at CEC budgets scaled with $D$: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001). Second, comparison with other GWO variants such as mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) and I-GWO (Nadimi-Shahraki et al., 2021). Third, the CEC2017 and CEC2022 suites (Awad et al., 2016; Kumar et al., 2021). Fourth, rotated versions of the math and shifted functions, to test rotation. Fifth, shifted suites with the bounds moved too, to test translation invariance directly. Sixth, other memory sizes $H$, and a no-selection control for the bias of the Lehmer mean. A registered replication of the findings of Sections 5 and 6 would also be needed to move any of them from exploratory to confirmed.

<!--
Open markers and assumptions (04_experimental_design.md, version 3)

Markers:
- [[NEEDS-REF: RWCO 2020 and enoppy]] (4.1 table, 4.1.4): not in REFERENCES.
- [[NEEDS-REF: JADE, Zhang & Sanderson 2009]] (4.2) and [[NEEDS-REF: Deb 2000 constraint handling]] (4.5).
- Cells per optimum group now from ledger ids count:fdcells:math:*.
- Hardware from ledger id count:hardware.
- fig_landscape regenerated 2026-12-15 from the v4 shift vectors (landscape_v4_grids.npz).
- [[NEEDS-CHECK: integer truncation write-back]] (4.7): the library truncates inside evaluate and amend_position; whether it mutates the caller's array was not tested.
- The BRIEF marker NEEDS-DATA on penalty handling is resolved by reading the code (4.1.4): default_penalty, w = 1e8, c_k = g_k or |h_k| - 1e-4, no extra handling in cmenlab; the author should confirm.

Assumptions:
- Table numbers 4.1 to 4.7 and Figure 4.1 are provisional; the assembler renumbers across the paper.
- Cross-references to Sections 3, 5, 6 and 7 follow the section map in BRIEF; Section 7 is Discussion.
- "Same seeds and initial populations for every arm" is taken from BRIEF and the design source (same seed base, uniform_init); not independently re-verified at the population level.
- The CEC2014 composition (3/13/6/8 types) and F10 = shifted Schwefel are standard facts about the suite and not read from the code.
- The three math-group function lists come from optima.csv; Mishra07 at D = 30 to 80 appears there as unverified.
- The three unrun problems are the ones listed in the sweep script as having no feasible point; BRIEF's wording is used ("no run found a feasible point").
- The earlier-variant sentence in 4.6 is the single allowed mention (no name, no numbers).
-->
