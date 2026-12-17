## 4. Experimental Design

We evaluate GWO_LN (GWOLN), the variant under evaluation, against GWO with greedy replacement and ILSMGWO on four problem suites, at ten budget profiles of the same total number of function evaluations. All three algorithms receive the same budget, seeds and initial populations. The design does not follow the CEC protocol, and its numbers are not comparable with published CEC tables (Section 4.6).

### 4.1 Problem suites

Table 3 summarizes the suites. Every table of wins, ties and losses, every effect size and every rank is computed per dimension (and per profile). Nothing is pooled over dimensions.

**Table 3.** Problem suites: source, number of problems, dimensions, optimal value and what each suite is for. Cell counts are function-dimension cells.

| Suite | Source | Problems | Dimensions $D$ | $f^*$ | Purpose |
|---|---|---|---|---|---|
| math | opfunu name-based functions (Van Thieu, 2024) | 38 functions, 219 cells <!-- L:count:cells:math --> | 10, 20, 30, 50, 80, 120 | known or best known, per function | breadth; groups by optimum location |
| shifted | the same library, 11 functions wrapped with a shift | 11 functions, 66 cells <!-- L:count:cells:shifted --> | 10, 20, 30, 50, 80, 120 | 0 | whether results hold when the optimum is off the origin |
| CEC2014 | opfunu `cec2014` (Liang et al., 2013) | 30 functions, 150 cells <!-- L:count:cells:cec --> | 10, 20, 30, 50, 100 | $100k$ for function $k$ | shifted and rotated standard suite |
| engineering | enoppy RWCO 2020 problems [[NEEDS-REF: RWCO 2020 and enoppy]] | 20 distinct problems <!-- L:count:cells:eng --> | fixed per problem (2 to 48) | best known, not read from code | constrained problems |

#### 4.1.1 Mathematical functions, grouped by optimum location

The math suite takes the functions that the opfunu library provides by name. We label each function-dimension cell by where its optimum lies, evaluating the function at the origin and at the library's stated optimum $\mathbf{x}^*$ (`optima.csv`). In the *origin* group, $f(\mathbf{0})$ equals $f^*$ within a tolerance of $10^{-6}\max(1, |f^*|)$. In the *off-origin* group, $f(\mathbf{x}^*)$ matches $f^*$ but $f(\mathbf{0})$ does not. In the *unverified* group, neither does, so the stated $f^*$ is not confirmed by the library's own optimum. Quartic and XinSheYang01, whose noise is additive and multiplicative respectively, form a *noisy* group. Table 4 lists the groups. The labels were assigned from evaluations, not from the function formulas. Only one function changes group between dimensions: Mishra07, $(\prod_d x_d - D!)^2$, is unverified at $D = 10$ and $D = 20$ and *degenerate* at $D = 30$, 50 and 80. Its $f^* = 0$ needs $\prod_d x_d = D!$ inside $[-10, 10]^D$, whose largest possible product is $10^D$, and $D! > 10^D$ for $D \ge 25$, so the stated optimum is unreachable. The rule was adopted after the tests were computed, on a criterion that does not depend on the outcomes (the inequality above). It is therefore not a pre-registered exclusion. Its effect on the main comparison is small: LN against GWO on the three degenerate cells at $5000 \times 10$ is 0/2/1 <!-- L:wtl-sum:LN-GWO:degenerate:5000x10 --> summed over the three cells. The three degenerate cells are left out of every count in the text, with a footnote where a group count is given; they stay in Appendix A. The cells per group and dimension are, for the origin group, 19 at each of $D = 10$, 20, 30 and 50 and 18 at $D = 80$ and 120 <!-- L:count:cells:origin:10D --><!-- L:count:cells:origin:80D -->; for the off-origin group, 9 at every dimension <!-- L:count:cells:off-origin:10D -->; for the unverified group, 8 at $D = 10$ and 20, 6 at $D = 30$ and 50, and 5 at $D = 80$ and 120 <!-- L:count:cells:unverified:10D --><!-- L:count:cells:unverified:30D --><!-- L:count:cells:unverified:80D -->; for the noisy group, 2 at every dimension <!-- L:count:cells:noisy:10D -->; and 1 degenerate cell at each of $D = 30$, 50 and 80 <!-- L:count:cells:degenerate:30D -->.

**Table 4.** Math suite: groups by optimum location, with the number of functions and of function-dimension cells run. Mishra07 is counted once as a function, under unverified, and its cells at $D = 30, 50, 80$ are in the degenerate row. The five groups together hold the 219 cells of the suite.

| Group | Functions | Cells | Members |
|---|---|---|---|
| origin | 19 | 112 <!-- L:count:cells:origin:10D --><!-- L:count:cells:origin:80D --> | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura, Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum |
| off-origin (unshifted) | 9 | 54 <!-- L:count:cells:off-origin:10D --> | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic |
| unverified $f^*$ | 8 | 38 <!-- L:count:cells:unverified:10D --><!-- L:count:cells:unverified:30D --><!-- L:count:cells:unverified:80D --> | Alpine02, Deb01, EggHolder, LennardJones, Mishra07 (at $D = 10, 20$ only), OddSquare, Parsopoulos, Rana |
| degenerate | — (Mishra07, counted under unverified) | 3 <!-- L:count:cells:degenerate:30D --> | Mishra07 at $D = 30, 50, 80$ |
| noisy | 2 | 12 <!-- L:count:cells:noisy:10D --> | Quartic, XinSheYang01 |

Two points about the table. First, the off-origin group is not shifted: its optima lie away from the origin because of the formulas, with no shift applied. It is a weak test of origin dependence. The shifted suite is the test. Second, XinSheYang01 satisfies $f(\mathbf{0}) = f^*$ because its multiplicative noise vanishes at the origin, so `optima.csv` lists it with the origin group, but the analysis moves it to the noisy group: away from the optimum the noise biases the value a run keeps. Quartic adds a non-vanishing noise term at every evaluation. A greedy run keeps the lowest noisy value it has seen, so its stored error is not $f - f^*$. We report the noisy group separately and draw no conclusion from it.

The wins that come from origin-centered functions are weak evidence about search quality. Kůdela (2022) describes why, and the mechanism for GWO is analyzed in Section 3. We report the origin group separately from the others for that reason.

#### 4.1.2 Shifted functions

The shifted suite has 11 functions: Ackley01, Sphere, Rastrigin, Rosenbrock, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon and Zacharov. Each is evaluated as $f_{\text{shift}}(\mathbf{x}) = f(\mathbf{x} - \mathbf{o})$ with the same dimensions as the math suite and $f^* = 0$, so the optimum moves to $\mathbf{x}^* + \mathbf{o}$. The bounds of the base function are kept. The shift is a seeded random vector, drawn once per function and dimension, with each coordinate $o_d \sim U(0.8\,l_d,\ 0.8\,u_d)$, such that $\mathbf{x}^* + \mathbf{o}$ lies inside the bounds. The same vector is used by all three algorithms and all runs. The seed is $(2014, D, \text{function index})$, and coordinates that would put $\mathbf{x}^* + \mathbf{o}$ outside the bounds are redrawn. The vectors are saved in `shift_vectors.csv` (columns problem, dim, coordinate, shift, x_global), which accompanies the data.

**Table 5.** Shifted suite: base function and search domain (identical in every coordinate). Every function uses the shift rule above, $o_d \sim U(0.8\,l_d, 0.8\,u_d)$ per coordinate, and has $f^* = 0$.

| Function | Domain | $f^*$ |
|---|---|---|
| Ackley01 | $[-35, 35]$ | 0 |
| Sphere | $[-100, 100]$ | 0 |
| Rastrigin | $[-5.12, 5.12]$ | 0 |
| Rosenbrock | $[-30, 30]$ | 0 |
| Alpine01 | $[-10, 10]$ | 0 |
| ChungReynolds | $[-100, 100]$ | 0 |
| Csendes | $[-1, 1]$ | 0 |
| DixonPrice | $[-10, 10]$ | 0 |
| Griewank | $[-100, 100]$ | 0 |
| Salomon | $[-100, 100]$ | 0 |
| Zacharov | $[-5, 10]$ | 0 |

Because the bounds do not move with the function, the origin, the center of the domain and the mean of a uniform initial population still coincide. A shifted function therefore separates origin dependence from translation only in part (Section 4.6).

#### 4.1.3 CEC2014

The CEC2014 suite (Liang et al., 2013) has 30 single-objective functions on $[-100, 100]^D$ with $f^* = 100k$ for function $k$. They fall in four classes: unimodal ($k = 1$–$3$), simple multimodal ($k = 4$–$16$), hybrid ($k = 17$–$22$) and composition ($k = 23$–$30$). Most are shifted and rotated, and a few are shifted only. We run $D \in \{10, 20, 30, 50, 100\}$. The official dimensions are 10, 30, 50 and 100; $D = 20$ comes from the library and has no counterpart in the competition. The error of a run is $f - 100k$.

#### 4.1.4 Engineering problems

The engineering suite has 20 distinct constrained problems from the enoppy implementation of the RWCO 2020 collection [[NEEDS-REF: RWCO 2020 and enoppy]]. The sweep ran 21 problems, and RobotGripperProblem is dropped as a duplicate: it is a line-for-line copy of StepConePulleyProblem (SCPP), which stays in the suite. PDP, PFSP and TRP were not run in this sweep [[NEEDS-CHECK: reason the three were left out; the brief says no feasible point was found for them, which is a statement about an earlier run and not about this sweep]]. Table 6 defines the 20 problems. Dimensions, constraint counts and bounds are read from the code of the library as run. Integer variables are those the library enforces by truncating the position before evaluation, so the column describes the code and may differ from the integer variables of the original problem statement. The best known value is not stored in the library (`f_global` is empty for every problem), so the last column of Table 6 reads "not reported" for every problem. We do not report a distance to the best known value.

After the sweep the 20 problems were split in two. The split is post hoc and describes the outcome. Five problems, BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP, never had a feasible run for any algorithm at any of the ten profiles <!-- L:eng:never-feasible -->. They are the *never-feasible* group, and the three algorithms are compared on them only by constraint violation. The other 15 form the *solvable* group, defined as follows: at least one feasible run by some algorithm at some profile. A solvable problem can still have 0% feasibility at a given profile for all three algorithms, as PSADP does at 5000 × 10 <!-- L:succ:GWO:Enoppy_PSADP_3D:5000x10 -->. The 15 and 5 problems are counted in the ledger <!-- L:count:cells:eng-solvable:fixed --><!-- L:count:cells:eng-never:fixed -->.

**Table 6.** Engineering problems as run: dimension $D$, number of inequality and equality constraints, integer variables as enforced by the library, range of the variable bounds (smallest lower and largest upper bound over the variables; per-variable bounds are in the library) and best known objective value.

| Problem | $D$ | Ineq. | Eq. | Integer vars. | Bounds (range) | Best known |
|---|---|---|---|---|---|---|
| BPSP, blending-pooling-separation | 38 | 0 | 32 | 0 | $[0, 150]$ | not reported |
| CCSDP, tension/compression spring | 3 | 4 | 0 | 0 | $[0.05, 15]$ | not reported |
| HENDC1P, heat exchanger network, case 1 | 9 | 0 | 8 | 0 | $[0, 2\times10^{6}]$ | not reported |
| HENDC2P, heat exchanger network, case 2 | 11 | 0 | 9 | 0 | $[0, 2.05\times10^{6}]$ | not reported |
| HPP, Haverly pooling | 9 | 2 | 4 | 0 | $[0, 200]$ | not reported |
| MDCBDP, multiple disk clutch brake | 5 | 8 | 0 | 0 | $[0, 1000.99]$ | not reported |
| MPBP, multi-product batch plant | 10 | 13 | 0 | 3 | $[1, 2500]$ | not reported |
| ODIRSP, industrial refrigeration system | 14 | 15 | 0 | 0 | $[0.001, 5]$ | not reported |
| OOAUP, alkylation unit operation | 7 | 14 | 0 | 0 | $[0, 4000]$ | not reported |
| PGTDOP, planetary gear train | 9 | 10 | 1 | 9 | $[0, 124.99]$ | not reported |
| PINBNSP, propane-isobutane-n-butane separation | 48 | 0 | 38 | 0 | $[0, 150]$ | not reported |
| PS01P, process synthesis 01 | 2 | 2 | 0 | 1 | $[0, 1.99]$ | not reported |
| PS02P, process synthesis 02 | 7 | 9 | 0 | 4 | $[0, 100]$ | not reported |
| PSADP, process synthesis and design | 3 | 1 | 1 | 1 | $[0, 1.99]$ | not reported |
| PVDP, pressure vessel | 4 | 4 | 0 | 2 | $[1, 200]$ | not reported |
| RNDP, reactor network | 6 | 1 | 4 | 0 | $[0, 1]$ | not reported |
| SCPP, step-cone pulley | 5 | 8 | 3 | 0 | $[0, 90]$ | not reported |
| TBTDP, three-bar truss | 2 | 3 | 0 | 0 | $[0, 1]$ | not reported |
| WBDP, welded beam | 4 | 5 | 0 | 0 | $[0.1, 10]$ | not reported |
| WMSRP, speed reducer weight | 7 | 11 | 0 | 0 | $[0.7, 28]$ | not reported |

The search minimizes the library's penalized objective, $f(\mathbf{x}) + w \sum_k \max(0, c_k(\mathbf{x}))$ with $w = 10^{8}$. The terms $c_k$ are the inequality values $g_k$ and, for equalities, $|h_k| - \varepsilon$ with $\varepsilon = 10^{-4}$. Integer variables are truncated toward zero inside the evaluation. The penalty is static, and the algorithms contain no constraint-handling rule. Feasibility enters only the analysis. A run is called feasible when every $g_k \le 0$ and every $|h_k| \le 10^{-6}$, and the analysis treats feasibility first (Section 4.5). The two tolerances for equalities differ, which is a threat to validity (Section 4.6).

### 4.2 Landscape figure

Figure 2 shows four functions. Panels (a1–a4) are surfaces and (b1–b4) the matching contour maps, with the origin marked × and the optimum $\mathbf{x}^*$ marked $\star$. Ackley01 on $[-35, 35]^2$ and Griewank on $[-100, 100]^2$ are drawn for two variables, and their optima coincide with the origin. The third and fourth panels are two-dimensional slices of $D = 10$ problems through $\mathbf{x}^*$: coordinates 1 and 2 vary over the bounds and coordinates 3–10 are fixed at $\mathbf{x}^*$. The third is the run's shifted Ackley01, whose first two shift coordinates are $(4.11, -18.15)$, and the fourth is CEC2014 F10, the shifted Schwefel function with $f^* = 1000$. A two-dimensional view does not show how a function behaves at higher $D$.

![Landscapes of Ackley01 (a1, b1) and Griewank (a2, b2) in two variables, and of two-dimensional slices through $\mathbf{x}^*$ of the $D = 10$ shifted Ackley01 with the run's shift (a3, b3) and CEC2014 F10, shifted Schwefel with $f^* = 1000$ (a4, b4). Top: surfaces. Bottom: contour maps. The origin is marked ×, the optimum $\mathbf{x}^*$ $\star$. In the slices, coordinates 1 and 2 vary over the bounds and coordinates 3–10 are fixed at $\mathbf{x}^*$.](figures/fig_landscape.png)

**Figure 2.** Landscape figure. Ackley01 is nearly flat away from a narrow central funnel, and Griewank has a wide basin with regular ripples. The shifted Ackley01 slice has the same shape as Ackley01 with the funnel moved off the origin. A slice at $D = 10$ is not the function at $D = 10$.

### 4.3 Algorithms and budget profiles

All three algorithms minimize over the box $[\mathbf{l}, \mathbf{u}]$, start from a uniform random population, clip positions to the bounds and replace an agent only when its new position is better. Each update $t$ ranks the population and takes the three best agents as leaders $\mathbf{X}_1, \mathbf{X}_2, \mathbf{X}_3$. The new position of an agent is the mean of three points $\mathbf{Y}_j$, one per leader.

*GWO with greedy replacement.* $a = 2(1 - t/T)$ falls linearly from 2 to 0, $\mathbf{A}_j = a(2\mathbf{r}_1 - 1)$, $\mathbf{C}_j = 2\mathbf{r}_2$ and $\mathbf{Y}_j = \mathbf{X}_j - \mathbf{A}_j \odot |\mathbf{C}_j \odot \mathbf{X}_j - \mathbf{x}|$. We call it GWO (with greedy replacement) and not the original, because the original of Mirjalili et al. (2014) replaces every agent unconditionally.

*GWO_LN.* The move is the same, with $a = 2\bigl(1 - (t/T)^{\ln(\max(t, 2))}\bigr)$ and $\mathbf{C}_j = a\,\mathbf{r}_2$. The $\max(t, 2)$ avoids $\ln 1 = 0$, which would give $a = 0$ at the first update.

In all three schedules the horizon is $T = E - 1$, because the initial population costs one epoch. Updates run for $t = 1, \dots, T$, and $a = 0$ at the last update. GWO's schedule is therefore $a = 2 - 2t/T$.

*ILSMGWO.* $a = 2\bigl(1 - (t/T)^{\ln(t + 1)}\bigr)$. The point is $\mathbf{Y}_j = \mathbf{X}_j - A\,C\,|\mathbf{X}_j - \mathbf{x}|$ with $A = 2 f_A\, a\,(2r - 1)$ and $C = 4 f_C\, r$, drawn per coordinate. The factors $f_A$ and $f_C$ are drawn from one shared memory of $H = 6$ slots, which starts at 0.5, by a truncated Cauchy distribution with scale 0.1. Both factors are drawn from the memory and both update it, from the agents whose candidate was accepted, by a weighted Lehmer mean in the manner of L-SHADE (Tanabe & Fukunaga, 2014). The step has no term that depends on where the origin lies. ILSMGWO is a pre-declared reference from the GWO family whose update is translation-equivariant (the clipping to the box and the initialization in it are not). It is a comparator, since it changes the move, the schedule, the scaling and the memory together. If it is better than GWO_LN, the results say so.

The algorithms have no tuned parameters beyond the number of epochs $E$ and the population size $N$, apart from ILSMGWO's memory ($H = 6$, initial value 0.5, Cauchy scale 0.1), which follows its design and was not tuned here.

*Budget.* Every run is limited to exactly 50,000 function evaluations, and the initial population counts toward the limit. A profile $E \times N$ with $E \cdot N = 50{,}000$ therefore evolves $E - 1$ generations. Table 7 lists the ten profiles, and all ten are reported with the same analysis. No profile is chosen after the results are seen.

**Table 7.** Budget profiles (epochs $E$ × population $N$), generations evolved after the initial population, and evaluations per run.

| Profile $E \times N$ | Generations ($E - 1$) | Evaluations |
|---|---|---|
| 10 × 5000 | 9 | 50,000 |
| 25 × 2000 | 24 | 50,000 |
| 50 × 1000 | 49 | 50,000 |
| 100 × 500 | 99 | 50,000 |
| 200 × 250 | 199 | 50,000 |
| 250 × 200 | 249 | 50,000 |
| 500 × 100 | 499 | 50,000 |
| 1000 × 50 | 999 | 50,000 |
| 2000 × 25 | 1999 | 50,000 |
| 5000 × 10 | 4999 | 50,000 |

Each configuration is run 15 times. Run $i$ uses seed $42 + i$ for all three algorithms, and the three start from the same initial population, because the uniform initialization is the first use of the random generator. The runs are therefore paired by seed, which is what the paired tests of Section 4.5 need. The random streams need not stay aligned after initialization, so the pairing is exact only at the start. The budget is the same at every $D$ and does not scale with the dimension (Section 4.6). Cell counts are in Table 3. Every cell present in the sweep output has 15 runs <!-- L:count:trials-per-cell --> and exactly 50,000 evaluations <!-- L:count:nfe -->; the nine math cells absent from the output are listed in Section 4.6.

The profile 5000 × 10 is called confirmatory. It was designated before this sweep, but it was chosen as the best configuration of an earlier pilot, so it is not independent of earlier looks at the data (Section 4.6). The other nine profiles are exploratory (Section 4.5).

### 4.4 Measures

The error of a run is $e = f(\mathbf{x}_{\text{best}}) - f^*$ for the math, shifted and CEC2014 suites. Values within $10^{-8}$ of $f^*$ are set to $f^*$, which is the CEC convention (Liang et al., 2013; Awad et al., 2016; Kumar et al., 2021), and a run succeeds when $e \le 10^{-8}$. For each configuration we report the best, median, mean and standard deviation of the final error and the success rate over the 15 runs. Raw values are stored, and the floor is applied to each run in the analysis, before any mean is taken. Quartic is reported separately (Section 4.1.1).

For the engineering problems $f^*$ is not available (Table 6), so the measure is the final objective value of the penalized function together with two feasibility measures: the share of runs that end feasible and the mean constraint violation. A run is feasible when its constraint violation is at most $10^{-6}$, where the violation is $\sum_k \max(0, g_k) + \sum_k \max(0, |h_k| - 10^{-6})$ as written by the framework; this is the only definition of feasibility used. The summary reports the best, median, mean and standard deviation of the penalized objective over all 15 runs, and the feasibility rate and violation separately.

The analysis is fixed-budget. Each run contributes its final value, and tests use these per-run values. Per-run results are kept, so exact re-testing and $\hat{A}_{12}$ are possible. The study reports final values only. It does not analyze evaluations to a target or expected running time, because both depend on a threshold that we do not fix, and it does not use the anytime measures that the output files contain (the normalized area under the curve, the evaluations to target). The per-epoch curves are means, so the effect of where the budget stops cannot be read from medians or quantiles. The additional runs of Section 4.7 store per-run trajectories. For each problem the run stores the mean over the 15 runs, per epoch, of the best fitness, the diversity and the share of exploration. The curves are stored by the benchmark framework as one file per problem with per-epoch means over the 15 runs. Convergence plots are therefore mean curves, with no medians or interquartile bands.

### 4.5 Statistical protocol

A *block* is one suite at one dimension and one profile; engineering has one block per profile. A *pair* is one of GWO_LN against GWO, ILSMGWO against GWO and ILSMGWO against GWO_LN. The protocol follows the usual non-parametric practice (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Confirmatory and exploratory profiles.* The profile 5000 × 10 is confirmatory: its hypotheses and tests were declared before the run. The other nine profiles are exploratory and are reported with the same tables. No claim rests on a single exploratory cell; claims that rest on exploratory profiles (H2 in the sweep, H3) are labeled exploratory; H2 was then tested by the pre-registered replication (Section 5.9), and we state patterns that recur across profiles and dimensions rather than a single significant cell.

*Pairwise tests.* For each problem and pair we compare the 15 final values, paired by seed, with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$. If every difference is zero, the pair is a tie and $p = 1$. Otherwise zero differences are dropped and tied absolute differences get midranks. The statistic is the signed-rank sum, and its $p$-value is exact: it comes from enumerating all $2^n$ sign flips ($n \le 15$), never from the normal approximation. The paired test is valid because seeds and initial populations are shared, although the random streams need not stay aligned after initialization. When all 15 differences are nonzero the smallest possible two-sided $p$ is $2^{-14}$, so the Holm procedure (Holm, 1979) can reject, but the power to detect a small effect is limited.

*Multiplicity.* The Holm correction is applied within one pair, one suite, one dimension and one profile, across all problems of that block. The family sizes are 11 shifted functions <!-- L:count:cells:shifted:10D -->, 30 CEC2014 functions <!-- L:count:cells:cec:10D -->, 20 engineering problems <!-- L:count:cells:eng --> and 34 to 38 math functions, depending on the dimension. The block contains every cell of the suite at that dimension and profile, so the noisy, unverified and degenerate math cells and the five never-feasible engineering problems are inside the Holm family even though they are left out of claims. Groups of the math suite are reporting strata that do not form separate Holm families. No correction is made across blocks, profiles, suites or pairs. This is a stated choice. The exploratory profiles multiply the number of uncorrected blocks, and the confirmatory profile is still uncorrected across dimensions, suites and pairs. As a robustness check at the confirmatory profile only, LN against GWO is also corrected once over the pooled tests of the five evidence groups (origin, off-origin, shifted, CEC2014 and solvable engineering; 397 tests) with the Holm procedure, and with the Benjamini–Hochberg procedure for the false discovery rate (Section 5). We call these the global Holm and global BH counts.

*Win, tie, loss.* From the first algorithm's side, a problem is a tie if the Holm-adjusted $p \ge 0.05$, and otherwise a win or a loss by the sign of the signed-rank sum. Ties are classed after the test: a ceiling tie has 100% success for both algorithms, a floor-like tie has 0% success for both and an $\hat{A}_{12}$ within 0.1 of 0.5 (a proxy for two algorithms stuck at a similar level far from $f^*$), and every other tie is unresolved (Section 5.8).

*Ranks across problems.* For each block we rank the three algorithms on each problem by the mean of the 15 final values (each run floored at $f^*$ as above) and apply the Friedman test (Friedman, 1937, 1940) with the Iman–Davenport correction (Iman & Davenport, 1980). Ties get average ranks, in engineering as well. Ranks are per dimension and profile: pooling dimensions would average a dimension where an algorithm helps with one where it hurts, and would treat the cells of one function as independent. For engineering problems the ranking is by feasibility rate (higher first) and then by the mean penalized value, with average ranks for ties. The never-feasible problems are therefore ranked by mean penalized value in the 20-problem engineering set, unlike the pairwise tests, which compare them by violation. The Friedman test is run on six sets, each at one dimension and one profile: origin, off-origin, shifted, CEC2014, engineering (20 problems) and engineering-solvable (15 problems). The noisy, unverified and degenerate groups are not ranked. Friedman ranks answer a different question from the pairwise tests, which look at runs, and the two can disagree.

*Effect size.* For each problem and pair we compute the Vargha–Delaney $\hat{A}_{12}$ (Vargha & Delaney, 2000) over all $15 \times 15$ pairs of runs (it is an unpaired effect size, and it does not use the pairing by seed), on the same ordering as the tests (for engineering, the feasibility-first ordering below), as $P(\text{first better}) + \tfrac{1}{2} P(\text{equal})$, so values above 0.5 favor the first algorithm. We report the median per group, separately for each dimension and profile. A significant test with $\hat{A}_{12}$ near 0.5 is a small effect.

*Feasibility first.* For engineering problems runs are ordered lexicographically: a feasible run beats an infeasible one, two feasible runs compare by objective, and two infeasible runs compare by violation. When every run of both algorithms in a pair is feasible, the Wilcoxon test above is applied to the objective. Otherwise we apply an exact two-sided sign test to the per-seed wins and losses of this ordering. This is an analysis rule, not a selection rule: the algorithms select by the penalized objective alone. The per-run files record the constraint violation and the feasibility flag.

*Reading the tables.* A result is shown in bold when it is significantly better than both other algorithms (Holm-adjusted $p < 0.05$ in both pairs). For engineering problems it must also have the highest feasibility rate, above zero. Appendix A gives the descriptive statistics of every problem, dimension and profile, with bold winners; Appendix B gives the Friedman tables; and Supplementary Data D1 gives every pairwise test with its $p$-value, Holm-adjusted $p$-value, $\hat{A}_{12}$ and outcome.

*Shifted against centered.* The origin question is whether GWO_LN's gains over GWO hold on shifted problems. We compare the win-tie-loss pattern of GWO_LN against GWO on the origin group of the math suite with the pattern on the shifted suite, at the same dimension and profile, in per-dimension tables of both. The comparison of the origin group with the shifted suite is descriptive, as pre-declared, and no interaction test is run. The analysis on the 8 functions present both unshifted and shifted (Section 5.1) was not pre-declared: it was added after the first review of these data, and it is a post hoc sensitivity check. It reuses the Holm outcomes of the full suite blocks, with no second correction, so its families differ in size between the two versions (the unshifted blocks are larger than the shifted ones). A pre-registered replication with equal families is described in Section 4.7.

### 4.6 Threats to validity

*Budget.* The budget is 50,000 evaluations at every dimension, against $10^4 D$ in CEC. As a fraction of the CEC allowance it is 1/2 at $D = 10$, 1/4 at 20, 1/6 at 30, 1/10 at 50, 1/16 at 80, 1/20 at 100 and 1/24 at 120. Results describe performance under a restricted budget, and at high $D$ the early part of the search. They cannot be compared with published CEC2014 numbers. Profiles with a very large population, such as 10 × 5000, evolve only nine generations, and at $D = 120$ they are close to random search.

*Rotation.* None of the three algorithms is invariant to rotation. GWO, GWO_LN and ILSMGWO draw their coefficients per coordinate. The math and shifted suites are not rotated, so they may favor coordinate-wise search. Only CEC2014 contains rotated functions.

*Shift.* Each shifted function has one fixed random shift per dimension, so a result on a function is a result for one optimum location. The bounds are not moved, and the origin, the domain center and the initial-population mean coincide, so shifting separates origin dependence from translation only in part. The math off-origin group is unshifted: its optima lie off the origin because of the formulas and need not be far from it.

*Noise.* Quartic has additive noise that does not vanish at the optimum, and XinSheYang01 has multiplicative noise. Neither supports a claim on search quality.

*Statistics.* With 15 runs the power to detect small effects is limited; the pilot used 30 runs, and the 15 runs here were the size of the sweep and was not set by a power calculation. The additional runs of Section 4.7 use 30. Effect sizes come without confidence intervals; the additional runs add bootstrap intervals. Several choices here are conservative within a block and permissive across blocks, as the multiplicity paragraph of Section 4.5 states. Problems in the same suite are not independent samples of a population of problems, so the Friedman test describes this set of problems only.

*Confirmatory profile and the pilot.* The profile 5000 × 10 was designated confirmatory before this sweep, but it was chosen as the best configuration observed in an earlier pilot. The pilot used six regimes (from 5000 × 10 to 10 × 5000), 14 analytical functions, 30 runs per cell and stored aggregate statistics only. The notes of the collaborator review record that 5000 × 10 was "the best configuration observed", and an earlier brief records that the reference regime was chosen after the runs were inspected [[NEEDS-AUTHOR: criterion used to call 5000 × 10 best in the pilot]]. The pilot is superseded because it stored no per-run values, so it allowed neither paired tests nor effect sizes, and because it used a different function set and no shifted or constrained problems. What it suggested about the questions is not documented beyond that choice. In this sweep GWO_LN has no significant win at 5000 × 10 in any suite except two CEC2014 cells (Section 5), so the pilot's preference for this regime did not replicate. We treat it as a non-replication.

*Algorithms.* Because $a = 0$ at the last update, the final update is a pure contraction onto the leaders' mean for all three schedules. ILSMGWO differs from GWO in four things at once, so a difference between ILSMGWO and GWO_LN cannot be attributed to one of them, and the paper includes no factorial ablation. GWO_LN's two changes, the schedule and the coupling, are also tested together.

*Engineering.* The search and the analysis use different tolerances for equality constraints ($\varepsilon = 10^{-4}$ in the search, $10^{-6}$ in the feasibility rule), so a run can minimize the penalized objective and still be called infeasible. Feasibility has a single definition in the analysis (violation at most $10^{-6}$), and the search does not use it. We checked the sensitivity to this choice by recomputing feasibility at the search tolerance, $10^{-4}$: 16 of 600 <!-- L:tol:eng-outcomes-changed --> engineering outcomes change, all on PSADP and all involving ILSMGWO, LN against GWO stays at 0/121/79 <!-- L:tol:LN-GWO:eng:cv1e-4 --> (identical to the main analysis), and the never-feasible set shrinks to BPSP_38D, HENDC2P_11D, PINBNSP_48D <!-- L:tol:never-feasible:cv1e-4 -->, because SCPP and HENDC1P become solvable at $10^{-4}$. The never-feasible group is therefore a result at the stricter tolerance. The analysis also switches between the Wilcoxon test and the exact sign test, depending on whether any run of a pair is infeasible, so tests of different power are applied to different problems of one block. Integer variables are truncated inside the evaluation. The truncation happens inside the evaluation and the stored row is the truncated one: re-evaluating the stored best point gave bit-identical values for all three algorithms on MPBP, PS01P, PS02P, PSADP and PVDP. PGTDOP and SCPP run on versions repaired by the experiment framework: in PGTDOP the upstream evaluation unpacks seven names from six values, and in SCPP the equality constraints come back as a nested array that is flattened. The repairs leave the algebra unchanged. The penalty weight $10^{8}$ is large, and no constraint-handling method other than the static penalty is used. The best known values are not read from the library, so no distance to the optimum is reported and the best known column of Table 6 reads "not reported".

*Data.* The math suite has 219 of the 228 cells of its 38-function, six-dimension grid <!-- L:count:cells:math -->. Nine cells have no result in the sweep output (from `metrics.csv`): Katsuura and LennardJones at $D = 80$ and 120, OddSquare at $D = 30$, 50, 80 and 120, and Mishra07 at $D = 120$ [[NEEDS-CHECK: why these nine cells are absent; the data do not say]]. The shifted suite has 66 cells <!-- L:count:cells:shifted -->, CEC2014 has 150 <!-- L:count:cells:cec -->, and engineering has 20 <!-- L:count:cells:eng -->.

### 4.7 Confirmatory replication and additional variants (pre-registered)

After the analysis of the sweep described above, and in response to the review of this evaluation, we registered a second set of runs on 2026-12-10 (file `docs/experiments/prereg_v3.md`, frozen when written, sha256 recorded in the request to the benchmark owner). Registration therefore comes after the v2 analysis. The results of Part A are in Section 5.9, and the results of Part B are in Section 5.11.

*Part A, confirmatory replication of the matched comparison.* The eight functions of Section 5.1 are run at $D = 10$, 20, 30, 50, 80 and 120 in three versions: unshifted with the library's bounds; shifted with fresh shift vectors, drawn with new seeds and not the seeds of the sweep above; and unshifted with the box translated by 0.3 of its width, so that the optimum stays inside the box while the origin, the center of the box and the mean of the initial population no longer coincide. The primary profile is $10 \times 5000$, and $100 \times 500$ and $5000 \times 10$ are secondary. Each cell has 30 runs with shared seeds and identical initial populations within a version, and exactly 50,000 evaluations. The primary hypothesis is directional: for each function and dimension at $10 \times 5000$, let $\Delta$ be $\hat{A}_{12}$ of LN against GWO on the unshifted version minus the same on the shifted version, and test that the median of $\Delta$ is above zero with an exact one-sided sign test over the 48 cells, zeros dropped, $\alpha = 0.05$. The secondary hypotheses repeat the test at the two other profiles with the Holm correction; compare the unshifted version with the moved-bounds version with a two-sided sign test whose readings are declared in advance (no difference, the gain follows the coordinate origin as in equation (11); a difference, it follows the center of the box and the initial population; a reversed difference has no prepared reading); and report per-cell outcomes with Holm families of equal size on all sides, $\hat{A}_{12}$ with bootstrap intervals, and ties classified as ceiling, floor or unresolved against the best value of the initial population. The same cells also hold ILSMGWO and I-GWO, descriptively: no Part A hypothesis covers them.

*Part B, additional variant.* I-GWO (Nadimi-Shahraki et al., 2021), implemented from the paper and the authors' reference code, is run through the design of this sweep: the same suites and ten profiles, 15 runs, the same seeds and shift vectors, compared with GWO in its own Holm family, with a four-algorithm Friedman test next to the published three-algorithm one. Three descriptive questions are declared for I-GWO against GWO: whether net wins on the origin group are larger at $10 \times 5000$ than at $5000 \times 10$ at four of the six dimensions at least; whether net wins on the shifted suite and on CEC2014 are zero or negative in every profile at every dimension; and whether both hold in the same direction as for GWO_LN, in which case the pattern is not specific to GWO_LN. The runs store per-run trajectories and the best value of the initial population. mGWO was removed by a dated amendment after 15 Part A blocks (3600 mGWO runs) had finished and the benchmark runner had written its per-block summaries, which include mGWO, but before the registered analysis script ran; those summaries were not opened. The stated reason, that the schedule could not be checked against the paper, was recorded in Amendment 1 before any data. No registered test involves mGWO; the runs are excluded and not reported. The registered analysis script of Part B was checked against its recorded hash immediately before it was run once on the finished runs.

### 4.8 Future work (not run)

None of the following has been run, and no result for it appears in this paper. First, the variants mGWO (Mittal et al., 2016), to be re-run after its schedule is verified (the unverified runs are excluded, Section 4.7), and IGWO (Long et al., 2018), checked against its paper. Second, the CEC2017 and CEC2022 suites (Awad et al., 2016; Kumar et al., 2021). Third, state-of-the-art comparators with their authors' defaults at the CEC budgets: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001). Fourth, a factorial ablation of the two changes of GWO_LN, crossing the schedule (linear or GWO_LN) with the coupling of $\mathbf{C}$ ($2\mathbf{r}_2$ or $a\,\mathbf{r}_2$), with greedy replacement as a third factor against a GWO that replaces unconditionally. Fifth, budgets that scale with $D$ and rotated versions of the math functions.

<!--
Open markers and assumptions (04_experimental_design.md, version 2)

Markers:
- Cell counts, the one group change (Mishra07), the degenerate group and the best known column ("not reported") are filled from the v2 ledger and metrics.csv. Open: NEEDS-CHECK on why PDP, PFSP and TRP were not run and why nine math cells are absent.
- Horizon T = E - 1 and the max(t,2) fix were confirmed by the coordinator (commit 3216623); no marker remains. Decisions taken by the user: T = E - 1; seeded random shift o_d ~ U(0.8 lb_d, 0.8 ub_d). Closed by the coordinator: shift file, identical initial populations, objective statistics over all runs, convergence means, per-run feasibility columns, truncation in the stored row.
- Figure 2: panel slice description and shift coordinates (4.11, -18.15) come from the coordinator's message, not re-read from shift_vectors.csv.
- [[NEEDS-REF: RWCO 2020 and enoppy]] (Table 3, 4.1.4).

Sources of the numbers (no result numbers appear in this section):
- Dimensions, bounds ranges, constraint counts: read from the cmenlab enoppy instances (n_ineq_cons, n_eq_cons; -1 means unset and is read as 0; the probe of get_ineq_cons/get_eq_cons lengths agreed, PGTDOP read as 10 and 1 from the corrected class). f_global is None for all 24 problems.
- Integer variables: amend_position of each enoppy class (int() truncation); evaluate calls it; PGTDOP casts all 9.
- Penalty: Engineer.default_penalty, w = 1e8; equalities enter as |h| - epsilon, epsilon = 1e-4 for all 11 problems with equalities; the feasibility rule is cmenlab _EnoppyViolation (|h| <= 1e-6, g <= 0).
- Group counts: docs/analysis/2026-12-07-sweep/optima.csv (219 cells: 118, 54, 41, 6 in the file; with XinSheYang01 moved to noisy, 112, 54, 41, 12); math 219, shifted 66, CEC 150, eng 21 (20 after dropping the RGP duplicate) also reproduced by the sweep script's problem lists in cmenlab.
- Profiles and seeds: examples/gwo_budget_sweep.py (PROFILES, SEED_BASE = 42, N_TRIALS = 15, max_fe 50,000); generations E - 1 are arithmetic.
- Protocol: docs/analysis/2026-12-cmenlab-sweep/analyze.py (Holm within suite x D x profile x pair; wilcoxon default zero handling, p = 1 when all differences are zero; Friedman on per-problem mean values with Iman-Davenport; A12 over all trial pairs; 1e-8 snapping to f_global; feasibility-first transformation when a violation column exists).
- Budget ratios 1/2, 1/4, 1/6, 1/10, 1/16, 1/20, 1/24 are 50,000 / (10,000 D).
- Table 5 describes the shift rule only; per-function vectors come from the shift file.
- Table and figure numbers (Tables 3-7, Figure 2) were renumbered by the coordinator; Section 3 holds Table 2.
- Script exclusions (not in the text, pending data): Deb03 all D, OddSquare from D = 30, Katsuura from D = 80, Mishra07 at D = 120, LennardJones without an 80D/120D version.
-->
