## 4. Experimental Design

We compare GWO_LN (GWOLN) with GWO (with greedy replacement; linear $a$, $C = 2r_2$) under fixed budgets of function evaluations. The baseline is built on GWO as defined by Mirjalili et al. (2014). The design does not follow the IEEE CEC protocol, so its numbers must not be compared with CEC competition tables.

### 4.1. Benchmark problems

The test set has 14 analytical functions. Ten come directly from the Opfunu library (Van Thieu, 2024). Sphere, Rastrigin and Rosenbrock use the experiment framework's own implementations of the standard formulas. ShiftedAckley wraps Opfunu's Ackley01 with a constant shift $\mathbf{o} = 10\cdot\mathbf{1}$, so that $f(\mathbf{x}) = f_{\text{Ackley01}}(\mathbf{x} - \mathbf{o})$. Every function has $f^* = 0$.

Two functions are stochastic, and their noise behaves differently:

- Quartic adds a uniform $U[0,1)$ term at every evaluation. This noise does not vanish at the optimum: repeated evaluations of $f(\mathbf{0})$ returned values between 0.47 and 0.86. A noise-free error below the noise level cannot be observed.
- XinSheYang01 multiplies each term by a random factor. Its noise vanishes at $\mathbf{x}^*$, where $f(\mathbf{0}) = 0$ exactly, so the success criterion keeps its meaning there. Away from the optimum the value a run keeps is the lowest of noisy draws and is biased downward, so we also report counts without this function (Section 5.4).

We group the functions by the location of the global optimum (Table 3). Eleven functions are origin-centered, with $\mathbf{x}^* = \mathbf{0}$. Two are off-center but unshifted:

- Rosenbrock has its optimum at $\mathbf{1}$.
- DixonPrice has $x_1^* = 1$ and $x_2^* = 1/\sqrt{2}$, and $x_i^* \to 1/2$ as $i$ grows. For $i \ge 2$, each $x_i^*$ is defined only up to sign, so the optimum is not unique.

The location of both optima follows from the formula, not from a shift of a centered base function. Both lie close to the origin relative to the width of the domain. ShiftedAckley is the only shifted function, with $\mathbf{x}^* = 10\cdot\mathbf{1}$ inside $[-35, 35]^D$.

**Table 3.** Benchmark functions, grouping, search domain (identical in every coordinate), optimum location and optimal value.

| Function | Group | Domain | $\mathbf{x}^*$ | $f^*$ |
|---|---|---|---|---|
| Ackley01 | Origin-centered | $[-35, 35]$ | $\mathbf{0}$ | 0 |
| Alpine01 | Origin-centered | $[-10, 10]$ | $\mathbf{0}$ | 0 |
| ChungReynolds | Origin-centered | $[-100, 100]$ | $\mathbf{0}$ | 0 |
| Csendes | Origin-centered | $[-1, 1]$ | $\mathbf{0}$ | 0 |
| Griewank | Origin-centered | $[-100, 100]$ | $\mathbf{0}$ | 0 |
| Quartic (additive noise, non-vanishing) | Origin-centered | $[-1.28, 1.28]$ | $\mathbf{0}$ | 0 (noise-free) |
| Rastrigin | Origin-centered | $[-5.12, 5.12]$ | $\mathbf{0}$ | 0 |
| Salomon | Origin-centered | $[-100, 100]$ | $\mathbf{0}$ | 0 |
| Sphere | Origin-centered | $[-100, 100]$ | $\mathbf{0}$ | 0 |
| XinSheYang01 (multiplicative noise, vanishes at $\mathbf{x}^*$) | Origin-centered | $[-5, 5]$ | $\mathbf{0}$ | 0 |
| Zacharov | Origin-centered | $[-5, 10]$ | $\mathbf{0}$ | 0 |
| Rosenbrock | Off-center, unshifted | $[-30, 30]$ | $\mathbf{1}$ | 0 |
| DixonPrice | Off-center, unshifted | $[-10, 10]$ | $x_1^*=1$, $x_2^*=1/\sqrt2$, $\lvert x_i^*\rvert \to 1/2$ | 0 |
| ShiftedAckley | Shifted | $[-35, 35]$ | $10\cdot\mathbf{1}$ | 0 |

Each function is evaluated at $D \in \{10, 30, 50, 80, 120, 300, 500\}$, which gives $14 \times 7 = 98$ problem instances per regime.

The grouping lets us check for bias toward the origin. Kůdela (2022) showed that many published metaheuristics achieve misleading results on functions whose optimum is at the origin or at the center of the domain. Population-based algorithms can also carry structural bias toward some regions of the domain, independently of the objective (Kononova et al., 2015). For GWO specifically, Niu et al. (2019) reported that its performance degrades when the optimum is moved away from the origin.

The source of this sensitivity is not the averaging of three leaders, since that average is translation-equivariant. Our own analysis of the update locates it in the step term $\lvert \mathbf{C}\odot\mathbf{X}_L - \mathbf{X}\rvert$. This term depends on the leader's coordinates measured from the origin. With $\mathbf{C} = a\,\mathbf{r}_2$ and $a \to 0$, it tends to $\lvert\mathbf{X}\rvert$, so late steps scale with the distance to the origin. This does not impose a hard floor on precision (Section 3.4), but it makes small steps easier in coordinates where $x_j^* = 0$. Both algorithms carry this dependence, and the coupling of $C$ changes its weight materially only where $a < 1$. Wins on origin-centered functions are therefore weak evidence, and we report them separately.

In ten of the eleven origin-centered functions, the optimum is also the center of a symmetric domain. Zacharov is the exception: its domain $[-5, 10]$ is centered at $2.5$. This protects Zacharov against bias toward the center of the domain, but not against bias toward the origin.

The Ackley01/ShiftedAckley pair shares the same landscape. The pair isolates where the optimum lies relative to the origin and to the center of the domain. The bounds are not shifted with the function, so the search box measured from the optimum is $[-45, 25]^D$. A win or loss on ShiftedAckley is the most informative single result in the set. The off-center pair falls between the two groups.

### 4.2. Algorithms, budget regimes and evaluation accounting

Both algorithms use per-agent greedy replacement: an agent moves only if the new position is better. This mechanism is common to both, so the experiment does not test it. GWO_LN differs from the baseline in two components, defined in Section 3:

- the schedule of $a$, which is $a = 2(1 - t)$ with $t = (e/E)^{\ln(\max(e,2))}$ instead of a linear decrease;
- the coupling $\mathbf{C} = a\,\mathbf{r}_2$ instead of $\mathbf{C} = 2\mathbf{r}_2$.

Neither algorithm has tunable parameters beyond $E$ and $N$, so the two configurations are at parity.

We use six regimes $E \times N$. Each splits a budget of roughly $5\times10^4$ function evaluations (NFE) between iterations and population size in a different proportion. Each run spends $N$ evaluations on the initial population and $N$ per iteration:

$$\text{NFE} = N + E\cdot N = N(E + 1).$$

**Table 4.** Budget regimes and the NFE each algorithm spends per run.

| Regime $E \times N$ | Arithmetic | NFE per run |
|---|---|---|
| 5000 × 10 | $10 \times 5001$ | 50,010 |
| 1000 × 50 | $50 \times 1001$ | 50,050 |
| 500 × 100 | $100 \times 501$ | 50,100 |
| 100 × 500 | $500 \times 101$ | 50,500 |
| 50 × 1000 | $1000 \times 51$ | 51,000 |
| 10 × 5000 | $5000 \times 11$ | 55,000 |

The recorded mean NFE matches these values for both algorithms in every problem instance of every regime. Within a regime the two algorithms therefore receive identical budgets. The budgets differ across regimes, because the initial population is a larger share of the budget when $N$ is large. The 10 × 5000 regime spends 10% more evaluations than 5000 × 10, and comparisons between regimes carry this caveat.

The stored runs had no NFE cap and stopped after $E$ iterations, spending $N(E+1)$ evaluations each. The current version of the framework applies a cap of $E\cdot N$ by default, so reproducing these runs requires the uncapped configuration. A single probe evaluation made before each run is not counted in either algorithm's NFE.

The budget does not scale with $D$. Section 4.5 gives its ratio to the CEC allocation of $10{,}000\cdot D$ evaluations.

We designate 5000 × 10 as the reference regime. This choice was made after the runs were inspected, so we report all six regimes with the same analysis and do not use the reference regime to select results.

Each algorithm is run 30 times on every problem instance. Run $r \in \{0,\dots,29\}$ uses seed $42 + r$. Both algorithms start each run from the same initial population (same seed and the same initial draws), so the runs are paired at initialization. The random streams need not stay aligned afterwards, so the pairing assumed by the signed-rank test is only partial. The initialization is uniform within each function's bounds, and both algorithms repair out-of-bounds positions by the same clipping rule. A run stops when its iterations are exhausted, without early termination at the target.

### 4.3. Performance measures

The basic quantity is the final error of a run, $e = f(\mathbf{x}_{\text{best}}) - f^*$. This equals the final fitness, because $f^* = 0$ for every function. Over the 30 runs of a problem instance we report the best, mean, standard deviation and median error. Errors below $10^{-8}$ are reported as $\le 10^{-8}$ and read as convergence to the optimum, following the CEC convention (Liang et al., 2013; Awad et al., 2016; Kumar et al., 2021). The stored statistics are computed from unfloored values, and the floor is applied only when results are presented.

The success rate is the percentage of the 30 runs that end with $e \le 10^{-8}$. It separates instances where both algorithms converge from those where only one does.

For the noisy functions the stored value is the best observed noisy fitness, not a noise-free error. On XinSheYang01 the noise vanishes at the optimum, so this value is exact there but optimistically biased elsewhere. On Quartic the noise does not vanish. Greedy selection keeps the lowest noisy draw without re-evaluating it, so the stored value is the minimum noisy observation. This value is optimistically biased and is not $f - f^*$. We therefore report Quartic separately and exclude it from the primary win/tie/loss count and the Friedman ranks (it enters only the sensitivity count, Section 4.4). The mean distance of the final solution from $\mathbf{x}^*$, divided by $\sqrt{D}$, is also stored. We use it in Section 5.3.

The figures are standard displays: the schedule of $a$ (Figure 1), per-dimension and per-function win/tie/loss maps (Figures 2 and 3), success rate against dimension (Figure 4), final error on Ackley01 and ShiftedAckley (Figure 5) and their convergence curves (Figure 6).

The convergence curves are means over runs at sampled iterations. The stored trajectories do not allow median curves with interquartile bands. Boxplots of final error need the 30 per-run values, which were not kept, so we do not show them. Critical-difference diagrams belong to the planned multi-algorithm study (Section 4.6).

### 4.4. Statistical protocol

The analysis follows the non-parametric methodology that is standard for comparing evolutionary and swarm algorithms (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

For each function and dimension we compare the 30 final values, paired at initialization, of GWO_LN and GWO with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$. Zero differences are discarded before ranking. If all 30 pairs agree to within $10^{-12}$, the result is $p = 1$. The tests were computed at run time on the per-run values, before those values were discarded. We control the family-wise error rate with the Holm procedure (Holm, 1979) within each dimension. For the primary count, which excludes Quartic (Section 4.3), the family is the $m = 13$ remaining functions at that $D$. For the sensitivity count, which includes Quartic, the family is all $m = 14$ functions. The per-dimension adjustment is recomputed from the stored unadjusted $p$-values. The workbooks also store Holm values computed over all 98 instances of a regime, and we do not use them.

Each cell (function, dimension) is labeled $+$, $=$ or $-$ from GWO_LN's side. We fixed the labeling rules after the workbooks had been inspected, so Section 5 also reports a sensitivity count. That count uses the Holm-adjusted test alone (without rule 1), with Holm over all $m = 14$ functions including Quartic. The primary count applies both rules below with $m = 13$:

1. If both algorithms reach $e \le 10^{-8}$ in all 30 runs, the cell is $=$ regardless of $p$.
2. Otherwise the cell is $=$ if the Holm-adjusted $p$ is at least $0.05$. If it is below $0.05$, the cell is $+$ or $-$ according to the sign of the difference in mean error.

The direction therefore comes from the mean difference, not from the signed-rank sums.

For each dimension we also compute Friedman mean ranks (Friedman, 1937) over the $n_f$ functions retained in the primary count ($n_f = 13$, since Quartic is excluded). On each function the algorithm with the lower mean error, floored at $10^{-8}$, gets rank 1. Equal floored means count as a tie and get rank 1.5 each. Only per-function means are stored, so these ranks use means, not per-run values. With $k = 2$ algorithms the Friedman analysis reduces to a sign test on the per-function means. GWO_LN's mean rank is $1 + (\text{losses} + \tfrac12\,\text{ties})/n_f$, where losses and ties are comparisons of floored per-function means, not the Holm-based labels of the primary count. As a complementary multiple-problem test, we apply a Wilcoxon test to the paired per-function means within each dimension (Derrac et al., 2011). The stored Friedman ranks, which pool all dimensions, are not used.

Every test and rank is computed one dimension at a time and never pooled across dimensions. Algorithms scale differently with $D$. A pooled analysis would average a dimension where GWO_LN helps with one where it hurts and report neither. It would also treat the seven instances of a function as independent observations, which they are not.

Each regime is a separate experiment with its own per-dimension Holm families. Six regimes and seven dimensions give 42 families, and the primary count does not adjust across them. Section 5.4 reports two sensitivity analyses of this choice: a single Holm or Benjamini–Hochberg correction over all tests, and a count without XinSheYang01. We draw no conclusion from a single significant cell. We only report patterns that recur across dimensions or regimes.

### 4.5. Threats to validity

Eleven of the 14 functions have their optimum at the origin, and ShiftedAckley is the only shifted function. Its shift is a constant vector along the diagonal and involves no rotation. The distance of its optimum from the origin is $\lVert\mathbf{x}^*\rVert = 10\sqrt{D}$, which grows with dimension, so the difficulty of the shift is confounded with $D$. These features make it a weaker test than the random shifts and rotations of the CEC suites. Any conclusion about shift invariance rests on this one function. The set has only 14 functions, which is small and non-standard; a set of about 30 standard functions would be preferable.

Quartic's stored error is a minimum over noisy observations and is not comparable to $f - f^*$ (Section 4.3), so it is kept out of the primary count and the Friedman ranks and enters only the sensitivity count, where it adds a fourteenth test to each Holm family. On XinSheYang01, small differences in final values may still reflect noise rather than search behavior.

The Wilcoxon tests use unfloored values, so differences between, say, $10^{-15}$ and $10^{-14}$ count as non-zero. Rule 1 of Section 4.4 absorbs the cases where both algorithms always converge. Cells where only some runs converge are still judged by the test.

The workbooks keep summary statistics, not the 30 per-run errors. As a result:

- the Vargha–Delaney $A_{12}$ effect size (Vargha & Delaney, 2000) cannot be computed exactly;
- the Wilcoxon tests cannot be rerun under another convention;
- boxplots cannot be drawn;
- the Friedman ranks rely on means.

The budget is fixed at about $5\times10^4$ NFE in every dimension. As a fraction of $10{,}000\cdot D$ it is about 1/2 at $D = 10$, 1/6 at $D = 30$, 1/10 at $D = 50$, 1/16 at $D = 80$, 1/24 at $D = 120$, 1/60 at $D = 300$ and 1/100 at $D = 500$. The ratios for $D \ge 120$ extrapolate the CEC rule beyond its official dimensions. The budget is already below the CEC allocation at $D = 10$, so all results describe performance under a restricted budget. At high $D$ they describe the early part of the search rather than convergence.

The analysis is fixed-budget and uses only the final evaluation. Mean convergence curves give a partial view of performance over the run. We did not compute expected running time (ERT) or a fixed-target analysis.

Section 2 sets three obligations for a GWO variant. We meet the first: GWO_LN is described by its operators. We meet the second only in part, because only one function is shifted. We meet the third within each regime, where both algorithms receive equal NFE, but GWO is the only comparator. The results characterize the change from GWO to GWO_LN. They say nothing about where either algorithm stands relative to the state of the art.

### 4.6. Future work (not run)

None of the following has been run, and we report no results for it.

For CEC 2017 (Awad et al., 2016) we plan to run the 29 functions at $D \in \{10, 30, 50, 100\}$ with MaxFES $= 10{,}000\cdot D$, that is 100,000, 300,000, 500,000 and 1,000,000 evaluations, with 51 runs. Opfunu renumbers this suite: its class `F{k}2017` is official F$(k+1)$ for $k \ge 2$, because official F2 was excluded. In the version we inspected (2026.0), the library also loads the preceding function's data for official F3–F20, so those instances need the official data before any comparison with published results. We will report official numbers and compute errors from each instance's own $f^*$.

For CEC 2022 (Kumar et al., 2021) we plan to run the 12 functions at $D = 10$ with $2\times10^5$ evaluations and at $D = 20$ with $10^6$ evaluations, with 30 runs.

Under these budgets, $N$ and $E$ will be chosen so that $N(E+1) \le \text{MaxFES}$. Every evaluation will count toward the budget, including those spent on restarts and on second candidates.

We also plan constrained engineering design problems from the ENOPPY collection [[NEEDS-REF: ENOPPY engineering problem library]].

Variants from the GWO family will characterize the change: mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) and I-GWO (Nadimi-Shahraki et al., 2021). We will implement each one and check it against its paper. The framework's existing key "MGWO" refers to a different, group-based algorithm and will not be used. State-of-the-art optimizers will set the reference level: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001), each with its authors' default parameters.

A factorial ablation will cross the schedule of $a$ (linear or GWO_LN), the coupling of $C$ ($2r_2$ or $a\,r_2$) and the replacement rule (greedy or non-greedy). It will include a non-greedy GWO, the original formulation of Mirjalili et al. (2014), so that the effect of greedy replacement can also be measured.

Each run will log its seed, the NFE it used and its error at the edition's checkpoints, in long format. These logs make several further analyses possible: $A_{12}$ for each function and dimension, exact re-testing, boxplots, median convergence curves with interquartile bands, ERT, and per-dimension CD diagrams based on Friedman ranks with a post-hoc test.

<!--
NEEDS and assumptions (04_experimental_design.md, revision 2)

NEEDS:
- [[NEEDS-REF: ENOPPY engineering problem library]]: there is no entry in REFERENCES.md.
- [[NEEDS-FIG: convergence curves ...]] replaces fig07/fig08. fig08 has a superiority claim in a panel title, and fig07 shows only Sphere/Rastrigin. Neither includes ShiftedAckley, and both have Spanish labels.
- [[NEEDS-FIG: centered vs shifted Ackley ...]] replaces fig06, which plots below the 1e-8 floor and has Spanish labels.
- [[NEEDS-FIG: success rate versus dimension ...]] replaces fig05_success_rate_profiles, which shows only origin-centered functions and has Spanish labels.
- [[NEEDS-FIG: re-render fig04 ...]] and [[NEEDS-FIG: re-render fig02 ...]]: Spanish labels; fig04 must apply the §4.4 tie rule (ledger variant `-holm-wtl-rule-a-noquartic`).
- Boxplots and CD diagrams are deferred to §4.6. They need per-run data (boxplots), or k = 2 makes them trivial (CD).
- No result numbers appear in this section, so no ledger ids are cited.

Assumptions and provenance:
- Design parameters (E, N, 30 trials, seed base 42, tol 1e-8, Mean_NFE = N(E+1)) come from tables/cec_50k_dims_*.xlsx (Benchmark Info, Detailed Metrics).
- The following were verified by the advisor review on source or binary, as relayed by the coordinator; I did not re-run them:
  - the Quartic noise range (f(0) between 0.47 and 0.86);
  - DixonPrice x*_i -> 1/2 (opfunu x*_30 = 0.5000);
  - the shared initial population across algorithms;
  - uniform initialization;
  - the shared clip repair;
  - the uncapped N(E+1) runs vs the current E·N cap default;
  - the uncounted probe evaluation;
  - the suitelab "MGWO" key referring to a different algorithm;
  - the GWO baseline using greedy replacement, linear a and C = 2r2.
- The X_Err_Mean surrogate for Quartic is described as "mean distance of the final solution from x*". Its exact normalization (the framework divides by sqrt(D)) should be checked before any value is quoted.
- The 1e-8 CEC convention is attributed to Liang et al. (2013), Awad et al. (2016) and Kumar et al. (2021), all in REFERENCES.md. Exact wording should be verified against the TRs.
- The Derrac-style Wilcoxon over per-function means per dimension is stated as part of the protocol. Resolved: ledger id `R<rg>-D<D>-derrac-wilcoxon-noquartic`.
- Holm families: primary count m = 13 (ledger `-holm-wtl-rule-a-noquartic`, rules 1 and 2, no Quartic); sensitivity count m = 14 (ledger `-holm-wtl`, Quartic included, no rule 1).
- Excluding Quartic from the Friedman ranks as well as from the w/t/l counts is my extension of the instruction. The text gives n = 13; Resolved: ledger id `R<rg>-D<D>-friedman-floored-noquartic`.
- The obligations sentence in §4.5 assumes Section 2 lists three obligations: operator-level description, shifted testing, and fair comparison.
- Not referenced on purpose: fig12, fig14–16, fig09–11, fig13, fig03, fig05_dim_regime.
-->
