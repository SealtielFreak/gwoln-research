## 5. Results

This section compares GWO_LN with GWO (with greedy replacement) one dimension at a time, in all six regimes, under the same analysis. Appendix A (Tables A1–A6) lists the error statistics and success rate of every test. Outcomes are read from GWO_LN's side: $+$ means GWO_LN is significantly better, $-$ significantly worse, and $=$ means no significant difference. The baseline applies the same per-agent greedy replacement as GWO_LN, so the differences reported here reflect only the two components the algorithms do not share, the schedule of $a$ and the coupling $\mathbf{C} = a\,\mathbf{r}_2$ (Section 3). These data do not test greedy selection.

Within a regime both algorithms spend identical budgets. The recorded mean NFE equals $N(E+1)$ for both algorithms in every instance: 50,010, 50,050, 50,100, 50,500, 51,000 and 55,000 evaluations from 5000 × 10 to 10 × 5000 <!-- L:X-nfe-budgets; L:R<rg>-GWO_LN-mean-nfe; L:R<rg>-GWO-mean-nfe -->. Across regimes the budgets differ by up to 10%, so every comparison between regimes carries this caveat (Section 6.3).

The priority evidence is the one shifted function, ShiftedAckley (Section 5.3). Over the 42 regime–dimension cells GWO_LN wins 7, ties 17 and loses 18 on it <!-- L:X-shifted-summary -->. It loses at $D = 10$ in every regime, and its wins occur only at higher $D$ in the two shortest-run regimes, where both algorithms end far from the optimum.

### 5.1 Per-dimension counts

Table 5 gives the primary count. Quartic is excluded, leaving 13 functions per dimension. A cell is $=$ when both algorithms reach $e \le 10^{-8}$ in all 30 runs. Otherwise the Holm-adjusted Wilcoxon result over the 13 functions at that dimension ($m = 13$) decides, and the direction comes from the difference in mean error. We call a dimension "balanced" when its $+$ and $-$ counts are equal, and we say it "leans" toward an algorithm when that algorithm has more significant results. These are labels on counts, not tests. A margin of one function, as in 2/11/1, is too thin to read as a preference, and we draw no regime-level conclusion from such margins. As a check on the margins we give an exact two-sided sign test on the $+$ and $-$ labels of each cell, with ties dropped <!-- L:R<rg>-D<D>-sign-test-noquartic -->. These 42 $p$-values are unadjusted, and because the functions are a fixed, hand-picked set rather than a sample, we read them as nominal and descriptive. The last column of Table 5 adds the seven per-dimension counts of a regime. It is a tally of separately corrected results, not a pooled test.

**Table 5.** Primary per-dimension $+/=/-$ counts from GWO_LN's side (13 functions, tie rule of Section 4.4, Holm within each $D$ with $m = 13$). <!-- L:R<rg>-D<D>-holm-wtl-rule-a-noquartic; L:R<rg>-tally-over-D-primary -->

| Regime $E \times N$ | D = 10 | 30 | 50 | 80 | 120 | 300 | 500 | tally over D |
|---|---|---|---|---|---|---|---|---|
| 5000 × 10 | 0/12/1 | 0/13/0 | 2/11/0 | 2/9/2 | 2/9/2 | 2/8/3 | 4/6/3 | 12/68/11 |
| 1000 × 50 | 0/12/1 | 0/13/0 | 2/10/1 | 2/9/2 | 1/10/2 | 3/6/4 | 2/6/5 | 10/66/15 |
| 500 × 100 | 1/11/1 | 1/12/0 | 1/11/1 | 1/10/2 | 1/8/4 | 2/6/5 | 1/2/10 | 8/60/23 |
| 100 × 500 | 0/12/1 | 5/6/2 | 7/3/3 | 9/2/2 | 8/2/3 | 6/0/7 | 6/0/7 | 41/25/25 |
| 50 × 1000 | 1/11/1 | 8/3/2 | 9/2/2 | 10/1/2 | 11/0/2 | 9/0/4 | 9/0/4 | 57/17/17 |
| 10 × 5000 | 5/7/1 | 10/3/0 | 11/2/0 | 10/3/0 | 11/2/0 | 11/2/0 | 11/1/1 | 69/20/2 |

The sign test on the labels falls below 0.05 in only nine cells: 10 × 5000 at every $D \ge 30$ ($p \le 0.0063$), 50 × 1000 at $D = 80$ ($p = 0.039$) and $D = 120$ ($p = 0.022$), and 500 × 100 at $D = 500$ ($p = 0.012$) <!-- L:R10x5000-D<D>-sign-test-noquartic; L:R50x1000-D80-sign-test-noquartic; L:R50x1000-D120-sign-test-noquartic; L:R500x100-D500-sign-test-noquartic -->. Everywhere else the nominal $p$ of this test is 0.05 or more.

In the three regimes with the longest runs and smallest populations (5000 × 10, 1000 × 50 and 500 × 100), most functions are tied at every dimension. No dimension has more than five wins or more than five losses, except 500 × 100 at $D = 500$. The 5000 × 10 regime is balanced overall. It leans toward GWO at $D = 10$ (0/12/1) and $D = 300$ (2/8/3), toward GWO_LN at $D = 50$ (2/11/0) and $D = 500$ (4/6/3), and is balanced at the other three dimensions. Every one of these leans rests on a margin of one or two functions, and the $D = 500$ lean does not survive the robustness checks of Section 5.4. 1000 × 50 is mostly tied (66 of 91 cells <!-- L:R1000x50-tally-over-D-primary -->). Its non-zero margins favor GWO at four dimensions, three of them by one function, and no sign-test $p$ in this regime is below 0.45 <!-- L:R1000x50-D<D>-sign-test-noquartic -->. 500 × 100 has more losses than wins from $D = 80$ upward. The largest count against GWO_LN in the study is its 1/2/10 at $D = 500$ <!-- L:R500x100-D500-holm-wtl-rule-a-noquartic -->, the only cell in these three regimes with a sign-test $p$ below 0.05.

In the intermediate regime, 100 × 500, the direction depends on the dimension. There is a single loss at $D = 10$ (0/12/1). From $D = 30$ to $D = 120$ the counts lean toward GWO_LN (5/6/2, 7/3/3, 9/2/2, 8/2/3), and at $D = 300$ and $D = 500$ they favor GWO by one function (6/0/7 in both) <!-- L:R100x500-D<D>-holm-wtl-rule-a-noquartic -->. At those two dimensions no function is tied. None of the seven sign tests in this regime is below 0.05 <!-- L:R100x500-D<D>-sign-test-noquartic -->.

The two regimes with the shortest runs and largest populations lean toward GWO_LN at every $D \ge 30$. In 50 × 1000 GWO_LN wins 8 to 11 of 13 functions at those dimensions, and $D = 10$ is balanced (1/11/1). In 10 × 5000 GWO_LN wins 10 or 11 of 13 at every $D \ge 30$ and loses at most one. Its $D = 10$ count is 5/7/1 <!-- L:R50x1000-D<D>-holm-wtl-rule-a-noquartic; L:R10x5000-D<D>-holm-wtl-rule-a-noquartic -->. Most of these wins are on origin-centered functions. In 10 × 5000 at $D \ge 30$ the ten origin-centered functions contribute 8/2/0 at five dimensions and 8/1/1 at $D = 500$, the two off-center functions are won at every dimension, and ShiftedAckley is won at four of the six <!-- L:R10x5000-D<D>-origin-centred-wtl-primary; L:R10x5000-D<D>-off-centre-wtl-primary; L:R10x5000-D<D>-ShiftedAckley-outcome-primary -->. Wins on origin-centered functions are weak evidence (Section 5.3).

These results carry two further conditions. First, in 10 × 5000 at every $D \ge 30$ and in 50 × 1000 at $D \ge 120$, neither algorithm reaches $10^{-8}$ on any function. The single exception is Csendes in 10 × 5000 at $D = 30$, where GWO_LN succeeds in 3.3% of runs <!-- L:R10x5000-D<D>-<f>-GWO_LN-success-rate; L:R10x5000-D<D>-<f>-GWO-success-rate; L:R50x1000-D<D>-<f>-GWO_LN-success-rate; L:R50x1000-D<D>-<f>-GWO-success-rate -->. The wins in these cells therefore compare two unconverged runs, and some sit at errors up to $10^{11}$. At $D = 500$ in 10 × 5000, GWO_LN ends ChungReynolds at a mean error of $6.68 \times 10^{10}$ against $1.38 \times 10^{11}$, and Rosenbrock at $3.09 \times 10^8$ against $5.84 \times 10^8$ <!-- L:R10x5000-D500-ChungReynolds-GWO_LN-mean-err-cec; L:R10x5000-D500-ChungReynolds-GWO-mean-err-cec; L:R10x5000-D500-Rosenbrock-GWO_LN-mean-err-cec; L:R10x5000-D500-Rosenbrock-GWO-mean-err-cec -->. Even at $D = 30$ the Sphere means are 59.4 and 216 <!-- L:R10x5000-D30-Sphere-GWO_LN-mean-err-cec; L:R10x5000-D30-Sphere-GWO-mean-err-cec -->, and in 50 × 1000 at $D = 120$ they are 10.6 and 127 <!-- L:R50x1000-D120-Sphere-GWO_LN-mean-err-cec; L:R50x1000-D120-Sphere-GWO-mean-err-cec -->. GWO_LN is less far from the optimum when the run stops. That is a statement about early progress, not about convergence. In 50 × 1000 at $D = 30$ to $80$, by contrast, GWO_LN converges on some functions where GWO does not. On ChungReynolds at $D = 30$ the success rates are 100% for GWO_LN and 0% for GWO, and on Csendes at $D = 80$ they are 100% and 73.3% <!-- L:R50x1000-D30-ChungReynolds-GWO_LN-success-rate; L:R50x1000-D30-ChungReynolds-GWO-success-rate; L:R50x1000-D80-Csendes-GWO_LN-success-rate; L:R50x1000-D80-Csendes-GWO-success-rate -->. Both functions are origin-centered. Second, 10 × 5000 spends about 10% more evaluations than 5000 × 10, and 50 × 1000 spends 51,000 against 50,010 <!-- L:X-nfe-budgets -->.

The 5000 × 10 regime is the opposite case. Both algorithms reach a mean error of 0 (below $10^{-8}$) on Ackley01, ChungReynolds, Csendes and Sphere at every dimension, and on XinSheYang01 at every $D \le 120$ <!-- L:R5000x10-D<D>-<f>-GWO_LN-mean-err-cec; L:R5000x10-D<D>-<f>-GWO-mean-err-cec -->. Ties at zero error on origin-centered functions say nothing about which algorithm searches better. Figure 2 shows the counts of Table 5 for all regimes, Figure 3 the outcome of every function, and Figure 4 the success rates.

![Primary $+/=/-$ counts by regime and dimension. Color gives wins minus losses from GWO_LN's side.](figures/fig_counts.png){width=100%}

![Primary outcome of each function by dimension, from GWO_LN's side. Horizontal lines separate origin-centered, off-center and shifted functions.](figures/fig_outcomes.png){width=88%}

![Success rate at $10^{-8}$ against dimension, averaged over the 13 counted functions. The average is descriptive.](figures/fig_success.png){width=100%}

### 5.2 Friedman mean ranks and the across-function Wilcoxon test

Table 6 gives GWO_LN's Friedman mean rank per dimension over the 13 functions. The ranks are computed from per-function mean errors floored at $10^{-8}$, and tied functions share rank 1.5. GWO's rank is 3 minus GWO_LN's. With two algorithms the mean rank is a linear transform of the per-function mean comparisons, $1 + (\text{losses} + \tfrac12\,\text{ties})/13$, and the Friedman test reduces to a sign test on those comparisons. This exact sign test on the 13 mean comparisons (ties dropped, unadjusted) <!-- L:R<rg>-D<D>-friedman-signtest-noquartic --> is below 0.05 in ten cells: in favor of GWO_LN in 10 × 5000 at every $D \ge 30$ ($p < 0.023$), in 50 × 1000 at $D = 50$ and $D = 120$ ($p = 0.039$ and $0.022$) and in 100 × 500 at $D = 80$ ($p = 0.039$), and in favor of GWO in 500 × 100 at $D = 500$ ($p = 0.022$). It differs from the sign test on the significance labels of Section 5.1 in significance in three cells and in strength in a fourth: 50 × 1000 at $D = 50$ (significant here only) and $D = 80$ (significant there only), 100 × 500 at $D = 80$ (here only), and 10 × 5000 at $D = 120$, where it is weaker ($p = 0.022$ against $0.001$) <!-- L:R10x5000-D120-sign-test-noquartic -->. We therefore treat the ranks as descriptive. In parentheses is the $p$-value of a Wilcoxon signed-rank test over the paired per-function means (Derrac et al., 2011). That test mixes error scales across functions (XinSheYang01 reaches $10^{210}$), so the ranks of the differences follow the scale of the largest errors. With at most 13 untied functions it also has little power. We use it as support for the counts, not as a headline.

**Table 6.** Friedman mean rank of GWO_LN per dimension (13 functions, lower is better), with the across-function Wilcoxon $p$ in parentheses. <!-- L:R<rg>-D<D>-friedman-floored-noquartic; L:R<rg>-D<D>-derrac-wilcoxon-noquartic -->

| Regime | D = 10 | 30 | 50 | 80 | 120 | 300 | 500 |
|---|---|---|---|---|---|---|---|
| 5000 × 10 | 1.615 (0.81) | 1.462 (0.58) | 1.308 (0.22) | 1.500 (0.74) | 1.577 (0.55) | 1.538 (0.91) | 1.462 (0.57) |
| 1000 × 50 | 1.385 (0.30) | 1.538 (1.00) | 1.346 (0.25) | 1.423 (0.64) | 1.538 (0.91) | 1.462 (0.82) | 1.577 (0.32) |
| 500 × 100 | 1.462 (1.00) | 1.538 (0.47) | 1.577 (0.25) | 1.346 (0.25) | 1.538 (1.00) | 1.615 (0.32) | 1.846 (0.040) |
| 100 × 500 | 1.692 (0.16) | 1.385 (1.00) | 1.385 (0.90) | 1.192 (0.23) | 1.346 (0.62) | 1.538 (0.54) | 1.538 (0.59) |
| 50 × 1000 | 1.654 (0.078) | 1.269 (0.62) | 1.192 (0.18) | 1.231 (0.15) | 1.154 (0.068) | 1.308 (0.27) | 1.308 (0.27) |
| 10 × 5000 | 1.346 (0.91) | 1.000 ($2.4 \times 10^{-4}$) | 1.000 ($2.4 \times 10^{-4}$) | 1.077 (0.005) | 1.154 (0.017) | 1.000 ($2.4 \times 10^{-4}$) | 1.077 (0.017) |

The across-function test falls below 0.05 at all six dimensions $D \ge 30$ of 10 × 5000, a regime that spends about 10% more evaluations than 5000 × 10 <!-- L:X-nfe-budgets -->. Where the rank is 1.000, GWO_LN has the lower mean on all 13 functions. The value $p = 2.4 \times 10^{-4}$ there is the smallest attainable with 13 functions, so the test coincides with a sign test and the mixing of scales does not matter. Elsewhere the test falls below 0.05 only in 500 × 100 at $D = 500$, where GWO_LN's rank is 1.846 and $p = 0.040$ <!-- L:R500x100-D500-friedman-floored-noquartic; L:R500x100-D500-derrac-wilcoxon-noquartic -->. This is one unadjusted value among 42, and its ranks are dominated by XinSheYang01, whose mean errors are of order $10^{167}$ and $10^{80}$ <!-- L:R500x100-D500-XinSheYang01-divergent -->. It adds nothing beyond the 1/2/10 count. In 50 × 1000 the ranks are low at $D \ge 30$ (1.154 to 1.308), but the test does not reach 0.05 at any dimension <!-- L:R50x1000-D<D>-derrac-wilcoxon-noquartic -->.

Ranks and counts can disagree: in 50 × 1000 at $D = 10$ the rank is 1.654, which favors GWO, while the count is balanced (1/11/1) <!-- L:R50x1000-D10-friedman-floored-noquartic -->. Ranks from means ignore significance and counts ignore the size of a difference, so we read no direction into such cells. 

### 5.3 Shifted, off-center and origin-centered functions

Section 4.1 gives priority to ShiftedAckley, the only function whose optimum lies away from the origin. Table 7 sets its outcomes beside those of Ackley01, which has the same function shape with the optimum at $\mathbf{0}$.

**Table 7.** Primary outcome on ShiftedAckley and on Ackley01 per dimension, from GWO_LN's side. <!-- L:X-shifted-summary; L:R<rg>-D<D>-ShiftedAckley-outcome-primary; L:R<rg>-D<D>-Ackley01-outcome-primary -->

| Regime | ShiftedAckley, D = 10 / 30 / 50 / 80 / 120 / 300 / 500 | Ackley01, D = 10 / 30 / 50 / 80 / 120 / 300 / 500 |
|---|---|---|
| 5000 × 10 | − = = = = − − | = = = = = = = |
| 1000 × 50 | − = = = = − − | = = = = = = − |
| 500 × 100 | − = = = = − − | = = = = = = − |
| 100 × 500 | − − − = − − − | = + + + + + + |
| 50 × 1000 | − − = = + + + | + + + + + + + |
| 10 × 5000 | − = + = + + + | + + + + + + + |

Over the 42 cells, ShiftedAckley is won in 7, tied in 17 and lost in 18 <!-- L:X-shifted-summary -->. It is lost at $D = 10$ in every regime. In 10 × 5000 the mean errors at $D = 10$ are 2.395 for GWO_LN and 0.640 for GWO, and in 1000 × 50 they are 0.158 and 0.0095 <!-- L:R10x5000-D10-ShiftedAckley-GWO_LN-mean-err-cec; L:R10x5000-D10-ShiftedAckley-GWO-mean-err-cec; L:R1000x50-D10-ShiftedAckley-GWO_LN-mean-err-cec; L:R1000x50-D10-ShiftedAckley-GWO-mean-err-cec -->. Neither algorithm reaches $10^{-8}$ in any run on this function <!-- L:R<rg>-D<D>-ShiftedAckley-<alg>-success-rate -->.

At $D = 300$ and $D = 500$ the outcome splits by regime: $N \le 500$ (that is, $E \ge 100$) against $N \ge 1000$ ($E \le 50$). It is $-$ in all eight cells of the first group and $+$ in all four cells of the second <!-- L:X-shifted-summary -->. $N$, $E$ and the budget vary together across regimes: 10 × 5000 spends about 10% more evaluations than 5000 × 10, and 50 × 1000 spends 51,000 against 50,010 <!-- L:X-nfe-budgets -->, so this pattern cannot be attributed to population size. In 100 × 500 ShiftedAckley is lost at six of seven dimensions, while the same regime wins Ackley01 at six. A win on the centered function together with a loss on its shifted copy is the pattern that the center-bias argument of Section 4.1 predicts.

The $+$ cells need the same caution as the 10 × 5000 counts. They occur only in 50 × 1000 ($D = 120$, $300$, $500$) and in 10 × 5000 ($D = 50$, $120$, $300$, $500$), and in all of them both algorithms are far from the optimum. In 50 × 1000 the mean errors are 12.18 against 12.79 at $D = 120$, 16.28 against 16.60 at $D = 300$ and 17.27 against 17.68 at $D = 500$. In 10 × 5000 at $D = 500$ they are 19.68 against 20.09 <!-- L:R50x1000-D120-ShiftedAckley-GWO_LN-mean-err-cec; L:R50x1000-D120-ShiftedAckley-GWO-mean-err-cec; L:R50x1000-D300-ShiftedAckley-GWO_LN-mean-err-cec; L:R50x1000-D300-ShiftedAckley-GWO-mean-err-cec; L:R50x1000-D500-ShiftedAckley-GWO_LN-mean-err-cec; L:R50x1000-D500-ShiftedAckley-GWO-mean-err-cec; L:R10x5000-D500-ShiftedAckley-GWO_LN-mean-err-cec; L:R10x5000-D500-ShiftedAckley-GWO-mean-err-cec -->. The differences are a few percent of the error, so these are less-bad outcomes. The 10 × 5000 cell at $D = 50$ (9.98 against 10.97) <!-- L:R10x5000-D50-ShiftedAckley-GWO_LN-mean-err-cec; L:R10x5000-D50-ShiftedAckley-GWO-mean-err-cec --> is not high-dimensional in any usual sense.

The pair also shows a bias that both algorithms share. In 5000 × 10 both reach a mean error of 0 on Ackley01 at every dimension up to 500 <!-- L:R5000x10-D<D>-Ackley01-GWO_LN-mean-err-cec; L:R5000x10-D<D>-Ackley01-GWO-mean-err-cec -->. On ShiftedAckley in the same regime, GWO_LN ends at 1.11 at $D = 10$ and 17.46 at $D = 500$, and GWO at 0.983 and 17.24 <!-- L:R5000x10-D10-ShiftedAckley-GWO_LN-mean-err-cec; L:R5000x10-D500-ShiftedAckley-GWO_LN-mean-err-cec; L:R5000x10-D10-ShiftedAckley-GWO-mean-err-cec; L:R5000x10-D500-ShiftedAckley-GWO-mean-err-cec -->. Moving the optimum from $\mathbf{0}$ to $10\cdot\mathbf{1}$, with the same function shape, bounds and budget, takes both algorithms from convergence in every run to convergence in none. Because the bounds are not shifted, the move also takes the optimum away from the center of the domain, and its distance from the origin grows as $10\sqrt{D}$ (Sections 4.1 and 4.5). The pair therefore shows a bias toward the origin or the domain center that we cannot separate further. Figure 5 shows the final mean errors of both functions in all regimes, and Figure 6 their mean convergence curves.

![Final mean error on Ackley01 (top) and ShiftedAckley (bottom) against dimension. Errors below $10^{-8}$ are drawn at $10^{-8}$.](figures/fig_ackley.png){width=100%}

![Mean best error against function evaluations at $D = 10$ and $D = 500$, floored at $10^{-8}$. Rows are regimes $E \times N$.](figures/fig_convergence.png){width=90%}

The off-center functions, Rosenbrock and DixonPrice, follow the regime pattern of the whole set. In the long-run regimes they are mostly tied, with occasional wins and losses at high $D$. The wins are on DixonPrice, at mean differences of about 0.01–0.02. In 5000 × 10 at $D = 500$ the medians point the other way, toward GWO. <!-- L:R5000x10-D500-rule-a-mean-vs-median-disagree --> In 100 × 500 both functions are won from $D = 30$ to $D = 120$ and lost at $D = 300$ and $D = 500$, and in 50 × 1000 and 10 × 5000 both are won at every $D \ge 30$ <!-- L:R<rg>-D<D>-off-centre-wtl-primary; L:R5000x10-D500-rule-a-mean-vs-median-disagree -->. Some wins rest on negligible differences (DixonPrice in 100 × 500 at $D = 30$: 0.667 against 0.668), and others compare unconverged runs (Rosenbrock in 50 × 1000 at $D = 120$: $1.10 \times 10^3$ against $6.11 \times 10^3$) <!-- L:R100x500-D30-DixonPrice-GWO_LN-mean-err-cec; L:R100x500-D30-DixonPrice-GWO-mean-err-cec; L:R50x1000-D120-Rosenbrock-GWO_LN-mean-err-cec; L:R50x1000-D120-Rosenbrock-GWO-mean-err-cec -->. Both optima lie near the origin relative to the domain width (Section 4.1), so these functions test center bias less sharply than ShiftedAckley.

The stored position error, $\lVert\mathbf{x}_{\text{best}} - \mathbf{x}^*\rVert/\sqrt{D}$ averaged over runs, adds one observation. In the three long-run regimes at $D \ge 30$ it lies between 0.94 and 1.00 on Rosenbrock for both algorithms, where a point at the origin would give 1. <!-- L:R<rg>-D<D>-Rosenbrock-<alg>-x-err-mean; X-xstar-rms-Rosenbrock-D30 --> On DixonPrice it lies between 0.50 and 0.52, where the origin would give between 0.50 and 0.54. <!-- L:R<rg>-D<D>-DixonPrice-<alg>-x-err-mean; X-xstar-rms-DixonPrice-D<D> --> ShiftedAckley, whose origin would give 10, depends on the dimension. At $D = 10$ the position error is at most 0.35 in every regime, so runs end near the optimum. At $D = 300$ and 500 it lies between 7.9 and 9.5 in the three long-run regimes, and between 10.1 and 13.0 in 10 × 5000, farther from the optimum than the origin is. <!-- L:R<rg>-D<D>-ShiftedAckley-<alg>-x-err-mean; X-xstar-rms-ShiftedAckley-D<D> --> For Rosenbrock, DixonPrice and the long-run high-dimensional ShiftedAckley cells, these distances are consistent with runs ending near the origin. They do not prove it, because a distance does not fix a position.

The ten origin-centered functions carry most of every count. They contribute 8/1/1 to the 10 × 5000 count at $D = 500$ and 1/2/7 to the 500 × 100 count at the same dimension <!-- L:R10x5000-D500-origin-centred-wtl-primary; L:R500x100-D500-origin-centred-wtl-primary -->. Under the center-bias argument we treat their wins and losses as weak evidence, and we do not count them as a property of either algorithm.

Quartic is reported apart from the counts. Its stored error is the lowest noisy value a run observed, so it is biased downward (Section 4.3). Its 14-function Holm outcome is $+$ at $D = 10$ in 5000 × 10 and 500 × 100, $-$ at most dimensions from 30 upward in the three middle regimes, and $+$ at $D \ge 50$ in 50 × 1000 and at $D \ge 30$ in 10 × 5000 <!-- L:R<rg>-D<D>-Quartic-outcome -->. We draw no conclusion from Quartic.

### 5.4 The pattern across regimes, and its robustness

Reading down each column of Table 5, the direction of the result depends more on the regime than on $D$. All comparisons in this subsection are between regimes with different budgets: 10 × 5000 spends about 10% more evaluations than 5000 × 10, and 50 × 1000 spends 51,000 against 50,010 <!-- L:X-nfe-budgets -->. At $D = 30$ the three long-run regimes are balanced or differ by a single function (0/13/0, 0/13/0, 1/12/0), while the three shortest-run regimes lean toward GWO_LN (5/6/2, 8/3/2, 10/3/0). Of these six cells, only the 10 × 5000 one has a sign-test $p$ below 0.05 <!-- L:R<rg>-D30-sign-test-noquartic -->. At $D = 300$ and $D = 500$ the four regimes with $N \le 500$ have more losses than wins, except 5000 × 10 at $D = 500$ (4/6/3), which is not robust (see below). The two regimes with $N \ge 1000$ have more wins.

The pattern is not monotone in $E$. In short, 5000 × 10 is balanced, 1000 × 50 and 500 × 100 lean toward GWO with margins that are mostly one function, 100 × 500 reverses with $D$, and 50 × 1000 and 10 × 5000 lean toward GWO_LN. Two qualifications apply. In 10 × 5000 at every $D \ge 30$, and in 50 × 1000 at $D \ge 120$, neither algorithm reaches $10^{-8}$ on any function (one exception: Csendes in 10 × 5000 at $D = 30$, 3.3%), and 10 × 5000 spends about 10% more evaluations than 5000 × 10 (50 × 1000 spends 51,000 against 50,010) <!-- L:X-nfe-budgets -->. Also, the shifted function at $D = 10$ is lost in every regime.

Dimension also matters within each regime: in 500 × 100 the losses rise with $D$, in 100 × 500 the direction reverses between $D = 120$ and $D = 300$, and in 10 × 5000 the lean toward GWO_LN holds at every $D \ge 30$. Because the direction changes with $D$ in several regimes, we do not pool over $D$.

Table 8 gives the sensitivity count: the Holm-adjusted Wilcoxon result alone over all 14 functions ($m = 14$), with neither the tie rule nor the exclusion of Quartic. Section 4.4 fixed the primary rule after the workbooks had been inspected, so we report both.

**Table 8.** Sensitivity count: Holm-only $+/=/-$ over 14 functions ($m = 14$), direction from the stored test outcome. Cells marked $^\dagger$ have a different verdict from Table 5. <!-- L:R<rg>-D<D>-holm-wtl; L:R<rg>-tally-over-D -->

| Regime | D = 10 | 30 | 50 | 80 | 120 | 300 | 500 | tally over D |
|---|---|---|---|---|---|---|---|---|
| 5000 × 10 | 1/12/1$^\dagger$ | 0/14/0 | 2/11/1 | 2/10/2 | 2/10/2 | 2/8/4 | 4/6/4$^\dagger$ | 13/71/14 |
| 1000 × 50 | 0/13/1 | 0/14/0 | 2/11/1 | 2/9/3$^\dagger$ | 1/10/3 | 3/5/6 | 2/4/8 | 10/66/22 |
| 500 × 100 | 2/11/1$^\dagger$ | 1/12/1$^\dagger$ | 2/10/2 | 2/9/3 | 2/7/5 | 2/5/7 | 1/2/11 | 12/56/30 |
| 100 × 500 | 0/13/1 | 7/4/3 | 8/3/3 | 9/3/2 | 9/1/4 | 6/0/8 | 6/0/8 | 45/24/29 |
| 50 × 1000 | 4/9/1$^\dagger$ | 8/4/2 | 11/1/2 | 11/1/2 | 12/0/2 | 10/0/4 | 10/0/4 | 66/15/17 |
| 10 × 5000 | 5/8/1 | 11/3/0 | 12/2/0 | 11/3/0 | 12/2/0 | 12/2/0 | 12/1/1 | 75/21/2 |

The two counts differ in verdict in the six cells marked in Table 8 <!-- L:R5000x10-D10-holm-wtl; L:R5000x10-D500-holm-wtl; L:R1000x50-D80-holm-wtl; L:R500x100-D10-holm-wtl; L:R500x100-D30-holm-wtl; L:R50x1000-D10-holm-wtl; and the matching -holm-wtl-rule-a-noquartic records -->. Each has a margin of at most one function in both counts, except 50 × 1000 at $D = 10$ (4/9/1 against 1/11/1). None is in 10 × 5000, and none reverses the direction of a regime.

Three further checks address choices made after inspection and the sub-tolerance differences that Wilcoxon tests on unfloored errors can declare significant. They are applied to the primary count in Table 9. The first, the rule-5 bound, sets to $=$ every primary label whose stored $p$ lies below the smallest $p$ attainable once errors below $10^{-8}$ are set to 0, given the success rates. The second drops rows with internally inconsistent statistics or such a floor violation, which leaves fewer than 13 functions in some cells. The third takes the direction of each significant cell from the median error instead of the mean, because the direction rule was also fixed after inspection. Fourteen primary $+/-$ labels rest on a $p$ below the attainable floor <!-- L:R<rg>-D<D>-primary-floor-violations -->. None of them is in 10 × 5000, and none is on ShiftedAckley, so the ShiftedAckley outcomes of Section 5.3 are unaffected.

**Table 9.** Tallies over the seven dimensions of the primary count and of its three robustness variants ($+/=/-$; tallies of per-dimension results, not pooled tests). <!-- L:R<rg>-tally-over-D-primary; L:R<rg>-tally-over-D-primary-rule5; L:R<rg>-tally-over-D-primary-nosuspect; L:R<rg>-tally-over-D-primary-median -->

| Regime | primary | rule-5 bound | no suspect rows | median direction |
|---|---|---|---|---|
| 5000 × 10 | 12/68/11 | 8/72/11 | 8/64/11 | 8/71/12 |
| 1000 × 50 | 10/66/15 | 10/67/14 | 10/61/14 | 9/67/15 |
| 500 × 100 | 8/60/23 | 7/65/19 | 7/54/19 | 7/63/21 |
| 100 × 500 | 41/25/25 | 41/26/24 | 41/21/24 | 39/27/25 |
| 50 × 1000 | 57/17/17 | 54/20/17 | 54/13/17 | 55/19/17 |
| 10 × 5000 | 69/20/2 | 69/20/2 | 69/20/2 | 69/20/2 |

Four cells change verdict under at least one variant <!-- L:R<rg>-D<D>-primary-rule5; L:R<rg>-D<D>-primary-nosuspect; L:R<rg>-D<D>-primary-median -->. 5000 × 10 at $D = 120$ goes from balanced (2/9/2) to a one-function lean toward GWO under all three, because its Alpine01 win rests on a floor-violating $p$. 5000 × 10 at $D = 500$ goes from 4/6/3 to balanced under the rule-5 bound (3/7/3) and without suspect rows (3/5/3), and to 2/7/4 under the median direction. 1000 × 50 at $D = 300$ goes from 3/6/4 to balanced under the rule-5 bound and without suspect rows. 50 × 1000 at $D = 10$ goes from balanced to a one-function lean toward GWO under the same two. No regime changes direction, with one exception. 5000 × 10 has a primary tally of 12 wins against 11 losses, and under every variant this becomes a small surplus of losses. We therefore describe 5000 × 10 as balanced. The 10 × 5000 counts are identical under all variants, because almost no run in that regime reaches $10^{-8}$.

The same checks on the 14-function sensitivity count give consistent results. The rule-5 bound changes the verdict of three cells of Table 8: 500 × 100 at $D = 30$ (to 1/13/0) and $D = 50$ (to 1/11/2), and 50 × 1000 at $D = 10$ (to 1/12/1) <!-- L:R500x100-D30-holm-wtl-rule5; L:R500x100-D50-holm-wtl-rule5; L:R50x1000-D10-holm-wtl-rule5 -->. In 100 × 500 at $D = 30$ the wins fall from 7 to 3 <!-- L:R100x500-D30-holm-wtl-rule5 -->. Dropping suspect rows removes all four sensitivity-count wins of 50 × 1000 at $D = 10$ (0/9/1) <!-- L:R50x1000-D10-holm-wtl-nosuspect -->. Three of those wins were on functions that both algorithms solved in every run <!-- L:R50x1000-D10-<f>-rule5-p-floor -->.

Table 10 changes the family of tests. The first column removes XinSheYang01 as well as Quartic ($m = 12$). The other two keep the 13 functions and correct once over all 428 tests that the tie rule does not already settle, across every regime and dimension.

**Table 10.** Tallies over the seven dimensions under other test families ($+/=/-$). <!-- L:R<rg>-tally-over-D-primary-noxsy; R<rg>-tally-over-D-primary-global-holm; R<rg>-tally-over-D-primary-global-bh; X-global-family-size -->

| Regime | 12 functions | global Holm | global Benjamini–Hochberg |
|---|---|---|---|
| 5000 × 10 | 12/62/10 | 9/72/10 | 15/63/13 |
| 1000 × 50 | 10/61/13 | 8/68/15 | 16/60/15 |
| 500 × 100 | 8/56/20 | 7/62/22 | 11/52/28 |
| 100 × 500 | 40/22/22 | 34/34/23 | 42/24/25 |
| 50 × 1000 | 53/16/15 | 55/21/15 | 57/16/18 |
| 10 × 5000 | 62/20/2 | 66/23/2 | 70/19/2 |

The broad pattern holds in all three. The tally of 5000 × 10 changes sign with the correction (9 against 10 under Holm, 15 against 13 under Benjamini–Hochberg), which agrees with calling it balanced. On ShiftedAckley the counts are 6 wins and 16 losses under global Holm, and 7 and 20 under Benjamini–Hochberg. <!-- L:X-shifted-global-holm; X-shifted-global-bh -->

### 5.5 Anomalies that limit interpretation

XinSheYang01, as implemented in the library we used, multiplies each term by a weight redrawn at every evaluation, and its error scale grows steeply with $D$. At least one algorithm fails to descend from the very large values of the initial population at $D = 500$ in 5000 × 10, at $D \ge 300$ in the four regimes from 1000 × 50 to 50 × 1000, and at $D \ge 80$ in 10 × 5000. In these cells the larger of the two mean errors ranges from $3.8 \times 10^{8}$ (10 × 5000, $D = 80$) to $2.75 \times 10^{210}$ (50 × 1000, $D = 500$), and it is dominated by a few runs <!-- L:R<rg>-D<D>-XinSheYang01-divergent -->. In the five longer-run regimes GWO_LN has the larger mean error in every such cell. In 10 × 5000 GWO does, for example $1.64 \times 10^{208}$ against $1.09 \times 10^{190}$ at $D = 500$ <!-- L:R10x5000-D500-XinSheYang01-divergent -->. A $+$ or $-$ in these cells says only which algorithm descended further. Under greedy replacement the best value cannot increase, so these errors are not divergence. The same holds for Zacharov at $D = 500$ in 10 × 5000, where GWO_LN's mean error is $3.62 \times 10^{15}$ against $5.88 \times 10^{6}$ <!-- L:R10x5000-D500-Zacharov-divergent -->. This is the single loss in that cell.

In 14 Wilcoxon rows the stored $Z$ statistic or effect size $r$ is impossible or inconsistent with the stored $p$, so we quote no $Z$ or $r$ anywhere <!-- L:R5000x10-D30-Alpine01-effect-r; L:R5000x10-D50-Zacharov-effect-r; L:R5000x10-D120-Alpine01-effect-r; L:R5000x10-D300-Griewank-effect-r; L:R1000x50-D120-XinSheYang01-effect-r; L:R1000x50-D300-Griewank-effect-r; L:R1000x50-D500-Griewank-effect-r; L:R500x100-D50-XinSheYang01-effect-r; L:R500x100-D80-XinSheYang01-effect-r; L:R500x100-D120-Griewank-effect-r; L:R500x100-D120-XinSheYang01-effect-r; L:R100x500-D30-XinSheYang01-effect-r; L:R100x500-D50-XinSheYang01-effect-r; L:R50x1000-D10-XinSheYang01-effect-r -->. Another group of rows, in every regime except 10 × 5000, has a stored $p$ below the smallest value attainable once sub-tolerance errors are set to 0 <!-- L:R<rg>-D<D>-<f>-rule5-p-floor -->. Section 5.4 shows how far the counts move without them.

Only aggregates over the 30 runs were stored. The Vargha–Delaney $A_{12}$ effect size, boxplots of final error and any re-run of the per-function tests are therefore unavailable <!-- L:X-not-computable -->. Convergence curves exist only as means over runs at sampled iterations.

<!--
NEEDS markers in this file:

Assumptions:
- Primary = -holm-wtl-rule-a-noquartic (m = 13); -holm-wtl (m = 14) = sensitivity (Table 8). The six verdict changes are from ledger_summary "Cells whose verdict differs from -holm-wtl", PRIMARY lines.
- Sign test on means (k = 2 Friedman reduction): -friedman-signtest-noquartic (13 means floored at 1e-8, ties dropped, unadjusted). Values: 10x5000 D30-D500 max 0.0225; 50x1000 D50 0.0386, D120 0.0225; 100x500 D80 0.0386; 500x100 D500 0.0225 (GWO).
- Sign test on labels: -sign-test-noquartic (exact two-sided binomial on the primary +/- counts, ties dropped, unadjusted). Values quoted: 10x5000 D30-D500 max 0.0063; 50x1000 D80 0.0386, D120 0.0225; 500x100 D500 0.0117; 1000x50 minimum 0.4531; 100x500 minimum 0.0654.
- "Lean" statements are read off Table 5 (sign of #+ minus #-); they are labels, and the sign test is the only test of a margin quoted.
- Tally over D is quoted as a tally of per-D results (ledger note: "not a pooled test").
- Table 6 p-values rounded to 2 significant figures (2.4e-4 = 2.441e-4; 0.005 = 0.004639; 0.017 = 0.01709).
- Robustness of the primary count from -primary-rule5, -primary-nosuspect, -primary-median, -primary-floor-violations and the tally-over-D-primary-* records (ledger_summary 'Robustness of the primary count'). -primary-rule5 sets floor-violating labels to '=' without re-running Holm.
- 50x1000 non-convergence at D >= 120 and GWO_LN-only convergence at D30-80: success-rate records checked for all functions.
- Primary Ackley01 outcomes differ from the 14-function ones at 1000x50 D300, 500x100 D80 and D120; Table 7 uses the primary values.
- Off-center wins in long-run regimes (DixonPrice 5000x10 D500, 1000x50 D300) and their "0.01-0.02 mean difference, equal medians" description follow the stats review (S8); the 5000x10 D500 values are in -rule-a-mean-vs-median-disagree and -DixonPrice-mean-err-cec.
- American spelling in prose; ledger ids keep their original spelling (origin-centred, off-centre).
- Figures referenced: fig02_dimensional_5000_10, fig03_cross_regime_dim_heatmap, fig04_5000_10_function_dim_matrix, fig06_shifted_vs_centered_ackley (drawn from the m = 14 Holm outcomes, Spanish labels). Not referenced: fig05_dim_regime_heatmap, fig02_regime_friedman_wtl, fig05_success_rate_profiles, fig07, fig08, fig12, fig14-16.
- Table numbering "Table 5.x" avoids clashes with the tables in Sections 03/04.
- No Z, r, pooled Friedman or pooled Holm values are quoted.
-->
