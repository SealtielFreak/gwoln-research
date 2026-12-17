## 6. Discussion

This section separates what the data show from what we think might explain them, lists what the design cannot separate, and states what cannot be concluded. The results are in Section 5. Nothing here is tested unless it says so.

### 6.1 What the results say, briefly

At the confirmatory profile 5000 × 10, GWO_LN is significantly worse than GWO in 49 cells and better in 2, summed over the origin, off-origin, shifted, CEC2014 and solvable engineering groups and over dimensions (a summary over groups and $D$): by group, origin 0/102/10 <!-- L:wtl-sum:LN-GWO:origin:5000x10 -->, off-origin 0/46/8 <!-- L:wtl-sum:LN-GWO:off-origin:5000x10 -->, shifted 0/60/6 <!-- L:wtl-sum:LN-GWO:shifted:5000x10 -->, CEC2014 2/129/19 <!-- L:wtl-sum:LN-GWO:cec:5000x10 --> and solvable engineering 0/9/6 <!-- L:wtl-sum:LN-GWO:eng-solvable:5000x10 -->. Only the exploratory profiles with few epochs and a large population show gains, and they are labelled exploratory: GWO_LN's wins there are mainly on origin-centred functions at $D \ge 20$, with fewer on off-origin functions (Tables 13 and 15). When the same functions are shifted, the wins on the matched set largely do not carry over in the profiles with the fewest epochs (Tables 8 and 9; exception: $D = 120$ at 25 × 2000). The engineering problems give no win in any profile. ILSMGWO is better than both on shifted, off-origin and CEC2014 functions in most profiles, including 5000 × 10 (shifted 38/8/20 <!-- L:wtl-sum:ILS-GWO:shifted:5000x10 --> and 41/10/15 <!-- L:wtl-sum:ILS-LN:shifted:5000x10 -->, off-origin 24/17/13 <!-- L:wtl-sum:ILS-GWO:off-origin:5000x10 --> and 27/15/12 <!-- L:wtl-sum:ILS-LN:off-origin:5000x10 -->, CEC2014 46/74/30 <!-- L:wtl-sum:ILS-GWO:cec:5000x10 --> and 56/74/20 <!-- L:wtl-sum:ILS-LN:cec:5000x10 -->, summaries over dimensions against GWO and against LN), and worse on origin-centred and noisy functions. The next paragraphs ask how far these observations can be explained and how far they can be trusted.

### 6.2 A possible mechanism, not tested

The pattern in Section 5.1 raises one question: does the combination of the schedule of GWO_LN with $\mathbf{C} = a\,\mathbf{r}_2$ bias the search toward the origin, which here is also the centre of the box and the mean of the initial population? Section 3 gives the algebra behind the question. As $a \to 0$ the distance in the update tends to $|\mathbf{X}|$ (equation (11)), so late steps scale with the position measured from the origin and not with the distance from the leader. For a population near an optimum at the origin the steps shrink with the distance to the optimum. For a population near a shifted optimum they do not. GWO has the same dependence at about half the expected magnitude.

The gains of LN are in the profiles with the fewest epochs, 10 × 5000 and 25 × 2000, which have $T = 9$ and $T = 24$ updates. In these profiles the largest value of $a$ in GWO_LN is 1.564 and 1.840 (Table 2), so the "long phase with $a$ near 2" is not reached in the first of them. The schedule changes how many updates are spent at large steps compared with GWO, and that is a timing difference that does not depend on where the optimum is.

The evidence bears on both routes, and neither is settled. Against a purely location-free timing effect stands the matched comparison: the same functions, run with the same schedule, show wins when the optimum is at the origin and largely none when it is shifted (Table 8). Against a pure origin-bias account stand two observations: LN also wins on off-origin functions in the profiles with few epochs (16/28/10 <!-- L:wtl-sum:LN-GWO:off-origin:10x5000 --> at 10 × 5000, summed over dimensions), whose optima are away from the origin although not shifted, and it wins on the shifted suite at $D = 120$ and 25 × 2000 (5/5/1 <!-- L:wtl:LN-GWO:shifted:120D:25x2000 -->). An account in which timing effects depend on where the optimum is would fit all four observations, and so would several others.

We do not claim that any of these is the mechanism. No experiment here isolates it. The schedule and the coupling of $\mathbf{C}$ were changed together and no ablation was run, so the data cannot say whether the schedule, the coupling or their product produces the pattern. Three experiments would separate the routes: a factorial ablation of the schedule and the coupling, a version of the shifted suite in which the bounds are moved with the optimum so that the origin, the centre of the box and the mean of the initial population no longer coincide, and rotated functions. None was run (Section 4.7).

### 6.3 Confounds

*Origin, centre and initial population coincide.* The bounds were not moved when the functions were shifted, so shifting separates dependence on the origin from translation only in part (Section 4.6). An algorithm that contracts toward the centre of the box or toward the mean of its initial population is helped on an origin-centred function and not on a shifted one, and the two cannot be told apart here (Kůdela, 2022; Kononova et al., 2015).

*Two changes at once.* GWO_LN changes the timing of $a$ and the scaling of $\mathbf{C}$ jointly, so no effect in Section 5 is attributed to one of them (Section 3.4).

*The confirmatory profile.* The profile 5000 × 10 was declared before the run, but it was chosen on earlier, superseded data (Section 4.6), so it is not independent of previous looks. Nine of the ten profiles are exploratory, the Holm correction is not applied across profiles, and the contrast between shifted and unshifted functions, which is the evidence for H2, and the profile dependence behind H3 rest on exploratory profiles only. At the confirmatory profile there is no gain on the unshifted side to lose (0/45/3 <!-- L:matched:LN-GWO:unshifted:all:5000x10 --> unshifted and 0/47/1 <!-- L:matched:LN-GWO:shifted:all:5000x10 --> shifted, a summary over dimensions).

*One comparator with its own memory.* ILSMGWO differs from GWO in the schedule, the scaling of the step, the scaling of $\mathbf{C}$ and an adaptive memory, so its results say that this combination does better on some groups, not which part is responsible (Section 4.6). Its update is translation-equivariant, yet it loses on origin-centred functions at $D \ge 50$ in every profile (Table 12 and the ledger ids `wtl:ILS-GWO:origin:<D>:<profile>`). That is consistent with Section 3.4, equation (11), if GWO and GWO_LN gain on origin-centred functions from an origin dependence that ILSMGWO lacks, but this was not tested.

*The matched set is small.* Eight functions, one fixed shift per function and dimension, and the unshifted side holds DixonPrice from the off-origin group. Sphere, Rastrigin and Rosenbrock exist only shifted. The matched comparison is descriptive and was not tested for interaction (Section 4.5).

*Noisy functions.* A greedy run keeps the lowest noisy value it has seen, so the stored error is not $f - f^*$. LN's wins and ILS's losses on this group (Table 16) are not evidence about search quality.

*Degenerate cells.* Mishra07 at $D \ge 30$ is excluded from counts by an a priori rule (Section 4.1.1). It does not change the main reading.

### 6.4 Ties are often ceiling ties

A tie in Section 5 is a test result and not a statement of equality. In many cells both algorithms reach $f^*$ in all runs, and the pair is a tie because there is nothing to separate, as for Ackley01 at $D = 30$ and 5000 × 10, where LN and GWO have success rates of 100.0% <!-- L:succ:LNGWO:Opfunu_Ackley01_30D:5000x10 --> and 100.0% <!-- L:succ:GWO:Opfunu_Ackley01_30D:5000x10 -->. In the LN-GWO comparison at 5000 × 10, 68 of 102 ties <!-- L:ceiling:LN-GWO:origin:5000x10 --> are ceiling ties in the origin group (both algorithms at 100% success in all 15 runs). The other groups have almost none: 0 of 60 ties <!-- L:ceiling:LN-GWO:shifted:5000x10 --> in the shifted suite, 0 of 129 ties <!-- L:ceiling:LN-GWO:cec:5000x10 --> in CEC2014 and 2 of 46 ties <!-- L:ceiling:LN-GWO:off-origin:5000x10 --> off-origin. Over all profiles the count is 495 of 3362 ties <!-- L:ceiling:LN-GWO:all -->. The ties in the shifted and CEC2014 suites are therefore not ceiling ties: they are cells where a difference may exist and the test cannot resolve it with 15 runs. This matters when a "0 wins" reads as "no gain": on origin-centred functions there was often no room for a gain at this budget, and elsewhere there was room.

### 6.5 Power

With 15 runs the exact two-sided Wilcoxon test has a smallest possible $p$ of about $6.1\times10^{-5}$ ($2^{-14}$), reached only when all 15 differences have the same sign. A difference must be consistent in sign over most runs to survive the Holm correction in a block of 20 to 40 problems. The exact two-sided sign test used for engineering pairs with an infeasible run needs at least 12 wins out of 15 to reach $p < 0.05$ without any correction. At the first step of the Holm procedure in an engineering block with 20 problems the threshold is 0.0025, and the test then needs 14 of 15 seeds, assuming no tied seeds. Small, real differences in the objective, such as those on the engineering problems of Table 19, can be found only if they are very consistent, and the opposite holds for many of the "ties" of Section 5. The A12 values in the text are medians per group and say little about single cells.

### 6.6 Engineering

LN's losses on the solvable engineering problems are small in relative objective (about 0.4% for WBDP, 1.679 <!-- L:err:LNGWO:Enoppy_WBDP_4D:5000x10 --> against 1.672 <!-- L:err:GWO:Enoppy_WBDP_4D:5000x10 --> in median penalized value at 5000 × 10) but consistent across seeds (median $\hat{A}_{12}$ 0.24 <!-- L:a12:LN-GWO:eng-solvable:fixed:5000x10 -->). Mean feasibility rates at 5000 × 10 are equal for LN and GWO, but per problem they differ, for example ODIRSP at 93.3% <!-- L:succ:LNGWO:Enoppy_ODIRSP_14D:5000x10 --> for LN against 80.0% <!-- L:succ:GWO:Enoppy_ODIRSP_14D:5000x10 --> for GWO and OOAUP at 20.0% <!-- L:succ:LNGWO:Enoppy_OOAUP_7D:5000x10 --> against 46.7% <!-- L:succ:GWO:Enoppy_OOAUP_7D:5000x10 -->, in opposite directions. The penalty weight is large, the only constraint handling is the static penalty, and the search and analysis tolerances for equality constraints differ (Section 4.6). The best known values are not reported, so no result says how far any run is from the optimum. The five never-feasible problems are compared only by violation, and the split into 15 and 5 was made after the results (Section 4.1.4). H4 holds in the sense that LN differs from GWO, against LN.

### 6.7 Limitations

- No state-of-the-art comparator was run: not L-SHADE, jSO, NL-SHADE-RSP or CMA-ES (Section 4.7). Whether any GWO-family method is competitive with them under the same budget is not tested.
- No ablation was run, so the contribution of the schedule and of the coupling cannot be separated.
- The stated $f^*$ of the unverified group is not confirmed by the library for those functions, and 9 cells of the math grid have no result [[NEEDS-CHECK: why those cells are absent]].
- The budget is 50,000 evaluations at every dimension, which is smaller than the CEC2014 allowance, so nothing here compares with published CEC2014 numbers.
- None of the algorithms is rotation-invariant, and only CEC2014 contains rotated functions.
- There is one fixed shift per function and dimension, and the bounds are not moved.
- There are 15 runs per cell, and the profile 5000 × 10 was chosen on earlier data.

### 6.8 What cannot be concluded

These results do not show that GWO_LN improves GWO in general. They show that, under this design, GWO_LN is significantly worse than GWO in many more cells than it is better at the confirmatory profile (49 against 2, a summary over groups and dimensions), that its wins appear in exploratory profiles with few epochs and a large population, mainly on origin-centred functions, and that these wins largely do not carry over to the shifted versions of the same functions (exception: $D = 120$ at 25 × 2000). A reader who works with a budget close to 5000 × 10, with optima away from the origin or with constrained problems has no evidence here for choosing GWO_LN over GWO, and for engineering problems the evidence points against it. The mechanism of Section 6.2 stays a hypothesis.

<!--
- Open: the reason for the nine absent cells (marker in 6.7).
- Derived constants, not in the ledger: 49 and 2 (sums of the five group ids at 5000x10); 1.564 and 1.840 (max a at T = 9 and 24, Table 2 of Section 3); about 0.4% (WBDP 1.679 vs 1.672); 2^-14 = 6.1e-5 (all 15 signs equal), 12 of 15 (exact two-sided sign test, p = 0.035; 11 of 15 gives 0.118), 14 of 15 for threshold 0.05/20 = 0.0025 (14: p = 0.00098; 13: p = 0.0074), 20 problems, "20 to 40 problems" (block sizes 11 to 38 plus CEC 30; read from Table 3 counts).
- The mechanism is the algebra of Section 3.4, equation (11); no experiment tests it.
-->
