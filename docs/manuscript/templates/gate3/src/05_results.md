## 5. Results: ILSMGWO vs GWO

This section compares ILSMGWO with GWO (with greedy replacement) at an equal budget of 50000 <!-- L:count:nfe --> evaluations, one suite and one dimension at a time, and answers RQ1 and RQ2. Tests, W/T/L convention and effect size are defined in Section 4.5, and counts are from ILSMGWO's side. The comparison has 4430 <!-- L:count:tests:main --> tests: 66 <!-- L:count:problems:shifted --> shifted problems, 150 <!-- L:count:problems:cec --> CEC2014 problems, 207 <!-- L:count:problems:math --> unshifted function–dimension cells and 20 <!-- L:count:problems:eng --> engineering problems, each at ten profiles. The analyses are exploratory (Section 4.6), so an isolated cell is weak evidence. The tables carry no bold; Appendix A has the per-problem results with significant winners in bold.

### 5.1 Shifted functions

The shifted suite comes first because it removes the optimum from the origin. Tables 9 and 10 give the W/T/L counts per dimension at all ten profiles, split by profile only for width.

**Table 9.** Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.

@@shifted_a@@

**Table 10.** Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.

@@shifted_b@@

ILSMGWO wins more functions than it loses in most dimension–profile cells, and at 10 and 20 dimensions at every profile. The losses sit at high dimension with few epochs. At 10 × 5000 the counts are 1/2/8 <!-- L:wtl:main:shifted:50D:10x5000 --> at $D = 50$, 2/1/8 <!-- L:wtl:main:shifted:80D:10x5000 --> at $D = 80$ and 1/1/9 <!-- L:wtl:main:shifted:120D:10x5000 --> at $D = 120$, and the sum over dimensions is 19/20/27 <!-- L:wtl-sum:main:shifted:10x5000 -->. At 25 × 2000 the same pattern appears at $D = 80$ and $D = 120$ (0/6/5 <!-- L:wtl:main:shifted:80D:25x2000 --> and 0/2/9 <!-- L:wtl:main:shifted:120D:25x2000 -->), and at 50 × 1000 only at $D = 120$. From 100 × 500 onward ILSMGWO has more wins than losses at every dimension. At the long-epoch end it again loses four functions at each of $D = 50$, 80 and 120 at 5000 × 10 (7/0/4 <!-- L:wtl:main:shifted:50D:5000x10 -->); Tables A1–A60 show which. Over all dimensions and profiles the summary is 431/90/139 <!-- L:wtl-sum:main:shifted:all -->, with a mean $\hat{A}_{12}$ of 0.712 <!-- L:a12-mean:main:shifted:all -->.

Ties are rare on the shifted suite: only 1 of 90 <!-- L:ceiling:main:shifted:all --> tied cells has both arms at $f^*$ in every run, so nearly all shifted ties are inconclusive rather than saturated.

### 5.2 CEC2014

Tables 11 and 12 follow the layout of Section 5.1 for the 30 CEC2014 functions at each of five dimensions.

**Table 11.** CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.

@@cec_a@@

**Table 12.** CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.

@@cec_b@@

As on the shifted suite, ILSMGWO has more wins than losses in most cells, and the exceptions are at the highest dimension with few epochs: at $D = 100$ the counts are 2/14/14 <!-- L:wtl:main:cec:100D:10x5000 --> at 10 × 5000 and 5/14/11 <!-- L:wtl:main:cec:100D:25x2000 --> at 25 × 2000, and at $D = 50$ and 10 × 5000 it is 7/14/9 <!-- L:wtl:main:cec:50D:10x5000 -->. At 5000 × 10 wins and losses are equal at $D = 10$ (8/14/8 <!-- L:wtl:main:cec:10D:5000x10 -->), and the margin narrows at $D = 20$ and $D = 30$ (14/7/9 <!-- L:wtl:main:cec:20D:5000x10 --> and 14/8/8 <!-- L:wtl:main:cec:30D:5000x10 -->). The sum over all dimensions and profiles is 676/532/292 <!-- L:wtl-sum:main:cec:all --> (mean $\hat{A}_{12}$ 0.611 <!-- L:a12-mean:main:cec:all -->). CEC2014 has many ties, and none has both arms at $f^*$ in every run (0 of 532 <!-- L:ceiling:main:cec:all -->), so all are inconclusive. The per-function results are in Tables A61–A110.

### 5.3 Unshifted math functions, by location of the optimum

The unshifted math suite is split by where the optimum lies (Section 4.1.3): at the origin, off the origin with a verified optimum, or with a declared $f^*$ that could not be confirmed. Tables 13 to 15 give each group at four profiles. Over all dimensions and profiles the group sums are 87/443/590 <!-- L:wtl-sum:main:origin:all --> for the origin group, 304/97/139 <!-- L:wtl-sum:main:off-origin:all --> off the origin and 183/186/41 <!-- L:wtl-sum:main:unverified:all --> for unverified optima, and 574/726/770 <!-- L:wtl-sum:main:math-all:all --> for the whole suite.

**Table 13.** Unshifted math, origin-centered group, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

@@grp_origin@@

**Table 14.** Unshifted math, off-origin group (verified optimum), ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

@@grp_off@@

**Table 15.** Unshifted math, group with an unconfirmed declared $f^*$, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

@@grp_unver@@

The losses sit in the origin group. At 100 × 500 and $D = 50$ the origin group has 2/3/14 <!-- L:wtl:main:origin:50D:100x500 -->, the off-origin group 6/1/2 <!-- L:wtl:main:off-origin:50D:100x500 --> and the unverified group 2/4/1 <!-- L:wtl:main:unverified:50D:100x500 -->. ILSMGWO has more wins than losses in most off-origin and unverified cells, and fewer in almost all origin cells. The mean $\hat{A}_{12}$ is 0.284 <!-- L:a12-mean:main:origin:all --> for the origin group and 0.674 <!-- L:a12-mean:main:off-origin:all --> off the origin (descriptive).

Exact-hit rates, the mean percentage of runs within $10^{-8}$ of $f^*$ over the cells of a group, show the same split (Table 16). Over all dimensions and profiles GWO reaches the origin optimum in 51.547 % <!-- L:hit:GWO:origin:all --> of the runs and ILSMGWO in 34.431 % <!-- L:hit:ILSMGWO:origin:all -->, and off the origin the order reverses (GWO 3.790 % <!-- L:hit:GWO:off-origin:all -->, ILSMGWO 28.062 % <!-- L:hit:ILSMGWO:off-origin:all -->). At 10 × 5000 the two are close on the origin group (10.943 % <!-- L:hit:GWO:origin:10x5000 --> and 11.478 % <!-- L:hit:ILSMGWO:origin:10x5000 -->), and GWO's advantage grows with the number of epochs.

**Table 16.** Exact-hit rate (mean percentage of runs within $10^{-8}$ of $f^*$) on the unshifted math cells with a verified optimum, by group and profile. The unverified group is not included, because its declared $f^*$ could not be confirmed.

@@hit@@

Many origin ties are saturated: of the origin ties over all profiles, 228 of 443 <!-- L:ceiling:main:origin:all --> have both arms at $f^*$ in every run, against 18 of 97 <!-- L:ceiling:main:off-origin:all --> off the origin and 0 of 186 <!-- L:ceiling:main:unverified:all --> for unverified optima. A difference in W/T/L between the origin group and the others is therefore partly a difference in how often both algorithms solve the problem.

*Does the result depend on where the optimum lies (RQ2)?* On shifted functions, CEC2014 and the off-origin and unverified math groups ILSMGWO wins more than it loses, and on the origin group it loses. The residual-step account of GWO's origin advantage is derived in Section 3.4 and discussed in Section 7.3. The invariant contrast, which makes only the distance-term change under GWO's linear schedule and $f = 0.5$, is a first check on it. Summed over profiles it loses on the off-origin group (150/115/275 <!-- L:wtl-sum:invariant:off-origin:all -->), but the sum hides the profile. From 200 × 250 to 1000 × 50 it is level or ahead there (25/8/21 <!-- L:wtl-sum:invariant:off-origin:200x250 --> at 200 × 250, 25/10/19 <!-- L:wtl-sum:invariant:off-origin:500x100 --> at 500 × 100 and 23/8/23 <!-- L:wtl-sum:invariant:off-origin:1000x50 --> at 1000 × 50), and its losses come from the short profiles (0/21/33 <!-- L:wtl-sum:invariant:off-origin:10x5000 --> at 10 × 5000) and from 5000 × 10 (0/0/54 <!-- L:wtl-sum:invariant:off-origin:5000x10 -->). The distance-term change therefore accounts for part of the off-origin result at mid profiles, and the full algorithm's wins at the other profiles need components that this contrast lacks. No arm combines GWO's move with the log schedule, so the schedule and the move cannot be separated here. Section 6 examines the components.

### 5.4 Engineering problems

The engineering suite has 20 <!-- L:count:problems:eng --> distinct problems, each at its own dimension (Section 4.1.4). Feasibility comes first in the ranking rule of these tests (Section 4.5); it is an analysis rule, and the search minimizes the library's penalized objective.

Five <!-- S:count:eng-never-tested --> of the 20 tested problems, BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP, had no feasible run for either algorithm at any profile <!-- S:eng-never:tested -->. These are not ties: when neither arm is feasible, the two are ranked by constraint violation and the paired ranks are tested, so a never-feasible problem can be a win or a loss. The other 15 problems had a feasible run at some profile, although at an individual profile some of them also lack one (HPP at 10 × 5000 <!-- S:eng-never:10x5000 -->). Table 17 therefore splits the counts into the 15 problems with a feasible run and the 5 never-feasible problems. PDP, PFSP and TRP were not run, because earlier runs found no feasible point on them, and the duplicate RobotGripperProblem is excluded from all tests <!-- S:eng-duplicate -->.

**Table 17.** Engineering problems, ILSMGWO vs GWO: W/T/L per profile over all 20 problems, over the 15 problems with a feasible run at some profile (ranked feasibility first) and over the 5 never-feasible problems (decided by violation rank), and the mean feasibility rate over the 20 problems. W/T/L sums are summaries, not tests; the feasibility rates are descriptive.

@@eng@@

The result depends on the profile, and a level over profiles has no meaning without it. On the 15 problems with a feasible run ILSMGWO leads at 10 × 5000 (6/7/2 <!-- L:wtl-sum:main:eng-feasible:10x5000 -->) and 25 × 2000 (5/8/2 <!-- L:wtl-sum:main:eng-feasible:25x2000 -->), the two are level at 250 × 200 (5/5/5 <!-- L:wtl-sum:main:eng-feasible:250x200 -->), and at 5000 × 10 ILSMGWO trails (1/4/10 <!-- L:wtl-sum:main:eng-feasible:5000x10 -->). On the five never-feasible problems the counts are 3/0/2 <!-- L:wtl-sum:main:eng-never:10x5000 --> at 10 × 5000 and 2/1/2 <!-- L:wtl-sum:main:eng-never:5000x10 --> at 5000 × 10, and 28/10/12 <!-- L:wtl-sum:main:eng-never:all --> over all profiles; they say which arm ends with the smaller violation, not which finds a good feasible solution. Over all 20 problems and profiles the sum is 70/67/63 <!-- L:wtl-sum:main:eng:all --> (mean $\hat{A}_{12}$ 0.541 <!-- L:a12-mean:main:eng:all -->). The mean feasibility rates are close at every profile (57.2 <!-- L:feas-mean:ILSMGWO:10x5000 --> % against 57.5 <!-- L:feas-mean:GWO:10x5000 --> % at 10 × 5000, and 56.3 <!-- L:feas-mean:ILSMGWO:5000x10 --> % against 57.0 <!-- L:feas-mean:GWO:5000x10 --> % at 5000 × 10) and do not separate the arms. With 20 tests per profile each count is a single problem.

### 5.5 Convergence and the overview heatmap

Figure 3 shows the median error against evaluations for four problems at $D = 30$, at two profiles. The panels come from a fixed list (Section 4.4); they illustrate and do not sample, and the tables carry the claims.

![Figure 3. Median over 30 runs of the error $f - f^*$ against evaluations (logarithmic scale) for ILSMGWO (solid) and GWO (dashed) on shifted Ackley01, shifted Rastrigin, CEC2014 F1 and CEC2014 F10, all at $D = 30$. Upper row: 100 × 500. Lower row: 1000 × 50. The four panels are illustrative, not representative.](../figures/fig_convergence_ilsm.png){width=100%}

At 100 × 500, ILSMGWO descends earlier than GWO on the three panels other than CEC2014 F10 and ends lower on CEC2014 F1; on shifted Ackley01 and Rastrigin GWO closes most of the gap in the last fifth of the budget, and on F10 GWO ends below ILSMGWO. At 1000 × 50, ILSMGWO descends well ahead on all four problems. On shifted Ackley01, shifted Rastrigin and F10 its curve then flattens and GWO's median falls below it near the end, while on F1 ILSMGWO stays below throughout. The plateau is consistent with a loss of progress late in the run at small populations (Section 6.3), but the figure does not test that reading.

Figure 4 summarizes the W/T/L tables of Sections 5.1 to 5.4, with each cell colored by $(W - L)/(W + T + L)$.

![Figure 4. Overview of the main contrast: W/T/L per dimension (rows) and profile (columns) for the four suites. Color is $(W-L)/(W+T+L)$: blue where ILSMGWO is better, orange where GWO is better. Engineering has one row, since each problem has its own dimension.](../figures/fig_wtl_heatmap.png){width=100%}

On the shifted panel the blue is darkest at low dimension and mid profiles, and the orange cells sit at high dimension and few epochs. The CEC2014 panel is mostly light blue, with orange cells in the 100-dimension row at the shortest profiles. The unshifted math panel is light blue at low dimension and turns orange from 50 dimensions on. The engineering panel has blue columns at short-epoch profiles and orange ones at the long-epoch end. No single profile favors ILSMGWO on every suite.

### 5.6 Runtime

Mean seconds per run are descriptive and not tested. The two algorithms take similar times at most profiles, and ILSMGWO is slower at the long-epoch end of the grid. Section 3.7 gives representative values and the cost per epoch, and the means for every suite and profile are in the claims ledger that accompanies the paper. We did not profile the code, so the cause of the difference is not established.

### 5.7 Where to find the full results

Appendix A gives the per-problem results of the main contrast, one table per suite, dimension and profile: Tables A1–A60 for the shifted suite, A61–A110 for CEC2014, A111–A170 for the unshifted math suite and A171–A180 for engineering. The tables of the first three suites list best, median, mean and standard deviation of the error, the Holm-adjusted $p$ value and the outcome, with the significant winner in bold. The engineering tables list the feasibility rate, the constraint violation and the median feasible objective of each arm, the adjusted $p$ value and the outcome. Supplementary file S1 lists every paired test of every contrast, with $A_{12}$. Section 6 turns to the contribution of each component.

<!-- Open markers and assumptions (05_results.md):
- [[NEEDS-REF: Deb 2000 constraint handling]] is cited in Section 4.5 and not repeated here.
- Penalty handling is resolved in Section 4.1.4.
- Tables 9-17 and Figures 3-4 are numbered globally. The ceiling-tie table of the earlier draft was folded into the text of 5.1-5.3, and the 80-value runtime table was replaced by the pointer in 5.6.
- Engineering split: the 15 problems are those with a feasible run at some profile; the 5 are the tested never-feasible problems (BPSP, HENDC1P, HENDC2P, PINBNSP, SCPP); the split is fixed across profiles, so HPP at 10 x 5000 sits in the 15 although neither arm is feasible there.
- Wording choices not backed by a ledger id: "most cells" statements were checked against the per-cell ids by script but are qualitative; "four functions are lost at each of D = 50, 80, 120" restates the shown 5000 x 10 ids.
- Engineering mean feasibility is over the 20 tested problems (ledger feas-mean), not the 21.
- Heatmap and convergence descriptions are read from the PNGs; the convergence panels are the fixed list of the figure script.
- Runtime means are over all problems and dimensions of a suite, as in the ledger; the runtime table is not printed, and S1 holds paired tests only, so the pointer is to Section 3.7 and the ledger.
- The statement that ILSMGWO is slower where the memory update runs most often is an interpretation of the runtime means; the cause was not profiled.
-->
