## 5. Results: ILSMGWO vs GWO

This section compares ILSMGWO with GWO (with greedy replacement) at an equal budget of {{count:nfe}} evaluations, one suite and one dimension at a time, and answers RQ1 and RQ2. A cell of a W/T/L table counts the problems of one suite (or one optimum-location group) at one dimension and one budget profile on which ILSMGWO is significantly better (W), not distinguishable (T) or significantly worse (L) than GWO. The decision is a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) on the {{count:trials}} runs paired by seed, with Holm's correction (Holm, 1979) applied within each suite, dimension and profile at $\alpha = 0.05$. The counts are always taken from ILSMGWO's side. A tie is a test outcome: it covers true equality, differences the test cannot resolve with 30 runs, and cases in which both algorithms reach $f^*$ in every run. The last of these are reported separately as ceiling ties (Section 5.3 and Table 5.7). A count given without a dimension (a row marked "summary", or a sum over profiles) adds cells of different dimensions. It describes the tables and is not a test, and no claim below rests on a summary alone. The comparison runs {{count:tests:main}} tests in all: {{count:problems:shifted}} shifted problems (11 functions at six dimensions), {{count:problems:cec}} CEC2014 problems, {{count:problems:math}} unshifted function–dimension cells and {{count:problems:eng}} engineering problems, each at ten profiles.

The effect size is the Vargha–Delaney $\hat{A}_{12}$ (Vargha & Delaney, 2000). It estimates the probability that a run of ILSMGWO ends with a lower error than a run of GWO, counting ties as one half, so values above 0.5 favour ILSMGWO. It is computed on the two samples as if they were independent, next to a paired test, and a mean of $\hat{A}_{12}$ over tests is descriptive only. Per-cell medians are in the ledger (`a12:main:<suite>:<D>:<profile>`).

These analyses are exploratory. ILSMGWO became the focus after the data had first been inspected (Section 4), so no profile is treated as primary and all ten are reported alike. The Holm correction is not applied across profiles or suites, so an isolated cell is weak evidence. The W/T/L tables below carry no bold. Appendix A gives the per-problem results with significant winners in bold, and Section 5.7 points to it.

### 5.1 Shifted functions

The shifted suite comes first because it removes the optimum from the origin (Section 4). It has 11 functions at each of six dimensions. Tables 5.1 and 5.2 give the W/T/L counts per dimension at all ten profiles, split by profile only for width.

@@PD|main|shifted|10x5000,25x2000,50x1000,100x500,200x250|Table 5.1. Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.@@

@@PD|main|shifted|250x200,500x100,1000x50,2000x25,5000x10|Table 5.2. Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.@@

ILSMGWO wins more functions than it loses in most dimension–profile cells. At 10 and 20 dimensions this holds at every profile, although at 5000 × 10 and $D = 10$ four functions are still lost ({{wtl:main:shifted:10D:5000x10}}). The sums over dimensions are {{wtl-sum:main:shifted:100x500}} at 100 × 500 and {{wtl-sum:main:shifted:5000x10}} at 5000 × 10. Over all dimensions and profiles the summary is {{wtl-sum:main:shifted:all}}, with a mean $\hat{A}_{12}$ of {{a12-mean:main:shifted:all}}.

The losses have a clear location. They sit at high dimension with few epochs. At 10 × 5000 the count is {{wtl:main:shifted:30D:10x5000}} at $D = 30$, and the counts are {{wtl:main:shifted:50D:10x5000}} at $D = 50$, {{wtl:main:shifted:80D:10x5000}} at $D = 80$ and {{wtl:main:shifted:120D:10x5000}} at $D = 120$, and the sum over dimensions at this profile is {{wtl-sum:main:shifted:10x5000}}. At 25 × 2000 the same pattern appears at $D = 80$ ({{wtl:main:shifted:80D:25x2000}}) and $D = 120$ ({{wtl:main:shifted:120D:25x2000}}). At 50 × 1000 it is limited to $D = 120$ ({{wtl:main:shifted:120D:50x1000}}). From 100 × 500 onward ILSMGWO has more wins than losses at every dimension from 10 to 120. At the long-epoch profiles it nevertheless loses functions: the count at 5000 × 10 is {{wtl:main:shifted:50D:5000x10}} at 50, {{wtl:main:shifted:80D:5000x10}} at 80 and {{wtl:main:shifted:120D:5000x10}} at 120 dimensions, so four functions are lost at each of these dimensions. Whether the same four functions are lost can be read from Tables A1–A60 in Appendix A. We did not tabulate it here.

Ties are rare on the shifted suite. Of all the tied cells over the ten profiles, only {{ceiling:main:shifted:all}} has both arms at $f^*$ in every run, so nearly all shifted ties are inconclusive rather than saturated.

### 5.2 CEC2014

The CEC2014 suite has 30 functions at each of five dimensions, with the shifted and rotated definitions of the suite and $f^* = 100k$ for function $k$. Tables 5.3 and 5.4 follow the layout of Section 5.1.

@@PD|main|cec|10x5000,25x2000,50x1000,100x500,200x250|Table 5.3. CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.@@

@@PD|main|cec|250x200,500x100,1000x50,2000x25,5000x10|Table 5.4. CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.@@

As on the shifted suite, ILSMGWO has more wins than losses in most cells. The exceptions are again at the highest dimension with few epochs. At $D = 100$ the counts are {{wtl:main:cec:100D:10x5000}} at 10 × 5000 and {{wtl:main:cec:100D:25x2000}} at 25 × 2000. At $D = 50$ and 10 × 5000 the count is {{wtl:main:cec:50D:10x5000}}, with more losses than wins. At 5000 × 10 the wins and losses are close at $D = 10$ ({{wtl:main:cec:10D:5000x10}}) and at $D = 30$ ({{wtl:main:cec:30D:5000x10}}). The sum over dimensions is {{wtl-sum:main:cec:10x5000}} at 10 × 5000, {{wtl-sum:main:cec:200x250}} at 200 × 250 and {{wtl-sum:main:cec:5000x10}} at 5000 × 10, and {{wtl-sum:main:cec:all}} over all dimensions and profiles (summary, mean $\hat{A}_{12}$ {{a12-mean:main:cec:all}}).

CEC2014 has many ties. None of the tied cells has both arms at $f^*$ in every run ({{ceiling:main:cec:all}}), so all of them are inconclusive. With 30 runs and this budget, the tie count says that the test could not separate the arms, not that they are equal. The per-function results are in Tables A61–A110.

### 5.3 Unshifted math functions, by location of the optimum

The unshifted math suite (opfunu, 207 function–dimension cells) is split by where the optimum lies (Section 4): at the origin, off the origin with a verified optimum, or with an unverified $f^*$. We report each group at four profiles, one table per group, and per dimension. The group totals over all dimensions and profiles are summaries: {{wtl-sum:main:origin:all}} for the origin group, {{wtl-sum:main:off-origin:all}} off the origin and {{wtl-sum:main:unverified:all}} for unverified optima (the whole suite gives {{wtl-sum:main:math-all:all}}).

@@PD|main|origin|10x5000,100x500,1000x50,5000x10|Table 5.5a. Unshifted math, origin-centred group, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.@@

@@PD|main|off-origin|10x5000,100x500,1000x50,5000x10|Table 5.5b. Unshifted math, off-origin group (verified optimum), ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.@@

@@PD|main|unverified|10x5000,100x500,1000x50,5000x10|Table 5.5c. Unshifted math, group with unverified $f^*$, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.@@

The losses on the unshifted suite sit in the origin group. At 100 × 500 and $D = 50$ the origin group has {{wtl:main:origin:50D:100x500}}, while the off-origin group has {{wtl:main:off-origin:50D:100x500}} and the unverified group {{wtl:main:unverified:50D:100x500}} at the same dimension and profile. At 5000 × 10 the origin sum is {{wtl-sum:main:origin:5000x10}}. ILSMGWO has more wins than losses in most off-origin and unverified cells, and in almost all origin cells it has more losses than wins. The mean $\hat{A}_{12}$ is {{a12-mean:main:origin:all}} for the origin group and {{a12-mean:main:off-origin:all}} off the origin (descriptive).

Exact-hit rates, the mean percentage of runs that end within $10^{-8}$ of $f^*$ over the cells of a group, show the same split (Table 5.6). Over all dimensions and profiles, GWO reaches the origin optimum in {{%hit:GWO:origin:all}} of the runs and ILSMGWO in {{%hit:ILSMGWO:origin:all}}. Off the origin the order reverses: GWO {{%hit:GWO:off-origin:all}} and ILSMGWO {{%hit:ILSMGWO:off-origin:all}}. At 10 × 5000 the two algorithms are close on the origin group ({{%hit:GWO:origin:10x5000}} for GWO, {{%hit:ILSMGWO:origin:10x5000}} for ILSMGWO), and GWO's advantage grows with the number of epochs. Off the origin, GWO's rate hardly changes with the profile (from {{%hit:GWO:off-origin:10x5000}} at 10 × 5000 to {{%hit:GWO:off-origin:5000x10}} at 5000 × 10).

@@HIT|Table 5.6. Exact-hit rate (mean percentage of runs within $10^{-8}$ of $f^*$) on the unshifted math cells with a verified optimum, by group and profile. The unverified group has no declared $f^*$ and is not included.@@

Many origin ties are saturated. Of the origin ties over all profiles, {{ceiling:main:origin:all}} have both arms at $f^*$ in every run, against {{ceiling:main:off-origin:all}} off the origin and {{ceiling:main:unverified:all}} for unverified optima, where no $f^*$ is declared (Table 5.7). A difference in W/T/L between the origin group and the others is therefore partly a difference in how often both algorithms solve the problem.

@@CEIL|Table 5.7. Ceiling ties on the main contrast: of the tied cells, those in which both arms reach $f^*$ within $10^{-8}$ in all 30 runs. Each cell reads "k of n" (k ceiling ties among n tied cells).@@

*A hypothesis for the split (RQ2).* We offer one reading of the origin group and have not tested it. GWO's step toward a leader is $|C X_j - x|$. When a wolf coincides with a leader, $x = X_j$, this becomes $|(C-1)X_j|$, which is zero only when $X_j = 0$ or $C = 1$. A residual step therefore remains whenever the optimum is away from the origin, and it vanishes only at the origin. This is consistent with the origin bias that Niu et al. (2019) report for GWO. It would favour GWO on origin-centred optima and penalise it elsewhere. ILSMGWO's step, $A\,C\,|X_j - x|$, is exactly zero at coincidence. The invariant contrast of Section 6.2 does not support a simple version of this account. It compares the same distance-term change under GWO's linear schedule and a fixed factor of 0.5, and it also loses on the off-origin functions ({{wtl-sum:invariant:off-origin:all}}, summary). So ILSMGWO's wins off the origin are not explained by removing the residual alone. The schedule and the memory take part in them, and the ablation of Section 6 examines that.

### 5.4 Engineering problems

The engineering suite has {{count:problems:eng}} distinct problems from the RWCO 2020 set, each at its own dimension (Section 4). Feasibility comes first, as in the ranking rule used for these tests: the 60 runs of a problem are ranked with feasible runs ahead of infeasible ones, and the paired ranks are tested ([[NEEDS-REF: Deb 2000 constraint handling]]). Feasibility first is an analysis rule, not a rule of the search. How the search treats infeasible points (objective plus penalty or otherwise) is [[NEEDS-DATA: penalty handling in cmenlab's enoppy adapter]].

Several problems are never feasible for either algorithm at any profile: {{eng-never:all}}. SCPP and RobotGripperProblem are the same problem in enoppy: {{eng-duplicate}}, which leaves {{count:problems:eng}} distinct problems. On the never-feasible problems both arms are infeasible in every run, so the outcome there is a tie. At individual profiles the list differs by a problem or two. Three further problems (PDP, PFSP and TRP) are excluded: no run in the sweep found a feasible point on them.

@@ENG|Table 5.8. Engineering problems, ILSMGWO vs GWO: W/T/L per profile over the 20 problems (each at its own dimension), and the mean feasibility rate over those 20 problems. W/T/L counts are tests; the feasibility rates are descriptive.@@

The result depends on the profile, and a level over profiles has no meaning without it. At the short-epoch profile 10 × 5000 the count is {{wtl-sum:main:eng:10x5000}}, with ILSMGWO ahead, and at 25 × 2000 it is {{wtl-sum:main:eng:25x2000}}. The two algorithms are level at 500 × 100 ({{wtl-sum:main:eng:500x100}}). At the long-epoch profile 5000 × 10 ILSMGWO is behind: {{wtl-sum:main:eng:5000x10}}. Over all profiles the sum is {{wtl-sum:main:eng:all}} (summary, mean $\hat{A}_{12}$ {{a12-mean:main:eng:all}}). The mean feasibility rates of the two algorithms are close at every profile (for instance {{feas-mean:ILSMGWO:10x5000}} % against {{feas-mean:GWO:10x5000}} % at 10 × 5000, and {{feas-mean:ILSMGWO:5000x10}} % against {{feas-mean:GWO:5000x10}} % at 5000 × 10). The feasibility rates alone therefore do not separate the arms. With only 20 tests per profile the engineering counts are small, and each of them is a single problem.

### 5.5 Convergence and the overview heatmap

Figure 5.1 shows median error against evaluations for four problems at $D = 30$, at two profiles. The four panels are illustrations. They are not a sample, and the tables above carry the claims.

![Figure 5.1. Median error $f - f^*$ against evaluations (logarithmic scale) for ILSMGWO (solid) and GWO (dashed) on shifted Ackley01, shifted Rastrigin, CEC2014 F1 and CEC2014 F10, all at $D = 30$. Upper row: 100 × 500. Lower row: 1000 × 50.](../figures/fig_convergence_ilsm.png)

At 100 × 500, ILSMGWO descends earlier than GWO on the three panels other than CEC2014 F10 and reaches a lower error at the end on the CEC2014 F1 panel. On shifted Ackley01 and Rastrigin, GWO closes most of the gap in the last fifth of the budget. On F10, GWO ends below ILSMGWO. At 1000 × 50, ILSMGWO descends well ahead of GWO on all four problems. On shifted Ackley01, shifted Rastrigin and F10, its curve then flattens, and GWO's median error falls below it near the end of the budget. On F1, ILSMGWO stays below GWO throughout. The early plateau is consistent with a loss of progress late in the run at small populations, which Section 6.3 examines through the success rate. This figure does not test that reading.

Figure 5.2 summarises the W/T/L tables of Sections 5.1 to 5.4 in one picture. Each cell shows the W/T/L counts and is coloured by $(W - L)/(W + T + L)$, blue where ILSMGWO wins more and orange where GWO does.

![Figure 5.2. Overview of the main contrast: W/T/L per dimension (rows) and profile (columns) for the four suites. Colour is $(W-L)/(W+T+L)$: blue where ILSMGWO is better, orange where GWO is better. Engineering has one row, since each problem has its own dimension.](../figures/fig_wtl_heatmap.png)

On the shifted panel the blue is darkest at low dimension and mid profiles, and the orange cells sit in the lower-left corner, at high dimension and few epochs, as Section 5.1 reports. The CEC2014 panel is mostly light blue, with its orange cells in the 100-dimension row at the shortest profiles. The unshifted math panel is light blue at low dimension and turns orange from 50 dimensions on, at nearly every profile. The engineering panel has blue columns at short-epoch profiles and orange ones at the long-epoch end. Read together, the heatmap shows no single profile that favours ILSMGWO on every suite.

### 5.6 Runtime

Table 5.9 gives the mean wall-clock seconds per run, by suite and profile. The figures are descriptive. No test is applied to them, and they are not a controlled timing study.

@@RT|Table 5.9. Mean seconds per run (Runtime_s) of GWO and ILSMGWO, by suite and profile, over the problems and dimensions of each suite.@@

The two algorithms have similar times at most profiles. For example, on the shifted suite at 100 × 500 GWO takes {{runtime:GWO:shifted:100x500}} s and ILSMGWO {{runtime:ILSMGWO:shifted:100x500}} s. ILSMGWO is slower at the long-epoch end of the grid: on the shifted suite at 5000 × 10 it takes {{runtime:ILSMGWO:shifted:5000x10}} s against {{runtime:GWO:shifted:5000x10}} s for GWO, and on CEC2014 at 5000 × 10, {{runtime:ILSMGWO:cec:5000x10}} s against {{runtime:GWO:cec:5000x10}} s. Both algorithms take longer at the long-epoch end, which is the profile with the most loop iterations. We did not profile the code, so the cause of the difference is not established. Section 3 gives the cost per epoch of the memory update.

### 5.7 Where to find the full results

Appendix A gives the per-problem results of the main contrast, one table per suite, dimension and profile: Tables A1–A60 for the shifted suite, A61–A110 for CEC2014, A111–A170 for the unshifted math suite and A171–A180 for engineering. Each table lists best, median, mean and standard deviation of the error, the Holm-adjusted $p$ value, $\hat{A}_{12}$ and the outcome, with the significant winner in bold. Section 6 turns to the contribution of each component.

<!-- Open markers and assumptions (05_results.md):
- [[NEEDS-REF: Deb 2000 constraint handling]] (Section 5.4), as listed in BRIEF.md.
- [[NEEDS-DATA: penalty handling in cmenlab's enoppy adapter]] (Section 5.4), as listed in BRIEF.md.
- Table and figure numbers are section-local labels (Table 5.1 ... 5.9, Figure 5.1, 5.2). Renumber to the global sequence when the sections are assembled; cross-references to "Table 5.7" in the intro paragraph must follow.
- Cross-references assumed to exist: Section 4 (protocol, exploratory-design statement, group definitions, engineering ranking rule), Section 3 (cost per epoch), Section 6.2 and 6.3 (this author's sibling file).
- Wording choices not backed by a ledger id: "most cells" statements were checked against the per-cell ids by script but are qualitative; "four functions are lost at every dimension from 50" restates the three 5000 x 10 ids shown (7/0/4); the exclusion of PDP, PFSP and TRP follows BRIEF.md.
- Engineering mean feasibility is over the 20 tested problems (ledger feas-mean), not the 21.
- Heatmap and convergence descriptions are read from the PNGs; panel selection rule in fig_convergence_ilsm is unknown, so the text calls the panels illustrations.
- Wall-clock timing conditions (machine, load) are not documented in the ledger; the text says only that the times are not a controlled timing study. Check this.
- Runtime means are over all problems and dimensions of a suite, as in the ledger.
-->
