## 5. Results

This section reports the wins, ties and losses (W/T/L) of GWO_LN against GWO, one dimension at a time. A cell counts the problems of one group at one dimension and one profile on which the first-named algorithm is significantly better (W), not distinguishable (T) or significantly worse (L), after the Holm correction of Section 4.5. The pair is LN vs GWO. A tie is a test result. With 15 runs it also covers differences the test cannot resolve, and in the origin group many ties are cases in which both algorithms reach $f^*$ in every run (Section 5.7). A count given without a dimension is a *summary*: a sum over dimensions that adds cells of different dimensions. A summary is not a test, and no claim rests on one alone. Holm families have 11 to 38 problems, depending on suite and dimension, and the noisy, unverified and degenerate cells are inside them (Section 4.5). The sweep ran 4550 <!-- L:count:tests:LN-GWO --> LN-against-GWO tests, 99 <!-- L:count:signtests:LN-GWO --> of them exact sign tests on engineering pairs with at least one infeasible run, and every configuration has 15 <!-- L:count:trials-per-cell --> runs and 50000 <!-- L:count:nfe --> evaluations.

Each subsection leads with the confirmatory profile 5000 × 10, which was designated before this sweep but chosen on earlier data (Section 4.6), and then summarizes the nine exploratory profiles. The Holm correction is not applied across profiles, so isolated exploratory cells are weak evidence. The tables here give counts without bold. Appendix A gives the descriptive tables with the winners in bold, and Supplementary Data D1 every pairwise test. Table S1 (Supplementary Tables) holds the summaries over dimensions for every profile, and Table S2 the per-dimension counts of the replication of Section 5.8.

*The confirmatory count.* At 5000 × 10 GWO_LN has no significant win against GWO in any suite at any dimension, except two CEC2014 cells (one at $D = 30$ and one at $D = 50$; CEC2014 2/129/19 <!-- L:wtl-sum:LN-GWO:cec:5000x10 -->). A single Holm correction over the 397 LN-against-GWO tests of the five evidence groups at this profile gives 0/373/24 of 397 <!-- L:global-holm:LN-GWO:evidence:5000x10 -->: origin 0/105/7 <!-- L:global-holm:LN-GWO:origin:5000x10 -->, off-origin 0/50/4 <!-- L:global-holm:LN-GWO:off-origin:5000x10 -->, shifted 0/64/2 <!-- L:global-holm:LN-GWO:shifted:5000x10 -->, CEC2014 0/142/8 <!-- L:global-holm:LN-GWO:cec:5000x10 --> and solvable engineering 0/12/3 <!-- L:global-holm:LN-GWO:eng-solvable:5000x10 -->. This is the confirmatory count: no win and 24 losses, and the two CEC2014 wins do not survive it. With the Benjamini–Hochberg procedure over the same tests the count is 7/323/67 of 397 <!-- L:global-bh:LN-GWO:evidence:5000x10 -->. The uncorrected signs of the paired differences are 92 favor LN / 232 favor GWO / 73 zero <!-- L:directions:LN-GWO:evidence:5000x10 -->. Adding the groups that carry no claims gives 0/434/21 of 455 <!-- L:global-holm:LN-GWO:all:5000x10 --> (Holm) and 7/369/79 of 455 <!-- L:global-bh:LN-GWO:all:5000x10 --> (BH). The sums of the per-dimension Holm outcomes (Table S1) are 2 wins and 49 losses for the five evidence groups. The confirmatory count is the global Holm one.

There are 11 shifted functions, 8 of which also appear unshifted in the math suite. Section 5.1 comes first because the origin question is the first thing to settle (Section 4.5).

### 5.1 Shifted functions

*The pre-declared comparison.* The origin question was pre-declared as a comparison of the origin group of the math suite with the shifted suite, at the same dimension and profile, without an interaction test (Section 4.5). Table 8 gives it for LN against GWO at the profile with the fewest epochs and at the confirmatory profile. The two sides have different Holm families (19 and 11 problems per dimension), and the origin side holds functions that the shifted suite does not.

**Table 8.** Origin group against shifted suite, LN vs GWO: W/T/L per dimension at 10 × 5000 and at 5000 × 10 (confirmatory). The origin group has 19 functions per dimension (18 at $D = 80$ and 120) and the shifted suite 11. The last row is a summary.

| $D$ | Origin 10 × 5000 | Shifted 10 × 5000 | Origin 5000 × 10 | Shifted 5000 × 10 |
|---|---|---|---|---|
| $10$ | 3/15/1 <!-- L:wtl:LN-GWO:origin:10D:10x5000 --> | 0/6/5 <!-- L:wtl:LN-GWO:shifted:10D:10x5000 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:5000x10 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:10D:5000x10 --> |
| $20$ | 9/9/1 <!-- L:wtl:LN-GWO:origin:20D:10x5000 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:20D:10x5000 --> | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:5000x10 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:5000x10 --> |
| $30$ | 10/8/1 <!-- L:wtl:LN-GWO:origin:30D:10x5000 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:30D:10x5000 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:30D:5000x10 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:5000x10 --> |
| $50$ | 12/5/2 <!-- L:wtl:LN-GWO:origin:50D:10x5000 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:10x5000 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:50D:5000x10 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:5000x10 --> |
| $80$ | 13/5/0 <!-- L:wtl:LN-GWO:origin:80D:10x5000 --> | 1/10/0 <!-- L:wtl:LN-GWO:shifted:80D:10x5000 --> | 0/15/3 <!-- L:wtl:LN-GWO:origin:80D:5000x10 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:80D:5000x10 --> |
| $120$ | 12/6/0 <!-- L:wtl:LN-GWO:origin:120D:10x5000 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:120D:10x5000 --> | 0/15/3 <!-- L:wtl:LN-GWO:origin:120D:5000x10 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:120D:5000x10 --> |
| All $D$ (summary) | 59/48/5 <!-- L:wtl-sum:LN-GWO:origin:10x5000 --> | 1/58/7 <!-- L:wtl-sum:LN-GWO:shifted:10x5000 --> | 0/102/10 <!-- L:wtl-sum:LN-GWO:origin:5000x10 --> | 0/60/6 <!-- L:wtl-sum:LN-GWO:shifted:5000x10 --> |


At 10 × 5000 LN beats GWO on origin functions at every dimension (59/48/5 <!-- L:wtl-sum:LN-GWO:origin:10x5000 -->) and on shifted functions at one (1/58/7 <!-- L:wtl-sum:LN-GWO:shifted:10x5000 -->). Per dimension the origin group has 9 to 13 wins at $D \ge 20$, for example 12/5/2 <!-- L:wtl:LN-GWO:origin:50D:10x5000 --> at $D = 50$, against 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:10x5000 --> on the shifted suite. At 5000 × 10 neither side has a win: origin 0/102/10 <!-- L:wtl-sum:LN-GWO:origin:5000x10 -->, shifted 0/60/6 <!-- L:wtl-sum:LN-GWO:shifted:5000x10 -->. The difference between the two sides at 10 × 5000 is an exploratory result of the sweep. The pre-registered replication tests it (Section 5.8).

*The matched set (post hoc).* Eight functions exist in both the math suite and the shifted suite: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon and Zacharov, which give 48 function-dimension cells per version. This analysis was added after the first review of the data and is post hoc. Seven of the eight are in the origin group; DixonPrice is in the off-origin group, so the unshifted side is not purely origin-centered. Sphere, Rastrigin and Rosenbrock exist only shifted and are not in the match. The outcomes are the Holm outcomes of the full suite blocks, with no second correction, so the unshifted blocks (34 to 38 functions) and the shifted blocks (11) have different families (Section 4.5). Table 9 gives the matched comparison per dimension.

**Table 9.** Matched functions (post hoc), LN vs GWO: W/T/L per dimension on the 8 functions present both unshifted (U) and shifted (S), at the four profiles with the fewest epochs and at 5000 × 10 (confirmatory). The last row is a summary.

| $D$ | 10 × 5000 U | 10 × 5000 S | 25 × 2000 U | 25 × 2000 S | 50 × 1000 U | 50 × 1000 S | 100 × 500 U | 100 × 500 S | 5000 × 10 U | 5000 × 10 S |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 2/6/0 <!-- L:matched:LN-GWO:unshifted:10D:10x5000 --> | 0/4/4 <!-- L:matched:LN-GWO:shifted:10D:10x5000 --> | 2/6/0 <!-- L:matched:LN-GWO:unshifted:10D:25x2000 --> | 0/2/6 <!-- L:matched:LN-GWO:shifted:10D:25x2000 --> | 1/7/0 <!-- L:matched:LN-GWO:unshifted:10D:50x1000 --> | 0/4/4 <!-- L:matched:LN-GWO:shifted:10D:50x1000 --> | 0/7/1 <!-- L:matched:LN-GWO:unshifted:10D:100x500 --> | 0/5/3 <!-- L:matched:LN-GWO:shifted:10D:100x500 --> | 0/8/0 <!-- L:matched:LN-GWO:unshifted:10D:5000x10 --> | 0/7/1 <!-- L:matched:LN-GWO:shifted:10D:5000x10 --> |
| $20$ | 6/2/0 <!-- L:matched:LN-GWO:unshifted:20D:10x5000 --> | 0/6/2 <!-- L:matched:LN-GWO:shifted:20D:10x5000 --> | 4/4/0 <!-- L:matched:LN-GWO:unshifted:20D:25x2000 --> | 0/4/4 <!-- L:matched:LN-GWO:shifted:20D:25x2000 --> | 2/6/0 <!-- L:matched:LN-GWO:unshifted:20D:50x1000 --> | 0/5/3 <!-- L:matched:LN-GWO:shifted:20D:50x1000 --> | 1/7/0 <!-- L:matched:LN-GWO:unshifted:20D:100x500 --> | 0/3/5 <!-- L:matched:LN-GWO:shifted:20D:100x500 --> | 0/8/0 <!-- L:matched:LN-GWO:unshifted:20D:5000x10 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:20D:5000x10 --> |
| $30$ | 7/1/0 <!-- L:matched:LN-GWO:unshifted:30D:10x5000 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:30D:10x5000 --> | 6/2/0 <!-- L:matched:LN-GWO:unshifted:30D:25x2000 --> | 0/7/1 <!-- L:matched:LN-GWO:shifted:30D:25x2000 --> | 3/4/1 <!-- L:matched:LN-GWO:unshifted:30D:50x1000 --> | 0/6/2 <!-- L:matched:LN-GWO:shifted:30D:50x1000 --> | 1/6/1 <!-- L:matched:LN-GWO:unshifted:30D:100x500 --> | 0/5/3 <!-- L:matched:LN-GWO:shifted:30D:100x500 --> | 0/8/0 <!-- L:matched:LN-GWO:unshifted:30D:5000x10 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:30D:5000x10 --> |
| $50$ | 7/1/0 <!-- L:matched:LN-GWO:unshifted:50D:10x5000 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:50D:10x5000 --> | 7/1/0 <!-- L:matched:LN-GWO:unshifted:50D:25x2000 --> | 0/7/1 <!-- L:matched:LN-GWO:shifted:50D:25x2000 --> | 5/2/1 <!-- L:matched:LN-GWO:unshifted:50D:50x1000 --> | 0/5/3 <!-- L:matched:LN-GWO:shifted:50D:50x1000 --> | 3/4/1 <!-- L:matched:LN-GWO:unshifted:50D:100x500 --> | 0/4/4 <!-- L:matched:LN-GWO:shifted:50D:100x500 --> | 0/8/0 <!-- L:matched:LN-GWO:unshifted:50D:5000x10 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:50D:5000x10 --> |
| $80$ | 7/1/0 <!-- L:matched:LN-GWO:unshifted:80D:10x5000 --> | 1/7/0 <!-- L:matched:LN-GWO:shifted:80D:10x5000 --> | 7/1/0 <!-- L:matched:LN-GWO:unshifted:80D:25x2000 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:80D:25x2000 --> | 7/0/1 <!-- L:matched:LN-GWO:unshifted:80D:50x1000 --> | 0/7/1 <!-- L:matched:LN-GWO:shifted:80D:50x1000 --> | 4/3/1 <!-- L:matched:LN-GWO:unshifted:80D:100x500 --> | 0/6/2 <!-- L:matched:LN-GWO:shifted:80D:100x500 --> | 0/7/1 <!-- L:matched:LN-GWO:unshifted:80D:5000x10 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:80D:5000x10 --> |
| $120$ | 7/1/0 <!-- L:matched:LN-GWO:unshifted:120D:10x5000 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:120D:10x5000 --> | 7/1/0 <!-- L:matched:LN-GWO:unshifted:120D:25x2000 --> | 5/3/0 <!-- L:matched:LN-GWO:shifted:120D:25x2000 --> | 7/0/1 <!-- L:matched:LN-GWO:unshifted:120D:50x1000 --> | 1/6/1 <!-- L:matched:LN-GWO:shifted:120D:50x1000 --> | 5/2/1 <!-- L:matched:LN-GWO:unshifted:120D:100x500 --> | 0/6/2 <!-- L:matched:LN-GWO:shifted:120D:100x500 --> | 0/6/2 <!-- L:matched:LN-GWO:unshifted:120D:5000x10 --> | 0/8/0 <!-- L:matched:LN-GWO:shifted:120D:5000x10 --> |
| All $D$ (summary) | 36/12/0 <!-- L:matched:LN-GWO:unshifted:all:10x5000 --> | 1/41/6 <!-- L:matched:LN-GWO:shifted:all:10x5000 --> | 33/15/0 <!-- L:matched:LN-GWO:unshifted:all:25x2000 --> | 5/31/12 <!-- L:matched:LN-GWO:shifted:all:25x2000 --> | 25/19/4 <!-- L:matched:LN-GWO:unshifted:all:50x1000 --> | 1/33/14 <!-- L:matched:LN-GWO:shifted:all:50x1000 --> | 14/29/5 <!-- L:matched:LN-GWO:unshifted:all:100x500 --> | 0/29/19 <!-- L:matched:LN-GWO:shifted:all:100x500 --> | 0/45/3 <!-- L:matched:LN-GWO:unshifted:all:5000x10 --> | 0/47/1 <!-- L:matched:LN-GWO:shifted:all:5000x10 --> |


At 10 × 5000 the matched summary is 36/12/0 <!-- L:matched:LN-GWO:unshifted:all:10x5000 --> unshifted and 1/41/6 <!-- L:matched:LN-GWO:shifted:all:10x5000 --> shifted. The same drop appears in the next three profiles: 25 × 2000 goes from 33/15/0 <!-- L:matched:LN-GWO:unshifted:all:25x2000 --> to 5/31/12 <!-- L:matched:LN-GWO:shifted:all:25x2000 -->, 50 × 1000 from 25/19/4 <!-- L:matched:LN-GWO:unshifted:all:50x1000 --> to 1/33/14 <!-- L:matched:LN-GWO:shifted:all:50x1000 --> and 100 × 500 from 14/29/5 <!-- L:matched:LN-GWO:unshifted:all:100x500 --> to 0/29/19 <!-- L:matched:LN-GWO:shifted:all:100x500 -->. From 200 × 250 on the unshifted side has few wins (8/35/5 <!-- L:matched:LN-GWO:unshifted:all:200x250 --> at 200 × 250), and at 5000 × 10 neither version has a win (0/45/3 <!-- L:matched:LN-GWO:unshifted:all:5000x10 --> unshifted and 0/47/1 <!-- L:matched:LN-GWO:shifted:all:5000x10 --> shifted). Per dimension (Table 9), the shifted versions have no win in these four profiles except $D = 80$ at 10 × 5000 (1), $D = 120$ at 25 × 2000 (5/3/0 <!-- L:matched:LN-GWO:shifted:120D:25x2000 -->) and $D = 120$ at 50 × 1000 (1/6/1 <!-- L:matched:LN-GWO:shifted:120D:50x1000 -->), while the unshifted versions have wins at most dimensions (for example 7/1/0 <!-- L:matched:LN-GWO:unshifted:50D:25x2000 --> at $D = 50$ and 25 × 2000). The largest exception is $D = 120$ at 25 × 2000, shifted against 7/1/0 <!-- L:matched:LN-GWO:unshifted:120D:25x2000 --> unshifted. The gains therefore largely, but not entirely, fail to carry over to the shifted versions.

*The shifted suite.* The 11 shifted functions give 66 cells <!-- L:count:cells:shifted -->. Table 10 shows LN against GWO at the confirmatory profile.

**Table 10.** Shifted suite at the confirmatory profile 5000 × 10, LN vs GWO: W/T/L per dimension (11 functions each).

| $D$ | LN vs GWO |
|---|---|
| $10$ | 0/9/2 <!-- L:wtl:LN-GWO:shifted:10D:5000x10 --> |
| $20$ | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:5000x10 --> |
| $30$ | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:5000x10 --> |
| $50$ | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:5000x10 --> |
| $80$ | 0/10/1 <!-- L:wtl:LN-GWO:shifted:80D:5000x10 --> |
| $120$ | 0/10/1 <!-- L:wtl:LN-GWO:shifted:120D:5000x10 --> |


At 5000 × 10 LN has no win at any dimension and loses on 1 to 2 functions at each dimension except $D = 50$, where it loses none. The median $\hat{A}_{12}$ of LN against GWO on the shifted functions at this profile is between 0.35 and 0.55 over the six dimensions (ledger ids `a12:LN-GWO:shifted:<D>:5000x10`, for example 0.44 <!-- L:a12:LN-GWO:shifted:50D:5000x10 --> at $D = 50$).

Table 11 gives LN against GWO at every profile. LN has no win at any dimension in the seven profiles from 100 × 500 to 5000 × 10. Wins occur in three profiles only: one function at $D = 80$ at 10 × 5000, one at $D = 80$ and five at $D = 120$ at 25 × 2000, and one at $D = 120$ at 50 × 1000. At $D = 10$ LN loses on at least 2 functions in every profile, and on 7 of 11 at 25 × 2000.

**Table 11.** Shifted suite, LN vs GWO: W/T/L per dimension at the ten profiles. The last column is the confirmatory profile.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 0/6/5 <!-- L:wtl:LN-GWO:shifted:10D:10x5000 --> | 0/4/7 <!-- L:wtl:LN-GWO:shifted:10D:25x2000 --> | 0/6/5 <!-- L:wtl:LN-GWO:shifted:10D:50x1000 --> | 0/6/5 <!-- L:wtl:LN-GWO:shifted:10D:100x500 --> | 0/7/4 <!-- L:wtl:LN-GWO:shifted:10D:200x250 --> | 0/5/6 <!-- L:wtl:LN-GWO:shifted:10D:250x200 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:10D:500x100 --> | 0/7/4 <!-- L:wtl:LN-GWO:shifted:10D:1000x50 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:10D:2000x25 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:10D:5000x10 --> |
| $20$ | 0/9/2 <!-- L:wtl:LN-GWO:shifted:20D:10x5000 --> | 0/6/5 <!-- L:wtl:LN-GWO:shifted:20D:25x2000 --> | 0/7/4 <!-- L:wtl:LN-GWO:shifted:20D:50x1000 --> | 0/5/6 <!-- L:wtl:LN-GWO:shifted:20D:100x500 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:20D:200x250 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:250x200 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:500x100 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:1000x50 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:2000x25 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:20D:5000x10 --> |
| $30$ | 0/11/0 <!-- L:wtl:LN-GWO:shifted:30D:10x5000 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:30D:25x2000 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:30D:50x1000 --> | 0/7/4 <!-- L:wtl:LN-GWO:shifted:30D:100x500 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:200x250 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:250x200 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:500x100 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:1000x50 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:30D:2000x25 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:30D:5000x10 --> |
| $50$ | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:10x5000 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:50D:25x2000 --> | 0/7/4 <!-- L:wtl:LN-GWO:shifted:50D:50x1000 --> | 0/6/5 <!-- L:wtl:LN-GWO:shifted:50D:100x500 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:50D:200x250 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:50D:250x200 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:50D:500x100 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:50D:1000x50 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:2000x25 --> | 0/11/0 <!-- L:wtl:LN-GWO:shifted:50D:5000x10 --> |
| $80$ | 1/10/0 <!-- L:wtl:LN-GWO:shifted:80D:10x5000 --> | 1/9/1 <!-- L:wtl:LN-GWO:shifted:80D:25x2000 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:80D:50x1000 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:80D:100x500 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:80D:200x250 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:80D:250x200 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:80D:500x100 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:80D:1000x50 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:80D:2000x25 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:80D:5000x10 --> |
| $120$ | 0/11/0 <!-- L:wtl:LN-GWO:shifted:120D:10x5000 --> | 5/5/1 <!-- L:wtl:LN-GWO:shifted:120D:25x2000 --> | 1/8/2 <!-- L:wtl:LN-GWO:shifted:120D:50x1000 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:120D:100x500 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:120D:200x250 --> | 0/8/3 <!-- L:wtl:LN-GWO:shifted:120D:250x200 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:120D:500x100 --> | 0/9/2 <!-- L:wtl:LN-GWO:shifted:120D:1000x50 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:120D:2000x25 --> | 0/10/1 <!-- L:wtl:LN-GWO:shifted:120D:5000x10 --> |


### 5.2 Unshifted math functions, by group

The math suite has 219 cells <!-- L:count:cells:math --> in four reported groups, by the location of the optimum (Section 4.1.1). Counts in the text leave out the three degenerate cells of Mishra07.[^deg]

[^deg]: Mishra07 at $D = 30$, 50 and 80 is the *degenerate* group. Its $f^* = 0$ is unreachable inside $[-10, 10]^D$ because $D! > 10^D$ for $D \ge 25$, a criterion adopted after the tests were computed, which does not depend on the outcomes (Section 4.1.1). The cells are excluded from every count in the text. For completeness, LN vs GWO over the ten profiles and the three cells is 0/20/10 <!-- L:wtl-sum:LN-GWO:degenerate:all -->. These are not evidence of progress: at $D = 30$ the runs lie close together near $(30!)^2$. Appendix A lists them.

#### 5.2.1 Origin group

The origin group has 112 cells (19 functions at $D \le 50$, 18 at $D = 80$ and 120; Table 4). Table 12 gives the confirmatory profile.

**Table 12.** Origin group at 5000 × 10, LN vs GWO: W/T/L per dimension (19 functions at $D = 10$ to 50, 18 at 80 and 120).

| $D$ | LN vs GWO |
|---|---|
| $10$ | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:5000x10 --> |
| $20$ | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:5000x10 --> |
| $30$ | 0/18/1 <!-- L:wtl:LN-GWO:origin:30D:5000x10 --> |
| $50$ | 0/17/2 <!-- L:wtl:LN-GWO:origin:50D:5000x10 --> |
| $80$ | 0/15/3 <!-- L:wtl:LN-GWO:origin:80D:5000x10 --> |
| $120$ | 0/15/3 <!-- L:wtl:LN-GWO:origin:120D:5000x10 --> |


At 5000 × 10 LN has no win against GWO at any dimension. It loses on 1 function at $D = 10$ and 30, none at $D = 20$, 2 at $D = 50$ and 3 at $D = 80$ and 120. The median $\hat{A}_{12}$ is 0.5 <!-- L:a12:LN-GWO:origin:50D:5000x10 --> at every dimension (for example at $D = 50$), because most functions are tied.

Table 13 shows that LN's wins over GWO on origin functions are a property of the profiles with few epochs. At 10 × 5000 LN wins on 9 functions at $D = 20$, 10 at $D = 30$, 12 at $D = 50$, 13 at $D = 80$ and 12 at $D = 120$, and on 3 at $D = 10$. At 100 × 500 they are 8 or fewer at every dimension, and from 200 × 250 onward at most 4. From 500 × 100 on they are at most 1 at any dimension. The median $\hat{A}_{12}$ at 10 × 5000 rises with dimension, from 0.53 <!-- L:a12:LN-GWO:origin:10D:10x5000 --> at $D = 10$ to 0.78 <!-- L:a12:LN-GWO:origin:20D:10x5000 --> at $D = 20$ and 0.95 <!-- L:a12:LN-GWO:origin:120D:10x5000 --> at $D = 120$. LN also loses on origin functions in the profiles from 100 × 500 onward, on up to 5 functions at one dimension (1/12/5 <!-- L:wtl:LN-GWO:origin:120D:500x100 --> at $D = 120$ and 500 × 100).

**Table 13.** Origin group, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 3/15/1 <!-- L:wtl:LN-GWO:origin:10D:10x5000 --> | 4/15/0 <!-- L:wtl:LN-GWO:origin:10D:25x2000 --> | 3/15/1 <!-- L:wtl:LN-GWO:origin:10D:50x1000 --> | 0/16/3 <!-- L:wtl:LN-GWO:origin:10D:100x500 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:200x250 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:250x200 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:10D:500x100 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:1000x50 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:10D:2000x25 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:10D:5000x10 --> |
| $20$ | 9/9/1 <!-- L:wtl:LN-GWO:origin:20D:10x5000 --> | 8/10/1 <!-- L:wtl:LN-GWO:origin:20D:25x2000 --> | 4/14/1 <!-- L:wtl:LN-GWO:origin:20D:50x1000 --> | 3/15/1 <!-- L:wtl:LN-GWO:origin:20D:100x500 --> | 1/18/0 <!-- L:wtl:LN-GWO:origin:20D:200x250 --> | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:250x200 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:20D:500x100 --> | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:1000x50 --> | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:2000x25 --> | 0/19/0 <!-- L:wtl:LN-GWO:origin:20D:5000x10 --> |
| $30$ | 10/8/1 <!-- L:wtl:LN-GWO:origin:30D:10x5000 --> | 10/8/1 <!-- L:wtl:LN-GWO:origin:30D:25x2000 --> | 8/9/2 <!-- L:wtl:LN-GWO:origin:30D:50x1000 --> | 3/13/3 <!-- L:wtl:LN-GWO:origin:30D:100x500 --> | 2/15/2 <!-- L:wtl:LN-GWO:origin:30D:200x250 --> | 1/16/2 <!-- L:wtl:LN-GWO:origin:30D:250x200 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:30D:500x100 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:30D:1000x50 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:30D:2000x25 --> | 0/18/1 <!-- L:wtl:LN-GWO:origin:30D:5000x10 --> |
| $50$ | 12/5/2 <!-- L:wtl:LN-GWO:origin:50D:10x5000 --> | 13/5/1 <!-- L:wtl:LN-GWO:origin:50D:25x2000 --> | 8/9/2 <!-- L:wtl:LN-GWO:origin:50D:50x1000 --> | 5/11/3 <!-- L:wtl:LN-GWO:origin:50D:100x500 --> | 3/13/3 <!-- L:wtl:LN-GWO:origin:50D:200x250 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:50D:250x200 --> | 1/16/2 <!-- L:wtl:LN-GWO:origin:50D:500x100 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:50D:1000x50 --> | 0/16/3 <!-- L:wtl:LN-GWO:origin:50D:2000x25 --> | 0/17/2 <!-- L:wtl:LN-GWO:origin:50D:5000x10 --> |
| $80$ | 13/5/0 <!-- L:wtl:LN-GWO:origin:80D:10x5000 --> | 11/6/1 <!-- L:wtl:LN-GWO:origin:80D:25x2000 --> | 11/4/3 <!-- L:wtl:LN-GWO:origin:80D:50x1000 --> | 7/8/3 <!-- L:wtl:LN-GWO:origin:80D:100x500 --> | 3/12/3 <!-- L:wtl:LN-GWO:origin:80D:200x250 --> | 3/11/4 <!-- L:wtl:LN-GWO:origin:80D:250x200 --> | 1/13/4 <!-- L:wtl:LN-GWO:origin:80D:500x100 --> | 1/13/4 <!-- L:wtl:LN-GWO:origin:80D:1000x50 --> | 1/13/4 <!-- L:wtl:LN-GWO:origin:80D:2000x25 --> | 0/15/3 <!-- L:wtl:LN-GWO:origin:80D:5000x10 --> |
| $120$ | 12/6/0 <!-- L:wtl:LN-GWO:origin:120D:10x5000 --> | 11/5/2 <!-- L:wtl:LN-GWO:origin:120D:25x2000 --> | 11/4/3 <!-- L:wtl:LN-GWO:origin:120D:50x1000 --> | 8/7/3 <!-- L:wtl:LN-GWO:origin:120D:100x500 --> | 4/11/3 <!-- L:wtl:LN-GWO:origin:120D:200x250 --> | 3/12/3 <!-- L:wtl:LN-GWO:origin:120D:250x200 --> | 1/12/5 <!-- L:wtl:LN-GWO:origin:120D:500x100 --> | 1/14/3 <!-- L:wtl:LN-GWO:origin:120D:1000x50 --> | 1/13/4 <!-- L:wtl:LN-GWO:origin:120D:2000x25 --> | 0/15/3 <!-- L:wtl:LN-GWO:origin:120D:5000x10 --> |


#### 5.2.2 Off-origin group

This group has 54 cells (9 functions at six dimensions). Its optima are away from the origin because of the formulas and without a shift, so it is a weak test of origin dependence (Section 4.1.1). Table 14 gives the confirmatory profile.

**Table 14.** Off-origin group at 5000 × 10, LN vs GWO: W/T/L per dimension (9 functions).

| $D$ | LN vs GWO |
|---|---|
| $10$ | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:10D:5000x10 --> |
| $20$ | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:20D:5000x10 --> |
| $30$ | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:30D:5000x10 --> |
| $50$ | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:50D:5000x10 --> |
| $80$ | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:80D:5000x10 --> |
| $120$ | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:120D:5000x10 --> |


LN has no win against GWO at 5000 × 10 at any dimension, and loses on 2 functions at $D = 30$, 1 at $D = 50$, 1 at $D = 80$ and 4 at $D = 120$. The median $\hat{A}_{12}$ of LN against GWO is below 0.5 at every dimension, between 0.13 <!-- L:a12:LN-GWO:off-origin:120D:5000x10 --> at $D = 120$ and 0.37 <!-- L:a12:LN-GWO:off-origin:10D:5000x10 --> at $D = 10$.

At exploratory profiles LN does win on this group, but less than on the origin group (Table 15). There are wins in the profiles with up to 100 × 500: at 10 × 5000 on 1 to 4 functions, at 25 × 2000 on up to 4, at 50 × 1000 on up to 4 and at 100 × 500 on up to 2. They are mostly at $D \ge 30$. From 200 × 250 onward there is at most 1 win per dimension. LN also loses on this group at many profile and dimension pairs, for example 0/4/5 <!-- L:wtl:LN-GWO:off-origin:20D:100x500 --> at $D = 20$ and 100 × 500, and 0/5/4 <!-- L:wtl:LN-GWO:off-origin:120D:2000x25 --> at $D = 120$ and 2000 × 25. The median $\hat{A}_{12}$ at 10 × 5000 is 0.2 <!-- L:a12:LN-GWO:off-origin:20D:10x5000 --> at $D = 20$ and 0.75 <!-- L:a12:LN-GWO:off-origin:120D:10x5000 --> at $D = 120$.

Summed over dimensions, LN against GWO on the off-origin group is 16/28/10 <!-- L:wtl-sum:LN-GWO:off-origin:10x5000 --> at 10 × 5000 and 13/31/10 <!-- L:wtl-sum:LN-GWO:off-origin:25x2000 --> at 25 × 2000, a net gain (wins minus losses) of 6 and 3 against 54 and 51 on the origin group (59/48/5 <!-- L:wtl-sum:LN-GWO:origin:10x5000 --> and 57/49/6 <!-- L:wtl-sum:LN-GWO:origin:25x2000 -->), and the net is negative from 50 × 1000 on. The off-origin group is therefore a weak exception to the origin pattern, with few wins. On the shifted suite and CEC2014 the net is negative in every profile, and it is negative on the solvable engineering problems too (ledger ids `wtl-sum:LN-GWO:<group>:<profile>`).

**Table 15.** Off-origin group, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 1/7/1 <!-- L:wtl:LN-GWO:off-origin:10D:10x5000 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:10D:25x2000 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:10D:50x1000 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:10D:100x500 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:10D:200x250 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:10D:250x200 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:10D:500x100 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:10D:1000x50 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:10D:2000x25 --> | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:10D:5000x10 --> |
| $20$ | 2/3/4 <!-- L:wtl:LN-GWO:off-origin:20D:10x5000 --> | 1/5/3 <!-- L:wtl:LN-GWO:off-origin:20D:25x2000 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:20D:50x1000 --> | 0/4/5 <!-- L:wtl:LN-GWO:off-origin:20D:100x500 --> | 0/4/5 <!-- L:wtl:LN-GWO:off-origin:20D:200x250 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:20D:250x200 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:20D:500x100 --> | 0/4/5 <!-- L:wtl:LN-GWO:off-origin:20D:1000x50 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:20D:2000x25 --> | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:20D:5000x10 --> |
| $30$ | 3/4/2 <!-- L:wtl:LN-GWO:off-origin:30D:10x5000 --> | 2/6/1 <!-- L:wtl:LN-GWO:off-origin:30D:25x2000 --> | 1/5/3 <!-- L:wtl:LN-GWO:off-origin:30D:50x1000 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:30D:100x500 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:30D:200x250 --> | 0/4/5 <!-- L:wtl:LN-GWO:off-origin:30D:250x200 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:30D:500x100 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:30D:1000x50 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:30D:2000x25 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:30D:5000x10 --> |
| $50$ | 2/6/1 <!-- L:wtl:LN-GWO:off-origin:50D:10x5000 --> | 4/1/4 <!-- L:wtl:LN-GWO:off-origin:50D:25x2000 --> | 3/5/1 <!-- L:wtl:LN-GWO:off-origin:50D:50x1000 --> | 2/6/1 <!-- L:wtl:LN-GWO:off-origin:50D:100x500 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:50D:200x250 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:50D:250x200 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:50D:500x100 --> | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:50D:1000x50 --> | 0/9/0 <!-- L:wtl:LN-GWO:off-origin:50D:2000x25 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:50D:5000x10 --> |
| $80$ | 4/4/1 <!-- L:wtl:LN-GWO:off-origin:80D:10x5000 --> | 3/5/1 <!-- L:wtl:LN-GWO:off-origin:80D:25x2000 --> | 3/4/2 <!-- L:wtl:LN-GWO:off-origin:80D:50x1000 --> | 2/6/1 <!-- L:wtl:LN-GWO:off-origin:80D:100x500 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:80D:200x250 --> | 1/5/3 <!-- L:wtl:LN-GWO:off-origin:80D:250x200 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:80D:500x100 --> | 1/6/2 <!-- L:wtl:LN-GWO:off-origin:80D:1000x50 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:80D:2000x25 --> | 0/8/1 <!-- L:wtl:LN-GWO:off-origin:80D:5000x10 --> |
| $120$ | 4/4/1 <!-- L:wtl:LN-GWO:off-origin:120D:10x5000 --> | 3/6/0 <!-- L:wtl:LN-GWO:off-origin:120D:25x2000 --> | 4/2/3 <!-- L:wtl:LN-GWO:off-origin:120D:50x1000 --> | 2/4/3 <!-- L:wtl:LN-GWO:off-origin:120D:100x500 --> | 1/6/2 <!-- L:wtl:LN-GWO:off-origin:120D:200x250 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:120D:250x200 --> | 0/7/2 <!-- L:wtl:LN-GWO:off-origin:120D:500x100 --> | 0/6/3 <!-- L:wtl:LN-GWO:off-origin:120D:1000x50 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:120D:2000x25 --> | 0/5/4 <!-- L:wtl:LN-GWO:off-origin:120D:5000x10 --> |


#### 5.2.3 Unverified and noisy groups

The unverified group (38 cells without the degenerate ones) is the set of functions whose stated $f^*$ the library's own optimum does not confirm. The noisy group (12 cells) has Quartic and XinSheYang01. Neither is used as evidence about search quality; both are reported so that nothing is left out. Table 16 gives the confirmatory profile.

**Table 16.** Unverified and noisy groups at 5000 × 10, LN vs GWO: W/T/L per dimension. Unverified has 8, 8, 6, 6, 5 and 5 cells at $D = 10$ to 120 and noisy has 2 at each dimension. The degenerate Mishra07 cells are excluded.

| $D$ | Unverified: LN vs GWO | Noisy: LN vs GWO |
|---|---|---|
| $10$ | 0/7/1 <!-- L:wtl:LN-GWO:unverified:10D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:10D:5000x10 --> |
| $20$ | 0/7/1 <!-- L:wtl:LN-GWO:unverified:20D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:20D:5000x10 --> |
| $30$ | 0/6/0 <!-- L:wtl:LN-GWO:unverified:30D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:30D:5000x10 --> |
| $50$ | 0/4/2 <!-- L:wtl:LN-GWO:unverified:50D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:50D:5000x10 --> |
| $80$ | 0/4/1 <!-- L:wtl:LN-GWO:unverified:80D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:80D:5000x10 --> |
| $120$ | 0/3/2 <!-- L:wtl:LN-GWO:unverified:120D:5000x10 --> | 0/2/0 <!-- L:wtl:LN-GWO:noisy:120D:5000x10 --> |


On the unverified group LN has no win in any dimension and profile (ledger ids `wtl:LN-GWO:unverified:<D>:<profile>`; no win in any profile, for example 0/36/2 <!-- L:wtl-sum:LN-GWO:unverified:10x5000 --> at 10 × 5000 and 0/31/7 <!-- L:wtl-sum:LN-GWO:unverified:5000x10 --> at 5000 × 10). On the noisy group LN against GWO has wins in the profiles with few epochs, up to 50 × 1000 (for example 2/0/0 <!-- L:wtl:LN-GWO:noisy:50D:10x5000 --> at $D = 50$ and 10 × 5000), and ties or an occasional loss elsewhere. Section 6.2 says why this group is not evidence.

### 5.3 CEC2014

CEC2014 has 30 functions at five dimensions, 150 cells <!-- L:count:cells:cec -->. The functions are shifted, and most are also rotated. Table 17 gives the confirmatory profile.

**Table 17.** CEC2014 at 5000 × 10, LN vs GWO: W/T/L per dimension (30 functions).

| $D$ | LN vs GWO |
|---|---|
| $10$ | 0/26/4 <!-- L:wtl:LN-GWO:cec:10D:5000x10 --> |
| $20$ | 0/29/1 <!-- L:wtl:LN-GWO:cec:20D:5000x10 --> |
| $30$ | 1/26/3 <!-- L:wtl:LN-GWO:cec:30D:5000x10 --> |
| $50$ | 1/25/4 <!-- L:wtl:LN-GWO:cec:50D:5000x10 --> |
| $100$ | 0/23/7 <!-- L:wtl:LN-GWO:cec:100D:5000x10 --> |


At 5000 × 10 LN has two wins against GWO in the whole suite: one at $D = 30$ and one at $D = 50$. It loses on 1 to 7 functions per dimension, the most at $D = 100$ (0/23/7 <!-- L:wtl:LN-GWO:cec:100D:5000x10 -->).

Across the exploratory profiles (Table 18) LN's wins are few. The most is 3 functions, at $D = 30$ and 25 × 2000 and at $D = 100$ at 10 × 5000 and 25 × 2000. At $D = 100$ it loses on 7 to 12 functions from 100 × 500 onward (for example 1/17/12 <!-- L:wtl:LN-GWO:cec:100D:200x250 --> at 200 × 250).

**Table 18.** CEC2014, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 0/27/3 <!-- L:wtl:LN-GWO:cec:10D:10x5000 --> | 0/25/5 <!-- L:wtl:LN-GWO:cec:10D:25x2000 --> | 1/24/5 <!-- L:wtl:LN-GWO:cec:10D:50x1000 --> | 0/27/3 <!-- L:wtl:LN-GWO:cec:10D:100x500 --> | 0/27/3 <!-- L:wtl:LN-GWO:cec:10D:200x250 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:10D:250x200 --> | 0/29/1 <!-- L:wtl:LN-GWO:cec:10D:500x100 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:10D:1000x50 --> | 0/29/1 <!-- L:wtl:LN-GWO:cec:10D:2000x25 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:10D:5000x10 --> |
| $20$ | 0/26/4 <!-- L:wtl:LN-GWO:cec:20D:10x5000 --> | 1/25/4 <!-- L:wtl:LN-GWO:cec:20D:25x2000 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:20D:50x1000 --> | 1/22/7 <!-- L:wtl:LN-GWO:cec:20D:100x500 --> | 1/24/5 <!-- L:wtl:LN-GWO:cec:20D:200x250 --> | 0/25/5 <!-- L:wtl:LN-GWO:cec:20D:250x200 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:20D:500x100 --> | 0/27/3 <!-- L:wtl:LN-GWO:cec:20D:1000x50 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:20D:2000x25 --> | 0/29/1 <!-- L:wtl:LN-GWO:cec:20D:5000x10 --> |
| $30$ | 1/27/2 <!-- L:wtl:LN-GWO:cec:30D:10x5000 --> | 3/23/4 <!-- L:wtl:LN-GWO:cec:30D:25x2000 --> | 1/26/3 <!-- L:wtl:LN-GWO:cec:30D:50x1000 --> | 1/24/5 <!-- L:wtl:LN-GWO:cec:30D:100x500 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:30D:200x250 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:30D:250x200 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:30D:500x100 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:30D:1000x50 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:30D:2000x25 --> | 1/26/3 <!-- L:wtl:LN-GWO:cec:30D:5000x10 --> |
| $50$ | 1/27/2 <!-- L:wtl:LN-GWO:cec:50D:10x5000 --> | 2/24/4 <!-- L:wtl:LN-GWO:cec:50D:25x2000 --> | 1/21/8 <!-- L:wtl:LN-GWO:cec:50D:50x1000 --> | 1/22/7 <!-- L:wtl:LN-GWO:cec:50D:100x500 --> | 1/25/4 <!-- L:wtl:LN-GWO:cec:50D:200x250 --> | 0/28/2 <!-- L:wtl:LN-GWO:cec:50D:250x200 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:50D:500x100 --> | 0/27/3 <!-- L:wtl:LN-GWO:cec:50D:1000x50 --> | 0/26/4 <!-- L:wtl:LN-GWO:cec:50D:2000x25 --> | 1/25/4 <!-- L:wtl:LN-GWO:cec:50D:5000x10 --> |
| $100$ | 3/26/1 <!-- L:wtl:LN-GWO:cec:100D:10x5000 --> | 3/23/4 <!-- L:wtl:LN-GWO:cec:100D:25x2000 --> | 2/22/6 <!-- L:wtl:LN-GWO:cec:100D:50x1000 --> | 1/18/11 <!-- L:wtl:LN-GWO:cec:100D:100x500 --> | 1/17/12 <!-- L:wtl:LN-GWO:cec:100D:200x250 --> | 1/17/12 <!-- L:wtl:LN-GWO:cec:100D:250x200 --> | 1/19/10 <!-- L:wtl:LN-GWO:cec:100D:500x100 --> | 1/20/9 <!-- L:wtl:LN-GWO:cec:100D:1000x50 --> | 0/22/8 <!-- L:wtl:LN-GWO:cec:100D:2000x25 --> | 0/23/7 <!-- L:wtl:LN-GWO:cec:100D:5000x10 --> |


### 5.4 Engineering problems

The engineering suite has 20 problems <!-- L:count:cells:eng -->, each with a fixed dimension, and so one block per profile and no per-dimension table. As described in Section 4.1.4 the 20 split after the sweep into 15 solvable problems and 5 that were never feasible for either algorithm at any profile: BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D, SCPP_5D <!-- L:eng:never-feasible -->. A solvable problem has at least one feasible run somewhere, and can still be infeasible for both algorithms at a given profile. Pairs with an infeasible run are compared by the exact sign test on per-seed lexicographic comparisons (feasible before infeasible, then objective, then violation). The five never-feasible problems are compared only by violation. Section 5.7 gives the sensitivity of these outcomes to the tolerance for equality constraints.

*The 15 solvable problems.* Table 19 lists every problem at 5000 × 10 with the feasibility rate of each algorithm and the outcome of LN vs GWO. Table 20 gives the W/T/L over the 15 and over the 5 for all profiles.

**Table 19.** Engineering problems at 5000 × 10: feasibility rate (%) of LN and GWO, and the outcome of LN vs GWO (W, T or L, LN's side). The first 15 rows are solvable problems; the last 5 are never feasible (rates are 0 by definition, and the outcomes there compare violation only).

| Problem, $D$ | Feas. LN | Feas. GWO | LN vs GWO |
|---|---|---|---|
| CCSDP 3D | 100.0 <!-- L:succ:LNGWO:Enoppy_CCSDP_3D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_CCSDP_3D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_CCSDP_3D:5000x10 --> |
| HPP 9D | 6.7 <!-- L:succ:LNGWO:Enoppy_HPP_9D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_HPP_9D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_HPP_9D:5000x10 --> |
| MDCBDP 5D | 100.0 <!-- L:succ:LNGWO:Enoppy_MDCBDP_5D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_MDCBDP_5D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_MDCBDP_5D:5000x10 --> |
| MPBP 10D | 100.0 <!-- L:succ:LNGWO:Enoppy_MPBP_10D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_MPBP_10D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_MPBP_10D:5000x10 --> |
| ODIRSP 14D | 93.3 <!-- L:succ:LNGWO:Enoppy_ODIRSP_14D:5000x10 --> | 80.0 <!-- L:succ:GWO:Enoppy_ODIRSP_14D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_ODIRSP_14D:5000x10 --> |
| OOAUP 7D | 20.0 <!-- L:succ:LNGWO:Enoppy_OOAUP_7D:5000x10 --> | 46.7 <!-- L:succ:GWO:Enoppy_OOAUP_7D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_OOAUP_7D:5000x10 --> |
| PGTDOP 9D | 100.0 <!-- L:succ:LNGWO:Enoppy_PGTDOP_9D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_PGTDOP_9D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_PGTDOP_9D:5000x10 --> |
| PS01P 2D | 100.0 <!-- L:succ:LNGWO:Enoppy_PS01P_2D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_PS01P_2D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_PS01P_2D:5000x10 --> |
| PS02P 7D | 100.0 <!-- L:succ:LNGWO:Enoppy_PS02P_7D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_PS02P_7D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_PS02P_7D:5000x10 --> |
| PSADP 3D | 0.0 <!-- L:succ:LNGWO:Enoppy_PSADP_3D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_PSADP_3D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_PSADP_3D:5000x10 --> |
| PVDP 4D | 100.0 <!-- L:succ:LNGWO:Enoppy_PVDP_4D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_PVDP_4D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_PVDP_4D:5000x10 --> |
| RNDP 6D | 6.7 <!-- L:succ:LNGWO:Enoppy_RNDP_6D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_RNDP_6D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_RNDP_6D:5000x10 --> |
| TBTDP 2D | 100.0 <!-- L:succ:LNGWO:Enoppy_TBTDP_2D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_TBTDP_2D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_TBTDP_2D:5000x10 --> |
| WBDP 4D | 100.0 <!-- L:succ:LNGWO:Enoppy_WBDP_4D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_WBDP_4D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_WBDP_4D:5000x10 --> |
| WMSRP 7D | 100.0 <!-- L:succ:LNGWO:Enoppy_WMSRP_7D:5000x10 --> | 100.0 <!-- L:succ:GWO:Enoppy_WMSRP_7D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_WMSRP_7D:5000x10 --> |
| BPSP 38D | 0.0 <!-- L:succ:LNGWO:Enoppy_BPSP_38D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_BPSP_38D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_BPSP_38D:5000x10 --> |
| HENDC1P 9D | 0.0 <!-- L:succ:LNGWO:Enoppy_HENDC1P_9D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_HENDC1P_9D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_HENDC1P_9D:5000x10 --> |
| HENDC2P 11D | 0.0 <!-- L:succ:LNGWO:Enoppy_HENDC2P_11D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_HENDC2P_11D:5000x10 --> | L <!-- L:outcome:LN-GWO:Enoppy_HENDC2P_11D:5000x10 --> |
| PINBNSP 48D | 0.0 <!-- L:succ:LNGWO:Enoppy_PINBNSP_48D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_PINBNSP_48D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_PINBNSP_48D:5000x10 --> |
| SCPP 5D | 0.0 <!-- L:succ:LNGWO:Enoppy_SCPP_5D:5000x10 --> | 0.0 <!-- L:succ:GWO:Enoppy_SCPP_5D:5000x10 --> | T <!-- L:outcome:LN-GWO:Enoppy_SCPP_5D:5000x10 --> |


**Table 20.** Engineering at the ten profiles: W/T/L over the 15 solvable problems and over the 5 never-feasible problems, for LN vs GWO. Never-feasible problems are compared by violation.

| Profile | 15 solvable: LN vs GWO | 5 never feasible: LN vs GWO |
|---|---|---|
| 10 × 5000 | 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:10x5000 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:10x5000 --> |
| 25 × 2000 | 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:25x2000 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:25x2000 --> |
| 50 × 1000 | 0/10/5 <!-- L:wtl:LN-GWO:eng-solvable:fixed:50x1000 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:50x1000 --> |
| 100 × 500 | 0/10/5 <!-- L:wtl:LN-GWO:eng-solvable:fixed:100x500 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:100x500 --> |
| 200 × 250 | 0/7/8 <!-- L:wtl:LN-GWO:eng-solvable:fixed:200x250 --> | 0/2/3 <!-- L:wtl:LN-GWO:eng-never:fixed:200x250 --> |
| 250 × 200 | 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:250x200 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:250x200 --> |
| 500 × 100 | 0/10/5 <!-- L:wtl:LN-GWO:eng-solvable:fixed:500x100 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:500x100 --> |
| 1000 × 50 | 0/8/7 <!-- L:wtl:LN-GWO:eng-solvable:fixed:1000x50 --> | 0/3/2 <!-- L:wtl:LN-GWO:eng-never:fixed:1000x50 --> |
| 2000 × 25 | 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:2000x25 --> | 0/4/1 <!-- L:wtl:LN-GWO:eng-never:fixed:2000x25 --> |
| 5000 × 10 | 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:5000x10 --> | 0/4/1 <!-- L:wtl:LN-GWO:eng-never:fixed:5000x10 --> |


LN has no win against GWO in any profile, on the solvable problems or on the never-feasible ones (Table 20). On the solvable problems it loses on 5 to 8 problems per profile, and 0/9/6 <!-- L:wtl:LN-GWO:eng-solvable:fixed:5000x10 --> at 5000 × 10. At the confirmatory profile the six losses are CCSDP, MDCBDP, PS01P, TBTDP, WBDP and WMSRP (the outcomes in Table 19), and all six have a feasibility rate of 100 for both algorithms, so at this profile the losses are differences in the objective. At other profiles a loss can also come from feasibility: ODIRSP at 50 × 1000 is a loss with a feasibility rate of 80.0% <!-- L:succ:LNGWO:Enoppy_ODIRSP_14D:50x1000 --> for LN against 86.7% <!-- L:succ:GWO:Enoppy_ODIRSP_14D:50x1000 --> for GWO. They are small in size: for example the median penalized value of WBDP is 1.679 <!-- L:err:LNGWO:Enoppy_WBDP_4D:5000x10 --> for LN and 1.672 <!-- L:err:GWO:Enoppy_WBDP_4D:5000x10 --> for GWO, and for CCSDP 0.01276 <!-- L:err:LNGWO:Enoppy_CCSDP_3D:5000x10 --> and 0.01272 <!-- L:err:GWO:Enoppy_CCSDP_3D:5000x10 -->. The median $\hat{A}_{12}$ of LN against GWO on the solvable problems is 0.24 <!-- L:a12:LN-GWO:eng-solvable:fixed:5000x10 --> at 5000 × 10 and 0.23 <!-- L:a12:LN-GWO:eng-solvable:fixed:10x5000 --> at 10 × 5000. On the never-feasible problems LN loses on 1 to 3 problems per profile. LN has no win on them in any profile.

*Feasibility rates.* Table 21 gives the mean feasibility rate over the 15 solvable problems, by algorithm and profile. The rates differ by a few points. At 5000 × 10 LN and GWO have the same rate (75.1% <!-- L:feas:LNGWO:5000x10 --> and 75.1% <!-- L:feas:GWO:5000x10 -->). LN's rate is below GWO's in seven profiles and above it in two (200 × 250 and 500 × 100). The rates are descriptive and untested. At 5000 × 10 the LN-GWO differences in Table 20 therefore come from the objective values on problems that both algorithms solve, and the mean feasibility rate does not carry them. At problem level the rates do differ at 5000 × 10: ODIRSP is 93.3% <!-- L:succ:LNGWO:Enoppy_ODIRSP_14D:5000x10 --> for LN and 80.0% <!-- L:succ:GWO:Enoppy_ODIRSP_14D:5000x10 --> for GWO, and OOAUP is 20.0% <!-- L:succ:LNGWO:Enoppy_OOAUP_7D:5000x10 --> against 46.7% <!-- L:succ:GWO:Enoppy_OOAUP_7D:5000x10 -->. HPP and RNDP are feasible only for LN (6.7% <!-- L:succ:LNGWO:Enoppy_HPP_9D:5000x10 --> for LN against 0.0% <!-- L:succ:GWO:Enoppy_HPP_9D:5000x10 --> for GWO on HPP), and PSADP is infeasible for both.

**Table 21.** Mean feasibility rate (%) over the 15 solvable problems, by algorithm and profile.

| Profile | LN | GWO |
|---|---|---|
| 10 × 5000 | 74.2 <!-- L:feas:LNGWO:10x5000 --> | 76.4 <!-- L:feas:GWO:10x5000 --> |
| 25 × 2000 | 75.6 <!-- L:feas:LNGWO:25x2000 --> | 77.8 <!-- L:feas:GWO:25x2000 --> |
| 50 × 1000 | 76.9 <!-- L:feas:LNGWO:50x1000 --> | 78.7 <!-- L:feas:GWO:50x1000 --> |
| 100 × 500 | 74.7 <!-- L:feas:LNGWO:100x500 --> | 78.2 <!-- L:feas:GWO:100x500 --> |
| 200 × 250 | 78.7 <!-- L:feas:LNGWO:200x250 --> | 77.3 <!-- L:feas:GWO:200x250 --> |
| 250 × 200 | 77.3 <!-- L:feas:LNGWO:250x200 --> | 78.2 <!-- L:feas:GWO:250x200 --> |
| 500 × 100 | 80.9 <!-- L:feas:LNGWO:500x100 --> | 78.2 <!-- L:feas:GWO:500x100 --> |
| 1000 × 50 | 77.3 <!-- L:feas:LNGWO:1000x50 --> | 78.7 <!-- L:feas:GWO:1000x50 --> |
| 2000 × 25 | 77.3 <!-- L:feas:LNGWO:2000x25 --> | 79.6 <!-- L:feas:GWO:2000x25 --> |
| 5000 × 10 | 75.1 <!-- L:feas:LNGWO:5000x10 --> | 75.1 <!-- L:feas:GWO:5000x10 --> |


### 5.5 Overview of LN against GWO

Figure 3 puts the LN-GWO results of Sections 5.1 to 5.4 side by side, one dimension and one profile per cell.

![Wins minus losses of GWO_LN against GWO (Holm) per dimension and profile, in five panels: origin group, off-origin group, shifted suite, CEC2014 and the 15 solvable engineering problems. The number in a cell is wins minus losses, and the color is that number divided by the number of problems in the cell, from red (all losses) to blue (all wins).](figures/fig_outcomes.png){width=100%}

**Figure 3.** Outcomes of LN against GWO. The horizontal ticks give the profile as $E \times N$ (epochs $\times$ population); the confirmatory column 5000 × 10 is outlined. A hatched "=" marks a cell in which every problem is tied, and a printed 0 marks a cell in which wins and losses balance. The unverified, noisy and degenerate groups and the five never-feasible engineering problems are not shown. Blue marks the origin group in the profiles with few epochs, at every dimension (+2 to +4 at $D = 10$, more at $D \ge 20$). Blue also appears in the off-origin group at $D \ge 80$ with few epochs, in the shifted suite at $D = 120$ and 25 × 2000 (+4), and in CEC2014 at $D = 100$ and 10 × 5000 (+2). Red covers most of the remaining cells and all of the engineering panel.

Over all ten profiles LN against GWO has 214/792/114 <!-- L:wtl-sum:LN-GWO:origin:all --> on origin functions, 49/357/134 <!-- L:wtl-sum:LN-GWO:off-origin:all --> off-origin, 8/521/131 <!-- L:wtl-sum:LN-GWO:shifted:all --> on shifted functions, 31/1250/219 <!-- L:wtl-sum:LN-GWO:cec:all --> on CEC2014 and 0/90/60 <!-- L:wtl-sum:LN-GWO:eng-solvable:all --> on the solvable engineering problems (Table S1 gives every profile).

### 5.6 Convergence

Figure 4 shows the mean best error over the 15 runs at $D = 30$ and 5000 × 10, for four cells: Ackley01 without and with a shift, shifted Rastrigin, and CEC2014 F10 (shifted Schwefel). They are means because the sweep stores only per-epoch means (Section 4.4). The curves are therefore not medians, and a mean can differ from what the median-based tests see.

![Mean best error over 15 runs against evaluations at $D = 30$ and profile 5000 × 10 for GWO_LN and GWO, on Ackley01 (unshifted), shifted Ackley01, shifted Rastrigin and CEC2014 F10 (shifted Schwefel, $f^* = 1000$). The vertical axes are logarithmic.](figures/fig_convergence.png){width=100%}

**Figure 4.** Convergence curves. These are means. The Holm outcomes of LN vs GWO in the four cells are: Ackley01 unshifted T <!-- L:outcome:LN-GWO:Opfunu_Ackley01_30D:5000x10 -->; shifted Ackley01 T <!-- L:outcome:LN-GWO:Shifted_Opfunu_Ackley01_30D:5000x10 -->; shifted Rastrigin L <!-- L:outcome:LN-GWO:Shifted_Opfunu_Rastrigin_30D:5000x10 -->; CEC2014 F10 T <!-- L:outcome:LN-GWO:CEC14_F10: Shifted Schwefel’s Function_30D:5000x10 -->. A W means that LN wins.

On unshifted Ackley01 LN and GWO fall below the success threshold in the first few thousand evaluations (the mean curves reach about 1e-15, 1.776e-15 <!-- L:err:LNGWO:Opfunu_Ackley01_30D:5000x10 --> for LN, before the floor of Section 4.4 is applied) and their curves coincide: both have a success rate of 100.0% <!-- L:succ:LNGWO:Opfunu_Ackley01_30D:5000x10 --> and 100.0% <!-- L:succ:GWO:Opfunu_Ackley01_30D:5000x10 -->, and the pair is a tie. In the three other cells no algorithm reaches the threshold in any run (success rate 0.0% <!-- L:succ:GWO:Shifted_Opfunu_Ackley01_30D:5000x10 --> for GWO on shifted Ackley01). LN's mean curve ends below GWO's on shifted Ackley01 and above it on shifted Rastrigin and F10, while the tests give T for shifted Ackley01 and F10 and L for Rastrigin. On F10 the mean curve of GWO ends visibly below that of LN, yet the Holm outcome is a tie; the median final errors are 2922.0 <!-- L:err:LNGWO:CEC14_F10: Shifted Schwefel’s Function_30D:5000x10 --> for LN and 2235.0 <!-- L:err:GWO:CEC14_F10: Shifted Schwefel’s Function_30D:5000x10 --> for GWO. The Holm family of this block holds 30 functions, so the threshold for a single function is strict, and 15 runs have limited power.

### 5.7 Tie classes and tolerance sensitivity

*Tie classes.* A tie in LN vs GWO is classed as a ceiling tie when both algorithms reach $f^*$ in all 15 runs (100% success), as floor-like when both have 0% success and the $\hat{A}_{12}$ of the pair lies within 0.1 of 0.5, and as unresolved otherwise. Floor-like is a proxy: it says that both algorithms end far from $f^*$ at a similar level, and the registered floor rule of the replication compared final errors with the best value of the initial population and classified no tie as floor, so it does not settle the question (Section 5.8). Table 22 gives the classes at the two extreme profiles.

**Table 22.** Tie classes of LN vs GWO (ceiling / floor-like / unresolved of the ties) at 10 × 5000 and at 5000 × 10, by group.

| Group | 10 × 5000 | 5000 × 10 |
|---|---|---|
| Origin | 7 ceiling / 14 floor-like / 27 unresolved of 48 ties <!-- L:tieclass:LN-GWO:origin:10x5000 --> | 68 ceiling / 5 floor-like / 29 unresolved of 102 ties <!-- L:tieclass:LN-GWO:origin:5000x10 --> |
| Off-origin | 1 ceiling / 11 floor-like / 16 unresolved of 28 ties <!-- L:tieclass:LN-GWO:off-origin:10x5000 --> | 2 ceiling / 13 floor-like / 31 unresolved of 46 ties <!-- L:tieclass:LN-GWO:off-origin:5000x10 --> |
| Shifted | 1 ceiling / 34 floor-like / 23 unresolved of 58 ties <!-- L:tieclass:LN-GWO:shifted:10x5000 --> | 0 ceiling / 30 floor-like / 30 unresolved of 60 ties <!-- L:tieclass:LN-GWO:shifted:5000x10 --> |
| CEC2014 | 0 ceiling / 68 floor-like / 65 unresolved of 133 ties <!-- L:tieclass:LN-GWO:cec:10x5000 --> | 0 ceiling / 50 floor-like / 79 unresolved of 129 ties <!-- L:tieclass:LN-GWO:cec:5000x10 --> |


At 5000 × 10 the origin group holds 68 of 102 ties <!-- L:ceiling:LN-GWO:origin:5000x10 --> ceiling ties, and the shifted suite and CEC2014 hold none (0 ceiling / 30 floor-like / 30 unresolved of 60 ties <!-- L:tieclass:LN-GWO:shifted:5000x10 -->). In the shifted suite at 10 × 5000, 1 ceiling / 34 floor-like / 23 unresolved of 58 ties <!-- L:tieclass:LN-GWO:shifted:10x5000 -->. Over the four groups, all profiles and all dimensions the ceiling ties are 460 of 2920 ties <!-- L:ceiling:LN-GWO:evidence:all -->. The count including the unverified, noisy and degenerate groups is 495 of 3362 ties <!-- L:ceiling:LN-GWO:all -->.

*Tolerance for equality constraints.* The analysis calls a run feasible at a violation of at most 1e-6, while the search tolerance for equalities is 1e-4 (Section 4.6). Recomputing feasibility at 1e-4 changes 0 of 200 <!-- L:tol:changed:LN-GWO --> LN-against-GWO engineering outcomes. LN against GWO over all profiles is then 0/121/79 <!-- L:tol:LN-GWO:eng:cv1e-4 -->, identical to the main analysis. The never-feasible set of the two algorithms at this tolerance is BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D <!-- L:tol:never-feasible:cv1e-4:LN-GWO -->, because SCPP becomes solvable. The split of Section 4.1.4 therefore depends on the tolerance. We report this as a threat to validity (Section 6.6), together with the change from the Wilcoxon test to the sign test for pairs with an infeasible run (Section 4.5).

### 5.8 Pre-registered replication (v3 Part A)

Part A of the registration of Section 4.7 repeats the matched comparison on the 8 functions at six dimensions, which gives 48 cells per version, in three versions: unshifted, shifted with fresh shift vectors and fresh seeds, and unshifted with the box translated by 0.3 of its width (moved bounds). It runs at 10 × 5000 (primary), 100 × 500 and 5000 × 10 with 30 <!-- L:v3:runs-per-cell --> runs per cell, where the sweep had 15. Holm families have 8 functions on every side, against 11 to 38 in the sweep, so the W/T/L counts of this section are not compared with those of Sections 5.1 to 5.4. The registered contrast is $\Delta$, the $\hat{A}_{12}$ of LN against GWO on the unshifted version minus the same on the other version, per cell. Table 23 gives the registered tests.

**Table 23.** Registered tests of Part A (LN vs GWO). P1 and S1 are one-sided sign tests of $\Delta > 0$ (unshifted minus shifted) over 48 cells with zeros dropped, and S1 is Holm-corrected over its two profiles. S2 is a two-sided sign test of $\Delta'$ (unshifted minus moved bounds).

| Test | Profile | Result |
|---|---|---|
| P1 (primary) | 10 × 5000 | Δ > 0 in 48 of 48 cells, median Δ 0.448, one-sided p = 3.55e-15 <!-- L:v3:P1:10x5000 --> |
| S1 | 100 × 500 | Δ > 0 in 41 of 48 cells, Holm-adjusted p = 6.24e-07 <!-- L:v3:S1:100x500 --> |
| S1 | 5000 × 10 | Δ > 0 in 27 of 48 cells, p = 0.235 <!-- L:v3:S1:5000x10 --> |
| S2 (moved bounds) | 10 × 5000 | Δ′ > 0 in 44 of 48 cells, 2 below and 2 zero, median Δ′ 0.145, two-sided p = 3.08e-11 <!-- L:v3:S2:10x5000 --> |

*P1.* The primary test rejects H0 (Table 23). The advantage of LN over GWO is larger on the unshifted version than on the shifted one in every one of the 48 cells, so the drop on shifting is confirmed on fresh shift vectors, fresh seeds and 30 runs.

*S1.* At 100 × 500 the test rejects after the Holm correction (Table 23). S1 does not reject at 5000 × 10 (descriptively, there is no gain at that profile: 3/40/5 <!-- L:v3:wtl-sum:LN-GWO:unshifted:5000x10 -->, median $\hat{A}_{12}$ 0.5 <!-- L:v3:a12:LN-GWO:unshifted:5000x10 -->, so there is nothing to lose on shifting).

*S2.* The registration declared: "$\Delta' > 0$, i.e. the gain vanishes: the gain follows the box centre and the initial-population mean." S2 rejects with $\Delta' > 0$; the registered reading for this direction is that the gain follows the box centre and the initial-population mean. (Post hoc: the gain is reduced, not removed — 36/9/3 <!-- L:v3:wtl-sum:LN-GWO:moved:10x5000 --> vs 39/9/0 <!-- L:v3:wtl-sum:LN-GWO:unshifted:10x5000 -->, median $\hat{A}_{12}$ 0.75 <!-- L:v3:a12:LN-GWO:moved:10x5000 --> vs 0.92 <!-- L:v3:a12:LN-GWO:unshifted:10x5000 --> — a case the registered readings, "persists" or "vanishes", did not anticipate.) Table 24 gives the figures. As an interpretation, we do not choose between the two explanations.

*Exploratory distance check (post hoc, not registered).* The mean per-coordinate distance of the optimum from the center of the box, as a fraction of the width, is 0.318 <!-- L:v3:dist-centre:moved --> for the moved version and 0.199 <!-- L:v3:dist-centre:shifted --> for the shifted version. The moved optimum is farther from the center yet keeps most of the gain, so distance from the center alone cannot explain the drop on shifting. This is consistent with the coordinate-origin term of equation (11) (Section 3), which is untested because no ablation was run.

The analysis script is frozen by a hash chain of three versions (the original, one with the mGWO pairs removed per Amendment 2, and one with a display-only formatting fix), recorded in `analyze_v3.sha256` and documented in the post-data notes. No test or rule changed between them.

**Table 24.** LN vs GWO in Part A, per version and profile: W/T/L summed over the six dimensions (Holm over the 8 functions), median $\hat{A}_{12}$ over the 48 cells, number of cells whose bootstrap 95% interval of $\hat{A}_{12}$ excludes 0.5, and tie classes (ceiling / floor / unresolved). Table S2 gives the per-dimension counts.

| Version | Profile | W/T/L | Median $\hat{A}_{12}$ | CI excludes 0.5 | Ties: ceiling / floor / unresolved |
|---|---|---|---|---|---|
| Unshifted | 10 × 5000 | 39/9/0 <!-- L:v3:wtl-sum:LN-GWO:unshifted:10x5000 --> | 0.92 <!-- L:v3:a12:LN-GWO:unshifted:10x5000 --> | 41 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:unshifted:10x5000 --> | 1 ceiling / 0 floor / 8 unresolved of 9 ties <!-- L:v3:tieclass:LN-GWO:unshifted:10x5000 --> |
| Unshifted | 100 × 500 | 21/22/5 <!-- L:v3:wtl-sum:LN-GWO:unshifted:100x500 --> | 0.62 <!-- L:v3:a12:LN-GWO:unshifted:100x500 --> | 28 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:unshifted:100x500 --> | 11 ceiling / 0 floor / 11 unresolved of 22 ties <!-- L:v3:tieclass:LN-GWO:unshifted:100x500 --> |
| Unshifted | 5000 × 10 | 3/40/5 <!-- L:v3:wtl-sum:LN-GWO:unshifted:5000x10 --> | 0.5 <!-- L:v3:a12:LN-GWO:unshifted:5000x10 --> | 11 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:unshifted:5000x10 --> | 22 ceiling / 0 floor / 18 unresolved of 40 ties <!-- L:v3:tieclass:LN-GWO:unshifted:5000x10 --> |
| Shifted | 10 × 5000 | 4/34/10 <!-- L:v3:wtl-sum:LN-GWO:shifted:10x5000 --> | 0.44 <!-- L:v3:a12:LN-GWO:shifted:10x5000 --> | 14 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:shifted:10x5000 --> | 0 ceiling / 0 floor / 34 unresolved of 34 ties <!-- L:v3:tieclass:LN-GWO:shifted:10x5000 --> |
| Shifted | 100 × 500 | 1/18/29 <!-- L:v3:wtl-sum:LN-GWO:shifted:100x500 --> | 0.27 <!-- L:v3:a12:LN-GWO:shifted:100x500 --> | 37 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:shifted:100x500 --> | 0 ceiling / 0 floor / 18 unresolved of 18 ties <!-- L:v3:tieclass:LN-GWO:shifted:100x500 --> |
| Shifted | 5000 × 10 | 0/44/4 <!-- L:v3:wtl-sum:LN-GWO:shifted:5000x10 --> | 0.46 <!-- L:v3:a12:LN-GWO:shifted:5000x10 --> | 7 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:shifted:5000x10 --> | 0 ceiling / 0 floor / 44 unresolved of 44 ties <!-- L:v3:tieclass:LN-GWO:shifted:5000x10 --> |
| Moved bounds | 10 × 5000 | 36/9/3 <!-- L:v3:wtl-sum:LN-GWO:moved:10x5000 --> | 0.75 <!-- L:v3:a12:LN-GWO:moved:10x5000 --> | 37 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:moved:10x5000 --> | 1 ceiling / 0 floor / 8 unresolved of 9 ties <!-- L:v3:tieclass:LN-GWO:moved:10x5000 --> |
| Moved bounds | 100 × 500 | 23/20/5 <!-- L:v3:wtl-sum:LN-GWO:moved:100x500 --> | 0.62 <!-- L:v3:a12:LN-GWO:moved:100x500 --> | 29 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:moved:100x500 --> | 12 ceiling / 0 floor / 8 unresolved of 20 ties <!-- L:v3:tieclass:LN-GWO:moved:100x500 --> |
| Moved bounds | 5000 × 10 | 3/40/5 <!-- L:v3:wtl-sum:LN-GWO:moved:5000x10 --> | 0.5 <!-- L:v3:a12:LN-GWO:moved:5000x10 --> | 12 of 48 <!-- L:v3:ci-excludes-half:LN-GWO:moved:5000x10 --> | 17 ceiling / 0 floor / 23 unresolved of 40 ties <!-- L:v3:tieclass:LN-GWO:moved:5000x10 --> |


*Ties.* At 5000 × 10 the unshifted version has 22 ceiling / 0 floor / 18 unresolved of 40 ties <!-- L:v3:tieclass:LN-GWO:unshifted:5000x10 --> and the moved version 17 ceiling / 0 floor / 23 unresolved of 40 ties <!-- L:v3:tieclass:LN-GWO:moved:5000x10 -->, while the shifted version has 0 ceiling / 0 floor / 44 unresolved of 44 ties <!-- L:v3:tieclass:LN-GWO:shifted:5000x10 -->. The registered floor rule classified no tie as floor. It is uninformative by construction under greedy replacement: it can fire only if at least half the runs never get better, and all runs end strictly below their initial best. It does not test the floor concern, which stays open (Section 5.7).

The sign of a registered-analysis outcome follows the median paired difference, and when that median is 0 and the test is significant it follows $\hat{A}_{12}$. This rule was not specified in the registration. In the 196 significant LN–GWO cells the median paired difference is never 0, so the rule's fallback to $\hat{A}_{12}$ is never used for the tables of this paper.

### 5.9 Hypothesis outcomes

Table 25 states what each hypothesis of Table 1 receives from the evidence above.

**Table 25.** Outcomes of the hypotheses of Table 1 and of the design expectation.

| Hypothesis | Outcome | Basis |
|---|---|---|
| Design expectation: GWO_LN lowers the final error of GWO | Not supported at the confirmatory profile: no significant win in any suite at any $D$ except two CEC2014 cells, and no win after the global Holm correction (0/373/24 of 397 <!-- L:global-holm:LN-GWO:evidence:5000x10 -->) | Tables 10 to 18, Section 5 intro |
| H1: LN changes the final error relative to GWO | Supported: at 5000 × 10 almost all significant differences go against GWO_LN; across exploratory profiles they go both ways; the timing and late-exploitation part is untested | Tables 10 to 18, S1 |
| H2: LN's gains persist when the optimum is shifted | Not supported (exploratory in the sweep; confirmed at 10 × 5000 and 100 × 500 by the pre-registered replication, P1 and S1). S1 does not reject at 5000 × 10 (descriptively, there is no gain at that profile: 3/40/5 <!-- L:v3:wtl-sum:LN-GWO:unshifted:5000x10 -->, median A12 0.5 <!-- L:v3:a12:LN-GWO:unshifted:5000x10 -->). In the sweep, origin group 59/48/5 <!-- L:wtl-sum:LN-GWO:origin:10x5000 --> against shifted suite 1/58/7 <!-- L:wtl-sum:LN-GWO:shifted:10x5000 --> at 10 × 5000. S2 rejects with $\Delta' > 0$; the registered reading for this direction is that the gain follows the box centre and the initial-population mean. (Post hoc: the gain is reduced, not removed — 36/9/3 <!-- L:v3:wtl-sum:LN-GWO:moved:10x5000 --> vs 39/9/0 <!-- L:v3:wtl-sum:LN-GWO:unshifted:10x5000 -->, median $\hat{A}_{12}$ 0.75 <!-- L:v3:a12:LN-GWO:moved:10x5000 --> vs 0.92 <!-- L:v3:a12:LN-GWO:unshifted:10x5000 --> — a case the registered readings, "persists" or "vanishes", did not anticipate.) As an interpretation, the control does not identify the cause | Tables 8, 9, 11, 23 and 24, Figure 3 |
| H3: direction and size depend on profile and $D$ | Consistent with the data (descriptive; no profile × algorithm test; exploratory) | Tables 11, 13, 15 and 18, Figure 3 |
| H4: on engineering problems LN differs from GWO | Supported, against LN: no win in any profile and several losses. At 5000 × 10 the differences are in the objective and mean feasibility is equal | Tables 19 to 21, Section 5.7 |

<!--
Open markers and assumptions (05_results.md):
- Scope (2026-12-10, after all data): the paper compares GWO_LN with GWO only; ILSMGWO, I-GWO, the Friedman tests and Part B are not reported (Section 4.7, Scope). 4550 tests and 99 sign tests are the LN-GWO counts; the ledger ids count:tests:LN-GWO, count:signtests:LN-GWO, tol:changed:LN-GWO and tol:never-feasible:cv1e-4:LN-GWO now exist and are resolved from the ledger by placeholder.
- Every number carries a ledger id except derived constants: 45 and 48 (cells), 2 and 49 (sums of the five group ids at 5000x10 in Table S1), 54, 51 (net wins minus losses), 6 and 3, ranges quoted from tables.
- Figures: fig_outcomes is Figure 3, fig_convergence is Figure 4 (Figures 1 and 2 are in Sections 3 and 4). Tables 8 to 25 continue after Table 7 of Section 4. Tables S1 and S2 are in 09_supplementary_tables.md.
- Floor-like ties are a proxy (both 0% success and A12 within 0.1 of 0.5); the v3 floor rule classified no tie as floor (uninformative by construction under greedy replacement), so the proxy stays and Gate-3 finding 7 stays open.
- Holm family of the matched table checked against tests.csv: the matched outcomes equal the tests.csv outcomes for the same problem, dimension, profile and pair.
- Derived in 5.8: 'every one of the 48 cells' is delta>0 = 48 of 48 (v3:P1:10x5000); v3 W/T/L are not compared with v2 (families of 8 versus 11 to 38).
-->
