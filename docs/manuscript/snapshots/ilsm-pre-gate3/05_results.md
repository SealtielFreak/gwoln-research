## 5. Results: ILSMGWO vs GWO

This section compares ILSMGWO with GWO (with greedy replacement) at an equal budget of 50000 <!-- L:count:nfe --> evaluations, one suite and one dimension at a time, and answers RQ1 and RQ2. A cell of a W/T/L table counts the problems of one suite (or one optimum-location group) at one dimension and one budget profile on which ILSMGWO is significantly better (W), not distinguishable (T) or significantly worse (L) than GWO. The decision is a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) on the 30 <!-- L:count:trials --> runs paired by seed, with Holm's correction (Holm, 1979) applied within each suite, dimension and profile at $\alpha = 0.05$. The counts are always taken from ILSMGWO's side. A tie is a test outcome: it covers true equality, differences the test cannot resolve with 30 runs, and cases in which both algorithms reach $f^*$ in every run. The last of these are reported separately as ceiling ties (Section 5.3 and Table 5.7). A count given without a dimension (a row marked "summary", or a sum over profiles) adds cells of different dimensions. It describes the tables and is not a test, and no claim below rests on a summary alone. The comparison runs 4430 <!-- L:count:tests:main --> tests in all: 66 <!-- L:count:problems:shifted --> shifted problems (11 functions at six dimensions), 150 <!-- L:count:problems:cec --> CEC2014 problems, 207 <!-- L:count:problems:math --> unshifted function–dimension cells and 20 <!-- L:count:problems:eng --> engineering problems, each at ten profiles.

The effect size is the Vargha–Delaney $\hat{A}_{12}$ (Vargha & Delaney, 2000). It estimates the probability that a run of ILSMGWO ends with a lower error than a run of GWO, counting ties as one half, so values above 0.5 favour ILSMGWO. It is computed on the two samples as if they were independent, next to a paired test, and a mean of $\hat{A}_{12}$ over tests is descriptive only. Per-cell medians are in the ledger (`a12:main:<suite>:<D>:<profile>`).

These analyses are exploratory. ILSMGWO became the focus after the data had first been inspected (Section 4), so no profile is treated as primary and all ten are reported alike. The Holm correction is not applied across profiles or suites, so an isolated cell is weak evidence. The W/T/L tables below carry no bold. Appendix A gives the per-problem results with significant winners in bold, and Section 5.7 points to it.

### 5.1 Shifted functions

The shifted suite comes first because it removes the optimum from the origin (Section 4). It has 11 functions at each of six dimensions. Tables 5.1 and 5.2 give the W/T/L counts per dimension at all ten profiles, split by profile only for width.

**Table 5.1. Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.**

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| $10$ | 10/1/0 <!-- L:wtl:main:shifted:10D:10x5000 --> | 10/1/0 <!-- L:wtl:main:shifted:10D:25x2000 --> | 11/0/0 <!-- L:wtl:main:shifted:10D:50x1000 --> | 11/0/0 <!-- L:wtl:main:shifted:10D:100x500 --> | 11/0/0 <!-- L:wtl:main:shifted:10D:200x250 --> |
| $20$ | 4/7/0 <!-- L:wtl:main:shifted:20D:10x5000 --> | 10/1/0 <!-- L:wtl:main:shifted:20D:25x2000 --> | 10/1/0 <!-- L:wtl:main:shifted:20D:50x1000 --> | 11/0/0 <!-- L:wtl:main:shifted:20D:100x500 --> | 11/0/0 <!-- L:wtl:main:shifted:20D:200x250 --> |
| $30$ | 1/8/2 <!-- L:wtl:main:shifted:30D:10x5000 --> | 10/0/1 <!-- L:wtl:main:shifted:30D:25x2000 --> | 9/1/1 <!-- L:wtl:main:shifted:30D:50x1000 --> | 8/3/0 <!-- L:wtl:main:shifted:30D:100x500 --> | 9/2/0 <!-- L:wtl:main:shifted:30D:200x250 --> |
| $50$ | 1/2/8 <!-- L:wtl:main:shifted:50D:10x5000 --> | 6/4/1 <!-- L:wtl:main:shifted:50D:25x2000 --> | 8/2/1 <!-- L:wtl:main:shifted:50D:50x1000 --> | 8/1/2 <!-- L:wtl:main:shifted:50D:100x500 --> | 8/1/2 <!-- L:wtl:main:shifted:50D:200x250 --> |
| $80$ | 2/1/8 <!-- L:wtl:main:shifted:80D:10x5000 --> | 0/6/5 <!-- L:wtl:main:shifted:80D:25x2000 --> | 6/3/2 <!-- L:wtl:main:shifted:80D:50x1000 --> | 7/1/3 <!-- L:wtl:main:shifted:80D:100x500 --> | 7/1/3 <!-- L:wtl:main:shifted:80D:200x250 --> |
| $120$ | 1/1/9 <!-- L:wtl:main:shifted:120D:10x5000 --> | 0/2/9 <!-- L:wtl:main:shifted:120D:25x2000 --> | 0/6/5 <!-- L:wtl:main:shifted:120D:50x1000 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:100x500 --> | 7/1/3 <!-- L:wtl:main:shifted:120D:200x250 --> |
| All $D$ (summary) | 19/20/27 <!-- L:wtl-sum:main:shifted:10x5000 --> | 36/14/16 <!-- L:wtl-sum:main:shifted:25x2000 --> | 44/13/9 <!-- L:wtl-sum:main:shifted:50x1000 --> | 52/5/9 <!-- L:wtl-sum:main:shifted:100x500 --> | 53/5/8 <!-- L:wtl-sum:main:shifted:200x250 --> |

**Table 5.2. Shifted functions, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.**

| $D$ | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| $10$ | 11/0/0 <!-- L:wtl:main:shifted:10D:250x200 --> | 8/3/0 <!-- L:wtl:main:shifted:10D:500x100 --> | 6/5/0 <!-- L:wtl:main:shifted:10D:1000x50 --> | 6/4/1 <!-- L:wtl:main:shifted:10D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:10D:5000x10 --> |
| $20$ | 10/1/0 <!-- L:wtl:main:shifted:20D:250x200 --> | 11/0/0 <!-- L:wtl:main:shifted:20D:500x100 --> | 8/3/0 <!-- L:wtl:main:shifted:20D:1000x50 --> | 7/2/2 <!-- L:wtl:main:shifted:20D:2000x25 --> | 7/2/2 <!-- L:wtl:main:shifted:20D:5000x10 --> |
| $30$ | 9/2/0 <!-- L:wtl:main:shifted:30D:250x200 --> | 8/3/0 <!-- L:wtl:main:shifted:30D:500x100 --> | 7/3/1 <!-- L:wtl:main:shifted:30D:1000x50 --> | 7/1/3 <!-- L:wtl:main:shifted:30D:2000x25 --> | 8/0/3 <!-- L:wtl:main:shifted:30D:5000x10 --> |
| $50$ | 8/0/3 <!-- L:wtl:main:shifted:50D:250x200 --> | 7/1/3 <!-- L:wtl:main:shifted:50D:500x100 --> | 7/1/3 <!-- L:wtl:main:shifted:50D:1000x50 --> | 7/0/4 <!-- L:wtl:main:shifted:50D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:50D:5000x10 --> |
| $80$ | 8/1/2 <!-- L:wtl:main:shifted:80D:250x200 --> | 7/1/3 <!-- L:wtl:main:shifted:80D:500x100 --> | 7/0/4 <!-- L:wtl:main:shifted:80D:1000x50 --> | 7/0/4 <!-- L:wtl:main:shifted:80D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:80D:5000x10 --> |
| $120$ | 7/0/4 <!-- L:wtl:main:shifted:120D:250x200 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:500x100 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:1000x50 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:2000x25 --> | 7/0/4 <!-- L:wtl:main:shifted:120D:5000x10 --> |
| All $D$ (summary) | 53/4/9 <!-- L:wtl-sum:main:shifted:250x200 --> | 48/8/10 <!-- L:wtl-sum:main:shifted:500x100 --> | 42/12/12 <!-- L:wtl-sum:main:shifted:1000x50 --> | 41/7/18 <!-- L:wtl-sum:main:shifted:2000x25 --> | 43/2/21 <!-- L:wtl-sum:main:shifted:5000x10 --> |

ILSMGWO wins more functions than it loses in most dimension–profile cells. At 10 and 20 dimensions this holds at every profile, although at 5000 × 10 and $D = 10$ four functions are still lost (7/0/4 <!-- L:wtl:main:shifted:10D:5000x10 -->). The sums over dimensions are 52/5/9 <!-- L:wtl-sum:main:shifted:100x500 --> at 100 × 500 and 43/2/21 <!-- L:wtl-sum:main:shifted:5000x10 --> at 5000 × 10. Over all dimensions and profiles the summary is 431/90/139 <!-- L:wtl-sum:main:shifted:all -->, with a mean $\hat{A}_{12}$ of 0.712 <!-- L:a12-mean:main:shifted:all -->.

The losses have a clear location. They sit at high dimension with few epochs. At 10 × 5000 the count is 1/8/2 <!-- L:wtl:main:shifted:30D:10x5000 --> at $D = 30$, and the counts are 1/2/8 <!-- L:wtl:main:shifted:50D:10x5000 --> at $D = 50$, 2/1/8 <!-- L:wtl:main:shifted:80D:10x5000 --> at $D = 80$ and 1/1/9 <!-- L:wtl:main:shifted:120D:10x5000 --> at $D = 120$, and the sum over dimensions at this profile is 19/20/27 <!-- L:wtl-sum:main:shifted:10x5000 -->. At 25 × 2000 the same pattern appears at $D = 80$ (0/6/5 <!-- L:wtl:main:shifted:80D:25x2000 -->) and $D = 120$ (0/2/9 <!-- L:wtl:main:shifted:120D:25x2000 -->). At 50 × 1000 it is limited to $D = 120$ (0/6/5 <!-- L:wtl:main:shifted:120D:50x1000 -->). From 100 × 500 onward ILSMGWO has more wins than losses at every dimension from 10 to 120. At the long-epoch profiles it nevertheless loses functions: the count at 5000 × 10 is 7/0/4 <!-- L:wtl:main:shifted:50D:5000x10 --> at 50, 7/0/4 <!-- L:wtl:main:shifted:80D:5000x10 --> at 80 and 7/0/4 <!-- L:wtl:main:shifted:120D:5000x10 --> at 120 dimensions, so four functions are lost at each of these dimensions. Whether the same four functions are lost can be read from Tables A1–A60 in Appendix A. We did not tabulate it here.

Ties are rare on the shifted suite. Of all the tied cells over the ten profiles, only 1 of 90 <!-- L:ceiling:main:shifted:all --> has both arms at $f^*$ in every run, so nearly all shifted ties are inconclusive rather than saturated.

### 5.2 CEC2014

The CEC2014 suite has 30 functions at each of five dimensions, with the shifted and rotated definitions of the suite and $f^* = 100k$ for function $k$. Tables 5.3 and 5.4 follow the layout of Section 5.1.

**Table 5.3. CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.**

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| $10$ | 10/19/1 <!-- L:wtl:main:cec:10D:10x5000 --> | 11/19/0 <!-- L:wtl:main:cec:10D:25x2000 --> | 12/16/2 <!-- L:wtl:main:cec:10D:50x1000 --> | 14/15/1 <!-- L:wtl:main:cec:10D:100x500 --> | 15/13/2 <!-- L:wtl:main:cec:10D:200x250 --> |
| $20$ | 12/14/4 <!-- L:wtl:main:cec:20D:10x5000 --> | 14/14/2 <!-- L:wtl:main:cec:20D:25x2000 --> | 15/11/4 <!-- L:wtl:main:cec:20D:50x1000 --> | 13/14/3 <!-- L:wtl:main:cec:20D:100x500 --> | 15/10/5 <!-- L:wtl:main:cec:20D:200x250 --> |
| $30$ | 10/17/3 <!-- L:wtl:main:cec:30D:10x5000 --> | 11/15/4 <!-- L:wtl:main:cec:30D:25x2000 --> | 15/9/6 <!-- L:wtl:main:cec:30D:50x1000 --> | 16/7/7 <!-- L:wtl:main:cec:30D:100x500 --> | 16/8/6 <!-- L:wtl:main:cec:30D:200x250 --> |
| $50$ | 7/14/9 <!-- L:wtl:main:cec:50D:10x5000 --> | 12/11/7 <!-- L:wtl:main:cec:50D:25x2000 --> | 14/10/6 <!-- L:wtl:main:cec:50D:50x1000 --> | 14/9/7 <!-- L:wtl:main:cec:50D:100x500 --> | 16/8/6 <!-- L:wtl:main:cec:50D:200x250 --> |
| $100$ | 2/14/14 <!-- L:wtl:main:cec:100D:10x5000 --> | 5/14/11 <!-- L:wtl:main:cec:100D:25x2000 --> | 11/10/9 <!-- L:wtl:main:cec:100D:50x1000 --> | 14/8/8 <!-- L:wtl:main:cec:100D:100x500 --> | 17/4/9 <!-- L:wtl:main:cec:100D:200x250 --> |
| All $D$ (summary) | 41/78/31 <!-- L:wtl-sum:main:cec:10x5000 --> | 53/73/24 <!-- L:wtl-sum:main:cec:25x2000 --> | 67/56/27 <!-- L:wtl-sum:main:cec:50x1000 --> | 71/53/26 <!-- L:wtl-sum:main:cec:100x500 --> | 79/43/28 <!-- L:wtl-sum:main:cec:200x250 --> |

**Table 5.4. CEC2014, ILSMGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.**

| $D$ | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| $10$ | 13/14/3 <!-- L:wtl:main:cec:10D:250x200 --> | 11/15/4 <!-- L:wtl:main:cec:10D:500x100 --> | 9/17/4 <!-- L:wtl:main:cec:10D:1000x50 --> | 11/13/6 <!-- L:wtl:main:cec:10D:2000x25 --> | 8/14/8 <!-- L:wtl:main:cec:10D:5000x10 --> |
| $20$ | 14/12/4 <!-- L:wtl:main:cec:20D:250x200 --> | 16/9/5 <!-- L:wtl:main:cec:20D:500x100 --> | 15/10/5 <!-- L:wtl:main:cec:20D:1000x50 --> | 15/10/5 <!-- L:wtl:main:cec:20D:2000x25 --> | 14/7/9 <!-- L:wtl:main:cec:20D:5000x10 --> |
| $30$ | 16/9/5 <!-- L:wtl:main:cec:30D:250x200 --> | 16/9/5 <!-- L:wtl:main:cec:30D:500x100 --> | 15/9/6 <!-- L:wtl:main:cec:30D:1000x50 --> | 14/11/5 <!-- L:wtl:main:cec:30D:2000x25 --> | 14/8/8 <!-- L:wtl:main:cec:30D:5000x10 --> |
| $50$ | 16/8/6 <!-- L:wtl:main:cec:50D:250x200 --> | 15/9/6 <!-- L:wtl:main:cec:50D:500x100 --> | 16/7/7 <!-- L:wtl:main:cec:50D:1000x50 --> | 16/8/6 <!-- L:wtl:main:cec:50D:2000x25 --> | 15/8/7 <!-- L:wtl:main:cec:50D:5000x10 --> |
| $100$ | 18/4/8 <!-- L:wtl:main:cec:100D:250x200 --> | 18/4/8 <!-- L:wtl:main:cec:100D:500x100 --> | 17/4/9 <!-- L:wtl:main:cec:100D:1000x50 --> | 17/5/8 <!-- L:wtl:main:cec:100D:2000x25 --> | 16/5/9 <!-- L:wtl:main:cec:100D:5000x10 --> |
| All $D$ (summary) | 77/47/26 <!-- L:wtl-sum:main:cec:250x200 --> | 76/46/28 <!-- L:wtl-sum:main:cec:500x100 --> | 72/47/31 <!-- L:wtl-sum:main:cec:1000x50 --> | 73/47/30 <!-- L:wtl-sum:main:cec:2000x25 --> | 67/42/41 <!-- L:wtl-sum:main:cec:5000x10 --> |

As on the shifted suite, ILSMGWO has more wins than losses in most cells. The exceptions are again at the highest dimension with few epochs. At $D = 100$ the counts are 2/14/14 <!-- L:wtl:main:cec:100D:10x5000 --> at 10 × 5000 and 5/14/11 <!-- L:wtl:main:cec:100D:25x2000 --> at 25 × 2000. At $D = 50$ and 10 × 5000 the count is 7/14/9 <!-- L:wtl:main:cec:50D:10x5000 -->, with more losses than wins. At 5000 × 10 the wins and losses are close at $D = 10$ (8/14/8 <!-- L:wtl:main:cec:10D:5000x10 -->) and at $D = 30$ (14/8/8 <!-- L:wtl:main:cec:30D:5000x10 -->). The sum over dimensions is 41/78/31 <!-- L:wtl-sum:main:cec:10x5000 --> at 10 × 5000, 79/43/28 <!-- L:wtl-sum:main:cec:200x250 --> at 200 × 250 and 67/42/41 <!-- L:wtl-sum:main:cec:5000x10 --> at 5000 × 10, and 676/532/292 <!-- L:wtl-sum:main:cec:all --> over all dimensions and profiles (summary, mean $\hat{A}_{12}$ 0.611 <!-- L:a12-mean:main:cec:all -->).

CEC2014 has many ties. None of the tied cells has both arms at $f^*$ in every run (0 of 532 <!-- L:ceiling:main:cec:all -->), so all of them are inconclusive. With 30 runs and this budget, the tie count says that the test could not separate the arms, not that they are equal. The per-function results are in Tables A61–A110.

### 5.3 Unshifted math functions, by location of the optimum

The unshifted math suite (opfunu, 207 function–dimension cells) is split by where the optimum lies (Section 4): at the origin, off the origin with a verified optimum, or with an unverified $f^*$. We report each group at four profiles, one table per group, and per dimension. The group totals over all dimensions and profiles are summaries: 87/443/590 <!-- L:wtl-sum:main:origin:all --> for the origin group, 304/97/139 <!-- L:wtl-sum:main:off-origin:all --> off the origin and 183/186/41 <!-- L:wtl-sum:main:unverified:all --> for unverified optima (the whole suite gives 574/726/770 <!-- L:wtl-sum:main:math-all:all -->).

**Table 5.5a. Unshifted math, origin-centred group, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.**

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 0/19/0 <!-- L:wtl:main:origin:10D:10x5000 --> | 1/17/1 <!-- L:wtl:main:origin:10D:100x500 --> | 2/13/4 <!-- L:wtl:main:origin:10D:1000x50 --> | 2/11/6 <!-- L:wtl:main:origin:10D:5000x10 --> |
| $20$ | 3/12/4 <!-- L:wtl:main:origin:20D:10x5000 --> | 1/11/7 <!-- L:wtl:main:origin:20D:100x500 --> | 2/9/8 <!-- L:wtl:main:origin:20D:1000x50 --> | 2/8/9 <!-- L:wtl:main:origin:20D:5000x10 --> |
| $30$ | 2/10/7 <!-- L:wtl:main:origin:30D:10x5000 --> | 1/10/8 <!-- L:wtl:main:origin:30D:100x500 --> | 2/9/8 <!-- L:wtl:main:origin:30D:1000x50 --> | 1/9/9 <!-- L:wtl:main:origin:30D:5000x10 --> |
| $50$ | 2/4/13 <!-- L:wtl:main:origin:50D:10x5000 --> | 2/3/14 <!-- L:wtl:main:origin:50D:100x500 --> | 1/7/11 <!-- L:wtl:main:origin:50D:1000x50 --> | 1/3/15 <!-- L:wtl:main:origin:50D:5000x10 --> |
| $80$ | 1/4/13 <!-- L:wtl:main:origin:80D:10x5000 --> | 0/2/16 <!-- L:wtl:main:origin:80D:100x500 --> | 1/3/14 <!-- L:wtl:main:origin:80D:1000x50 --> | 2/1/15 <!-- L:wtl:main:origin:80D:5000x10 --> |
| $120$ | 2/5/11 <!-- L:wtl:main:origin:120D:10x5000 --> | 0/2/16 <!-- L:wtl:main:origin:120D:100x500 --> | 1/2/15 <!-- L:wtl:main:origin:120D:1000x50 --> | 2/1/15 <!-- L:wtl:main:origin:120D:5000x10 --> |
| All $D$ (summary) | 10/54/48 <!-- L:wtl-sum:main:origin:10x5000 --> | 5/45/62 <!-- L:wtl-sum:main:origin:100x500 --> | 9/43/60 <!-- L:wtl-sum:main:origin:1000x50 --> | 10/33/69 <!-- L:wtl-sum:main:origin:5000x10 --> |

**Table 5.5b. Unshifted math, off-origin group (verified optimum), ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.**

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 1/8/0 <!-- L:wtl:main:off-origin:10D:10x5000 --> | 5/4/0 <!-- L:wtl:main:off-origin:10D:100x500 --> | 4/3/2 <!-- L:wtl:main:off-origin:10D:1000x50 --> | 3/4/2 <!-- L:wtl:main:off-origin:10D:5000x10 --> |
| $20$ | 5/2/2 <!-- L:wtl:main:off-origin:20D:10x5000 --> | 6/3/0 <!-- L:wtl:main:off-origin:20D:100x500 --> | 7/1/1 <!-- L:wtl:main:off-origin:20D:1000x50 --> | 6/2/1 <!-- L:wtl:main:off-origin:20D:5000x10 --> |
| $30$ | 5/1/3 <!-- L:wtl:main:off-origin:30D:10x5000 --> | 6/1/2 <!-- L:wtl:main:off-origin:30D:100x500 --> | 6/2/1 <!-- L:wtl:main:off-origin:30D:1000x50 --> | 6/2/1 <!-- L:wtl:main:off-origin:30D:5000x10 --> |
| $50$ | 4/0/5 <!-- L:wtl:main:off-origin:50D:10x5000 --> | 6/1/2 <!-- L:wtl:main:off-origin:50D:100x500 --> | 6/1/2 <!-- L:wtl:main:off-origin:50D:1000x50 --> | 3/4/2 <!-- L:wtl:main:off-origin:50D:5000x10 --> |
| $80$ | 4/1/4 <!-- L:wtl:main:off-origin:80D:10x5000 --> | 5/0/4 <!-- L:wtl:main:off-origin:80D:100x500 --> | 6/1/2 <!-- L:wtl:main:off-origin:80D:1000x50 --> | 4/0/5 <!-- L:wtl:main:off-origin:80D:5000x10 --> |
| $120$ | 4/1/4 <!-- L:wtl:main:off-origin:120D:10x5000 --> | 4/0/5 <!-- L:wtl:main:off-origin:120D:100x500 --> | 4/0/5 <!-- L:wtl:main:off-origin:120D:1000x50 --> | 4/0/5 <!-- L:wtl:main:off-origin:120D:5000x10 --> |
| All $D$ (summary) | 23/13/18 <!-- L:wtl-sum:main:off-origin:10x5000 --> | 32/9/13 <!-- L:wtl-sum:main:off-origin:100x500 --> | 33/8/13 <!-- L:wtl-sum:main:off-origin:1000x50 --> | 26/12/16 <!-- L:wtl-sum:main:off-origin:5000x10 --> |

**Table 5.5c. Unshifted math, group with unverified $f^*$, ILSMGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.**

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 2/6/0 <!-- L:wtl:main:unverified:10D:10x5000 --> | 3/5/0 <!-- L:wtl:main:unverified:10D:100x500 --> | 4/3/1 <!-- L:wtl:main:unverified:10D:1000x50 --> | 3/3/2 <!-- L:wtl:main:unverified:10D:5000x10 --> |
| $20$ | 1/6/1 <!-- L:wtl:main:unverified:20D:10x5000 --> | 2/4/2 <!-- L:wtl:main:unverified:20D:100x500 --> | 3/2/3 <!-- L:wtl:main:unverified:20D:1000x50 --> | 3/2/3 <!-- L:wtl:main:unverified:20D:5000x10 --> |
| $30$ | 3/4/0 <!-- L:wtl:main:unverified:30D:10x5000 --> | 3/3/1 <!-- L:wtl:main:unverified:30D:100x500 --> | 3/3/1 <!-- L:wtl:main:unverified:30D:1000x50 --> | 4/1/2 <!-- L:wtl:main:unverified:30D:5000x10 --> |
| $50$ | 3/4/0 <!-- L:wtl:main:unverified:50D:10x5000 --> | 2/4/1 <!-- L:wtl:main:unverified:50D:100x500 --> | 3/4/0 <!-- L:wtl:main:unverified:50D:1000x50 --> | 3/3/1 <!-- L:wtl:main:unverified:50D:5000x10 --> |
| $80$ | 3/3/0 <!-- L:wtl:main:unverified:80D:10x5000 --> | 3/3/0 <!-- L:wtl:main:unverified:80D:100x500 --> | 4/2/0 <!-- L:wtl:main:unverified:80D:1000x50 --> | 4/2/0 <!-- L:wtl:main:unverified:80D:5000x10 --> |
| $120$ | 3/2/0 <!-- L:wtl:main:unverified:120D:10x5000 --> | 4/1/0 <!-- L:wtl:main:unverified:120D:100x500 --> | 4/1/0 <!-- L:wtl:main:unverified:120D:1000x50 --> | 4/1/0 <!-- L:wtl:main:unverified:120D:5000x10 --> |
| All $D$ (summary) | 15/25/1 <!-- L:wtl-sum:main:unverified:10x5000 --> | 17/20/4 <!-- L:wtl-sum:main:unverified:100x500 --> | 21/15/5 <!-- L:wtl-sum:main:unverified:1000x50 --> | 21/12/8 <!-- L:wtl-sum:main:unverified:5000x10 --> |

The losses on the unshifted suite sit in the origin group. At 100 × 500 and $D = 50$ the origin group has 2/3/14 <!-- L:wtl:main:origin:50D:100x500 -->, while the off-origin group has 6/1/2 <!-- L:wtl:main:off-origin:50D:100x500 --> and the unverified group 2/4/1 <!-- L:wtl:main:unverified:50D:100x500 --> at the same dimension and profile. At 5000 × 10 the origin sum is 10/33/69 <!-- L:wtl-sum:main:origin:5000x10 -->. ILSMGWO has more wins than losses in most off-origin and unverified cells, and in almost all origin cells it has more losses than wins. The mean $\hat{A}_{12}$ is 0.284 <!-- L:a12-mean:main:origin:all --> for the origin group and 0.674 <!-- L:a12-mean:main:off-origin:all --> off the origin (descriptive).

Exact-hit rates, the mean percentage of runs that end within $10^{-8}$ of $f^*$ over the cells of a group, show the same split (Table 5.6). Over all dimensions and profiles, GWO reaches the origin optimum in 51.547 % <!-- L:hit:GWO:origin:all --> of the runs and ILSMGWO in 34.431 % <!-- L:hit:ILSMGWO:origin:all -->. Off the origin the order reverses: GWO 3.790 % <!-- L:hit:GWO:off-origin:all --> and ILSMGWO 28.062 % <!-- L:hit:ILSMGWO:off-origin:all -->. At 10 × 5000 the two algorithms are close on the origin group (10.943 % <!-- L:hit:GWO:origin:10x5000 --> for GWO, 11.478 % <!-- L:hit:ILSMGWO:origin:10x5000 --> for ILSMGWO), and GWO's advantage grows with the number of epochs. Off the origin, GWO's rate hardly changes with the profile (from 3.642 % <!-- L:hit:GWO:off-origin:10x5000 --> at 10 × 5000 to 4.012 % <!-- L:hit:GWO:off-origin:5000x10 --> at 5000 × 10).

**Table 5.6. Exact-hit rate (mean percentage of runs within $10^{-8}$ of $f^*$) on the unshifted math cells with a verified optimum, by group and profile. The unverified group has no declared $f^*$ and is not included.**

| Group | Algorithm | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 | All profiles |
|---|---|---|---|---|---|---|
| Origin | GWO | 10.943 <!-- L:hit:GWO:origin:10x5000 --> | 40.912 <!-- L:hit:GWO:origin:100x500 --> | 73.145 <!-- L:hit:GWO:origin:1000x50 --> | 77.799 <!-- L:hit:GWO:origin:5000x10 --> | 51.547 <!-- L:hit:GWO:origin:all --> |
| Origin | ILSMGWO | 11.478 <!-- L:hit:ILSMGWO:origin:10x5000 --> | 33.428 <!-- L:hit:ILSMGWO:origin:100x500 --> | 46.384 <!-- L:hit:ILSMGWO:origin:1000x50 --> | 40.252 <!-- L:hit:ILSMGWO:origin:5000x10 --> | 34.431 <!-- L:hit:ILSMGWO:origin:all --> |
| Off-origin | GWO | 3.642 <!-- L:hit:GWO:off-origin:10x5000 --> | 3.889 <!-- L:hit:GWO:off-origin:100x500 --> | 3.765 <!-- L:hit:GWO:off-origin:1000x50 --> | 4.012 <!-- L:hit:GWO:off-origin:5000x10 --> | 3.790 <!-- L:hit:GWO:off-origin:all --> |
| Off-origin | ILSMGWO | 4.074 <!-- L:hit:ILSMGWO:off-origin:10x5000 --> | 25.309 <!-- L:hit:ILSMGWO:off-origin:100x500 --> | 39.506 <!-- L:hit:ILSMGWO:off-origin:1000x50 --> | 33.704 <!-- L:hit:ILSMGWO:off-origin:5000x10 --> | 28.062 <!-- L:hit:ILSMGWO:off-origin:all --> |

Many origin ties are saturated. Of the origin ties over all profiles, 228 of 443 <!-- L:ceiling:main:origin:all --> have both arms at $f^*$ in every run, against 18 of 97 <!-- L:ceiling:main:off-origin:all --> off the origin and 0 of 186 <!-- L:ceiling:main:unverified:all --> for unverified optima, where no $f^*$ is declared (Table 5.7). A difference in W/T/L between the origin group and the others is therefore partly a difference in how often both algorithms solve the problem.

**Table 5.7. Ceiling ties on the main contrast: of the tied cells, those in which both arms reach $f^*$ within $10^{-8}$ in all 30 runs. Each cell reads "k of n" (k ceiling ties among n tied cells).**

| Suite or group | Tied cells with both arms at $f^*$ in all 30 runs, over all profiles |
|---|---|
| Shifted | 1 of 90 <!-- L:ceiling:main:shifted:all --> |
| CEC2014 | 0 of 532 <!-- L:ceiling:main:cec:all --> |
| Math, origin | 228 of 443 <!-- L:ceiling:main:origin:all --> |
| Math, off-origin | 18 of 97 <!-- L:ceiling:main:off-origin:all --> |
| Math, unverified | 0 of 186 <!-- L:ceiling:main:unverified:all --> |

*A hypothesis for the split (RQ2).* We offer one reading of the origin group and have not tested it. GWO's step toward a leader is $|C X_j - x|$. When a wolf coincides with a leader, $x = X_j$, this becomes $|(C-1)X_j|$, which is zero only when $X_j = 0$ or $C = 1$. A residual step therefore remains whenever the optimum is away from the origin, and it vanishes only at the origin. This is consistent with the origin bias that Niu et al. (2019) report for GWO. It would favour GWO on origin-centred optima and penalise it elsewhere. ILSMGWO's step, $A\,C\,|X_j - x|$, is exactly zero at coincidence. The invariant contrast of Section 6.2 does not support a simple version of this account. It compares the same distance-term change under GWO's linear schedule and a fixed factor of 0.5, and it also loses on the off-origin functions (150/115/275 <!-- L:wtl-sum:invariant:off-origin:all -->, summary). So ILSMGWO's wins off the origin are not explained by removing the residual alone. The schedule and the memory take part in them, and the ablation of Section 6 examines that.

### 5.4 Engineering problems

The engineering suite has 20 <!-- L:count:problems:eng --> distinct problems from the RWCO 2020 set, each at its own dimension (Section 4). Feasibility comes first, as in the ranking rule used for these tests: the 60 runs of a problem are ranked with feasible runs ahead of infeasible ones, and the paired ranks are tested ([[NEEDS-REF: Deb 2000 constraint handling]]). Feasibility first is an analysis rule, not a rule of the search. The search itself minimises the library's penalised objective (Section 4.1.4).

Several problems are never feasible for either algorithm at any profile: Enoppy_BPSP_38D, Enoppy_HENDC1P_9D, Enoppy_HENDC2P_11D, Enoppy_PINBNSP_48D, Enoppy_RobotGripperProblem_5D (duplicate of SCPP), Enoppy_SCPP_5D <!-- L:eng-never:all -->. SCPP and RobotGripperProblem are the same problem in enoppy: RobotGripperProblem is a duplicate of SCPP and is excluded from all tests <!-- L:eng-duplicate -->, which leaves 20 <!-- L:count:problems:eng --> distinct problems. On the never-feasible problems both arms are infeasible in every run, so the outcome there is a tie. At individual profiles the list differs by a problem or two. Three further problems (PDP, PFSP and TRP) are excluded: no run in the sweep found a feasible point on them.

**Table 5.8. Engineering problems, ILSMGWO vs GWO: W/T/L per profile over the 20 problems (each at its own dimension), and the mean feasibility rate over those 20 problems. W/T/L counts are tests; the feasibility rates are descriptive.**

| Profile | ILSMGWO vs GWO, W/T/L (20 problems) | Mean feasibility, ILSMGWO (%) | Mean feasibility, GWO (%) |
|---|---|---|---|
| 10 × 5000 | 9/7/4 <!-- L:wtl-sum:main:eng:10x5000 --> | 57.2 <!-- L:feas-mean:ILSMGWO:10x5000 --> | 57.5 <!-- L:feas-mean:GWO:10x5000 --> |
| 25 × 2000 | 7/10/3 <!-- L:wtl-sum:main:eng:25x2000 --> | 59.3 <!-- L:feas-mean:ILSMGWO:25x2000 --> | 59.0 <!-- L:feas-mean:GWO:25x2000 --> |
| 50 × 1000 | 7/8/5 <!-- L:wtl-sum:main:eng:50x1000 --> | 60.3 <!-- L:feas-mean:ILSMGWO:50x1000 --> | 58.2 <!-- L:feas-mean:GWO:50x1000 --> |
| 100 × 500 | 8/8/4 <!-- L:wtl-sum:main:eng:100x500 --> | 59.8 <!-- L:feas-mean:ILSMGWO:100x500 --> | 59.3 <!-- L:feas-mean:GWO:100x500 --> |
| 200 × 250 | 8/7/5 <!-- L:wtl-sum:main:eng:200x250 --> | 60.3 <!-- L:feas-mean:ILSMGWO:200x250 --> | 59.7 <!-- L:feas-mean:GWO:200x250 --> |
| 250 × 200 | 8/6/6 <!-- L:wtl-sum:main:eng:250x200 --> | 60.0 <!-- L:feas-mean:ILSMGWO:250x200 --> | 59.3 <!-- L:feas-mean:GWO:250x200 --> |
| 500 × 100 | 7/6/7 <!-- L:wtl-sum:main:eng:500x100 --> | 59.5 <!-- L:feas-mean:ILSMGWO:500x100 --> | 59.3 <!-- L:feas-mean:GWO:500x100 --> |
| 1000 × 50 | 7/5/8 <!-- L:wtl-sum:main:eng:1000x50 --> | 59.3 <!-- L:feas-mean:ILSMGWO:1000x50 --> | 59.2 <!-- L:feas-mean:GWO:1000x50 --> |
| 2000 × 25 | 6/5/9 <!-- L:wtl-sum:main:eng:2000x25 --> | 57.5 <!-- L:feas-mean:ILSMGWO:2000x25 --> | 58.2 <!-- L:feas-mean:GWO:2000x25 --> |
| 5000 × 10 | 3/5/12 <!-- L:wtl-sum:main:eng:5000x10 --> | 56.3 <!-- L:feas-mean:ILSMGWO:5000x10 --> | 57.0 <!-- L:feas-mean:GWO:5000x10 --> |

The result depends on the profile, and a level over profiles has no meaning without it. At the short-epoch profile 10 × 5000 the count is 9/7/4 <!-- L:wtl-sum:main:eng:10x5000 -->, with ILSMGWO ahead, and at 25 × 2000 it is 7/10/3 <!-- L:wtl-sum:main:eng:25x2000 -->. The two algorithms are level at 500 × 100 (7/6/7 <!-- L:wtl-sum:main:eng:500x100 -->). At the long-epoch profile 5000 × 10 ILSMGWO is behind: 3/5/12 <!-- L:wtl-sum:main:eng:5000x10 -->. Over all profiles the sum is 70/67/63 <!-- L:wtl-sum:main:eng:all --> (summary, mean $\hat{A}_{12}$ 0.541 <!-- L:a12-mean:main:eng:all -->). The mean feasibility rates of the two algorithms are close at every profile (for instance 57.2 <!-- L:feas-mean:ILSMGWO:10x5000 --> % against 57.5 <!-- L:feas-mean:GWO:10x5000 --> % at 10 × 5000, and 56.3 <!-- L:feas-mean:ILSMGWO:5000x10 --> % against 57.0 <!-- L:feas-mean:GWO:5000x10 --> % at 5000 × 10). The feasibility rates alone therefore do not separate the arms. With only 20 tests per profile the engineering counts are small, and each of them is a single problem.

### 5.5 Convergence and the overview heatmap

Figure 5.1 shows median error against evaluations for four problems at $D = 30$, at two profiles. The four panels are illustrations. They are not a sample, and the tables above carry the claims.

![Figure 5.1. Median error $f - f^*$ against evaluations (logarithmic scale) for ILSMGWO (solid) and GWO (dashed) on shifted Ackley01, shifted Rastrigin, CEC2014 F1 and CEC2014 F10, all at $D = 30$. Upper row: 100 × 500. Lower row: 1000 × 50.](../figures/fig_convergence_ilsm.png)

At 100 × 500, ILSMGWO descends earlier than GWO on the three panels other than CEC2014 F10 and reaches a lower error at the end on the CEC2014 F1 panel. On shifted Ackley01 and Rastrigin, GWO closes most of the gap in the last fifth of the budget. On F10, GWO ends below ILSMGWO. At 1000 × 50, ILSMGWO descends well ahead of GWO on all four problems. On shifted Ackley01, shifted Rastrigin and F10, its curve then flattens, and GWO's median error falls below it near the end of the budget. On F1, ILSMGWO stays below GWO throughout. The early plateau is consistent with a loss of progress late in the run at small populations, which Section 6.3 examines through the success rate. This figure does not test that reading.

Figure 5.2 summarises the W/T/L tables of Sections 5.1 to 5.4 in one picture. Each cell shows the W/T/L counts and is coloured by $(W - L)/(W + T + L)$, blue where ILSMGWO wins more and orange where GWO does.

![Figure 5.2. Overview of the main contrast: W/T/L per dimension (rows) and profile (columns) for the four suites. Colour is $(W-L)/(W+T+L)$: blue where ILSMGWO is better, orange where GWO is better. Engineering has one row, since each problem has its own dimension.](../figures/fig_wtl_heatmap.png)

On the shifted panel the blue is darkest at low dimension and mid profiles, and the orange cells sit in the lower-left corner, at high dimension and few epochs, as Section 5.1 reports. The CEC2014 panel is mostly light blue, with its orange cells in the 100-dimension row at the shortest profiles. The unshifted math panel is light blue at low dimension and turns orange from 50 dimensions on, at nearly every profile. The engineering panel has blue columns at short-epoch profiles and orange ones at the long-epoch end. Read together, the heatmap shows no single profile that favours ILSMGWO on every suite.

### 5.6 Runtime

Table 5.9 gives the mean wall-clock seconds per run, by suite and profile. The figures are descriptive. No test is applied to them, and they are not a controlled timing study.

**Table 5.9. Mean seconds per run (Runtime_s) of GWO and ILSMGWO, by suite and profile, over the problems and dimensions of each suite.**

| Profile | Shifted GWO | Shifted ILSMGWO | CEC2014 GWO | CEC2014 ILSMGWO | Math GWO | Math ILSMGWO | Eng. GWO | Eng. ILSMGWO |
|---|---|---|---|---|---|---|---|---|
| 10 × 5000 | 0.5877 <!-- L:runtime:GWO:shifted:10x5000 --> | 0.5907 <!-- L:runtime:ILSMGWO:shifted:10x5000 --> | 2.0786 <!-- L:runtime:GWO:cec:10x5000 --> | 2.0802 <!-- L:runtime:ILSMGWO:cec:10x5000 --> | 0.4012 <!-- L:runtime:GWO:math:10x5000 --> | 0.4063 <!-- L:runtime:ILSMGWO:math:10x5000 --> | 1.7115 <!-- L:runtime:GWO:eng:10x5000 --> | 1.7291 <!-- L:runtime:ILSMGWO:eng:10x5000 --> |
| 25 × 2000 | 0.6271 <!-- L:runtime:GWO:shifted:25x2000 --> | 0.6310 <!-- L:runtime:ILSMGWO:shifted:25x2000 --> | 2.0826 <!-- L:runtime:GWO:cec:25x2000 --> | 2.0709 <!-- L:runtime:ILSMGWO:cec:25x2000 --> | 0.3910 <!-- L:runtime:GWO:math:25x2000 --> | 0.4011 <!-- L:runtime:ILSMGWO:math:25x2000 --> | 1.7190 <!-- L:runtime:GWO:eng:25x2000 --> | 1.7296 <!-- L:runtime:ILSMGWO:eng:25x2000 --> |
| 50 × 1000 | 0.6130 <!-- L:runtime:GWO:shifted:50x1000 --> | 0.6216 <!-- L:runtime:ILSMGWO:shifted:50x1000 --> | 2.0871 <!-- L:runtime:GWO:cec:50x1000 --> | 2.0806 <!-- L:runtime:ILSMGWO:cec:50x1000 --> | 0.3670 <!-- L:runtime:GWO:math:50x1000 --> | 0.3849 <!-- L:runtime:ILSMGWO:math:50x1000 --> | 1.7316 <!-- L:runtime:GWO:eng:50x1000 --> | 1.7412 <!-- L:runtime:ILSMGWO:eng:50x1000 --> |
| 100 × 500 | 0.5742 <!-- L:runtime:GWO:shifted:100x500 --> | 0.5856 <!-- L:runtime:ILSMGWO:shifted:100x500 --> | 2.0860 <!-- L:runtime:GWO:cec:100x500 --> | 2.0870 <!-- L:runtime:ILSMGWO:cec:100x500 --> | 0.3128 <!-- L:runtime:GWO:math:100x500 --> | 0.3344 <!-- L:runtime:ILSMGWO:math:100x500 --> | 1.7561 <!-- L:runtime:GWO:eng:100x500 --> | 1.7734 <!-- L:runtime:ILSMGWO:eng:100x500 --> |
| 200 × 250 | 0.6247 <!-- L:runtime:GWO:shifted:200x250 --> | 0.6530 <!-- L:runtime:ILSMGWO:shifted:200x250 --> | 2.1291 <!-- L:runtime:GWO:cec:200x250 --> | 2.1276 <!-- L:runtime:ILSMGWO:cec:200x250 --> | 0.3289 <!-- L:runtime:GWO:math:200x250 --> | 0.3633 <!-- L:runtime:ILSMGWO:math:200x250 --> | 1.7875 <!-- L:runtime:GWO:eng:200x250 --> | 1.8397 <!-- L:runtime:ILSMGWO:eng:200x250 --> |
| 250 × 200 | 0.6262 <!-- L:runtime:GWO:shifted:250x200 --> | 0.6542 <!-- L:runtime:ILSMGWO:shifted:250x200 --> | 2.1457 <!-- L:runtime:GWO:cec:250x200 --> | 2.1462 <!-- L:runtime:ILSMGWO:cec:250x200 --> | 0.3224 <!-- L:runtime:GWO:math:250x200 --> | 0.3620 <!-- L:runtime:ILSMGWO:math:250x200 --> | 1.8080 <!-- L:runtime:GWO:eng:250x200 --> | 1.8695 <!-- L:runtime:ILSMGWO:eng:250x200 --> |
| 500 × 100 | 0.6843 <!-- L:runtime:GWO:shifted:500x100 --> | 0.7393 <!-- L:runtime:ILSMGWO:shifted:500x100 --> | 2.2309 <!-- L:runtime:GWO:cec:500x100 --> | 2.2397 <!-- L:runtime:ILSMGWO:cec:500x100 --> | 0.3682 <!-- L:runtime:GWO:math:500x100 --> | 0.4276 <!-- L:runtime:ILSMGWO:math:500x100 --> | 1.8978 <!-- L:runtime:GWO:eng:500x100 --> | 1.9728 <!-- L:runtime:ILSMGWO:eng:500x100 --> |
| 1000 × 50 | 0.8422 <!-- L:runtime:GWO:shifted:1000x50 --> | 0.9372 <!-- L:runtime:ILSMGWO:shifted:1000x50 --> | 2.4158 <!-- L:runtime:GWO:cec:1000x50 --> | 2.4648 <!-- L:runtime:ILSMGWO:cec:1000x50 --> | 0.5143 <!-- L:runtime:GWO:math:1000x50 --> | 0.6138 <!-- L:runtime:ILSMGWO:math:1000x50 --> | 2.0505 <!-- L:runtime:GWO:eng:1000x50 --> | 2.2064 <!-- L:runtime:ILSMGWO:eng:1000x50 --> |
| 2000 × 25 | 1.1448 <!-- L:runtime:GWO:shifted:2000x25 --> | 1.3438 <!-- L:runtime:ILSMGWO:shifted:2000x25 --> | 2.7632 <!-- L:runtime:GWO:cec:2000x25 --> | 2.9026 <!-- L:runtime:ILSMGWO:cec:2000x25 --> | 0.8148 <!-- L:runtime:GWO:math:2000x25 --> | 0.9970 <!-- L:runtime:ILSMGWO:math:2000x25 --> | 2.3665 <!-- L:runtime:GWO:eng:2000x25 --> | 2.6083 <!-- L:runtime:ILSMGWO:eng:2000x25 --> |
| 5000 × 10 | 2.0629 <!-- L:runtime:GWO:shifted:5000x10 --> | 2.5106 <!-- L:runtime:ILSMGWO:shifted:5000x10 --> | 3.7825 <!-- L:runtime:GWO:cec:5000x10 --> | 4.1807 <!-- L:runtime:ILSMGWO:cec:5000x10 --> | 1.6878 <!-- L:runtime:GWO:math:5000x10 --> | 2.0983 <!-- L:runtime:ILSMGWO:math:5000x10 --> | 3.3096 <!-- L:runtime:GWO:eng:5000x10 --> | 3.7610 <!-- L:runtime:ILSMGWO:eng:5000x10 --> |

The two algorithms have similar times at most profiles. For example, on the shifted suite at 100 × 500 GWO takes 0.5742 <!-- L:runtime:GWO:shifted:100x500 --> s and ILSMGWO 0.5856 <!-- L:runtime:ILSMGWO:shifted:100x500 --> s. ILSMGWO is slower at the long-epoch end of the grid: on the shifted suite at 5000 × 10 it takes 2.5106 <!-- L:runtime:ILSMGWO:shifted:5000x10 --> s against 2.0629 <!-- L:runtime:GWO:shifted:5000x10 --> s for GWO, and on CEC2014 at 5000 × 10, 4.1807 <!-- L:runtime:ILSMGWO:cec:5000x10 --> s against 3.7825 <!-- L:runtime:GWO:cec:5000x10 --> s. Both algorithms take longer at the long-epoch end, which is the profile with the most loop iterations. We did not profile the code, so the cause of the difference is not established. Section 3 gives the cost per epoch of the memory update.

### 5.7 Where to find the full results

Appendix A gives the per-problem results of the main contrast, one table per suite, dimension and profile: Tables A1–A60 for the shifted suite, A61–A110 for CEC2014, A111–A170 for the unshifted math suite and A171–A180 for engineering. Each table lists best, median, mean and standard deviation of the error, the Holm-adjusted $p$ value, $\hat{A}_{12}$ and the outcome, with the significant winner in bold. Section 6 turns to the contribution of each component.

<!-- Open markers and assumptions (05_results.md):
- [[NEEDS-REF: Deb 2000 constraint handling]] (Section 5.4), as listed in BRIEF.md.
- Penalty handling resolved in Section 4.1.4.
- Table and figure numbers are section-local labels (Table 5.1 ... 5.9, Figure 5.1, 5.2). Renumber to the global sequence when the sections are assembled; cross-references to "Table 5.7" in the intro paragraph must follow.
- Cross-references assumed to exist: Section 4 (protocol, exploratory-design statement, group definitions, engineering ranking rule), Section 3 (cost per epoch), Section 6.2 and 6.3 (this author's sibling file).
- Wording choices not backed by a ledger id: "most cells" statements were checked against the per-cell ids by script but are qualitative; "four functions are lost at every dimension from 50" restates the three 5000 x 10 ids shown (7/0/4); the exclusion of PDP, PFSP and TRP follows BRIEF.md.
- Engineering mean feasibility is over the 20 tested problems (ledger feas-mean), not the 21.
- Heatmap and convergence descriptions are read from the PNGs; panel selection rule in fig_convergence_ilsm is unknown, so the text calls the panels illustrations.
- Wall-clock timing conditions (machine, load) are not documented in the ledger; the text says only that the times are not a controlled timing study. Check this.
- Runtime means are over all problems and dimensions of a suite, as in the ledger.
-->
