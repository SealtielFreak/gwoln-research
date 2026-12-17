## Abstract

GWO_LN (GWOLN) modifies the Grey Wolf Optimizer in two operators. It replaces the linear decay of the control parameter $a$ with the schedule $a(e) = 2\bigl(1 - (e/E)^{\ln(\max(e,2))}\bigr)$, and it couples the coefficient $\mathbf{C}$ to it as $\mathbf{C} = a\,\mathbf{r}_2$. Algebraically, the schedule's shape depends on the iteration budget $E$, so two splits of the same evaluation budget run different schedules. We compare GWO_LN with a GWO baseline that applies the same greedy replacement, on 14 analytical functions at seven dimensions from 10 to 500. A budget of about $5\times10^4$ evaluations is split six ways between iterations and population, with 30 runs per instance and Wilcoxon tests Holm-corrected within each dimension. GWO_LN is not uniformly better, and the direction of the difference depends on the split and the dimension. The longest-run split is balanced. The next two mostly tie, with GWO ahead more often as the dimension grows. With very short runs and large populations, GWO_LN has lower final error on most, mainly origin-centered, functions, but often neither algorithm converges, and the largest-population split spends about 10% more evaluations. On ShiftedAckley, the only shifted function, GWO_LN is better in 7 of 42 split–dimension cells and worse in 18, including dimension 10 in every split. In the base split both algorithms solve the origin-centered Ackley function but not its shifted copy, which indicates a bias toward the origin or domain center that GWO_LN does not remove. We outline a protocol, not yet run, for CEC suites, ablation and state-of-the-art comparators.

*Index Terms*—Grey wolf optimizer, control-parameter schedule, fixed-budget benchmarking, population size, center bias, nonparametric statistical tests.

<!--
NEEDS markers in this file: none.

Assumptions:
- Word count of the abstract paragraph is about 250 (target <= 250); recount after any edit.
- ShiftedAckley 7/42 better, 18 worse, worse at D = 10 in every split: L:X-shifted-summary (primary).
- "about 10% more evaluations": L:X-nfe-budgets (55,000 vs 50,010).
- "The longest-run split is balanced" follows the Section 5.4 robustness checks (5000x10 primary 12/68/11; every variant has a small loss surplus). "The next two mostly tie, with GWO ahead more often as the dimension grows" summarises 1000x50 and 500x100 (Section 5.1); only 500x100 D500 passes the sign test on counts.
- "often neither algorithm converges": 10x5000 at D >= 30 and 50x1000 at D >= 120 (Section 5.1).
- "In the base split both algorithms solve the origin-centered Ackley function" refers to the 5000x10 split; omitted from the sentence for length.
- American spelling in prose.
- The baseline is described as "a GWO baseline that applies the same greedy replacement" per BRIEF Decisions.
- No numbers beyond ledger values and the schedule formula.
-->
