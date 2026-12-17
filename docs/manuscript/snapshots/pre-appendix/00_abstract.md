---
title: "A Coupled Control Schedule for $a$ and $\\mathbf{C}$ in the Grey Wolf Optimizer: A Fixed-Budget Characterization"
---

## Abstract

Relative to a GWO baseline with greedy replacement, GWO_LN (GWOLN) changes two operators of the Grey Wolf Optimizer. It replaces the linear decay of the control parameter $a$ with the schedule $a(e) = 2\bigl(1 - (e/E)^{\ln(\max(e,2))}\bigr)$, and couples the coefficient $\mathbf{C}$ to it as $\mathbf{C} = a\,\mathbf{r}_2$. Algebraically, the schedule's shape depends on the iteration budget $E$, so regimes with nearly equal evaluation budgets run different schedules. We compare the two algorithms on 14 analytical functions at seven dimensions from 10 to 500. A budget of about $5\times10^4$ evaluations is split between iterations and population in six regimes, with 30 runs per instance and Wilcoxon tests Holm-corrected per dimension. GWO_LN is not uniformly better, and the direction of the difference depends on regime and dimension. The longest-run regime is balanced. The next two mostly tie, with GWO ahead more often as the dimension grows. On ShiftedAckley, the only shifted function, GWO_LN is better in 7 of 42 regime–dimension cells and worse in 18, including dimension 10 in every regime. With very short runs and large populations, GWO_LN has lower final error on most, mainly origin-centered, functions, but often neither algorithm converges, and these regimes spend up to about 10% more evaluations. In the longest-run regime both algorithms solve the origin-centered Ackley function but not its shifted copy, which indicates a bias toward the origin or domain center that GWO_LN does not remove. 

*Index Terms*—Grey wolf optimizer, control-parameter schedule, fixed-budget benchmarking, population size, center bias, nonparametric statistical tests.

<!--
NEEDS markers in this file: none.

Assumptions:
- Abstract paragraph: 248 prose words (qa/check_preserved.py count, math excluded); limit <= 250.
- ShiftedAckley 7/42 better, 18 worse, worse at D = 10 in every regime: L:X-shifted-summary (primary).
- "up to about 10% more evaluations": L:X-nfe-budgets (50x1000 51,000 and 10x5000 55,000 vs 50,010 for 5000x10).
- "The longest-run regime is balanced" follows the Section 5.4 robustness checks (5000x10 primary 12/68/11; every variant has a small loss surplus). "The next two mostly tie, with GWO ahead more often as the dimension grows" summarises 1000x50 and 500x100 (Section 5.1); only 500x100 D500 passes the sign test on counts.
- "With very short runs and large populations" refers to 50x1000 and 10x5000; "often neither algorithm converges": 10x5000 at D >= 30 and 50x1000 at D >= 120 (Section 5.1).
- "In the longest-run regime both algorithms solve the origin-centered Ackley function" refers to the 5000x10 reference regime.
- "Relative to a GWO baseline with greedy replacement ... changes two operators": relative to Mirjalili's GWO there are three changes (Sections 2.1, 3.1), and greedy replacement is shared by both algorithms, per BRIEF Decisions.
- Terminology: "regime" for an E x N allocation, as in Sections 04-07.
- American spelling in prose.
- No numbers beyond ledger values and the schedule formula.
-->
