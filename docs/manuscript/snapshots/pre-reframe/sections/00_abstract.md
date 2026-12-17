---
title: "Revisiting the Control Schedule of the Grey Wolf Optimizer: A Fixed-Budget Comparison on Shifted, CEC2014 and Engineering Problems"
---

## Abstract

GWO_LN (GWOLN) replaces the linear decrease of the control parameter $a$ in the Grey Wolf Optimizer with a nonlinear schedule and scales the coefficient $\mathbf{C}$ by $a$. We compare it with GWO (with greedy replacement) and with ILSMGWO, a comparator with a translation-equivariant update. Each algorithm gets exactly 50000 <!-- L:count:nfe --> evaluations and 15 <!-- L:count:trials-per-cell --> paired runs per problem, split between epochs and population in ten ways, on unshifted analytical functions, shifted functions, CEC2014 and 20 engineering problems <!-- L:count:cells:eng -->. Each dimension is analysed separately with exact paired Wilcoxon tests (exact sign test for engineering pairs with infeasible runs), Holm correction, the Vargha–Delaney $\hat{A}_{12}$ and Friedman tests with the Iman–Davenport correction. The profile $5000 \times 10$ is confirmatory but was chosen on earlier data; nine are exploratory. At $5000 \times 10$, GWO_LN is significantly worse than GWO in 49 cells <!-- L:wtl-sum:LN-GWO:origin:5000x10 --><!-- L:wtl-sum:LN-GWO:off-origin:5000x10 --><!-- L:wtl-sum:LN-GWO:shifted:5000x10 --><!-- L:wtl-sum:LN-GWO:cec:5000x10 --><!-- L:wtl-sum:LN-GWO:eng-solvable:5000x10 --> and better in 2 <!-- L:wtl-sum:LN-GWO:cec:5000x10 -->, summed over five groups and dimensions. Gains appear only in exploratory profiles with few epochs, mainly on origin-centred functions. On 8 functions present both unshifted and shifted, LN against GWO at $10 \times 5000$ is 36/12/0 <!-- L:matched:LN-GWO:unshifted:all:10x5000 --> unshifted and 1/41/6 <!-- L:matched:LN-GWO:shifted:all:10x5000 --> shifted (summed over dimensions), and the drop recurs in the four profiles with the fewest epochs. GWO_LN has no engineering win in any profile. ILSMGWO beats both on shifted, off-origin and CEC2014 functions in most profiles, including $5000 \times 10$, and is worse on origin-centred and noisy functions. The mechanism is untested (no ablation), and we do not claim that GWO_LN improves GWO in general.

*Index Terms*—Grey wolf optimizer, control-parameter schedule, fixed-budget benchmarking, shifted functions, center bias, nonparametric statistical tests.

<!--
NEEDS markers in this file: none.
Derived constants: 49 and 2 (sums of five group ids at 5000x10), 8 matched functions, profile names, "ten" profiles, "four" low-epoch profiles (Table 9).
Numbers come from ledger ids in Section 5; sums over D are labelled as such.
-->
