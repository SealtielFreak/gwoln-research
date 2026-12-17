---
title: "How Budget Split and Optimum Location Shape Conclusions About a Grey Wolf Optimizer Variant: An Evaluation at a Fixed Evaluation Budget"
---

## Abstract

We ask how the split of a fixed evaluation budget between epochs and population, and the location of the optimum, change the conclusions one draws about a variant of the Grey Wolf Optimizer. The case study is GWO_LN, designed to lower the final error of GWO through a nonlinear schedule and a scaled $\mathbf{C}$, against GWO and ILSMGWO. Each gets 50000 <!-- L:count:nfe --> evaluations, 15 <!-- L:count:trials-per-cell --> paired runs and ten budget splits on four suites, per dimension. At the confirmatory profile $5000 \times 10$, GWO_LN has no significant win against GWO in any suite at any dimension except two CEC2014 cells, and a global Holm correction gives 0/373/24 of 397 <!-- L:global-holm:LN-GWO:evidence:5000x10 -->. Gains appear only in exploratory profiles with few epochs, mainly on origin-centered functions. A pre-registered replication on 8 matched functions (30 runs) confirms that the gain at $10 \times 5000$ drops on shifting (Δ > 0 in 48 of 48 cells, median Δ 0.448, one-sided p = 3.55e-15 <!-- L:v3:P1:10x5000 -->). The moved-bounds control rejects in the registered direction (the gain follows the box centre and initial population), yet post hoc the gain is reduced, not removed (36/9/3 <!-- L:v3:wtl-sum:LN-GWO:moved:10x5000 --> vs 39/9/0 <!-- L:v3:wtl-sum:LN-GWO:unshifted:10x5000 -->), which the registered readings did not anticipate. ILSMGWO beats both on shifted and CEC2014 functions in most profiles. A pre-registered second variant, I-GWO, also changes sign with the budget split, descriptively, but in the opposite direction and on shifted and CEC2014 functions, so the origin-centered pattern is not reproduced (registered question Q3: False); its fewer updates and midpoint bound repair are confounds that were not tested. No ablation and no state-of-the-art comparator were run.

*Index Terms*—Grey wolf optimizer, control-parameter schedule, fixed-budget benchmarking, shifted functions, center bias, nonparametric statistical tests.

<!--
NEEDS markers in this file: none in the abstract text; the I-GWO variant is reported in Section 5.11.
Derived constants: "two CEC2014 cells", 397 tests, 8 matched functions, "ten" profiles, "four profiles with the fewest epochs" (Table 9).
-->
