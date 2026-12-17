---
title: "ILSMGWO: a translation-invariant grey wolf optimizer with a logarithmic schedule and a success-history memory, evaluated across budget profiles"
---

## Abstract

The Grey Wolf Optimizer (GWO) moves each member toward the mean of three leader pulls, with a linear schedule and fixed random coefficients, and its step keeps a residual that vanishes only at the origin. We propose ILSMGWO, which moves the coefficient $C$ outside the absolute value so that the step is zero at coincidence, uses a logarithmic schedule, and draws two scale factors from a success-history memory with Cauchy sampling. We compare it with GWO (with greedy replacement) at 50000 <!-- L:count:nfe --> evaluations, 30 <!-- L:count:trials --> runs per arm and 10 <!-- L:count:profiles --> epoch-by-population profiles, on shifted functions, CEC2014, unshifted benchmark functions grouped by optimum location, and engineering problems. Tests are paired Wilcoxon signed-rank with Holm correction per dimension and profile. ILSMGWO wins more than it loses on shifted functions (431/90/139 <!-- S:wtl-sum:main:shifted:all -->) and CEC2014 (676/532/292 <!-- S:wtl-sum:main:cec:all -->), except at high dimension with few epochs. On unshifted functions it loses where the optimum is at the origin (87/443/590 <!-- S:wtl-sum:main:origin:all -->) and wins elsewhere (304/97/139 <!-- S:wtl-sum:main:off-origin:all -->). On engineering problems it is ahead at 10 epochs (9/7/4 <!-- S:wtl-sum:main:eng:10x5000 -->) and behind at 5000 (3/5/12 <!-- S:wtl-sum:main:eng:5000x10 -->). An ablation shows complementary components: the invariant move with the log schedule gains at short and mid profiles but loses every shifted test at 5000 epochs (0/0/66 <!-- S:wtl-sum:schedule_only:shifted:5000x10 -->), where the memory is decisive. The study is exploratory, has no state-of-the-art comparator and does not move the bounds of the shifted suite; the explanations offered are hypotheses.

*Index Terms*—grey wolf optimizer, translation invariance, success-history memory, parameter adaptation, ablation study, budget profiles, benchmarking.

<!-- Open markers and assumptions (00_abstract.md):
- No open [[NEEDS-*]] markers. Numbers are paraphrased summaries (S: ids) of the ledger values in Sections 5-6.
- The title is a proposal; "evaluated across budget profiles" may be shortened by the editor.
- Word count of the paragraph should stay at or below 250; recheck after any edit.
-->
