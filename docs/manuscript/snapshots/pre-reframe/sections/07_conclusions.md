## 7. Conclusions

We compared GWO_LN, GWO (with greedy replacement) and ILSMGWO at 50,000 exact evaluations, 15 paired runs and ten ways of splitting the budget, on unshifted math functions, shifted functions, CEC2014 and engineering problems, one dimension at a time. The findings below hold under that design and no further.

1. At the confirmatory profile 5000 × 10, GWO_LN is significantly worse than GWO in 49 cells and better in 2, summed over the origin, off-origin, shifted, CEC2014 and solvable engineering groups and over dimensions (a summary over groups and $D$). By group the W/T/L are 0/102/10 <!-- L:wtl-sum:LN-GWO:origin:5000x10 --> for origin, 0/46/8 <!-- L:wtl-sum:LN-GWO:off-origin:5000x10 --> for off-origin, 0/60/6 <!-- L:wtl-sum:LN-GWO:shifted:5000x10 --> for shifted, 2/129/19 <!-- L:wtl-sum:LN-GWO:cec:5000x10 --> for CEC2014 and 0/9/6 <!-- L:wtl-sum:LN-GWO:eng-solvable:5000x10 --> for solvable engineering.
2. In the exploratory profiles with few epochs and a large population GWO_LN beats GWO, mainly on origin-centred functions at $D \ge 20$, with fewer wins on off-origin functions. At 10 × 5000 the origin group gives 59/48/5 <!-- L:wtl-sum:LN-GWO:origin:10x5000 --> summed over dimensions. The wins fade as epochs increase.
3. These exploratory wins largely do not carry over to shifted functions. On the 8 functions present both unshifted and shifted, LN against GWO at 10 × 5000 is 36/12/0 <!-- L:matched:LN-GWO:unshifted:all:10x5000 --> unshifted and 1/41/6 <!-- L:matched:LN-GWO:shifted:all:10x5000 --> shifted, summed over dimensions, and the drop recurs in the next three profiles with the fewest epochs. The exception is $D = 120$ at 25 × 2000 (shifted 5/3/0 <!-- L:matched:LN-GWO:shifted:120D:25x2000 -->, unshifted 7/1/0 <!-- L:matched:LN-GWO:unshifted:120D:25x2000 -->). At 5000 × 10 there is no gain on either version. A possible mechanism, an origin bias of the update joined to the schedule, is an untested hypothesis, because no ablation was run.
4. On the engineering problems GWO_LN has no win in any profile and loses on 5 to 8 of the 15 solvable problems per profile. At 5000 × 10 the differences are in the objective, and mean feasibility is equal to GWO's (75.1% <!-- L:feas:LNGWO:5000x10 --> and 75.1% <!-- L:feas:GWO:5000x10 -->).
5. ILSMGWO is better than GWO and GWO_LN on shifted, off-origin and CEC2014 functions in most profiles, including 5000 × 10 (shifted 38/8/20 <!-- L:wtl-sum:ILS-GWO:shifted:5000x10 --> and 41/10/15 <!-- L:wtl-sum:ILS-LN:shifted:5000x10 -->, off-origin 24/17/13 <!-- L:wtl-sum:ILS-GWO:off-origin:5000x10 --> and 27/15/12 <!-- L:wtl-sum:ILS-LN:off-origin:5000x10 -->, CEC2014 46/74/30 <!-- L:wtl-sum:ILS-GWO:cec:5000x10 --> and 56/74/20 <!-- L:wtl-sum:ILS-LN:cec:5000x10 -->; summaries over dimensions against GWO and LN). It is worse on origin-centred and noisy functions (origin at 5000 × 10: ILS vs LN 9/39/64 <!-- L:wtl-sum:ILS-LN:origin:5000x10 -->, ILS vs GWO 7/41/64 <!-- L:wtl-sum:ILS-GWO:origin:5000x10 -->), on the solvable engineering problems at 5000 × 10, and on shifted and CEC2014 functions at high dimension with few epochs. It changes several things at once, so the result cannot be attributed to one of them.

Hypothesis H1 is supported (at 5000 × 10 almost all differences go against GWO_LN; across exploratory profiles they go both ways; the timing part is untested). H2 is not supported (exploratory), H3 is supported descriptively (no profile × algorithm test), H4 is supported in the direction against GWO_LN, and H5 is partially supported (Table 27).

We do not conclude that GWO_LN improves GWO in general. The limits are those of Section 6: the shift keeps the origin, the centre of the box and the initial population together; the two changes were made together; 15 runs limit the power; many ties on origin-centred functions are at the ceiling; and the confirmatory profile was chosen on earlier data. No state-of-the-art comparator and no ablation were run.

Further work, listed in Section 4.7 and not run, is a factorial ablation of the schedule and the coupling of $\mathbf{C}$; shifted functions with the bounds moved and rotated functions; the CEC2017 and CEC2022 suites; budgets that scale with $D$; and L-SHADE, jSO, NL-SHADE-RSP and CMA-ES as comparators.

### Data and code availability

The per-run results, the shift vectors, the analysis scripts and the claims ledger of this study are kept in the project repository and the benchmark output folder of the sweep. [[NEEDS-AUTHOR: public repository, DOI and licence for the per-run data, the shift vectors, the analysis scripts and the ledger]] Appendix A gives the full per-test tables, generated from the ledger inputs by script.

<!--
Open markers and assumptions (07_conclusions.md):
- Open: availability details (author).
- Derived constants: "5 to 8" is the range of losses in Table 20 (LN vs GWO, solvable), 15 problems.
- Counts are ledger values from Section 5; the matched sums are summaries over dimensions.
-->
