# Gate 3 referee report (fresh Opus reviewer, 2026-12-10) — MAJOR REVISION

Condensed by the coordinator from the reviewer's full report. All 1,222 cited ids were checked and match the ledger. Independent recomputations reproduce. [M] = visible to an outside referee; [R] = needs repository-internal evidence.

## Minimum additions for minor revision (user chose: do them; runs requested from cmenlab)
1. Run 1–2 published GWO variants (mGWO, Mittal 2016; I-GWO, Nadimi-Shahraki 2021) through the same sweep, so the conclusions do not rest on one variant (n = 1).
2. Confirmatory replication of the matched centred-vs-shifted comparison:
   - fresh seeds and fresh shift vectors;
   - at least 3 profiles;
   - one pre-declared interaction statistic, e.g. a paired sign test on the per-(function, D) difference of A12 between unshifted and shifted;
   - Holm with the same family on both sides;
   - one moved-bounds control, so that the origin is not the box centre.
3. Resolve every [[NEEDS-…]] marker.
4. Run 30 or more runs at the confirmatory profile (the pilot used 30; give the reason for 15).

## Findings
1. **Blocker.** 17 open markers.
   - 02:41 needs the literature on the population-size / iteration split at a fixed budget (e.g. Piotrowski 2017 DE population review; Piotrowski et al. 2020 PSO population). Verify both, then weaken the claim that the split is "a question this paper adds".
   - PDP, PFSP and TRP exclusion: state one inclusion rule for all 23 engineering problems.
   - Explain the nine missing math cells.
2. **Blocker.** The evaluation lessons rest on one variant.
   - The budget-split sign change appears essentially only on origin-centred functions.
   - On shifted functions and CEC2014, LN is net-negative in every profile, so the two lessons are not independent.
   - §6.9 must say this. Off-origin is a weak exception (16/28/10 → 0/46/8).
3. **H1.** It is two-sided and cannot fail with ~4,500 tests.
   - Keep its wording, but add a row: "Design expectation: GWO_LN lowers the final error. Not supported at the confirmatory profile (0 wins in any suite at any D except two CEC2014 cells)."
   - 02:51: restore "help" and "improve", or delete the three questions.
   - H3: write "consistent with (descriptive)", not "supported".
4. **"Declared before the data" cannot be verified.**
   - Protocol.md (4 Dec) had a different set, H1–H8: factorial K1/K3 contrasts, N = 50 primary, CEC2017.
   - Table 1 first appears after the data.
   - Write "formulated before the analysis of this sweep; no time-stamped registration exists", and mention the unrun factorial protocol.
5. **The confirmatory profile was chosen as the pilot's best.** AUDIO_REVIEW_NOTES item 5 and the pre-v2 brief show this.
   - Add a §4.6 paragraph on the pilot: 6 regimes, 14 functions, 30 runs, aggregate data. Say why it is superseded, the criterion behind "best", and what it suggested about H2/H3.
   - Rewrite 06:66: the profile chosen as best on the pilot was the least favourable here. This is a non-replication.
6. **The post-hoc matched analysis is unlabelled** at 00:7, 01:25, 01:30, 01:39, 05:9–41, 05:414, 06:68 and 07:7.
   - Base H2 on the pre-declared origin-vs-shifted comparison: 59/48/5 vs 1/58/7 at 10×5000.
   - Treat the matched analysis as a post-hoc sensitivity check.
   - Holm families differ: unshifted blocks have about 38 cells, shifted 11. Recompute with Holm over the 8 matched functions per version, or compare A12 directly.
7. **Floor ties.** At 10×5000 shifted, 41 of 48 cells tie, the median A12 is about 0.5, and success is 1.6–1.9% for all three algorithms.
   - Classify ties as ceiling, floor or unresolved, against a reference (random search or the best of the initial population).
8. **The appendix lacks p-values, pairwise W/T/L, A12 and Friedman.** Sentences 01:30, 01:43, 05:342 and 04:164 claim "every test".
   - Add per-pair outcome and adjusted-p (or a supplementary CSV), plus the Friedman tables for all profiles.
9. **The headline is a pooled sum.** Instead:
   - lead per D ("at 5000×10 GWO_LN has no significant win in any suite at any D except two CEC2014 cells");
   - report a global Holm over the 397 LN-vs-GWO tests at 5000×10 in the five groups: 0 W / 373 T / 24 L (origin 0/105/7, off-origin 0/50/4, shifted 0/64/2, CEC 0/142/8, eng-solvable 0/12/3);
   - global Holm over all 455 tests: 0/434/21; BH over the 397: 7/323/67; uncorrected directions 92 LN / 232 GWO / 73 zero;
   - keep 49/2 only as a labelled summary.

   These need ledger ids.
10. **Contributions.** Merge (3)–(6) into one "reporting protocol" item. Present (1) and (2) as a case study. Add (7), the confirmatory replication, once it is done.
11. **Mishra07 was not excluded a priori.** STATUS.md shows the outcomes were seen first.
    - Write "adopted after the tests were computed, on a criterion that does not depend on the outcomes".
    - Give its effect at 5000×10: LN-GWO degenerate is 0/2/1.
12. **Runs.** 15 runs is low and below the pilot's 30. Rerun the confirmatory profile with 30 or more, and add bootstrap CIs for A12 or equivalence bounds.
13. **Engineering.**
    - The search tolerance (1e-4) and the analysis tolerance (1e-6) differ. Unify them or show insensitivity.
    - Take best-known values from the RWCO 2020 paper.
    - Name the switch between Wilcoxon and the sign test as a threat to validity.
14. **Anytime performance.** LN drops only in the last ~5% of the budget (Fig. 4), so final values are sensitive to where the budget stops.
    - Report an anytime measure: auc_norm, ert or nfe_to_target in metrics.csv, which are unused, or ECDFs.
    - Store per-run trajectories for median and IQR curves.
15. 06:41 says "20 to 40 problems"; the true range is 11 to 38. State the family sizes per suite and note that noisy, unverified and degenerate cells are inside the families.
16. Engineering Friedman: use average ranks. The reported numbers do not change.
17. A12 is unpaired over the 15×15 pairs. Say so, or add a paired effect size.
18. Wording:
    - 01:24: "almost all significant differences".
    - 07:11: "ties that may reflect low power or a floor".
    - 06:37: 495/3362 includes unverified, noisy and degenerate; say so, or restrict it.
    - 06:15: off-origin 16/28/10; give the net of +6.
19. "Recurs in four profiles" (00:7) vs "next three" (07:7): write "the four profiles with the fewest epochs" in both.
20. 01:45: drop "five limits".
21. 05:26: "The gains therefore largely, but not entirely, fail to carry over".
22. Fig. 1:
    - plot all ten horizons, or at least add T = 24;
    - give the .svg/.png links in one format;
    - mention the non-monotone start.
23. Fig. 3:
    - tick labels E×N;
    - outline the 5000×10 column;
    - split the 0 cells into all-tie and balanced (e.g. hatching).
24. Fig. 4: median curves with IQR once per-run trajectories exist.
25. Fig. 2: move it to the supplement or keep b3. There is a stray "f" label to the right of panel a4.
26. Spelling and terms: centre/center and analysed/analyzes are mixed; "epochs" and "iterations" are used for the same thing. Unify each.
27. Length: about 26k words; §5 alone is about 9k.
    - Repeated lists: the 5000×10 breakdown appears ×4; 38/8/20 ×6; 36/12/0 ×7.
    - Delete §6.1, which restates §5.
    - Drop the duplicate lists at 01:34 and 07:9.
    - Move Tables 22–26 to the supplement.
    - §2.5 repeats its point at lines 37 and 41.
28. AI-like phrasing:
    - about 40 "X and not Y" / "X, not Y" contrasts;
    - repeated "summed over" / "a summary" disclaimers (keep one definition in the §5 intro);
    - aphoristic closers at 07:3, 06:3, 01:16 and 01:18.

## Done well
- The reframe is candid.
- H1–H5 are unchanged.
- The exact statistics are correct.
- Reporting is per D.
- The limitations are detailed.
- The numbers are traceable.
- Section 3's algebra is honest (eq. 11).
- The F10 caption admits the disagreement between the curve and the test.
- ILS beating LN is reported prominently.
