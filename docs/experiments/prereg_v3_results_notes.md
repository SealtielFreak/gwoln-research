# v3 Part A: post-data notes (2026-12-10, written after the pre-registered analysis ran)

These notes do not amend the pre-registration. They record what happened when it was executed.

1. **Display-only fix.**
   - The frozen analyze_v3.py (sha256 90cf16ae…0ee5) computed and wrote cells.csv and hypotheses.csv. It then failed when printing, because the optional `tabulate` package is missing.
   - The printing was replaced by a local Markdown formatter. No computation changed. The new hash is in analyze_v3.sha256.
   - The re-run produced the same hypotheses.csv.
2. **mGWO.** The 3600 mGWO runs in the 15 blocks that finished before amendment 2 are present on disk. They are excluded: no pair in the analysis involves mGWO.
3. **The floor criterion is uninformative by construction.**
   - cmenlab-development reports that no run ended worse than its Init_Best. The registered criterion (median final error ≥ median initial-best error for both algorithms) therefore cannot be met, and it classified no tie as "floor".
   - This does not test the floor concern of Gate-3 finding 7, which stays open.
   - Any stronger floor rule would be exploratory.
4. **S2 had a partial outcome that the registered readings did not anticipate.**
   - The test rejects in the direction Δ′ > 0 (44 positive, 2 negative, 2 zero; median Δ′ = 0.145). The registered reading attached to this direction is "the gain follows the box centre and the initial-population mean".
   - Descriptively, the gain is reduced, not removed. At 10×5000, LN vs GWO is 36/9/3 with moved bounds and 39/9/0 unshifted, with median A12 0.75 and 0.92.
   - The registration offered only "persists" (Δ′ ≈ 0) or "vanishes" (Δ′ > 0). The result is in between.
5. **Exploratory check, post hoc.** Mean per-coordinate distance of x* from the box centre, as a fraction of the width:
   - moved: 0.318;
   - shifted: 0.199, with distance from the origin 0.203.

   The moved version keeps most of the gain even though its optimum is farther from the centre. So the drop seen with the shifted version cannot be explained by distance from the centre alone. This is consistent with a dependence on the coordinate origin (Section 3, eq. 11). It is not tested, because no ablation was run.

## Addendum: provenance of the analysis script (after the v3 review, 2026-12-10)

**Hash chain of analyze_v3.py**, as recorded in analyze_v3.sha256:

1. `ccfc50…` at 17:50:29. This is the version first written and validated on synthetic data.
   - Before that, the coordinator had opened the header and first row of one finished block, unshifted/10D/E10xP5000 `trial_results.csv`, to learn the algorithm names (`mGWO`, `I-GWO`).
   - No result was analysed.
2. `90cf16…` at 18:32:52. The only edit was to the `PAIRS` line: ("mGWO", "GWO") and ("LNGWO", "mGWO") were removed, following Amendment 2, and a comment citing it was added. No test, family or rule changed.
3. `c0f615…` at 19:51. A display-only fix: a local Markdown formatter replaced the missing `tabulate` dependency.

**mGWO removal timing.**
- Amendment 2 was written after 15 Part A blocks, holding 3600 mGWO runs, had finished. The benchmark runner writes per-block summaries (`wilcoxon_analysis.csv`, `friedman_rankings.csv`) that include mGWO. The coordinator did not open them.
- The reason for the removal, an unverifiable schedule formula, was recorded in Amendment 1 before any data existed. The decision to remove mGWO rather than re-run it was the user's.
- No registered test involves mGWO.

**Direction rule.**
- The outcome sign comes from the median paired difference. When that median is 0 and the test is significant, the sign comes from A12. The registration does not specify this rule.
- In 1 of 1534 significant cells the rule disagrees with the sign of the signed-rank sum: moved, 120D, 100×500, Ackley01, ILSMGWO vs GWO. The rule gives W; the signed-rank sum gives L.
- The frozen rule is kept and disclosed. No registered verdict depends on it.

## Part B run (2026-12-10 23:03 -06:00)

- cmenlab reported Part B complete (shifted 60, cec 50, eng 10, math 60 blocks; I-GWO only; commit 7780d27).
- `analyze_partB.py` hash verified against `analyze_partB.sha256` (0d44fe8f…) immediately before the run; run once, exit 0, empty stderr.
- Outputs: `results_partB.md`, `tests_partB.csv`, `means_partB.csv`, `questions_partB.csv`, `friedman4_partB.csv`; hashes in `outputs_partB.sha256`.
- Registered answers: I-GWO Q1 False (0 of 6 D), Q2 False (cells with net wins > 0: shifted 26, cec 26), Q3 False. For reference, LNGWO (v2) Q1 True (6 of 6 D), Q2 False (shifted 2, cec 1).
- Descriptive (not registered): I-GWO vs GWO reverses sign across profiles on shifted (0/2/64 at 10×5000, 63/3/0 at 5000×10, sums over D) and CEC2014 (0/53/97 vs 69/74/7). Interpretation is confounded by I-GWO's 2N evaluations per update (about half the updates) and midpoint bound repair (pre-written caveat).

## Scope change (author decision, 2026-12-10, after all data)

- The author narrowed the paper to GWO_LN (LNGWO) vs GWO only. ILSMGWO (pre-declared sweep comparator, H5) and I-GWO (registered Part B, already run and analysed) are removed from the paper's results. This is a post-data reporting decision, not an amendment to the registration.
- Checks before the refactor: the engineering never-feasible set computed from LNGWO and GWO only equals the three-algorithm set (BPSP, HENDC1P, HENDC2P, PINBNSP, SCPP), so the global Holm/BH counts (397 tests) are unchanged; LN–GWO tests 4550 (99 exact sign tests); tolerance 1e-4 changes 0 of 200 LN–GWO engineering outcomes.
- The paper discloses the narrowing in §4.7 (*Scope*). All ILSMGWO and I-GWO outputs and scripts stay in the repository.
- Snapshots: docs/manuscript/snapshots/pre-lnonly/ (sections, figures); /tmp/w_pre_lnonly/ (templates).
