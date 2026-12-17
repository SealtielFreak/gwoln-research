# Statistical-forensics review: 05_results.md and 06_discussion.md

Reviewer role: statistical-forensics advisor (Opus). Date: 2026-12-04. The section files were not edited.

Sources checked: `ledger/claims_ledger.json`, `ledger/ledger_summary.md`, §4.4 of `04_experimental_design.md`, and `03_gwo_and_gwoln.md` (§3.1–3.4, Table 1).

## How the check was done

Scripts in `/tmp/sf/` (chk.py to chk4.py) loaded `claims_ledger.json` by id and compared the following against the cited records:

- every cell of Tables 5.1, 5.2 and 5.4;
- every symbol of Table 5.3;
- every scalar quoted in the prose of 05 and 06.

Results:

- **Tables 5.1 (`-holm-wtl-rule-a-noquartic`, `-tally-over-D-primary`) and 5.4 (`-holm-wtl`, `-tally-over-D`):** all 42 + 6 cells of each table match.
- **Table 5.2 (`-friedman-floored-noquartic`, `-derrac-wilcoxon-noquartic`):** all 42 ranks match to 3 dp. All 42 p-values match after rounding.
- **Table 5.3 (`-ShiftedAckley-outcome-primary`, `-Ackley01-outcome-primary`):** all 84 symbols match. `X-shifted-summary` gives +7/=17/−18, and the D300/D500 split by N is 0/0/4 twice and 2/0/0 twice. Both match the text.
- **Scalars:** the following match:
  - the ChungReynolds, Rosenbrock and Sphere means in §5.1;
  - every ShiftedAckley mean in §5.3;
  - DixonPrice 0.667/0.668 and Rosenbrock 1.10e3/6.11e3;
  - the origin-centred counts 8/1/1 and 1/2/7;
  - the Quartic outcome pattern;
  - Csendes D30 at 3.3%;
  - Zacharov as the single loss in 10×5000 D500;
  - the 6 dagger cells in Table 5.4;
  - the 3 rule-5 verdict changes, 7→3 wins, and 0/9/1;
  - the XinSheYang01 values 2.17e148/1.53e36 and 1.64e208/1.09e190.
- **Section 3 facts quoted in §6.1:** 89–92%, a ≤ 1.59 at E = 10, mean a 1.05 against 0.90, and 9.1% all match 03 Table 1 and §3.3.

**No table value is wrong.** The errors are in the prose and in the inferential framing.

---

## MUST

**M1. 05 §5.5, ¶2: the XinSheYang01 divergence statement is factually wrong.**

> "At least one algorithm diverges on it at $D \ge 300$ in five regimes and at $D \ge 80$ in 10 × 5000. The mean errors in these cells lie between $10^{14}$ and $10^{210}$ … In the five longer-run regimes GWO_LN diverges further at $D = 300$ and $D = 500$"

Problems:

- In 5000×10 at D = 300 the means are 3.74e-3 against 3.51e-5. That cell is not divergent: the only divergent 5000×10 cell is D = 500.
- The range is wrong. In 10×5000 at D = 80 the means are 6.66e4 and 3.8e8, and in 1000×50 and 500×100 at D = 300 GWO's means are 0.0301 and 0.712.

Replace with:

> "At least one algorithm diverges on it at $D = 500$ in 5000 × 10, at $D \ge 300$ in the four regimes from 1000 × 50 to 50 × 1000, and at $D \ge 80$ in 10 × 5000. In these cells the larger of the two mean errors ranges from $3.8 \times 10^{8}$ (10 × 5000, $D = 80$) to $2.75 \times 10^{210}$ (50 × 1000, $D = 500$), and it is dominated by a few runs <!-- L:R<rg>-D<D>-XinSheYang01-divergent -->. In the five longer-run regimes GWO_LN has the larger mean error in every divergent cell."

**M2. 05 §5.4, ¶2 and 06 opening ¶: the claim that neither algorithm converges in 50 × 1000 is false.**

05 §5.4 says:

> "the long-run regimes mostly tie, the two middle ones lean towards GWO, and the large-population, short-run regimes lean towards GWO_LN. That summary holds only with two qualifications: in the second group neither algorithm converges"

06 says:

> "In the two regimes with ten or fifty iterations, GWO_LN ends most functions with lower error at every $D \ge 30$, but neither algorithm converges there."

Problems:

1. In §5.4, "the second group" refers to the middle regimes, but the non-convergence statement belongs to the short-run group.
2. The grouping in §5.4 differs from §5.1. §5.1 has long-run = 5000×10, 1000×50 and 500×100, intermediate = 100×500, and short-run = 50×1000 and 10×5000. §5.4 puts 5000×10 alone, calls 1000×50 and 500×100 "the two middle ones", and leaves out 100×500.
3. In 50 × 1000 GWO_LN does converge at D = 30–80. Success rates (GWO_LN / GWO):
   - ChungReynolds at D = 30: 100% / 0%;
   - XinSheYang01 at D = 30: 100% / 80%;
   - XinSheYang01 at D = 50: 86.7% / 23.3%;
   - Csendes at D = 80: 100% / 73.3%;
   - Csendes at D = 30 and 50: 100% / 100%.

   Success rates are 0 for every function only at D ≥ 120 (`R50x1000-D<D>-<f>-<alg>-success-rate`).

Replacement for 05 §5.4 ¶2, last two sentences:

> "In short, 5000 × 10 has no consistent direction, 1000 × 50 and 500 × 100 lean towards GWO with margins that are mostly one function, 100 × 500 reverses with $D$, and 50 × 1000 and 10 × 5000 lean towards GWO_LN. Two qualifications apply. In 10 × 5000 at every $D \ge 30$, and in 50 × 1000 at $D \ge 120$, neither algorithm reaches $10^{-8}$ on any function (one exception: Csendes in 10 × 5000 at $D = 30$, 3.3%), and 10 × 5000 spends about 10% more evaluations than 5000 × 10 <!-- L:X-nfe-budgets -->. Also, the shifted function at $D = 10$ is lost in every regime."

Replacement for the 06 sentence:

> "In 50 × 1000 and 10 × 5000 GWO_LN ends most functions with lower error at every $D \ge 30$. Most of these functions are origin-centred. In 10 × 5000 at $D \ge 30$, and in 50 × 1000 at $D \ge 120$, neither algorithm reaches $10^{-8}$ on any function, so these wins compare unconverged runs. 10 × 5000 also spends about 10% more evaluations than 5000 × 10. On the only shifted function, ShiftedAckley, GWO_LN wins 7, ties 17 and loses 18 of the 42 regime–dimension cells <!-- L:X-shifted-summary -->."

This also puts ShiftedAckley in the headline paragraph of the discussion, where it is currently missing.

**M3. 05 §5.1 ¶1 vs 04 §4.4: the definition of the primary count contradicts Section 4.**

05 says:

> "Otherwise the Holm-adjusted Wilcoxon result within that dimension ($m = 13$) decides … the primary count defined in Section 4.4."

But 04 §4.4 ¶2 says "over the $m = 14$ functions at that $D$". The ledger's primary count `-holm-wtl-rule-a-noquartic` uses m = 13, and `-holm-wtl` (the sensitivity count) uses m = 14.

Fix 04 §4.4 ¶2 (Team B) to:

> "We control the family-wise error rate with the Holm procedure within each dimension, over the $m = 13$ functions retained in the counts (Quartic excluded, §4.3). The sensitivity count of Section 5 uses all 14 functions ($m = 14$)."

Until 04 is fixed, 05 must not claim that §4.4 defines m = 13.

**M4. 05 §5.4 ¶3–4: the robustness checks are run on the sensitivity count, not on the primary count.**

> "Two further checks address sub-tolerance differences … Relative to Table 5.4 it changes the verdict of three cells …"

Problems:

1. The rule-5 bound (`-holm-wtl-rule5`) and the no-suspect variant (`-holm-wtl-nosuspect`) are defined on the m = 14 count. The primary Table 5.1 has never been checked this way. My script found 14 primary +/− labels whose stored p is below the rule-5 attainable floor, as listed by the ledger's own `-rule5-p-floor` records with `consistent: false`:

   | Regime | Labels on floor-violating p (floor in brackets) |
   |---|---|
   | 5000×10 | Alpine01 + at D120 (0.00049), D300 (0.0625) and D500 (0.0039); Rastrigin + at D300 |
   | 1000×50 | Griewank − at D300 (0.25) |
   | 500×100 | Griewank − at D120 and + at D300 (0.5); XinSheYang01 − at D120; ChungReynolds and Csendes − at D500 |
   | 100×500 | XinSheYang01 − at D50 (0.25) |
   | 50×1000 | Ackley01 + at D10; XinSheYang01 + at D30 (0.031); Csendes + at D80 |

   Several of these cannot survive Holm at their floor (0.0625, 0.25, 0.5).
2. The direction rule (sign of the mean) was fixed after inspection. The ledger's median variant `-holm-wtl-rule-a-median` changes verdicts that the text relies on:
   - 5000×10 D500 goes from 4/6/4 under rule A to 2/7/5. The disagreeing cells are Alpine01 (mean +, median =) and DixonPrice (mean +, median −; 0.667 against 0.678 by mean, with equal medians) (`R5000x10-D500-rule-a-mean-vs-median-disagree`).
   - 100×500 D30 goes from 5/6/3 to 4/6/4 (`R100x500-D30-holm-wtl-rule-a-median`).

   5000×10 D500 (4/6/3) is the cell that §5.4 ¶1 calls "the exception", and it is doubly fragile: its Alpine01 + rests on a floor-violating p, and its DixonPrice + flips under the median rule.

Instruction:

- Add after the rule-5 paragraph: "These checks were run on the 14-function sensitivity count. The corresponding variants of the primary count are [[NEEDS-LEDGER: rule-5 bound, no-suspect and median-direction variants of the primary count (m = 13, Quartic excluded), per regime and D]]."
- Report the existing median sensitivity (`-holm-wtl-rule-a-median`, m = 14) alongside rule-5 and no-suspect, and state that the direction rule is post hoc.
- In §5.1 ¶3 and §5.4 ¶1, mark 5000×10 D500 (4/6/3) as not robust: its Alpine01 + rests on a floor-violating p, and the median direction turns the cell to GWO (`R5000x10-D500-holm-wtl-rule-a-median`).
- Writers must not compute the missing variants themselves.

**M5. 05 §5.3 ¶4: the claim that the landscape is unchanged contradicts §4.1 and §4.5.**

> "Moving the optimum from $\mathbf{0}$ to $10\cdot\mathbf{1}$ takes both algorithms from convergence in every run to convergence in none, while the landscape and the budget stay the same."

This is the priority evidence, and the sentence states an unconfounded manipulation that did not happen:

- The bounds are not shifted, so the box measured from the optimum is $[-45, 25]^D$ (§4.1).
- The optimum also moves away from the centre of the domain.
- $\lVert\mathbf{x}^*\rVert = 10\sqrt{D}$, so the size of the shift grows with $D$ (§4.5).

Replace with:

> "Moving the optimum from $\mathbf{0}$ to $10\cdot\mathbf{1}$, with the same function shape, bounds and budget, takes both algorithms from convergence in every run to convergence in none. Because the bounds are not shifted, the move also takes the optimum away from the centre of the domain, and its distance from the origin grows as $10\sqrt{D}$ (Sections 4.1 and 4.5). The pair therefore shows a bias towards the origin or the domain centre that we cannot separate further."

**M6. The 10% extra NFE is not stated in several places where 10 × 5000 is compared with other regimes.** §5.1 ¶6 and §6.3 have it. These places lack it:

- 05 §5.2 ¶3: "The across-function test falls below 0.05 at all six dimensions $D \ge 30$ of 10 × 5000, and at one dimension elsewhere."
- 05 §5.3 ¶3: "At $D = 300$ and $D = 500$ the outcome splits cleanly by population size … $+$ in all four cells with $N \ge 1000$." The split is also a split in E and NFE.
- 05 §5.4 ¶1–3, the column-by-column reading across regimes.
- 06 opening ¶ (covered by the M2 replacement).
- 06 §6.1 ¶2, the short-end argument ("At $E = 100$ and below … the balance moves towards GWO_LN").
- 06 §6.2 ¶1 ("wins in all four with $N \ge 1000$").

Instructions:

- Add once per paragraph: "(10 × 5000 spends about 10% more evaluations than 5000 × 10 <!-- L:X-nfe-budgets -->)".
- In §5.3 ¶3, replace "splits cleanly by population size" with "splits by regime, $N \le 500$ (that is, $E \ge 100$) against $N \ge 1000$ ($E \le 50$); $N$, $E$ and the budget vary together across regimes, so the split cannot be attributed to population size".

**M7. 05 §5.1 ¶3, §5.4 ¶1–2, and 06 opening ¶ and §6.1: one-function margins are read as preferences, contrary to the paper's own rule.**

§5.1 ¶1 states: "A margin of one function, as in 2/11/1, is too thin to read as a preference." The text then builds regime-level conclusions on such margins:

- 05 §5.1: "1000 × 50 leans towards GWO at $D = 10$, $120$, $300$ and $500$". Three of these four have a margin of one function.
- 05 §5.4: "The two regimes that lean most consistently towards GWO are the next two, 1000 × 50 and 500 × 100"
- 05 §5.4: "the three short-run regimes lean clearly towards GWO_LN (5/6/2, 8/3/2, 10/3/0)". 5/6/2 has a margin of 3 of 13, and it changes to 4/6/4 under the median rule (see M4).
- 06: "In 1000 × 50 and 500 × 100 GWO is ahead more often, increasingly so as $D$ grows".

The ledger has an exact sign test on the primary +/− labels, `R<rg>-D<D>-sign-test-noquartic` (unadjusted, ties dropped). It is below 0.05 only at:

- 10 × 5000, D = 30–500 (p ≤ 0.0063);
- 50 × 1000, D = 80 (0.039) and D = 120 (0.023);
- 500 × 100, D = 500 (0.012).

For 1000 × 50 every p is ≥ 0.45.

Instructions:

- Delete "clearly" in §5.4.
- Rewrite the 1000 × 50 statements as: "1000 × 50 is mostly tied (66 of 91 cells <!-- L:R1000x50-tally-over-D-primary -->); its non-zero margins favour GWO at four dimensions, three of them by one function."
- Rewrite the 06 sentence as: "In 1000 × 50 and 500 × 100 most cells are tied; the significant results favour GWO more often as $D$ grows, but only 500 × 100 at $D = 500$ has a margin that a sign test on the counts distinguishes from chance <!-- L:R500x100-D500-sign-test-noquartic -->."
- If the sign test is quoted, label it as a test on the +/− counts and state that the 42 values are unadjusted. It is not the k = 2 Friedman reduction; see S2.

---

## SHOULD

**S1. 05 §5.4 ¶3: wrong qualifier.**

> "Each has a margin of at most one function in one of the two counts, except 50 × 1000 at $D = 10$"

50 × 1000 D10 also has margin 0 in one count (1/11/1), so the exception is logically empty. Replace "in one of the two counts" with "in both counts". Replace the comment pointer `<!-- see ledger_summary … -->` with the ids `L:R<rg>-D<D>-holm-wtl; L:R<rg>-D<D>-holm-wtl-rule-a-noquartic` for the six cells.

**S2. 05 §5.2 ¶4: the k = 2 Friedman test is mentioned only at the end, as a sign test.**

> "With two algorithms the Friedman analysis reduces to a sign test over functions [[NEEDS-LEDGER: …]]"

Move this to ¶1 of §5.2, and state there that the mean rank is a linear transform of the count of per-function mean wins: $1 + (\text{losses} + \tfrac12\text{ties})/13$. The ranks are descriptive.

Keep the NEEDS-LEDGER marker, and correct the HTML comment. The ledger has:

- `-friedman-signtest-p`, a sign test on means over 14 functions;
- `-sign-test-noquartic`, a sign test on the primary significance labels over 13 functions.

Neither is the 13-function sign test on means that §4.4 describes.

Also note that at the 10 × 5000 cells with rank 1.000, Derrac p = 2.44e-4 is the exact minimum for n = 13: every sign agrees, so there the Wilcoxon coincides with the sign test and the mixing of scales does not matter.

**S3. 05 §5.2 ¶3: a single cell is reported without qualification.**

> "That exception is 500 × 100 at $D = 500$, where GWO_LN's rank is 1.846 and $p = 0.040$"

Add: "This is one unadjusted value among 42, and its ranks are dominated by XinSheYang01 (mean errors of order $10^{167}$ and $10^{80}$ <!-- L:R500x100-D500-XinSheYang01-divergent -->). It adds nothing beyond the 1/2/10 count."

**S4. 05 §5.1 ¶7 and 06 §6.1 ¶4: the text understates what the ledger shows.**

05 §5.1 ¶7:

> "on Ackley01, ChungReynolds, Csendes and Sphere at $D = 10$, $120$ and $500$, and on XinSheYang01 at $D = 10$ and $120$"

The ledger has mean 0 for both algorithms at all seven D on the first four functions, and on XinSheYang01 at every D ≤ 120. Replace with: "on Ackley01, ChungReynolds, Csendes and Sphere at every dimension, and on XinSheYang01 at every $D \le 120$".

06 §6.1 ¶4:

> "at every dimension we inspected"

Replace with "at every dimension". As written, it reads as a selective inspection.

**S5. 06 §6.1 ¶2: first hypothesis.**

1. Resolve the NEEDS-CHECK from the ledger. The number of iterations with a < 1 for GWO_LN is 395, 97, 54, 15, 9 and 3 at E = 5000, 1000, 500, 100, 50 and 10 <!-- L:X-schedule-E<E>-gwoln-a-lt1 -->. "A handful" fits E ≤ 50, not E = 100 (15).
2. Fix the logic gap. The baseline has 2500, 500, 250, 50, 25 and 5 such iterations (`X-schedule-E<E>-gwo-a-lt1`), more than GWO_LN in every regime. An account based on GWO_LN's absolute count must say why the baseline does not win everywhere. Rephrase the hypothesis in terms of the difference between the two schedules, or state the gap explicitly.
3. "This ordering matches the ordering of the primary losses … 11, 15 and 23": an ordering of three points matches by chance with probability 1/6, and the values are tallies, not tests. Add: "This is a tally over seven separately tested dimensions in three regimes, and only weak support."
4. The greedy-replacement rescue at the short end is a second, post-hoc hypothesis. Label it as such ("A separate hypothesis, which these data cannot test, is that …").

**S6. 06 §6.1 ¶4: wrong cross-reference and range.**

> "The ShiftedAckley wins differ by a few percent of an error between 12 and 20, and many 10 × 5000 wins sit at errors between $10^5$ and $10^{11}$ (Section 5.3)."

- The 10 × 5000 D50 win is 9.98 against 10.97, so the range should start at 10.
- The $10^5$–$10^{11}$ statement is in §5.1, not §5.3.
- My script finds 14 of the 64 primary wins of 10 × 5000 at D ≥ 30 with GWO_LN means in $[10^5, 10^{11}]$. Other wins in that regime have errors of order 1, and some are as low as $10^{-7}$ (Csendes). "Many" is acceptable, but give no count unless the ledger has one.

Replace with: "The ShiftedAckley wins differ by less than a tenth of an error between 10 and 20 (Section 5.3), and many 10 × 5000 wins sit at errors between $10^5$ and $10^{11}$ (Section 5.1)."

Also, in ¶4, "neither algorithm converges on any function at $D \ge 30$" should become "on almost any function" (Csendes D30, 3.3%).

**S7. 06 §6.2 ¶1: the mechanism is attributed to the shared update, but the observed signature is a difference between the algorithms.**

> "The mechanism of Section 3.4 predicts this signature for the update that both algorithms share."

A bias that both algorithms share cannot by itself produce a differential pattern (GWO_LN wins Ackley01 and loses ShiftedAckley). §3.4 predicts the difference through GWO_LN's later schedule and, where a < 1, through the coupling.

Replace with: "Our analysis in Section 3.4 predicts that both algorithms carry this origin dependence, and that GWO_LN carries more of it late in the run, mainly through its later schedule and, where $a < 1$, through the coupling of $\mathbf{C}$ to $a$."

The Niu et al. (2019) citation is correctly limited to the observed degradation. Keep it that way.

**S8. 05 §5.3 ¶6: the off-centre summary omits wins.**

> "mostly tied in the long-run regimes with occasional losses at high $D$"

The ledger also has two off-centre wins in those regimes, both on DixonPrice: 5000×10 at D500 and 1000×50 at D300. Both are 0.667 against 0.678–0.689 by mean, with equal medians. Replace with "with occasional wins and losses at high $D$, the wins on DixonPrice at mean differences of about 0.01–0.02 with equal medians".

**S9. 05 §5.1 ¶4: a range that is not monotone.**

> "(5/6/2 to 9/2/2)"

This reads as monotone, but D = 120 is 8/2/3. List the four cells instead: "(5/6/2, 7/3/3, 9/2/2, 8/2/3)".

**S10. Origin-centred discount in the headline paragraphs.**

05 §5.1 ¶5 and §5.4 report the 50 × 1000 and 10 × 5000 wins without the group split. Add one sentence giving the split, for example 10 × 5000 at D ≥ 30:

- off-centre: 2/0/0 at every D;
- origin-centred: 8/2/0 to 8/1/1;
- ShiftedAckley: + at four of six D.

Cite `L:R10x5000-D<D>-off-centre-wtl-primary; L:R10x5000-D<D>-origin-centred-wtl-primary`, and repeat the weak-evidence caveat. §5.3 ¶7 has the caveat, but readers meet the counts first.

**S11. ShiftedAckley comes third in Section 5.**

The brief and §4.1 make it the priority evidence, yet it first appears in §5.3, after the 13-function counts and ranks. Add a two-sentence ShiftedAckley summary at the end of the §5 preamble that points to §5.3: +7/=17/−18; lost at D = 10 in every regime; won only at high D in the two short-run regimes, as less-bad outcomes.

**S12. Ids that are missing or generic.**

- 05 §5.3 ¶3: "and the matching GWO records" should list the GWO `-mean-err-cec` ids explicitly.
- 05 §5.5 ¶2: "In 14 Wilcoxon rows" has no count record, only the per-row pattern `-effect-r`. List the 14 row ids or add [[NEEDS-LEDGER: count of invalid Z/r rows]].
- 05 §5.1 ¶6: "about 10%" and "between $10^5$ and $10^{11}$" have no id. Add `L:X-nfe-budgets` for the first. The second is descriptive; either cite the rows or soften it to "up to $10^{11}$" with the ChungReynolds id already given.
- 06 §6.1: cite `X-schedule-*` as in S5.

**S13. Consistency with Section 3 (for Team A; this does not change 05/06).**

- 03 §3.4 ¶2 writes "Canonical GWO has the same structure (the dependence reported by Niu et al., 2019)". This attributes the mechanism to Niu et al., which the brief forbids. 05/06 are compliant.
- 03 §3.1 ¶4 calls the baseline "canonical GWO with per-agent greedy replacement added". The brief requires "GWO (with greedy replacement)" and forbids "canonical" for the baseline.

**S14. 06 §6.2 ¶2: overstated certainty.**

> "Whatever GWO_LN changes, it does not make the search translation-invariant."

The evidence is one function in one regime. Replace "does not make" with "does not, on this evidence, make".

---

## Verdict

**Not ready to integrate.** Every table value matches the ledger, and the inferential framework is mostly sound:

- tallies are labelled as tallies;
- Quartic is excluded and reported apart;
- the Derrac test is used only as support;
- the 10 × 5000 wins are described as early progress, not convergence;
- the hypotheses in §6.1 are labelled as hypotheses;
- the baseline naming and the Niu et al. (2019) citation are compliant.

Integration is blocked by three groups of problems:

1. **Factual prose errors:**
   - XinSheYang01 divergence at D = 300 in 5000×10, and its error range (M1);
   - the claim that neither algorithm converges in 50 × 1000, and the wrong group reference in §5.4 (M2);
   - the claim that the Ackley landscape is unchanged (M5);
   - the m = 13 vs m = 14 conflict with §4.4 (M3).
2. **The primary count has not been robustness-checked.** 14 of its labels rest on p-values below the attainable floor, and the 5000×10 D500 verdict that the text relies on flips under the median direction (M4).
3. **Missing caveats and overread margins.** The 10% NFE caveat is missing in the cross-regime passages (M6), and one-function margins are read as regime preferences, contrary to the paper's own rule (M7).

After the M items are fixed, the two sections will support the brief's honest headline: a regime- and dimension-dependent characterisation with no evidence of better search away from the origin.
