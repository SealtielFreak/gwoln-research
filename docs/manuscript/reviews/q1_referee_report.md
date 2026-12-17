# Referee Report

**Manuscript:** "GWO_LN (GWOLN)": a fixed-budget characterization of a log-exponent control schedule and C-coupling for the Grey Wolf Optimizer. No title appears in the section files; this report refers to the paper as "the manuscript".
**Venues considered:** IEEE Transactions on Evolutionary Computation (TEVC); ACM Transactions on Evolutionary Learning and Optimization (TELO)
**Material reviewed:** sections 00–07; ledger (`ledger_summary.md`, `claims_ledger.json`); `REFERENCES.md`; the GWO_LN source (`gwoln.py`); the project's CEC-norms notes.
**Scope note:** Figures are pending re-render, so I judge the figure plan only. `[[NEEDS-…]]` markers are treated as known open items and I do not penalize them individually. I do flag them where they bear on a claim.

---

## 1. Summary of the submission

The manuscript studies GWO_LN, a Grey Wolf Optimizer variant that makes three changes to the GWO of Mirjalili et al. (2014):

1. **Schedule.** The linear decay of the control parameter is replaced with $a(e) = 2\bigl(1-(e/E)^{\ln\max(e,2)}\bigr)$.
2. **Coupling.** The coefficient becomes $\mathbf{C} = a\,\mathbf{r}_2$ instead of $2\mathbf{r}_2$.
3. **Selection.** Per-agent strict greedy replacement is added.

The experimental baseline is "GWO (with greedy replacement)", so the experiment compares changes 1 and 2 jointly. It does not test greedy replacement.

**Analytical part (Section 3).**
- The schedule is non-monotone, with an interior peak at $e^\ast=\sqrt E$. Its shape depends on $E$ itself, not only on $e/E$.
- The schedule keeps $a \ge 1$ for 70–92% of the run, against 50% for the linear schedule.
- The final iteration is degenerate ($a=0$) for both algorithms.
- Decomposing the GWO step as $(\mathbf X_L-\mathbf X)+(\mathbf C_L-1)\odot\mathbf X_L$ exposes a translation-dependent term. Coupling $\mathbf C$ to $a$ does not remove it, and raises its weight by up to a factor of 2 once $a<1$.

**Empirical part (Sections 4–5).**
- **Design.** Six $E\times N$ splits of roughly $5\times10^4$ evaluations (50,010 to 55,000), 14 analytical functions, $D\in\{10,\dots,500\}$, 30 seed-paired runs.
- **Tests.** Per-cell Wilcoxon signed-rank, Holm-corrected within each $D$ ($m=13$, Quartic excluded). A cell is a tie if both algorithms reach $10^{-8}$ in all 30 runs; this rule was fixed after the results were inspected.
- **Long-run splits.** The longest-run split (5000×10) is balanced and not robust. 1000×50 and 500×100 are mostly tied, with losses for GWO_LN growing with $D$.
- **Short-run splits.** 100×500 reverses direction with $D$. The two shortest-run splits (50×1000, 10×5000) favor GWO_LN at $D\ge30$, but in cells where neither algorithm converges.
- **Shifted function.** On the single shifted function (ShiftedAckley, constant diagonal shift, unshifted bounds), GWO_LN is +7/=17/−18 over 42 cells and loses at $D=10$ in every split.
- **Center bias.** Both algorithms solve Ackley01 in every run at every $D$ in 5000×10 and solve ShiftedAckley in none. The authors read this as a center/origin bias that GWO_LN does not remove.
- **Unrun protocol.** The paper lays out a protocol for CEC 2017/2022, GWO-family and SOTA comparators, and a factorial ablation; none of it has been run.

**What I like.** The paper is unusually honest. It:
- describes the algorithm at operator level;
- refuses to pool over $D$;
- reports outcomes on origin-centered functions separately;
- discloses post-hoc choices and runs sensitivity variants;
- discloses stored-statistic anomalies;
- traces every number to a ledger.

The ledger discipline is exemplary. In my spot-check (Section 5.4) every number matched the ledger, apart from rounding slips.

---

## 2. Recommendation

### IEEE TEVC: **Reject**, with an invitation to submit a substantially new study

TEVC expects one of two things: an algorithmic or methodological contribution of broad significance, or a thorough empirical study whose conclusions transfer beyond the algorithm tested. The manuscript offers neither yet.

- **Analysis.** The analytical content is correct but elementary. I verified Tables 1 and 2 and Eqs. (8) and (10).
- **Empirical evidence.** The design has four weaknesses:
  - it rests on a bespoke 14-function set dominated by origin-centered, mostly separable functions;
  - only one function is shifted, with no rotation;
  - there is one comparator, which is itself non-standard;
  - no per-run data were kept.
- **Outcome.** The headline result is essentially null or mixed ("not uniformly better; depends on regime and dimension"). The authors themselves cannot separate its three candidate explanations.
- **Contribution 4** is an unrun protocol, which is not a contribution at a journal of record.

None of this can be fixed by rewriting.

### ACM TELO: **Major revision**, borderline reject-and-resubmit, conditional on new experiments

TELO is the more natural home for a careful characterization or negative-result study, and the manuscript's methodological hygiene suits it. But TELO reviewers will still require three things:

- per-run data, effect sizes and distributional displays;
- a design that can attribute effects to components (the 2×2 ablation);
- evidence that is not dominated by center bias (randomized shifts on the existing functions at a minimum, ideally CEC 2017/2022).

If the revision delivers these, a TELO paper titled roughly "Horizon-dependent control schedules, budget allocation and center bias in GWO: a component-level characterization" is publishable. In its current form it is not, at TELO either.

### Is it publishable as a characterization study?

**Potentially yes, but not on the current data.** A characterization study must deliver one of two things: a mechanism, or a finding that holds across reasonable perturbations of the design. At present:

1. Most cells that drive the counts are origin-centered. On these, both algorithms show signs of origin collapse rather than search (Major 1). They therefore tell us little about either algorithm.
2. The cells that are not origin-centered are mostly unconverged short runs at errors of $10^2$–$10^{11}$.
3. The one diagnostic function supports a mechanism (Section 3.4), but the paper does not test it quantitatively.

Rerunning the existing design is cheap: analytical functions, two algorithms, seeds known. The most efficient path to a publishable paper is to rerun with full logging and a small ablation, not to rewrite.

---

## 3. Major concerns

The top five are M1–M5, in priority order. Each item gives the location, the problem, why it matters for a Q1 venue, the remedy, and whether the remedy needs **writing only (W)**, **analysis of stored data (A)** or **new runs (R)**.

### M1. Center bias makes almost all of the evidence uninformative, and the paper under-reads its own data on this point

**Location:** §4.1, §5.1, §5.3, §6.2, Abstract, Conclusions.

**Problem.**
- **The paper's own framing.** It treats wins on origin-centered functions as "weak evidence". The data suggest they are close to *no* evidence.
- **Ackley01 and the other unimodal functions.** In 5000×10, both algorithms reach $<10^{-8}$ on Sphere, Ackley01, ChungReynolds and Csendes at every $D$ up to 500. That is with 50,010 evaluations, 1/100 of the CEC allocation at $D=500$ (ledger, `R5000x10-D<D>-<f>-*-mean-err-cec`). This rate of progress is at or beyond that of an optimally step-size-adapted, comparison-based ES on the 500-D sphere. On multimodal Ackley it is implausible unless the method exploits the origin. It matches the contraction toward the origin that §3.4 derives: when $\mathbf X\approx\mathbf X_L\approx\mathbf 0$, the step collapses multiplicatively. Ties and wins on these functions most likely measure how fast the origin collapse proceeds under each split, not search quality. The randomized-shift reruns below are the decisive test.
- **Rosenbrock, which the paper calls "off-center".** In 5000×10 its final errors are 6.16, 26.6, 46.9, 77.2, 117, 298 and 498 at $D=10,\dots,500$ for both algorithms. Rosenbrock's value at the origin is $f(\mathbf 0)=D-1$ (9, 29, 49, 79, 119, 299, 499). Both algorithms therefore appear to end near the origin, not near $\mathbf x^\ast=\mathbf 1$. This is the strongest case, but it is an inference from error values and should be confirmed with the stored distance-to-optimum field (X_Err_Mean).
- **DixonPrice, also "off-center".** Both algorithms end at mean error 0.6667 in all long-run cells. $2/3$ is the value of DixonPrice's local minimum at $(1/3,0,\dots,0)$, a point next to the origin. The global optimum has $|x_i^\ast|\to1/2$, so it is also fairly close to the origin, and this local minimum is a generic trap for many methods. The DixonPrice data are therefore *consistent with* origin attraction rather than proof of it.
- **What this means.** If X_Err_Mean confirms it, the off-center pair does not "test center bias less sharply" (§5.3). It shows the bias, most clearly on Rosenbrock. In the long runs, the "ties" on these functions would then be ties between two algorithms trapped near the origin.
- **ShiftedAckley.** This is the one function that tests the question. It has a constant diagonal shift, no rotation, and unshifted bounds, so origin bias and center bias are confounded (as the authors admit), and $\lVert\mathbf x^\ast\rVert=10\sqrt D$ is confounded with $D$.

**Why it matters for Q1.**
- Kůdela (2022) and Niu et al. (2019) are already cited. After them, reviewers will not accept regime-level claims computed over a set where 12 of 13 counted functions appear to be origin-attracting (pending the X_Err_Mean check).
- The headline "regime pattern" (Table 5.1) is computed almost entirely on such cells. For example, 10×5000 at $D=50$: 8 of 11 wins are origin-centered and the remaining 3 are the two near-origin "off-center" functions plus ShiftedAckley.

**Remedy.**
- **(A)** Extract X_Err_Mean for Rosenbrock and DixonPrice from the workbooks and report it. If confirmed, say plainly in §5.3 that the off-center functions show origin attraction, and reclassify them.
- **(R)** Rerun all 13 functions with a random shift $\mathbf o\sim U[-0.8\,b,0.8\,b]^D$ per function and per $D$, fixed across algorithms and seeds. Run two variants:
  - bounds shifted with the optimum, so the optimum stays at the domain center but away from the origin;
  - bounds not shifted, so the optimum is away from both.
  This 2-way design separates origin bias from center bias, which the paper says its data cannot do.
- **(R)** Add the $f_0$ structural-bias test of Kononova et al. (2015): a uniform random objective, with final positions tested for uniformity. Tooling exists for this.
- **(R)** Add the CEC 2017/2022 runs of §4.6, which are shifted and rotated.
- **(W)** Until the reruns exist, stop computing headline counts over origin-centered functions. Report them in a separate table labelled as a center-bias diagnostic.

### M2. The statistical evidence cannot be audited, and parts of the stored statistics are demonstrably defective

**Location:** §4.4, §4.5, §5.4, §5.5; ledger "Anomalies".

**Problem.**
1. **No per-run data.** Only aggregates were stored. Without per-run values, nobody can compute $\hat A_{12}$, draw boxplots or ECDFs, re-test, or check the seed pairing on which the signed-rank test depends (ledger `X-not-computable`).
2. **Defective rows from the result exporter.**
   - 14 rows have impossible statistics: $|r|>1$, $|Z|>4.78$, or a positive $Z$ inconsistent with $p$. Two examples: $Z=r=71$ for Griewank in 5000×10 at $D=300$, and $Z=r=111$ for XinSheYang01 in 500×100 at $D=50$. These look like column swaps or a different statistic being written.
   - 35 rows have a $p$ below the floor attainable once sub-$10^{-8}$ errors are set to zero; 14 of them carry primary $\pm$ labels.
   - Once one field of the exporter is known to be wrong, a reviewer cannot assume that the $p$ field is right.
3. **Tests on unfloored errors.** §4.3 and §4.5 disclose that the $10^{-8}$ CEC floor is applied for reporting but not for testing. As a consequence, differences between $10^{-15}$ and $10^{-12}$ can decide a cell. Rule 1 patches only the cells where both algorithms converge in all 30 runs.
4. **Direction from the mean.** Each label's direction comes from the *mean* difference, but the test is a rank test on paired differences. In heavy-tailed cells (XinSheYang01 up to $10^{210}$) the two can disagree. The median-direction variant changes verdicts (§5.4).
5. **Tie rule and reference split fixed post hoc.** Both were fixed after inspection (disclosed). The internal ledger, however, calls rule A "the pre-registered tie rule" (ledger_summary, "Other variants"). This must be reconciled before any supplementary material is released (see m14).

**Why it matters for Q1.** TEVC and TELO reviewers now routinely expect effect sizes, distributional displays and re-runnable statistics. Arcuri & Briand (2011) and Derrac et al. (2011) are cited by the authors themselves. "Our tests were computed by software that also produced impossible Z values, and the raw data were discarded" is not a position a referee can sign off on.

**Remedy (R, cheap).**
- Rerun the existing design (6 splits × 14 functions × 7 $D$ × 30 seeds × 2 algorithms ≈ $1.8\times10^9$ analytical evaluations; embarrassingly parallel) with long-format per-run logging: seed, NFE, final error, and error at fixed NFE checkpoints.
- Confirm that the stored aggregates reproduce. If they do, that becomes a reproducibility statement in its own right.
- Then:
  - floor errors at $10^{-8}$ **before** testing, which removes the need for rule 1, the "agree within $10^{-12}$" rule and rule 5;
  - take the direction from the Hodges–Lehmann estimator or $R^+-R^-$;
  - report $\hat A_{12}$ with bootstrap CIs;
  - consider a Bayesian signed-rank test with a ROPE (Benavoli et al., 2017, JMLR), which formalizes the "practically equivalent" notion the post-hoc tie rule approximates.
- Fix the exporter or drop its $Z$ and $r$ fields.

### M3. Without an ablation, no effect can be attributed to a component; the 2×2 ablation belongs in this paper

**Location:** §2.5, §4.2, §6.1, §6.5, §7.

**Problem.**
- The comparison changes two operators at once (schedule, C-coupling). §6.1 offers three explanations and concludes that "only the factorial ablation… can separate" them.
- A characterization study whose central question is left to future work has not characterized anything. The data contain 2 of the 8 cells of the planned design.
- Section 3.4 makes a specific, testable claim: at equal iteration, GWO_LN's larger late residual "comes mainly from its later schedule, not from the C coupling". The 2×2 design tests it directly.
- **Unexploited quantitative evidence.** The stored data hold a quantitative hint the authors do not use. On ShiftedAckley at $D=10$, take the ratio of median final errors (GWO_LN/GWO) per split and set it beside the ratio of the expected late-phase residuals from §3.4, $\tfrac a2\,\mathbb E|C-1|$, evaluated at $e=E-1$:

  | E | predicted ratio | observed median ratio |
  |---|---|---|
  | 5000 | 17 | 20 |
  | 1000 | 14 | 16 |
  | 500 | 12 | 14 |
  | 100 | 9 | 15 |
  | 50 | 7 | 14 |
  | 10 | 3.3 | 3.8 |

  (Medians from ledger `R<rg>-D10-ShiftedAckley-*-median-err-cec`; predictions computed by this reviewer from Eqs. (4) and (10).)

  This is a crude, aggregate-level comparison and is not a finding. It does suggest that §3.4 could be made **predictive** and then tested. That would be the strongest possible contribution of the paper.

**Why it matters for Q1.** Following Camacho-Villalón et al., a GWO variant paper earns its place only through component-level understanding. Without the ablation the paper reports a correlation between a bundle of changes and a split.

**Remedy (R, cheap).** Run the full 2×2 (schedule {linear, LN} × C {$2\mathbf r_2$, $a\mathbf r_2$}), greedy fixed, plus canonical non-greedy GWO as a fifth arm. Use at least one long-run and one short-run split at equal NFE, and the randomly shifted functions of M1. Add two schedule controls:
- an **$e/E$-only version** of the LN schedule, for example $a=2(1-(e/E)^{\ln\sqrt{E}})$ or a fitted power law $2(1-(e/E)^k)$ matched to GWO_LN's mean $a$. This tests whether the $E$-dependence that the paper emphasizes matters at all.
- a **0-based linear schedule** without the degenerate final iteration.

Log the greedy acceptance rate per iteration, which §3.4 and §6.5 already identify as the direct test.

### M4. The split ("regime") axis is confounded, and the splits where GWO_LN wins are not practically relevant

**Location:** §4.2, §5.1, §5.4, §6.3, Abstract.

**Problem.**
1. **Unequal budgets.** Budgets differ across splits by up to 10% (50,010 to 55,000), because the initial population is $N$ evaluations.
2. **Degenerate last iteration.** Both algorithms run a final iteration with $a=0$ that proposes one point $N$ times: 9.1% of the budget at $E=10$.
3. **Wins only in extreme splits.**
   - The splits where GWO_LN wins clearly are $E\in\{10,50\}$ with $N\in\{1000,5000\}$. Ten iterations is close to random sampling followed by a few contraction steps, and no practitioner would run GWO this way.
   - At conventional population sizes ($N=50$–$100$, i.e., 1000×50 and 500×100), the result is mostly ties with losses for GWO_LN that grow with $D$.
   - The abstract leads with the short-run wins: "GWO_LN has lower final error on most… functions".
4. **Budget does not scale with $D$.** It is 1/100 of the CEC allocation at $D=500$, so every high-$D$ cell describes early search. "Wins" at errors of $10^5$–$10^{11}$ (§5.1) compare which algorithm has descended further from a random start.

**Why it matters.**
- A characterization of "how budget allocation interacts with the schedule" needs a clean budget axis.
- The paper's own analysis shows that changing $E$ changes the GWO_LN schedule but not the baseline's (§3.3). Split effects are therefore algorithm × split interactions by construction.

**Remedy.**
- **(R)** Fix the budget exactly, setting $E=\lfloor B/N\rfloor-1$. Scale $B$ with $D$ (e.g., $B=10^4 D$ capped at the largest $D$ the authors can afford, or a separate fixed-target analysis).
- **(R)** Replace $N\in\{1000,5000\}$ by a practical range, e.g. $N\in\{10,20,50,100,200\}$. Alternatively, keep the extremes as an explicit stress test, not as a headline.
- **(R)** Report anytime performance (ECDF/ERT over targets, §2.4 already cites COCO and IOHprofiler). This removes the need to compare splits at one final budget.
- **(W)** Rewrite the abstract so it leads with the conventional splits.

### M5. Provenance, motivation and contribution framing

**Location:** §1 (paragraph 4 and contributions), §3.2, §3.6.

**Problem.**
- **Provenance.** The manuscript never says who proposed GWO_LN, where, or why. §3.2 says the implementation "is the definition of the algorithm", and the docstring formula differs from the code at $e=1$. If GWO_LN is the authors' own, the paper should say so and own it. If it comes from the literature, it must be cited.
- **Motivation.** No rationale is given for $(e/E)^{\ln e}$.
  - The exponent $\ln e$ depends on the iteration *count*, which is not a natural quantity (it is not invariant to, e.g., counting generations in pairs).
  - The analysis in §3.3 suggests the horizon dependence and the non-monotone first $\sqrt E$ iterations are incidental properties of a formula rather than design decisions.
  - A characterization of an unmotivated tweak is exactly what the Camacho-Villalón critique warns against, unless the study yields insight that transfers beyond the tweak (M3).
- **Selection history.** The GWO source directory of the code base holds many sibling variants (schedule, cosine, DE-hybrid and weighted-leader versions). If GWO_LN was selected from a larger set after preliminary runs, that is a forking-paths issue and must be disclosed.
- **Contributions.**
  - Contribution 1 (algebra) is correct but elementary.
  - Contribution 3 is a paragraph of ledger-level numbers, not a contribution statement.
  - Contribution 4 is an unrun protocol and should be removed from the contribution list.
- **Missing literature.**
  - The paper does not connect to the parameter-control literature (Eiben, Hinterding & Michalewicz, 1999, IEEE TEVC).
  - Greedy replacement already produces a per-iteration success signal. Success-based step-size adaptation (the 1/5th rule and its descendants, or the SHADE-style success histories the paper cites) is the obvious closed-loop alternative to any open-loop schedule. A Q1 reviewer will ask why an open-loop schedule is worth characterizing at all.

**Why it matters for Q1.** Editors at TEVC and TELO now desk-reject GWO-variant papers that cannot say why the variant exists. An undisclosed selection from many sibling variants would also undermine every $p$-value in the paper.

**Remedy (mostly W).**
- State the provenance and any selection history.
- Give the design rationale, or state plainly that there is none and that the paper studies GWO_LN as an existing artifact.
- Reframe the contribution as component-level and transferable. Two candidates:
  - (i) horizon-dependent schedules make budget-split comparisons non-commensurate;
  - (ii) GWO's $(\mathbf C-1)\odot\mathbf X_L$ term produces origin collapse whose speed depends on the schedule, quantified by §3.4.
- Discuss closed-loop alternatives.
- Drop contribution 4 and condense contribution 3 to three sentences.

### M6. XinSheYang01 has the same measurement problem that led to Quartic's exclusion, and "divergence" is the wrong word

**Location:** §4.1, §4.3, §5.5.

**Problem.**
- **Noisy minimum.** XinSheYang01, as implemented, multiplies each term by $\varepsilon_i\sim U[0,1]$, redrawn at every evaluation. The stored value is the best *noisy* observation retained by greedy selection. In every unconverged run this is the minimum of noisy draws, biased downward. That is the same bias for which Quartic was excluded. §4.3's claim that it "remains a valid error measure" holds only at $\mathbf x^\ast$.
- **"Divergence" is impossible here.** Under strict greedy replacement from an evaluated initial population, the best stored value is non-increasing. Errors of $10^{148}$–$10^{210}$ are therefore not divergence. They are initial-population magnitudes ($|x_i|^i$ with $i$ up to 500 overflows) that the algorithms did not reduce far enough. Both start from the same initial population, so the difference between them is in how far each descended. The workbooks also store Err_Std as "∞" in eight XinSheYang01 cells at $D=500$.
- **Bounds unverified.** The ledger notes that the bounds used by the runner were not verified, yet Table 1 states $[-5,5]$.

**Why it matters.** XinSheYang01 contributes to every count, and to most of the "anomalies".

**Remedy.**
- **(A)** Report a 12-function sensitivity count without XinSheYang01, computable now from stored $p$-values.
- **(W)** Replace "diverges" with "heavy-tailed non-convergence from the initial population".
- **(R)** Verify the bounds. Preferably drop noisy functions from a noise-free study, or re-evaluate the returned solution noise-free.

### M7. Comparator set too thin for any practical claim; GWO-family comparators are needed even for a characterization

**Location:** §2.5, §4.5, §6.4.

**Problem.**
- The only comparator is a non-standard GWO with greedy selection added.
- Comparing against SOTA (L-SHADE, jSO, NL-SHADE-RSP, CMA-ES) is not necessary for a characterization paper, and I would not insist on it at TELO.
- What is necessary: (a) canonical GWO (non-greedy), so the baseline is recognizable; (b) at least one other schedule-only variant (mGWO), so that "characterization of a schedule change" has a reference class.
- Note that the code base's "MGWO" key refers to a different algorithm (§4.6), so mGWO must be implemented and validated against its paper.

**Why it matters.**
- **TEVC:** absence of SOTA comparators is close to an automatic reject.
- **TELO:** absence of any recognizable GWO baseline is a major issue.

**Remedy (R).**
- For TELO: canonical GWO plus mGWO in the reruns, with the 2×2 arms.
- For TEVC: add the four SOTA algorithms on CEC 2017/2022 with authors' defaults, at the editions' budgets.

### M8. Reproducibility and artifact availability

**Location:** §3.2, §4.2; there is no availability statement.

**Problem.**
- GWO_LN is defined by "the implementation in the suitelab code base". That implementation inherits key semantics from an external base-optimizer framework:
  - top-3 leader selection;
  - the greedy-replacement operator;
  - bound repair;
  - the initialization stream;
  - the evaluation-count cap, whose default has changed since the runs (§4.2).
- No repository URL, commit hash, package versions (including the Opfunu version, which defines XinSheYang01 and the noise behavior), hardware, or data deposit is given.
- The workbooks hold aggregates only.
- An uncounted "probe evaluation" is made before each run.

**Why it matters for Q1.** TELO (ACM) has an artifact and reproducibility culture, and TEVC reviewers increasingly ask for code and data. A result that depends on an unpinned framework default (the NFE cap) cannot be reproduced by a reader.

**Remedy (W + R).**
- Release a self-contained reference implementation of both algorithms (about 60 lines of NumPy) that does not depend on the framework.
- Pin all versions and give the runner flag for uncapped NFE.
- Deposit the per-run data and ledger script (e.g., Zenodo DOI).
- Add a data and code availability statement.

---

## 4. Minor concerns

Each item gives the location, the problem, why it matters, and the remedy, marked W (writing), A (analysis of stored data) or R (new runs).

- **m1. Internal contradiction on precision (§4.1 vs §3.4; W).**
  - §4.1: "Very small steps, and therefore very high precision, are only possible in coordinates where $x_j^\ast=0$."
  - §3.4: the perturbation "does not impose a hard floor on precision".
  - *Why:* a referee will read §4.1 as an overclaim that the paper itself refutes.
  - *Remedy:* align §4.1 with §3.4.
- **m2. Internal contradiction on the mechanism (§4.1 vs §3.4, §6.1; W).**
  - §4.1: "GWO_LN couples $C$ to $a$ for the whole run, so wins on origin-centered functions are especially weak evidence for this variant."
  - §3.4 and §6.1: the coupling matters materially only where $a<1$, and the schedule dominates the late residual.
  - *Why:* the paper's one mechanistic claim is stated two incompatible ways.
  - *Remedy:* align §4.1.
- **m3. Duplicate table numbers (§3 Tables 1–2, §4 Tables 1–2, §5 Tables 5.x; W).** *Why:* cross-references such as "(Table 2)" in §6.1 are ambiguous. *Remedy:* number all tables globally.
- **m4. Rounding inconsistency (§5.1 vs §5.2 and the §1 notes; W).** The 50×1000 $D=120$ sign test is $p=0.02246$ in the ledger. §5.1 prints 0.023; §5.2 and the §1 notes use 0.022. *Why:* in a ledger-traced paper, any mismatch invites a referee to distrust the rest. *Remedy:* use 0.022 throughout.
- **m5. Wording drift on 100×500 (§7 paragraph 3 vs §1 contribution 3; W).** The Conclusions say 100×500 "favors GWO_LN from $D=30$ to 120"; the Introduction says "leans", and no sign test there is below 0.05. *Why:* the Conclusions overstate a margin that is not significant. *Remedy:* use "leans" throughout.
- **m6. "Same budget" (Abstract sentence 3; §1 contribution 1; W).** "Two regimes sharing one/the same budget" contradicts §4.2, where budgets differ by up to 10%. *Why:* it is the first factual claim in the abstract, and it is inaccurate. *Remedy:* say "nearly equal budgets".
- **m7. §5.2 cell count (§5.2 paragraph 1; W).** "It differs from the sign test on the significance labels… in four cells" includes 10×5000 at $D=120$, where both tests are significant and only the strength differs. *Why:* this is a minor precision issue. *Remedy:* say three cells differ in significance and one in strength.
- **m8. Figure plan inconsistent with the text (§4.3 figure list; §5.1, §5.2, §5.3, §5.5 figure references; W, then R).**
  - fig03 (cross-split heatmap) is cited in §5.1 but missing from the §4.3 figure plan.
  - The planned success-rate figure is never cited in §5.
  - fig02, fig03 and fig04 are currently drawn from the 14-function sensitivity count, not the primary count.
  - The planned convergence curves are means. Means are dominated by heavy tails (XinSheYang01, Zacharov); after the rerun, plot medians with IQR bands.
  - Add a split × $D$ heatmap of the median $\log_{10}$ error ratio. It is more informative than +/=/− counts.
  - Add, per function, an overlay of convergence curves against NFE for all six splits. It shows directly that the short splits are "early search".
  - *Why:* figures are what reviewers read first. In the current plan they would show a different count from the tables, and the means they plot are dominated by a handful of runs.
- **m9. "Equal medians" for DixonPrice (§5.3, off-center paragraph; W).** In 5000×10 at $D=500$ the median direction of this cell is a *loss* for GWO_LN (ledger `R5000x10-D500-rule-a-mean-vs-median-disagree`). *Why:* "equal" hides a direction reversal. *Remedy:* say so, and note that these cells sit at the $2/3$ local minimum (M1).
- **m10. Paired test (§4.2 last paragraph; §4.4; W/R).** The signed-rank test is paired only through the shared initial population; the random streams diverge after iteration 1. *Why:* the validity of the primary test rests on a pairing assumption that the data cannot confirm (ledger `X-not-computable`). *Remedy:* justify the pairing, or add an unpaired Mann–Whitney check after the rerun.
- **m11. Sign test on labels (§5.1, §5.4, §6, §7; W).** Functions are a fixed, hand-picked, origin-heavy set, not a random sample from a population of problems. *Why:* a sign test over them supports no inference about "functions in general", yet it is quoted as the only test of a margin. *Remedy:* present it as descriptive and call its $p$-values "nominal".
- **m12. Friedman ranks and the Derrac test (§5.2, Table 5.2; W).** With $k=2$, the Friedman analysis is a sign test on means, and the across-function Wilcoxon mixes scales up to $10^{210}$. *Why:* the table takes space and adds no information beyond Table 5.1, which the text itself concedes. *Remedy:* move Table 5.2 to the supplement.
- **m13. Missing title (front matter; W).** No title appears in the section files. *Why:* the title sets the reader's expectation and must match the paper's characterization framing. *Remedy:* choose a title that does not imply improvement.
- **m14. Ledger and supplementary hygiene (`ledger_summary.md` header and "Other variants"; W).**
  - The ledger header still says "Holm within each dimension (m = 14)" while the primary count uses $m=13$.
  - The ledger calls rule A "pre-registered" (see M2).
  - *Why:* once released, the supplement would contradict the paper's own disclosure that the rule was fixed after inspection.
  - *Remedy:* fix both before release.
- **m15. Open checks (§2.1, §3.1, §3.6, §6.1, and §1 paragraph 3; W).** `NEEDS-CHECK` items cover Mirjalili's pseudocode, the IGWO personal-best term, whether the mGWO and IGWO schedules depend on $e/E$ only, and the Camacho-Villalón wording. The `NEEDS-REF` concerns "how schedule variants are typically evaluated". *Why:* the claim that GWO_LN's $E$-dependence is distinctive (§3.6) and the motivation sentence in §1 both depend on these checks. *Remedy:* close each check; support the §1 sentence with a citation or a small systematic count, or remove it.
- **m16. Repetition (throughout, especially §1, §5.1, §5.3, §5.4, §6, §7; W).** The "10% more evaluations" caveat appears at least ten times, and the non-convergence caveat about eight times. *Why:* the paper reads defensively, and length budgets at both venues are tight. *Remedy:* state each caveat once, in §4.2 and §5.1, and refer back.
- **m17. "Canonical" linear schedule (§3.1 last paragraph; §4.2; W).** The baseline is called canonical while it runs a 1-based counter that differs from Mirjalili et al.'s and ends with a degenerate $a=0$ iteration. *Why:* "canonical" invites readers to treat the baseline as standard GWO, which it is not. *Remedy:* say "linear schedule, 1-based".
- **m18. Leader selection cost (§3.5 last paragraph; W).** The remark about the $O(N\log N)$ full sort describes the implementation, not the algorithm. *Why:* it is a distraction. *Remedy:* omit it or move it to a footnote.
- **m19. Quartic surrogate (§4.3 noisy-functions paragraph; W).** X_Err_Mean is normalized by $\sqrt D$ (ledger). *Why:* an unnormalized reading would mislead. *Remedy:* state the normalization if the surrogate is ever quoted, or drop the remark.
- **m20. Related work gaps (§2.2–§2.4; W).** *Why:* each item below bears directly on a claim or a remedy in this report. *Remedy:* consider the following, after checking them through the project's reference workflow:
  - parameter control (Eiben, Hinterding & Michalewicz, 1999);
  - structural-bias tooling (Vermetten et al., BIAS toolbox, IEEE TEVC 2022);
  - population-size studies (Piotrowski, 2017, "Review of differential evolution population size"; Piotrowski et al., 2020, on PSO population size);
  - the metaphor critique by Aranha et al. (2022, Swarm Intelligence);
  - Bayesian comparison (Benavoli et al., 2017, JMLR).

---

## 5. Specific checks

### 5.1 Novelty and contribution framing given the Camacho-Villalón critiques

**What the authors do well.**
- They accept the critique explicitly.
- They describe GWO_LN purely by operators: §3.6 is a model paragraph.
- They never invoke the metaphor.
- The $(\mathbf C_L-1)\odot\mathbf X_L$ decomposition is a nice concrete instance of the critique's point: a performance-relevant operator property that the metaphor hides.

**What is missing.** Accepting the critique raises the bar the paper has to clear.
- If GWO is "a population method with a step-size schedule", then GWO_LN is "a different open-loop step-size schedule plus a coupling". The burden is to show that this schedule teaches us something about step-size schedules or about translation dependence that is not already known.
- **On schedules:** that a step-size schedule should be judged at several budget splits is known from Piotrowski et al. (2017), already cited. The horizon dependence is a property of this one formula.
- **On translation dependence:** GWO's origin bias is known (Niu et al., 2019).
- **The candidate novel insight** is therefore the quantitative link in §3.4 between schedule, $\mathbb E|C-1|$, and the residual step on shifted problems (see M3). Developed and tested, it would make the paper.

**Verdict.** Novelty is currently insufficient for TEVC. For TELO it is sufficient only if the component-level analysis is delivered.

### 5.2 Adequacy of the function set, the single shifted function and the comparator set

**Function set.**
- 14 functions, 11 of them origin-centered.
- Several are near-duplicates in the relevant sense: separable or near-separable, with a bowl around the origin. ChungReynolds is $(\sum x_i^2)^2$; Sphere, Csendes, Griewank and Salomon all collapse at the origin.
- Two are noisy (Quartic, XinSheYang01) in a noise-free study.
- None is rotated. GWO's operators are per-coordinate, so separability favors it.
- The two "off-center" functions show signs of origin attraction (M1).

**Shifted function.** One function, a constant diagonal shift ($\mathbf o=10\cdot\mathbf 1$), unshifted bounds, $\lVert\mathbf x^\ast\rVert=10\sqrt D$ confounded with $D$. Above $D\approx30$, ShiftedAckley errors of 9–20 mean the population never reaches the basin. Ackley is roughly 21–22 at random points. Those cells test early descent, not the late-phase mechanism. The diagnostic cells are $D=10$ (and partly $D=30$), and there GWO_LN loses in all six splits. This is the paper's most robust result. None of its labels rests on a floor-violating $p$. Five of the six $D=10$ losses have $p=2^{-29}$ and survive global correction (5.3). The 5000×10 cell ($p=0.0011$) survives global BH but not global Holm.

**Comparators.** Insufficient for any claim beyond "GWO_LN vs this greedy GWO" (M7).

**Adequacy for the claims made.**
- *"Direction depends on regime and dimension"*: adequate as a description of these 13 functions, inadequate as a statement about GWO_LN.
- *"Bias that GWO_LN does not remove"*: adequate. It rests on one pair, but the effect is extreme (100% vs 0% success at every $D$), and the off-center data corroborate it.
- *"Short-run advantage"*: not adequate. The cells are unconverged, origin-dominated and budget-confounded.

### 5.3 Statistical validity

**Holm per D.**
- Defensible as a family definition, and the refusal to pool over $D$ is right.
- There are 42 families with no correction across them, and the cross-split pattern is read informally.
- **My check.** I re-applied correction globally using the stored unadjusted $p$-values: the primary rule, 428 non-tied tests across all 42 cells. I first validated the reconstruction: with per-$D$ Holm ($m=13$) it reproduces all 42 cells of Table 5.1 exactly.
  - Global Holm: per-split tallies of 9/72/10 (5000×10), 8/68/15, 7/62/22, 34/34/23, 55/21/15 and 66/23/2 (10×5000).
  - Global BH: 15/63/13, 16/60/15, 11/52/28, 42/24/25, 57/16/18 and 70/19/2.
  - ShiftedAckley: 6+/16− under global Holm and 7+/20− under BH.
- **Reading.** The qualitative pattern is *not* an artifact of the family definition, because many stored $p$ sit at the exact-test floor $2^{-29}$. The 5000×10 "balance" flips with the choice (9/10 under Holm, 15/13 under BH), which confirms the authors' reading that it is not robust.
- **Implication.** Multiplicity is not the main threat. The main threat is what the tests compare: sub-tolerance differences, unconverged runs and origin collapse.
- **Remedy (A).** Report the global Holm/BH variant in the supplement.

**Tie rule fixed post hoc.** Disclosed, with sensitivity counts; this is handled about as well as it can be without new data. The rerun with flooring before testing makes the rule unnecessary (M2). Note the "pre-registered" wording in the ledger (m14).

**Sign tests.**
- On labels: descriptive only (m11).
- On means: redundant with Friedman for $k=2$.
- Both are unadjusted over 42 cells. Say "nominal $p$".

**Absence of per-run data and $\hat A_{12}$.**
- This is the single largest statistical gap.
- Combined with the exporter defects, it means the inferential layer cannot be independently verified.
- The fix is cheap (M2). Without it I would not recommend acceptance at either venue.

### 5.4 Internal consistency: spot-check against the ledger

I checked 30 manuscript numbers against `claims_ledger.json`, recomputed Tables 1 and 2 of §3 from Eq. (4), and checked Eqs. (8) and (10) algebraically. All matched except the rounding slip in row 13. The arithmetic of the schedule analysis is correct.

| # | Location | Claim in manuscript | Ledger id | Ledger value | Verdict |
|---|---|---|---|---|---|
| 1 | Abstract, §1, §5 | ShiftedAckley +7/=17/−18 over 42 cells | X-shifted-summary | 7/17/18 | ✓ |
| 2 | §4.2 Table 2 | NFE 50,010 … 55,000 | X-nfe-budgets | 50,010 / 50,050 / 50,100 / 50,500 / 51,000 / 55,000 | ✓ (9.98%) |
| 3 | §5.1 Table 5.1 | 500×100 $D=500$: 1/2/10 | R500x100-D500-holm-wtl-rule-a-noquartic | 1/2/10 | ✓ |
| 4 | §5.1 | sign test 500×100 $D=500$, $p=0.012$ | R500x100-D500-sign-test-noquartic | 0.01172 | ✓ |
| 5 | §5.1 | 50×1000 $D=80$, $p=0.039$ | R50x1000-D80-sign-test-noquartic | 0.03857 | ✓ |
| 6 | §5.1 | 1000×50 tally 66 of 91 tied | R1000x50-tally-over-D-primary | 10/66/15 | ✓ |
| 7 | §5.1 | 10×5000 $D=500$ ChungReynolds $6.68\times10^{10}$ vs $1.38\times10^{11}$ | R10x5000-D500-ChungReynolds-*-mean-err-cec | 6.677e10 / 1.378e11 | ✓ |
| 8 | §5.1 | Rosenbrock $3.09\times10^8$ vs $5.84\times10^8$ | R10x5000-D500-Rosenbrock-*-mean-err-cec | 3.090e8 / 5.836e8 | ✓ |
| 9 | §5.1 | Sphere 59.4 vs 216 (10×5000, $D=30$) | R10x5000-D30-Sphere-*-mean-err-cec | 59.38 / 216.0 | ✓ |
| 10 | §5.1 | Sphere 10.6 vs 127 (50×1000, $D=120$) | R50x1000-D120-Sphere-*-mean-err-cec | 10.58 / 127.3 | ✓ |
| 11 | §5.1 | ChungReynolds SR 100% vs 0% (50×1000, $D=30$) | R50x1000-D30-ChungReynolds-*-success-rate | 100 / 0 | ✓ |
| 12 | §5.1 | Csendes SR 100% vs 73.3% (50×1000, $D=80$) | R50x1000-D80-Csendes-*-success-rate | 100 / 73.33 | ✓ |
| 13 | §5.1 | 50×1000 $D=120$ sign test $p=0.023$ | R50x1000-D120-sign-test-noquartic | 0.02246 | ✗ rounding: should be 0.022 (m4) |
| 14 | §5.1 | Csendes 3.3% (10×5000, $D=30$) | R10x5000-D30-Csendes-GWO_LN-success-rate | 3.33 | ✓ |
| 15 | §5.2 Table 5.2 | 500×100 $D=500$ rank 1.846, $p=0.040$ | R500x100-D500-friedman-floored-noquartic; -derrac-wilcoxon-noquartic | 1.846; 0.0398 | ✓ |
| 16 | §5.3 | ShiftedAckley 10×5000 $D=10$: 2.395 vs 0.640 | R10x5000-D10-ShiftedAckley-*-mean-err-cec | 2.3946 / 0.6397 | ✓ |
| 17 | §5.3 | 1000×50 $D=10$: 0.158 vs 0.0095 | R1000x50-D10-ShiftedAckley-*-mean-err-cec | 0.1577 / 0.0095 | ✓ |
| 18 | §5.3, §6.1 | 10×5000 $D=50$: 9.98 vs 10.97 | R10x5000-D50-ShiftedAckley-*-mean-err-cec | 9.983 / 10.974 | ✓ |
| 19 | §5.3 | 5000×10 ShiftedAckley 1.11 ($D=10$), 17.24 (GWO, $D=500$) | R5000x10-D10/D500-ShiftedAckley-*-mean-err-cec | 1.1096 / 17.241 | ✓ |
| 20 | §5.3 | Ackley01 SR 100%, ShiftedAckley SR 0%, all $D$, 5000×10 | R5000x10-D<D>-{Ackley01,ShiftedAckley}-*-success-rate | 100/100 and 0/0 at all 7 $D$ | ✓ |
| 21 | §5.3 | DixonPrice 0.667 vs 0.668 (100×500, $D=30$) | R100x500-D30-DixonPrice-*-mean-err-cec | 0.66670 / 0.66835 | ✓ |
| 22 | §5.3 | Rosenbrock $1.10\times10^3$ vs $6.11\times10^3$ (50×1000, $D=120$) | R50x1000-D120-Rosenbrock-*-mean-err-cec | 1096.9 / 6106.3 | ✓ |
| 23 | §5.3 | origin-centered 1/2/7 (500×100, $D=500$) and 8/1/1 (10×5000, $D=500$) | R*-D500-origin-centred-wtl-primary | 1/2/7; 8/1/1 | ✓ |
| 24 | §1 | 8 of 11 wins origin-centered (10×5000, $D=50$) | R10x5000-D50-origin-centred-wtl-primary | 8/2/0 | ✓ |
| 25 | §5.4 Table 5.5 | 5000×10 median-direction tally 8/71/12 | R5000x10-tally-over-D-primary-median | 8/71/12 | ✓ |
| 26 | §5.4 | 10×5000 tallies unchanged (69/20/2) | R10x5000-tally-over-D-primary-rule5 | 69/20/2 | ✓ |
| 27 | §5.5 | Zacharov 10×5000 $D=500$ flagged divergent | R10x5000-D500-Zacharov-divergent | True (but see M6 on the word) | ✓ |
| 28 | §3 Table 1 | all 54 schedule entries, first $a<1$, mean $a$ | recomputed from Eq. (4) | identical | ✓ |
| 29 | §3 Table 2, §6.1, §7 | 395/97/54/15/9/3 vs 2500/500/250/50/25/5 | X-schedule-E<E>-* | identical | ✓ |
| 30 | §3.3 | $a(1)=1.59$, $a_{\max}=1.47$ at $E=10$; $a_{\max}=1.96$ at $E=50$; crossover at $E=16$ | algebra | 1.595, 1.469, 1.956; $\ln E=4\ln2$ | ✓ |

**Consistency issues beyond the numbers:** see m1, m2, m4–m9 and m14.

### 5.5 Do the Abstract and Conclusions overstate anything?

On the whole they are careful. Specific issues:

- **Abstract, short-run sentence.** "With very short runs and large populations, GWO_LN has lower final error on most, mainly origin-centered, functions." This is accurate but it is the most prominent result in the abstract, and it is the least informative one (M1, M4). Lead with the conventional splits and the shifted function.
- **Abstract, "indicates a bias toward the origin or domain center".** Supported, and if anything understated given the Rosenbrock and DixonPrice data.
- **Abstract, "sharing one evaluation budget".** Inaccurate (m6).
- **Abstract, last sentence ("We outline a protocol, not yet run…").** Remove it. Abstracts report what was done.
- **Conclusions, "favors" for 100×500.** Stronger than the evidence (m5).
- **Conclusions, paragraph 2: "Splitting the same evaluation budget differently… changes the algorithm".** True by algebra, but the practical size of the $E$-dependence is untested. The first-crossing fraction moves only from 0.84 to 0.92 for $E\ge50$, and the $e/E$-only control (M3) is missing.
- **Introduction, contribution 1: "late in the run it increases the weight of that term".** True only for $a<1$ and only relative to the same $a$. §3.4 says the schedule dominates. Qualify it.

### 5.6 Reproducibility

Partially reproducible at best (M8).

**Positives.**
- Seeds are documented ($42+r$).
- NFE accounting is exact and verified.
- The ledger and its generating script make every *reported* number traceable.

**Negatives.**
- No per-run data.
- Exporter defects.
- Algorithm semantics depend on an external framework whose defaults have changed.
- No versions or commit hashes.
- An uncounted probe evaluation.
- Unverified XinSheYang01 bounds.
- No availability statement.

The fix is cheap and is also the fix for M2.

---

## 6. Prioritized revision plan

### A. Writing and analysis only (do first; none of this alone makes the paper acceptable)

1. **(M5)** State GWO_LN's provenance, design rationale (or its absence) and selection history. Reframe the contributions at component level, drop contribution 4, and condense contribution 3.
2. **(M1, A)** Extract X_Err_Mean for Rosenbrock, DixonPrice and ShiftedAckley from the workbooks. If the near-origin endpoints are confirmed, rewrite §5.3 and §6.2: the off-center functions *show* origin attraction. Move origin-centered counts out of the headline tables.
3. **(M6, A)** Add a 12-function sensitivity count without XinSheYang01. Replace "divergence" with "non-convergence from the initial population".
4. **(5.3, A)** Add the global Holm/BH variant to the supplement. Label all sign-test $p$-values as nominal and descriptive.
5. **(m1–m9, m14–m17)** Fix the contradictions, table numbering, rounding, "favors/leans", the "same budget" wording, figure-plan mismatches and ledger wording. Close the `NEEDS-CHECK` and `NEEDS-REF` items. Cut repeated caveats.
6. **(M8)** Add a data and code availability statement, pinned versions and a self-contained reference implementation.
7. Rewrite the Abstract to lead with conventional splits and the shifted function, and drop the unrun-protocol sentence.

### B. New runs, Tier 1: cheap, needed for TELO

Rough cost: about $10^9$–$10^{10}$ analytical evaluations; hours to a few days on a workstation.

1. **(M2)** Rerun the existing design with per-run long-format logging: final error, error at NFE checkpoints, greedy acceptance rate per iteration, and final position or distance to $\mathbf x^\ast$. Verify that the stored aggregates reproduce.
2. **(M2)** Then, in the analysis: floor at $10^{-8}$ before testing; take the direction from Hodges–Lehmann; report $\hat A_{12}$ with CIs, boxplots and median convergence curves; optionally add a Bayesian signed-rank test with a ROPE.
3. **(M3)** Run the 2×2 ablation (schedule × C-coupling) plus canonical non-greedy GWO, an $e/E$-only LN schedule, and a 0-based linear schedule. Use one long and one short split at exactly equal NFE.
4. **(M1)** Add randomly shifted versions of all functions, in two variants: bounds shifted with the optimum, and bounds not shifted. Add a Kononova $f_0$ structural-bias test.
5. **(M4)** Use exact-equal budgets, a practical $N$ range, a budget scaled with $D$ (or an anytime/ECDF analysis), and either justify $E=10$ as a stress test or drop it.
6. **(M3)** Test the §3.4 prediction quantitatively, i.e., whether late residual magnitudes predict the shifted-function gap across splits, using the acceptance-rate logs.

### C. New runs, Tier 2: needed for TEVC, strongly recommended for TELO

1. CEC 2017 (29 functions, $D\in\{10,30,50,100\}$, MaxFES $=10^4D$, 51 runs) and CEC 2022 (12 functions; $D=10$ at $2\times10^5$ and $D=20$ at $10^6$; 30 runs). Use the official function numbering, which differs from the Opfunu numbering as §4.6 notes.
2. Run the GWO family (canonical GWO, mGWO, IGWO, I-GWO), each validated against its paper.

### D. New runs, Tier 3: TEVC only

1. Run L-SHADE, jSO, NL-SHADE-RSP and CMA-ES (with IPOP/BIPOP restarts) with authors' defaults at the CEC budgets. Report where the gap to GWO_LN lies and on which function classes it narrows, as §2.3 already promises.

**Expected outcome by venue.**
- **A alone:** still reject at both venues.
- **A + B:** a credible TELO characterization paper.
- **A + B + C:** a strong TELO paper and a borderline TEVC submission.
- **D:** needed in addition for TEVC.

---

## 7. Questions for the authors

1. Who proposed GWO_LN, and was it selected from a larger set of GWO variants after preliminary runs?
2. Do X_Err_Mean values confirm that Rosenbrock and DixonPrice runs end near the origin in the long-run splits?
3. Can you explain the 14 rows with impossible $Z$/$r$? Which statistic and software produced the stored $p$-values, and does the same code path produce $Z$?
4. Was rule A pre-registered anywhere, as the ledger's wording suggests? If not, please remove that wording.
5. What were XinSheYang01's actual bounds in the runner, and was the returned best solution ever re-evaluated?
6. Why were $N=1000$ and $N=5000$ chosen, and what practical setting does 10×5000 represent?
