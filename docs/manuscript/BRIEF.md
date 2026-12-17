> **Rename (2026-12-16).** The algorithm is now called **LCGWO** (*Log-Cauchy GWO*); ablation variants `ILSM-*` are shown as `LC-*`. Code, data, file names and ledger ids keep `ILSMGWO`/`ILSM-*`. Prose was renamed with `docs/manuscript-canelita/tools/rename_lcgwo.py`; decision record: `docs/manuscript-canelita/decisions/renombre_lcgwo.md`.

# Writing brief: LCGWO manuscript, version 3 (2026-12-15)

Every agent reads this first. It replaces the v2 brief, which was about GWO_LN and is kept, with the whole LNGWO
manuscript, in `snapshots/lngwo-final/`. Nothing in that snapshot is a source for this version.

## Decision (user, 2026-12-15)
The article now proposes **LCGWO** (Invariant Log-nonlinear Shared-Memory Grey Wolf Optimizer), the authors'
own, unpublished algorithm, and compares it against **GWO (with greedy replacement)**. A separate section gives an
ablation of LCGWO's components, with traces of its memory.
- **LNGWO / GWO_LN disappears from the article.** It is not a comparator and appears in no table or figure. The one
  allowed mention is a single sentence in §4 (scope): an earlier variant by the authors, with the same schedule but
  a non-invariant move and $C = a r_2$, was evaluated in the same runs and not carried forward. That sentence keeps
  the earlier pre-registration from being dropped silently. Give no numbers for it.
- **LSMGWO**, LCGWO's predecessor, is also the authors' unpublished work. Do not cite it as if it were published.
  It may be described once as "a non-invariant predecessor" if that is needed.

## Goal and format
- Content and required evidence: `.agents/skills/algorithm-proposal-article` (SKILL.md, `references/blueprint.md`).
- Format: `.agents/skills/metaheuristic-paper-style`.
- Language: English. A Spanish translation comes later.
- Venue: a swarm/evolutionary computation journal (e.g. Swarm and Evolutionary Computation, ACM TELO).
- Wording: "we propose LCGWO" is allowed now. Never write "novel", "superior" or "outperforms" without the
  condition it holds under (suite, dimension, profile).

## Honesty about history (no HARKing)
- LCGWO became the focus **after** the 2026-12-13 run (v4) showed it the strongest of the three algorithms run.
  No hypothesis about LCGWO and no confirmatory profile were pre-registered for these data.
- So every analysis is **exploratory**:
  - Pose research questions (RQ1–RQ4 below), not pre-declared hypotheses.
  - Do not call any profile "primary" or "confirmatory".
  - All ten profiles are reported alike.
- Say this plainly in §4 (protocol) and in §7 (threats).

## Research questions
- **RQ1:** Against GWO at an equal budget of 50,000 NFE, where does LCGWO win, tie and lose, per suite,
  dimension and budget profile? Shifted functions come first.
- **RQ2:** Does the result depend on where the optimum lies? Compare shifted, unshifted off-origin and unshifted
  origin-centred functions.
- **RQ3 (ablation):** What does each component contribute? Each contrast below is first arm vs second arm.
  - **schedule_only** (ledger id only; in prose always say "the invariant move plus the log schedule", never "the schedule alone"): LC-noMem vs GWO. It changes both the distance term and the schedule, with $f = 0.5$ fixed and no memory.
  - **memory_total:** LC-full vs LC-noMem. The whole memory block (Cauchy sampling plus adaptation) against fixed $f = 0.5$.
  - **adaptation:** LC-full vs LC-noUpd. Memory updates against Cauchy sampling around a fixed 0.5.
  - **cauchy:** LC-noUpd vs LC-noMem. Cauchy sampling around 0.5, without adaptation, against fixed 0.5.
  - **schedule_mem / schedule_nomem:** log vs linear schedule, with and without memory.
  - **invariant:** LC-lin-noMem vs GWO. The cleanest contrast in the study.
    - Shared: initialisation, linear schedule, the distributions of $A$ and $C$, clipping, greedy replacement and the
      random-number stream (no randc draws).
    - The only difference is the distance term: $A\,C\,|X_j - x|$ against GWO's $A\,|C X_j - x|$. $C$ moves from the
      leader onto the distance.
    - Describe it exactly that way. Do not call it "the invariant move alone" without saying what it holds fixed.
- **RQ4 (dynamics):** How do the memory value $M_f$, the sampled $f_A$ and $f_C$, and the success rate evolve over
  the run and across budget profiles?

## Sources of truth (in priority order)
1. **Numbers:** only the ledger `ledger/claims_ledger_v3.json` (index in `ledger/ledger_v3_summary.md`), built from:
   - `docs/analysis/2026-12-15-ilsmgwo/tests.csv` and `results.md`: every paired test, main contrast and ablation;
     rules in the `analyze.py` docstring;
   - `docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv`: memory traces;
   - raw data (read-only): `cmenpylab/examples_output/gwo_budget_sweep_v4` (cmenlab commit `2145c99`) and
     `gwo_budget_sweep_v5_ilsm` (commit `d69111f`).

   Cite every number as `<!-- L:<id> -->`. A number that is not in the ledger is `[[NEEDS-DATA: …]]`. Never compute
   numbers by hand in prose.
2. **Algorithms as run** (the code wins over docstrings): `cmenpylab/examples/gwo_budget_sweep.py` (LCGWO, GWO),
   `examples/gwo_v5_ablation.py` (the variants).
   - **Design parameters come from `examples/gwo_v4.py` and `versions.json`**: 30 runs, seeds 1000–1029, shift
     seed 2027.
   - `gwo_budget_sweep.py` still carries the old defaults (N_TRIALS=15, SEED_BASE=42, SHIFT_SEED=2014). Do not use
     them.
   - **LCGWO**, per epoch $t = 1..T$ with $T = E - 1$:
     - $a = 2\,(1 - (t/T)^{\ln(t+1)})$;
     - the three best wolves are the leaders $X_1, X_2, X_3$;
     - for wolf $i$, one random slot $k_i$ is chosen. $f_{A,i}$ and $f_{C,i}$ are two independent randc draws, both
       with location $M_f[k_i]$ (the same slot). randc is a Cauchy with scale 0.1, redrawn while negative, capped at 1;
     - for each leader $j$ and each dimension $d$: $A = 2 f_A a (2r_1 - 1)$, $C = 4 f_C r_2$,
       $Y_j = X_j - A\,C\,|X_j - x_i|$;
     - $x_i' = \text{mean}(Y_1, Y_2, Y_3)$, clipped to the bounds;
     - greedy parent/child replacement, strict: the child replaces the parent only if $f(\text{child}) < f(\text{parent})$;
     - memory update:
       - $S$ is the set of wolves whose child improved.
       - Weights are $w_i = |\Delta f_i| / \sum_S|\Delta f|$; equal weights are used if the sum is not finite.
       - $f_A$ and $f_C$ of $S$ are pooled, each with weight $w_i/2$.
       - The memory slot is set to the weighted Lehmer mean $\sum w f^2 / \sum w f$, only if the denominator is
         $> 0$. The write pointer then advances, $k \leftarrow (k+1) \bmod H$.
       - $H = 6$ slots, initialised at 0.5.
     - With $f_A = f_C = 0.5$, $A$ and $C$ have GWO's distributions, **but the move is still not GWO's**: its
       distance term differs.
     - The exponent uses absolute $t$, so the curve's shape depends on $T$.
       - At 10×5000, $a(1) = 1.56$.
       - "Holds $a \approx 2$ for most of the run" is true only for long horizons. Use `fig_schedule`.
     - **Translation invariance, stated with its preconditions.** $f(x)$ and $f(x - o)$ give the same trajectory for
       the same seed if all of these hold:
       - the bounds are shifted too;
       - the initialisation is uniform on the shifted box;
       - clipping is to the shifted box;
       - $A$, $C$ and randc are independent of position (they are);
       - arithmetic is exact (floating point need not reproduce the trajectory bit for bit).

       The move is also invariant to positive per-coordinate scaling, but not to rotation. The shifted suite does
       **not** move the bounds, so it tests sensitivity to where the optimum lies, not invariance. Invariance is
       shown analytically only (§3).
   - **GWO (with greedy replacement)**: $a = 2 - 2t/T$, $A = a(2r_1 - 1)$, $C = 2r_2$, $D = |C X_j - x|$, mean of
     the three pulls, clipped, greedy. Call it "GWO (with greedy replacement)", never "canonical" or "original".
   - **Ablation variants** (same code path, one change each):

     | Variant | $f_A, f_C$ | Memory update | Schedule |
     |---|---|---|---|
     | LC-full | randc($M_f$) | yes | log |
     | LC-noUpd | randc(0.5) | never | log |
     | LC-noMem | 0.5 fixed | — | log |
     | LC-lin | randc($M_f$) | yes | linear $2 - 2t/T$ |
     | LC-lin-noMem | 0.5 fixed | — | linear |
3. **Domain rules:** `.agents/skills/metaheuristics-cec/`.
4. **Citations:** only `REFERENCES.md`, cited as (Author, Year); anything else is `[[NEEDS-REF: topic]]`.
   - The memory comes from SHADE and L-SHADE: Tanabe & Fukunaga 2013, 2014. Both are in REFERENCES.
   - The truncated-Cauchy sampling comes from JADE: `[[NEEDS-REF: JADE, Zhang & Sanderson 2009]]`.
   - Feasibility-first rules: `[[NEEDS-REF: Deb 2000 constraint handling]]`.
   - The GWO critiques (Camacho Villalón et al. 2020, 2022, 2026) must be engaged directly, because a new GWO variant
     is exactly what they criticise. Describe LCGWO by its operators (a weighted mean of leader pulls, a
     success-history parameter memory, a schedule), not by the wolf metaphor.
   - Origin bias and centre bias: Niu et al. 2019 (GWO degrades under shifted optima), Kůdela 2022, Kononova et al. 2015.
   - Do not invent a rationale for the exponent $\ln(t+1)$. Describe what the schedule does: for long horizons it holds $a \approx 2$ for most of the run, then drops late; its shape depends on $T$, with `fig_schedule`.
5. **Collaborator constraints:** `docs/AUDIO_REVIEW_NOTES.md`:
   - one dimension at a time, never pooled over D;
   - shifted functions first;
   - standard metrics and plots;
   - no classification-style tables.

## Design (fixed; describe it, don't change it)
- **Budget:** 50,000 exact NFE; the initial population counts.
- **Runs:** 30 per arm, seeds 1000–1029, the same seeds and initial populations for every arm, so tests are paired.
- **Profiles:** ten (epochs × population): 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200, 500×100, 1000×50,
  2000×25, 5000×10.
- **Suites:**
  - **shifted:** 11 opfunu functions × D = 10, 20, 30, 50, 80, 120. Each coordinate gets a seeded random shift
    (shift seed 2027).
    - $o_d \sim U(0.8\,lb_d, 0.8\,ub_d)$ is added to the base optimum.
    - Any coordinate with $x^*_d + o_d$ outside the bounds is redrawn until it lies inside.
    - The generator depends only on (seed, D, function index), so every algorithm sees the same $o$.
    - The vectors are in `shift_vectors.csv`.
    - The bounds are not moved; $f^* = 0$.
  - **CEC2014:** 30 functions × D = 10, 20, 30, 50, 100, $f^* = 100k$.
  - **math:** opfunu, D = 10–120, 207 function-D cells (Quartic and XinSheYang01 excluded; LennardJones is absent at
    80D and 120D). Grouped by where the optimum lies: origin, off-origin, unverified $f^*$ (`optima.csv`).
  - **engineering:** enoppy RWCO 2020, 21 problems, excluding PDP, PFSP and TRP (no run found a feasible point
    on them; say exactly that, not that no feasible point exists).
    - RobotGripperProblem is a line-for-line copy of StepConePulleyProblem (SCPP) in enoppy (identical outcomes).
      It is **excluded from all tests and counts**, leaving 20 distinct problems and 200 tests per contrast.
      Appendix A lists it, marked as a duplicate.
    - Feasibility first is an analysis rule, not a selection rule.
    - The search minimises enoppy's `default_penalty` objective, $f + 10^8\sum_k \max(0, c_k)$, with $c_k = g_k$ or
      $|h_k| - 10^{-4}$; cmenlab adds nothing (resolved from the code, §4.1.4). The analysis counts a run as feasible
      at violation $\le 10^{-6}$, with equality tolerance $10^{-6}$; this mismatch is a §4.7 threat.
- **Statistics:**
  - Two-sided Wilcoxon signed-rank, paired by seed.
  - Holm within (contrast, suite, D, profile), α = 0.05.
  - Vargha–Delaney $A_{12}$.
  - Every test uses only its two arms. Engineering ranks the 60 runs feasibility first (Deb) and tests the paired ranks.
  - Each ablation contrast is its own Holm family; there is no correction across contrasts. State this as a limitation.
  - $A_{12}$ is unpaired, next to a paired test: say so. A mean of $A_{12}$ is descriptive only.
  - Ties: report ties where both arms reach $f^*$ in every run ("ceiling" ids) separately from inconclusive ties.
  - `full_check` is a reproducibility check, not a contrast: LC-full (v5) equals LCGWO (v4) in every cell.
  - A W/T/L sum over D is a summary, not a test.

## Headline (what the data say; ledger ids carry the exact counts; per-profile sums are `wtl-sum:<contrast>:<suite>:<profile>`)
- **RQ1:**
  - **Shifted and CEC2014:** LCGWO wins more than it loses in most D × profile cells.
    - It loses at high D with few epochs: shifted 50–120D at 10×5000; CEC 100D at 10×5000 and 25×2000.
    - Use the per-D tables.
  - **Unshifted math:** mixed to worse.
  - **Engineering:** level only as a sum over profiles.
    - LCGWO wins at short-epoch profiles (10×5000: 9/7/4) and loses at long ones (5000×10: 3/5/12).
    - Always give the profile.
- **RQ2:**
  - On unshifted math the losses sit in the origin-centred group; LCGWO wins on off-origin and unverified functions.
  - Exact-hit rates support this (`hit:` ids): origin GWO 51.5 % vs LCGWO 34.4 %; off-origin 3.8 % vs 28.1 %.
  - Explanation, as a hypothesis:
    - GWO's step $|C X_j - x|$ keeps a residual $|(C-1)X_j|$ when the wolves coincide with the leaders, and that
      residual vanishes only at the origin. This favours origin-centred optima (cf. Niu et al. 2019).
    - LCGWO's step is exactly zero there.
  - But the invariant contrast also loses on off-origin functions. So LCGWO's off-origin wins come from the
    schedule and the memory, not from removing the residual alone. Say so.
- **RQ3:** the components are complementary across budget profiles. This is the central finding of the ablation.
  - **schedule_only (LC-noMem vs GWO)** carries most of the gain over GWO at short and mid profiles: shifted
    from 25×2000 to 1000×50 it is about 46–63 wins against ≤5 losses.
    - It collapses at long-epoch profiles: shifted 0/0/66 and CEC 3/17/130 at 5000×10.
    - On unshifted math it loses overall (500/757/813), and at 10×5000 it is 15/130/62.
  - **memory_total (LC-full vs LC-noMem)** is harmful at short and mid profiles on shifted functions, and
    decisive at long-epoch profiles: shifted 57/9/0 at 5000×10, CEC 111/32/7, math 157/48/2.
    - The full LCGWO is thus a compromise. It gives up part of the mid-profile advantage of the invariant move plus log schedule on shifted and CEC (memory_total on shifted: 1/19/46 at 50×1000, 0/26/40 at 100×500) and keeps
      the long-profile performance that schedule_only loses.
  - **adaptation (full vs noUpd)** is positive overall. Combined with the cauchy contrast, adaptation mostly repairs
    the harm that Cauchy sampling without adaptation does at short and mid profiles. Cauchy without adaptation
    hurts below 2000 epochs on shifted and CEC, and helps at 5000×10 in every suite.
    - Conditions: on math at 10×5000 it helps (54/114/39); on shifted at 2000×25 the gain is modest (33/11/22).
  - **Log vs linear schedule:** log wins on shifted, CEC and math, with few losses, with and without memory. On engineering, with memory, it is level (13/177/10).
  - **invariant (lin-noMem vs GWO):** the distance-term change, under a linear schedule and $f = 0.5$, loses to GWO
    overall.
    - On shifted functions it wins at mid profiles and at lower D, and loses at 5000×10 everywhere and at ≥50D.
    - Hypothesis: the zero step at coincidence stalls small populations late. This fits the success-rate collapse.
- **RQ4:**
  - **$M_f$:**
    - Short-epoch profiles: $M_f$ rises from about 0.51–0.58 to about 0.63–0.70 over the run.
    - Profiles with ≥200 epochs: $M_f$ starts at about 0.57–0.59, dips mid-run and rises again in the last 20 %.
    - Under the linear schedule, $M_f$ rises more steadily, up to about 0.80.
  - **Late-phase success rate:**
    - It collapses under the linear schedule at long-epoch profiles (LC-lin: 0.000 at 5000×10).
    - It also collapses with the log schedule **without** adaptation (LC-noUpd: 0.038 at 5000×10).
    - It holds only with the log schedule **and** the memory (LC-full: 0.174 at 5000×10).
    - Attribute the effect to that combination.
  - **Caveat:** the weighted Lehmer mean is biased upward even with no selection, so part of the rise in $M_f$ may
    be bias, not learning. No no-selection control was run; say so in the discussion.
  - **Runtime:** report the mean seconds per run (`runtime:<algorithm>:<suite>:<profile>` ids, the mean Runtime_s per run from v4 trial_results.csv) as descriptive information.

## Section map (files in `docs/manuscript/sections/`; the build includes only `0*.md`, in order)

| File | Heading | Owner |
|---|---|---|
| 00_abstract.md | `## Abstract` (YAML `title:` first) | C, last |
| 01_introduction.md | `## 1. Introduction`: GWO → its documented deficiencies (origin bias, a fixed linear schedule, fixed random coefficients; cite them, and treat deliberate design choices as choices) → LCGWO as equations, with what each change is meant to fix → contributions and what is not claimed → organization. End the proposal paragraph with the deficiency → RQ → test → table/figure map. | A |
| 02_related_work.md | `## 2. Related Work`: GWO variants and schedules; parameter adaptation (JADE/SHADE/L-SHADE); origin/centre bias and benchmarking critiques; position of this paper | B |
| 03_ilsmgwo.md | `## 3. GWO and ILSMGWO`: notation, GWO, LCGWO (equations, pseudocode, cost per epoch), why the move is translation-invariant (a short derivation), the schedule (`fig_schedule`), the memory, relation to other variants | A |
| 04_experimental_design.md | `## 4. Experimental Design`: problem tables (shifted with the shift rule, CEC2014, math groups, the engineering definition table), `fig_landscape`, algorithms and ablation variants, budgets and profiles, measures, statistics, scope note (the one LNGWO sentence), threats, future work not run | B |
| 05_results.md | `## 5. Results: ILSMGWO vs GWO`: shifted first, then CEC2014, unshifted math by optimum group, engineering (feasibility), convergence, ceiling ties. Per-dimension tables only. Points to Appendix A. | C |
| 06_ablation.md | `## 6. Ablation and Memory Dynamics`: the seven contrasts (schedule_only, memory_total, adaptation, cauchy, schedule_mem, schedule_nomem, invariant; full_check is only a reproducibility check), per suite, D and profile; the memory and success traces (`fig_memory`, `fig_success_phase`) | C |
| 07_discussion.md | `## 7. Discussion`: explanations as hypotheses, confounds (the Lehmer bias; the bounds are not moved in the shifted suite; there are no SOTA comparators), threats, what cannot be concluded | C |
| 08_conclusions.md | `## 8. Conclusions`: findings with their conditions, limits, further work, `### Data and code availability` (`[[NEEDS-DATA: repository URL, DOI, license]]`) | C |
| 09_appendix_results.md | Generated by `make_appendix_v3.py`; never edit it | script |

## Not claimed / limitations (state them in 01 and 07)
- **No SOTA comparators** (L-SHADE, jSO, NL-SHADE-RSP, CMA-ES); the only comparator is GWO. LCGWO borrows
  SHADE's memory, so the obvious question of whether it beats SHADE-family DE is not answered.
- **Budget:** 50,000 NFE, not CEC's $10^4 D$, so results are not comparable with published CEC2014 tables.
- **Shifted suite:** one shift vector per function; the bounds are not moved.
- **No rotation-invariance test.**
- **Exploratory design:** chosen after v4 (see the history section above).
- **Multiplicity across ablation contrasts** is not corrected.
- **No memory-size ($H$) sensitivity test** and no no-selection control for the Lehmer bias.
- **Lehmer bias** in $M_f$.
- **Further work, not run** (no numbers): CEC2017/2022, SOTA comparators, rotation tests, moved bounds, other
  memory sizes $H$.

## Result tables and figures
- **Tables:**
  - Appendix A is generated by `make_appendix_v3.py`.
  - Body tables are small W/T/L tables per D × profile, taken from the ledger.
  - Bold only significant winners.
- **Figures:** only files in `figures/`. Valid figures:
  - `fig_landscape` and `fig_schedule` (regenerated);
  - `fig_convergence_ilsm`, `fig_wtl_heatmap`, `fig_ablation`;
  - `fig_memory`, `fig_success_phase`.

  The old figures `fig_counts`, `fig_outcomes`, `fig_success`, `fig_ackley` and `fig_convergence` come from
  superseded data: never use them. Anything else is `[[NEEDS-FIG: …]]`.
- **Figure placement:** `![caption](figures/<name>.png)` with the caption in the text, as in metaheuristic-paper-style.

## Output rules
- Math as `$...$`; ledger ids as `<!-- L:… -->`.
- End each file with an HTML comment listing its open markers and assumptions.
- Writers use `sepia-write` and `academic-humanizer`; QA runs `humanizer` and `sepia-review` later.

## Do not
- Mention LNGWO or GWO_LN (except the one §4 sentence, with no name needed: "an earlier variant").
- Mention Clypto or Mealpy, internal reviews or sessions, or the superseded datasets.
- Invent numbers or citations; commit; write to memory servers; send anything outside.
- Edit files outside your assignment, factory56 or cmenlab.
