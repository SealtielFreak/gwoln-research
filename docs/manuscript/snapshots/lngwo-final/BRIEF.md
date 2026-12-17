# Writing brief: GWOLN manuscript, version 2 (rewrite on the cmenlab sweep)

Every agent reads this first. It overrides older drafts and the previous brief
(`snapshots/pre-v2/BRIEF.md`, kept for its binding decisions, copied below where they still apply).

## Goal
Content and required evidence: follow `.agents/skills/algorithm-proposal-article` (SKILL.md and
`references/blueprint.md`). Format: `.agents/skills/metaheuristic-paper-style`.
Rewrite the GWO_LN article in English for IEEE TEVC or ACM TELO, now with engineering problems, shifted functions,
CEC2014 and complete per-test tables. The headline is whatever the new data support, checked at gate 1; do not
carry over the old headline.

## Framing decision (user, 2026-12-10, after Gate 2) — overrides the Goal above where they differ
The paper is an **evaluation (benchmarking) study**, not an algorithm proposal. Gate 2 found that at the pre-declared
profile 5000×10 GWO_LN is significantly worse than GWO in 49 cells and better in 2, and the study has no SOTA
comparator and no ablation; as a proposal it would be rejected on significance.
- **Question:** how the split of a fixed budget (epochs × population) and the location of the optimum change the
  conclusions one draws about a GWO variant. GWO_LN (the variant under evaluation), GWO (with greedy replacement) and
  ILSMGWO are the case study.
- **Contributions:**
  1. the ten-profile sweep at a fixed 50,000 NFE;
  2. the matched centred-vs-shifted comparison, which shows the few-epoch gains largely vanish when the optimum is shifted;
  3. exact tests with Holm per suite × D × profile × pair, with no pooling over D;
  4. ceiling-tie accounting;
  5. the solvable / never-feasible engineering split;
  6. complete per-test tables.
- **Honesty about history (no HARKing):**
  - GWO_LN was designed to improve GWO, from the user's motivation: C should be a control variable tied to the schedule.
  - H1–H5 were declared before these data. Keep them and their verdicts word for word. Change only the surrounding framing.
  - Say plainly that the study set out to test a variant and reports where it does and does not help. Do not write
    it as if it had been planned as a benchmark from the start.
- **Introduction order** (user rule, still applies): the original algorithm → its documented deficiencies → the variant
  under evaluation, as equations → the evaluation questions and contributions, and what is not claimed → organization.
- **Not claimed / limitations, stated in 01 and 06:**
  - no SOTA comparator (L-SHADE, NL-SHADE-RSP, CMA-ES);
  - no factorial ablation of timing vs C = a·r₂;
  - 15 runs;
  - a single GWO-family comparator, ILSMGWO;
  - the opfunu f* is unverified for some functions.
- **Wording:**
  - No "we propose", "proposed method", "improves", "novel" or "outperforms" about GWO_LN.
  - Use "the variant under evaluation" or "GWO_LN".
- **Venue:** an evaluation/benchmarking venue (e.g. ACM TELO, Swarm and Evolutionary Computation). Not TEVC as a proposal.
- **Unchanged:** every number, table and verdict that passed Gate 2. The pre-reframe text is in `snapshots/pre-reframe/`.

**v3 runs (2026-12-10):** pre-registered in `docs/experiments/prereg_v3.md` + amendments 1–2. mGWO removed by the user (amendment 2, unverifiable schedule formula); Part B has I-GWO only.

## Sources of truth (priority order)
1. **Numbers:** the cmenlab sweep, analysed by `docs/analysis/2026-12-cmenlab-sweep/analyze.py`
   (`metrics.csv`, `tests.csv`, `results.md`) and the ledger built from them (`ledger/claims_ledger_v2.json`, when it
   exists). Until the data arrive, every result is `[[NEEDS-DATA: ...]]`. Earlier verdicts
   (`docs/analysis/2026-12-07-sweep/verdict.md`) and the old manuscript are claims to check, not sources.
2. **Algorithms as run:** `/home/deal/Development/LTSIM/cmenpylab/examples/gwo_budget_sweep.py` (LNGWO, ILSMGWO) and
   `src/cmenlab/collections/gwo.py` (GWO). Read-only. The code wins over docstrings and old drafts.
   - GWO_LN: $a = 2(1 - (t/T)^{\ln(\max(t,2))})$, $A = a(2r_1-1)$, $C = a\,r_2$, mean of the three leader pulls,
     clip to bounds, per-agent greedy replacement. (The `max(t,2)` fix is being applied by cmenlab-development; confirm
     in the delivered commit.)
   - GWO baseline: linear $a$ from 2 to 0, $C = 2r_2$, per-agent greedy replacement. Call it "GWO (with greedy
     replacement)", never "canonical" or "original".
   - ILSMGWO: $a = 2(1-(t/T)^{\ln(t+1)})$, $Y_j = X_j - A\,C\,|X_j - x|$ with $A = 2f_A a(2r-1)$, $C = 4f_C r$,
     one shared L-SHADE-style memory ($H=6$ slots) from which both $f_A$ and $f_C$ are drawn and which both update;
     greedy.
   - Schedule horizon (user decision, 2026-12-10): the initial population costs one epoch, so updates run for
     $t = 1, \dots, T$ with $T = E - 1$ ($E$ = epochs), in all three schedules; $a = 0$ at the last update.
     `figures/fig_schedule` is regenerated this way by `figures/make_figures_v2.py`.
3. **Domain rules:** `.agents/skills/metaheuristics-cec/` (its project rules).
4. **Citations:** only `REFERENCES.md`, cited (Author, Year). Otherwise `[[NEEDS-REF: topic]]`. The GWO critiques
   (Camacho Villalón et al. 2020, 2022) are addressed honestly.
5. **Collaborator constraints:** `docs/AUDIO_REVIEW_NOTES.md` (one dimension at a time, shifted first, standard metrics
   and plots, no classification-style tables).

## What the data are, and what they are not
- **Design (fixed):** LNGWO (GWO_LN), ILSMGWO, GWO. 50,000 exact NFE, 15 trials, the same seeds for the three
  algorithms. Ten budget profiles (epochs × population): 10×5000, 25×2000, 50×1000, 100×500, 200×250, 250×200,
  500×100, 1000×50, 2000×25, 5000×10. The initial population counts towards the budget.
- **Suites:**
  - math: opfunu functions, D = 10, 20, 30, 50, 80, 120 (about 219 function-D cells), grouped by optimum location
    (origin, off-origin, unverified f*, noisy) from `docs/analysis/2026-12-07-sweep/optima.csv`;
  - shifted: 11 opfunu functions (Ackley01, Sphere, Rastrigin, Rosenbrock, Alpine01, ChungReynolds, Csendes,
    DixonPrice, Griewank, Salomon, Zacharov), same dimensions, $f^*=0$. Shift (user decision, 2026-12-10): a seeded random shift per coordinate,
    $o_d \sim U(0.8\,lb_d, 0.8\,ub_d)$ with $x^*+o$ inside the bounds, the same vector for the three algorithms and
    saved by the benchmark owner to a CSV (cite the file when delivered).
    Bounds are not moved, so origin, domain centre and initial-population mean coincide: shifted results separate
    origin dependence from translation only partly (threat in §4);
  - CEC2014: 30 functions, D = 10, 20, 30, 50, 100, $f^* = 100k$;
  - engineering: 20 distinct enoppy (RWCO 2020) problems (RobotGripperProblem is a line-for-line copy of
    StepConePulleyProblem in enoppy and is excluded as a duplicate); PDP, PFSP and TRP are excluded because no feasible point exists.
    No run found a feasible point on PDP, PFSP and TRP (say this, not that none exists). The search minimises enoppy's
    objective plus a static penalty; feasibility first is an analysis rule, not a selection rule: a feasible run beats
    an infeasible one, infeasible runs compare by violation.
- **Not run:** CEC2017/2022, the SOTA comparators (L-SHADE, jSO, NL-SHADE-RSP, CMA-ES), mGWO, IGWO, I-GWO, a factorial
  ablation. Present them only as future work, with no numbers.
- **Superseded:** the November workbooks (old ledger) and the 2026-12-07 prnolab sweep (defective LNGWO first
  generation and unequal integer rounding in engineering). Neither is used for results.

## Decisions already taken
- Name: `GWO_LN` everywhere; introduce once as "GWO_LN (GWOLN)". In tables, LN / ILS / GWO.
- Origin-bias mechanism: the step $|C\odot X_L - X|$ depends on the leader's coordinates relative to the origin; with
  $C = a r_2$ and $a\to 0$ it tends to $|X|$. Averaging the leaders is translation-equivariant and is not the cause.
  Cite Niu et al. (2019) only for the observed degradation under shifted optima.
- Quartic has additive non-vanishing noise: report it separately, not as evidence.
- All ten profiles are reported with the same analysis; no profile is chosen after looking at results.
- Introduction: the five moves of `algorithm-proposal-article`. Mirjalili's random $C$ is a deliberate design choice;
  present GWO_LN as revisiting it, not as fixing a defect.
- Do not mention internal reviews, the superseded datasets' defects as if they were the paper's topic, Clypto or
  Mealpy.
- **Gate 1 (2026-12-10):**
  - ILSMGWO is a pre-declared comparator: a translation-equivariant GWO-family reference, reported in full. It is not a
    second proposal (it changes move, schedule, scaling and memory at once). If it beats GWO_LN, say so.
  - GWO_LN's changes do not target origin bias (with $C = a r_2$ the step tends to $|X|$). The origin row of the
    deficiency map is "do GWO_LN's gains hold on shifted problems?", tested by GWO_LN vs GWO, centred vs shifted.
  - Deficiencies the introduction may cite now: Mirjalili et al. (2014) linear $a$ and random $C$ as deliberate choices;
    Niu et al. (2019) degradation under shifted optima (only that); Kůdela (2022) centre bias in benchmarking; Kononova
    et al. (2015) structural bias; Camacho Villalón et al. (2020, 2022) novelty critique; Mittal et al. (2016), Long et
    al. (2018) earlier nonlinear schedules as prior revisits; Faris et al. (2018), Makhadmeh et al. (2024) variants.
    Hypotheses until data exist: that GWO_LN's timing helps, that $C = a r_2$ improves late exploitation, that its gains
    are origin artefacts.
  - Protocol: confirmatory profile 5000×10 (declared before the run, per the audio notes); the other nine profiles are
    reported with the same tables as exploratory. Per dimension also Friedman with Iman–Davenport, and Vargha–Delaney
    $A_{12}$. Wilcoxon with zero differences: pairs with all differences zero are ties ($p=1$); otherwise zeros are
    dropped (scipy default). Paired tests are valid because seeds and initial populations are shared. With 15 trials the
    smallest exact p is $2^{-14}$, so Holm can reject; power is still a threat.
  - §4 threats: 50k NFE vs CEC's $10^4 D$ (no comparison with published CEC2014 numbers); no rotation invariance;
    10×5000 at D=120 is near random search; the math "off-origin" group is unshifted; Quartic is noisy; one fixed shift
    per function; bounds not moved.

## Result tables
- Source: `docs/analysis/2026-12-cmenlab-sweep/metrics.csv` and `tests.csv`; metrics: best, median, mean, std of the
  error, success rate (math, shifted, CEC), feasibility rate and mean violation (engineering).
- Bold rule: significantly better than both other algorithms (two-sided paired Wilcoxon, Holm within suite × D ×
  profile × pair, α = 0.05); engineering also needs the highest feasibility rate, above zero.
- Generated by a project script using `.agents/skills/research-article-team/scripts/results_tables.py` (same format as
  `docs/analysis/2026-12-07-sweep/make_tables.py`, approved by the user). Generated files are never edited by hand.

## Output
- Folder: `docs/manuscript/sections/`, one Markdown file per section, `NN_name.md`, per the blueprint table.
- Math as `$...$`; Markdown tables from the sources; ledger ids or source files in `<!-- L:... -->` comments.
- Figures: only files in `docs/manuscript/figures/`, otherwise `[[NEEDS-FIG: ...]]`. Available now:
  `fig_landscape` (Ackley01, Griewank, ShiftedAckley; surfaces and contours, origin and optimum marked) and
  `fig_schedule`. Every other old figure comes from superseded data: do not use it.
- End each file with an HTML comment listing its open markers and assumptions.
- Writers use `sepia-write` and `academic-humanizer` while drafting; `humanizer` and `sepia-review` run later in QA.

## Ownership
| Manager | Files | Role files |
|---|---|---|
| A | `01_introduction.md`, `03_gwo_and_gwoln.md` | narrative-architect-writer, technical-academic-writer |
| B | `02_related_work.md`, `04_experimental_design.md` | technical-academic-writer |
| C (after data) | `05_results.md`, `06_discussion.md`, `07_conclusions.md`, then `00_abstract.md` | technical-academic-writer, narrative-architect-writer |
| Script | `08_appendix_results.md` | none: generated |

Role files: `.agents/agents/<role>/agent.md`.

## Do not
- Use or mention Clypto or Mealpy.
- Invent numbers or citations, commit, write to memory servers, or send anything to outside services.
- Edit files outside your assignment, factory56 or cmenlab.
