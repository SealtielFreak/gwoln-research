# Writing brief: GWOLN manuscript rewrite (English, from scratch)

Every writer and advisor reads this file first. It overrides older drafts.

## Goal

Write a new manuscript on GWO_LN (GWOLN) in English for IEEE TEVC or ACM TELO. Write it from scratch. Don't copy or paraphrase `manuscript/gwoln_vs_gwo_es.md`. Read the old draft only for facts, and verify every fact against the sources below.

## Sources of truth (in priority order)

1. **Numbers:** `docs/manuscript/ledger/claims_ledger.json` (with `ledger_summary.md`).
   - Every number in prose or a table must come from the ledger, and should cite its id where practical, e.g. `<!-- L:R5000x10-D30-holm -->`.
   - If you need a number that isn't in the ledger, don't compute it yourself. Write `[[NEEDS-LEDGER: what]]`.
2. **Algorithm:** `~/Development/Magistral26/factory56/src/suitelab/algorithms/gwoln.py` (the code wins over docstrings and old drafts).
   - The schedule is t = (e/E)^{ln(max(e,2))} and a = 2(1 − t).
   - Use A = a(2r₁ − 1) and C = a·r₂.
   - Selection is greedy per agent.
3. **Domain rules and facts:** the skill `.agents/skills/metaheuristics-cec/` (SKILL.md plus the references its routing points you to). Follow its 9 project rules.
4. **Citations:** only entries in `REFERENCES.md`. Cite as (Author, Year).
   - If a claim needs a reference that isn't there, write `[[NEEDS-REF: topic]]`. Don't invent citations.
   - The GWO critiques in §10 (Camacho-Villalón et al. 2020, 2022) must be addressed honestly, not ignored.
5. **Collaborator review:** `docs/AUDIO_REVIEW_NOTES.md` sets binding constraints:
   - analyse one dimension at a time;
   - give the shifted function priority;
   - use only standard metrics and plots;
   - no classification-style tables.

## Decisions from advisor reviews (binding, added 2026-12-04)

- **Algorithm name:** use `GWO_LN` everywhere. Introduce it once as "GWO_LN (GWOLN)".
- **Baseline:** the runner's GWO baseline uses per-agent greedy replacement, with linear $a$ and $C=2r_2$ (verified on source and binary). So:
  - Call it "GWO (with greedy replacement)", never "canonical" or "original" GWO.
  - Relative to Mirjalili's GWO, GWO_LN makes three changes, but the experiment isolates only two: the schedule of $a$ and $C=a\,r_2$.
  - Never present greedy selection as a tested GWO_LN contribution.
- **Origin bias mechanism:** the step term $|C\odot X_L - X|$ depends on the leader's coordinates relative to the origin. Averaging the leaders is translation-equivariant and is not the cause.
  - With $C=a\,r_2$ and $a	o 0$, the term tends to $|X|$, so late steps scale with distance to the origin.
  - Cite Niu et al. (2019) only for the observed degradation under shifted optima, not for this mechanism.
- **Quartic** has additive, non-vanishing noise. Its stored "error" is the luckiest noisy draw, which is optimistically biased. Report Quartic separately and don't count it as evidence.
  - XinSheYang01's noise is multiplicative and vanishes at $x^*$.
- **Budget relative to CEC:** at D = 10, 30, 50, 80, 120, 300, 500 the budget is 1/2, 1/6, 1/10, 1/16, 1/24, 1/60 and 1/100 of 10,000·D. The ratios for D ≥ 120 extrapolate that rule beyond the official dimensions.
- **Reference regime:** 5000×10 was chosen after the runs were inspected. Report all six regimes with the same analysis.
- **Don't mention:** internal draft reviews, or the absence of classification metrics.

## What the data are, and what they are not

- **The data:** 6 regimes (E×N = 5000×10, 1000×50, 500×100, 100×500, 50×1000, 10×5000), each about 50,000 NFE. Each covers 14 Opfunu functions × 7 dimensions (10, 30, 50, 80, 120, 300, 500) with 30 runs. Only aggregates are stored; the per-run data aren't.
- **The functions:** 11 of the 14 have their optimum at the origin. Rosenbrock and DixonPrice are off-centre but not shifted, and ShiftedAckley is the only shifted function. A win on an origin-centred function is weak evidence (rule 2).
- **Not run:** CEC 2017/2022, ENOPPY, the SOTA comparators (L-SHADE, jSO, NL-SHADE-RSP, CMA-ES), and mGWO, IGWO and I-GWO. Present them only as the protocol for future work, never with numbers.
- **The honest headline:** under fixed 50k-NFE budgets, GWO_LN is not uniformly better than GWO. The effect depends on the regime and the dimension. Write the paper that this evidence supports: a characterisation of the schedule's dynamics and limits, not a claim of superiority.

## Teams and sections

| Team | Sections (file in `docs/manuscript/sections/`) | Writer (Sonnet) | Advisor (Opus) |
|---|---|---|---|
| A | `01_introduction.md`, `03_gwo_and_gwoln.md` (canonical GWO + proposed algorithm, schedule analysis, pseudocode, complexity) | narrative-architect-writer + technical-academic-writer roles | math-kinematic-advisor |
| B | `02_related_work.md` (SOTA, critiques, metrics literature), `04_experimental_design.md` (problems, regimes, NFE, metrics and statistical protocol, threats to validity) | technical-academic-writer role | benchmark-bias-advisor |
| C | `05_results.md`, `06_discussion.md`, `07_conclusions.md`, `00_abstract.md` (written last, from the other sections) | technical-academic-writer + narrative-architect-writer roles | statistical-forensics-advisor |

Role prompts are in `.agents/agents/<role>/agent.md`. The structure follows `templates/paper_empirical_gwo_template.md`. Skip its §6 (engineering problems: there's no data), and keep its ablation section only as future work.

## Writing skills: how to use them

- **While drafting, writers use:**
  - `sepia-write` (route: technical articles), for structure and voice;
  - `academic-humanizer`, which keeps numbers and citations intact and keeps claims no stronger than the evidence.
- **Not used while drafting:** `humanizer` and `sepia-review`. They run later in a separate QA pass, because stacking every de-AI pass at once over-edits and drops facts.
- **Register:** neutral, precise and evidence-bound academic prose, written as "we".
- **Avoid:**
  - metaphor-driven explanation ("the pack hunts"); explain the operators instead;
  - inflated verbs ("outperforms", "superior", "remarkable") unless the ledger supports them for that dimension and regime;
  - triads, em-dash chains, one-line closers, and bold-lead bullet lists in the prose.

## Output contract

- **Location:** all documentation, writing and article parts live under `docs/` as Markdown (this manuscript: `docs/manuscript/`). LaTeX and DOCX are generated from the Markdown later, so write plain portable Markdown (no raw HTML beyond the comment blocks, no LaTeX environments outside `$...$`/`$$...$$`). `manuscript/rewrite` is a compatibility symlink only.

- Write your section file(s) directly to `docs/manuscript/sections/` in Markdown.
- Use LaTeX math (`$...$`).
- Tables are Markdown, built from ledger values.
- Figures: reference only existing files in `figures/` that show standard plots (convergence, boxplots, CD diagrams, heatmaps of win/tie/loss), or write `[[NEEDS-FIG: description]]`.
- At the end of each file, add an HTML comment block listing every `[[NEEDS-…]]` and any assumption you made.
- Don't edit files outside your assigned sections.
- Don't use or mention the Clypto or Mealpy libraries.
- Don't write to Neo4j or any memory server.
