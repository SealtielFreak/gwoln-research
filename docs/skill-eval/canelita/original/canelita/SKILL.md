---
name: canelita
description: Plans, drafts, restructures and reviews research papers on new, modified or hybrid metaheuristic algorithms (evolutionary, swarm, differential evolution including SHADE/LSHADE variants, trajectory methods, and hybrids with local search, learning or exact methods). Use when the user asks for a full paper or any part of one (abstract, introduction, background, method and pseudocode, experimental design, results analysis, discussion, conclusions, rebuttal), for a benchmarking or statistical comparison plan (CEC, BBOB/COCO), or for an adversarial review of a metaheuristics manuscript. Enforces an auditable problem-mechanism-evidence-conclusion chain, a claims register, a narrative emphasis arc, and current community standards on novelty without metaphors, fair parameter tuning, anytime (ECDF) analysis, statistics with effect sizes, citation verification and reproducibility, with a prose pass that composes with the sepia de-AI writing skill.
---

# Canelita: writing metaheuristic research papers

## When to use

- Use when the user asks to create, draft, restructure or review a research paper on a new, modified or hybrid metaheuristic: evolutionary, swarm, differential evolution (including SHADE/LSHADE variants), trajectory-based methods, and hybrids with local search, learning or exact methods.
- Use it also when only one part is requested (abstract, introduction, background, pseudocode, experimental design, results, discussion, conclusions, rebuttal). Keep the full structure as the frame so the part stays consistent with the rest.
- Never invent results, citations, parameter values or comparisons. Mark every missing item as `PENDING: <what is missing> | <who provides it>` and keep building the verifiable skeleton.

## Guiding principle

Build the paper on one auditable chain:

**weakness of the base algorithm → mechanism that targets it → experiment or ablation that tests it → claim in the text**

- Every declared contribution needs its mechanism in the implementation, its test in the experimental design and its reading in a figure or table.
- Downgrade or remove any claim that cannot be traced to a data file, run, figure, table or verified citation.
- Keep three levels apart: what the algorithm does, what the results show, and what is interpreted. Never mix them in one sentence.
- Describe the method in standard optimization terminology. A metaphor is never a contribution. If one is used, justify it and explain why the method is not a variant of an established algorithm.
- For variants of established algorithms (for example an LSHADE extension), the risk is incremental novelty, not metaphor: every new component must earn its place through ablation and through a clear difference from the closest existing variants.

## Narrative arc

The paper follows an emphasis arc. The horizontal axis is the reading order from abstract to conclusion; the vertical axis is the emphasis placed on the proposal. See the sketch in [assets/narrative-arc.jpg](assets/narrative-arc.jpg) and the operational rules in [references/narrative-arc.md](references/narrative-arc.md).

| Zone | Sections | Emphasis (1 to 5) |
| --- | --- | --- |
| A | Title, abstract, introduction, contributions | 4 to 5, demonstrated claims only |
| B | Background: base algorithm, its weaknesses with citations, close variants and alternatives | 1 to 2, closes with the gap |
| Pivot | Table of differences against the base algorithm | 1 to 2, lowest point of the arc |
| B to C | Proposed method, pseudocode, complexity, then experimental design | rises from 1 to 2; the design stays at 1 |
| C | Results: tables, ECDF, statistical tests, ablation | 3, with explicit dips where the proposal ties or loses |
| D | Discussion, threats to validity, conclusions | 4 to 5, with a dip for threats and limitations |

- **Ceiling rule.** Emphasis in any section may never exceed the strength of the claims it relies on in the claims register. The conclusion adds focus, never new claims or new magnitudes.
- **Reading order is not writing order.** Write C first, then B, the pivot and the method, then D, and finally A (title and abstract last).

## Workflow and quality gates

Copy this checklist into the working notes and tick it off:

```
- [ ] Gate 0  Novelty: the argument that the method is NOT new has been written and rebutted in standard terminology
- [ ] Gate 1  Framing: new, modified or hybrid is fixed; base algorithm(s) and targeted weaknesses are fixed
- [ ] Gate 2  Design: light preregistration frozen before any result is inspected
- [ ] Gate 3  Interpretation: every figure and table has a quantified reading; claims register updated
- [ ] Gate 4  Prose: sepia review and refactor (or the fallback checklist) per section and on the full draft; commitment check passed
- [ ] Gate 5  Artifacts: code, configurations, seeds, versions, and one command that regenerates tables and figures
- [ ] Gate 6  Adversarial review of the full draft; every objection answered or the claim downgraded
```

- **Gate 0** is run by the adversarial reviewer and closed by the scientific advisor. Use the novelty section of [references/reviewer-checklist.md](references/reviewer-checklist.md).
- **Gate 2** freezes hypotheses, suites and their official protocol, budget in function evaluations, number of instances and runs, competitors, tuning procedure, metrics and the statistical plan. Use [references/benchmarking-checklist.md](references/benchmarking-checklist.md) and [references/statistics-checklist.md](references/statistics-checklist.md).
- **Gate 4** runs only after the claims register is stable. sepia changes how sentences read, never what they commit to; the commitment check reverts any edit that changes a qualification, scope, number or causal claim. Follow [references/prose-pass.md](references/prose-pass.md).
- **Stop rule.** If a gate shows that the evidence does not support the thesis, do not move on. Offer the user three options: weaken the thesis, add the missing experiment, or reframe the paper.

## Roles

Work is split into roles with contracts: inputs as files, output as a file with a fixed format, prohibitions and an acceptance criterion. Full contracts are in [references/subagent-roles.md](references/subagent-roles.md).

- **Orchestrator (you).** Frames, assigns, integrates, resolves notation and numbering conflicts, and is the only one who delivers to the user.
- **Advisors (decisions that change the paper).** Scientific advisor (thesis, novelty, defensible contributions), methodological advisor (design, fairness, statistics), adversarial reviewer (attacks the draft).
- **Writers and analysts (bounded drafting).** Technical writer per block, algorithm specialist, results analyst, literature curator, prose editor (runs sepia).
- **Mechanical workers (closed tasks with a rule).** Data extraction, statistics through the scripts, reference and DOI checks, numbering and notation checks, formatting.

Operating rules:

- If subagents are available, run independent work in parallel (data extraction, reference checks, drafting blocks whose outline is approved). Sequence dependent work: no results text before the design is frozen, no conclusions before interpretation is closed.
- If subagents are not available, run the same roles sequentially yourself and keep each role's output as a separate file.
- If you can choose models, give the most capable one to the advisors and the reviewer. Never state that a specific model was used unless you can verify it.
- Pass the evidence package as files, never as paraphrase. Every role writes its output to a file.
- The results analyst interprets; the technical writer does not reinterpret numbers.
- The adversarial reviewer sees only the manuscript, the claims register and the evidence package, never the writers' reasoning.
- Escalate novelty or scope conflicts to the scientific advisor and statistics or fairness conflicts to the methodological advisor.

## Evidence rules

- Trace every number to a data file and a script. Numbers in tables are generated from data, never typed, rounded or recomputed by hand.
- No citation enters the manuscript without an entry in the citation verification log. Never cite from model memory. Follow [references/citation-verification-protocol.md](references/citation-verification-protocol.md).
- Compare under equal conditions: function-evaluation budget, stopping criterion, bound handling and tuning effort. Declare any advantage in budget or information that the proposal has.
- Report dispersion next to every central value. Declare no winner on differences inside the noise without a corrected test and an effect size.
- Prefer measurable verbs over adjectives of superiority. Use the emphasis scale in [references/narrative-arc.md](references/narrative-arc.md).
- Keep one name and one notation for the proposal across text, equations, pseudocode, figures and tables.
- Prose edits never change a commitment. The claims register, not the prose pass, decides how strongly each claim is stated.
- The generative-AI declaration is required whether or not the prose pass ran; the prose pass is for clarity, not for hiding AI use.
- Keep every claim in [references/claims-register-template.md](references/claims-register-template.md) with its status: demonstrated, suggested, pending or retracted.

## Paper structure

Start from [references/paper-template.md](references/paper-template.md) and adapt it to the venue without breaking the logical order:

Abstract, 1 Introduction, 2 Background and related work, 3 Proposed method, 4 Experimental design, 5 Results and discussion, 6 Conclusions and future work, Code and data availability, Declaration of generative AI use, References, Appendices.

## What to read when

| Phase or task | Read |
| --- | --- |
| Drafting any section | paper-template.md, narrative-arc.md |
| Experimental design (Gate 2) | benchmarking-checklist.md, statistics-checklist.md |
| Final-quality tables and tests | statistics-checklist.md, then run `scripts/compare_final.py` |
| Anytime analysis (ECDF, AUC, ERT) | statistics-checklist.md, then run `scripts/anytime_ecdf.py` |
| Claims bookkeeping | claims-register-template.md |
| Citations | citation-verification-protocol.md |
| Prose pass (Gate 4) | prose-pass.md, then the sepia skill if installed |
| Adversarial review (Gate 0, Gate 6) | reviewer-checklist.md |
| Venue formatting and declarations | venues-and-policies.md |
| Delegating work | subagent-roles.md |

All reference files live in `references/`.

## Deliverables

- The manuscript or the requested section, with numbered figures and tables referenced in the text.
- The claims register and the pending list, with the exact missing item and who provides it.
- The citation verification log.
- The prose pass reports (sepia review reports or the fallback checklist results), with the commitment check and any deferred items.
- The advisor decisions summary, including downgraded claims, and the adversarial review report with point-by-point responses and the objections still open.
- The reproducibility manifest: versions, hardware, seeds and the regeneration command.
- A draft generative-AI declaration in the target publisher's format, and the venue checklist filled in.
- As the next step, the experiment, figure or fix that would most strengthen the weakest claim.

Output format: follow the venue the user names. Otherwise deliver Markdown with equations and pseudocode ready for LaTeX, and ask for the venue only when it changes the structure. If the environment can create documents or spreadsheets, deliver the manuscript as a document and the claims register as a spreadsheet; otherwise deliver Markdown and CSV files.

## Tools and environment

- If web or literature search is available, the literature curator and the citation verifier use it. If not, ask the user for BibTeX entries, DOIs or PDFs, and mark unverified references as pending.
- If the sepia skill is available, the prose editor uses it at Gate 4 as prose-pass.md describes. If not, run the fallback checklist in prose-pass.md and say so in the deliverables. sepia is not bundled; it is maintained upstream.
- If code execution is available, run the scripts in `scripts/` (Python 3.11+, numpy, scipy, pandas). If not, give the user the exact command to run and wait for the output files.
- Ask the user for code, raw results and original figures before drafting results. Drafting from screenshots or loose averages produces claims that cannot be audited.
- When material is incomplete, deliver the skeleton with contributions and the claims register first, and write the full text once the evidence closes.
- Reuse the same evidence package and claims register for the conference version, the journal version and the thesis chapter, changing only length and emphasis.
