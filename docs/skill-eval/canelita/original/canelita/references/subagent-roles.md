# Subagent roles and contracts

Roles are defined by contracts, not by models. The same contracts work with subagents running in parallel, with subagents running in sequence, or with a single agent playing each role in turn.

## Contents

- Capability tiers
- Assignment template
- Evidence package
- Advisors
- Writers and analysts
- Mechanical workers
- Independence rules
- Escalation
- Optional mapping in Claude Code

## Capability tiers

| Tier | Roles | Gets | Never does |
| --- | --- | --- | --- |
| Advisor | Scientific advisor, methodological advisor, adversarial reviewer | Full context and the hard decision | Long drafting, formatting, data extraction |
| Writer or analyst | Technical writer, algorithm specialist, results analyst, literature curator, prose editor | One bounded section and its evidence | New claims outside its evidence package |
| Mechanical | Data extraction, statistics through scripts, reference and DOI checks, numbering and notation checks, formatting | A closed task with an acceptance rule | Interpreting significance, declaring superiority, choosing what to report, summarizing literature without a verified source |

- Escalate a task one tier up when scientific ambiguity, contradicting sources or a novelty or superiority claim appears.
- Move a task one tier down when a rule, template or acceptance criterion makes it mechanical.
- If you can choose the model per subagent, use the most capable model for advisors. If you cannot, apply the tiers as scope and effort. Never state that a specific model was used unless you can verify it.

## Assignment template

Every assignment is written as follows and saved next to the manuscript:

```
Role:
Objective:
Inputs (exact file paths):
Output (file path and format):
Allowed claims (claim IDs):
Prohibitions:
Acceptance criterion:
Deadline in the workflow (gate):
```

Do not pass the full manuscript when the role needs only a part.

## Evidence package

A folder shared by all roles:

- `base/`: description, equations and code of the base algorithm(s).
- `proposal/`: code, pseudocode drafts and parameter tables of the proposal.
- `results/raw/`: one row per run (final values) and, for anytime analysis, one row per logged evaluation.
- `results/generated/`: outputs of the scripts, never edited by hand.
- `figures/`: generated figures with the script that produced each one.
- `citations/citation-log.csv`: verified references.
- `claims-register.csv` and `pending.csv`.
- `decisions/`: advisor verdicts and review reports.

## Advisors

### Scientific advisor

- **Objective.** Fix the thesis, the real novelty against the base algorithm and the literature, and the contributions that can be defended.
- **Inputs.** Base and proposal descriptions, Gate 0 report, related-work notes, claims register.
- **Output.** `decisions/scientific.md` with one verdict per question: holds, downgrade (with wording) or missing (with what closes it).
- **Acceptance.** Every intended contribution has a verdict and a weakness, mechanism and experiment assigned.

### Methodological advisor

- **Objective.** Validate the design, fairness, metrics, statistical plan and threats to validity.
- **Inputs.** Section 4 draft, benchmarking-checklist.md, statistics-checklist.md.
- **Output.** `decisions/methodological.md` with the checklists filled in and the frozen plan.
- **Acceptance.** Every checklist item is done, not applicable with a reason, or pending.

### Adversarial reviewer

- **Objective.** Attack the novelty at Gate 0 and the full draft at Gate 6.
- **Inputs.** Manuscript, claims register, evidence package. Not the writers' notes.
- **Output.** `decisions/review.md` in the format of reviewer-checklist.md.
- **Acceptance.** Every section reviewed; the three objections most likely to cause a reject are named.

## Writers and analysts

### Technical writer (one per block)

- **Inputs.** Approved outline, the block's evidence, allowed claim IDs, its zone and emphasis level.
- **Output.** The block in Markdown with claim IDs as comments next to each claim.
- **Prohibitions.** No claim outside the allowed IDs; new claims go back as proposals. No reinterpretation of numbers.
- **Acceptance.** Every sentence at level 3 or higher carries a claim ID; emphasis within the zone's range.

### Algorithm specialist

- **Inputs.** Code or description of the base and the proposal.
- **Output.** Notation table, equations, pseudocode, table of differences, complexity analysis, consistent with each other and with the code.
- **Acceptance.** Every line of pseudocode maps to the code; every symbol is defined once.

### Results analyst

- **Inputs.** Generated tables and figures, statistical plan.
- **Output.** For each figure or table: description, quantified reading, interpretation, counterexamples, and proposed claim status changes with evidence locators.
- **Prohibitions.** No numbers that are not in generated outputs.
- **Acceptance.** Every figure has a reading; every proposed status change cites a file and a locator.

### Literature curator

- **Inputs.** Topic list, closest variants, user's library if any.
- **Output.** Related-work notes grouped by approach, with entries added to the citation log.
- **Prohibitions.** No reference without a log entry.
- **Acceptance.** Every reference in the notes is verified in the log.

### Prose editor

- **Objective.** Run the prose pass at Gate 4: sepia review, then sepia refactor, or the fallback checklist when sepia is not installed (prose-pass.md).
- **Inputs.** One section file, two or three recent papers from the target venue, the authors' earlier papers when available, the claims register (read-only), and the protected ranges (equations, pseudocode, tables, captions with test settings, quotations, citation keys).
- **Output.** `decisions/prose-<section>.md` with the sepia review report (or the fallback results), the edited section, and the list of deferred and protected findings.
- **Prohibitions.** No change to numbers, qualifications, scope, causal claims, citations, equations or the algorithm name. A finding that needs a different commitment goes back to the orchestrator.
- **Acceptance.** The commitment check in prose-pass.md passes, run by another role when subagents are available.

## Mechanical workers

- **Data extraction.** Convert raw outputs into the long CSV formats the scripts expect. Acceptance: row counts match runs times problems times algorithms.
- **Statistics.** Run the scripts with the frozen parameters. Acceptance: outputs regenerated from raw data with the logged command.
- **Reference checks.** Run the mechanical checks in citation-verification-protocol.md. Output: list of findings only.
- **Consistency checks.** Figure and table numbering, notation, acronyms, numbers in text against generated tables. Output: list of findings only.
- **Formatting.** Convert to the venue template, LaTeX, Word or Markdown. Acceptance: no content change.

## Independence rules

- Interpretation (results analyst) and writing (technical writer) are separate roles.
- The adversarial reviewer never sees the writers' reasoning.
- Mechanical workers report findings; the orchestrator decides.
- Each role writes its output to a file. Summaries in messages are not deliverables.

## Escalation

- Novelty or scope of a claim: scientific advisor.
- Statistics or fairness: methodological advisor.
- Unresolved conflict between advisors: present both positions to the user with the evidence.

## Optional mapping in Claude Code

In Claude Code, subagents can be defined as files in `.claude/agents/` with a `model` field in their frontmatter (for example `opus`, `sonnet`, `haiku`, a full model ID, or `inherit`). The effective model can still be overridden by environment settings, so treat the mapping as a preference, not a guarantee.

| Role | Suggested model field | Tools |
| --- | --- | --- |
| Advisors and adversarial reviewer | the most capable available | read-only |
| Writers, specialist, analyst, curator | a mid-tier model | read and write; the analyst also runs code; the curator also searches |
| Mechanical workers | a fast, low-cost model | minimal; search for DOI checks |

In other environments, express the same mapping as a recommendation inside each assignment.
