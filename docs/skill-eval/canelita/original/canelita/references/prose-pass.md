# Prose pass: composing with sepia

The prose pass removes filler, stacked hedges, templated frames, uniform rhythm and conclusion residue from the drafted manuscript. Its main tool is the sepia skill, a de-AI writing skill that diagnoses and edits prose texture (github.com/Nanako0129/sepia, MIT license, read at version 0.14.0 on 2026-12-15). This file defines how the two skills split the work, how to call sepia, and what to do when it is not installed.

## Contents

- Who owns what
- Disclosure stays mandatory
- When the pass runs
- How to call sepia
- Academic register calibration
- Commitment check after every edit
- Fallback checklist without sepia
- Language
- Installing sepia

## Who owns what

| Concern | Owner |
| --- | --- |
| What a sentence commits to: claims, qualifications, scope, numbers, citations | This skill (claims register, evidence rules) |
| Structure and order of sections, narrative arc, emphasis ceiling | This skill (paper-template.md, narrative-arc.md) |
| Equations, pseudocode, tables, generated figures | This skill (algorithm specialist, scripts) |
| Filler, density, relevance, chatbot residue | sepia (professional pass, checks 1 to 3) |
| Templated sentence frames, formatting tells, conclusion residue | sepia (professional pass, checks 6 to 8) |
| Rhythm: runs of same-length sentences, uniform paragraphs | sepia (style pass §5, discourse pass §3) |
| Vocabulary and syntax templates typical of model prose | sepia (style pass §2 and §3) |

The governing rule: **sepia changes how a sentence reads, never what it commits to.** When a prose finding requires a different commitment (a claim stated too strongly, a hedge that changes the meaning), it goes back to the orchestrator and the claims register, not into a sepia edit.

The two skills agree on the points that matter. sepia's own guardrails forbid inventing specifics, prefer deletion over addition, and on recreate forbid adding or dropping qualifications the source states. Its discourse pass finds model prose most identifiable in the long middle and asks for emphasis clustered where it matters, which is the shape of the narrative arc in this skill.

## Disclosure stays mandatory

sepia makes prose clearer and denser for expert readers; it is not a way to hide generative-AI use, and sepia states that it is tuned to pass no automated detector. The generative-AI declaration in venues-and-policies.md is required whether or not sepia ran, and if the publisher asks which tasks were assisted, AI-assisted editing is one of them.

## When the pass runs

- **Gate 4**, after Gate 3 (interpretation closed, claims register stable) and before Gate 5 (artifacts) and Gate 6 (adversarial review).
- Section by section as each one is drafted, then once over the full draft, because uniformity across sections (same paragraph shape everywhere, same closing beat in every section) only shows at full length.
- Again on any section rewritten after the adversarial review.

## How to call sepia

The prose editor (subagent-roles.md) runs sepia with these call-time inputs:

1. **Operation.** Always `review` first; its report goes to `decisions/prose-<section>.md`. Then `refactor` (minimal in-place edits, two stages, deepest defect first). Do not use `recreate` on manuscript sections: it rewrites from a fact list and moves commitments too easily. Use it only on a short passage the user approves (for example the abstract), with the relevant rows of the claims register as the fact list.
2. **Route.** A research paper is not one of sepia's domain routes, so it takes sepia's "any other prose" route (professional pass plus style pass). Do not route papers through sepia's technical-article domain: its baseline (first-person war story, contractions, one opinion stated as the author's own) does not match journal register. The discourse checks for the introduction and discussion are covered by the fallback checklist below.
3. **Venue corpus.** Supply two or three recent papers from the target venue, and, when available, earlier papers by the same authors. sepia reads venue artifacts only when the caller supplies them and edits toward that register.
4. **Scope.** Name only the section file being edited.
5. **Protected ranges.** Declare as `file:start-end` at call time: equations, algorithm environments and pseudocode, tables and their numeric content, figure and table captions that state test settings, quoted passages, and citation keys. sepia reports defects inside these on its `Protected:` line and does not edit them; the orchestrator decides.
6. **Unattended.** When the prose editor runs without the user present, mark the run as unattended. sepia then records items that need a human decision on its `Deferred:` line instead of stopping; the orchestrator collects them into the pending list.
7. **Model identity.** sepia reports the author model of the draft and its own executor model. Give it the author model when known (the writers' model); never let it guess.

## Academic register calibration

sepia's whitelist treats formal register in a formal venue and conventional containers as not evidence of model prose. In a research paper that means:

- Keep as conventions: IMRaD sections, the numbered contributions list, algorithm environments, results tables, and the "rest of the paper is organized as follows" paragraph when the venue corpus uses it (drop it when the venue does not).
- sepia's "restore the human register" items (style pass §4) apply only as far as the venue corpus shows them: first-person plural ("we") is standard; contractions and discourse particles are not.
- sepia's stance check (commit to a judgment where one is required) maps to two places: the discussion says when the proposal is and is not recommended, and related work ends with the gap instead of a symmetric survey.
- The "no failure anywhere" tell maps to the required dips in zone C: ties, losses and mechanisms that contribute little in the ablation.
- One reader-side finding in sepia's ledger is specific to research writing: across ICLR reviews from 2018 to 2025, human reviewers' scores rose with a paper's within-text spread of sentence lengths, while a frozen model rater showed no such association (ledger entry `ZHENG-2026`). It is a reason to break runs of same-length sentences, by moving words rather than adding them, not a threshold.

## Commitment check after every edit

Run it after every sepia refactor and after every manual prose edit, sentence by sentence, on each sentence that carries a claim ID:

| Compare before and after | A change means |
| --- | --- |
| Qualification ("suggests", "on 21 of 29 functions") | Revert, unless the claims register changed |
| Negation | Revert |
| Possibility versus necessity ("can", "does") | Revert |
| Frequency and quantifiers ("often", "all", "most") | Revert |
| Precision (digits, units, ranges) | Revert; numbers must match the generated tables |
| Scope (suite, dimensions, budget, conditions) | Revert |
| Causal claim ("because", "due to", "leads to") | Revert, unless the register holds a mechanism claim with ablation evidence |
| Emphasis level (narrative-arc.md) | Revert if it now exceeds the ceiling for the zone or the claim |

Removing a stacked hedge from a claim that keeps its qualification ("may potentially suggest" to "suggests") is a fix, not a change of commitment. The check runs on the edited text by someone other than the editor when subagents are available.

## Fallback checklist without sepia

When sepia is not installed, the prose editor runs these checks one at a time (a combined pass misses things). They are editorial heuristics for metaheuristics papers, not measured detectors; one hit means little, clusters mean rewrite.

| Tell | Fix |
| --- | --- |
| Opening with the No Free Lunch theorem or "metaheuristics have attracted increasing attention in recent years" | Open with the concrete optimization problem and the weakness of the base algorithm |
| "Novel", "efficient", "robust", "powerful", "superior" without a number | Replace with a level 3 sentence (narrative-arc.md) or delete |
| "To the best of our knowledge, this is the first ..." without the search that supports it | Drop it, or back it with the search in the citation log |
| Related work as one paragraph per method, each in the frame "X et al. proposed Y, which Z" | Group by approach and vary the frames; a table for enumerable facts |
| Contributions that restate the abstract, or "extensive experiments demonstrate the superiority" | Contributions as claims with IDs |
| Results prose that repeats the table cell by cell | State the pattern and the exceptions; the table carries the cells |
| Every subsection ending with a recap sentence | Say it once, where it lives |
| Stacked hedges ("may potentially suggest", "it could be argued that this might") | One hedge, matching the claim status |
| Runs of three or more adjacent sentences of about the same length; uniform paragraph lengths | Split, merge or delete; never pad |
| Lists of exactly three everywhere | Two, four or one where the content has that many |
| Model-typical vocabulary in clusters (delve, underscore, pivotal, crucial, seamless, landscape, realm, tapestry, testament) | Plain verbs and nouns; a single occurrence is not a finding |
| Outline test: the first sentences of the introduction or discussion paragraphs read as a clean summary | Reorder, or add a paragraph that compares or contradicts (for example, a result that goes against the expectation stated in Section 3.3) |
| Conclusion that re-narrates the abstract ("In this paper, we proposed ...") | Status of each weakness with its claim IDs |
| Generic future work ("apply the method to other problems") | Future work derived from a stated limitation |

## Language

sepia calibrates English and Chinese prose. For a manuscript in Spanish, the structural checks (filler, relevance, templated frames, rhythm, outline test, commitment check) still apply; its vocabulary lists do not transfer. Run the full pass on the English version of the manuscript.

## Installing sepia

This skill does not bundle sepia: its rules are maintained upstream and change between versions. Install it by following its README (Claude Code and other agents get a plugin package; the operation entries need the canonical `sepia` skill next to them). If sepia is not available in the session, use the fallback checklist and say in the deliverables that the prose pass ran without sepia.
