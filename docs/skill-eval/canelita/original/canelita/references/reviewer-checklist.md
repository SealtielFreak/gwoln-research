# Adversarial reviewer checklist

The adversarial reviewer reads the manuscript as a demanding reviewer of a top venue. Inputs: manuscript, claims register, evidence package. Never the writers' notes or reasoning.

For every item return: **holds**, **downgrade** (with the weaker wording that the evidence supports) or **missing** (with the experiment, figure or citation that would close it). Do not rewrite the paper.

## Contents

- Novelty (Gate 0)
- Fairness of the comparison
- Statistics
- Claims and emphasis
- Method and pseudocode
- Figures and tables
- Prose
- Citations
- Reproducibility and declarations
- Output format

## Novelty (Gate 0)

Write first the strongest argument that the method is not new, then check whether the paper refutes it.

- Can the method be described as a variant of an established algorithm using standard terminology? If yes, does the paper say so and position itself as that variant?
- Is each mechanism a rewording of a known operator (current-to-pbest mutation, external archive, linear population size reduction, success-history adaptation of F and CR, ring or star migration, restarts)? If so, what exactly is new: the combination, the trigger, the schedule, the target?
- How does it differ from the closest variants of the same family, including multi-population ones and recent competition entries?
- Is there a metaphor? If so, is it justified scientifically, and does the paper explain why the method is not a variant of an established algorithm?
- Does every claimed contribution map to a mechanism, an experiment and a figure or table?

## Fairness of the comparison

- Same evaluation budget, stopping criterion and bound handling for all algorithms?
- Same tuning procedure and budget for the proposal and the competitors? Separate tuning and evaluation instances?
- Is the unmodified base algorithm included? Are the competitors recent and relevant, or only classical baselines?
- Are competitor implementations trustworthy and versioned?
- Are there operators biased toward the center of the domain? Was the shifted-optimum check done?
- Are all functions of the suite reported, or only a subset?

## Statistics

- Is the unit of analysis the instance? Is the number of runs fixed by the protocol?
- Are the tests appropriate for the design (rank-sum for independent runs, signed-rank across problems, Friedman for several algorithms)?
- Is the post-hoc one-versus-all with Holm when the question is about one proposal?
- Is there an effect size next to every p-value?
- Is there an anytime view (ECDF, AUC, ERT), or only final quality?
- Are means reported with dispersion?

## Claims and emphasis

- Does every claim in the abstract, introduction and conclusion appear as demonstrated in the register?
- Run the audit in narrative-arc.md: list paragraphs whose emphasis exceeds the level allowed for their zone or claims.
- Are ties and losses reported in the results and acknowledged in the conclusion?
- Do mechanism claims rest on ablation or behavior evidence, not only on final quality?
- Does the conclusion introduce any new magnitude, generalization or scope?

## Method and pseudocode

- Is the pseudocode complete: initialization, loop, stopping, bound handling, output, and every new subroutine?
- Does the notation in equations, pseudocode, text and figures match?
- Is the table of differences against the base algorithm complete?
- Is the complexity analysis present and compared with the base algorithm?
- Could an expert reimplement the method from the paper alone?

## Figures and tables

- Does every figure support a stated claim? Any orphan figures?
- Does every figure have a full description and a quantified reading?
- Are convergence plots shown with dispersion bands?
- Do numbers in the text match the tables and the raw data?

## Prose

- Was the prose pass run (sepia or the fallback checklist), and are its deferred and protected findings resolved?
- Any clusters of filler, stacked hedges, templated frames or recap sentences left (prose-pass.md)?
- Did any prose edit change a commitment? Spot-check claim sentences against the claims register.

## Citations

- Does every reference have an entry in the citation verification log?
- Does each cited sentence actually say what the paper attributes to it?
- Are the closest and most recent works cited?

## Reproducibility and declarations

- Code, data, seeds, versions and the regeneration command available?
- Generative AI declaration present, in the publisher's format?
- Venue requirements met (length, structure, anonymization if needed)?

## Output format

Write the report to a file with this table, ordered by severity:

| ID | Section | Item | Verdict | Evidence or reason | Required action |
| --- | --- | --- | --- | --- | --- |
| R-01 | 1.4 | Contribution 2 | downgrade | C-07 is suggested, not demonstrated | Rephrase as "suggests", or add ablation without M_2 |

End the report with the three objections that would most likely lead to a reject.
