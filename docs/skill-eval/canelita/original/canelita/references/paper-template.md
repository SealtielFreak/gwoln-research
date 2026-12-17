# Metaheuristic paper template

Working skeleton. Replace every bracketed marker with verified content or leave it as an explicit `PENDING: <what is missing> | <who provides it>`. Never fill a marker with an invented value.

Each heading carries its zone in the narrative arc and its target emphasis level (see narrative-arc.md). Each heading also carries its writing step: the order in which it should be written, which differs from the reading order.

## Contents

- Title, abstract, keywords
- 1 Introduction
- 2 Background and related work
- 3 Proposed method
- 4 Experimental design
- 5 Results and discussion
- 6 Conclusions and future work
- Code and data availability
- Declaration of generative AI use
- References
- Appendices or supplementary material
- Traceability matrix and claims register
- Sentence examples

## Writing order

1. Section 4 (design), frozen at Gate 2, before any result is inspected.
2. Section 5 results (zone C), from generated tables and figures.
3. Section 2 (zone B), then the pivot table in 3.5, then the rest of Section 3.
4. Section 5 discussion and threats, then Section 6 (zone D).
5. Section 1 (zone A).
6. Title, abstract and keywords, last.

## Title `[Zone A · emphasis 4 · write last]`

[Proposed algorithm name] for [problem or domain]: [distinctive mechanism in a few words]

- Name the mechanism in standard terminology. No metaphor in the title unless it is scientifically justified in the text.

## Abstract `[Zone A · emphasis 4 to 5 · write last]`

- Problem and the limitation of the base algorithm, in one or two sentences.
- Proposal and main mechanism, in one or two sentences, positioned as "a variant of X" or "a hybrid of X and Y".
- Evaluation: suites, dimensions, budget, runs and compared algorithms.
- Main finding with its magnitude, its test and its condition of validity. Only demonstrated claims.
- Closing sentence with the real scope of the contribution.

## Keywords

[metaheuristic], [base algorithm or family], [proposed mechanism], [problem domain], [optimization type]

## 1 Introduction `[Zone A · emphasis 4 descending to 3 · write step 5]`

### 1.1 Context and problem

- What is optimized, why it is hard, and what it costs not to solve it well. Verified citations only.

### 1.2 The proposal in one paragraph

- What is proposed, positioned in standard terminology ("a multi-population variant of LSHADE in which ...").
- No inspirational or metaphorical narrative as the main motivation.

### 1.3 Weaknesses addressed

- One line per weakness of the base algorithm, each pointing to its detailed treatment in Section 2.3.
- Use N weaknesses, not a fixed number. Each must appear in the traceability matrix.

### 1.4 Contributions

1. [Verifiable contribution | section | claim ID in the register]
2. [Verifiable contribution | section | claim ID in the register]

- Each contribution is a claim that can be traced to a section and to evidence. Avoid "we propose a novel and efficient algorithm" style contributions.

### 1.5 Paper organization

- One sentence per remaining section.

## 2 Background and related work `[Zone B · emphasis 1 to 2 · write step 3]`

### 2.1 Base algorithm (or base algorithms for a hybrid)

- Central idea, equations and pseudocode of the original, in the same notation the proposal will use.
- Why it is a reasonable base, and under which conditions it performs well. Acknowledge its strengths in a neutral tone.

### 2.2 Close variants and alternatives

- Related work grouped by approach, not listed paper by paper.
- Include the closest variants of the same family and the recent state of the art (for example, top entries of recent CEC competitions), with verified citations.

### 2.3 Weaknesses of the base algorithm

For each weakness:

- Phenomenon, named precisely (premature convergence, stagnation, loss of diversity, exploration and exploitation imbalance, parameter sensitivity, per-iteration cost, poor scalability).
- Cause in the mechanism of the algorithm.
- Support: citation, mechanistic argument or preliminary evidence. A weakness is never declared only because the proposal solves it.

### 2.4 Gap

- What the closest variants do not address and this paper does, stated in one paragraph.

## 3 Proposed method `[Pivot and zone B to C · emphasis 1 to 2 · write step 3]`

### 3.1 Overview

- Flow diagram or description of the full algorithm and the role of each component.
- One mapping sentence per mechanism: "Mechanism M_i targets weakness W_i (Section 2.3)".

### 3.2 Notation and parameters

| Symbol | Meaning | Range | Value used | Origin (inherited, tuned with irace, sensitivity analysis) |
| --- | --- | --- | --- | --- |
| [ ] | [ ] | [ ] | [ ] | [ ] |

### 3.3 New or modified mechanisms

For each mechanism: equation or update rule, justification tied to its weakness, and expected effect on exploration, exploitation, diversity or cost.

### 3.4 Pseudocode

- Main algorithm: initialization, main loop, stopping criterion, constraint and bound handling, output.
- One subroutine per new or modified mechanism.

### 3.5 Differences from the base algorithm (pivot)

| Component | Base algorithm | Proposal | Weakness targeted |
| --- | --- | --- | --- |
| [ ] | [ ] | [ ] | [W_i] |

### 3.6 Bound handling and bias control

- Bound or constraint correction rule used.
- Statement that no operator is biased toward the center of the domain or toward the location of the optimum, and how it was checked.

### 3.7 Complexity and implementation

- Time and space complexity per iteration and in total, compared with the base algorithm.
- Language, libraries and the exact tagged version of the implementation, with the repository link.

## 4 Experimental design `[Zone B to C · emphasis 1 · write step 1, frozen at Gate 2]`

- Research questions or hypotheses, one per contribution (H_i tied to contribution i).
- Suites and their official protocol: functions, dimensions, bounds, shifted and rotated instances, known optima. Cite the official technical report.
- Budget in function evaluations, equal for all algorithms; stopping criterion.
- Independent runs and seeds, as fixed by the suite protocol; treatment of failed runs and outliers.
- Competitors and why: the unmodified base algorithm, each component separately for hybrids, the closest variants and the recent state of the art of the family.
- Parameter tuning: same tuning procedure and budget for the proposal and for every tunable competitor, with tuning instances separate from evaluation instances. If competitors are not tuned, use their published parameters and say so.
- Ablation: one variant per mechanism switched off, and the full proposal.
- Metrics, with exact definitions: final error, ECDF (fixed-target and fixed-budget), area under the ECDF, ERT when targets exist, wall-clock time.
- Statistical plan: tests, correction for multiple comparisons, effect size, unit of analysis (instances), and the significance level.
- Hardware, software and conditions of time measurement.

## 5 Results and discussion `[Zone C then D · emphasis 3, rising to 4 in the discussion · write steps 2 and 4]`

Repeat this block for each figure or group of figures:

### 5.x [Name of the analysis]

- Figure or table, numbered and referenced in the text.
- Description: what it shows, axes, series, bands or intervals, instances and budget.
- Quantified reading: values, relative differences and dispersion, with test results and effect sizes.
- Interpretation: the mechanism that explains the finding and the weakness it relates to (discussion level).
- Counterexamples: where the proposal ties or loses, and a plausible technical explanation.
- Claim this evidence supports and claim it does not support, with claim IDs.

Cover, as the study requires:

- Aggregated ECDF as the main figure (full budget horizon, not only the end point).
- Final-quality tables: median and IQR (or mean and standard deviation), significance markers and A12 per problem.
- Ranking: Friedman average ranks and post-hoc against the proposal as control.
- Convergence curves with dispersion bands, never a single mean line.
- Ablation, one row or curve per disabled mechanism.
- Dynamics of adaptive parameters (F, CR, population size, migration between subpopulations) when a mechanism claims to affect them.
- Diversity or search trajectory, parameter sensitivity, scalability with dimension.
- Real cost: wall-clock time and overhead per evaluation.

### 5.y Threats to validity and limitations `[Zone D · emphasis dips to 2]`

- Scope of the suites, tuning effort, added cost, and conditions under which the proposal is not recommended.

## 6 Conclusions and future work `[Zone D · emphasis 4 to 5, capped by the register · write step 4]`

- Status of each weakness after the proposal, with its evidence (claim IDs).
- Confirmed contributions, with no new claims and no magnitudes that do not appear in Section 5.
- Main limitations, stated in the conclusion itself.
- Concrete future work derived from the limitations.

## Code and data availability

- Repository URL, tagged version, license, raw results, seeds, configuration files and the command that regenerates every table and figure.

## Declaration of generative AI use

- Use the format of the target publisher (see venues-and-policies.md): tool, sections affected, purpose, and the statement that the authors verified all content and references.

## References

- Only references with an entry in the citation verification log, in the venue's format.

## Appendices or supplementary material

- Full parameters, per-instance results, tuning logs and reproducibility manifest.

## Traceability matrix and claims register

### Traceability matrix

| Weakness | Mechanism | Experiment or ablation | Figure or table | Claim ID |
| --- | --- | --- | --- | --- |
| [W_1] | [M_1] | [H_1, ablation without M_1] | [Fig. x] | [C-01] |

### Claims register

Use the columns defined in claims-register-template.md. Every row must link to a section and to an evidence file.

## Sentence examples

| Weak | Acceptable |
| --- | --- |
| "The proposed algorithm clearly outperforms all competitors." | "The proposal obtains a lower median error than LSHADE on 21 of 29 functions at D = 30 (Holm-corrected rank-sum test, alpha = 0.05; A12 above 0.71 on 17 of them)." |
| "Inspired by the migration of birds, the new operator ..." | "The operator exchanges the best individuals between subpopulations every G generations, which is a ring-topology migration scheme." |
| "Our method avoids premature convergence." | "Population diversity remains above that of LSHADE until 60 % of the budget on unimodal functions (Fig. 5), which is consistent with delayed convergence." |
| "The algorithm is fast." | "Wall-clock time per evaluation increases by 8 % over LSHADE at D = 50 (Table 9)." |

The numbers in the acceptable column are illustrative placeholders for the shape of the sentence, not values to reuse.
