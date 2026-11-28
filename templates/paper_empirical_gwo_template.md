<!--
TEMPLATE: Q1 Empirical Paper for a Novel GWO Variant
EXTRACTED FROM: Nadimi-Shahraki, Taghian, & Mirjalili (2020), "An Improved Grey Wolf Optimizer for Solving Engineering Problems", Expert Systems with Applications (ESWA 113917).
USAGE: Replace all {{PLACEHOLDER}} tokens. Keep in Markdown (.md) during drafting, QA, and Peer Review.
-->

# {{PAPER_TITLE}}

**Authors:** {{AUTHORS_LIST}}  
**Affiliations:** {{AFFILIATIONS}}  
**Target Venue:** {{TARGET_VENUE}}

---

## Abstract

{{ABSTRACT_PROBLEM_MOTIVATION}} <!-- 1-2 sentences: GWO limitations (diversity loss, exploration-exploitation imbalance, premature convergence). -->
{{ABSTRACT_PROPOSED_METHOD}} <!-- 2-3 sentences: Proposed {{ACRONYM}} mechanism and how it balances global/local search. -->
{{ABSTRACT_EXPERIMENTAL_SCOPE}} <!-- Benchmarks (e.g., IEEE CEC {{CEC_YEAR}}), engineering problems, SOTA comparators, and statistical tests. -->
{{ABSTRACT_KEY_FINDINGS}} <!-- Concise summary of quantitative and statistical superiority. -->

**Keywords:** Optimization; Metaheuristic; Swarm intelligence; Grey Wolf Optimizer; {{ACRONYM}}; {{ADDITIONAL_KEYWORDS}}

---

## 1. Introduction

1. **Optimization Context & Motivation:** {{INTRO_OPTIMIZATION_CHALLENGES}} <!-- Exact vs. approximate/metaheuristic methods; no-nature-inspired vs. nature-inspired. -->
2. **Applications & Background:** {{INTRO_APPLICATIONS}}
3. **Canonical GWO & Identified Gaps:** {{INTRO_GWO_LIMITATIONS}} <!-- Lack of diversity, exploration-exploitation imbalance, premature convergence. -->
4. **Proposed Contribution ({{ACRONYM}}):** {{INTRO_CONTRIBUTION_SUMMARY}}
5. **Paper Organization:** Section 2 reviews related work; Section 3 summarizes canonical GWO; Section 4 presents {{ACRONYM}}; Section 5 reports benchmark and statistical results; Section 6 evaluates engineering/real-world problems; Section 7 discusses mechanisms of success; Section 8 concludes.

---

## 2. Related Work

- **Non-Nature-Inspired Algorithms:** {{RELATED_NON_NATURE}} <!-- e.g., Tabu Search, ILS, ADS. -->
- **Nature-Inspired Taxonomy:**
  - *Evolutionary Algorithms (EAs):* {{RELATED_EAS}} <!-- GA, DE (L-SHADE, NL-SHADE-RSP), GP, ES (CMA-ES). -->
  - *Physics-Based Algorithms:* {{RELATED_PHYSICS}} <!-- BB-BC, GSA, CSS, RO, BH, ASO, HGSO. -->
  - *Swarm Intelligence (SI):* {{RELATED_SI}} <!-- PSO, ABC, KH, GWO, WOA, CSA, HHO. -->
- **Existing GWO Variants & Open Gaps:** {{RELATED_GWO_VARIANTS}} <!-- Analyze strengths and remaining weaknesses (e.g., GWO-EPD, wdGWO, HGWO, E-GWO, mGWO, QOGWO, EEGWO, ROL-GWO). -->

---

## 3. Canonical Grey Wolf Optimizer (GWO)

- **Social Hierarchy:** Alpha ($\alpha$), Beta ($\beta$), Delta ($\delta$), and Omega ($\omega$).
- **Encircling the Prey:**
  $$\vec{D} = |\vec{C} \cdot \vec{X}_p(t) - \vec{X}(t)|$$
  $$\vec{X}(t + 1) = \vec{X}_p(t) - \vec{A} \cdot \vec{D}$$
  $$\vec{A} = 2\vec{a} \cdot \vec{r}_1 - \vec{a}, \quad \vec{C} = 2\vec{r}_2, \quad a(t) = 2 - \frac{2t}{\text{MaxIter}}$$
- **Hunting & Position Update:**
  $$\vec{D}_\alpha = |\vec{C}_1 \cdot \vec{X}_\alpha - \vec{X}|, \quad \vec{D}_\beta = |\vec{C}_2 \cdot \vec{X}_\beta - \vec{X}|, \quad \vec{D}_\delta = |\vec{C}_3 \cdot \vec{X}_\delta - \vec{X}|$$
  $$\vec{X}_1 = \vec{X}_\alpha - \vec{A}_1 \cdot \vec{D}_\alpha, \quad \vec{X}_2 = \vec{X}_\beta - \vec{A}_2 \cdot \vec{D}_\beta, \quad \vec{X}_3 = \vec{X}_\delta - \vec{A}_3 \cdot \vec{D}_\delta$$
  $$\vec{X}(t+1) = \frac{\vec{X}_1 + \vec{X}_2 + \vec{X}_3}{3}$$
- **Attacking vs. Searching ($|\vec{A}| < 1$ vs. $|\vec{A}| \ge 1$).**

---

## 4. Proposed Algorithm: {{ALGORITHM_NAME}} ({{ACRONYM}})

### 4.1. Motivation & Mathematical Formulation
{{PROPOSED_MOTIVATION}}

### 4.2. Initialization Phase
{{INITIALIZATION_PHASE}} <!-- Uniform / LHS initialization within [lb, ub]^D. -->

### 4.3. Movement / Schedule Phase
$$
{{PROPOSED_EQUATIONS}}
$$
{{MOVEMENT_PHASE_DETAILS}}

### 4.4. Selection and Updating Phase
{{SELECTION_UPDATING_PHASE}} <!-- e.g., elitist greedy selection. -->

### 4.5. Pseudocode & Complexity Analysis
```text
Algorithm 1: {{ACRONYM}}
Input: N (population size), D (dimension), MaxNFE / MaxIter
Output: Global best solution X_alpha
1: Initialize population X_i (i = 1..N) and evaluate fitness (NFE = N)
2: While NFE < MaxNFE (or iter <= MaxIter):
3:     Identify alpha, beta, delta leaders
4:     Update schedule / control parameters
5:     For each agent i = 1..N:
6:         Compute candidate position via {{ACRONYM}} operators
7:         Apply boundary handling and evaluate fitness
8:     Apply selection/update rule
9: Return X_alpha
```
- **Time & Space Complexity:** {{COMPLEXITY_ANALYSIS}}

---

## 5. Experimental Evaluation and Results

### 5.1. Benchmark Functions and Experimental Environment
- **Suite:** {{BENCHMARK_SUITE}} (Unimodal, Multimodal, Hybrid, Composition functions).
- **Protocol:** Dimensions $D \in \{{{DIMENSIONS}}\}$, $N_{\text{runs}} = {{NUM_RUNS}}$ independent runs, strict budget `MaxNFE` $= {{MAX_NFE}}$, hardware/software environment: {{ENVIRONMENT}}.
- **Comparators & Parameter Settings (Table 1):**

| Algorithm | Parameter Settings |
| :--- | :--- |
| {{COMP_1}} | {{COMP_1_PARAMS}} |
| {{ACRONYM}} | {{ACRONYM_PARAMS}} |

### 5.2. Exploitation Evaluation (Unimodal Functions)
{{UNIMODAL_ANALYSIS}} <!-- Table 2: Mean, STD, w/t/l -->

### 5.3. Exploration & Local Optima Avoidance (Multimodal, Hybrid & Composition Functions)
{{MULTIMODAL_HYBRID_COMPOSITION_ANALYSIS}} <!-- Tables 3, 4, 5 -->

### 5.4. Convergence & Overall Effectiveness (OE) Evaluation
$$\text{OE} = \left(\frac{N_{\text{tests}} - L}{N_{\text{tests}}}\right) \times 100$$
{{CONVERGENCE_OE_ANALYSIS}} <!-- Figures + Table 6 -->

### 5.5. Statistical Analysis
- **Non-Parametric Tests:** Friedman ranking ($F_f$), Wilcoxon signed-rank test (verifying $p_{\min} = 2^{-(N-1)}$), Holm-Bonferroni / Benjamini-Hochberg FDR adjustment, and Vargha-Delaney $A_{12}$ effect size.
- **Mean Absolute Error (MAE):**
  $$\text{MAE} = \frac{1}{NF} \sum_{i=1}^{NF} |f_i - f^*|$$
{{STATISTICAL_TABLES_AND_INTERPRETATION}} <!-- Tables 7 & 8 -->

### 5.6. Component Impact / Factorial Ablation Study
{{ABLATION_STUDY}} <!-- Isolate each proposed component (e.g., GWO vs. schedule-only vs. weighted-only vs. full {{ACRONYM}}). -->

---

## 6. Applicability to Constrained / Engineering Problems

- **Constraint Handling Method:** {{CONSTRAINT_HANDLING}}
- **Problems Evaluated:** {{ENGINEERING_PROBLEMS_LIST}}
- **Results & Decision Variables:** {{ENGINEERING_TABLES}}

---

## 7. Discussion

{{DISCUSSION_SUCCESS_MECHANISMS}} <!-- Explain why {{ACRONYM}} succeeds across unimodal, multimodal, hybrid, and composition landscapes, and note limitations. -->

---

## 8. Conclusion and Future Work

{{CONCLUSION_SUMMARY}}
- {{KEY_TAKEAWAY_1}}
- {{KEY_TAKEAWAY_2}}
- {{FUTURE_WORK}}

---

## Appendix (Problem Formulations)

{{APPENDIX_FORMULATIONS}}

---

## References

See verified entries in [REFERENCES.md](../REFERENCES.md).
