<!--
TEMPLATE: Methodological Audit & Q1 Evaluation Report
USAGE: Replace all {{PLACEHOLDER}} tokens with verified data from the audited manuscript or algorithm.
SOURCE OF TRUTH: All drafts stay in Markdown (.md) until QA and Q1 Peer Review pass.
-->

# Critical Analysis and Methodological Audit: {{ALGORITHM_NAME}} ({{ACRONYM}})
## {{SUBTITLE}}

| Field | Detail |
| :--- | :--- |
| **Target Editorial Body** | {{TARGET_VENUE}} |
| **Audited Manuscript / Algorithm** | "{{MANUSCRIPT_TITLE}}" ({{AFFILIATIONS}}) |
| **Review Panel** | {{EVALUATION_PANEL}} |
| **Editorial Verdict** | **{{EDITORIAL_VERDICT}}** |

> **EXECUTIVE SUMMARY AND AUDIT VERDICT**
>
> **Final Verdict:** {{EXECUTIVE_VERDICT_SUMMARY}}
>
> 1. **Mathematical Domain ($\mathbb{R}^d$):** {{SUMMARY_MATH}}
> 2. **Structural Bias & Benchmarks:** {{SUMMARY_BENCHMARKS}}
> 3. **Statistical Forensics Audit:** {{SUMMARY_STATS}}
> 4. **Computational Budget (`MaxNFE`):** {{SUMMARY_NFE}}

---

## 1. Introduction and Methodological Context

{{CONTEXT_LITERATURE}} <!-- Contextualize within black-box continuous optimization (e.g., Wolpert & Macready, 1997). -->

The evaluated manuscript proposes **{{ACRONYM}}** with population size $n = {{POP_SIZE}}$, dimensions $d \in \{{{DIMENSIONS}}\}$, declared budget `MaxNFE` $= {{MAX_NFE}}$, over {{NUM_FUNCTIONS}} benchmark functions and against {{NUM_COMPARATORS}} comparators ({{COMPARATORS_LIST}}).

This audit examines: (i) the mathematical validity of its operators in $\mathbb{R}^d$, (ii) the topological fairness of its initialization and benchmark suite, (iii) the combinatorial and asymptotic feasibility of its statistical tests, and (iv) the true objective function evaluation (NFE) accounting.

---

## 2. Mathematical Deconstruction and Numerical Pathologies

The bounded continuous minimization problem is defined as:

$$\min f(\mathbf{x}), \quad \mathbf{x} \in \mathcal{X} = \prod_{j=1}^{d} [P_{\text{lb}, j}, P_{\text{ub}, j}] \subset \mathbb{R}^d$$

with population $X^t = [\mathbf{x}_1^t, \dots, \mathbf{x}_n^t]^T \in \mathbb{R}^{n \times d}$ at discrete iteration $t$.

### 2.1. Analysis of Primary Operator: {{OPERATOR_1_NAME}} (Eq. {{EQ_1_NUM}})

$$
{{EQ_1_FORMULA}}
$$

- **Domain & Singularities:** {{OP1_SINGULARITIES}}
- **Contractivity in $\text{conv}(S)$:** {{OP1_CONTRACTIVITY}}
- **Translation & Rotation Invariance:** {{OP1_INVARIANCE}}

> **FORMAL PROOF: {{PROOF_1_TITLE}}**
>
> - **Statement:** {{PROOF_1_STATEMENT}}
> - **Proof:** {{PROOF_1_DERIVATION}}
> - **Conclusion:** {{PROOF_1_CONCLUSION}}

### 2.2. Numerical Stability of {{OPERATOR_2_NAME}} (Eq. {{EQ_2_NUM}})

$$
{{EQ_2_FORMULA}}
$$

{{OP2_STABILITY_ANALYSIS}}

### 2.3. Dimensional Homogeneity and Drift in the Motion Equation (Eq. {{EQ_3_NUM}})

$$
{{EQ_3_FORMULA}}
$$

> **CRITICAL VULNERABILITY 1: {{VULN_1_TITLE}}**
>
> - **Dimensional Analysis:** {{VULN_1_DIMENSIONAL}}
> - **Directional Drift / Bias:** {{VULN_1_DRIFT}}

### Table 1: Deconstruction of {{ACRONYM}} Operators

| Operator | Mathematical Formulation | Failure Domain | Numerical / Mechanical Pathology |
| :--- | :--- | :--- | :--- |
| {{OP_ROW_1_NAME}} | `{{OP_ROW_1_EQ}}` | {{OP_ROW_1_DOMAIN}} | {{OP_ROW_1_PATHOLOGY}} |
| {{OP_ROW_2_NAME}} | `{{OP_ROW_2_EQ}}` | {{OP_ROW_2_DOMAIN}} | {{OP_ROW_2_PATHOLOGY}} |
| {{OP_ROW_3_NAME}} | `{{OP_ROW_3_EQ}}` | {{OP_ROW_3_DOMAIN}} | {{OP_ROW_3_PATHOLOGY}} |

---

## 3. Structural Bias in Initialization and Benchmarks

### 3.1. Initialization Strategy: {{INIT_NAME}} (Eq. {{EQ_INIT_NUM}})

$$
{{EQ_INIT_FORMULA}}
$$

{{INIT_TOPOLOGY_ANALYSIS}}

> **CRITICAL VULNERABILITY 2: {{VULN_2_TITLE}}**
>
> - **Symmetry in Classical Benchmarks:** {{VULN_2_SYMMETRY}}
> - **Sampling Impact:** {{VULN_2_SAMPLING_IMPACT}}
> - **Diagnosis:** {{VULN_2_DIAGNOSIS}}

### 3.2. Restart or Replacement Operators

{{RESTART_OPERATOR_ANALYSIS}}

### 3.3. Performance on Shifted and Rotated Functions

{{SHIFTED_ROTATED_ANALYSIS}} <!-- Evaluate under F(x) = f(M(x - o)) + f_bias on IEEE CEC 2014 / 2017 / 2022. -->

### Table 2: Structural Bias on Classical vs. Shifted/Rotated Benchmarks

| Benchmark Function | Box Bounds | Optimum $\mathbf{x}^*$ | Relation to {{ACRONYM}} | Observed Behavior |
| :--- | :--- | :--- | :--- | :--- |
| {{BENCH_1_NAME}} | `{{BENCH_1_BOUNDS}}` | `{{BENCH_1_OPT}}` | {{BENCH_1_REL}} | {{BENCH_1_BEHAVIOR}} |
| {{BENCH_2_NAME}} | `{{BENCH_2_BOUNDS}}` | `{{BENCH_2_OPT}}` | {{BENCH_2_REL}} | {{BENCH_2_BEHAVIOR}} |
| {{BENCH_SHIFTED_NAME}} | `{{BENCH_SHIFTED_BOUNDS}}` | $\mathbf{o} \neq \mathbf{0}$ | {{BENCH_SHIFTED_REL}} | {{BENCH_SHIFTED_BEHAVIOR}} |
| {{BENCH_CEC_NAME}} | `{{BENCH_CEC_BOUNDS}}` | $M(\mathbf{x} - \mathbf{o})$ | {{BENCH_CEC_REL}} | {{BENCH_CEC_BEHAVIOR}} |

---

## 4. Forensic Audit of Statistical Validation

### 4.1. Verification of Theoretical p-Value Bounds

Reported protocol: {{STAT_TEST_NAME}} test, $N = {{NUM_RUNS}}$ independent runs, nominal significance $\alpha = {{ALPHA}}$, $k = {{NUM_COMPARATORS}}$ comparators.

> **FORENSIC PROOF: THEORETICAL LOWER BOUND FOR $N = {{NUM_RUNS}}$**
>
> - **Exact Bound (Two-Tailed Wilcoxon):** $p_{\min} = 2^{-(N-1)} = {{WILCOXON_P_MIN_EXACT}}$.
> - **Normal Asymptotic Approximation:** $\sigma_W = \sqrt{\frac{N(N+1)(2N+1)}{24}} = {{SIGMA_W}}$, $z_{\max} = {{Z_MAX}}$, $p_{\text{asymptotic}} \approx {{P_ASYMPTOTIC}}$.
> - **Diagnosis:** {{FORENSIC_P_DIAGNOSIS}}

### 4.2. Type I Error Inflation in Multiple Testing and Effect Size

- **Simultaneous contrasts per dimension:** $m = {{NUM_FUNCTIONS}} \times {{NUM_COMPARATORS}} = {{TOTAL_TESTS}}$.
- **Unadjusted FWER:** $\alpha_{\text{FWER}} = 1 - (1 - \alpha)^m = {{FWER_VALUE}}$.
- **Correction & Effect Size:** {{MULTIPLE_TESTING_AND_A12}}

### Table 3: Theoretical Bounds vs. Reported p-Values

| Configuration | Max $z$-Statistic | Minimum Possible $p$ | Reported $p$ | Forensic Verdict |
| :--- | :--- | :--- | :--- | :--- |
| Exact Test ($N = {{NUM_RUNS}}$) | N/A | `{{WILCOXON_P_MIN_EXACT}}` | `{{REPORTED_P_1}}` | {{FORENSIC_VERDICT_1}} |
| Asymptotic Approximation ($N = {{NUM_RUNS}}$) | `{{Z_MAX}}` | `{{P_ASYMPTOTIC}}` | `{{REPORTED_P_2}}` | {{FORENSIC_VERDICT_2}} |

---

## 5. Computational Budget (NFE) and Ablation Study

### 5.1. Actual Evaluation Accounting

Declared budget: `MaxNFE` $= {{MAX_NFE}}$ ($n = {{POP_SIZE}}$).

1. **Main population:** `{{NFE_MAIN}}` NFE/iteration.
2. **Auxiliary replacements / mutations:** `{{NFE_AUX}}` NFE/iteration.
3. **Local search / refinement:** `{{NFE_LOCAL}}` NFE/iteration.

$$\text{Actual Consumption} = {{NFE_TOTAL_ITER}} \text{ NFE / iteration}$$

> **CRITICAL VULNERABILITY 3: {{VULN_3_TITLE}}**
>
> - **Overrun / Undisclosed Evaluations:** {{VULN_3_OVERRUN}}
> - **Ranking Consistency:** {{VULN_3_CONSISTENCY}}

### Table 4: Computational Budget Balance

| Algorithmic Phase | Declared NFE | Actual NFE / Cycle | Total over {{T_MAX}} Iterations | Diagnosis |
| :--- | :--- | :--- | :--- | :--- |
| {{NFE_PHASE_1}} | `{{NFE_DECL_1}}` | `{{NFE_REAL_1}}` | `{{NFE_IMPACT_1}}` | {{NFE_DIAG_1}} |
| {{NFE_PHASE_2}} | `{{NFE_DECL_2}}` | `{{NFE_REAL_2}}` | `{{NFE_IMPACT_2}}` | {{NFE_DIAG_2}} |
| {{NFE_PHASE_3}} | `{{NFE_DECL_3}}` | `{{NFE_REAL_3}}` | `{{NFE_IMPACT_3}}` | {{NFE_DIAG_3}} |
| **Total per Iteration** | **`{{NFE_TOTAL_DECL}}`** | **`{{NFE_TOTAL_REAL}}`** | **`{{NFE_TOTAL_IMPACT}}`** | **{{NFE_TOTAL_DIAG}}** |

### 5.2. Factorial Ablation and Comparator Suite

- **Ablation study:** {{ABLATION_AUDIT}}
- **Comparator panel (SOTA):** {{COMPARATOR_AUDIT}} <!-- Verify inclusion of L-SHADE, NL-SHADE-RSP, and CMA-ES. -->

---

## 6. Remediation Roadmap

1. **Mathematical Regularization:** {{REMEDIATION_MATH}}
2. **Unbiased Spatial Sampling:** {{REMEDIATION_SAMPLING}}
3. **IEEE CEC Suite Validation:** {{REMEDIATION_CEC}}
4. **Statistical Protocol:** {{REMEDIATION_STATS}}
5. **NFE Accounting & Ablation:** {{REMEDIATION_NFE_ABLATION}}

---

## 7. Conclusions and Final Verdict

{{FINAL_CONCLUSIONS_AND_VERDICT}}

---

## 8. References

See verified canonical references in [REFERENCES.md](../REFERENCES.md), plus additional case-specific verified citations:

- {{ADDITIONAL_VERIFIED_REFERENCES}}
