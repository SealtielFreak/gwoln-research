---
name: statistical-forensics-audit
description: Audits non-parametric hypothesis tests (Wilcoxon exact and asymptotic p-value bounds), multiple-testing FWER/FDR control, data duplication anomalies, and Vargha-Delaney A12 effect sizes.
---

# Statistical Forensics Audit Skill

Use this skill when verifying hypothesis tests, p-value tables, and experimental statistical claims.

## Forensic Checks

1. **Exact Wilcoxon Signed-Rank Lower Bound:** For $N$ independent paired runs, the minimum possible two-tailed exact p-value is:
   $$p_{\min} = 2^{-(N-1)}$$
   (e.g., for $N = 30$, $p_{\min} = 2^{-29} \approx 1.8626 \times 10^{-9}$). Any reported $p < p_{\min}$ is mathematically impossible without illegal sample pooling or data duplication.
2. **Asymptotic Normal Approximation Bound:**
   $$\sigma_W = \sqrt{\frac{N(N+1)(2N+1)}{24}}, \quad W_{\max} = \frac{N(N+1)}{4}$$
   Compute $z_{\max}$ (with continuity correction) and compare reported p-values against $2(1 - \Phi(z_{\max}))$.
3. **Repeated Identical p-values:** Flag identical ultra-low p-values repeating across unrelated functions/dimensions.
4. **Multiple-Testing Inflation (FWER):** For $m$ simultaneous tests at nominal $\alpha$, compute $\alpha_{\text{FWER}} = 1 - (1 - \alpha)^m$. Require Holm-Bonferroni or Benjamini-Hochberg FDR correction plus non-parametric effect sizes (Vargha-Delaney $A_{12}$).

## Required Outputs

- Forensic demonstration box (`DEMOSTRACIÓN FORENSE`) and theoretical vs. reported p-value table (Tabla 3 of `templates/auditoria_metodologica_template.md`).
