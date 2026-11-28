---
name: benchmark-bias-audit
description: Audits initialization strategies, 1D manifold collapse, origin-centered benchmark exploitation, shifted/rotated IEEE CEC performance, NFE budget accounting, and comparator/ablation rigor.
---

# Benchmark Bias & NFE Budget Audit Skill

Use this skill when evaluating experimental design, initialization, benchmark suites, and function evaluation accounting.

## Audit Checklist

1. **Initialization Topology:** Verify whether initial population spans $\mathbb{R}^d$ with non-zero Lebesgue measure (e.g., uniform $\mathcal{U}(P_{\text{lb}}, P_{\text{ub}})$ or LHS) vs. 1D collinear/diagonal manifolds.
2. **Origin-Centered Symmetry Trap:** Check if classic functions (Sphere, Ackley, Zakharov, Griewank) have symmetric bounds $P_{\text{lb},j} = -P_{\text{ub},j}$ and $\mathbf{x}^* = \mathbf{0}$ exploited by the initializer or periodic re-seeding.
3. **Shifted & Rotated Suites:** Require evaluation on IEEE CEC 2014 / 2017 / 2022 functions $F(\mathbf{x}) = f(M(\mathbf{x} - \mathbf{o})) + f_{\text{bias}}$.
4. **NFE Budget Accounting:** Audit every call to $f(\mathbf{x})$ per iteration (main population + worst-agent replacements + local/Gaussian refinements). Flag any undisclosed NFE overdraft against `MaxNFE`.
5. **Ablation & Comparators:** Require factorial ablation isolating each operator and comparison against modern SOTA (L-SHADE, NL-SHADE-RSP, CMA-ES).

## Required Outputs

- Structural bias table (Tabla 2) and NFE balance table (Tabla 4) following `templates/auditoria_metodologica_template.md`.
