---
name: math-kinematic-audit
description: Deconstructs metaheuristic operators in R^d to detect singularities, division by zero, sign cancellation, loss of convex-hull contractivity, translation non-invariance, dimensional inconsistency, and directional drift.
---

# Mathematical & Kinematic Audit Skill

Use this skill when auditing or designing continuous black-box optimization operators in $\mathcal{X} = \prod_{j=1}^d [P_{\text{lb},j}, P_{\text{ub},j}] \subset \mathbb{R}^d$.

## Audit Checklist

1. **Domain & Singularities:** Check denominators for $x_{i,j} \to 0$, mixed-sign cancellation ($\sum x_{i,j}^{-1} \to 0$), or IEEE 754 `Inf`/`NaN` propagation.
2. **Convex-Hull Contractivity:** Test whether reference points/attractors can escape $\text{conv}(S)$ via 2-point mixed-sign counterexamples.
3. **Translation & Rotation Invariance:** Verify $T(\mathbf{x} + \mathbf{c}) = T(\mathbf{x}) + \mathbf{c}$ and behavior under orthogonal rotation $M(\mathbf{x} - \mathbf{o})$.
4. **Influence Factor Stability:** Check ratios $\rho = A / (B + \varepsilon)$ when $B \to 0$ and $A \sim \mathcal{O}(1)$ ($\mathcal{O}(10^{16})$ explosion) and sign-inversion repulsion.
5. **Dimensional Homogeneity:** Assign physical length $[L]$ to coordinates; reject equations summing $[L] + [L^2] + [1]$.
6. **Directional Drift:** Check strictly non-negative terms coupled with asymmetric bounds ($P_{\text{ub},j} > 0$) that bias search toward positive quadrants.

## Required Outputs

- Formal counterexamples / proofs (`DEMOSTRACIÓN FORMAL`).
- Critical vulnerability boxes (`VULNERABILIDAD CRÍTICA`).
- Operator deconstruction table (Tabla 1 of `templates/auditoria_metodologica_template.md`).
