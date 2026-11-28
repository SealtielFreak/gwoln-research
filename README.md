# GWOLN

**Grey Wolf Optimizer with Logarithmic-Nonlinear Schedule (`GWO_LN` / `GWOLN`)** — Research, methodological analysis, and empirical evaluation of a nonlinear modification to the canonical Grey Wolf Optimizer (GWO) for continuous black-box optimization, targeting Q1 publication (*IEEE Transactions on Evolutionary Computation*, *ACM Transactions on Evolutionary Learning and Optimization*).

---

## Research Overview

This repository hosts the theoretical study, mathematical auditing, experimental benchmarking, and scientific manuscript preparation for **GWOLN** (`GWO_LN`), an enhanced GWO variant built on `clypto` (`suitelab.algorithms`) that modifies the exploration–exploitation transition and encircling dynamics:

1. **Power-Logarithmic Nonlinear Decay Schedule:**
   $$t = \left(\frac{\text{epoch}}{\text{max\_epoch}}\right)^{\ln(\max(\text{epoch}, 2))}, \quad a = 2(1 - t)$$
   replacing GWO's linear decay of $a$ from $2$ to $0$ with a nonlinear power-logarithmic schedule.
2. **Coupled Encircling Perturbations:**
   $$A_k = a(2\mathbf{r}_1 - 1), \quad C_k = a \mathbf{r}_2$$
   coupling the encircling coefficient $C_k$ directly to the nonlinear schedule $a$ rather than using $C_k = 2\mathbf{r}_2$.
3. **Elitist Greedy Selection:**
   Retains improved candidate solutions per generation via `population.greedy(pop_new)`.
4. **Weighted Leader Extension (`GWOLN_W`):**
   While base `GWO_LN` uses canonical uniform triad averaging $\frac{1}{3}(X_1 + X_2 + X_3)$, the companion variant `GWOLN_W` (`suitelab.algorithms.gwoln_w`) replaces uniform averaging with normalized-gap softmax leader weights.

### Study Objectives
- **Mathematical & Kinematic Rigor:** Analyze convergence behavior, boundedness, translation/rotation invariance, and operator stability in $\mathbb{R}^d$.
- **Unbiased Benchmark Evaluation:** Evaluate on shifted and rotated IEEE CEC suites (CEC 2014 / CEC 2017 / CEC 2022) with strict `MaxNFE` accounting and factorial ablation.
- **Forensic Statistical Validation:** Compare against state-of-the-art optimizers (**L-SHADE**, **NL-SHADE-RSP**, **CMA-ES**) using exact/asymptotic Wilcoxon bounds, Holm-Bonferroni / FDR control, and Vargha-Delaney $A_{12}$ effect sizes.

---

## Authors

- **Ing. Diego-Sealtiel Valderrama Garcia** *(Proposal, implementation, testing, and evaluation)*
- **Dr. Erik Cuevas**
- **Dra. Alma Nayeli Rodriguez Vazquez**
- **Ing. Carlos Donaldo Hernandez** *(Active collaborator: conceptualization and testing)*
- **Mtro. Oscar Alan Gonzales** *(Co-author)*
- **Mtro. Fernando Vegas** *(Co-author)*
