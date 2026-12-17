# Pre-registered experimental protocol: GWO_LN component-level characterization

> **PAUSED 2026-12-07.** For now the manuscript uses only the six Excel workbooks. Nothing in this protocol has been run.

| Field | Value |
|---|---|
| Protocol version | 1.0-draft |
| Date drafted | 2026-12-04 |
| Status | **DRAFT, not frozen.** Freezing happens under §10 once the validation gates of §7 pass. |
| Drafted by | Benchmark-design advisor (Opus) |
| Answers | `docs/manuscript/reviews/q1_referee_report.md`: M1–M8, revision plan tiers A–C, and tier D (optional) |
| Applies to | All new runs for the GWO_LN manuscript. The six existing Opfunu workbooks are the **pilot study** (§0.3). |

Notation follows `docs/manuscript/sections/03_gwo_and_gwoln.md`:
- $N$ is the population size, $E$ the number of iterations, $e = 1,\dots,E$ the 1-based iteration index;
- $B$ is the evaluation budget (NFE), $D$ the dimension, $[\mathbf l,\mathbf u]$ the search box;
- $w_j = u_j - l_j$ is the box width and $c_j = (l_j+u_j)/2$ the box centre.

Citations are limited to `REFERENCES.md`. Anything else is marked `[[NEEDS-REF: …]]`. Items that need a decision from the authors are marked `[[NEEDS-USER: …]]`, and facts to verify against a primary source are marked `[[NEEDS-CHECK: …]]`.

---

## 0. Scope, principles and the pilot

### 0.1 What this protocol fixes

It fixes, before any production run:
- the problem suites;
- the budgets and population sizes;
- the algorithm cells and the comparisons between them;
- seeding and pairing;
- what each run logs and how it is stored;
- every statistical procedure, with the confirmatory hypotheses separated from exploratory analyses;
- the validation gates that must pass before production starts;
- the compute plan;
- what the paper will claim under each outcome;
- how deviations are handled.

### 0.2 Principles (each answers a referee concern)

1. **Per-run data only.** Every statistic in the paper is computed from stored per-run records by a released analysis script. No statistic produced at run time is reported (M2).
2. **Exactly equal budgets.** A hard NFE counter counts every evaluation, initial population included, and every run stops at exactly $B$ (M4, m6).
3. **One factor per comparison.** All GWO-type cells come from one flagged implementation. Every attributive contrast changes exactly one flag (M3).
4. **No origin-centred evidence in headline counts.** Randomized shifts and CEC suites carry the confirmatory claims. Origin-centred cells are a diagnostic condition only (M1).
5. **One dimension at a time.** No test or rank pools across $D$ (project rule 1).
6. **Self-contained NumPy.** Every optimizer and benchmark function is implemented in NumPy inside this repository. opfunu is used only as a reference oracle in tests (M8; user decision). No other optimization framework is used or named.

### 0.3 The pilot study

The six workbooks `tables/cec_50k_dims_<E>-<N>.xlsx` (5000×10, 1000×50, 500×100, 100×500, 50×1000, 10×5000; about $5\times10^4$ NFE; 14 functions; $D\in\{10,\dots,500\}$; 30 runs; aggregates only) are the **pilot study**.

- **Never pooled.** Pilot data are never pooled with, averaged with or tested together with new runs, and never enter a confirmatory test.
- **Use 1: hypothesis generation.** The pilot motivated H1–H8 (§6.7), and this is disclosed in the paper.
- **Use 2: runner cross-check.** The pilot is the reference for the cross-check in §7.3, which is a validation gate, not evidence.
- **Use 3: stored-data analyses (tier A of the referee plan).** These are reported only in a separate "pilot" subsection or the supplement:
  - (A-i) X_Err_Mean for Rosenbrock, DixonPrice and ShiftedAckley. State its $\sqrt D$ normalization (m19).
  - (A-ii) A 12-function count without XinSheYang01 (M6).
  - (A-iii) Global Holm and BH variants over all stored unadjusted $p$ (referee §5.3). All sign-test $p$ are labelled "nominal" (m11).
  - (A-iv) The opfunu version and the XinSheYang01 bounds actually used, read from the workbooks' Benchmark Info sheet. `[[NEEDS-CHECK: pilot opfunu version and XinSheYang01 bounds in Benchmark Info]]`
- **No "pre-registered" label.** Pilot labelling rules (rule A, rule 5) are never called pre-registered (M2.5, m14).

---

## 1. Suites

### 1a. Analytical set (tier B of the referee plan)

**Functions.** The pilot's 14 functions minus the two noisy ones (decision below). This leaves 11 base landscapes:
- Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Rastrigin, Rosenbrock, Salomon, Sphere, Zacharov;
- plus the pilot's fixed-shift ShiftedAckley, which appears in condition C0 only (it is Ackley01 with $\mathbf o = 10\cdot\mathbf 1$).

The base boxes are the pilot's boxes (§4.1 Table 1 of the manuscript, confirmed against opfunu 2026.0):

| Function | Box | $\mathbf x^*_{\text{base}}$ | Notes |
|---|---|---|---|
| Ackley01 | $[-35,35]$ | $\mathbf 0$ | |
| Alpine01 | $[-10,10]$ | $\mathbf 0$ | |
| ChungReynolds | $[-100,100]$ | $\mathbf 0$ | |
| Csendes | $[-1,1]$ | $\mathbf 0$ | The term at $x_j=0$ is defined as 0; the vectorized code must handle $1/x_j$. |
| DixonPrice | $[-10,10]$ | $x_1=1$, $x_i=2^{-(2^i-2)/2^i}$ | Two optima, differing only in the sign of $x_D$. For $2\le i\le D-1$, $x_i\ge0$ is forced by the next term. |
| Griewank | $[-100,100]$ | $\mathbf 0$ | |
| Rastrigin | $[-5.12,5.12]$ | $\mathbf 0$ | Standard formula, as in the pilot runner. |
| Rosenbrock | $[-30,30]$ | $\mathbf 1$ | Standard formula, as in the pilot runner. |
| Salomon | $[-100,100]$ | $\mathbf 0$ | |
| Sphere | $[-100,100]$ | $\mathbf 0$ | Standard formula, as in the pilot runner. |
| Zacharov | $[-5,10]$ | $\mathbf 0$ | The box centre is 2.5, not the origin. |
| ShiftedAckley (C0 only) | $[-35,35]$ | $10\cdot\mathbf 1$ | The pilot's function, kept for the cross-check and for continuity. |

All have $f^*=0$. The noise-free formulas are reimplemented in vectorized NumPy and validated against opfunu 2026.0's `name_based` kernels (§7.2).

**Decision on the noisy functions (Quartic, XinSheYang01): drop both from the new study.** Reasons:
1. **Noise interacts with a tested factor.** Under greedy selection, the retained value is a minimum over noisy draws, and the trajectory is steered by noise. Re-evaluating the final point without noise (the alternative) corrects the reported number but not the search. Because selection is one of the factors under test (greedy vs unconditional, §3), noise would interact with that factor by construction, so its effect could not be read.
2. **The study is noise-free.** It characterizes deterministic search dynamics. Quartic's noise does not vanish at the optimum, so no error below about 0.5 is observable. XinSheYang01's $|x_i|^i$ terms produce errors up to $10^{210}$ in the pilot, which dominate any mean-based display (M6).
3. **Little is lost.** The pilot already reports them, separately. Origin-centred noisy functions add no information about centre bias.

The pilot's results on both functions stay in the pilot subsection, described as "heavy-tailed non-convergence from the initial population", never as "divergence" (M6).

**Conditions.** Each run $r$ of function $f$ at dimension $D$ draws a target optimum $\mathbf x^*_r$ coordinate by coordinate from the shift stream (§4):
- draw from $U[l_j+0.1w_j,\;u_j-0.1w_j]$ by rejection sampling;
- reject the draw if $|x-c_j|<0.1w_j$ or $|x|<0.1w_j$.

The target optimum therefore lies in the central 80% of the box, at least $0.1w_j$ from both the box centre and the origin in every coordinate. Because the shift is drawn per run, each run is a different instance and the per-cell tests cover a distribution of instances. The shift vector is $\mathbf o_r=\mathbf x^*_r-\mathbf x^*_{\text{base}}$, using the positive branch for DixonPrice.

| Id | Name | Objective | Box | Optimum relative to origin and centre | Role |
|---|---|---|---|---|---|
| C0 | Unshifted (pilot definition) | $f(\mathbf x)$ | $[\mathbf l,\mathbf u]$ | at the origin; at the centre for 10 of 11 | Diagnostic only. Never in headline counts. |
| C1 | Shift, **bounds unchanged** | $f(\mathbf x-\mathbf o_r)$ | $[\mathbf l,\mathbf u]$ | away from both | **Primary analytical condition** |
| C2 | Shift, **bounds shifted with the optimum** | $f(\mathbf x-\mathbf o_r)$ | $[\mathbf l+\mathbf o_r,\mathbf u+\mathbf o_r]$ | away from the origin; same position relative to the box as C0 | Bias decomposition |

How the conditions separate the biases:
- **C2 is an exact translation of C0.** The landscape, the box and the initial population (§4) are all translated by $\mathbf o_r$, and clipping is translation-equivariant. An algorithm whose update is translation-invariant would therefore produce the same error distribution in C0 and C2. With common random numbers (§4) it would produce the same trajectories, up to floating-point rounding. **C0 vs C2 measures origin dependence alone (H7).**
- **C1 vs C2** keeps the optimum away from the origin in both and changes its position relative to the box. It measures centre/position dependence (exploratory, §6.8).
- **Origin inside the box.** Whether the origin lies inside the C2 box is recorded per run (it can fall outside for Zacharov).

**Dimensions.** $D\in\{10,30,50,100\}$ for the full design, aligned with CEC 2017. A high-dimension extension at $D=300$ uses a reduced design (§2.3) and is exploratory. The pilot's $D\in\{80,120,500\}$ are not rerun except in the cross-check of §7.3.

**Runs.** 51 per cell, matching CEC 2017 for comparability of power.

### 1b. CEC 2017 (tier C)

**Settings** (Awad et al., 2016):
- functions: official F1 and F3–F30, 29 functions; F2 is excluded, as in the competition;
- dimensions: $D\in\{10,30,50,100\}$;
- budget: $B=\text{MaxFES}=10{,}000\cdot D$, i.e. 100,000, 300,000, 500,000 and 1,000,000;
- 51 runs;
- box $[-100,100]^D$;
- error $e=f(\mathbf x_{\text{best}})-F^*$, with $F^*=100\cdot k$ for official F$k$;
- error floor $10^{-8}$.

**opfunu-to-official mapping.** opfunu ships 29 classes and closes the F2 gap, so for $k\ge2$ opfunu `F{k}2017` is official F$(k+1)$, and its bias is $100k$, not $100(k+1)$. All tables and the paper use **official** numbers, and every error is computed from the instance's own $F^*$.

| Official | Function | opfunu class | opfunu bias | Data index opfunu loads | Official data index |
|---|---|---|---|---|---|
| F1 | Bent Cigar | `F12017` | 100 | 1 | 1 |
| F2 | (excluded) | — | — | — | 2 |
| F3 | Zakharov | `F22017` | 200 | **2** | 3 |
| F4 | Rosenbrock | `F32017` | 300 | **3** | 4 |
| F5 | Rastrigin | `F42017` | 400 | **4** | 5 |
| F6 | Expanded Schaffer F6 | `F52017` | 500 | **5** | 6 |
| F7 | Lunacek bi-Rastrigin | `F62017` | 600 | **6** | 7 |
| F8 | Non-continuous Rastrigin | `F72017` | 700 | **7** | 8 |
| F9 | Levy | `F82017` | 800 | **8** | 9 |
| F10 | Schwefel | `F92017` | 900 | **9** | 10 |
| F11–F20 | Hybrid 1–10 | `F102017`–`F192017` | 1000–1900 | **10–19** | 11–20 |
| F21–F30 | Composition 1–10 | `F202017`–`F292017` | 2000–2900 | 21–30 | 21–30 |

**Data-file trap (found while drafting this protocol).** opfunu's default constructor arguments are inconsistent (inspected in opfunu 2026.0):
- for opfunu `F2…F19` (official F3–F20), the class loads `shift_data_k`, `M_k_D` and `shuffle_data_k_D` with $k$ equal to the **opfunu** index;
- for `F20…F29` (official F21–F30), it loads index $k+1$, the **official** index;
- `shift_data_20`, `M_20_*` and `shuffle_data_20_*` are never loaded.

The shipped data files appear to follow official numbering: the files at indices 21–30 hold 10 optima each, as the composition functions require. If so, opfunu's instances of official F3–F20 use the rotation, shift and shuffle data of the *preceding* official function, and are not the competition instances.

**Decision.**
- The vectorized implementation uses **official data index = official function number** for every function.
- It is validated against opfunu instantiated with explicit overrides, e.g. `F22017(ndim=D, f_shift="shift_data_3", f_matrix="M_3_D")`, and the analogous `f_shuffle` for hybrids. This is gate V2 (§7.2).
- **Precondition:** opfunu's data files must be byte-identical to the official CEC 2017 package's input data (gate V2a, §7.2). If they are not, or the official package cannot be obtained, we fall back to opfunu's own defaults, disclose that the instances for F3–F20 are opfunu's, and make no comparison with published CEC 2017 tables. `[[NEEDS-CHECK: official CEC 2017 input_data checksums vs opfunu 2026.0 data_2017]]`

### 1c. CEC 2022 (tier C)

**Settings** (Kumar et al., 2021):
- 12 functions, F1–F12;
- $D=10$ with $B=200{,}000$, and $D=20$ with $B=1{,}000{,}000$;
- 30 runs;
- box $[-100,100]^D$;
- error floor $10^{-8}$; CEC 2022 reports sub-floor errors as $10^{-8}$, and our floor rule (§6.1) is identical.

**Numbering.** opfunu `F{k}2022` is official F$k$. It loads data index $k$, and its biases are 300, 400, 600, 800, 900, 1800, 2000, 2200, 2300, 2400, 2600 and 2700. `[[NEEDS-CHECK: biases against the CEC 2022 TR]]`

**Known quirk.** Composition F9's minimum is reported in the literature not to equal its bias. This is handled by the documented-exception rule of §7.1 (U3). `[[NEEDS-CHECK: CEC 2022 F9 attainable minimum]]`

**Not adopted.** We do not use the official CEC 2022 seeds or its rank-by-speed scoring. We make no seed-level comparability claim. The scoring is replaced by the anytime analysis of §6.6.

### 1d. Structural-bias test

**Reference.** Kononova et al. (2015), "Structural bias in population-based algorithms", which is in REFERENCES.md.

**Objective $f_0$.** $f_0(\mathbf x)\sim U(0,1)$, drawn independently at every evaluation from the noise stream (§4). It does not depend on $\mathbf x$, so any non-uniformity in where an algorithm ends up comes from its operators.

**Domains.** Three boxes, all at $D=30$:
- **B-a** $[0,1]^D$, Kononova et al.'s domain: the origin is a corner and the centre is $0.5$;
- **B-b** $[-0.5,0.5]^D$: the origin is the centre;
- **B-c** $[10,11]^D$: the origin is outside the box.

For a translation-invariant algorithm, the three final-position distributions are identical after translation to $[0,1]^D$. Origin pull shows as mass towards the coordinate nearest 0 (the corner in B-a, the lower face in B-c). Centre pull shows as mass near $0.5$.

**Design.** 100 runs; $N=50$; $B=10^4D=300{,}000$; every cell of §3 plus mGWO, IGWO and I-GWO.

**Statistic** (descriptive plus one test). We map the final best positions to $[0,1]^D$ and report:
1. the fraction of coordinates lying exactly on a bound, from clip repair;
2. a per-coordinate histogram (pooled over coordinates, 20 bins), as in Kononova et al. (2015);
3. a per-coordinate one-sample Kolmogorov–Smirnov test against $U(0,1)$ over the 100 runs, computed on all values and separately on interior values only, with Holm across the 30 coordinates. We report the number of rejecting coordinates per cell. `[[NEEDS-REF: Kolmogorov–Smirnov one-sample test]]`

**How boundary mass is read.** Clip repair creates point masses on the faces. We report this as structural bias of the repair operator, separately from interior non-uniformity, which is the operator bias.

**Other tooling.** The BIAS toolbox (Vermetten et al., 2022) is not in REFERENCES.md and is not used. `[[NEEDS-REF: Vermetten et al. 2022 BIAS toolbox, only if the authors want it cited]]`

**Status.** Exploratory and descriptive (§6.8).

---

## 2. Budgets, population sizes and iterations

### 2.1 The NFE counter

Every objective call goes through one wrapper:

```python
class Counter:
    def __init__(self, f_batch, B): ...
    def eval(self, X):            # X: (m, D) candidates, in agent order
        k = min(len(X), self.B - self.n)
        y = self.f_batch(X[:k]); self.n += k
        return y                  # length k <= m; the caller handles truncation
```

Rules:
1. **The initial population counts.** It is the first `eval` call, $N$ evaluations.
2. **Nothing bypasses the counter.** No evaluation is uncounted: the pilot's "probe evaluation" is gone, and repairs, restarts and second candidates all count.
3. **Exact budget.** Every run ends with `n == B` exactly. The runner asserts this and stores `nfe_used`. A run with `nfe_used != B` is invalid and is re-queued.
4. **Audit evaluation.** After the run, the final best point $\mathbf x_{\text{best}}$ is re-evaluated once by the reference oracle (opfunu, or the pilot formula). This is outside the search and outside $B$, and is stored as `err_audit` (§5). It never influences the algorithm.

### 2.2 Iterations, horizon and truncation

- **Evaluations per iteration, $k$.** $k=N$ for every GWO-type cell, mGWO and IGWO. $k=2N$ for I-GWO, whose DLH step evaluates a second candidate per wolf (§3.4).
- **Horizon:** $E=\lceil (B-N)/k\rceil$. The schedule of $a$ uses this $E$, and iteration $e=E$ is the possibly partial last one.
- **Truncation rule.**
  - In each iteration all candidates are generated first, consuming the random stream for all $N$ agents. They are then evaluated in agent-index order (for I-GWO, in the order GWO$_0$, DLH$_0$, GWO$_1$, DLH$_1$, …) until the counter reaches $B$.
  - Unevaluated candidates are discarded: the agent keeps its position.
  - Because the stream is consumed for all agents, how far the last iteration gets does not change the draws.
- **Divisible budgets.** In the main grid $B$ is divisible by $N$ ($10^4D$, $2\times10^5$ and $10^6$ are all divisible by 10, 20, 50, 100 and 200). So $E=B/N-1$ exactly, and truncation occurs only for I-GWO, for tier D, and in unit tests.
- **The degenerate last iteration is kept.** The 1-based linear schedule L1 and the ln-schedule LN reach $a=0$ at $e=E$, so all agents propose the clipped centroid of the leaders. This is part of those algorithms as defined, and is costed in the budget. The 0-based linear schedule L0 (§3.1) is the control without it (m17).

### 2.3 Budgets and the population-size grid per suite

**Population-size rule.**
- $N$ is a design factor taken from a practical grid, $N\in\{10,20,50,100,200\}$, independent of $D$. GWO has no population-size adaptation, and fixed $N$ is the usual practice.
- $E$ follows from $B$ (§2.2).
- **Primary $N=50$.** All confirmatory hypotheses are tested at $N=50$, a conventional GWO population size and the size at which the pilot's "conventional" splits sat (referee M4).
- **No extreme populations.** The pilot's $N\in\{500,1000,5000\}$ (including $E=10$) are not rerun. They remain in the pilot as a stress test, not a headline (M4).

| Suite | $D$ | $B$ (NFE) | $N$ grid | $E=B/N-1$ at $N=10\,/\,50\,/\,200$ |
|---|---|---|---|---|
| Analytical (C0, C1, C2) | 10, 30, 50, 100 | $10{,}000\cdot D$ (100,000 … 1,000,000) | {10, 20, 50, 100, 200} | $D=10$: 9,999 / 1,999 / 499; $D=100$: 99,999 / 19,999 / 4,999 |
| Analytical, high-$D$ extension | 300 | $3{,}000{,}000$ | {50} | 59,999 |
| Analytical, pilot cross-check | 30, 300 | $50{,}010 = 10\times5001$ | {10} | 5,000 (the pilot's 5000×10) |
| Structural bias $f_0$ | 30 | $300{,}000$ | {50} | 5,999 |
| CEC 2017 | 10, 30, 50, 100 | $10{,}000\cdot D$ | {10, 20, 50, 100, 200} for the five core cells; {50} for the others (§3.3) | as for the analytical set |
| CEC 2022 | 10 / 20 | $2\times10^5$ / $10^6$ | as for CEC 2017 | $D=10$: 19,999 / 3,999 / 999; $D=20$: 99,999 / 19,999 / 4,999 |

**Analytical budget scales with $D$.** It follows the CEC 2017 rule $B=10^4D$ (M4; project rule 3). Arithmetic: $10{,}000\times10=100{,}000$; $\times30=300{,}000$; $\times50=500{,}000$; $\times100=1{,}000{,}000$; $\times300=3{,}000{,}000$.

---

## 3. Algorithms

### 3.1 One flagged implementation

All GWO-type cells are produced by one NumPy function, `gwo_flagged(problem, N, B, schedule, coupling, selection, streams)`. It implements equations (1)–(3) and (5)–(7) of Section 3 of the manuscript, with these flags.

**Schedule** of $a(e)$, $e=1,\dots,E$:

| Flag | $a(e)$ | Notes |
|---|---|---|
| `L1` linear, 1-based | $2-2e/E$ | The pilot baseline. Ends at $a=0$. |
| `L0` linear, 0-based | $2-2(e-1)/E$ | Mirjalili et al. (2014): from 2 down to $2/E$, no degenerate last iteration. `[[NEEDS-CHECK: Mirjalili et al. 2014 code uses l = 0..Max_iter−1]]` |
| `LN` GWO_LN | $2\bigl(1-(e/E)^{\ln\max(e,2)}\bigr)$ | Exactly as in the reference code (the code wins over the docstring). |
| `LC` $e/E$-only ln-shaped control | $2\bigl(1-\tau^{\ln\max(\tau E_{\text{ref}},\,2)}\bigr)$, with $\tau=e/E$ and $E_{\text{ref}}=1000$ fixed for all runs | The LN shape frozen at horizon $E_{\text{ref}}$ and stretched to any $E$. It depends on $e/E$ alone, so its shape is the same for every $E$. It coincides with LN exactly when $E=E_{\text{ref}}$. |

Why LC is defined this way:
- The referee's example $2(1-(e/E)^{\ln\sqrt E})$ still changes shape with $E$, so it cannot test $E$-dependence.
- A mean-matched power law $2(1-(e/E)^k)$ would also need a fixed $k$, and it would remove LN's non-monotone start. That changes two things at once.
- LC keeps every feature of LN's shape and removes only the horizon dependence, so LN vs LC (contrast K7) answers exactly the question "does the $E$-dependence matter?".
- Why $E_{\text{ref}}=1000$: it is the pilot's middle horizon (1000×50) and lies at the low end of the production range ($E$ from 499 to 99,999). The LN–LC difference therefore grows with $E$ across the design.

**Coupling:** `2r` gives $\mathbf C_L=2\mathbf r_2$; `ar` gives $\mathbf C_L=a\,\mathbf r_2$. In both, $\mathbf A_L=a(2\mathbf r_1-1)$.

**Selection:**

| Flag | Replacement | Leaders |
|---|---|---|
| `G` greedy | $\mathbf X_i\leftarrow\tilde{\mathbf X}_i$ only if $f(\tilde{\mathbf X}_i)<f(\mathbf X_i)$, strict | The top 3 of the current population, chosen once per iteration. This is the GWO_LN reference semantics. |
| `U` unconditional | $\mathbf X_i\leftarrow\tilde{\mathbf X}_i$ always, if evaluated | A best-so-far archive of the 3 best points ever evaluated, updated with a cascade after each iteration's evaluations (a new best demotes α to β and β to δ). This is Mirjalili et al.'s "three best solutions obtained so far". `[[NEEDS-CHECK: whether the original code cascades; if it does not, record the deviation]]` |

The selection flag therefore bundles the replacement rule with the leader source each reference uses. This is disclosed. The reported error in both modes is the best-so-far error over all evaluated points.

**Common to all cells:**
- the three leaders are fixed during an iteration, so the update is synchronous;
- the candidate is the mean of the three leader-relative points;
- repair is component-wise clipping to the box (§3.2 of the manuscript);
- every random vector is drawn per agent, per leader and per dimension.

**Draw order.** In each iteration, one array $U\sim U(0,1)^{N\times3\times2\times D}$ is drawn in C order from the algorithm stream, with $\mathbf r_1=U[i,L,0]$ and $\mathbf r_2=U[i,L,1]$. The draw count is identical across all flagged cells, which is what makes common random numbers possible (§4). This order differs from the reference code (which draws A1, A2, A3, C1, C2, C3 per agent). The difference is statistically immaterial and is covered by §7.3.

### 3.2 Cells

| Cell id | Schedule | Coupling | Selection | Meaning |
|---|---|---|---|---|
| `GWO` | L0 | 2r | U | Canonical GWO (Mirjalili et al., 2014), the recognizable baseline (M7a) |
| `GWO-g0` | L0 | 2r | G | Canonical GWO with greedy replacement |
| `GWO-g` | L1 | 2r | G | The pilot baseline, "GWO (with greedy replacement)", 1-based linear schedule (m17) |
| `L1-ar-G` | L1 | ar | G | Coupling only |
| `LN-2r-G` | LN | 2r | G | Schedule only |
| `GWO_LN` | LN | ar | G | GWO_LN as defined by the reference code |
| `LC-ar-G` | LC | ar | G | GWO_LN with the $e/E$-only schedule |
| `LN-ar-U` | LN | ar | U | GWO_LN without greedy replacement |

**2×2 ablation (schedule × C, greedy fixed):** `GWO-g`, `L1-ar-G`, `LN-2r-G`, `GWO_LN`.

**Core cells**, run over the full $N$ grid on every suite: the 2×2 ablation plus `GWO`. The other three cells (`GWO-g0`, `LC-ar-G`, `LN-ar-U`) are run over the full grid on the analytical set and at $N=50$ on CEC.

### 3.3 Contrasts

Every attributive contrast differs in exactly one flag.

| Id | Factor | Cell X vs cell Y | Scale | Status |
|---|---|---|---|---|
| K1 | Schedule (at C = 2r, greedy) | `LN-2r-G` vs `GWO-g` | floored error | Confirmatory, H1 |
| K2 | Schedule (at C = ar, greedy) | `GWO_LN` vs `L1-ar-G` | floored error | Secondary |
| K3 | Coupling (at L1, greedy) | `L1-ar-G` vs `GWO-g` | floored error | Confirmatory, H2 |
| K4 | Coupling (at LN, greedy) | `GWO_LN` vs `LN-2r-G` | floored error | Secondary |
| K5 | Schedule × coupling interaction | per run: $[\ell(\texttt{GWO\_LN})-\ell(\texttt{LN-2r-G})]-[\ell(\texttt{L1-ar-G})-\ell(\texttt{GWO-g})]$, with $\ell=\log_{10}$ of the floored error | log error | Confirmatory, H3 |
| K6 | Both components (the pilot contrast) | `GWO_LN` vs `GWO-g` | floored error | Confirmatory, H4. This is a two-factor contrast: it is reported, but not attributed to either component. |
| K7 | Horizon dependence | `GWO_LN` vs `LC-ar-G` | floored error | Confirmatory, H5 |
| K8 | Counter base (degenerate last iteration) | `GWO-g` vs `GWO-g0` | floored error | Secondary |
| K9 | Selection, canonical setting | `GWO-g0` vs `GWO` | floored error | Confirmatory, H6 |
| K10 | Selection, GWO_LN setting | `GWO_LN` vs `LN-ar-U` | floored error | Secondary |
| K11 | Recognizable baseline | `GWO_LN` vs `GWO` | floored error | Descriptive only. It differs in schedule, coupling and selection, so it is **not attributive**. |
| K12 | Condition (origin dependence) | the same cell in C0 vs C2, for `GWO`, `GWO-g` and `GWO_LN` | floored error | Confirmatory, H7 |
| K13 | Condition (position dependence) | the same cell in C1 vs C2 | floored error | Exploratory |

### 3.4 GWO-family comparators (tier C)

Each comparator is implemented in NumPy from its paper's equations and reviewed against the paper (§7.4). The transcribed equations, with the paper's equation numbers, go in Appendix D before implementation starts. The parameters are the authors' defaults. Each comparator has its own algorithm stream (§4) and shares the initial population.

| Comparator | Reference | Change from GWO | NFE per iteration | Open checks |
|---|---|---|---|---|
| mGWO | Mittal et al. (2016) | Nonlinear decay of $a$, believed to be $a=2(1-e^2/E^2)$ | $N$ | `[[NEEDS-CHECK: exact mGWO formula; whether it depends on e/E only]]` |
| IGWO | Long et al. (2018) | Nonlinear control of $a$ plus a modified position update for large-scale problems | $N$, to be confirmed | `[[NEEDS-CHECK: IGWO schedule formula, personal-best term, any extra evaluations]]` |
| I-GWO | Nadimi-Shahraki et al. (2021) | Dimension-learning-based hunting: per wolf, one GWO candidate plus one DLH candidate built from neighbours within radius $\lVert\mathbf X_i-\mathbf X_{\text{GWO}}\rVert$; the better of the two replaces the wolf if it improves | $2N$, so $E=\lceil(B-N)/2N\rceil$ | `[[NEEDS-CHECK: I-GWO selection order and whether both candidates are always evaluated]]` |

The suitelab key "MGWO" refers to a different algorithm and is not used.

**Where they run:**
- CEC 2017 and CEC 2022 at $N=50$;
- analytical conditions C1 and C2 at $N=50$, $D\in\{10,30,50,100\}$;
- the $f_0$ test.

### 3.5 Tier D: state-of-the-art comparators (optional, run last)

| Algorithm | Reference | Defaults (authors') |
|---|---|---|
| L-SHADE | Tanabe & Fukunaga (2014) | Transcribed from the paper in Appendix D (e.g. $N_{\text{init}}=18D$, $H=6$, $p=0.11$, archive rate 2.6, $N_{\min}=4$; verify) |
| jSO | Brest et al. (2017) | Transcribed from the paper (verify) |
| NL-SHADE-RSP | Stanovov et al. (2021) | Transcribed from the paper. Designed for CEC 2021 ($D\le20$); we report that use at $D\ge30$ is outside its tuning range. |
| IPOP-CMA-ES | Hansen & Ostermeier (2001); Auger & Hansen (2005) | $\lambda_0=4+\lfloor3\ln D\rfloor$; the restart rule from Auger & Hansen (2005); $\mathbf m_0$ is the first row of the shared initial population; $\sigma_0=0.3\cdot w$ `[[NEEDS-CHECK: σ0 and stopping/restart criteria in Auger & Hansen 2005]]` |

Rules for tier D:
- **Budget.** Every algorithm stops on the shared NFE counter at the CEC budget. Population-size reduction schedules (L-SHADE, jSO, NL-SHADE-RSP) use MaxFES $=B$ as their horizon.
- **Initial population.** DE-type algorithms take the first $N_{\text{init}}$ rows of the shared initialization block (§4).
- **Unpaired tests.** These algorithms do not share the GWO cells' operator structure or population size, so they are compared with GWO_LN by **unpaired** Wilcoxon rank-sum tests (Wilcoxon, 1945) and Friedman ranks (§6.5).
- **Implementation and validation.** NumPy only. Validation is in §7.4. `[[NEEDS-USER: may pycma and the authors' reference codes be used as test-only oracles for tier D validation? They would never be used in production runs.]]`

---

## 4. Seeding, pairing and random streams

**Root.** `ROOT = 98098850689142673307567299601941258723`, the first 128 bits of SHA-256("GWOLN-protocol-v1"), fixed here. Each stream is `np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy=ROOT, spawn_key=KEY)))`, where `KEY` is a tuple of the integer ids in Appendix A. Python's `hash()` is never used, because it is salted per process.

| Stream (type id) | KEY | Used for | Shared across |
|---|---|---|---|
| init (0) | (0, suite, function, D, run) | One block $U_0\sim U(0,1)^{N_{\max}\times D}$ drawn row-major. The initial population of a box $[\mathbf l',\mathbf u']$ is the first $N$ rows mapped affinely to $\mathbf l'+U_0\odot(\mathbf u'-\mathbf l')$. $N_{\max}=\max(200,\ \text{largest tier-D }N_{\text{init}})$. | All algorithms, all $N$ (nested populations), all conditions C0/C1/C2 (translated) |
| shift (1) | (1, suite, function, D, run) | The target optimum $\mathbf x^*_r$ of §1a (rejection sampling) | All algorithms, conditions C1 and C2 |
| algorithm, flagged cells (2) | (2, suite, function, D, N, run) | All $\mathbf r_1,\mathbf r_2$ draws (§3.1) | **All flagged cells and all conditions:** common random numbers |
| algorithm, comparators (3) | (3, suite, function, D, N, run, algo) | Comparator-internal draws | — |
| objective noise (5) | (5, suite, function, D, run) | $f_0$ values, in evaluation order | All algorithms |
| analysis (4) | (4, analysis-id) | Bootstrap and subsampling (§6, §7.3) | — |

Consequences:
- **Pairing (m10).** For any two flagged cells, run $r$ shares the problem instance (the shift), the initial population and, until their trajectories separate, the random numbers. Pairs are independent across runs, so the paired signed-rank test is valid. Comparators are paired through the instance and the initial population only. The unpaired rank-sum test is reported as a sensitivity check for every confirmatory cell (§6.9).
- **The stream is separate from the initial population.** It is keyed by $N$ because the draw shapes depend on $N$. It does not depend on the condition, so C0 and C2 runs see identical draws and K12 is a pure translation test.
- **Reproducibility.** A run's output depends only on its key and the pinned code and library versions, not on the worker, the order of execution or a restart. Unit test U6 checks this bit for bit.
- **Pinned versions.** Python 3.15.0rc2 and NumPy 2.5.5 (the project `.venv` at drafting time) are recorded at freeze. The Generator's `random()` stream is version-stable for PCG64, but both versions are pinned anyway. `[[NEEDS-USER: confirm that a release-candidate Python is acceptable for production runs, or pin a stable 3.x]]`

---

## 5. Per-run logging and storage

### 5.1 One file per run

**Path:** `runs/<suite>/<condition>/<function_official>/D<D>/N<N>/<cell>/run<rrr>.npz`, inside the repository's data directory (git-ignored; deposited at release, §5.3).

**Format.** A NumPy `.npz` archive with one JSON metadata string and fixed arrays:

| Field | Type | Content |
|---|---|---|
| `meta` (JSON) | str | protocol version and its SHA-256; code git commit; Python, NumPy and SciPy versions; host; the full run key; all seeds (ROOT and each KEY); $B$, $N$, $E$, $k$; flags; start and end UTC; wall time |
| `nfe_used` | int64 | Must equal $B$ |
| `err_raw` | float64 | $f(\mathbf x_{\text{best}})-F^*$, unfloored, possibly negative from rounding |
| `err_floored` | float64 | $\max(\texttt{err\_raw},10^{-8})$ |
| `err_audit` | float64 | The error of $\mathbf x_{\text{best}}$ re-evaluated by the reference oracle (§2.1); a parity check |
| `x_best` | float64[D] | The final best point |
| `dist_opt` | float64 | $\lVert\mathbf x_{\text{best}}-\mathbf x^*\rVert_2$, the minimum over optima (the two DixonPrice optima; for CEC compositions, $\mathbf o_1$). Reported normalized as $\lVert\cdot\rVert_2/(\sqrt D\,\bar w)$, and the normalization is always stated (m19). |
| `dist_origin`, `dist_centre` | float64 | Distance of $\mathbf x_{\text{best}}$ to the origin and to the box centre |
| `origin_in_box` | bool | Whether the origin lies inside the box (C2) |
| `ckpt_frac`, `ckpt_nfe`, `ckpt_err` | float64[15], int64[15], float64[15] | The best-so-far raw error at NFE $=\lceil fB\rceil$ for $f\in\{0^{+},0.01,0.02,0.03,0.05,0.1,0.2,\dots,1.0\}$. $0^{+}$ is the end of initialization. The 14 non-zero fractions are the CEC 2017 recording points. `[[NEEDS-CHECK: CEC 2017 TR recording fractions]]` |
| `hit_nfe` | int64[81] | The first NFE at which the best-so-far error is $\le\tau_j$, for the target ladder $\tau_j=10^{j/5}$, $j=-40,\dots,40$ ($10^{-8}$ to $10^{8}$); $-1$ if never reached. Recorded exactly within batches, in evaluation order. |
| `win_*` | float64[100] each | Over 100 equal windows of the iteration index $e/E$: `win_cand` (candidates evaluated); `win_improve` (fraction of evaluated candidates strictly better than their parent's current value, which is the greedy acceptance rate under G and the improvement rate under U); `win_step` (mean $\lVert\tilde{\mathbf X}_i-\mathbf X_i\rVert_2/\sqrt D$); `win_spread` (the mean over coordinates of the population standard deviation, at the window end); `win_dopt` (the best agent's distance to $\mathbf x^*$ at the window end); `win_dlead_origin` (mean $\lVert\mathbf X_L\rVert_2/\sqrt D$ of the leaders) |
| `final_pos_unit` ($f_0$ only) | float64[D] | The final best point mapped to $[0,1]^D$ |

**Why windows.** The acceptance rate is stored per window rather than per iteration because there are up to $10^5$ iterations per run. Per-iteration logs across about 550k runs would exceed 400 GB. Full per-iteration traces are stored, in the same file under `iter_*`, only for runs $r\in\{0,1,2\}$ of `GWO-g`, `LN-2r-G`, `L1-ar-G` and `GWO_LN` at $N=50$ in C0 and C1. These traces support the figures of the §3.4 mechanism.

### 5.2 Writing and resuming

- **Atomic writes.** Each file is written to `run<rrr>.npz.tmp`, flushed and fsynced, then renamed.
- **Resume rule.** On start, the runner enumerates the job list from the design tables (§8). It skips a key only if the final file exists, loads, has `nfe_used == B`, and carries the same protocol hash and code commit. Anything else is re-run, and stale `.tmp` files are deleted.
- **Never mix code versions.** If the code commit changes after a bug fix (§10), every run of the affected families is re-run, and runs from the old commit are moved to `runs_superseded/`.
- **Consolidation.** A consolidation script writes one long-format table (`suite, condition, function_official, function_opfunu, D, N, cell, run, seed keys, B, nfe_used, err_raw, err_floored, err_audit, dist_*`, plus checkpoint and target columns in long form) as CSV and Parquet. Analysis reads only this table.
- **Storage estimate.** About 4–8 KB per run file (dominated by `x_best` at large $D$ and the windows). About $5.5\times10^5$ runs come to about 3–5 GB, plus about 1 GB of per-iteration traces.

### 5.3 Release (M8)

- A git tag and commit hash are given in the paper.
- The per-run archive and consolidated tables, the analysis scripts and the ledger script are deposited with a DOI. `[[NEEDS-USER: deposit venue and account (e.g. Zenodo)]]`
- The paper carries a data and code availability statement.
- The reference implementation of `gwo_flagged`, about 80 lines of NumPy, is printed in the supplement.

---

## 6. Statistics (all fixed in advance)

Every quantity is computed from per-run records. Implementation: SciPy (pinned version) for the distributions, plus the project's own code where stated, which is validated in U11.

### 6.1 Pre-processing

- The test variable is $e_f=\max(e_{\text{raw}},10^{-8})$, floored **before** any test, rank or effect size (M2.3).
- Floored values tie exactly, so the pilot's post-hoc tie rule 1 and its "agree within $10^{-12}$" rule are unnecessary and not used.
- The distance analyses (H8) use $\log_{10}$ of the normalized `dist_opt`, floored at $10^{-12}$.

### 6.2 Per-cell paired test

**Unit.** A *cell* is one contrast × suite × condition × $N$ × $D$ × function, with $n$ paired runs (51, or 30 for CEC 2022).

**Test.** Two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) on $d_r=e_{f,X,r}-e_{f,Y,r}$. K5 uses the per-run interaction contrast on the $\log_{10}$ scale instead.

**Mechanics:**
- zero differences are discarded (Wilcoxon's method; SciPy `zero_method="wilcox"`);
- tied $|d_r|$ get mid-ranks;
- the $p$-value is taken from the **exact conditional permutation distribution** of $W^+$ given the observed absolute mid-ranks. It is computed by dynamic programming over doubled integer ranks, which is exact for any $n\le51$ with or without ties. There is no continuity correction and no normal approximation.
- **If all $d_r=0$:** the cell is "=" with no test, and it is counted as "untested-equal".

**Within-$D$ correction.** Holm (Holm, 1979) within each $D$, across the functions of the suite and condition, for that contrast and $N$. The family sizes are $m=11$ (analytical), $m=29$ (CEC 2017) and $m=12$ (CEC 2022). α $=0.05$.

### 6.3 Effect size

**Definition.** $\hat A_{12}$ (Vargha & Delaney, 2000) on floored errors: $\hat A_{12}=P(e_X<e_Y)+\tfrac12P(e_X=e_Y)$ over all $n\times n$ pairs. $\hat A_{12}>0.5$ means X tends to have the lower error.

**Thresholds** (Vargha & Delaney, 2000), on $|\hat A_{12}-0.5|$:

| $\lvert\hat A_{12}-0.5\rvert$ | Magnitude |
|---|---|
| $<0.06$ | negligible |
| $<0.14$ | small |
| $<0.21$ | medium |
| $\ge0.21$ | large |

**Confidence interval.** A 95% percentile bootstrap: 2000 resamples of run indices, paired, using the analysis stream. `[[NEEDS-REF: bootstrap percentile CI]]`

**Paired companion.** The fraction of runs with $d_r<0$ is reported next to $\hat A_{12}$, because $\hat A_{12}$ ignores pairing.

### 6.4 Direction and the tie rule

**Choice: the direction comes from the median of the paired differences**, $\tilde d=\operatorname{median}_r d_r$, not from $\hat A_{12}$.

Justification:
- The test is paired, and $\tilde d$ is a paired location estimate: "in the typical run, X has lower or higher error than Y".
- $\hat A_{12}$ is an unpaired stochastic-superiority measure. It can point against a significant paired test when the pairing carries the signal, which is exactly what common random numbers create here.
- The difference of means, used in the pilot, is rejected because heavy tails dominate it (M2.4).

**Labels** (from X's side):
- "+" if the Holm-adjusted $p<0.05$ and $\tilde d<0$;
- "−" if the Holm-adjusted $p<0.05$ and $\tilde d>0$;
- "=" otherwise.

**Edge cases:**
Here $R^+$ and $R^-$ are the sums of the ranks of the positive and negative $d_r$. Since $d_r=e_X-e_Y$, X having lower error corresponds to $\tilde d<0$ and $R^+<R^-$.

- **$\tilde d=0$ with $p<0.05$.** This can happen when more than half the pairs tie at the floor. The direction then comes from the test's own statistic: "+" iff $R^+<R^-$, "−" iff $R^+>R^-$. The cell is flagged `dir_fallback`.
- **Discordance.** A cell with $p<0.05$ and $\tilde d\ne0$ is discordant iff $\operatorname{sign}(\tilde d)\ne\operatorname{sign}(R^+-R^-)$. It is labelled "=" and flagged `discordant`, and discordant cells are counted and listed.
- **Effect size never sets the label.** $\hat A_{12}$ is reported beside every label. A significant cell with negligible $\hat A_{12}$ is shown as such, but its label is not changed.

### 6.5 Multi-algorithm comparisons (per suite, per $D$, never pooled)

| Set | Cells | Where |
|---|---|---|
| S-GWO | `GWO`, `GWO-g`, `GWO_LN`, mGWO, IGWO, I-GWO | CEC 2017, CEC 2022, analytical C1 at $N=50$ |
| S-abl | `GWO-g`, `L1-ar-G`, `LN-2r-G`, `GWO_LN` | All suites at $N=50$; descriptive. The planned contrasts of §6.2 are the inference. |
| S-SOTA | `GWO_LN`, `GWO`, L-SHADE, jSO, NL-SHADE-RSP, IPOP-CMA-ES | CEC 2017 and CEC 2022 (tier D) |

**Method:**
- Blocks are functions. An algorithm's value in a block is its **median** floored error over runs, which is robust to the heavy tails noted in m8. The mean-based ranking is a pre-specified sensitivity analysis.
- Ties get average ranks.
- Friedman test (Friedman, 1937, 1940) with the Iman–Davenport correction (Iman & Davenport, 1980).
- Post-hoc: Holm-corrected comparisons of every algorithm against the control `GWO_LN`, using $z=(R_i-R_0)/\sqrt{k(k+1)/(6n)}$ (García et al., 2009; Derrac et al., 2011).
- All-pairs Nemenyi and CD diagrams are used only if a reference is added. Otherwise mean ranks are plotted with Holm-vs-control marks. `[[NEEDS-REF: Nemenyi post-hoc / Demšar-style CD diagram]]`
- Functions are a fixed, hand-picked set, so the Friedman $p$-values are reported as nominal and describe these functions only (m11).

### 6.6 Anytime analysis (ECDF and ERT)

- **ERT.** For function $f$, dimension $D$, cell $X$ and target $\tau$: $\mathrm{ERT}=\sum_r \text{NFE}_r(\tau)\,/\,\#\{r:\text{hit}\}$, where $\text{NFE}_r(\tau)$ is `hit_nfe` if the target was hit and $B$ otherwise (Hansen et al., 2020, 2022). ERT is infinite when no run hits.
- **Runtime ECDF.** For each $D$ and each cell, the fraction of (function, run, target) triples hit by NFE $/D$, on a log axis. Aggregation is over functions within a $D$ and within a function class:
  - CEC 2017: unimodal F1 and F3; simple multimodal F4–F10; hybrid F11–F20; composition F21–F30;
  - CEC 2022: F1; F2–F5; F6–F8; F9–F12.
  
  It is never aggregated across $D$.
- **Analytical set.** ECDFs per condition. C0 is never aggregated with C1 or C2.
- **Median curves.** Median error with an IQR band at the 15 checkpoints, per function and $D$ (m8). Means are not plotted.
- **Status.** The anytime analyses are pre-specified and descriptive, with no anytime hypothesis test. They make the comparison across $N$ (budget split) independent of a single final budget (M4).

### 6.7 Primary outcome and confirmatory hypotheses

**Primary outcome.** The floored final error $e_f$ at $B$, per cell.

**Primary setting.** $N=50$. The primary suites are **CEC 2017** ($D=10,30,50,100$) and the **analytical set in condition C1** ($D=10,30,50,100$). That gives 8 families (suite × $D$) per hypothesis for H1–H6.

**Confirmatory hypotheses.** Each states a two-sided null. The authors' expected direction, where they have one, is recorded in the next column and does not change the test.

| H | Question | Contrast / statistic | Families | Expected direction (recorded, not tested) |
|---|---|---|---|---|
| H1 | Does the ln-schedule change final error relative to the linear schedule, with C and selection fixed? | K1, per cell (§6.2) | 8 (CEC 2017 × 4 $D$; C1 × 4 $D$) | None `[[NEEDS-USER: the authors' a-priori motivation for the ln-schedule, verbatim, which may fix a direction here]]` |
| H2 | Does coupling C to $a$ change final error, with the schedule fixed? | K3 | 8 | §3.4 predicts larger late residuals on shifted functions, so higher error for `L1-ar-G` when runs converge |
| H3 | Do schedule and coupling interact? | K5 (log scale) | 8 | None |
| H4 | Does GWO_LN differ from the pilot baseline on shifted, rotated or randomly shifted problems? | K6 | 8 | None. This tests whether the pilot contrast holds without origin-centred functions. |
| H5 | Does the horizon dependence of LN matter? | K7 | 8 | None |
| H6 | Does greedy replacement change final error in canonical GWO? | K9 | 8 | None |
| H7 | Are the GWO-type cells origin-dependent? | K12 (C0 vs C2) for `GWO`, `GWO-g` and `GWO_LN`, on the 11 analytical functions | 12 (3 cells × 4 $D$), $m=11$ | Yes for all three, from the $(\mathbf C-1)\odot\mathbf X_L$ term (§3.1 of the manuscript) |
| H8 | Does the §3.4 late-residual mechanism predict the shifted-problem gap? | See below | See below | See Appendix B |

**H8 in full.** It uses analytical condition C1 and the normalized distance to the optimum.

*Eligible cells.* A cell (contrast, function, $D$, $N$) is eligible if both arms have median normalized `dist_opt` $<10^{-3}$, i.e. both converged near the global optimum, where the late-step mechanism governs the final distance. The contrasts are K1 (schedule only), K3 (coupling only) and K6 (both).

- **H8a (direction).** At $N=50$, for each eligible (contrast, function, $D$) cell: a two-sided signed-rank test (§6.2 mechanics) on the per-run contrast $\log_{10}(\text{dist}_X/\text{dist}_Y)$.
  - **Effect size.** $\hat A_{12}$ is undefined for this one-sample contrast. The effect size is the median per-run log ratio together with the fraction of runs with a positive log ratio. The same applies to K5.
  - **Cell verdicts.** Reported with Holm within $D$, where the family is all eligible (contrast, function) cells at that $D$.
  - **Test statistic.** $p_{H8a}=\min(1,\,M_a\cdot\min p)$, where $M_a$ is the number of eligible cells.
  - **Prediction.** A ratio $>1$ (median log ratio $>0$) for all three contrasts. Appendix B gives the predicted ratios: about 7.6–9.9 for K1, 2.00 for K3 and 15–20 for K6 at $N=50$.
- **H8b (horizon trend).** For K1 and K6, the predicted ratio rises with $E$, i.e. falls with $N$ at fixed $D$ (Appendix B).
  - For each (contrast, function, $D$) that is eligible at both $N=10$ and $N=200$, compute $s=\operatorname{sign}\bigl(\log R_{\text{obs}}(N{=}10)-\log R_{\text{obs}}(N{=}200)\bigr)$, where $R_{\text{obs}}$ is the ratio of median distances.
  - $p_{H8b}$ is the two-sided sign test on the count of $s>0$ against $s<0$ (Derrac et al., 2011). The prediction is a majority of $s>0$.
- **H8 $p$-value.** $p_{H8}=\min\bigl(1,\,2\min(p_{H8a},p_{H8b})\bigr)$. It enters the Holm step across H1–H8 like the others.
- **Reading a rejection.** If H8 is rejected, §9 decides between "supported" and "contradicted" by direction:
  - *contradicted* if any Holm-significant H8a cell, or a significant H8b, goes against the prediction;
  - *supported* otherwise.
- **Not testable.** If fewer than 3 cells are eligible for H8a, H8 is declared not testable, not "not supported". It is then dropped from the Holm step, which uses $k=7$.
- **Threat to validity.** Eligibility depends on the outcome: both arms must converge. This rule is pre-registered, but it restricts H8 to cells where the late-phase mechanism can operate. Non-eligible cells are listed, and the paper states the restriction.
- **Calibration table (descriptive, always reported).** Observed against predicted $\log_{10}$ ratio for every eligible cell over the full $N$ grid.

**Decision rule per hypothesis.**
- **Cell verdicts.** Per-cell "+/=/−" verdicts are reported per family with Holm within $D$ (§6.2). They say *where* an effect appears.
- **Hypothesis-level $p$.** $p_{H}$ = Bonferroni over all cells of all of H's families: $p_H=\min(1,\ M_H\cdot\min p)$, where $M_H$ is the number of cells. For H8, $p_H$ is as defined above.
- **Rejection.** H1…H8 are then corrected by Holm across the 8 hypotheses at α $=0.05$. A hypothesis is **rejected** if its Holm-adjusted $p_H<0.05$.
- **What a rejection supports.** Only "the factor changes final error on at least one function in at least one family". The *pattern* of +/=/− and $\hat A_{12}$ across families is reported descriptively, and §9 lists what may be said about it.

### 6.8 Exploratory and secondary analyses (pre-specified, not confirmatory)

These are reported in full, labelled "exploratory" or "secondary", with no claim of error control across them:
1. All confirmatory contrasts at $N\ne50$ (the budget-split axis of M4), with a heatmap of the median $\log_{10}$ error ratio over $N\times D$ per contrast (m8).
2. The secondary contrasts K2, K4, K8, K10, and K11 (descriptive).
3. CEC 2022, every contrast.
4. Analytical C0 (labelled as a centre-bias diagnostic, M1) and C2. K13 (position dependence).
5. The high-$D$ extension at $D=300$.
6. Set S-GWO and the comparator ranks; S-SOTA (tier D).
7. The structural-bias test (§1d).
8. Mechanism logs:
   - `win_improve` trajectories per cell and condition; the late-phase acceptance (last 10% of iterations) compared between C0 and C1;
   - `win_step / win_spread` (step-to-spread ratio) late in the run, which is the direct observable of §3.4;
   - `win_dlead_origin`.
9. The ECDF and ERT analyses of §6.6.

### 6.9 Multiplicity across suites and regimes, and sensitivity analyses

- **Inside the confirmatory set.** FWER is controlled by Holm within $D$ for cell verdicts (the project rule), and by Bonferroni-within-H plus Holm-across-H for hypothesis decisions (§6.7).
- **Across suites, conditions and $N$ outside the confirmatory set.** No correction is applied. The analyses are exploratory, and a single significant cell never supports a claim. Only patterns that recur across $D$ or suites are described.
- **Pre-specified sensitivity analyses,** reported in the supplement for every confirmatory cell:
  1. global Holm over all confirmatory cells together (referee §5.3);
  2. the unpaired rank-sum test (Wilcoxon, 1945) instead of the signed-rank test (m10);
  3. the signed-rank test on $\log_{10}e_f$ instead of $e_f$;
  4. Friedman on means instead of medians.

  For each, the number of verdicts that change is reported.
- **Optional.** A Bayesian signed-rank test with a ROPE is offered only if the reference is added. `[[NEEDS-REF: Benavoli et al. 2017 JMLR, only if wanted]]`

### 6.10 Reporting formats

- **Per function and $D$:** Best / Mean ± Std / Median of $e_f$, and the success rate ($e_{\text{raw}}\le10^{-8}$).
- **Per family:** the +/=/− counts, with origin-centred C0 counts in a separate diagnostic table (M1).
- **Figures:** $\hat A_{12}$ tables, boxplots, median convergence curves with IQR bands, ECDFs, mean-rank plots, and the $N\times D$ heatmaps of median log-ratio.
- **Convergence overlays:** one overlay per function of the convergence curves against NFE across the $N$ grid (m8).
- **Excluded:** no classification-style metric (project rule 8).

---

## 7. Validation before production (gates)

Production starts only after V1–V6 pass. Each gate's output is a report under `docs/experiments/validation/`, written when the gate runs, and its pass or fail is logged in the deviations log (§10).

### 7.1 V1: unit tests (pytest, in CI)

| Id | Test | Pass criterion |
|---|---|---|
| U1 | Exact NFE | For every cell and comparator and for $(B,N)\in\{(10^5,50),(1003,10),(1000,7),(50{,}010,10)\}$: `nfe_used == B`; the initial population counted; no evaluation after $B$; the truncated last iteration evaluates in agent order |
| U2 | Schedules | LN and L1 reproduce, as exact integers, the ledger's 36 schedule counts `X-schedule-E{10,50,100,500,1000,5000}-{gwoln,gwo}-a-lt{1,0.5,0.1}` (Table 2 of Section 3). LN reproduces Table 1 of Section 3 to 2 dp, including $a(1)=1.59$ and $a_{\max}=1.47$ at $E=10$. L0 has $a(1)=2$ and $a(E)=2/E$. **LC equals LN exactly for all $e$ when $E=1000$.** |
| U3 | $f(\mathbf x^*)$ equals the bias | Analytical: $\lvert f(\mathbf x^*)\rvert\le10^{-12}$ for each function in C0, C1 and C2 over 100 random shift seeds and every $D$; both DixonPrice optima; ShiftedAckley. CEC: $\lvert f(\mathbf x^*)-F^*\rvert\le10^{-8}$, where $\mathbf x^*=\mathbf o$ for F1–F20 and $\mathbf o_1$ for compositions. **Documented exceptions** (e.g. Schwefel-type constants, CEC 2022 F9) must equal opfunu's own value at $\mathbf x^*$ to $10^{-10}$ relative; they are listed in a table with their residual, and the residual is stated in the paper. |
| U4 | CEC mapping | Our official F$k$ uses the data index that V2a selects: $k$ if V2a passes, opfunu's default index otherwise (§1b). $F^*=100k$ for official numbering (CEC 2017). The mapping table of §1b is asserted in code. The error is computed from the instance's own $F^*$. Requesting official F2 raises an error. |
| U5 | Repair and box | Every evaluated point lies in the box, in all conditions |
| U6 | Seeding | Nested initial populations ($N=10$ rows = the first 10 rows at $N=200$). Identical initial populations across cells. C2 initial population = C0's + $\mathbf o_r$. Bit-identical run file arrays when a key is re-run in a different worker or order. |
| U7 | Selection semantics | Strict `<` under G (an equal-fitness candidate is rejected); the archive cascades under U; leaders are fixed within an iteration |
| U8 | Draw shapes | $\mathbf r_1,\mathbf r_2$ are drawn per agent × leader × dimension (no scalar broadcasting) |
| U9 | Translation machinery | With a **test-only** C ≡ 1 variant (translation-invariant apart from clipping) in a box large enough that clipping never triggers: the C2 trajectory equals the C0 trajectory $+\mathbf o_r$ to $10^{-9}$ relative for 50 iterations under common random numbers. The variant is never used in production. |
| U10 | Resume | Kill and restart mid-batch: the final files are identical to an uninterrupted run, and no `.tmp` file remains |
| U11 | Statistics code | The DP signed-rank $p$ equals SciPy's exact $p$ on tie-free data ($n\le25$) to $10^{-12}$. The Holm and $\hat A_{12}$ implementations reproduce hand-computed examples. The Friedman/Iman–Davenport code reproduces a worked example from Derrac et al. (2011). |

### 7.2 V2: vectorized benchmark parity with opfunu

- **V2a (data provenance).** SHA-256 of every opfunu `data_2017` and `data_2022` file against the official competition packages. The result decides the §1b mapping. `[[NEEDS-CHECK]]`
- **V2b (values).** For every function and every $D$ (analytical $\{10,30,50,100,300\}$; CEC 2017 $\{10,30,50,100\}$; CEC 2022 $\{10,20\}$), 1000 points are drawn from a validation stream:
  - 500 uniform in the box;
  - 200 at $\mathbf x^*+10^{-3}w\,\mathbf z$ with $\mathbf z\sim N(0,I)$, clipped;
  - 200 on faces and corners;
  - 100 at $\mathbf x^*$ plus or minus a few ulp.

  The reference is opfunu 2026.0, instantiated with the data files V2a selects for CEC 2017 (official-index overrides if V2a passes, opfunu's defaults otherwise), and the pilot formulas for Sphere, Rastrigin and Rosenbrock.
  - **Pass:** $\lvert f_{\text{vec}}-f_{\text{ref}}\rvert\le10^{-9}+10^{-10}\lvert f_{\text{ref}}-F^*\rvert$ at every point. The absolute part is set below the $10^{-8}$ floor, so parity is exact where it matters.
  - **During production:** `err_audit` repeats this check on the final point of every run. A mismatch above the tolerance invalidates the run's family until it is explained.
- **V2c (timing calibration).** The per-evaluation cost of the vectorized kernels at each $(D, N)$, used to update §8 before production.

### 7.3 V3: pilot reproduction by the new runner

**Configuration.** Pilot semantics are replicated exactly:
- $B=50{,}010$, $N=10$, $E=5000$;
- the `GWO-g` (L1, 1-based, last iteration executed) and `GWO_LN` cells;
- condition C0 (unshifted pilot functions with the pilot's boxes, and ShiftedAckley with $\mathbf o=10\cdot\mathbf 1$);
- functions Rastrigin, Alpine01, Zacharov and ShiftedAckley, at $D\in\{30,300\}$;
- **200 runs** per cell, i.e. 16 cells (2 algorithms × 4 functions × 2 $D$).

**Reference.** The pilot's `Err_Median`, `Err_Mean` and `Success_Rate_%` from `tables/cec_50k_dims_5000-10.xlsx`, sheet Detailed Metrics. Floors are applied as follows:
- the pilot median is floored as $\max(\text{median},10^{-8})$, and the subsample medians are computed on floored per-run values;
- success rates ($e\le10^{-8}$) need no floor;
- means are compared unfloored.

**Criterion.** For each cell, draw 10,000 subsamples of 30 runs without replacement from the 200 new runs (analysis stream) and form the subsampling distribution of the 30-run median, success rate and mean.
- **Primary checks** (32: median and success rate × 16 cells). Each passes if the pilot value lies inside the central 95% interval.
- **Gate V3 passes if** at most 3 of the 32 primary checks fail **and** no primary value lies outside the central 99.9% interval.
- **Secondary.** The mean is checked in the same way, and its failures are reported but do not block. For each (function, $D$), the direction of the pilot's Holm label is compared with the new median-difference direction and reported.
- **On failure.** Production waits until the discrepancy is explained, e.g. by a pilot framework default. The explanation is logged.

### 7.4 V4: comparator review

1. **Transcription.** Each GWO-family and tier-D algorithm's equations are transcribed into Appendix D, with page and equation numbers and default parameters, *before* coding.
2. **Code review.** An independent reviewer (the math-kinematic advisor role) checks the code against the transcription line by line. The checklist is that of `.agents/skills/metaheuristics-cec/references/implementation.md` §3: NFE per iteration, bounds, a single generator, draw shapes, leader timing, selection, schedule edge cases, and origin-dependent terms.
3. **Behavioural check.** Each GWO-family comparator is run on one or two of its paper's own test settings (function, $D$, $N$, iterations). Our mean error must be within one order of magnitude of the published value, or the discrepancy is explained in writing.
4. **Tier D.** The published CEC 2017 results of jSO (Brest et al., 2017) at $D=10$ and $30$ are reproduced: for at least 80% of functions the published mean must lie within the 99% interval of our 51-run mean, or both must be below $10^{-8}$. This needs V2a to pass. `[[NEEDS-CHECK: availability of published per-function tables for L-SHADE and NL-SHADE-RSP on CEC 2017/2022]]`

### 7.5 V5: analysis dry run

The complete analysis pipeline (§6) runs on synthetic per-run data with known effects (a null and a shifted alternative) and on the V3 data. Nothing is run on production data. The pipeline is then frozen with its commit hash.

### 7.6 V6: freeze

The protocol is frozen with all `[[NEEDS-USER]]` items resolved (§10).

---

## 8. Compute estimate and run order

**Hardware.** 16 cores. 14 single-threaded worker processes; 2 cores are kept free. Each worker sets `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` so that BLAS calls in the CEC rotations do not oversubscribe.

**Cost model.** The model is $t_{\text{run}}=E\,c_0+B\,(c_1D+c_e)$.
- **$c_0$ and $c_1$ (measured).** A microbenchmark of the vectorized GWO iteration on this machine (Python 3.15.0rc2, NumPy 2.5.5, 2026-12-04) gives:
  - $c_0\approx50\,\mu$s per-iteration overhead;
  - $c_1\approx0.06\,\mu$s per coordinate per candidate, for the random draws and the update arithmetic.
- **$c_e$ (assumed).** The function evaluation is taken as $1\,\mu$s (analytical) or $2\,\mu$s (CEC) per evaluation, the user's 1–2 µs figure. A high scenario multiplies $c_e$ by 2.5, for composition functions that perform up to 10 $D\times D$ rotations.
- **What dominates.** At $D\ge50$ the optimizer's own arithmetic ($c_1D$, e.g. $6\,\mu$s at $D=100$) costs more than the function evaluation. The estimate is provisional and is re-measured in V2c.
- **Comparators.** I-GWO is costed at 2× (DLH distances). Tier D is costed at 3× (assumed).

| Tier | Block | Runs | Total NFE | CPU-h (base) | CPU-h (high) | Wall-h, 14 workers (base / high) |
|---|---|---:|---:|---:|---:|---:|
| 0 | V3 pilot cross-check: 2 cells × 4 fn × $D\in\{30,300\}$ × 200 runs, $B=50{,}010$ | 3,200 | 1.60e8 | 1 | 1 | 0.1 / 0.1 |
| 1 | A1 analytical core: 8 cells × 34 (function, condition) × $D\in\{10,30,50,100\}$ × 5 $N$ × 51 | 277,440 | 1.32e11 | 260 | 315 | 18.6 / 22.5 |
| 1 | A2 analytical, $D=300$: 5 core cells × 34 × $N=50$ × 51 | 8,670 | 2.60e10 | 144 | 155 | 10.3 / 11.1 |
| 1 | A3 structural bias $f_0$: 11 algorithms × 3 boxes × $D=30$ × 100 | 3,300 | 9.90e8 | 1 | 1 | 0.1 / 0.1 |
| 2 | CEC 2017, flagged: 5 core cells × 5 $N$ + 3 cells × $N=50$; 29 fn × 4 $D$ × 51 | 165,648 | 7.87e10 | 175 | 241 | 12.5 / 17.2 |
| 2 | CEC 2022, flagged: same scheme; 12 fn × $D\in\{10,20\}$ × 30 | 20,160 | 1.21e10 | 16 | 26 | 1.2 / 1.9 |
| 3 | GWO family (mGWO, IGWO, I-GWO at 2×) on analytical C1/C2, $N=50$ × 51 | 17,952 | 8.53e9 | 15 | 18 | 1.1 / 1.3 |
| 3 | GWO family on CEC 2017, $N=50$ × 51 | 23,664 | 1.12e10 | 23 | 32 | 1.6 / 2.3 |
| 3 | GWO family on CEC 2022, $N=50$ × 30 | 2,880 | 1.73e9 | 2 | 3 | 0.1 / 0.2 |
| 4 (opt.) | Tier D on CEC 2017 (×3 cost assumed) | 23,664 | 1.12e10 | 68 | 96 | 4.9 / 6.9 |
| 4 (opt.) | Tier D on CEC 2022 | 2,880 | 1.73e9 | 6 | 10 | 0.4 / 0.7 |
| | **Total** | **549,458** | **2.84e11** | **711** | **900** | **≈ 51 / 64** |

How the rows are derived:
- **NFE arithmetic.** For example, CEC 2017 per algorithm and run: $29\times10^4\times(10+30+50+100)=5.51\times10^7$; times 51 runs this is $2.81\times10^9$ per algorithm configuration.
- **Run counts.** Rows count runs as cells × (function, condition) pairs × $D$ × $N$ × runs. The comparator rows count I-GWO twice to reflect its cost.
- **Comparison with opfunu.** For contrast, calling opfunu directly at 2.6–10 ms per evaluation would cost about $6\times10^4$–$2\times10^5$ CPU-h for the CEC 2017 flagged block alone ($7.87\times10^{10}$ NFE). That is why the vectorized reimplementation, validated in V2, is required.

**Run order.**
1. **Tier 0.** V1 unit tests, V2 parity and timing, V3 pilot cross-check, V5 analysis dry run, then the **freeze** (§10).
2. **Tier 1 (analytical).** First the confirmatory slice (C1, $N=50$, all 8 cells), then C0 and C2 at $N=50$ (needed for H7), then the rest of the $N$ grid (needed for H8b), then A2 ($D=300$), then A3 ($f_0$).
3. **Tier 2 (CEC, flagged cells).** CEC 2017 at $N=50$ (confirmatory), then the CEC 2017 $N$ grid, then CEC 2022.
4. **Tier 3 (GWO-family comparators).** Starts once V4 items 1–3 have passed. The code review can run in parallel with tier 1.
5. **Tier 4 (optional SOTA).** Only after V4 item 4 has passed.

Within a tier, jobs are scheduled longest first. Analysis of a tier begins only when the tier is complete and the consolidation script reports no invalid or missing runs.

---

## 9. What the paper will claim under each outcome

Shared wording rules:
- **Lead with what is measured.** Use "lower or higher final error", "changes", "no detectable difference at this budget". Never "outperforms", "superior" or "better algorithm".
- **Absence of evidence.** "Not rejected" is written as "no detectable difference under this protocol", not "equivalent".
- **Scope.** Every claim is scoped to its suite, its $D$ and $N=50$, unless it is a pre-specified exploratory pattern, which is labelled as such.
- **Placement.** Origin-centred (C0) results are discussed only in the bias section.

| H | If rejected, with "+" for X predominating | If rejected, with "−" predominating | If rejected, with mixed signs | If not rejected |
|---|---|---|---|---|
| H1 (schedule) | "Replacing the linear schedule by LN, with all else fixed, lowers final error on [k] of [m] functions at D=…; effect sizes …" | The same sentence with "raises" | "The schedule changes final error in both directions depending on function class [list]; the sign tracks [class / D]" (exploratory reading) | "With all else fixed, we detect no effect of the schedule on final error at N=50" |
| H2 (coupling) | Analogous, about coupling | Analogous; if consistent with H8, "as the §3.4 residual analysis predicts" | Analogous | "Coupling C to a has no detectable effect at this budget; the §3.4 term is analytically present but does not show in final error" |
| H3 (interaction) | "The effect of the schedule depends on the coupling (interaction on the log scale) at …" | Same as the + column (the sign of an interaction is reported, not judged) | Same | "Schedule and coupling act approximately additively on the log-error scale" |
| H4 (GWO_LN vs pilot baseline) | "On shifted/rotated problems GWO_LN reaches lower final error than GWO (with greedy replacement) on …; attribution follows H1–H3" | "… higher final error …; the pilot's short-run advantages do not carry over" | "Direction depends on function class and D" | "On shifted/rotated problems the pilot contrast is not detectable at N=50; the pilot's differences were confined to origin-centred or unconverged cells" |
| H5 (horizon) | "The horizon dependence of the ln-schedule has a measurable effect: …" | Same as the + column | Same | "Freezing the schedule's shape at E_ref=1000 changes nothing detectable; the E-dependence derived in §3.3 is an algebraic property without measurable consequence here" |
| H6 (selection) | "Greedy replacement changes canonical GWO's final error …" | Same as the + column | Same | "No detectable effect of greedy replacement in canonical GWO at this budget" |
| H7 (origin) | "Errors differ between C0 and its exact translation C2 for [cells]; the update is measurably origin-dependent, and origin-centred results are not evidence of search quality for these cells" | Same as the + column | Same | "No detectable origin dependence under this budget; the pilot's centred/shifted gap is then attributed to [position relative to the box (from K13), budget, or D] — exploratory" |
| H8 (mechanism) | Supported: "The §3.4 residual analysis correctly predicts the direction [and the horizon trend] of the final-distance gap" | Contradicted: "The residual analysis does not predict the observed direction; §3.4 is retained as algebra only" | — | Not testable (too few eligible cells): "Too few runs converged for the mechanism test; reported descriptively" |

**Comparators and SOTA (secondary).**
- The paper states mean ranks and Holm-vs-control results per $D$, and "where the gap to [algorithm] is largest or smallest by function class".
- The abstract and conclusions do not use the words "competitive" or "state of the art" unless tier D was run and GWO_LN's mean rank is not significantly worse than the best algorithm at that $D$. Even then the claim is scoped to that $D$.

**Pilot.** Reported as a pilot, with its own caveats, and never used to raise or lower a confirmatory conclusion.

---

## 10. Deviations policy

1. **Freeze.**
   - The protocol is frozen after V1–V5 pass and all `[[NEEDS-USER]]` items are resolved.
   - At freeze, the version moves from `1.0-draft` to `1.0`, a signed git tag `protocol-v1.0` is created, and the SHA-256 of this file and the analysis-code commit are recorded in `docs/experiments/deviations.md`. That file is created at freeze.
   - `[[NEEDS-USER: where the freeze is timestamped externally (e.g. OSF registration, Zenodo deposit of the protocol, or signed tag only)]]`
2. **Logging.** Every change after the freeze gets one entry in `deviations.md` with:
   - the date (UTC);
   - the protocol section;
   - the old and new text;
   - the reason;
   - who decided;
   - whether any production results of the affected families had been seen at the time (`results_seen: yes/no`);
   - which analyses are affected.
3. **Classes of deviation.**
   - **(a) Bug fix in algorithm or benchmark code.** The code version is bumped and every run of every affected family is re-run (§5.2). The confirmatory status is kept if `results_seen: no`. Otherwise the fix is still made, and the paper reports both the fact and its date.
   - **(b) Change to a design or analysis choice after results were seen.** The affected analyses are reported as exploratory, and the original pre-registered analysis is still reported.
   - **(c) Infeasibility (compute, a reference that cannot be obtained).** The reduced design is documented. Confirmatory hypotheses that lose a family are tested on the remaining families with the Bonferroni factor reduced accordingly, and this is stated.
4. **No silent changes.** The paper's methods section cites the protocol version and lists every deviation in a table.

---

## 11. Open items

**NEEDS-USER:**
1. The authors' a-priori motivation for the ln-schedule $a=2(1-(e/E)^{\ln\max(e,2)})$, verbatim. The authors designed it before testing, but the text is not available. It must be recorded before the freeze, because it decides whether H1 and H5 carry an expected direction, and it answers M5.
2. `[[NEEDS-USER: provenance and selection history]]`: who proposed GWO_LN, and whether it was chosen from the sibling variants in the same source directory (schedule, cosine, DE-hybrid and weighted-leader versions) after preliminary runs (M5, referee question 1).
3. Whether pycma and the authors' reference codes may serve as test-only oracles for tier D validation (§3.5, §7.4).
4. External timestamp for the freeze (§10).
5. The data and code deposit venue and account (§5.3).
6. Whether a Python release candidate (3.15.0rc2) is acceptable for production, or a stable version must be pinned (§4).
7. `[[NEEDS-USER: scope of ENOPPY and CEC 2014]]`: whether ENOPPY engineering problems and CEC 2014, both requested by the collaborator (AUDIO_REVIEW_NOTES), are in scope. They are out of scope in this draft. `[[NEEDS-REF: ENOPPY]]` if added.

**NEEDS-REF:**
- Kolmogorov–Smirnov test (§1d);
- bootstrap percentile CI (§6.3);
- Nemenyi / CD diagram (§6.5), if wanted;
- Benavoli et al. (2017) (§6.9), if wanted;
- Vermetten et al. (2022) BIAS toolbox (§1d), if wanted.

**NEEDS-CHECK:**
- the official CEC 2017 data checksums against opfunu (§1b, V2a);
- the CEC 2017 recording fractions;
- the CEC 2022 biases and F9's attainable minimum;
- Mirjalili et al.'s 0-based counter and archive cascade;
- the mGWO, IGWO and I-GWO equations and their NFE per iteration;
- IPOP-CMA-ES $\sigma_0$ and the restart rule;
- the tier-D default parameters;
- the availability of published per-function CEC 2017/2022 tables for L-SHADE and NL-SHADE-RSP (§7.4 item 4);
- the pilot's opfunu version and XinSheYang01 bounds.

---

## 12. Referee-concern checklist

| Concern | What the referee asked | Where this protocol answers it |
|---|---|---|
| **M1** centre/origin bias | Random shifts in two bound variants; the $f_0$ test; CEC 2017/2022; no origin-centred cells in headline counts | §1a (C0/C1/C2, C2 as an exact translation of C0), §1d ($f_0$ with three boxes), §1b–1c, H7 (§6.7), §6.10 (C0 in a separate diagnostic table), §0.3 A-i (X_Err_Mean from the pilot) |
| **M2** auditability and statistics | Per-run data; floor before testing; no post-hoc tie rule; direction not from the mean; $\hat A_{12}$ with CIs; no defective exporter fields | §0.2.1, §5 (per-run files, audit errors), §6.1 (floor first), §6.2 (exact DP signed-rank, all-zero rule), §6.4 (median of paired differences), §6.3 ($\hat A_{12}$ + bootstrap CI), §0.3 ("pre-registered" never applied to pilot rules) |
| **M3** no ablation | The 2×2 schedule × C with greedy fixed; canonical non-greedy GWO; an $e/E$-only control; a 0-based linear control; acceptance-rate logging; test §3.4 quantitatively | §3.1–3.3 (flags, cells, contrasts K1–K10), LC definition (§3.1), `GWO-g0` / K8, `win_improve` (§5.1), H1–H3, H5, H8 with predicted ratios (Appendix B) |
| **M4** confounded splits | Exactly equal budgets; a practical $N$ range; budget scaled with $D$; anytime analysis; no extreme splits as headline | §2.1–2.2 (hard counter, truncation rule), §2.3 ($N\in\{10,\dots,200\}$, $B=10^4D$), §6.6 (ECDF/ERT from exact first-hit NFE), §6.8.1 ($N$-grid heatmaps), §2.3 (pilot extremes kept as a stress test only) |
| **M5** provenance and motivation | Provenance, rationale, selection history; component-level framing | §11 NEEDS-USER 1–2 (must be resolved before the freeze); §6.7 records expected directions before the runs; H5 and H8 give the component-level, transferable questions |
| **M6** XinSheYang01 and "divergence" | Treat the noisy minimum like Quartic's; verify bounds; drop it or re-evaluate without noise | §1a (both noisy functions dropped, with reasons), §0.3 A-ii and A-iv (12-function pilot count; bounds check), §1a wording rule ("non-convergence", never "divergence") |
| **M7** comparators | Canonical GWO and mGWO (TELO); IGWO and I-GWO; SOTA for TEVC | `GWO` cell (§3.2), §3.4 (mGWO, IGWO, I-GWO from their papers, validated in §7.4), §3.5 tier D, §6.5 (S-GWO and S-SOTA sets) |
| **M8** reproducibility | Self-contained implementation; pinned versions; no uncounted evaluations; data deposit; availability statement | §0.2.6 (NumPy only), §2.1 (no probe evaluation), §4 (versions pinned, deterministic keys), §5.2–5.3 (atomic files, resume, deposit, statement), §7 (validation gates) |
| m6 "same budget" | — | §2.2 (exactly equal $B$) |
| m8 figure plan | — | §6.6 and §6.10 (medians with IQR, $N\times D$ log-ratio heatmaps, convergence overlays across $N$, no mean curves) |
| m10 pairing | — | §4 (shared instance, initial population and common random numbers), §6.9.2 (rank-sum sensitivity analysis) |
| m11 sign tests nominal | — | §0.3 A-iii, §6.5 (nominal Friedman $p$), §6.7 H8b (sign test pre-registered with a stated scope) |
| m12 Friedman with $k=2$ | — | Friedman is used only for $k\ge4$ sets (§6.5); two-arm comparisons use paired tests |
| m14 ledger "pre-registered" wording | — | §0.3 |
| m15 open checks (mGWO/IGWO $e/E$, Mirjalili pseudocode) | — | §3.1 and §3.4 NEEDS-CHECK, closed by the Appendix D transcription (§7.4) |
| m17 "canonical" naming | — | §3.2 (`GWO-g` = "linear schedule, 1-based, greedy"; `GWO` = canonical, used only for L0/2r/U) |
| m19 X_Err normalization | — | §5.1 (`dist_opt` normalization stated), §0.3 A-i |
| m20 related-work references | — | §11 NEEDS-REF |
| Tier A (writing and stored data) | — | §0.3 (A-i to A-iv on pilot data only). The writing items are outside this protocol's scope. |
| Tier B (cheap new runs) | — | Tier 1 of §8: A1, A2, A3 with H1–H8 |
| Tier C (CEC and GWO family) | — | Tiers 2–3 of §8; §1b–1c; §3.4 |
| Tier D (SOTA, optional) | — | Tier 4 of §8; §3.5; §7.4 item 4 |

---

## Appendix A: integer identifiers for seeding keys

- **Suite:** analytical = 1, CEC 2017 = 2, CEC 2022 = 3, structural bias = 4, pilot cross-check = 5.
- **Function ids:**
  - CEC: the official number;
  - analytical, in this order: Ackley01 = 1, Alpine01 = 2, ChungReynolds = 3, Csendes = 4, DixonPrice = 5, Griewank = 6, Rastrigin = 7, Rosenbrock = 8, Salomon = 9, Sphere = 10, Zacharov = 11, ShiftedAckley = 12;
  - $f_0$ boxes: B-a = 1, B-b = 2, B-c = 3.
- **Comparator algo ids:** mGWO = 1, IGWO = 2, I-GWO = 3, L-SHADE = 11, jSO = 12, NL-SHADE-RSP = 13, IPOP-CMA-ES = 14.
- **Run indices:** 0-based.

## Appendix B: predicted late-residual ratios (§3.4 of the manuscript)

**How the ratios are computed.** Pure algebra from Eqs. (4) and (10) of Section 3, evaluated at $e=E-1$. The expected per-coordinate residual magnitude is $\tfrac a2\,\mathbb E\lvert C-1\rvert\,\lvert x^*_j\rvert$, with $\mathbb E\lvert C-1\rvert=\tfrac12$ for $C\sim U(0,2)$ and $(1+(c-1)^2)/(2c)$ or $1-c/2$ for $C\sim U(0,c)$. Each ratio is taken against `GWO-g`.

**Check against the referee.** The computation reproduces the referee's numbers for the pilot horizons: 17.0, 13.7, 12.2, 8.6, 7.0 and 3.3 at $E=5000$, 1000, 500, 100, 50 and 10.

**What the ratios are.** Predictions for H8. They are not results and are computed before any run.

| Suite | $D$ | $N$ | $E$ | K1 schedule only (`LN-2r-G`/`GWO-g`) | K3 coupling only (`L1-ar-G`/`GWO-g`) | K6 combined (`GWO_LN`/`GWO-g`) |
|---|---:|---:|---:|---:|---:|---:|
| CEC 2017 / analytical | 10 | 10 | 9,999 | 9.21 | 2.00 | 18.40 |
| | 10 | 20 | 4,999 | 8.51 | 2.00 | 16.99 |
| | 10 | 50 | 1,999 | 7.59 | 2.00 | 15.12 |
| | 10 | 100 | 999 | 6.89 | 2.00 | 13.68 |
| | 10 | 200 | 499 | 6.18 | 2.00 | 12.20 |
| | 30 | 10 | 29,999 | 10.31 | 2.00 | 20.61 |
| | 30 | 20 | 14,999 | 9.61 | 2.00 | 19.21 |
| | 30 | 50 | 5,999 | 8.69 | 2.00 | 17.36 |
| | 30 | 100 | 2,999 | 8.00 | 2.00 | 15.95 |
| | 30 | 200 | 1,499 | 7.30 | 2.00 | 14.52 |
| | 50 | 10 | 49,999 | 10.82 | 2.00 | 21.63 |
| | 50 | 20 | 24,999 | 10.12 | 2.00 | 20.24 |
| | 50 | 50 | 9,999 | 9.21 | 2.00 | 18.40 |
| | 50 | 100 | 4,999 | 8.51 | 2.00 | 16.99 |
| | 50 | 200 | 2,499 | 7.81 | 2.00 | 15.58 |
| | 100 | 10 | 99,999 | 11.51 | 2.00 | 23.02 |
| | 100 | 20 | 49,999 | 10.82 | 2.00 | 21.63 |
| | 100 | 50 | 19,999 | 9.90 | 2.00 | 19.79 |
| | 100 | 100 | 9,999 | 9.21 | 2.00 | 18.40 |
| | 100 | 200 | 4,999 | 8.51 | 2.00 | 16.99 |
| CEC 2022 | 10 | 10 / 20 / 50 / 100 / 200 | 19,999 / 9,999 / 3,999 / 1,999 / 999 | 9.90 / 9.21 / 8.29 / 7.59 / 6.89 | 2.00 | 19.79 / 18.40 / 16.54 / 15.12 / 13.68 |
| CEC 2022 | 20 | 10 / 20 / 50 / 100 / 200 | 99,999 / 49,999 / 19,999 / 9,999 / 4,999 | 11.51 / 10.82 / 9.90 / 9.21 / 8.51 | 2.00 | 23.02 / 21.63 / 19.79 / 18.40 / 16.99 |

**What the table implies.**
- K3 predicts a constant ratio of 2. So H8b applies only to K1 and K6, whose predicted ratios rise slowly with $E$ (roughly as $\ln E$).
- The prediction concerns late step scale. It is expected to govern the final distance only in converged cells, hence the eligibility rule of H8.

## Appendix C: per-run file schema

The authoritative field list is §5.1. The JSON `meta` keys are `protocol_version`, `protocol_sha256`, `code_commit`, `python`, `numpy`, `scipy`, `host`, `suite`, `condition`, `function_official`, `function_opfunu`, `D`, `N`, `cell`, `algo_id`, `run`, `keys` (each stream's spawn key), `B`, `E`, `k`, `flags`, `utc_start`, `utc_end` and `wall_s`.

## Appendix D: comparator transcriptions

To be filled before implementation (§7.4 item 1). For each algorithm: the equations, with paper and equation numbers; the default parameters; NFE per iteration; the bound handling; and the selection rule.

<!--
Assumptions made in drafting (for the auditor):
- Analytical runs use 51 runs (not the pilot's 30) to match CEC 2017 power; the pilot cross-check uses 200 new runs against the pilot's 30-run aggregates.
- Primary N = 50 and primary analytical condition C1 are advisor choices, justified in §2.3 and §1a; they can be changed only before freeze.
- E_ref = 1000 for the LC control is an advisor choice (§3.1).
- Timing constants c0, c1 were measured by a micro-benchmark of a vectorized GWO iteration (not an experiment); c_e is the user's stated 1–2 µs, with a ×2.5 high scenario.
- The CEC 2017 data-file mapping inconsistency was found by inspecting opfunu 2026.0 constructor defaults (F22017 loads shift_data_2/M_2_D; F202017 loads shift_data_21/M_21_D; shift_data_20 has 1 row, shift_data_21..30 have 10 rows). Whether opfunu's files are the official files is unverified (V2a).
-->
