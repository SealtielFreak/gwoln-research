## 3. GWO and LCGWO

LCGWO stands for *Log-Cauchy GWO*: the name takes two of its operators, the logarithmic schedule of $a$ and the Cauchy sampling of the success memory. The code and the run data keep the algorithm's earlier internal name, `ILSMGWO`, and the ablation variants keep the prefix `ILSM-` (shown here as `LC-`); both names refer to the same algorithm.

This section states both algorithms as they were run, then the properties of LCGWO that the experiments probe: translation invariance, the schedule and the memory. Where an experiment's setting differs from a textbook description, the setting stated here is the one used.

### 3.1 Notation

The objective is $f:\mathbb{R}^D \to \mathbb{R}$, minimized over the box $B = \prod_{d=1}^{D}[lb_d, ub_d]$. The population has $N$ members $x_i^t \in B$ and the run has $E$ epochs. The initial population is evaluated in the first epoch, so the budget is exactly $N E$ evaluations, and the move is applied for updates $t = 1, \dots, T$ with $T = E - 1$. At update $t$ the three members with the lowest objective values, ties broken by index, are the leaders $X_1, X_2, X_3$. For member $i$, leader $j \in \{1,2,3\}$ and coordinate $d$, $r_{1,ijd}$ and $r_{2,ijd}$ are independent draws from $U(0,1)$. Operations on vectors act coordinate by coordinate, and $\operatorname{clip}$ projects onto $B$. A candidate $x_i'$ replaces its parent only if $f(x_i') < f(x_i)$ (strict greedy replacement); otherwise the parent is kept. We write $\Delta_i = f(x_i) - f(x_i') > 0$ for the gain of a member whose candidate was accepted.

### 3.2 GWO (with greedy replacement)

GWO (with greedy replacement) is run with the schedule and move

$$a_t = 2 - \frac{2t}{T}, \qquad A_{ijd} = a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 2\, r_{2,ijd}, \tag{3}$$

$$Y_{ijd} = X_{jd} - A_{ijd}\,\bigl\lvert C_{ijd} X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{4}$$

The schedule reaches $a_T = 0$ at the last update, and $A$ and $C$ are drawn independently for every leader and coordinate. The only deviation from the update in Mirjalili et al. (2014) that we introduce is the greedy replacement and the horizon $T = E - 1$, which matches the budget accounting above.

### 3.3 LCGWO

LCGWO has the same skeleton: initialization uniform on $B$, three leaders, a mean of three pulls, clipping, strict greedy replacement. It differs in the schedule, the distance term and the scale factors. At update $t$,

$$a_t = 2\Bigl(1 - \bigl(t/T\bigr)^{\ln(t+1)}\Bigr). \tag{5}$$

The time $t$ is the absolute update index, not a fraction of $T$, so the shape of the curve depends on $T$ (Section 3.5). A memory $M_f \in (0,1]^H$ of $H = 6$ slots, all initialized at 0.5, holds past successful values of a scale factor, and a write pointer $k_w$ starts at slot 1. For member $i$ a slot $k_i$ is drawn uniformly from $\{1,\dots,H\}$, and two independent values

$$f_{A,i},\ f_{C,i} \sim \operatorname{randc}\bigl(M_f[k_i]\bigr) \tag{6}$$

are drawn, where $\operatorname{randc}(\mu)$ is a Cauchy distribution with location $\mu$ and scale 0.1, redrawn while the value is negative and capped at 1. Both values use the same slot. For every leader $j$ and coordinate $d$,

$$A_{ijd} = 2 f_{A,i}\, a_t\,(2 r_{1,ijd} - 1), \qquad C_{ijd} = 4 f_{C,i}\, r_{2,ijd}, \tag{7}$$

$$Y_{ijd} = X_{jd} - A_{ijd}\,C_{ijd}\,\bigl\lvert X_{jd} - x_{id}\bigr\rvert, \qquad x_i' = \operatorname{clip}\Bigl(\tfrac{1}{3}\sum_{j=1}^{3} Y_{ij}\Bigr). \tag{8}$$

Let $S$ be the set of members whose candidates were accepted. If $S$ is not empty, the weights are $w_i = \Delta_i / \sum_{l \in S} \Delta_l$ for $i \in S$, or equal weights $1/\lvert S\rvert$ if that sum is not finite. The values $f_{A,i}$ and $f_{C,i}$ of the members of $S$ are pooled into one sample of $2\lvert S\rvert$ values, each carrying weight $w_i/2$, and the memory is updated with their weighted Lehmer mean:

$$M_f[k_w] \leftarrow \frac{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i}^2 + f_{C,i}^2\bigr)}{\sum_{i \in S}\tfrac{w_i}{2}\,\bigl(f_{A,i} + f_{C,i}\bigr)}, \qquad k_w \leftarrow (k_w \bmod H) + 1, \tag{9}$$

and only if the denominator is positive. If $S$ is empty, or the denominator is not positive, neither the memory nor the pointer changes. The slot that is written is the pointer $k_w$, which is unrelated to the slots $k_i$ that were sampled.

In operator terms, LCGWO is a mean of three leader pulls in which each pull is scaled by a distance, a schedule that sets the amplitude of one factor, and a success-history memory that sets the scale of two factors. A single memory serves both $f_A$ and $f_C$, so it cannot represent different best values for the two. With $f_{A,i} = f_{C,i} = 0.5$, $A$ and $C$ in Equation (7) have the same distributions as in Equation (3). The move is still not GWO's, because the distance term differs: $A\,C\,\lvert X_j - x\rvert$ against $A\,\lvert C X_j - x\rvert$. The ablation variants of Section 4 use this identity, each changing one component: Cauchy sampling around 0.5 without memory updates, $f = 0.5$ fixed, and the linear schedule of Equation (3) in place of Equation (5). The memory is the one used in SHADE and L-SHADE (Tanabe & Fukunaga, 2013, 2014): a circular array of $H$ slots, one random slot per individual, truncated Cauchy sampling taken from JADE [[NEEDS-REF: JADE, Zhang & Sanderson 2009]], and a weighted Lehmer mean over successes with weights proportional to the gain. LCGWO applies it to scale factors of a leader-pull move instead of to the mutation factor and crossover rate of differential evolution.

### 3.4 Translation invariance and the residual step

Consider two problems, $f$ on a box $B$ and $g(z) = f(z - o)$ on the box $B + o$, for a fixed vector $o$. Run LCGWO on both with the same random-number stream. The trajectories correspond, $z_i^t = x_i^t + o$ for every member and update, provided that all of the following hold:

- the bounds are shifted with the problem, so the box is $B + o$;
- the initial population is drawn uniformly on the shifted box, by the same affine map of the same uniform draws;
- clipping is to the shifted box;
- $A$, $C$, $f_A$, $f_C$ and the slot choices are drawn independently of positions, which is true of Equations (6) and (7);
- arithmetic is exact. In floating point the trajectories agree up to rounding and need not agree bit for bit.

The argument is by induction on $t$. Suppose $z_i^t = x_i^t + o$. Then $g(z_i^t) = f(x_i^t)$, so the ranking, the leaders (those of $g$ are those of $f$ plus $o$) and every acceptance decision coincide, and so do the gains $\Delta_i$ and therefore the memory update of Equation (9), which uses only gains and scale factors. In the move, $(X_{jd} + o_d) - (x_{id} + o_d) = X_{jd} - x_{id}$, so the distance term is unchanged, and with equal $A$ and $C$ the candidate of Equation (8) satisfies $Y_{ij}^{(g)} = Y_{ij}^{(f)} + o$. The mean of the pulls shifts by $o$, clipping to $B + o$ commutes with the shift, and the claim holds at $t + 1$.

The same argument shows invariance to positive per-coordinate scaling $z_d = s_d x_d$, $s_d > 0$, when the bounds are scaled the same way: the distance in each coordinate scales by $s_d$, and so do the leaders and the clipping bounds. GWO's move has this property as well, because $\lvert C\,s_d X_{jd} - s_d x_{id}\rvert = s_d\,\lvert C X_{jd} - x_{id}\rvert$, so scaling invariance is not an advantage of LCGWO. Neither move is invariant to rotation, because the absolute value in Equations (4) and (8) acts on each coordinate separately and a rotation mixes coordinates. The two moves differ in translation. GWO's move in Equation (4) is not translation-invariant: under the same shift, $C(X_{jd} + o_d) - (x_{id} + o_d) = C X_{jd} - x_{id} + (C - 1)o_d$, which adds a term that depends on the random $C$ and on $o$.

The two moves differ most sharply when a member coincides with a leader. With $x = X_j$, the step of GWO is $A\,\lvert (C - 1)X_j\rvert$ and leaves a residual of size proportional to $\lvert X_{jd}\rvert$, which vanishes in a coordinate only when the leader's coordinate is zero or $C = 1$. The step of LCGWO is $A\,C\,\lvert X_j - x\rvert = 0$ exactly, for every leader position. This is the property the move is meant to give: a search that does not favor optima at the origin. It also means that a member at a leader does not move from that leader's pull, which may matter late in the run (Section 7 discusses it as a candidate explanation, not a result). This residual-step account is stated here once and referred to elsewhere.

The shifted suite of Section 4 does not move the bounds, so it tests sensitivity to where the optimum lies and not this invariance. We show invariance analytically only.

### 3.5 The schedule

![Control parameter $a$ against the normalized update index $t/T$ for LCGWO, Equation (5), at four horizons ($T = 9, 99, 999, 4999$, corresponding to 10, 100, 1000 and 5000 epochs), and the linear schedule of GWO (with greedy replacement), Equation (3). Both reach $a = 0$ at $t = T$.](figures/fig_schedule.png){width=100%}

Equation (5) is evaluated at integer $t$, with $t/T$ raised to a power that grows with the absolute index $t$, so the curve is not a single function of $t/T$ (Figure 1). For long horizons, $a$ stays close to 2 over most of the run and drops late, and the drop concentrates in the last fraction of the updates as $T$ grows. For short horizons the curve is lower from the start and it is not monotone. At $T = 9$ the traced value of $a$ is 1.564 <!-- L:trace:ILSM-full:10x5000:0:a --> in the first fifth of the run and 1.590 <!-- L:trace:ILSM-full:10x5000:1:a --> in the second, so $a$ first rises and then falls to zero at $t = T$. The linear schedule is the same for every $T$ when plotted against $t/T$ and decreases monotonically. We describe this shape and give no rationale for the exponent $\ln(t+1)$ beyond this: it keeps $a > 0$ at $t = 1$, which an exponent proportional to $\ln t$ would not, and that is all we use it for. The comparison of the two schedules, with and without memory, is a contrast in Section 6.

### 3.6 The memory

The memory of Equation (9) changes the effective scale of $A$ and $C$ during the run. Because $f_A$ multiplies the amplitude of $A$ and $f_C$ multiplies $C$, a value near 1 doubles both factors' ranges relative to GWO's, and a value near 0 shrinks them. A slot is written only after an epoch with at least one accepted candidate, so late in a run in which few candidates are accepted the memory changes rarely. Since the pointer advances only on a write, the $H$ slots hold the values of the most recent $H$ epochs that had successes.

Two mechanisms push the sampled factors above 0.5 even when no selection acts. The first is the weighted Lehmer mean in Equation (9), which is at least as large as the weighted arithmetic mean of the same values, with equality only when all values are equal. This is a property of the estimator and it holds with no selection signal: if the members of $S$ were chosen at random and independently of their $f$ values, the written value would still tend to exceed the average of the sampled values. The second is the truncation of randc, which redraws negative values and caps at 1, so the sampled mean exceeds its location. In LC-noUpd, whose location stays at 0.5 and which has no selection of values at all, the mean sampled $f_A$ in the last fifth at 5000 × 10 is 0.534 <!-- L:trace:ILSM-noUpd:5000x10:4:mean_fA -->. Part of any rise of $M_f$ or of the sampled factors over a run may therefore reflect these two sources of upward drift and not learning. No control without selection was run, and we return to this in Section 7.

### 3.7 Pseudocode and cost per epoch

```
Algorithm 1. GWO (with greedy replacement)
Input: f, bounds B, N, E.  T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate.
for t = 1..T:
    X_1, X_2, X_3 <- the three best members (ties by index)
    a <- 2 - 2t/T
    for each member i, leader j, coordinate d:
        A <- a(2 r1 - 1);  C <- 2 r2
        Y_ij,d <- X_j,d - A * |C X_j,d - x_i,d|
    x_i' <- clip(mean_j Y_ij);  evaluate x_i'
    if f(x_i') < f(x_i): x_i <- x_i'
```

```
Algorithm 2. LCGWO
Input: f, bounds B, N, E, H = 6.  T <- E - 1.
Initialize x_1..x_N uniformly on B; evaluate.  M_f[1..H] <- 0.5;  k_w <- 1
for t = 1..T:
    X_1, X_2, X_3 <- the three best members (ties by index)
    a <- 2 (1 - (t/T)^ln(t+1))
    for each member i:
        draw slot k_i uniformly;  fA_i, fC_i <- randc(M_f[k_i]) (two draws)
        for each leader j, coordinate d:
            A <- 2 fA_i a (2 r1 - 1);  C <- 4 fC_i r2
            Y_ij,d <- X_j,d - A * C * |X_j,d - x_i,d|
        x_i' <- clip(mean_j Y_ij);  evaluate x_i'
    S <- {i : f(x_i') < f(x_i)};  replace those parents
    if S nonempty:
        w_i <- gain_i / sum_S gain  (equal weights if the sum is not finite)
        pool {fA_i, fC_i : i in S} with weights w_i / 2
        if sum(weights * f) > 0:
            M_f[k_w] <- sum(weights * f^2) / sum(weights * f)
            k_w <- k_w mod H + 1
```

Both algorithms evaluate $N$ candidates per epoch. The move costs $O(N D)$ per epoch for three leaders, and the ranking costs $O(N \log N)$. The two algorithms draw the same number of uniform variates per epoch, $2 \cdot 3 N D$. LCGWO also draws $2N$ values from randc, with an expected small number of redraws per negative value, and does an $O(N)$ memory update with an $O(H)$ memory. The extra work does not depend on $D$ beyond the move itself. On the objective's cost, the mean runtime per run is a descriptive quantity: for the shifted suite at 10 × 5000 it is 0.5907 s for LCGWO <!-- L:runtime:ILSMGWO:shifted:10x5000 --> and 0.5877 s <!-- L:runtime:GWO:shifted:10x5000 --> for GWO (with greedy replacement), and at 5000 × 10 it is 2.5106 s <!-- L:runtime:ILSMGWO:shifted:5000x10 --> and 2.0629 s <!-- L:runtime:GWO:shifted:5000x10 -->. These times include the objective's evaluation and depend on the machine, so we use them only to show that the per-epoch overhead is small relative to evaluation at short epoch counts and is visible when the number of epochs is large and the population small.

### 3.8 Relation to other GWO variants

Many variants change GWO's schedule. Mittal et al. (2016) replace the linear decrease of $a$ with an exponential one, and Long et al. (2018) use a nonlinear convergence factor for large-scale problems. Equation (5) belongs to this family: it changes the shape of $a_t$ and, unlike those schedules, has a shape that depends on $T$. Nadimi-Shahraki et al. (2021) add a dimension-learning-based hunting step to the leader-pull move, which changes how candidates are generated and not the coefficient distributions. The reviews by Faris et al. (2018) and Makhadmeh et al. (2024) catalog these and other modifications. LCGWO differs in the distance term of the move, which is the source of its translation invariance, and in the parameter memory, which has no counterpart in the variants above as far as we know (the survey caveat of Section 2.1 applies). Whether the combination is distinct enough to matter is the question of the experiments. In the spirit of Camacho Villalón et al. (2020) and Camacho-Villalón et al. (2022, 2026), we state it as a composition of operators: a distance-proportional step, a scheduled amplitude and a success-history scale.

<!-- Open markers and assumptions:
- [[NEEDS-REF: JADE, Zhang & Sanderson 2009]] (truncated Cauchy sampling).
- The "no counterpart" statement in 3.8 is a hedge that points to the single survey-check marker in Section 2.1.
- Equation numbers (3)-(9) continue from the Introduction's (1)-(2); Section 4 has (10). Figure 1 is the schedule figure.
- Ledger ids used: runtime:* (four values in 3.7, v4 means of Runtime_s per run), trace:ILSM-full:10x5000:0:a and :1:a (phase-averaged a at T = 9), trace:ILSM-noUpd:5000x10:4:mean_fA.
- Code check: BRIEF and code agree. The code's docstring and the sweep's GWO match the BRIEF (strict greedy via child_f < parent_f; stable argsort for ties; the write pointer is independent of the sampled slots). Two small points the code fixes and BRIEF does not say: (a) the memory is written at the pointer, not at a sampled slot; (b) when the gain sum is not finite or not positive, equal weights are used, so "not finite" is narrower than the code, which also uses equal weights when the sum is 0 (impossible under strict improvement, so the rules coincide in practice).
- The sweep's GWO overrides gwo.py's schedule with T = E - 1, and the sweep's version is the one described.
- The non-monotone shape at T = 9 is given by the two traced phase values; the intermediate update values are not in the ledger and are not printed.
- The ln(t+1) remark is from the code comment; no further rationale is given.
- The scaling identity for GWO is algebra under scaled bounds and a uniform initialization; no ledger value.
- The "expected small number of redraws" in randc is stated qualitatively.
- "Overhead small relative to evaluation at short epoch counts" interprets the four runtime ids; QA to check against the other runtime means in the ledger.
-->
