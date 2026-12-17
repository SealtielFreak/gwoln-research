## 3. Canonical GWO and GWO_LN

This section fixes the notation, states the canonical Grey Wolf Optimizer (GWO) and the variant we study, GWO_LN, and analyzes the control schedule of GWO_LN algebraically. Nothing here is an experimental result. The schedule values in Table 1 follow from the closed-form expression for $a$, and we report them because they constrain how the results in Section 5 can be read.

Throughout, $f:\mathbb{R}^D \to \mathbb{R}$ is minimized over the box $[\mathbf{l}, \mathbf{u}]$, the population has $N$ agents $\mathbf{X}_1, \dots, \mathbf{X}_N$, and the run lasts $E$ iterations indexed $e = 1, \dots, E$. The operator $\odot$ is the component-wise product, $|\cdot|$ is applied component-wise, and every random vector $\mathbf{r} \sim U(0,1)^D$ is drawn independently per agent, per leader and per call.

### 3.1 Canonical GWO

GWO (Mirjalili et al., 2014) ranks the population by fitness and takes the three best agents as leaders, written $\mathbf{X}_\alpha$, $\mathbf{X}_\beta$ and $\mathbf{X}_\delta$ in the original notation. Each agent $\mathbf{X}$ builds one candidate per leader $L \in \{\alpha, \beta, \delta\}$:

$$
\mathbf{D}_L = \left| \mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} \right|, \qquad
\mathbf{X}'_L = \mathbf{X}_L - \mathbf{A}_L \odot \mathbf{D}_L, \tag{1}
$$

$$
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = 2\,\mathbf{r}_2, \tag{2}
$$

and moves to the mean of the three candidates,

$$
\mathbf{X}(e+1) = \tfrac{1}{3}\left(\mathbf{X}'_\alpha + \mathbf{X}'_\beta + \mathbf{X}'_\delta\right). \tag{3}
$$

The scalar $a$ decreases linearly from 2 to 0, $a(e) = 2 - 2e/E$. It sets the scale of the step: each coordinate of $\mathbf{A}_L$ is uniform on $[-a, a]$, so for $a > 1$ the probability that $|A_{L,j}| > 1$ is $(a-1)/a$, and for $a \le 1$ it is zero. The original paper associates $|A| > 1$ with moves away from the leaders and $|A| < 1$ with moves toward them. That reading holds per coordinate and in distribution only, and we use step scale rather than "exploration" and "exploitation" as the operational quantity. The factor $\mathbf{C}_L$ is uniform on $[0, 2]^D$ with $\mathbb{E}[C_{L,j}] = 1$ throughout the run, so it randomly rescales each leader coordinate before the distance in (1) is taken.

Each iteration evaluates every new position once, so canonical GWO costs $N$ function evaluations (NFE) per iteration plus $N$ for the initial population.

The term $\mathbf{C}_L \odot \mathbf{X}_L$ matters for the analysis below. Writing $\mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} = (\mathbf{X}_L - \mathbf{X}) + (\mathbf{C}_L - 1) \odot \mathbf{X}_L$ shows that the distance in (1) contains a component proportional to the leader's coordinates themselves, that is, to its distance from the origin. The update is therefore not invariant to translation of the search space, and its behavior near an optimum at $\mathbf{0}$ differs from its behavior near a shifted optimum. With $\mathbf{C}_L \equiv 1$ the second term would vanish and the update would be translation-invariant apart from clipping. Niu et al. (2019) show that GWO's performance degrades when the optimum is moved away from the origin; the decomposition above is one mechanism in the update that produces such a dependence. Kůdela (2022) documents the wider benchmarking problem it creates: methods with a bias toward the center of the domain look strong on suites whose optima sit there. This is why the experiments give priority to the shifted function (Section 4), and it is also the lens through which we examine GWO_LN in Section 3.4.

The original description moves every agent to (3) unconditionally and keeps the three best solutions obtained so far as leaders (Mirjalili et al., 2014). It states that $a$ decreases linearly from 2 to 0, but its pseudocode does not fix the first value of the iteration counter. In our implementation, which is 1-based, $a(e) = 2 - 2e/E$, from $2 - 2/E$ at $e = 1$ to $0$ at $e = E$. This shared 1-based counter is the source of the degenerate last iteration discussed in Section 3.3. The GWO baseline used in our experiments also differs on selection: it replaces each agent by its candidate only when the candidate is better, the same strict per-agent greedy rule GWO_LN uses (Section 3.2). Its schedule and $\mathbf{C}_L = 2\mathbf{r}_2$ are canonical. The experimental comparison between GWO and GWO_LN therefore isolates two changes, the schedule of $a$ and the coupling of $\mathbf{C}$ to $a$, and does not test greedy selection. We refer to this baseline as GWO throughout; it is canonical GWO with per-agent greedy replacement added.

### 3.2 GWO_LN as implemented

GWO_LN keeps the three-leader structure, the candidate equations (1) and the averaging (3). It changes two things relative to canonical GWO and, like our baseline, adds greedy replacement. The description below follows the implementation in the suitelab code base, which we treat as the definition of the algorithm.

The schedule at iteration $e$ (1-based) is

$$
t(e) = \left(\frac{e}{E}\right)^{\ln(\max(e,\,2))}, \qquad a(e) = 2\,\bigl(1 - t(e)\bigr). \tag{4}
$$

The module's docstring writes the exponent as $\ln e$. The code clamps it to $\ln(\max(e,2))$, which matters only at $e = 1$: with $\ln 1 = 0$ the docstring form would give $t = 1$ and $a = 0$ in the first iteration, while the code gives $t(1) = (1/E)^{\ln 2}$. We use the code's form everywhere.

For each agent and each leader, the coefficients are

$$
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = a\,\mathbf{r}_2. \tag{5}
$$

$\mathbf{A}_L$ has the canonical form. $\mathbf{C}_L$ is now uniform on $[0, a]^D$ instead of $[0, 2]^D$, so $\mathbb{E}[C_{L,j}] = a/2$ and $\mathbf{C}_L$ shrinks with the schedule. At $a = 2$ the two definitions coincide; since $a > 1.9$ throughout the first half of the run when $E \ge 500$ (Table 1), they are close in distribution then.

**What the coupling is meant to do, and what it gives up.** Our aim was to give $\mathbf{C}$ a part in the control of exploration and exploitation. In the original GWO, $\mathbf{C}$ is independent of the iteration: $C_{L,j} > 1$, which increases the weight of the leader's coordinate in the distance term, has probability $1/2$ from the first iteration to the last. This is deliberate. Mirjalili et al. (2014) require $\mathbf{C}$ to stay random "to emphasize exploration not only during initial iterations but also final iterations" (p. 51), and describe it as helpful against stagnation in local optima. With $C_{L,j}$ uniform on $[0, a]$ this changes. For $a > 1$,

$$\Pr\bigl(C_{L,j} > 1\bigr) = \Pr\bigl(|A_{L,j}| > 1\bigr) = 1 - \frac{1}{a},$$

and for $a \le 1$ both probabilities are zero. The two coefficients therefore enter and leave their exploratory range together, under the single parameter $a$. The price is that $\mathbf{C}$ no longer supplies exploration once $a$ has fallen below 1, which is the property the original design kept on purpose. How long that late phase lasts depends on the schedule: under (4) it is the last 8–30% of the iterations in our regimes, against half of them under a linear decrease (Section 3.3). The coupling also affects the dependence on the origin (Section 3.4). Our experiments change the schedule and the coupling together, so they cannot show whether giving $\mathbf{C}$ this role helps or hurts.

The leaders are the three best agents of the current population, identified once at the start of the iteration and held fixed while all $N$ candidates are generated, so the update is synchronous. Agent $i$ forms $\mathbf{X}'_\alpha, \mathbf{X}'_\beta, \mathbf{X}'_\delta$ by (1) with the coefficients (5), averages them by (3), and clips the result component-wise to $[\mathbf{l}, \mathbf{u}]$:

$$
\tilde{\mathbf{X}}_i = \min\!\bigl(\max\bigl(\tfrac{1}{3}(\mathbf{X}'_\alpha + \mathbf{X}'_\beta + \mathbf{X}'_\delta),\, \mathbf{l}\bigr),\, \mathbf{u}\bigr). \tag{6}
$$

After all candidates are evaluated, each agent is compared with its own candidate only:

$$
\mathbf{X}_i \leftarrow
\begin{cases}
\tilde{\mathbf{X}}_i & \text{if } f(\tilde{\mathbf{X}}_i) < f(\mathbf{X}_i),\\
\mathbf{X}_i & \text{otherwise.}
\end{cases} \tag{7}
$$

This is one-to-one replacement of the kind used in differential evolution (Storn & Price, 1997). It makes every agent's fitness non-increasing over the run, so the leaders are always the three best of the agents' personal-best positions (the same holds for the GWO baseline), and it costs no extra evaluations. Ties are not accepted: a candidate of equal fitness is discarded.

### 3.3 Analysis of the schedule

For $e \ge 2$, (4) can be written $\ln t(e) = \ln e \,(\ln e - \ln E)$. As a function of $\ln e$ this is a parabola with its minimum at $\ln e = \tfrac{1}{2}\ln E$, that is, at $e^\ast = \sqrt{E}$. The schedule is therefore not monotone. It rises from $a(2)$ to a peak at $e \approx \sqrt{E}$,

$$
a_{\max} = 2\left(1 - \exp\!\left(-\tfrac{(\ln E)^2}{4}\right)\right), \tag{8}
$$

and then decreases to $a(E) = 0$. Iteration 1 sits outside this curve because of the clamp, with $a(1) = 2(1 - E^{-\ln 2})$. Since $t(2) = 2^{\ln 2}\,t(1) > t(1)$, $a(1) > a(2)$ for every $E$; the global maximum of the schedule is $a(1)$ when $E < 16$ and the interior peak (8) when $E > 16$. Among our regimes, $E = 10$ is the first case ($a(1) = 1.59 > a_{\max} = 1.47$, peak at $e = 3$), so the schedule never reaches the step scale that canonical GWO starts from. For $E \ge 50$ the interior peak dominates ($a_{\max} = 1.96$ at $E = 50$, $1.99$ at $E = 100$, $> 1.9999$ for $E \ge 500$), and the initial rise lasts only about $\sqrt{E}$ iterations, a small fraction of the run.

Table 1 evaluates (4) at the iteration counts that define the experimental regimes (Section 4). Because $e$ is an integer, each fraction $p$ is evaluated at $e = \max(1, \lfloor pE \rfloor)$.

Figure 1 plots the schedule for the six iteration budgets.

**Table 1.** Values of $a(e)$ from (4) at $e = \max(1,\lfloor pE \rfloor)$, the first iteration at which $a < 1$ (as a fraction of $E$), and the mean of $a$ over $e = 1, \dots, E$. For comparison, the baseline's linear schedule (1-based counter) has $a = 1$ at $p = 0.5$ and a mean of exactly $1 - 1/E$ over the same iterations (0.90 at $E = 10$, 1.00 to two decimals at $E = 5000$).

| $E$ | $p=0.1$ | $0.5$ | $0.7$ | $0.8$ | $0.9$ | $0.95$ | $0.99$ | first $a<1$ | mean $a$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 1.59 | 1.34 | 1.00 | 0.74 | 0.41 | 0.41$^\dagger$ | 0.41$^\dagger$ | 0.80 | 1.05 |
| 50 | 1.95 | 1.79 | 1.44 | 1.12 | 0.66 | 0.42 | 0.15 | 0.84 | 1.51 |
| 100 | 1.99 | 1.87 | 1.56 | 1.25 | 0.76 | 0.42 | 0.09 | 0.86 | 1.60 |
| 500 | 2.00 | 1.96 | 1.75 | 1.47 | 0.95 | 0.54 | 0.12 | 0.89 | 1.71 |
| 1000 | 2.00 | 1.97 | 1.81 | 1.55 | 1.02 | 0.59 | 0.13 | 0.90 | 1.74 |
| 5000 | 2.00 | 1.99 | 1.89 | 1.69 | 1.18 | 0.70 | 0.16 | 0.92 | 1.78 |

$^\dagger$ For $E = 10$, $p = 0.9$, $0.95$ and $0.99$ all map to $e = 9$; the run ends at $e = 10$ with $a = 0$. At $E = 10$, $p = 0.1$ corresponds to $e = 1$ and reflects the clamp in (4).

Two features of Table 1 matter for the experiments. The first is the length of the large-step phase. Canonical GWO crosses $a = 1$ at the midpoint of every run. GWO_LN crosses it at 80% of the run when $E = 10$ and at 92% when $E = 5000$, and its mean step scale grows from 1.05 to 1.78 over the same range, against 0.90 to 1.00 for the linear schedule. The descent from $a \approx 1$ to $a \approx 0$ is correspondingly compressed into the last 8–30% of iterations (Table 2). The second is that the shape depends on $E$ itself, not only on the normalized time $e/E$, because the exponent in (4) is $\ln e$ rather than a function of $e/E$. Two runs with nearly equal NFE budgets (50,010–55,000) but different regimes $E \times N$ (Section 4) therefore execute different schedules: a long run with a small population spends almost all of its iterations at $a \approx 2$, whereas a short run with a large population stays well below $a = 2$ (maximum 1.59 at $E = 10$) and spends a larger share of its iterations below $a = 1$. A change of regime thus changes the dynamics of the algorithm, not only how its budget is allocated, and differences between regimes in Section 5 cannot be attributed to population size alone.

**Table 2.** Number (fraction) of iterations $e = 1, \dots, E$ with $a(e)$ strictly below 1, 0.5 and 0.1, for GWO_LN (schedule (4)) and the GWO baseline ($a = 2 - 2e/E$).

| $E$ | GWO_LN $a<1$ | GWO_LN $a<0.5$ | GWO_LN $a<0.1$ | GWO $a<1$ | GWO $a<0.5$ | GWO $a<0.1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5000 | 395 (0.079) | 167 (0.033) | 31 (0.006) | 2500 (0.50) | 1250 (0.25) | 250 (0.05) |
| 1000 | 97 (0.097) | 42 (0.042) | 8 (0.008) | 500 (0.50) | 250 (0.25) | 50 (0.05) |
| 500 | 54 (0.108) | 23 (0.046) | 5 (0.010) | 250 (0.50) | 125 (0.25) | 25 (0.05) |
| 100 | 15 (0.15) | 7 (0.07) | 2 (0.02) | 50 (0.50) | 25 (0.25) | 5 (0.05) |
| 50 | 9 (0.18) | 4 (0.08) | 1 (0.02) | 25 (0.50) | 13 (0.26) | 3 (0.06) |
| 10 | 3 (0.30) | 2 (0.20) | 1 (0.10) | 5 (0.50) | 3 (0.30) | 1 (0.10) |

<!-- L:X-schedule-E5000-gwoln-a-lt1 L:X-schedule-E5000-gwoln-a-lt0.5 L:X-schedule-E5000-gwoln-a-lt0.1 L:X-schedule-E5000-gwo-a-lt1 L:X-schedule-E5000-gwo-a-lt0.5 L:X-schedule-E5000-gwo-a-lt0.1 -->
<!-- L:X-schedule-E1000-gwoln-a-lt1 L:X-schedule-E1000-gwoln-a-lt0.5 L:X-schedule-E1000-gwoln-a-lt0.1 L:X-schedule-E1000-gwo-a-lt1 L:X-schedule-E1000-gwo-a-lt0.5 L:X-schedule-E1000-gwo-a-lt0.1 -->
<!-- L:X-schedule-E500-gwoln-a-lt1 L:X-schedule-E500-gwoln-a-lt0.5 L:X-schedule-E500-gwoln-a-lt0.1 L:X-schedule-E500-gwo-a-lt1 L:X-schedule-E500-gwo-a-lt0.5 L:X-schedule-E500-gwo-a-lt0.1 -->
<!-- L:X-schedule-E100-gwoln-a-lt1 L:X-schedule-E100-gwoln-a-lt0.5 L:X-schedule-E100-gwoln-a-lt0.1 L:X-schedule-E100-gwo-a-lt1 L:X-schedule-E100-gwo-a-lt0.5 L:X-schedule-E100-gwo-a-lt0.1 -->
<!-- L:X-schedule-E50-gwoln-a-lt1 L:X-schedule-E50-gwoln-a-lt0.5 L:X-schedule-E50-gwoln-a-lt0.1 L:X-schedule-E50-gwo-a-lt1 L:X-schedule-E50-gwo-a-lt0.5 L:X-schedule-E50-gwo-a-lt0.1 -->
<!-- L:X-schedule-E10-gwoln-a-lt1 L:X-schedule-E10-gwoln-a-lt0.5 L:X-schedule-E10-gwoln-a-lt0.1 L:X-schedule-E10-gwo-a-lt1 L:X-schedule-E10-gwo-a-lt0.5 L:X-schedule-E10-gwo-a-lt0.1 -->

GWO_LN spends a much smaller fraction of its iterations in the small-step phase than GWO, and that fraction grows as $E$ shrinks, from 0.079 at $E = 5000$ to 0.30 at $E = 10$, while GWO spends half of every run below $a = 1$.

The iteration $e = E$ is degenerate. There $a = 0$, so $\mathbf{A}_L = \mathbf{0}$, $\mathbf{X}'_L = \mathbf{X}_L$, and every agent proposes the same point, the clipped centroid of the three leaders. Our GWO baseline has the same property, since with the shared 1-based counter its linear schedule also reaches $a = 0$ at $e = E$, and $\mathbf{A}_L = \mathbf{0}$ removes the dependence on $\mathbf{C}_L$. In all reported runs both algorithms executed all $E$ iterations and spent $N(E+1)$ evaluations (50,010 for 5000×10, 50,500 for 100×500, 55,000 for 10×5000) <!-- L:R5000x10-GWO_LN-mean-nfe --> <!-- L:X-nfe-budgets -->. The degenerate iteration $e = E$ was therefore executed in every run of both algorithms; it spends $1/(E+1)$ of the budget, which is 0.02% at $E = 5000$ but 9.1% (5,000 evaluations of a single point) at $E = 10$.

![The control parameter $a$ against normalized time. GWO_LN for the six iteration budgets $E$ (solid) and the linear schedule (dashed).](figures/fig_schedule.png){width=75%}

### 3.4 Consequence of coupling $\mathbf{C}$ to $a$

Substituting the decomposition of Section 3.1 into (1), the displacement of candidate $L$ from its leader is

$$
\mathbf{X}'_L - \mathbf{X}_L = -\,\mathbf{A}_L \odot \bigl| (\mathbf{X}_L - \mathbf{X}) + (\mathbf{C}_L - 1) \odot \mathbf{X}_L \bigr|. \tag{9}
$$

Late in a GWO_LN run $a \to 0$, so $\mathbf{C}_L = a\mathbf{r}_2 \to \mathbf{0}$ and the absolute value tends to $|\mathbf{X}|$, the agent's own coordinates measured from the origin. Each coordinate of the displacement is then bounded by $a\,|x_j|$. The step is scaled by how far the agent is from the origin, not by how far it is from the leaders.

The consequence differs by where the optimum lies. Consider the final phase, when the population has contracted near an optimum $\mathbf{x}^\ast$, so that $\mathbf{X} \approx \mathbf{X}_L \approx \mathbf{x}^\ast$ and (9) reduces to approximately $-\mathbf{A}_L \odot |(\mathbf{C}_L - 1) \odot \mathbf{x}^\ast|$. If $\mathbf{x}^\ast = \mathbf{0}$, this residual vanishes as the population converges, and the step contracts with the population. If $\mathbf{x}^\ast \neq \mathbf{0}$, the residual is proportional to $|\mathbf{x}^\ast|$ and persists however tightly the population has converged; only the schedule shrinks it, through $\mathbf{A}_L$. Canonical GWO has the same structure (the dependence reported by Niu et al., 2019), with $\mathbb{E}|C_{L,j} - 1| = 1/2$ throughout. In GWO_LN, for $\mathbf{C}_L \sim U(0,a)^D$,

$$
\mathbb{E}|C_{L,j} - 1| =
\begin{cases}
\dfrac{1 + (a-1)^2}{2a}, & 1 < a \le 2,\\[4pt]
1 - \dfrac{a}{2}, & a \le 1.
\end{cases} \tag{10}
$$

This equals 1/2 at $a = 2$ and at $a = 1$, dips to $\sqrt{2} - 1 \approx 0.41$ at $a = \sqrt{2}$, and rises toward 1 as $a \to 0$. The coupling therefore does not remove the origin dependence of GWO. It changes the weight of the $|\mathbf{x}^\ast|$ term materially only in the last 8–30% of iterations, where $a < 1$ (Tables 1 and 2), and there it raises it by up to a factor of 2 relative to canonical GWO at the same $a$. Since $\mathbb{E}|A_{L,j}| = a/2$ and $\mathbf{A}_L$, $\mathbf{C}_L$ are independent, the expected per-coordinate magnitude of the residual is $\tfrac{a}{2}\,\mathbb{E}|C_{L,j} - 1|\,|x^\ast_j|$. At $e = 0.95E$ with $E = 5000$ this is about $0.23\,|x^\ast_j|$ for GWO_LN ($a = 0.70$) and about $0.025\,|x^\ast_j|$ for the linear schedule ($a = 0.10$). At equal iteration the larger residual of GWO_LN comes mainly from its later schedule, not from the $\mathbf{C}$ coupling.

Greedy replacement (7) changes what an oversized step costs: a candidate that overshoots is rejected, so the agent does not move, but the evaluation is spent. On a shifted function we therefore expect the late phase of GWO_LN to convert part of its budget into rejected candidates. The perturbation is zero-mean and has positive density at zero, so it does not impose a hard floor on precision. But the scale of the candidate distribution around the leaders is set by $a\,|\mathbf{x}^\ast|$ rather than by the spread of the population, so once the population has contracted below that scale the probability that a candidate improves on its parent falls, and falls faster as $D$ grows. On an origin-centered function the same mechanism produces steps that shrink automatically near the optimum. The argument applies to any optimum away from the origin: in our set, ShiftedAckley is the only shifted function, but Rosenbrock ($\mathbf{x}^\ast = \mathbf{1}$) and DixonPrice are off-center as well. This is an analytical observation about the update rule, not a proof; a formal treatment of translation invariance is outside the scope of this paper. It is the reason we read wins on origin-centered functions as weak evidence and give priority to the shifted function in Sections 4 and 5. Measuring the acceptance rate of (7) over the run would test the expectation directly; the stored runs did not log it, so we leave this measurement to future work.

### 3.5 Pseudocode and cost

```text
Algorithm 1: GWO_LN
Input:  f, bounds [l, u], dimension D, population size N, iterations E
Output: best agent found

 1  for i = 1..N: X_i ~ U(l, u)^D;  F_i = f(X_i)              # N evaluations
 2  for e = 1..E:
 3      t = (e / E) ** ln(max(e, 2));   a = 2 * (1 - t)
 4      (X_alpha, X_beta, X_delta) = three best agents by F    # full sort; fixed this iteration
 5      for i = 1..N:
 6          for L in {alpha, beta, delta}:
 7              A_L = a * (2 * r1 - 1);  C_L = a * r2          # r1, r2 ~ U(0,1)^D, fresh draws
 8              X'_L = X_L - A_L * |C_L * X_L - X_i|           # component-wise
 9          Y_i = clip((X'_alpha + X'_beta + X'_delta) / 3, l, u)
10      for i = 1..N:  G_i = f(Y_i)                             # N evaluations
11      for i = 1..N:  if G_i < F_i: X_i, F_i = Y_i, G_i     # strict
12  return agent with best F
```

The initial population is drawn uniformly and independently per coordinate in the box. Each iteration evaluates exactly $N$ candidates, and nothing else in the algorithm calls $f$, so a run of all $E$ iterations costs

$$
\text{NFE} = N + E \cdot N = N(E+1).
$$

For the reference regime $E \times N = 5000 \times 10$ this gives $10 \times 5001 = 50{,}010$ evaluations, and every reported run of both algorithms executed all $E$ iterations (Section 3.3). Canonical GWO and our baseline have the same per-iteration cost, so equal $E$ and $N$ give equal budgets.

Apart from function evaluations, an iteration costs $O(N\log N)$ for ranking the population and $O(ND)$ to draw the coefficients and form, average, clip and compare the candidates. The overhead is $O(E\,N(D+\log N))$, the running time $O(E\,N(D+\log N+T_f))$, where $T_f$ is the cost of one evaluation of $f$, and memory $O(ND)$; the same orders hold for the GWO baseline. The schedule (4) adds a constant cost per iteration.

### 3.6 Relation to other schedules, and what GWO_LN is

Replacing the linear decay of $a$ with a nonlinear one is not new. Section 2.1 reviews this family, including mGWO by Mittal et al. (2016) and IGWO (Long et al., 2018), and the reviews by Faris et al. (2018) and Makhadmeh et al. (2024) list further schedule variants. We place GWO_LN in this family and claim no novelty for the idea of a nonlinear schedule. Two properties distinguish its particular schedule within the family. Its shape depends on the horizon $E$ through the exponent $\ln e$, as shown in Section 3.3, whereas a schedule written as a function of $e/E$ alone has the same shape for every $E$ [[NEEDS-CHECK: confirm that the mGWO and IGWO schedules are functions of $e/E$ only, against Mittal et al. (2016) and Long et al. (2018)]]. It also ties $\mathbf{C}$ to $a$, which has the effect analyzed in Section 3.4. Whether either property is an advantage is an empirical question. mGWO, IGWO and I-GWO (Nadimi-Shahraki et al., 2021) were not run in this study, so we make no performance comparison with them (Section 4.6).

We also take seriously the critique of GWO itself, reviewed in Section 2.2: Camacho Villalón et al. (2020) argue that GWO introduces no algorithmic novelty, and Camacho-Villalón et al. (2022) that the wolf metaphor misleads readers about what the algorithm does [[NEEDS-CHECK: verify the precise wording of the Camacho Villalón et al. (2020) novelty argument (including whether it relates GWO operators to PSO; add only if confirmed) and of the 2022 argument]]. We accept the substance of this critique for the purposes of this paper. GWO_LN is not motivated by animal behavior, and its contribution, if any, lies in its operators. Stated in those terms, it is a population method that generates each candidate as the mean of three points, each sampled around one of the three best agents with an additive, zero-mean per-coordinate perturbation $\mathbf{A}_L\odot|\mathbf{C}_L\odot\mathbf{X}_L-\mathbf{X}|$ whose scale is set by the schedule (4) and by the agent's distance to a randomly rescaled copy of the leader, followed by component-wise clipping and one-to-one greedy replacement. The names $\alpha$, $\beta$ and $\delta$ denote rank positions and nothing more. The analysis of Section 3.4 is an instance of the critique's point: what matters for performance is an operator property, here a translation-dependent term, that the metaphor does not reveal. This is also the description against which the results in Section 5 should be judged: what the experiments can test is the effect of the schedule and of the $\mathbf{C}$ coupling, and nothing in them depends on the metaphor.

<!--
NEEDS markers in this file:
- Resolved 2026-12-07 against the published paper (pp. 49-51, Fig. 6): unconditional position update; leaders are the best so far; the counter's start is not stated. The quotation on C in Section 3.2 is from p. 51.
- Resolved: greedy acceptance rate was not logged; stated as future work in the text (Section 3.4)
- [[NEEDS-CHECK: confirm that the mGWO and IGWO schedules are functions of e/E only, against Mittal et al. (2016) and Long et al. (2018)]] (Section 3.6; mGWO believed to be a = 2(1 − e²/E²))
- [[NEEDS-CHECK: verify the precise wording of the Camacho Villalón et al. (2020) novelty argument (including whether it relates GWO operators to PSO; add only if confirmed) and of the 2022 argument]] (Section 3.6)

Ledger ids used: L:R5000x10-GWO_LN-mean-nfe, L:X-nfe-budgets (NFE = N(E+1) in all regimes, supplied by the coordinator).

FLAG FOR TEAMS B AND C (Sections 01, 04, 05, 06):
- Write "GWO (with greedy replacement)" for the baseline; never "canonical GWO" or "original GWO" when referring to the experimental baseline.
- Never present greedy selection as a GWO_LN contribution relative to the baseline. The comparison isolates the schedule of a and the coupling C = a·r2 only.
- The schedule shape depends on E (not only e/E) and is non-monotone (max a(1)=1.59 at E=10); regimes differ in dynamics, not only budget.

Facts verified from code (the suitelab code base):
- GWO_LN (src/suitelab/algorithms/gwoln.py): t=(e/E)^ln(max(e,2)), a=2(1-t); A=a(2r1-1); C=a*r2; leaders = three best after a full sort, fixed per iteration; candidate = mean of three; bound repair = component-wise clip to bounds; initialization uniform per coordinate; greedy replacement per agent with strict '<'.
- GWO baseline (the OriginalGWO baseline class used by the runner): a = 2 - 2e/E with 1-based e, C = 2r, full sort for leaders, and strict per-agent greedy replacement (confirmed in its source and by running it).
- Both algorithms reach a = 0 at e = E; all reported runs executed all E iterations, N(E+1) NFE (per ledger). The runner's exact_nfe default (cap at E·N, which would skip iteration E) was not in effect for the reported runs.

Assumptions:
- Table 1 is pure algebra from Eq. (4) using e = max(1, floor(pE)); computed with a short Python script, not experimental data.
- E-values in Table 1 correspond to the six regimes listed in BRIEF.md (5000x10, 1000x50, 500x100, 100x500, 50x1000, 10x5000).
- The (C - 1) X_L decomposition, Eq. (10) and the residual magnitudes are elementary algebra; the translation-dependence argument is an analytical observation, not a proof.
-->
