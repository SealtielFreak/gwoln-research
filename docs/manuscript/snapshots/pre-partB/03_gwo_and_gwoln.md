## 3. GWO and GWO_LN

This section fixes the notation, states the three algorithms as they were run, gives the rationale for the variant under evaluation, and analyzes what GWO_LN changes. Nothing in it is an experimental result. The schedule values in Table 2 follow from closed-form expressions.

### 3.1 Notation

The function $f:\mathbb{R}^D \to \mathbb{R}$ is minimized over the box $[\mathbf{l}, \mathbf{u}]$. The population has $N$ agents $\mathbf{X}_1, \dots, \mathbf{X}_N$. The run has $E$ epochs. The initial population costs one epoch of the budget, so there are $T = E - 1$ update steps, indexed $t = 1, \dots, T$, and the budget is $N\,E$ evaluations. The operator $\odot$ is the component-wise product and $|\cdot|$ is applied component-wise. Every random vector $\mathbf{r} \sim U(0,1)^D$ is drawn independently for each agent, each leader and each update. The function $\mathrm{clip}$ projects a vector onto the box. At the start of each update the three agents with the lowest $f$ are the leaders $\mathbf{X}_1^{L}, \mathbf{X}_2^{L}, \mathbf{X}_3^{L}$ (ties are broken by index), written $\mathbf{X}_L$ for $L = 1, 2, 3$. They correspond to $\alpha$, $\beta$ and $\delta$ in Mirjalili et al. (2014). The leaders are fixed for the whole update: all agents move against the same ranking.

### 3.2 GWO (with greedy replacement)

GWO (Mirjalili et al., 2014), in the form we run, builds one candidate per leader for each agent $\mathbf{X}$,

$$
\mathbf{D}_L = \left| \mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} \right|, \qquad
\mathbf{X}'_L = \mathbf{X}_L - \mathbf{A}_L \odot \mathbf{D}_L, \tag{1}
$$

with

$$
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = 2\,\mathbf{r}_2, \tag{2}
$$

and takes the clipped mean of the three candidates,

$$
\mathbf{X}^{\mathrm{new}} = \mathrm{clip}\!\left(\tfrac{1}{3}\left(\mathbf{X}'_1 + \mathbf{X}'_2 + \mathbf{X}'_3\right)\right). \tag{3}
$$

The scalar $a$ decreases linearly from 2 toward 0,

$$
a_{\mathrm{GWO}}(t) = 2 - \frac{2t}{T}, \qquad t = 1, \dots, T. \tag{4}
$$

The horizon is $T = E - 1$, so $a = 0$ at the last update for both schedules. Greedy replacement then evaluates the candidate and keeps it only if it is strictly better than the agent it came from,

$$
\mathbf{X} \leftarrow \begin{cases} \mathbf{X}^{\mathrm{new}} & \text{if } f(\mathbf{X}^{\mathrm{new}}) < f(\mathbf{X}), \\ \mathbf{X} & \text{otherwise.} \end{cases} \tag{5}
$$

The original algorithm of Mirjalili et al. (2014) moves each agent to its candidate without this test, so equation (5) is a third difference from it and is shared by all three algorithms in this paper. We call the baseline GWO (with greedy replacement).

Each coordinate of $\mathbf{A}_L$ is uniform on $[-a, a]$, so for $a > 1$ the probability that $|A_{L,j}| > 1$ is $(a-1)/a$, and for $a \le 1$ it is zero. Mirjalili et al. (2014) associate $|A| > 1$ with moves away from the leaders and $|A| < 1$ with moves toward them. That reading holds per coordinate and in distribution. We take the size of the step as the operational quantity. The factor $\mathbf{C}_L$ is uniform on $[0,2]^D$, with mean 1 at every iteration.

### 3.3 GWO_LN

GWO_LN (GWOLN) keeps equations (1), (3) and (5) and changes (2) and (4). Its schedule is

$$
a_{\mathrm{LN}}(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(\max(t,\,2))}\right), \qquad t = 1, \dots, T, \tag{6}
$$

and its coefficients are

$$
\mathbf{A}_L = a\,(2\mathbf{r}_1 - 1), \qquad \mathbf{C}_L = a\,\mathbf{r}_2, \tag{7}
$$

so that $\mathbf{D}_L = \left| a\,\mathbf{r}_2 \odot \mathbf{X}_L - \mathbf{X} \right|$.

*Rationale.* GWO_LN was designed from one idea: the coefficient $\mathbf{C}$ should be a control variable tied to the schedule. In GWO the step coefficient $\mathbf{A}$ is scaled by $a$ and so follows the schedule, while $\mathbf{C}$ stays at mean 1 for the whole run. Equation (7) lets $a$ scale both, so that one parameter sets how far the candidates may move from the leaders and how strongly the leaders' own coordinates enter the step. The schedule (6) holds $a$ at a large value for most of the run and then lowers it quickly. Both choices were made in the hope of a lower final error. Whether they achieve it, and for which budgets and problems, is what Sections 4 to 6 evaluate, and no result of Section 5 is derived from this rationale.

The $\max(t, 2)$ in the exponent keeps it away from $\ln 1 = 0$, which would give $a = 0$ at $t = 1$ and freeze the first update. For $t \ge 2$ the exponent is $\ln t$, so $(t/T)^{\ln t} = \exp\bigl(\ln t\,(\ln t - \ln T)\bigr)$.

### 3.4 What changes

**The schedule.** Write $u = \ln t$ and $L = \ln T$. For $t \ge 2$ the exponent $u(u - L)$ is a parabola in $u$ with its minimum at $u = L/2$, that is at $t = \sqrt{T}$. Equation (6) therefore has its maximum there, treating $t$ as continuous:

$$
a_{\mathrm{LN}}\bigl(\sqrt{T}\bigr) = 2\left(1 - e^{-(\ln T)^2/4}\right). \tag{8}
$$

For $T = 4999$ the exponent is $-18.1$, so $a$ is within $10^{-7}$ of 2 at its peak. The schedule is not monotone. It starts below the peak, because $(1/T)^{\ln 2}$ is not zero, rises to the plateau near $t = \sqrt{T}$, stays close to 2 for most of the run, and then falls fast to 0. At the penultimate update, $t = T - 1$ (at $t = T$ both schedules give $a = 0$),

$$
a_{\mathrm{LN}}(T-1) \approx \frac{2\ln(T-1)}{T}, \qquad a_{\mathrm{GWO}}(T-1) = \frac{2}{T}, \tag{9}
$$

so the penultimate update of GWO_LN is larger than that of GWO by a factor of about $\ln(T-1)$. The share of updates with $a > 1$, which is the share in which $|A|>1$ is possible, so that a step can exceed $\mathbf{D}_L$, is between 0.44 and 0.50 for the linear schedule and between 0.67 and 0.92 for the schedule of equation (6) over the ten profiles (Table 2). Equation (6) depends on $T$ itself through $\ln t$ as well as on $t/T$. Two profiles of the same budget execute different curves, and the curve at $T = 9$ differs in kind from the one at $T = 4999$ (Figure 1). The discrete start matters at every $T$: $t = 1$ and $t = 2$ share the exponent $\ln 2$, so $a_{\mathrm{LN}}(1) > a_{\mathrm{LN}}(2)$ always. At $T = 9$ the largest $a$ is the first value, 1.564, because the parabola's maximum at $\sqrt{9} = 3$ is lower (1.402 at $t = 3$). This is the small dip at the left of the shortest curves in Figure 1.

**Table 2.** Schedules at the ten budget profiles, updates $t = 1, \dots, T$ with $T = E - 1$, computed from equations (4) and (6). "Max" is the largest value of $a_{\mathrm{LN}}$ over the executed updates. Shares are the fraction of the $T$ updates with $a > 1$. Both schedules reach $a = 0$ at $t = T$, so the last two columns give the penultimate update, $t = T-1$.

| $E$ | $T$ | $N$ | $a_{\mathrm{LN}}(1)$ | Max $a_{\mathrm{LN}}$ | Share $a>1$, LN | Share $a>1$, linear | $a_{\mathrm{LN}}(T-1)$ | $a_{\mathrm{GWO}}(T-1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 9 | 5000 | 1.564 | 1.564 | 0.667 | 0.444 | 0.435 | 0.222 |
| 25 | 24 | 2000 | 1.779 | 1.840 | 0.750 | 0.458 | 0.250 | 0.083 |
| 50 | 49 | 1000 | 1.865 | 1.955 | 0.816 | 0.490 | 0.153 | 0.041 |
| 100 | 99 | 500 | 1.917 | 1.990 | 0.848 | 0.495 | 0.091 | 0.020 |
| 200 | 199 | 250 | 1.949 | 1.998 | 0.869 | 0.497 | 0.053 | 0.010 |
| 250 | 249 | 200 | 1.956 | 1.999 | 0.876 | 0.498 | 0.044 | 0.008 |
| 500 | 499 | 100 | 1.973 | 2.000 | 0.892 | 0.499 | 0.025 | 0.004 |
| 1000 | 999 | 50 | 1.983 | 2.000 | 0.903 | 0.499 | 0.014 | 0.002 |
| 2000 | 1999 | 25 | 1.990 | 2.000 | 0.911 | 0.500 | 0.008 | 0.001 |
| 5000 | 4999 | 10 | 1.995 | 2.000 | 0.921 | 0.500 | 0.003 | 0.0004 |

Figure 1 plots both schedules against $t/T$ for the ten horizons of Table 2: equation (6) as solid curves and equation (4) as the dashed line. The figure was generated with the horizon $T = E - 1$ used in the runs, so both curves end at $a = 0$ at $t = T$. It does not show ILSMGWO, whose schedule (equation 13) differs from equation (6) only through $\ln(t+1)$ in the exponent.

![The control parameter $a$ against $t/T$ for GWO_LN (solid, all ten horizons) and for GWO (dashed).](figures/fig_schedule.png){width=100%}

**Figure 1.** Control parameter $a$ against $t/T$ at the ten horizons $T = E - 1$ of Table 2. For $T \ge 24$ the curve of GWO_LN is not monotone: it starts below 2 (Table 2), rises to a maximum after about $\sqrt{T}$ updates and then falls to 0. For $T = 9$ it falls from the first update and never exceeds 1.564.

**The coefficient $\mathbf{C}$.** In GWO, $\mathbf{C}_L = 2\,\mathbf{r}_2$ has mean 1. Writing the distance in equation (1) as

$$
\mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X} = (\mathbf{X}_L - \mathbf{X}) + (\mathbf{C}_L - \mathbf{1}) \odot \mathbf{X}_L \tag{10}
$$

shows that it is the distance between leader and agent plus a term proportional to the leader's own coordinates. That second term is measured from the origin, so the update is not invariant to translating the problem, and its behavior near an optimum at $\mathbf{0}$ differs from its behavior near a shifted optimum. With $\mathbf{C}_L \equiv \mathbf{1}$ the second term vanishes and the update is translation-equivariant apart from clipping. The averaging in equation (3) is affine-equivariant and is not the source of the dependence. Niu et al. (2019) report the degradation of GWO under shifted optima. Equation (10) shows one place in the update where such a dependence enters. It is a mechanism of the update, and we do not claim that it is the only cause of the effect they observe.

With $\mathbf{C}_L = a\,\mathbf{r}_2$ the second term of equation (10) becomes $(a\,\mathbf{r}_2 - \mathbf{1}) \odot \mathbf{X}_L$, with mean $(a/2 - 1)\,\mathbf{X}_L$. At $a = 2$ the mean is zero, as for GWO. As $a$ falls it moves to $-\mathbf{X}_L$, and in the limit

$$
\mathbf{D}_L = \left| a\,\mathbf{r}_2 \odot \mathbf{X}_L - \mathbf{X} \right| \;\longrightarrow\; |\mathbf{X}| \qquad (a \to 0). \tag{11}
$$

Late in the run, then, the step of GWO_LN is about $a\,|2\mathbf{r}_1 - 1| \odot |\mathbf{X}|$, proportional to the position measured from the origin, and not to the distance from the leader. When the population is near an optimum at the origin, $|\mathbf{X}|$ is small and the step shrinks with it. When the optimum is at $\mathbf{o} \ne \mathbf{0}$, $|\mathbf{X}|$ stays near $|\mathbf{o}|$ and the step is controlled by $a$ alone. Because $a \to 0$, the candidates still tend to the leaders and the population still collapses onto their mean, so equation (11) does not say that GWO_LN fails to converge. It says how the final contraction depends on where the optimum is. GWO has the same dependence at about half the magnitude in expectation: its term $(\mathbf{C}_L - \mathbf{1}) \odot \mathbf{X}_L$ has zero mean and $\mathbb{E}|C_{L,j} - 1| = 1/2$, against about 1 for GWO_LN once $a$ is small. The change in $\mathbf{C}$ is thus not aimed at origin dependence and, by equation (11), does not remove it. Whether it makes it worse on shifted problems is a question for the data (hypothesis H2 in Table 1).

The two changes act together. The schedule sets how long $a$ stays large, and the coupling lets $a$ also scale $\mathbf{C}$. The comparison in Section 5 tests the pair against GWO. Without a factorial ablation, which was not run, the effect of each is not separable.

### 3.5 ILSMGWO as comparator

ILSMGWO is the third algorithm in the sweep. We include it because it removes the dependence of equation (10) by construction and because it adapts its step scaling. It changes the move, the schedule, the scaling and the memory at once, so it is a comparator. In place of equation (1) it uses

$$
\mathbf{Y}_L = \mathbf{X}_L - \mathbf{A} \odot \mathbf{C} \odot |\mathbf{X}_L - \mathbf{X}|, \qquad
\mathbf{A} = 2 f_A\, a\,(2\mathbf{r}_1 - 1), \quad \mathbf{C} = 4 f_C\, \mathbf{r}_2, \tag{12}
$$

with $\mathbf{A}$ and $\mathbf{C}$ drawn per dimension. Because $\mathbf{C}$ multiplies the distance $|\mathbf{X}_L - \mathbf{X}|$ and not the leader coordinate, translating the problem translates every step. Its schedule is

$$
a_{\mathrm{ILS}}(t) = 2\left(1 - \left(\frac{t}{T}\right)^{\ln(t+1)}\right), \tag{13}
$$

and the new position is the clipped mean of $\mathbf{Y}_1, \mathbf{Y}_2, \mathbf{Y}_3$ with greedy replacement as in equation (5). The factors $f_A$ and $f_C$ come from one memory of $H = 6$ slots, initialized to 0.5, in the manner of L-SHADE (Tanabe & Fukunaga, 2014). For each agent a slot is chosen at random and $f_A$ and $f_C$ are drawn from a Cauchy distribution centered on it with scale 0.1, redrawn while negative and capped at 1. With $f_A = f_C = 0.5$, $\mathbf{A}$ and $\mathbf{C}$ have the ranges of GWO's. After each update, if some candidates were accepted, the next slot is set to a Lehmer mean of the $f_A$ and $f_C$ values of the agents that accepted them, weighted by the decrease in $f$. The weights add up to one over the two factors. If no candidate is accepted, the memory is unchanged. Everything beyond what is stated here is as in the code run.

### 3.6 Pseudocode and cost

**Algorithm 1.** GWO (with greedy replacement), GWO_LN and ILSMGWO. Lines marked LN or ILS apply only to that algorithm.

```
Input: f, bounds [l, u], population size N, epochs E, T = E - 1
 1  X_i ~ U([l, u]) for i = 1..N;  evaluate f(X_i)                 # N evaluations
 2  for t = 1 .. T do
 3      choose leaders X_1, X_2, X_3 = three agents with lowest f (stable order)
 4      GWO:  a = 2 - 2t/T                                          # eq. (4)
        LN:   a = 2 (1 - (t/T)^ln(max(t,2)))                        # eq. (6)
        ILS:  a = 2 (1 - (t/T)^ln(t+1))                             # eq. (13)
 5      for each agent X_i (all use the same leaders):
 6          for each leader L and dimension j: draw r1, r2 ~ U(0,1)
 7          GWO:  Y_L = X_L - a(2 r1 - 1) |2 r2 X_L - X_i|          # eq. (1), (2)
            LN:   Y_L = X_L - a(2 r1 - 1) |a r2 X_L - X_i|          # eq. (1), (7)
            ILS:  Y_L = X_L - A C |X_L - X_i|                       # eq. (12)
 8          Z_i = clip((Y_1 + Y_2 + Y_3) / 3)
 9      evaluate f(Z_i) for all i                                   # N evaluations
10      replace X_i by Z_i where f(Z_i) < f(X_i)                    # eq. (5)
11      ILS:  update the memory slot from the agents whose candidate was accepted
12  return the best X_i
```

Each update evaluates one candidate per agent, so every algorithm costs $N$ evaluations per epoch, with no additional evaluations for leaders, memory or clipping. The initial population costs $N$ evaluations, which is one epoch. The total is $N + TN = N\,E = 50{,}000$ for each of the ten profiles, and the three algorithms receive the same budget. The numbers of updates are $T = 9, 24, 49, 99, 199, 249, 499, 999, 1999, 4999$, for $(E, N) = (10, 5000), (25, 2000), \dots, (5000, 10)$. At $10 \times 5000$ the search consists of one random sample of 5000 points and nine updates. At $5000 \times 10$ the three leaders are 30% of the population. Ranking costs $O(N \log N)$ per epoch, and building the candidates costs $O(N D)$ with a constant of three leaders. Both are small next to the evaluations when $f$ is costly.

<!--
Open markers in this file:
- No open markers. Horizon T = E - 1 (user decision); Table 2 recomputed by script with t = 1..T.
Assumptions:
- Algorithms as in cmenlab examples/gwo_budget_sweep.py (LNGWO, ILSMGWO) and src/cmenlab/collections/gwo.py (GWO). Greedy: strict decrease of f (collections/common.py). The max(t,2) form in LNGWO is present in the working copy of gwo_budget_sweep.py, which is uncommitted (git shows the file as modified); confirm in the delivered commit.
- Table 2 numbers were computed by script from the closed forms; they are not data.
- Figure 1 uses figures/fig_schedule.png, regenerated by the coordinator for all ten horizons T = E - 1, with the linear GWO line. Not re-opened after regeneration; only the script was read.
- Section 3.3 states that GWO_LN differs from GWO in (6) and (7) and shares greedy replacement; the original GWO of Mirjalili et al. (2014) has no greedy replacement.
- Eq. (9) is a first-order approximation at t = T-1: (1 - 1/T)^(ln(T-1)) is about 1 - ln(T-1)/T.
-->
