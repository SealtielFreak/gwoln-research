---
title: "LCGWO: a translation-invariant grey wolf optimizer with a logarithmic schedule and a success-history memory, evaluated across budget profiles"
author:
  - "Diego-Sealtiel Valderrama Garcia"
  - "Erik Cuevas"
  - "Alma Nayeli Rodriguez Vazquez"
  - "Carlos Donaldo Hernandez"
  - "Oscar Alan Gonzales"
  - "Fernando Vegas"
  - "Ariel Alejandro Cazares Ventura"
date: "Working draft"
---

## Abstract

The Grey Wolf Optimizer (GWO) moves each member toward the mean of three leader pulls, with a linear schedule and fixed random coefficients, and its step keeps a residual that vanishes only at the origin. We propose LCGWO, which moves the coefficient $C$ outside the absolute value so that the step is zero at coincidence, uses a logarithmic schedule, and draws two scale factors from a success-history memory with Cauchy sampling. We compare it with GWO (with greedy replacement) at 50000 evaluations, 30 runs per arm and 10 epoch-by-population profiles, on shifted functions, CEC2014, unshifted benchmark functions grouped by optimum location, and engineering problems, using paired Wilcoxon tests with Holm correction per dimension and profile. LCGWO wins more than it loses on shifted functions (431/90/139) and CEC2014 (676/532/292), except at high dimension with few epochs. On unshifted functions it loses where the optimum is at the origin (87/443/590) and wins elsewhere (304/97/139). On the 15 engineering problems where a feasible run occurred at some profile, it leads at 10 epochs (6/7/2) and trails at 5000 (1/4/10). An ablation shows complementary components: the invariant move plus the log schedule gains at short and mid profiles but loses every shifted test at 5000 epochs (0/0/66), where the memory is decisive. The study is exploratory, has no state-of-the-art comparator and does not move the bounds of the shifted suite; the explanations offered are candidates, not findings.

*Index Terms*—grey wolf optimizer, translation invariance, success-history memory, parameter adaptation, ablation study, budget profiles, benchmarking.




## 1. Introduction

Many problems in engineering and data analysis reduce to minimizing a function $f:\mathbb{R}^D \to \mathbb{R}$ over a box when $f$ can only be evaluated and each evaluation is costly. Population-based metaheuristics are a common choice for this task. One of the most applied is the Grey Wolf Optimizer (GWO; Mirjalili et al., 2014), which has a large literature of variants and applications (Faris et al., 2018; Makhadmeh et al., 2024). Its appeal is practical: it has no population-level parameters beyond the population size, its update is a few lines of code, and it needs no problem-specific tuning to run.

GWO keeps a population of candidate solutions. In each update it ranks the population and takes the three best members as leaders $X_1, X_2, X_3$. Every member $x$ builds one candidate per leader, by stepping from the leader by a randomized multiple of a distance, and moves to the mean of the three candidates. For a leader $X_j$, a scalar $a$ and per-coordinate random numbers $r_1, r_2 \sim U(0,1)$, the candidate is

$$Y_j = X_j - A\,\lvert C X_j - x\rvert, \qquad A = a\,(2r_1 - 1), \quad C = 2 r_2, \qquad x' = \tfrac{1}{3}(Y_1 + Y_2 + Y_3), \tag{1}$$

where the operations act coordinate by coordinate. The scalar $a$ decreases linearly from 2 to 0 over the run, $a = 2(1 - t/T)$ at update $t$ of $T$, so steps are large early and small late. The experiments in this paper use GWO with greedy replacement: the candidate $x'$, clipped to the bounds, replaces $x$ only if it improves the objective. We write GWO (with greedy replacement) whenever we mean this form and do not claim that it is the only way to run the algorithm.

The literature documents three properties of this update that we revisit. The first is a bias toward the origin. When a member coincides with a leader, $x = X_j$, the step in Equation (1) does not vanish: it is $A\,\lvert (C - 1) X_j\rvert$, which is zero for every coordinate only when the leader sits at the origin. The distance therefore depends on where the origin lies relative to the optimum, and the search is not unbiased with respect to location. Niu et al. (2019) show that GWO degrades when the optimum is moved away from the origin, Kononova et al. (2015) analyze structural bias in population-based algorithms more generally, and Kůdela (2022) shows how benchmark suites that place optima at the origin or the center of the box reward such bias. Whether this residual step matters on the problems and budgets studied here is an empirical question that we pose, not assume.

The second and third properties are design choices, not defects. Mirjalili et al. (2014) present the linear decrease of $a$ as the device that moves the search from exploration to exploitation, and they keep the coefficient $C$ random in every update so that the leaders' influence on a member is stochastic. A schedule fixed in advance does not respond to what the search finds, and the distributions of $A$ and $C$ do not change during the run. We revisit both choices: we ask whether a different shape of $a$ over the run, and distribution parameters adapted from the search's own successes, change the outcome at a fixed budget. These are questions about alternatives to deliberate choices, and we do not present GWO's schedule as a flaw.

A separate line of criticism concerns novelty. Camacho Villalón et al. (2020) and Camacho-Villalón et al. (2022) argue that several widely used algorithms, GWO among them, hide known operators behind an animal metaphor and should be assessed as such, and Camacho-Villalón et al. (2026) extend the argument to how metaphors are used in algorithm design. We take the point in two ways. First, we describe the algorithm we propose by its operators, which are a weighted mean of leader pulls, a success-history memory for two scale parameters, and a schedule; the wolf vocabulary appears only where it names GWO. Second, we make no claim of conceptual novelty. The ingredients are known: the memory is SHADE's (Tanabe & Fukunaga, 2013, 2014) and its truncated Cauchy sampling comes from JADE `\textcolor{red}{[pending: ref]}`{=latex}. What we ask is empirical: under which conditions does this combination, applied to GWO's leader-pull move, behave differently from GWO (with greedy replacement), and which of its parts account for the difference.

We propose LCGWO (Invariant Log-nonlinear Shared-Memory Grey Wolf Optimizer). It keeps GWO's leaders, mean of three pulls, clipping and greedy replacement, and makes three changes. First, the distance moves the coefficient $C$ outside the absolute value, so that the step is proportional to the distance between leader and member:

$$Y_j = X_j - A\,C\,\lvert X_j - x\rvert, \qquad A = 2 f_A\, a\,(2r_1 - 1), \quad C = 4 f_C\, r_2. \tag{2}$$

The step is zero when $x = X_j$, whatever the leader's position, and the move depends on positions only through differences. This is meant to remove the residual step and the location dependence that comes with it. Second, the schedule becomes $a = 2\,(1 - (t/T)^{\ln(t+1)})$, which has a different shape from the linear one and a shape that depends on $T$. Third, the scale factors $f_A$ and $f_C$ are no longer fixed at 0.5, the value at which $A$ and $C$ have GWO's distributions. They are drawn per member from a truncated Cauchy distribution centered on a value taken from a small memory of past successful values, and the memory is updated from the members whose candidates improved. This is meant to let the effective step size and leader weight follow the search, in place of fixed coefficients. Equation (2) with $f_A = f_C = 0.5$ and the linear schedule is still not GWO: the distance term differs, and Section 3 states exactly what is shared.

We pose four research questions, not hypotheses, for the reason given below. RQ1: against GWO (with greedy replacement) at an equal budget of 50,000 evaluations, where does LCGWO win, tie and lose, per suite, dimension and budget profile, with shifted functions first? RQ2: does the result depend on where the optimum lies, when shifted, unshifted off-origin and unshifted origin-centered functions are compared? RQ3: what does each component contribute, as measured by paired contrasts between LCGWO and variants that remove one component at a time? RQ4: how do the memory value, the sampled coefficients and the success rate evolve over the run and across budget profiles? Table 1 pairs each deficiency with the questions, the contrasts that test it and the tables and figures that report them.

**Table 1.** Map from each documented deficiency of GWO to the research questions, the contrasts that test it, and where the results are reported.

| Deficiency | Questions | Contrasts | Results |
|---|---|---|---|
| Origin bias (residual step) | RQ1, RQ2 | main (LCGWO vs GWO); invariant (LC-lin-noMem vs GWO) | Tables 9–17, Figures 3–4; Tables 25–26 |
| Fixed linear schedule | RQ3, RQ4 | schedule_mem and schedule_nomem (log vs linear); schedule_only (invariant move plus log schedule vs GWO) | Tables 18, 23–24, 28; Figures 5, 7 |
| Fixed coefficients | RQ3, RQ4 | memory_total, adaptation, cauchy | Tables 19–22, 27–28; Figures 5–7 |

LCGWO is compared against GWO (with greedy replacement) only. The contributions of this paper are:

1. A specification of LCGWO as equations and pseudocode, with the cost of an epoch (Section 3).
2. A short derivation that the LCGWO move is invariant to translation, under stated conditions, and that GWO's move is not. Both moves are invariant to positive per-coordinate scaling, because $\lvert C\,s X - s\,x\rvert = s\,\lvert C X - x\rvert$ when the bounds are scaled too, so scaling invariance is not an advantage of LCGWO (Section 3.4).
3. A paired comparison with GWO (with greedy replacement) at an equal budget of 50000 evaluations: 30 runs per arm, 10 profiles of epochs and population size, shifted and CEC2014 functions, unshifted benchmark functions grouped by the position of the optimum, and engineering problems judged by feasibility first. Each contrast has 4430 paired tests, reported one dimension at a time, never pooled over $D$.
4. A component ablation with seven contrasts and traces of the memory and success rate over the run (Section 6).

Several things are not claimed: there are no state-of-the-art comparators, the budget is not CEC's, the shifted suite does not move the bounds, invariance is shown analytically only, and no sensitivity to the memory size and no control for the bias of the weighted Lehmer mean was run. Section 4.7 lists the limitations once, and Section 7.4 states how they limit the readings.

The study is exploratory, and the reason is its history. LCGWO became the subject of this article after we had seen its results on the full experiment, in which it was the strongest of the variants evaluated. No hypothesis about LCGWO and no confirmatory profile were registered for these data. We therefore pose research questions, report all ten budget profiles alike, call none of them primary, and read every p-value as descriptive evidence for the cells in which it was computed. The explanations we offer for the patterns are candidates for later confirmatory work (Section 7).

The rest of the paper is organized as follows. Section 2 reviews GWO variants and schedules, parameter adaptation in differential evolution, origin and center bias, and the critiques of benchmarking and of metaphor-based algorithms. Section 3 states GWO (with greedy replacement) and LCGWO, the translation-invariance argument, the schedule and the memory. Section 4 describes the experimental design. Section 5 reports the comparison with GWO (with greedy replacement). Section 6 reports the ablation and the memory dynamics. Section 7 discusses candidate explanations, confounds and what cannot be concluded. Section 8 concludes, gives practical guidance and the data and code availability. Appendix A contains the complete per-test tables of the main comparison. Appendix B gives, for each ablation contrast, suite and dimension, the W/T/L counts and the mean $\hat{A}_{12}$ per profile. Supplementary file S1 lists every paired test of every contrast.




## 2. Related Work

This section covers the Grey Wolf Optimizer and its variants (Section 2.1), the critiques of GWO and of metaphor-based metaheuristics (Section 2.2), parameter adaptation in differential evolution, where the memory that LCGWO borrows comes from (Section 2.3), origin, center and structural bias (Section 2.4) and benchmarking practice (Section 2.5). Section 2.6 states what this paper does and does not do.

### 2.1 The Grey Wolf Optimizer, its variants and its schedules

Mirjalili et al. (2014) introduced the Grey Wolf Optimizer (GWO) for continuous optimization, and Rezaei et al. (2018) give a textbook account. Without the narrative, GWO keeps a population of candidate solutions and, at each update, picks the three best as leaders. Every solution then moves to the mean of three points, each one a randomized step relative to one leader. For a leader $X_j$ the point is $Y_j = X_j - A\,|C\,X_j - x|$, with $A$ drawn uniformly from $[-a, a]$ and $C$ uniformly from $[0, 2]$, per coordinate. The scalar $a$ falls linearly from 2 to 0 over the run, so steps around the leaders are large early and contract late. Section 3 gives the full formulation.

Faris et al. (2018) and Makhadmeh et al. (2024) review the many modified, hybridized and application-specific variants. Two groups matter here. The first keeps the move and changes the schedule of $a$. Mittal et al. (2016) introduced a modified GWO (mGWO) in which $a$ follows an exponential-type decay instead of a linear one, and Long et al. (2018) combined a nonlinear control of $a$ with a modified position update for large-scale problems `\textcolor{red}{[pending: check]}`{=latex}. Faris et al. (2018) and Makhadmeh et al. (2024) list further schedule variants `\textcolor{red}{[pending: ref]}`{=latex}. The premise behind all of them is that the timing of the transition from large to small steps affects the result under a fixed budget. That premise is usually argued through the threshold $|A| > 1$, which Mirjalili et al. (2014) use to separate exploration from exploitation, although exploration and exploitation are seldom measured directly (Črepinšek et al., 2013; Morales-Castañeda et al., 2020; Dhiman et al., 2026). We therefore treat the effect of a schedule as something to measure, per dimension and per budget profile, and not as something the name of the schedule explains.

The second group changes the move itself. Nadimi-Shahraki et al. (2021) introduced an improved GWO (I-GWO) with a dimension learning-based hunting step: each solution builds a second candidate from information shared with its neighbors, and the better of the two is kept. I-GWO builds more than one candidate per solution, so its cost per update differs from GWO's, and comparisons with it have to be made at equal numbers of function evaluations. Long et al. (2018) and Nadimi-Shahraki et al. (2021) are different algorithms despite their similar abbreviations. None of mGWO, IGWO or I-GWO is run in this paper, and a comparison with them is future work (Section 4.8).

The algorithm we propose, LCGWO, belongs to this second group. It changes the distance term of the move, so that the step is $A\,C\,|X_j - x|$ and $C$ no longer multiplies the leader. It also replaces the linear schedule of $a$ by a log-type one and scales $A$ and $C$ by factors drawn from a success-history memory (Section 2.3). Its relation to other GWO variants is set out in Section 3. We are not aware of a GWO variant that combines these three changes, but we have not surveyed the literature systematically `\textcolor{red}{[pending: ref]}`{=latex}.

### 2.2 Critiques of GWO and of metaphor-based metaheuristics

A long line of criticism holds that many recent metaheuristics hide behind a metaphor. Sörensen (2015) made the general case: a vocabulary of animals or physical processes makes it hard to see whether a method differs from existing ones. Piotrowski et al. (2014) questioned how new the black hole optimization approach is. Molina et al. (2020) built two taxonomies of nature- and bio-inspired algorithms, one by inspiration and one by algorithmic behavior, and recommend analysis by behavior. Del Ser et al. (2019) take stock of bio-inspired computation and what it needs next. Wang et al. (2025) revisit the myth of novelty, Swan et al. (2022) argue for treating metaheuristics as reusable components, and Camacho-Villalón et al. (2026) rethink the role of metaphors in design.

GWO is a named target. Camacho Villalón et al. (2020) analyzed GWO together with the firefly and bat algorithms and argued that none contains a component that is new relative to earlier methods. Camacho-Villalón et al. (2022) extended the argument to six algorithms inspired by animals, GWO among them, and called them misleading techniques: the metaphor suggests mechanisms that the equations do not implement, and the equations recombine known operators. A new GWO variant is exactly what this line of work criticizes, so we answer it directly.

We accept the central point. GWO is a population method that moves solutions by randomized steps relative to the current best solutions, with a step-size schedule. We describe LCGWO by its operators: a weighted mean of leader pulls, a success-history memory of parameter scales, and a schedule. We do not explain any result through the metaphor, and we make no claim of a new mechanism. The memory is SHADE's (Tanabe & Fukunaga, 2013, 2014), and the schedule is a change to a parameter that earlier variants already changed. What this paper offers is a specific combination of known operators and a measured account of when it helps. Mirjalili et al. (2014) chose the linear $a$ and the random $C$ on purpose, as devices for balancing wide and narrow search and for stochastic emphasis of the leaders. We revisit those choices and do not treat them as errors.

### 2.3 Parameter adaptation in differential evolution

The memory in LCGWO comes from the success-history line of differential evolution (DE; Storn & Price, 1997). Adaptive DE variants replace fixed control parameters by values sampled around a learned location. In JADE the scale factor $F$ of each individual is drawn from a Cauchy distribution centered on a mean that is updated from the values that produced successful offspring, with the Cauchy draw redrawn when it is not positive and truncated at 1 `\textcolor{red}{[pending: ref]}`{=latex}. SHADE (Tanabe & Fukunaga, 2013) replaces the single mean by a memory of $H$ entries. Each individual draws its parameters around a randomly chosen entry, and after each generation one entry is overwritten by a weighted Lehmer mean of the successful values, the weights being proportional to the improvement in fitness. L-SHADE (Tanabe & Fukunaga, 2014) adds linear population-size reduction and, with a memory of $H = 6$ entries, won CEC 2014. NL-SHADE-RSP (Stanovov et al., 2021) uses a nonlinear population-size reduction, an adaptive archive and selective pressure, and was submitted to CEC 2021. jSO (Brest et al., 2017) is a further refinement of this line. Neri & Tirronen (2009) survey DE variants more widely.

LCGWO borrows three pieces from this line: the memory of $H = 6$ entries initialized at 0.5, the truncated Cauchy sampling around a randomly chosen entry, and the improvement-weighted Lehmer update. It differs in what the sampled values do. In DE they set the mutation scale and the crossover rate. In LCGWO they scale the two random coefficients of the GWO move, $A$ and $C$, and one memory serves both. LCGWO has no archive, no population-size reduction and no crossover. We therefore do not call it a SHADE variant, and we do not expect it to match L-SHADE, jSO or NL-SHADE-RSP. Whether a GWO-family method with a SHADE-style memory competes with SHADE-family DE itself is a question this paper does not answer (Section 4.7).

The survey caveat of Section 2.1 applies to adaptive-coefficient GWO variants as well, and we claim no priority.

### 2.4 Origin bias, center bias and structural bias

Many benchmark functions have their optimum at the origin, which is also the center of a symmetric domain. Kůdela (2022) showed that algorithms with a bias toward the center of the search space can look strong on such functions, and that results on them say little about other problems. Kononova et al. (2015) define structural bias more generally: a tendency of population-based algorithms to concentrate on particular regions of the search space whatever the objective, which can be tested on a function that carries no information about where good solutions lie. For GWO, Niu et al. (2019) reported that its performance degrades when the optimum of a test function is moved away from the origin. We cite that work for the observed degradation only.

The mechanism we examine in Section 3 is our own analysis. In the step $|C\,X_j - x|$ the term $C\,X_j$ depends on the leader's coordinates measured from the origin. When the wolves coincide with the leader, a residual $|(C - 1)X_j|$ remains, and it vanishes only if the leader lies at the origin. The step of LCGWO, $A\,C\,|X_j - x|$, is exactly zero in that case. We state this as a candidate explanation of why the two algorithms may behave differently on origin-centered and off-origin functions. The experiments of this paper ask whether the difference appears in the data (RQ2), and they cannot show by themselves that this mechanism causes it.

Shifting the optimum while leaving the bounds in place separates the effects only in part: the origin, the center of the box and the mean of a uniform initial population still coincide. A test of translation invariance would also move the bounds. The shifted suite of Section 4.1 does not, so it tests sensitivity to where the optimum lies and not invariance. Section 4.7 returns to this limit.

### 2.5 Benchmarking practice

*Methodology.* Guidance on computational experiments with heuristics goes back to Barr et al. (1995) and Hooker (1995). Beiranvand et al. (2017) collect best practices, Bartz-Beielstein et al. (2020) review benchmarking and its open issues, and Weise et al. (2012) catalog pitfalls. Piotrowski et al. (2017) compared swarm and evolutionary algorithms under different limits on function calls, and the title of that study, performance versus speed, states the lesson: a result obtained at one budget describes that budget. We therefore run ten budget profiles of one total budget and report all of them alike.

*Views of performance.* A fixed-budget view reports the quality reached after a given number of evaluations. A fixed-target view reports the evaluations needed to reach a quality. COCO (Hansen et al., 2020) is built around the second view, Hansen et al. (2022) argue for anytime assessment, and IOHprofiler and IOHanalyzer (Doerr et al., 2018; Wang et al., 2022) support both. Our analysis is fixed-budget. We report per problem and per dimension, and we do not pool over dimensions, so we do not use performance profiles (Dolan & Moré, 2002; Gould & Scott, 2016) or data profiles (Moré & Wild, 2009).

*Statistics.* The field has largely adopted non-parametric tests. García et al. (2009) and Derrac et al. (2011) set out the usual procedure, with the Wilcoxon signed-rank test (Wilcoxon, 1945) for pairs. Multiplicity is controlled with the Holm procedure (Holm, 1979) or, for the false discovery rate, the Benjamini–Hochberg procedure (Benjamini & Hochberg, 1995). Carrasco et al. (2020) review use and misuse, and Eftimov et al. (2017) compare whole distributions. A significant $p$-value does not show the size of a difference, so Arcuri & Briand (2011, 2012) recommend the Vargha–Delaney $A_{12}$ (Vargha & Delaney, 2000) alongside each test. Section 4.5 states our protocol.

*Test beds.* The CEC competitions supply the usual suites. The 2014 suite (Liang et al., 2013) defines shifted and, for most functions, rotated problems on $[-100, 100]^D$ with a budget of $10^4 D$ evaluations, and later editions follow the same pattern (Awad et al., 2016; Kumar et al., 2021). Molina et al. (2017) compared the winners of several editions to ask whether each new winner improves on its predecessors. The opfunu library (Van Thieu, 2024) provides the function collections we use. For constrained engineering problems the suite is the real-world constrained collection implemented in the enoppy library `\textcolor{red}{[pending: ref]}`{=latex}. Constraint-handling methods, including penalty functions and feasibility rules, are a field of their own `\textcolor{red}{[pending: ref]}`{=latex}. Our algorithms contain no constraint-handling rule beyond the static penalty of the benchmark library (Section 4.1). The no free lunch theorems (Wolpert & Macready, 1997) rule out claims of general superiority, so every statement in this paper carries the suite, dimension and budget profile it holds under.

### 2.6 Position of this paper

This paper proposes LCGWO, a GWO-family move with a SHADE-style success-history memory and a nonlinear schedule, and it evaluates the proposal against GWO with greedy replacement. It does so on four suites, one dimension at a time, and at ten budget profiles of the same total number of function evaluations. An ablation separates the components: the distance term of the move, the schedule, and the memory with its two parts, Cauchy sampling and adaptation. We trace the memory during the run, so that its behavior can be read and is not only inferred from final errors.

The critiques of Section 2.2 place three obligations on a paper about a GWO variant: describe the change at the level of operators, test on problems whose optimum is not at the origin, and compare fairly at equal numbers of evaluations. We meet the first in Section 3. We meet the second with a shifted suite, CEC2014 and engineering problems, and with a grouping of the unshifted functions by where their optimum lies (Section 4.1), within the limits of Section 4.7. We meet the third in part: the budget is equal for all algorithms and stated in full, but the only comparator is GWO. The state-of-the-art methods of Section 2.3, other GWO variants, rotated problems and budgets that scale with $D$ remain future work (Section 4.8). The study is exploratory, and Section 4.6 says how that came about.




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

In operator terms, LCGWO is a mean of three leader pulls in which each pull is scaled by a distance, a schedule that sets the amplitude of one factor, and a success-history memory that sets the scale of two factors. A single memory serves both $f_A$ and $f_C$, so it cannot represent different best values for the two. With $f_{A,i} = f_{C,i} = 0.5$, $A$ and $C$ in Equation (7) have the same distributions as in Equation (3). The move is still not GWO's, because the distance term differs: $A\,C\,\lvert X_j - x\rvert$ against $A\,\lvert C X_j - x\rvert$. The ablation variants of Section 4 use this identity, each changing one component: Cauchy sampling around 0.5 without memory updates, $f = 0.5$ fixed, and the linear schedule of Equation (3) in place of Equation (5). The memory is the one used in SHADE and L-SHADE (Tanabe & Fukunaga, 2013, 2014): a circular array of $H$ slots, one random slot per individual, truncated Cauchy sampling taken from JADE `\textcolor{red}{[pending: ref]}`{=latex}, and a weighted Lehmer mean over successes with weights proportional to the gain. LCGWO applies it to scale factors of a leader-pull move instead of to the mutation factor and crossover rate of differential evolution.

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

![Control parameter $a$ against the normalized update index $t/T$ for LCGWO, Equation (5), at four horizons ($T = 9, 99, 999, 4999$, corresponding to 10, 100, 1000 and 5000 epochs), and the linear schedule of GWO (with greedy replacement), Equation (3). Both reach $a = 0$ at $t = T$.](figures/fig_schedule.pdf){width=100%}

Equation (5) is evaluated at integer $t$, with $t/T$ raised to a power that grows with the absolute index $t$, so the curve is not a single function of $t/T$ (Figure 1). For long horizons, $a$ stays close to 2 over most of the run and drops late, and the drop concentrates in the last fraction of the updates as $T$ grows. For short horizons the curve is lower from the start and it is not monotone. At $T = 9$ the traced value of $a$ is 1.564 in the first fifth of the run and 1.590 in the second, so $a$ first rises and then falls to zero at $t = T$. The linear schedule is the same for every $T$ when plotted against $t/T$ and decreases monotonically. We describe this shape and give no rationale for the exponent $\ln(t+1)$ beyond this: it keeps $a > 0$ at $t = 1$, which an exponent proportional to $\ln t$ would not, and that is all we use it for. The comparison of the two schedules, with and without memory, is a contrast in Section 6.

### 3.6 The memory

The memory of Equation (9) changes the effective scale of $A$ and $C$ during the run. Because $f_A$ multiplies the amplitude of $A$ and $f_C$ multiplies $C$, a value near 1 doubles both factors' ranges relative to GWO's, and a value near 0 shrinks them. A slot is written only after an epoch with at least one accepted candidate, so late in a run in which few candidates are accepted the memory changes rarely. Since the pointer advances only on a write, the $H$ slots hold the values of the most recent $H$ epochs that had successes.

Two mechanisms push the sampled factors above 0.5 even when no selection acts. The first is the weighted Lehmer mean in Equation (9), which is at least as large as the weighted arithmetic mean of the same values, with equality only when all values are equal. This is a property of the estimator and it holds with no selection signal: if the members of $S$ were chosen at random and independently of their $f$ values, the written value would still tend to exceed the average of the sampled values. The second is the truncation of randc, which redraws negative values and caps at 1, so the sampled mean exceeds its location. In LC-noUpd, whose location stays at 0.5 and which has no selection of values at all, the mean sampled $f_A$ in the last fifth at 5000 × 10 is 0.534. Part of any rise of $M_f$ or of the sampled factors over a run may therefore reflect these two sources of upward drift and not learning. No control without selection was run, and we return to this in Section 7.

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

Both algorithms evaluate $N$ candidates per epoch. The move costs $O(N D)$ per epoch for three leaders, and the ranking costs $O(N \log N)$. The two algorithms draw the same number of uniform variates per epoch, $2 \cdot 3 N D$. LCGWO also draws $2N$ values from randc, with an expected small number of redraws per negative value, and does an $O(N)$ memory update with an $O(H)$ memory. The extra work does not depend on $D$ beyond the move itself. On the objective's cost, the mean runtime per run is a descriptive quantity: for the shifted suite at 10 × 5000 it is 0.5907 s for LCGWO and 0.5877 s for GWO (with greedy replacement), and at 5000 × 10 it is 2.5106 s and 2.0629 s. These times include the objective's evaluation and depend on the machine, so we use them only to show that the per-epoch overhead is small relative to evaluation at short epoch counts and is visible when the number of epochs is large and the population small.

### 3.8 Relation to other GWO variants

Many variants change GWO's schedule. Mittal et al. (2016) replace the linear decrease of $a$ with an exponential one, and Long et al. (2018) use a nonlinear convergence factor for large-scale problems. Equation (5) belongs to this family: it changes the shape of $a_t$ and, unlike those schedules, has a shape that depends on $T$. Nadimi-Shahraki et al. (2021) add a dimension-learning-based hunting step to the leader-pull move, which changes how candidates are generated and not the coefficient distributions. The reviews by Faris et al. (2018) and Makhadmeh et al. (2024) catalog these and other modifications. LCGWO differs in the distance term of the move, which is the source of its translation invariance, and in the parameter memory, which has no counterpart in the variants above as far as we know (the survey caveat of Section 2.1 applies). Whether the combination is distinct enough to matter is the question of the experiments. In the spirit of Camacho Villalón et al. (2020) and Camacho-Villalón et al. (2022, 2026), we state it as a composition of operators: a distance-proportional step, a scheduled amplitude and a success-history scale.




## 4. Experimental Design

We evaluate LCGWO against GWO with greedy replacement on four problem suites at ten budget profiles of one total budget, and we run an ablation of LCGWO's components on the same problems, seeds and profiles. Every arm receives the same budget, seeds and initial populations, and tests are computed one dimension at a time. Suites are presented shifted first, because functions whose optimum is not at the origin are the evidence that counts for a GWO variant (Section 2.4). The design does not follow the CEC protocol (Section 4.7).

### 4.1 Problems

A *function-dimension cell* is one function at one dimension. A *test* is one cell at one budget profile (Section 4.3), so each suite contributes ten tests per cell to every contrast. Table 2 summarizes the suites; each contrast has 4430 tests.

**Table 2.** Problem suites: source, number of function-dimension cells, dimensions, optimal value, and number of tests per contrast (cells times ten profiles).

| Suite | Source | Cells | Dimensions $D$ | $f^*$ | Tests per contrast |
|---|---|---|---|---|---|
| shifted | 11 functions with a seeded shift (Section 4.1.1) | 66 | 10, 20, 30, 50, 80, 120 | 0 | 660 |
| CEC2014 | opfunu `cec2014`, F1–F30 (Liang et al., 2013) | 150 | 10, 20, 30, 50, 100 | $100k$ for function $k$ | 1500 |
| unshifted math | opfunu name-based functions (Van Thieu, 2024) | 207 | 10, 20, 30, 50, 80, 120 | declared by the library | 2070 |
| engineering | enoppy RWCO 2020 problems `\textcolor{red}{[pending: ref]}`{=latex} | 20 distinct problems | fixed per problem (2 to 48) | none published here | 200 |

#### 4.1.1 Shifted functions

The shifted suite has 11 functions at each of six dimensions. Each function is evaluated as $f_{\mathrm{sh}}(x) = f(x - o)$, where $f$ is the base function and $o \in \mathbb{R}^D$ a shift vector, in the CEC style: each coordinate is drawn as $o_d \sim U(0.8\,lb_d,\ 0.8\,ub_d)$, the optimum moves to $x^* = x^*_{\mathrm{base}} + o$, any coordinate with $x^*_d$ outside $[lb_d, ub_d]$ is redrawn until it lies inside, and $f^* = 0$. The generator is seeded with the triple (shift seed 2027, $D$, function index), so every algorithm sees the same $o$ for a given function and dimension, and the vectors for different dimensions are independent draws. They are stored in `shift_vectors.csv`. The bounds are not moved, so the suite tests sensitivity to where the optimum lies and not invariance to translation (Section 4.7).

**Table 3.** Shifted suite: base function, search domain (the same in every coordinate), and base optimum $x^*_{\mathrm{base}}$ before the shift. Eight functions come from opfunu (Van Thieu, 2024). Sphere, Rastrigin and Rosenbrock are implemented in the experiment framework, and the shift wrapper is the framework's. Every function uses the shift rule above and has $f^* = 0$.

| Base function | Search domain | Base optimum $x^*_{\mathrm{base}}$ |
|---|---|---|
| Ackley01 | $[-35, 35]^D$ | $\mathbf{0}$ |
| Alpine01 | $[-10, 10]^D$ | $\mathbf{0}$ |
| ChungReynolds | $[-100, 100]^D$ | $\mathbf{0}$ |
| Csendes | $[-1, 1]^D$ | $\mathbf{0}$ |
| DixonPrice | $[-10, 10]^D$ | nonzero, from the library |
| Griewank | $[-100, 100]^D$ | $\mathbf{0}$ |
| Rastrigin | $[-5.12, 5.12]^D$ | $\mathbf{0}$ |
| Rosenbrock | $[-30, 30]^D$ | $\mathbf{1}$ |
| Salomon | $[-100, 100]^D$ | $\mathbf{0}$ |
| Sphere | $[-100, 100]^D$ | $\mathbf{0}$ |
| Zacharov | $[-5, 10]^D$ | $\mathbf{0}$ |

Zacharov has an asymmetric box, so for it the origin is not the center of the domain even before the shift.

#### 4.1.2 CEC2014

The CEC2014 suite has 30 functions, F1 to F30, taken from the opfunu implementation of the 2014 definitions (Liang et al., 2013): three unimodal, thirteen simple multimodal, six hybrid and eight composition functions. They are shifted, and most are rotated, on the domain $[-100, 100]^D$, and $f^*_k = 100k$ for function $k$. We use the dimensions the suite defines up to 100, namely 10, 20, 30, 50 and 100, with 30 functions at each dimension. The budget is not the CEC budget (Section 4.3).

#### 4.1.3 Unshifted math functions, grouped by optimum location

The math suite takes the functions that opfunu provides by name, at $D = 10, 20, 30, 50, 80$ and $120$. It has 207 cells, with 36, 36, 35, 35, 33 and 32 functions at the six dimensions. Quartic and XinSheYang01 are excluded because they contain random noise terms, and Deb03 because it is NaN almost everywhere. Other cells are left out where the function cannot be used: OddSquare from $D = 30$ (its evaluation raises an error), Katsuura from $D = 80$ (overflow), Mishra07 at $D = 120$, and LennardJones at $D = 80$ and $120$ (the library returns a six-dimensional version, which the dimension filter drops).

We label each cell by where its optimum lies, evaluating the function at the origin and at the library's stated optimum (`optima.csv`). In the *origin* group, $f(\mathbf{0})$ equals the declared $f^*$ within $10^{-6}\max(1, |f^*|)$. In the *off-origin* group, $f(\mathbf{0})$ does not equal $f^*$ but $f(\mathbf{x}^*)$ does, for the library's $\mathbf{x}^*$. In the *unverified* group a declared $f^*$ exists but could not be confirmed: neither condition holds, so the declared value is not reproduced by the library's own optimum. The groups are sets of different functions, so a difference between groups is a difference between function sets, not between two versions of one function.

**Table 4.** Unshifted math suite, grouped by optimum location. Dimension ranges in parentheses show where a function has fewer than six cells.

| Group | Functions | Cells |
|---|---|---|
| origin | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura ($D \le 50$), Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum | 112 |
| off-origin | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic | 54 |
| unverified $f^*$ | Alpine02, Deb01, EggHolder, LennardJones ($D \le 50$), Mishra07 ($D \le 80$), OddSquare ($D \le 20$), Parsopoulos, Rana | 41 |

#### 4.1.4 Engineering problems

The engineering suite is the real-world constrained collection of enoppy (RWCO 2020) `\textcolor{red}{[pending: ref]}`{=latex}. The collection has 24 problems, and 21 were run. Three, PDP, PFSP and TRP, were not run, because earlier runs found no feasible point on them; we do not claim that no feasible point exists. Of the 21 run problems, RobotGripperProblem is a copy of StepConePulleyProblem (SCPP): the class bodies are identical apart from the name and a declared dimension of 7 that the framework repairs to 5, and the outcomes are identical. It is excluded from all tests and counts, which leaves 20 distinct problems and 200 tests per contrast, and Appendix A lists it as a duplicate.

Table 5 gives each problem's definition as the library implements it. No engineering problem has an optimal value in the library (`f_global` is empty), so no error to $f^*$ is defined. The constraints were counted from the library's code, and the integer variables are those the library truncates in its evaluation.

**Table 5.** Engineering problems as run: label as in the data (`Enoppy_<label>_<D>D`), dimension $D$, numbers of inequality ($n_g$) and equality ($n_h$) constraints, integer variables as enforced by the library, range of the variable bounds (smallest and largest lower bound $l$, smallest and largest upper bound $u$; per-variable bounds are in the library) and best known objective value.

| Label | Problem | $D$ | $n_g$ | $n_h$ | Integer variables | Bounds | Best known |
|---|---|---|---|---|---|---|---|
| HENDC1P | Heat exchanger network design, case 1 | 9 | 0 | 8 | 0 | $l \in [0, 10^3]$, $u \in [10, 2\times10^6]$ | none published here |
| HENDC2P | Heat exchanger network design, case 2 | 11 | 0 | 9 | 0 | $l \in [0, 10^4]$, $u \in [0.05074, 2.05\times10^6]$ | none published here |
| HPP | Haverly's pooling problem | 9 | 2 | 4 | 0 | $l = 0$, $u \in [100, 200]$ | none published here |
| BPSP | Blending-pooling-separation problem | 38 | 0 | 32 | 0 | $l = 0$, $u \in [0.5, 150]$ | none published here |
| PINBNSP | Propane, isobutane, n-butane nonsharp separation | 48 | 0 | 38 | 0 | $l \in [0, 0.85]$, $u \in [1, 150]$ | none published here |
| OOAUP | Optimal operation of an alkylation unit | 7 | 14 | 0 | 0 | $l \in [0, 2000]$, $u \in [20, 4000]$ | none published here |
| RNDP | Reactor network design | 6 | 1 | 4 | 0 | $l \in [0, 10^{-5}]$, $u \in [1, 16]$ | none published here |
| PS01P | Process synthesis 01 | 2 | 2 | 0 | 1 | $l = 0$, $u \in [1.6, 1.99]$ | none published here |
| PSADP | Process synthesis and design | 3 | 1 | 1 | 1 | $l \in [0, 0.5]$, $u \in [1.4, 1.99]$ | none published here |
| PS02P | Process synthesis 02 | 7 | 9 | 0 | 4 | $l = 0$, $u \in [1.99, 100]$ | none published here |
| MPBP | Multi-product batch plant | 10 | 13 | 0 | 3 | $l \in [1, 250]$, $u \in [3.99, 2500]$ | none published here |
| WMSRP | Weight minimization of a speed reducer | 7 | 11 | 0 | 0 | $l \in [0.7, 17]$, $u \in [0.8, 28]$ | none published here |
| ODIRSP | Optimal design of an industrial refrigeration system | 14 | 15 | 0 | 0 | $l = 0.001$, $u = 5$ | none published here |
| CCSDP | Tension/compression spring design | 3 | 4 | 0 | 0 | $l \in [0.05, 2]$, $u \in [1.3, 15]$ | none published here |
| PVDP | Pressure vessel design | 4 | 4 | 0 | 2 | $l \in [1, 10]$, $u \in [99.99, 200]$ | none published here |
| WBDP | Welded beam design | 4 | 5 | 0 | 0 | $l \in [0.1, 0.125]$, $u \in [2, 10]$ | none published here |
| TBTDP | Three-bar truss design | 2 | 3 | 0 | 0 | $l = 0$, $u = 1$ | none published here |
| MDCBDP | Multiple disk clutch brake design | 5 | 8 | 0 | 0 | $l \in [0, 90]$, $u \in [3.99, 1000.99]$ | none published here |
| PGTDOP | Planetary gear train design optimization | 9 | 10 | 1 | 9 | $l \in [0, 48]$, $u \in [5.99, 124.99]$ | none published here |
| SCPP | Step-cone pulley | 5 | 8 | 3 | 0 | $l = 0$, $u \in [60, 90]$ | none published here |
| RobotGripperProblem | Robot gripper (duplicate of SCPP, excluded from all tests) | 5 | 8 | 3 | 0 | $l = 0$, $u \in [60, 90]$ | none published here |

In PGTDOP the library truncates every variable to an integer. The other problems with zero integer variables have no integer rule, whatever the original formulation says.

Five of the 20 tested problems (BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP) had no feasible run for either algorithm at any profile, and 15 had a feasible run at some profile. The five stay inside the Holm families of Section 4.5 and are decided by violation rank, not tied (Section 5.4). They differ from the three problems that were not run, which were left out before the study. The duplicate RobotGripperProblem is never feasible either and is counted separately.

*What the search minimizes.* The algorithms contain no constraint-handling rule. The framework builds each problem by calling the library's class without a penalty function, so the library's default static penalty applies, and the search minimizes

$$f(x) + w \sum_k \max(0, c_k(x)), \qquad w = 10^{8}, \tag{10}$$

where $c_k$ is $g_k(x)$ for an inequality and $|h_k(x)| - 10^{-4}$ for an equality, and integer variables are truncated inside the evaluation. Feasibility enters only the analysis: for each final solution the framework computes the violation $\sum_k \max(0, g_k) + \sum_k \max(0, |h_k| - 10^{-6})$, with non-finite constraint values replaced by large finite ones, and a run is feasible when its violation is at most $10^{-6}$. The two equality tolerances differ, which is a threat to validity (Section 4.7). The framework repairs PGTDOP, whose upstream evaluation unpacks seven names from six values, and the equality constraints of SCPP and the duplicate, which the library returns as a nested array.

#### 4.1.5 Landscape figure

Figure 2 shows four functions as surfaces (a1 to a4) and contour maps (b1 to b4), with the origin marked $\times$ and the optimum $\mathbf{x}^*$ marked $\star$. Ackley01 and Griewank are drawn in two variables, with the optimum at the origin. Panels 3 and 4 are slices of $D = 10$ problems through $\mathbf{x}^*$ (coordinates 1 and 2 vary over the bounds, 3 to 10 are fixed at $\mathbf{x}^*$): the shifted Ackley01 with the shift vector used in the runs, and CEC2014 F10, the shifted Schwefel function with $f^* = 1000$.

![Landscapes of Ackley01 on $[-35, 35]^2$ (a1, b1) and Griewank on $[-100, 100]^2$ (a2, b2), and of two-dimensional slices through $\mathbf{x}^*$ of the shifted Ackley01 at $D = 10$ as run (a3, b3) and of CEC2014 F10 (a4, b4). Top: surfaces. Bottom: contour maps. The origin is marked $\times$, the optimum $\mathbf{x}^*$ $\star$. A slice at $D = 10$ is illustrative: it is not the function at $D = 10$, and a function at $D = 30$ or $D = 120$ is not seen in two variables.](figures/fig_landscape.pdf){width=100%}

### 4.2 Algorithms and ablation variants

Section 3 gives both algorithms in full. GWO (with greedy replacement) is not the original, because Mirjalili et al. (2014) replace every wolf unconditionally. LCGWO also uses greedy replacement, so the comparison isolates the move, the schedule and the memory and not the replacement rule. The ablation uses five variants that run through one code path and differ in one setting each (Table 6).

**Table 6.** Ablation variants of LCGWO. $f_A, f_C$ are the scales of $A$ and $C$; "randc" is the truncated Cauchy sampling of Section 3.3.

| Variant | $f_A, f_C$ | Memory update | Schedule |
|---|---|---|---|
| LC-full | randc($M_f$) | yes | log |
| LC-noUpd | randc(0.5) | never | log |
| LC-noMem | 0.5 fixed | none | log |
| LC-lin | randc($M_f$) | yes | linear, $2 - 2t/T$ |
| LC-lin-noMem | 0.5 fixed | none | linear |

LC-full repeats LCGWO's steps and random draws exactly, and it gives the same win-tie-loss outcome as LCGWO from the main run in 4430 of 4430 tests. We call this comparison `full_check`. It is a reproducibility check and not a contrast.

The ablation has seven contrasts (Table 7), each first arm against second arm with counts from the first arm's side and 4430 tests. The identifier in the first column is the one used in the ledger and the appendix.

**Table 7.** The seven ablation contrasts. Rows 1–3 isolate the memory, rows 4–5 compare schedules, and rows 6–7 compare a variant with GWO.

| Identifier | First arm vs second arm | What it compares |
|---|---|---|
| `memory_total` | LC-full vs LC-noMem | The whole memory block (Cauchy sampling plus adaptation) against fixed $f = 0.5$. |
| `adaptation` | LC-full vs LC-noUpd | Memory updates against Cauchy sampling around a fixed 0.5. |
| `cauchy` | LC-noUpd vs LC-noMem | Cauchy sampling around 0.5, without adaptation, against fixed 0.5. |
| `schedule_mem` | LC-full vs LC-lin | Log against linear schedule, with memory. |
| `schedule_nomem` | LC-noMem vs LC-lin-noMem | Log against linear schedule, without memory. |
| `schedule_only` | LC-noMem vs GWO | The invariant move plus the log schedule, against GWO. It changes both the distance term and the schedule, with $f = 0.5$ fixed and no memory. |
| `invariant` | LC-lin-noMem vs GWO | The distance-term change under GWO's linear schedule and $f = 0.5$. |

In `invariant`, the two arms share the initialization, the linear schedule, the distributions of $A$ and $C$, the clipping, the greedy replacement and the random-number stream (LC-lin-noMem makes no randc draws). The only difference is the distance term, $A\,C\,|X_j - x|$ against GWO's $A\,|C X_j - x|$, so $C$ moves from the leader onto the distance. This is the cleanest contrast in the study. `schedule_only` changes the distance term and the schedule together, so we always describe it as the invariant move plus the log schedule. No arm combines GWO's own move with the log schedule, so the schedule and the move cannot be separated in this design.

### 4.3 Budget and profiles

Every run has exactly 50,000 function evaluations, the initial population included. A profile is a pair of epochs $E$ and population size $N$ with $E \cdot N = 50{,}000$: the initial population costs $N$ evaluations and the search evolves $T = E - 1$ epochs of $N$ evaluations each. Both schedules reach $a = 0$ at $t = T$. There are 10 profiles (Table 8).

**Table 8.** Budget profiles: epochs $E$, population size $N$ and evolved epochs $T = E - 1$.

| Profile ($E \times N$) | $T$ |
|---|---|
| $10 \times 5000$ | 9 |
| $25 \times 2000$ | 24 |
| $50 \times 1000$ | 49 |
| $100 \times 500$ | 99 |
| $200 \times 250$ | 199 |
| $250 \times 200$ | 249 |
| $500 \times 100$ | 499 |
| $1000 \times 50$ | 999 |
| $2000 \times 25$ | 1999 |
| $5000 \times 10$ | 4999 |

We run 30 independent runs per arm and cell, with seeds 1000 to 1029. Run $i$ uses seed $1000 + i$ for every arm, so all arms start from the same initial population and the tests are paired by seed. The pairing concerns the start only: arms that draw different numbers of random values diverge after initialization. The ablation arms and GWO share the seeds in the same way, including the two contrasts that pair an ablation arm with GWO from the main run.

LCGWO and GWO come from the main run, cmenlab commit `2145c99`, and the five ablation variants from the ablation run, commit `d69111f`, which has the same design, suites, profiles, seeds and shift seed. Both runs used Python 3.13.15, cmenpy 2026b2, cmenlab 2026a0, opfunu-core 2026.0, enoppy-core 0.1.2.1 and NumPy 2.5.4.

### 4.4 Measures

*Error and success.* For the shifted, CEC2014 and math suites the error of a run is $e = f(x_{\mathrm{best}}) - f^*$ with the declared $f^*$. Values within $10^{-8}$ of $f^*$ are set to $f^*$, the CEC convention (Liang et al., 2013), before any statistic is taken, and a run succeeds when $e \le 10^{-8}$. The exact-hit rate of a group (Section 4.1.3) is the mean over its cells of the percentage of runs that succeed. In the unverified group the declared $f^*$ is not confirmed, so error and success there are relative to a value the optimum may not attain, and the exact-hit rate is not reported for it.

*Engineering.* No $f^*$ is available (Table 5), so the measures are the share of the 30 runs that end feasible, the constraint violation of the final solution (Section 4.1.4), and the median penalized objective over the feasible runs. A problem with no feasible run has no median objective.

*Runtime.* Mean seconds per run, from the main run, is descriptive only and is not tested (Section 3.7). The runs used an Intel Core i5-12600KF, 16 logical CPUs, 31 GB RAM; 16 parallel workers (n_jobs=-1), so the times include contention.

*Traces.* For LC-full, LC-noUpd and LC-lin, the ablation run records per epoch the schedule value $a$, the success rate (the share of wolves whose child improved), the means of the sampled $f_A$ and $f_C$, and the mean, standard deviation and write pointer of $M_f$ (every epoch up to 100 epochs, then about 100 evenly spaced epochs). We summarize each run in five phases (0 to 20 %, up to 80 to 100 %), averaged over runs and, where stated, over suites. The traces answer RQ4 and are descriptive.

*Convergence curves.* Figure 3 shows the median over the 30 runs of the best-so-far error against evaluations, from the stored trajectories. Its four panels come from a fixed list in the figure script: shifted Ackley01 and Rastrigin and CEC2014 F1 and F10, all at $D = 30$, at profiles 100 × 500 and 1000 × 50. The list was set when the script was written, before any convergence curve was plotted, but after the win, tie and loss counts were known. The panels are illustrative and not representative of the suites.

The analysis is fixed-budget: all tests use the final value of each run. We do not analyze evaluations to a target, because that depends on a threshold we do not fix.

### 4.5 Statistical protocol

A *block* is one contrast, one suite, one dimension and one profile; engineering has one block per profile. Each test uses only the two arms of its contrast. The protocol follows the usual non-parametric practice (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Pairwise test.* For each cell and profile we compare the 30 final values, paired by seed, with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$ (SciPy defaults). Zero differences are dropped, and if every difference is zero the pair is a tie with $p = 1$.

*Multiplicity.* The Holm procedure (Holm, 1979) is applied within one block, across its cells. The family sizes are 11 for the shifted suite, 30 for CEC2014, 32 to 36 for the math suite, and 20 for the engineering suite. The three optimum groups of the math suite are reporting strata and not separate families, so the unverified cells and the five never-feasible engineering problems are inside the Holm family of their block. There is no correction across contrasts, suites, dimensions or profiles, so each ablation contrast is its own family (Section 4.7).

*Win, tie, loss.* From the first arm's side, a cell is a tie if the Holm-adjusted $p \ge 0.05$, and otherwise a win or a loss according to the sign of the signed-rank sum. Ties in which both arms reach $f^*$ in every one of the 30 runs (*ceiling ties*) are reported separately from inconclusive ties. A sum of wins, ties and losses over dimensions, profiles or both is a summary of per-dimension tests and not a test; we state this here and in the captions of such sums, and give the per-dimension counts wherever a claim depends on dimension.

*Effect size.* For each cell we compute the Vargha–Delaney $A_{12}$ (Vargha & Delaney, 2000) as $P(\text{first better}) + \tfrac{1}{2}P(\text{tie})$ over all $30 \times 30$ pairs of runs, on the same values the test uses. It is unpaired, so it does not use the pairing by seed, and values above 0.5 favor the first arm. We report the mean of $A_{12}$ over the cells of a suite or group, and Appendix B prints it per contrast, suite, dimension and profile. A mean of $A_{12}$ is descriptive only.

*Feasibility first.* For engineering problems the 60 runs of the two arms are ranked jointly by Deb's feasibility rules `\textcolor{red}{[pending: ref]}`{=latex}: a feasible run beats an infeasible one, two feasible runs compare by objective, and two infeasible runs compare by violation. Ties get average ranks. The Wilcoxon test then runs on the paired ranks. A problem on which neither arm ever reaches a feasible point is therefore decided by violation, not tied. This is an analysis rule, not a selection rule: the algorithms select by the penalized objective alone (Section 4.1.4).

*Reading the tables.* Bold marks only the Holm-significant winner of a contrast. Appendix A gives every test of the main contrast, and Supplementary file S1 every paired test of every contrast, with $A_{12}$ and the adjusted $p$-value.

### 4.6 Exploratory status and scope

LCGWO became the focus of this paper after the main run had shown it to be the strongest of the algorithms run. No hypothesis about LCGWO and no confirmatory profile was registered for these data, and the ablation was added afterwards. Every analysis in this paper is therefore exploratory. We pose the four research questions of Section 1 and not hypotheses, we do not call any profile primary or confirmatory, and all ten are reported alike. An earlier variant by the authors, with a closely related log-type schedule, a non-invariant move and $C = a\,r_2$, was evaluated in the same runs, was the subject of an earlier pre-registration, and is not carried forward. The comparator in this paper is GWO with greedy replacement, and nothing else is compared with LCGWO outside the ablation.

### 4.7 Threats to validity

This is the one full list of limitations; other sections point to it.

*No state-of-the-art comparators.* The only comparator is GWO. LCGWO borrows SHADE's memory (Section 2.3), so whether a GWO-family method with a success-history memory competes with SHADE-family DE is not answered. L-SHADE, jSO, NL-SHADE-RSP and CMA-ES were not run.

*Budget.* The budget is 50,000 evaluations at every dimension, against $10^4 D$ in the CEC protocol ($10^6$ at $D = 100$). Results describe a restricted budget, and at high $D$ the early part of the search, and they cannot be compared with published CEC2014 tables. Profiles with a very large population, such as $10 \times 5000$, evolve only 9 epochs. The log schedule depends on $t$ and $T$, so a difference between profiles is a difference in budget split and in the shape of $a(t)$ at once.

*Shifted suite.* There is one shift vector per function and dimension, so a result on a function is a result for one optimum location. The bounds are not moved, so the origin, the center of the box and the mean of a uniform initial population still coincide, and the suite tests sensitivity to the optimum's location, not invariance. Seven of its eleven base functions (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) are origin-group functions of the math suite (Table 4).

*Rotation.* We run no rotation test. The LCGWO move is invariant to translation under the conditions of Section 3.4. Both moves are invariant to positive per-coordinate scaling, and neither is invariant to rotation. The math and shifted suites are not rotated and may favor coordinate-wise search; only CEC2014 contains rotated functions.

*Exploratory design.* The study was designed after the main run (Section 4.6). The contrasts, the tolerance of $10^{-8}$ and the grouping of the math functions are fixed by us, and any pattern we report needs a registered replication before it counts as confirmed.

*Multiplicity.* Holm correction is applied within a block and not across the seven contrasts, the ten profiles, the suites or the dimensions. Each contrast has 4430 tests, so some significant cells are expected by chance, and we read patterns across profiles and dimensions, not single cells.

*Memory.* We test no memory size other than $H = 6$. The Lehmer mean and the truncation of the Cauchy draw push the sampled factors upward even when no selection acts (Section 3.6), so part of any rise in $M_f$ may be drift and not learning, and no no-selection control was run.

*Statistics.* With 30 runs the power to detect small effects is limited. $A_{12}$ is unpaired and has no confidence interval. Functions in a suite are not independent samples of a population of problems, so the counts describe this set only, and family sizes differ by suite. Contrasts that pair an ablation arm with GWO from the main run rely on shared seeds and initial populations (Section 4.3).

*Math suite.* Unusable cells are left out (Section 4.1.3). The unverified group has a declared $f^*$ that the library's own optimum does not reproduce, and the optimum groups are sets of different functions, so group differences are confounded with function identity.

*Engineering.* The search and the analysis use different equality tolerances ($10^{-4}$ and $10^{-6}$), so a run can minimize the penalized objective and still be called infeasible, and a run counted as feasible can carry a small residual penalty. No sensitivity analysis on the tolerance was run. The penalty is static and feasibility enters only the analysis, so the results describe the algorithms under this penalty and not their handling of constraints. Five of the 20 problems never reached a feasible point (Section 4.1.4), and the three problems not run (PDP, PFSP, TRP) gave no feasible point in earlier runs. PGTDOP and the SCPP pair run on repaired versions. `\textcolor{red}{[pending: check]}`{=latex}

*Implementation.* A greedy GWO is a stronger baseline than the original, and our results do not describe the original. Runtimes depend on the machine.

### 4.8 Future work not run

None of the following is reported. First, comparison with state-of-the-art methods at CEC budgets scaled with $D$: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001). Second, other GWO variants such as mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) and I-GWO (Nadimi-Shahraki et al., 2021). Third, the CEC2017 and CEC2022 suites (Awad et al., 2016; Kumar et al., 2021). Fourth, rotated versions of the math and shifted functions. Fifth, shifted suites with the bounds moved too. Sixth, other memory sizes $H$, a no-selection control for the upward drift of the memory, and a variant that combines GWO's own move with the log schedule. A registered replication of Sections 5 and 6 would also be needed to move any finding from exploratory to confirmed.




## 5. Results: LCGWO vs GWO

This section compares LCGWO with GWO (with greedy replacement) at an equal budget of 50000 evaluations, one suite and one dimension at a time, and answers RQ1 and RQ2. Tests, W/T/L convention and effect size are defined in Section 4.5, and counts are from LCGWO's side. The comparison has 4430 tests: 66 shifted problems, 150 CEC2014 problems, 207 unshifted function–dimension cells and 20 engineering problems, each at ten profiles. The analyzes are exploratory (Section 4.6), so an isolated cell is weak evidence. The tables carry no bold; Appendix A has the per-problem results with significant winners in bold.

### 5.1 Shifted functions

The shifted suite comes first because it removes the optimum from the origin. Tables 9 and 10 give the W/T/L counts per dimension at all ten profiles, split by profile only for width.

**Table 9.** Shifted functions, LCGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| $10$ | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 | 11/0/0 |
| $20$ | 4/7/0 | 10/1/0 | 10/1/0 | 11/0/0 | 11/0/0 |
| $30$ | 1/8/2 | 10/0/1 | 9/1/1 | 8/3/0 | 9/2/0 |
| $50$ | 1/2/8 | 6/4/1 | 8/2/1 | 8/1/2 | 8/1/2 |
| $80$ | 2/1/8 | 0/6/5 | 6/3/2 | 7/1/3 | 7/1/3 |
| $120$ | 1/1/9 | 0/2/9 | 0/6/5 | 7/0/4 | 7/1/3 |
| All $D$ (summary) | 19/20/27 | 36/14/16 | 44/13/9 | 52/5/9 | 53/5/8 |

**Table 10.** Shifted functions, LCGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (11 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| $10$ | 11/0/0 | 8/3/0 | 6/5/0 | 6/4/1 | 7/0/4 |
| $20$ | 10/1/0 | 11/0/0 | 8/3/0 | 7/2/2 | 7/2/2 |
| $30$ | 9/2/0 | 8/3/0 | 7/3/1 | 7/1/3 | 8/0/3 |
| $50$ | 8/0/3 | 7/1/3 | 7/1/3 | 7/0/4 | 7/0/4 |
| $80$ | 8/1/2 | 7/1/3 | 7/0/4 | 7/0/4 | 7/0/4 |
| $120$ | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 | 7/0/4 |
| All $D$ (summary) | 53/4/9 | 48/8/10 | 42/12/12 | 41/7/18 | 43/2/21 |

LCGWO wins more functions than it loses in most dimension–profile cells, and at 10 and 20 dimensions at every profile. The losses sit at high dimension with few epochs. At 10 × 5000 the counts are 1/2/8 at $D = 50$, 2/1/8 at $D = 80$ and 1/1/9 at $D = 120$, and the sum over dimensions is 19/20/27. At 25 × 2000 the same pattern appears at $D = 80$ and $D = 120$ (0/6/5 and 0/2/9), and at 50 × 1000 only at $D = 120$. From 100 × 500 onward LCGWO has more wins than losses at every dimension. At the long-epoch end it again loses four functions at each of $D = 50$, 80 and 120 at 5000 × 10 (7/0/4); Tables A1–A60 show which. Over all dimensions and profiles the summary is 431/90/139, with a mean $\hat{A}_{12}$ of 0.712.

Ties are rare on the shifted suite: only 1 of 90 tied cells has both arms at $f^*$ in every run, so nearly all shifted ties are inconclusive rather than saturated.

### 5.2 CEC2014

Tables 11 and 12 follow the layout of Section 5.1 for the 30 CEC2014 functions at each of five dimensions.

**Table 11.** CEC2014, LCGWO vs GWO: W/T/L per dimension at the five profiles with the fewest epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 |
|---|---|---|---|---|---|
| $10$ | 10/19/1 | 11/19/0 | 12/16/2 | 14/15/1 | 15/13/2 |
| $20$ | 12/14/4 | 14/14/2 | 15/11/4 | 13/14/3 | 15/10/5 |
| $30$ | 10/17/3 | 11/15/4 | 15/9/6 | 16/7/7 | 16/8/6 |
| $50$ | 7/14/9 | 12/11/7 | 14/10/6 | 14/9/7 | 16/8/6 |
| $100$ | 2/14/14 | 5/14/11 | 11/10/9 | 14/8/8 | 17/4/9 |
| All $D$ (summary) | 41/78/31 | 53/73/24 | 67/56/27 | 71/53/26 | 79/43/28 |

**Table 12.** CEC2014, LCGWO vs GWO: W/T/L per dimension at the five profiles with the most epochs (30 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|
| $10$ | 13/14/3 | 11/15/4 | 9/17/4 | 11/13/6 | 8/14/8 |
| $20$ | 14/12/4 | 16/9/5 | 15/10/5 | 15/10/5 | 14/7/9 |
| $30$ | 16/9/5 | 16/9/5 | 15/9/6 | 14/11/5 | 14/8/8 |
| $50$ | 16/8/6 | 15/9/6 | 16/7/7 | 16/8/6 | 15/8/7 |
| $100$ | 18/4/8 | 18/4/8 | 17/4/9 | 17/5/8 | 16/5/9 |
| All $D$ (summary) | 77/47/26 | 76/46/28 | 72/47/31 | 73/47/30 | 67/42/41 |

As on the shifted suite, LCGWO has more wins than losses in most cells, and the exceptions are at the highest dimension with few epochs: at $D = 100$ the counts are 2/14/14 at 10 × 5000 and 5/14/11 at 25 × 2000, and at $D = 50$ and 10 × 5000 it is 7/14/9. At 5000 × 10 wins and losses are equal at $D = 10$ (8/14/8), and the margin narrows at $D = 20$ and $D = 30$ (14/7/9 and 14/8/8). The sum over all dimensions and profiles is 676/532/292 (mean $\hat{A}_{12}$ 0.611). CEC2014 has many ties, and none has both arms at $f^*$ in every run (0 of 532), so all are inconclusive. The per-function results are in Tables A61–A110.

### 5.3 Unshifted math functions, by location of the optimum

The unshifted math suite is split by where the optimum lies (Section 4.1.3): at the origin, off the origin with a verified optimum, or with a declared $f^*$ that could not be confirmed. Tables 13 to 15 give each group at four profiles. Over all dimensions and profiles the group sums are 87/443/590 for the origin group, 304/97/139 off the origin and 183/186/41 for unverified optima, and 574/726/770 for the whole suite.

**Table 13.** Unshifted math, origin-centered group, LCGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 0/19/0 | 1/17/1 | 2/13/4 | 2/11/6 |
| $20$ | 3/12/4 | 1/11/7 | 2/9/8 | 2/8/9 |
| $30$ | 2/10/7 | 1/10/8 | 2/9/8 | 1/9/9 |
| $50$ | 2/4/13 | 2/3/14 | 1/7/11 | 1/3/15 |
| $80$ | 1/4/13 | 0/2/16 | 1/3/14 | 2/1/15 |
| $120$ | 2/5/11 | 0/2/16 | 1/2/15 | 2/1/15 |
| All $D$ (summary) | 10/54/48 | 5/45/62 | 9/43/60 | 10/33/69 |

**Table 14.** Unshifted math, off-origin group (verified optimum), LCGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 1/8/0 | 5/4/0 | 4/3/2 | 3/4/2 |
| $20$ | 5/2/2 | 6/3/0 | 7/1/1 | 6/2/1 |
| $30$ | 5/1/3 | 6/1/2 | 6/2/1 | 6/2/1 |
| $50$ | 4/0/5 | 6/1/2 | 6/1/2 | 3/4/2 |
| $80$ | 4/1/4 | 5/0/4 | 6/1/2 | 4/0/5 |
| $120$ | 4/1/4 | 4/0/5 | 4/0/5 | 4/0/5 |
| All $D$ (summary) | 23/13/18 | 32/9/13 | 33/8/13 | 26/12/16 |

**Table 15.** Unshifted math, group with an unconfirmed declared $f^*$, LCGWO vs GWO: W/T/L per dimension at four profiles. The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|
| $10$ | 2/6/0 | 3/5/0 | 4/3/1 | 3/3/2 |
| $20$ | 1/6/1 | 2/4/2 | 3/2/3 | 3/2/3 |
| $30$ | 3/4/0 | 3/3/1 | 3/3/1 | 4/1/2 |
| $50$ | 3/4/0 | 2/4/1 | 3/4/0 | 3/3/1 |
| $80$ | 3/3/0 | 3/3/0 | 4/2/0 | 4/2/0 |
| $120$ | 3/2/0 | 4/1/0 | 4/1/0 | 4/1/0 |
| All $D$ (summary) | 15/25/1 | 17/20/4 | 21/15/5 | 21/12/8 |

The losses sit in the origin group. At 100 × 500 and $D = 50$ the origin group has 2/3/14, the off-origin group 6/1/2 and the unverified group 2/4/1. LCGWO has more wins than losses in most off-origin and unverified cells, and fewer in almost all origin cells. The mean $\hat{A}_{12}$ is 0.284 for the origin group and 0.674 off the origin (descriptive).

Exact-hit rates, the mean percentage of runs within $10^{-8}$ of $f^*$ over the cells of a group, show the same split (Table 16). Over all dimensions and profiles GWO reaches the origin optimum in 51.547 % of the runs and LCGWO in 34.431 %, and off the origin the order reverses (GWO 3.790 %, LCGWO 28.062 %). At 10 × 5000 the two are close on the origin group (10.943 % and 11.478 %), and GWO's advantage grows with the number of epochs.

**Table 16.** Exact-hit rate (mean percentage of runs within $10^{-8}$ of $f^*$) on the unshifted math cells with a verified optimum, by group and profile. The unverified group is not included, because its declared $f^*$ could not be confirmed.

| Group | Algorithm | 10 × 5000 | 100 × 500 | 1000 × 50 | 5000 × 10 | All profiles |
|---|---|---|---|---|---|---|
| Origin | GWO | 10.943 | 40.912 | 73.145 | 77.799 | 51.547 |
| Origin | LCGWO | 11.478 | 33.428 | 46.384 | 40.252 | 34.431 |
| Off-origin | GWO | 3.642 | 3.889 | 3.765 | 4.012 | 3.790 |
| Off-origin | LCGWO | 4.074 | 25.309 | 39.506 | 33.704 | 28.062 |

Many origin ties are saturated: of the origin ties over all profiles, 228 of 443 have both arms at $f^*$ in every run, against 18 of 97 off the origin and 0 of 186 for unverified optima. A difference in W/T/L between the origin group and the others is therefore partly a difference in how often both algorithms solve the problem.

*Does the result depend on where the optimum lies (RQ2)?* On shifted functions, CEC2014 and the off-origin and unverified math groups LCGWO wins more than it loses, and on the origin group it loses. The residual-step account of GWO's origin advantage is derived in Section 3.4 and discussed in Section 7.3. The invariant contrast, which makes only the distance-term change under GWO's linear schedule and $f = 0.5$, is a first check on it. Summed over profiles it loses on the off-origin group (150/115/275), but the sum hides the profile. From 200 × 250 to 1000 × 50 it is level or ahead there (25/8/21 at 200 × 250, 25/10/19 at 500 × 100 and 23/8/23 at 1000 × 50), and its losses come from the short profiles (0/21/33 at 10 × 5000) and from 5000 × 10 (0/0/54). The distance-term change therefore accounts for part of the off-origin result at mid profiles, and the full algorithm's wins at the other profiles need components that this contrast lacks. No arm combines GWO's move with the log schedule, so the schedule and the move cannot be separated here. Section 6 examines the components.

### 5.4 Engineering problems

The engineering suite has 20 distinct problems, each at its own dimension (Section 4.1.4). Feasibility comes first in the ranking rule of these tests (Section 4.5); it is an analysis rule, and the search minimizes the library's penalized objective.

Five of the 20 tested problems, BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP, had no feasible run for either algorithm at any profile. These are not ties: when neither arm is feasible, the two are ranked by constraint violation and the paired ranks are tested, so a never-feasible problem can be a win or a loss. The other 15 problems had a feasible run at some profile, although at an individual profile some of them also lack one (HPP at 10 × 5000). Table 17 therefore splits the counts into the 15 problems with a feasible run and the 5 never-feasible problems. PDP, PFSP and TRP were not run, because earlier runs found no feasible point on them, and the duplicate RobotGripperProblem is excluded from all tests.

**Table 17.** Engineering problems, LCGWO vs GWO: W/T/L per profile over all 20 problems, over the 15 problems with a feasible run at some profile (ranked feasibility first) and over the 5 never-feasible problems (decided by violation rank), and the mean feasibility rate over the 20 problems. W/T/L sums are summaries, not tests; the feasibility rates are descriptive.

| Profile | All 20 problems | 15 problems with a feasible run | 5 never-feasible problems | Mean feasibility, LCGWO (%) | Mean feasibility, GWO (%) |
|---|---|---|---|---|---|
| 10 × 5000 | 9/7/4 | 6/7/2 | 3/0/2 | 57.2 | 57.5 |
| 25 × 2000 | 7/10/3 | 5/8/2 | 2/2/1 | 59.3 | 59.0 |
| 50 × 1000 | 7/8/5 | 5/6/4 | 2/2/1 | 60.3 | 58.2 |
| 100 × 500 | 8/8/4 | 5/7/3 | 3/1/1 | 59.8 | 59.3 |
| 200 × 250 | 8/7/5 | 5/6/4 | 3/1/1 | 60.3 | 59.7 |
| 250 × 200 | 8/6/6 | 5/5/5 | 3/1/1 | 60.0 | 59.3 |
| 500 × 100 | 7/6/7 | 4/5/6 | 3/1/1 | 59.5 | 59.3 |
| 1000 × 50 | 7/5/8 | 4/4/7 | 3/1/1 | 59.3 | 59.2 |
| 2000 × 25 | 6/5/9 | 2/5/8 | 4/0/1 | 57.5 | 58.2 |
| 5000 × 10 | 3/5/12 | 1/4/10 | 2/1/2 | 56.3 | 57.0 |
| All profiles (summary) | 70/67/63 | 42/57/51 | 28/10/12 |  |  |

The result depends on the profile, and a level over profiles has no meaning without it. On the 15 problems with a feasible run LCGWO leads at 10 × 5000 (6/7/2) and 25 × 2000 (5/8/2), the two are level at 250 × 200 (5/5/5), and at 5000 × 10 LCGWO trails (1/4/10). On the five never-feasible problems the counts are 3/0/2 at 10 × 5000 and 2/1/2 at 5000 × 10, and 28/10/12 over all profiles; they say which arm ends with the smaller violation, not which finds a good feasible solution. Over all 20 problems and profiles the sum is 70/67/63 (mean $\hat{A}_{12}$ 0.541). The mean feasibility rates are close at every profile (57.2 % against 57.5 % at 10 × 5000, and 56.3 % against 57.0 % at 5000 × 10) and do not separate the arms. With 20 tests per profile each count is a single problem.

### 5.5 Convergence and the overview heatmap

Figure 3 shows the median error against evaluations for four problems at $D = 30$, at two profiles. The panels come from a fixed list (Section 4.4); they illustrate and do not sample, and the tables carry the claims.

![Median over 30 runs of the error $f - f^*$ against evaluations (logarithmic scale) for LCGWO (solid) and GWO (dashed) on shifted Ackley01, shifted Rastrigin, CEC2014 F1 and CEC2014 F10, all at $D = 30$. Upper row: 100 × 500. Lower row: 1000 × 50. The four panels are illustrative, not representative.](figures/fig_convergence_ilsm.pdf){width=100%}

At 100 × 500, LCGWO descends earlier than GWO on the three panels other than CEC2014 F10 and ends lower on CEC2014 F1; on shifted Ackley01 and Rastrigin GWO closes most of the gap in the last fifth of the budget, and on F10 GWO ends below LCGWO. At 1000 × 50, LCGWO descends well ahead on all four problems. On shifted Ackley01, shifted Rastrigin and F10 its curve then flattens and GWO's median falls below it near the end, while on F1 LCGWO stays below throughout. The plateau is consistent with a loss of progress late in the run at small populations (Section 6.3), but the figure does not test that reading.

Figure 4 summarizes the W/T/L tables of Sections 5.1 to 5.4, with each cell colored by $(W - L)/(W + T + L)$.

![Overview of the main contrast: W/T/L per dimension (rows) and profile (columns) for the four suites. Color is $(W-L)/(W+T+L)$: blue where LCGWO is better, orange where GWO is better. Engineering has one row, since each problem has its own dimension.](figures/fig_wtl_heatmap.pdf){width=100%}

On the shifted panel the blue is darkest at low dimension and mid profiles, and the orange cells sit at high dimension and few epochs. The CEC2014 panel is mostly light blue, with orange cells in the 100-dimension row at the shortest profiles. The unshifted math panel is light blue at low dimension and turns orange from 50 dimensions on. The engineering panel has blue columns at short-epoch profiles and orange ones at the long-epoch end. No single profile favors LCGWO on every suite.

### 5.6 Runtime

Mean seconds per run are descriptive and not tested. The two algorithms take similar times at most profiles, and LCGWO is slower at the long-epoch end of the grid. Section 3.7 gives representative values and the cost per epoch, and the means for every suite and profile are in the claims ledger that accompanies the paper. We did not profile the code, so the cause of the difference is not established.

### 5.7 Where to find the full results

Appendix A gives the per-problem results of the main contrast, one table per suite, dimension and profile: Tables A1–A60 for the shifted suite, A61–A110 for CEC2014, A111–A170 for the unshifted math suite and A171–A180 for engineering. The tables of the first three suites list best, median, mean and standard deviation of the error, the Holm-adjusted $p$ value and the outcome, with the significant winner in bold. The engineering tables list the feasibility rate, the constraint violation and the median feasible objective of each arm, the adjusted $p$ value and the outcome. Supplementary file S1 lists every paired test of every contrast, with $A_{12}$. Section 6 turns to the contribution of each component.




## 6. Ablation and Memory Dynamics

This section answers RQ3 (what each component contributes) and RQ4 (how the memory behaves during a run). The ablation uses the budget, seeds, profiles, suites and statistics of Section 5. Every contrast is its own Holm family, so the exploratory caveat applies with more force, and claims are tied to a named profile or a per-dimension table.

### 6.1 Design of the ablation

LCGWO has three components that GWO (with greedy replacement) lacks: a translation-invariant distance term, a logarithmic schedule, and a success-history memory with Cauchy sampling. The ablation removes or replaces one at a time (Table 6 defines the variants and Table 7 the seven contrasts, counted from the first arm's side). The three memory contrasts form a chain, so their counts are not additive, and the paired tests share arms, so the contrasts are not independent. The comparison of LC-full with GWO in the ablation run is a reproducibility check and not a contrast: it equals the result of Section 5 in 4430 of 4430 cells.

### 6.2 Results per contrast

Tables 18, 19 and 21 to 25 give each contrast as W/T/L per suite and profile, summed over dimensions, and Tables 20 and 26 give the shifted suite per dimension where a claim depends on it. Figure 5 gives an overview of all eight comparisons pooled over dimensions and profiles; the pooling hides the profile dependence that matters most, so the claims rest on the tables.

![Share of tests in which the first-named arm is significantly better (W, right, blue) or significantly worse (L, left, orange), for the main contrast and the seven ablation contrasts, by suite, pooled over dimensions and profiles.](figures/fig_ablation.pdf){width=100%}

*The invariant move plus the log schedule (schedule_only).* At short and mid profiles this arm carries most of LCGWO's gain over GWO on the shifted suite: from 25 × 2000 to 200 × 250 its counts run from 46/17/3 to 63/0/3. The same holds on CEC2014 (80/62/8 at 100 × 500). At long-epoch profiles it breaks down: at 5000 × 10 the shifted count is 0/0/66, with every shifted function lost at every dimension, and the CEC2014 count is 3/17/130. At 2000 × 25 it is already mixed (23/25/18). On unshifted math it loses overall (500/757/813), driven by the origin group (46/463/611 against 262/113/165 off the origin).

**Table 18.** schedule_only (LC-noMem vs GWO): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 26/40/0 | 28/116/6 | 15/130/62 | 8/11/1 |
| 25 × 2000 | 46/17/3 | 55/86/9 | 57/81/69 | 8/9/3 |
| 50 × 1000 | 62/1/3 | 78/62/10 | 65/74/68 | 10/6/4 |
| 100 × 500 | 62/1/3 | 80/62/8 | 63/79/65 | 9/6/5 |
| 200 × 250 | 63/0/3 | 86/54/10 | 63/78/66 | 8/7/5 |
| 250 × 200 | 62/2/2 | 85/54/11 | 64/80/63 | 8/6/6 |
| 500 × 100 | 61/2/3 | 72/65/13 | 58/81/68 | 8/5/7 |
| 1000 × 50 | 51/10/5 | 61/68/21 | 56/72/79 | 6/5/9 |
| 2000 × 25 | 23/25/18 | 29/75/46 | 45/50/112 | 4/3/13 |
| 5000 × 10 | 0/0/66 | 3/17/130 | 14/32/161 | 0/2/18 |
| All profiles (summary) | 456/98/106 | 577/659/264 | 500/757/813 | 69/60/71 |

*The memory block (memory_total).* The memory is harmful at short and mid profiles on the shifted suite and carries the result at long-epoch profiles. On shifted functions the count is 1/19/46 at 50 × 1000 and 0/26/40 at 100 × 500, with losses exceeding wins at every dimension at 50 × 1000 (Table 20). At 5000 × 10 the picture reverses (57/9/0), with wins at every dimension. CEC2014 follows the same pattern (17/97/36 at 10 × 5000 and 111/32/7 at 5000 × 10), and so does unshifted math at 5000 × 10 (157/48/2).

**Table 19.** memory_total (LC-full vs LC-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 5/20/41 | 17/97/36 | 51/119/37 | 1/17/2 |
| 25 × 2000 | 2/26/38 | 16/103/31 | 50/122/35 | 0/15/5 |
| 50 × 1000 | 1/19/46 | 17/96/37 | 33/121/53 | 0/15/5 |
| 100 × 500 | 0/26/40 | 21/86/43 | 25/118/64 | 0/17/3 |
| 200 × 250 | 1/36/29 | 24/85/41 | 27/121/59 | 1/15/4 |
| 250 × 200 | 2/38/26 | 20/93/37 | 27/128/52 | 1/15/4 |
| 500 × 100 | 9/36/21 | 36/86/28 | 31/142/34 | 0/17/3 |
| 1000 × 50 | 24/25/17 | 41/84/25 | 71/107/29 | 2/16/2 |
| 2000 × 25 | 37/17/12 | 70/66/14 | 106/84/17 | 6/12/2 |
| 5000 × 10 | 57/9/0 | 111/32/7 | 157/48/2 | 11/9/0 |
| All profiles (summary) | 138/252/270 | 373/828/299 | 578/1110/382 | 22/148/30 |

The two contrasts separate at 10 × 5000 at high dimension. On shifted functions at $D = 120$ the invariant move plus the log schedule has 1/10/0 where the memory block has 1/1/9, and on CEC2014 at $D = 100$ the two are 1/26/3 and 3/14/13. With nine epochs the arms do separate, and the high-dimension losses of LCGWO at this profile follow the memory block.

**Table 20.** Shifted functions, per dimension: schedule_only (LC-noMem vs GWO) and memory_total (LC-full vs LC-noMem) at three profiles (11 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000: schedule_only | 10 × 5000: memory_total | 50 × 1000: schedule_only | 50 × 1000: memory_total | 5000 × 10: schedule_only | 5000 × 10: memory_total |
|---|---|---|---|---|---|---|
| $10$ | 10/1/0 | 0/10/1 | 11/0/0 | 0/7/4 | 0/0/11 | 9/2/0 |
| $20$ | 9/2/0 | 0/6/5 | 11/0/0 | 0/8/3 | 0/0/11 | 10/1/0 |
| $30$ | 4/7/0 | 1/2/8 | 10/1/0 | 1/2/8 | 0/0/11 | 8/3/0 |
| $50$ | 1/10/0 | 1/1/9 | 10/0/1 | 0/1/10 | 0/0/11 | 10/1/0 |
| $80$ | 1/10/0 | 2/0/9 | 10/0/1 | 0/0/11 | 0/0/11 | 10/1/0 |
| $120$ | 1/10/0 | 1/1/9 | 10/0/1 | 0/1/10 | 0/0/11 | 10/1/0 |
| All $D$ (summary) | 26/40/0 | 5/20/41 | 62/1/3 | 1/19/46 | 0/0/66 | 57/9/0 |

*Complementarity across budget profiles.* The two contrasts above are the main finding of the ablation. The invariant move plus the log schedule is strong where the run is short in epochs and breaks down where it is long, and the memory block does harm at short and mid profiles and decides the result at long ones. LCGWO combines both, so it gives up part of the first component's advantage in exchange for the second's. On shifted functions at 100 × 500 its main count is 52/5/9 against 62/1/3 for the invariant move plus the log schedule, and on CEC2014 71/53/26 against 80/62/8. In return it keeps performance at 5000 × 10 (43/2/21 on shifted functions and 67/42/41 on CEC2014). These are counts, and the mechanisms are not tested here (Section 7).

*Cauchy sampling and adaptation (cauchy, adaptation).* The memory block has two parts, and the two contrasts pull in different directions. Adaptation is positive overall (371/260/29 on shifted functions, 425/1022/53 on CEC2014). Cauchy sampling around 0.5 without adaptation hurts at fewer than 2000 epochs on shifted functions (4/18/44 at 10 × 5000) and on CEC2014, and it helps at 5000 × 10 in every suite (shifted 46/18/2, CEC2014 89/53/8). The exceptions are unshifted math at 10 × 5000, where it already helps (54/114/39), and shifted functions at 2000 × 25, where the gain is modest (33/11/22). Adaptation recovers part of the harm that Cauchy sampling does at short and mid profiles. On shifted functions at 25 × 2000 the cauchy count is 2/17/47 and the adaptation count 36/24/6, yet the memory contrast is still 2/26/38, so the repair is partial. At 10 × 5000 the adaptation count is 4/62/0, nearly all ties, and no repair appears. These readings use the chain of contrasts and are exploratory.

**Table 21.** adaptation (LC-full vs LC-noUpd): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 4/62/0 | 2/147/1 | 28/179/0 | 0/19/1 |
| 25 × 2000 | 36/24/6 | 20/127/3 | 47/145/15 | 2/14/4 |
| 50 × 1000 | 39/21/6 | 21/118/11 | 63/121/23 | 1/17/2 |
| 100 × 500 | 36/25/5 | 31/105/14 | 64/121/22 | 2/16/2 |
| 200 × 250 | 38/26/2 | 36/108/6 | 67/127/13 | 1/18/1 |
| 250 × 200 | 35/29/2 | 35/109/6 | 66/129/12 | 1/18/1 |
| 500 × 100 | 36/27/3 | 44/102/4 | 74/118/15 | 4/14/2 |
| 1000 × 50 | 39/24/3 | 62/83/5 | 71/125/11 | 3/15/2 |
| 2000 × 25 | 44/20/2 | 73/74/3 | 82/117/8 | 6/13/1 |
| 5000 × 10 | 64/2/0 | 101/49/0 | 118/84/5 | 10/10/0 |
| All profiles (summary) | 371/260/29 | 425/1022/53 | 680/1266/124 | 30/154/16 |

**Table 22.** cauchy (LC-noUpd vs LC-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 4/18/44 | 13/93/44 | 54/114/39 | 2/17/1 |
| 25 × 2000 | 2/17/47 | 12/96/42 | 48/103/56 | 5/12/3 |
| 50 × 1000 | 1/21/44 | 18/92/40 | 41/91/75 | 1/14/5 |
| 100 × 500 | 1/23/42 | 15/90/45 | 32/98/77 | 1/14/5 |
| 200 × 250 | 2/20/44 | 19/79/52 | 31/93/83 | 1/12/7 |
| 250 × 200 | 2/23/41 | 9/97/44 | 28/98/81 | 1/15/4 |
| 500 × 100 | 1/19/46 | 14/90/46 | 24/112/71 | 0/17/3 |
| 1000 × 50 | 3/35/28 | 14/103/33 | 29/138/40 | 0/18/2 |
| 2000 × 25 | 33/11/22 | 50/81/19 | 100/87/20 | 1/17/2 |
| 5000 × 10 | 46/18/2 | 89/53/8 | 148/56/3 | 4/15/1 |
| All profiles (summary) | 95/205/360 | 253/874/373 | 535/990/545 | 16/151/33 |

*Log against linear schedule (schedule_mem, schedule_nomem).* The log schedule wins on shifted, CEC2014 and unshifted math functions, with few losses, with memory (276/372/12 on shifted functions) and without it (447/207/6). On engineering problems it is level with memory (13/177/10) and ahead without it (44/148/8). With memory the advantage shrinks as epochs grow (shifted 42/24/0 at 10 × 5000, 10/56/0 at 5000 × 10), and without memory it stays large until 2000 × 25 and falls at 5000 × 10 (5/61/0). The shape of the log schedule depends on $T$ (Section 3.5), so this contrast mixes the effect of the exponent with that of the horizon.

**Table 23.** schedule_mem (LC-full vs LC-lin): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 42/24/0 | 52/98/0 | 97/108/2 | 0/18/2 |
| 25 × 2000 | 46/14/6 | 40/109/1 | 98/98/11 | 4/12/4 |
| 50 × 1000 | 42/19/5 | 38/106/6 | 87/110/10 | 3/17/0 |
| 100 × 500 | 34/31/1 | 31/117/2 | 68/130/9 | 1/19/0 |
| 200 × 250 | 25/41/0 | 29/120/1 | 54/145/8 | 0/19/1 |
| 250 × 200 | 28/38/0 | 32/117/1 | 54/149/4 | 2/17/1 |
| 500 × 100 | 21/45/0 | 27/123/0 | 30/177/0 | 0/19/1 |
| 1000 × 50 | 11/55/0 | 29/120/1 | 23/184/0 | 0/19/1 |
| 2000 × 25 | 17/49/0 | 27/123/0 | 24/183/0 | 2/18/0 |
| 5000 × 10 | 10/56/0 | 23/127/0 | 13/194/0 | 1/19/0 |
| All profiles (summary) | 276/372/12 | 328/1160/12 | 548/1478/44 | 13/177/10 |

**Table 24.** schedule_nomem (LC-noMem vs LC-lin-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 55/11/0 | 68/81/1 | 108/94/5 | 3/15/2 |
| 25 × 2000 | 52/14/0 | 74/76/0 | 118/79/10 | 4/14/2 |
| 50 × 1000 | 52/12/2 | 66/82/2 | 124/72/11 | 5/15/0 |
| 100 × 500 | 51/13/2 | 72/76/2 | 117/81/9 | 5/15/0 |
| 200 × 250 | 44/21/1 | 79/69/2 | 113/85/9 | 7/13/0 |
| 250 × 200 | 45/20/1 | 69/77/4 | 116/81/10 | 6/14/0 |
| 500 × 100 | 47/19/0 | 68/81/1 | 113/85/9 | 6/13/1 |
| 1000 × 50 | 46/20/0 | 76/74/0 | 114/85/8 | 5/13/2 |
| 2000 × 25 | 50/16/0 | 74/76/0 | 109/89/9 | 3/16/1 |
| 5000 × 10 | 5/61/0 | 10/140/0 | 8/188/11 | 0/20/0 |
| All profiles (summary) | 447/207/6 | 656/832/12 | 1040/939/91 | 44/148/8 |

*The distance-term change under GWO's linear schedule (invariant).* This contrast loses to GWO overall: 231/139/290 on shifted functions, 234/810/456 on CEC2014, 367/616/1087 on unshifted math and 57/64/79 on engineering problems. On shifted functions it depends on dimension and profile (Table 26). It wins at mid profiles and low dimension (11/0/0 at $D = 20$ and 50 × 1000), at $D = 50$ it wins only at 100 × 500 and 1000 × 50 (4/5/2 and 3/6/2), and at 80 and 120 dimensions it has no win at 100 × 500 (0/0/11 at both). It loses at 5000 × 10 at every dimension (0/0/66 in sum). On unshifted math it loses off the origin (150/115/275, with the profile pattern of Section 5.3), loses more heavily at the origin (70/285/765) and is ahead on unverified functions (147/216/47).

**Table 25.** invariant (LC-lin-noMem vs GWO): W/T/L per suite and profile, summed over dimensions (summary, not a test).

| Profile | Shifted | CEC2014 | Unshifted math | Engineering |
|---|---|---|---|---|
| 10 × 5000 | 7/21/38 | 10/100/40 | 9/92/106 | 8/8/4 |
| 25 × 2000 | 22/11/33 | 24/86/40 | 14/83/110 | 7/8/5 |
| 50 × 1000 | 29/11/26 | 27/95/28 | 32/69/106 | 7/9/4 |
| 100 × 500 | 35/7/24 | 28/96/26 | 41/70/96 | 7/8/5 |
| 200 × 250 | 39/13/14 | 36/91/23 | 52/59/96 | 8/6/6 |
| 250 × 200 | 34/17/15 | 39/81/30 | 55/58/94 | 8/6/6 |
| 500 × 100 | 34/16/16 | 34/90/26 | 51/64/92 | 5/8/7 |
| 1000 × 50 | 23/25/18 | 22/88/40 | 51/50/106 | 4/5/11 |
| 2000 × 25 | 8/18/40 | 11/69/70 | 40/48/119 | 3/4/13 |
| 5000 × 10 | 0/0/66 | 3/14/133 | 22/23/162 | 0/2/18 |
| All profiles (summary) | 231/139/290 | 234/810/456 | 367/616/1087 | 57/64/79 |

**Table 26.** invariant, shifted functions: W/T/L per dimension at five profiles (11 functions per dimension). The last row is a summary over dimensions, not a test.

| $D$ | 10 × 5000 | 50 × 1000 | 100 × 500 | 1000 × 50 | 5000 × 10 |
|---|---|---|---|---|---|
| $10$ | 7/4/0 | 11/0/0 | 11/0/0 | 7/4/0 | 0/0/11 |
| $20$ | 0/11/0 | 11/0/0 | 10/1/0 | 6/5/0 | 0/0/11 |
| $30$ | 0/2/9 | 7/4/0 | 10/1/0 | 7/4/0 | 0/0/11 |
| $50$ | 0/3/8 | 0/7/4 | 4/5/2 | 3/6/2 | 0/0/11 |
| $80$ | 0/0/11 | 0/0/11 | 0/0/11 | 0/6/5 | 0/0/11 |
| $120$ | 0/1/10 | 0/0/11 | 0/0/11 | 0/0/11 | 0/0/11 |
| All $D$ (summary) | 7/21/38 | 29/11/26 | 35/7/24 | 23/25/18 | 0/0/66 |

A candidate explanation for the late losses, untested, is that the invariant step is exactly zero when a wolf coincides with a leader, so a small population can stop moving late in the run. The fall of the late success rate to zero under the linear schedule (Section 6.3) is consistent with this, but that trace belongs to LC-lin, which has the memory, not to LC-lin-noMem, so the evidence is indirect. The contrast shows that the distance-term change under a linear schedule does not by itself produce the gain over GWO, and with the profile pattern of its off-origin losses it is consistent with the schedule and the memory carrying part of the off-origin wins of Section 5.3. No arm combines GWO's move with the log schedule, so the schedule and the move cannot be separated in this design.

### 6.3 Memory dynamics

The traces (Section 4.4) cover LC-full, LC-lin and LC-noUpd, and their values are averages over the four suites unless noted. A move succeeds when the child replaces its parent. Because $f_A$ and $f_C$ are drawn around the same slot, their means are nearly identical (0.630 and 0.630 in the last phase at 10 × 5000), and we report $M_f$ alone.

*The memory value.* Figure 6 and Table 27 show $M_f$ by profile and phase. At short-epoch profiles it rises from about 0.51–0.58 to about 0.63–0.70 over the run: from 0.511 to 0.629 at 10 × 5000 and from 0.554 to 0.700 at 50 × 1000. At profiles with 200 epochs or more it starts at about 0.57–0.59, dips in the middle of the run and rises again in the last fifth (at 5000 × 10, 0.592, 0.564 and 0.614 in the first, third and last phase). The last-phase value is similar across suites (0.659 on shifted, 0.664 on CEC2014, 0.669 on math, 0.620 on engineering). Under the linear schedule $M_f$ rises more steadily, up to about 0.80 (0.815 at 200 × 250).

![Mean memory value $M_f$ of LC-full (left) and LC-lin (right) over five phases of the run, one line per profile, averaged over the four suites.](figures/fig_memory.pdf){width=100%}

**Table 27.** Mean memory value $M_f$ of LC-full by profile and phase of the run (share of the run; averaged over the four suites).

| Profile | 0–20 % | 20–40 % | 40–60 % | 60–80 % | 80–100 % |
|---|---|---|---|---|---|
| 10 × 5000 | 0.511 | 0.530 | 0.560 | 0.597 | 0.629 |
| 25 × 2000 | 0.528 | 0.581 | 0.613 | 0.641 | 0.686 |
| 50 × 1000 | 0.554 | 0.610 | 0.627 | 0.647 | 0.700 |
| 100 × 500 | 0.581 | 0.615 | 0.611 | 0.618 | 0.687 |
| 200 × 250 | 0.593 | 0.589 | 0.577 | 0.592 | 0.679 |
| 250 × 200 | 0.591 | 0.578 | 0.570 | 0.583 | 0.672 |
| 500 × 100 | 0.578 | 0.561 | 0.552 | 0.561 | 0.647 |
| 1000 × 50 | 0.572 | 0.557 | 0.544 | 0.548 | 0.616 |
| 2000 × 25 | 0.575 | 0.556 | 0.540 | 0.541 | 0.599 |
| 5000 × 10 | 0.592 | 0.574 | 0.564 | 0.564 | 0.614 |

*The success rate.* Figure 7 and Table 28 give the success rate. For LC-full it falls through the first part of the run and recovers in the last fifth at every profile except 5000 × 10, where it keeps falling (from 0.181 to 0.174). At 5000 × 10 the last-phase rate is 0.000 for LC-lin (linear schedule with memory), 0.038 for LC-noUpd (log schedule, Cauchy sampling without adaptation) and 0.174 for LC-full. At 2000 × 25 the values are 0.019, 0.195 and 0.216, so LC-noUpd fails at the longest horizon only.

What the traces can attribute depends on what each comparison holds fixed. LC-noUpd and LC-full share the log schedule, and their last-fifth $a$ is the same (1.030 and 1.030), so among the three traced variants only this pair isolates the memory updates, which are associated with the higher late success rate. LC-lin differs from LC-full in the schedule, and its last-fifth $a$ is 0.192 against 1.030, so that contrast is confounded by the step amplitude. Larger multipliers alone do not prevent the stall: LC-lin has a higher $M_f$ (0.700) than LC-full (0.614) in the last fifth at 5000 × 10 and still has zero success. There are no traces of LC-noMem or LC-lin-noMem, so the schedule and the memory cannot be separated further.

![Success rate (fraction of moves in which the child replaces its parent) over five phases of the run for LC-full, LC-lin and LC-noUpd, one line per profile, averaged over the four suites.](figures/fig_success_phase.pdf){width=100%}

**Table 28.** Success rate in the last fifth of the run (80–100 %) by profile for the three traced variants, averaged over the four suites.

| Profile | LC-full | LC-lin | LC-noUpd |
|---|---|---|---|
| 10 × 5000 | 0.811 | 0.826 | 0.820 |
| 25 × 2000 | 0.675 | 0.742 | 0.722 |
| 50 × 1000 | 0.603 | 0.686 | 0.658 |
| 100 × 500 | 0.535 | 0.627 | 0.574 |
| 200 × 250 | 0.436 | 0.518 | 0.504 |
| 250 × 200 | 0.403 | 0.456 | 0.479 |
| 500 × 100 | 0.326 | 0.256 | 0.390 |
| 1000 × 50 | 0.259 | 0.099 | 0.292 |
| 2000 × 25 | 0.216 | 0.019 | 0.195 |
| 5000 × 10 | 0.174 | 0.000 | 0.038 |

*Two sources of upward drift in the sampled factors.* The weighted Lehmer mean that updates the memory is biased upward relative to the weighted arithmetic mean, even when the weights carry no information about which samples succeeded. The truncation of the Cauchy draw is a second source: LC-noUpd never updates its memory and no selection acts on its values, yet its mean sampled $f_A$ in the last fifth at 5000 × 10 is 0.534, above its location of 0.5. Part of the rise of $M_f$ in Figure 6 may therefore be drift and not learning, and without a no-selection control we cannot say how much. The ablation shows that the memory block affects performance, but the traces do not show that $M_f$ tracks a useful factor.

### 6.4 Where to find the full ablation

Appendix B gives, for each contrast, suite and dimension, the W/T/L counts and the mean $\hat{A}_{12}$ per profile, not per-problem results: Tables B1–B18 for schedule_only, B19–B36 for memory_total, B37–B54 for adaptation, B55–B72 for cauchy, B73–B90 for schedule_mem, B91–B108 for schedule_nomem and B109–B126 for invariant. Within each contrast the tables run over the six shifted dimensions, the five CEC2014 dimensions, the six math dimensions and engineering. The per-problem results of every contrast, with the $p$-value, the Holm-adjusted $p$-value, $A_{12}$ and the outcome of each paired test, are in Supplementary file S1. Section 7 discusses the mechanisms as candidate explanations.




## 7. Discussion

This section separates what Sections 5 and 6 show from what we suspect. We offer five candidate explanations, E1 to E5, and for each we state the evidence for it, the evidence against it, and a test that could settle it. None of the tests was run. The study is exploratory (Section 4.6), so the patterns are patterns in these data and need a registered replication.

### 7.1 The invariant move plus the log schedule: strong at short and mid profiles, breaking down at long ones

The invariant move plus the log schedule (LC-noMem against GWO) is 62/1/3 on shifted functions at 100 × 500 and loses every shifted test at 5000 × 10 (0/0/66). On CEC2014 it is 80/62/8 at 100 × 500 and 3/17/130 at 5000 × 10.

**E1 (why it helps at short and mid profiles).** The step $A\,C\,\lvert X_j - x\rvert$ is proportional to the distance between a member and a leader, so it shrinks as the population contracts, whatever the value of $a$. GWO's step keeps a residual $\lvert (C-1)X_j\rvert$ at coincidence (Section 3.4), which does not shrink with the population. At long horizons the log schedule holds $a$ close to 2 for most of the run (Figure 1), so the early and middle run uses large steps that scale with distance and cannot jitter around an off-origin leader, which would let the search explore widely and still contract. A plateau cannot be the whole account, because the gain also appears at the shortest profile, where $a$ is 1.564 in the first fifth of the run and 1.590 in the second, rising before it falls (Section 3.5), and the contrast is still 26/40/0 on shifted functions. So E1 as a story about a large $a$ applies at longer horizons at most, and at 10 × 5000 the distance-proportional move or the shape of the schedule must carry the effect. The evidence for E1 is circumstantial: the contrast wins at mid profiles on shifted functions and CEC2014, and the convergence curves of Section 5.5 show LCGWO descending earlier. Against a single-factor reading, the contrast changes the move and the schedule at once, no arm combines GWO's own move with the log schedule, and the invariant contrast does not win overall (Section 6.2). A direct test would run the log schedule with GWO's move and record the mean distance of members to the leaders along the run. If E1 holds, that variant should recover only part of the gain.

**E2 (why it breaks down at long-epoch profiles).** At 5000 × 10 the population has ten members and the run 5000 epochs. A step proportional to the distance to the leaders contracts the population geometrically once it has gathered, and it is exactly zero at coincidence. Keeping $a$ near 2 does not help, because $a$ multiplies a distance that is already small, so a small population could freeze before the budget is spent. Two observations fit this reading: the late success rate of the traced variants without the full combination is close to zero at 5000 × 10 (0.000 for LC-lin, 0.038 for LC-noUpd; Figure 7), and the invariant contrast loses every shifted test there (0/0/66). Against it, the traces cover LC-lin and LC-noUpd and not LC-noMem, whose breakdown we want to explain; a low success rate means that moves are rejected, not that the population has stopped moving; and the data contain no measurement of population diameter. The test is cheap: record the mean distance to the leaders and the fraction of members with zero displacement for LC-noMem at 10 × 5000 and 5000 × 10, and add a variant with a small additive perturbation at coincidence. If E2 holds, the diameter should fall to near zero well before the end of the run, and the perturbation should remove most of the loss.

### 7.2 The memory: carrying the result at long-epoch profiles, costly at short and mid ones

The memory block reverses the sign of the previous contrast. On shifted functions it loses at 50 × 1000 (1/19/46) and 100 × 500 (0/26/40) and wins at 5000 × 10 (57/9/0), and the crossover lies between 500 × 100 (9/36/21) and 1000 × 50 (24/25/17). The same sign change holds on CEC2014 and unshifted math (Section 6.2). LCGWO trades part of a component that helps when epochs are few for one that helps when they are many, and we do not claim it is the best combination: the ablation has one memory size, one Cauchy scale and one schedule.

**E3 (why the memory matters most at long-epoch profiles).** The factors $f_A$ and $f_C$ scale the amplitude of $A$ and the range of $C$, so values above 0.5 enlarge the steps. The candidate explanation is that the larger multipliers produced by the memory keep the step from vanishing when the population contracts (E2). For it: the full variant and LC-noUpd share the log schedule and the last-fifth $a$ (Section 6.3), and the full variant has the higher late success rate (0.174 against 0.038) and the higher mean sampled $f_A$ (0.629 against 0.534). Against it, in two parts. First, larger multipliers alone do not prevent the stall: LC-lin has a higher $M_f$ (0.700 against 0.614) than LC-full in the last fifth at 5000 × 10 and still has zero success, and that comparison is confounded by the schedule (last-fifth $a$ of 0.192 against 1.030). Second, the factors drift upward without selection, through the Lehmer bias (Section 3.6) and through the truncation of the Cauchy draw, which lifts the mean sampled $f_A$ of LC-noUpd to 0.534 although it has no memory update. Part of the rise in $M_f$ (0.592 to 0.614 at 5000 × 10) may then be drift and not information about what succeeds. A no-selection control, with the memory updated from randomly chosen samples, would show how much of the late rise is drift. A variant with $f$ held fixed above 0.5 and no memory would show whether larger multipliers alone recover the long-profile performance; if a fixed $f$ near 0.6 does, the memory is a way of finding a constant and not an adaptive mechanism.

**E4 (why the memory block costs at short and mid profiles).** Cauchy sampling around 0.5, with no adaptation, already loses on shifted functions at 10 × 5000 (4/18/44) and 25 × 2000 (2/17/47), and adaptation recovers only part of that loss (the memory contrast is 2/26/38 at 25 × 2000). At 10 × 5000 adaptation does not repair it at all (4/62/0, almost all ties), and the memory contrast stays negative (5/20/41). The candidate explanation has two parts. The heavy tail of the Cauchy draw adds variance to the step multipliers, which on functions that a fixed $f = 0.5$ solves well under the log schedule is a cost without a matching benefit. And the sampled factors drift above 0.5 from the start with no selection acting: the mean sampled $f_A$ of LC-noUpd is already 0.533 in the first fifth at 10 × 5000. The memory then adds a further rise ($M_f$ near 0.70 at 50 × 1000, Figure 6), which enlarges steps when the fixed-$f$ variant is already contracting onto the optimum. This bears on the high-dimension losses at 10 × 5000, where the arms do separate: on shifted functions at $D = 120$ the invariant move plus the log schedule is 1/10/0 and the memory block 1/1/9, and on CEC2014 at $D = 100$ the two are 1/26/3 and 3/14/13. The losses of the full algorithm follow the memory block, and in the summary counts the cauchy contrast and not adaptation carries them. All of this is untested. The test is a variant with the memory but a narrower Cauchy scale and one with a bounded draw; if E4 holds, the loss at short and mid profiles should shrink with the scale while the long-profile gain remains.

### 7.3 Optimum location (RQ2)

On unshifted math the losses sit in the origin group (87/443/590) and the wins in the off-origin group (304/97/139), and the exact-hit rates agree (Table 16). The residual-step account of Section 3.4, with the degradation of GWO under shifted optima reported by Niu et al. (2019), predicts this split.

**E5 (the residual step is part of the story, not all of it).** The invariant contrast removes the residual and holds the schedule and the factors at GWO's values. If the residual alone explained the off-origin wins, it should win on the off-origin group. Summed over profiles it does not (150/115/275), but it is level or ahead from 200 × 250 to 1000 × 50 (25/8/21 at 200 × 250, 23/8/23 at 1000 × 50), and its losses come from the short profiles (0/21/33 at 10 × 5000) and from 5000 × 10 (0/0/54), where every invariant contrast breaks down (E2). So the distance-term change is compatible with part of the off-origin advantage at mid profiles, and the off-origin wins of the full algorithm at short and long profiles need the schedule or the memory. No arm combines GWO's move with the log schedule, so the two cannot be separated. At the origin the invariant contrast loses (70/285/765), which the residual account does not explain by itself. Three cautions apply. Many origin ties are saturated (228 of 443 have both arms at $f^*$ in every run), so the W/T/L split between groups is partly a split in how often both algorithms solve the problem. The groups are sets of different functions, so group and function identity are confounded. And seven of the eleven shifted-suite bases (Ackley01, Alpine01, ChungReynolds, Csendes, Griewank, Salomon, Zacharov) are themselves origin-group functions (Table 4), so the paper contains both versions of these functions at the same dimensions and does not compare them. A within-function comparison would separate location from function identity: `\textcolor{red}{[pending: data]}`{=latex}. Further tests would add shifted versions of the origin-group functions with the bounds moved too, so that the origin, the center of the box and the optimum can be separated (Section 4.8), and a GWO variant whose distance is written as $\lvert X_j - x\rvert$ under its own schedule.

### 7.4 What cannot be concluded

Section 4.7 lists the threats to validity once. We state here how they limit the readings above.

*Upward drift in the sampled factors.* The Lehmer mean and the truncation of the Cauchy draw both push the factors above 0.5 without selection (Sections 3.6 and 6.3), and no no-selection control was run. The rise of $M_f$ in Figure 6 is therefore not evidence that the memory learns a useful value, and E3 and E4 depend on that.

*Shifted suite and invariance.* The suite tests sensitivity to the optimum location, which is what RQ2 asks, and not translation invariance, which holds analytically under stated conditions (Section 3.4) and has no empirical test here. There is one shift vector per function and dimension.

*No state-of-the-art comparator, no rotation test.* The only comparator is GWO (with greedy replacement), whose fixed coefficients and linear schedule make a weak baseline by CEC standards, and LCGWO borrows its memory from SHADE (Tanabe & Fukunaga, 2013, 2014); whether it competes with SHADE-family differential evolution is open. Neither move is rotation-invariant, the shifted and math suites are not rotated, and the pattern on the rotated CEC2014 suite (more wins than losses at mid profiles, with many inconclusive ties) is weaker than on the shifted suite.

*Budget.* The budget of 50,000 evaluations is smaller than CEC's $10^4 D$ at every dimension tested, so the results describe the early part of the search at high $D$ and cannot be compared with published CEC2014 tables. At 10 × 5000 the high-dimension losses are not simply a consequence of nine epochs being too few for any method: on shifted and CEC2014 functions the invariant move plus the log schedule does not lose there at high $D$, and the losses follow the memory block (Section 6.2).

*Engineering.* The search penalizes violations with an equality tolerance of $10^{-4}$ and the analysis counts a run as feasible at $10^{-6}$, so the sign of a small difference may depend on that mismatch, and with 20 problems per profile each count is one problem. We read the profile trend on the 15 problems with a feasible run (6/7/2 at 10 × 5000 and 1/4/10 at 5000 × 10) as a pattern to examine and not a result. The five never-feasible problems are decided by violation and say nothing about feasible quality.

*Multiplicity and design.* Of the 4430 tests per contrast, some significant cells are expected by chance, and the contrasts and tolerances were chosen after the data had been seen. We read patterns that recur across dimensions and neighboring profiles, such as the sign change of the memory between 500 and 1000 epochs, and ranked no single cell. Such patterns deserve more weight than a cell, and they still need replication.

### 7.5 The critique of metaphor-based algorithms

Camacho Villalón et al. (2020) and Camacho-Villalón et al. (2022) argue that GWO combines known operators and presents them under an animal metaphor, and Camacho-Villalón et al. (2026) extend the argument to the role of metaphor in algorithm design. What in this paper answers it is the way LCGWO is specified and examined. Section 3 defines it by its operators, and the ablation of Section 6 tests them one at a time at each profile. That is the operator-level reading the critique calls for, and it supports the statement that the component driving the gain at short epochs is not the one driving it at long epochs. We make no claim of conceptual novelty: the ingredients are known, and the memory is SHADE's.

What does not answer it is the missing comparison with methods that have the same operators in another family. We have shown that LCGWO differs from GWO (with greedy replacement) in measurable ways. We have not shown that it differs from, or improves on, a differential evolution algorithm with a success-history memory, and its mean of three leader pulls could be close to a known DE mutation. An operator-level comparison with that family and a head-to-head run against L-SHADE and jSO at CEC budgets would settle it. Until then the claim is limited to a comparison within the GWO family under the conditions stated. Practical guidance that follows from the tables is in Section 8.




## 8. Conclusions

We proposed LCGWO, a variant of GWO (with greedy replacement) with three changes: a distance term $A\,C\,\lvert X_j - x\rvert$ that is invariant to translation, a logarithmic schedule for the amplitude $a$, and a success-history memory of two scale factors with Cauchy sampling. We compared it with GWO (with greedy replacement) at an equal budget of 50000 evaluations, with 30 runs per arm, 10 budget profiles and 4430 paired tests per contrast, one dimension at a time. The design is exploratory, because LCGWO became the subject of the paper after its results had been seen, so every finding below is a pattern in these data and not a confirmed effect.

**Findings and their conditions.**

1. *Shifted and CEC2014 functions (RQ1).* LCGWO has more wins than losses in most dimension and profile cells. The summaries over all dimensions and profiles are 431/90/139 on the shifted suite and 676/532/292 on CEC2014, and many CEC2014 ties are inconclusive. The losses are at high dimension with few epochs: shifted functions at 50 to 120 dimensions at 10 × 5000, and CEC2014 at 100 dimensions at 10 × 5000 and 25 × 2000 (Sections 5.1 and 5.2).
2. *Unshifted math, by optimum location (RQ2).* The suite is mixed to worse overall (574/726/770). The losses are in the origin-centered group (87/443/590) and the wins in the off-origin group (304/97/139). Exact-hit rates agree: 51.547 % for GWO against 34.431 % for LCGWO at the origin, and 3.790 % against 28.062 % off the origin. A residual step in GWO's move is consistent with this. The invariant contrast, which makes only the distance-term change under a linear schedule, is level or ahead on the off-origin group from 200 × 250 to 1000 × 50 (25/8/21 at 200 × 250) and loses at the short profiles and at 5000 × 10 (0/0/54), so the residual step is part of the account and not all of it. No arm combines GWO's move with the log schedule, so schedule and move are not separated.
3. *Engineering problems.* On the 15 problems on which a feasible run occurred at some profile, LCGWO leads at 10 × 5000 (6/7/2) and trails at 5000 × 10 (1/4/10). The five tested problems that were never feasible are decided by violation rank (28/10/12 over all profiles), not tied. Feasibility rates are close for the two methods at every profile.
4. *Ablation (RQ3).* The components are complementary across budget profiles. The invariant move plus the log schedule carries most of the gain over GWO at short and mid profiles on shifted functions (62/1/3 at 100 × 500) and loses every shifted test at 5000 × 10 (0/0/66). The memory block is harmful at short and mid profiles on shifted functions (0/26/40 at 100 × 500) and ahead at 5000 × 10 (57/9/0). At 10 × 5000 and high dimension the arms separate and the losses of LCGWO follow the memory block (shifted $D = 120$: 1/10/0 for the invariant move plus the log schedule against 1/1/9 for the memory block). The distance-term change under a linear schedule and $f = 0.5$ does not beat GWO overall.
5. *Dynamics (RQ4).* The memory value $M_f$ rises over the run at short-epoch profiles and dips and rises again at long ones. Among the three traced variants, the late success rate at 5000 × 10 holds only for the log schedule with the memory (0.174) and falls to zero with the linear schedule (0.000) or without adaptation (0.038). Only the comparison with LC-noUpd holds the schedule fixed, and a higher $M_f$ does not by itself prevent the stall (LC-lin: 0.700 against 0.614 for LC-full). Part of the rise of $M_f$ may be upward drift, from the Lehmer mean and from the truncation of the Cauchy draw, and not learning.

**Practical guidance.** The advice below follows from the tables, holds only under the stated conditions, and is not a recommendation to replace GWO.

- *Shifted and CEC2014 functions at a budget of the 50,000-evaluation order.* From 100 × 500 onward LCGWO has more wins than losses at every dimension from 10 to 120 on shifted functions (52/5/9 in sum at 100 × 500). At 10 × 5000 GWO has more wins on shifted functions from $D = 50$ (1/2/8 at $D = 50$) and on CEC2014 at $D = 100$ (2/14/14), and there the memory block is the cost: the variant without memory has 1/10/0 on shifted functions at $D = 120$ and 1/26/3 on CEC2014 at $D = 100$. With few epochs and a large population, LCGWO is not a good default at high $D$ on these suites.
- *Shifted functions with 100 to 500 epochs.* The variant without memory (LC-noMem) beats the full variant (the memory contrast is 0/26/40 at 100 × 500), and it also beats GWO in this range (62/1/3 at 100 × 500). This advice does not extend to unshifted math, where the invariant move plus the log schedule loses overall (500/757/813), or to long horizons, where it is mixed at 2000 epochs (23/25/18) and loses at 5000 epochs.
- *Long horizons, 2000 epochs and more, with small populations.* Use the full algorithm, not the variant without memory. At 5000 × 10 the shifted count against GWO is 43/2/21. On the 15 engineering problems with a feasible run at this profile GWO is ahead (1/4/10), so we would not use LCGWO there without a check on the problem at hand.
- *Origin-centered optima.* GWO (with greedy replacement) is ahead on the origin group of the unshifted math suite (87/443/590). If the optimum is known or suspected to lie at or near the center of the box, LCGWO is not a good default.
- *Constrained engineering problems.* Feasibility rates are close for the two methods at every profile (Section 5.4), and the objective comparison depends on the profile. The suite is not a basis for a general recommendation.

None of this guidance applies outside the budget, the population-epoch splits and the suites studied, and none of it covers comparison with SHADE-family or CMA-ES methods, which we did not run.

**Limits.** The only comparator is GWO (with greedy replacement); LCGWO borrows SHADE's memory, and whether it competes with SHADE-family differential evolution is open. The budget is not CEC's $10^4 D$. The shifted suite does not move the bounds, so invariance is shown analytically only, and no rotation test was run. The engineering analysis uses an equality tolerance different from the search's. The ablation contrasts are not corrected for multiplicity across contrasts, and the design was chosen after the data had been seen. The explanations E1 to E5 of Section 7 are candidates, not findings. Section 4.7 gives the full list.

**Further work, not run.** (i) The CEC2017 and CEC2022 suites. (ii) Comparators from the state of the art, namely L-SHADE, jSO, NL-SHADE-RSP and CMA-ES, at CEC budgets. (iii) Rotation tests. (iv) Shifted suites in which the bounds move with the optimum, to test invariance directly. (v) Sensitivity to the memory size $H$. (vi) A no-selection control for the upward drift of the memory. (vii) A variant that combines GWO's move with the log schedule, and a within-function comparison of the unshifted and shifted versions of the seven shared bases. (viii) A registered replication of the findings above, with the profiles and contrasts fixed in advance.

### Data and code availability

In the code (class `ILSMGWO`) and the run data, LCGWO and its ablation variants keep their internal names `ILSMGWO` and `ILSM-*`; no code or data file was changed for the rename.

`\textcolor{red}{[pending: data]}`{=latex}. The analysis scripts, the claims ledger and the generated tables accompany the paper, and Supplementary file S1 lists every paired test of every contrast.






## Appendix A. Complete Per-Test Results

Complete per-problem results of the main comparison, LCGWO against GWO. One table per suite, dimension and profile.

### Shifted functions

30 runs per algorithm, 50,000 evaluations, the same seeds (1000-1029) for both algorithms; profiles are epochs × population. LCGWO is the proposed algorithm and GWO the baseline. $p_\mathrm{Holm}$: two-sided paired Wilcoxon signed-rank test, Holm-adjusted within suite, dimension and profile; outcome W, T, L from the side of LCGWO at α = 0.05. **Bold** marks all cells of an arm only when that arm is significantly better (outcome W: LCGWO; L: GWO); ties have no bold. Values that print alike can differ beyond the three digits shown. Best, Med., Mean, Std: error $f - f^*$ over the 30 runs; below $10^{-8}$ shown as 0.

**Table A1. Shifted functions, D = 10, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **2.49e-02** | 6.73e-01 | **1.09e-01** | 1.58e+00 | **1.81e-01** | 1.64e+00 | **2.59e-01** | 4.41e-01 | <0.001 | W |
| Alpine01 | **7.12e-03** | 1.00e-02 | **1.33e-02** | 4.49e-02 | **4.28e-02** | 9.28e-02 | **7.99e-02** | 1.31e-01 | 0.011 | W |
| ChungReynolds | **1.52e-06** | 2.23e-01 | **1.09e-03** | 2.75e+00 | **8.55e-03** | 2.01e+01 | **2.75e-02** | 4.75e+01 | <0.001 | W |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| DixonPrice | **2.69e-01** | 7.15e-01 | **6.72e-01** | 8.71e-01 | **7.05e-01** | 1.01e+00 | **1.30e-01** | 3.54e-01 | <0.001 | W |
| Griewank | **5.11e-02** | 2.23e-01 | **2.65e-01** | 5.35e-01 | **2.92e-01** | 5.26e-01 | **1.67e-01** | 1.51e-01 | <0.001 | W |
| Rastrigin | **1.03e+00** | 7.01e+00 | **1.10e+01** | 1.95e+01 | **1.34e+01** | 1.97e+01 | **7.78e+00** | 7.82e+00 | 0.011 | W |
| Rosenbrock | **5.28e+00** | 2.69e+01 | **2.49e+01** | 2.15e+02 | **2.11e+02** | 2.62e+02 | **6.85e+02** | 1.77e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 2.01e-01 | **1.88e-01** | 3.10e-01 | **1.55e-01** | 3.44e-01 | **4.86e-02** | 9.35e-02 | <0.001 | W |
| Sphere | **3.96e-03** | 7.29e-01 | **3.16e-02** | 1.50e+00 | **6.21e-02** | 1.68e+00 | **8.81e-02** | 7.37e-01 | <0.001 | W |
| Zacharov | **1.26e-03** | 3.06e-02 | **1.28e-02** | 8.35e-02 | **1.73e-02** | 1.25e-01 | **1.27e-02** | 9.15e-02 | <0.001 | W |

**Table A2. Shifted functions, D = 10, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **1.07e-05** | 2.46e-01 | **6.88e-05** | 4.60e-01 | **9.36e-05** | 5.21e-01 | **7.78e-05** | 2.83e-01 | <0.001 | W |
| Alpine01 | **3.16e-06** | 7.56e-03 | **2.91e-05** | 2.24e-02 | **3.15e-02** | 3.93e-02 | **9.58e-02** | 5.88e-02 | 0.003 | W |
| ChungReynolds | **0** | 1.79e-02 | **0** | 3.73e+00 | **0** | 1.65e+01 | **0** | 3.59e+01 | <0.001 | W |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.317 | T |
| DixonPrice | **6.65e-04** | 6.90e-01 | **6.67e-01** | 7.82e-01 | **5.47e-01** | 8.59e-01 | **2.62e-01** | 2.17e-01 | <0.001 | W |
| Griewank | **1.97e-02** | 1.09e-01 | **8.24e-02** | 4.98e-01 | **1.18e-01** | 4.67e-01 | **1.09e-01** | 2.05e-01 | <0.001 | W |
| Rastrigin | **9.95e-01** | 3.18e+00 | **4.05e+00** | 1.17e+01 | **4.67e+00** | 1.35e+01 | **2.91e+00** | 7.32e+00 | <0.001 | W |
| Rosenbrock | **9.81e-01** | 1.24e+01 | **8.05e+00** | 1.21e+02 | **2.91e+01** | 3.20e+02 | **5.23e+01** | 8.09e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 1.01e-01 | **9.99e-02** | 2.01e-01 | **1.15e-01** | 3.12e-01 | **3.52e-02** | 2.21e-01 | <0.001 | W |
| Sphere | **1.49e-08** | 1.22e-01 | **7.10e-08** | 3.09e-01 | **1.08e-07** | 3.10e-01 | **1.20e-07** | 1.02e-01 | <0.001 | W |
| Zacharov | **8.69e-06** | 3.70e-03 | **6.54e-05** | 6.45e-02 | **9.50e-05** | 7.70e-02 | **1.03e-04** | 5.86e-02 | <0.001 | W |

**Table A3. Shifted functions, D = 10, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 1.01e-01 | **1.57e-08** | 2.09e-01 | **2.04e-08** | 2.11e-01 | **1.89e-08** | 6.10e-02 | <0.001 | W |
| Alpine01 | **0** | 3.97e-03 | **0** | 1.40e-02 | **3.14e-02** | 2.18e-02 | **9.58e-02** | 1.81e-02 | 0.004 | W |
| ChungReynolds | **0** | 1.02e-03 | **0** | 1.63e+00 | **0** | 1.30e+01 | **0** | 3.11e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.043 | W |
| DixonPrice | **8.97e-06** | 6.71e-01 | **6.67e-01** | 7.23e-01 | **6.44e-01** | 9.26e-01 | **1.22e-01** | 4.94e-01 | <0.001 | W |
| Griewank | **3.19e-02** | 5.35e-02 | **8.31e-02** | 4.07e-01 | **9.23e-02** | 3.99e-01 | **4.65e-02** | 2.14e-01 | <0.001 | W |
| Rastrigin | **0** | 2.62e+00 | **3.98e+00** | 8.84e+00 | **4.06e+00** | 1.09e+01 | **2.10e+00** | 6.54e+00 | <0.001 | W |
| Rosenbrock | **2.50e+00** | 7.46e+00 | **5.86e+00** | 1.29e+02 | **1.12e+01** | 3.62e+02 | **1.70e+01** | 6.36e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.17e-01** | 2.87e-01 | **3.79e-02** | 1.89e-01 | <0.001 | W |
| Sphere | **0** | 4.16e-02 | **0** | 1.05e-01 | **0** | 1.11e-01 | **0** | 5.65e-02 | <0.001 | W |
| Zacharov | **0** | 3.72e-03 | **7.68e-08** | 5.27e-02 | **1.21e-06** | 9.16e-02 | **3.30e-06** | 1.02e-01 | <0.001 | W |

**Table A4. Shifted functions, D = 10, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 5.51e-02 | **0** | 1.09e-01 | **0** | 1.17e-01 | **0** | 3.48e-02 | <0.001 | W |
| Alpine01 | **0** | 3.51e-03 | **0** | 2.45e-02 | **5.23e-02** | 4.32e-02 | **1.19e-01** | 6.24e-02 | 0.027 | W |
| ChungReynolds | **0** | 2.67e-04 | **0** | 4.82e-01 | **0** | 1.70e+01 | **0** | 3.42e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.043 | W |
| DixonPrice | **0** | 6.73e-01 | **6.67e-01** | 7.38e-01 | **4.89e-01** | 1.17e+00 | **3.00e-01** | 1.16e+00 | <0.001 | W |
| Griewank | **1.48e-02** | 6.85e-02 | **7.78e-02** | 4.35e-01 | **7.69e-02** | 3.98e-01 | **3.19e-02** | 2.57e-01 | <0.001 | W |
| Rastrigin | **9.95e-01** | 2.09e+00 | **5.97e+00** | 7.99e+00 | **5.79e+00** | 1.22e+01 | **3.19e+00** | 8.58e+00 | 0.002 | W |
| Rosenbrock | **6.84e-01** | 7.45e+00 | **4.74e+00** | 1.17e+02 | **8.36e+00** | 5.10e+02 | **1.36e+01** | 1.07e+03 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.10e-01** | 3.17e-01 | **3.05e-02** | 2.26e-01 | <0.001 | W |
| Sphere | **0** | 1.38e-02 | **0** | 3.32e-02 | **0** | 4.12e-02 | **0** | 1.93e-02 | <0.001 | W |
| Zacharov | **0** | 5.83e-04 | **0** | 6.37e-02 | **0** | 1.01e-01 | **0** | 9.64e-02 | <0.001 | W |

**Table A5. Shifted functions, D = 10, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 3.18e-02 | **0** | 5.90e-02 | **0** | 6.09e-02 | **0** | 2.14e-02 | <0.001 | W |
| Alpine01 | **0** | 2.69e-03 | **0** | 4.08e-02 | **0** | 4.28e-02 | **0** | 5.33e-02 | <0.001 | W |
| ChungReynolds | **0** | 2.98e-04 | **0** | 7.97e-01 | **0** | 1.79e+01 | **0** | 2.96e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 2.10e-08 | 0.028 | W |
| DixonPrice | **0** | 2.04e-01 | **6.67e-01** | 7.45e-01 | **5.78e-01** | 1.01e+00 | **2.30e-01** | 6.35e-01 | <0.001 | W |
| Griewank | **2.21e-02** | 6.97e-02 | **6.89e-02** | 3.96e-01 | **7.97e-02** | 3.97e-01 | **8.65e-02** | 2.13e-01 | <0.001 | W |
| Rastrigin | **1.99e+00** | 3.00e+00 | **5.97e+00** | 1.01e+01 | **6.26e+00** | 1.32e+01 | **2.88e+00** | 7.97e+00 | <0.001 | W |
| Rosenbrock | **1.19e-01** | 8.34e+00 | **3.14e+00** | 8.20e+01 | **6.45e+00** | 1.55e+02 | **1.68e+01** | 4.77e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 3.00e-01 | **1.13e-01** | 3.43e-01 | **3.46e-02** | 2.31e-01 | <0.001 | W |
| Sphere | **0** | 3.21e-03 | **0** | 1.30e-02 | **0** | 1.39e-02 | **0** | 6.17e-03 | <0.001 | W |
| Zacharov | **0** | 2.29e-03 | **0** | 3.46e-02 | **0** | 7.20e-02 | **0** | 8.51e-02 | <0.001 | W |

**Table A6. Shifted functions, D = 10, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 2.74e-02 | **0** | 5.10e-02 | **1.10e-01** | 5.47e-02 | **4.18e-01** | 1.88e-02 | <0.001 | W |
| Alpine01 | **0** | 1.84e-03 | **0** | 2.85e-02 | **1.05e-02** | 3.05e-02 | **5.73e-02** | 2.69e-02 | <0.001 | W |
| ChungReynolds | **0** | 6.98e-06 | **0** | 3.29e-01 | **0** | 1.67e+01 | **0** | 3.40e+01 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 0 | **0** | 0 | **0** | 0 | 0.043 | W |
| DixonPrice | **0** | 6.69e-01 | **6.67e-01** | 7.27e-01 | **6.00e-01** | 1.18e+00 | **2.03e-01** | 8.37e-01 | <0.001 | W |
| Griewank | **9.86e-03** | 7.90e-02 | **6.15e-02** | 5.10e-01 | **6.56e-02** | 4.76e-01 | **3.17e-02** | 2.28e-01 | <0.001 | W |
| Rastrigin | **1.99e+00** | 3.00e+00 | **4.97e+00** | 9.37e+00 | **6.06e+00** | 1.24e+01 | **3.38e+00** | 7.42e+00 | <0.001 | W |
| Rosenbrock | **1.22e-02** | 8.68e+00 | **3.10e+00** | 1.06e+02 | **4.07e+00** | 2.26e+02 | **2.51e+00** | 4.62e+02 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 2.00e-01 | **1.37e-01** | 3.14e-01 | **4.90e-02** | 2.06e-01 | <0.001 | W |
| Sphere | **0** | 4.00e-03 | **0** | 8.35e-03 | **0** | 1.13e-02 | **0** | 6.36e-03 | <0.001 | W |
| Zacharov | **0** | 1.51e-04 | **0** | 6.54e-02 | **0** | 9.78e-02 | **0** | 1.09e-01 | <0.001 | W |

**Table A7. Shifted functions, D = 10, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.77e-02 | 0 | 3.65e-02 | 2.47e-01 | 3.69e-02 | 5.10e-01 | 1.14e-02 | 0.171 | T |
| Alpine01 | **0** | 1.38e-03 | **0** | 1.40e-02 | **2.09e-02** | 6.27e-02 | **7.97e-02** | 1.07e-01 | <0.001 | W |
| ChungReynolds | **0** | 3.51e-05 | **0** | 1.84e+00 | **0** | 1.51e+01 | **0** | 2.48e+01 | <0.001 | W |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.129 | T |
| DixonPrice | **0** | 6.63e-01 | **6.67e-01** | 6.78e-01 | **5.56e-01** | 9.69e-01 | **2.53e-01** | 7.55e-01 | <0.001 | W |
| Griewank | **2.71e-02** | 3.52e-02 | **8.11e-02** | 4.74e-01 | **8.53e-02** | 4.01e-01 | **4.04e-02** | 2.17e-01 | <0.001 | W |
| Rastrigin | 1.99e+00 | 2.01e+00 | 8.46e+00 | 1.09e+01 | 8.39e+00 | 1.25e+01 | 3.60e+00 | 8.27e+00 | 0.129 | T |
| Rosenbrock | **1.07e-01** | 8.09e+00 | **1.28e+00** | 9.96e+01 | **1.16e+01** | 8.74e+01 | **2.79e+01** | 5.98e+01 | <0.001 | W |
| Salomon | **9.99e-02** | 9.99e-02 | **9.99e-02** | 3.00e-01 | **1.50e-01** | 3.40e-01 | **5.72e-02** | 2.19e-01 | <0.001 | W |
| Sphere | **0** | 1.21e-03 | **0** | 3.73e-03 | **0** | 4.70e-03 | **0** | 2.60e-03 | <0.001 | W |
| Zacharov | **0** | 9.59e-05 | **0** | 3.54e-02 | **0** | 5.45e-02 | **0** | 6.29e-02 | <0.001 | W |

**Table A8. Shifted functions, D = 10, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.01e-02 | 0 | 2.26e-02 | 5.87e-01 | 6.20e-02 | 8.64e-01 | 2.09e-01 | 0.594 | T |
| Alpine01 | 0 | 5.20e-04 | 0 | 3.51e-02 | 5.23e-02 | 5.89e-02 | 1.19e-01 | 8.61e-02 | 0.053 | T |
| ChungReynolds | **0** | 2.24e-06 | **0** | 3.34e+00 | **0** | 2.53e+01 | **0** | 3.81e+01 | <0.001 | W |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.594 | T |
| DixonPrice | **0** | 6.68e-01 | **6.67e-01** | 7.94e-01 | **5.78e-01** | 1.32e+00 | **2.30e-01** | 1.14e+00 | <0.001 | W |
| Griewank | **9.86e-03** | 4.29e-02 | **7.13e-02** | 4.13e-01 | **7.53e-02** | 3.57e-01 | **4.36e-02** | 2.23e-01 | <0.001 | W |
| Rastrigin | 1.99e+00 | 2.99e+00 | 9.95e+00 | 1.10e+01 | 9.89e+00 | 1.25e+01 | 4.22e+00 | 7.69e+00 | 0.594 | T |
| Rosenbrock | **1.96e-02** | 5.44e+00 | **3.79e-01** | 1.12e+02 | **9.67e+00** | 1.52e+02 | **3.20e+01** | 1.79e+02 | <0.001 | W |
| Salomon | 9.99e-02 | 9.99e-02 | 2.00e-01 | 2.60e-01 | 2.33e-01 | 2.74e-01 | 1.18e-01 | 1.46e-01 | 0.094 | T |
| Sphere | **0** | 3.32e-04 | **0** | 2.36e-03 | **0** | 2.53e-03 | **0** | 1.16e-03 | <0.001 | W |
| Zacharov | **0** | 4.28e-05 | **0** | 6.25e-02 | **0** | 8.83e-02 | **0** | 8.15e-02 | <0.001 | W |

**Table A9. Shifted functions, D = 10, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | **8.64e-03** | 1.40e+00 | **1.78e-02** | 1.38e+00 | **5.82e-02** | 1.12e+00 | **2.09e-01** | <0.001 | L |
| Alpine01 | 0 | 7.81e-04 | 0 | 2.38e-02 | 1.27e-01 | 5.25e-02 | 4.70e-01 | 8.11e-02 | 0.154 | T |
| ChungReynolds | **0** | 7.22e-04 | **0** | 1.86e+00 | **0** | 9.28e+02 | **0** | 5.00e+03 | <0.001 | W |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 2.23e-08 | 2.10e-08 | 1.000 | T |
| DixonPrice | **0** | 6.68e-01 | **6.67e-01** | 1.04e+00 | **3.56e-01** | 1.62e+00 | **3.38e-01** | 1.28e+00 | <0.001 | W |
| Griewank | **1.97e-02** | 5.85e-02 | **8.61e-02** | 2.48e-01 | **1.00e-01** | 3.37e-01 | **6.72e-02** | 2.32e-01 | <0.001 | W |
| Rastrigin | 4.97e+00 | 3.01e+00 | 1.09e+01 | 1.12e+01 | 1.32e+01 | 1.38e+01 | 8.02e+00 | 7.52e+00 | 1.000 | T |
| Rosenbrock | **1.15e-02** | 7.33e+00 | **1.90e-01** | 9.92e+01 | **6.93e+00** | 3.33e+02 | **1.74e+01** | 7.00e+02 | <0.001 | W |
| Salomon | 2.00e-01 | 9.99e-02 | 4.00e-01 | 3.00e-01 | 4.60e-01 | 3.77e-01 | 2.81e-01 | 2.06e-01 | 0.868 | T |
| Sphere | **0** | 3.47e-04 | **0** | 1.13e-03 | **0** | 1.70e-03 | **0** | 1.50e-03 | <0.001 | W |
| Zacharov | **0** | 1.18e-04 | **0** | 5.40e-02 | **0** | 8.66e-02 | **0** | 9.78e-02 | <0.001 | W |

**Table A10. Shifted functions, D = 10, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | **7.55e-03** | 4.27e+00 | **1.81e-02** | 5.91e+00 | **8.50e-01** | 4.50e+00 | **2.50e+00** | <0.001 | L |
| Alpine01 | **0** | 5.79e-04 | **0** | 3.05e-02 | **2.49e-01** | 2.07e-01 | **8.45e-01** | 5.19e-01 | 0.026 | W |
| ChungReynolds | **0** | 7.26e-05 | **0** | 1.62e+00 | **0** | 2.65e+03 | **0** | 1.01e+04 | <0.001 | W |
| Csendes | 0 | **0** | 1.14e-07 | **0** | 1.49e-07 | **0** | 1.84e-07 | **0** | <0.001 | L |
| DixonPrice | **0** | 6.69e-01 | **6.67e-01** | 1.48e+00 | **3.22e+00** | 4.79e+00 | **1.53e+01** | 1.46e+01 | <0.001 | W |
| Griewank | **9.86e-03** | 5.81e-02 | **1.19e-01** | 2.79e-01 | **1.71e-01** | 3.28e-01 | **1.69e-01** | 2.20e-01 | 0.026 | W |
| Rastrigin | 7.96e+00 | **4.98e+00** | 1.64e+01 | **1.31e+01** | 1.90e+01 | **1.44e+01** | 8.13e+00 | **7.82e+00** | 0.047 | L |
| Rosenbrock | **2.42e-02** | 7.19e+00 | **3.92e+00** | 1.05e+02 | **6.67e+03** | 2.00e+02 | **3.56e+04** | 4.23e+02 | 0.002 | W |
| Salomon | 3.00e-01 | **9.99e-02** | 1.45e+00 | **3.00e-01** | 1.70e+00 | **4.00e-01** | 1.17e+00 | **3.94e-01** | <0.001 | L |
| Sphere | **0** | 3.44e-04 | **0** | 9.14e-04 | **0** | 6.32e+01 | **0** | 3.46e+02 | <0.001 | W |
| Zacharov | **0** | 6.58e-04 | **0** | 4.49e-02 | **1.08e+00** | 2.35e+00 | **5.94e+00** | 1.01e+01 | <0.001 | W |

**Table A11. Shifted functions, D = 20, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.11e+00 | 3.18e+00 | 3.96e+00 | 4.10e+00 | 4.01e+00 | 4.32e+00 | 5.10e-01 | 8.56e-01 | 0.502 | T |
| Alpine01 | 8.09e-01 | 5.63e-01 | 2.19e+00 | 3.02e+00 | 2.66e+00 | 2.78e+00 | 1.60e+00 | 1.51e+00 | 1.000 | T |
| ChungReynolds | **6.68e+01** | 8.23e+02 | **1.20e+03** | 9.89e+03 | **1.94e+03** | 1.50e+04 | **2.12e+03** | 2.02e+04 | <0.001 | W |
| Csendes | 0 | 0 | 2.84e-07 | 1.43e-07 | 9.72e-07 | 7.28e-07 | 2.19e-06 | 1.18e-06 | 1.000 | T |
| DixonPrice | 1.90e+00 | 4.68e+00 | 2.24e+01 | 4.16e+01 | 2.83e+01 | 4.27e+01 | 2.47e+01 | 2.44e+01 | 0.084 | T |
| Griewank | 5.31e-01 | 3.93e-01 | 9.02e-01 | 9.30e-01 | 8.71e-01 | 9.04e-01 | 1.30e-01 | 1.29e-01 | 1.000 | T |
| Rastrigin | **2.91e+01** | 2.14e+01 | **5.04e+01** | 8.21e+01 | **6.05e+01** | 8.33e+01 | **2.66e+01** | 2.35e+01 | 0.005 | W |
| Rosenbrock | **3.39e+02** | 4.02e+02 | **9.59e+02** | 2.57e+03 | **1.40e+03** | 2.75e+03 | **1.42e+03** | 2.11e+03 | 0.040 | W |
| Salomon | 6.04e-01 | 7.12e-01 | 1.11e+00 | 1.20e+00 | 1.15e+00 | 1.21e+00 | 2.87e-01 | 3.13e-01 | 1.000 | T |
| Sphere | **1.42e+01** | 9.44e+00 | **3.76e+01** | 6.51e+01 | **4.35e+01** | 6.34e+01 | **2.38e+01** | 3.03e+01 | 0.034 | W |
| Zacharov | 2.34e+00 | 4.91e-01 | 4.74e+00 | 3.37e+00 | 5.65e+00 | 3.70e+00 | 2.47e+00 | 2.16e+00 | 0.093 | T |

**Table A12. Shifted functions, D = 20, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **3.69e-02** | 1.30e+00 | **1.57e-01** | 2.57e+00 | **6.82e-01** | 2.80e+00 | **6.72e-01** | 9.81e-01 | <0.001 | W |
| Alpine01 | **6.03e-03** | 6.10e-02 | **1.44e-02** | 3.00e-01 | **4.24e-01** | 6.95e-01 | **2.03e+00** | 1.08e+00 | <0.001 | W |
| ChungReynolds | **1.78e-05** | 7.32e+01 | **9.38e-04** | 3.04e+03 | **2.80e-03** | 4.01e+03 | **5.06e-03** | 4.03e+03 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 6.97e-08 | **0** | 3.38e-07 | **0** | 7.48e-07 | <0.001 | W |
| DixonPrice | **6.80e-01** | 1.88e+00 | **1.07e+00** | 1.15e+01 | **1.41e+00** | 2.20e+01 | **7.93e-01** | 2.16e+01 | <0.001 | W |
| Griewank | **1.16e-03** | 1.59e-01 | **2.06e-02** | 5.22e-01 | **2.68e-02** | 5.48e-01 | **2.72e-02** | 2.36e-01 | <0.001 | W |
| Rastrigin | **9.06e+00** | 2.44e+01 | **2.58e+01** | 4.27e+01 | **2.60e+01** | 5.94e+01 | **8.26e+00** | 3.15e+01 | <0.001 | W |
| Rosenbrock | **2.11e+01** | 2.42e+02 | **9.48e+01** | 1.10e+03 | **1.34e+02** | 1.52e+03 | **1.13e+02** | 1.30e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 4.04e-01 | **3.00e-01** | 8.55e-01 | **3.08e-01** | 8.85e-01 | **6.74e-02** | 2.95e-01 | <0.001 | W |
| Sphere | **3.25e-03** | 6.22e+00 | **1.76e-02** | 4.52e+01 | **2.86e-02** | 5.71e+01 | **2.81e-02** | 4.63e+01 | <0.001 | W |
| Zacharov | 1.59e-01 | 1.33e-01 | 8.21e-01 | 5.80e-01 | 1.18e+00 | 8.37e-01 | 1.01e+00 | 6.39e-01 | 0.096 | T |

**Table A13. Shifted functions, D = 20, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **8.99e-05** | 9.11e-01 | **1.61e-03** | 2.31e+00 | **4.55e-01** | 2.72e+00 | **6.61e-01** | 1.20e+00 | <0.001 | W |
| Alpine01 | **5.01e-05** | 3.69e-02 | **2.19e-04** | 3.74e-01 | **6.82e-04** | 4.80e-01 | **1.06e-03** | 4.88e-01 | <0.001 | W |
| ChungReynolds | **0** | 5.84e+01 | **0** | 2.54e+03 | **0** | 6.70e+03 | **0** | 1.15e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 3.73e-08 | **0** | 3.87e-07 | **0** | 8.56e-07 | <0.001 | W |
| DixonPrice | **7.37e-02** | 8.67e-01 | **6.70e-01** | 2.84e+01 | **8.63e-01** | 2.90e+01 | **4.79e-01** | 2.01e+01 | <0.001 | W |
| Griewank | **1.07e-08** | 1.21e-01 | **9.86e-03** | 4.38e-01 | **1.22e-02** | 4.96e-01 | **1.22e-02** | 2.48e-01 | <0.001 | W |
| Rastrigin | **8.96e+00** | 1.91e+01 | **2.39e+01** | 3.42e+01 | **2.44e+01** | 5.19e+01 | **7.72e+00** | 3.44e+01 | <0.001 | W |
| Rosenbrock | **4.53e+00** | 1.96e+02 | **1.95e+01** | 1.15e+03 | **4.73e+01** | 1.48e+03 | **4.39e+01** | 1.22e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 2.08e-01 | **3.00e-01** | 7.00e-01 | **2.77e-01** | 6.91e-01 | **6.79e-02** | 2.58e-01 | <0.001 | W |
| Sphere | **1.81e-07** | 2.75e+00 | **1.16e-06** | 4.66e+01 | **2.86e-06** | 5.09e+01 | **8.60e-06** | 4.53e+01 | <0.001 | W |
| Zacharov | 6.77e-02 | 1.27e-01 | 5.21e-01 | 6.47e-01 | 7.71e-01 | 8.70e-01 | 8.16e-01 | 7.73e-01 | 0.477 | T |

**Table A14. Shifted functions, D = 20, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **8.14e-08** | 4.56e-01 | **4.61e-06** | 2.12e+00 | **5.71e-01** | 2.42e+00 | **8.55e-01** | 1.19e+00 | <0.001 | W |
| Alpine01 | **0** | 2.41e-02 | **2.79e-07** | 2.64e-01 | **2.00e-02** | 3.65e-01 | **1.09e-01** | 3.59e-01 | <0.001 | W |
| ChungReynolds | **0** | 8.49e+01 | **0** | 2.25e+03 | **0** | 1.03e+04 | **0** | 2.33e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 2.98e-08 | **0** | 5.87e-07 | **0** | 1.09e-06 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.14e+00 | **6.67e-01** | 4.20e+01 | **7.38e-01** | 3.59e+01 | **2.01e-01** | 2.79e+01 | <0.001 | W |
| Griewank | **0** | 4.64e-02 | **9.86e-03** | 2.97e-01 | **1.43e-02** | 4.00e-01 | **1.70e-02** | 2.40e-01 | <0.001 | W |
| Rastrigin | **1.09e+01** | 1.37e+01 | **2.42e+01** | 2.74e+01 | **2.58e+01** | 4.05e+01 | **1.30e+01** | 2.92e+01 | 0.036 | W |
| Rosenbrock | **2.11e-01** | 1.07e+02 | **1.63e+01** | 1.82e+03 | **3.52e+01** | 2.30e+03 | **3.28e+01** | 1.60e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 7.50e-01 | **2.87e-01** | 7.57e-01 | **6.72e-02** | 3.14e-01 | <0.001 | W |
| Sphere | **0** | 1.85e+00 | **0** | 2.75e+01 | **0** | 4.69e+01 | **0** | 5.23e+01 | <0.001 | W |
| Zacharov | **1.85e-03** | 5.15e-02 | **1.71e-02** | 8.37e-01 | **2.49e-02** | 1.42e+00 | **2.58e-02** | 1.39e+00 | <0.001 | W |

**Table A15. Shifted functions, D = 20, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 4.42e-01 | **1.29e+00** | 1.98e+00 | **1.19e+00** | 2.62e+00 | **1.03e+00** | 1.57e+00 | 0.001 | W |
| Alpine01 | **0** | 2.88e-02 | **0** | 3.40e-01 | **1.28e-01** | 4.88e-01 | **4.85e-01** | 5.71e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.23e+02 | **0** | 4.59e+03 | **0** | 1.21e+04 | **0** | 1.90e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 1.15e-07 | **0** | 4.00e-06 | **0** | 1.21e-05 | <0.001 | W |
| DixonPrice | **2.51e-07** | 1.17e+00 | **6.67e-01** | 3.10e+01 | **6.44e-01** | 2.84e+01 | **1.22e-01** | 1.78e+01 | <0.001 | W |
| Griewank | **0** | 2.68e-02 | **1.60e-02** | 3.09e-01 | **3.73e-02** | 3.61e-01 | **7.88e-02** | 2.86e-01 | <0.001 | W |
| Rastrigin | **1.09e+01** | 1.69e+01 | **2.79e+01** | 3.84e+01 | **2.93e+01** | 6.04e+01 | **9.38e+00** | 3.89e+01 | 0.002 | W |
| Rosenbrock | **5.36e-01** | 9.60e+01 | **1.64e+01** | 1.40e+03 | **3.75e+01** | 1.66e+03 | **3.49e+01** | 1.22e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 8.00e-01 | **3.03e-01** | 8.63e-01 | **8.09e-02** | 4.29e-01 | <0.001 | W |
| Sphere | **0** | 1.85e+00 | **0** | 2.10e+01 | **0** | 3.22e+01 | **0** | 2.94e+01 | <0.001 | W |
| Zacharov | **1.18e-06** | 7.38e-02 | **2.26e-04** | 1.80e+00 | **1.79e-03** | 2.17e+00 | **4.48e-03** | 2.07e+00 | <0.001 | W |

**Table A16. Shifted functions, D = 20, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 8.46e-01 | **1.53e+00** | 2.87e+00 | **1.22e+00** | 2.94e+00 | **1.18e+00** | 1.43e+00 | <0.001 | W |
| Alpine01 | **0** | 1.67e-02 | **0** | 3.88e-01 | **0** | 7.23e-01 | **0** | 1.63e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.40e+02 | **0** | 3.90e+03 | **0** | 1.12e+04 | **0** | 1.76e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 5.27e-08 | **0** | 8.42e-07 | **0** | 1.23e-06 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.07e+00 | **6.67e-01** | 3.45e+01 | **6.67e-01** | 3.25e+01 | **0** | 2.36e+01 | <0.001 | W |
| Griewank | **0** | 2.58e-02 | **8.63e-03** | 2.93e-01 | **1.47e-02** | 3.33e-01 | **1.76e-02** | 2.75e-01 | <0.001 | W |
| Rastrigin | 1.59e+01 | 2.02e+01 | 3.18e+01 | 3.24e+01 | 3.36e+01 | 4.38e+01 | 1.18e+01 | 2.72e+01 | 0.205 | T |
| Rosenbrock | **4.26e-02** | 6.83e+01 | **1.31e+01** | 1.63e+03 | **2.08e+01** | 2.26e+03 | **2.81e+01** | 2.59e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **3.00e-01** | 8.00e-01 | **3.60e-01** | 8.87e-01 | **1.10e-01** | 3.88e-01 | <0.001 | W |
| Sphere | **0** | 6.57e-01 | **0** | 2.77e+01 | **0** | 4.37e+01 | **0** | 3.81e+01 | <0.001 | W |
| Zacharov | **5.04e-08** | 5.66e-02 | **5.93e-05** | 2.24e+00 | **7.20e-04** | 2.76e+00 | **1.85e-03** | 3.05e+00 | <0.001 | W |

**Table A17. Shifted functions, D = 20, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **0** | 1.72e-01 | **2.17e+00** | 2.48e+00 | **2.04e+00** | 2.90e+00 | **1.03e+00** | 1.57e+00 | 0.026 | W |
| Alpine01 | **0** | 2.10e-02 | **0** | 3.07e-01 | **6.15e-02** | 3.92e-01 | **3.37e-01** | 3.58e-01 | <0.001 | W |
| ChungReynolds | **0** | 1.03e+02 | **0** | 5.82e+03 | **0** | 1.64e+04 | **0** | 1.98e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 7.80e-08 | **5.92e-08** | 3.99e-06 | **1.47e-07** | 1.21e-05 | 0.005 | W |
| DixonPrice | **0** | 8.68e-01 | **6.67e-01** | 3.66e+01 | **6.44e-01** | 3.53e+01 | **1.22e-01** | 3.02e+01 | <0.001 | W |
| Griewank | **0** | 2.99e-02 | **2.09e-02** | 3.51e-01 | **2.69e-02** | 4.25e-01 | **2.60e-02** | 3.40e-01 | <0.001 | W |
| Rastrigin | **1.79e+01** | 1.69e+01 | **3.78e+01** | 3.31e+01 | **3.90e+01** | 5.46e+01 | **1.29e+01** | 3.39e+01 | 0.040 | W |
| Rosenbrock | **6.73e-06** | 8.99e+01 | **1.23e+01** | 2.16e+03 | **2.75e+01** | 2.60e+03 | **3.11e+01** | 1.86e+03 | <0.001 | W |
| Salomon | **2.00e-01** | 3.00e-01 | **4.00e-01** | 9.50e-01 | **4.43e-01** | 9.92e-01 | **3.83e-01** | 5.65e-01 | <0.001 | W |
| Sphere | **0** | 3.41e+00 | **0** | 3.88e+01 | **0** | 7.16e+01 | **0** | 1.24e+02 | <0.001 | W |
| Zacharov | **0** | 2.83e-02 | **6.64e-07** | 2.09e+00 | **1.22e-03** | 2.54e+00 | **6.45e-03** | 2.51e+00 | <0.001 | W |

**Table A18. Shifted functions, D = 20, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 0 | 1.00e-01 | 2.52e+00 | 3.65e+00 | 2.94e+00 | 3.59e+00 | 1.66e+00 | 1.85e+00 | 0.341 | T |
| Alpine01 | **0** | 2.24e-02 | **0** | 2.13e-01 | **0** | 3.13e-01 | **0** | 2.91e-01 | <0.001 | W |
| ChungReynolds | **0** | 6.23e+01 | **0** | 5.98e+03 | **0** | 2.42e+04 | **0** | 4.25e+04 | <0.001 | W |
| Csendes | 0 | 0 | 1.20e-08 | 7.68e-08 | 1.06e-07 | 5.49e-06 | 1.81e-07 | 1.53e-05 | 0.079 | T |
| DixonPrice | **0** | 1.43e+00 | **6.67e-01** | 3.07e+01 | **6.00e-01** | 3.38e+01 | **2.03e-01** | 2.10e+01 | <0.001 | W |
| Griewank | **0** | 2.61e-02 | **1.48e-02** | 3.70e-01 | **2.06e-02** | 4.30e-01 | **2.31e-02** | 3.25e-01 | <0.001 | W |
| Rastrigin | 9.95e+00 | 1.85e+01 | 4.28e+01 | 3.86e+01 | 4.10e+01 | 4.84e+01 | 1.42e+01 | 2.58e+01 | 0.382 | T |
| Rosenbrock | **1.18e-02** | 1.32e+02 | **1.06e+01** | 2.10e+03 | **2.38e+01** | 7.40e+03 | **3.18e+01** | 2.79e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 3.00e-01 | **6.00e-01** | 9.00e-01 | **6.93e-01** | 9.50e-01 | **3.33e-01** | 3.76e-01 | 0.030 | W |
| Sphere | **0** | 1.31e+00 | **0** | 2.86e+01 | **0** | 6.58e+01 | **0** | 1.10e+02 | <0.001 | W |
| Zacharov | **0** | 3.82e-02 | **6.66e-07** | 2.38e+00 | **1.89e-02** | 4.31e+00 | **5.63e-02** | 4.95e+00 | <0.001 | W |

**Table A19. Shifted functions, D = 20, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.42e+00 | **1.33e-01** | 5.81e+00 | **2.60e+00** | 6.81e+00 | **3.01e+00** | 4.53e+00 | **1.88e+00** | 0.002 | L |
| Alpine01 | **0** | 2.25e-02 | **0** | 6.67e-01 | **3.51e-01** | 7.91e-01 | **1.08e+00** | 6.20e-01 | 0.006 | W |
| ChungReynolds | **0** | 9.23e+01 | **0** | 1.57e+04 | **0** | 5.92e+04 | **0** | 1.24e+05 | <0.001 | W |
| Csendes | 0 | 0 | 1.26e-07 | 1.15e-07 | 2.83e-07 | 1.73e-05 | 3.31e-07 | 7.30e-05 | 0.152 | T |
| DixonPrice | **0** | 2.03e+00 | **6.67e-01** | 4.65e+01 | **5.78e-01** | 6.33e+01 | **2.30e-01** | 8.99e+01 | <0.001 | W |
| Griewank | **0** | 6.00e-02 | **5.77e-02** | 4.90e-01 | **1.24e-01** | 5.06e-01 | **2.35e-01** | 2.70e-01 | <0.001 | W |
| Rastrigin | 2.49e+01 | 1.84e+01 | 6.02e+01 | 3.63e+01 | 5.56e+01 | 4.63e+01 | 1.46e+01 | 2.39e+01 | 0.121 | T |
| Rosenbrock | **4.97e-02** | 2.46e+02 | **6.26e+00** | 3.10e+03 | **1.28e+01** | 1.27e+04 | **2.30e+01** | 3.65e+04 | <0.001 | W |
| Salomon | 6.00e-01 | **3.00e-01** | 1.65e+00 | **8.50e-01** | 2.13e+00 | **1.07e+00** | 1.35e+00 | **6.77e-01** | 0.002 | L |
| Sphere | **0** | 2.05e+00 | **0** | 6.53e+01 | **0** | 1.12e+02 | **0** | 2.03e+02 | <0.001 | W |
| Zacharov | **0** | 4.87e-02 | **1.55e-04** | 4.36e+00 | **6.01e-01** | 8.90e+00 | **2.58e+00** | 1.15e+01 | <0.001 | W |

**Table A20. Shifted functions, D = 20, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.84e+00 | **1.42e+00** | 1.43e+01 | **7.31e+00** | 1.39e+01 | **7.80e+00** | 5.08e+00 | **3.93e+00** | <0.001 | L |
| Alpine01 | 0 | 2.49e-02 | 0 | 7.10e-01 | 5.76e-01 | 9.09e-01 | 1.27e+00 | 6.09e-01 | 0.069 | T |
| ChungReynolds | **0** | 1.77e+02 | **0** | 7.53e+04 | **5.51e+03** | 1.06e+06 | **3.02e+04** | 1.73e+06 | <0.001 | W |
| Csendes | **0** | 0 | **5.17e-07** | 2.58e-06 | **5.90e-07** | 1.88e-04 | **4.41e-07** | 8.08e-04 | 0.008 | W |
| DixonPrice | **0** | 1.28e+00 | **6.67e-01** | 4.84e+01 | **1.93e+00** | 5.54e+02 | **7.80e+00** | 1.39e+03 | <0.001 | W |
| Griewank | **0** | 4.16e-02 | **9.24e-02** | 5.36e-01 | **1.57e-01** | 6.44e-01 | **1.65e-01** | 5.15e-01 | <0.001 | W |
| Rastrigin | 3.09e+01 | 3.31e+01 | 7.35e+01 | 5.71e+01 | 7.24e+01 | 6.22e+01 | 1.93e+01 | 2.17e+01 | 0.146 | T |
| Rosenbrock | **3.64e-01** | 5.79e+02 | **7.27e+00** | 5.55e+03 | **3.31e+01** | 6.25e+04 | **4.65e+01** | 1.38e+05 | <0.001 | W |
| Salomon | 2.70e+00 | **5.00e-01** | 6.80e+00 | **2.50e+00** | 6.80e+00 | **2.71e+00** | 2.83e+00 | **2.18e+00** | <0.001 | L |
| Sphere | **0** | 5.96e+00 | **0** | 9.69e+01 | **0** | 5.08e+02 | **0** | 8.55e+02 | <0.001 | W |
| Zacharov | **1.22e-08** | 4.66e-01 | **4.85e-05** | 1.20e+01 | **2.16e+00** | 1.81e+01 | **7.27e+00** | 1.61e+01 | <0.001 | W |

**Table A21. Shifted functions, D = 30, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 5.50e+00 | 5.24e+00 | 6.80e+00 | 6.75e+00 | 7.00e+00 | 7.00e+00 | 9.54e-01 | 1.18e+00 | 1.000 | T |
| Alpine01 | 3.70e+00 | 3.99e+00 | 7.13e+00 | 8.32e+00 | 8.52e+00 | 8.69e+00 | 3.54e+00 | 3.80e+00 | 1.000 | T |
| ChungReynolds | 9.31e+04 | 2.52e+04 | 2.74e+05 | 2.76e+05 | 3.80e+05 | 3.36e+05 | 3.71e+05 | 2.77e+05 | 1.000 | T |
| Csendes | 7.37e-06 | **8.36e-07** | 1.68e-04 | **4.76e-05** | 2.25e-04 | **6.96e-05** | 2.03e-04 | **7.50e-05** | <0.001 | L |
| DixonPrice | 6.10e+01 | 7.34e+01 | 5.51e+02 | 4.16e+02 | 6.38e+02 | 4.81e+02 | 4.45e+02 | 3.45e+02 | 0.177 | T |
| Griewank | 1.04e+00 | 1.04e+00 | 1.11e+00 | 1.09e+00 | 1.11e+00 | 1.11e+00 | 4.12e-02 | 6.24e-02 | 1.000 | T |
| Rastrigin | **6.67e+01** | 7.51e+01 | **1.15e+02** | 1.44e+02 | **1.16e+02** | 1.46e+02 | **3.19e+01** | 3.81e+01 | 0.014 | W |
| Rosenbrock | 1.92e+04 | 1.39e+04 | 7.45e+04 | 8.77e+04 | 9.03e+04 | 8.84e+04 | 5.92e+04 | 5.74e+04 | 1.000 | T |
| Salomon | 2.00e+00 | 1.90e+00 | 3.40e+00 | 3.13e+00 | 3.35e+00 | 3.16e+00 | 6.81e-01 | 5.27e-01 | 1.000 | T |
| Sphere | 1.97e+02 | 1.32e+02 | 5.46e+02 | 5.18e+02 | 5.61e+02 | 5.47e+02 | 2.29e+02 | 3.00e+02 | 1.000 | T |
| Zacharov | 2.41e+01 | **9.60e+00** | 4.19e+01 | **2.83e+01** | 4.81e+01 | **2.97e+01** | 1.79e+01 | **1.37e+01** | <0.001 | L |

**Table A22. Shifted functions, D = 30, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **9.08e-01** | 2.12e+00 | **2.61e+00** | 3.14e+00 | **2.62e+00** | 3.34e+00 | **8.11e-01** | 9.47e-01 | 0.005 | W |
| Alpine01 | **9.49e-02** | 5.00e-01 | **3.81e-01** | 1.91e+00 | **5.12e-01** | 2.06e+00 | **3.32e-01** | 1.05e+00 | <0.001 | W |
| ChungReynolds | **7.61e+00** | 1.72e+03 | **3.46e+01** | 2.91e+04 | **5.48e+01** | 5.82e+04 | **7.79e+01** | 6.27e+04 | <0.001 | W |
| Csendes | **0** | 1.86e-08 | **3.50e-08** | 2.78e-06 | **1.63e-07** | 7.40e-06 | **2.87e-07** | 1.46e-05 | <0.001 | W |
| DixonPrice | **4.81e+00** | 3.34e+01 | **1.30e+01** | 1.49e+02 | **1.50e+01** | 2.26e+02 | **8.27e+00** | 1.95e+02 | <0.001 | W |
| Griewank | **6.00e-02** | 8.33e-01 | **2.32e-01** | 9.91e-01 | **2.35e-01** | 9.75e-01 | **1.13e-01** | 7.96e-02 | <0.001 | W |
| Rastrigin | **3.33e+01** | 4.62e+01 | **5.75e+01** | 8.80e+01 | **6.21e+01** | 1.03e+02 | **1.76e+01** | 5.10e+01 | <0.001 | W |
| Rosenbrock | **1.27e+02** | 1.26e+03 | **4.67e+02** | 2.28e+04 | **5.53e+02** | 2.38e+04 | **3.35e+02** | 1.96e+04 | <0.001 | W |
| Salomon | **6.00e-01** | 7.00e-01 | **9.96e-01** | 1.80e+00 | **9.79e-01** | 1.79e+00 | **2.36e-01** | 4.61e-01 | <0.001 | W |
| Sphere | **1.07e+00** | 5.69e+01 | **5.52e+00** | 2.15e+02 | **7.00e+00** | 2.62e+02 | **4.61e+00** | 1.65e+02 | <0.001 | W |
| Zacharov | 8.60e+00 | **1.53e+00** | 2.01e+01 | **8.00e+00** | 2.18e+01 | **9.42e+00** | 8.49e+00 | **4.99e+00** | <0.001 | L |

**Table A23. Shifted functions, D = 30, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | **7.71e-02** | 8.59e-01 | **1.92e+00** | 2.30e+00 | **1.85e+00** | 2.86e+00 | **7.44e-01** | 1.55e+00 | 0.026 | W |
| Alpine01 | **4.18e-03** | 2.35e-01 | **1.70e-02** | 8.95e-01 | **8.39e-02** | 2.00e+00 | **1.40e-01** | 4.31e+00 | <0.001 | W |
| ChungReynolds | **8.32e-06** | 3.67e+02 | **3.78e-04** | 1.29e+04 | **1.02e-03** | 3.05e+04 | **1.72e-03** | 3.91e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 1.74e-06 | **0** | 3.95e-06 | **0** | 9.89e-06 | <0.001 | W |
| DixonPrice | **6.92e-01** | 7.97e+00 | **4.22e+00** | 1.08e+02 | **4.54e+00** | 1.84e+02 | **2.73e+00** | 2.14e+02 | <0.001 | W |
| Griewank | **1.24e-04** | 4.72e-01 | **1.18e-02** | 9.83e-01 | **2.02e-02** | 9.29e-01 | **2.06e-02** | 1.49e-01 | <0.001 | W |
| Rastrigin | 3.18e+01 | 3.44e+01 | 5.73e+01 | 6.38e+01 | 5.73e+01 | 7.54e+01 | 1.37e+01 | 4.92e+01 | 0.109 | T |
| Rosenbrock | **3.06e+01** | 2.07e+03 | **8.95e+01** | 4.83e+03 | **1.06e+02** | 1.11e+04 | **4.68e+01** | 1.31e+04 | <0.001 | W |
| Salomon | **3.66e-01** | 6.00e-01 | **6.00e-01** | 1.90e+00 | **5.85e-01** | 1.89e+00 | **1.77e-01** | 5.86e-01 | <0.001 | W |
| Sphere | **1.70e-03** | 4.29e+01 | **1.29e-02** | 1.91e+02 | **1.73e-02** | 2.39e+02 | **1.49e-02** | 1.54e+02 | <0.001 | W |
| Zacharov | 3.55e+00 | **1.10e+00** | 1.62e+01 | **4.77e+00** | 1.80e+01 | **5.65e+00** | 1.11e+01 | **3.97e+00** | <0.001 | L |

**Table A24. Shifted functions, D = 30, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.74e-04 | 7.97e-01 | 2.01e+00 | 2.04e+00 | 2.04e+00 | 2.35e+00 | 1.01e+00 | 1.18e+00 | 1.000 | T |
| Alpine01 | **6.35e-05** | 2.34e-01 | **2.00e-03** | 1.07e+00 | **2.20e-01** | 1.79e+00 | **5.51e-01** | 4.00e+00 | <0.001 | W |
| ChungReynolds | **0** | 6.62e+01 | **0** | 1.54e+04 | **0** | 5.65e+04 | **0** | 8.52e+04 | <0.001 | W |
| Csendes | **0** | 0 | **0** | 7.06e-07 | **0** | 7.10e-06 | **1.09e-08** | 1.69e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 2.04e+01 | **9.76e-01** | 1.18e+02 | **1.85e+00** | 1.68e+02 | **1.57e+00** | 2.04e+02 | <0.001 | W |
| Griewank | **0** | 4.14e-01 | **7.40e-03** | 9.48e-01 | **1.61e-02** | 8.54e-01 | **2.12e-02** | 1.97e-01 | <0.001 | W |
| Rastrigin | 3.58e+01 | 3.32e+01 | 5.97e+01 | 6.30e+01 | 6.35e+01 | 8.47e+01 | 1.90e+01 | 5.48e+01 | 1.000 | T |
| Rosenbrock | **1.82e+01** | 9.81e+02 | **5.56e+01** | 5.92e+03 | **6.50e+01** | 1.92e+04 | **6.55e+01** | 2.19e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 8.00e-01 | **5.00e-01** | 1.90e+00 | **6.10e-01** | 1.90e+00 | **3.28e-01** | 4.55e-01 | <0.001 | W |
| Sphere | **1.81e-07** | 1.49e+01 | **9.27e-07** | 2.33e+02 | **1.95e-06** | 2.36e+02 | **2.68e-06** | 1.89e+02 | <0.001 | W |
| Zacharov | 1.28e+00 | 8.05e-01 | 6.47e+00 | 6.82e+00 | 8.89e+00 | 7.25e+00 | 1.01e+01 | 5.02e+00 | 1.000 | T |

**Table A25. Shifted functions, D = 30, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.16e+00 | 7.07e-01 | 2.54e+00 | 2.64e+00 | 3.08e+00 | 3.08e+00 | 1.38e+00 | 1.94e+00 | 0.871 | T |
| Alpine01 | **6.15e-08** | 1.43e-01 | **1.79e-06** | 9.15e-01 | **2.11e-01** | 1.12e+00 | **5.06e-01** | 7.27e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.80e+01 | **0** | 4.17e+04 | **0** | 1.18e+05 | **0** | 1.59e+05 | <0.001 | W |
| Csendes | **0** | 3.54e-08 | **1.34e-08** | 2.70e-06 | **4.86e-08** | 7.73e-06 | **6.68e-08** | 1.67e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.19e+00 | **6.67e-01** | 1.13e+02 | **8.84e-01** | 1.73e+02 | **5.14e-01** | 1.62e+02 | <0.001 | W |
| Griewank | **0** | 2.33e-01 | **9.86e-03** | 9.05e-01 | **1.56e-02** | 8.58e-01 | **1.91e-02** | 1.84e-01 | <0.001 | W |
| Rastrigin | 3.48e+01 | 3.61e+01 | 6.96e+01 | 5.97e+01 | 7.18e+01 | 7.13e+01 | 2.40e+01 | 4.22e+01 | 0.786 | T |
| Rosenbrock | **1.45e+01** | 1.35e+03 | **2.81e+01** | 4.27e+03 | **4.87e+01** | 2.00e+04 | **3.37e+01** | 3.09e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 8.00e-01 | **6.00e-01** | 1.90e+00 | **6.67e-01** | 1.98e+00 | **2.20e-01** | 6.27e-01 | <0.001 | W |
| Sphere | **0** | 2.39e+01 | **0** | 2.22e+02 | **0** | 3.08e+02 | **0** | 2.45e+02 | <0.001 | W |
| Zacharov | **2.22e-01** | 2.60e+00 | **2.11e+00** | 8.12e+00 | **2.61e+00** | 9.44e+00 | **2.69e+00** | 5.36e+00 | <0.001 | W |

**Table A26. Shifted functions, D = 30, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.34e+00 | 1.92e-01 | 2.78e+00 | 2.26e+00 | 3.17e+00 | 2.48e+00 | 1.54e+00 | 1.65e+00 | 0.161 | T |
| Alpine01 | **0** | 1.62e-01 | **2.20e-07** | 7.49e-01 | **9.25e-02** | 1.27e+00 | **3.13e-01** | 1.22e+00 | <0.001 | W |
| ChungReynolds | **0** | 8.31e+01 | **0** | 6.75e+04 | **0** | 1.36e+05 | **0** | 1.99e+05 | <0.001 | W |
| Csendes | **0** | 0 | **3.67e-08** | 2.63e-06 | **1.90e-07** | 7.84e-06 | **2.85e-07** | 1.65e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.04e+00 | **6.67e-01** | 1.42e+02 | **1.23e+00** | 2.54e+02 | **1.16e+00** | 2.98e+02 | <0.001 | W |
| Griewank | **0** | 5.72e-01 | **1.48e-02** | 9.70e-01 | **1.90e-02** | 9.11e-01 | **1.59e-02** | 1.62e-01 | <0.001 | W |
| Rastrigin | 1.79e+01 | 3.68e+01 | 7.13e+01 | 6.21e+01 | 7.07e+01 | 8.52e+01 | 2.27e+01 | 5.15e+01 | 0.543 | T |
| Rosenbrock | **4.46e+00** | 5.82e+02 | **2.20e+01** | 3.42e+03 | **3.65e+01** | 2.12e+04 | **3.30e+01** | 3.29e+04 | <0.001 | W |
| Salomon | **3.00e-01** | 1.10e+00 | **6.00e-01** | 2.10e+00 | **7.43e-01** | 2.07e+00 | **4.41e-01** | 5.11e-01 | <0.001 | W |
| Sphere | **0** | 2.61e+01 | **0** | 2.34e+02 | **0** | 3.14e+02 | **0** | 2.95e+02 | <0.001 | W |
| Zacharov | **2.30e-01** | 1.42e+00 | **1.49e+00** | 8.38e+00 | **2.36e+00** | 1.05e+01 | **2.20e+00** | 7.60e+00 | <0.001 | W |

**Table A27. Shifted functions, D = 30, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.50e+00 | 1.32e-01 | 3.49e+00 | 2.21e+00 | 3.86e+00 | 2.83e+00 | 1.72e+00 | 2.14e+00 | 0.070 | T |
| Alpine01 | **0** | 2.25e-01 | **0** | 1.58e+00 | **7.67e-02** | 1.46e+00 | **2.88e-01** | 8.24e-01 | <0.001 | W |
| ChungReynolds | **0** | 2.73e+02 | **0** | 5.24e+04 | **0** | 1.97e+05 | **0** | 4.19e+05 | <0.001 | W |
| Csendes | **0** | 5.85e-08 | **2.15e-07** | 2.33e-06 | **3.62e-07** | 6.29e-06 | **3.61e-07** | 1.53e-05 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.34e+01 | **6.67e-01** | 1.08e+02 | **8.10e-01** | 1.87e+02 | **5.43e-01** | 2.59e+02 | <0.001 | W |
| Griewank | **0** | 6.12e-01 | **2.46e-02** | 9.38e-01 | **4.34e-02** | 9.20e-01 | **5.68e-02** | 1.22e-01 | <0.001 | W |
| Rastrigin | 3.50e+01 | 2.92e+01 | 8.61e+01 | 6.68e+01 | 8.53e+01 | 7.67e+01 | 2.35e+01 | 4.03e+01 | 0.070 | T |
| Rosenbrock | **1.10e+01** | 5.73e+02 | **2.49e+01** | 5.03e+03 | **4.32e+01** | 1.87e+04 | **3.20e+01** | 2.32e+04 | <0.001 | W |
| Salomon | **5.00e-01** | 1.40e+00 | **9.50e-01** | 2.25e+00 | **1.01e+00** | 2.32e+00 | **3.73e-01** | 5.78e-01 | <0.001 | W |
| Sphere | **0** | 1.18e+01 | **0** | 1.39e+02 | **0** | 2.16e+02 | **0** | 1.79e+02 | <0.001 | W |
| Zacharov | 3.67e-02 | 3.14e+00 | 2.83e+00 | 1.22e+01 | 8.57e+00 | 1.51e+01 | 1.20e+01 | 1.05e+01 | 0.070 | T |

**Table A28. Shifted functions, D = 30, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 2.01e+00 | 3.44e-01 | 5.75e+00 | 4.51e+00 | 6.22e+00 | 4.12e+00 | 2.93e+00 | 2.12e+00 | 0.063 | T |
| Alpine01 | **0** | 1.62e-01 | **0** | 1.55e+00 | **3.01e-01** | 1.90e+00 | **6.00e-01** | 1.87e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.96e+02 | **0** | 1.58e+05 | **0** | 5.42e+05 | **0** | 1.18e+06 | <0.001 | W |
| Csendes | **1.38e-08** | 0 | **1.66e-07** | 2.79e-06 | **3.37e-07** | 6.35e-05 | **2.90e-07** | 1.57e-04 | <0.001 | W |
| DixonPrice | **0** | 1.13e+01 | **6.67e-01** | 1.74e+02 | **6.22e-01** | 2.50e+02 | **1.69e-01** | 2.56e+02 | <0.001 | W |
| Griewank | **0** | 4.80e-01 | **3.07e-02** | 9.42e-01 | **5.03e-02** | 9.06e-01 | **5.29e-02** | 1.55e-01 | <0.001 | W |
| Rastrigin | 4.58e+01 | **3.87e+01** | 9.70e+01 | **6.96e+01** | 9.47e+01 | **7.93e+01** | 2.46e+01 | **3.94e+01** | 0.045 | L |
| Rosenbrock | **1.92e-01** | 1.19e+03 | **2.23e+01** | 1.27e+04 | **3.45e+01** | 7.61e+04 | **3.03e+01** | 1.25e+05 | <0.001 | W |
| Salomon | 1.00e+00 | 1.30e+00 | 2.05e+00 | 2.40e+00 | 2.13e+00 | 2.63e+00 | 9.21e-01 | 8.63e-01 | 0.063 | T |
| Sphere | **0** | 4.55e+01 | **0** | 2.43e+02 | **0** | 3.50e+02 | **0** | 3.18e+02 | <0.001 | W |
| Zacharov | 1.66e+00 | 2.12e+00 | 1.04e+01 | 1.47e+01 | 2.35e+01 | 1.61e+01 | 3.60e+01 | 8.05e+00 | 0.887 | T |

**Table A29. Shifted functions, D = 30, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.98e+00 | **6.55e-01** | 1.08e+01 | **4.99e+00** | 1.06e+01 | **4.97e+00** | 3.60e+00 | **2.65e+00** | <0.001 | L |
| Alpine01 | **0** | 2.63e-01 | **0** | 1.50e+00 | **3.47e-01** | 1.73e+00 | **1.05e+00** | 1.10e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.86e+02 | **0** | 3.37e+05 | **0** | 1.17e+06 | **0** | 3.54e+06 | <0.001 | W |
| Csendes | **2.09e-08** | 1.37e-08 | **5.89e-07** | 3.31e-06 | **5.84e-07** | 4.65e-04 | **3.99e-07** | 2.39e-03 | <0.001 | W |
| DixonPrice | **0** | 1.85e+01 | **6.67e-01** | 2.72e+02 | **6.32e-01** | 8.68e+02 | **1.81e-01** | 1.42e+03 | <0.001 | W |
| Griewank | **0** | 5.01e-01 | **3.43e-02** | 9.88e-01 | **9.60e-02** | 9.94e-01 | **1.23e-01** | 2.32e-01 | <0.001 | W |
| Rastrigin | 5.27e+01 | **4.13e+01** | 1.07e+02 | **7.83e+01** | 1.09e+02 | **8.02e+01** | 2.93e+01 | **3.30e+01** | <0.001 | L |
| Rosenbrock | **5.57e-02** | 1.61e+03 | **2.11e+01** | 3.42e+04 | **3.45e+01** | 7.54e+04 | **3.15e+01** | 1.14e+05 | <0.001 | W |
| Salomon | 1.60e+00 | **1.70e+00** | 5.00e+00 | **2.70e+00** | 5.17e+00 | **2.73e+00** | 2.06e+00 | **6.74e-01** | <0.001 | L |
| Sphere | **0** | 7.05e+01 | **0** | 3.85e+02 | **0** | 4.94e+02 | **0** | 3.48e+02 | <0.001 | W |
| Zacharov | 1.39e+00 | 6.23e+00 | 2.21e+01 | 3.01e+01 | 3.08e+01 | 3.02e+01 | 2.70e+01 | 1.55e+01 | 0.855 | T |

**Table A30. Shifted functions, D = 30, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.12e+00 | **3.58e+00** | 1.75e+01 | **8.46e+00** | 1.72e+01 | **8.96e+00** | 2.31e+00 | **2.64e+00** | <0.001 | L |
| Alpine01 | **0** | 5.59e-01 | **1.41e-05** | 2.09e+00 | **5.48e-01** | 2.71e+00 | **1.05e+00** | 1.89e+00 | <0.001 | W |
| ChungReynolds | **0** | 5.72e+03 | **0** | 3.09e+06 | **1.14e+01** | 8.22e+06 | **6.22e+01** | 1.17e+07 | <0.001 | W |
| Csendes | **3.18e-08** | 1.13e-08 | **6.27e-07** | 5.02e-04 | **6.78e-05** | 3.76e-03 | **2.56e-04** | 1.39e-02 | <0.001 | W |
| DixonPrice | **0** | 3.62e+01 | **6.67e-01** | 1.73e+03 | **5.78e+02** | 8.47e+03 | **3.13e+03** | 1.63e+04 | <0.001 | W |
| Griewank | **0** | 8.37e-01 | **1.25e-01** | 1.31e+00 | **2.28e-01** | 1.37e+00 | **2.90e-01** | 3.96e-01 | <0.001 | W |
| Rastrigin | 7.36e+01 | **5.60e+01** | 1.64e+02 | **8.85e+01** | 1.62e+02 | **9.25e+01** | 4.11e+01 | **2.41e+01** | <0.001 | L |
| Rosenbrock | **7.05e-01** | 2.63e+03 | **6.87e+01** | 9.47e+04 | **9.27e+01** | 5.10e+05 | **2.36e+02** | 8.64e+05 | <0.001 | W |
| Salomon | 4.60e+00 | **1.80e+00** | 1.15e+01 | **3.90e+00** | 1.17e+01 | **4.19e+00** | 3.68e+00 | **1.58e+00** | <0.001 | L |
| Sphere | **0** | 1.58e+02 | **0** | 1.03e+03 | **1.47e+01** | 1.95e+03 | **8.08e+01** | 1.86e+03 | <0.001 | W |
| Zacharov | **2.16e-01** | 1.39e+01 | **1.51e+01** | 6.75e+01 | **2.45e+01** | 6.70e+01 | **2.89e+01** | 3.40e+01 | <0.001 | W |

**Table A31. Shifted functions, D = 50, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.28e+01 | **1.06e+01** | 1.56e+01 | **1.38e+01** | 1.54e+01 | **1.37e+01** | 1.48e+00 | **1.71e+00** | <0.001 | L |
| Alpine01 | 1.78e+01 | 1.92e+01 | 2.79e+01 | 2.97e+01 | 2.82e+01 | 3.03e+01 | 6.96e+00 | 6.70e+00 | 0.213 | T |
| ChungReynolds | 1.08e+07 | 2.46e+06 | 3.80e+07 | 2.58e+07 | 4.01e+07 | 3.07e+07 | 1.70e+07 | 2.07e+07 | 0.062 | T |
| Csendes | 3.29e-03 | **1.67e-03** | 1.80e-02 | **9.19e-03** | 1.91e-02 | **1.00e-02** | 1.06e-02 | **6.16e-03** | <0.001 | L |
| DixonPrice | 1.92e+04 | **5.59e+03** | 3.49e+04 | **2.27e+04** | 4.16e+04 | **2.57e+04** | 1.91e+04 | **1.63e+04** | 0.007 | L |
| Griewank | 1.75e+00 | **1.55e+00** | 2.43e+00 | **2.29e+00** | 2.43e+00 | **2.24e+00** | 3.69e-01 | **3.67e-01** | 0.033 | L |
| Rastrigin | **2.07e+02** | 2.36e+02 | **2.93e+02** | 3.29e+02 | **2.97e+02** | 3.40e+02 | **5.13e+01** | 5.71e+01 | 0.034 | W |
| Rosenbrock | 1.45e+06 | **6.37e+05** | 4.14e+06 | **2.50e+06** | 4.17e+06 | **2.43e+06** | 1.88e+06 | **1.12e+06** | <0.001 | L |
| Salomon | 7.55e+00 | **5.14e+00** | 9.54e+00 | **8.50e+00** | 9.79e+00 | **8.26e+00** | 1.21e+00 | **1.48e+00** | <0.001 | L |
| Sphere | 3.42e+03 | **1.87e+03** | 6.47e+03 | **4.05e+03** | 6.22e+03 | **4.49e+03** | 1.37e+03 | **1.36e+03** | <0.001 | L |
| Zacharov | 1.62e+02 | **9.75e+01** | 2.14e+02 | **1.50e+02** | 2.18e+02 | **1.55e+02** | 3.65e+01 | **3.36e+01** | <0.001 | L |

**Table A32. Shifted functions, D = 50, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 6.04e+00 | 4.66e+00 | 8.76e+00 | 8.82e+00 | 8.93e+00 | 8.75e+00 | 1.57e+00 | 1.71e+00 | 1.000 | T |
| Alpine01 | **2.22e+00** | 2.71e+00 | **6.70e+00** | 9.12e+00 | **7.05e+00** | 9.23e+00 | **2.38e+00** | 3.27e+00 | 0.047 | W |
| ChungReynolds | **4.26e+04** | 5.38e+04 | **3.19e+05** | 8.88e+05 | **3.50e+05** | 1.98e+06 | **1.96e+05** | 3.37e+06 | 0.001 | W |
| Csendes | 1.03e-05 | 9.55e-06 | 2.23e-04 | 1.64e-04 | 2.71e-04 | 3.48e-04 | 2.55e-04 | 3.98e-04 | 1.000 | T |
| DixonPrice | **3.91e+02** | 1.11e+03 | **1.17e+03** | 4.13e+03 | **1.44e+03** | 4.58e+03 | **9.24e+02** | 3.42e+03 | <0.001 | W |
| Griewank | **1.07e+00** | 1.08e+00 | **1.13e+00** | 1.29e+00 | **1.14e+00** | 1.32e+00 | **4.46e-02** | 2.35e-01 | <0.001 | W |
| Rastrigin | 1.08e+02 | 1.03e+02 | 1.68e+02 | 1.67e+02 | 1.63e+02 | 2.07e+02 | 2.26e+01 | 9.65e+01 | 0.493 | T |
| Rosenbrock | **8.99e+03** | 2.59e+04 | **9.08e+04** | 3.60e+05 | **1.21e+05** | 4.19e+05 | **8.96e+04** | 2.69e+05 | <0.001 | W |
| Salomon | 2.80e+00 | 1.81e+00 | 4.35e+00 | 4.70e+00 | 4.27e+00 | 4.61e+00 | 7.76e-01 | 1.22e+00 | 0.419 | T |
| Sphere | **2.15e+02** | 2.74e+02 | **5.79e+02** | 1.17e+03 | **6.35e+02** | 1.25e+03 | **2.70e+02** | 6.63e+02 | <0.001 | W |
| Zacharov | 8.16e+01 | **4.66e+01** | 1.67e+02 | **8.27e+01** | 1.78e+02 | **8.54e+01** | 5.80e+01 | **2.18e+01** | <0.001 | L |

**Table A33. Shifted functions, D = 50, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.34e+00 | 3.77e+00 | 5.34e+00 | 6.64e+00 | 6.06e+00 | 6.62e+00 | 1.96e+00 | 1.39e+00 | 0.176 | T |
| Alpine01 | **6.76e-01** | 1.90e+00 | **1.77e+00** | 5.16e+00 | **2.25e+00** | 5.10e+00 | **1.61e+00** | 2.32e+00 | <0.001 | W |
| ChungReynolds | **1.84e+02** | 3.94e+04 | **9.08e+02** | 5.92e+05 | **2.21e+04** | 1.65e+06 | **9.15e+04** | 3.81e+06 | <0.001 | W |
| Csendes | **3.22e-07** | 9.86e-06 | **3.82e-06** | 7.61e-05 | **6.93e-06** | 2.00e-04 | **9.81e-06** | 2.90e-04 | <0.001 | W |
| DixonPrice | **2.88e+01** | 1.61e+02 | **6.32e+01** | 2.03e+03 | **7.84e+01** | 2.88e+03 | **4.40e+01** | 3.42e+03 | <0.001 | W |
| Griewank | **2.65e-01** | 1.05e+00 | **6.95e-01** | 1.19e+00 | **6.86e-01** | 1.21e+00 | **2.20e-01** | 1.07e-01 | <0.001 | W |
| Rastrigin | 1.08e+02 | 9.82e+01 | 1.35e+02 | 1.45e+02 | 1.43e+02 | 1.71e+02 | 2.63e+01 | 8.25e+01 | 0.229 | T |
| Rosenbrock | **1.59e+03** | 1.15e+04 | **3.99e+03** | 2.75e+05 | **6.46e+03** | 3.23e+05 | **6.58e+03** | 2.28e+05 | <0.001 | W |
| Salomon | **1.20e+00** | 1.29e+00 | **2.37e+00** | 3.15e+00 | **2.34e+00** | 3.18e+00 | **5.94e-01** | 9.44e-01 | 0.003 | W |
| Sphere | **8.59e+00** | 2.95e+02 | **3.81e+01** | 8.47e+02 | **5.42e+01** | 9.50e+02 | **3.75e+01** | 4.49e+02 | <0.001 | W |
| Zacharov | 1.02e+02 | **4.29e+01** | 1.84e+02 | **6.14e+01** | 1.97e+02 | **6.56e+01** | 5.91e+01 | **2.02e+01** | <0.001 | L |

**Table A34. Shifted functions, D = 50, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.49e+00 | 3.39e+00 | 5.53e+00 | 6.12e+00 | 5.91e+00 | 6.01e+00 | 1.80e+00 | 1.50e+00 | 0.871 | T |
| Alpine01 | **4.32e-02** | 1.94e+00 | **3.83e-01** | 5.54e+00 | **9.01e-01** | 6.27e+00 | **9.65e-01** | 5.71e+00 | <0.001 | W |
| ChungReynolds | **5.31e-03** | 4.56e+03 | **4.15e-01** | 7.14e+05 | **7.92e+01** | 1.03e+06 | **4.10e+02** | 1.07e+06 | <0.001 | W |
| Csendes | **5.50e-08** | 5.89e-07 | **5.91e-07** | 7.43e-05 | **6.94e-07** | 9.44e-05 | **5.58e-07** | 7.07e-05 | <0.001 | W |
| DixonPrice | **6.12e+00** | 3.38e+01 | **1.77e+01** | 1.86e+03 | **1.88e+01** | 3.26e+03 | **8.69e+00** | 5.07e+03 | <0.001 | W |
| Griewank | **2.56e-03** | 9.50e-01 | **7.55e-02** | 1.16e+00 | **8.21e-02** | 1.16e+00 | **6.53e-02** | 9.45e-02 | <0.001 | W |
| Rastrigin | 9.56e+01 | **8.99e+01** | 1.48e+02 | **1.27e+02** | 1.52e+02 | **1.41e+02** | 3.04e+01 | **5.00e+01** | 0.050 | L |
| Rosenbrock | **1.59e+02** | 7.80e+03 | **6.23e+02** | 2.72e+05 | **1.14e+03** | 3.41e+05 | **1.28e+03** | 2.34e+05 | <0.001 | W |
| Salomon | **8.00e-01** | 2.00e+00 | **1.57e+00** | 3.43e+00 | **1.75e+00** | 3.81e+00 | **6.90e-01** | 1.09e+00 | <0.001 | W |
| Sphere | **5.55e-02** | 1.18e+02 | **6.76e-01** | 9.27e+02 | **1.54e+01** | 8.95e+02 | **5.71e+01** | 4.18e+02 | <0.001 | W |
| Zacharov | 5.02e+01 | **2.55e+01** | 1.35e+02 | **5.36e+01** | 1.47e+02 | **5.65e+01** | 6.24e+01 | **1.97e+01** | <0.001 | L |

**Table A35. Shifted functions, D = 50, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 3.11e+00 | 3.60e+00 | 6.12e+00 | 6.17e+00 | 6.50e+00 | 7.18e+00 | 2.24e+00 | 3.10e+00 | 0.700 | T |
| Alpine01 | **1.49e-03** | 2.37e+00 | **1.38e-01** | 6.11e+00 | **4.54e-01** | 6.04e+00 | **8.10e-01** | 2.53e+00 | <0.001 | W |
| ChungReynolds | **4.11e-08** | 2.28e+03 | **4.00e-06** | 4.74e+05 | **7.26e-04** | 3.25e+06 | **2.97e-03** | 7.89e+06 | <0.001 | W |
| Csendes | **3.64e-08** | 1.69e-07 | **5.76e-07** | 1.02e-04 | **6.28e-07** | 2.54e-04 | **4.62e-07** | 3.49e-04 | <0.001 | W |
| DixonPrice | **2.53e+00** | 9.08e+01 | **8.40e+00** | 2.59e+03 | **9.34e+00** | 3.58e+03 | **4.24e+00** | 3.26e+03 | <0.001 | W |
| Griewank | **1.41e-05** | 7.23e-01 | **5.39e-02** | 1.20e+00 | **8.23e-02** | 1.20e+00 | **9.90e-02** | 1.65e-01 | <0.001 | W |
| Rastrigin | 1.09e+02 | **9.23e+01** | 1.68e+02 | **1.34e+02** | 1.68e+02 | **1.44e+02** | 2.52e+01 | **6.50e+01** | 0.002 | L |
| Rosenbrock | **1.50e+02** | 6.30e+03 | **2.26e+02** | 3.64e+05 | **2.48e+02** | 3.82e+05 | **1.39e+02** | 2.89e+05 | <0.001 | W |
| Salomon | **1.00e+00** | 1.00e+00 | **2.35e+00** | 3.70e+00 | **2.39e+00** | 3.83e+00 | **9.81e-01** | 1.67e+00 | <0.001 | W |
| Sphere | **1.27e-04** | 1.83e+02 | **2.71e-03** | 1.19e+03 | **4.25e-02** | 1.13e+03 | **1.80e-01** | 4.96e+02 | <0.001 | W |
| Zacharov | 3.24e+01 | **2.20e+01** | 9.56e+01 | **6.25e+01** | 1.07e+02 | **7.14e+01** | 5.03e+01 | **3.72e+01** | <0.001 | L |

**Table A36. Shifted functions, D = 50, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 4.22e+00 | **3.93e+00** | 8.97e+00 | **6.73e+00** | 9.65e+00 | **6.93e+00** | 3.66e+00 | **1.89e+00** | <0.001 | L |
| Alpine01 | **1.77e-03** | 1.59e+00 | **7.46e-02** | 4.50e+00 | **6.02e-01** | 5.00e+00 | **1.16e+00** | 2.18e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.06e+04 | **6.66e-08** | 6.70e+05 | **7.62e+00** | 1.40e+06 | **4.08e+01** | 1.76e+06 | <0.001 | W |
| Csendes | **4.07e-08** | 6.42e-07 | **6.06e-07** | 8.64e-05 | **5.83e-07** | 3.27e-04 | **4.25e-07** | 9.26e-04 | <0.001 | W |
| DixonPrice | **1.14e+00** | 2.07e+02 | **7.51e+00** | 2.02e+03 | **7.56e+00** | 2.86e+03 | **4.15e+00** | 3.70e+03 | <0.001 | W |
| Griewank | **1.49e-07** | 8.92e-01 | **3.07e-02** | 1.21e+00 | **7.38e-02** | 1.25e+00 | **1.09e-01** | 1.47e-01 | <0.001 | W |
| Rastrigin | 1.26e+02 | **8.96e+01** | 1.83e+02 | **1.20e+02** | 1.84e+02 | **1.35e+02** | 3.29e+01 | **5.21e+01** | <0.001 | L |
| Rosenbrock | **8.57e+01** | 4.80e+03 | **2.02e+02** | 2.88e+05 | **2.39e+02** | 3.28e+05 | **1.60e+02** | 2.11e+05 | <0.001 | W |
| Salomon | **1.20e+00** | 1.40e+00 | **2.30e+00** | 4.05e+00 | **2.97e+00** | 3.99e+00 | **1.61e+00** | 1.19e+00 | 0.010 | W |
| Sphere | **6.25e-06** | 2.14e+02 | **2.22e-04** | 8.64e+02 | **1.53e-01** | 1.09e+03 | **7.42e-01** | 6.60e+02 | <0.001 | W |
| Zacharov | 5.87e+01 | **3.48e+01** | 1.10e+02 | **7.19e+01** | 1.13e+02 | **7.52e+01** | 3.81e+01 | **2.99e+01** | <0.001 | L |

**Table A37. Shifted functions, D = 50, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 4.80e+00 | **4.16e+00** | 1.31e+01 | **7.18e+00** | 1.27e+01 | **7.65e+00** | 4.02e+00 | **3.07e+00** | <0.001 | L |
| Alpine01 | **5.44e-05** | 1.55e+00 | **4.68e-03** | 6.11e+00 | **3.40e-01** | 5.90e+00 | **1.46e+00** | 2.23e+00 | <0.001 | W |
| ChungReynolds | **0** | 1.33e+04 | **0** | 1.32e+06 | **2.69e-08** | 2.88e+06 | **1.42e-07** | 4.18e+06 | <0.001 | W |
| Csendes | **5.87e-08** | 7.16e-06 | **8.05e-07** | 1.13e-04 | **8.42e-07** | 5.22e-04 | **5.28e-07** | 7.37e-04 | <0.001 | W |
| DixonPrice | **6.69e-01** | 1.75e+02 | **4.66e+00** | 3.26e+03 | **7.80e+00** | 8.33e+03 | **1.58e+01** | 1.88e+04 | <0.001 | W |
| Griewank | **0** | 1.01e+00 | **9.09e-02** | 1.26e+00 | **9.21e-02** | 1.32e+00 | **9.27e-02** | 2.35e-01 | <0.001 | W |
| Rastrigin | 1.44e+02 | **9.93e+01** | 1.91e+02 | **1.44e+02** | 1.99e+02 | **1.63e+02** | 3.68e+01 | **7.17e+01** | 0.002 | L |
| Rosenbrock | **4.06e+01** | 2.82e+03 | **1.38e+02** | 3.77e+05 | **1.48e+02** | 4.58e+05 | **1.16e+02** | 3.58e+05 | <0.001 | W |
| Salomon | 1.70e+00 | 1.70e+00 | 3.15e+00 | 4.40e+00 | 4.07e+00 | 4.43e+00 | 2.13e+00 | 1.39e+00 | 0.339 | T |
| Sphere | **0** | 2.40e+02 | **3.22e-07** | 1.15e+03 | **1.90e-05** | 1.28e+03 | **9.55e-05** | 8.36e+02 | <0.001 | W |
| Zacharov | 5.98e+01 | **2.72e+01** | 2.05e+02 | **7.80e+01** | 2.14e+02 | **7.61e+01** | 1.08e+02 | **3.05e+01** | <0.001 | L |

**Table A38. Shifted functions, D = 50, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 7.94e+00 | **5.03e+00** | 1.69e+01 | **8.63e+00** | 1.59e+01 | **8.74e+00** | 3.02e+00 | **2.70e+00** | <0.001 | L |
| Alpine01 | **9.30e-08** | 2.10e+00 | **1.46e-05** | 5.12e+00 | **5.66e-01** | 5.79e+00 | **1.18e+00** | 2.42e+00 | <0.001 | W |
| ChungReynolds | **0** | 4.33e+03 | **0** | 2.01e+06 | **1.87e-04** | 7.16e+06 | **1.03e-03** | 1.58e+07 | <0.001 | W |
| Csendes | **3.75e-08** | 4.04e-06 | **8.06e-07** | 2.44e-04 | **8.93e-07** | 1.96e-03 | **5.23e-07** | 4.69e-03 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.13e+02 | **3.56e+00** | 3.89e+03 | **4.51e+00** | 6.18e+03 | **3.36e+00** | 6.69e+03 | <0.001 | W |
| Griewank | **0** | 1.03e+00 | **1.16e-01** | 1.45e+00 | **1.46e-01** | 1.55e+00 | **1.45e-01** | 5.18e-01 | <0.001 | W |
| Rastrigin | 1.34e+02 | **1.10e+02** | 2.07e+02 | **1.54e+02** | 2.10e+02 | **1.60e+02** | 3.62e+01 | **2.84e+01** | <0.001 | L |
| Rosenbrock | **2.48e+01** | 1.90e+05 | **9.49e+01** | 7.33e+05 | **1.15e+02** | 1.19e+06 | **4.48e+01** | 1.42e+06 | <0.001 | W |
| Salomon | 2.20e+00 | 2.90e+00 | 6.05e+00 | 5.55e+00 | 5.88e+00 | 5.75e+00 | 1.76e+00 | 1.71e+00 | 0.808 | T |
| Sphere | **0** | 7.07e+02 | **0** | 1.72e+03 | **2.11e-06** | 2.21e+03 | **1.15e-05** | 1.31e+03 | <0.001 | W |
| Zacharov | 1.18e+02 | **4.40e+01** | 2.72e+02 | **9.55e+01** | 2.89e+02 | **1.01e+02** | 1.12e+02 | **3.34e+01** | <0.001 | L |

**Table A39. Shifted functions, D = 50, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.49e+01 | **5.08e+00** | 1.87e+01 | **1.06e+01** | 1.84e+01 | **1.05e+01** | 1.63e+00 | **2.40e+00** | <0.001 | L |
| Alpine01 | **0** | 3.00e+00 | **6.87e-06** | 7.53e+00 | **7.95e-01** | 7.32e+00 | **1.98e+00** | 2.78e+00 | <0.001 | W |
| ChungReynolds | **0** | 3.02e+05 | **0** | 9.93e+06 | **0** | 2.15e+07 | **0** | 2.55e+07 | <0.001 | W |
| Csendes | **1.05e-07** | 1.53e-05 | **1.01e-06** | 8.99e-04 | **1.27e-05** | 1.84e-03 | **6.40e-05** | 2.85e-03 | <0.001 | W |
| DixonPrice | **6.67e-01** | 1.32e+03 | **2.51e+00** | 1.21e+04 | **3.94e+00** | 2.19e+04 | **3.55e+00** | 2.43e+04 | <0.001 | W |
| Griewank | **0** | 1.08e+00 | **2.76e-01** | 1.57e+00 | **4.00e-01** | 1.71e+00 | **4.27e-01** | 4.37e-01 | <0.001 | W |
| Rastrigin | 1.77e+02 | **1.22e+02** | 2.34e+02 | **1.60e+02** | 2.33e+02 | **1.70e+02** | 4.41e+01 | **3.10e+01** | <0.001 | L |
| Rosenbrock | **5.60e+00** | 1.70e+05 | **1.37e+02** | 1.02e+06 | **1.28e+02** | 2.62e+06 | **7.22e+01** | 4.32e+06 | <0.001 | W |
| Salomon | 5.70e+00 | **4.90e+00** | 1.24e+01 | **7.90e+00** | 1.21e+01 | **7.93e+00** | 3.77e+00 | **1.54e+00** | <0.001 | L |
| Sphere | **0** | 6.07e+02 | **0** | 2.23e+03 | **4.76e-05** | 2.61e+03 | **2.59e-04** | 1.65e+03 | <0.001 | W |
| Zacharov | 8.63e+01 | **5.20e+01** | 2.98e+02 | **1.33e+02** | 3.24e+02 | **1.35e+02** | 1.31e+02 | **4.47e+01** | <0.001 | L |

**Table A40. Shifted functions, D = 50, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.68e+01 | **8.79e+00** | 1.95e+01 | **1.47e+01** | 1.94e+01 | **1.49e+01** | 7.56e-01 | **2.34e+00** | <0.001 | L |
| Alpine01 | **5.43e-05** | 3.01e+00 | **6.66e-01** | 9.26e+00 | **1.27e+00** | 9.95e+00 | **2.26e+00** | 3.80e+00 | <0.001 | W |
| ChungReynolds | **0** | 2.38e+06 | **3.06e-06** | 8.64e+07 | **1.07e+06** | 1.07e+08 | **3.68e+06** | 8.51e+07 | <0.001 | W |
| Csendes | **1.34e-07** | 3.16e-04 | **2.10e-06** | 9.85e-03 | **2.87e-02** | 1.87e-02 | **1.53e-01** | 2.40e-02 | <0.001 | W |
| DixonPrice | **2.16e+00** | 4.71e+03 | **9.92e+00** | 5.16e+04 | **1.24e+04** | 6.40e+04 | **6.11e+04** | 5.56e+04 | <0.001 | W |
| Griewank | **1.40e-08** | 1.39e+00 | **1.92e-01** | 2.37e+00 | **4.52e-01** | 2.63e+00 | **5.48e-01** | 9.53e-01 | <0.001 | W |
| Rastrigin | 1.65e+02 | **1.32e+02** | 2.78e+02 | **1.95e+02** | 2.89e+02 | **1.94e+02** | 6.01e+01 | **4.36e+01** | <0.001 | L |
| Rosenbrock | **7.22e+01** | 6.52e+05 | **3.01e+02** | 7.14e+06 | **8.85e+05** | 1.04e+07 | **3.53e+06** | 1.14e+07 | <0.001 | W |
| Salomon | 1.70e+01 | **8.20e+00** | 2.18e+01 | **1.18e+01** | 2.26e+01 | **1.19e+01** | 3.82e+00 | **2.06e+00** | <0.001 | L |
| Sphere | **1.60e-08** | 2.77e+03 | **1.34e-03** | 8.89e+03 | **3.79e+02** | 9.57e+03 | **1.85e+03** | 4.80e+03 | <0.001 | W |
| Zacharov | 9.62e+01 | **9.16e+01** | 2.40e+02 | **1.90e+02** | 2.61e+02 | **1.83e+02** | 1.11e+02 | **5.42e+01** | <0.001 | L |

**Table A41. Shifted functions, D = 80, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.74e+01 | **1.57e+01** | 1.89e+01 | **1.75e+01** | 1.90e+01 | **1.75e+01** | 9.73e-01 | **7.97e-01** | <0.001 | L |
| Alpine01 | **5.41e+01** | 5.06e+01 | **6.91e+01** | 7.71e+01 | **7.05e+01** | 7.60e+01 | **1.21e+01** | 1.60e+01 | 0.041 | W |
| ChungReynolds | 3.17e+08 | **1.49e+08** | 8.05e+08 | **4.27e+08** | 7.86e+08 | **4.67e+08** | 2.60e+08 | **2.04e+08** | <0.001 | L |
| Csendes | 1.22e-01 | 6.75e-02 | 2.47e-01 | 2.11e-01 | 2.59e-01 | 2.45e-01 | 1.03e-01 | 1.63e-01 | 0.328 | T |
| DixonPrice | 4.52e+05 | **2.20e+05** | 7.17e+05 | **5.81e+05** | 7.53e+05 | **6.32e+05** | 2.39e+05 | **2.94e+05** | 0.041 | L |
| Griewank | 6.11e+00 | **4.70e+00** | 7.79e+00 | **6.64e+00** | 7.91e+00 | **6.53e+00** | 9.68e-01 | **9.74e-01** | <0.001 | L |
| Rastrigin | **5.15e+02** | 5.03e+02 | **5.91e+02** | 6.69e+02 | **5.91e+02** | 6.60e+02 | **4.73e+01** | 7.93e+01 | 0.007 | W |
| Rosenbrock | 2.71e+07 | **1.37e+07** | 4.34e+07 | **3.27e+07** | 4.57e+07 | **3.47e+07** | 1.39e+07 | **1.19e+07** | 0.003 | L |
| Salomon | 1.73e+01 | **1.31e+01** | 1.92e+01 | **1.68e+01** | 1.95e+01 | **1.64e+01** | 1.30e+00 | **1.69e+00** | <0.001 | L |
| Sphere | 2.16e+04 | **1.71e+04** | 2.93e+04 | **2.20e+04** | 2.98e+04 | **2.38e+04** | 5.20e+03 | **4.51e+03** | <0.001 | L |
| Zacharov | 5.29e+02 | **4.47e+02** | 7.82e+02 | **6.27e+02** | 7.97e+02 | **6.36e+02** | 1.28e+02 | **1.12e+02** | <0.001 | L |

**Table A42. Shifted functions, D = 80, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.27e+01 | **9.30e+00** | 1.53e+01 | **1.27e+01** | 1.58e+01 | **1.29e+01** | 1.76e+00 | **1.71e+00** | <0.001 | L |
| Alpine01 | 1.93e+01 | 2.11e+01 | 2.88e+01 | 3.18e+01 | 2.92e+01 | 3.22e+01 | 6.12e+00 | 6.65e+00 | 0.853 | T |
| ChungReynolds | 2.87e+07 | **3.45e+06** | 5.88e+07 | **3.11e+07** | 6.77e+07 | **4.14e+07** | 3.40e+07 | **3.73e+07** | 0.006 | L |
| Csendes | 7.92e-03 | 2.39e-03 | 2.21e-02 | 1.77e-02 | 2.31e-02 | 2.34e-02 | 1.21e-02 | 1.83e-02 | 1.000 | T |
| DixonPrice | 4.71e+04 | 3.62e+04 | 8.72e+04 | 9.07e+04 | 1.00e+05 | 9.64e+04 | 4.26e+04 | 5.36e+04 | 1.000 | T |
| Griewank | 2.25e+00 | 1.93e+00 | 2.76e+00 | 2.66e+00 | 2.88e+00 | 2.59e+00 | 5.13e-01 | 5.15e-01 | 0.504 | T |
| Rastrigin | 2.95e+02 | 3.02e+02 | 3.66e+02 | 3.83e+02 | 3.74e+02 | 3.86e+02 | 4.21e+01 | 5.02e+01 | 1.000 | T |
| Rosenbrock | 3.07e+06 | **6.88e+05** | 5.64e+06 | **3.46e+06** | 5.87e+06 | **3.77e+06** | 2.30e+06 | **2.62e+06** | <0.001 | L |
| Salomon | 1.05e+01 | **6.70e+00** | 1.18e+01 | **8.70e+00** | 1.19e+01 | **8.91e+00** | 9.31e-01 | **1.41e+00** | <0.001 | L |
| Sphere | 4.01e+03 | 3.56e+03 | 7.85e+03 | 6.26e+03 | 7.99e+03 | 7.07e+03 | 2.37e+03 | 2.82e+03 | 0.853 | T |
| Zacharov | 5.44e+02 | **3.15e+02** | 7.64e+02 | **4.77e+02** | 7.73e+02 | **4.81e+02** | 1.38e+02 | **9.12e+01** | <0.001 | L |

**Table A43. Shifted functions, D = 80, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.07e+01 | **6.92e+00** | 1.51e+01 | **1.03e+01** | 1.48e+01 | **1.03e+01** | 2.59e+00 | **1.75e+00** | <0.001 | L |
| Alpine01 | 9.42e+00 | 8.88e+00 | 1.53e+01 | 1.68e+01 | 1.52e+01 | 1.80e+01 | 3.37e+00 | 6.40e+00 | 0.115 | T |
| ChungReynolds | **4.12e+05** | 2.30e+06 | **4.15e+06** | 1.17e+07 | **5.20e+06** | 1.65e+07 | **4.32e+06** | 1.22e+07 | <0.001 | W |
| Csendes | **3.00e-04** | 2.91e-04 | **1.18e-03** | 2.94e-03 | **1.78e-03** | 5.97e-03 | **1.36e-03** | 8.73e-03 | 0.006 | W |
| DixonPrice | **5.19e+03** | 1.03e+04 | **1.45e+04** | 4.44e+04 | **1.52e+04** | 5.80e+04 | **7.25e+03** | 5.58e+04 | <0.001 | W |
| Griewank | **1.26e+00** | 1.41e+00 | **1.68e+00** | 2.03e+00 | **1.65e+00** | 2.13e+00 | **2.80e-01** | 5.83e-01 | <0.001 | W |
| Rastrigin | 2.01e+02 | 2.29e+02 | 3.26e+02 | 3.02e+02 | 3.18e+02 | 3.02e+02 | 3.88e+01 | 4.32e+01 | 0.238 | T |
| Rosenbrock | **2.80e+05** | 2.78e+05 | **9.18e+05** | 1.66e+06 | **8.92e+05** | 2.41e+06 | **4.24e+05** | 2.05e+06 | <0.001 | W |
| Salomon | 6.20e+00 | 5.50e+00 | 7.70e+00 | 7.70e+00 | 7.95e+00 | 7.82e+00 | 1.07e+00 | 1.43e+00 | 0.871 | T |
| Sphere | **9.23e+02** | 2.11e+03 | **2.23e+03** | 4.14e+03 | **2.32e+03** | 4.45e+03 | **9.81e+02** | 1.73e+03 | <0.001 | W |
| Zacharov | 4.84e+02 | **2.24e+02** | 8.04e+02 | **4.12e+02** | 8.00e+02 | **4.18e+02** | 1.23e+02 | **1.02e+02** | <0.001 | L |

**Table A44. Shifted functions, D = 80, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 9.83e+00 | **6.88e+00** | 1.58e+01 | **9.38e+00** | 1.54e+01 | **9.38e+00** | 2.54e+00 | **1.54e+00** | <0.001 | L |
| Alpine01 | **3.22e+00** | 8.97e+00 | **9.27e+00** | 1.54e+01 | **8.88e+00** | 1.67e+01 | **2.69e+00** | 6.38e+00 | <0.001 | W |
| ChungReynolds | **3.63e+04** | 1.45e+06 | **7.24e+05** | 1.05e+07 | **1.67e+06** | 1.51e+07 | **3.14e+06** | 1.65e+07 | <0.001 | W |
| Csendes | **1.24e-05** | 2.26e-04 | **9.31e-05** | 1.58e-03 | **1.18e-04** | 2.91e-03 | **1.10e-04** | 5.31e-03 | <0.001 | W |
| DixonPrice | **3.73e+02** | 5.42e+03 | **1.48e+03** | 3.52e+04 | **2.29e+03** | 4.50e+04 | **2.56e+03** | 3.82e+04 | <0.001 | W |
| Griewank | **7.85e-01** | 1.39e+00 | **1.09e+00** | 1.82e+00 | **1.11e+00** | 1.93e+00 | **1.24e-01** | 3.84e-01 | <0.001 | W |
| Rastrigin | 2.23e+02 | **2.10e+02** | 3.20e+02 | **2.77e+02** | 3.13e+02 | **2.81e+02** | 4.15e+01 | **3.95e+01** | <0.001 | L |
| Rosenbrock | **1.36e+04** | 1.90e+05 | **5.71e+04** | 1.42e+06 | **1.20e+05** | 1.73e+06 | **1.53e+05** | 1.52e+06 | <0.001 | W |
| Salomon | 5.10e+00 | 5.40e+00 | 6.65e+00 | 7.55e+00 | 6.94e+00 | 7.46e+00 | 1.48e+00 | 1.38e+00 | 0.271 | T |
| Sphere | **9.91e+01** | 1.72e+03 | **2.99e+02** | 3.81e+03 | **6.24e+02** | 4.29e+03 | **6.32e+02** | 1.93e+03 | <0.001 | W |
| Zacharov | 3.61e+02 | **2.55e+02** | 6.86e+02 | **3.59e+02** | 6.91e+02 | **3.55e+02** | 1.68e+02 | **6.36e+01** | <0.001 | L |

**Table A45. Shifted functions, D = 80, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.31e+01 | **7.02e+00** | 1.63e+01 | **1.06e+01** | 1.65e+01 | **1.06e+01** | 1.91e+00 | **1.84e+00** | <0.001 | L |
| Alpine01 | **1.44e+00** | 9.08e+00 | **4.48e+00** | 1.74e+01 | **4.58e+00** | 1.86e+01 | **1.85e+00** | 5.83e+00 | <0.001 | W |
| ChungReynolds | **1.06e+02** | 2.33e+06 | **1.07e+04** | 1.01e+07 | **4.04e+05** | 1.35e+07 | **1.60e+06** | 1.29e+07 | <0.001 | W |
| Csendes | **4.73e-07** | 4.79e-04 | **2.27e-06** | 4.32e-03 | **4.81e-06** | 7.67e-03 | **9.87e-06** | 1.07e-02 | <0.001 | W |
| DixonPrice | **8.60e+01** | 9.43e+03 | **2.24e+02** | 3.86e+04 | **6.58e+02** | 5.22e+04 | **1.52e+03** | 3.61e+04 | <0.001 | W |
| Griewank | **1.67e-01** | 1.35e+00 | **5.76e-01** | 1.92e+00 | **6.11e-01** | 2.06e+00 | **2.89e-01** | 4.81e-01 | <0.001 | W |
| Rastrigin | 2.32e+02 | **2.21e+02** | 3.29e+02 | **2.79e+02** | 3.24e+02 | **2.90e+02** | 4.69e+01 | **9.19e+01** | 0.004 | L |
| Rosenbrock | **1.39e+03** | 3.69e+05 | **8.85e+03** | 1.70e+06 | **5.26e+04** | 2.47e+06 | **1.43e+05** | 2.09e+06 | <0.001 | W |
| Salomon | 3.00e+00 | 4.70e+00 | 7.85e+00 | 7.05e+00 | 7.62e+00 | 7.49e+00 | 1.99e+00 | 1.77e+00 | 0.529 | T |
| Sphere | **2.06e+01** | 1.55e+03 | **1.42e+02** | 4.39e+03 | **2.62e+02** | 4.70e+03 | **3.59e+02** | 2.10e+03 | <0.001 | W |
| Zacharov | 3.94e+02 | **2.07e+02** | 6.27e+02 | **3.18e+02** | 6.45e+02 | **3.12e+02** | 1.50e+02 | **6.01e+01** | <0.001 | L |

**Table A46. Shifted functions, D = 80, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.07e+01 | **7.14e+00** | 1.72e+01 | **1.07e+01** | 1.66e+01 | **1.08e+01** | 2.18e+00 | **1.97e+00** | <0.001 | L |
| Alpine01 | **2.64e-01** | 4.58e+00 | **3.41e+00** | 1.54e+01 | **4.43e+00** | 1.63e+01 | **2.89e+00** | 6.92e+00 | <0.001 | W |
| ChungReynolds | **3.77e+00** | 1.26e+06 | **8.20e+02** | 1.23e+07 | **1.26e+05** | 1.72e+07 | **5.39e+05** | 1.62e+07 | <0.001 | W |
| Csendes | **3.62e-07** | 3.43e-04 | **1.38e-06** | 3.24e-03 | **1.92e-06** | 5.26e-03 | **1.44e-06** | 5.20e-03 | <0.001 | W |
| DixonPrice | **5.30e+01** | 4.58e+03 | **1.21e+02** | 2.89e+04 | **3.37e+02** | 3.76e+04 | **6.16e+02** | 3.35e+04 | <0.001 | W |
| Griewank | **5.91e-02** | 1.41e+00 | **4.43e-01** | 2.23e+00 | **5.18e-01** | 2.35e+00 | **3.93e-01** | 6.41e-01 | <0.001 | W |
| Rastrigin | 2.16e+02 | 2.17e+02 | 3.25e+02 | 2.84e+02 | 3.28e+02 | 3.34e+02 | 4.59e+01 | 1.32e+02 | 0.271 | T |
| Rosenbrock | **6.38e+02** | 1.38e+05 | **3.51e+03** | 1.36e+06 | **1.05e+04** | 2.01e+06 | **1.78e+04** | 1.94e+06 | <0.001 | W |
| Salomon | **4.70e+00** | 5.10e+00 | **6.65e+00** | 8.20e+00 | **7.06e+00** | 8.31e+00 | **1.87e+00** | 1.67e+00 | 0.012 | W |
| Sphere | **3.79e+00** | 2.07e+03 | **7.19e+01** | 4.70e+03 | **1.65e+02** | 5.23e+03 | **2.08e+02** | 2.11e+03 | <0.001 | W |
| Zacharov | 4.42e+02 | **1.65e+02** | 6.35e+02 | **3.53e+02** | 6.62e+02 | **3.32e+02** | 1.43e+02 | **8.86e+01** | <0.001 | L |

**Table A47. Shifted functions, D = 80, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.36e+01 | **7.35e+00** | 1.82e+01 | **1.06e+01** | 1.79e+01 | **1.08e+01** | 1.37e+00 | **1.95e+00** | <0.001 | L |
| Alpine01 | **6.36e-02** | 8.54e+00 | **2.12e+00** | 1.78e+01 | **2.72e+00** | 1.77e+01 | **2.58e+00** | 5.11e+00 | <0.001 | W |
| ChungReynolds | **1.31e-04** | 2.26e+06 | **3.92e+00** | 1.09e+07 | **5.79e+05** | 2.08e+07 | **2.12e+06** | 2.11e+07 | <0.001 | W |
| Csendes | **5.13e-07** | 3.00e-04 | **1.58e-06** | 2.22e-03 | **2.53e-06** | 6.57e-03 | **5.28e-06** | 1.19e-02 | <0.001 | W |
| DixonPrice | **2.87e+01** | 6.99e+03 | **5.84e+01** | 5.39e+04 | **4.46e+02** | 9.35e+04 | **1.20e+03** | 9.98e+04 | <0.001 | W |
| Griewank | **5.19e-03** | 1.33e+00 | **2.36e-01** | 2.24e+00 | **2.87e-01** | 2.36e+00 | **2.52e-01** | 5.01e-01 | <0.001 | W |
| Rastrigin | 2.76e+02 | **1.82e+02** | 3.45e+02 | **2.96e+02** | 3.49e+02 | **3.03e+02** | 4.48e+01 | **6.47e+01** | <0.001 | L |
| Rosenbrock | **4.00e+02** | 2.15e+05 | **8.09e+02** | 2.09e+06 | **1.82e+03** | 3.40e+06 | **3.05e+03** | 3.45e+06 | <0.001 | W |
| Salomon | 5.40e+00 | 6.50e+00 | 9.80e+00 | 8.90e+00 | 1.02e+01 | 9.27e+00 | 2.91e+00 | 1.64e+00 | 0.229 | T |
| Sphere | **5.24e-02** | 2.40e+03 | **1.32e+00** | 5.58e+03 | **8.26e+01** | 5.84e+03 | **2.61e+02** | 2.13e+03 | <0.001 | W |
| Zacharov | 4.61e+02 | **2.19e+02** | 8.54e+02 | **3.49e+02** | 8.58e+02 | **3.63e+02** | 1.80e+02 | **8.43e+01** | <0.001 | L |

**Table A48. Shifted functions, D = 80, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.57e+01 | **9.62e+00** | 1.90e+01 | **1.25e+01** | 1.87e+01 | **1.25e+01** | 9.83e-01 | **1.79e+00** | <0.001 | L |
| Alpine01 | **1.20e-02** | 1.13e+01 | **1.78e+00** | 1.70e+01 | **1.84e+00** | 1.91e+01 | **1.70e+00** | 5.73e+00 | <0.001 | W |
| ChungReynolds | **1.35e-05** | 2.82e+06 | **2.18e+00** | 4.87e+07 | **7.75e+04** | 5.36e+07 | **3.69e+05** | 3.74e+07 | <0.001 | W |
| Csendes | **2.89e-07** | 4.47e-04 | **1.44e-06** | 9.08e-03 | **1.52e-06** | 2.42e-02 | **7.84e-07** | 3.47e-02 | <0.001 | W |
| DixonPrice | **1.72e+01** | 2.74e+04 | **4.53e+01** | 8.39e+04 | **1.29e+03** | 1.13e+05 | **4.35e+03** | 8.74e+04 | <0.001 | W |
| Griewank | **2.54e-02** | 1.80e+00 | **2.95e-01** | 3.10e+00 | **4.27e-01** | 3.03e+00 | **3.93e-01** | 8.87e-01 | <0.001 | W |
| Rastrigin | 2.93e+02 | **2.22e+02** | 4.02e+02 | **2.92e+02** | 4.00e+02 | **2.98e+02** | 6.11e+01 | **4.29e+01** | <0.001 | L |
| Rosenbrock | **2.66e+02** | 4.48e+05 | **6.21e+02** | 4.19e+06 | **2.57e+03** | 6.92e+06 | **5.50e+03** | 6.28e+06 | <0.001 | W |
| Salomon | 9.20e+00 | **6.10e+00** | 1.34e+01 | **1.01e+01** | 1.46e+01 | **1.06e+01** | 3.76e+00 | **2.34e+00** | <0.001 | L |
| Sphere | **1.72e-03** | 3.73e+03 | **2.12e-01** | 7.96e+03 | **6.34e+01** | 8.64e+03 | **3.07e+02** | 3.36e+03 | <0.001 | W |
| Zacharov | 6.01e+02 | **2.41e+02** | 1.08e+03 | **3.47e+02** | 1.09e+03 | **3.62e+02** | 2.82e+02 | **7.18e+01** | <0.001 | L |

**Table A49. Shifted functions, D = 80, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.78e+01 | **9.55e+00** | 1.92e+01 | **1.40e+01** | 1.91e+01 | **1.40e+01** | 4.94e-01 | **1.71e+00** | <0.001 | L |
| Alpine01 | **3.11e-03** | 7.84e+00 | **1.71e+00** | 2.02e+01 | **1.89e+00** | 2.08e+01 | **1.91e+00** | 5.93e+00 | <0.001 | W |
| ChungReynolds | **1.07e-05** | 2.07e+07 | **2.18e-01** | 8.39e+07 | **4.46e+05** | 1.22e+08 | **2.23e+06** | 9.52e+07 | <0.001 | W |
| Csendes | **5.37e-07** | 4.47e-04 | **1.99e-06** | 2.25e-02 | **2.87e-05** | 3.07e-02 | **1.19e-04** | 2.50e-02 | <0.001 | W |
| DixonPrice | **1.04e+01** | 3.73e+04 | **5.54e+01** | 1.86e+05 | **2.52e+02** | 2.64e+05 | **6.63e+02** | 2.12e+05 | <0.001 | W |
| Griewank | **6.59e-05** | 2.32e+00 | **2.99e-01** | 4.10e+00 | **4.27e-01** | 4.16e+00 | **3.90e-01** | 1.05e+00 | <0.001 | W |
| Rastrigin | 2.65e+02 | **2.42e+02** | 4.10e+02 | **3.11e+02** | 4.11e+02 | **3.26e+02** | 4.51e+01 | **7.76e+01** | <0.001 | L |
| Rosenbrock | **3.37e+02** | 1.51e+06 | **9.07e+02** | 1.14e+07 | **1.79e+04** | 1.53e+07 | **6.11e+04** | 1.10e+07 | <0.001 | W |
| Salomon | 9.10e+00 | **9.90e+00** | 2.28e+01 | **1.23e+01** | 2.21e+01 | **1.29e+01** | 4.47e+00 | **1.67e+00** | <0.001 | L |
| Sphere | **6.57e-03** | 6.69e+03 | **4.85e-01** | 1.24e+04 | **7.93e+01** | 1.26e+04 | **2.87e+02** | 3.95e+03 | <0.001 | W |
| Zacharov | 8.06e+02 | **2.44e+02** | 1.20e+03 | **4.14e+02** | 1.22e+03 | **4.44e+02** | 2.41e+02 | **1.01e+02** | <0.001 | L |

**Table A50. Shifted functions, D = 80, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.83e+01 | **1.40e+01** | 1.95e+01 | **1.66e+01** | 1.96e+01 | **1.66e+01** | 5.01e-01 | **1.00e+00** | <0.001 | L |
| Alpine01 | **2.23e-01** | 1.56e+01 | **4.91e+00** | 3.11e+01 | **5.57e+00** | 2.98e+01 | **3.97e+00** | 7.21e+00 | <0.001 | W |
| ChungReynolds | **4.41e+00** | 8.74e+07 | **5.49e+05** | 5.04e+08 | **2.05e+07** | 5.92e+08 | **8.53e+07** | 4.49e+08 | <0.001 | W |
| Csendes | **2.43e-06** | 1.53e-02 | **5.03e-03** | 1.72e-01 | **6.36e-02** | 1.94e-01 | **1.51e-01** | 1.35e-01 | 0.001 | W |
| DixonPrice | **1.17e+02** | 1.54e+05 | **6.84e+03** | 6.07e+05 | **7.05e+04** | 6.76e+05 | **1.62e+05** | 3.27e+05 | <0.001 | W |
| Griewank | **3.94e-01** | 4.65e+00 | **1.40e+00** | 6.26e+00 | **1.65e+00** | 6.56e+00 | **9.83e-01** | 1.30e+00 | <0.001 | W |
| Rastrigin | 2.76e+02 | **2.77e+02** | 5.09e+02 | **3.59e+02** | 5.21e+02 | **3.62e+02** | 7.96e+01 | **3.87e+01** | <0.001 | L |
| Rosenbrock | **3.42e+03** | 3.40e+06 | **3.39e+05** | 3.26e+07 | **2.02e+07** | 3.70e+07 | **6.48e+07** | 1.95e+07 | 0.001 | W |
| Salomon | 2.57e+01 | **1.22e+01** | 3.59e+01 | **1.73e+01** | 3.49e+01 | **1.72e+01** | 4.13e+00 | **2.57e+00** | <0.001 | L |
| Sphere | **1.08e+00** | 8.87e+03 | **4.65e+02** | 2.24e+04 | **2.43e+03** | 2.27e+04 | **3.46e+03** | 8.16e+03 | <0.001 | W |
| Zacharov | 4.42e+02 | **3.46e+02** | 8.93e+02 | **5.71e+02** | 9.34e+02 | **5.78e+02** | 2.24e+02 | **1.07e+02** | <0.001 | L |

**Table A51. Shifted functions, D = 120, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.90e+01 | **1.80e+01** | 2.03e+01 | **1.90e+01** | 2.01e+01 | **1.90e+01** | 5.02e-01 | **6.22e-01** | <0.001 | L |
| Alpine01 | **9.66e+01** | 1.14e+02 | **1.25e+02** | 1.38e+02 | **1.26e+02** | 1.43e+02 | **1.51e+01** | 1.85e+01 | <0.001 | W |
| ChungReynolds | 4.53e+09 | **2.61e+09** | 6.60e+09 | **4.35e+09** | 6.70e+09 | **4.35e+09** | 1.37e+09 | **9.28e+08** | <0.001 | L |
| Csendes | 5.81e-01 | **6.05e-01** | 1.06e+00 | **8.35e-01** | 1.17e+00 | **9.72e-01** | 4.21e-01 | **3.65e-01** | 0.008 | L |
| DixonPrice | 2.26e+06 | **1.24e+06** | 3.25e+06 | **2.33e+06** | 3.31e+06 | **2.34e+06** | 7.45e+05 | **6.32e+05** | <0.001 | L |
| Griewank | 1.75e+01 | **1.28e+01** | 2.01e+01 | **1.67e+01** | 2.04e+01 | **1.68e+01** | 2.36e+00 | **2.67e+00** | <0.001 | L |
| Rastrigin | 1.06e+03 | 9.84e+02 | 1.19e+03 | 1.21e+03 | 1.20e+03 | 1.20e+03 | 8.72e+01 | 9.23e+01 | 0.777 | T |
| Rosenbrock | 1.09e+08 | **7.48e+07** | 1.68e+08 | **1.34e+08** | 1.68e+08 | **1.39e+08** | 2.90e+07 | **3.56e+07** | <0.001 | L |
| Salomon | 2.78e+01 | **2.44e+01** | 3.11e+01 | **2.75e+01** | 3.09e+01 | **2.71e+01** | 1.65e+00 | **1.50e+00** | <0.001 | L |
| Sphere | 7.35e+04 | **5.58e+04** | 8.45e+04 | **7.03e+04** | 8.60e+04 | **7.07e+04** | 7.17e+03 | **9.89e+03** | <0.001 | L |
| Zacharov | 1.36e+03 | **1.18e+03** | 1.63e+03 | **1.49e+03** | 1.66e+03 | **1.50e+03** | 1.76e+02 | **1.79e+02** | <0.001 | L |

**Table A52. Shifted functions, D = 120, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.73e+01 | **1.41e+01** | 1.94e+01 | **1.59e+01** | 1.93e+01 | **1.59e+01** | 8.43e-01 | **1.01e+00** | <0.001 | L |
| Alpine01 | 5.37e+01 | 4.14e+01 | 7.06e+01 | 7.14e+01 | 7.07e+01 | 7.16e+01 | 7.67e+00 | 1.19e+01 | 0.720 | T |
| ChungReynolds | 4.99e+08 | **1.83e+08** | 1.08e+09 | **5.57e+08** | 1.17e+09 | **5.86e+08** | 4.80e+08 | **2.44e+08** | <0.001 | L |
| Csendes | 1.26e-01 | **7.43e-02** | 2.29e-01 | **1.79e-01** | 2.53e-01 | **2.02e-01** | 1.04e-01 | **1.28e-01** | 0.019 | L |
| DixonPrice | 3.36e+05 | **3.35e+05** | 9.12e+05 | **6.06e+05** | 9.16e+05 | **6.29e+05** | 2.48e+05 | **2.22e+05** | <0.001 | L |
| Griewank | 6.70e+00 | **5.07e+00** | 9.22e+00 | **6.87e+00** | 9.14e+00 | **7.04e+00** | 9.65e-01 | **1.19e+00** | <0.001 | L |
| Rastrigin | 7.00e+02 | 6.20e+02 | 8.07e+02 | 7.67e+02 | 8.06e+02 | 8.09e+02 | 5.09e+01 | 1.34e+02 | 0.720 | T |
| Rosenbrock | 2.51e+07 | **7.25e+06** | 4.65e+07 | **2.84e+07** | 4.67e+07 | **3.40e+07** | 1.13e+07 | **1.99e+07** | 0.007 | L |
| Salomon | 1.90e+01 | **1.35e+01** | 2.20e+01 | **1.70e+01** | 2.21e+01 | **1.71e+01** | 1.73e+00 | **1.91e+00** | <0.001 | L |
| Sphere | 2.45e+04 | **1.14e+04** | 3.22e+04 | **2.51e+04** | 3.47e+04 | **2.50e+04** | 6.37e+03 | **5.44e+03** | <0.001 | L |
| Zacharov | 1.29e+03 | **8.82e+02** | 1.53e+03 | **1.21e+03** | 1.54e+03 | **1.22e+03** | 1.69e+02 | **1.87e+02** | <0.001 | L |

**Table A53. Shifted functions, D = 120, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.56e+01 | **1.08e+01** | 1.90e+01 | **1.36e+01** | 1.86e+01 | **1.35e+01** | 1.12e+00 | **1.42e+00** | <0.001 | L |
| Alpine01 | 3.75e+01 | 3.54e+01 | 4.86e+01 | 4.69e+01 | 4.87e+01 | 5.02e+01 | 5.88e+00 | 1.09e+01 | 1.000 | T |
| ChungReynolds | 9.18e+07 | 5.67e+07 | 2.72e+08 | 2.04e+08 | 2.78e+08 | 2.50e+08 | 1.26e+08 | 1.69e+08 | 1.000 | T |
| Csendes | 1.77e-02 | 1.52e-02 | 5.52e-02 | 4.81e-02 | 5.97e-02 | 5.79e-02 | 2.85e-02 | 4.84e-02 | 1.000 | T |
| DixonPrice | 1.34e+05 | 8.55e+04 | 2.72e+05 | 2.41e+05 | 2.84e+05 | 2.65e+05 | 9.46e+04 | 1.37e+05 | 1.000 | T |
| Griewank | 3.25e+00 | 3.14e+00 | 4.94e+00 | 4.61e+00 | 4.85e+00 | 4.48e+00 | 9.58e-01 | 7.40e-01 | 1.000 | T |
| Rastrigin | 6.14e+02 | **5.06e+02** | 7.06e+02 | **6.24e+02** | 7.07e+02 | **6.47e+02** | 5.26e+01 | **1.42e+02** | <0.001 | L |
| Rosenbrock | 4.55e+06 | **2.74e+06** | 1.36e+07 | **1.01e+07** | 1.61e+07 | **1.12e+07** | 7.71e+06 | **5.88e+06** | 0.026 | L |
| Salomon | 1.47e+01 | **1.03e+01** | 1.78e+01 | **1.39e+01** | 1.77e+01 | **1.37e+01** | 1.84e+00 | **1.88e+00** | <0.001 | L |
| Sphere | 9.86e+03 | 3.87e+03 | 1.63e+04 | 1.32e+04 | 1.64e+04 | 1.31e+04 | 3.83e+03 | 4.33e+03 | 0.064 | T |
| Zacharov | 1.21e+03 | **8.98e+02** | 1.59e+03 | **1.14e+03** | 1.64e+03 | **1.14e+03** | 2.01e+02 | **1.42e+02** | <0.001 | L |

**Table A54. Shifted functions, D = 120, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.73e+01 | **1.12e+01** | 1.90e+01 | **1.30e+01** | 1.89e+01 | **1.30e+01** | 6.08e-01 | **1.02e+00** | <0.001 | L |
| Alpine01 | **2.14e+01** | 3.33e+01 | **3.15e+01** | 4.24e+01 | **3.24e+01** | 4.29e+01 | **6.42e+00** | 7.48e+00 | <0.001 | W |
| ChungReynolds | **1.11e+07** | 4.66e+07 | **6.83e+07** | 1.51e+08 | **6.97e+07** | 1.74e+08 | **4.76e+07** | 9.04e+07 | <0.001 | W |
| Csendes | **3.39e-03** | 4.31e-03 | **8.50e-03** | 2.96e-02 | **1.38e-02** | 3.39e-02 | **1.36e-02** | 2.23e-02 | <0.001 | W |
| DixonPrice | **2.72e+04** | 4.88e+04 | **7.32e+04** | 1.80e+05 | **7.35e+04** | 2.00e+05 | **4.04e+04** | 1.09e+05 | <0.001 | W |
| Griewank | **1.84e+00** | 2.78e+00 | **3.05e+00** | 3.97e+00 | **3.12e+00** | 3.97e+00 | **7.70e-01** | 7.77e-01 | 0.002 | W |
| Rastrigin | 5.34e+02 | **5.17e+02** | 6.77e+02 | **5.99e+02** | 6.71e+02 | **6.06e+02** | 5.91e+01 | **6.75e+01** | <0.001 | L |
| Rosenbrock | **1.65e+06** | 6.39e+05 | **3.93e+06** | 5.19e+06 | **4.46e+06** | 6.87e+06 | **2.51e+06** | 4.77e+06 | 0.036 | W |
| Salomon | 1.21e+01 | **8.20e+00** | 1.53e+01 | **1.30e+01** | 1.58e+01 | **1.30e+01** | 2.07e+00 | **1.88e+00** | <0.001 | L |
| Sphere | **3.51e+03** | 5.39e+03 | **8.65e+03** | 1.08e+04 | **8.87e+03** | 1.14e+04 | **3.43e+03** | 4.18e+03 | 0.010 | W |
| Zacharov | 1.28e+03 | **6.59e+02** | 1.60e+03 | **1.02e+03** | 1.64e+03 | **1.01e+03** | 1.93e+02 | **1.52e+02** | <0.001 | L |

**Table A55. Shifted functions, D = 120, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.74e+01 | **1.07e+01** | 1.89e+01 | **1.27e+01** | 1.89e+01 | **1.29e+01** | 5.60e-01 | **1.17e+00** | <0.001 | L |
| Alpine01 | **1.03e+01** | 2.90e+01 | **2.42e+01** | 4.50e+01 | **2.40e+01** | 4.67e+01 | **7.59e+00** | 1.24e+01 | <0.001 | W |
| ChungReynolds | **9.04e+05** | 4.20e+07 | **1.44e+07** | 1.46e+08 | **3.56e+07** | 1.60e+08 | **8.56e+07** | 6.92e+07 | <0.001 | W |
| Csendes | **1.21e-04** | 6.05e-03 | **2.09e-03** | 2.71e-02 | **4.38e-03** | 3.14e-02 | **5.74e-03** | 2.55e-02 | <0.001 | W |
| DixonPrice | **1.56e+03** | 9.89e+04 | **2.24e+04** | 1.83e+05 | **3.12e+04** | 2.00e+05 | **2.60e+04** | 7.61e+04 | <0.001 | W |
| Griewank | **1.20e+00** | 1.90e+00 | **2.03e+00** | 4.16e+00 | **2.18e+00** | 4.37e+00 | **5.28e-01** | 1.24e+00 | <0.001 | W |
| Rastrigin | 5.06e+02 | **4.80e+02** | 6.51e+02 | **5.78e+02** | 6.54e+02 | **5.88e+02** | 7.24e+01 | **5.52e+01** | 0.001 | L |
| Rosenbrock | **1.94e+05** | 1.54e+06 | **1.30e+06** | 7.72e+06 | **1.56e+06** | 9.74e+06 | **1.20e+06** | 5.39e+06 | <0.001 | W |
| Salomon | 9.44e+00 | 1.01e+01 | 1.47e+01 | 1.44e+01 | 1.46e+01 | 1.41e+01 | 2.44e+00 | 1.68e+00 | 0.428 | T |
| Sphere | **1.73e+03** | 3.47e+03 | **4.56e+03** | 1.19e+04 | **4.68e+03** | 1.22e+04 | **2.52e+03** | 4.01e+03 | <0.001 | W |
| Zacharov | 1.32e+03 | **7.75e+02** | 1.63e+03 | **1.03e+03** | 1.67e+03 | **1.00e+03** | 2.60e+02 | **1.05e+02** | <0.001 | L |

**Table A56. Shifted functions, D = 120, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.80e+01 | **1.02e+01** | 1.90e+01 | **1.33e+01** | 1.89e+01 | **1.32e+01** | 3.94e-01 | **1.23e+00** | <0.001 | L |
| Alpine01 | **1.14e+01** | 2.62e+01 | **2.05e+01** | 3.99e+01 | **2.05e+01** | 4.08e+01 | **5.53e+00** | 1.04e+01 | <0.001 | W |
| ChungReynolds | **2.15e+05** | 5.41e+07 | **7.43e+06** | 1.82e+08 | **2.07e+07** | 1.92e+08 | **3.55e+07** | 1.05e+08 | <0.001 | W |
| Csendes | **3.78e-05** | 6.18e-03 | **3.74e-04** | 3.44e-02 | **1.14e-03** | 3.51e-02 | **2.65e-03** | 2.02e-02 | <0.001 | W |
| DixonPrice | **2.93e+03** | 6.47e+04 | **2.16e+04** | 2.27e+05 | **5.07e+04** | 2.63e+05 | **5.78e+04** | 1.78e+05 | <0.001 | W |
| Griewank | **1.16e+00** | 2.62e+00 | **1.76e+00** | 4.69e+00 | **1.80e+00** | 4.66e+00 | **4.11e-01** | 1.03e+00 | <0.001 | W |
| Rastrigin | 5.23e+02 | **4.84e+02** | 6.65e+02 | **5.88e+02** | 6.58e+02 | **6.14e+02** | 6.09e+01 | **1.16e+02** | 0.014 | L |
| Rosenbrock | **9.59e+04** | 1.38e+06 | **1.24e+06** | 9.38e+06 | **1.79e+06** | 1.17e+07 | **1.58e+06** | 8.98e+06 | <0.001 | W |
| Salomon | 1.19e+01 | **1.20e+01** | 1.61e+01 | **1.49e+01** | 1.57e+01 | **1.46e+01** | 2.10e+00 | **1.42e+00** | 0.029 | L |
| Sphere | **7.90e+02** | 4.74e+03 | **2.88e+03** | 1.29e+04 | **3.27e+03** | 1.32e+04 | **1.93e+03** | 4.02e+03 | <0.001 | W |
| Zacharov | 1.11e+03 | **7.68e+02** | 1.75e+03 | **9.75e+02** | 1.69e+03 | **9.97e+02** | 3.30e+02 | **1.53e+02** | <0.001 | L |

**Table A57. Shifted functions, D = 120, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.85e+01 | **1.11e+01** | 1.91e+01 | **1.37e+01** | 1.90e+01 | **1.38e+01** | 2.77e-01 | **1.19e+00** | <0.001 | L |
| Alpine01 | **7.30e+00** | 2.61e+01 | **1.20e+01** | 4.43e+01 | **1.37e+01** | 4.52e+01 | **5.87e+00** | 9.33e+00 | <0.001 | W |
| ChungReynolds | **1.38e+04** | 7.67e+07 | **4.83e+06** | 3.79e+08 | **1.54e+07** | 4.21e+08 | **2.25e+07** | 3.03e+08 | <0.001 | W |
| Csendes | **2.80e-06** | 1.18e-02 | **7.69e-05** | 5.49e-02 | **3.65e-03** | 5.66e-02 | **1.57e-02** | 3.20e-02 | <0.001 | W |
| DixonPrice | **5.14e+02** | 1.27e+05 | **9.99e+03** | 3.25e+05 | **1.91e+04** | 3.39e+05 | **2.70e+04** | 1.49e+05 | <0.001 | W |
| Griewank | **6.12e-01** | 3.54e+00 | **1.52e+00** | 5.24e+00 | **1.68e+00** | 5.27e+00 | **6.63e-01** | 1.05e+00 | <0.001 | W |
| Rastrigin | 4.88e+02 | **4.49e+02** | 6.86e+02 | **5.86e+02** | 6.97e+02 | **5.96e+02** | 8.50e+01 | **6.52e+01** | <0.001 | L |
| Rosenbrock | **1.30e+04** | 4.07e+06 | **3.08e+05** | 1.41e+07 | **8.51e+05** | 1.59e+07 | **1.30e+06** | 9.30e+06 | <0.001 | W |
| Salomon | 1.23e+01 | **1.30e+01** | 1.81e+01 | **1.59e+01** | 1.85e+01 | **1.63e+01** | 3.68e+00 | **1.83e+00** | 0.008 | L |
| Sphere | **3.19e+01** | 8.93e+03 | **2.27e+03** | 1.67e+04 | **3.01e+03** | 1.69e+04 | **2.71e+03** | 4.98e+03 | <0.001 | W |
| Zacharov | 1.11e+03 | **6.92e+02** | 1.89e+03 | **9.48e+02** | 1.86e+03 | **9.54e+02** | 3.78e+02 | **1.25e+02** | <0.001 | L |

**Table A58. Shifted functions, D = 120, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.86e+01 | **1.27e+01** | 1.93e+01 | **1.46e+01** | 1.92e+01 | **1.47e+01** | 2.42e-01 | **1.13e+00** | <0.001 | L |
| Alpine01 | **1.29e+00** | 2.89e+01 | **1.12e+01** | 4.66e+01 | **1.11e+01** | 4.77e+01 | **5.50e+00** | 1.22e+01 | <0.001 | W |
| ChungReynolds | **6.57e+01** | 7.26e+07 | **1.63e+06** | 4.86e+08 | **1.39e+07** | 5.31e+08 | **3.32e+07** | 3.00e+08 | <0.001 | W |
| Csendes | **1.53e-06** | 2.54e-02 | **5.99e-05** | 1.13e-01 | **1.08e-03** | 1.25e-01 | **2.88e-03** | 8.12e-02 | <0.001 | W |
| DixonPrice | **3.11e+02** | 1.81e+05 | **4.94e+03** | 4.02e+05 | **2.41e+04** | 4.09e+05 | **5.24e+04** | 1.35e+05 | <0.001 | W |
| Griewank | **5.04e-01** | 4.36e+00 | **1.23e+00** | 6.59e+00 | **1.60e+00** | 6.79e+00 | **8.49e-01** | 1.53e+00 | <0.001 | W |
| Rastrigin | 5.89e+02 | **5.17e+02** | 7.29e+02 | **6.52e+02** | 7.38e+02 | **6.63e+02** | 7.65e+01 | **1.07e+02** | <0.001 | L |
| Rosenbrock | **9.51e+03** | 9.06e+06 | **1.24e+05** | 2.32e+07 | **7.69e+05** | 2.42e+07 | **1.70e+06** | 1.14e+07 | <0.001 | W |
| Salomon | 1.75e+01 | **1.38e+01** | 2.48e+01 | **1.79e+01** | 2.39e+01 | **1.78e+01** | 3.62e+00 | **1.97e+00** | <0.001 | L |
| Sphere | **6.19e+00** | 1.02e+04 | **1.15e+03** | 2.32e+04 | **2.06e+03** | 2.30e+04 | **3.07e+03** | 7.41e+03 | <0.001 | W |
| Zacharov | 1.40e+03 | **6.98e+02** | 2.08e+03 | **9.10e+02** | 2.12e+03 | **9.36e+02** | 3.84e+02 | **1.47e+02** | <0.001 | L |

**Table A59. Shifted functions, D = 120, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.89e+01 | **1.40e+01** | 1.93e+01 | **1.55e+01** | 1.93e+01 | **1.56e+01** | 1.86e-01 | **7.90e-01** | <0.001 | L |
| Alpine01 | **1.63e+00** | 3.42e+01 | **6.75e+00** | 5.12e+01 | **8.34e+00** | 5.19e+01 | **6.10e+00** | 9.07e+00 | <0.001 | W |
| ChungReynolds | **1.39e+04** | 3.15e+08 | **1.48e+06** | 1.17e+09 | **7.13e+06** | 1.27e+09 | **1.54e+07** | 7.32e+08 | <0.001 | W |
| Csendes | **3.55e-06** | 6.85e-02 | **1.27e-04** | 1.97e-01 | **2.22e-02** | 2.79e-01 | **5.23e-02** | 2.28e-01 | <0.001 | W |
| DixonPrice | **9.23e+02** | 1.88e+05 | **1.65e+04** | 6.99e+05 | **1.21e+05** | 8.35e+05 | **2.82e+05** | 4.90e+05 | <0.001 | W |
| Griewank | **1.31e-01** | 4.63e+00 | **1.32e+00** | 8.06e+00 | **1.65e+00** | 8.35e+00 | **9.80e-01** | 1.89e+00 | <0.001 | W |
| Rastrigin | 6.42e+02 | **5.21e+02** | 8.26e+02 | **6.63e+02** | 8.17e+02 | **6.50e+02** | 7.79e+01 | **6.57e+01** | <0.001 | L |
| Rosenbrock | **1.12e+04** | 1.42e+07 | **6.41e+05** | 3.54e+07 | **8.98e+06** | 4.23e+07 | **2.81e+07** | 2.01e+07 | <0.001 | W |
| Salomon | 2.34e+01 | **1.54e+01** | 3.37e+01 | **2.07e+01** | 3.37e+01 | **2.01e+01** | 3.92e+00 | **2.27e+00** | <0.001 | L |
| Sphere | **6.50e+00** | 1.76e+04 | **2.18e+03** | 3.59e+04 | **3.55e+03** | 3.34e+04 | **3.82e+03** | 8.81e+03 | <0.001 | W |
| Zacharov | 1.86e+03 | **7.56e+02** | 2.38e+03 | **9.62e+02** | 2.41e+03 | **9.89e+02** | 3.49e+02 | **1.40e+02** | <0.001 | L |

**Table A60. Shifted functions, D = 120, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| Ackley01 | 1.94e+01 | **1.59e+01** | 1.96e+01 | **1.75e+01** | 1.96e+01 | **1.74e+01** | 1.45e-01 | **6.76e-01** | <0.001 | L |
| Alpine01 | **5.45e+00** | 4.57e+01 | **1.93e+01** | 6.43e+01 | **2.10e+01** | 6.53e+01 | **1.01e+01** | 1.09e+01 | <0.001 | W |
| ChungReynolds | **1.45e+04** | 8.97e+08 | **1.51e+08** | 2.73e+09 | **3.13e+08** | 2.68e+09 | **4.27e+08** | 1.08e+09 | <0.001 | W |
| Csendes | **5.56e-03** | 1.28e-01 | **1.33e-01** | 4.47e-01 | **3.60e-01** | 4.83e-01 | **7.31e-01** | 2.34e-01 | <0.001 | W |
| DixonPrice | **7.98e+03** | 7.05e+05 | **6.28e+05** | 2.25e+06 | **1.27e+06** | 2.15e+06 | **1.72e+06** | 9.09e+05 | 0.015 | W |
| Griewank | **1.62e+00** | 8.57e+00 | **3.68e+00** | 1.41e+01 | **4.61e+00** | 1.39e+01 | **2.37e+00** | 2.33e+00 | <0.001 | W |
| Rastrigin | 7.40e+02 | **6.30e+02** | 9.10e+02 | **7.23e+02** | 9.12e+02 | **7.26e+02** | 8.34e+01 | **5.78e+01** | <0.001 | L |
| Rosenbrock | **1.86e+06** | 5.03e+07 | **3.16e+07** | 1.05e+08 | **4.93e+07** | 1.03e+08 | **4.88e+07** | 2.63e+07 | <0.001 | W |
| Salomon | 3.71e+01 | **2.19e+01** | 4.82e+01 | **2.47e+01** | 4.76e+01 | **2.53e+01** | 3.91e+00 | **2.42e+00** | <0.001 | L |
| Sphere | **4.97e+02** | 3.41e+04 | **1.05e+04** | 5.74e+04 | **1.35e+04** | 5.76e+04 | **9.09e+03** | 1.09e+04 | <0.001 | W |
| Zacharov | 1.32e+03 | **9.16e+02** | 2.14e+03 | **1.16e+03** | 2.16e+03 | **1.15e+03** | 4.50e+02 | **1.44e+02** | <0.001 | L |

### CEC2014

30 runs per algorithm, 50,000 evaluations, the same seeds (1000-1029) for both algorithms; profiles are epochs × population. LCGWO is the proposed algorithm and GWO the baseline. $p_\mathrm{Holm}$: two-sided paired Wilcoxon signed-rank test, Holm-adjusted within suite, dimension and profile; outcome W, T, L from the side of LCGWO at α = 0.05. **Bold** marks all cells of an arm only when that arm is significantly better (outcome W: LCGWO; L: GWO); ties have no bold. Values that print alike can differ beyond the three digits shown. Best, Med., Mean, Std: error $f - f^*$ with $f^* = 100k$ for function F$k$; below $10^{-8}$ shown as 0.

**Table A61. CEC2014, D = 10, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.04e+01 | 5.69e+01 | 7.55e+02 | 9.33e+02 | 7.32e+02 | 9.13e+02 | 3.59e+02 | 3.92e+02 | 0.607 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.71e+02 | 2.63e+02 | 1.09e+03 | 1.32e+03 | 1.02e+03 | 1.21e+03 | 4.23e+02 | 3.33e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 9.44e-01 | 7.74e-01 | 1.24e+00 | 1.35e+00 | 1.29e+00 | 1.32e+00 | 2.24e-01 | 2.94e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.05e-01 | 7.76e-02 | 2.05e-01 | 1.90e-01 | 2.24e-01 | 1.91e-01 | 8.40e-02 | 4.30e-02 | 0.844 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.15e-01 | 9.38e-02 | 2.62e-01 | 2.10e-01 | 2.62e-01 | 2.22e-01 | 8.89e-02 | 9.33e-02 | 0.839 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.38e-01 | 1.44e+00 | 2.02e+00 | 2.29e+00 | 2.07e+00 | 2.35e+00 | 7.24e-01 | 4.67e-01 | 0.607 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.91e+00 | **1.69e+00** | 2.62e+00 | **2.36e+00** | 2.66e+00 | **2.36e+00** | 3.94e-01 | **4.28e-01** | 0.036 | L |
| CEC14_F17: Hybrid Function 1 | 2.36e+03 | 3.32e+03 | 8.25e+03 | 9.90e+03 | 9.82e+03 | 1.17e+04 | 5.64e+03 | 6.61e+03 | 0.053 | T |
| CEC14_F18: Hybrid Function 2 | **3.33e+02** | 2.24e+03 | **2.57e+03** | 2.75e+04 | **3.26e+03** | 2.97e+04 | **2.19e+03** | 1.45e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.76e+00 | 6.65e+00 | 7.21e+00 | 1.17e+01 | 1.20e+01 | 1.40e+01 | 1.36e+01 | 7.05e+00 | 0.607 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.32e+04** | 4.85e+04 | **2.04e+05** | 6.98e+05 | **3.05e+05** | 1.14e+06 | **2.82e+05** | 1.29e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **6.75e+02** | 4.42e+03 | **1.34e+04** | 2.29e+04 | **1.37e+04** | 2.60e+04 | **9.34e+03** | 1.41e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.85e+02** | 1.28e+03 | **7.58e+02** | 8.24e+03 | **1.20e+03** | 9.46e+03 | **1.07e+03** | 7.13e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.29e+01** | 2.56e+01 | **2.64e+01** | 1.39e+02 | **1.19e+02** | 1.47e+02 | **1.09e+02** | 1.27e+02 | 0.047 | W |
| CEC14_F23: Composition Function 1 | 2.34e+02 | 2.05e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.41e+02 | 1.92e+00 | 6.83e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 1.04e+02 | 1.08e+02 | 1.19e+02 | 1.21e+02 | 1.20e+02 | 1.23e+02 | 7.82e+00 | 1.06e+01 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.41e+02 | 1.63e+02 | 2.01e+02 | 2.01e+02 | 1.98e+02 | 2.00e+02 | 1.21e+01 | 7.02e+00 | 0.169 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.01e-02 | 5.48e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.23e+00 | 2.64e+00 | 4.93e+00 | 4.63e+00 | 7.09e+01 | 8.39e+01 | 1.50e+02 | 1.61e+02 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.72e+02 | 3.81e+02 | 4.75e+02 | 4.15e+02 | 4.60e+02 | 5.54e+01 | 9.49e+01 | 0.397 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.01e+06** | 5.62e+06 | **4.45e+05** | 7.27e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **5.03e+03** | 3.10e+05 | **1.65e+04** | 8.22e+05 | **2.66e+04** | 9.74e+05 | **2.72e+04** | 3.88e+05 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.86e+03** | 9.98e+03 | **3.69e+04** | 1.23e+05 | **8.35e+04** | 2.66e+05 | **1.41e+05** | 3.43e+05 | 0.002 | W |
| CEC14_F3: Rotated Discus Function | 3.00e+02 | 1.36e+02 | 1.16e+03 | 1.16e+03 | 1.58e+03 | 1.79e+03 | 1.23e+03 | 1.71e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 3.49e+00 | 5.46e+00 | 3.48e+01 | 3.52e+01 | 2.90e+01 | 3.21e+01 | 1.16e+01 | 7.90e+00 | 0.120 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 5.19e+00 | 1.99e+01 | 2.04e+01 | 2.04e+01 | 1.99e+01 | 2.04e+01 | 2.78e+00 | 1.13e-01 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 5.37e-01 | 9.61e-01 | 2.30e+00 | 1.84e+00 | 2.28e+00 | 2.36e+00 | 1.15e+00 | 1.90e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.34e-01** | 7.51e-01 | **6.46e-01** | 9.96e-01 | **5.79e-01** | 1.04e+00 | **2.06e-01** | 1.92e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.17e+00** | 5.56e+00 | **8.44e+00** | 2.28e+01 | **1.11e+01** | 2.04e+01 | **7.45e+00** | 9.22e+00 | <0.001 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.08e+00 | 6.37e+00 | 1.21e+01 | 1.57e+01 | 1.47e+01 | 1.75e+01 | 7.73e+00 | 9.25e+00 | 1.000 | T |

**Table A62. CEC2014, D = 10, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.29e+01 | 6.29e+00 | 1.90e+02 | 3.70e+02 | 3.93e+02 | 5.18e+02 | 3.50e+02 | 4.61e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.99e+00 | 1.30e+02 | 9.51e+02 | 6.72e+02 | 9.56e+02 | 8.24e+02 | 4.74e+02 | 5.31e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 8.86e-01 | 9.33e-01 | 1.37e+00 | 1.31e+00 | 1.32e+00 | 1.26e+00 | 2.36e-01 | 1.71e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 7.28e-02 | 9.61e-02 | 1.81e-01 | 1.49e-01 | 1.78e-01 | 1.73e-01 | 5.91e-02 | 6.62e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 9.58e-02 | 7.91e-02 | 1.84e-01 | 1.71e-01 | 2.03e-01 | 2.12e-01 | 7.76e-02 | 1.13e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.62e-01 | 1.36e+00 | 1.78e+00 | 2.17e+00 | 1.71e+00 | 2.16e+00 | 7.32e-01 | 4.68e-01 | 0.105 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.75e+00 | 1.50e+00 | 2.50e+00 | 2.26e+00 | 2.53e+00 | 2.22e+00 | 4.13e-01 | 4.17e-01 | 0.181 | T |
| CEC14_F17: Hybrid Function 1 | **7.86e+02** | 2.24e+03 | **3.64e+03** | 8.86e+03 | **4.59e+03** | 1.02e+04 | **3.58e+03** | 5.42e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.68e+00** | 7.30e+03 | **3.76e+02** | 2.94e+04 | **1.49e+03** | 3.02e+04 | **1.94e+03** | 1.26e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 2.08e+00 | 5.88e+00 | 5.61e+00 | 1.19e+01 | 8.17e+00 | 1.30e+01 | 6.21e+00 | 5.89e+00 | 0.053 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.04e+03** | 4.77e+04 | **2.52e+04** | 4.95e+05 | **4.57e+04** | 7.16e+05 | **5.72e+04** | 7.21e+05 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.19e+03** | 1.06e+04 | **6.99e+03** | 2.42e+04 | **8.96e+03** | 2.93e+04 | **6.34e+03** | 1.46e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.44e+01** | 1.04e+03 | **2.70e+02** | 4.59e+03 | **2.77e+02** | 5.08e+03 | **1.75e+02** | 3.39e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.85e+01 | 2.18e+01 | 2.38e+01 | 2.68e+01 | 1.02e+02 | 1.12e+02 | 1.07e+02 | 1.08e+02 | 0.078 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | 2.00e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.34e+02 | 1.37e+00 | 1.69e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 1.08e+02 | 1.04e+02 | 1.16e+02 | 1.17e+02 | 1.18e+02 | 1.20e+02 | 5.91e+00 | 1.11e+01 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.43e+02 | 1.47e+02 | 2.00e+02 | 2.01e+02 | 1.97e+02 | 1.98e+02 | 1.46e+01 | 1.21e+01 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.02e-02 | 5.35e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.90e+00 | 2.90e+00 | 4.00e+02 | 4.00e+02 | 2.15e+02 | 2.28e+02 | 2.01e+02 | 1.99e+02 | 0.416 | T |
| CEC14_F28: Composition Function 6 | 3.57e+02 | 3.58e+02 | 3.80e+02 | 3.76e+02 | 4.01e+02 | 4.21e+02 | 4.66e+01 | 5.78e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **4.96e+06** | 5.34e+06 | **4.09e+05** | 5.46e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.76e-01** | 8.37e+04 | **1.08e+03** | 1.91e+05 | **1.89e+03** | 4.37e+05 | **2.27e+03** | 1.23e+06 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.12e+03** | 1.06e+04 | **2.85e+04** | 7.27e+04 | **3.48e+04** | 8.77e+04 | **3.22e+04** | 4.98e+04 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 3.14e+01 | 4.02e+01 | 6.63e+02 | 5.88e+02 | 1.36e+03 | 7.16e+02 | 2.80e+03 | 6.74e+02 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.90e-02** | 5.64e+00 | **3.48e+01** | 3.52e+01 | **2.39e+01** | 3.43e+01 | **1.56e+01** | 5.42e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 6.53e-02 | 8.04e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.46e-01 | 4.85e-01 | 1.83e+00 | 1.25e+00 | 1.65e+00 | 1.53e+00 | 9.61e-01 | 8.20e-01 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.46e-02** | 5.53e-01 | **1.62e-01** | 7.91e-01 | **1.89e-01** | 7.99e-01 | **1.46e-01** | 1.66e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **9.95e-01** | 2.32e+00 | **4.02e+00** | 1.41e+01 | **6.34e+00** | 1.52e+01 | **7.12e+00** | 9.71e+00 | 0.011 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.99e+00 | 3.05e+00 | 1.03e+01 | 1.17e+01 | 1.36e+01 | 1.68e+01 | 7.44e+00 | 1.11e+01 | 1.000 | T |

**Table A63. CEC2014, D = 10, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.89e+01 | 2.87e+01 | 1.86e+02 | 2.29e+02 | 2.98e+02 | 3.61e+02 | 2.87e+02 | 3.88e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.26e+02 | **1.52e+01** | 1.08e+03 | **5.60e+02** | 9.51e+02 | **5.56e+02** | 5.35e+02 | **3.89e+02** | 0.012 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 6.98e-01 | 7.75e-01 | 1.25e+00 | 1.36e+00 | 1.25e+00 | 1.34e+00 | 2.21e-01 | 2.48e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 5.34e-02 | 7.06e-02 | 1.59e-01 | 1.73e-01 | 1.71e-01 | 1.82e-01 | 7.62e-02 | 5.91e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.09e-01 | 4.83e-02 | 1.89e-01 | 1.92e-01 | 1.99e-01 | 1.84e-01 | 6.23e-02 | 7.50e-02 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.07e-01** | 6.13e-01 | **1.05e+00** | 2.10e+00 | **1.20e+00** | 1.94e+00 | **6.04e-01** | 5.67e-01 | 0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.26e+00 | 1.07e+00 | 2.47e+00 | 2.52e+00 | 2.41e+00 | 2.38e+00 | 4.32e-01 | 4.71e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **4.74e+02** | 2.05e+03 | **1.84e+03** | 9.51e+03 | **2.09e+03** | 1.07e+04 | **1.14e+03** | 6.40e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.00e+00** | 1.28e+04 | **6.16e+02** | 2.88e+04 | **1.23e+03** | 2.91e+04 | **1.46e+03** | 9.99e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.49e+00** | 3.92e+00 | **5.38e+00** | 9.90e+00 | **5.92e+00** | 1.16e+01 | **4.21e+00** | 4.94e+00 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.53e+03** | 4.43e+04 | **1.62e+04** | 4.60e+05 | **4.10e+04** | 6.40e+05 | **5.51e+04** | 6.30e+05 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.49e+02** | 6.39e+03 | **5.05e+03** | 1.86e+04 | **6.69e+03** | 2.34e+04 | **5.78e+03** | 1.33e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.33e+01** | 2.18e+02 | **3.37e+02** | 3.98e+03 | **3.39e+02** | 6.17e+03 | **1.95e+02** | 5.21e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.02e+01 | 2.22e+01 | 2.38e+02 | 2.55e+01 | 1.37e+02 | 9.71e+01 | 1.10e+02 | 1.05e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.18e+02** | 2.42e+02 | **2.21e+02** | 1.37e+00 | **2.10e+01** | 0.021 | L |
| CEC14_F24: Composition Function 2 | 1.07e+02 | 1.05e+02 | 1.15e+02 | 1.15e+02 | 1.16e+02 | 1.17e+02 | 6.72e+00 | 9.26e+00 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.59e+02 | 1.50e+02 | 2.00e+02 | 2.01e+02 | 1.99e+02 | 1.98e+02 | 7.65e+00 | 1.18e+01 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.03e-02 | 3.98e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.84e+00 | 1.77e+00 | 4.00e+02 | 4.01e+02 | 3.48e+02 | 2.82e+02 | 1.37e+02 | 1.85e+02 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.70e+02 | 4.04e+02 | 4.17e+02 | 4.80e+01 | 6.19e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.10e+06** | 5.31e+06 | **4.92e+06** | 5.18e+06 | **4.05e+05** | 4.06e+05 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.38e-01** | 2.51e+04 | **9.02e+02** | 6.51e+04 | **1.65e+03** | 7.51e+04 | **1.83e+03** | 4.48e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 3.44e+03 | 5.68e+03 | 4.69e+04 | 5.69e+04 | 4.34e+04 | 6.90e+04 | 5.01e+04 | 6.86e+04 | 0.714 | T |
| CEC14_F3: Rotated Discus Function | 9.95e-01 | 2.52e+01 | 5.48e+02 | 4.49e+02 | 1.07e+03 | 4.77e+02 | 1.29e+03 | 3.64e+02 | 0.629 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.98e-02** | 4.57e+00 | **3.48e+01** | 3.54e+01 | **2.41e+01** | 3.34e+01 | **1.54e+01** | 7.58e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 8.54e-02 | 6.06e-02 | 0.404 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 6.21e-02 | 3.50e-01 | 1.81e+00 | 1.02e+00 | 1.82e+00 | 1.33e+00 | 1.26e+00 | 8.04e-01 | 0.607 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.23e-02** | 4.91e-01 | **1.01e-01** | 7.73e-01 | **1.09e-01** | 8.44e-01 | **5.46e-02** | 2.15e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.42e-03** | 3.12e+00 | **3.98e+00** | 9.01e+00 | **4.69e+00** | 1.26e+01 | **3.84e+00** | 9.26e+00 | <0.001 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 2.03e+00 | 8.47e+00 | 1.53e+01 | 1.05e+01 | 1.60e+01 | 6.70e+00 | 1.03e+01 | 0.714 | T |

**Table A64. CEC2014, D = 10, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.72e+01 | 3.63e+01 | 1.46e+02 | 1.93e+02 | 2.61e+02 | 2.70e+02 | 2.87e+02 | 2.35e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 9.00e+01 | **2.27e+01** | 1.26e+03 | **3.45e+02** | 1.07e+03 | **4.54e+02** | 5.23e+02 | **4.19e+02** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 5.47e-01 | 7.17e-01 | 1.21e+00 | 1.24e+00 | 1.21e+00 | 1.23e+00 | 2.88e-01 | 2.18e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 7.41e-02 | 1.06e-01 | 1.83e-01 | 1.69e-01 | 1.83e-01 | 1.72e-01 | 4.94e-02 | 4.27e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 7.01e-02 | 2.41e-02 | 2.08e-01 | 1.72e-01 | 2.00e-01 | 2.01e-01 | 6.41e-02 | 1.44e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.99e-01** | 6.46e-01 | **9.43e-01** | 2.15e+00 | **1.31e+00** | 1.99e+00 | **6.15e-01** | 7.43e-01 | 0.027 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.59e+00 | 1.32e+00 | 2.51e+00 | 2.07e+00 | 2.45e+00 | 2.12e+00 | 3.93e-01 | 4.96e-01 | 0.081 | T |
| CEC14_F17: Hybrid Function 1 | **2.48e+02** | 1.58e+03 | **1.22e+03** | 1.03e+04 | **1.43e+03** | 1.21e+04 | **9.85e+02** | 7.64e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.70e+00** | 7.46e+03 | **2.35e+02** | 2.27e+04 | **3.11e+02** | 2.42e+04 | **3.63e+02** | 9.07e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.36e+00** | 4.47e+00 | **4.37e+00** | 9.40e+00 | **5.31e+00** | 1.08e+01 | **3.42e+00** | 5.15e+00 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.07e+03** | 3.63e+04 | **1.44e+04** | 4.53e+05 | **1.75e+04** | 8.97e+05 | **1.53e+04** | 1.03e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.38e+02** | 4.80e+03 | **4.96e+03** | 1.83e+04 | **6.11e+03** | 2.17e+04 | **5.40e+03** | 1.45e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **6.42e+00** | 6.68e+02 | **3.48e+02** | 5.04e+03 | **3.25e+02** | 6.91e+03 | **1.90e+02** | 4.70e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.56e-01 | 2.10e+01 | 2.38e+02 | 2.51e+01 | 1.50e+02 | 1.18e+02 | 1.09e+02 | 1.10e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | 2.00e+02 | 2.42e+02 | 2.37e+02 | 2.42e+02 | 2.23e+02 | 1.65e+00 | 2.09e+01 | 0.322 | T |
| CEC14_F24: Composition Function 2 | 1.08e+02 | 1.07e+02 | 1.17e+02 | 1.16e+02 | 1.18e+02 | 1.18e+02 | 6.75e+00 | 7.38e+00 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 7.63e-01 | 2.47e-01 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.18e-02 | 6.39e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | **4.00e+02** | 2.65e+00 | **4.00e+02** | 4.01e+02 | **4.00e+02** | 3.85e+02 | **1.50e-01** | 7.36e+01 | 0.003 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.69e+02 | 3.80e+02 | 3.70e+02 | 4.05e+02 | 4.14e+02 | 4.76e+01 | 5.39e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.08e+06** | 5.41e+06 | **3.99e+05** | 6.69e+05 | 0.002 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.31e-01** | 7.76e+03 | **4.71e+02** | 2.82e+04 | **9.09e+02** | 3.06e+04 | **1.07e+03** | 1.63e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.61e+03** | 2.52e+03 | **6.73e+03** | 6.07e+04 | **1.22e+05** | 7.50e+04 | **5.14e+05** | 5.28e+04 | 0.048 | W |
| CEC14_F3: Rotated Discus Function | 4.64e-01 | 6.35e+01 | 1.89e+02 | 6.59e+02 | 5.63e+02 | 6.23e+02 | 8.99e+02 | 3.67e+02 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.21e-02** | 8.78e-01 | **3.48e+01** | 3.53e+01 | **2.13e+01** | 3.12e+01 | **1.68e+01** | 1.07e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.01e+01 | 3.95e+00 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 1.99e+01 | 1.02e-01 | 3.00e+00 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 8.56e-02 | 3.52e-01 | 1.89e+00 | 8.67e-01 | 1.81e+00 | 1.17e+00 | 1.05e+00 | 7.13e-01 | 0.130 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.72e-02** | 2.24e-01 | **9.10e-02** | 7.43e-01 | **1.01e-01** | 7.71e-01 | **5.20e-02** | 2.27e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **9.95e-01** | 4.06e+00 | **4.97e+00** | 8.02e+00 | **4.81e+00** | 1.24e+01 | **2.25e+00** | 8.95e+00 | <0.001 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 3.07e+00 | 8.46e+00 | 1.00e+01 | 9.89e+00 | 1.25e+01 | 6.52e+00 | 8.59e+00 | 0.964 | T |

**Table A65. CEC2014, D = 10, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 6.52e+01 | 2.36e+01 | 1.87e+02 | 2.17e+02 | 2.53e+02 | 3.00e+02 | 2.14e+02 | 2.93e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.40e+01 | 1.87e+01 | 4.27e+02 | 4.61e+02 | 7.02e+02 | 4.84e+02 | 5.54e+02 | 3.66e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 5.84e-01 | 3.87e-01 | 1.21e+00 | 1.20e+00 | 1.19e+00 | 1.19e+00 | 2.48e-01 | 3.10e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.09e-02 | 5.86e-02 | 1.83e-01 | 1.75e-01 | 1.76e-01 | 1.71e-01 | 7.08e-02 | 5.52e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.11e-01 | 5.70e-02 | 1.78e-01 | 1.72e-01 | 1.95e-01 | 2.13e-01 | 5.96e-02 | 1.55e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.52e-01** | 6.96e-01 | **1.02e+00** | 2.32e+00 | **1.14e+00** | 2.07e+00 | **4.96e-01** | 6.76e-01 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.64e+00 | 1.08e+00 | 2.24e+00 | 2.23e+00 | 2.35e+00 | 2.20e+00 | 4.22e-01 | 4.03e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **9.89e+01** | 3.39e+03 | **8.98e+02** | 1.29e+04 | **9.78e+02** | 1.35e+04 | **6.58e+02** | 7.07e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.17e+00** | 1.43e+04 | **1.25e+02** | 2.59e+04 | **2.06e+02** | 2.87e+04 | **2.28e+02** | 1.05e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.90e+00** | 3.57e+00 | **5.89e+00** | 1.07e+01 | **7.17e+00** | 1.07e+01 | **5.42e+00** | 4.74e+00 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **8.48e+02** | 1.55e+05 | **9.75e+03** | 8.04e+05 | **2.34e+04** | 1.49e+06 | **3.19e+04** | 1.90e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.94e+01** | 8.36e+03 | **2.48e+03** | 2.21e+04 | **3.86e+03** | 2.23e+04 | **3.80e+03** | 9.50e+03 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.13e+00** | 7.43e+02 | **2.46e+02** | 4.79e+03 | **2.60e+02** | 5.79e+03 | **1.99e+02** | 3.88e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.01e+01 | 2.19e+01 | 2.28e+02 | 2.39e+02 | 1.36e+02 | 1.40e+02 | 1.09e+02 | 1.11e+02 | 0.098 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.16e+02** | 1.37e+00 | **2.04e+01** | 0.004 | L |
| CEC14_F24: Composition Function 2 | 1.12e+02 | 1.06e+02 | 1.16e+02 | 1.14e+02 | 1.17e+02 | 1.15e+02 | 3.50e+00 | 7.24e+00 | 1.000 | T |
| CEC14_F25: Composition Function 3 | 1.84e+02 | 1.63e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 1.99e+02 | 4.11e+00 | 6.95e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.27e-02 | 6.28e-02 | 0.323 | T |
| CEC14_F27: Composition Function 5 | **4.00e+02** | 3.13e+02 | **4.00e+02** | 4.01e+02 | **4.01e+02** | 3.98e+02 | **2.76e+00** | 1.62e+01 | <0.001 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.79e+02 | 4.12e+02 | 4.14e+02 | 5.40e+01 | 5.58e+01 | 0.427 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.31e+06 | **5.16e+06** | 5.46e+06 | **5.15e+05** | 7.83e+05 | 0.004 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.05e-04** | 2.26e+03 | **5.12e+02** | 1.10e+04 | **9.74e+02** | 1.32e+04 | **1.09e+03** | 8.48e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.33e+03** | 3.25e+03 | **6.24e+03** | 6.33e+04 | **1.16e+05** | 6.84e+04 | **5.15e+05** | 7.13e+04 | 0.008 | W |
| CEC14_F3: Rotated Discus Function | **2.55e-01** | 6.09e+01 | **2.33e+01** | 3.43e+02 | **1.06e+02** | 4.84e+02 | **2.00e+02** | 3.45e+02 | 0.002 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.06e-02** | 6.23e+00 | **3.48e+01** | 3.52e+01 | **2.61e+01** | 3.34e+01 | **1.46e+01** | 7.19e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 1.12e-01 | 9.49e-02 | 0.058 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.33e-02 | **2.43e-01** | 2.21e+00 | **1.02e+00** | 2.26e+00 | **1.28e+00** | 1.14e+00 | **8.36e-01** | 0.031 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.71e-02** | 4.11e-01 | **8.62e-02** | 7.68e-01 | **1.03e-01** | 7.88e-01 | **9.57e-02** | 2.45e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **0** | 2.04e+00 | **5.97e+00** | 1.16e+01 | **6.44e+00** | 1.25e+01 | **3.36e+00** | 7.96e+00 | 0.002 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+00 | 3.02e+00 | 9.95e+00 | 1.20e+01 | 1.17e+01 | 1.45e+01 | 7.07e+00 | 9.50e+00 | 1.000 | T |

**Table A66. CEC2014, D = 10, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.22e+01 | 2.51e+01 | 1.69e+02 | 2.55e+02 | 2.68e+02 | 3.17e+02 | 2.56e+02 | 2.70e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.75e-01 | **6.99e+00** | 1.22e+03 | **3.36e+02** | 1.01e+03 | **4.20e+02** | 5.10e+02 | **4.00e+02** | 0.002 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.68e-01 | 8.52e-01 | 1.12e+00 | 1.36e+00 | 1.13e+00 | 1.37e+00 | 2.93e-01 | 2.47e-01 | 0.086 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.02e-02 | 6.29e-02 | 1.47e-01 | 1.65e-01 | 1.70e-01 | 1.60e-01 | 9.04e-02 | 5.36e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 8.79e-02 | 9.50e-02 | 2.13e-01 | 1.83e-01 | 2.22e-01 | 2.05e-01 | 1.04e-01 | 1.08e-01 | 0.990 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.46e-01** | 7.18e-01 | **9.66e-01** | 1.88e+00 | **1.13e+00** | 1.83e+00 | **6.40e-01** | 6.54e-01 | 0.021 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.19e+00 | 7.84e-01 | 2.29e+00 | 2.24e+00 | 2.32e+00 | 2.18e+00 | 4.94e-01 | 5.41e-01 | 0.990 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+02** | 3.40e+03 | **6.26e+02** | 1.23e+04 | **1.04e+03** | 1.31e+04 | **1.24e+03** | 7.79e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.76e+00** | 9.21e+03 | **9.41e+01** | 2.67e+04 | **2.55e+02** | 2.73e+04 | **3.81e+02** | 9.58e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 2.24e+00 | 3.61e+00 | 7.02e+00 | 1.09e+01 | 9.40e+00 | 1.16e+01 | 1.09e+01 | 5.56e+00 | 0.127 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.12e+02** | 3.58e+04 | **4.50e+03** | 5.27e+05 | **8.06e+03** | 1.33e+06 | **1.07e+04** | 1.64e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.66e+01** | 7.51e+03 | **4.44e+03** | 2.07e+04 | **6.18e+03** | 2.43e+04 | **6.63e+03** | 1.56e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.27e+00** | 2.20e+03 | **3.03e+02** | 6.33e+03 | **2.88e+02** | 7.51e+03 | **1.95e+02** | 4.46e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.00e+01 | 2.11e+01 | 2.31e+02 | 6.77e+01 | 1.36e+02 | 1.27e+02 | 1.09e+02 | 1.08e+02 | 0.248 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.15e+02** | 9.86e-01 | **2.00e+01** | 0.002 | L |
| CEC14_F24: Composition Function 2 | 1.07e+02 | 1.07e+02 | 1.19e+02 | 1.15e+02 | 1.20e+02 | 1.16e+02 | 6.02e+00 | 6.38e+00 | 0.133 | T |
| CEC14_F25: Composition Function 3 | 1.96e+02 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 1.43e+00 | 2.34e-01 | 0.855 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.02e-01 | 7.20e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | **3.90e+00** | 5.20e+00 | **4.00e+02** | 4.01e+02 | **3.86e+02** | 3.88e+02 | **7.26e+01** | 7.23e+01 | 0.002 | W |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.71e+02 | 4.25e+02 | 4.16e+02 | 5.51e+01 | 5.55e+01 | 0.211 | T |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.14e+06 | 5.35e+06 | 3.95e+05 | 7.03e+05 | 0.185 | T |
| CEC14_F2: Rotated Bent Cigar Function | **8.79e-01** | 2.48e+03 | **4.78e+02** | 1.12e+04 | **6.79e+02** | 1.16e+04 | **6.93e+02** | 7.46e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.52e+03** | 3.85e+03 | **8.00e+03** | 4.38e+04 | **1.87e+04** | 5.69e+04 | **2.00e+04** | 5.76e+04 | 0.019 | W |
| CEC14_F3: Rotated Discus Function | **4.03e-02** | 2.41e+01 | **1.96e+01** | 7.22e+02 | **1.14e+02** | 9.47e+02 | **2.11e+02** | 1.23e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.89e-01** | 6.90e-01 | **3.48e+01** | 3.53e+01 | **2.60e+01** | 3.20e+01 | **1.48e+01** | 1.06e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 5.67e+00 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 1.99e+01 | 1.10e-01 | 2.68e+00 | 0.855 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.11e-01 | **2.59e-01** | 2.14e+00 | **1.02e+00** | 2.42e+00 | **1.39e+00** | 1.39e+00 | **9.58e-01** | 0.030 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **9.86e-03** | 3.05e-01 | **9.60e-02** | 8.03e-01 | **1.05e-01** | 8.86e-01 | **7.12e-02** | 3.10e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 9.95e-01 | 2.02e+00 | 7.96e+00 | 9.09e+00 | 7.48e+00 | 1.28e+01 | 3.80e+00 | 8.95e+00 | 0.065 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **9.95e-01** | 3.14e+00 | **8.95e+00** | 1.23e+01 | **9.09e+00** | 1.48e+01 | **3.35e+00** | 7.94e+00 | 0.021 | W |

**Table A67. CEC2014, D = 10, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.85e+01 | 1.25e+01 | 1.87e+02 | 1.98e+02 | 2.09e+02 | 2.67e+02 | 1.40e+02 | 2.69e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 9.25e+01 | 7.09e+00 | 4.76e+02 | 4.13e+02 | 6.96e+02 | 5.01e+02 | 5.00e+02 | 4.21e+02 | 0.982 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | **3.32e-01** | 7.37e-01 | **1.11e+00** | 1.29e+00 | **1.06e+00** | 1.34e+00 | **3.47e-01** | 2.23e-01 | 0.002 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 6.64e-02 | 7.40e-02 | 1.56e-01 | 1.67e-01 | 1.73e-01 | 1.69e-01 | 8.71e-02 | 5.73e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.05e-01 | **6.23e-02** | 2.63e-01 | **1.87e-01** | 3.03e-01 | **1.82e-01** | 1.30e-01 | **6.87e-02** | 0.002 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.05e-01** | 6.01e-01 | **1.00e+00** | 1.87e+00 | **1.12e+00** | 1.79e+00 | **4.49e-01** | 7.39e-01 | 0.007 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.03e+00 | 1.23e+00 | 2.53e+00 | 2.22e+00 | 2.44e+00 | 2.25e+00 | 4.98e-01 | 5.28e-01 | 0.736 | T |
| CEC14_F17: Hybrid Function 1 | **1.93e+02** | 1.98e+03 | **8.71e+02** | 1.05e+04 | **1.19e+03** | 1.07e+04 | **1.23e+03** | 4.96e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.26e+00** | 4.62e+03 | **1.59e+02** | 1.95e+04 | **2.94e+02** | 2.15e+04 | **3.35e+02** | 1.04e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 1.41e+00 | 5.39e+00 | 7.84e+00 | 1.08e+01 | 1.04e+01 | 1.39e+01 | 1.14e+01 | 9.73e+00 | 0.149 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.83e+02** | 8.53e+04 | **3.77e+03** | 6.76e+05 | **8.09e+03** | 1.38e+06 | **1.19e+04** | 1.77e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **4.80e+01** | 6.43e+03 | **3.16e+03** | 2.08e+04 | **4.81e+03** | 2.66e+04 | **5.40e+03** | 1.75e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.03e+01** | 6.22e+02 | **1.96e+02** | 3.92e+03 | **2.15e+02** | 4.72e+03 | **1.68e+02** | 3.15e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.03e+01 | 2.11e+01 | 2.25e+01 | 2.49e+01 | 1.15e+02 | 1.17e+02 | 1.09e+02 | 1.10e+02 | 0.380 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **6.22e-01** | 2.42e+02 | **2.00e+02** | 2.41e+02 | **2.04e+02** | 2.20e+00 | **4.28e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.13e+02 | 1.06e+02 | 1.18e+02 | 1.15e+02 | 1.20e+02 | 1.17e+02 | 5.97e+00 | 9.09e+00 | 0.690 | T |
| CEC14_F25: Composition Function 3 | 1.57e+02 | 1.48e+02 | 2.00e+02 | 2.01e+02 | 1.99e+02 | 1.99e+02 | 8.15e+00 | 9.66e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.81e-02 | 5.97e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 5.88e+00 | 4.62e+00 | 4.00e+02 | 4.01e+02 | 3.81e+02 | 3.71e+02 | 7.30e+01 | 7.64e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | **3.57e+02** | 3.81e+02 | **3.70e+02** | 4.15e+02 | **4.05e+02** | 5.36e+01 | **5.16e+01** | 0.020 | L |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.32e+06 | 5.43e+06 | 4.54e+05 | 4.91e+05 | 0.427 | T |
| CEC14_F2: Rotated Bent Cigar Function | **5.85e-01** | 1.10e+03 | **6.28e+02** | 6.19e+03 | **9.40e+02** | 7.72e+03 | **1.03e+03** | 7.81e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.61e+03 | 3.36e+03 | 7.64e+03 | 6.33e+04 | 6.83e+05 | 9.99e+04 | 2.67e+06 | 1.27e+05 | 0.157 | T |
| CEC14_F3: Rotated Discus Function | **1.17e-01** | 2.31e+01 | **2.87e+01** | 6.77e+02 | **2.05e+02** | 6.95e+02 | **4.92e+02** | 5.03e+02 | 0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.57e-02** | 8.31e-01 | **3.48e+01** | 3.50e+01 | **2.58e+01** | 3.14e+01 | **1.51e+01** | 9.91e+00 | 0.007 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.03e+01 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 9.69e-02 | 7.17e-02 | 0.149 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.48e-01 | **2.80e-01** | 2.30e+00 | **1.22e+00** | 2.46e+00 | **1.51e+00** | 1.32e+00 | **9.68e-01** | 0.009 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **7.40e-03** | 6.34e-02 | **9.23e-02** | 7.58e-01 | **9.83e-02** | 7.23e-01 | **4.40e-02** | 3.34e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.99e+00 | 1.99e+00 | 5.97e+00 | 8.72e+00 | 8.05e+00 | 1.20e+01 | 5.41e+00 | 8.94e+00 | 0.315 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+00 | 3.03e+00 | 1.19e+01 | 1.20e+01 | 1.29e+01 | 1.48e+01 | 5.71e+00 | 9.29e+00 | 1.000 | T |

**Table A68. CEC2014, D = 10, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.91e+01 | 1.47e+02 | 1.58e+02 | 2.75e+02 | 2.64e+02 | 3.51e+02 | 2.27e+02 | 2.17e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.86e+01 | 1.87e+01 | 3.78e+02 | 3.41e+02 | 4.87e+02 | 4.35e+02 | 3.86e+02 | 3.92e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.89e-02 | 1.70e-01 | 1.14e+00 | 1.36e+00 | 1.05e+00 | 1.27e+00 | 4.13e-01 | 3.52e-01 | 0.219 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.29e-02 | 6.84e-02 | 2.29e-01 | 1.61e-01 | 2.24e-01 | 1.68e-01 | 1.04e-01 | 7.74e-02 | 0.219 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.14e-01 | 7.87e-02 | 2.89e-01 | 2.30e-01 | 2.82e-01 | 2.48e-01 | 8.99e-02 | 1.44e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **6.34e-01** | 8.09e-01 | **1.26e+00** | 1.97e+00 | **1.39e+00** | 2.06e+00 | **6.83e-01** | 8.23e-01 | 0.003 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.75e+00 | **3.93e-01** | 2.60e+00 | **2.16e+00** | 2.55e+00 | **2.12e+00** | 4.26e-01 | **6.31e-01** | 0.022 | L |
| CEC14_F17: Hybrid Function 1 | **8.63e+01** | 2.02e+03 | **7.86e+02** | 1.50e+04 | **1.37e+03** | 1.36e+04 | **1.83e+03** | 7.60e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.12e+00** | 8.76e+03 | **1.41e+02** | 2.53e+04 | **2.46e+02** | 2.76e+04 | **2.98e+02** | 1.47e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.07e+00 | 2.06e+00 | 8.94e+00 | 9.26e+00 | 1.16e+01 | 9.67e+00 | 9.52e+00 | 4.83e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.32e+01** | 4.47e+04 | **3.31e+03** | 7.07e+05 | **3.95e+03** | 1.38e+06 | **3.29e+03** | 1.87e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **6.66e+01** | 6.65e+03 | **2.73e+03** | 2.62e+04 | **5.83e+03** | 2.81e+04 | **6.48e+03** | 1.38e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.99e+00** | 5.18e+02 | **1.87e+02** | 4.40e+03 | **2.25e+02** | 5.78e+03 | **1.86e+02** | 4.18e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.01e+01 | 2.09e+01 | 2.38e+02 | 2.41e+01 | 1.38e+02 | 1.10e+02 | 1.10e+02 | 1.08e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.06e+02** | 9.86e-01 | **1.46e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.10e+02 | **1.06e+02** | 1.25e+02 | **1.15e+02** | 1.27e+02 | **1.17e+02** | 9.63e+00 | **7.40e+00** | 0.004 | L |
| CEC14_F25: Composition Function 3 | 1.61e+02 | 1.73e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.00e+02 | 7.76e+00 | 5.06e+00 | 1.000 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e-01 | 5.62e-02 | 0.219 | T |
| CEC14_F27: Composition Function 5 | 2.33e+00 | 3.23e+00 | 4.00e+02 | 3.56e+02 | 3.57e+02 | 3.39e+02 | 1.24e+02 | 9.91e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 3.69e+02 | 3.57e+02 | 3.84e+02 | 4.17e+02 | 4.15e+02 | 4.29e+02 | 5.37e+01 | 6.12e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.67e+06 | 5.76e+06 | 1.00e+06 | 1.11e+06 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **1.14e+01** | 8.42e+02 | **4.40e+02** | 4.92e+03 | **9.16e+02** | 6.25e+03 | **1.16e+03** | 5.29e+03 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.62e+03 | 5.56e+03 | 2.13e+04 | 2.99e+04 | 5.57e+05 | 2.13e+05 | 1.94e+06 | 7.98e+05 | 1.000 | T |
| CEC14_F3: Rotated Discus Function | 3.22e-01 | 2.44e+01 | 5.33e+01 | 7.69e+02 | 3.52e+02 | 9.81e+02 | 6.45e+02 | 1.01e+03 | 0.055 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.38e-03** | 2.64e-01 | **3.48e+01** | 3.52e+01 | **2.00e+01** | 2.85e+01 | **1.72e+01** | 1.37e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 9.60e-02 | 7.82e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.40e+00 | **2.00e-01** | 3.61e+00 | **1.65e+00** | 3.71e+00 | **1.71e+00** | 1.29e+00 | **1.12e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.23e-02** | 8.30e-02 | **8.24e-02** | 7.30e-01 | **9.51e-02** | 8.66e-01 | **6.07e-02** | 4.66e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.98e+00 | 2.35e+00 | 1.19e+01 | 8.96e+00 | 1.20e+01 | 1.00e+01 | 4.79e+00 | 6.12e+00 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.97e+00 | 3.98e+00 | 1.59e+01 | 1.85e+01 | 1.72e+01 | 2.04e+01 | 9.14e+00 | 1.08e+01 | 1.000 | T |

**Table A69. CEC2014, D = 10, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.01e+01 | 3.04e+01 | 2.66e+02 | 2.70e+02 | 2.80e+02 | 3.17e+02 | 1.94e+02 | 2.27e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.84e+01 | 3.68e+01 | 4.88e+02 | 3.15e+02 | 5.56e+02 | 4.80e+02 | 3.23e+02 | 4.09e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.52e-01 | 7.60e-02 | 1.06e+00 | 1.24e+00 | 1.02e+00 | 1.18e+00 | 3.10e-01 | 3.63e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.46e-01 | **8.78e-02** | 2.70e-01 | **1.59e-01** | 2.73e-01 | **1.80e-01** | 8.44e-02 | **7.17e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.46e-01 | **4.57e-02** | 3.93e-01 | **1.77e-01** | 4.42e-01 | **2.38e-01** | 2.20e-01 | **1.71e-01** | 0.007 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **5.49e-01** | 8.52e-01 | **1.41e+00** | 2.52e+00 | **1.66e+00** | 2.45e+00 | **8.68e-01** | 8.03e-01 | 0.022 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.82e+00 | **1.42e+00** | 3.00e+00 | **2.34e+00** | 2.87e+00 | **2.37e+00** | 4.86e-01 | **5.41e-01** | 0.007 | L |
| CEC14_F17: Hybrid Function 1 | **1.24e+02** | 3.89e+03 | **1.09e+03** | 1.46e+04 | **1.49e+03** | 1.45e+04 | **1.24e+03** | 6.34e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **6.78e+00** | 7.60e+03 | **3.40e+02** | 2.10e+04 | **7.35e+02** | 2.25e+04 | **8.74e+02** | 8.58e+03 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 3.27e+00 | 3.96e+00 | 9.30e+00 | 9.64e+00 | 1.16e+01 | 1.05e+01 | 7.02e+00 | 4.67e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.70e+01** | 1.59e+05 | **5.64e+03** | 1.52e+06 | **8.20e+03** | 1.96e+06 | **8.15e+03** | 1.57e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.63e+01** | 8.09e+03 | **1.87e+03** | 1.80e+04 | **5.47e+03** | 2.28e+04 | **7.07e+03** | 1.21e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.53e+00** | 5.05e+02 | **2.18e+02** | 6.37e+03 | **2.42e+02** | 6.20e+03 | **1.81e+02** | 3.57e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.99e+01 | 2.14e+01 | 2.37e+02 | 2.39e+02 | 1.53e+02 | 1.86e+02 | 1.10e+02 | 1.46e+02 | 0.241 | T |
| CEC14_F23: Composition Function 1 | 2.37e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.07e+02** | 1.87e+00 | **1.52e+01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 1.06e+02 | **1.00e+02** | 1.28e+02 | **1.15e+02** | 1.29e+02 | **1.17e+02** | 1.26e+01 | **8.76e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 1.48e+02 | 1.45e+02 | 2.01e+02 | 2.01e+02 | 1.99e+02 | 1.98e+02 | 1.23e+01 | 1.12e+01 | 0.549 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.19e-01 | 6.34e-02 | 0.469 | T |
| CEC14_F27: Composition Function 5 | 5.50e+00 | 4.69e+00 | 4.00e+02 | 3.96e+02 | 3.89e+02 | 3.66e+02 | 8.16e+01 | 7.91e+01 | 0.352 | T |
| CEC14_F28: Composition Function 6 | 3.78e+02 | 2.68e+02 | 4.09e+02 | 4.60e+02 | 4.61e+02 | 4.39e+02 | 9.49e+01 | 6.93e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.50e+06** | 4.50e+06 | **5.31e+06** | 5.80e+06 | **5.32e+06** | 5.96e+06 | **7.40e+05** | 1.02e+06 | 0.020 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.64e+00** | 7.97e+02 | **6.12e+02** | 3.78e+03 | **1.54e+03** | 1.68e+04 | **1.99e+03** | 4.22e+04 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.63e+03 | 4.76e+03 | 9.05e+03 | 2.88e+04 | 1.43e+05 | 1.65e+05 | 5.19e+05 | 5.18e+05 | 1.000 | T |
| CEC14_F3: Rotated Discus Function | 2.89e-01 | 2.95e+02 | 4.05e+02 | 1.07e+03 | 1.54e+03 | 1.54e+03 | 2.86e+03 | 1.32e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.24e-02** | 4.80e+00 | **3.48e+01** | 3.51e+01 | **2.38e+01** | 3.27e+01 | **1.59e+01** | 7.86e+00 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.02e+01** | 2.02e+01 | **2.03e+01** | 2.04e+01 | **2.03e+01** | 2.04e+01 | **8.81e-02** | 9.62e-02 | 0.007 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.43e-01 | **2.41e-01** | 4.61e+00 | **1.48e+00** | 4.43e+00 | **1.86e+00** | 1.65e+00 | **1.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.72e-02** | 1.54e-01 | **1.01e-01** | 7.79e-01 | **1.16e-01** | 1.01e+00 | **7.47e-02** | 7.23e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.98e+00 | 3.02e+00 | 1.19e+01 | 8.99e+00 | 1.29e+01 | 1.10e+01 | 6.00e+00 | 5.87e+00 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.98e+00 | 3.08e+00 | 1.84e+01 | 1.29e+01 | 1.79e+01 | 1.53e+01 | 9.54e+00 | 8.46e+00 | 1.000 | T |

**Table A70. CEC2014, D = 10, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.72e+01 | **1.23e+01** | 4.40e+02 | **2.56e+02** | 4.52e+02 | **2.72e+02** | 2.43e+02 | **2.06e+02** | 0.048 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.68e+01 | **1.04e+01** | 7.56e+02 | **2.84e+02** | 7.70e+02 | **4.07e+02** | 3.12e+02 | **3.15e+02** | 0.009 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | **1.24e-01** | 6.00e-02 | **1.10e+00** | 1.39e+00 | **9.47e-01** | 1.30e+00 | **4.74e-01** | 3.32e-01 | 0.047 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 9.54e-02 | **7.36e-02** | 3.24e-01 | **1.71e-01** | 3.60e-01 | **1.75e-01** | 1.58e-01 | **5.57e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.25e-01 | 8.16e-02 | 4.07e-01 | 2.15e-01 | 5.05e-01 | 2.98e-01 | 2.84e-01 | 2.02e-01 | 0.080 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.67e-01 | **7.64e-01** | 2.73e+00 | **2.08e+00** | 6.10e+00 | **2.16e+00** | 7.53e+00 | **8.58e-01** | 0.031 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.76e+00 | 1.54e+00 | 3.10e+00 | 2.66e+00 | 2.96e+00 | 2.66e+00 | 5.01e-01 | 3.78e-01 | 0.157 | T |
| CEC14_F17: Hybrid Function 1 | **4.51e+02** | 3.91e+03 | **1.32e+03** | 1.12e+04 | **2.58e+03** | 1.35e+04 | **5.46e+03** | 7.07e+03 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.64e+01** | 1.09e+04 | **1.55e+03** | 2.70e+04 | **5.23e+03** | 2.78e+04 | **1.29e+04** | 1.11e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 2.19e+00 | 3.38e+00 | 7.95e+00 | 9.28e+00 | 1.80e+01 | 1.08e+01 | 2.83e+01 | 6.21e+00 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.67e+03** | 2.29e+05 | **5.18e+04** | 3.29e+06 | **5.42e+04** | 4.07e+06 | **4.61e+04** | 3.43e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **4.99e+01** | 3.24e+03 | **6.00e+03** | 1.79e+04 | **9.22e+03** | 2.16e+04 | **9.74e+03** | 1.15e+04 | 0.007 | W |
| CEC14_F21: Hybrid Function 5 | **4.25e+01** | 9.02e+02 | **2.01e+02** | 5.73e+03 | **7.25e+02** | 6.66e+03 | **2.54e+03** | 4.08e+03 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 2.03e+01 | 2.07e+01 | 2.38e+02 | 2.38e+02 | 2.34e+02 | 1.49e+02 | 2.01e+02 | 1.21e+02 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 0 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.30e+02 | **2.07e+02** | 4.48e+01 | **1.52e+01** | 0.003 | L |
| CEC14_F24: Composition Function 2 | 1.23e+02 | **1.06e+02** | 1.37e+02 | **1.21e+02** | 1.46e+02 | **1.21e+02** | 2.32e+01 | **8.27e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 1.70e+02 | **1.84e+02** | 2.01e+02 | **2.01e+02** | 2.02e+02 | **2.00e+02** | 6.85e+00 | **3.23e+00** | 0.023 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.10e+02 | 2.53e+01 | 3.04e+01 | 0.853 | T |
| CEC14_F27: Composition Function 5 | 8.28e+00 | 3.06e+02 | 4.03e+02 | 4.01e+02 | 4.16e+02 | 3.78e+02 | 8.86e+01 | 4.14e+01 | 0.052 | T |
| CEC14_F28: Composition Function 6 | 3.70e+02 | 3.05e+02 | 4.52e+02 | 4.64e+02 | 4.83e+02 | 4.64e+02 | 9.98e+01 | 1.25e+02 | 0.853 | T |
| CEC14_F29: Composition Function 7 | 4.50e+06 | 4.50e+06 | 5.80e+06 | 5.94e+06 | 6.80e+06 | 6.12e+06 | 2.50e+06 | 1.13e+06 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | 5.08e+00 | 3.29e+02 | 1.20e+03 | 6.27e+03 | 2.95e+03 | 6.04e+07 | 3.35e+03 | 1.84e+08 | 0.056 | T |
| CEC14_F30: Composition Function 8 | **3.41e+03** | 5.62e+03 | **4.91e+04** | 1.06e+05 | **3.99e+05** | 1.12e+06 | **1.07e+06** | 3.89e+06 | 0.047 | W |
| CEC14_F3: Rotated Discus Function | 3.88e-05 | 1.31e+02 | 3.96e+03 | 1.96e+03 | 4.34e+03 | 3.20e+03 | 4.08e+03 | 3.59e+03 | 0.745 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.60e-03** | 7.32e-01 | **4.81e+00** | 3.51e+01 | **1.69e+01** | 2.88e+01 | **1.71e+01** | 1.53e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.01e+01 | 3.94e+00 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 1.99e+01 | 1.06e-01 | 3.01e+00 | 0.348 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.82e+00 | **2.45e-01** | 6.17e+00 | **2.35e+00** | 6.25e+00 | **2.58e+00** | 1.87e+00 | **1.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 2.46e-02 | 1.41e-01 | 1.59e-01 | 1.13e+00 | 2.44e+00 | 2.01e+00 | 8.24e+00 | 2.32e+00 | 0.080 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 4.97e+00 | 3.99e+00 | 2.24e+01 | 1.54e+01 | 2.34e+01 | 1.59e+01 | 1.29e+01 | 9.37e+00 | 0.080 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.96e+00 | 6.43e+00 | 1.99e+01 | 1.69e+01 | 2.25e+01 | 1.74e+01 | 1.07e+01 | 8.31e+00 | 0.291 | T |

**Table A71. CEC2014, D = 20, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.80e+03 | 2.07e+03 | 3.64e+03 | 3.84e+03 | 3.40e+03 | 3.71e+03 | 7.24e+02 | 6.06e+02 | 0.925 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.12e+03 | 1.75e+03 | 3.78e+03 | 3.58e+03 | 3.43e+03 | 3.57e+03 | 9.14e+02 | 6.91e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.42e+00 | 1.59e+00 | 2.23e+00 | 2.17e+00 | 2.17e+00 | 2.20e+00 | 4.07e-01 | 2.98e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.59e-01 | **1.61e-01** | 3.67e-01 | **3.01e-01** | 4.04e-01 | **3.07e-01** | 1.09e-01 | **7.45e-02** | 0.008 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.48e-01 | 1.92e-01 | 3.66e-01 | 4.20e-01 | 3.84e-01 | 4.61e-01 | 1.16e-01 | 1.71e-01 | 0.214 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.65e+00 | **7.91e+00** | 1.10e+01 | **9.44e+00** | 1.10e+01 | **9.73e+00** | 1.78e+00 | **1.12e+00** | 0.021 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.07e+00 | 6.06e+00 | 7.17e+00 | 7.15e+00 | 7.16e+00 | 7.12e+00 | 4.20e-01 | 4.77e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 2.60e+04 | 2.72e+04 | 1.52e+05 | 1.31e+05 | 1.84e+05 | 1.58e+05 | 1.24e+05 | 1.15e+05 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | **1.98e+04** | 7.12e+04 | **4.94e+04** | 1.99e+05 | **5.04e+04** | 2.09e+05 | **1.35e+04** | 8.97e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.20e+01** | 2.12e+01 | **1.70e+01** | 9.27e+01 | **1.90e+01** | 5.56e+03 | **7.29e+00** | 2.88e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.57e+05** | 1.50e+06 | **1.81e+06** | 7.61e+06 | **2.03e+06** | 8.45e+06 | **1.10e+06** | 4.29e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.40e+04** | 3.19e+04 | **5.26e+04** | 8.60e+04 | **5.69e+04** | 9.21e+04 | **2.82e+04** | 4.21e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.84e+04** | 1.10e+05 | **2.44e+05** | 7.96e+05 | **3.21e+05** | 1.17e+06 | **3.07e+05** | 1.01e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.00e+02** | 1.19e+03 | **8.18e+02** | 2.83e+03 | **8.44e+02** | 2.88e+03 | **4.62e+02** | 1.15e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.95e+02 | 1.99e+02 | 2.23e+02 | 2.23e+02 | 2.19e+02 | 2.18e+02 | 8.54e+00 | 8.05e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.15e+02 | **2.13e+02** | 2.23e+02 | **2.17e+02** | 2.22e+02 | **2.17e+02** | 3.48e+00 | **2.02e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.04e+02 | 2.03e+02 | 2.06e+02 | 2.05e+02 | 2.06e+02 | 2.05e+02 | 1.13e+00 | 1.05e+00 | 0.333 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | **1.00e+02** | 1.00e+02 | **1.00e+02** | 1.00e+02 | **1.00e+02** | 1.05e-01 | **7.20e-02** | 0.008 | L |
| CEC14_F27: Composition Function 5 | **4.01e+02** | 4.02e+02 | **4.03e+02** | 4.08e+02 | **4.04e+02** | 4.11e+02 | **3.09e+00** | 8.30e+00 | <0.001 | W |
| CEC14_F28: Composition Function 6 | **6.52e+02** | 6.60e+02 | **7.65e+02** | 8.72e+02 | **8.33e+02** | 1.02e+03 | **1.52e+02** | 4.37e+02 | 0.044 | W |
| CEC14_F29: Composition Function 7 | 5.40e+03 | 1.48e+04 | 2.82e+04 | 2.57e+04 | 3.44e+04 | 7.07e+04 | 3.01e+04 | 1.77e+05 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **6.87e+06** | 1.46e+07 | **3.30e+07** | 5.19e+07 | **3.58e+07** | 7.91e+07 | **1.89e+07** | 5.97e+07 | 0.048 | W |
| CEC14_F30: Composition Function 8 | 2.04e+05 | 2.80e+05 | 2.59e+06 | 1.30e+07 | 1.09e+07 | 2.37e+07 | 2.35e+07 | 2.76e+07 | 0.107 | T |
| CEC14_F3: Rotated Discus Function | 3.42e+03 | 2.41e+03 | 7.42e+03 | 7.71e+03 | 8.26e+03 | 8.29e+03 | 3.92e+03 | 3.72e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 3.36e+01 | 3.35e+01 | 8.78e+01 | 8.27e+01 | 9.03e+01 | 8.64e+01 | 3.16e+01 | 4.01e+01 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.06e+01 | 2.06e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 8.26e-02 | 8.10e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.83e+00 | 4.84e+00 | 6.67e+00 | 7.14e+00 | 6.87e+00 | 7.51e+00 | 1.64e+00 | 1.74e+00 | 0.961 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.11e+00** | 1.31e+00 | **1.44e+00** | 2.45e+00 | **1.48e+00** | 2.63e+00 | **2.50e-01** | 1.00e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **2.34e+01** | 4.10e+01 | **6.10e+01** | 8.68e+01 | **6.19e+01** | 8.54e+01 | **2.23e+01** | 2.54e+01 | 0.004 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **2.78e+01** | 3.43e+01 | **5.03e+01** | 9.17e+01 | **5.87e+01** | 8.42e+01 | **2.60e+01** | 2.74e+01 | 0.007 | W |

**Table A72. CEC2014, D = 20, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.15e+02 | 6.83e+02 | 2.46e+03 | 1.81e+03 | 2.24e+03 | 2.30e+03 | 1.10e+03 | 1.28e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 4.11e+02 | 6.79e+02 | 3.41e+03 | 2.26e+03 | 3.11e+03 | 2.56e+03 | 1.08e+03 | 1.20e+03 | 0.424 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.76e+00 | 1.54e+00 | 2.35e+00 | 2.18e+00 | 2.31e+00 | 2.15e+00 | 3.04e-01 | 3.34e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.30e-01 | 1.74e-01 | 3.37e-01 | 2.74e-01 | 3.54e-01 | 2.90e-01 | 8.41e-02 | 7.12e-02 | 0.087 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.97e-01 | 2.14e-01 | 3.26e-01 | 3.66e-01 | 3.45e-01 | 4.64e-01 | 9.89e-02 | 1.82e-01 | 0.074 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **2.69e+00** | 5.46e+00 | **6.19e+00** | 8.41e+00 | **6.33e+00** | 8.25e+00 | **2.79e+00** | 1.46e+00 | 0.023 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.24e+00 | **5.60e+00** | 7.26e+00 | **6.72e+00** | 7.20e+00 | **6.76e+00** | 4.29e-01 | **5.52e-01** | 0.025 | L |
| CEC14_F17: Hybrid Function 1 | **1.74e+04** | 2.49e+04 | **6.36e+04** | 1.08e+05 | **7.50e+04** | 1.22e+05 | **4.38e+04** | 6.58e+04 | 0.028 | W |
| CEC14_F18: Hybrid Function 2 | **3.05e+04** | 4.52e+04 | **4.88e+04** | 8.17e+04 | **5.09e+04** | 8.50e+04 | **1.25e+04** | 2.54e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.71e+00** | 2.18e+01 | **1.20e+01** | 3.39e+01 | **1.25e+01** | 6.48e+01 | **2.65e+00** | 6.77e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.46e+04** | 4.85e+05 | **5.45e+05** | 5.00e+06 | **5.38e+05** | 5.65e+06 | **2.89e+05** | 3.67e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.97e+03** | 3.09e+04 | **3.33e+04** | 9.92e+04 | **3.53e+04** | 1.06e+05 | **1.61e+04** | 4.35e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.83e+03** | 5.25e+04 | **2.45e+04** | 2.58e+05 | **4.93e+04** | 5.29e+05 | **6.63e+04** | 6.16e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.94e+01** | 8.07e+01 | **1.54e+02** | 1.18e+03 | **1.91e+02** | 1.42e+03 | **1.29e+02** | 1.11e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 2.10e+02 | 1.97e+02 | 2.08e+02 | 2.08e+02 | 1.44e+01 | 1.39e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.05e+02** | 2.17e+02 | **2.12e+02** | 2.17e+02 | **2.11e+02** | 2.85e+00 | **2.82e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.04e+02 | 2.05e+02 | 2.04e+02 | 1.61e+00 | 7.88e-01 | 0.341 | T |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.06e-02 | 7.39e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.72e+02 | 3.90e+02 | 4.01e+02 | 4.05e+02 | 4.09e+02 | 4.39e+02 | 3.01e+01 | 1.13e+02 | 0.056 | T |
| CEC14_F28: Composition Function 6 | 5.79e+02 | 6.03e+02 | 6.65e+02 | 7.55e+02 | 7.20e+02 | 7.69e+02 | 1.10e+02 | 1.13e+02 | 0.052 | T |
| CEC14_F29: Composition Function 7 | 2.45e+03 | 4.68e+03 | 1.21e+04 | 1.09e+04 | 1.22e+04 | 2.10e+04 | 7.43e+03 | 4.12e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **4.39e+03** | 2.55e+06 | **2.56e+04** | 4.08e+07 | **3.17e+04** | 5.33e+07 | **2.28e+04** | 5.61e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.83e+04** | 3.99e+04 | **1.46e+05** | 4.19e+05 | **2.79e+05** | 2.39e+06 | **3.14e+05** | 5.75e+06 | 0.022 | W |
| CEC14_F3: Rotated Discus Function | 1.46e+02 | 4.83e+02 | 2.73e+03 | 4.48e+03 | 3.14e+03 | 5.35e+03 | 2.63e+03 | 3.59e+03 | 0.074 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.89e+00** | 2.52e+01 | **2.45e+01** | 4.89e+01 | **3.98e+01** | 6.43e+01 | **2.91e+01** | 3.39e+01 | 0.008 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.05e+01** | 2.06e+01 | **2.07e+01** | 2.08e+01 | **2.07e+01** | 2.08e+01 | **7.66e-02** | 6.34e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.36e+00 | 2.24e+00 | 4.08e+00 | 3.59e+00 | 4.25e+00 | 4.07e+00 | 1.78e+00 | 1.61e+00 | 1.000 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.85e-02** | 1.12e+00 | **1.23e-01** | 1.59e+00 | **1.44e-01** | 1.80e+00 | **1.00e-01** | 5.91e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.02e+01 | 1.62e+01 | 2.15e+01 | 2.93e+01 | 2.62e+01 | 4.18e+01 | 1.47e+01 | 2.57e+01 | 0.131 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **1.70e+01** | 1.49e+01 | **2.72e+01** | 3.83e+01 | **2.79e+01** | 5.78e+01 | **8.94e+00** | 3.89e+01 | 0.003 | W |

**Table A73. CEC2014, D = 20, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.42e+02 | **2.77e+02** | 2.73e+03 | **1.29e+03** | 2.37e+03 | **1.42e+03** | 1.26e+03 | **8.16e+02** | 0.036 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.41e+02 | 3.03e+02 | 3.18e+03 | 1.62e+03 | 2.55e+03 | 2.31e+03 | 1.44e+03 | 1.30e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.67e+00 | 1.79e+00 | 2.36e+00 | 2.30e+00 | 2.37e+00 | 2.31e+00 | 3.06e-01 | 2.26e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.29e-01 | **1.58e-01** | 3.63e-01 | **2.87e-01** | 3.74e-01 | **2.79e-01** | 8.37e-02 | **7.21e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.70e-01** | 2.58e-01 | **3.19e-01** | 4.75e-01 | **3.54e-01** | 4.97e-01 | **1.37e-01** | 1.85e-01 | 0.013 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.51e+00** | 3.25e+00 | **4.71e+00** | 9.25e+00 | **5.78e+00** | 8.20e+00 | **3.11e+00** | 2.22e+00 | 0.039 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.95e+00 | 4.96e+00 | 7.04e+00 | 6.84e+00 | 7.06e+00 | 6.71e+00 | 5.18e-01 | 6.01e-01 | 0.364 | T |
| CEC14_F17: Hybrid Function 1 | **2.01e+04** | 3.63e+04 | **5.95e+04** | 8.50e+04 | **6.48e+04** | 1.38e+05 | **4.01e+04** | 1.23e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.02e+04** | 4.24e+04 | **4.24e+04** | 8.69e+04 | **4.60e+04** | 8.63e+04 | **1.57e+04** | 2.44e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.51e+00** | 1.36e+01 | **1.23e+01** | 2.53e+01 | **1.32e+01** | 9.73e+01 | **5.09e+00** | 1.85e+02 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.29e+04** | 8.17e+05 | **1.54e+05** | 5.11e+06 | **2.61e+05** | 4.95e+06 | **2.92e+05** | 2.87e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.31e+03** | 3.89e+04 | **1.81e+04** | 9.58e+04 | **2.02e+04** | 9.73e+04 | **1.22e+04** | 3.60e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.68e+03** | 2.94e+04 | **1.62e+04** | 3.16e+05 | **1.79e+04** | 4.50e+05 | **1.09e+04** | 5.15e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.32e+01** | 1.78e+02 | **1.21e+02** | 1.39e+03 | **2.09e+02** | 1.53e+03 | **1.89e+02** | 1.07e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 2.22e+02 | 2.22e+02 | 2.10e+02 | 2.09e+02 | 1.45e+01 | 1.42e+01 | 0.197 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.02e+02** | 2.16e+02 | **2.05e+02** | 2.92e+00 | **4.85e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.03e+02** | 2.04e+02 | **2.04e+02** | 2.05e+02 | **2.04e+02** | 1.70e+00 | **4.31e-01** | 0.003 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.27e-01 | 6.89e-02 | 0.513 | T |
| CEC14_F27: Composition Function 5 | 3.31e+02 | 3.38e+02 | 4.01e+02 | 4.05e+02 | 4.10e+02 | 3.98e+02 | 3.94e+01 | 2.08e+01 | 1.000 | T |
| CEC14_F28: Composition Function 6 | 5.80e+02 | 5.67e+02 | 7.14e+02 | 6.96e+02 | 7.38e+02 | 7.61e+02 | 1.09e+02 | 1.59e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.43e+03 | 2.40e+03 | 6.91e+03 | 5.71e+03 | 8.80e+03 | 1.01e+04 | 5.54e+03 | 8.16e+03 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **8.12e-01** | 3.25e+06 | **2.29e+01** | 4.99e+07 | **8.98e+02** | 5.23e+07 | **3.30e+03** | 3.57e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 2.40e+04 | 3.33e+04 | 7.79e+04 | 1.51e+05 | 1.09e+05 | 1.01e+06 | 9.22e+04 | 2.36e+06 | 0.084 | T |
| CEC14_F3: Rotated Discus Function | 1.19e+02 | 5.71e+02 | 1.86e+03 | 2.94e+03 | 2.88e+03 | 3.75e+03 | 2.62e+03 | 2.47e+03 | 0.508 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.30e-01** | 2.43e+01 | **2.04e+01** | 4.43e+01 | **3.05e+01** | 6.15e+01 | **2.67e+01** | 3.49e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.06e+01 | **2.07e+01** | 2.08e+01 | **2.07e+01** | 2.08e+01 | **9.60e-02** | 7.98e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 8.26e-01 | 1.87e+00 | 4.31e+00 | 3.64e+00 | 4.15e+00 | 3.56e+00 | 1.60e+00 | 1.11e+00 | 0.513 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.94e-06** | 1.02e+00 | **9.93e-03** | 1.44e+00 | **2.06e-02** | 1.67e+00 | **2.04e-02** | 5.29e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **8.95e+00** | 1.37e+01 | **1.99e+01** | 2.47e+01 | **2.13e+01** | 4.39e+01 | **6.21e+00** | 3.57e+01 | 0.042 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **1.19e+01** | 1.88e+01 | **2.54e+01** | 3.22e+01 | **2.71e+01** | 4.55e+01 | **8.92e+00** | 3.11e+01 | 0.036 | W |

**Table A74. CEC2014, D = 20, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 4.64e+01 | 3.70e+02 | 1.52e+03 | 1.37e+03 | 1.99e+03 | 1.84e+03 | 1.52e+03 | 1.14e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.34e+02 | 2.52e+02 | 3.17e+03 | 1.35e+03 | 2.48e+03 | 1.90e+03 | 1.62e+03 | 1.29e+03 | 0.948 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.69e+00 | 8.64e-01 | 2.33e+00 | 2.18e+00 | 2.33e+00 | 2.14e+00 | 3.15e-01 | 4.11e-01 | 0.875 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.02e-01 | **1.50e-01** | 3.65e-01 | **2.77e-01** | 3.90e-01 | **2.72e-01** | 1.14e-01 | **5.51e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.89e-01** | 1.90e-01 | **3.23e-01** | 5.57e-01 | **3.15e-01** | 5.00e-01 | **8.16e-02** | 2.23e-01 | 0.025 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.52e+00** | 2.76e+00 | **4.31e+00** | 7.15e+00 | **4.81e+00** | 7.11e+00 | **2.67e+00** | 2.40e+00 | 0.027 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 6.21e+00 | 5.34e+00 | 7.10e+00 | 6.79e+00 | 7.05e+00 | 6.73e+00 | 4.16e-01 | 5.09e-01 | 0.061 | T |
| CEC14_F17: Hybrid Function 1 | 2.29e+04 | 2.10e+04 | 6.26e+04 | 7.80e+04 | 6.90e+04 | 9.48e+04 | 4.25e+04 | 1.02e+05 | 0.875 | T |
| CEC14_F18: Hybrid Function 2 | **1.74e+04** | 3.19e+04 | **4.02e+04** | 7.11e+04 | **4.17e+04** | 7.06e+04 | **1.24e+04** | 2.12e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.47e+00** | 1.27e+01 | **1.15e+01** | 2.32e+01 | **1.17e+01** | 2.79e+01 | **2.65e+00** | 1.59e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.83e+04** | 6.43e+05 | **1.72e+05** | 3.29e+06 | **1.97e+05** | 4.02e+06 | **1.57e+05** | 2.73e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.15e+03** | 3.34e+04 | **1.43e+04** | 9.86e+04 | **1.68e+04** | 1.02e+05 | **1.22e+04** | 4.26e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.95e+03** | 5.81e+04 | **1.10e+04** | 3.85e+05 | **1.17e+04** | 4.78e+05 | **7.04e+03** | 3.60e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.91e+01** | 1.66e+02 | **1.61e+02** | 5.53e+02 | **2.27e+02** | 8.99e+02 | **2.00e+02** | 7.86e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 2.05e+02 | 2.02e+02 | 1.44e+01 | 1.33e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.00e+02** | 2.16e+02 | **2.00e+02** | 3.04e+00 | **2.69e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.03e+02** | 2.06e+02 | **2.04e+02** | 2.05e+02 | **2.04e+02** | 1.59e+00 | **6.01e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.87e-02 | 6.35e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.10e+02 | 3.30e+02 | 4.01e+02 | 3.67e+02 | 4.06e+02 | 3.83e+02 | 4.63e+01 | 3.87e+01 | 0.341 | T |
| CEC14_F28: Composition Function 6 | 5.93e+02 | 6.12e+02 | 7.56e+02 | 7.48e+02 | 7.66e+02 | 7.95e+02 | 1.03e+02 | 1.59e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.69e+03 | 1.87e+03 | 6.90e+03 | 6.04e+03 | 8.26e+03 | 1.47e+04 | 5.44e+03 | 3.00e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **7.26e-08** | 1.64e+06 | **4.59e-06** | 4.26e+07 | **2.75e-05** | 8.60e+07 | **5.72e-05** | 1.02e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | 1.44e+04 | 1.45e+04 | 7.55e+04 | 1.52e+05 | 1.62e+05 | 1.62e+06 | 3.45e+05 | 4.59e+06 | 0.167 | T |
| CEC14_F3: Rotated Discus Function | 9.37e+00 | 6.26e+02 | 1.84e+03 | 3.54e+03 | 2.18e+03 | 3.85e+03 | 1.94e+03 | 2.34e+03 | 0.174 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.86e-02** | 2.37e+01 | **1.80e+01** | 4.11e+01 | **1.83e+01** | 4.57e+01 | **1.27e+01** | 1.82e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.07e+01 | **2.06e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.08e-01** | 6.62e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.14e+00 | 1.62e+00 | 4.24e+00 | 3.68e+00 | 4.57e+00 | 3.93e+00 | 1.60e+00 | 1.30e+00 | 0.600 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.02e+00 | **1.23e-02** | 1.43e+00 | **1.85e-02** | 1.70e+00 | **1.77e-02** | 9.11e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 8.95e+00 | 1.18e+01 | 2.44e+01 | 2.75e+01 | 2.51e+01 | 3.67e+01 | 1.04e+01 | 2.67e+01 | 0.341 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | **1.39e+01** | 1.53e+01 | **2.39e+01** | 3.30e+01 | **2.61e+01** | 4.81e+01 | **9.75e+00** | 3.54e+01 | 0.038 | W |

**Table A75. CEC2014, D = 20, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.66e+01 | 3.88e+02 | 7.07e+02 | 1.02e+03 | 9.82e+02 | 1.38e+03 | 9.35e+02 | 1.03e+03 | 0.128 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.70e+02 | 2.05e+02 | 1.15e+03 | 1.29e+03 | 1.60e+03 | 1.63e+03 | 1.21e+03 | 1.15e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.64e+00 | 1.46e+00 | 2.35e+00 | 2.24e+00 | 2.35e+00 | 2.27e+00 | 3.36e-01 | 3.20e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.92e-01 | **1.27e-01** | 3.72e-01 | **2.90e-01** | 3.70e-01 | **2.74e-01** | 1.01e-01 | **6.99e-02** | 0.004 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.17e-01 | 1.66e-01 | 3.12e-01 | 4.03e-01 | 3.36e-01 | 4.52e-01 | 9.86e-02 | 2.17e-01 | 0.279 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.24e+00** | 3.47e+00 | **3.84e+00** | 8.27e+00 | **5.11e+00** | 8.16e+00 | **3.18e+00** | 2.19e+00 | 0.004 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.64e+00 | 5.23e+00 | 6.67e+00 | 6.67e+00 | 6.62e+00 | 6.53e+00 | 6.94e-01 | 5.04e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.80e+04** | 2.38e+04 | **4.90e+04** | 8.60e+04 | **5.24e+04** | 1.18e+05 | **2.31e+04** | 1.45e+05 | 0.004 | W |
| CEC14_F18: Hybrid Function 2 | **1.72e+04** | 4.34e+04 | **4.28e+04** | 7.13e+04 | **4.43e+04** | 7.40e+04 | **1.55e+04** | 2.09e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **5.74e+00** | 1.39e+01 | **1.25e+01** | 2.02e+01 | **1.30e+01** | 4.54e+01 | **4.54e+00** | 6.36e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.98e+03** | 4.24e+05 | **6.60e+04** | 4.45e+06 | **9.18e+04** | 4.67e+06 | **7.07e+04** | 2.68e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.42e+03** | 3.89e+04 | **1.16e+04** | 9.20e+04 | **1.26e+04** | 9.58e+04 | **8.81e+03** | 3.24e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.60e+03** | 3.22e+04 | **1.04e+04** | 2.04e+05 | **1.21e+04** | 3.74e+05 | **9.60e+03** | 5.62e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.49e+01** | 1.33e+02 | **7.17e+01** | 7.33e+02 | **1.57e+02** | 9.46e+02 | **1.64e+02** | 7.61e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 2.07e+02 | 2.04e+02 | 1.46e+01 | 1.40e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.12e+02 | **2.00e+02** | 2.20e+02 | **2.00e+02** | 2.18e+02 | **2.01e+02** | 3.72e+00 | **2.72e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.04e+02 | **2.03e+02** | 2.06e+02 | **2.03e+02** | 2.55e+00 | **5.15e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.35e-02 | 6.86e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.49e+02 | **3.23e+02** | 4.27e+02 | **3.82e+02** | 4.34e+02 | **3.75e+02** | 5.07e+01 | **3.00e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.14e+02 | 5.73e+02 | 8.05e+02 | 7.19e+02 | 8.18e+02 | 7.92e+02 | 1.15e+02 | 1.88e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **1.20e+03** | 2.27e+03 | **5.93e+03** | 1.10e+04 | **6.77e+03** | 3.70e+04 | **4.01e+03** | 9.53e+04 | 0.019 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 1.38e+06 | **0** | 4.93e+07 | **0** | 5.01e+07 | **0** | 3.93e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.03e+04** | 1.25e+04 | **5.35e+04** | 1.80e+05 | **2.89e+05** | 1.79e+06 | **1.05e+06** | 3.98e+06 | 0.002 | W |
| CEC14_F3: Rotated Discus Function | **2.72e+00** | 8.14e+02 | **2.25e+02** | 3.21e+03 | **5.16e+02** | 3.66e+03 | **6.92e+02** | 2.23e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.35e-03** | 2.19e+01 | **1.60e+01** | 4.26e+01 | **1.30e+01** | 5.32e+01 | **9.56e+00** | 3.07e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.06e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.10e-01** | 6.59e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.45e+00 | **1.69e+00** | 4.95e+00 | **3.19e+00** | 5.46e+00 | **3.35e+00** | 1.95e+00 | **1.26e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 7.83e-01 | **1.72e-02** | 1.72e+00 | **2.71e-02** | 1.73e+00 | **2.78e-02** | 6.01e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.79e+01 | 1.31e+01 | 3.28e+01 | 2.48e+01 | 3.39e+01 | 3.69e+01 | 1.31e+01 | 3.01e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.79e+01 | 1.40e+01 | 2.89e+01 | 2.67e+01 | 3.03e+01 | 3.67e+01 | 7.89e+00 | 2.65e+01 | 1.000 | T |

**Table A76. CEC2014, D = 20, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.50e+02 | 3.90e+02 | 9.41e+02 | 1.03e+03 | 1.21e+03 | 1.49e+03 | 1.11e+03 | 1.15e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.49e+02 | 1.85e+02 | 1.16e+03 | 1.16e+03 | 1.86e+03 | 1.42e+03 | 1.45e+03 | 9.60e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.50e+00 | 1.37e-01 | 2.34e+00 | 2.18e+00 | 2.31e+00 | 2.08e+00 | 3.31e-01 | 5.83e-01 | 0.445 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.41e-01 | 1.85e-01 | 3.72e-01 | 2.84e-01 | 3.61e-01 | 2.92e-01 | 8.63e-02 | 7.77e-02 | 0.069 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.96e-01 | 1.68e-01 | 3.42e-01 | 3.21e-01 | 3.80e-01 | 4.24e-01 | 1.60e-01 | 2.18e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **2.30e+00** | 2.94e+00 | **3.79e+00** | 7.92e+00 | **4.32e+00** | 7.30e+00 | **2.01e+00** | 2.22e+00 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.93e+00 | 5.38e+00 | 6.76e+00 | 6.68e+00 | 6.68e+00 | 6.69e+00 | 5.77e-01 | 5.42e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.42e+04** | 2.11e+04 | **3.87e+04** | 9.47e+04 | **4.44e+04** | 1.20e+05 | **2.49e+04** | 9.46e+04 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.83e+04** | 4.06e+04 | **4.05e+04** | 7.33e+04 | **3.94e+04** | 7.83e+04 | **1.22e+04** | 2.54e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.54e+00** | 1.36e+01 | **1.12e+01** | 2.09e+01 | **1.24e+01** | 3.84e+01 | **3.81e+00** | 5.30e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.14e+03** | 4.78e+05 | **4.70e+04** | 3.37e+06 | **7.09e+04** | 3.78e+06 | **6.76e+04** | 3.31e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.55e+02** | 3.37e+04 | **7.44e+03** | 8.87e+04 | **1.06e+04** | 9.32e+04 | **8.67e+03** | 3.38e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.24e+03** | 3.17e+04 | **7.50e+03** | 3.04e+05 | **1.01e+04** | 6.10e+05 | **6.59e+03** | 6.98e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.34e+01** | 5.28e+01 | **3.94e+01** | 8.30e+02 | **1.30e+02** | 9.72e+02 | **1.78e+02** | 8.67e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.95e+02 | 2.03e+02 | 2.04e+02 | 1.38e+01 | 1.37e+01 | 0.445 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.15e+02 | **2.00e+02** | 2.17e+02 | **2.01e+02** | 3.53e+00 | **3.95e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.02e+02** | 2.05e+02 | **2.04e+02** | 2.06e+02 | **2.04e+02** | 1.90e+00 | **6.02e-01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e-01 | 6.74e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 3.49e+02 | **3.23e+02** | 4.09e+02 | **3.63e+02** | 4.15e+02 | **3.70e+02** | 3.43e+01 | **2.89e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.52e+02 | 5.90e+02 | 7.56e+02 | 7.04e+02 | 7.89e+02 | 7.55e+02 | 1.05e+02 | 1.14e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.42e+03 | 2.06e+03 | 6.77e+03 | 4.98e+03 | 7.86e+03 | 1.45e+04 | 5.10e+03 | 3.58e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 7.71e+05 | **0** | 4.70e+07 | **0** | 6.11e+07 | **0** | 4.64e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.77e+04** | 4.26e+04 | **4.52e+04** | 1.42e+05 | **5.80e+04** | 6.71e+05 | **3.93e+04** | 1.46e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.12e+00** | 4.29e+02 | **3.59e+02** | 3.66e+03 | **8.63e+02** | 4.08e+03 | **1.03e+03** | 2.46e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.98e-04** | 1.55e+01 | **1.60e+01** | 5.24e+01 | **1.85e+01** | 6.74e+01 | **1.88e+01** | 3.88e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.07e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **9.64e-02** | 7.16e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.53e+00 | **1.57e+00** | 6.03e+00 | **3.54e+00** | 6.42e+00 | **3.67e+00** | 2.03e+00 | **1.42e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 8.31e-01 | **1.23e-02** | 1.53e+00 | **2.09e-02** | 1.80e+00 | **2.44e-02** | 7.17e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.19e+01 | 1.51e+01 | 2.94e+01 | 2.99e+01 | 3.09e+01 | 3.93e+01 | 1.15e+01 | 2.53e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.89e+01 | 7.86e+00 | 3.48e+01 | 2.93e+01 | 3.68e+01 | 4.80e+01 | 1.54e+01 | 3.74e+01 | 1.000 | T |

**Table A77. CEC2014, D = 20, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **4.42e+01** | 4.75e+02 | **6.15e+02** | 1.16e+03 | **7.29e+02** | 1.37e+03 | **6.31e+02** | 1.00e+03 | 0.017 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.08e+02 | 4.97e+02 | 1.17e+03 | 1.11e+03 | 1.31e+03 | 1.53e+03 | 7.83e+02 | 1.13e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.88e-02 | 4.30e-01 | 2.23e+00 | 2.14e+00 | 2.20e+00 | 2.05e+00 | 5.88e-01 | 4.51e-01 | 0.944 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.96e-01 | **1.84e-01** | 3.69e-01 | **2.85e-01** | 3.92e-01 | **2.87e-01** | 1.11e-01 | **6.95e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.03e-01** | 1.89e-01 | **3.04e-01** | 5.95e-01 | **3.30e-01** | 5.30e-01 | **1.28e-01** | 1.83e-01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.84e+00 | 2.08e+00 | 6.33e+00 | 4.93e+00 | 6.82e+00 | 6.35e+00 | 3.46e+00 | 3.34e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | **5.18e+00** | 5.81e+00 | **6.29e+00** | 6.94e+00 | **6.25e+00** | 6.86e+00 | **6.09e-01** | 5.72e-01 | 0.006 | W |
| CEC14_F17: Hybrid Function 1 | **5.69e+03** | 3.35e+04 | **4.45e+04** | 7.30e+04 | **4.68e+04** | 8.77e+04 | **2.96e+04** | 4.29e+04 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.90e+04** | 2.12e+04 | **3.89e+04** | 8.14e+04 | **4.19e+04** | 8.26e+04 | **1.63e+04** | 2.57e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.51e+00** | 1.16e+01 | **1.11e+01** | 2.17e+01 | **1.19e+01** | 3.93e+01 | **2.91e+00** | 5.20e+01 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.12e+03** | 4.27e+05 | **6.60e+04** | 5.63e+06 | **9.13e+04** | 6.23e+06 | **8.88e+04** | 4.68e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.97e+02** | 3.40e+04 | **4.70e+03** | 1.11e+05 | **6.11e+03** | 1.15e+05 | **6.76e+03** | 4.27e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.16e+03** | 2.96e+04 | **7.31e+03** | 4.79e+05 | **8.80e+03** | 7.49e+05 | **5.43e+03** | 8.81e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.45e+01** | 8.75e+01 | **5.29e+01** | 5.95e+02 | **1.16e+02** | 8.65e+02 | **1.18e+02** | 8.93e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 2.22e+02 | 2.09e+02 | 2.09e+02 | 2.08e+02 | 1.46e+01 | 1.44e+01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.12e+02 | **2.00e+02** | 2.16e+02 | **2.00e+02** | 2.18e+02 | **2.00e+02** | 4.70e+00 | **1.24e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.07e+02 | **2.04e+02** | 2.07e+02 | **2.04e+02** | 2.70e+00 | **1.05e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.19e-01 | 2.03e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.00e+02 | **3.23e+02** | 4.49e+02 | **3.86e+02** | 4.65e+02 | **3.78e+02** | 5.59e+01 | **3.77e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 6.34e+02 | 6.26e+02 | 8.20e+02 | 7.87e+02 | 8.45e+02 | 8.23e+02 | 1.51e+02 | 1.76e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | 1.98e+03 | 1.37e+03 | 5.44e+03 | 5.17e+03 | 1.71e+04 | 1.81e+04 | 5.65e+04 | 5.66e+04 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 1.25e+06 | **0** | 6.89e+07 | **0** | 6.73e+07 | **0** | 4.30e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.14e+04** | 2.76e+04 | **2.67e+04** | 1.36e+05 | **5.90e+04** | 7.00e+05 | **1.28e+05** | 1.81e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.12e+00** | 3.98e+02 | **5.22e+02** | 3.72e+03 | **1.14e+03** | 4.16e+03 | **2.04e+03** | 3.04e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.58e-06** | 2.05e+01 | **1.51e+01** | 4.68e+01 | **1.22e+01** | 5.40e+01 | **7.56e+00** | 2.83e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.06e+01** | 2.08e+01 | **1.24e-01** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.20e+00 | **1.87e+00** | 6.62e+00 | **3.80e+00** | 6.73e+00 | **4.35e+00** | 2.23e+00 | **1.65e+00** | 0.002 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 6.47e-01 | **2.34e-02** | 1.59e+00 | **2.47e-02** | 1.72e+00 | **1.84e-02** | 7.98e-01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.29e+01 | 1.80e+01 | 3.38e+01 | 3.27e+01 | 3.93e+01 | 4.13e+01 | 1.55e+01 | 2.27e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.79e+01 | 1.92e+01 | 3.93e+01 | 3.29e+01 | 4.04e+01 | 4.32e+01 | 1.25e+01 | 2.84e+01 | 1.000 | T |

**Table A78. CEC2014, D = 20, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **2.38e+02** | 1.92e+02 | **7.91e+02** | 1.05e+03 | **8.19e+02** | 1.21e+03 | **3.83e+02** | 6.35e+02 | 0.048 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.21e+02 | 2.78e+02 | 1.19e+03 | 1.18e+03 | 1.26e+03 | 1.50e+03 | 6.52e+02 | 1.07e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.45e-02 | 7.56e-02 | 2.20e+00 | 2.19e+00 | 2.16e+00 | 1.97e+00 | 5.25e-01 | 7.79e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.71e-01 | **1.86e-01** | 3.47e-01 | **2.98e-01** | 3.79e-01 | **2.93e-01** | 1.53e-01 | **5.79e-02** | 0.048 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.33e-01 | 2.23e-01 | 3.25e-01 | 4.40e-01 | 4.05e-01 | 4.78e-01 | 2.04e-01 | 2.17e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.50e+00 | 2.96e+00 | 6.99e+00 | 8.60e+00 | 8.01e+00 | 7.78e+00 | 4.53e+00 | 2.52e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.06e+00 | 4.92e+00 | 6.59e+00 | 6.87e+00 | 6.49e+00 | 6.67e+00 | 7.30e-01 | 6.24e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.66e+04** | 2.38e+04 | **3.53e+04** | 8.25e+04 | **5.46e+04** | 1.09e+05 | **3.72e+04** | 6.88e+04 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.75e+04** | 3.23e+04 | **4.15e+04** | 8.53e+04 | **4.31e+04** | 8.34e+04 | **1.72e+04** | 2.13e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **7.43e+00** | 1.24e+01 | **1.16e+01** | 1.91e+01 | **1.35e+01** | 5.44e+01 | **5.81e+00** | 1.03e+02 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.40e+03** | 3.11e+05 | **4.38e+04** | 6.59e+06 | **9.56e+04** | 6.67e+06 | **1.38e+05** | 4.62e+06 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.41e+02** | 4.73e+04 | **1.80e+03** | 1.00e+05 | **3.49e+03** | 9.74e+04 | **4.84e+03** | 2.63e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.38e+03** | 1.53e+04 | **6.39e+03** | 5.22e+05 | **8.23e+03** | 7.01e+05 | **5.73e+03** | 6.98e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.42e+01** | 1.34e+02 | **6.49e+01** | 1.08e+03 | **1.60e+02** | 1.20e+03 | **1.80e+02** | 8.28e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.96e+02 | 2.04e+02 | 2.05e+02 | 1.41e+01 | 1.39e+01 | 0.211 | T |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 5.66e+00 | **8.09e-03** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.02e+02 | **2.03e+02** | 2.06e+02 | **2.04e+02** | 2.06e+02 | **2.04e+02** | 2.69e+00 | **7.13e-01** | 0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.37e-01 | 2.53e+01 | 0.559 | T |
| CEC14_F27: Composition Function 5 | 3.56e+02 | **3.24e+02** | 4.89e+02 | **3.78e+02** | 4.83e+02 | **3.76e+02** | 7.16e+01 | **3.60e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 5.94e+02 | 6.07e+02 | 8.77e+02 | 8.71e+02 | 8.79e+02 | 8.52e+02 | 1.34e+02 | 1.32e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **1.35e+03** | 2.16e+03 | **4.86e+03** | 1.11e+04 | **6.38e+03** | 3.97e+04 | **5.21e+03** | 7.92e+04 | 0.017 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 8.84e+05 | **0** | 6.59e+07 | **0** | 7.26e+07 | **0** | 5.31e+07 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.02e+04** | 1.98e+04 | **2.94e+04** | 1.73e+05 | **4.82e+04** | 6.95e+05 | **5.69e+04** | 1.68e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **7.50e+00** | 1.26e+03 | **5.06e+02** | 4.69e+03 | **1.38e+03** | 4.99e+03 | **1.98e+03** | 2.32e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.73e-02** | 1.57e+01 | **1.53e+01** | 5.06e+01 | **1.30e+01** | 6.17e+01 | **7.33e+00** | 2.99e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.04e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **8.66e-02** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.57e+00 | **2.13e+00** | 7.32e+00 | **4.22e+00** | 7.67e+00 | **4.58e+00** | 2.55e+00 | **1.32e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 6.96e-01 | **3.08e-02** | 1.78e+00 | **5.24e-02** | 2.01e+00 | **5.43e-02** | 1.03e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.69e+01 | 1.12e+01 | 3.94e+01 | 2.97e+01 | 4.14e+01 | 3.50e+01 | 1.37e+01 | 1.87e+01 | 0.185 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.39e+01 | 1.95e+01 | 4.48e+01 | 3.67e+01 | 4.78e+01 | 4.34e+01 | 1.68e+01 | 2.44e+01 | 1.000 | T |

**Table A79. CEC2014, D = 20, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.55e+02 | 2.85e+02 | 1.14e+03 | 1.02e+03 | 1.13e+03 | 1.32e+03 | 4.07e+02 | 9.69e+02 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.02e+02 | 1.97e+02 | 1.63e+03 | 9.94e+02 | 1.69e+03 | 1.21e+03 | 6.73e+02 | 8.26e+02 | 0.087 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.64e-01 | 1.75e-01 | 2.14e+00 | 2.07e+00 | 1.99e+00 | 2.05e+00 | 6.34e-01 | 4.62e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.86e-01 | **1.67e-01** | 4.30e-01 | **3.11e-01** | 4.59e-01 | **3.14e-01** | 1.30e-01 | **8.03e-02** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.74e-01 | 1.78e-01 | 3.37e-01 | 3.76e-01 | 3.75e-01 | 4.77e-01 | 1.91e-01 | 2.20e-01 | 0.776 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.19e+00 | 3.01e+00 | 1.02e+01 | 8.90e+00 | 1.26e+01 | 9.77e+00 | 6.50e+00 | 7.52e+00 | 0.198 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.64e+00 | 3.63e+00 | 6.85e+00 | 6.59e+00 | 6.79e+00 | 6.44e+00 | 5.72e-01 | 7.85e-01 | 0.776 | T |
| CEC14_F17: Hybrid Function 1 | **2.13e+04** | 2.66e+04 | **4.05e+04** | 8.97e+04 | **5.68e+04** | 1.39e+05 | **3.71e+04** | 1.31e+05 | 0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.49e+04** | 3.49e+04 | **4.41e+04** | 8.60e+04 | **4.56e+04** | 8.43e+04 | **1.37e+04** | 2.99e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **6.31e+00** | 1.11e+01 | **1.13e+01** | 2.01e+01 | **1.22e+01** | 4.62e+02 | **3.63e+00** | 2.33e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.33e+04** | 6.92e+05 | **6.57e+04** | 6.86e+06 | **9.92e+04** | 9.05e+06 | **8.27e+04** | 1.07e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.48e+02** | 4.31e+04 | **1.43e+03** | 9.33e+04 | **2.50e+03** | 9.54e+04 | **3.17e+03** | 2.88e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.62e+03** | 1.90e+04 | **7.78e+03** | 2.88e+05 | **9.38e+03** | 6.42e+05 | **7.11e+03** | 6.64e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.43e+01** | 2.26e+02 | **6.17e+01** | 8.62e+02 | **1.56e+02** | 1.29e+03 | **1.55e+02** | 1.14e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 2.22e+02 | **2.01e+02** | 2.11e+02 | **1.30e+01** | 1.37e+01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.13e+02 | **2.00e+02** | 2.24e+02 | **2.00e+02** | 2.23e+02 | **2.00e+02** | 3.98e+00 | **1.07e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.03e+02 | **2.00e+02** | 2.07e+02 | **2.04e+02** | 2.07e+02 | **2.04e+02** | 2.81e+00 | **1.15e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.50e-01 | 3.83e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.01e+02 | **3.44e+02** | 5.28e+02 | **4.01e+02** | 5.40e+02 | **4.00e+02** | 7.71e+01 | **3.48e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 7.40e+02 | 5.91e+02 | 9.00e+02 | 8.83e+02 | 9.24e+02 | 8.93e+02 | 1.33e+02 | 1.98e+02 | 0.776 | T |
| CEC14_F29: Composition Function 7 | **8.43e+02** | 2.77e+03 | **4.91e+03** | 1.09e+04 | **5.84e+03** | 6.79e+05 | **4.40e+03** | 3.33e+06 | 0.022 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 3.10e+06 | **0** | 7.01e+07 | **0** | 1.38e+08 | **0** | 2.12e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **9.71e+03** | 2.33e+04 | **2.15e+04** | 2.05e+05 | **3.24e+04** | 2.32e+06 | **2.83e+04** | 6.04e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.00e+01** | 2.07e+03 | **1.51e+03** | 6.38e+03 | **1.67e+03** | 7.34e+03 | **1.36e+03** | 3.68e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.31e-02** | 1.61e+01 | **1.43e+01** | 6.94e+01 | **1.04e+01** | 9.02e+01 | **7.37e+00** | 5.62e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **9.56e-02** | 6.86e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 6.86e+00 | **1.88e+00** | 9.80e+00 | **4.23e+00** | 1.03e+01 | **4.32e+00** | 1.92e+00 | **1.52e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 5.20e-01 | **7.50e-02** | 1.60e+00 | **1.84e-01** | 1.90e+00 | **2.59e-01** | 1.01e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.51e+01 | 1.34e+01 | 5.17e+01 | 3.35e+01 | 5.32e+01 | 4.07e+01 | 1.72e+01 | 2.01e+01 | 0.087 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.18e+01 | 2.00e+01 | 6.12e+01 | 3.87e+01 | 5.98e+01 | 4.79e+01 | 1.53e+01 | 2.79e+01 | 0.424 | T |

**Table A80. CEC2014, D = 20, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.32e+02 | 2.95e+02 | 1.48e+03 | 1.36e+03 | 1.59e+03 | 1.24e+03 | 5.65e+02 | 4.92e+02 | 0.236 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.56e+02 | **4.26e+02** | 1.74e+03 | **1.17e+03** | 1.77e+03 | **1.17e+03** | 6.29e+02 | **4.36e+02** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.85e-02 | 9.75e-02 | 1.67e+00 | 2.19e+00 | 1.44e+00 | 2.03e+00 | 1.04e+00 | 5.94e-01 | 0.096 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 1.99e-01 | **1.30e-01** | 4.64e-01 | **3.50e-01** | 4.76e-01 | **3.58e-01** | 1.65e-01 | **1.49e-01** | 0.020 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.57e-01 | 1.57e-01 | 3.21e-01 | 3.58e-01 | 4.38e-01 | 1.45e+00 | 2.67e-01 | 3.78e+00 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.87e+00 | **2.01e+00** | 5.12e+01 | **1.08e+01** | 1.48e+02 | **1.83e+01** | 3.93e+02 | **2.36e+01** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 5.29e+00 | 5.28e+00 | 7.25e+00 | 6.87e+00 | 7.11e+00 | 6.78e+00 | 7.59e-01 | 5.80e-01 | 0.457 | T |
| CEC14_F17: Hybrid Function 1 | **1.42e+04** | 2.96e+04 | **4.46e+04** | 7.87e+04 | **5.75e+04** | 1.27e+05 | **4.19e+04** | 1.24e+05 | 0.022 | W |
| CEC14_F18: Hybrid Function 2 | 2.41e+04 | 3.02e+04 | 5.80e+04 | 7.42e+04 | 6.24e+04 | 7.59e+04 | 2.11e+04 | 2.78e+04 | 0.125 | T |
| CEC14_F19: Hybrid Function 3 | **9.11e+00** | 1.10e+01 | **1.37e+01** | 1.83e+01 | **1.47e+01** | 7.12e+03 | **4.92e+00** | 3.86e+04 | 0.008 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.59e+03** | 2.42e+06 | **3.16e+05** | 9.53e+06 | **5.09e+05** | 1.75e+07 | **5.43e+05** | 1.85e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.30e+02** | 2.54e+04 | **4.85e+03** | 9.00e+04 | **7.28e+03** | 8.90e+04 | **7.09e+03** | 3.04e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.85e+03** | 3.49e+04 | **1.01e+04** | 9.22e+05 | **1.44e+04** | 1.31e+06 | **1.07e+04** | 1.73e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.66e+01** | 1.60e+02 | **4.71e+02** | 1.19e+03 | **5.79e+02** | 1.31e+03 | **4.83e+02** | 7.53e+02 | 0.003 | W |
| CEC14_F23: Composition Function 1 | **1.93e+02** | 1.93e+02 | **1.93e+02** | 2.22e+02 | **2.00e+02** | 2.14e+02 | **1.24e+01** | 1.24e+01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 1.70e+02 | **2.00e+02** | 2.25e+02 | **2.00e+02** | 2.26e+02 | **2.01e+02** | 1.60e+01 | **2.69e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.04e+02 | **2.00e+02** | 2.08e+02 | **2.04e+02** | 2.09e+02 | **2.04e+02** | 4.03e+00 | **2.27e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.04e+02 | 1.20e+02 | 1.81e+01 | 4.05e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.01e+02 | **3.50e+02** | 6.88e+02 | **4.49e+02** | 6.78e+02 | **4.48e+02** | 1.21e+02 | **6.13e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 7.05e+02 | 7.26e+02 | 1.03e+03 | 9.85e+02 | 1.15e+03 | 1.05e+03 | 3.47e+02 | 2.58e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **1.37e+03** | 2.03e+03 | **5.72e+03** | 2.29e+04 | **9.25e+04** | 1.43e+06 | **4.41e+05** | 3.80e+06 | 0.002 | W |
| CEC14_F2: Rotated Bent Cigar Function | **0** | 4.05e+06 | **0** | 1.25e+08 | **7.64e+07** | 4.50e+08 | **4.18e+08** | 7.26e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.03e+04** | 4.63e+04 | **3.43e+04** | 6.32e+05 | **1.09e+05** | 4.40e+06 | **2.61e+05** | 9.04e+06 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.27e+01** | 2.11e+03 | **3.73e+03** | 9.03e+03 | **5.42e+03** | 9.80e+03 | **5.06e+03** | 4.41e+03 | 0.010 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.75e-02** | 1.48e+01 | **1.61e+01** | 9.99e+01 | **2.17e+01** | 2.20e+02 | **1.64e+01** | 4.09e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.03e+01** | 2.06e+01 | **2.05e+01** | 2.08e+01 | **2.05e+01** | 2.08e+01 | **1.21e-01** | 6.83e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.43e+00 | **3.19e+00** | 1.27e+01 | **6.38e+00** | 1.32e+01 | **6.39e+00** | 2.31e+00 | **1.62e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.62e-01 | **1.35e-01** | 3.27e+00 | **2.57e+00** | 8.40e+00 | **9.19e+00** | 1.57e+01 | 0.004 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.29e+01 | **2.08e+01** | 6.96e+01 | **4.66e+01** | 7.19e+01 | **4.81e+01** | 2.64e+01 | **1.89e+01** | 0.016 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.89e+01 | **2.52e+01** | 6.72e+01 | **4.84e+01** | 7.29e+01 | **4.94e+01** | 2.35e+01 | **1.84e+01** | <0.001 | L |

**Table A81. CEC2014, D = 30, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.93e+03 | 3.97e+03 | 6.09e+03 | 6.68e+03 | 5.93e+03 | 6.45e+03 | 9.32e+02 | 8.85e+02 | 0.576 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 4.87e+03 | 5.52e+03 | 7.20e+03 | 7.17e+03 | 7.04e+03 | 7.07e+03 | 6.39e+02 | 5.44e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.30e+00 | 2.29e+00 | 2.90e+00 | 3.00e+00 | 2.92e+00 | 2.99e+00 | 3.13e-01 | 3.13e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.86e-01 | 3.08e-01 | 4.90e-01 | 4.68e-01 | 4.83e-01 | 4.61e-01 | 8.94e-02 | 8.39e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.16e-01 | 2.39e-01 | 3.54e-01 | 3.62e-01 | 4.03e-01 | 4.42e-01 | 1.72e-01 | 2.15e-01 | 1.000 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.16e+01 | **1.77e+01** | 4.24e+01 | **2.49e+01** | 5.01e+01 | **3.12e+01** | 2.38e+01 | **1.34e+01** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.16e+01 | 1.09e+01 | 1.24e+01 | 1.22e+01 | 1.24e+01 | 1.23e+01 | 3.66e-01 | 5.75e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.06e+05** | 2.03e+05 | **6.91e+05** | 1.25e+06 | **1.12e+06** | 1.60e+06 | **1.16e+06** | 1.21e+06 | 0.045 | W |
| CEC14_F18: Hybrid Function 2 | **4.47e+04** | 4.21e+05 | **7.04e+04** | 9.37e+05 | **7.28e+04** | 1.04e+06 | **1.92e+04** | 4.13e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.66e+01** | 2.46e+02 | **1.45e+02** | 2.10e+03 | **3.58e+03** | 1.73e+04 | **1.22e+04** | 5.22e+04 | 0.040 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 2.07e+07 | 1.93e+07 | 4.90e+07 | 5.11e+07 | 5.31e+07 | 5.84e+07 | 1.83e+07 | 3.09e+07 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | **6.91e+04** | 5.78e+04 | **1.04e+05** | 1.27e+05 | **1.08e+05** | 1.17e+06 | **2.65e+04** | 4.24e+06 | 0.006 | W |
| CEC14_F21: Hybrid Function 5 | **6.03e+04** | 1.09e+05 | **4.97e+05** | 1.00e+06 | **6.02e+05** | 1.52e+06 | **6.68e+05** | 1.73e+06 | 0.026 | W |
| CEC14_F22: Hybrid Function 6 | **1.22e+03** | 1.92e+03 | **2.28e+03** | 3.71e+03 | **2.40e+03** | 3.64e+03 | **6.28e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.36e+02 | 2.42e+02 | 2.48e+02 | 2.47e+02 | 2.48e+02 | 2.47e+02 | 4.30e+00 | 2.87e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.42e+02 | 2.43e+02 | 2.53e+02 | 2.51e+02 | 2.53e+02 | 2.51e+02 | 4.55e+00 | 3.79e+00 | 0.279 | T |
| CEC14_F25: Composition Function 3 | 2.20e+02 | **2.15e+02** | 2.25e+02 | **2.22e+02** | 2.26e+02 | **2.22e+02** | 3.57e+00 | **4.02e+00** | 0.033 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.69e-01 | 1.02e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.24e+02 | 4.46e+02 | 8.20e+02 | 7.78e+02 | 7.67e+02 | 7.69e+02 | 1.87e+02 | 1.87e+02 | 1.000 | T |
| CEC14_F28: Composition Function 6 | **1.01e+03** | 1.10e+03 | **1.14e+03** | 1.42e+03 | **1.27e+03** | 1.49e+03 | **2.72e+02** | 2.81e+02 | 0.045 | W |
| CEC14_F29: Composition Function 7 | **2.74e+05** | 1.95e+05 | **9.75e+06** | 2.10e+07 | **1.27e+07** | 2.66e+07 | **1.15e+07** | 2.30e+07 | 0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | 5.15e+08 | **1.90e+08** | 1.06e+09 | **7.64e+08** | 1.16e+09 | **8.02e+08** | 4.76e+08 | **4.87e+08** | 0.029 | L |
| CEC14_F30: Composition Function 8 | **3.07e+07** | 3.30e+07 | **1.07e+08** | 2.64e+08 | **1.30e+08** | 3.09e+08 | **7.42e+07** | 2.11e+08 | 0.004 | W |
| CEC14_F3: Rotated Discus Function | 1.63e+04 | 1.53e+04 | 3.08e+04 | 2.78e+04 | 3.22e+04 | 2.94e+04 | 1.01e+04 | 9.14e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.86e+02 | 1.48e+02 | 2.57e+02 | 2.24e+02 | 2.78e+02 | 2.33e+02 | 8.16e+01 | 4.92e+01 | 0.098 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.32e-02 | 4.96e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.69e+01 | 1.39e+01 | 2.15e+01 | 2.01e+01 | 2.17e+01 | 2.03e+01 | 2.62e+00 | 3.11e+00 | 0.732 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 4.37e+00 | 3.61e+00 | 1.06e+01 | 8.82e+00 | 1.07e+01 | 9.38e+00 | 3.56e+00 | 3.65e+00 | 1.000 | T |
| CEC14_F8: Shifted Rastrigin’s Function | **6.89e+01** | 6.93e+01 | **1.16e+02** | 1.62e+02 | **1.20e+02** | 1.58e+02 | **3.15e+01** | 4.01e+01 | 0.018 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 8.05e+01 | 9.96e+01 | 1.49e+02 | 1.56e+02 | 1.53e+02 | 1.62e+02 | 4.27e+01 | 3.57e+01 | 1.000 | T |

**Table A82. CEC2014, D = 30, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.42e+03 | 1.54e+03 | 6.10e+03 | 4.12e+03 | 5.80e+03 | 4.56e+03 | 1.20e+03 | 2.02e+03 | 0.277 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.27e+03 | 2.86e+03 | 7.35e+03 | 7.00e+03 | 7.24e+03 | 6.73e+03 | 3.48e+02 | 1.26e+03 | 0.750 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.42e+00 | 2.22e+00 | 2.95e+00 | 2.97e+00 | 2.96e+00 | 3.00e+00 | 3.43e-01 | 3.85e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.82e-01 | 2.57e-01 | 4.37e-01 | 3.74e-01 | 4.37e-01 | 3.89e-01 | 9.07e-02 | 8.36e-02 | 0.243 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.79e-01 | 2.05e-01 | 3.12e-01 | 3.63e-01 | 3.18e-01 | 5.19e-01 | 9.51e-02 | 2.82e-01 | 0.081 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.96e+00 | 1.18e+01 | 2.09e+01 | 1.78e+01 | 2.07e+01 | 1.80e+01 | 6.70e+00 | 3.09e+00 | 0.462 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.14e+01 | **1.12e+01** | 1.23e+01 | **1.19e+01** | 1.23e+01 | **1.18e+01** | 3.86e-01 | **3.83e-01** | 0.002 | L |
| CEC14_F17: Hybrid Function 1 | **5.20e+04** | 1.49e+05 | **2.03e+05** | 5.58e+05 | **2.43e+05** | 6.76e+05 | **1.36e+05** | 4.36e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.70e+04** | 1.35e+05 | **6.31e+04** | 2.36e+05 | **6.51e+04** | 2.40e+05 | **1.73e+04** | 6.13e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.55e+01** | 4.44e+01 | **2.84e+01** | 1.20e+03 | **1.83e+02** | 7.76e+03 | **4.43e+02** | 1.27e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 8.53e+06 | 7.33e+06 | 2.19e+07 | 3.00e+07 | 2.34e+07 | 3.41e+07 | 1.36e+07 | 1.79e+07 | 0.114 | T |
| CEC14_F20: Hybrid Function 4 | **4.53e+04** | 7.11e+04 | **9.88e+04** | 1.34e+05 | **9.72e+04** | 1.32e+05 | **3.32e+04** | 3.15e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.03e+04** | 6.00e+04 | **7.00e+04** | 3.71e+05 | **9.34e+04** | 6.08e+05 | **6.58e+04** | 6.64e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.40e+02** | 2.41e+03 | **1.15e+03** | 4.05e+03 | **1.25e+03** | 4.17e+03 | **4.02e+02** | 1.24e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.26e+02 | 2.25e+02 | 2.39e+02 | 2.36e+02 | 2.36e+02 | 2.35e+02 | 5.30e+00 | 5.55e+00 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.27e+02 | **2.13e+02** | 2.42e+02 | **2.26e+02** | 2.42e+02 | **2.26e+02** | 5.85e+00 | **4.28e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.11e+02 | **2.08e+02** | 2.23e+02 | **2.15e+02** | 2.22e+02 | **2.15e+02** | 3.59e+00 | **3.71e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.81e-02 | 8.13e-02 | 0.790 | T |
| CEC14_F27: Composition Function 5 | 4.18e+02 | 4.25e+02 | 7.26e+02 | 6.41e+02 | 6.86e+02 | 6.49e+02 | 1.38e+02 | 1.57e+02 | 0.167 | T |
| CEC14_F28: Composition Function 6 | **8.06e+02** | 9.13e+02 | **9.37e+02** | 1.04e+03 | **9.41e+02** | 1.08e+03 | **8.02e+01** | 1.66e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 3.77e+04 | 3.02e+04 | 4.09e+05 | 8.48e+05 | 1.35e+06 | 6.32e+06 | 2.01e+06 | 1.14e+07 | 0.167 | T |
| CEC14_F2: Rotated Bent Cigar Function | **1.73e+06** | 2.46e+07 | **1.58e+07** | 2.28e+08 | **1.82e+07** | 2.91e+08 | **1.14e+07** | 2.32e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **4.87e+05** | 2.65e+06 | **8.89e+06** | 5.24e+07 | **1.65e+07** | 7.51e+07 | **1.92e+07** | 9.92e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 2.06e+03 | 4.88e+03 | 9.87e+03 | 1.50e+04 | 1.17e+04 | 1.50e+04 | 6.39e+03 | 7.15e+03 | 0.447 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.02e+02 | 1.18e+02 | 1.79e+02 | 1.73e+02 | 1.76e+02 | 1.79e+02 | 4.02e+01 | 3.59e+01 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.69e-02 | 5.00e-02 | 0.750 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.14e+01 | **8.23e+00** | 1.71e+01 | **1.23e+01** | 1.70e+01 | **1.25e+01** | 3.33e+00 | **1.97e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.06e+00** | 1.78e+00 | **1.22e+00** | 4.35e+00 | **1.23e+00** | 4.52e+00 | **1.25e-01** | 1.72e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | **3.12e+01** | 3.32e+01 | **6.01e+01** | 7.41e+01 | **5.86e+01** | 1.01e+02 | **1.49e+01** | 5.55e+01 | 0.010 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.22e+01 | 5.05e+01 | 9.22e+01 | 8.78e+01 | 1.05e+02 | 1.11e+02 | 4.12e+01 | 5.81e+01 | 1.000 | T |

**Table A83. CEC2014, D = 30, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.38e+03 | 1.06e+03 | 5.95e+03 | 3.21e+03 | 5.45e+03 | 4.34e+03 | 1.87e+03 | 2.26e+03 | 0.186 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.07e+03 | **2.34e+03** | 7.25e+03 | **6.76e+03** | 7.20e+03 | **5.46e+03** | 4.00e+02 | **1.95e+03** | 0.002 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.20e+00 | 2.55e+00 | 2.90e+00 | 3.16e+00 | 2.93e+00 | 3.10e+00 | 3.27e-01 | 2.54e-01 | 0.278 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.65e-01 | 2.60e-01 | 4.24e-01 | 3.91e-01 | 4.48e-01 | 3.96e-01 | 9.98e-02 | 7.00e-02 | 0.069 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.02e-01** | 1.97e-01 | **3.02e-01** | 3.97e-01 | **3.24e-01** | 5.66e-01 | **9.66e-02** | 2.84e-01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.91e+00 | 1.34e+01 | 1.41e+01 | 1.80e+01 | 1.48e+01 | 1.78e+01 | 5.60e+00 | 1.76e+00 | 0.096 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.17e+01 | **1.04e+01** | 1.25e+01 | **1.20e+01** | 1.25e+01 | **1.18e+01** | 4.03e-01 | **5.17e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **5.07e+04** | 1.32e+05 | **1.57e+05** | 4.98e+05 | **2.16e+05** | 6.79e+05 | **1.84e+05** | 6.14e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.60e+04** | 1.08e+05 | **6.56e+04** | 1.67e+05 | **6.86e+04** | 1.71e+05 | **1.66e+04** | 5.61e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.42e+01** | 3.29e+01 | **2.50e+01** | 3.14e+02 | **1.08e+02** | 8.72e+03 | **1.64e+02** | 2.86e+04 | 0.006 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.71e+06** | 6.40e+06 | **1.16e+07** | 2.58e+07 | **1.21e+07** | 2.76e+07 | **5.82e+06** | 1.46e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.57e+04** | 4.61e+04 | **6.27e+04** | 1.47e+05 | **7.52e+04** | 3.46e+05 | **3.51e+04** | 1.06e+06 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.11e+04** | 5.87e+04 | **3.24e+04** | 2.26e+05 | **3.59e+04** | 4.24e+05 | **1.25e+04** | 5.37e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.25e+02** | 2.17e+03 | **9.75e+02** | 3.63e+03 | **9.62e+02** | 3.82e+03 | **3.94e+02** | 9.52e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.23e+02 | 2.24e+02 | 2.25e+02 | 2.27e+02 | 2.26e+02 | 2.27e+02 | 2.27e+00 | 3.59e+00 | 0.709 | T |
| CEC14_F24: Composition Function 2 | 2.23e+02 | **2.02e+02** | 2.40e+02 | **2.05e+02** | 2.39e+02 | **2.07e+02** | 6.92e+00 | **5.50e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.14e+02 | **2.09e+02** | 2.23e+02 | **2.14e+02** | 2.24e+02 | **2.14e+02** | 6.73e+00 | **3.05e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.28e-01 | 8.65e-02 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.42e+02** | 7.31e+02 | **5.84e+02** | 7.10e+02 | **5.93e+02** | 1.18e+02 | **1.50e+02** | 0.005 | L |
| CEC14_F28: Composition Function 6 | **8.19e+02** | 8.76e+02 | **9.16e+02** | 9.54e+02 | **9.38e+02** | 1.00e+03 | **1.12e+02** | 1.19e+02 | 0.010 | W |
| CEC14_F29: Composition Function 7 | **8.16e+03** | 1.79e+04 | **7.33e+04** | 1.11e+06 | **1.62e+05** | 4.25e+06 | **2.13e+05** | 7.92e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.77e+04** | 4.31e+07 | **7.84e+04** | 2.53e+08 | **1.18e+05** | 2.96e+08 | **1.03e+05** | 1.99e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.72e+05** | 1.29e+06 | **3.99e+06** | 2.65e+07 | **5.50e+06** | 3.67e+07 | **7.00e+06** | 3.20e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 5.05e+02 | 4.28e+03 | 6.21e+03 | 1.02e+04 | 1.07e+04 | 1.04e+04 | 8.59e+03 | 4.17e+03 | 1.000 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **8.30e+01** | 1.29e+02 | **1.44e+02** | 1.70e+02 | **1.39e+02** | 1.75e+02 | **3.46e+01** | 3.54e+01 | 0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **5.50e-02** | 3.58e-02 | 0.010 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.20e+01 | **8.74e+00** | 1.80e+01 | **1.26e+01** | 1.76e+01 | **1.26e+01** | 2.70e+00 | **2.11e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.17e-01** | 1.25e+00 | **3.08e-01** | 3.59e+00 | **3.13e-01** | 4.12e+00 | **1.43e-01** | 2.35e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.69e+01 | 3.10e+01 | 5.28e+01 | 5.70e+01 | 5.23e+01 | 8.45e+01 | 1.62e+01 | 5.57e+01 | 0.070 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.59e+01 | 3.88e+01 | 8.21e+01 | 8.49e+01 | 8.65e+01 | 1.09e+02 | 2.70e+01 | 5.75e+01 | 1.000 | T |

**Table A84. CEC2014, D = 30, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.22e+03 | **1.21e+03** | 6.02e+03 | **2.50e+03** | 4.90e+03 | **3.10e+03** | 2.15e+03 | **1.72e+03** | 0.014 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.56e+03 | **1.84e+03** | 7.19e+03 | **6.31e+03** | 7.07e+03 | **5.14e+03** | 9.54e+02 | **2.22e+03** | 0.005 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.40e+00 | 2.07e+00 | 3.09e+00 | 3.03e+00 | 3.06e+00 | 3.01e+00 | 3.17e-01 | 3.44e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.77e-01 | 1.79e-01 | 4.23e-01 | 3.97e-01 | 4.35e-01 | 4.10e-01 | 8.61e-02 | 7.72e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.10e-01** | 2.06e-01 | **3.29e-01** | 7.15e-01 | **3.25e-01** | 6.21e-01 | **5.64e-02** | 3.30e-01 | 0.014 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **4.21e+00** | 7.53e+00 | **1.09e+01** | 1.70e+01 | **1.23e+01** | 1.63e+01 | **5.24e+00** | 3.90e+00 | 0.009 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.16e+01 | **9.47e+00** | 1.22e+01 | **1.18e+01** | 1.24e+01 | **1.18e+01** | 4.68e-01 | **7.45e-01** | 0.014 | L |
| CEC14_F17: Hybrid Function 1 | **5.26e+04** | 5.11e+04 | **1.11e+05** | 4.26e+05 | **1.19e+05** | 6.25e+05 | **5.60e+04** | 5.10e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.20e+04** | 6.25e+04 | **6.11e+04** | 1.06e+05 | **6.52e+04** | 1.10e+05 | **1.83e+04** | 2.75e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.52e+01** | 3.52e+01 | **2.40e+01** | 3.35e+02 | **1.56e+02** | 4.91e+03 | **2.81e+02** | 1.15e+04 | 0.003 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.22e+06** | 1.17e+07 | **6.39e+06** | 2.90e+07 | **7.62e+06** | 3.77e+07 | **4.81e+06** | 2.24e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.19e+04** | 6.30e+04 | **7.76e+04** | 1.37e+05 | **7.22e+04** | 1.37e+05 | **2.57e+04** | 3.58e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **8.93e+03** | 6.62e+04 | **3.11e+04** | 5.67e+05 | **3.10e+04** | 6.11e+05 | **1.42e+04** | 4.42e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.72e+02** | 1.39e+03 | **1.06e+03** | 3.17e+03 | **1.10e+03** | 3.55e+03 | **7.53e+02** | 1.61e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **4.96e-01** | 2.55e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.25e+02 | **2.00e+02** | 2.40e+02 | **2.00e+02** | 2.40e+02 | **2.01e+02** | 7.55e+00 | **3.34e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.09e+02 | **2.00e+02** | 2.22e+02 | **2.11e+02** | 2.23e+02 | **2.12e+02** | 7.50e+00 | **3.39e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.72e-02 | 1.06e-01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.04e+02 | **4.12e+02** | 7.73e+02 | **5.57e+02** | 7.58e+02 | **5.68e+02** | 1.06e+02 | **6.98e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.46e+02 | 8.39e+02 | 9.25e+02 | 9.43e+02 | 9.75e+02 | 1.01e+03 | 1.44e+02 | 2.24e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **3.16e+03** | 1.71e+04 | **1.51e+04** | 1.65e+06 | **5.44e+04** | 4.58e+06 | **1.45e+05** | 8.18e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.27e+01** | 1.17e+07 | **8.84e+03** | 2.07e+08 | **1.19e+04** | 2.45e+08 | **8.48e+03** | 1.99e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **5.86e+04** | 5.01e+05 | **1.05e+06** | 2.22e+07 | **1.88e+06** | 2.72e+07 | **1.99e+06** | 2.07e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 5.15e+02 | 2.83e+03 | 4.81e+03 | 8.90e+03 | 7.45e+03 | 9.08e+03 | 7.50e+03 | 3.88e+03 | 0.943 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.83e+01** | 1.03e+02 | **1.38e+02** | 1.57e+02 | **1.28e+02** | 1.63e+02 | **2.74e+01** | 3.26e+01 | 0.002 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **7.37e-02** | 5.26e-02 | 0.028 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.35e+01 | **7.82e+00** | 1.78e+01 | **1.09e+01** | 1.83e+01 | **1.16e+01** | 3.51e+00 | **2.47e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.49e-04** | 1.43e+00 | **1.54e-02** | 3.36e+00 | **2.09e-02** | 3.90e+00 | **1.89e-02** | 1.79e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.48e+01 | 3.74e+01 | 5.67e+01 | 6.48e+01 | 5.72e+01 | 7.45e+01 | 1.15e+01 | 4.20e+01 | 0.943 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.98e+01 | 3.39e+01 | 9.05e+01 | 7.90e+01 | 9.41e+01 | 9.48e+01 | 3.62e+01 | 5.21e+01 | 1.000 | T |

**Table A85. CEC2014, D = 30, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.58e+03 | **8.19e+02** | 3.07e+03 | **2.08e+03** | 4.06e+03 | **2.62e+03** | 2.01e+03 | **1.55e+03** | 0.020 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.62e+03 | **1.89e+03** | 7.45e+03 | **4.15e+03** | 7.48e+03 | **4.94e+03** | 3.02e+02 | **2.12e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.04e+00 | 2.24e+00 | 2.93e+00 | 2.93e+00 | 2.92e+00 | 2.94e+00 | 3.41e-01 | 3.22e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.38e-01 | 3.00e-01 | 4.56e-01 | 4.00e-01 | 4.45e-01 | 4.00e-01 | 9.63e-02 | 5.72e-02 | 0.177 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.02e-01** | 2.34e-01 | **3.00e-01** | 3.86e-01 | **3.10e-01** | 5.84e-01 | **9.18e-02** | 3.03e-01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.37e+00 | 8.27e+00 | 1.21e+01 | 1.60e+01 | 1.33e+01 | 1.50e+01 | 5.25e+00 | 4.50e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 9.87e+00 | 1.10e+01 | 1.22e+01 | 1.20e+01 | 1.21e+01 | 1.19e+01 | 6.31e-01 | 3.77e-01 | 0.177 | T |
| CEC14_F17: Hybrid Function 1 | **2.17e+04** | 8.98e+04 | **6.93e+04** | 3.84e+05 | **7.18e+04** | 5.08e+05 | **3.17e+04** | 3.83e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.49e+04** | 5.76e+04 | **6.65e+04** | 1.13e+05 | **6.77e+04** | 1.40e+05 | **1.66e+04** | 9.86e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.83e+01** | 2.92e+01 | **2.72e+01** | 2.19e+02 | **1.56e+02** | 1.81e+03 | **2.80e+02** | 3.51e+03 | 0.020 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **9.47e+05** | 8.70e+06 | **3.43e+06** | 2.81e+07 | **4.35e+06** | 3.04e+07 | **3.12e+06** | 1.76e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.19e+04** | 4.81e+04 | **5.96e+04** | 1.27e+05 | **6.25e+04** | 1.30e+05 | **2.32e+04** | 4.30e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.31e+03** | 4.12e+04 | **2.61e+04** | 2.83e+05 | **2.78e+04** | 5.58e+05 | **1.42e+04** | 5.61e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **7.95e+01** | 2.04e+03 | **7.73e+02** | 2.94e+03 | **7.42e+02** | 3.38e+03 | **3.04e+02** | 1.18e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **4.79e-07** | 1.47e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.28e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 2.42e+02 | **2.00e+02** | 5.53e+00 | **4.36e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.12e+02 | **2.07e+02** | 2.23e+02 | **2.13e+02** | 2.22e+02 | **2.13e+02** | 5.28e+00 | **3.76e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.07e+02 | 1.10e+02 | 2.53e+01 | 3.05e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.49e+02** | 8.03e+02 | **5.82e+02** | 7.77e+02 | **5.98e+02** | 1.10e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.36e+02 | 8.48e+02 | 9.43e+02 | 9.43e+02 | 1.00e+03 | 9.87e+02 | 1.96e+02 | 1.50e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.87e+03** | 5.82e+03 | **1.09e+04** | 8.82e+05 | **1.66e+04** | 5.44e+06 | **1.82e+04** | 1.09e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.11e-01** | 6.43e+06 | **1.45e+02** | 2.32e+08 | **1.46e+03** | 2.44e+08 | **3.21e+03** | 1.42e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.85e+04** | 9.69e+05 | **2.44e+05** | 2.14e+07 | **7.31e+05** | 2.91e+07 | **1.37e+06** | 3.05e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.50e+01** | 9.94e+02 | **1.05e+03** | 7.50e+03 | **2.39e+03** | 8.04e+03 | **2.62e+03** | 3.27e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.04e+00** | 9.86e+01 | **1.32e+02** | 1.63e+02 | **1.18e+02** | 1.58e+02 | **4.03e+01** | 3.00e+01 | 0.008 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **6.10e-02** | 3.29e-02 | 0.008 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.28e+01 | **7.20e+00** | 1.99e+01 | **1.06e+01** | 1.94e+01 | **1.14e+01** | 3.31e+00 | **3.09e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.43e-07** | 1.28e+00 | **1.11e-02** | 3.41e+00 | **1.91e-02** | 3.73e+00 | **2.85e-02** | 1.90e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.89e+01 | 2.60e+01 | 6.22e+01 | 6.32e+01 | 6.40e+01 | 7.52e+01 | 1.83e+01 | 4.41e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.47e+01 | 3.82e+01 | 9.90e+01 | 7.97e+01 | 9.97e+01 | 1.01e+02 | 2.08e+01 | 5.92e+01 | 1.000 | T |

**Table A86. CEC2014, D = 30, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.17e+02 | 4.29e+02 | 2.84e+03 | 2.05e+03 | 3.67e+03 | 2.61e+03 | 2.05e+03 | 1.80e+03 | 0.235 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.11e+03 | **1.93e+03** | 7.44e+03 | **3.24e+03** | 7.14e+03 | **3.95e+03** | 1.14e+03 | **1.97e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.02e+00 | 2.16e+00 | 3.06e+00 | 2.98e+00 | 3.02e+00 | 2.97e+00 | 3.22e-01 | 3.83e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.40e-01 | 2.34e-01 | 4.37e-01 | 3.98e-01 | 4.37e-01 | 4.22e-01 | 9.85e-02 | 1.13e-01 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.62e-01** | 2.28e-01 | **3.11e-01** | 6.91e-01 | **3.25e-01** | 6.13e-01 | **8.34e-02** | 2.91e-01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.39e+00 | 7.14e+00 | 1.42e+01 | 1.69e+01 | 1.73e+01 | 1.59e+01 | 9.54e+00 | 4.14e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.03e+01 | 1.07e+01 | 1.22e+01 | 1.17e+01 | 1.21e+01 | 1.17e+01 | 6.52e-01 | 5.10e-01 | 0.095 | T |
| CEC14_F17: Hybrid Function 1 | **1.49e+04** | 9.82e+04 | **7.63e+04** | 3.70e+05 | **1.13e+05** | 4.11e+05 | **1.07e+05** | 2.27e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **3.54e+04** | 5.64e+04 | **6.80e+04** | 1.03e+05 | **6.73e+04** | 1.04e+05 | **1.57e+04** | 2.60e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.64e+01** | 2.82e+01 | **2.62e+01** | 1.72e+02 | **7.97e+01** | 4.25e+03 | **1.76e+02** | 8.38e+03 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.67e+05** | 4.83e+06 | **2.77e+06** | 2.85e+07 | **3.60e+06** | 2.83e+07 | **2.87e+06** | 1.25e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.73e+04** | 6.93e+04 | **6.28e+04** | 1.36e+05 | **6.31e+04** | 1.76e+05 | **3.45e+04** | 1.89e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.70e+03** | 3.90e+04 | **2.65e+04** | 4.33e+05 | **2.64e+04** | 4.98e+05 | **1.23e+04** | 4.30e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **6.04e+01** | 1.54e+03 | **7.12e+02** | 3.07e+03 | **6.72e+02** | 3.15e+03 | **3.26e+02** | 7.26e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.25e+02 | **9.63e-07** | 2.45e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.27e+02 | **2.00e+02** | 2.44e+02 | **2.00e+02** | 2.43e+02 | **2.00e+02** | 7.07e+00 | **2.64e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.05e+02 | **2.07e+02** | 2.23e+02 | **2.12e+02** | 2.23e+02 | **2.13e+02** | 7.69e+00 | **2.70e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.10e+02 | 1.14e+02 | 3.04e+01 | 3.46e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.05e+02 | **4.18e+02** | 8.26e+02 | **5.40e+02** | 7.87e+02 | **5.45e+02** | 1.38e+02 | **7.48e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.62e+02 | 8.29e+02 | 9.34e+02 | 9.07e+02 | 9.80e+02 | 9.28e+02 | 1.52e+02 | 8.21e+01 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.54e+03** | 1.23e+04 | **8.62e+03** | 6.36e+05 | **1.07e+04** | 3.53e+06 | **1.05e+04** | 5.27e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.10e+00** | 3.02e+07 | **1.13e+02** | 2.50e+08 | **2.76e+02** | 3.17e+08 | **7.36e+02** | 2.16e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.16e+04** | 8.79e+04 | **2.63e+05** | 1.51e+07 | **7.80e+05** | 2.23e+07 | **1.33e+06** | 2.64e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.48e+01** | 5.21e+03 | **1.13e+03** | 8.54e+03 | **2.33e+03** | 9.20e+03 | **2.65e+03** | 2.48e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **2.83e-02** | 1.02e+02 | **8.50e+01** | 1.66e+02 | **9.63e+01** | 1.61e+02 | **3.94e+01** | 2.88e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.09e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **5.14e-02** | 4.79e-02 | 0.040 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.54e+01 | **7.84e+00** | 1.89e+01 | **1.19e+01** | 1.92e+01 | **1.19e+01** | 2.54e+00 | **2.57e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **5.77e-08** | 2.14e+00 | **9.86e-03** | 4.43e+00 | **1.77e-02** | 4.85e+00 | **2.19e-02** | 2.16e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.58e+01 | 3.32e+01 | 6.48e+01 | 6.23e+01 | 6.88e+01 | 6.43e+01 | 2.13e+01 | 2.34e+01 | 0.588 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.97e+01 | 3.98e+01 | 1.02e+02 | 8.02e+01 | 1.04e+02 | 1.01e+02 | 2.20e+01 | 5.58e+01 | 1.000 | T |

**Table A87. CEC2014, D = 30, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.56e+02 | 6.38e+02 | 1.93e+03 | 2.14e+03 | 2.14e+03 | 2.84e+03 | 1.08e+03 | 1.99e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.18e+03 | **1.25e+03** | 6.94e+03 | **2.97e+03** | 6.17e+03 | **3.60e+03** | 1.98e+03 | **2.05e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.16e+00 | 9.80e-01 | 2.91e+00 | 2.80e+00 | 2.90e+00 | 2.78e+00 | 3.08e-01 | 5.45e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.03e-01 | 2.85e-01 | 3.98e-01 | 4.08e-01 | 4.41e-01 | 4.24e-01 | 1.50e-01 | 9.92e-02 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.05e-01** | 2.23e-01 | **2.88e-01** | 3.83e-01 | **2.95e-01** | 6.03e-01 | **5.61e-02** | 3.43e-01 | 0.002 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.02e+00 | 6.44e+00 | 1.72e+01 | 1.75e+01 | 1.81e+01 | 1.61e+01 | 8.99e+00 | 7.33e+00 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 9.06e+00 | 1.03e+01 | 1.19e+01 | 1.18e+01 | 1.17e+01 | 1.18e+01 | 8.66e-01 | 5.42e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.41e+04** | 1.70e+05 | **7.33e+04** | 7.05e+05 | **1.02e+05** | 7.87e+05 | **8.63e+04** | 5.59e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **4.01e+04** | 4.07e+04 | **7.49e+04** | 1.02e+05 | **7.33e+04** | 1.04e+05 | **1.93e+04** | 2.89e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.89e+01** | 2.45e+01 | **2.84e+01** | 3.98e+02 | **1.68e+02** | 6.39e+03 | **3.43e+02** | 1.69e+04 | 0.008 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.61e+05** | 9.73e+06 | **1.63e+06** | 3.53e+07 | **2.26e+06** | 3.53e+07 | **2.64e+06** | 1.60e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.58e+04** | 6.55e+04 | **5.52e+04** | 1.33e+05 | **6.01e+04** | 1.36e+05 | **2.47e+04** | 4.11e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **8.74e+03** | 5.74e+04 | **2.45e+04** | 3.30e+05 | **2.41e+04** | 4.23e+05 | **9.54e+03** | 3.86e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.38e+01** | 1.22e+03 | **6.58e+02** | 2.39e+03 | **7.18e+02** | 2.71e+03 | **3.62e+02** | 9.07e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.24e+02 | **2.23e+02** | 2.26e+02 | **0** | 3.77e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.25e+02 | **2.00e+02** | 2.46e+02 | **2.00e+02** | 2.45e+02 | **2.00e+02** | 7.40e+00 | **1.79e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.06e+02 | **2.00e+02** | 2.25e+02 | **2.12e+02** | 2.26e+02 | **2.11e+02** | 9.08e+00 | **5.75e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.17e+02 | 1.27e+02 | 3.78e+01 | 4.48e+01 | 0.211 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.33e+02** | 8.29e+02 | **5.76e+02** | 8.03e+02 | **5.93e+02** | 1.30e+02 | **8.72e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.28e+02 | 8.69e+02 | 1.00e+03 | 9.59e+02 | 1.02e+03 | 1.01e+03 | 1.40e+02 | 1.54e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.14e+03** | 8.19e+03 | **7.94e+03** | 7.88e+05 | **8.85e+03** | 3.40e+06 | **5.21e+03** | 4.98e+06 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.50e-03** | 3.03e+07 | **1.00e+02** | 3.01e+08 | **1.83e+02** | 6.60e+08 | **2.70e+02** | 9.79e+08 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **9.75e+03** | 1.41e+06 | **4.43e+04** | 2.44e+07 | **1.30e+05** | 2.98e+07 | **2.33e+05** | 2.75e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.45e+01** | 2.71e+03 | **6.53e+02** | 1.00e+04 | **3.53e+03** | 1.08e+04 | **7.59e+03** | 4.82e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.36e+00** | 8.27e+01 | **7.91e+01** | 1.63e+02 | **8.94e+01** | 1.66e+02 | **3.53e+01** | 3.58e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.08e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **5.14e-02** | 6.25e-02 | 0.004 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.54e+01 | **6.26e+00** | 2.04e+01 | **1.10e+01** | 2.10e+01 | **1.11e+01** | 2.93e+00 | **2.35e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.56e+00 | **1.48e-02** | 3.97e+00 | **3.55e-02** | 4.88e+00 | **4.75e-02** | 3.16e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.08e+01 | 3.62e+01 | 8.61e+01 | 6.84e+01 | 8.36e+01 | 7.96e+01 | 2.77e+01 | 4.66e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 4.88e+01 | 4.32e+01 | 1.06e+02 | 7.64e+01 | 1.07e+02 | 9.75e+01 | 3.46e+01 | 5.47e+01 | 1.000 | T |

**Table A88. CEC2014, D = 30, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 9.42e+02 | 8.74e+02 | 2.08e+03 | 1.89e+03 | 2.46e+03 | 2.11e+03 | 1.34e+03 | 1.22e+03 | 0.745 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.29e+03 | **2.03e+03** | 7.19e+03 | **3.18e+03** | 6.15e+03 | **4.22e+03** | 1.84e+03 | **2.10e+03** | 0.002 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.19e+00 | 1.87e+00 | 3.01e+00 | 2.95e+00 | 2.94e+00 | 2.96e+00 | 3.31e-01 | 3.61e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.58e-01 | **2.59e-01** | 5.05e-01 | **4.13e-01** | 4.91e-01 | **4.10e-01** | 1.20e-01 | **6.88e-02** | 0.044 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | **1.86e-01** | 2.21e-01 | **3.06e-01** | 3.41e-01 | **3.46e-01** | 5.41e-01 | **1.70e-01** | 3.08e-01 | 0.044 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.18e+00 | 5.57e+00 | 1.89e+01 | 1.89e+01 | 2.68e+01 | 2.36e+01 | 2.27e+01 | 2.18e+01 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.05e+01 | 1.04e+01 | 1.18e+01 | 1.17e+01 | 1.17e+01 | 1.16e+01 | 6.67e-01 | 4.72e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **2.27e+04** | 1.03e+05 | **6.05e+04** | 7.18e+05 | **7.02e+04** | 6.75e+05 | **3.74e+04** | 4.18e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 4.01e+04 | 4.81e+04 | 7.99e+04 | 1.05e+05 | 8.25e+04 | 1.01e+05 | 2.62e+04 | 2.98e+04 | 0.069 | T |
| CEC14_F19: Hybrid Function 3 | **1.67e+01** | 2.34e+01 | **2.63e+01** | 1.55e+02 | **1.01e+02** | 2.31e+03 | **1.57e+02** | 4.72e+03 | 0.008 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.53e+05** | 6.73e+06 | **7.84e+05** | 2.75e+07 | **1.22e+06** | 3.34e+07 | **1.45e+06** | 2.31e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.15e+04** | 7.71e+04 | **5.16e+04** | 1.39e+05 | **5.27e+04** | 1.43e+05 | **2.16e+04** | 4.82e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.74e+03** | 5.52e+04 | **2.02e+04** | 2.88e+05 | **2.22e+04** | 4.14e+05 | **8.68e+03** | 4.70e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **2.45e+02** | 1.44e+03 | **7.72e+02** | 2.50e+03 | **8.54e+02** | 2.64e+03 | **4.07e+02** | 8.94e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.28e+02 | **2.23e+02** | 2.28e+02 | **0** | 3.82e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.24e+02 | **2.00e+02** | 2.44e+02 | **2.00e+02** | 2.45e+02 | **2.00e+02** | 8.43e+00 | **1.62e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.07e+02 | **2.00e+02** | 2.27e+02 | **2.13e+02** | 2.27e+02 | **2.14e+02** | 8.73e+00 | **5.12e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.44e+02 | 1.44e+02 | 5.02e+01 | 5.02e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 4.03e+02 | **4.15e+02** | 8.98e+02 | **6.19e+02** | 8.79e+02 | **6.16e+02** | 1.56e+02 | **7.04e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 8.83e+02 | 8.62e+02 | 9.95e+02 | 9.68e+02 | 1.08e+03 | 9.96e+02 | 1.91e+02 | 1.36e+02 | 0.644 | T |
| CEC14_F29: Composition Function 7 | **1.98e+03** | 3.89e+03 | **1.06e+04** | 1.03e+06 | **1.11e+04** | 6.79e+06 | **6.71e+03** | 1.17e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.14e-03** | 2.67e+07 | **7.40e+01** | 3.06e+08 | **2.15e+02** | 7.85e+08 | **4.52e+02** | 1.31e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.08e+04** | 1.51e+06 | **2.49e+04** | 2.59e+07 | **7.01e+04** | 2.86e+07 | **1.50e+05** | 1.93e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.23e+00** | 5.01e+03 | **4.78e+02** | 1.36e+04 | **2.07e+03** | 1.30e+04 | **4.39e+03** | 3.38e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.62e+00** | 9.72e+01 | **7.89e+01** | 1.75e+02 | **9.15e+01** | 1.84e+02 | **3.66e+01** | 4.47e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.09e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.10e+01** | 2.10e+01 | **4.89e-02** | 4.82e-02 | 0.008 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.51e+01 | **7.68e+00** | 2.15e+01 | **1.19e+01** | 2.18e+01 | **1.25e+01** | 3.24e+00 | **3.07e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.05e+00 | **2.95e-02** | 5.68e+00 | **4.16e-02** | 9.68e+00 | **6.21e-02** | 1.21e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.88e+01 | 2.86e+01 | 8.86e+01 | 6.72e+01 | 9.24e+01 | 7.97e+01 | 2.61e+01 | 3.96e+01 | 0.439 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.07e+01 | 3.66e+01 | 1.29e+02 | 8.64e+01 | 1.24e+02 | 1.13e+02 | 3.66e+01 | 6.20e+01 | 1.000 | T |

**Table A89. CEC2014, D = 30, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.56e+03 | 9.60e+02 | 2.71e+03 | 2.12e+03 | 2.93e+03 | 2.42e+03 | 1.10e+03 | 1.22e+03 | 0.250 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.21e+03 | 1.66e+03 | 6.48e+03 | 3.13e+03 | 5.61e+03 | 3.81e+03 | 2.03e+03 | 1.83e+03 | 0.055 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 1.77e+00 | 2.03e+00 | 2.99e+00 | 3.04e+00 | 2.92e+00 | 2.96e+00 | 4.29e-01 | 3.59e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.36e-01 | 2.82e-01 | 4.47e-01 | 4.39e-01 | 4.97e-01 | 4.31e-01 | 1.40e-01 | 7.80e-02 | 0.291 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.29e-01 | 2.08e-01 | 3.19e-01 | 3.16e-01 | 4.10e-01 | 7.58e-01 | 2.42e-01 | 1.32e+00 | 0.481 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 8.50e+00 | 9.24e+00 | 4.38e+01 | 2.32e+01 | 6.31e+01 | 1.03e+02 | 7.95e+01 | 3.70e+02 | 0.384 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.02e+01 | 1.05e+01 | 1.20e+01 | 1.18e+01 | 1.18e+01 | 1.17e+01 | 7.03e-01 | 4.89e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.24e+04** | 1.77e+05 | **4.76e+04** | 7.26e+05 | **5.36e+04** | 1.00e+06 | **3.35e+04** | 9.85e+05 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 5.24e+04 | 5.61e+04 | 8.02e+04 | 9.32e+04 | 8.36e+04 | 9.38e+04 | 2.48e+04 | 2.31e+04 | 0.419 | T |
| CEC14_F19: Hybrid Function 3 | **1.40e+01** | 2.00e+01 | **2.67e+01** | 1.40e+02 | **1.05e+02** | 1.30e+03 | **2.07e+02** | 3.19e+03 | 0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.07e+05** | 4.71e+06 | **7.70e+05** | 3.22e+07 | **9.28e+05** | 3.57e+07 | **5.17e+05** | 2.46e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.63e+04** | 8.08e+04 | **4.64e+04** | 1.28e+05 | **4.94e+04** | 1.48e+05 | **2.44e+04** | 8.00e+04 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.88e+03** | 2.29e+04 | **1.87e+04** | 3.40e+05 | **2.40e+04** | 6.68e+05 | **1.21e+04** | 8.72e+05 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.10e+02** | 1.64e+03 | **9.99e+02** | 2.24e+03 | **1.00e+03** | 2.65e+03 | **5.07e+02** | 9.42e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.23e+02 | **2.23e+02** | 2.28e+02 | **2.23e+02** | 2.31e+02 | **0** | 5.74e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.29e+02 | **2.00e+02** | 2.47e+02 | **2.00e+02** | 2.48e+02 | **2.00e+02** | 7.99e+00 | **1.06e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.06e+02 | **2.00e+02** | 2.26e+02 | **2.15e+02** | 2.27e+02 | **2.14e+02** | 1.12e+01 | **4.79e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.71e+02 | 1.60e+02 | 7.18e+01 | 4.97e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 8.67e+02 | **4.90e+02** | 9.86e+02 | **6.30e+02** | 9.98e+02 | **6.30e+02** | 7.61e+01 | **6.31e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 9.36e+02 | 8.80e+02 | 1.07e+03 | 1.04e+03 | 1.17e+03 | 1.08e+03 | 2.34e+02 | 1.91e+02 | 0.481 | T |
| CEC14_F29: Composition Function 7 | **1.75e+03** | 9.04e+03 | **8.20e+03** | 2.04e+06 | **8.50e+03** | 7.86e+06 | **4.57e+03** | 1.21e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.04e-04** | 1.05e+08 | **4.32e+02** | 5.92e+08 | **7.94e+02** | 1.14e+09 | **8.88e+02** | 1.28e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.17e+04** | 2.30e+06 | **3.62e+04** | 2.90e+07 | **1.03e+05** | 3.79e+07 | **2.08e+05** | 3.49e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.49e+00** | 6.51e+03 | **2.03e+03** | 1.71e+04 | **4.32e+03** | 1.80e+04 | **8.01e+03** | 5.69e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.31e-02** | 9.46e+01 | **7.96e+01** | 1.81e+02 | **9.12e+01** | 1.97e+02 | **4.29e+01** | 5.86e+01 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.07e+01** | 2.09e+01 | **2.10e+01** | 2.10e+01 | **2.09e+01** | 2.10e+01 | **7.32e-02** | 4.21e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.04e+01 | **7.55e+00** | 2.55e+01 | **1.17e+01** | 2.51e+01 | **1.24e+01** | 2.49e+00 | **3.44e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 1.32e+00 | **2.95e-02** | 6.34e+00 | **2.21e-01** | 8.30e+00 | **5.51e-01** | 7.20e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.78e+01 | 4.85e+01 | 9.85e+01 | 6.78e+01 | 1.02e+02 | 8.06e+01 | 2.29e+01 | 3.63e+01 | 0.071 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 7.56e+01 | **4.31e+01** | 1.44e+02 | **8.50e+01** | 1.43e+02 | **9.66e+01** | 3.64e+01 | **4.48e+01** | 0.004 | L |

**Table A90. CEC2014, D = 30, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.53e+03 | **9.99e+02** | 3.06e+03 | **2.09e+03** | 3.10e+03 | **2.24e+03** | 7.84e+02 | **8.61e+02** | 0.014 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.01e+03 | **1.56e+03** | 4.28e+03 | **2.94e+03** | 5.08e+03 | **3.34e+03** | 1.92e+03 | **1.43e+03** | 0.003 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.13e+00 | 1.60e-01 | 3.12e+00 | 2.95e+00 | 3.09e+00 | 2.84e+00 | 3.24e-01 | 6.27e-01 | 0.439 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 2.58e-01 | 3.55e-01 | 4.62e-01 | 5.08e-01 | 5.10e-01 | 5.89e-01 | 1.68e-01 | 3.76e-01 | 1.000 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.14e-01** | 2.57e-01 | **3.15e-01** | 6.39e-01 | **3.38e-01** | 4.98e+00 | **1.16e-01** | 8.19e+00 | 0.014 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.09e+01 | 7.62e+00 | 1.09e+02 | 1.17e+02 | 2.40e+02 | 3.42e+02 | 3.70e+02 | 6.94e+02 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.10e+01 | 1.11e+01 | 1.19e+01 | 1.19e+01 | 1.20e+01 | 1.18e+01 | 5.22e-01 | 3.69e-01 | 0.439 | T |
| CEC14_F17: Hybrid Function 1 | **2.82e+04** | 6.54e+04 | **6.06e+04** | 7.18e+05 | **1.20e+05** | 1.29e+06 | **1.33e+05** | 1.72e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 5.72e+04 | 4.35e+04 | 9.15e+04 | 9.51e+04 | 9.59e+04 | 9.82e+04 | 2.54e+04 | 3.40e+04 | 1.000 | T |
| CEC14_F19: Hybrid Function 3 | **2.22e+01** | 2.43e+01 | **3.35e+01** | 2.08e+02 | **1.89e+02** | 2.31e+03 | **3.19e+02** | 3.66e+03 | 0.034 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.00e+05** | 7.32e+06 | **1.32e+06** | 5.20e+07 | **3.54e+06** | 6.39e+07 | **5.05e+06** | 4.33e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.36e+04** | 6.79e+04 | **7.50e+04** | 1.18e+05 | **7.99e+04** | 1.53e+05 | **3.42e+04** | 1.55e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.17e+03** | 9.23e+04 | **3.26e+04** | 5.83e+05 | **4.58e+04** | 1.19e+06 | **6.26e+04** | 1.36e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.87e+01** | 7.61e+02 | **1.63e+03** | 2.46e+03 | **1.66e+03** | 2.43e+03 | **8.18e+02** | 9.67e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.23e+02** | 2.26e+02 | **2.23e+02** | 2.37e+02 | **2.24e+02** | 2.35e+02 | **3.60e+00** | 5.25e+00 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.29e+02 | **2.00e+02** | 2.50e+02 | **2.00e+02** | 2.54e+02 | **2.00e+02** | 1.89e+01 | **1.19e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.08e+02 | **2.00e+02** | 2.25e+02 | **2.17e+02** | 2.30e+02 | **2.15e+02** | 1.52e+01 | **6.91e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.85e+02 | 1.64e+02 | 6.56e+01 | 4.86e+01 | 0.439 | T |
| CEC14_F27: Composition Function 5 | 4.14e+02 | **5.48e+02** | 1.11e+03 | **6.95e+02** | 1.11e+03 | **7.04e+02** | 1.56e+02 | **7.76e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 9.69e+02 | 8.55e+02 | 1.48e+03 | 1.21e+03 | 1.55e+03 | 1.25e+03 | 5.14e+02 | 2.78e+02 | 0.074 | T |
| CEC14_F29: Composition Function 7 | **2.21e+03** | 2.38e+04 | **9.28e+03** | 4.74e+06 | **7.34e+05** | 1.38e+07 | **3.02e+06** | 2.41e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.28e-01** | 1.30e+07 | **1.69e+04** | 2.48e+09 | **1.42e+07** | 3.56e+09 | **7.76e+07** | 3.46e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.09e+04** | 1.18e+05 | **1.33e+05** | 3.77e+07 | **3.62e+05** | 5.30e+07 | **6.69e+05** | 6.08e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 6.48e+01 | 8.56e+03 | 1.11e+04 | 2.40e+04 | 1.63e+04 | 2.43e+04 | 1.28e+04 | 8.05e+03 | 0.074 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.99e+00** | 1.29e+02 | **8.77e+01** | 2.67e+02 | **1.12e+02** | 3.01e+02 | **7.08e+01** | 2.04e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | **2.08e+01** | 2.09e+01 | **2.09e+01** | 2.10e+01 | **2.09e+01** | 2.10e+01 | **7.18e-02** | 5.25e-02 | <0.001 | W |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 2.44e+01 | **8.69e+00** | 2.99e+01 | **1.24e+01** | 3.04e+01 | **1.27e+01** | 3.37e+00 | **2.38e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **0** | 2.18e+00 | **6.75e-02** | 1.80e+01 | **1.25e+00** | 3.17e+01 | **3.61e+00** | 3.18e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 7.96e+01 | **4.76e+01** | 1.45e+02 | **8.11e+01** | 1.43e+02 | **8.87e+01** | 3.63e+01 | **2.54e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.12e+02 | **7.39e+01** | 1.69e+02 | **1.12e+02** | 1.78e+02 | **1.19e+02** | 4.27e+01 | **3.75e+01** | <0.001 | L |

**Table A91. CEC2014, D = 50, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 6.94e+03 | 9.11e+03 | 1.32e+04 | 1.32e+04 | 1.27e+04 | 1.28e+04 | 1.56e+03 | 1.27e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.27e+04 | 1.25e+04 | 1.39e+04 | 1.40e+04 | 1.39e+04 | 1.39e+04 | 4.22e+02 | 5.59e+02 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.34e+00 | 2.71e+00 | 4.05e+00 | 4.04e+00 | 4.00e+00 | 3.94e+00 | 3.06e-01 | 4.00e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.43e-01 | **3.85e-01** | 8.27e-01 | **6.35e-01** | 1.13e+00 | **7.75e-01** | 5.78e-01 | **5.12e-01** | 0.020 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.50e+01 | **8.12e+00** | 2.97e+01 | **2.22e+01** | 2.89e+01 | **2.18e+01** | 7.45e+00 | **7.42e+00** | 0.018 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 7.48e+02 | **1.80e+02** | 4.20e+03 | **1.13e+03** | 4.59e+03 | **1.56e+03** | 2.98e+03 | **1.28e+03** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.11e+01 | 2.10e+01 | 2.21e+01 | 2.23e+01 | 2.21e+01 | 2.22e+01 | 4.05e-01 | 4.98e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 3.16e+06 | 2.95e+06 | 7.54e+06 | 9.46e+06 | 8.08e+06 | 9.66e+06 | 4.28e+06 | 5.26e+06 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | **3.64e+05** | 1.87e+06 | **1.10e+06** | 4.92e+06 | **1.34e+06** | 6.03e+06 | **7.31e+05** | 4.12e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 1.47e+03 | 1.57e+03 | 9.25e+03 | 9.27e+03 | 3.10e+04 | 5.96e+04 | 4.82e+04 | 1.62e+05 | 1.000 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 6.65e+07 | 5.38e+07 | 1.47e+08 | 1.54e+08 | 1.57e+08 | 1.50e+08 | 5.54e+07 | 5.03e+07 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | **1.33e+05** | 1.48e+05 | **3.64e+05** | 4.30e+08 | **1.18e+08** | 1.26e+09 | **3.76e+08** | 1.89e+09 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | 1.74e+06 | 6.26e+05 | 1.21e+07 | 1.52e+07 | 1.55e+07 | 1.87e+07 | 1.50e+07 | 1.45e+07 | 1.000 | T |
| CEC14_F22: Hybrid Function 6 | **3.02e+03** | 3.94e+03 | **4.61e+03** | 5.22e+03 | **4.50e+03** | 5.36e+03 | **9.34e+02** | 9.79e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.46e+02 | **2.48e+02** | 2.66e+02 | **2.58e+02** | 2.66e+02 | **2.58e+02** | 8.97e+00 | **4.92e+00** | 0.001 | L |
| CEC14_F24: Composition Function 2 | 3.26e+02 | **3.15e+02** | 3.56e+02 | **3.34e+02** | 3.57e+02 | **3.36e+02** | 1.20e+01 | **9.92e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.52e+02 | **2.39e+02** | 2.64e+02 | **2.52e+02** | 2.65e+02 | **2.53e+02** | 9.83e+00 | **8.01e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 7.41e-01 | 7.30e-01 | 0.567 | T |
| CEC14_F27: Composition Function 5 | 1.33e+03 | **1.25e+03** | 1.50e+03 | **1.38e+03** | 1.49e+03 | **1.40e+03** | 9.02e+01 | **9.44e+01** | 0.002 | L |
| CEC14_F28: Composition Function 6 | **1.82e+03** | 2.37e+03 | **2.61e+03** | 4.05e+03 | **2.95e+03** | 4.13e+03 | **9.28e+02** | 1.08e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **2.13e+07** | 2.21e+07 | **1.90e+08** | 2.28e+08 | **1.82e+08** | 2.49e+08 | **7.84e+07** | 1.11e+08 | 0.011 | W |
| CEC14_F2: Rotated Bent Cigar Function | 5.23e+09 | 3.85e+09 | 1.03e+10 | 8.64e+09 | 1.00e+10 | 8.81e+09 | 2.38e+09 | 2.94e+09 | 0.567 | T |
| CEC14_F30: Composition Function 8 | **2.29e+08** | 3.67e+08 | **8.06e+08** | 1.38e+09 | **9.19e+08** | 1.80e+09 | **5.51e+08** | 1.20e+09 | 0.005 | W |
| CEC14_F3: Rotated Discus Function | 5.16e+04 | **4.30e+04** | 8.03e+04 | **6.68e+04** | 8.04e+04 | **6.92e+04** | 1.45e+04 | **1.55e+04** | 0.013 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 8.60e+02 | **4.61e+02** | 1.25e+03 | **9.83e+02** | 1.31e+03 | **9.82e+02** | 2.67e+02 | **2.49e+02** | <0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.12e+01 | 2.10e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.46e-02 | 4.65e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.92e+01 | 3.54e+01 | 4.72e+01 | 4.37e+01 | 4.74e+01 | 4.45e+01 | 4.64e+00 | 4.91e+00 | 0.106 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 5.96e+01 | 3.29e+01 | 1.17e+02 | 8.65e+01 | 1.11e+02 | 8.70e+01 | 3.05e+01 | 2.77e+01 | 0.065 | T |
| CEC14_F8: Shifted Rastrigin’s Function | **2.39e+02** | 2.28e+02 | **2.90e+02** | 3.52e+02 | **2.99e+02** | 3.44e+02 | **3.76e+01** | 7.04e+01 | 0.033 | W |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 3.05e+02 | 2.91e+02 | 3.88e+02 | 3.81e+02 | 3.92e+02 | 3.86e+02 | 5.84e+01 | 4.98e+01 | 1.000 | T |

**Table A92. CEC2014, D = 50, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 5.68e+03 | 5.25e+03 | 1.21e+04 | 1.25e+04 | 1.13e+04 | 1.08e+04 | 2.55e+03 | 3.32e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.05e+03 | 7.12e+03 | 1.41e+04 | 1.36e+04 | 1.36e+04 | 1.25e+04 | 1.79e+03 | 2.29e+03 | 0.298 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.35e+00 | 3.55e+00 | 3.97e+00 | 4.06e+00 | 4.00e+00 | 4.06e+00 | 3.79e-01 | 2.67e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 3.80e-01 | 4.12e-01 | 5.71e-01 | 6.14e-01 | 5.78e-01 | 6.30e-01 | 9.11e-02 | 1.08e-01 | 0.644 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.44e-01** | 3.13e-01 | **3.54e-01** | 4.16e-01 | **3.71e-01** | 1.78e+00 | **8.55e-02** | 3.06e+00 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 6.53e+01 | 4.03e+01 | 1.27e+02 | 9.67e+01 | 1.79e+02 | 1.53e+02 | 1.48e+02 | 1.74e+02 | 0.533 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.09e+01 | **2.11e+01** | 2.24e+01 | **2.17e+01** | 2.23e+01 | **2.18e+01** | 4.73e-01 | **4.41e-01** | 0.001 | L |
| CEC14_F17: Hybrid Function 1 | **6.90e+05** | 1.55e+06 | **2.19e+06** | 4.69e+06 | **2.29e+06** | 5.02e+06 | **9.34e+05** | 2.72e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.16e+04** | 5.40e+05 | **1.31e+05** | 1.11e+06 | **1.34e+05** | 1.11e+06 | **2.38e+04** | 3.57e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **5.00e+01** | 3.57e+02 | **1.87e+02** | 2.53e+03 | **1.07e+03** | 1.60e+04 | **1.69e+03** | 3.02e+04 | 0.002 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.71e+07** | 2.21e+07 | **4.56e+07** | 8.23e+07 | **4.66e+07** | 8.22e+07 | **1.90e+07** | 3.32e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.29e+05** | 1.50e+05 | **1.83e+05** | 2.53e+05 | **1.88e+05** | 5.04e+06 | **3.27e+04** | 1.75e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **4.57e+05** | 1.34e+06 | **1.97e+06** | 4.20e+06 | **2.56e+06** | 5.48e+06 | **1.97e+06** | 4.14e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.13e+03** | 2.79e+03 | **3.17e+03** | 5.06e+03 | **3.21e+03** | 4.98e+03 | **9.69e+02** | 1.21e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.38e+02 | **2.37e+02** | 2.43e+02 | **2.38e+02** | 2.43e+02 | **2.39e+02** | 3.89e+00 | **2.06e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 3.04e+02 | **2.69e+02** | 3.24e+02 | **2.97e+02** | 3.21e+02 | **2.90e+02** | 7.79e+00 | **1.27e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.32e+02 | **2.26e+02** | 2.54e+02 | **2.37e+02** | 2.53e+02 | **2.37e+02** | 1.11e+01 | **5.87e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.21e+02 | 1.18e+02 | 4.14e+01 | 3.85e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.02e+03 | **9.08e+02** | 1.30e+03 | **1.11e+03** | 1.29e+03 | **1.11e+03** | 1.22e+02 | **1.12e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **1.38e+03** | 1.69e+03 | **1.62e+03** | 2.42e+03 | **1.71e+03** | 2.65e+03 | **3.10e+02** | 8.58e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 9.93e+05 | 2.29e+06 | 1.52e+07 | 2.87e+07 | 1.95e+07 | 5.64e+07 | 1.61e+07 | 5.99e+07 | 0.204 | T |
| CEC14_F2: Rotated Bent Cigar Function | **6.03e+08** | 7.12e+08 | **1.18e+09** | 2.57e+09 | **1.20e+09** | 2.91e+09 | **3.45e+08** | 1.66e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.22e+07** | 1.20e+08 | **1.33e+08** | 3.85e+08 | **1.33e+08** | 4.34e+08 | **7.65e+07** | 3.08e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 4.34e+04 | **2.54e+04** | 6.33e+04 | **4.77e+04** | 6.41e+04 | **4.70e+04** | 1.61e+04 | **1.12e+04** | <0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 3.11e+02 | 1.68e+02 | 4.56e+02 | 3.99e+02 | 4.75e+02 | 4.15e+02 | 1.00e+02 | 1.35e+02 | 0.470 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.40e-02 | 4.25e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.34e+01 | **2.44e+01** | 3.90e+01 | **3.13e+01** | 3.91e+01 | **3.15e+01** | 3.74e+00 | **3.53e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **6.71e+00** | 6.67e+00 | **1.36e+01** | 2.02e+01 | **1.48e+01** | 2.34e+01 | **6.70e+00** | 1.46e+01 | 0.021 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.24e+02 | 8.71e+01 | 1.71e+02 | 1.67e+02 | 1.74e+02 | 1.98e+02 | 3.27e+01 | 8.31e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.82e+02 | 1.48e+02 | 2.34e+02 | 2.43e+02 | 2.46e+02 | 2.72e+02 | 5.11e+01 | 9.66e+01 | 1.000 | T |

**Table A93. CEC2014, D = 50, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.91e+03 | 3.65e+03 | 1.26e+04 | 7.29e+03 | 1.12e+04 | 8.96e+03 | 3.25e+03 | 3.49e+03 | 0.120 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.07e+03 | 4.80e+03 | 1.41e+04 | 1.36e+04 | 1.38e+04 | 1.23e+04 | 1.34e+03 | 3.01e+03 | 0.187 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.65e+00 | 2.32e+00 | 4.13e+00 | 3.97e+00 | 4.14e+00 | 3.91e+00 | 2.82e-01 | 4.62e-01 | 0.255 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.26e-01** | 5.31e-01 | **5.73e-01** | 6.30e-01 | **5.63e-01** | 6.56e-01 | **1.08e-01** | 8.64e-02 | 0.017 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.64e-01** | 3.32e-01 | **3.74e-01** | 4.13e-01 | **4.20e-01** | 7.46e-01 | **1.49e-01** | 5.69e-01 | 0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 4.68e+01 | 3.12e+01 | 6.71e+01 | 5.21e+01 | 7.73e+01 | 1.22e+02 | 2.87e+01 | 1.71e+02 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.12e+01 | 2.09e+01 | 2.21e+01 | 2.19e+01 | 2.21e+01 | 2.18e+01 | 5.12e-01 | 5.23e-01 | 0.157 | T |
| CEC14_F17: Hybrid Function 1 | **3.97e+05** | 9.30e+05 | **1.27e+06** | 3.10e+06 | **1.27e+06** | 3.69e+06 | **5.31e+05** | 2.70e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.80e+04** | 2.51e+05 | **1.26e+05** | 6.01e+05 | **1.27e+05** | 6.62e+05 | **2.74e+04** | 2.64e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.80e+01** | 2.71e+02 | **6.60e+01** | 1.45e+03 | **1.08e+03** | 1.39e+04 | **2.09e+03** | 3.23e+04 | 0.033 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **6.50e+06** | 2.48e+07 | **1.74e+07** | 6.01e+07 | **2.13e+07** | 6.81e+07 | **8.87e+06** | 4.11e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.11e+05** | 1.62e+05 | **1.60e+05** | 2.68e+05 | **1.70e+05** | 1.35e+07 | **3.71e+04** | 6.26e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.46e+04** | 9.47e+05 | **9.84e+05** | 3.35e+06 | **1.11e+06** | 3.83e+06 | **7.02e+05** | 2.34e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.45e+03** | 2.56e+03 | **2.36e+03** | 4.82e+03 | **2.50e+03** | 4.89e+03 | **7.08e+02** | 1.33e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.36e+02 | **2.36e+02** | 2.37e+02 | **2.36e+02** | 2.37e+02 | **2.36e+02** | 1.14e+00 | **2.35e-01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 3.00e+02 | **2.43e+02** | 3.14e+02 | **2.64e+02** | 3.14e+02 | **2.63e+02** | 6.99e+00 | **5.77e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.27e+02 | **2.20e+02** | 2.55e+02 | **2.31e+02** | 2.54e+02 | **2.31e+02** | 1.10e+01 | **6.24e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.11e+02 | 1.11e+02 | 3.10e+01 | 3.10e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.06e+03 | **7.42e+02** | 1.32e+03 | **9.77e+02** | 1.30e+03 | **9.88e+02** | 1.22e+02 | **1.10e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **1.26e+03** | 1.51e+03 | **1.53e+03** | 1.90e+03 | **1.56e+03** | 2.21e+03 | **2.42e+02** | 6.70e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **3.23e+05** | 4.34e+05 | **3.85e+06** | 2.38e+07 | **4.94e+06** | 3.92e+07 | **4.51e+06** | 5.37e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **3.11e+07** | 3.86e+08 | **1.14e+08** | 2.04e+09 | **1.62e+08** | 2.13e+09 | **1.38e+08** | 1.26e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.32e+07** | 1.99e+07 | **4.45e+07** | 1.77e+08 | **4.65e+07** | 2.22e+08 | **2.70e+07** | 1.29e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 2.54e+04 | **2.32e+04** | 5.46e+04 | **3.58e+04** | 5.59e+04 | **3.75e+04** | 2.26e+04 | **8.75e+03** | 0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.85e+02 | 1.88e+02 | 2.95e+02 | 3.17e+02 | 3.07e+02 | 3.29e+02 | 7.88e+01 | 1.09e+02 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.10e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.67e-02 | 4.01e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.06e+01 | **1.99e+01** | 3.85e+01 | **2.85e+01** | 3.86e+01 | **2.79e+01** | 3.63e+00 | **3.69e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.30e+00** | 5.82e+00 | **2.40e+00** | 1.49e+01 | **2.59e+00** | 1.90e+01 | **9.32e-01** | 1.26e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.07e+02 | 8.57e+01 | 1.49e+02 | 1.60e+02 | 1.54e+02 | 1.72e+02 | 2.52e+01 | 6.94e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.46e+02 | 1.29e+02 | 2.00e+02 | 1.76e+02 | 2.06e+02 | 2.04e+02 | 3.26e+01 | 8.46e+01 | 1.000 | T |

**Table A94. CEC2014, D = 50, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.78e+03 | **3.28e+03** | 1.21e+04 | **6.82e+03** | 1.08e+04 | **8.24e+03** | 3.19e+03 | **3.49e+03** | 0.017 | L |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.31e+04 | **4.78e+03** | 1.40e+04 | **1.09e+04** | 1.40e+04 | **1.03e+04** | 3.87e+02 | **3.74e+03** | 0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | **3.39e+00** | 3.21e+00 | **3.99e+00** | 4.15e+00 | **3.97e+00** | 4.14e+00 | **3.01e-01** | 3.37e-01 | 0.036 | W |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.14e-01 | 4.40e-01 | 6.11e-01 | 6.64e-01 | 6.04e-01 | 6.59e-01 | 9.41e-02 | 1.25e-01 | 0.279 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.62e-01** | 2.74e-01 | **3.48e-01** | 3.91e-01 | **3.62e-01** | 8.88e-01 | **9.78e-02** | 1.57e+00 | 0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 3.20e+01 | 3.05e+01 | 5.39e+01 | 6.56e+01 | 5.57e+01 | 9.69e+01 | 1.29e+01 | 9.92e+01 | 0.279 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.11e+01 | **2.03e+01** | 2.22e+01 | **2.17e+01** | 2.22e+01 | **2.16e+01** | 4.70e-01 | **4.73e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **2.42e+05** | 9.72e+05 | **6.64e+05** | 3.09e+06 | **8.54e+05** | 3.44e+06 | **5.05e+05** | 2.24e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.50e+04** | 2.06e+05 | **1.22e+05** | 2.90e+05 | **1.26e+05** | 3.59e+05 | **2.50e+04** | 1.83e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.27e+01** | 1.50e+02 | **5.31e+01** | 2.22e+03 | **2.29e+02** | 2.70e+04 | **4.92e+02** | 7.57e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.29e+06** | 2.10e+07 | **1.07e+07** | 5.21e+07 | **1.23e+07** | 5.84e+07 | **6.28e+06** | 2.79e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.02e+05** | 1.64e+05 | **1.58e+05** | 2.26e+05 | **1.54e+05** | 2.94e+05 | **3.46e+04** | 3.76e+05 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.05e+05** | 4.59e+05 | **5.45e+05** | 2.63e+06 | **6.92e+05** | 3.17e+06 | **5.61e+05** | 2.70e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.53e+03** | 2.80e+03 | **2.45e+03** | 4.88e+03 | **2.57e+03** | 5.03e+03 | **7.38e+02** | 1.07e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 1.51e+00 | 1.34e-01 | 1.000 | T |
| CEC14_F24: Composition Function 2 | 2.97e+02 | **2.02e+02** | 3.11e+02 | **2.05e+02** | 3.11e+02 | **2.10e+02** | 8.46e+00 | **1.28e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.31e+02 | **2.18e+02** | 2.54e+02 | **2.29e+02** | 2.54e+02 | **2.29e+02** | 1.05e+01 | **5.02e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.24e+02 | 1.21e+02 | 4.32e+01 | 4.09e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.18e+03 | **7.79e+02** | 1.37e+03 | **9.27e+02** | 1.38e+03 | **9.10e+02** | 1.15e+02 | **7.67e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.25e+03 | 1.45e+03 | 1.67e+03 | 1.99e+03 | 1.78e+03 | 2.06e+03 | 4.94e+02 | 5.02e+02 | 0.467 | T |
| CEC14_F29: Composition Function 7 | **6.88e+04** | 1.31e+06 | **5.57e+05** | 1.16e+07 | **2.17e+06** | 3.25e+07 | **7.79e+06** | 4.33e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.02e+05** | 7.54e+08 | **6.26e+06** | 1.72e+09 | **8.46e+06** | 2.15e+09 | **9.04e+06** | 1.10e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.81e+06** | 1.66e+07 | **9.53e+06** | 1.43e+08 | **1.24e+07** | 1.65e+08 | **7.12e+06** | 1.05e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 8.32e+03 | 1.70e+04 | 4.03e+04 | 3.21e+04 | 3.89e+04 | 3.40e+04 | 1.66e+04 | 1.11e+04 | 0.842 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **1.45e+02** | 1.55e+02 | **2.20e+02** | 3.02e+02 | **2.26e+02** | 3.13e+02 | **4.78e+01** | 1.09e+02 | 0.005 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.10e-02 | 4.21e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.20e+01 | **1.97e+01** | 3.95e+01 | **2.65e+01** | 3.96e+01 | **2.61e+01** | 3.61e+00 | **3.24e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **4.22e-01** | 7.09e+00 | **1.06e+00** | 1.64e+01 | **1.27e+00** | 2.03e+01 | **8.62e-01** | 1.48e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 8.88e+01 | 1.03e+02 | 1.54e+02 | 1.38e+02 | 1.50e+02 | 1.63e+02 | 2.70e+01 | 8.19e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.36e+02 | 9.82e+01 | 2.20e+02 | 1.88e+02 | 2.25e+02 | 2.22e+02 | 4.69e+01 | 1.07e+02 | 1.000 | T |

**Table A95. CEC2014, D = 50, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.42e+03 | 3.79e+03 | 9.12e+03 | 5.24e+03 | 9.18e+03 | 7.08e+03 | 3.97e+03 | 3.75e+03 | 0.330 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 6.43e+03 | **5.31e+03** | 1.41e+04 | **7.22e+03** | 1.39e+04 | **8.87e+03** | 1.45e+03 | **3.58e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.38e+00 | 3.43e+00 | 3.96e+00 | 4.03e+00 | 3.97e+00 | 4.04e+00 | 3.30e-01 | 3.40e-01 | 0.904 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.38e-01** | 5.40e-01 | **5.89e-01** | 6.97e-01 | **5.81e-01** | 6.97e-01 | **9.22e-02** | 8.47e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.63e-01** | 2.80e-01 | **3.51e-01** | 4.11e-01 | **3.67e-01** | 1.60e+00 | **9.51e-02** | 3.72e+00 | 0.003 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.82e+01 | 2.30e+01 | 5.69e+01 | 6.98e+01 | 5.96e+01 | 2.18e+02 | 2.09e+01 | 5.60e+02 | 0.198 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.94e+01 | 2.01e+01 | 2.19e+01 | 2.17e+01 | 2.19e+01 | 2.16e+01 | 8.65e-01 | 4.89e-01 | 0.420 | T |
| CEC14_F17: Hybrid Function 1 | **2.07e+05** | 5.36e+05 | **4.93e+05** | 2.41e+06 | **6.29e+05** | 2.91e+06 | **3.71e+05** | 1.80e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.94e+04** | 1.54e+05 | **1.24e+05** | 2.35e+05 | **1.28e+05** | 2.56e+05 | **2.53e+04** | 7.97e+04 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.52e+01** | 1.42e+02 | **5.67e+01** | 1.58e+03 | **3.56e+02** | 1.96e+04 | **9.17e+02** | 4.53e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.92e+06** | 2.66e+07 | **7.30e+06** | 6.25e+07 | **8.30e+06** | 6.92e+07 | **3.33e+06** | 3.15e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **7.41e+04** | 1.44e+05 | **1.38e+05** | 2.71e+05 | **1.41e+05** | 1.32e+08 | **3.59e+04** | 6.71e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.73e+04** | 3.89e+05 | **3.19e+05** | 1.58e+06 | **3.94e+05** | 2.53e+06 | **2.61e+05** | 2.84e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **8.01e+02** | 2.44e+03 | **2.23e+03** | 4.45e+03 | **2.27e+03** | 4.71e+03 | **7.15e+02** | 1.26e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.36e+02** | 2.36e+02 | **6.41e-01** | 1.96e-01 | 0.048 | W |
| CEC14_F24: Composition Function 2 | 2.98e+02 | **2.00e+02** | 3.08e+02 | **2.00e+02** | 3.10e+02 | **2.01e+02** | 7.23e+00 | **2.37e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.29e+02 | **2.20e+02** | 2.52e+02 | **2.30e+02** | 2.53e+02 | **2.30e+02** | 1.18e+01 | **5.55e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 2.00e+02 | 1.44e+02 | 1.54e+02 | 5.05e+01 | 5.08e+01 | 0.420 | T |
| CEC14_F27: Composition Function 5 | 1.15e+03 | **7.54e+02** | 1.37e+03 | **8.73e+02** | 1.39e+03 | **9.03e+02** | 1.16e+02 | **1.11e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.21e+03 | 1.36e+03 | 1.58e+03 | 1.70e+03 | 1.76e+03 | 1.95e+03 | 4.79e+02 | 5.38e+02 | 0.420 | T |
| CEC14_F29: Composition Function 7 | **4.94e+04** | 9.36e+05 | **1.74e+05** | 2.78e+07 | **2.17e+05** | 5.30e+07 | **1.48e+05** | 7.11e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **4.92e+03** | 6.33e+08 | **5.51e+04** | 1.88e+09 | **1.69e+06** | 2.12e+09 | **7.70e+06** | 1.41e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.77e+06** | 2.33e+07 | **4.66e+06** | 1.01e+08 | **4.58e+06** | 1.31e+08 | **2.08e+06** | 1.03e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.03e+03** | 1.77e+04 | **2.28e+04** | 3.43e+04 | **2.36e+04** | 3.26e+04 | **1.14e+04** | 8.80e+03 | 0.010 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **8.62e+01** | 2.02e+02 | **1.85e+02** | 3.44e+02 | **1.90e+02** | 3.52e+02 | **4.55e+01** | 1.20e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.92e-02 | 3.70e-02 | 0.904 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.42e+01 | **1.96e+01** | 4.28e+01 | **2.70e+01** | 4.33e+01 | **2.68e+01** | 4.99e+00 | **4.43e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.42e-02** | 3.56e+00 | **2.67e-01** | 1.60e+01 | **3.10e-01** | 1.77e+01 | **2.31e-01** | 9.52e+00 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.17e+02 | **9.70e+01** | 1.71e+02 | **1.49e+02** | 1.69e+02 | **1.44e+02** | 2.49e+01 | **3.10e+01** | 0.006 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.31e+02 | 1.16e+02 | 2.23e+02 | 1.78e+02 | 2.32e+02 | 2.02e+02 | 4.92e+01 | 8.70e+01 | 0.198 | T |

**Table A96. CEC2014, D = 50, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 2.61e+03 | 3.80e+03 | 6.77e+03 | 5.33e+03 | 8.21e+03 | 5.75e+03 | 4.27e+03 | 2.02e+03 | 0.210 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.73e+03 | **4.63e+03** | 1.41e+04 | **7.63e+03** | 1.38e+04 | **9.77e+03** | 1.62e+03 | **4.04e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.41e+00 | 2.56e+00 | 4.10e+00 | 4.15e+00 | 4.06e+00 | 4.07e+00 | 3.23e-01 | 4.21e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.22e-01** | 5.45e-01 | **6.08e-01** | 6.97e-01 | **5.95e-01** | 6.94e-01 | **7.83e-02** | 7.31e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.87e-01** | 2.96e-01 | **3.42e-01** | 9.23e-01 | **3.57e-01** | 2.12e+00 | **8.04e-02** | 4.90e+00 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.47e+01 | 3.07e+01 | 5.42e+01 | 6.11e+01 | 5.80e+01 | 8.08e+01 | 2.54e+01 | 4.85e+01 | 0.714 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.06e+01 | **2.00e+01** | 2.20e+01 | **2.16e+01** | 2.20e+01 | **2.15e+01** | 6.23e-01 | **5.49e-01** | 0.031 | L |
| CEC14_F17: Hybrid Function 1 | **2.22e+05** | 5.92e+05 | **4.07e+05** | 3.38e+06 | **5.26e+05** | 3.29e+06 | **3.13e+05** | 1.82e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.98e+04** | 1.31e+05 | **1.26e+05** | 2.02e+05 | **1.30e+05** | 2.99e+05 | **2.40e+04** | 3.75e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.92e+01** | 5.00e+01 | **5.94e+01** | 1.12e+03 | **2.25e+02** | 1.88e+04 | **4.91e+02** | 5.71e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.12e+06** | 2.08e+07 | **6.97e+06** | 5.49e+07 | **7.67e+06** | 6.33e+07 | **3.72e+06** | 3.26e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **8.30e+04** | 1.36e+05 | **1.34e+05** | 2.58e+05 | **1.39e+05** | 1.04e+07 | **3.33e+04** | 3.86e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.19e+05** | 3.70e+05 | **3.45e+05** | 1.83e+06 | **4.18e+05** | 2.98e+06 | **2.17e+05** | 3.18e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **9.32e+02** | 3.51e+03 | **2.26e+03** | 5.00e+03 | **2.21e+03** | 5.02e+03 | **7.03e+02** | 8.59e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.52e-02** | 2.08e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.91e+02 | **2.00e+02** | 3.06e+02 | **2.00e+02** | 3.06e+02 | **2.00e+02** | 7.98e+00 | **1.34e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.21e+02 | **2.20e+02** | 2.52e+02 | **2.27e+02** | 2.53e+02 | **2.28e+02** | 1.34e+01 | **5.25e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 1.01e+02 | 1.57e+02 | 1.47e+02 | 5.03e+01 | 5.09e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.16e+03 | **7.92e+02** | 1.38e+03 | **9.48e+02** | 1.37e+03 | **9.66e+02** | 8.64e+01 | **9.25e+01** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.28e+03 | 1.30e+03 | 1.67e+03 | 1.69e+03 | 1.71e+03 | 1.85e+03 | 3.25e+02 | 4.68e+02 | 0.920 | T |
| CEC14_F29: Composition Function 7 | **3.85e+04** | 4.86e+05 | **1.19e+05** | 6.29e+06 | **1.84e+05** | 3.25e+07 | **2.77e+05** | 6.20e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **8.57e+02** | 5.82e+08 | **2.66e+04** | 1.51e+09 | **1.17e+07** | 1.99e+09 | **4.88e+07** | 1.24e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.10e+06** | 8.37e+06 | **3.61e+06** | 1.49e+08 | **4.26e+06** | 1.50e+08 | **2.74e+06** | 1.03e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.67e+03** | 1.81e+04 | **1.88e+04** | 3.15e+04 | **2.16e+04** | 3.15e+04 | **1.12e+04** | 6.00e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **9.48e+01** | 1.84e+02 | **1.68e+02** | 3.04e+02 | **1.70e+02** | 3.57e+02 | **3.59e+01** | 1.52e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.09e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.87e-02 | 6.19e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.49e+01 | **1.84e+01** | 4.28e+01 | **2.47e+01** | 4.28e+01 | **2.49e+01** | 3.78e+00 | **4.15e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.24e-02** | 7.65e+00 | **1.41e-01** | 1.84e+01 | **2.72e-01** | 2.26e+01 | **2.80e-01** | 1.25e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.23e+02 | 1.01e+02 | 1.81e+02 | 1.55e+02 | 1.81e+02 | 1.90e+02 | 2.65e+01 | 9.45e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.55e+02 | 1.12e+02 | 2.35e+02 | 1.77e+02 | 2.34e+02 | 2.09e+02 | 4.13e+01 | 1.08e+02 | 0.644 | T |

**Table A97. CEC2014, D = 50, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.02e+03 | 3.04e+03 | 4.99e+03 | 5.47e+03 | 6.48e+03 | 6.14e+03 | 3.80e+03 | 2.69e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 7.78e+03 | **3.73e+03** | 1.39e+04 | **7.07e+03** | 1.35e+04 | **9.18e+03** | 1.61e+03 | **4.11e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.15e+00 | 2.68e+00 | 4.00e+00 | 4.02e+00 | 3.91e+00 | 3.92e+00 | 3.69e-01 | 4.11e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.71e-01** | 4.55e-01 | **5.54e-01** | 6.88e-01 | **5.67e-01** | 7.00e-01 | **1.04e-01** | 1.09e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | 2.55e-01 | 2.61e-01 | 3.40e-01 | 3.70e-01 | 4.05e-01 | 1.47e+00 | 2.13e-01 | 3.36e+00 | 0.177 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.11e+01 | 2.62e+01 | 7.08e+01 | 8.77e+01 | 8.92e+01 | 1.35e+02 | 7.20e+01 | 1.35e+02 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 2.00e+01 | 1.94e+01 | 2.19e+01 | 2.16e+01 | 2.19e+01 | 2.16e+01 | 7.33e-01 | 6.26e-01 | 0.177 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+05** | 6.65e+05 | **3.22e+05** | 2.35e+06 | **3.62e+05** | 2.82e+06 | **1.99e+05** | 1.66e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **7.05e+04** | 1.51e+05 | **1.35e+05** | 1.96e+05 | **1.37e+05** | 2.24e+05 | **2.50e+04** | 1.43e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.97e+01** | 5.59e+01 | **5.45e+01** | 1.28e+03 | **7.50e+01** | 7.69e+03 | **6.14e+01** | 1.70e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.59e+06** | 1.82e+07 | **5.50e+06** | 6.19e+07 | **5.40e+06** | 6.10e+07 | **1.75e+06** | 2.89e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **5.58e+04** | 1.67e+05 | **9.85e+04** | 2.39e+05 | **1.09e+05** | 1.33e+07 | **3.52e+04** | 7.14e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.68e+04** | 6.12e+05 | **2.74e+05** | 1.71e+06 | **3.69e+05** | 2.76e+06 | **2.93e+05** | 2.57e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.15e+03** | 2.67e+03 | **2.24e+03** | 4.63e+03 | **2.39e+03** | 4.72e+03 | **7.97e+02** | 8.82e+02 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.26e-02** | 1.53e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.96e+02 | **2.00e+02** | 3.11e+02 | **2.00e+02** | 3.14e+02 | **2.00e+02** | 1.33e+01 | **3.54e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.23e+02 | **2.20e+02** | 2.53e+02 | **2.29e+02** | 2.51e+02 | **2.29e+02** | 1.30e+01 | **5.38e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.54e+02 | 1.60e+02 | 5.07e+01 | 6.36e+01 | 0.602 | T |
| CEC14_F27: Composition Function 5 | 1.23e+03 | **7.56e+02** | 1.46e+03 | **9.60e+02** | 1.48e+03 | **9.73e+02** | 1.23e+02 | **1.04e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.30e+03 | 1.28e+03 | 1.85e+03 | 1.78e+03 | 1.95e+03 | 2.03e+03 | 4.52e+02 | 6.52e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **2.29e+04** | 9.91e+05 | **5.27e+04** | 7.83e+06 | **1.27e+05** | 3.05e+07 | **1.68e+05** | 4.28e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **9.14e+01** | 4.19e+08 | **7.73e+03** | 2.49e+09 | **3.09e+04** | 2.62e+09 | **8.54e+04** | 1.51e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.78e+05** | 2.60e+07 | **1.44e+06** | 9.97e+07 | **1.80e+06** | 1.24e+08 | **1.45e+06** | 9.33e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.74e+03** | 1.25e+04 | **1.29e+04** | 2.96e+04 | **1.64e+04** | 3.21e+04 | **9.95e+03** | 1.00e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.65e+01** | 2.16e+02 | **1.49e+02** | 3.49e+02 | **1.55e+02** | 4.30e+02 | **4.96e+01** | 2.12e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.15e-02 | 4.15e-02 | 0.821 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.77e+01 | **1.78e+01** | 4.49e+01 | **2.62e+01** | 4.50e+01 | **2.64e+01** | 4.21e+00 | **2.97e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **4.61e-04** | 9.49e+00 | **3.14e-02** | 2.30e+01 | **1.04e-01** | 2.77e+01 | **1.77e-01** | 1.62e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.50e+02 | **9.66e+01** | 1.96e+02 | **1.45e+02** | 1.98e+02 | **1.64e+02** | 3.32e+01 | **7.06e+01** | 0.013 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.86e+02 | 1.23e+02 | 2.65e+02 | 1.71e+02 | 2.65e+02 | 2.06e+02 | 3.88e+01 | 9.60e+01 | 0.102 | T |

**Table A98. CEC2014, D = 50, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.42e+03 | 3.77e+03 | 4.84e+03 | 5.32e+03 | 4.84e+03 | 6.34e+03 | 9.15e+02 | 2.86e+03 | 0.061 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.11e+03 | **4.43e+03** | 1.40e+04 | **1.36e+04** | 1.30e+04 | **1.04e+04** | 2.71e+03 | **4.13e+03** | 0.026 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 2.61e+00 | 3.05e+00 | 4.06e+00 | 4.07e+00 | 3.94e+00 | 4.04e+00 | 4.22e-01 | 4.37e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.74e-01** | 5.07e-01 | **5.64e-01** | 7.01e-01 | **5.81e-01** | 7.07e-01 | **1.14e-01** | 1.12e-01 | 0.004 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.18e-01** | 2.74e-01 | **3.49e-01** | 3.70e-01 | **3.97e-01** | 4.53e+00 | **1.80e-01** | 6.72e+00 | 0.007 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.91e+01 | 3.20e+01 | 1.10e+02 | 9.22e+01 | 1.37e+02 | 2.76e+02 | 1.17e+02 | 5.01e+02 | 1.000 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.87e+01 | 2.10e+01 | 2.15e+01 | 2.15e+01 | 2.13e+01 | 2.16e+01 | 1.11e+00 | 3.72e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.10e+05** | 5.30e+05 | **2.48e+05** | 2.91e+06 | **2.63e+05** | 3.73e+06 | **1.11e+05** | 4.24e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.40e+04** | 1.37e+05 | **1.45e+05** | 1.96e+05 | **1.44e+05** | 4.18e+05 | **2.62e+04** | 6.61e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.95e+01** | 5.68e+01 | **5.67e+01** | 3.47e+02 | **8.37e+01** | 1.49e+04 | **5.23e+01** | 3.69e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.53e+06** | 1.74e+07 | **3.89e+06** | 6.05e+07 | **5.27e+06** | 6.86e+07 | **7.26e+06** | 3.69e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.22e+04** | 1.43e+05 | **7.70e+04** | 2.64e+05 | **7.88e+04** | 2.96e+07 | **2.79e+04** | 9.03e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **7.54e+04** | 3.70e+05 | **2.22e+05** | 1.87e+06 | **3.21e+05** | 3.13e+06 | **2.45e+05** | 2.86e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **1.08e+03** | 2.67e+03 | **1.90e+03** | 4.17e+03 | **2.00e+03** | 4.22e+03 | **7.29e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.34e-04** | 1.85e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 2.97e+02 | **2.00e+02** | 3.17e+02 | **2.00e+02** | 3.16e+02 | **2.00e+02** | 1.15e+01 | **2.49e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.14e+02 | **2.00e+02** | 2.54e+02 | **2.27e+02** | 2.54e+02 | **2.28e+02** | 1.66e+01 | **7.38e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 1.84e+02 | 1.72e+02 | 3.78e+01 | 5.83e+01 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 1.17e+03 | **7.75e+02** | 1.56e+03 | **9.85e+02** | 1.56e+03 | **1.00e+03** | 1.29e+02 | **1.29e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.41e+03 | 1.52e+03 | 2.03e+03 | 1.81e+03 | 2.29e+03 | 1.94e+03 | 7.57e+02 | 3.80e+02 | 0.284 | T |
| CEC14_F29: Composition Function 7 | **1.27e+04** | 5.91e+04 | **3.96e+04** | 2.66e+07 | **2.16e+06** | 4.75e+07 | **8.01e+06** | 5.03e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.11e+02** | 7.73e+08 | **9.08e+03** | 3.25e+09 | **1.61e+04** | 3.83e+09 | **3.42e+04** | 2.36e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.18e+05** | 3.13e+07 | **8.30e+05** | 9.98e+07 | **9.14e+05** | 1.35e+08 | **5.08e+05** | 9.59e+07 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.26e+03** | 1.92e+04 | **1.36e+04** | 3.30e+04 | **1.41e+04** | 3.53e+04 | **7.44e+03** | 9.43e+03 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.37e+01** | 2.06e+02 | **1.44e+02** | 4.18e+02 | **1.43e+02** | 4.53e+02 | **4.53e+01** | 2.00e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.14e-02 | 3.84e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 3.60e+01 | **1.93e+01** | 4.77e+01 | **2.59e+01** | 4.71e+01 | **2.63e+01** | 4.38e+00 | **4.38e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **2.86e-05** | 9.37e+00 | **5.64e-02** | 2.72e+01 | **1.53e-01** | 3.40e+01 | **2.91e-01** | 1.91e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.21e+02 | **1.26e+02** | 2.26e+02 | **1.55e+02** | 2.24e+02 | **1.66e+02** | 4.70e+01 | **5.96e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.73e+02 | **1.24e+02** | 2.90e+02 | **1.88e+02** | 2.99e+02 | **1.82e+02** | 6.76e+01 | **3.06e+01** | <0.001 | L |

**Table A99. CEC2014, D = 50, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.33e+03 | 3.19e+03 | 5.52e+03 | 4.86e+03 | 5.47e+03 | 5.39e+03 | 9.41e+02 | 2.03e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.51e+03 | 4.79e+03 | 1.35e+04 | 1.24e+04 | 1.08e+04 | 1.02e+04 | 3.83e+03 | 4.10e+03 | 1.000 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.51e+00 | 3.03e+00 | 3.97e+00 | 3.98e+00 | 3.99e+00 | 3.93e+00 | 2.27e-01 | 3.69e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.84e-01** | 5.05e-01 | **5.77e-01** | 7.78e-01 | **6.05e-01** | 7.76e-01 | **1.24e-01** | 1.41e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.56e-01** | 2.88e-01 | **3.50e-01** | 3.81e+00 | **4.01e-01** | 9.05e+00 | **1.76e-01** | 1.13e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 5.99e+01 | 4.73e+01 | 2.00e+02 | 3.46e+02 | 3.47e+02 | 7.49e+02 | 4.39e+02 | 1.66e+03 | 0.644 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.99e+01 | 2.04e+01 | 2.19e+01 | 2.16e+01 | 2.18e+01 | 2.15e+01 | 8.45e-01 | 4.38e-01 | 0.614 | T |
| CEC14_F17: Hybrid Function 1 | **1.19e+05** | 5.65e+05 | **2.86e+05** | 3.28e+06 | **2.94e+05** | 3.23e+06 | **9.91e+04** | 2.11e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **8.48e+04** | 1.37e+05 | **1.38e+05** | 1.91e+05 | **1.44e+05** | 3.30e+05 | **3.04e+04** | 4.76e+05 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.89e+01** | 4.33e+01 | **8.64e+01** | 4.43e+02 | **1.00e+02** | 3.71e+04 | **7.17e+01** | 1.65e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.69e+06** | 2.28e+07 | **3.62e+06** | 7.20e+07 | **4.01e+06** | 7.65e+07 | **1.79e+06** | 3.86e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.24e+04** | 1.50e+05 | **5.82e+04** | 2.58e+05 | **6.17e+04** | 6.04e+06 | **2.23e+04** | 2.29e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.00e+04** | 4.44e+05 | **2.14e+05** | 1.99e+06 | **2.75e+05** | 3.33e+06 | **2.14e+05** | 3.61e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **5.85e+02** | 2.03e+03 | **2.53e+03** | 4.30e+03 | **2.47e+03** | 7.70e+04 | **9.30e+02** | 3.99e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **3.96e-03** | 8.63e-01 | <0.001 | W |
| CEC14_F24: Composition Function 2 | 3.01e+02 | **2.00e+02** | 3.19e+02 | **2.00e+02** | 3.19e+02 | **2.00e+02** | 1.10e+01 | **2.02e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.31e+02 | **2.00e+02** | 2.54e+02 | **2.29e+02** | 2.57e+02 | **2.28e+02** | 1.63e+01 | **1.16e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.00e+02 | 1.01e+02 | 2.00e+02 | 2.00e+02 | 1.87e+02 | 1.79e+02 | 3.43e+01 | 5.69e+01 | 0.685 | T |
| CEC14_F27: Composition Function 5 | 1.48e+03 | **8.33e+02** | 1.73e+03 | **9.97e+02** | 1.72e+03 | **1.02e+03** | 1.32e+02 | **1.08e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.44e+03 | 1.42e+03 | 2.21e+03 | 2.07e+03 | 2.34e+03 | 2.28e+03 | 7.03e+02 | 7.27e+02 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **1.54e+04** | 1.19e+06 | **4.17e+04** | 2.59e+07 | **5.20e+05** | 3.27e+07 | **2.49e+06** | 3.08e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.22e+01** | 5.91e+08 | **2.75e+03** | 6.15e+09 | **9.59e+03** | 7.45e+09 | **1.33e+04** | 4.63e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.00e+05** | 1.37e+07 | **5.86e+05** | 1.57e+08 | **8.31e+05** | 2.12e+08 | **7.83e+05** | 2.15e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.17e+03** | 1.84e+04 | **1.85e+04** | 4.20e+04 | **1.91e+04** | 4.35e+04 | **8.87e+03** | 1.19e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.99e+00** | 2.65e+02 | **1.55e+02** | 5.28e+02 | **1.43e+02** | 5.95e+02 | **6.54e+01** | 2.94e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.10e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.30e-02 | 3.97e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 4.15e+01 | **2.20e+01** | 5.19e+01 | **2.80e+01** | 5.17e+01 | **2.84e+01** | 4.80e+00 | **3.72e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.95e-06** | 1.56e+01 | **5.64e-02** | 5.21e+01 | **9.00e-01** | 5.82e+01 | **3.84e+00** | 3.24e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 1.44e+02 | **1.09e+02** | 2.42e+02 | **1.61e+02** | 2.31e+02 | **1.63e+02** | 5.04e+01 | **3.14e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 1.88e+02 | **1.10e+02** | 3.12e+02 | **2.02e+02** | 3.16e+02 | **2.23e+02** | 6.66e+01 | **8.41e+01** | 0.002 | L |

**Table A100. CEC2014, D = 50, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 3.71e+03 | 3.96e+03 | 5.99e+03 | 5.73e+03 | 6.37e+03 | 6.08e+03 | 1.71e+03 | 2.07e+03 | 0.920 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 5.53e+03 | **2.85e+03** | 1.06e+04 | **6.52e+03** | 1.05e+04 | **7.74e+03** | 3.70e+03 | **3.44e+03** | 0.012 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.36e+00 | 3.15e+00 | 4.07e+00 | 3.95e+00 | 4.05e+00 | 3.92e+00 | 2.89e-01 | 3.55e-01 | 0.920 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **3.72e-01** | 6.30e-01 | **6.16e-01** | 8.92e-01 | **7.68e-01** | 1.34e+00 | **6.29e-01** | 8.54e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.48e-01** | 3.15e-01 | **3.39e-01** | 2.63e+01 | **4.56e-01** | 2.89e+01 | **2.52e-01** | 1.94e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.51e+02** | 2.70e+02 | **8.81e+02** | 3.31e+03 | **2.14e+03** | 7.98e+03 | **4.85e+03** | 1.21e+04 | 0.014 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 1.93e+01 | 2.00e+01 | 2.17e+01 | 2.16e+01 | 2.16e+01 | 2.16e+01 | 7.24e-01 | 5.94e-01 | 0.920 | T |
| CEC14_F17: Hybrid Function 1 | **1.46e+05** | 3.28e+05 | **3.50e+05** | 3.19e+06 | **4.30e+05** | 4.27e+06 | **2.41e+05** | 2.64e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | 1.23e+05 | 1.21e+05 | 1.77e+05 | 2.04e+05 | 1.81e+05 | 2.78e+05 | 3.51e+04 | 3.69e+05 | 0.243 | T |
| CEC14_F19: Hybrid Function 3 | **5.09e+01** | 5.99e+01 | **1.09e+02** | 1.41e+03 | **4.74e+02** | 9.63e+03 | **1.04e+03** | 2.56e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.51e+06** | 2.77e+07 | **7.17e+06** | 9.33e+07 | **7.89e+06** | 1.08e+08 | **3.49e+06** | 6.12e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **3.84e+04** | 1.78e+05 | **1.07e+05** | 2.59e+05 | **1.10e+05** | 1.09e+08 | **3.99e+04** | 3.02e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **9.54e+04** | 6.32e+05 | **6.16e+05** | 3.75e+06 | **1.01e+06** | 6.42e+06 | **1.92e+06** | 6.07e+06 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 1.72e+03 | 2.52e+03 | 3.50e+03 | 4.04e+03 | 3.49e+03 | 4.06e+03 | 1.02e+03 | 8.25e+02 | 0.115 | T |
| CEC14_F23: Composition Function 1 | **2.35e+02** | 2.36e+02 | **2.35e+02** | 2.36e+02 | **2.36e+02** | 2.37e+02 | **2.97e+00** | 1.64e+00 | 0.010 | W |
| CEC14_F24: Composition Function 2 | 3.10e+02 | **2.00e+02** | 3.25e+02 | **2.00e+02** | 3.37e+02 | **2.00e+02** | 3.42e+01 | **1.74e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.11e+02 | **2.00e+02** | 2.54e+02 | **2.32e+02** | 2.50e+02 | **2.26e+02** | 2.91e+01 | **1.51e+01** | 0.002 | L |
| CEC14_F26: Composition Function 4 | 1.01e+02 | 1.01e+02 | 2.01e+02 | 2.00e+02 | 1.89e+02 | 1.90e+02 | 7.75e+01 | 5.13e+01 | 0.920 | T |
| CEC14_F27: Composition Function 5 | 1.71e+03 | **9.32e+02** | 1.93e+03 | **1.10e+03** | 1.93e+03 | **1.13e+03** | 1.31e+02 | **1.35e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 1.78e+03 | 1.76e+03 | 3.39e+03 | 2.71e+03 | 3.44e+03 | 2.90e+03 | 9.57e+02 | 9.53e+02 | 0.079 | T |
| CEC14_F29: Composition Function 7 | **9.94e+03** | 6.91e+05 | **8.24e+04** | 5.61e+07 | **5.34e+06** | 6.96e+07 | **1.17e+07** | 5.58e+07 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.72e+02** | 4.18e+09 | **5.01e+05** | 1.37e+10 | **6.77e+08** | 1.42e+10 | **2.08e+09** | 7.05e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.96e+05** | 5.17e+07 | **1.03e+06** | 1.69e+08 | **1.82e+06** | 2.33e+08 | **1.95e+06** | 1.86e+08 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.11e+04** | 3.56e+04 | **3.02e+04** | 5.68e+04 | **3.60e+04** | 5.53e+04 | **2.29e+04** | 1.13e+04 | 0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **7.52e+01** | 3.86e+02 | **1.63e+02** | 1.14e+03 | **1.56e+02** | 1.53e+03 | **4.09e+01** | 1.23e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.97e-02 | 2.94e-02 | 0.920 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 4.92e+01 | **2.26e+01** | 5.99e+01 | **3.19e+01** | 6.02e+01 | **3.15e+01** | 5.42e+00 | **3.65e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **9.99e-03** | 2.70e+01 | **2.70e-01** | 1.05e+02 | **7.73e-01** | 1.15e+02 | **1.13e+00** | 6.02e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 2.18e+02 | **1.57e+02** | 3.09e+02 | **2.07e+02** | 3.06e+02 | **2.17e+02** | 4.42e+01 | **5.54e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 2.77e+02 | **1.57e+02** | 4.32e+02 | **2.42e+02** | 4.38e+02 | **2.63e+02** | 8.66e+01 | **8.63e+01** | <0.001 | L |

**Table A101. CEC2014, D = 100, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **2.28e+04** | 2.56e+04 | **2.98e+04** | 3.10e+04 | **2.92e+04** | 3.05e+04 | **2.31e+03** | 1.59e+03 | 0.033 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.04e+04 | **2.63e+04** | 3.15e+04 | **3.09e+04** | 3.15e+04 | **3.06e+04** | 6.64e+02 | **1.52e+03** | 0.015 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.27e+00 | 4.23e+00 | 4.75e+00 | 4.73e+00 | 4.74e+00 | 4.71e+00 | 2.19e-01 | 2.06e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 4.10e+00 | **3.49e+00** | 4.77e+00 | **4.37e+00** | 4.71e+00 | **4.29e+00** | 3.07e-01 | **3.25e-01** | <0.001 | L |
| CEC14_F14: Shifted and Rotated HGBat Function | 1.68e+02 | **1.36e+02** | 2.32e+02 | **1.94e+02** | 2.34e+02 | **1.96e+02** | 2.84e+01 | **3.06e+01** | <0.001 | L |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 8.17e+04 | **5.39e+04** | 3.63e+05 | **1.53e+05** | 3.91e+05 | **2.10e+05** | 1.88e+05 | **1.51e+05** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.59e+01 | 4.57e+01 | 4.67e+01 | 4.67e+01 | 4.67e+01 | 4.67e+01 | 4.26e-01 | 4.87e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | 2.35e+07 | 3.45e+07 | 7.70e+07 | 5.79e+07 | 7.59e+07 | 7.15e+07 | 3.33e+07 | 4.13e+07 | 1.000 | T |
| CEC14_F18: Hybrid Function 2 | 1.77e+08 | **5.84e+07** | 4.49e+08 | **1.44e+08** | 4.75e+08 | **1.65e+08** | 2.13e+08 | **1.02e+08** | <0.001 | L |
| CEC14_F19: Hybrid Function 3 | 3.23e+06 | **2.88e+05** | 9.02e+06 | **1.67e+06** | 1.24e+07 | **3.44e+06** | 9.33e+06 | **3.91e+06** | <0.001 | L |
| CEC14_F1: Rotated High Conditioned Elliptic Function | 3.14e+08 | 4.81e+08 | 8.04e+08 | 8.30e+08 | 8.15e+08 | 8.35e+08 | 1.83e+08 | 2.28e+08 | 1.000 | T |
| CEC14_F20: Hybrid Function 4 | 2.89e+10 | **6.25e+07** | 6.01e+11 | **1.93e+10** | 9.27e+11 | **2.71e+10** | 1.05e+12 | **3.45e+10** | <0.001 | L |
| CEC14_F21: Hybrid Function 5 | 8.31e+07 | 6.36e+07 | 2.53e+08 | 1.80e+08 | 2.75e+08 | 2.22e+08 | 1.27e+08 | 1.45e+08 | 0.604 | T |
| CEC14_F22: Hybrid Function 6 | 6.34e+04 | **8.47e+03** | 1.21e+07 | **6.30e+04** | 4.58e+07 | **9.22e+05** | 1.08e+08 | **2.62e+06** | <0.001 | L |
| CEC14_F23: Composition Function 1 | 2.78e+02 | 2.76e+02 | 3.11e+02 | 3.02e+02 | 3.16e+02 | 3.03e+02 | 2.20e+01 | 1.24e+01 | 0.052 | T |
| CEC14_F24: Composition Function 2 | 6.14e+02 | **5.58e+02** | 6.55e+02 | **6.01e+02** | 6.58e+02 | **5.98e+02** | 2.20e+01 | **2.36e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.51e+02 | 3.41e+02 | 3.84e+02 | 3.74e+02 | 3.89e+02 | 3.78e+02 | 2.54e+01 | 2.35e+01 | 0.052 | T |
| CEC14_F26: Composition Function 4 | 1.06e+02 | 2.26e+02 | 2.38e+02 | 2.39e+02 | 2.35e+02 | 2.39e+02 | 2.63e+01 | 8.54e+00 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.99e+03 | **2.81e+03** | 3.40e+03 | **3.14e+03** | 3.38e+03 | **3.15e+03** | 1.41e+02 | **1.53e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **8.10e+03** | 1.07e+04 | **1.08e+04** | 1.47e+04 | **1.06e+04** | 1.44e+04 | **1.37e+03** | 1.53e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 2.49e+09 | 1.77e+09 | 3.92e+09 | 3.74e+09 | 3.99e+09 | 3.88e+09 | 6.64e+08 | 8.75e+08 | 1.000 | T |
| CEC14_F2: Rotated Bent Cigar Function | 6.71e+10 | **5.72e+10** | 8.60e+10 | **7.37e+10** | 8.69e+10 | **7.47e+10** | 1.06e+10 | **1.26e+10** | <0.001 | L |
| CEC14_F30: Composition Function 8 | 6.97e+09 | 6.83e+09 | 2.17e+10 | 2.27e+10 | 2.44e+10 | 2.73e+10 | 1.54e+10 | 1.66e+10 | 1.000 | T |
| CEC14_F3: Rotated Discus Function | 2.10e+05 | **1.86e+05** | 2.63e+05 | **2.46e+05** | 2.66e+05 | **2.43e+05** | 3.00e+04 | **2.70e+04** | 0.003 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 6.32e+03 | **3.29e+03** | 9.43e+03 | **7.09e+03** | 9.72e+03 | **7.00e+03** | 2.11e+03 | **1.65e+03** | <0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.85e-02 | 2.87e-02 | 0.604 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.10e+02 | 9.82e+01 | 1.19e+02 | 1.18e+02 | 1.20e+02 | 1.17e+02 | 5.41e+00 | 6.38e+00 | 0.604 | T |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 6.87e+02 | **4.88e+02** | 7.99e+02 | **6.75e+02** | 8.33e+02 | **6.85e+02** | 1.08e+02 | **1.35e+02** | <0.001 | L |
| CEC14_F8: Shifted Rastrigin’s Function | 7.87e+02 | 7.94e+02 | 9.30e+02 | 9.19e+02 | 9.25e+02 | 9.38e+02 | 8.70e+01 | 9.17e+01 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 8.20e+02 | 8.23e+02 | 1.05e+03 | 1.01e+03 | 1.06e+03 | 1.00e+03 | 1.12e+02 | 7.80e+01 | 0.112 | T |

**Table A102. CEC2014, D = 100, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.52e+04 | 1.73e+04 | 2.64e+04 | 2.46e+04 | 2.46e+04 | 2.51e+04 | 5.89e+03 | 5.44e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.99e+04 | 1.89e+04 | 3.13e+04 | 3.10e+04 | 3.09e+04 | 2.85e+04 | 2.22e+03 | 4.27e+03 | 0.160 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.20e+00 | 4.19e+00 | 4.63e+00 | 4.72e+00 | 4.61e+00 | 4.69e+00 | 2.22e-01 | 2.52e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | 5.64e-01 | 6.54e-01 | 1.93e+00 | 7.86e-01 | 1.64e+00 | 1.11e+00 | 9.65e-01 | 7.15e-01 | 0.572 | T |
| CEC14_F14: Shifted and Rotated HGBat Function | 6.12e+01 | 2.34e+01 | 8.31e+01 | 6.59e+01 | 8.63e+01 | 7.23e+01 | 1.27e+01 | 2.29e+01 | 0.114 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.28e+04 | **4.78e+03** | 2.97e+04 | **1.53e+04** | 3.74e+04 | **1.85e+04** | 2.11e+04 | **1.34e+04** | <0.001 | L |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.57e+01 | **4.54e+01** | 4.68e+01 | **4.63e+01** | 4.68e+01 | **4.64e+01** | 4.19e-01 | **5.29e-01** | 0.009 | L |
| CEC14_F17: Hybrid Function 1 | 1.53e+07 | 9.67e+06 | 3.46e+07 | 2.68e+07 | 3.85e+07 | 2.98e+07 | 1.82e+07 | 1.19e+07 | 0.121 | T |
| CEC14_F18: Hybrid Function 2 | **1.19e+06** | 5.69e+06 | **4.78e+06** | 1.34e+07 | **6.28e+06** | 1.46e+07 | **5.51e+06** | 7.57e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | 9.13e+02 | 6.03e+03 | 5.13e+04 | 1.25e+05 | 2.61e+05 | 4.18e+05 | 4.02e+05 | 5.92e+05 | 0.799 | T |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.10e+08** | 2.34e+08 | **3.30e+08** | 4.26e+08 | **3.30e+08** | 4.17e+08 | **7.50e+07** | 1.18e+08 | 0.048 | W |
| CEC14_F20: Hybrid Function 4 | 4.60e+05 | 4.13e+05 | 1.82e+08 | 5.21e+07 | 7.12e+08 | 6.64e+08 | 1.07e+09 | 1.53e+09 | 1.000 | T |
| CEC14_F21: Hybrid Function 5 | 2.90e+07 | 2.84e+07 | 5.30e+07 | 6.03e+07 | 5.39e+07 | 5.99e+07 | 1.78e+07 | 1.99e+07 | 0.799 | T |
| CEC14_F22: Hybrid Function 6 | **5.15e+03** | 6.12e+03 | **7.65e+03** | 8.83e+03 | **7.80e+03** | 9.08e+03 | **1.22e+03** | 2.02e+03 | 0.019 | W |
| CEC14_F23: Composition Function 1 | 2.49e+02 | **2.22e+02** | 2.63e+02 | **2.33e+02** | 2.63e+02 | **2.33e+02** | 6.84e+00 | **4.30e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 5.10e+02 | **4.55e+02** | 5.60e+02 | **4.72e+02** | 5.61e+02 | **4.72e+02** | 2.21e+01 | **1.13e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.15e+02 | **3.01e+02** | 3.46e+02 | **3.19e+02** | 3.50e+02 | **3.22e+02** | 2.38e+01 | **1.35e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.09e+02 | 1.01e+02 | 2.14e+02 | 2.18e+02 | 2.15e+02 | 2.14e+02 | 3.60e+00 | 2.17e+01 | 0.327 | T |
| CEC14_F27: Composition Function 5 | 2.73e+03 | **2.23e+03** | 3.03e+03 | **2.45e+03** | 3.03e+03 | **2.46e+03** | 1.25e+02 | **1.18e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.74e+03** | 6.76e+03 | **5.67e+03** | 8.74e+03 | **5.70e+03** | 8.67e+03 | **1.09e+03** | 8.81e+02 | <0.001 | W |
| CEC14_F29: Composition Function 7 | 6.24e+08 | 2.79e+08 | 1.52e+09 | 1.80e+09 | 1.53e+09 | 1.78e+09 | 4.66e+08 | 5.54e+08 | 0.572 | T |
| CEC14_F2: Rotated Bent Cigar Function | 2.24e+10 | **1.24e+10** | 3.31e+10 | **2.39e+10** | 3.30e+10 | **2.44e+10** | 5.03e+09 | **6.24e+09** | <0.001 | L |
| CEC14_F30: Composition Function 8 | **1.58e+09** | 3.98e+09 | **3.60e+09** | 9.39e+09 | **3.85e+09** | 9.11e+09 | **1.29e+09** | 2.90e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 1.64e+05 | **1.23e+05** | 2.04e+05 | **1.74e+05** | 2.16e+05 | **1.75e+05** | 3.93e+04 | **2.18e+04** | <0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 1.81e+03 | **1.59e+03** | 3.19e+03 | **2.24e+03** | 3.19e+03 | **2.28e+03** | 7.52e+02 | **5.55e+02** | <0.001 | L |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.30e-02 | 2.84e-02 | 0.799 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.63e+01 | **7.86e+01** | 1.07e+02 | **8.81e+01** | 1.08e+02 | **8.94e+01** | 5.67e+00 | **5.67e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 1.63e+02 | **9.32e+01** | 3.12e+02 | **2.48e+02** | 3.15e+02 | **2.58e+02** | 7.84e+01 | **7.37e+01** | 0.048 | L |
| CEC14_F8: Shifted Rastrigin’s Function | 5.39e+02 | 4.62e+02 | 6.16e+02 | 5.87e+02 | 6.15e+02 | 6.09e+02 | 4.95e+01 | 1.04e+02 | 1.000 | T |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.41e+02 | 5.34e+02 | 8.21e+02 | 6.90e+02 | 8.11e+02 | 7.27e+02 | 7.34e+01 | 1.40e+02 | 0.127 | T |

**Table A103. CEC2014, D = 100, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.23e+04 | 1.34e+04 | 2.20e+04 | 1.84e+04 | 2.24e+04 | 2.19e+04 | 7.38e+03 | 6.97e+03 | 1.000 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 2.10e+04 | **1.72e+04** | 3.17e+04 | **3.09e+04** | 3.13e+04 | **2.74e+04** | 2.05e+03 | **5.83e+03** | 0.024 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.12e+00 | 3.69e+00 | 4.60e+00 | 4.65e+00 | 4.63e+00 | 4.63e+00 | 2.45e-01 | 3.31e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.18e-01** | 6.11e-01 | **6.54e-01** | 7.75e-01 | **6.43e-01** | 7.66e-01 | **6.77e-02** | 8.01e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | 3.55e-01 | 3.38e-01 | 3.14e+01 | 4.11e+01 | 3.25e+01 | 4.10e+01 | 1.70e+01 | 1.71e+01 | 0.533 | T |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 1.40e+03 | 7.23e+02 | 6.84e+03 | 3.41e+03 | 7.50e+03 | 4.41e+03 | 5.13e+03 | 3.85e+03 | 0.081 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.61e+01 | **4.43e+01** | 4.69e+01 | **4.63e+01** | 4.70e+01 | **4.63e+01** | 3.78e-01 | **6.24e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **8.09e+06** | 8.31e+06 | **1.65e+07** | 2.11e+07 | **1.66e+07** | 2.50e+07 | **5.61e+06** | 1.25e+07 | 0.033 | W |
| CEC14_F18: Hybrid Function 2 | **2.26e+05** | 3.03e+06 | **3.18e+05** | 5.44e+06 | **3.60e+05** | 8.15e+06 | **1.17e+05** | 5.87e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **3.43e+02** | 1.72e+03 | **5.72e+03** | 3.39e+04 | **8.46e+04** | 2.79e+05 | **2.29e+05** | 5.55e+05 | 0.008 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **1.43e+08** | 1.81e+08 | **2.05e+08** | 2.77e+08 | **2.16e+08** | 2.98e+08 | **5.27e+07** | 8.34e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.70e+05** | 3.30e+05 | **4.92e+05** | 1.37e+06 | **1.64e+06** | 2.91e+08 | **3.49e+06** | 5.32e+08 | 0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.10e+07** | 1.17e+07 | **2.08e+07** | 3.89e+07 | **2.34e+07** | 4.76e+07 | **1.11e+07** | 2.76e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.61e+03** | 6.55e+03 | **6.66e+03** | 8.06e+03 | **6.74e+03** | 4.26e+04 | **1.05e+03** | 1.40e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.31e+02 | **2.05e+02** | 2.43e+02 | **2.06e+02** | 2.43e+02 | **2.07e+02** | 4.25e+00 | **1.16e+00** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.94e+02 | **3.41e+02** | 5.27e+02 | **4.10e+02** | 5.32e+02 | **4.06e+02** | 1.96e+01 | **2.11e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.97e+02 | **2.84e+02** | 3.31e+02 | **3.04e+02** | 3.36e+02 | **3.04e+02** | 2.32e+01 | **1.13e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.04e+02 | 1.01e+02 | 2.08e+02 | 2.09e+02 | 2.08e+02 | 2.06e+02 | 1.73e+00 | 2.02e+01 | 0.533 | T |
| CEC14_F27: Composition Function 5 | 2.64e+03 | **1.89e+03** | 2.94e+03 | **2.12e+03** | 2.97e+03 | **2.18e+03** | 1.52e+02 | **1.94e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.21e+03** | 5.16e+03 | **4.78e+03** | 7.22e+03 | **4.92e+03** | 7.15e+03 | **1.03e+03** | 1.19e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **2.92e+08** | 3.42e+08 | **5.84e+08** | 1.20e+09 | **6.23e+08** | 1.19e+09 | **1.73e+08** | 5.15e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | 7.97e+09 | 8.26e+09 | 1.39e+10 | 1.51e+10 | 1.41e+10 | 1.57e+10 | 3.79e+09 | 4.86e+09 | 1.000 | T |
| CEC14_F30: Composition Function 8 | **6.58e+08** | 1.90e+09 | **1.68e+09** | 5.26e+09 | **1.74e+09** | 6.10e+09 | **7.32e+08** | 3.21e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 1.15e+05 | **9.71e+04** | 1.94e+05 | **1.48e+05** | 1.97e+05 | **1.47e+05** | 4.11e+04 | **2.34e+04** | <0.001 | L |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 9.27e+02 | 9.02e+02 | 1.48e+03 | 1.37e+03 | 1.55e+03 | 1.48e+03 | 4.01e+02 | 4.04e+02 | 1.000 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.56e-02 | 2.04e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.23e+01 | **6.65e+01** | 1.09e+02 | **7.95e+01** | 1.09e+02 | **7.91e+01** | 7.45e+00 | **5.46e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | 7.82e+01 | 5.62e+01 | 1.39e+02 | 1.57e+02 | 1.44e+02 | 1.54e+02 | 4.59e+01 | 5.82e+01 | 1.000 | T |
| CEC14_F8: Shifted Rastrigin’s Function | 3.97e+02 | **3.62e+02** | 5.25e+02 | **4.61e+02** | 5.30e+02 | **4.82e+02** | 5.38e+01 | **1.04e+02** | 0.031 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.47e+02 | 4.76e+02 | 7.09e+02 | 5.62e+02 | 7.12e+02 | 6.27e+02 | 8.39e+01 | 1.80e+02 | 0.089 | T |

**Table A104. CEC2014, D = 100, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 1.15e+04 | 1.22e+04 | 1.39e+04 | 1.51e+04 | 1.71e+04 | 1.76e+04 | 6.30e+03 | 5.97e+03 | 0.880 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.57e+04 | **1.55e+04** | 3.18e+04 | **3.03e+04** | 3.12e+04 | **2.55e+04** | 3.02e+03 | **6.77e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.86e+00 | 4.03e+00 | 4.73e+00 | 4.71e+00 | 4.67e+00 | 4.70e+00 | 2.94e-01 | 2.70e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.42e-01** | 5.90e-01 | **6.51e-01** | 7.58e-01 | **6.73e-01** | 7.70e-01 | **7.77e-02** | 1.08e-01 | 0.003 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.96e-01** | 3.78e-01 | **3.86e-01** | 3.25e+01 | **5.78e+00** | 2.83e+01 | **9.49e+00** | 1.70e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | 2.55e+02 | 5.33e+02 | 1.17e+03 | 2.12e+03 | 1.70e+03 | 3.30e+03 | 1.36e+03 | 3.60e+03 | 0.288 | T |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.62e+01 | **4.47e+01** | 4.72e+01 | **4.63e+01** | 4.71e+01 | **4.61e+01** | 3.76e-01 | **6.39e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **3.99e+06** | 9.70e+06 | **8.83e+06** | 1.87e+07 | **9.65e+06** | 1.92e+07 | **5.27e+06** | 6.88e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.97e+05** | 1.20e+06 | **2.70e+05** | 2.29e+06 | **2.64e+05** | 3.66e+06 | **3.47e+04** | 2.96e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.14e+02** | 5.53e+02 | **3.14e+02** | 2.74e+04 | **2.10e+03** | 1.47e+05 | **5.21e+03** | 3.13e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **7.01e+07** | 1.83e+08 | **1.48e+08** | 3.03e+08 | **1.47e+08** | 3.03e+08 | **3.58e+07** | 7.59e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.30e+05** | 2.59e+05 | **3.13e+05** | 5.02e+05 | **3.08e+05** | 6.07e+07 | **4.84e+04** | 1.43e+08 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **5.56e+06** | 1.49e+07 | **1.06e+07** | 3.65e+07 | **1.28e+07** | 3.86e+07 | **5.66e+06** | 1.35e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.14e+03** | 6.23e+03 | **6.19e+03** | 8.94e+03 | **6.32e+03** | 9.30e+03 | **1.07e+03** | 2.82e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.22e+02 | **2.00e+02** | 2.29e+02 | **2.00e+02** | 2.30e+02 | **2.00e+02** | 5.21e+00 | **1.19e-01** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.69e+02 | **2.46e+02** | 5.06e+02 | **2.91e+02** | 5.10e+02 | **2.94e+02** | 2.26e+01 | **2.97e+01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.03e+02 | **2.72e+02** | 3.32e+02 | **2.97e+02** | 3.33e+02 | **2.97e+02** | 1.65e+01 | **1.30e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 1.01e+02 | 2.02e+02 | 2.05e+02 | 2.07e+02 | 1.99e+02 | 2.16e+02 | 2.66e+01 | 5.08e+01 | 0.116 | T |
| CEC14_F27: Composition Function 5 | 2.54e+03 | **1.85e+03** | 3.04e+03 | **2.17e+03** | 3.04e+03 | **2.20e+03** | 2.40e+02 | **1.37e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **2.62e+03** | 4.19e+03 | **5.00e+03** | 6.43e+03 | **5.11e+03** | 6.35e+03 | **1.05e+03** | 1.26e+03 | <0.001 | W |
| CEC14_F29: Composition Function 7 | **8.40e+07** | 1.73e+08 | **2.26e+08** | 8.55e+08 | **2.55e+08** | 8.34e+08 | **1.33e+08** | 4.20e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.94e+09** | 7.60e+09 | **5.89e+09** | 1.30e+10 | **6.53e+09** | 1.44e+10 | **3.25e+09** | 5.35e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.34e+08** | 1.78e+09 | **4.60e+08** | 3.75e+09 | **5.37e+08** | 4.52e+09 | **3.24e+08** | 2.52e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | 6.14e+04 | 8.05e+04 | 1.37e+05 | 1.22e+05 | 1.40e+05 | 1.26e+05 | 3.79e+04 | 2.43e+04 | 0.149 | T |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | 7.37e+02 | 8.73e+02 | 1.07e+03 | 1.12e+03 | 1.07e+03 | 1.32e+03 | 2.25e+02 | 4.88e+02 | 0.116 | T |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.01e-02 | 2.43e-02 | 0.315 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.73e+01 | **6.42e+01** | 1.11e+02 | **7.49e+01** | 1.11e+02 | **7.57e+01** | 6.50e+00 | **5.74e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.76e+01** | 6.56e+01 | **6.34e+01** | 1.12e+02 | **6.82e+01** | 1.19e+02 | **3.65e+01** | 3.33e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.82e+02 | **3.47e+02** | 4.92e+02 | **4.44e+02** | 4.91e+02 | **4.62e+02** | 5.39e+01 | **1.15e+02** | 0.025 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.34e+02 | 4.48e+02 | 6.84e+02 | 5.47e+02 | 6.80e+02 | 6.16e+02 | 7.43e+01 | 2.11e+02 | 0.293 | T |

**Table A105. CEC2014, D = 100, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | 8.19e+03 | 1.11e+04 | 1.41e+04 | 1.52e+04 | 1.74e+04 | 1.94e+04 | 8.53e+03 | 7.97e+03 | 0.682 | T |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.31e+04 | **1.16e+04** | 3.20e+04 | **3.07e+04** | 3.13e+04 | **2.68e+04** | 3.47e+03 | **6.83e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.24e+00 | 3.53e+00 | 4.59e+00 | 4.60e+00 | 4.63e+00 | 4.52e+00 | 2.11e-01 | 3.87e-01 | 0.897 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.85e-01** | 6.39e-01 | **6.45e-01** | 7.94e-01 | **6.55e-01** | 8.08e-01 | **8.57e-02** | 8.79e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.57e-01** | 3.38e-01 | **3.61e-01** | 3.57e+01 | **1.35e+00** | 3.76e+01 | **4.62e+00** | 2.63e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.97e+02** | 3.72e+02 | **6.08e+02** | 2.26e+03 | **8.76e+02** | 3.73e+03 | **6.82e+02** | 4.10e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.55e+01 | **4.48e+01** | 4.71e+01 | **4.62e+01** | 4.70e+01 | **4.61e+01** | 5.80e-01 | **6.19e-01** | <0.001 | L |
| CEC14_F17: Hybrid Function 1 | **1.22e+06** | 5.10e+06 | **5.14e+06** | 1.81e+07 | **5.31e+06** | 1.70e+07 | **2.21e+06** | 6.38e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.86e+05** | 6.15e+05 | **2.57e+05** | 1.54e+06 | **2.58e+05** | 3.76e+06 | **3.53e+04** | 6.88e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **8.82e+01** | 5.77e+02 | **2.15e+02** | 4.63e+04 | **6.29e+02** | 3.04e+05 | **1.06e+03** | 7.03e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.87e+07** | 1.01e+08 | **1.01e+08** | 2.81e+08 | **1.09e+08** | 2.99e+08 | **5.04e+07** | 1.06e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.51e+05** | 2.72e+05 | **2.99e+05** | 3.68e+05 | **3.00e+05** | 1.48e+06 | **2.56e+04** | 4.54e+06 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.31e+06** | 1.60e+07 | **9.30e+06** | 3.34e+07 | **9.53e+06** | 3.67e+07 | **4.03e+06** | 1.54e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.32e+03** | 6.63e+03 | **6.05e+03** | 8.22e+03 | **5.95e+03** | 8.91e+03 | **1.14e+03** | 3.70e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.07e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 2.22e+02 | **2.00e+02** | 6.35e+00 | **7.23e-04** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.64e+02 | **2.03e+02** | 4.85e+02 | **2.06e+02** | 4.89e+02 | **2.08e+02** | 1.88e+01 | **8.15e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.92e+02 | **2.01e+02** | 3.28e+02 | **2.90e+02** | 3.30e+02 | **2.89e+02** | 1.89e+01 | **1.88e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.02e+02 | 2.01e+02 | 2.04e+02 | 2.05e+02 | 2.05e+02 | 2.04e+02 | 1.73e+00 | 1.93e+00 | 1.000 | T |
| CEC14_F27: Composition Function 5 | 2.79e+03 | **1.96e+03** | 3.14e+03 | **2.24e+03** | 3.14e+03 | **2.27e+03** | 1.86e+02 | **1.69e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.54e+03** | 4.49e+03 | **4.97e+03** | 6.49e+03 | **5.18e+03** | 6.55e+03 | **9.69e+02** | 1.32e+03 | 0.003 | W |
| CEC14_F29: Composition Function 7 | **2.49e+07** | 1.71e+08 | **8.64e+07** | 7.46e+08 | **1.06e+08** | 7.95e+08 | **7.02e+07** | 3.31e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **5.17e+08** | 5.34e+09 | **2.72e+09** | 1.47e+10 | **3.97e+09** | 1.36e+10 | **3.21e+09** | 5.01e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **3.37e+07** | 1.11e+09 | **1.56e+08** | 3.12e+09 | **2.08e+08** | 3.62e+09 | **1.93e+08** | 1.93e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **4.41e+04** | 6.83e+04 | **6.64e+04** | 1.24e+05 | **6.89e+04** | 1.23e+05 | **1.55e+04** | 2.18e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **6.14e+02** | 9.05e+02 | **8.40e+02** | 1.20e+03 | **8.49e+02** | 1.36e+03 | **1.61e+02** | 4.41e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 3.09e-02 | 2.13e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.64e+01 | **6.42e+01** | 1.13e+02 | **7.70e+01** | 1.12e+02 | **7.66e+01** | 7.23e+00 | **6.11e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **6.91e+00** | 5.11e+01 | **2.65e+01** | 1.41e+02 | **2.75e+01** | 1.50e+02 | **1.52e+01** | 5.90e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.79e+02 | **3.31e+02** | 5.27e+02 | **4.27e+02** | 5.10e+02 | **4.59e+02** | 5.90e+01 | **1.25e+02** | 0.005 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 4.71e+02 | **3.75e+02** | 6.78e+02 | **5.37e+02** | 6.79e+02 | **5.54e+02** | 1.04e+02 | **1.49e+02** | 0.002 | L |

**Table A106. CEC2014, D = 100, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.31e+03** | 1.08e+04 | **1.19e+04** | 1.49e+04 | **1.36e+04** | 1.75e+04 | **5.33e+03** | 6.65e+03 | 0.033 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 3.02e+04 | **1.36e+04** | 3.21e+04 | **2.48e+04** | 3.19e+04 | **2.39e+04** | 6.57e+02 | **8.06e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.90e+00 | 4.04e+00 | 4.53e+00 | 4.69e+00 | 4.52e+00 | 4.70e+00 | 2.82e-01 | 3.04e-01 | 0.083 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.73e-01** | 7.13e-01 | **6.90e-01** | 8.30e-01 | **6.83e-01** | 8.37e-01 | **7.23e-02** | 6.01e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.66e-01** | 3.72e-01 | **3.43e-01** | 4.13e+01 | **3.96e-01** | 3.99e+01 | **1.78e-01** | 1.54e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.83e+02** | 3.64e+02 | **5.05e+02** | 2.50e+03 | **6.45e+02** | 3.86e+03 | **4.80e+02** | 3.35e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.40e+01 | 4.56e+01 | 4.67e+01 | 4.64e+01 | 4.66e+01 | 4.64e+01 | 7.83e-01 | 4.85e-01 | 0.210 | T |
| CEC14_F17: Hybrid Function 1 | **3.26e+06** | 7.51e+06 | **4.63e+06** | 1.67e+07 | **4.85e+06** | 1.75e+07 | **1.29e+06** | 6.46e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **1.91e+05** | 5.69e+05 | **2.72e+05** | 1.40e+06 | **2.72e+05** | 2.12e+06 | **4.24e+04** | 2.26e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.01e+02** | 4.37e+02 | **2.03e+02** | 1.18e+04 | **1.07e+03** | 1.37e+05 | **2.44e+03** | 2.19e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.23e+07** | 1.39e+08 | **9.20e+07** | 2.91e+08 | **9.90e+07** | 2.94e+08 | **3.57e+07** | 8.73e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.27e+05** | 2.89e+05 | **3.02e+05** | 3.97e+05 | **3.03e+05** | 1.79e+07 | **4.19e+04** | 4.84e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.88e+06** | 1.05e+07 | **8.83e+06** | 2.89e+07 | **1.04e+07** | 3.07e+07 | **5.51e+06** | 1.13e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.48e+03** | 5.97e+03 | **5.75e+03** | 8.01e+03 | **5.83e+03** | 8.67e+03 | **1.23e+03** | 2.49e+03 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.05e+02 | **2.00e+02** | 2.20e+02 | **2.00e+02** | 2.18e+02 | **2.00e+02** | 6.17e+00 | **4.60e-05** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.46e+02 | **2.02e+02** | 4.86e+02 | **2.03e+02** | 4.85e+02 | **2.03e+02** | 2.01e+01 | **1.16e+00** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.98e+02 | **2.58e+02** | 3.37e+02 | **2.87e+02** | 3.32e+02 | **2.88e+02** | 1.99e+01 | **9.96e+00** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | 2.01e+02 | 2.04e+02 | 2.03e+02 | 2.04e+02 | 2.12e+02 | 1.41e+00 | 4.65e+01 | 0.210 | T |
| CEC14_F27: Composition Function 5 | 2.86e+03 | **1.84e+03** | 3.12e+03 | **2.12e+03** | 3.13e+03 | **2.14e+03** | 1.85e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.21e+03** | 3.73e+03 | **5.30e+03** | 5.87e+03 | **5.15e+03** | 5.97e+03 | **8.15e+02** | 9.68e+02 | 0.007 | W |
| CEC14_F29: Composition Function 7 | **2.09e+07** | 1.90e+08 | **5.16e+07** | 8.60e+08 | **6.66e+07** | 8.51e+08 | **4.92e+07** | 3.91e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.60e+08** | 6.58e+09 | **1.81e+09** | 1.30e+10 | **2.95e+09** | 1.29e+10 | **3.01e+09** | 4.46e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **2.83e+07** | 1.40e+09 | **1.28e+08** | 3.33e+09 | **1.55e+08** | 3.71e+09 | **1.21e+08** | 1.76e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **3.19e+04** | 7.92e+04 | **6.34e+04** | 1.22e+05 | **6.62e+04** | 1.20e+05 | **2.38e+04** | 2.01e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.66e+02** | 8.23e+02 | **7.20e+02** | 1.40e+03 | **7.70e+02** | 1.44e+03 | **1.91e+02** | 4.06e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.80e-02 | 1.81e-02 | 0.556 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 9.55e+01 | **6.41e+01** | 1.12e+02 | **7.53e+01** | 1.12e+02 | **7.70e+01** | 8.07e+00 | **7.44e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.93e+00** | 5.44e+01 | **2.20e+01** | 1.32e+02 | **3.21e+01** | 1.32e+02 | **2.84e+01** | 5.00e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 3.97e+02 | **3.60e+02** | 5.10e+02 | **4.44e+02** | 5.17e+02 | **4.48e+02** | 6.08e+01 | **4.42e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.28e+02 | **4.33e+02** | 7.03e+02 | **5.19e+02** | 7.06e+02 | **5.58e+02** | 9.23e+01 | **1.48e+02** | 0.001 | L |

**Table A107. CEC2014, D = 100, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.05e+03** | 1.12e+04 | **1.16e+04** | 1.43e+04 | **1.19e+04** | 1.65e+04 | **1.85e+03** | 6.30e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.36e+04 | **1.33e+04** | 3.18e+04 | **1.61e+04** | 2.97e+04 | **2.18e+04** | 5.31e+03 | **8.23e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.04e+00 | 3.85e+00 | 4.68e+00 | 4.68e+00 | 4.63e+00 | 4.63e+00 | 3.04e-01 | 3.06e-01 | 0.855 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.77e-01** | 6.48e-01 | **6.43e-01** | 8.16e-01 | **6.43e-01** | 8.14e-01 | **9.45e-02** | 8.42e-02 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.66e-01** | 1.79e+01 | **3.52e-01** | 4.46e+01 | **3.69e-01** | 4.38e+01 | **9.48e-02** | 1.22e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.65e+02** | 1.16e+03 | **7.05e+02** | 5.12e+03 | **1.24e+03** | 7.13e+03 | **1.29e+03** | 5.46e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.25e+01 | 4.27e+01 | 4.67e+01 | 4.64e+01 | 4.67e+01 | 4.62e+01 | 9.88e-01 | 7.81e-01 | 0.154 | T |
| CEC14_F17: Hybrid Function 1 | **1.16e+06** | 6.74e+06 | **2.36e+06** | 1.82e+07 | **2.96e+06** | 2.05e+07 | **1.43e+06** | 1.08e+07 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.12e+05** | 3.70e+05 | **2.68e+05** | 9.46e+05 | **2.69e+05** | 2.45e+06 | **3.52e+04** | 5.30e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **9.07e+01** | 7.50e+02 | **2.31e+02** | 7.32e+03 | **5.63e+02** | 3.71e+04 | **9.81e+02** | 7.52e+04 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.92e+07** | 1.82e+08 | **7.47e+07** | 2.76e+08 | **7.83e+07** | 2.91e+08 | **3.47e+07** | 7.80e+07 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.77e+05** | 2.27e+05 | **2.93e+05** | 4.23e+05 | **2.87e+05** | 1.40e+07 | **5.07e+04** | 3.46e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **3.19e+06** | 1.57e+07 | **5.89e+06** | 3.17e+07 | **6.79e+06** | 3.73e+07 | **3.41e+06** | 1.83e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.23e+03** | 5.28e+03 | **5.46e+03** | 8.11e+03 | **5.51e+03** | 1.72e+04 | **1.16e+03** | 5.10e+04 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.03e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 6.20e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.51e+02 | **2.00e+02** | 4.75e+02 | **2.01e+02** | 4.76e+02 | **2.01e+02** | 1.54e+01 | **1.57e-01** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 3.05e+02 | **2.00e+02** | 3.26e+02 | **2.90e+02** | 3.30e+02 | **2.70e+02** | 2.23e+01 | **3.93e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | 2.00e+02 | 2.03e+02 | 2.02e+02 | 2.03e+02 | 2.03e+02 | 1.26e+00 | 1.70e+00 | 0.698 | T |
| CEC14_F27: Composition Function 5 | 2.86e+03 | **1.81e+03** | 3.32e+03 | **2.29e+03** | 3.31e+03 | **2.27e+03** | 2.14e+02 | **1.58e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | **3.35e+03** | 4.44e+03 | **5.09e+03** | 6.07e+03 | **5.23e+03** | 6.03e+03 | **1.12e+03** | 9.43e+02 | 0.036 | W |
| CEC14_F29: Composition Function 7 | **5.09e+06** | 1.96e+08 | **1.92e+07** | 9.64e+08 | **2.46e+07** | 9.08e+08 | **2.38e+07** | 3.78e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **7.00e+07** | 5.58e+09 | **9.76e+08** | 2.18e+10 | **1.88e+09** | 2.13e+10 | **2.06e+09** | 8.05e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **1.41e+07** | 1.02e+09 | **5.63e+07** | 3.39e+09 | **5.78e+07** | 3.41e+09 | **2.54e+07** | 1.78e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.49e+04** | 9.96e+04 | **4.51e+04** | 1.26e+05 | **4.92e+04** | 1.29e+05 | **2.15e+04** | 2.07e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **4.23e+02** | 9.23e+02 | **5.83e+02** | 1.53e+03 | **5.93e+02** | 1.57e+03 | **1.29e+02** | 3.98e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.75e-02 | 2.32e-02 | 0.594 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.04e+02 | **6.86e+01** | 1.19e+02 | **7.70e+01** | 1.19e+02 | **7.82e+01** | 6.83e+00 | **5.42e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.31e+00** | 9.28e+01 | **8.54e+00** | 1.64e+02 | **1.25e+01** | 1.79e+02 | **1.31e+01** | 5.73e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.07e+02 | **3.56e+02** | 5.35e+02 | **4.58e+02** | 5.39e+02 | **4.60e+02** | 6.24e+01 | **5.06e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.74e+02 | **4.19e+02** | 7.21e+02 | **5.30e+02** | 7.24e+02 | **5.79e+02** | 8.54e+01 | **1.82e+02** | 0.011 | L |

**Table A108. CEC2014, D = 100, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.36e+03** | 1.18e+04 | **1.15e+04** | 1.38e+04 | **1.17e+04** | 1.50e+04 | **1.35e+03** | 4.39e+03 | <0.001 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.61e+04 | **1.23e+04** | 3.19e+04 | **1.59e+04** | 3.11e+04 | **2.14e+04** | 3.18e+03 | **8.34e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 3.84e+00 | 4.29e+00 | 4.64e+00 | 4.84e+00 | 4.63e+00 | 4.77e+00 | 2.46e-01 | 2.44e-01 | 0.138 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **5.08e-01** | 6.80e-01 | **6.27e-01** | 8.73e-01 | **6.47e-01** | 1.05e+00 | **8.81e-02** | 5.16e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.42e-01** | 2.81e+01 | **3.38e-01** | 6.49e+01 | **3.96e-01** | 6.61e+01 | **1.66e-01** | 2.38e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **3.88e+02** | 8.80e+02 | **1.33e+03** | 5.85e+03 | **1.66e+03** | 8.41e+03 | **1.13e+03** | 7.68e+03 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.46e+01 | 4.20e+01 | 4.66e+01 | 4.62e+01 | 4.66e+01 | 4.62e+01 | 6.97e-01 | 9.34e-01 | 0.210 | T |
| CEC14_F17: Hybrid Function 1 | **8.15e+05** | 7.94e+06 | **2.11e+06** | 1.59e+07 | **2.32e+06** | 1.73e+07 | **1.01e+06** | 5.50e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.34e+05** | 3.95e+05 | **2.79e+05** | 1.54e+06 | **2.88e+05** | 3.41e+06 | **3.51e+04** | 6.19e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.14e+02** | 6.26e+02 | **2.18e+02** | 6.06e+04 | **6.73e+02** | 1.44e+05 | **1.44e+03** | 1.84e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **3.42e+07** | 1.80e+08 | **5.02e+07** | 3.18e+08 | **5.84e+07** | 3.25e+08 | **2.31e+07** | 1.03e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.75e+05** | 2.72e+05 | **2.98e+05** | 3.96e+05 | **2.96e+05** | 1.52e+07 | **4.82e+04** | 5.57e+07 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.92e+06** | 1.11e+07 | **5.77e+06** | 2.37e+07 | **6.16e+06** | 2.71e+07 | **3.11e+06** | 1.49e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **3.13e+03** | 5.62e+03 | **5.33e+03** | 8.34e+03 | **5.42e+03** | 6.71e+04 | **1.37e+03** | 3.12e+05 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.01e+02 | **2.00e+02** | 2.12e+02 | **2.00e+02** | 2.13e+02 | **2.00e+02** | 9.40e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.46e+02 | **2.00e+02** | 4.79e+02 | **2.00e+02** | 4.82e+02 | **2.00e+02** | 2.74e+01 | **7.66e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.92e+02 | **2.00e+02** | 3.26e+02 | **2.84e+02** | 3.28e+02 | **2.62e+02** | 2.18e+01 | **4.18e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | **2.00e+02** | 2.02e+02 | **2.01e+02** | 2.02e+02 | **2.02e+02** | 7.30e-01 | **1.10e+00** | 0.006 | L |
| CEC14_F27: Composition Function 5 | 3.03e+03 | **1.98e+03** | 3.47e+03 | **2.26e+03** | 3.40e+03 | **2.26e+03** | 2.05e+02 | **1.45e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 3.50e+03 | 4.36e+03 | 5.99e+03 | 6.31e+03 | 6.01e+03 | 6.43e+03 | 1.25e+03 | 1.21e+03 | 0.280 | T |
| CEC14_F29: Composition Function 7 | **2.51e+06** | 2.74e+08 | **8.00e+06** | 7.24e+08 | **1.42e+07** | 8.73e+08 | **1.35e+07** | 4.33e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **1.35e+07** | 1.09e+10 | **7.10e+08** | 2.32e+10 | **2.15e+09** | 2.30e+10 | **3.71e+09** | 6.29e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **5.61e+06** | 9.47e+08 | **2.32e+07** | 2.71e+09 | **2.19e+07** | 3.27e+09 | **1.03e+07** | 1.90e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.81e+04** | 8.32e+04 | **4.21e+04** | 1.25e+05 | **4.38e+04** | 1.26e+05 | **1.69e+04** | 1.95e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.88e+02** | 1.06e+03 | **5.30e+02** | 1.85e+03 | **5.39e+02** | 1.83e+03 | **8.78e+01** | 4.63e+02 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 3.00e-02 | 2.92e-02 | 0.210 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.09e+02 | **6.41e+01** | 1.24e+02 | **8.05e+01** | 1.23e+02 | **7.95e+01** | 7.32e+00 | **6.65e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.05e+00** | 7.29e+01 | **3.91e+00** | 2.08e+02 | **1.35e+01** | 2.16e+02 | **1.77e+01** | 6.69e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.38e+02 | **3.80e+02** | 5.87e+02 | **4.70e+02** | 5.81e+02 | **4.85e+02** | 6.68e+01 | **1.12e+02** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 5.51e+02 | **4.35e+02** | 7.47e+02 | **5.33e+02** | 7.42e+02 | **5.63e+02** | 9.08e+01 | **1.49e+02** | <0.001 | L |

**Table A109. CEC2014, D = 100, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **9.60e+03** | 1.15e+04 | **1.25e+04** | 1.41e+04 | **1.25e+04** | 1.47e+04 | **1.39e+03** | 2.97e+03 | 0.002 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.37e+04 | 1.10e+04 | 3.00e+04 | 2.40e+04 | 2.38e+04 | 2.30e+04 | 8.48e+03 | 8.33e+03 | 0.741 | T |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.02e+00 | 3.98e+00 | 4.64e+00 | 4.62e+00 | 4.65e+00 | 4.54e+00 | 2.07e-01 | 3.00e-01 | 0.639 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.74e-01** | 7.65e-01 | **6.40e-01** | 8.98e-01 | **6.54e-01** | 1.56e+00 | **1.03e-01** | 1.08e+00 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.21e-01** | 4.79e+01 | **3.34e-01** | 8.96e+01 | **3.60e-01** | 9.23e+01 | **1.34e-01** | 2.84e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **6.94e+02** | 1.51e+03 | **1.96e+03** | 1.29e+04 | **2.55e+03** | 1.85e+04 | **1.85e+03** | 1.69e+04 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.37e+01 | 4.33e+01 | 4.64e+01 | 4.61e+01 | 4.61e+01 | 4.61e+01 | 1.00e+00 | 6.99e-01 | 0.746 | T |
| CEC14_F17: Hybrid Function 1 | **3.97e+05** | 5.76e+06 | **2.00e+06** | 1.63e+07 | **2.05e+06** | 1.66e+07 | **9.04e+05** | 6.41e+06 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.34e+05** | 3.76e+05 | **2.84e+05** | 9.54e+05 | **2.95e+05** | 2.64e+06 | **4.68e+04** | 4.09e+06 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.69e+02** | 3.92e+02 | **2.36e+02** | 8.65e+03 | **8.90e+02** | 9.89e+04 | **2.47e+03** | 2.63e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **2.59e+07** | 1.36e+08 | **5.11e+07** | 3.25e+08 | **5.32e+07** | 3.25e+08 | **2.15e+07** | 1.04e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **1.88e+05** | 3.00e+05 | **2.92e+05** | 1.47e+06 | **2.91e+05** | 9.66e+08 | **4.47e+04** | 4.61e+09 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **2.03e+06** | 1.06e+07 | **4.42e+06** | 2.81e+07 | **5.12e+06** | 2.93e+07 | **2.47e+06** | 1.35e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | **4.18e+03** | 5.71e+03 | **6.02e+03** | 7.93e+03 | **6.14e+03** | 4.02e+08 | **1.08e+03** | 2.13e+09 | <0.001 | W |
| CEC14_F23: Composition Function 1 | 2.01e+02 | **2.00e+02** | 2.07e+02 | **2.00e+02** | 2.09e+02 | **2.00e+02** | 5.86e+00 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.51e+02 | **2.00e+02** | 4.93e+02 | **2.00e+02** | 4.97e+02 | **2.00e+02** | 3.25e+01 | **6.48e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.83e+02 | **2.00e+02** | 3.32e+02 | **2.34e+02** | 3.32e+02 | **2.44e+02** | 2.65e+01 | **4.52e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.01e+02 | **2.00e+02** | 2.02e+02 | **2.01e+02** | 2.02e+02 | **2.01e+02** | 7.36e-01 | **1.37e+00** | <0.001 | L |
| CEC14_F27: Composition Function 5 | 3.20e+03 | **2.16e+03** | 3.67e+03 | **2.37e+03** | 3.65e+03 | **2.39e+03** | 1.98e+02 | **1.55e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 3.35e+03 | 4.94e+03 | 6.89e+03 | 7.23e+03 | 6.68e+03 | 7.33e+03 | 1.19e+03 | 1.20e+03 | 0.261 | T |
| CEC14_F29: Composition Function 7 | **1.20e+06** | 1.65e+08 | **5.17e+06** | 9.26e+08 | **1.09e+07** | 9.08e+08 | **1.61e+07** | 4.98e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **2.28e+07** | 1.61e+10 | **4.98e+08** | 3.29e+10 | **1.27e+09** | 3.45e+10 | **1.76e+09** | 9.80e+09 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **6.74e+06** | 9.73e+08 | **1.73e+07** | 2.95e+09 | **2.15e+07** | 3.13e+09 | **1.23e+07** | 1.27e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **1.80e+04** | 1.10e+05 | **4.12e+04** | 1.43e+05 | **4.56e+04** | 1.42e+05 | **1.85e+04** | 1.60e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **3.45e+02** | 9.66e+02 | **5.10e+02** | 2.49e+03 | **5.28e+02** | 2.67e+03 | **1.05e+02** | 1.03e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.08e-02 | 2.78e-02 | 0.561 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.20e+02 | **7.58e+01** | 1.29e+02 | **8.21e+01** | 1.29e+02 | **8.33e+01** | 5.33e+00 | **5.04e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **1.17e+00** | 1.78e+02 | **3.73e+00** | 3.26e+02 | **9.81e+00** | 3.27e+02 | **1.82e+01** | 7.90e+01 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 4.90e+02 | **4.38e+02** | 6.24e+02 | **5.12e+02** | 6.39e+02 | **5.21e+02** | 8.15e+01 | **9.27e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 6.23e+02 | **4.87e+02** | 8.26e+02 | **5.89e+02** | 8.16e+02 | **6.01e+02** | 9.25e+01 | **1.10e+02** | <0.001 | L |

**Table A110. CEC2014, D = 100, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| CEC14_F10: Shifted Schwefel’s Function | **1.09e+04** | 1.04e+04 | **1.35e+04** | 1.47e+04 | **1.34e+04** | 1.51e+04 | **1.47e+03** | 2.71e+03 | 0.007 | W |
| CEC14_F11: Shifted and Rotated Schwefel’s Function | 1.30e+04 | **1.16e+04** | 2.65e+04 | **1.52e+04** | 2.40e+04 | **1.76e+04** | 8.02e+03 | **6.30e+03** | <0.001 | L |
| CEC14_F12: Shifted and Rotated Katsuura Function | 4.14e+00 | 3.92e+00 | 4.70e+00 | 4.61e+00 | 4.65e+00 | 4.59e+00 | 2.37e-01 | 2.89e-01 | 1.000 | T |
| CEC14_F13: Shifted and Rotated HappyCat Function | **4.61e-01** | 9.52e-01 | **6.79e-01** | 3.98e+00 | **6.89e-01** | 3.69e+00 | **1.11e-01** | 8.76e-01 | <0.001 | W |
| CEC14_F14: Shifted and Rotated HGBat Function | **2.67e-01** | 1.06e+02 | **3.55e-01** | 1.49e+02 | **7.79e+00** | 1.49e+02 | **1.61e+01** | 3.12e+01 | <0.001 | W |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function | **1.60e+03** | 5.30e+03 | **6.44e+03** | 3.92e+04 | **1.39e+04** | 6.29e+04 | **2.23e+04** | 6.58e+04 | <0.001 | W |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function | 4.24e+01 | 4.51e+01 | 4.64e+01 | 4.63e+01 | 4.61e+01 | 4.62e+01 | 1.39e+00 | 5.20e-01 | 1.000 | T |
| CEC14_F17: Hybrid Function 1 | **1.14e+06** | 1.11e+07 | **2.84e+06** | 2.00e+07 | **3.13e+06** | 2.31e+07 | **1.82e+06** | 1.09e+07 | <0.001 | W |
| CEC14_F18: Hybrid Function 2 | **2.63e+05** | 3.83e+05 | **3.54e+05** | 7.85e+06 | **3.59e+05** | 4.42e+07 | **5.63e+04** | 8.81e+07 | <0.001 | W |
| CEC14_F19: Hybrid Function 3 | **1.93e+02** | 2.18e+02 | **3.26e+02** | 2.13e+04 | **1.44e+03** | 9.91e+04 | **3.05e+03** | 2.04e+05 | <0.001 | W |
| CEC14_F1: Rotated High Conditioned Elliptic Function | **4.12e+07** | 1.65e+08 | **1.06e+08** | 3.07e+08 | **1.24e+08** | 3.47e+08 | **7.94e+07** | 1.36e+08 | <0.001 | W |
| CEC14_F20: Hybrid Function 4 | **2.84e+05** | 3.14e+05 | **4.10e+05** | 4.03e+07 | **4.12e+05** | 5.02e+09 | **7.82e+04** | 2.58e+10 | <0.001 | W |
| CEC14_F21: Hybrid Function 5 | **1.30e+06** | 1.47e+07 | **8.62e+06** | 4.78e+07 | **8.75e+06** | 6.49e+07 | **3.87e+06** | 5.06e+07 | <0.001 | W |
| CEC14_F22: Hybrid Function 6 | 5.66e+03 | 5.54e+03 | 9.39e+03 | 8.57e+03 | 9.47e+03 | 5.50e+09 | 1.73e+03 | 3.01e+10 | 1.000 | T |
| CEC14_F23: Composition Function 1 | 2.10e+02 | **2.00e+02** | 2.27e+02 | **2.00e+02** | 2.31e+02 | **2.00e+02** | 2.15e+01 | **0** | <0.001 | L |
| CEC14_F24: Composition Function 2 | 4.66e+02 | **2.00e+02** | 5.20e+02 | **2.00e+02** | 5.20e+02 | **2.00e+02** | 2.49e+01 | **3.58e-02** | <0.001 | L |
| CEC14_F25: Composition Function 3 | 2.98e+02 | **2.00e+02** | 3.35e+02 | **2.00e+02** | 3.36e+02 | **2.15e+02** | 2.37e+01 | **3.42e+01** | <0.001 | L |
| CEC14_F26: Composition Function 4 | 2.02e+02 | **2.00e+02** | 2.05e+02 | **2.01e+02** | 2.05e+02 | **2.01e+02** | 3.13e+00 | **7.10e-01** | <0.001 | L |
| CEC14_F27: Composition Function 5 | 3.54e+03 | **2.22e+03** | 3.95e+03 | **2.54e+03** | 3.94e+03 | **2.54e+03** | 1.93e+02 | **1.44e+02** | <0.001 | L |
| CEC14_F28: Composition Function 6 | 5.80e+03 | 5.33e+03 | 8.29e+03 | 8.26e+03 | 8.73e+03 | 8.44e+03 | 1.64e+03 | 1.41e+03 | 1.000 | T |
| CEC14_F29: Composition Function 7 | **4.11e+06** | 5.34e+08 | **3.04e+07** | 1.53e+09 | **7.15e+07** | 1.51e+09 | **8.44e+07** | 4.99e+08 | <0.001 | W |
| CEC14_F2: Rotated Bent Cigar Function | **6.75e+08** | 3.10e+10 | **5.85e+09** | 5.47e+10 | **9.53e+09** | 5.51e+10 | **1.01e+10** | 1.09e+10 | <0.001 | W |
| CEC14_F30: Composition Function 8 | **6.90e+06** | 6.21e+08 | **3.77e+07** | 3.41e+09 | **4.70e+07** | 3.95e+09 | **3.92e+07** | 2.57e+09 | <0.001 | W |
| CEC14_F3: Rotated Discus Function | **2.53e+04** | 1.25e+05 | **6.32e+04** | 1.59e+05 | **7.69e+04** | 1.57e+05 | **4.57e+04** | 2.37e+04 | <0.001 | W |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function | **5.09e+02** | 2.38e+03 | **8.11e+02** | 4.78e+03 | **1.01e+03** | 5.14e+03 | **6.46e+02** | 1.92e+03 | <0.001 | W |
| CEC14_F5: Shifted and Rotated Ackley’s Function | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.55e-02 | 2.24e-02 | 1.000 | T |
| CEC14_F6: Shifted and Rotated Weierstrass Function | 1.29e+02 | **7.07e+01** | 1.40e+02 | **8.56e+01** | 1.40e+02 | **8.62e+01** | 5.92e+00 | **6.90e+00** | <0.001 | L |
| CEC14_F7: Shifted and Rotated Griewank’s Function | **3.61e+00** | 3.24e+02 | **1.07e+02** | 5.59e+02 | **1.23e+02** | 5.59e+02 | **1.10e+02** | 1.12e+02 | <0.001 | W |
| CEC14_F8: Shifted Rastrigin’s Function | 5.44e+02 | **4.91e+02** | 7.67e+02 | **5.75e+02** | 7.43e+02 | **5.82e+02** | 8.65e+01 | **4.10e+01** | <0.001 | L |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function | 7.90e+02 | **5.15e+02** | 1.00e+03 | **6.32e+02** | 9.89e+02 | **6.81e+02** | 1.16e+02 | **1.79e+02** | <0.001 | L |

### Unshifted mathematical functions

30 runs per algorithm, 50,000 evaluations, the same seeds (1000-1029) for both algorithms; profiles are epochs × population. LCGWO is the proposed algorithm and GWO the baseline. $p_\mathrm{Holm}$: two-sided paired Wilcoxon signed-rank test, Holm-adjusted within suite, dimension and profile; outcome W, T, L from the side of LCGWO at α = 0.05. **Bold** marks all cells of an arm only when that arm is significantly better (outcome W: LCGWO; L: GWO); ties have no bold. Values that print alike can differ beyond the three digits shown. Best, Med., Mean, Std: error $f - f^*$; below $10^{-8}$ shown as 0. ° optimum at the origin; ‡ declared optimum not confirmed: objective values are shown instead of errors (lower is better).

**Table A111. Unshifted mathematical functions, D = 10, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 1.91e-08 | 0 | 3.37e-08 | 0.231 | T |
| Ackley01 ° | 3.82e-02 | 2.98e-02 | 1.19e-01 | 1.21e-01 | 1.36e-01 | 1.79e-01 | 7.16e-02 | 2.76e-01 | 1.000 | T |
| Alpine01 ° | 4.40e-03 | 4.51e-03 | 1.02e-02 | 1.34e-02 | 7.93e-02 | 8.02e-02 | 2.08e-01 | 2.20e-01 | 1.000 | T |
| Alpine02 ‡ | -2.37e+04 | -2.35e+04 | -2.35e+04 | -2.21e+04 | -2.07e+04 | -1.92e+04 | 4.30e+03 | 4.51e+03 | 0.682 | T |
| Brown ° | 3.25e-06 | 4.28e-06 | 5.20e-05 | 6.28e-05 | 7.21e-05 | 1.26e-04 | 6.42e-05 | 2.06e-04 | 1.000 | T |
| ChungReynolds ° | 6.01e-06 | 4.04e-05 | 7.82e-04 | 1.70e-03 | 2.84e-03 | 8.37e-03 | 5.10e-03 | 1.85e-02 | 1.000 | T |
| Cigar ° | 2.31e+03 | 1.69e+03 | 1.16e+04 | 1.04e+04 | 1.25e+04 | 2.72e+04 | 7.18e+03 | 3.98e+04 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 6.19e-04 | 0 | 3.39e-03 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.09e-01** | 1.97e-01 | **2.87e-01** | 3.49e-01 | **2.91e-01** | 3.52e-01 | **4.28e-02** | 7.35e-02 | 0.021 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.23e-08 | 8.19e-08 | 0.252 | T |
| DixonPrice | 6.67e-01 | 6.15e-01 | 6.76e-01 | 6.72e-01 | 7.36e-01 | 6.84e-01 | 1.04e-01 | 2.94e-02 | 0.818 | T |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 2.85e-08 | 1.000 | T |
| EggHolder ‡ | **-7.08e+03** | -5.74e+03 | **-5.67e+03** | -4.27e+03 | **-5.31e+03** | -4.32e+03 | **1.08e+03** | 7.09e+02 | 0.035 | W |
| Exponential ° | 6.76e-08 | 3.18e-07 | 1.32e-06 | 2.06e-06 | 1.87e-06 | 3.09e-06 | 1.65e-06 | 3.43e-06 | 1.000 | T |
| Griewank ° | 3.77e-02 | 4.96e-02 | 2.65e-01 | 3.94e-01 | 2.90e-01 | 3.52e-01 | 1.80e-01 | 2.42e-01 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -2.99e+00 | 1.27e-02 | 9.65e-03 | 1.000 | T |
| Levy03 | 3.52e-06 | 1.36e-05 | 3.56e-05 | 6.55e-05 | 4.48e-05 | 7.37e-05 | 3.87e-05 | 3.67e-05 | 0.091 | T |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 2.42e+03 | 2.20e+01 | 1.76e+05 | 5.01e+05 | 3.61e+06 | 3.26e+06 | 1.12e+07 | 8.41e+06 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 4.90e-08 | 2.31e-08 | 1.57e-07 | 1.33e-07 | 2.53e-07 | 3.08e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 8.03e+02 | 8.04e+02 | 9.09e+02 | 9.12e+02 | 8.99e+02 | 8.99e+02 | 3.76e+01 | 3.74e+01 | 1.000 | T |
| OddSquare ‡ | -7.39e-01 | -7.39e-01 | -7.36e-01 | -7.37e-01 | -7.00e-01 | -7.37e-01 | 7.60e-02 | 1.10e-03 | 0.260 | T |
| Parsopoulos ‡ | 1.23e-15 | 9.56e-09 | 5.30e-09 | 1.98e-05 | 1.55e-05 | 5.41e-05 | 3.31e-05 | 7.33e-05 | 0.091 | T |
| Qing | 4.73e+00 | 1.25e+00 | 1.62e+01 | 2.20e+01 | 1.98e+01 | 3.27e+01 | 1.21e+01 | 3.01e+01 | 1.000 | T |
| Quintic | 2.05e-01 | 2.67e-01 | 1.34e+00 | 1.65e+00 | 1.62e+00 | 2.43e+00 | 1.29e+00 | 2.51e+00 | 1.000 | T |
| Rana ‡ | **-4.43e+03** | -3.56e+03 | **-4.30e+03** | -2.71e+03 | **-4.13e+03** | -2.74e+03 | **3.45e+02** | 3.71e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 1.42e-01 | 2.00e-01 | 1.49e-01 | 1.58e-01 | 4.65e-02 | 4.89e-02 | 1.000 | T |
| YaoLiu04 ° | 1.30e-02 | 1.36e-02 | 3.21e-02 | 3.43e-02 | 4.47e-02 | 4.05e-02 | 3.71e-02 | 2.31e-02 | 1.000 | T |
| Zacharov ° | 1.99e-03 | 7.09e-04 | 1.34e-02 | 8.09e-03 | 1.67e-02 | 1.07e-02 | 1.02e-02 | 7.99e-03 | 0.669 | T |
| ZeroSum ° | 0 | 1.21e+00 | 1.45e+00 | 1.71e+00 | 1.42e+00 | 1.75e+00 | 5.13e-01 | 3.45e-01 | 0.093 | T |

**Table A112. Unshifted mathematical functions, D = 10, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | **1.59e-05** | 4.13e-05 | **6.31e-05** | 2.45e-04 | **9.31e-05** | 3.16e-04 | **8.34e-05** | 3.25e-04 | 0.001 | W |
| Alpine01 ° | **4.50e-06** | 2.88e-04 | **2.12e-05** | 9.37e-04 | **4.88e-05** | 1.35e-03 | **6.42e-05** | 1.63e-03 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -2.37e+04 | -2.36e+04 | -2.07e+04 | -2.11e+04 | 4.77e+03 | 4.48e+03 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 4.89e-03 | 5.38e-02 | 5.99e-02 | 4.27e-01 | 1.06e+00 | 9.04e-01 | 2.51e+00 | 1.26e+00 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 1.72e-03 | 0 | 9.41e-03 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **1.91e-01** | 1.83e-01 | **2.61e-01** | 3.04e-01 | **2.63e-01** | 2.96e-01 | **2.83e-02** | 4.06e-02 | 0.021 | W |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **0** | 4.61e-08 | <0.001 | W |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.72e-01** | 6.67e-01 | **2.87e-02** | 7.43e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -9.36e-01 | **-9.36e-01** | -9.31e-01 | **-9.36e-01** | 2.75e-02 | **2.60e-09** | 0.031 | L |
| EggHolder ‡ | **-7.48e+03** | -7.00e+03 | **-6.70e+03** | -5.59e+03 | **-6.53e+03** | -5.44e+03 | **7.14e+02** | 9.43e+02 | 0.002 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 9.32e-03 | 1.79e-02 | 1.20e-01 | 8.95e-02 | 1.67e-01 | 1.33e-01 | 1.50e-01 | 1.46e-01 | 0.810 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | 4.43e-03 | 3.16e-03 | 0.654 | T |
| Levy03 | **0** | 5.17e-06 | **0** | 1.10e-05 | **0** | 1.17e-05 | **0** | 5.18e-06 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 1.09e+02 | 1.92e+01 | 1.65e+05 | 1.81e+05 | 1.07e+06 | 3.79e+06 | 3.06e+06 | 1.08e+07 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.04e-08 | 2.89e-08 | 1.04e-07 | 9.44e-08 | 2.90e-07 | 1.94e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 5.04e+02 | 7.04e+02 | 8.03e+02 | 9.01e+02 | 7.88e+02 | 8.58e+02 | 1.22e+02 | 5.82e+01 | 0.156 | T |
| OddSquare ‡ | -7.43e-01 | -1.00e+00 | -7.41e-01 | -7.40e-01 | -6.59e-01 | -7.66e-01 | 1.19e-01 | 8.08e-02 | 1.000 | T |
| Parsopoulos ‡ | **1.90e-25** | 2.19e-11 | **9.88e-13** | 4.00e-07 | **8.75e-06** | 4.98e-05 | **1.83e-05** | 5.88e-05 | 0.010 | W |
| Qing | **1.56e-05** | 8.78e-03 | **4.46e-04** | 6.89e-02 | **1.60e-02** | 6.73e-01 | **4.38e-02** | 9.90e-01 | <0.001 | W |
| Quintic | **1.47e-04** | 8.82e-02 | **1.02e-03** | 1.64e-01 | **2.46e-03** | 1.90e-01 | **5.46e-03** | 1.17e-01 | <0.001 | W |
| Rana ‡ | **-4.48e+03** | -3.94e+03 | **-4.41e+03** | -3.29e+03 | **-4.40e+03** | -3.22e+03 | **4.23e+01** | 5.04e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | **9.99e-02** | 9.99e-02 | **9.99e-02** | 1.17e-01 | **9.99e-02** | 3.79e-02 | **0** | 0.006 | L |
| YaoLiu04 ° | 3.34e-05 | 5.84e-05 | 3.80e-04 | 5.49e-04 | 4.79e-04 | 7.69e-04 | 3.88e-04 | 6.77e-04 | 1.000 | T |
| Zacharov ° | 6.63e-06 | **9.04e-07** | 3.95e-05 | **1.19e-05** | 7.95e-05 | **1.90e-05** | 9.18e-05 | **2.25e-05** | 0.007 | L |
| ZeroSum ° | 0 | 1.05e+00 | 1.59e+00 | 1.47e+00 | 1.58e+00 | 1.50e+00 | 5.45e-01 | 2.58e-01 | 0.616 | T |

**Table A113. Unshifted mathematical functions, D = 10, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | **0** | 0 | **1.09e-08** | 1.03e-07 | **2.65e-08** | 1.53e-07 | **4.97e-08** | 1.57e-07 | <0.001 | W |
| Alpine01 ° | **0** | 5.08e-05 | **0** | 5.11e-04 | **4.66e-07** | 6.17e-04 | **2.48e-06** | 3.10e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -2.37e+04 | -2.37e+04 | -2.07e+04 | -2.00e+04 | 4.36e+03 | 5.20e+03 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 3.16e-08 | 1.40e-07 | 8.70e-08 | 4.09e-07 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.26e-01 | 1.73e-01 | 2.94e-01 | 2.80e-01 | 2.76e-01 | 2.87e-01 | 2.13e-02 | 5.88e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **0** | 4.31e-08 | <0.001 | W |
| DixonPrice | **3.76e-07** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.00e-01** | 6.67e-01 | **2.03e-01** | 3.23e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 5.87e-10 | 1.000 | T |
| EggHolder ‡ | **-8.03e+03** | -7.29e+03 | **-6.96e+03** | -5.86e+03 | **-6.80e+03** | -5.83e+03 | **8.89e+02** | 6.49e+02 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 1.23e-02 | 1.08e-02 | 7.26e-02 | 7.54e-02 | 8.47e-02 | 1.13e-01 | 5.01e-02 | 1.42e-01 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **1.07e-04** | 2.39e-03 | <0.001 | W |
| Levy03 | **0** | 1.87e-06 | **0** | 4.04e-06 | **0** | 4.38e-06 | **0** | 1.63e-06 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 5.44e+03 | 1.60e-01 | 2.53e+05 | 1.38e+04 | 6.67e+05 | 4.85e+06 | 1.47e+06 | 1.36e+07 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 5.58e-08 | 1.16e-08 | 2.53e-07 | 6.87e-08 | 4.94e-07 | 1.15e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.07e+02 | 0 | 7.03e+02 | 6.53e+02 | 6.95e+02 | 5.83e+02 | 2.00e+02 | 2.53e+02 | 0.228 | T |
| OddSquare ‡ | -7.43e-01 | -1.01e+00 | -7.43e-01 | -7.41e-01 | -6.70e-01 | -7.60e-01 | 1.07e-01 | 6.77e-02 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 1.82e-11 | 1.82e-26 | 6.33e-07 | 1.56e-05 | 3.00e-05 | 6.09e-05 | 5.70e-05 | 1.000 | T |
| Qing | **0** | 8.50e-03 | **0** | 6.31e-01 | **0** | 1.15e+00 | **0** | 1.85e+00 | <0.001 | W |
| Quintic | **1.02e-08** | 3.06e-02 | **1.00e-07** | 8.33e-02 | **3.05e-07** | 1.74e-01 | **4.94e-07** | 5.01e-01 | <0.001 | W |
| Rana ‡ | **-4.44e+03** | -4.30e+03 | **-4.37e+03** | -3.56e+03 | **-4.36e+03** | -3.45e+03 | **4.60e+01** | 5.37e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 6.05e-08 | 0 | 0.129 | T |
| YaoLiu04 ° | **7.87e-08** | 1.19e-07 | **5.71e-07** | 2.25e-06 | **1.32e-06** | 3.07e-06 | **3.00e-06** | 3.28e-06 | 0.018 | W |
| Zacharov ° | 0 | **0** | 9.06e-08 | **0** | 4.26e-07 | **0** | 9.41e-07 | **0** | <0.001 | L |
| ZeroSum ° | 0 | 1.15e+00 | 1.52e+00 | 1.43e+00 | 1.49e+00 | 1.48e+00 | 6.76e-01 | 2.79e-01 | 1.000 | T |

**Table A114. Unshifted mathematical functions, D = 10, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Alpine01 ° | **0** | 2.13e-05 | **0** | 5.61e-04 | **0** | 5.86e-04 | **0** | 3.64e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.90e+04 | -2.37e+04 | -1.83e+04 | -2.13e+04 | 5.83e+03 | 3.89e+03 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 2.13e-01 | 2.94e-01 | 2.90e-01 | 2.84e-01 | 2.91e-01 | 2.20e-02 | 4.25e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | **1.57e-01** | 1.57e-01 | **1.57e-01** | 1.57e-01 | **1.72e-01** | 1.57e-01 | **8.58e-02** | 1.28e-08 | 0.002 | W |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 2.29e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.31e-01 | -9.36e-01 | 2.75e-02 | 2.15e-10 | 1.000 | T |
| EggHolder ‡ | **-8.12e+03** | -7.50e+03 | **-6.77e+03** | -6.16e+03 | **-6.70e+03** | -6.04e+03 | **7.46e+02** | 8.74e+02 | 0.012 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 3.69e-02 | 0 | 7.75e-02 | 4.73e-02 | 7.82e-02 | 5.73e-02 | 2.61e-02 | 4.37e-02 | 0.562 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **2.21e-03** | 8.89e-03 | <0.001 | W |
| Levy03 | **0** | 2.86e-07 | **0** | 1.47e-06 | **0** | 1.52e-06 | **0** | 8.42e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 3.25e-02 | 1.46e-01 | 1.29e+05 | 2.87e+03 | 7.49e+05 | 3.53e+05 | 1.41e+06 | 9.14e+05 | 0.907 | T |
| Mishra11 ° | 0 | 0 | 1.80e-08 | 0 | 1.25e-07 | 3.37e-08 | 2.15e-07 | 8.15e-08 | 0.686 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | **0** | 6.03e+02 | **0** | 5.25e+02 | **6.69e+01** | 2.84e+02 | **2.05e+02** | <0.001 | L |
| OddSquare ‡ | -7.43e-01 | -1.01e+00 | -6.41e-01 | -7.41e-01 | -6.18e-01 | -7.43e-01 | 1.39e-01 | 6.19e-02 | 0.760 | T |
| Parsopoulos ‡ | 3.75e-33 | 9.23e-11 | 4.12e-32 | 1.03e-07 | 4.56e-06 | 2.10e-05 | 1.46e-05 | 4.93e-05 | 0.492 | T |
| Qing | **0** | 1.43e-03 | **0** | 5.62e-01 | **0** | 5.08e-01 | **0** | 4.43e-01 | <0.001 | W |
| Quintic | **0** | 2.87e-02 | **0** | 4.16e-02 | **0** | 5.21e-02 | **0** | 2.68e-02 | <0.001 | W |
| Rana ‡ | **-4.39e+03** | -4.19e+03 | **-4.29e+03** | -3.37e+03 | **-4.30e+03** | -3.39e+03 | **4.62e+01** | 4.24e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.07e-01 | 9.99e-02 | 2.54e-02 | 0 | 0.185 | T |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | 0 | 1.05e+00 | 1.48e+00 | 1.47e+00 | 1.33e+00 | 1.48e+00 | 6.97e-01 | 2.74e-01 | 1.000 | T |

**Table A115. Unshifted mathematical functions, D = 10, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | 0 | 0 | 0 | 7.70e-02 | 0 | 2.93e-01 | 0 | 1.000 | T |
| Alpine01 ° | **0** | 0 | **0** | 3.28e-04 | **0** | 3.91e-04 | **0** | 4.38e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.75e+04 | -2.03e+04 | 6.09e+03 | 5.08e+03 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 1.90e-01 | 1.62e-01 | 2.94e-01 | 3.12e-01 | 2.85e-01 | 2.97e-01 | 2.38e-02 | 4.52e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.51e-01 | 1.57e-01 | 1.91e-01 | 4.85e-08 | 1.000 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 6.45e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.06e-01 | -9.36e-01 | 6.12e-02 | 5.55e-11 | 1.000 | T |
| EggHolder ‡ | **-7.64e+03** | -7.80e+03 | **-6.86e+03** | -6.29e+03 | **-6.87e+03** | -6.21e+03 | **3.74e+02** | 7.87e+02 | 0.013 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 2.96e-02 | **0** | 7.01e-02 | **3.54e-02** | 8.32e-02 | **4.61e-02** | 4.50e-02 | **3.67e-02** | 0.014 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 2.45e-03 | <0.001 | W |
| Levy03 | **0** | 1.40e-07 | **0** | 6.09e-07 | **0** | 5.75e-07 | **0** | 2.40e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 1.04e+02 | 1.52e+00 | 1.57e+05 | 7.01e+02 | 6.90e+05 | 3.95e+05 | 1.19e+06 | 1.64e+06 | 0.171 | T |
| Mishra11 ° | 0 | **0** | 5.58e-08 | **0** | 1.25e-07 | **1.05e-08** | 1.81e-07 | **2.24e-08** | 0.015 | L |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.25e+02 | 6.04e+01 | 2.37e+02 | 2.30e+02 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | -7.43e-01 | -7.43e-01 | -7.41e-01 | -6.37e-01 | -7.34e-01 | 1.35e-01 | 3.68e-02 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 5.74e-12 | 3.37e-32 | 1.86e-08 | 1.15e-05 | 1.83e-05 | 4.36e-05 | 4.25e-05 | 0.108 | T |
| Qing | **0** | 1.25e-03 | **0** | 1.05e-01 | **0** | 4.34e-01 | **0** | 6.99e-01 | <0.001 | W |
| Quintic | **0** | 1.47e-02 | **0** | 2.48e-02 | **0** | 3.23e-02 | **0** | 2.77e-02 | <0.001 | W |
| Rana ‡ | **-4.37e+03** | -4.37e+03 | **-4.27e+03** | -3.64e+03 | **-4.28e+03** | -3.65e+03 | **5.16e+01** | 4.55e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.27e-01 | 9.99e-02 | 4.50e-02 | 0 | 1.000 | T |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.02e+00 | **1.11e+00** | 1.38e+00 | **1.05e+00** | 1.38e+00 | **4.63e-01** | 2.41e-01 | 0.035 | W |

**Table A116. Unshifted mathematical functions, D = 10, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Alpine01 ° | **0** | 0 | **0** | 2.93e-04 | **0** | 3.28e-04 | **0** | 2.47e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.70e+04 | -2.03e+04 | 5.74e+03 | 4.67e+03 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 1.58e-01 | 2.94e-01 | 3.00e-01 | 3.00e-01 | 2.95e-01 | 2.17e-02 | 4.30e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.51e-01 | 1.57e-01 | 1.91e-01 | 6.01e-08 | 1.000 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.56e-01** | 6.67e-01 | **2.53e-01** | 1.02e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.01e-01 | -9.36e-01 | 6.47e-02 | 1.31e-10 | 1.000 | T |
| EggHolder ‡ | **-7.81e+03** | -7.00e+03 | **-6.90e+03** | -6.33e+03 | **-6.82e+03** | -6.08e+03 | **5.87e+02** | 7.96e+02 | 0.011 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 9.86e-03 | **0** | 7.26e-02 | **2.36e-02** | 8.88e-02 | **5.07e-02** | 6.02e-02 | **9.09e-02** | 0.013 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **2.94e-03** | 3.86e-03 | <0.001 | W |
| Levy03 | **0** | 5.11e-08 | **0** | 3.42e-07 | **0** | 3.66e-07 | **0** | 1.38e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 2.82e+00 | **4.26e-01** | 1.11e+05 | **1.68e+03** | 4.40e+05 | **8.77e+04** | 1.02e+06 | **1.66e+05** | 0.038 | L |
| Mishra11 ° | 0 | 0 | 2.49e-08 | 0 | 5.22e-08 | 5.20e-08 | 7.00e-08 | 1.40e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.11e+02 | 0 | 2.29e+02 | 0 | 0.413 | T |
| OddSquare ‡ | -7.43e-01 | **-8.40e-01** | -5.40e-01 | **-7.41e-01** | -5.74e-01 | **-7.44e-01** | 1.60e-01 | **1.83e-02** | 0.003 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.48e-12 | **1.87e-32** | 1.31e-08 | **1.82e-07** | 4.68e-06 | **5.70e-07** | 1.74e-05 | 0.026 | W |
| Qing | **0** | 5.91e-04 | **0** | 5.27e-01 | **0** | 1.10e+00 | **0** | 1.71e+00 | <0.001 | W |
| Quintic | **0** | 1.19e-02 | **0** | 2.38e-02 | **0** | 2.73e-02 | **0** | 1.23e-02 | <0.001 | W |
| Rana ‡ | **-4.38e+03** | -4.33e+03 | **-4.30e+03** | -3.43e+03 | **-4.30e+03** | -3.45e+03 | **3.99e+01** | 5.11e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.23e-01 | 9.99e-02 | 4.30e-02 | 0 | 1.000 | T |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.04e+00 | **1.02e+00** | 1.30e+00 | **8.36e-01** | 1.35e+00 | **4.27e-01** | 2.12e-01 | <0.001 | W |

**Table A117. Unshifted mathematical functions, D = 10, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | 0 | 0 | 0 | 3.19e-01 | 0 | 5.99e-01 | 0 | 0.334 | T |
| Alpine01 ° | **0** | 0 | **0** | 3.16e-04 | **0** | 3.32e-04 | **0** | 2.67e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | **-2.37e+04** | -1.43e+04 | **-2.37e+04** | -1.43e+04 | **-2.01e+04** | 4.82e+03 | **5.44e+03** | 0.024 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 1.95e-01 | 2.94e-01 | 2.88e-01 | 3.05e-01 | 2.93e-01 | 2.03e-02 | 3.72e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.98e-01 | 1.57e-01 | 2.19e-01 | 3.97e-08 | 1.000 | T |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.11e-01** | 6.67e-01 | **2.87e-01** | 3.33e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | -9.36e-01 | -9.36e-01 | -9.36e-01 | -8.81e-01 | -9.36e-01 | 7.38e-02 | 3.87e-11 | 0.492 | T |
| EggHolder ‡ | **-7.61e+03** | -7.26e+03 | **-6.75e+03** | -6.16e+03 | **-6.61e+03** | -6.03e+03 | **4.91e+02** | 7.64e+02 | 0.004 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 7.40e-03 | **0** | 8.00e-02 | **3.98e-02** | 8.41e-02 | **3.63e-02** | 4.61e-02 | **2.35e-02** | <0.001 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 1.24e-02 | <0.001 | W |
| Levy03 | **0** | 3.80e-08 | **0** | 1.67e-07 | **3.02e-02** | 1.96e-07 | **1.65e-01** | 1.26e-07 | <0.001 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 5.15e+01 | **2.42e-01** | 2.32e+05 | **8.46e+02** | 9.54e+05 | **7.93e+04** | 1.90e+06 | **1.94e+05** | 0.012 | L |
| Mishra11 ° | 0 | 0 | 0 | 0 | 7.95e-08 | 4.79e-08 | 1.68e-07 | 1.63e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.71e+01 | 0 | 6.64e+01 | 0 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | **-7.42e-01** | -5.40e-01 | **-7.41e-01** | -5.48e-01 | **-7.41e-01** | 1.96e-01 | **1.41e-03** | 0.023 | L |
| Parsopoulos ‡ | 3.75e-33 | 2.70e-12 | 3.37e-32 | 1.13e-08 | 2.01e-05 | 4.65e-06 | 9.68e-05 | 1.65e-05 | 1.000 | T |
| Qing | **0** | 3.21e-04 | **0** | 8.97e-01 | **0** | 7.43e-01 | **0** | 9.40e-01 | <0.001 | W |
| Quintic | **0** | 6.24e-03 | **0** | 1.17e-02 | **0** | 1.27e-02 | **0** | 4.79e-03 | <0.001 | W |
| Rana ‡ | **-4.32e+03** | -4.29e+03 | **-4.22e+03** | -3.50e+03 | **-4.23e+03** | -3.55e+03 | **3.22e+01** | 4.08e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | **9.99e-02** | 2.00e-01 | **9.99e-02** | 1.67e-01 | **9.99e-02** | 5.47e-02 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.09e+00 | **0** | 1.33e+00 | **3.33e-01** | 1.35e+00 | **4.80e-01** | 1.40e-01 | <0.001 | W |

**Table A118. Unshifted mathematical functions, D = 10, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 0 | **0** | 7.83e-01 | **0** | 1.06e+00 | **0** | 0.031 | L |
| Alpine01 ° | **0** | 0 | **0** | 2.33e-04 | **0** | 2.78e-04 | **0** | 2.47e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.37e+04 | -2.03e+04 | 6.34e+03 | 5.26e+03 | 0.145 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.09e-08 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **2.01e-01** | 3.28e-01 | **3.03e-01** | 3.22e-01 | **2.93e-01** | 2.31e-02 | **4.01e-02** | 0.042 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 4.75e-01 | **1.57e-01** | 3.43e-01 | **4.09e-08** | 0.042 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.78e-01** | 6.67e-01 | **2.30e-01** | 3.91e-04 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.94e-01 | **-9.36e-01** | 1.07e-01 | **5.76e-11** | <0.001 | L |
| EggHolder ‡ | **-7.41e+03** | -7.18e+03 | **-6.46e+03** | -5.59e+03 | **-6.51e+03** | -5.74e+03 | **4.83e+02** | 8.16e+02 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 2.21e-02 | **0** | 9.22e-02 | **2.03e-02** | 9.33e-02 | **3.14e-02** | 4.72e-02 | **3.42e-02** | <0.001 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.09e-08 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 3.94e-03 | <0.001 | W |
| Levy03 | **0** | 2.44e-08 | **0** | 7.53e-08 | **6.04e-02** | 7.56e-08 | **2.30e-01** | 3.21e-08 | 0.004 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 0 | 1.00e-02 | 1.63e+04 | 6.05e+02 | 2.92e+05 | 1.77e+05 | 5.06e+05 | 5.65e+05 | 0.768 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.00e-08 | 2.02e-08 | 1.06e-07 | 5.73e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 2.34e+01 | 0 | 1.28e+02 | 1.000 | T |
| OddSquare ‡ | -7.43e-01 | **-7.43e-01** | -3.93e-01 | **-7.41e-01** | -3.90e-01 | **-7.34e-01** | 2.32e-01 | **3.68e-02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.96e-13 | **1.87e-32** | 1.56e-09 | **6.42e-06** | 4.80e-07 | **3.46e-05** | 1.99e-06 | 0.003 | W |
| Qing | **0** | 2.75e-04 | **0** | 5.08e-01 | **0** | 8.34e-01 | **0** | 1.32e+00 | <0.001 | W |
| Quintic | **0** | 4.93e-03 | **0** | 7.38e-03 | **0** | 8.07e-03 | **0** | 2.63e-03 | <0.001 | W |
| Rana ‡ | **-4.35e+03** | -4.17e+03 | **-4.21e+03** | -3.52e+03 | **-4.21e+03** | -3.46e+03 | **6.86e+01** | 3.37e+02 | <0.001 | W |
| Salomon ° | 9.99e-02 | **9.99e-02** | 2.00e-01 | **9.99e-02** | 2.07e-01 | **9.99e-02** | 7.85e-02 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.10e+00 | **0** | 1.32e+00 | **0** | 1.32e+00 | **0** | 1.61e-01 | <0.001 | W |

**Table A119. Unshifted mathematical functions, D = 10, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 1.83e+00 | **0** | 1.69e+00 | **0** | 1.42e+00 | **0** | 0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 8.57e-05 | **0** | 2.01e-04 | **0** | 2.38e-04 | <0.001 | W |
| Alpine02 ‡ | -2.37e+04 | **-2.37e+04** | -8.65e+03 | **-1.87e+04** | -9.82e+03 | **-1.82e+04** | 5.39e+03 | **5.50e+03** | <0.001 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | 0 | 0 | 0 | 1.27e-08 | 0 | 4.65e-08 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **1.92e-01** | 3.28e-01 | **2.98e-01** | 3.28e-01 | **2.89e-01** | 2.37e-02 | **3.86e-02** | 0.002 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 6.11e-01 | **1.57e-01** | 3.30e-01 | **1.24e-08** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **4.89e-01** | 6.67e-01 | **3.00e-01** | 3.61e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -6.76e-01 | **-9.36e-01** | 1.99e-01 | **1.89e-10** | <0.001 | L |
| EggHolder ‡ | -7.07e+03 | -7.41e+03 | -6.16e+03 | -5.82e+03 | -6.16e+03 | -5.73e+03 | 6.56e+02 | 7.45e+02 | 0.499 | T |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 1.97e-02 | **0** | 9.60e-02 | **2.37e-02** | 1.10e-01 | **2.84e-02** | 8.26e-02 | **3.05e-02** | <0.001 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 1.27e-08 | 0 | 4.65e-08 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 5.79e-03 | <0.001 | W |
| Levy03 | **0** | 0 | **0** | 4.09e-08 | **1.26e-01** | 4.77e-08 | **5.46e-01** | 3.20e-08 | 0.015 | W |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 1.000 | T |
| Mishra07 ‡ | 0 | **2.16e-03** | 3.97e+04 | **8.16e+02** | 3.52e+05 | **5.50e+04** | 5.67e+05 | **1.93e+05** | 0.049 | L |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.21e-08 | 1.11e-08 | 1.13e-07 | 2.71e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| OddSquare ‡ | -5.40e-01 | **-7.43e-01** | -2.66e-02 | **-7.41e-01** | -9.24e-02 | **-6.74e-01** | 1.41e-01 | **1.28e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.26e-12 | **1.87e-32** | 6.29e-09 | **4.35e-10** | 2.36e-05 | **2.38e-09** | 8.97e-05 | <0.001 | W |
| Qing | **0** | 1.20e-04 | **0** | 1.88e-01 | **0** | 1.13e+00 | **0** | 2.95e+00 | <0.001 | W |
| Quintic | **0** | 2.78e-03 | **0** | 6.01e-03 | **0** | 1.72e-01 | **0** | 7.21e-01 | <0.001 | W |
| Rana ‡ | **-4.27e+03** | -4.10e+03 | **-4.19e+03** | -3.43e+03 | **-4.20e+03** | -3.36e+03 | **2.50e+01** | 4.07e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **9.99e-02** | 5.17e-01 | **9.99e-02** | 6.58e-01 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.26e+00 | **0** | 1.31e+00 | **0** | 1.71e-01 | <0.001 | W |

**Table A120. Unshifted mathematical functions, D = 10, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.65e+00 | **0** | 5.24e+00 | **0** | 7.03e+00 | **0** | 4.62e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 9.71e-06 | **1.48e-01** | 1.11e-04 | **8.11e-01** | 1.84e-04 | 0.042 | W |
| Alpine02 ‡ | -1.43e+04 | **-2.37e+04** | -5.23e+03 | **-2.12e+04** | -6.14e+03 | **-1.77e+04** | 3.75e+03 | **6.95e+03** | <0.001 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Csendes ° | 0 | **0** | 0 | **0** | 1.55e-07 | **0** | 2.94e-07 | **0** | 0.021 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | **1.57e-01** | 3.28e-01 | **2.67e-01** | 3.33e-01 | **2.66e-01** | 2.74e-02 | **4.05e-02** | <0.001 | L |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 9.66e-01 | **1.57e-01** | 5.55e-01 | **1.58e-08** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **4.44e-01** | 6.67e-01 | **3.20e-01** | 1.19e-05 | <0.001 | W |
| DropWave ° | -9.36e-01 | **-9.36e-01** | -4.78e-01 | **-9.36e-01** | -4.50e-01 | **-9.36e-01** | 2.07e-01 | **1.99e-10** | <0.001 | L |
| EggHolder ‡ | -7.36e+03 | -7.13e+03 | -5.86e+03 | -5.65e+03 | -5.95e+03 | -5.58e+03 | 6.46e+02 | 8.52e+02 | 1.000 | T |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 2.46e-02 | **0** | 7.38e-02 | **1.77e-02** | 1.16e-01 | **2.08e-02** | 9.73e-02 | **1.90e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 1.55e-07 | **0** | 2.94e-07 | **0** | 0.021 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 4.91e+03 | 0 | 9.79e+03 | 0 | 0.204 | T |
| LennardJones ‡ | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **-3.00e+00** | -3.00e+00 | **0** | 3.75e-03 | <0.001 | W |
| Levy03 | 0 | 0 | 0 | 3.04e-08 | 1.84e-01 | 3.49e-08 | 4.49e-01 | 2.74e-08 | 1.000 | T |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 6.51e-02 | 6.45e-02 | 3.57e-01 | 3.53e-01 | 1.000 | T |
| Mishra07 ‡ | 0 | 3.97e-02 | 1.43e+04 | 5.11e+02 | 5.21e+05 | 2.30e+04 | 1.17e+06 | 7.42e+04 | 0.682 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 5.03e-08 | 0 | 1.22e-07 | 1.06e-08 | 0.316 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 3.10e+01 | 0 | 1.70e+02 | 0 | 1.000 | T |
| OddSquare ‡ | -3.93e-01 | **-7.43e-01** | -2.16e-09 | **-5.38e-01** | -1.80e-02 | **-5.18e-01** | 7.37e-02 | **1.78e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 6.58e-11 | **4.12e-32** | 6.06e-09 | **2.68e-03** | 4.13e-06 | **1.47e-02** | 1.57e-05 | <0.001 | W |
| Qing | **0** | 4.07e-05 | **0** | 7.47e-01 | **0** | 5.91e+00 | **0** | 1.06e+01 | <0.001 | W |
| Quintic | **0** | 2.23e-03 | **0** | 5.90e-03 | **0** | 6.86e-01 | **0** | 1.54e+00 | <0.001 | W |
| Rana ‡ | **-4.26e+03** | -3.92e+03 | **-4.18e+03** | -3.11e+03 | **-4.11e+03** | -3.20e+03 | **1.42e+02** | 4.17e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 1.40e+00 | **9.99e-02** | 1.91e+00 | **9.99e-02** | 1.43e+00 | **0** | <0.001 | L |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Zacharov ° | 0 | 0 | 0 | 0 | 6.29e+00 | 0 | 2.02e+01 | 0 | 1.000 | T |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.24e+00 | **0** | 1.27e+00 | **0** | 1.65e-01 | <0.001 | W |

**Table A121. Unshifted mathematical functions, D = 20, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **2.74e-08** | 6.95e-07 | **5.11e-08** | 7.76e-07 | **5.61e-08** | 5.69e-07 | <0.001 | W |
| Ackley01 ° | 2.34e+00 | 2.50e+00 | 3.46e+00 | 3.39e+00 | 3.58e+00 | 3.36e+00 | 6.09e-01 | 4.26e-01 | 1.000 | T |
| Alpine01 ° | **1.52e-01** | 7.49e-01 | **1.29e+00** | 1.85e+00 | **1.29e+00** | 2.26e+00 | **7.61e-01** | 1.38e+00 | 0.027 | W |
| Alpine02 ‡ | -3.63e+08 | -2.12e+08 | -9.13e+07 | -2.57e+07 | -1.12e+08 | -4.90e+07 | 7.61e+07 | 6.03e+07 | 0.055 | T |
| Brown ° | 2.33e-02 | 1.72e-02 | 7.37e-02 | 6.18e-02 | 8.05e-02 | 6.78e-02 | 4.00e-02 | 4.26e-02 | 1.000 | T |
| ChungReynolds ° | 7.99e+01 | 1.41e+02 | 9.59e+02 | 9.09e+02 | 1.44e+03 | 1.86e+03 | 1.39e+03 | 2.99e+03 | 1.000 | T |
| Cigar ° | 6.00e+06 | 2.64e+06 | 1.91e+07 | 2.01e+07 | 2.24e+07 | 2.37e+07 | 1.55e+07 | 1.85e+07 | 1.000 | T |
| CosineMixture | **0** | 1.07e-01 | **4.08e-02** | 4.52e-01 | **6.32e-02** | 6.65e-01 | **6.19e-02** | 9.21e-01 | <0.001 | W |
| Csendes ° | 0 | 0 | 7.00e-08 | 2.42e-08 | 4.17e-07 | 5.54e-08 | 1.56e-06 | 6.99e-08 | 0.383 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.20e-01** | 3.50e-01 | **3.84e-01** | 5.30e-01 | **3.94e-01** | 5.12e-01 | **5.29e-02** | 9.13e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 5.76e-01 | **2.23e-01** | 1.38e-01 | **1.62e-01** | <0.001 | L |
| DixonPrice | 3.46e+00 | **2.18e+00** | 8.45e+00 | **6.35e+00** | 1.06e+01 | **6.58e+00** | 7.86e+00 | **2.78e+00** | 0.028 | L |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-7.86e-01** | -7.43e-01 | **-7.90e-01** | 7.11e-02 | **6.51e-02** | <0.001 | L |
| EggHolder ‡ | -9.06e+03 | -9.93e+03 | -6.20e+03 | -5.49e+03 | -6.55e+03 | -6.08e+03 | 1.14e+03 | 1.36e+03 | 1.000 | T |
| Exponential ° | 3.16e-04 | 5.94e-04 | 1.46e-03 | 1.51e-03 | 1.66e-03 | 1.85e-03 | 9.48e-04 | 1.12e-03 | 1.000 | T |
| Griewank ° | 3.14e-01 | 4.53e-01 | 8.76e-01 | 8.25e-01 | 7.99e-01 | 8.04e-01 | 1.83e-01 | 1.47e-01 | 1.000 | T |
| Infinity ° | 0 | 0 | 7.00e-08 | 2.42e-08 | 4.17e-07 | 5.54e-08 | 1.56e-06 | 6.99e-08 | 0.383 | T |
| Katsuura ° | **0** | 7.13e+14 | **0** | 3.97e+24 | **4.97e+00** | 4.53e+30 | **1.85e+01** | 1.96e+31 | <0.001 | W |
| LennardJones ‡ | -1.18e+01 | -1.14e+01 | -9.35e+00 | -8.72e+00 | -9.19e+00 | -8.71e+00 | 1.88e+00 | 1.45e+00 | 1.000 | T |
| Levy03 | 1.04e-02 | 4.01e-03 | 4.18e-02 | 4.30e-02 | 7.09e-02 | 7.74e-02 | 7.17e-02 | 8.44e-02 | 1.000 | T |
| Mishra01 | **8.94e-07** | 2.72e-02 | **2.65e-03** | 1.32e-01 | **4.19e-03** | 1.25e-01 | **4.07e-03** | 5.12e-02 | <0.001 | W |
| Mishra02 | **8.10e-05** | 6.46e-02 | **6.49e-03** | 1.75e-01 | **8.48e-03** | 2.46e-01 | **6.42e-03** | 3.62e-01 | <0.001 | W |
| Mishra07 ‡ | 1.12e+27 | 1.21e+25 | 5.67e+30 | 3.89e+27 | 3.19e+31 | 7.08e+35 | 6.50e+31 | 1.84e+36 | 0.923 | T |
| Mishra11 ° | 0 | 0 | 4.64e-08 | 4.42e-08 | 2.99e-07 | 8.97e-07 | 8.23e-07 | 4.37e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.83e+03 | 1.82e+03 | 1.93e+03 | 1.93e+03 | 1.93e+03 | 1.93e+03 | 2.23e+01 | 2.45e+01 | 1.000 | T |
| OddSquare ‡ | -9.32e-02 | **-4.86e-01** | -7.90e-06 | **-3.40e-02** | -3.59e-03 | **-8.59e-02** | 1.70e-02 | **1.17e-01** | <0.001 | L |
| Parsopoulos ‡ | 1.26e-16 | 2.41e-10 | 8.30e-08 | 1.88e-05 | 1.69e-05 | 6.06e-05 | 3.57e-05 | 8.38e-05 | 0.153 | T |
| Qing | 1.55e+04 | 6.70e+03 | 3.30e+05 | 1.84e+05 | 5.71e+05 | 3.98e+05 | 5.96e+05 | 5.10e+05 | 1.000 | T |
| Quintic | **8.78e+00** | 9.09e+00 | **1.97e+01** | 3.56e+01 | **2.11e+01** | 3.48e+01 | **8.65e+00** | 1.12e+01 | <0.001 | W |
| Rana ‡ | **-8.29e+03** | -4.39e+03 | **-5.85e+03** | -3.54e+03 | **-5.77e+03** | -3.60e+03 | **1.06e+03** | 3.44e+02 | <0.001 | W |
| Salomon ° | 6.00e-01 | **5.00e-01** | 1.10e+00 | **8.07e-01** | 1.07e+00 | **8.85e-01** | 2.71e-01 | **1.83e-01** | 0.024 | L |
| YaoLiu04 ° | 5.64e-01 | **3.01e-01** | 9.42e-01 | **6.03e-01** | 9.73e-01 | **6.22e-01** | 2.55e-01 | **2.14e-01** | <0.001 | L |
| Zacharov ° | 1.12e+00 | **7.76e-01** | 4.70e+00 | **1.81e+00** | 5.56e+00 | **1.93e+00** | 3.47e+00 | **7.45e-01** | <0.001 | L |
| ZeroSum ° | 1.05e+00 | 1.06e+00 | 1.63e+00 | 1.66e+00 | 1.63e+00 | 1.71e+00 | 4.07e-01 | 4.97e-01 | 1.000 | T |

**Table A122. Unshifted mathematical functions, D = 20, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 1.03e-08 | 0 | 2.39e-08 | 0.360 | T |
| Ackley01 ° | 2.53e-02 | **2.39e-02** | 1.25e-01 | **7.72e-02** | 5.41e-01 | **7.83e-02** | 6.26e-01 | **3.60e-02** | 0.015 | L |
| Alpine01 ° | 2.00e-03 | 5.59e-03 | 9.68e-03 | 1.20e-02 | 3.86e-02 | 5.40e-02 | 1.60e-01 | 9.75e-02 | 0.054 | T |
| Alpine02 ‡ | -4.36e+08 | -6.90e+08 | -1.56e+08 | -1.20e+08 | -1.60e+08 | -1.72e+08 | 1.08e+08 | 1.70e+08 | 1.000 | T |
| Brown ° | 1.21e-05 | 1.81e-05 | 5.79e-05 | 7.52e-05 | 9.22e-05 | 1.08e-04 | 8.31e-05 | 9.13e-05 | 1.000 | T |
| ChungReynolds ° | **1.70e-05** | 9.56e-05 | **2.60e-04** | 2.16e-03 | **5.72e-04** | 5.16e-03 | **1.25e-03** | 7.44e-03 | <0.001 | W |
| Cigar ° | **9.35e+02** | 4.53e+03 | **1.08e+04** | 2.48e+04 | **1.19e+04** | 3.52e+04 | **6.89e+03** | 3.21e+04 | 0.001 | W |
| CosineMixture | **0** | 1.81e-02 | **0** | 8.11e-02 | **0** | 9.79e-02 | **0** | 9.36e-02 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.69e-01** | 2.86e-01 | **3.12e-01** | 3.79e-01 | **3.11e-01** | 4.06e-01 | **1.21e-02** | 8.98e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 5.59e-01 | 2.82e-01 | 2.49e-01 | 2.11e-01 | 0.193 | T |
| DixonPrice | 6.73e-01 | **6.69e-01** | 1.05e+00 | **7.08e-01** | 1.36e+00 | **7.75e-01** | 7.28e-01 | **1.24e-01** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-7.86e-01** | -7.41e-01 | **-8.46e-01** | 7.48e-02 | **7.50e-02** | <0.001 | L |
| EggHolder ‡ | -1.36e+04 | -1.28e+04 | -8.57e+03 | -6.06e+03 | -9.25e+03 | -7.51e+03 | 2.66e+03 | 2.36e+03 | 0.193 | T |
| Exponential ° | **9.79e-08** | 4.89e-07 | **8.07e-07** | 2.32e-06 | **9.72e-07** | 2.89e-06 | **7.34e-07** | 2.17e-06 | <0.001 | W |
| Griewank ° | 6.18e-04 | 9.85e-04 | 1.49e-02 | 2.46e-02 | 1.81e-02 | 2.78e-02 | 1.54e-02 | 2.59e-02 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | **0** | 0 | **0** | 4.03e-03 | **0** | 2.36e-01 | **0** | 6.29e-01 | 0.001 | W |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.13e+01 | -1.07e+01 | -1.02e+01 | -1.03e+01 | 2.04e+00 | 1.78e+00 | 1.000 | T |
| Levy03 | 3.44e-06 | 4.32e-05 | 3.37e-05 | 9.36e-05 | 5.90e-05 | 9.85e-05 | 7.34e-05 | 3.15e-05 | 0.085 | T |
| Mishra01 | **0** | 0 | **0** | 6.77e-02 | **0** | 6.16e-02 | **0** | 2.71e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.93e-02 | **4.53e-08** | 7.56e-02 | **4.53e-08** | 7.81e-02 | **0** | 3.04e-02 | <0.001 | W |
| Mishra07 ‡ | 1.50e+27 | **2.70e+22** | 4.81e+29 | **5.62e+26** | 1.93e+30 | **3.10e+30** | 4.06e+30 | **1.70e+31** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 3.09e-08 | 2.06e-08 | 1.16e-07 | 1.39e-07 | 2.45e-07 | 2.39e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.62e+03 | 1.81e+03 | 1.93e+03 | 1.91e+03 | 1.87e+03 | 1.89e+03 | 9.81e+01 | 5.35e+01 | 1.000 | T |
| OddSquare ‡ | -3.89e-01 | **-7.37e-01** | -2.22e-02 | **-3.90e-01** | -5.25e-02 | **-3.86e-01** | 9.00e-02 | **1.60e-01** | <0.001 | L |
| Parsopoulos ‡ | 6.44e-27 | 3.94e-10 | 3.63e-15 | 1.93e-07 | 2.47e-05 | 1.97e-05 | 6.11e-05 | 4.20e-05 | 1.000 | T |
| Qing | 1.58e+00 | 8.06e-01 | 3.48e+01 | 6.23e+01 | 3.38e+01 | 7.95e+01 | 2.30e+01 | 7.35e+01 | 0.114 | T |
| Quintic | **3.23e-01** | 4.57e-01 | **5.89e-01** | 5.41e+00 | **1.06e+00** | 6.09e+00 | **2.04e+00** | 4.67e+00 | <0.001 | W |
| Rana ‡ | **-9.16e+03** | -5.91e+03 | **-9.07e+03** | -3.89e+03 | **-8.91e+03** | -4.09e+03 | **8.40e+02** | 8.12e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **2.00e-01** | 3.00e-01 | **2.00e-01** | 3.30e-01 | **2.40e-01** | 6.51e-02 | **4.98e-02** | <0.001 | L |
| YaoLiu04 ° | 7.59e-02 | **2.32e-02** | 4.50e-01 | **6.72e-02** | 4.74e-01 | **7.53e-02** | 2.49e-01 | **3.42e-02** | <0.001 | L |
| Zacharov ° | 1.87e-01 | **1.74e-02** | 1.24e+00 | **5.09e-02** | 1.12e+00 | **6.30e-02** | 5.92e-01 | **4.23e-02** | <0.001 | L |
| ZeroSum ° | 1.06e+00 | 1.06e+00 | 1.60e+00 | 1.52e+00 | 1.67e+00 | 1.58e+00 | 3.75e-01 | 3.97e-01 | 1.000 | T |

**Table A123. Unshifted mathematical functions, D = 20, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.06e-04 | **1.20e-04** | 1.08e-03 | **4.97e-04** | 3.28e-01 | **5.32e-04** | 6.14e-01 | **2.36e-04** | 0.047 | L |
| Alpine01 ° | **1.32e-05** | 1.19e-03 | **1.23e-04** | 3.22e-03 | **1.49e-04** | 3.12e-03 | **1.15e-04** | 1.00e-03 | <0.001 | W |
| Alpine02 ‡ | -3.44e+08 | -4.33e+08 | -9.63e+07 | -1.08e+08 | -1.24e+08 | -1.33e+08 | 8.59e+07 | 1.08e+08 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 1.19e-08 | 0 | 2.12e-08 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 6.42e-02 | 4.89e-01 | 4.67e+00 | 2.51e+00 | 3.84e+02 | 2.83e+00 | 1.24e+03 | 1.96e+00 | 0.061 | T |
| CosineMixture | **0** | 1.86e-02 | **0** | 5.30e-02 | **0** | 5.90e-02 | **0** | 2.83e-02 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.94e-01** | 2.93e-01 | **3.11e-01** | 3.66e-01 | **3.12e-01** | 3.68e-01 | **1.04e-02** | 4.57e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.01e-01 | 3.29e-01 | 2.82e-01 | 2.30e-01 | 0.576 | T |
| DixonPrice | 9.68e-02 | 6.67e-01 | 6.69e-01 | 6.67e-01 | 8.46e-01 | 6.68e-01 | 4.09e-01 | 2.19e-03 | 0.120 | T |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.30e-01 | **-8.86e-01** | 7.97e-02 | **7.22e-02** | <0.001 | L |
| EggHolder ‡ | **-1.51e+04** | -1.15e+04 | **-1.26e+04** | -8.82e+03 | **-1.21e+04** | -8.11e+03 | **2.00e+03** | 2.15e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 1.66e-08 | 1.04e-07 | 1.48e-02 | 9.05e-03 | 2.09e-02 | 9.70e-03 | 2.20e-02 | 1.15e-02 | 0.375 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.89e-08 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.19e+01 | -1.21e+01 | -1.13e+01 | -1.13e+01 | 1.57e+00 | 1.44e+00 | 1.000 | T |
| Levy03 | **0** | 1.27e-05 | **0** | 3.06e-05 | **0** | 1.17e-03 | **0** | 6.21e-03 | <0.001 | W |
| Mishra01 | **0** | 4.63e-03 | **0** | 4.37e-02 | **0** | 4.15e-02 | **0** | 1.53e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.93e-02 | **4.53e-08** | 5.04e-02 | **4.53e-08** | 5.36e-02 | **0** | 1.67e-02 | <0.001 | W |
| Mishra07 ‡ | 2.72e+24 | 1.94e+24 | 8.15e+28 | 4.88e+26 | 9.23e+29 | 1.12e+31 | 2.92e+30 | 4.94e+31 | 0.279 | T |
| Mishra11 ° | 0 | 0 | 2.17e-08 | 1.41e-08 | 9.68e-08 | 1.12e-07 | 1.77e-07 | 2.55e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.41e+03 | 1.41e+03 | 1.81e+03 | 1.75e+03 | 1.79e+03 | 1.74e+03 | 1.28e+02 | 1.38e+02 | 0.808 | T |
| OddSquare ‡ | -2.07e-01 | **-7.39e-01** | -5.00e-02 | **-5.37e-01** | -6.03e-02 | **-5.37e-01** | 5.81e-02 | **1.42e-01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 3.31e-13 | 1.34e-21 | 3.15e-07 | 1.94e-05 | 5.94e-05 | 6.19e-05 | 1.35e-04 | 0.808 | T |
| Qing | **1.90e-04** | 7.36e-01 | **5.59e-03** | 3.09e+01 | **1.59e-02** | 3.94e+01 | **2.15e-02** | 3.69e+01 | <0.001 | W |
| Quintic | **6.62e-04** | 2.36e-01 | **6.78e-03** | 7.32e-01 | **1.06e-02** | 2.49e+00 | **1.28e-02** | 3.28e+00 | <0.001 | W |
| Rana ‡ | **-9.15e+03** | -5.40e+03 | **-8.99e+03** | -4.11e+03 | **-9.01e+03** | -4.13e+03 | **5.70e+01** | 5.71e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 2.63e-01 | **1.93e-01** | 6.69e-02 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 2.38e-02 | **2.11e-03** | 1.65e-01 | **5.39e-03** | 1.99e-01 | **5.55e-03** | 1.40e-01 | **2.21e-03** | <0.001 | L |
| Zacharov ° | 8.89e-03 | **1.87e-04** | 2.14e-01 | **1.41e-03** | 3.17e-01 | **1.43e-03** | 3.81e-01 | **1.01e-03** | <0.001 | L |
| ZeroSum ° | 1.06e+00 | **1.05e+00** | 1.83e+00 | **1.40e+00** | 1.93e+00 | **1.48e+00** | 6.39e-01 | **2.49e-01** | 0.002 | L |

**Table A124. Unshifted mathematical functions, D = 20, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.78e-08 | **4.08e-08** | 1.79e-06 | **1.25e-07** | 5.96e-01 | **1.37e-07** | 8.37e-01 | **6.80e-08** | <0.001 | L |
| Alpine01 ° | **0** | 1.26e-03 | **4.92e-08** | 2.27e-03 | **3.57e-07** | 2.34e-03 | **6.55e-07** | 5.64e-04 | <0.001 | W |
| Alpine02 ‡ | -4.37e+08 | -4.36e+08 | -9.63e+07 | -9.63e+07 | -1.40e+08 | -1.28e+08 | 1.05e+08 | 9.62e+07 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | **0** | 3.64e-07 | **4.87e-08** | 2.80e-06 | **1.31e-07** | 6.35e-06 | **2.08e-07** | 0.017 | L |
| CosineMixture | **0** | 0 | **0** | 3.17e-02 | **0** | 4.19e-02 | **0** | 3.67e-02 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.94e-01 | 2.79e-01 | 3.28e-01 | 3.48e-01 | 3.22e-01 | 3.46e-01 | 1.33e-02 | 3.94e-02 | 0.113 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 7.31e-01 | 4.39e-01 | 2.71e-01 | 2.34e-01 | 1.000 | T |
| DixonPrice | 7.53e-03 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 7.21e-01 | 6.67e-01 | 3.49e-01 | 1.13e-03 | 1.000 | T |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -7.86e-01 | **-9.36e-01** | -7.25e-01 | **-8.91e-01** | 8.15e-02 | **7.01e-02** | <0.001 | L |
| EggHolder ‡ | **-1.47e+04** | -1.28e+04 | **-1.24e+04** | -9.79e+03 | **-1.17e+04** | -9.42e+03 | **2.58e+03** | 2.08e+03 | 0.003 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | 0 | 1.11e-02 | 8.39e-03 | 1.33e-02 | 1.03e-02 | 1.26e-02 | 1.18e-02 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -1.27e+01 | -1.27e+01 | -1.23e+01 | -1.19e+01 | -1.18e+01 | -1.09e+01 | 1.57e+00 | 1.66e+00 | 0.113 | T |
| Levy03 | **0** | 5.71e-06 | **0** | 1.05e-05 | **0** | 1.20e-05 | **0** | 5.18e-06 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 2.80e-02 | **0** | 2.92e-02 | **0** | 1.20e-02 | <0.001 | W |
| Mishra02 | **4.53e-08** | 2.66e-02 | **4.53e-08** | 3.85e-02 | **4.53e-08** | 4.33e-02 | **0** | 1.76e-02 | <0.001 | W |
| Mishra07 ‡ | 8.72e+25 | **4.35e+23** | 9.99e+28 | **4.75e+26** | 3.46e+29 | **8.98e+27** | 5.36e+29 | **4.30e+28** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 6.12e-08 | 2.38e-08 | 1.61e-07 | 1.11e-07 | 4.25e-07 | 2.33e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.41e+03 | 8.11e+02 | 1.71e+03 | 1.45e+03 | 1.70e+03 | 1.48e+03 | 1.46e+02 | 3.22e+02 | 0.112 | T |
| OddSquare ‡ | -3.93e-01 | **-7.38e-01** | -3.07e-02 | **-5.36e-01** | -7.91e-02 | **-4.91e-01** | 9.80e-02 | **1.17e-01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 1.33e-13 | 3.37e-32 | 1.82e-08 | 1.27e-05 | 2.47e-05 | 4.10e-05 | 5.91e-05 | 0.576 | T |
| Qing | **0** | 3.68e-01 | **0** | 1.38e+01 | **0** | 2.78e+01 | **1.12e-08** | 3.65e+01 | <0.001 | W |
| Quintic | **8.73e-08** | 1.29e-01 | **1.02e-06** | 2.83e-01 | **1.69e-02** | 8.13e-01 | **9.26e-02** | 1.73e+00 | <0.001 | W |
| Rana ‡ | **-9.11e+03** | -6.69e+03 | **-8.95e+03** | -4.17e+03 | **-8.95e+03** | -4.40e+03 | **5.65e+01** | 8.98e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 2.80e-01 | **1.73e-01** | 7.61e-02 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 7.79e-03 | **1.95e-05** | 1.23e-01 | **5.02e-05** | 1.61e-01 | **5.53e-05** | 1.51e-01 | **2.43e-05** | <0.001 | L |
| Zacharov ° | 2.27e-04 | **6.03e-08** | 7.21e-03 | **7.29e-07** | 2.54e-02 | **1.19e-06** | 8.14e-02 | **1.26e-06** | <0.001 | L |
| ZeroSum ° | 1.23e+00 | **1.15e+00** | 1.79e+00 | **1.50e+00** | 1.95e+00 | **1.53e+00** | 5.43e-01 | **2.98e-01** | 0.002 | L |

**Table A125. Unshifted mathematical functions, D = 20, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 1.16e+00 | **0** | 8.80e-01 | **0** | 9.65e-01 | **0** | 0.008 | L |
| Alpine01 ° | **0** | 0 | **0** | 1.38e-03 | **6.04e-07** | 1.34e-03 | **3.31e-06** | 8.13e-04 | <0.001 | W |
| Alpine02 ‡ | -3.44e+08 | -4.36e+08 | -5.83e+07 | -7.58e+07 | -7.59e+07 | -1.35e+08 | 6.28e+07 | 1.14e+08 | 0.979 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 1.25e-02 | **0** | 2.23e-02 | **0** | 6.03e-02 | **0** | 1.47e-01 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.08e-08 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.78e-01 | 2.59e-01 | 3.28e-01 | 3.26e-01 | 3.24e-01 | 3.34e-01 | 1.82e-02 | 4.87e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 8.72e-01 | 4.70e-01 | 3.96e-01 | 2.25e-01 | 0.098 | T |
| DixonPrice | **7.01e-06** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 2.24e-04 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -6.72e-01 | **-8.96e-01** | 1.03e-01 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-1.51e+04** | -1.22e+04 | **-1.31e+04** | -9.68e+03 | **-1.29e+04** | -9.74e+03 | **1.08e+03** | 1.64e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | 0 | 9.86e-03 | 0 | 1.36e-02 | 5.64e-03 | 1.42e-02 | 9.78e-03 | 0.406 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.08e-08 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.23e+01 | -1.21e+01 | -1.17e+01 | -1.13e+01 | 1.63e+00 | 1.55e+00 | 0.908 | T |
| Levy03 | **0** | 1.58e-06 | **0** | 3.76e-06 | **0** | 4.11e-06 | **0** | 1.59e-06 | <0.001 | W |
| Mishra01 | **0** | 5.47e-03 | **0** | 2.25e-02 | **0** | 2.31e-02 | **0** | 8.45e-03 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.47e-02 | **4.53e-08** | 2.96e-02 | **4.53e-08** | 7.10e-02 | **0** | 2.32e-01 | <0.001 | W |
| Mishra07 ‡ | 1.38e+24 | **1.15e+24** | 1.38e+29 | **3.09e+26** | 2.66e+29 | **7.62e+27** | 4.41e+29 | **2.81e+28** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 3.61e-08 | 1.44e-08 | 4.53e-07 | 1.39e-07 | 1.93e-06 | 3.25e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 9.11e+02 | **0** | 1.51e+03 | **0** | 1.49e+03 | **1.20e+02** | 2.49e+02 | **4.59e+02** | <0.001 | L |
| OddSquare ‡ | -5.39e-01 | **-7.40e-01** | -1.24e-02 | **-5.37e-01** | -5.48e-02 | **-5.39e-01** | 1.06e-01 | **1.60e-01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 9.13e-12 | 1.87e-32 | 1.14e-08 | 3.33e-06 | 1.07e-05 | 1.06e-05 | 3.18e-05 | 0.097 | T |
| Qing | **0** | 6.82e-01 | **0** | 1.56e+01 | **0** | 3.83e+01 | **0** | 4.26e+01 | <0.001 | W |
| Quintic | **0** | 5.71e-02 | **0** | 1.48e-01 | **0** | 5.52e-01 | **0** | 1.44e+00 | <0.001 | W |
| Rana ‡ | **-9.00e+03** | -6.47e+03 | **-8.89e+03** | -4.64e+03 | **-8.90e+03** | -4.82e+03 | **4.33e+01** | 1.01e+03 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 3.20e-01 | **1.63e-01** | 8.05e-02 | **4.90e-02** | <0.001 | L |
| YaoLiu04 ° | 1.86e-03 | **0** | 8.95e-02 | **2.53e-08** | 1.17e-01 | **3.23e-08** | 1.17e-01 | **2.66e-08** | <0.001 | L |
| Zacharov ° | 1.41e-06 | **0** | 1.27e-04 | **0** | 5.85e-04 | **0** | 1.04e-03 | **0** | <0.001 | L |
| ZeroSum ° | 1.00e+00 | 1.06e+00 | 1.23e+00 | 1.42e+00 | 1.39e+00 | 1.47e+00 | 4.04e-01 | 2.80e-01 | 1.000 | T |

**Table A126. Unshifted mathematical functions, D = 20, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 1.65e+00 | **0** | 1.62e+00 | **0** | 9.43e-01 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 2.97e-05 | **0** | 9.35e-04 | **0** | 1.02e-03 | **0** | 6.81e-04 | <0.001 | W |
| Alpine02 ‡ | -2.64e+08 | -7.22e+08 | -5.72e+07 | -7.57e+07 | -6.73e+07 | -1.55e+08 | 5.78e+07 | 1.65e+08 | 0.372 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 1.42e-02 | **0** | 2.44e-02 | **0** | 3.89e-02 | **0** | 3.23e-02 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.08e-08 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.11e-01 | 2.68e-01 | 3.28e-01 | 3.29e-01 | 3.26e-01 | 3.36e-01 | 1.21e-02 | 4.54e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 6.27e-01 | **1.57e-01** | 9.14e-01 | **3.60e-01** | 3.84e-01 | **2.37e-01** | 0.002 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 3.21e-04 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -6.41e-01 | **-9.11e-01** | 1.11e-01 | **5.70e-02** | <0.001 | L |
| EggHolder ‡ | **-1.47e+04** | -1.28e+04 | **-1.25e+04** | -1.02e+04 | **-1.22e+04** | -9.65e+03 | **1.91e+03** | 1.99e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | 0 | 1.35e-02 | 8.03e-03 | 1.79e-02 | 9.05e-03 | 1.97e-02 | 1.25e-02 | 0.555 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 2.08e-08 | 0 | 1.000 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | **-1.27e+01** | -1.27e+01 | **-1.23e+01** | -1.17e+01 | **-1.19e+01** | -1.11e+01 | **1.45e+00** | 1.84e+00 | 0.004 | W |
| Levy03 | **0** | 1.60e-06 | **0** | 2.81e-06 | **6.31e-02** | 3.28e-06 | **3.46e-01** | 1.26e-06 | <0.001 | W |
| Mishra01 | **0** | 0 | **0** | 1.91e-02 | **0** | 1.67e-02 | **0** | 7.08e-03 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.53e-08 | **4.53e-08** | 2.32e-02 | **4.53e-08** | 2.41e-02 | **0** | 9.55e-03 | <0.001 | W |
| Mishra07 ‡ | 2.35e+25 | **1.06e+22** | 1.27e+29 | **1.88e+26** | 2.07e+29 | **7.35e+26** | 2.28e+29 | **1.06e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 1.70e-08 | 2.27e-08 | 6.00e-08 | 1.04e-07 | 8.56e-08 | 2.25e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.15e+02 | **0** | 1.36e+03 | **0** | 1.28e+03 | **4.19e+02** | 4.18e+02 | **7.75e+02** | <0.001 | L |
| OddSquare ‡ | -2.85e-01 | **-7.40e-01** | -1.02e-02 | **-5.37e-01** | -3.12e-02 | **-5.28e-01** | 5.45e-02 | **1.42e-01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 3.22e-11 | 1.87e-32 | 6.15e-09 | 5.03e-06 | 6.65e-06 | 1.22e-05 | 2.07e-05 | 0.826 | T |
| Qing | **0** | 3.68e-01 | **0** | 3.43e+01 | **0** | 3.76e+01 | **0** | 2.88e+01 | <0.001 | W |
| Quintic | **0** | 5.72e-02 | **0** | 1.16e-01 | **0** | 5.05e-01 | **0** | 1.43e+00 | <0.001 | W |
| Rana ‡ | **-8.98e+03** | -7.28e+03 | **-8.92e+03** | -4.60e+03 | **-8.91e+03** | -4.61e+03 | **4.33e+01** | 8.39e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 3.00e-01 | **2.00e-01** | 3.40e-01 | **1.53e-01** | 8.94e-02 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 8.67e-03 | **0** | 5.48e-02 | **0** | 1.10e-01 | **0** | 1.08e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.01e-07 | **0** | 1.73e-05 | **0** | 1.89e-04 | **0** | 4.38e-04 | **0** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.17e+00 | **1.06e+00** | 1.40e+00 | **1.10e+00** | 1.49e+00 | **1.32e-01** | 2.56e-01 | <0.001 | W |

**Table A127. Unshifted mathematical functions, D = 20, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 2.09e+00 | **0** | 2.14e+00 | **0** | 1.38e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 5.18e-04 | **0** | 7.49e-04 | **0** | 6.61e-04 | <0.001 | W |
| Alpine02 ‡ | -2.08e+08 | -3.36e+08 | -4.59e+07 | -9.65e+07 | -6.42e+07 | -1.17e+08 | 4.81e+07 | 8.44e+07 | 0.147 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 9.91e-03 | **0** | 1.93e-02 | **0** | 2.53e-02 | **0** | 1.95e-02 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 3.47e-08 | 0 | 9.79e-08 | 0 | 0.216 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.28e-01 | 2.75e-01 | 3.44e-01 | 3.48e-01 | 3.37e-01 | 3.53e-01 | 8.12e-03 | 3.81e-02 | 0.961 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.25e+00 | **4.70e-01** | 4.96e-01 | **2.25e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.44e-01** | 6.67e-01 | **1.22e-01** | 1.12e-05 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-9.36e-01** | -5.76e-01 | **-9.16e-01** | 9.91e-02 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.55e+04** | -1.23e+04 | **-1.27e+04** | -9.72e+03 | **-1.25e+04** | -9.37e+03 | **1.30e+03** | 1.81e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 2.21e-02 | **0** | 2.79e-02 | **4.96e-03** | 2.19e-02 | **8.42e-03** | <0.001 | L |
| Infinity ° | 0 | 0 | 0 | 0 | 3.47e-08 | 0 | 9.79e-08 | 0 | 0.216 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.23e+01 | -1.23e+01 | -1.23e+01 | -1.17e+01 | -1.13e+01 | 1.74e+00 | 1.67e+00 | 0.114 | T |
| Levy03 | **0** | 4.68e-07 | **0** | 1.42e-06 | **3.02e-02** | 2.11e-03 | **1.65e-01** | 1.16e-02 | <0.001 | W |
| Mishra01 | **0** | 6.84e-03 | **0** | 1.44e-02 | **0** | 2.49e-01 | **0** | 1.28e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 1.08e-02 | **4.53e-08** | 1.74e-02 | **4.53e-08** | 8.66e-02 | **0** | 3.62e-01 | <0.001 | W |
| Mishra07 ‡ | 4.76e+25 | **1.35e+22** | 1.55e+29 | **7.12e+25** | 4.36e+29 | **8.13e+26** | 7.33e+29 | **1.74e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 1.83e-08 | 1.79e-08 | 9.68e-08 | 6.85e-08 | 2.18e-07 | 1.47e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 2.96e+02 | 0 | 5.72e+02 | 0 | 0.114 | T |
| OddSquare ‡ | -1.51e-01 | **-7.41e-01** | -2.14e-05 | **-3.91e-01** | -1.65e-02 | **-4.39e-01** | 3.43e-02 | **1.77e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.74e-12 | **1.87e-32** | 1.35e-08 | **1.95e-06** | 9.96e-06 | **8.03e-06** | 2.14e-05 | <0.001 | W |
| Qing | **0** | 1.56e-02 | **0** | 1.53e+01 | **0** | 3.58e+01 | **0** | 4.85e+01 | <0.001 | W |
| Quintic | **0** | 3.20e-02 | **0** | 7.92e-02 | **0** | 1.04e-01 | **0** | 6.43e-02 | <0.001 | W |
| Rana ‡ | **-9.01e+03** | -6.65e+03 | **-8.88e+03** | -4.86e+03 | **-8.88e+03** | -4.98e+03 | **5.67e+01** | 9.17e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 5.00e-01 | **2.00e-01** | 5.10e-01 | **1.53e-01** | 2.59e-01 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 9.79e-03 | **0** | 6.68e-02 | **0** | 1.18e-01 | **0** | 1.42e-01 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 1.92e-08 | **0** | 6.06e-06 | **0** | 2.43e-05 | **0** | 0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.40e+00 | **3.33e-01** | 1.44e+00 | **4.80e-01** | 2.02e-01 | <0.001 | W |

**Table A128. Unshifted mathematical functions, D = 20, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 3.02e+00 | **0** | 3.07e+00 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.11e-04 | **0** | 4.79e-04 | **0** | 4.88e-04 | <0.001 | W |
| Alpine02 ‡ | -9.68e+07 | **-4.37e+08** | -2.72e+07 | **-1.10e+08** | -3.15e+07 | **-1.23e+08** | 2.41e+07 | **9.57e+07** | <0.001 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 0 | **0** | 1.21e-02 | **0** | 5.27e-02 | **0** | 1.58e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 8.28e-08 | **0** | 1.46e-07 | **0** | 1.85e-07 | **0** | 0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.11e-01 | 2.77e-01 | 3.44e-01 | 3.62e-01 | 3.39e-01 | 3.71e-01 | 9.72e-03 | 5.51e-02 | 0.069 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.82e+00 | **4.86e-01** | 7.51e-01 | **2.19e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **0** | 5.37e-05 | <0.001 | W |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -4.78e-01 | **-9.36e-01** | -4.60e-01 | **-9.16e-01** | 1.40e-01 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.44e+04** | -1.22e+04 | **-1.20e+04** | -9.75e+03 | **-1.16e+04** | -9.62e+03 | **1.83e+03** | 1.62e+03 | 0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 3.32e-02 | **0** | 4.14e-02 | **5.52e-03** | 3.42e-02 | **1.18e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 8.28e-08 | **0** | 1.46e-07 | **0** | 1.85e-07 | **0** | 0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.23e+01 | -1.22e+01 | -1.18e+01 | -1.06e+01 | 1.64e+00 | 2.38e+00 | 0.323 | T |
| Levy03 | **0** | 3.10e-07 | **0** | 5.43e-07 | **1.23e-01** | 4.23e-03 | **4.05e-01** | 1.61e-02 | 0.026 | W |
| Mishra01 | **0** | 1.08e-03 | **0** | 1.30e-02 | **0** | 2.28e-01 | **0** | 1.18e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.39e-03 | **4.53e-08** | 1.56e-02 | **4.53e-08** | 8.44e-02 | **0** | 3.57e-01 | <0.001 | W |
| Mishra07 ‡ | 6.69e+25 | **1.14e+24** | 3.24e+28 | **1.95e+26** | 2.40e+29 | **8.97e+26** | 7.15e+29 | **1.78e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 0 | 1.46e-08 | 7.58e-08 | 7.89e-08 | 1.41e-07 | 2.18e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.15e+02 | 0 | 4.13e+02 | 0 | 1.000 | T |
| OddSquare ‡ | -5.82e-02 | **-7.39e-01** | -2.24e-08 | **-3.91e-01** | -1.94e-03 | **-4.05e-01** | 1.06e-02 | **1.29e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 4.65e-12 | **1.87e-32** | 3.17e-09 | **8.00e-06** | 2.70e-05 | **4.38e-05** | 1.30e-04 | <0.001 | W |
| Qing | **0** | 1.17e-01 | **0** | 2.59e+01 | **0** | 4.14e+01 | **0** | 3.90e+01 | <0.001 | W |
| Quintic | **0** | 2.53e-02 | **0** | 6.01e-02 | **0** | 5.14e-01 | **0** | 1.37e+00 | <0.001 | W |
| Rana ‡ | **-8.89e+03** | -6.04e+03 | **-8.83e+03** | -4.52e+03 | **-8.82e+03** | -4.61e+03 | **5.01e+01** | 7.38e+02 | <0.001 | W |
| Salomon ° | 2.00e-01 | **9.99e-02** | 8.00e-01 | **9.99e-02** | 7.83e-01 | **1.43e-01** | 3.53e-01 | **5.04e-02** | <0.001 | L |
| YaoLiu04 ° | 1.53e-03 | **0** | 3.25e-02 | **0** | 1.29e-01 | **0** | 2.85e-01 | **0** | <0.001 | L |
| Zacharov ° | 0 | **0** | 2.21e-06 | **0** | 9.66e-03 | **0** | 4.74e-02 | **0** | 0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.36e+00 | **0** | 1.40e+00 | **0** | 1.83e-01 | <0.001 | W |

**Table A129. Unshifted mathematical functions, D = 20, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 0 | **0** | 5.11e+00 | **0** | 5.86e+00 | **0** | 3.72e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.40e-04 | **0** | 5.32e-04 | **0** | 6.32e-04 | <0.001 | W |
| Alpine02 ‡ | -9.90e+07 | **-4.37e+08** | -2.42e+07 | **-5.15e+07** | -2.60e+07 | **-7.70e+07** | 2.38e+07 | **8.71e+07** | 0.002 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 8.02e-03 | **0** | 1.54e-02 | **0** | 1.14e-01 | **0** | 2.47e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.55e-07 | **0** | 3.03e-07 | **0** | 3.29e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.94e-01 | 2.99e-01 | 3.44e-01 | 3.65e-01 | 3.43e-01 | 3.61e-01 | 1.42e-02 | 3.51e-02 | 0.236 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 2.51e+00 | **6.27e-01** | 2.20e+00 | **5.33e-01** | 9.15e-01 | **1.91e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **5.78e-01** | 6.67e-01 | **2.30e-01** | 6.68e-06 | <0.001 | W |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -2.30e-01 | **-9.36e-01** | -2.47e-01 | **-9.16e-01** | 1.27e-01 | **5.20e-02** | <0.001 | L |
| EggHolder ‡ | **-1.35e+04** | -1.17e+04 | **-1.12e+04** | -9.89e+03 | **-1.13e+04** | -9.75e+03 | **9.40e+02** | 1.10e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 2.71e-02 | **0** | 5.70e-02 | **6.05e-03** | 6.66e-02 | **1.56e-02** | 0.001 | L |
| Infinity ° | 0 | **0** | 1.55e-07 | **0** | 3.03e-07 | **0** | 3.29e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 5.26e+07 | 0 | 2.88e+08 | 0 | 1.000 | T |
| LennardJones ‡ | -1.23e+01 | -1.27e+01 | -1.23e+01 | -1.23e+01 | -1.14e+01 | -1.12e+01 | 2.06e+00 | 2.09e+00 | 1.000 | T |
| Levy03 | **0** | 9.14e-08 | **0** | 4.51e-07 | **9.05e-02** | 6.00e-03 | **2.76e-01** | 1.84e-02 | 0.026 | W |
| Mishra01 | **0** | 0 | **0** | 1.01e-02 | **0** | 2.46e+00 | **0** | 1.10e+01 | <0.001 | W |
| Mishra02 | **4.53e-08** | 6.33e-03 | **4.53e-08** | 1.27e-02 | **4.53e-08** | 3.13e-01 | **0** | 1.30e+00 | <0.001 | W |
| Mishra07 ‡ | 1.20e+26 | **1.78e+23** | 1.17e+29 | **6.87e+25** | 4.67e+29 | **3.65e+26** | 7.54e+29 | **6.65e+26** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 2.20e-08 | 0 | 8.13e-08 | 3.17e-08 | 1.54e-07 | 6.81e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 8.82e+01 | 0 | 3.72e+02 | 0 | 1.000 | T |
| OddSquare ‡ | -1.76e-03 | **-5.38e-01** | -3.38e-15 | **-2.85e-01** | -5.87e-05 | **-2.78e-01** | 3.20e-04 | **1.32e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.12e-12 | **1.87e-32** | 1.83e-09 | **2.68e-03** | 1.22e-05 | **1.47e-02** | 3.30e-05 | <0.001 | W |
| Qing | **0** | 9.14e-02 | **0** | 3.31e+01 | **0** | 4.87e+01 | **0** | 5.96e+01 | <0.001 | W |
| Quintic | **0** | 1.76e-02 | **0** | 3.50e-02 | **0** | 1.45e+00 | **0** | 3.13e+00 | <0.001 | W |
| Rana ‡ | **-8.89e+03** | -6.17e+03 | **-8.82e+03** | -4.48e+03 | **-8.71e+03** | -4.55e+03 | **3.19e+02** | 7.68e+02 | <0.001 | W |
| Salomon ° | 6.00e-01 | **9.99e-02** | 1.55e+00 | **9.99e-02** | 1.85e+00 | **1.23e-01** | 9.62e-01 | **4.30e-02** | <0.001 | L |
| YaoLiu04 ° | 3.86e-03 | **0** | 9.04e-02 | **0** | 1.22e-01 | **0** | 1.18e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.82e-08 | **0** | 4.64e-05 | **0** | 9.90e-01 | **0** | 4.85e+00 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.02e+00 | **0** | 1.32e+00 | **3.33e-02** | 1.34e+00 | **1.83e-01** | 2.23e-01 | <0.001 | W |

**Table A130. Unshifted mathematical functions, D = 20, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 8.68e+00 | **0** | 1.39e+01 | **0** | 1.39e+01 | **0** | 3.35e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 1.20e-04 | **1.48e-01** | 4.76e-04 | **8.11e-01** | 6.08e-04 | 0.017 | W |
| Alpine02 ‡ | -2.08e+08 | **-1.56e+08** | -5.89e+06 | **-4.41e+07** | -1.64e+07 | **-4.87e+07** | 3.74e+07 | **4.36e+07** | 0.002 | L |
| Brown ° | 0 | 0 | 0 | 0 | 1.33e-01 | 0 | 5.07e-01 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 1.67e+03 | 0 | 3.79e+03 | 0 | 0.517 | T |
| CosineMixture | **0** | 5.33e-03 | **0** | 8.15e-02 | **0** | 4.48e-01 | **0** | 5.07e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 4.86e-07 | **0** | 4.58e-07 | **0** | 3.75e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.60e-01 | 2.46e-01 | 3.44e-01 | 3.25e-01 | 3.44e-01 | 3.28e-01 | 2.79e-02 | 4.08e-02 | 0.733 | T |
| DeflectedCorrugatedSpring | 1.41e+00 | **1.57e-01** | 3.92e+00 | **6.27e-01** | 3.70e+00 | **4.53e-01** | 1.47e+00 | **2.29e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **3.26e+00** | 6.67e-01 | **1.47e+01** | 2.87e-05 | <0.001 | W |
| DropWave ° | -2.89e-01 | **-9.36e-01** | -1.08e-01 | **-9.36e-01** | -1.27e-01 | **-9.31e-01** | 6.98e-02 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-1.29e+04** | -1.21e+04 | **-1.06e+04** | -9.34e+03 | **-1.06e+04** | -9.27e+03 | **1.26e+03** | 1.34e+03 | 0.031 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 1.02e-01 | **0** | 2.02e-01 | **6.34e-03** | 2.64e-01 | **1.01e-02** | <0.001 | L |
| Infinity ° | 0 | **0** | 4.86e-07 | **0** | 4.58e-07 | **0** | 3.75e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 0 | **0** | 1.28e+08 | **0** | 5.80e+08 | **0** | 0.043 | L |
| LennardJones ‡ | -1.27e+01 | -1.27e+01 | -1.23e+01 | -1.22e+01 | -1.03e+01 | -1.10e+01 | 2.65e+00 | 2.07e+00 | 1.000 | T |
| Levy03 | 0 | 6.30e-08 | 0 | 6.23e-02 | 5.11e-01 | 5.89e-02 | 1.37e+00 | 4.94e-02 | 1.000 | T |
| Mishra01 | **0** | 0 | **0** | 9.23e-03 | **0** | 1.32e+00 | **0** | 2.68e+00 | <0.001 | W |
| Mishra02 | **4.53e-08** | 4.53e-08 | **4.53e-08** | 1.23e-02 | **2.98e-01** | 6.33e-01 | **1.31e+00** | 1.78e+00 | 0.006 | W |
| Mishra07 ‡ | 0 | **4.42e+23** | 1.96e+28 | **2.06e+26** | 1.48e+29 | **5.83e+26** | 3.56e+29 | **1.06e+27** | <0.001 | L |
| Mishra11 ° | 0 | 0 | 0 | 0 | 3.20e-08 | 4.49e-08 | 8.14e-08 | 1.00e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| OddSquare ‡ | -2.34e-24 | **-2.85e-01** | -2.91e-69 | **-4.54e-03** | -7.82e-26 | **-9.03e-02** | 4.28e-25 | **1.14e-01** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.88e-12 | **1.87e-32** | 3.24e-09 | **1.38e-05** | 2.40e-06 | **7.48e-05** | 7.60e-06 | 0.002 | W |
| Qing | **0** | 3.80e+01 | **0** | 1.56e+02 | **0** | 2.18e+02 | **0** | 2.01e+02 | <0.001 | W |
| Quintic | **0** | 1.89e-02 | **0** | 4.88e+00 | **7.09e-07** | 5.92e+00 | **2.97e-06** | 4.23e+00 | <0.001 | W |
| Rana ‡ | **-8.87e+03** | -6.16e+03 | **-8.72e+03** | -4.54e+03 | **-8.55e+03** | -4.65e+03 | **3.59e+02** | 8.42e+02 | <0.001 | W |
| Salomon ° | 2.90e+00 | **9.99e-02** | 5.45e+00 | **9.99e-02** | 5.99e+00 | **1.30e-01** | 1.76e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.85e-01 | **0** | 6.25e-01 | **0** | 7.52e-01 | **0** | 5.18e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.17e-08 | **0** | 1.34e-04 | **0** | 1.11e+01 | **0** | 2.63e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.03e+00 | **0** | 1.37e+00 | **6.67e-02** | 1.36e+00 | **2.54e-01** | 1.77e-01 | <0.001 | W |

**Table A131. Unshifted mathematical functions, D = 30, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.11e-06 | 7.10e-07 | 7.68e-06 | 7.84e-06 | 8.40e-06 | 8.25e-06 | 6.80e-06 | 4.79e-06 | 1.000 | T |
| Ackley01 ° | 5.03e+00 | **4.46e+00** | 6.73e+00 | **5.65e+00** | 6.65e+00 | **5.81e+00** | 7.27e-01 | **7.28e-01** | 0.003 | L |
| Alpine01 ° | **2.18e+00** | 3.47e+00 | **4.23e+00** | 7.24e+00 | **5.08e+00** | 7.46e+00 | **2.58e+00** | 1.50e+00 | 0.010 | W |
| Alpine02 ‡ | **-7.50e+11** | -1.37e+11 | **-1.42e+11** | -2.71e+09 | **-2.14e+11** | -1.80e+10 | **1.98e+11** | 3.36e+10 | <0.001 | W |
| Brown ° | 4.63e-01 | **4.39e-01** | 1.14e+00 | **8.09e-01** | 1.28e+00 | **8.76e-01** | 5.26e-01 | **3.14e-01** | 0.020 | L |
| ChungReynolds ° | 3.47e+04 | 1.92e+04 | 1.34e+05 | 9.16e+04 | 1.58e+05 | 1.16e+05 | 1.01e+05 | 8.50e+04 | 0.791 | T |
| Cigar ° | 1.12e+08 | 9.55e+07 | 3.21e+08 | 2.63e+08 | 3.27e+08 | 2.85e+08 | 1.34e+08 | 1.11e+08 | 1.000 | T |
| CosineMixture | **1.84e-01** | 8.45e-01 | **7.22e-01** | 3.01e+00 | **7.06e-01** | 3.07e+00 | **3.01e-01** | 1.32e+00 | <0.001 | W |
| Csendes ° | 1.43e-06 | **5.90e-08** | 2.58e-05 | **5.16e-06** | 3.53e-05 | **8.64e-06** | 2.83e-05 | **9.02e-06** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 4.01e-01 | **4.60e-01** | 5.40e-01 | **4.62e-01** | 5.60e-01 | **6.02e-02** | 8.75e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.24e+00 | **5.34e-01** | 4.24e-01 | **1.72e-01** | <0.001 | L |
| DixonPrice | 7.48e+01 | **3.11e+01** | 2.37e+02 | **1.23e+02** | 3.05e+02 | **1.37e+02** | 2.48e+02 | **8.56e+01** | 0.002 | L |
| DropWave ° | -6.19e-01 | -6.19e-01 | -4.78e-01 | -6.19e-01 | -5.09e-01 | -5.60e-01 | 7.92e-02 | 6.99e-02 | 0.056 | T |
| EggHolder ‡ | -1.12e+04 | -9.56e+03 | -7.43e+03 | -6.98e+03 | -7.46e+03 | -7.04e+03 | 1.04e+03 | 9.85e+02 | 0.936 | T |
| Exponential ° | 1.03e-02 | 6.91e-03 | 1.81e-02 | 1.50e-02 | 1.96e-02 | 1.60e-02 | 6.84e-03 | 5.59e-03 | 0.204 | T |
| Griewank ° | 1.04e+00 | 1.03e+00 | 1.10e+00 | 1.08e+00 | 1.10e+00 | 1.08e+00 | 2.77e-02 | 2.85e-02 | 0.486 | T |
| Infinity ° | 1.43e-06 | **5.90e-08** | 2.58e-05 | **5.16e-06** | 3.53e-05 | **8.64e-06** | 2.83e-05 | **9.02e-06** | <0.001 | L |
| Katsuura ° | **5.09e+05** | 2.44e+50 | **6.66e+19** | 1.64e+62 | **3.13e+32** | 2.03e+73 | **1.71e+33** | 1.11e+74 | <0.001 | W |
| LennardJones ‡ | -1.95e+01 | -1.84e+01 | -1.28e+01 | -1.31e+01 | -1.29e+01 | -1.35e+01 | 2.90e+00 | 2.59e+00 | 1.000 | T |
| Levy03 | 4.01e-01 | 1.94e-01 | 1.58e+00 | 9.69e-01 | 1.97e+00 | 1.18e+00 | 1.46e+00 | 9.22e-01 | 0.204 | T |
| Mishra01 | **1.05e-01** | 6.33e-01 | **2.28e-01** | 1.14e+00 | **2.73e-01** | 1.86e+00 | **1.21e-01** | 1.73e+00 | <0.001 | W |
| Mishra02 | **1.72e-01** | 5.77e-01 | **3.00e-01** | 1.55e+00 | **3.23e-01** | 2.20e+00 | **1.22e-01** | 2.03e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 7.01e+64 | **7.01e+64** | 7.03e+64 | **7.01e+64** | 7.03e+64 | **1.05e+62** | 5.96e+61 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.31e-08 | 1.52e-07 | 2.22e-07 | 1.05e-06 | 4.69e-07 | 3.32e-06 | 0.612 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.84e+03 | 2.84e+03 | 2.96e+03 | 2.96e+03 | 2.95e+03 | 2.96e+03 | 3.29e+01 | 3.27e+01 | 1.000 | T |
| Parsopoulos ‡ | 2.32e-15 | 5.47e-10 | 7.29e-07 | 2.33e-06 | 3.94e-05 | 3.01e-05 | 7.58e-05 | 5.16e-05 | 1.000 | T |
| Qing | 3.38e+06 | **1.72e+06** | 2.61e+07 | **1.27e+07** | 2.96e+07 | **1.50e+07** | 2.15e+07 | **1.23e+07** | 0.014 | L |
| Quintic | **3.98e+01** | 6.07e+01 | **7.25e+01** | 8.60e+01 | **6.94e+01** | 8.77e+01 | **1.55e+01** | 1.58e+01 | <0.001 | W |
| Rana ‡ | **-9.64e+03** | -5.32e+03 | **-6.67e+03** | -4.22e+03 | **-6.73e+03** | -4.21e+03 | **8.62e+02** | 3.21e+02 | <0.001 | W |
| Salomon ° | 2.00e+00 | **1.47e+00** | 2.90e+00 | **2.35e+00** | 2.88e+00 | **2.40e+00** | 5.02e-01 | **4.80e-01** | <0.001 | L |
| YaoLiu04 ° | 1.27e+00 | **9.11e-01** | 1.87e+00 | **1.18e+00** | 1.85e+00 | **1.20e+00** | 4.32e-01 | **1.89e-01** | <0.001 | L |
| Zacharov ° | 1.64e+01 | **9.07e+00** | 3.59e+01 | **1.72e+01** | 3.50e+01 | **1.83e+01** | 1.04e+01 | **5.51e+00** | <0.001 | L |
| ZeroSum ° | 1.09e+00 | 1.09e+00 | 1.67e+00 | 1.92e+00 | 1.68e+00 | 1.90e+00 | 4.07e-01 | 4.86e-01 | 0.612 | T |

**Table A132. Unshifted mathematical functions, D = 30, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 3.22e-08 | **0** | 5.53e-08 | **0** | 6.28e-08 | <0.001 | W |
| Ackley01 ° | 1.37e+00 | **2.39e-01** | 2.26e+00 | **8.93e-01** | 2.36e+00 | **1.16e+00** | 5.83e-01 | **7.04e-01** | <0.001 | L |
| Alpine01 ° | **3.02e-02** | 3.96e-02 | **1.82e-01** | 7.94e-01 | **2.49e-01** | 7.72e-01 | **1.84e-01** | 4.25e-01 | <0.001 | W |
| Alpine02 ‡ | -4.74e+12 | -1.80e+12 | -4.91e+11 | -3.75e+11 | -6.95e+11 | -4.96e+11 | 8.78e+11 | 4.73e+11 | 1.000 | T |
| Brown ° | 7.26e-03 | **2.47e-03** | 2.20e-02 | **5.51e-03** | 2.85e-02 | **6.54e-03** | 1.92e-02 | **2.79e-03** | <0.001 | L |
| ChungReynolds ° | 4.85e-01 | 3.53e-01 | 1.44e+01 | 7.71e+00 | 2.00e+01 | 8.44e+00 | 2.21e+01 | 6.40e+00 | 0.157 | T |
| Cigar ° | 1.01e+06 | 6.87e+05 | 2.57e+06 | 1.73e+06 | 2.74e+06 | 1.88e+06 | 1.37e+06 | 1.01e+06 | 0.197 | T |
| CosineMixture | **0** | 2.35e-01 | **0** | 4.06e-01 | **2.14e-03** | 5.40e-01 | **8.69e-03** | 3.80e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.41e-08 | **0** | 9.42e-08 | **0** | 3.13e-07 | **0** | 0.007 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.07e-01** | 3.45e-01 | **3.32e-01** | 4.07e-01 | **3.32e-01** | 4.46e-01 | **7.91e-03** | 9.28e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.39e+00 | **6.21e-01** | 4.79e-01 | **1.91e-01** | <0.001 | L |
| DixonPrice | 1.91e+00 | **1.03e+00** | 7.90e+00 | **2.25e+00** | 8.49e+00 | **2.56e+00** | 4.39e+00 | **1.39e+00** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-7.86e-01** | -4.78e-01 | **-7.86e-01** | -5.31e-01 | **-7.70e-01** | 1.10e-01 | **4.88e-02** | <0.001 | L |
| EggHolder ‡ | -1.69e+04 | -1.40e+04 | -9.23e+03 | -7.31e+03 | -1.07e+04 | -8.44e+03 | 3.26e+03 | 2.82e+03 | 0.107 | T |
| Exponential ° | 6.73e-05 | 2.97e-05 | 1.64e-04 | 1.39e-04 | 1.93e-04 | 1.33e-04 | 1.06e-04 | 5.86e-05 | 0.547 | T |
| Griewank ° | 8.39e-02 | 3.66e-02 | 1.51e-01 | 1.41e-01 | 1.67e-01 | 1.44e-01 | 7.21e-02 | 4.91e-02 | 1.000 | T |
| Infinity ° | 0 | **0** | 1.41e-08 | **0** | 9.42e-08 | **0** | 3.13e-07 | **0** | 0.007 | L |
| Katsuura ° | **0** | 2.96e+11 | **0** | 2.89e+22 | **0** | 6.08e+41 | **0** | 2.32e+42 | <0.001 | W |
| LennardJones ‡ | -2.11e+01 | -2.18e+01 | -1.63e+01 | -1.76e+01 | -1.59e+01 | -1.70e+01 | 3.12e+00 | 3.23e+00 | 1.000 | T |
| Levy03 | 1.71e-03 | 1.87e-04 | 1.18e-02 | 4.80e-02 | 4.06e-01 | 6.72e-02 | 1.08e+00 | 8.05e-02 | 1.000 | T |
| Mishra01 | **0** | 2.38e-01 | **0** | 3.78e-01 | **5.74e-06** | 3.80e-01 | **1.28e-05** | 7.61e-02 | <0.001 | W |
| Mishra02 | **2.46e-08** | 3.10e-01 | **1.39e-07** | 4.54e-01 | **6.51e-06** | 7.78e-01 | **1.21e-05** | 6.87e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **7.05e+60** | 8.40e+61 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.07e-08 | 2.11e-08 | 1.47e-07 | 2.37e-07 | 3.03e-07 | 5.86e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.72e+03 | 2.81e+03 | 2.94e+03 | 2.90e+03 | 2.90e+03 | 2.89e+03 | 8.28e+01 | 6.32e+01 | 1.000 | T |
| Parsopoulos ‡ | 5.91e-26 | 1.28e-11 | 5.11e-15 | 3.81e-07 | 1.09e-05 | 2.03e-05 | 2.35e-05 | 4.22e-05 | 0.547 | T |
| Qing | 3.33e+03 | **3.46e+02** | 2.15e+04 | **1.12e+03** | 3.46e+04 | **1.75e+03** | 3.39e+04 | **2.27e+03** | <0.001 | L |
| Quintic | **4.73e+00** | 1.73e+01 | **9.96e+00** | 3.21e+01 | **1.14e+01** | 3.42e+01 | **5.20e+00** | 1.10e+01 | <0.001 | W |
| Rana ‡ | **-1.38e+04** | -7.07e+03 | **-1.36e+04** | -4.44e+03 | **-1.33e+04** | -4.51e+03 | **6.48e+02** | 6.94e+02 | <0.001 | W |
| Salomon ° | 5.01e-01 | **3.00e-01** | 8.52e-01 | **5.00e-01** | 8.77e-01 | **5.20e-01** | 1.97e-01 | **1.10e-01** | <0.001 | L |
| YaoLiu04 ° | 8.20e-01 | **1.31e-01** | 1.43e+00 | **3.11e-01** | 1.39e+00 | **3.29e-01** | 3.10e-01 | **8.97e-02** | <0.001 | L |
| Zacharov ° | 5.33e+00 | **5.66e-01** | 1.40e+01 | **1.47e+00** | 1.60e+01 | **1.58e+00** | 6.66e+00 | **7.68e-01** | <0.001 | L |
| ZeroSum ° | 1.09e+00 | 1.09e+00 | 1.68e+00 | 1.55e+00 | 1.72e+00 | 1.60e+00 | 4.08e-01 | 4.00e-01 | 1.000 | T |

**Table A133. Unshifted mathematical functions, D = 30, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.36e-08 | 1.000 | T |
| Ackley01 ° | 1.71e-02 | **3.98e-03** | 1.91e+00 | **9.37e-03** | 1.87e+00 | **1.00e-02** | 5.59e-01 | **3.77e-03** | <0.001 | L |
| Alpine01 ° | 2.81e-03 | 6.89e-03 | 1.07e-02 | 1.11e-02 | 1.46e-02 | 5.13e-02 | 1.38e-02 | 1.29e-01 | 1.000 | T |
| Alpine02 ‡ | -2.31e+12 | -2.83e+12 | -2.36e+11 | -3.69e+11 | -3.89e+11 | -6.66e+11 | 5.06e+11 | 7.91e+11 | 1.000 | T |
| Brown ° | 6.62e-06 | **6.29e-07** | 5.99e-05 | **3.14e-06** | 8.82e-05 | **3.64e-06** | 1.17e-04 | **1.96e-06** | <0.001 | L |
| ChungReynolds ° | 1.42e-06 | **2.25e-07** | 5.08e-05 | **3.05e-06** | 1.61e-04 | **4.81e-06** | 3.08e-04 | **5.11e-06** | <0.001 | L |
| Cigar ° | 1.10e+03 | **2.43e+02** | 7.54e+03 | **1.16e+03** | 1.17e+04 | **1.21e+03** | 1.33e+04 | **5.28e+02** | <0.001 | L |
| CosineMixture | **0** | 1.53e-01 | **0** | 2.56e-01 | **0** | 2.99e-01 | **0** | 1.37e-01 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.17e-01** | 3.41e-01 | **3.28e-01** | 3.74e-01 | **3.29e-01** | 4.01e-01 | **7.55e-03** | 7.81e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **1.57e-01** | 1.41e+00 | **6.27e-01** | 1.61e+00 | **5.95e-01** | 5.38e-01 | **1.19e-01** | <0.001 | L |
| DixonPrice | 6.81e-01 | **6.67e-01** | 3.09e+00 | **6.72e-01** | 3.23e+00 | **6.76e-01** | 2.00e+00 | **1.18e-02** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-7.86e-01** | -4.78e-01 | **-7.86e-01** | -5.29e-01 | **-7.86e-01** | 9.69e-02 | **2.16e-10** | <0.001 | L |
| EggHolder ‡ | **-1.90e+04** | -1.51e+04 | **-1.41e+04** | -8.72e+03 | **-1.33e+04** | -9.89e+03 | **4.12e+03** | 3.33e+03 | 0.036 | W |
| Exponential ° | 5.46e-08 | **2.37e-08** | 3.05e-07 | **8.72e-08** | 5.94e-07 | **9.47e-08** | 6.93e-07 | **5.62e-08** | <0.001 | L |
| Griewank ° | 8.47e-05 | 2.91e-05 | 4.50e-03 | 1.30e-02 | 9.11e-03 | 1.37e-02 | 1.16e-02 | 1.73e-02 | 1.000 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Katsuura ° | **0** | 4.88e-05 | **0** | 8.26e-03 | **0** | 2.01e-01 | **0** | 7.06e-01 | <0.001 | W |
| LennardJones ‡ | -2.37e+01 | -2.58e+01 | -1.97e+01 | -1.94e+01 | -1.86e+01 | -1.90e+01 | 3.49e+00 | 3.66e+00 | 1.000 | T |
| Levy03 | 2.41e-06 | 6.82e-05 | 4.79e-05 | 1.20e-04 | 1.57e-01 | 1.03e-02 | 5.64e-01 | 2.92e-02 | 1.000 | T |
| Mishra01 | **0** | 1.61e-01 | **0** | 2.17e-01 | **0** | 2.27e-01 | **0** | 3.65e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.96e-01 | **6.92e-08** | 2.86e-01 | **6.92e-08** | 4.31e-01 | **0** | 4.83e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **1.25e+60** | 6.83e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 8.03e-08 | 1.78e-08 | 2.06e-07 | 4.81e-08 | 2.85e-07 | 7.60e-08 | 0.241 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.62e+03 | 2.70e+03 | 2.83e+03 | 2.81e+03 | 2.81e+03 | 2.83e+03 | 1.02e+02 | 8.16e+01 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 3.08e-12 | 9.55e-27 | 1.68e-07 | 1.72e-05 | 2.29e-05 | 4.14e-05 | 4.96e-05 | 1.000 | T |
| Qing | **9.87e+00** | 1.03e+01 | **3.58e+01** | 2.03e+02 | **5.08e+01** | 3.27e+02 | **5.48e+01** | 3.40e+02 | <0.001 | W |
| Quintic | **1.95e-01** | 1.13e+00 | **1.76e+00** | 1.24e+01 | **3.08e+00** | 1.28e+01 | **4.10e+00** | 7.24e+00 | <0.001 | W |
| Rana ‡ | **-1.38e+04** | -7.93e+03 | **-1.36e+04** | -4.64e+03 | **-1.36e+04** | -4.96e+03 | **5.48e+01** | 9.73e+02 | <0.001 | W |
| Salomon ° | 3.00e-01 | **2.00e-01** | 5.00e-01 | **3.00e-01** | 5.47e-01 | **2.93e-01** | 1.38e-01 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 4.83e-01 | **3.24e-02** | 1.27e+00 | **5.58e-02** | 1.26e+00 | **6.01e-02** | 3.32e-01 | **2.13e-02** | <0.001 | L |
| Zacharov ° | 3.22e+00 | **1.79e-02** | 9.07e+00 | **1.02e-01** | 9.59e+00 | **1.05e-01** | 4.02e+00 | **5.02e-02** | <0.001 | L |
| ZeroSum ° | 1.11e+00 | **1.11e+00** | 1.97e+00 | **1.66e+00** | 2.03e+00 | **1.66e+00** | 4.98e-01 | **3.08e-01** | 0.028 | L |

**Table A134. Unshifted mathematical functions, D = 30, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 2.64e-04 | **5.61e-06** | 2.01e+00 | **1.49e-05** | 1.91e+00 | **1.59e-05** | 1.27e+00 | **6.60e-06** | <0.001 | L |
| Alpine01 ° | **2.94e-05** | 2.48e-03 | **3.83e-04** | 4.85e-03 | **1.81e-03** | 5.03e-03 | **2.94e-03** | 1.53e-03 | <0.001 | W |
| Alpine02 ‡ | -1.08e+12 | **-7.87e+12** | -1.62e+11 | **-6.34e+11** | -2.79e+11 | **-1.16e+12** | 2.70e+11 | **1.63e+12** | 0.002 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 1.11e-08 | 0 | 0.583 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 1.55e-01 | **6.03e-04** | 1.76e+00 | **2.36e-03** | 3.70e+02 | **3.36e-03** | 9.25e+02 | **2.95e-03** | <0.001 | L |
| CosineMixture | **0** | 1.20e-01 | **0** | 2.39e-01 | **0** | 2.64e-01 | **0** | 1.92e-01 | <0.001 | W |
| Csendes ° | 0 | 0 | 0 | 0 | 1.48e-08 | 0 | 3.62e-08 | 0 | 0.560 | T |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.17e-01** | 3.03e-01 | **3.38e-01** | 3.65e-01 | **3.35e-01** | 3.90e-01 | **8.73e-03** | 7.57e-02 | 0.001 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 1.41e+00 | **6.27e-01** | 1.61e+00 | **6.79e-01** | 5.38e-01 | **1.99e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 1.15e+00 | **6.67e-01** | 1.90e+00 | **6.75e-01** | 1.46e+00 | **4.37e-02** | <0.001 | L |
| DropWave ° | -7.86e-01 | **-9.36e-01** | -6.19e-01 | **-7.86e-01** | -5.56e-01 | **-7.93e-01** | 1.19e-01 | **2.97e-02** | <0.001 | L |
| EggHolder ‡ | **-2.01e+04** | -1.69e+04 | **-1.74e+04** | -1.21e+04 | **-1.60e+04** | -1.09e+04 | **4.06e+03** | 3.38e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | 0 | 8.63e-03 | 0 | 1.34e-02 | 5.12e-03 | 1.97e-02 | 8.37e-03 | 0.186 | T |
| Infinity ° | 0 | 0 | 0 | 0 | 1.48e-08 | 0 | 3.62e-08 | 0 | 0.560 | T |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 1.91e-07 | 0 | 1.03e-06 | 0.762 | T |
| LennardJones ‡ | -2.74e+01 | -2.58e+01 | -2.09e+01 | -2.12e+01 | -2.12e+01 | -1.98e+01 | 3.43e+00 | 5.01e+00 | 1.000 | T |
| Levy03 | 0 | 2.05e-05 | 1.33e-08 | 3.39e-05 | 1.51e-01 | 4.19e-03 | 3.43e-01 | 1.58e-02 | 0.583 | T |
| Mishra01 | **0** | 9.97e-02 | **0** | 1.49e-01 | **0** | 3.43e-01 | **0** | 1.06e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.17e-01 | **6.92e-08** | 1.65e-01 | **6.92e-08** | 2.66e-01 | **0** | 3.30e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 5.09e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.42e-08 | 2.23e-08 | 1.53e-07 | 1.00e-07 | 2.28e-07 | 2.90e-07 | 0.583 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.41e+03 | **1.91e+03** | 2.73e+03 | **2.50e+03** | 2.72e+03 | **2.53e+03** | 1.61e+02 | **2.43e+02** | 0.010 | L |
| Parsopoulos ‡ | 3.75e-33 | 2.65e-11 | 1.87e-32 | 7.10e-08 | 1.88e-05 | 2.34e-05 | 6.25e-05 | 6.47e-05 | 0.583 | T |
| Qing | **1.63e-04** | 2.01e+01 | **3.22e-03** | 1.77e+02 | **5.05e-03** | 2.49e+02 | **5.97e-03** | 2.77e+02 | <0.001 | W |
| Quintic | **1.85e-03** | 3.40e-01 | **2.06e-02** | 4.13e+00 | **3.84e-01** | 5.68e+00 | **1.75e+00** | 6.37e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -7.62e+03 | **-1.36e+04** | -4.75e+03 | **-1.36e+04** | -4.95e+03 | **5.41e+01** | 8.92e+02 | <0.001 | W |
| Salomon ° | 3.00e-01 | **2.00e-01** | 5.50e-01 | **2.00e-01** | 6.10e-01 | **2.30e-01** | 2.19e-01 | **4.65e-02** | <0.001 | L |
| YaoLiu04 ° | 6.40e-01 | **1.20e-03** | 9.83e-01 | **3.59e-03** | 1.17e+00 | **3.64e-03** | 4.01e-01 | **1.64e-03** | <0.001 | L |
| Zacharov ° | 4.74e-01 | **2.27e-04** | 3.07e+00 | **1.90e-03** | 3.93e+00 | **2.76e-03** | 3.07e+00 | **1.86e-03** | <0.001 | L |
| ZeroSum ° | 1.19e+00 | **1.07e+00** | 2.10e+00 | **1.53e+00** | 2.23e+00 | **1.53e+00** | 7.42e-01 | **2.50e-01** | 0.001 | L |

**Table A135. Unshifted mathematical functions, D = 30, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.50e+00 | **0** | 2.89e+00 | **0** | 3.13e+00 | **0** | 1.49e+00 | **0** | <0.001 | L |
| Alpine01 ° | **4.63e-08** | 6.61e-04 | **7.61e-07** | 2.79e-03 | **4.73e-05** | 2.76e-03 | **1.91e-04** | 1.05e-03 | <0.001 | W |
| Alpine02 ‡ | -6.48e+11 | -1.39e+12 | -1.41e+11 | -1.11e+11 | -1.92e+11 | -3.52e+11 | 1.57e+11 | 4.34e+11 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 1.98e-08 | **0** | 4.26e-07 | **0** | 3.36e-05 | **0** | 1.16e-04 | **0** | <0.001 | L |
| CosineMixture | **0** | 6.35e-02 | **0** | 1.88e-01 | **0** | 2.39e-01 | **0** | 1.80e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 0 | **0** | 8.94e-08 | **0** | 2.05e-07 | **0** | 0.022 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.28e-01** | 2.83e-01 | **3.38e-01** | 3.63e-01 | **3.37e-01** | 3.78e-01 | **8.23e-03** | 6.56e-02 | 0.018 | W |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 1.41e+00 | **6.27e-01** | 1.91e+00 | **6.53e-01** | 6.93e-01 | **1.43e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 8.14e-01 | 6.67e-01 | 4.41e-01 | 1.21e-03 | 0.289 | T |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -4.02e-01 | **-8.11e-01** | 1.03e-01 | **5.70e-02** | <0.001 | L |
| EggHolder ‡ | **-2.09e+04** | -1.67e+04 | **-1.82e+04** | -1.27e+04 | **-1.80e+04** | -1.20e+04 | **2.17e+03** | 2.86e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 1.60e-02 | **0** | 1.97e-02 | **4.04e-03** | 2.57e-02 | **7.26e-03** | 0.028 | L |
| Infinity ° | 0 | **0** | 0 | **0** | 8.94e-08 | **0** | 2.05e-07 | **0** | 0.022 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -2.84e+01 | -2.68e+01 | -2.50e+01 | -2.35e+01 | -2.30e+01 | -2.20e+01 | 4.02e+00 | 3.79e+00 | 1.000 | T |
| Levy03 | **0** | 5.08e-06 | **0** | 1.58e-05 | **9.05e-02** | 1.25e-02 | **2.76e-01** | 3.02e-02 | 0.026 | W |
| Mishra01 | **0** | 6.55e-02 | **0** | 9.58e-02 | **0** | 1.01e-01 | **0** | 2.18e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 8.02e-02 | **6.92e-08** | 1.19e-01 | **6.92e-08** | 1.44e-01 | **0** | 9.72e-02 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 3.85e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 3.20e-08 | 1.61e-08 | 1.37e-07 | 5.56e-08 | 3.79e-07 | 9.79e-08 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.62e+03 | **0** | 2.56e+03 | **6.23e+02** | 2.49e+03 | **1.07e+03** | 2.96e+02 | **1.14e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 7.62e-12 | **1.87e-32** | 4.81e-08 | **9.98e-06** | 2.00e-05 | **3.58e-05** | 4.34e-05 | 0.015 | W |
| Qing | **0** | 9.45e+00 | **0** | 1.97e+02 | **0** | 2.73e+02 | **1.63e-08** | 1.98e+02 | <0.001 | W |
| Quintic | **1.61e-06** | 1.67e-01 | **1.43e-04** | 2.55e+00 | **6.91e-02** | 3.39e+00 | **3.22e-01** | 3.54e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -8.18e+03 | **-1.35e+04** | -5.06e+03 | **-1.36e+04** | -5.41e+03 | **6.14e+01** | 1.12e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **2.00e-01** | 6.00e-01 | **2.00e-01** | 6.67e-01 | **2.00e-01** | 2.14e-01 | **0** | <0.001 | L |
| YaoLiu04 ° | 5.91e-01 | **6.64e-06** | 1.15e+00 | **1.61e-05** | 1.29e+00 | **2.84e-05** | 5.09e-01 | **2.64e-05** | <0.001 | L |
| Zacharov ° | 7.29e-02 | **9.93e-07** | 9.81e-01 | **3.97e-06** | 2.13e+00 | **7.17e-06** | 3.82e+00 | **1.03e-05** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.06e+00 | **1.25e+00** | 1.56e+00 | **1.35e+00** | 1.59e+00 | **4.02e-01** | 2.73e-01 | 0.012 | W |

**Table A136. Unshifted mathematical functions, D = 30, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.34e+00 | **0** | 2.74e+00 | **0** | 3.03e+00 | **0** | 1.24e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **6.12e-08** | 2.27e-03 | **3.60e-07** | 2.18e-03 | **8.08e-07** | 1.11e-03 | <0.001 | W |
| Alpine02 ‡ | -1.77e+12 | -2.91e+12 | -1.40e+11 | -2.39e+11 | -2.35e+11 | -5.44e+11 | 3.36e+11 | 7.60e+11 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | **0** | 0 | **0** | 1.49e-06 | **0** | 7.91e-06 | **0** | 0.047 | L |
| CosineMixture | **0** | 6.08e-02 | **0** | 1.63e-01 | **0** | 2.06e-01 | **0** | 1.42e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.15e-07 | **0** | 2.39e-07 | **0** | 3.41e-07 | **0** | 0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.28e-01 | 2.59e-01 | 3.38e-01 | 3.52e-01 | 3.39e-01 | 3.59e-01 | 7.79e-03 | 4.25e-02 | 0.113 | T |
| DeflectedCorrugatedSpring | 6.27e-01 | **6.27e-01** | 2.51e+00 | **6.27e-01** | 2.18e+00 | **7.05e-01** | 8.22e-01 | **2.39e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 1.08e+00 | 6.67e-01 | 1.07e+00 | 6.35e-04 | 1.000 | T |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -4.05e-01 | **-7.91e-01** | 1.07e-01 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-2.23e+04** | -1.67e+04 | **-1.78e+04** | -1.31e+04 | **-1.79e+04** | -1.25e+04 | **1.49e+03** | 3.11e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 8.63e-03 | **0** | 1.94e-02 | **2.01e-03** | 2.30e-02 | **4.63e-03** | 0.009 | L |
| Infinity ° | 0 | **0** | 1.15e-07 | **0** | 2.39e-07 | **0** | 3.41e-07 | **0** | 0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| LennardJones ‡ | -2.84e+01 | -2.73e+01 | -2.22e+01 | -2.15e+01 | -2.25e+01 | -2.16e+01 | 3.94e+00 | 3.89e+00 | 1.000 | T |
| Levy03 | **0** | 5.79e-06 | **0** | 1.32e-05 | **6.04e-02** | 1.16e-02 | **2.30e-01** | 2.38e-02 | 0.002 | W |
| Mishra01 | **0** | 4.98e-02 | **0** | 8.52e-02 | **0** | 3.07e-01 | **0** | 1.20e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 6.12e-02 | **6.92e-08** | 1.04e-01 | **6.92e-08** | 6.46e-01 | **0** | 1.98e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.99e+64 | **6.98e+64** | 6.99e+64 | **2.38e+49** | 4.37e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.15e-08 | 1.48e-08 | 1.20e-07 | 8.06e-08 | 2.51e-07 | 2.54e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.72e+03 | **0** | 2.41e+03 | **0** | 2.42e+03 | **2.89e+02** | 3.31e+02 | **7.84e+02** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 1.13e-11 | 3.37e-32 | 2.68e-08 | 5.46e-06 | 6.61e-06 | 2.29e-05 | 2.29e-05 | 1.000 | T |
| Qing | **0** | 8.92e+00 | **0** | 1.62e+02 | **0** | 2.43e+02 | **0** | 1.94e+02 | <0.001 | W |
| Quintic | **7.30e-08** | 1.88e-01 | **8.92e-06** | 1.60e+00 | **3.55e-02** | 2.59e+00 | **1.82e-01** | 2.58e+00 | <0.001 | W |
| Rana ‡ | **-1.37e+04** | -8.49e+03 | **-1.35e+04** | -4.92e+03 | **-1.35e+04** | -5.24e+03 | **4.88e+01** | 1.10e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **2.00e-01** | 7.00e-01 | **2.00e-01** | 8.97e-01 | **2.10e-01** | 5.08e-01 | **3.05e-02** | <0.001 | L |
| YaoLiu04 ° | 3.46e-01 | **4.11e-07** | 1.20e+00 | **1.63e-06** | 1.19e+00 | **2.64e-06** | 4.06e-01 | **2.58e-06** | <0.001 | L |
| Zacharov ° | 1.18e-01 | **1.67e-08** | 1.33e+00 | **2.49e-07** | 2.19e+00 | **5.80e-07** | 2.34e+00 | **1.26e-06** | <0.001 | L |
| ZeroSum ° | **1.01e+00** | 1.13e+00 | **1.05e+00** | 1.42e+00 | **1.09e+00** | 1.48e+00 | **7.98e-02** | 2.67e-01 | <0.001 | W |

**Table A137. Unshifted mathematical functions, D = 30, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.90e+00 | **0** | 3.96e+00 | **0** | 4.29e+00 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 3.23e-05 | **0** | 1.09e-03 | **1.24e-08** | 1.39e-03 | **6.12e-08** | 1.20e-03 | <0.001 | W |
| Alpine02 ‡ | -4.99e+11 | **-2.30e+12** | -7.52e+10 | **-2.31e+11** | -1.28e+11 | **-4.40e+11** | 1.30e+11 | **5.28e+11** | 0.005 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 4.43e-02 | **0** | 1.37e-01 | **0** | 1.87e-01 | **0** | 2.10e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 1.36e-07 | **0** | 2.66e-07 | **0** | 2.85e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.94e-01 | 2.79e-01 | 3.38e-01 | 3.54e-01 | 3.42e-01 | 3.79e-01 | 1.16e-02 | 6.71e-02 | 0.136 | T |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.27e-01** | 2.51e+00 | **6.27e-01** | 2.84e+00 | **6.53e-01** | 9.20e-01 | **1.43e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.69e-01 | **2.60e-08** | 1.12e-02 | <0.001 | W |
| DropWave ° | -6.19e-01 | **-9.36e-01** | -3.69e-01 | **-7.86e-01** | -3.35e-01 | **-8.26e-01** | 1.10e-01 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-2.05e+04** | -1.59e+04 | **-1.72e+04** | -1.32e+04 | **-1.69e+04** | -1.26e+04 | **2.29e+03** | 2.49e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 8.63e-03 | **0** | 2.22e-02 | **3.03e-03** | 2.96e-02 | **8.73e-03** | 0.029 | L |
| Infinity ° | 0 | **0** | 1.36e-07 | **0** | 2.66e-07 | **0** | 2.85e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 2.13e+03 | 0 | 1.17e+04 | 0 | 1.000 | T |
| LennardJones ‡ | -2.77e+01 | -2.74e+01 | -2.55e+01 | -2.31e+01 | -2.35e+01 | -2.31e+01 | 4.72e+00 | 3.00e+00 | 1.000 | T |
| Levy03 | 0 | 2.38e-06 | 0 | 5.91e-06 | 1.87e-01 | 1.36e-02 | 5.79e-01 | 2.53e-02 | 0.150 | T |
| Mishra01 | **0** | 3.70e-02 | **0** | 6.54e-02 | **0** | 6.75e-02 | **0** | 1.42e-02 | <0.001 | W |
| Mishra02 | **6.92e-08** | 5.09e-02 | **6.92e-08** | 8.85e-02 | **6.92e-08** | 8.12e-01 | **0** | 2.47e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 3.53e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.45e-08 | 0 | 1.65e-07 | 4.92e-08 | 2.90e-07 | 1.10e-07 | 0.944 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.27e+02 | **0** | 1.07e+03 | **0** | 1.28e+03 | **1.89e+02** | 7.06e+02 | **7.19e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 4.40e-12 | **1.87e-32** | 1.22e-08 | **3.60e-06** | 1.36e-05 | **1.96e-05** | 4.23e-05 | 0.011 | W |
| Qing | **0** | 3.15e+01 | **0** | 3.04e+02 | **0** | 3.58e+02 | **0** | 2.74e+02 | <0.001 | W |
| Quintic | **0** | 9.16e-02 | **0** | 5.44e-01 | **2.03e-05** | 2.17e+00 | **7.91e-05** | 2.68e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -9.00e+03 | **-1.35e+04** | -5.39e+03 | **-1.35e+04** | -5.86e+03 | **7.33e+01** | 1.31e+03 | <0.001 | W |
| Salomon ° | 4.00e-01 | **9.99e-02** | 8.00e-01 | **2.00e-01** | 1.06e+00 | **1.93e-01** | 6.55e-01 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 4.99e-01 | **0** | 1.42e+00 | **0** | 1.36e+00 | **0** | 4.21e-01 | **0** | <0.001 | L |
| Zacharov ° | 7.58e-02 | **0** | 4.48e+00 | **0** | 7.19e+00 | **0** | 9.21e+00 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.03e+00 | **0** | 1.55e+00 | **3.67e-01** | 1.55e+00 | **4.91e-01** | 3.40e-01 | <0.001 | W |

**Table A138. Unshifted mathematical functions, D = 30, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 2.32e+00 | **0** | 6.12e+00 | **0** | 6.62e+00 | **0** | 2.84e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 4.61e-04 | **0** | 7.67e-04 | **0** | 8.89e-04 | <0.001 | W |
| Alpine02 ‡ | -8.45e+11 | **-2.93e+12** | -5.29e+10 | **-2.05e+11** | -1.11e+11 | **-4.04e+11** | 1.70e+11 | **5.88e+11** | 0.012 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 5.49e-02 | **0** | 1.79e-01 | **0** | 3.21e-01 | **0** | 3.36e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 4.03e-07 | **0** | 4.31e-07 | **0** | 4.29e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 3.17e-01 | 2.96e-01 | 3.38e-01 | 3.67e-01 | 3.44e-01 | 3.73e-01 | 9.73e-03 | 5.02e-02 | 0.070 | T |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.27e-01** | 3.92e+00 | **6.27e-01** | 3.57e+00 | **6.53e-01** | 1.26e+00 | **1.43e-01** | <0.001 | L |
| DixonPrice | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **1.48e-07** | 4.75e-06 | <0.001 | W |
| DropWave ° | -3.69e-01 | **-9.36e-01** | -2.30e-01 | **-7.86e-01** | -2.06e-01 | **-8.26e-01** | 7.04e-02 | **6.77e-02** | <0.001 | L |
| EggHolder ‡ | **-1.95e+04** | -1.80e+04 | **-1.68e+04** | -1.31e+04 | **-1.68e+04** | -1.24e+04 | **1.30e+03** | 3.03e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 2.95e-02 | **0** | 4.20e-02 | **1.54e-03** | 4.26e-02 | **5.11e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 4.03e-07 | **0** | 4.31e-07 | **0** | 4.29e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 4.59e+03 | 0 | 1.57e+04 | 0 | 1.000 | T |
| LennardJones ‡ | -2.84e+01 | -2.78e+01 | -2.64e+01 | -2.32e+01 | -2.35e+01 | -2.28e+01 | 4.15e+00 | 3.02e+00 | 1.000 | T |
| Levy03 | 0 | 1.90e-06 | 0 | 5.13e-06 | 2.77e-01 | 3.31e-02 | 5.56e-01 | 4.09e-02 | 1.000 | T |
| Mishra01 | **0** | 2.91e-02 | **0** | 4.82e-02 | **0** | 7.45e-01 | **0** | 1.89e+00 | <0.001 | W |
| Mishra02 | **6.92e-08** | 3.25e-02 | **6.92e-08** | 1.28e-01 | **6.92e-08** | 7.94e-01 | **0** | 9.50e-01 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 4.72e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.36e-08 | 1.79e-08 | 1.11e-07 | 1.01e-07 | 1.63e-07 | 1.83e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 4.91e+02 | 9.36e+01 | 9.10e+02 | 5.12e+02 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 1.94e-12 | 2.62e-32 | 3.29e-09 | 9.39e-06 | 1.83e-05 | 2.61e-05 | 4.28e-05 | 0.241 | T |
| Qing | **0** | 4.61e+01 | **0** | 3.79e+02 | **0** | 4.18e+02 | **0** | 2.87e+02 | <0.001 | W |
| Quintic | **0** | 7.58e-02 | **0** | 3.96e+00 | **0** | 3.12e+00 | **0** | 2.89e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -9.10e+03 | **-1.35e+04** | -5.48e+03 | **-1.35e+04** | -5.98e+03 | **7.45e+01** | 1.53e+03 | <0.001 | W |
| Salomon ° | 8.00e-01 | **9.99e-02** | 2.25e+00 | **2.00e-01** | 2.12e+00 | **1.90e-01** | 8.58e-01 | **3.05e-02** | <0.001 | L |
| YaoLiu04 ° | 6.11e-01 | **0** | 1.47e+00 | **0** | 1.61e+00 | **0** | 5.98e-01 | **0** | <0.001 | L |
| Zacharov ° | 8.85e-01 | **0** | 1.01e+01 | **0** | 1.95e+01 | **0** | 2.51e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.13e+00 | **0** | 1.46e+00 | **0** | 1.50e+00 | **0** | 2.74e-01 | <0.001 | W |

**Table A139. Unshifted mathematical functions, D = 30, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 5.13e+00 | **0** | 1.00e+01 | **0** | 1.05e+01 | **0** | 3.41e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **0** | 3.81e-05 | **0** | 4.94e-04 | **1.07e-08** | 7.57e-04 | <0.001 | W |
| Alpine02 ‡ | -3.10e+11 | **-1.66e+12** | -3.50e+10 | **-1.38e+11** | -6.64e+10 | **-2.28e+11** | 7.77e+10 | **3.17e+11** | 0.026 | L |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| CosineMixture | **0** | 2.29e-02 | **0** | 1.32e-01 | **0** | 3.93e-01 | **0** | 4.68e-01 | <0.001 | W |
| Csendes ° | 4.37e-08 | **0** | 3.14e-07 | **0** | 4.45e-07 | **0** | 3.69e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | 2.72e-01 | 2.82e-01 | 3.49e-01 | 3.45e-01 | 3.43e-01 | 3.53e-01 | 1.70e-02 | 4.22e-02 | 1.000 | T |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **6.27e-01** | 4.65e+00 | **7.94e-01** | 2.02e+00 | **4.21e-01** | <0.001 | L |
| DixonPrice | **0** | 6.67e-01 | **6.67e-01** | 6.67e-01 | **3.77e+00** | 6.67e-01 | **1.74e+01** | 2.06e-04 | 0.002 | W |
| DropWave ° | -1.86e-01 | **-9.36e-01** | -1.08e-01 | **-7.86e-01** | -1.10e-01 | **-8.21e-01** | 3.86e-02 | **6.47e-02** | <0.001 | L |
| EggHolder ‡ | **-1.93e+04** | -1.61e+04 | **-1.64e+04** | -1.32e+04 | **-1.66e+04** | -1.31e+04 | **1.44e+03** | 2.04e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 6.94e-02 | **0** | 1.04e-01 | **3.79e-03** | 1.02e-01 | **6.84e-03** | <0.001 | L |
| Infinity ° | 4.37e-08 | **0** | 3.14e-07 | **0** | 4.45e-07 | **0** | 3.69e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 7.37e+07 | 0 | 4.04e+08 | 0 | 0.065 | T |
| LennardJones ‡ | -2.76e+01 | -2.69e+01 | -2.03e+01 | -2.35e+01 | -2.18e+01 | -2.24e+01 | 4.60e+00 | 4.30e+00 | 1.000 | T |
| Levy03 | 0 | 1.21e-06 | 0 | 6.34e-02 | 4.09e-01 | 8.12e-02 | 1.13e+00 | 6.06e-02 | 1.000 | T |
| Mishra01 | **0** | 2.53e-02 | **0** | 4.16e-02 | **0** | 4.91e+00 | **0** | 1.53e+01 | <0.001 | W |
| Mishra02 | **6.92e-08** | 2.47e-02 | **6.92e-08** | 5.58e-02 | **6.92e-08** | 1.78e+00 | **0** | 4.04e+00 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 2.06e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 0 | 1.05e-08 | 8.52e-08 | 2.53e-07 | 2.72e-07 | 9.24e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 1.14e+02 | 0 | 5.16e+02 | 0 | 0.815 | T |
| Parsopoulos ‡ | **3.75e-33** | 7.59e-13 | **1.87e-32** | 3.47e-09 | **1.54e-05** | 1.31e-05 | **8.43e-05** | 4.51e-05 | <0.001 | W |
| Qing | **0** | 5.79e+01 | **0** | 4.24e+02 | **0** | 5.85e+02 | **0** | 4.55e+02 | <0.001 | W |
| Quintic | **0** | 6.58e-02 | **0** | 4.06e+00 | **8.93e-06** | 3.93e+00 | **4.86e-05** | 3.79e+00 | <0.001 | W |
| Rana ‡ | **-1.36e+04** | -8.71e+03 | **-1.34e+04** | -5.39e+03 | **-1.33e+04** | -5.62e+03 | **2.84e+02** | 1.25e+03 | <0.001 | W |
| Salomon ° | 1.70e+00 | **9.99e-02** | 4.10e+00 | **2.00e-01** | 3.80e+00 | **1.97e-01** | 1.44e+00 | **1.83e-02** | <0.001 | L |
| YaoLiu04 ° | 8.16e-01 | **0** | 1.81e+00 | **0** | 1.76e+00 | **0** | 5.34e-01 | **0** | <0.001 | L |
| Zacharov ° | 1.01e+00 | **0** | 2.24e+01 | **0** | 2.31e+01 | **0** | 1.76e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.38e+00 | **1.33e-01** | 1.40e+00 | **3.46e-01** | 2.75e-01 | <0.001 | W |

**Table A140. Unshifted mathematical functions, D = 30, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 5.62e+00 | **0** | 1.55e+01 | **0** | 1.50e+01 | **0** | 2.47e+00 | **0** | <0.001 | L |
| Alpine01 ° | 0 | 0 | 1.39e-07 | 3.12e-05 | 1.40e-03 | 2.48e-04 | 6.07e-03 | 4.29e-04 | 0.980 | T |
| Alpine02 ‡ | -1.11e+11 | **-6.34e+11** | -1.42e+10 | **-4.97e+10** | -2.40e+10 | **-8.24e+10** | 2.67e+10 | **1.31e+11** | 0.042 | L |
| Brown ° | 0 | 0 | 0 | 0 | 1.33e-01 | 0 | 5.07e-01 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 9.24e-03 | 0 | 5.06e-02 | 0 | 1.000 | T |
| Cigar ° | 0 | 0 | 0 | 0 | 1.67e+03 | 0 | 3.79e+03 | 0 | 0.517 | T |
| CosineMixture | **0** | 2.49e-02 | **0** | 9.04e-01 | **0** | 1.13e+00 | **0** | 7.67e-01 | <0.001 | W |
| Csendes ° | 2.41e-08 | **0** | 5.75e-07 | **0** | 1.02e-04 | **0** | 5.52e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.72e-01** | 3.00e-01 | **3.49e-01** | 3.59e-01 | **3.38e-01** | 3.83e-01 | **3.18e-02** | 5.86e-02 | 0.019 | W |
| DeflectedCorrugatedSpring | 3.92e+00 | **6.27e-01** | 5.64e+00 | **6.27e-01** | 5.94e+00 | **1.20e+00** | 1.68e+00 | **1.24e+00** | <0.001 | L |
| DixonPrice | 0 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 1.07e+00 | 6.67e-01 | 9.36e-01 | 8.20e-05 | 0.884 | T |
| DropWave ° | -1.53e-01 | **-9.36e-01** | -5.39e-02 | **-8.61e-01** | -5.58e-02 | **-8.61e-01** | 2.34e-02 | **7.65e-02** | <0.001 | L |
| EggHolder ‡ | **-1.81e+04** | -1.58e+04 | **-1.51e+04** | -1.27e+04 | **-1.51e+04** | -1.24e+04 | **1.64e+03** | 2.04e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 1.32e-01 | **0** | 2.37e-01 | **2.13e-03** | 3.17e-01 | **7.07e-03** | <0.001 | L |
| Infinity ° | 2.41e-08 | **0** | 5.75e-07 | **0** | 1.02e-04 | **0** | 5.52e-04 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 5.44e+04 | **0** | 1.08e+13 | **0** | 4.71e+13 | **0** | 0.002 | L |
| LennardJones ‡ | -2.74e+01 | **-2.72e+01** | -1.85e+01 | **-2.46e+01** | -1.93e+01 | **-2.38e+01** | 3.60e+00 | **2.59e+00** | <0.001 | L |
| Levy03 | 0 | 6.52e-07 | 0 | 1.30e-01 | 4.16e-01 | 1.72e-01 | 1.16e+00 | 1.13e-01 | 1.000 | T |
| Mishra01 | **0** | 1.99e-02 | **0** | 3.81e+00 | **7.00e-01** | 2.37e+01 | **2.14e+00** | 8.45e+01 | <0.001 | W |
| Mishra02 | **6.92e-08** | 1.66e-02 | **6.92e-08** | 3.93e+00 | **4.67e-01** | 6.65e+01 | **1.78e+00** | 2.29e+02 | <0.001 | W |
| Mishra07 ‡ | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **6.98e+64** | 6.98e+64 | **2.38e+49** | 2.30e+60 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 0 | 1.35e-08 | 4.08e-08 | 6.78e-08 | 8.06e-08 | 1.59e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | 0 | 0 | 0 | 8.87e+00 | 0 | 3.38e+01 | 0 | 1.000 | T |
| Parsopoulos ‡ | **3.75e-33** | 9.88e-12 | **1.87e-32** | 3.35e-09 | **1.18e-31** | 1.26e-05 | **1.98e-31** | 4.78e-05 | <0.001 | W |
| Qing | **0** | 5.27e+01 | **0** | 8.19e+02 | **8.71e+04** | 9.55e+02 | **4.77e+05** | 5.77e+02 | <0.001 | W |
| Quintic | **0** | 1.29e-01 | **1.82e-07** | 1.57e+01 | **2.21e-02** | 1.45e+01 | **7.11e-02** | 5.35e+00 | <0.001 | W |
| Rana ‡ | **-1.35e+04** | -8.05e+03 | **-1.28e+04** | -5.27e+03 | **-1.28e+04** | -5.63e+03 | **6.46e+02** | 1.09e+03 | <0.001 | W |
| Salomon ° | 5.40e+00 | **9.99e-02** | 8.70e+00 | **2.00e-01** | 9.13e+00 | **1.70e-01** | 2.06e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.54e+00 | **0** | 2.81e+00 | **0** | 2.90e+00 | **0** | 9.20e-01 | **0** | <0.001 | L |
| Zacharov ° | 3.64e-02 | **0** | 2.32e+01 | **0** | 4.56e+01 | **0** | 6.40e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.31e+00 | **6.67e-02** | 1.37e+00 | **2.54e-01** | 2.52e-01 | <0.001 | W |

**Table A141. Unshifted mathematical functions, D = 50, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 7.85e-05 | **5.07e-05** | 2.37e-04 | **9.67e-05** | 2.61e-04 | **1.08e-04** | 1.15e-04 | **5.65e-05** | <0.001 | L |
| Ackley01 ° | 9.36e+00 | **8.25e+00** | 1.13e+01 | **9.43e+00** | 1.14e+01 | **9.55e+00** | 1.08e+00 | **7.48e-01** | <0.001 | L |
| Alpine01 ° | 1.16e+01 | 1.42e+01 | 2.06e+01 | 2.35e+01 | 2.01e+01 | 2.32e+01 | 5.20e+00 | 5.01e+00 | 0.085 | T |
| Alpine02 ‡ | **-9.21e+17** | -1.03e+16 | **-1.92e+16** | -1.23e+14 | **-9.36e+16** | -9.88e+14 | **1.89e+17** | 2.14e+15 | <0.001 | W |
| Brown ° | 9.20e+00 | **4.83e+00** | 1.61e+01 | **8.48e+00** | 1.71e+01 | **8.49e+00** | 7.21e+00 | **1.96e+00** | <0.001 | L |
| ChungReynolds ° | 3.31e+06 | **5.71e+05** | 1.04e+07 | **5.36e+06** | 1.16e+07 | **5.93e+06** | 5.55e+06 | **3.08e+06** | <0.001 | L |
| Cigar ° | 2.21e+09 | **1.21e+09** | 3.47e+09 | **2.25e+09** | 3.43e+09 | **2.29e+09** | 7.14e+08 | **5.73e+08** | <0.001 | L |
| CosineMixture | **1.99e+00** | 7.48e+00 | **3.42e+00** | 1.16e+01 | **3.34e+00** | 1.22e+01 | **6.59e-01** | 3.30e+00 | <0.001 | W |
| Csendes ° | 2.87e-04 | **8.53e-05** | 1.30e-03 | **3.93e-04** | 1.31e-03 | **4.52e-04** | 9.62e-04 | **2.65e-04** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **5.11e-01** | 5.20e-01 | **5.64e-01** | 6.94e-01 | **5.72e-01** | 6.70e-01 | **4.08e-02** | 5.79e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.41e+00 | **6.69e-01** | 2.51e+00 | **2.20e+00** | 3.15e+00 | **1.91e+00** | 9.40e-01 | **6.34e-01** | <0.001 | L |
| DixonPrice | 4.00e+03 | **1.77e+03** | 9.52e+03 | **5.00e+03** | 1.06e+04 | **5.23e+03** | 4.65e+03 | **2.25e+03** | <0.001 | L |
| DropWave ° | -2.80e-01 | **-2.89e-01** | -1.51e-01 | **-2.17e-01** | -1.55e-01 | **-2.13e-01** | 4.21e-02 | **2.95e-02** | <0.001 | L |
| EggHolder ‡ | **-1.57e+04** | -1.37e+04 | **-9.32e+03** | -8.22e+03 | **-9.57e+03** | -8.60e+03 | **1.49e+03** | 1.21e+03 | 0.003 | W |
| Exponential ° | 9.12e-02 | **3.71e-02** | 1.58e-01 | **1.09e-01** | 1.60e-01 | **1.10e-01** | 3.82e-02 | **2.85e-02** | <0.001 | L |
| Griewank ° | 1.48e+00 | **1.19e+00** | 1.88e+00 | **1.58e+00** | 1.84e+00 | **1.59e+00** | 1.95e-01 | **1.60e-01** | <0.001 | L |
| Infinity ° | 2.87e-04 | **8.53e-05** | 1.30e-03 | **3.93e-04** | 1.31e-03 | **4.52e-04** | 9.62e-04 | **2.65e-04** | <0.001 | L |
| Katsuura ° | **4.39e+61** | 1.65e+123 | **1.17e+79** | 2.75e+142 | **1.49e+91** | 3.04e+147 | **8.17e+91** | 1.38e+148 | <0.001 | W |
| LennardJones ‡ | -2.59e+01 | -2.48e+01 | -1.76e+01 | -1.69e+01 | -1.83e+01 | -1.70e+01 | 3.56e+00 | 2.76e+00 | 1.000 | T |
| Levy03 | 6.70e+00 | **2.64e+00** | 1.67e+01 | **8.88e+00** | 1.69e+01 | **9.12e+00** | 5.46e+00 | **3.58e+00** | <0.001 | L |
| Mishra01 | **4.24e+00** | 4.03e+01 | **1.31e+01** | 4.81e+02 | **1.86e+01** | 1.91e+03 | **1.83e+01** | 4.18e+03 | <0.001 | W |
| Mishra02 | **4.26e+00** | 6.21e+01 | **1.45e+01** | 5.42e+02 | **2.36e+01** | 2.58e+03 | **2.54e+01** | 9.24e+03 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.98e-08 | 5.89e-08 | 1.89e-06 | 3.38e-07 | 8.37e-06 | 5.29e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | **4.90e+03** | 4.94e+03 | **5.01e+03** | 5.02e+03 | **5.00e+03** | 5.02e+03 | **3.75e+01** | 2.72e+01 | 0.003 | W |
| Parsopoulos ‡ | 9.20e-16 | 2.32e-10 | 6.39e-11 | 2.56e-05 | 2.10e-05 | 5.88e-05 | 4.79e-05 | 7.77e-05 | 0.097 | T |
| Qing | 2.37e+08 | **1.23e+08** | 5.60e+08 | **2.64e+08** | 6.99e+08 | **3.07e+08** | 3.98e+08 | **1.23e+08** | <0.001 | L |
| Quintic | 1.97e+02 | **1.47e+02** | 3.10e+02 | **1.99e+02** | 3.66e+02 | **1.99e+02** | 2.10e+02 | **2.97e+01** | <0.001 | L |
| Rana ‡ | **-9.70e+03** | -5.90e+03 | **-8.01e+03** | -5.34e+03 | **-8.06e+03** | -5.37e+03 | **8.88e+02** | 2.99e+02 | <0.001 | W |
| Salomon ° | 5.96e+00 | **4.50e+00** | 7.61e+00 | **5.96e+00** | 7.55e+00 | **5.84e+00** | 8.32e-01 | **6.66e-01** | <0.001 | L |
| YaoLiu04 ° | 2.33e+00 | **1.75e+00** | 3.33e+00 | **2.39e+00** | 3.22e+00 | **2.40e+00** | 4.54e-01 | **3.54e-01** | <0.001 | L |
| Zacharov ° | 7.99e+01 | **5.27e+01** | 1.55e+02 | **8.84e+01** | 1.57e+02 | **8.81e+01** | 3.71e+01 | **1.91e+01** | <0.001 | L |
| ZeroSum ° | 1.07e+00 | 1.11e+00 | 1.81e+00 | 2.08e+00 | 1.91e+00 | 2.05e+00 | 5.28e-01 | 4.62e-01 | 1.000 | T |

**Table A142. Unshifted mathematical functions, D = 50, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 8.27e-07 | 7.98e-07 | 3.73e-06 | 2.19e-06 | 4.62e-06 | 2.88e-06 | 3.18e-06 | 1.91e-06 | 0.116 | T |
| Ackley01 ° | 4.52e+00 | **3.22e+00** | 6.35e+00 | **3.58e+00** | 6.42e+00 | **3.56e+00** | 1.01e+00 | **1.91e-01** | <0.001 | L |
| Alpine01 ° | **2.38e+00** | 2.59e+00 | **4.14e+00** | 5.77e+00 | **4.19e+00** | 6.02e+00 | **1.22e+00** | 2.19e+00 | <0.001 | W |
| Alpine02 ‡ | **-6.99e+19** | -7.82e+18 | **-1.60e+18** | -2.77e+16 | **-5.03e+18** | -3.85e+17 | **1.26e+19** | 1.42e+18 | <0.001 | W |
| Brown ° | 9.55e-01 | **1.13e-01** | 1.99e+00 | **2.35e-01** | 2.28e+00 | **2.67e-01** | 9.10e-01 | **1.13e-01** | <0.001 | L |
| ChungReynolds ° | 2.56e+04 | **1.69e+03** | 7.75e+04 | **4.61e+03** | 1.00e+05 | **6.21e+03** | 7.19e+04 | **4.56e+03** | <0.001 | L |
| Cigar ° | 1.03e+08 | **3.62e+07** | 3.56e+08 | **6.25e+07** | 3.41e+08 | **6.70e+07** | 1.36e+08 | **2.47e+07** | <0.001 | L |
| CosineMixture | **0** | 1.21e+00 | **4.78e-01** | 2.78e+00 | **5.68e-01** | 2.94e+00 | **3.82e-01** | 1.04e+00 | <0.001 | W |
| Csendes ° | 3.60e-06 | **3.47e-08** | 3.04e-05 | **1.87e-07** | 3.73e-05 | **2.74e-07** | 3.11e-05 | **2.65e-07** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.50e-01** | 4.17e-01 | **3.69e-01** | 4.71e-01 | **3.79e-01** | 5.42e-01 | **2.65e-02** | 1.20e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **1.41e+00** | 3.57e+00 | **1.13e+00** | 9.69e-01 | **3.79e-01** | <0.001 | L |
| DixonPrice | 1.17e+02 | **1.83e+01** | 4.29e+02 | **4.77e+01** | 5.42e+02 | **5.35e+01** | 4.00e+02 | **2.67e+01** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-6.19e-01** | -2.30e-01 | **-4.78e-01** | -2.53e-01 | **-4.69e-01** | 6.08e-02 | **5.78e-02** | <0.001 | L |
| EggHolder ‡ | **-2.36e+04** | -1.75e+04 | **-1.11e+04** | -8.29e+03 | **-1.30e+04** | -9.55e+03 | **4.14e+03** | 2.74e+03 | <0.001 | W |
| Exponential ° | 7.55e-03 | **2.05e-03** | 1.44e-02 | **3.39e-03** | 1.77e-02 | **3.73e-03** | 8.67e-03 | **1.26e-03** | <0.001 | L |
| Griewank ° | 1.04e+00 | **6.92e-01** | 1.08e+00 | **8.86e-01** | 1.09e+00 | **8.76e-01** | 3.29e-02 | **1.01e-01** | <0.001 | L |
| Infinity ° | 3.60e-06 | **3.47e-08** | 3.04e-05 | **1.87e-07** | 3.73e-05 | **2.74e-07** | 3.11e-05 | **2.65e-07** | <0.001 | L |
| Katsuura ° | **0** | 5.35e+86 | **0** | 5.40e+106 | **9.17e+13** | 3.33e+129 | **3.53e+14** | 1.82e+130 | <0.001 | W |
| LennardJones ‡ | -2.72e+01 | **-3.15e+01** | -2.05e+01 | **-2.47e+01** | -1.94e+01 | **-2.34e+01** | 4.70e+00 | **5.16e+00** | 0.002 | L |
| Levy03 | 2.37e+00 | **4.22e-01** | 6.02e+00 | **7.74e-01** | 7.00e+00 | **1.00e+00** | 4.07e+00 | **5.72e-01** | <0.001 | L |
| Mishra01 | **4.63e-03** | 2.09e+00 | **1.87e-02** | 4.21e+00 | **2.20e-02** | 1.11e+01 | **1.31e-02** | 1.43e+01 | <0.001 | W |
| Mishra02 | **5.44e-03** | 2.87e+00 | **2.11e-02** | 5.72e+00 | **2.27e-02** | 9.92e+00 | **1.15e-02** | 9.20e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.80e-08 | 3.97e-08 | 3.44e-07 | 3.90e-07 | 6.84e-07 | 1.00e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.86e+03 | 4.84e+03 | 4.91e+03 | 4.98e+03 | 4.93e+03 | 4.96e+03 | 5.21e+01 | 6.04e+01 | 1.000 | T |
| Parsopoulos ‡ | 4.58e-26 | 6.93e-12 | 3.50e-13 | 3.40e-08 | 1.86e-05 | 2.93e-05 | 5.24e-05 | 6.59e-05 | 0.164 | T |
| Qing | 6.72e+06 | **2.54e+05** | 2.48e+07 | **6.74e+05** | 3.11e+07 | **9.60e+05** | 2.32e+07 | **8.80e+05** | <0.001 | L |
| Quintic | **4.36e+01** | 8.70e+01 | **7.13e+01** | 1.13e+02 | **7.62e+01** | 1.14e+02 | **1.77e+01** | 1.32e+01 | <0.001 | W |
| Rana ‡ | **-1.86e+04** | -1.07e+04 | **-1.42e+04** | -5.54e+03 | **-1.40e+04** | -5.77e+03 | **2.70e+03** | 1.06e+03 | <0.001 | W |
| Salomon ° | 2.00e+00 | **1.30e+00** | 3.41e+00 | **1.55e+00** | 3.53e+00 | **1.58e+00** | 7.60e-01 | **2.12e-01** | <0.001 | L |
| YaoLiu04 ° | 1.92e+00 | **8.10e-01** | 2.75e+00 | **1.21e+00** | 2.79e+00 | **1.26e+00** | 4.55e-01 | **3.09e-01** | <0.001 | L |
| Zacharov ° | 6.68e+01 | **1.09e+01** | 1.14e+02 | **2.01e+01** | 1.21e+02 | **2.05e+01** | 3.77e+01 | **6.88e+00** | <0.001 | L |
| ZeroSum ° | 1.19e+00 | 1.26e+00 | 1.75e+00 | 1.71e+00 | 1.93e+00 | 1.71e+00 | 6.06e-01 | 2.45e-01 | 1.000 | T |

**Table A143. Unshifted mathematical functions, D = 50, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 4.51e-08 | **4.17e-08** | 1.83e-07 | **1.23e-07** | 2.12e-07 | **2.46e-07** | 1.50e-07 | 0.002 | W |
| Ackley01 ° | 3.50e+00 | **1.00e-01** | 5.09e+00 | **1.49e-01** | 5.27e+00 | **1.55e-01** | 1.23e+00 | **3.85e-02** | <0.001 | L |
| Alpine01 ° | 2.07e-01 | 2.94e-02 | 1.19e+00 | 2.21e-01 | 1.37e+00 | 6.46e-01 | 9.53e-01 | 7.87e-01 | 0.054 | T |
| Alpine02 ‡ | -2.14e+19 | -2.28e+19 | -2.26e+18 | -1.12e+18 | -4.26e+18 | -2.79e+18 | 5.26e+18 | 5.01e+18 | 1.000 | T |
| Brown ° | 5.25e-02 | **3.76e-04** | 1.32e-01 | **9.47e-04** | 2.38e-01 | **1.06e-03** | 3.08e-01 | **5.73e-04** | <0.001 | L |
| ChungReynolds ° | 2.71e+01 | **2.58e-02** | 2.98e+02 | **1.08e-01** | 2.92e+03 | **1.83e-01** | 6.77e+03 | **1.86e-01** | <0.001 | L |
| Cigar ° | 4.79e+06 | **1.57e+05** | 1.24e+07 | **2.76e+05** | 3.20e+07 | **2.97e+05** | 5.53e+07 | **1.00e+05** | <0.001 | L |
| CosineMixture | **0** | 8.95e-01 | **7.61e-03** | 1.70e+00 | **6.16e-02** | 1.74e+00 | **1.14e-01** | 6.92e-01 | <0.001 | W |
| Csendes ° | 1.57e-07 | **0** | 1.11e-06 | **0** | 1.34e-06 | **0** | 1.23e-06 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.25e-01** | 3.68e-01 | **3.41e-01** | 4.24e-01 | **3.41e-01** | 4.62e-01 | **5.87e-03** | 1.01e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 3.92e+00 | **1.41e+00** | 3.72e+00 | **1.48e+00** | 9.94e-01 | **5.98e-01** | <0.001 | L |
| DixonPrice | 2.17e+01 | **8.86e-01** | 5.36e+01 | **1.41e+00** | 6.61e+01 | **1.53e+00** | 4.06e+01 | **5.36e-01** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-7.86e-01** | -2.30e-01 | **-6.19e-01** | -2.42e-01 | **-6.17e-01** | 6.50e-02 | **7.50e-02** | <0.001 | L |
| EggHolder ‡ | **-2.69e+04** | -2.19e+04 | **-2.11e+04** | -8.96e+03 | **-1.87e+04** | -1.28e+04 | **6.10e+03** | 5.16e+03 | <0.001 | W |
| Exponential ° | 1.59e-04 | **8.03e-06** | 2.11e-03 | **1.64e-05** | 3.24e-03 | **1.92e-05** | 3.72e-03 | **9.64e-06** | <0.001 | L |
| Griewank ° | 2.48e-01 | **5.38e-03** | 4.37e-01 | **1.62e-02** | 4.90e-01 | **2.39e-02** | 1.84e-01 | **1.91e-02** | <0.001 | L |
| Infinity ° | 1.57e-07 | **0** | 1.11e-06 | **0** | 1.34e-06 | **0** | 1.23e-06 | **0** | <0.001 | L |
| Katsuura ° | **0** | 1.89e+16 | **0** | 4.36e+31 | **4.05e+03** | 1.16e+100 | **1.89e+04** | 6.36e+100 | <0.001 | W |
| LennardJones ‡ | -3.52e+01 | -3.73e+01 | -2.46e+01 | -2.77e+01 | -2.49e+01 | -2.78e+01 | 4.99e+00 | 5.35e+00 | 0.588 | T |
| Levy03 | 1.44e-02 | **5.30e-04** | 2.03e+00 | **2.66e-01** | 2.73e+00 | **2.60e-01** | 2.80e+00 | **1.53e-01** | <0.001 | L |
| Mishra01 | **0** | 8.36e-01 | **5.82e-06** | 1.80e+00 | **1.64e-05** | 3.44e+00 | **3.39e-05** | 3.60e+00 | <0.001 | W |
| Mishra02 | **1.49e-07** | 1.33e+00 | **1.49e-05** | 3.13e+00 | **2.62e-05** | 5.53e+00 | **4.49e-05** | 7.72e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.47e-08 | 3.99e-08 | 3.09e-07 | 8.90e-07 | 7.02e-07 | 2.77e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.66e+03 | 4.61e+03 | 4.87e+03 | 4.83e+03 | 4.85e+03 | 4.84e+03 | 9.45e+01 | 1.07e+02 | 1.000 | T |
| Parsopoulos ‡ | 3.75e-33 | 6.30e-11 | 2.27e-19 | 6.66e-08 | 1.14e-05 | 3.11e-05 | 5.56e-05 | 9.91e-05 | 0.054 | T |
| Qing | 1.86e+04 | **2.41e+02** | 3.21e+05 | **2.66e+03** | 5.61e+05 | **3.34e+03** | 1.13e+06 | **2.05e+03** | <0.001 | L |
| Quintic | **1.59e+01** | 3.94e+01 | **3.76e+01** | 7.47e+01 | **3.97e+01** | 7.36e+01 | **1.24e+01** | 1.53e+01 | <0.001 | W |
| Rana ‡ | **-2.32e+04** | -8.88e+03 | **-2.29e+04** | -5.97e+03 | **-2.29e+04** | -6.07e+03 | **8.54e+01** | 8.04e+02 | <0.001 | W |
| Salomon ° | 1.10e+00 | **5.00e-01** | 2.15e+00 | **6.00e-01** | 2.20e+00 | **5.57e-01** | 6.11e-01 | **5.68e-02** | <0.001 | L |
| YaoLiu04 ° | 1.91e+00 | **3.43e-01** | 2.65e+00 | **5.76e-01** | 2.73e+00 | **5.86e-01** | 4.56e-01 | **1.57e-01** | <0.001 | L |
| Zacharov ° | 7.76e+01 | **3.40e+00** | 1.20e+02 | **5.84e+00** | 1.25e+02 | **6.57e+00** | 3.57e+01 | **1.95e+00** | <0.001 | L |
| ZeroSum ° | 1.11e+00 | 1.16e+00 | 2.01e+00 | 1.84e+00 | 2.17e+00 | 1.77e+00 | 7.02e-01 | 2.79e-01 | 0.054 | T |

**Table A144. Unshifted mathematical functions, D = 50, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **0** | 0 | **0** | 2.03e-08 | **0** | 2.59e-08 | **3.33e-08** | 1.80e-08 | 0.011 | W |
| Ackley01 ° | 3.47e+00 | **4.57e-04** | 5.22e+00 | **9.20e-04** | 5.35e+00 | **9.48e-04** | 9.52e-01 | **2.68e-04** | <0.001 | L |
| Alpine01 ° | 1.97e-02 | **1.00e-02** | 2.21e-01 | **1.26e-02** | 6.46e-01 | **1.34e-02** | 9.64e-01 | **2.99e-03** | <0.001 | L |
| Alpine02 ‡ | -4.76e+19 | -2.81e+19 | -9.47e+17 | -7.29e+17 | -3.84e+18 | -4.36e+18 | 9.00e+18 | 7.87e+18 | 1.000 | T |
| Brown ° | 3.94e-04 | **2.05e-08** | 1.43e-03 | **5.96e-08** | 1.12e-02 | **7.24e-08** | 3.32e-02 | **3.97e-08** | <0.001 | L |
| ChungReynolds ° | 2.10e-03 | **0** | 1.15e-01 | **0** | 7.45e+00 | **0** | 2.43e+01 | **0** | <0.001 | L |
| Cigar ° | 3.70e+04 | **6.40e+00** | 7.41e+05 | **1.77e+01** | 3.55e+06 | **2.00e+01** | 9.84e+06 | **8.96e+00** | <0.001 | L |
| CosineMixture | **0** | 6.35e-01 | **0** | 1.52e+00 | **1.07e-02** | 1.48e+00 | **5.87e-02** | 5.47e-01 | <0.001 | W |
| Csendes ° | 1.83e-08 | **0** | 4.42e-07 | **0** | 4.42e-07 | **0** | 3.56e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.67e-01 | **3.41e-01** | 4.01e-01 | **3.41e-01** | 4.25e-01 | **5.70e-03** | 7.24e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **1.41e+00** | 3.92e+00 | **1.41e+00** | 4.09e+00 | **1.71e+00** | 1.09e+00 | **9.08e-01** | <0.001 | L |
| DixonPrice | 9.86e+00 | **6.67e-01** | 1.78e+01 | **6.67e-01** | 2.11e+01 | **6.70e-01** | 1.76e+01 | **1.26e-02** | <0.001 | L |
| DropWave ° | -3.69e-01 | **-7.86e-01** | -2.30e-01 | **-6.19e-01** | -2.28e-01 | **-6.80e-01** | 6.52e-02 | **8.15e-02** | <0.001 | L |
| EggHolder ‡ | **-2.98e+04** | -2.02e+04 | **-2.52e+04** | -1.35e+04 | **-2.26e+04** | -1.36e+04 | **5.95e+03** | 5.22e+03 | <0.001 | W |
| Exponential ° | 1.66e-06 | **0** | 5.07e-05 | **0** | 1.98e-04 | **0** | 4.94e-04 | **0** | <0.001 | L |
| Griewank ° | 3.78e-03 | **1.94e-07** | 5.22e-02 | **9.49e-07** | 7.60e-02 | **3.50e-03** | 8.45e-02 | **6.66e-03** | <0.001 | L |
| Infinity ° | 1.83e-08 | **0** | 4.42e-07 | **0** | 4.42e-07 | **0** | 3.56e-07 | **0** | <0.001 | L |
| Katsuura ° | **0** | 1.16e-03 | **0** | 5.01e-02 | **9.49e+03** | 7.40e-02 | **3.02e+04** | 8.00e-02 | 0.020 | W |
| LennardJones ‡ | -4.07e+01 | **-4.35e+01** | -2.95e+01 | **-3.61e+01** | -2.81e+01 | **-3.43e+01** | 7.14e+00 | **6.94e+00** | 0.004 | L |
| Levy03 | 3.55e-04 | 2.39e-04 | 6.06e-03 | 1.43e-01 | 2.72e-01 | 1.50e-01 | 5.49e-01 | 8.55e-02 | 1.000 | T |
| Mishra01 | **0** | 6.18e-01 | **0** | 9.56e-01 | **0** | 6.14e+00 | **0** | 1.51e+01 | <0.001 | W |
| Mishra02 | **1.17e-07** | 6.32e-01 | **1.17e-07** | 1.48e+00 | **1.17e-07** | 4.83e+00 | **0** | 1.26e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.28e-08 | 1.95e-08 | 2.47e-07 | 1.62e-07 | 7.50e-07 | 3.76e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.45e+03 | 4.31e+03 | 4.75e+03 | 4.70e+03 | 4.77e+03 | 4.67e+03 | 1.36e+02 | 1.60e+02 | 0.096 | T |
| Parsopoulos ‡ | 3.75e-33 | 6.40e-12 | 4.87e-32 | 2.54e-08 | 2.22e-05 | 1.83e-05 | 4.98e-05 | 4.57e-05 | 1.000 | T |
| Qing | **1.25e+02** | 9.25e+02 | **1.16e+03** | 3.87e+03 | **2.16e+03** | 3.83e+03 | **2.59e+03** | 1.50e+03 | 0.020 | W |
| Quintic | **2.19e+00** | 2.16e+01 | **1.79e+01** | 4.49e+01 | **1.71e+01** | 4.47e+01 | **9.10e+00** | 1.33e+01 | <0.001 | W |
| Rana ‡ | **-2.31e+04** | -1.15e+04 | **-2.28e+04** | -5.90e+03 | **-2.28e+04** | -6.03e+03 | **9.69e+01** | 1.16e+03 | <0.001 | W |
| Salomon ° | 7.00e-01 | **3.00e-01** | 1.90e+00 | **4.00e-01** | 2.01e+00 | **3.53e-01** | 7.39e-01 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 1.72e+00 | **5.60e-02** | 2.79e+00 | **1.26e-01** | 2.77e+00 | **1.33e-01** | 4.41e-01 | **5.76e-02** | <0.001 | L |
| Zacharov ° | 3.19e+01 | **6.25e-01** | 1.04e+02 | **1.39e+00** | 1.05e+02 | **1.50e+00** | 3.64e+01 | **6.30e-01** | <0.001 | L |
| ZeroSum ° | 1.04e+00 | **1.09e+00** | 2.05e+00 | **1.49e+00** | 2.22e+00 | **1.53e+00** | 8.21e-01 | **3.30e-01** | <0.001 | L |

**Table A145. Unshifted mathematical functions, D = 50, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 2.43e+00 | **8.24e-08** | 6.27e+00 | **2.01e-07** | 6.09e+00 | **2.14e-07** | 2.28e+00 | **8.89e-08** | <0.001 | L |
| Alpine01 ° | 2.53e-03 | **3.51e-03** | 2.07e-02 | **6.58e-03** | 1.50e-01 | **6.84e-03** | 3.40e-01 | **1.77e-03** | <0.001 | L |
| Alpine02 ‡ | -6.35e+18 | -5.60e+19 | -5.79e+17 | -7.31e+17 | -1.18e+18 | -4.42e+18 | 1.66e+18 | 1.10e+19 | 1.000 | T |
| Brown ° | 3.70e-07 | **0** | 1.70e-05 | **0** | 2.10e-04 | **0** | 6.09e-04 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 2.67e-06 | **0** | 1.10e-03 | **0** | 3.44e-03 | **0** | <0.001 | L |
| Cigar ° | 7.66e+01 | **2.14e-07** | 1.22e+03 | **9.33e-07** | 1.63e+04 | **1.03e-06** | 6.72e+04 | **5.92e-07** | <0.001 | L |
| CosineMixture | **0** | 5.00e-01 | **0** | 1.35e+00 | **0** | 1.34e+00 | **0** | 7.53e-01 | <0.001 | W |
| Csendes ° | 4.94e-08 | **0** | 3.23e-07 | **0** | 5.60e-07 | **0** | 5.87e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.36e-01 | **3.47e-01** | 3.85e-01 | **3.44e-01** | 4.01e-01 | **7.37e-03** | 6.36e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **1.41e+00** | 3.92e+00 | **1.41e+00** | 4.70e+00 | **1.48e+00** | 1.26e+00 | **2.78e-01** | <0.001 | L |
| DixonPrice | 2.84e+00 | **6.67e-01** | 9.91e+00 | **6.67e-01** | 1.04e+01 | **6.67e-01** | 4.32e+00 | **1.27e-03** | <0.001 | L |
| DropWave ° | -2.89e-01 | **-7.86e-01** | -1.86e-01 | **-7.86e-01** | -1.75e-01 | **-7.41e-01** | 4.20e-02 | **7.48e-02** | <0.001 | L |
| EggHolder ‡ | **-3.20e+04** | -2.36e+04 | **-2.65e+04** | -1.88e+04 | **-2.59e+04** | -1.67e+04 | **4.36e+03** | 5.35e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 2.03e-07 | **0** | 8.62e-05 | **0** | 4.69e-04 | **0** | <0.001 | L |
| Griewank ° | 1.68e-06 | **0** | 4.19e-02 | **0** | 6.16e-02 | **1.60e-03** | 6.49e-02 | **4.37e-03** | <0.001 | L |
| Infinity ° | 4.94e-08 | **0** | 3.23e-07 | **0** | 5.60e-07 | **0** | 5.87e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 1.00e+04 | 0 | 3.51e+04 | 1.57e-08 | 1.000 | T |
| LennardJones ‡ | -4.29e+01 | -4.48e+01 | -3.45e+01 | -3.55e+01 | -3.39e+01 | -3.37e+01 | 5.01e+00 | 8.26e+00 | 1.000 | T |
| Levy03 | **3.66e-07** | 5.38e-05 | **1.17e-04** | 1.30e-01 | **6.36e-02** | 1.45e-01 | **2.36e-01** | 9.75e-02 | 0.003 | W |
| Mishra01 | **0** | 3.40e-01 | **0** | 7.06e-01 | **0** | 4.74e+00 | **0** | 6.36e+00 | <0.001 | W |
| Mishra02 | **1.17e-07** | 4.83e-01 | **1.17e-07** | 1.19e+00 | **1.17e-07** | 6.92e+00 | **0** | 9.47e+00 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.02e-08 | 7.94e-08 | 1.99e-07 | 2.83e-07 | 4.21e-07 | 4.17e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 3.82e+03 | **3.22e+03** | 4.74e+03 | **4.31e+03** | 4.61e+03 | **4.22e+03** | 2.44e+02 | **4.30e+02** | 0.002 | L |
| Parsopoulos ‡ | 3.75e-33 | 2.20e-11 | 1.87e-32 | 3.92e-08 | 4.12e-06 | 1.83e-05 | 1.54e-05 | 4.55e-05 | 0.629 | T |
| Qing | **2.20e-01** | 4.25e+02 | **4.44e+00** | 2.81e+03 | **4.50e+01** | 3.40e+03 | **1.36e+02** | 2.15e+03 | <0.001 | W |
| Quintic | **2.01e-01** | 5.05e+00 | **7.97e+00** | 2.42e+01 | **9.85e+00** | 2.41e+01 | **1.13e+01** | 1.18e+01 | 0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.24e+04 | **-2.28e+04** | -5.97e+03 | **-2.28e+04** | -6.59e+03 | **1.94e+02** | 1.93e+03 | <0.001 | W |
| Salomon ° | 8.00e-01 | **3.00e-01** | 1.90e+00 | **3.00e-01** | 2.23e+00 | **3.13e-01** | 1.14e+00 | **3.46e-02** | <0.001 | L |
| YaoLiu04 ° | 1.43e+00 | **1.94e-03** | 2.71e+00 | **6.77e-03** | 2.63e+00 | **9.39e-03** | 4.92e-01 | **8.82e-03** | <0.001 | L |
| Zacharov ° | 2.97e+01 | **1.68e-02** | 1.03e+02 | **1.28e-01** | 9.95e+01 | **1.34e-01** | 3.93e+01 | **7.74e-02** | <0.001 | L |
| ZeroSum ° | 1.07e+00 | 1.12e+00 | 1.39e+00 | 1.63e+00 | 1.47e+00 | 1.65e+00 | 3.26e-01 | 2.86e-01 | 0.427 | T |

**Table A146. Unshifted mathematical functions, D = 50, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 2.43e+00 | **0** | 7.43e+00 | **0** | 7.60e+00 | **0** | 2.55e+00 | **0** | <0.001 | L |
| Alpine01 ° | 4.91e-04 | 8.26e-04 | 8.11e-03 | 5.70e-03 | 2.32e-01 | 5.53e-03 | 5.60e-01 | 1.73e-03 | 0.223 | T |
| Alpine02 ‡ | -4.90e+18 | -3.31e+19 | -3.93e+17 | -2.03e+17 | -1.25e+18 | -2.15e+18 | 1.48e+18 | 6.24e+18 | 1.000 | T |
| Brown ° | 1.06e-07 | **0** | 1.63e-06 | **0** | 4.28e-05 | **0** | 2.03e-04 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 2.08e-08 | **0** | 1.02e-05 | **0** | 4.34e-05 | **0** | 0.004 | L |
| Cigar ° | 3.22e+00 | **0** | 4.02e+02 | **0** | 2.82e+04 | **0** | 8.54e+04 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.93e-01 | **0** | 1.11e+00 | **0** | 1.09e+00 | **0** | 4.25e-01 | <0.001 | W |
| Csendes ° | 0 | **0** | 6.47e-07 | **0** | 7.21e-07 | **0** | 5.94e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.47e-01 | **3.47e-01** | 3.93e-01 | **3.45e-01** | 4.30e-01 | **6.51e-03** | 9.05e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 2.51e+00 | **6.27e-01** | 5.64e+00 | **1.41e+00** | 5.46e+00 | **1.67e+00** | 1.72e+00 | **8.01e-01** | <0.001 | L |
| DixonPrice | 1.19e+00 | **6.67e-01** | 7.43e+00 | **6.67e-01** | 7.54e+00 | **6.67e-01** | 3.95e+00 | **2.38e-05** | <0.001 | L |
| DropWave ° | -2.89e-01 | **-7.86e-01** | -1.53e-01 | **-7.86e-01** | -1.55e-01 | **-7.41e-01** | 5.01e-02 | **7.48e-02** | <0.001 | L |
| EggHolder ‡ | **-3.18e+04** | -2.43e+04 | **-2.74e+04** | -1.84e+04 | **-2.70e+04** | -1.67e+04 | **3.61e+03** | 4.76e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 2.04e-08 | **0** | 4.17e-07 | **0** | 1.21e-06 | **0** | 0.005 | L |
| Griewank ° | 3.18e-08 | **0** | 4.30e-02 | **0** | 6.64e-02 | **1.35e-03** | 8.13e-02 | **4.19e-03** | <0.001 | L |
| Infinity ° | 0 | **0** | 6.47e-07 | **0** | 7.21e-07 | **0** | 5.94e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 7.68e+03 | 0 | 2.56e+04 | 0 | 0.870 | T |
| LennardJones ‡ | -4.34e+01 | -4.67e+01 | -3.41e+01 | -3.71e+01 | -3.37e+01 | -3.47e+01 | 4.62e+00 | 9.98e+00 | 1.000 | T |
| Levy03 | 5.75e-08 | 5.41e-05 | 8.52e-06 | 1.30e-01 | 1.21e-01 | 1.47e-01 | 3.13e-01 | 7.84e-02 | 0.137 | T |
| Mishra01 | **0** | 3.19e-01 | **0** | 5.62e-01 | **0** | 4.87e+00 | **0** | 1.39e+01 | <0.001 | W |
| Mishra02 | **1.17e-07** | 3.54e-01 | **1.17e-07** | 1.18e+00 | **1.17e-07** | 7.63e+00 | **0** | 1.60e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.98e-08 | 4.50e-08 | 3.05e-07 | 2.01e-07 | 6.94e-07 | 3.59e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 4.03e+03 | **0** | 4.49e+03 | **3.71e+03** | 4.52e+03 | **3.18e+03** | 3.22e+02 | **1.53e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 8.06e-12 | **3.75e-33** | 3.85e-09 | **5.83e-06** | 9.43e-06 | **2.35e-05** | 3.67e-05 | 0.001 | W |
| Qing | **3.63e-03** | 1.01e+03 | **2.56e-01** | 3.19e+03 | **1.36e+00** | 3.56e+03 | **5.03e+00** | 1.76e+03 | <0.001 | W |
| Quintic | **4.03e-02** | 5.49e+00 | **1.38e+00** | 2.39e+01 | **3.83e+00** | 2.19e+01 | **4.83e+00** | 1.06e+01 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.23e+04 | **-2.28e+04** | -6.03e+03 | **-2.27e+04** | -6.54e+03 | **2.25e+02** | 1.73e+03 | <0.001 | W |
| Salomon ° | 1.00e+00 | **2.00e-01** | 2.35e+00 | **3.00e-01** | 2.33e+00 | **2.93e-01** | 8.17e-01 | **4.50e-02** | <0.001 | L |
| YaoLiu04 ° | 1.72e+00 | **3.41e-04** | 2.73e+00 | **2.61e-03** | 2.74e+00 | **4.14e-03** | 5.24e-01 | **3.70e-03** | <0.001 | L |
| Zacharov ° | 3.33e+01 | **7.19e-03** | 9.92e+01 | **3.08e-02** | 9.88e+01 | **3.60e-02** | 3.97e+01 | **2.43e-02** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.12e+00 | **1.06e+00** | 1.59e+00 | **1.10e+00** | 1.62e+00 | **1.12e-01** | 3.17e-01 | <0.001 | W |

**Table A147. Unshifted mathematical functions, D = 50, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 4.42e+00 | **0** | 1.04e+01 | **0** | 9.59e+00 | **0** | 2.76e+00 | **0** | <0.001 | L |
| Alpine01 ° | **2.97e-06** | 8.01e-05 | **3.77e-04** | 2.71e-03 | **3.49e-03** | 2.82e-03 | **1.03e-02** | 1.72e-03 | 0.033 | W |
| Alpine02 ‡ | -4.90e+18 | -2.75e+19 | -2.33e+17 | -2.29e+17 | -6.77e+17 | -1.81e+18 | 1.15e+18 | 5.01e+18 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 4.33e-07 | 0 | 2.15e-06 | 0 | 0.305 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 6.50e-05 | **0** | 2.68e-01 | **0** | 3.74e+00 | **0** | 1.34e+01 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.97e-01 | **0** | 1.10e+00 | **0** | 1.12e+00 | **0** | 6.36e-01 | <0.001 | W |
| Csendes ° | 7.34e-08 | **0** | 7.25e-07 | **0** | 8.51e-07 | **0** | 5.73e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.41e-01** | 3.27e-01 | **3.54e-01** | 3.74e-01 | **3.51e-01** | 3.91e-01 | **5.55e-03** | 6.15e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 3.92e+00 | **6.27e-01** | 5.64e+00 | **1.41e+00** | 6.39e+00 | **1.67e+00** | 1.72e+00 | **8.01e-01** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 6.17e+00 | **6.67e-01** | 5.76e+00 | **6.67e-01** | 3.60e+00 | **9.02e-05** | <0.001 | L |
| DropWave ° | -1.86e-01 | **-7.86e-01** | -9.21e-02 | **-7.86e-01** | -9.73e-02 | **-7.75e-01** | 3.23e-02 | **4.22e-02** | <0.001 | L |
| EggHolder ‡ | **-3.27e+04** | -2.25e+04 | **-2.65e+04** | -1.89e+04 | **-2.68e+04** | -1.81e+04 | **2.12e+03** | 3.49e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 3.13e-08 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 6.49e-02 | **0** | 6.81e-02 | **2.20e-03** | 6.71e-02 | **5.93e-03** | <0.001 | L |
| Infinity ° | 7.34e-08 | **0** | 7.25e-07 | **0** | 8.51e-07 | **0** | 5.73e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | 0 | 0 | 0 | 4.10e+07 | 0 | 2.24e+08 | 0 | 0.141 | T |
| LennardJones ‡ | -5.07e+01 | -5.00e+01 | -3.79e+01 | -4.11e+01 | -3.83e+01 | -3.99e+01 | 5.70e+00 | 5.59e+00 | 1.000 | T |
| Levy03 | 0 | 2.00e-05 | 0 | 1.91e-01 | 4.78e-01 | 2.03e-01 | 1.37e+00 | 1.42e-01 | 1.000 | T |
| Mishra01 | **0** | 2.61e-01 | **0** | 3.47e-01 | **0** | 3.42e+01 | **0** | 1.42e+02 | <0.001 | W |
| Mishra02 | **1.17e-07** | 2.49e-01 | **1.17e-07** | 1.88e+00 | **1.17e-07** | 1.29e+01 | **0** | 3.38e+01 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 1.74e-08 | 2.06e-08 | 1.11e-07 | 1.07e-07 | 2.29e-07 | 2.75e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 2.05e+03 | **0** | 3.78e+03 | **0** | 3.78e+03 | **0** | 7.79e+02 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.40e-11 | **1.87e-32** | 1.15e-08 | **3.29e-07** | 7.45e-06 | **1.72e-06** | 1.88e-05 | 0.002 | W |
| Qing | **9.99e-07** | 9.74e+02 | **1.34e-04** | 3.04e+03 | **9.59e-03** | 3.31e+03 | **4.59e-02** | 1.60e+03 | <0.001 | W |
| Quintic | **7.89e-04** | 7.26e-01 | **1.01e-01** | 1.73e+01 | **1.17e+00** | 2.28e+01 | **2.57e+00** | 1.83e+01 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.25e+04 | **-2.28e+04** | -6.21e+03 | **-2.27e+04** | -6.96e+03 | **2.48e+02** | 2.18e+03 | <0.001 | W |
| Salomon ° | 2.00e+00 | **2.00e-01** | 3.30e+00 | **3.00e-01** | 3.55e+00 | **2.70e-01** | 1.25e+00 | **4.66e-02** | <0.001 | L |
| YaoLiu04 ° | 1.89e+00 | **4.71e-06** | 3.02e+00 | **2.12e-05** | 2.95e+00 | **6.36e-05** | 4.19e-01 | **1.26e-04** | <0.001 | L |
| Zacharov ° | 6.07e+01 | **1.36e-05** | 1.53e+02 | **1.07e-04** | 1.58e+02 | **1.92e-04** | 7.04e+01 | **2.20e-04** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.50e+00 | **3.00e-01** | 1.52e+00 | **4.67e-01** | 2.90e-01 | <0.001 | W |

**Table A148. Unshifted mathematical functions, D = 50, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 3.40e+00 | **0** | 1.28e+01 | **0** | 1.19e+01 | **0** | 3.31e+00 | **0** | <0.001 | L |
| Alpine01 ° | 3.59e-08 | 0 | 1.53e-05 | 7.48e-05 | 1.31e-03 | 7.86e-04 | 4.65e-03 | 1.18e-03 | 1.000 | T |
| Alpine02 ‡ | -3.77e+18 | -1.33e+19 | -1.77e+17 | -1.25e+17 | -4.78e+17 | -1.59e+18 | 7.50e+17 | 3.26e+18 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 4.17e-08 | **0** | 2.67e-04 | **0** | 5.69e-03 | **0** | 1.81e-02 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.24e-01 | **0** | 1.34e+00 | **0** | 1.35e+00 | **0** | 6.89e-01 | <0.001 | W |
| Csendes ° | 1.42e-07 | **0** | 8.98e-07 | **0** | 1.03e-06 | **0** | 6.27e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.34e-01** | 3.34e-01 | **3.54e-01** | 3.82e-01 | **3.51e-01** | 4.00e-01 | **5.56e-03** | 6.10e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **1.80e+00** | 8.15e+00 | **2.69e+00** | 1.88e+00 | **1.84e+00** | <0.001 | L |
| DixonPrice | 6.67e-01 | **6.67e-01** | 3.07e+00 | **6.67e-01** | 3.82e+00 | **6.67e-01** | 3.28e+00 | **1.19e-05** | <0.001 | L |
| DropWave ° | -1.08e-01 | **-7.86e-01** | -6.09e-02 | **-7.86e-01** | -6.74e-02 | **-7.64e-01** | 2.00e-02 | **5.75e-02** | <0.001 | L |
| EggHolder ‡ | **-3.00e+04** | -2.29e+04 | **-2.44e+04** | -1.85e+04 | **-2.42e+04** | -1.73e+04 | **3.29e+03** | 4.40e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 9.03e-02 | **0** | 1.65e-01 | **3.92e-03** | 3.45e-01 | **7.34e-03** | <0.001 | L |
| Infinity ° | 1.42e-07 | **0** | 8.98e-07 | **0** | 1.03e-06 | **0** | 6.27e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 1.60e+04 | **0** | 7.10e+11 | **0** | 3.88e+12 | **0** | 0.006 | L |
| LennardJones ‡ | -5.27e+01 | -5.14e+01 | -3.86e+01 | -3.96e+01 | -3.90e+01 | -3.93e+01 | 8.07e+00 | 7.11e+00 | 1.000 | T |
| Levy03 | 0 | 6.25e-02 | 0 | 1.88e-01 | 5.02e-01 | 2.22e-01 | 1.06e+00 | 1.23e-01 | 1.000 | T |
| Mishra01 | **0** | 1.78e-01 | **0** | 4.86e-01 | **0** | 6.42e+01 | **0** | 1.80e+02 | <0.001 | W |
| Mishra02 | **1.17e-07** | 2.04e-01 | **1.17e-07** | 8.02e+00 | **1.17e-07** | 5.72e+01 | **0** | 1.66e+02 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.01e-08 | 5.21e-08 | 1.42e-07 | 1.76e-07 | 2.35e-07 | 2.46e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.48e+02 | **0** | 2.20e+03 | **0** | 2.42e+03 | **0** | 1.24e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 5.44e-13 | **3.37e-32** | 4.18e-09 | **7.37e-07** | 1.16e-05 | **3.98e-06** | 4.82e-05 | 0.009 | W |
| Qing | **0** | 7.36e+02 | **7.53e-08** | 3.32e+03 | **2.52e-06** | 3.64e+03 | **1.05e-05** | 1.74e+03 | <0.001 | W |
| Quintic | **4.46e-06** | 3.61e+00 | **1.21e-03** | 1.88e+01 | **5.26e-01** | 1.85e+01 | **1.89e+00** | 7.49e+00 | <0.001 | W |
| Rana ‡ | **-2.29e+04** | -1.36e+04 | **-2.26e+04** | -6.74e+03 | **-2.24e+04** | -7.10e+03 | **4.20e+02** | 1.73e+03 | <0.001 | W |
| Salomon ° | 2.10e+00 | **2.00e-01** | 6.10e+00 | **2.50e-01** | 5.77e+00 | **2.50e-01** | 2.30e+00 | **5.09e-02** | <0.001 | L |
| YaoLiu04 ° | 2.42e+00 | **0** | 3.48e+00 | **3.92e-08** | 3.40e+00 | **1.90e-07** | 6.02e-01 | **5.61e-07** | <0.001 | L |
| Zacharov ° | 1.09e+02 | **0** | 1.91e+02 | **8.99e-08** | 1.94e+02 | **1.90e-07** | 7.11e+01 | **3.23e-07** | <0.001 | L |
| ZeroSum ° | **0** | 1.19e+00 | **0** | 1.47e+00 | **0** | 1.55e+00 | **0** | 3.19e-01 | <0.001 | W |

**Table A149. Unshifted mathematical functions, D = 50, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Ackley01 ° | 1.01e+01 | **0** | 1.56e+01 | **0** | 1.51e+01 | **0** | 2.08e+00 | **0** | <0.001 | L |
| Alpine01 ° | **0** | 0 | **4.66e-07** | 3.89e-04 | **8.35e-05** | 7.06e-04 | **3.49e-04** | 8.27e-04 | 0.020 | W |
| Alpine02 ‡ | -8.47e+18 | -7.48e+18 | -1.60e+17 | -1.86e+17 | -6.06e+17 | -8.13e+17 | 1.63e+18 | 1.69e+18 | 1.000 | T |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Cigar ° | 0 | **0** | 2.65e-05 | **0** | 9.00e+00 | **0** | 4.92e+01 | **0** | <0.001 | L |
| CosineMixture | **0** | 5.31e-01 | **0** | 2.07e+00 | **0** | 2.15e+00 | **0** | 8.54e-01 | <0.001 | W |
| Csendes ° | 1.53e-07 | **0** | 1.15e-06 | **0** | 9.97e-07 | **0** | 4.95e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | 3.28e-01 | 3.12e-01 | 3.54e-01 | 3.71e-01 | 3.55e-01 | 3.79e-01 | 1.24e-02 | 4.59e-02 | 0.085 | T |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 1.00e+01 | **1.41e+00** | 9.60e+00 | **2.37e+00** | 2.43e+00 | **1.29e+00** | <0.001 | L |
| DixonPrice | 1.52e-02 | **6.67e-01** | 4.66e+00 | **6.67e-01** | 4.59e+00 | **6.67e-01** | 3.67e+00 | **2.25e-06** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-8.47e-01** | -3.52e-02 | **-7.86e-01** | -3.95e-02 | **-7.88e-01** | 1.35e-02 | **1.13e-02** | <0.001 | L |
| EggHolder ‡ | **-2.83e+04** | -2.24e+04 | **-2.39e+04** | -1.95e+04 | **-2.39e+04** | -1.83e+04 | **2.19e+03** | 3.95e+03 | <0.001 | W |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| Griewank ° | 0 | **0** | 1.15e-01 | **0** | 1.71e-01 | **1.36e-03** | 1.76e-01 | **4.19e-03** | <0.001 | L |
| Infinity ° | 1.53e-07 | **0** | 1.15e-06 | **0** | 9.97e-07 | **0** | 4.95e-07 | **0** | <0.001 | L |
| Katsuura ° | 0 | **0** | 4.96e+04 | **0** | 5.99e+13 | **0** | 3.28e+14 | **0** | <0.001 | L |
| LennardJones ‡ | -4.94e+01 | -4.88e+01 | -3.53e+01 | -4.09e+01 | -3.66e+01 | -4.08e+01 | 6.30e+00 | 4.16e+00 | 0.109 | T |
| Levy03 | 0 | 6.36e-02 | 0 | 3.41e-01 | 2.20e-01 | 3.45e-01 | 6.46e-01 | 1.89e-01 | 0.109 | T |
| Mishra01 | **0** | 2.02e-01 | **0** | 1.58e+01 | **0** | 4.85e+02 | **0** | 1.56e+03 | <0.001 | W |
| Mishra02 | **1.17e-07** | 1.29e-01 | **1.17e-07** | 4.11e+01 | **2.33e-01** | 1.51e+02 | **1.28e+00** | 2.51e+02 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.14e-08 | 5.21e-08 | 7.13e-08 | 3.63e-07 | 1.48e-07 | 8.35e-07 | 0.753 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | **0** | 2.02e+02 | **0** | 7.94e+02 | **0** | 1.30e+03 | **0** | 0.004 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.96e-11 | **1.87e-32** | 2.22e-09 | **3.46e-09** | 7.83e-06 | **1.65e-08** | 2.66e-05 | <0.001 | W |
| Qing | **0** | 1.98e+03 | **4.08e-08** | 4.93e+03 | **2.48e-04** | 4.77e+03 | **1.34e-03** | 1.87e+03 | <0.001 | W |
| Quintic | **2.27e-07** | 1.21e+01 | **2.59e-05** | 2.79e+01 | **2.50e-01** | 2.93e+01 | **1.35e+00** | 1.19e+01 | <0.001 | W |
| Rana ‡ | **-2.28e+04** | -1.33e+04 | **-2.21e+04** | -6.08e+03 | **-2.21e+04** | -6.96e+03 | **6.42e+02** | 2.07e+03 | <0.001 | W |
| Salomon ° | 4.10e+00 | **2.00e-01** | 9.55e+00 | **2.00e-01** | 9.55e+00 | **2.37e-01** | 2.37e+00 | **4.90e-02** | <0.001 | L |
| YaoLiu04 ° | 2.39e+00 | **0** | 3.66e+00 | **0** | 3.69e+00 | **0** | 6.06e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.28e+01 | **0** | 2.65e+02 | **0** | 2.60e+02 | **0** | 9.90e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.06e+00 | **0** | 1.56e+00 | **1.00e-01** | 1.51e+00 | **3.05e-01** | 2.51e-01 | <0.001 | W |

**Table A150. Unshifted mathematical functions, D = 50, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 4.52e-06 | 0 | 1.97e-05 | 0 | 0.870 | T |
| Ackley01 ° | 1.57e+01 | **0** | 1.76e+01 | **0** | 1.78e+01 | **0** | 1.14e+00 | **0** | <0.001 | L |
| Alpine01 ° | 2.14e-05 | **0** | 1.41e-03 | **0** | 1.74e-01 | **1.04e-04** | 3.66e-01 | **2.55e-04** | <0.001 | L |
| Alpine02 ‡ | -1.76e+18 | -3.58e+18 | -4.95e+16 | -2.62e+16 | -1.21e+17 | -3.01e+17 | 3.22e+17 | 8.08e+17 | 1.000 | T |
| Brown ° | 0 | **0** | 1.31e-02 | **0** | 1.33e+00 | **0** | 1.80e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 0 | **0** | 0 | **0** | 7.25e+05 | **0** | 3.14e+06 | **0** | 0.011 | L |
| Cigar ° | 6.35e-03 | **0** | 2.56e+01 | **0** | 8.29e+06 | **0** | 3.11e+07 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.01e+00 | **0** | 3.51e+00 | **0** | 3.81e+00 | **0** | 1.48e+00 | <0.001 | W |
| Csendes ° | 2.81e-07 | **0** | 1.17e-06 | **0** | 8.32e-06 | **0** | 2.66e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | 2.88e-01 | 3.30e-01 | 3.54e-01 | 3.68e-01 | 3.56e-01 | 3.74e-01 | 2.43e-02 | 2.67e-02 | 0.236 | T |
| DeflectedCorrugatedSpring | 1.00e+01 | **1.41e+00** | 1.27e+01 | **2.51e+00** | 1.44e+01 | **3.10e+00** | 2.36e+00 | **2.02e+00** | <0.001 | L |
| DixonPrice | 1.02e+00 | **6.67e-01** | 8.41e+00 | **6.67e-01** | 8.66e+01 | **6.67e-01** | 3.26e+02 | **1.30e-06** | <0.001 | L |
| DropWave ° | -3.89e-02 | **-9.36e-01** | -2.28e-02 | **-7.86e-01** | -2.33e-02 | **-7.91e-01** | 5.51e-03 | **2.75e-02** | <0.001 | L |
| EggHolder ‡ | **-2.90e+04** | -2.19e+04 | **-2.26e+04** | -1.79e+04 | **-2.26e+04** | -1.74e+04 | **2.32e+03** | 3.42e+03 | <0.001 | W |
| Exponential ° | 0 | **0** | 1.40e-05 | **0** | 7.73e-03 | **0** | 2.05e-02 | **0** | 0.001 | L |
| Griewank ° | 0 | **0** | 2.36e-01 | **0** | 3.28e-01 | **2.64e-03** | 3.16e-01 | **6.59e-03** | <0.001 | L |
| Infinity ° | 2.81e-07 | **0** | 1.17e-06 | **0** | 8.32e-06 | **0** | 2.66e-05 | **0** | <0.001 | L |
| Katsuura ° | 2.24e+04 | **0** | 1.15e+17 | **0** | 2.29e+32 | **0** | 1.24e+33 | **0** | <0.001 | L |
| LennardJones ‡ | -4.70e+01 | **-4.82e+01** | -3.15e+01 | **-4.10e+01** | -3.16e+01 | **-4.13e+01** | 6.80e+00 | **4.12e+00** | <0.001 | L |
| Levy03 | 0 | 2.54e-01 | 4.31e-03 | 6.35e-01 | 1.15e+00 | 7.02e-01 | 1.73e+00 | 2.87e-01 | 1.000 | T |
| Mishra01 | **0** | 1.35e-01 | **0** | 1.87e+02 | **9.33e-01** | 3.90e+05 | **2.42e+00** | 2.06e+06 | <0.001 | W |
| Mishra02 | **1.17e-07** | 1.41e-01 | **1.17e-07** | 2.69e+02 | **5.32e-01** | 3.90e+06 | **1.79e+00** | 2.09e+07 | <0.001 | W |
| Mishra07 ‡ | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 3.13e+113 | 3.13e+113 | 1.000 | T |
| Mishra11 ° | 0 | 0 | 0 | 0 | 1.77e-08 | 2.98e-07 | 3.67e-08 | 1.05e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 0 | **0** | 2.48e+02 | **0** | 4.60e+02 | **1.61e+02** | 8.84e+02 | **8.83e+02** | 0.002 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.65e-11 | **3.37e-32** | 3.08e-09 | **5.36e-03** | 9.17e-07 | **2.04e-02** | 2.74e-06 | 0.002 | W |
| Qing | 1.74e-05 | 2.30e+03 | 8.19e-02 | 7.31e+03 | 6.78e+06 | 7.32e+03 | 3.01e+07 | 2.39e+03 | 1.000 | T |
| Quintic | 3.33e-04 | 1.62e+01 | 5.26e-01 | 4.06e+01 | 1.57e+02 | 4.09e+01 | 5.42e+02 | 9.32e+00 | 0.128 | T |
| Rana ‡ | **-2.26e+04** | -1.26e+04 | **-2.08e+04** | -6.36e+03 | **-2.10e+04** | -7.56e+03 | **1.15e+03** | 2.39e+03 | <0.001 | W |
| Salomon ° | 1.51e+01 | **2.00e-01** | 1.87e+01 | **2.00e-01** | 1.84e+01 | **2.07e-01** | 1.72e+00 | **2.54e-02** | <0.001 | L |
| YaoLiu04 ° | 3.64e+00 | **0** | 5.38e+00 | **0** | 5.41e+00 | **0** | 7.76e-01 | **0** | <0.001 | L |
| Zacharov ° | 6.75e+01 | **0** | 2.06e+02 | **0** | 2.11e+02 | **0** | 8.76e+01 | **0** | <0.001 | L |
| ZeroSum ° | **0** | 1.19e+00 | **0** | 1.46e+00 | **1.72e-01** | 1.49e+00 | **6.21e-01** | 2.14e-01 | <0.001 | W |

**Table A151. Unshifted mathematical functions, D = 80, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.14e-03 | **6.32e-04** | 1.71e-03 | **1.39e-03** | 1.98e-03 | **1.37e-03** | 7.32e-04 | **4.61e-04** | 0.002 | L |
| Ackley01 ° | 1.36e+01 | **1.15e+01** | 1.51e+01 | **1.30e+01** | 1.50e+01 | **1.30e+01** | 7.39e-01 | **7.10e-01** | <0.001 | L |
| Alpine01 ° | **3.48e+01** | 4.08e+01 | **4.81e+01** | 5.32e+01 | **4.69e+01** | 5.30e+01 | **6.43e+00** | 6.59e+00 | 0.029 | W |
| Alpine02 ‡ | **-3.14e+25** | -4.79e+20 | **-5.38e+22** | -1.61e+17 | **-3.19e+24** | -3.97e+19 | **7.80e+24** | 1.17e+20 | <0.001 | W |
| Brown ° | 7.44e+01 | **3.56e+01** | 1.30e+02 | **5.29e+01** | 1.36e+02 | **5.40e+01** | 4.24e+01 | **1.27e+01** | <0.001 | L |
| ChungReynolds ° | 7.17e+07 | **5.68e+07** | 2.45e+08 | **1.12e+08** | 2.42e+08 | **1.11e+08** | 7.95e+07 | **3.80e+07** | <0.001 | L |
| Cigar ° | 9.71e+09 | **7.56e+09** | 1.48e+10 | **9.85e+09** | 1.45e+10 | **1.02e+10** | 2.20e+09 | **1.66e+09** | <0.001 | L |
| CosineMixture | **5.66e+00** | 2.15e+01 | **7.50e+00** | 2.56e+01 | **7.53e+00** | 2.69e+01 | **8.58e-01** | 4.37e+00 | <0.001 | W |
| Csendes ° | 2.86e-03 | **2.38e-03** | 2.32e-02 | **9.22e-03** | 2.35e-02 | **1.03e-02** | 1.05e-02 | **5.33e-03** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **5.82e-01** | 6.10e-01 | **6.38e-01** | 7.25e-01 | **6.45e-01** | 7.15e-01 | **3.69e-02** | 3.40e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **3.92e+00** | 7.68e+00 | **5.43e+00** | 7.45e+00 | **5.28e+00** | 1.56e+00 | **1.38e+00** | 0.001 | L |
| DixonPrice | 6.85e+04 | **2.63e+04** | 1.31e+05 | **7.12e+04** | 1.32e+05 | **6.97e+04** | 4.94e+04 | **1.95e+04** | <0.001 | L |
| DropWave ° | -7.86e-02 | **-1.08e-01** | -5.39e-02 | **-7.95e-02** | -5.41e-02 | **-7.91e-02** | 8.73e-03 | **1.10e-02** | <0.001 | L |
| EggHolder ‡ | **-1.57e+04** | -1.91e+04 | **-1.14e+04** | -1.04e+04 | **-1.15e+04** | -1.08e+04 | **1.26e+03** | 1.72e+03 | 0.011 | W |
| Exponential ° | 3.90e-01 | **3.14e-01** | 5.57e-01 | **4.11e-01** | 5.47e-01 | **4.04e-01** | 5.97e-02 | **5.20e-02** | <0.001 | L |
| Griewank ° | 3.76e+00 | **2.88e+00** | 4.82e+00 | **3.65e+00** | 4.86e+00 | **3.60e+00** | 5.43e-01 | **4.42e-01** | <0.001 | L |
| Infinity ° | 2.86e-03 | **2.38e-03** | 2.32e-02 | **9.22e-03** | 2.35e-02 | **1.03e-02** | 1.05e-02 | **5.33e-03** | <0.001 | L |
| Levy03 | 2.95e+01 | 2.41e+01 | 5.05e+01 | 4.46e+01 | 5.17e+01 | 4.73e+01 | 1.14e+01 | 1.48e+01 | 0.341 | T |
| Mishra01 | **8.19e+03** | 8.78e+07 | **1.54e+06** | 1.54e+12 | **2.95e+07** | 3.22e+14 | **1.29e+08** | 1.69e+15 | <0.001 | W |
| Mishra02 | **3.02e+04** | 6.74e+08 | **3.17e+06** | 1.43e+12 | **1.86e+07** | 2.43e+13 | **4.57e+07** | 7.07e+13 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 5.93e-07 | 2.06e-07 | 3.75e-06 | 3.56e-06 | 1.08e-05 | 1.48e-05 | 0.341 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.34e-08 | 0.899 | T |
| NeedleEye ° | 7.96e+03 | 8.00e+03 | 8.07e+03 | 8.09e+03 | 8.06e+03 | 8.08e+03 | 3.85e+01 | 3.24e+01 | 0.341 | T |
| Parsopoulos ‡ | 7.07e-16 | 2.39e-11 | 3.21e-07 | 1.77e-05 | 4.12e-05 | 5.97e-05 | 9.38e-05 | 1.17e-04 | 1.000 | T |
| Qing | 2.34e+09 | **1.61e+09** | 6.09e+09 | **2.74e+09** | 6.69e+09 | **3.06e+09** | 2.43e+09 | **8.30e+08** | <0.001 | L |
| Quintic | 1.34e+03 | **3.59e+02** | 2.38e+03 | **1.29e+03** | 2.72e+03 | **1.33e+03** | 1.01e+03 | **4.58e+02** | <0.001 | L |
| Rana ‡ | **-1.27e+04** | -8.21e+03 | **-1.01e+04** | -6.79e+03 | **-1.01e+04** | -6.92e+03 | **1.14e+03** | 4.55e+02 | <0.001 | W |
| Salomon ° | 1.30e+01 | **1.00e+01** | 1.48e+01 | **1.14e+01** | 1.48e+01 | **1.13e+01** | 1.13e+00 | **9.29e-01** | <0.001 | L |
| YaoLiu04 ° | 3.46e+00 | **2.78e+00** | 4.20e+00 | **3.86e+00** | 4.25e+00 | **3.88e+00** | 4.02e-01 | **4.46e-01** | 0.017 | L |
| Zacharov ° | 3.58e+02 | **2.12e+02** | 5.28e+02 | **2.97e+02** | 5.32e+02 | **3.01e+02** | 1.03e+02 | **5.20e+01** | <0.001 | L |
| ZeroSum ° | 1.24e+00 | 1.14e+00 | 1.86e+00 | 2.04e+00 | 1.95e+00 | 2.04e+00 | 6.17e-01 | 6.18e-01 | 1.000 | T |

**Table A152. Unshifted mathematical functions, D = 80, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.85e-05 | **1.23e-05** | 1.91e-04 | **2.68e-05** | 2.17e-04 | **2.72e-05** | 1.22e-04 | **1.07e-05** | <0.001 | L |
| Ackley01 ° | 9.67e+00 | **4.97e+00** | 1.16e+01 | **5.63e+00** | 1.17e+01 | **5.72e+00** | 1.23e+00 | **4.36e-01** | <0.001 | L |
| Alpine01 ° | **1.44e+01** | 1.32e+01 | **1.79e+01** | 2.04e+01 | **1.85e+01** | 2.10e+01 | **2.61e+00** | 4.55e+00 | 0.030 | W |
| Alpine02 ‡ | **-4.32e+28** | -6.89e+27 | **-1.16e+27** | -2.37e+24 | **-5.11e+27** | -3.65e+26 | **1.00e+28** | 1.38e+27 | <0.001 | W |
| Brown ° | 1.15e+01 | **1.69e+00** | 2.90e+01 | **2.87e+00** | 3.15e+01 | **3.14e+00** | 1.34e+01 | **1.05e+00** | <0.001 | L |
| ChungReynolds ° | 4.38e+06 | **1.52e+05** | 1.47e+07 | **6.34e+05** | 1.55e+07 | **6.57e+05** | 8.57e+06 | **3.20e+05** | <0.001 | L |
| Cigar ° | 1.96e+09 | **4.78e+08** | 3.72e+09 | **7.74e+08** | 3.90e+09 | **7.62e+08** | 1.13e+09 | **1.80e+08** | <0.001 | L |
| CosineMixture | **1.42e+00** | 6.98e+00 | **3.01e+00** | 1.04e+01 | **2.89e+00** | 1.05e+01 | **6.61e-01** | 2.22e+00 | <0.001 | W |
| Csendes ° | 6.48e-04 | **8.32e-06** | 1.89e-03 | **3.37e-05** | 2.19e-03 | **3.96e-05** | 1.28e-03 | **2.59e-05** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.85e-01** | 4.82e-01 | **4.40e-01** | 5.36e-01 | **4.43e-01** | 6.04e-01 | **3.40e-02** | 1.11e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **2.51e+00** | 7.58e+00 | **3.38e+00** | 1.27e+00 | **1.27e+00** | <0.001 | L |
| DixonPrice | 7.59e+03 | **8.45e+02** | 1.58e+04 | **1.31e+03** | 1.93e+04 | **1.45e+03** | 1.01e+04 | **5.26e+02** | <0.001 | L |
| DropWave ° | -1.27e-01 | **-2.30e-01** | -9.21e-02 | **-2.30e-01** | -9.27e-02 | **-2.07e-01** | 1.85e-02 | **2.76e-02** | <0.001 | L |
| EggHolder ‡ | **-2.62e+04** | -2.01e+04 | **-1.36e+04** | -1.03e+04 | **-1.50e+04** | -1.07e+04 | **4.39e+03** | 1.95e+03 | <0.001 | W |
| Exponential ° | 1.06e-01 | **1.93e-02** | 1.99e-01 | **3.90e-02** | 2.01e-01 | **3.87e-02** | 4.41e-02 | **9.01e-03** | <0.001 | L |
| Griewank ° | 1.62e+00 | **1.10e+00** | 1.94e+00 | **1.20e+00** | 1.98e+00 | **1.20e+00** | 2.31e-01 | **4.70e-02** | <0.001 | L |
| Infinity ° | 6.48e-04 | **8.32e-06** | 1.89e-03 | **3.37e-05** | 2.19e-03 | **3.96e-05** | 1.28e-03 | **2.59e-05** | <0.001 | L |
| Levy03 | 1.39e+01 | **2.75e+00** | 2.59e+01 | **6.70e+00** | 2.77e+01 | **7.11e+00** | 7.22e+00 | **2.65e+00** | <0.001 | L |
| Mishra01 | **4.27e-01** | 5.16e+02 | **8.45e-01** | 1.90e+04 | **8.91e-01** | 2.85e+06 | **3.51e-01** | 1.32e+07 | <0.001 | W |
| Mishra02 | **4.60e-01** | 1.03e+03 | **9.07e-01** | 2.21e+04 | **9.26e-01** | 3.22e+07 | **3.45e-01** | 1.71e+08 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.98e-07 | 9.84e-08 | 7.54e-07 | 4.72e-07 | 1.01e-06 | 9.77e-07 | 0.831 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.77e+03 | 7.71e+03 | 7.96e+03 | 8.00e+03 | 7.96e+03 | 7.98e+03 | 8.22e+01 | 8.92e+01 | 0.831 | T |
| Parsopoulos ‡ | 1.15e-27 | 3.18e-11 | 3.47e-21 | 2.21e-07 | 1.20e-05 | 4.31e-05 | 3.61e-05 | 1.12e-04 | 0.673 | T |
| Qing | 3.92e+08 | **1.18e+07** | 8.90e+08 | **3.26e+07** | 1.01e+09 | **3.98e+07** | 4.22e+08 | **2.34e+07** | <0.001 | L |
| Quintic | 2.72e+02 | **1.59e+02** | 3.64e+02 | **2.33e+02** | 4.01e+02 | **2.36e+02** | 1.35e+02 | **2.97e+01** | <0.001 | L |
| Rana ‡ | **-2.11e+04** | -9.46e+03 | **-1.72e+04** | -6.96e+03 | **-1.74e+04** | -7.09e+03 | **1.84e+03** | 6.58e+02 | <0.001 | W |
| Salomon ° | 6.80e+00 | **3.20e+00** | 9.00e+00 | **3.70e+00** | 8.98e+00 | **3.77e+00** | 1.02e+00 | **3.68e-01** | <0.001 | L |
| YaoLiu04 ° | 2.87e+00 | **2.10e+00** | 3.67e+00 | **2.73e+00** | 3.76e+00 | **2.81e+00** | 4.85e-01 | **4.50e-01** | <0.001 | L |
| Zacharov ° | 2.96e+02 | **6.74e+01** | 4.30e+02 | **1.25e+02** | 4.54e+02 | **1.25e+02** | 8.84e+01 | **2.26e+01** | <0.001 | L |
| ZeroSum ° | 1.10e+00 | 1.13e+00 | 1.97e+00 | 2.08e+00 | 2.11e+00 | 1.92e+00 | 7.77e-01 | 4.72e-01 | 1.000 | T |

**Table A153. Unshifted mathematical functions, D = 80, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.63e-06 | **7.02e-07** | 2.41e-05 | **1.42e-06** | 3.37e-05 | **1.69e-06** | 3.18e-05 | **8.47e-07** | <0.001 | L |
| Ackley01 ° | 7.02e+00 | **1.50e+00** | 9.89e+00 | **2.50e+00** | 1.02e+01 | **2.40e+00** | 1.49e+00 | **4.56e-01** | <0.001 | L |
| Alpine01 ° | 5.45e+00 | **1.47e+00** | 1.09e+01 | **4.24e+00** | 1.07e+01 | **4.47e+00** | 2.02e+00 | **1.80e+00** | <0.001 | L |
| Alpine02 ‡ | **-6.02e+29** | -1.14e+28 | **-1.65e+28** | -5.35e+25 | **-4.92e+28** | -5.59e+26 | **1.11e+29** | 2.08e+27 | <0.001 | W |
| Brown ° | 3.25e+00 | **2.26e-02** | 9.34e+00 | **5.40e-02** | 9.84e+00 | **5.27e-02** | 3.76e+00 | **1.84e-02** | <0.001 | L |
| ChungReynolds ° | 9.13e+04 | **7.76e+01** | 1.07e+06 | **1.67e+02** | 1.58e+06 | **1.92e+02** | 1.72e+06 | **8.53e+01** | <0.001 | L |
| Cigar ° | 3.25e+08 | **6.51e+06** | 1.10e+09 | **1.06e+07** | 1.22e+09 | **1.18e+07** | 4.90e+08 | **4.04e+06** | <0.001 | L |
| CosineMixture | **9.96e-02** | 3.55e+00 | **1.21e+00** | 7.77e+00 | **1.31e+00** | 8.18e+00 | **7.80e-01** | 4.30e+00 | <0.001 | W |
| Csendes ° | 2.41e-05 | **0** | 1.49e-04 | **0** | 2.11e-04 | **1.79e-08** | 2.41e-04 | **2.35e-08** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.45e-01** | 4.15e-01 | **3.56e-01** | 4.80e-01 | **3.61e-01** | 5.42e-01 | **1.48e-02** | 1.17e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 5.64e+00 | **1.41e+00** | 7.68e+00 | **2.51e+00** | 8.13e+00 | **3.44e+00** | 1.70e+00 | **1.68e+00** | <0.001 | L |
| DixonPrice | 8.01e+02 | **1.25e+01** | 3.69e+03 | **2.85e+01** | 3.97e+03 | **3.07e+01** | 2.01e+03 | **1.20e+01** | <0.001 | L |
| DropWave ° | -1.27e-01 | **-4.78e-01** | -7.95e-02 | **-3.69e-01** | -8.11e-02 | **-3.72e-01** | 1.56e-02 | **3.60e-02** | <0.001 | L |
| EggHolder ‡ | -3.73e+04 | -2.88e+04 | -1.73e+04 | -1.18e+04 | -2.09e+04 | -1.53e+04 | 9.05e+03 | 6.63e+03 | 0.079 | T |
| Exponential ° | 3.59e-02 | **4.40e-04** | 6.21e-02 | **6.45e-04** | 7.38e-02 | **6.79e-04** | 3.20e-02 | **1.39e-04** | <0.001 | L |
| Griewank ° | 1.10e+00 | **1.64e-01** | 1.32e+00 | **2.13e-01** | 1.33e+00 | **2.32e-01** | 1.58e-01 | **5.54e-02** | <0.001 | L |
| Infinity ° | 2.41e-05 | **0** | 1.49e-04 | **0** | 2.11e-04 | **1.79e-08** | 2.41e-04 | **2.35e-08** | <0.001 | L |
| Levy03 | 5.82e+00 | **7.76e-01** | 1.45e+01 | **1.38e+00** | 1.68e+01 | **1.56e+00** | 5.74e+00 | **6.40e-01** | <0.001 | L |
| Mishra01 | **2.14e-03** | 1.69e+01 | **1.18e-02** | 5.37e+02 | **1.17e-02** | 4.35e+03 | **6.86e-03** | 1.04e+04 | <0.001 | W |
| Mishra02 | **3.25e-03** | 3.70e+01 | **1.65e-02** | 9.80e+02 | **2.06e-02** | 4.42e+04 | **1.33e-02** | 2.00e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 1.74e-08 | 1.24e-07 | 1.29e-07 | 1.09e-06 | 2.56e-07 | 2.73e-06 | 0.160 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.71e+03 | 7.65e+03 | 7.93e+03 | 7.85e+03 | 7.91e+03 | 7.86e+03 | 1.01e+02 | 1.05e+02 | 0.164 | T |
| Parsopoulos ‡ | **3.75e-33** | 3.05e-11 | **1.59e-31** | 8.23e-08 | **2.10e-05** | 4.52e-05 | **5.89e-05** | 9.20e-05 | 0.028 | W |
| Qing | 5.20e+07 | **1.20e+04** | 1.19e+08 | **2.76e+04** | 1.53e+08 | **2.76e+04** | 8.30e+07 | **7.84e+03** | <0.001 | L |
| Quintic | 1.29e+02 | 1.47e+02 | 1.64e+02 | 1.92e+02 | 1.83e+02 | 1.96e+02 | 7.59e+01 | 2.57e+01 | 0.164 | T |
| Rana ‡ | **-3.68e+04** | -1.52e+04 | **-3.12e+04** | -7.07e+03 | **-3.07e+04** | -8.08e+03 | **3.73e+03** | 2.76e+03 | <0.001 | W |
| Salomon ° | 4.90e+00 | **1.00e+00** | 6.00e+00 | **1.20e+00** | 6.17e+00 | **1.16e+00** | 8.63e-01 | **8.50e-02** | <0.001 | L |
| YaoLiu04 ° | 2.97e+00 | **1.30e+00** | 3.83e+00 | **1.90e+00** | 3.78e+00 | **1.89e+00** | 3.91e-01 | **3.95e-01** | <0.001 | L |
| Zacharov ° | 2.89e+02 | **4.15e+01** | 4.57e+02 | **6.60e+01** | 4.77e+02 | **6.69e+01** | 1.09e+02 | **1.79e+01** | <0.001 | L |
| ZeroSum ° | 1.14e+00 | **1.12e+00** | 2.70e+00 | **1.84e+00** | 2.55e+00 | **1.85e+00** | 8.19e-01 | **4.34e-01** | <0.001 | L |

**Table A154. Unshifted mathematical functions, D = 80, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 4.87e-08 | **9.54e-08** | 2.68e-06 | **2.21e-07** | 7.97e-06 | **2.32e-07** | 1.35e-05 | **1.16e-07** | <0.001 | L |
| Ackley01 ° | 6.41e+00 | **7.30e-03** | 1.05e+01 | **1.31e-02** | 1.06e+01 | **1.33e-02** | 1.88e+00 | **2.23e-03** | <0.001 | L |
| Alpine01 ° | 2.02e+00 | **3.10e-02** | 4.53e+00 | **4.21e-02** | 4.58e+00 | **2.05e-01** | 1.80e+00 | **4.42e-01** | <0.001 | L |
| Alpine02 ‡ | **-4.14e+29** | -1.50e+29 | **-1.09e+28** | -4.16e+26 | **-3.40e+28** | -9.26e+27 | **7.63e+28** | 2.86e+28 | 0.003 | W |
| Brown ° | 5.94e-01 | **9.07e-06** | 2.48e+00 | **2.56e-05** | 4.36e+00 | **2.98e-05** | 4.93e+00 | **1.49e-05** | <0.001 | L |
| ChungReynolds ° | 4.84e+03 | **1.75e-05** | 1.17e+05 | **9.17e-05** | 3.01e+05 | **9.83e-05** | 4.62e+05 | **5.76e-05** | <0.001 | L |
| Cigar ° | 6.18e+07 | **3.67e+03** | 2.26e+08 | **7.10e+03** | 3.49e+08 | **7.93e+03** | 3.58e+08 | **3.63e+03** | <0.001 | L |
| CosineMixture | **0** | 2.83e+00 | **3.34e-01** | 5.36e+00 | **3.98e-01** | 5.31e+00 | **4.73e-01** | 1.25e+00 | <0.001 | W |
| Csendes ° | 1.70e-06 | **0** | 1.11e-05 | **0** | 1.55e-05 | **0** | 1.66e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.36e-01** | 3.86e-01 | **3.48e-01** | 4.33e-01 | **3.48e-01** | 4.59e-01 | **3.88e-03** | 8.06e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 7.68e+00 | **3.92e+00** | 8.78e+00 | **4.27e+00** | 1.37e+00 | **1.91e+00** | <0.001 | L |
| DixonPrice | 1.54e+02 | **6.83e-01** | 4.79e+02 | **7.21e-01** | 6.64e+02 | **7.94e-01** | 6.24e+02 | **1.50e-01** | <0.001 | L |
| DropWave ° | -1.08e-01 | **-6.19e-01** | -7.44e-02 | **-4.78e-01** | -7.31e-02 | **-5.06e-01** | 1.84e-02 | **5.77e-02** | <0.001 | L |
| EggHolder ‡ | **-4.26e+04** | -2.86e+04 | **-3.41e+04** | -1.16e+04 | **-3.15e+04** | -1.71e+04 | **9.46e+03** | 7.84e+03 | <0.001 | W |
| Exponential ° | 3.06e-03 | **2.09e-07** | 2.21e-02 | **4.79e-07** | 2.65e-02 | **4.74e-07** | 1.76e-02 | **1.47e-07** | <0.001 | L |
| Griewank ° | 5.80e-01 | **1.01e-04** | 1.05e+00 | **1.52e-04** | 1.04e+00 | **1.70e-03** | 1.79e-01 | **5.86e-03** | <0.001 | L |
| Infinity ° | 1.70e-06 | **0** | 1.11e-05 | **0** | 1.55e-05 | **0** | 1.66e-05 | **0** | <0.001 | L |
| Levy03 | 7.17e-01 | **3.66e-01** | 8.70e+00 | **8.54e-01** | 8.58e+00 | **8.96e-01** | 4.07e+00 | **2.79e-01** | <0.001 | L |
| Mishra01 | **1.73e-06** | 5.01e+00 | **8.02e-06** | 3.33e+02 | **1.07e-05** | 6.13e+03 | **9.49e-06** | 2.36e+04 | <0.001 | W |
| Mishra02 | **6.70e-07** | 1.06e+01 | **1.17e-05** | 3.84e+02 | **1.93e-05** | 8.74e+05 | **1.97e-05** | 4.75e+06 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 8.99e-08 | 6.24e-08 | 6.36e-07 | 1.10e-07 | 1.74e-06 | 1.29e-07 | 0.242 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.40e+03 | **7.41e+03** | 7.82e+03 | **7.61e+03** | 7.80e+03 | **7.65e+03** | 1.22e+02 | **1.59e+02** | 0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 2.17e-12 | 2.62e-32 | 5.74e-08 | 5.88e-06 | 2.45e-05 | 1.95e-05 | 6.67e-05 | 0.155 | T |
| Qing | 9.83e+05 | **8.89e+03** | 7.01e+06 | **2.40e+04** | 1.41e+07 | **2.43e+04** | 2.13e+07 | **6.71e+03** | <0.001 | L |
| Quintic | **7.28e+01** | 9.32e+01 | **1.07e+02** | 1.50e+02 | **1.09e+02** | 1.45e+02 | **2.76e+01** | 2.55e+01 | <0.001 | W |
| Rana ‡ | **-3.69e+04** | -1.59e+04 | **-3.67e+04** | -7.21e+03 | **-3.67e+04** | -7.69e+03 | **1.13e+02** | 1.75e+03 | <0.001 | W |
| Salomon ° | 3.80e+00 | **4.00e-01** | 5.65e+00 | **6.00e-01** | 5.78e+00 | **5.57e-01** | 1.24e+00 | **6.79e-02** | <0.001 | L |
| YaoLiu04 ° | 3.01e+00 | **4.72e-01** | 3.83e+00 | **9.32e-01** | 3.80e+00 | **9.84e-01** | 3.40e-01 | **3.76e-01** | <0.001 | L |
| Zacharov ° | 3.02e+02 | **1.45e+01** | 4.21e+02 | **3.10e+01** | 4.29e+02 | **3.29e+01** | 6.95e+01 | **1.15e+01** | <0.001 | L |
| ZeroSum ° | 1.40e+00 | **1.18e+00** | 2.47e+00 | **1.97e+00** | 2.59e+00 | **1.91e+00** | 7.59e-01 | **4.62e-01** | 0.006 | L |

**Table A155. Unshifted mathematical functions, D = 80, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 5.52e-08 | **1.75e-08** | 8.87e-07 | **2.77e-08** | 3.81e-06 | **2.42e-08** | 0.021 | L |
| Ackley01 ° | 7.32e+00 | **1.12e-05** | 1.13e+01 | **2.01e-05** | 1.16e+01 | **2.03e-05** | 1.98e+00 | **4.05e-06** | <0.001 | L |
| Alpine01 ° | 4.27e-01 | **9.87e-03** | 2.41e+00 | **1.36e-02** | 2.99e+00 | **1.45e-02** | 2.05e+00 | **3.64e-03** | <0.001 | L |
| Alpine02 ‡ | **-3.21e+29** | -5.20e+29 | **-9.04e+27** | -1.51e+26 | **-3.42e+28** | -1.96e+28 | **6.39e+28** | 9.48e+28 | <0.001 | W |
| Brown ° | 2.22e-02 | **0** | 6.84e-01 | **0** | 1.65e+00 | **0** | 2.56e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 5.55e+00 | **0** | 8.14e+02 | **0** | 1.36e+05 | **0** | 4.48e+05 | **0** | <0.001 | L |
| Cigar ° | 1.36e+06 | **6.78e-03** | 4.19e+07 | **1.60e-02** | 1.44e+08 | **1.69e-02** | 2.35e+08 | **6.52e-03** | <0.001 | L |
| CosineMixture | **0** | 3.28e+00 | **0** | 6.08e+00 | **1.30e-02** | 6.17e+00 | **4.64e-02** | 1.58e+00 | <0.001 | W |
| Csendes ° | 6.55e-07 | **0** | 1.57e-06 | **0** | 1.78e-06 | **0** | 9.73e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 3.56e-01 | **3.48e-01** | 4.22e-01 | **3.49e-01** | 4.27e-01 | **4.01e-03** | 4.15e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.00e+01 | **3.92e+00** | 9.93e+00 | **4.88e+00** | 1.73e+00 | **2.41e+00** | <0.001 | L |
| DixonPrice | 6.55e+01 | **6.67e-01** | 1.87e+02 | **6.67e-01** | 4.27e+02 | **6.67e-01** | 5.62e+02 | **1.47e-03** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-6.19e-01** | -5.39e-02 | **-6.19e-01** | -5.79e-02 | **-5.91e-01** | 1.12e-02 | **5.77e-02** | <0.001 | L |
| EggHolder ‡ | **-4.28e+04** | -3.12e+04 | **-3.76e+04** | -2.73e+04 | **-3.65e+04** | -2.22e+04 | **5.42e+03** | 8.30e+03 | <0.001 | W |
| Exponential ° | 1.74e-04 | **0** | 3.24e-03 | **0** | 1.09e-02 | **0** | 1.71e-02 | **0** | <0.001 | L |
| Griewank ° | 1.33e-01 | **0** | 5.42e-01 | **0** | 5.92e-01 | **3.69e-03** | 3.02e-01 | **1.32e-02** | <0.001 | L |
| Infinity ° | 6.55e-07 | **0** | 1.57e-06 | **0** | 1.78e-06 | **0** | 9.73e-07 | **0** | <0.001 | L |
| Levy03 | 4.13e-02 | **2.39e-01** | 2.88e+00 | **7.86e-01** | 3.87e+00 | **7.53e-01** | 3.74e+00 | **2.20e-01** | <0.001 | L |
| Mishra01 | **0** | 5.12e+00 | **0** | 1.95e+02 | **0** | 4.38e+03 | **0** | 1.46e+04 | <0.001 | W |
| Mishra02 | **1.88e-07** | 6.44e+00 | **1.89e-07** | 4.34e+02 | **1.88e-07** | 5.64e+03 | **0** | 1.88e+04 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 6.87e-08 | 5.78e-08 | 3.19e-07 | 3.48e-07 | 5.10e-07 | 7.66e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.24e+03 | **6.32e+03** | 7.69e+03 | **7.31e+03** | 7.69e+03 | **7.26e+03** | 2.30e+02 | **4.45e+02** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 2.72e-11 | 1.87e-32 | 7.93e-09 | 1.69e-05 | 9.88e-06 | 6.84e-05 | 4.61e-05 | 0.685 | T |
| Qing | 1.08e+04 | **1.51e+04** | 1.01e+05 | **2.86e+04** | 3.24e+05 | **2.82e+04** | 4.75e+05 | **6.43e+03** | <0.001 | L |
| Quintic | **2.52e+01** | 4.69e+01 | **5.75e+01** | 9.38e+01 | **7.20e+01** | 9.13e+01 | **4.50e+01** | 2.58e+01 | 0.030 | W |
| Rana ‡ | **-3.68e+04** | -1.69e+04 | **-3.67e+04** | -7.46e+03 | **-3.66e+04** | -8.43e+03 | **3.30e+02** | 2.91e+03 | <0.001 | W |
| Salomon ° | 2.90e+00 | **3.00e-01** | 5.85e+00 | **4.00e-01** | 6.09e+00 | **4.17e-01** | 1.77e+00 | **5.31e-02** | <0.001 | L |
| YaoLiu04 ° | 2.86e+00 | **1.44e-01** | 3.85e+00 | **3.31e-01** | 3.89e+00 | **4.14e-01** | 4.33e-01 | **2.96e-01** | <0.001 | L |
| Zacharov ° | 2.63e+02 | **6.51e+00** | 4.47e+02 | **1.02e+01** | 4.64e+02 | **1.23e+01** | 1.27e+02 | **4.64e+00** | <0.001 | L |
| ZeroSum ° | 1.00e+00 | 1.14e+00 | 1.51e+00 | 1.59e+00 | 1.66e+00 | 1.64e+00 | 5.08e-01 | 3.35e-01 | 1.000 | T |

**Table A156. Unshifted mathematical functions, D = 80, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 2.43e-08 | 1.20e-08 | 1.70e-06 | 1.42e-08 | 5.77e-06 | 0 | 0.076 | T |
| Ackley01 ° | 7.18e+00 | **5.17e-07** | 1.15e+01 | **1.14e-06** | 1.18e+01 | **1.15e-06** | 1.86e+00 | **3.16e-07** | <0.001 | L |
| Alpine01 ° | 1.54e-01 | **4.81e-03** | 2.19e+00 | **1.04e-02** | 2.28e+00 | **9.83e-03** | 1.28e+00 | **2.34e-03** | <0.001 | L |
| Alpine02 ‡ | **-2.37e+29** | -2.11e+29 | **-6.23e+27** | -2.22e+26 | **-4.52e+28** | -9.40e+27 | **6.85e+28** | 3.83e+28 | 0.002 | W |
| Brown ° | 1.77e-02 | **0** | 3.54e-01 | **0** | 1.33e+00 | **0** | 1.86e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 7.73e-01 | **0** | 7.64e+02 | **0** | 8.17e+04 | **0** | 2.47e+05 | **0** | <0.001 | L |
| Cigar ° | 2.92e+06 | **1.08e-05** | 1.23e+07 | **4.21e-05** | 7.46e+07 | **5.39e-05** | 1.39e+08 | **6.10e-05** | <0.001 | L |
| CosineMixture | **0** | 2.21e+00 | **0** | 5.78e+00 | **3.04e-02** | 5.60e+00 | **8.77e-02** | 1.60e+00 | <0.001 | W |
| Csendes ° | 3.27e-07 | **0** | 1.46e-06 | **0** | 1.61e-06 | **0** | 1.13e-06 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.59e-01 | **3.52e-01** | 4.15e-01 | **3.50e-01** | 4.41e-01 | **4.18e-03** | 7.47e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.00e+01 | **5.64e+00** | 1.10e+01 | **5.56e+00** | 2.11e+00 | **2.76e+00** | <0.001 | L |
| DixonPrice | 3.44e+01 | **6.67e-01** | 1.07e+02 | **6.67e-01** | 2.11e+02 | **6.67e-01** | 1.95e+02 | **1.61e-04** | <0.001 | L |
| DropWave ° | -7.95e-02 | **-7.86e-01** | -4.81e-02 | **-6.19e-01** | -4.82e-02 | **-5.92e-01** | 1.14e-02 | **7.08e-02** | <0.001 | L |
| EggHolder ‡ | **-4.33e+04** | -3.17e+04 | **-3.80e+04** | -1.39e+04 | **-3.69e+04** | -1.90e+04 | **6.33e+03** | 8.37e+03 | <0.001 | W |
| Exponential ° | 2.59e-05 | **0** | 2.02e-03 | **0** | 4.85e-03 | **0** | 9.21e-03 | **0** | <0.001 | L |
| Griewank ° | 6.24e-02 | **0** | 2.50e-01 | **0** | 3.79e-01 | **3.11e-03** | 3.08e-01 | **7.96e-03** | <0.001 | L |
| Infinity ° | 3.27e-07 | **0** | 1.46e-06 | **0** | 1.61e-06 | **0** | 1.13e-06 | **0** | <0.001 | L |
| Levy03 | 7.34e-03 | **4.76e-01** | 2.74e+00 | **7.74e-01** | 3.83e+00 | **7.87e-01** | 3.51e+00 | **2.38e-01** | <0.001 | L |
| Mishra01 | **0** | 2.72e+00 | **0** | 7.44e+02 | **0** | 1.39e+06 | **0** | 6.12e+06 | <0.001 | W |
| Mishra02 | **1.89e-07** | 4.06e+00 | **1.89e-07** | 6.25e+02 | **1.89e-07** | 2.07e+05 | **0** | 9.58e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 7.02e-08 | 5.09e-08 | 4.89e-07 | 1.81e-07 | 1.18e-06 | 3.00e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 6.69e+03 | **5.62e+03** | 7.63e+03 | **7.01e+03** | 7.59e+03 | **7.00e+03** | 2.52e+02 | **5.15e+02** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 9.04e-13 | 3.37e-32 | 9.84e-09 | 3.29e-06 | 2.24e-08 | 1.35e-05 | 3.05e-08 | 1.000 | T |
| Qing | 4.41e+03 | 8.29e+03 | 2.40e+04 | 2.68e+04 | 1.63e+05 | 2.66e+04 | 3.81e+05 | 7.48e+03 | 1.000 | T |
| Quintic | **2.00e+01** | 4.84e+01 | **4.70e+01** | 9.78e+01 | **5.68e+01** | 9.63e+01 | **3.09e+01** | 2.74e+01 | <0.001 | W |
| Rana ‡ | **-3.68e+04** | -1.72e+04 | **-3.67e+04** | -7.55e+03 | **-3.65e+04** | -8.33e+03 | **4.35e+02** | 2.87e+03 | <0.001 | W |
| Salomon ° | 3.10e+00 | **3.00e-01** | 6.90e+00 | **4.00e-01** | 6.39e+00 | **4.03e-01** | 1.95e+00 | **6.15e-02** | <0.001 | L |
| YaoLiu04 ° | 2.98e+00 | **5.88e-02** | 3.94e+00 | **2.27e-01** | 4.01e+00 | **2.43e-01** | 5.18e-01 | **1.18e-01** | <0.001 | L |
| Zacharov ° | 3.37e+02 | **3.51e+00** | 5.09e+02 | **8.91e+00** | 5.18e+02 | **9.24e+00** | 1.08e+02 | **4.07e+00** | <0.001 | L |
| ZeroSum ° | **1.02e+00** | 1.21e+00 | **1.11e+00** | 1.58e+00 | **1.20e+00** | 1.64e+00 | **2.52e-01** | 3.21e-01 | <0.001 | W |

**Table A157. Unshifted mathematical functions, D = 80, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 1.07e-06 | 0 | 3.53e-06 | 0 | 0.070 | T |
| Ackley01 ° | 9.72e+00 | **0** | 1.43e+01 | **0** | 1.40e+01 | **0** | 1.57e+00 | **0** | <0.001 | L |
| Alpine01 ° | 3.86e-02 | **1.42e-04** | 1.35e+00 | **4.44e-03** | 1.64e+00 | **4.18e-03** | 1.61e+00 | **1.73e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.98e+29** | -6.17e+28 | **-4.98e+27** | -1.12e+26 | **-2.06e+28** | -2.76e+27 | **4.00e+28** | 1.13e+28 | <0.001 | W |
| Brown ° | 1.98e-04 | **0** | 1.47e-02 | **0** | 3.32e-01 | **0** | 1.06e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 1.16e-03 | **0** | 3.87e-01 | **0** | 4.51e+02 | **0** | 2.28e+03 | **0** | <0.001 | L |
| Cigar ° | 5.08e+03 | **0** | 6.31e+05 | **0** | 2.49e+07 | **0** | 6.12e+07 | **0** | <0.001 | L |
| CosineMixture | **0** | 3.31e+00 | **0** | 5.89e+00 | **0** | 5.87e+00 | **0** | 1.23e+00 | <0.001 | W |
| Csendes ° | 2.44e-07 | **0** | 1.45e-06 | **0** | 1.34e-06 | **0** | 7.36e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.40e-01** | 3.61e-01 | **3.52e-01** | 4.08e-01 | **3.52e-01** | 4.21e-01 | **5.98e-03** | 6.83e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 7.68e+00 | **2.51e+00** | 1.27e+01 | **4.78e+00** | 1.17e+01 | **5.52e+00** | 2.29e+00 | **2.52e+00** | <0.001 | L |
| DixonPrice | 2.15e+01 | **6.67e-01** | 6.26e+01 | **6.67e-01** | 9.03e+01 | **6.67e-01** | 7.44e+01 | **8.92e-06** | <0.001 | L |
| DropWave ° | -6.09e-02 | **-7.86e-01** | -3.52e-02 | **-6.19e-01** | -3.62e-02 | **-6.42e-01** | 7.77e-03 | **5.75e-02** | <0.001 | L |
| EggHolder ‡ | **-4.51e+04** | -3.24e+04 | **-3.81e+04** | -2.64e+04 | **-3.85e+04** | -2.39e+04 | **2.95e+03** | 7.04e+03 | <0.001 | W |
| Exponential ° | 1.27e-06 | **0** | 9.88e-05 | **0** | 7.64e-03 | **0** | 1.96e-02 | **0** | <0.001 | L |
| Griewank ° | 3.40e-03 | **0** | 3.59e-01 | **0** | 4.22e-01 | **1.88e-03** | 2.83e-01 | **4.97e-03** | <0.001 | L |
| Infinity ° | 2.44e-07 | **0** | 1.45e-06 | **0** | 1.34e-06 | **0** | 7.36e-07 | **0** | <0.001 | L |
| Levy03 | 5.40e-04 | 4.44e-01 | 9.10e-01 | 9.61e-01 | 1.58e+00 | 1.03e+00 | 2.20e+00 | 3.61e-01 | 1.000 | T |
| Mishra01 | **0** | 4.90e+00 | **0** | 6.12e+02 | **2.33e-01** | 5.10e+04 | **1.28e+00** | 2.50e+05 | <0.001 | W |
| Mishra02 | **1.89e-07** | 1.16e+01 | **1.89e-07** | 1.78e+03 | **1.89e-07** | 6.22e+04 | **0** | 2.07e+05 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.95e-08 | 4.37e-08 | 1.29e-07 | 2.48e-07 | 2.01e-07 | 7.50e-07 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 5.89e+03 | **0** | 6.90e+03 | **0** | 6.92e+03 | **5.97e+02** | 5.60e+02 | **1.55e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 1.60e-12 | **1.87e-32** | 6.18e-09 | **2.45e-06** | 1.46e-06 | **8.97e-06** | 5.45e-06 | 0.012 | W |
| Qing | **6.55e+01** | 1.29e+04 | **3.57e+03** | 2.88e+04 | **1.78e+04** | 2.98e+04 | **4.79e+04** | 7.66e+03 | 0.011 | W |
| Quintic | **6.39e+00** | 3.86e+01 | **2.65e+01** | 7.71e+01 | **4.03e+01** | 8.05e+01 | **4.61e+01** | 2.33e+01 | 0.006 | W |
| Rana ‡ | **-3.67e+04** | -1.72e+04 | **-3.64e+04** | -7.87e+03 | **-3.62e+04** | -8.93e+03 | **5.16e+02** | 3.33e+03 | <0.001 | W |
| Salomon ° | 5.70e+00 | **3.00e-01** | 8.90e+00 | **4.00e-01** | 8.56e+00 | **3.53e-01** | 1.60e+00 | **5.07e-02** | <0.001 | L |
| YaoLiu04 ° | 3.13e+00 | **6.17e-03** | 4.28e+00 | **5.91e-02** | 4.23e+00 | **7.44e-02** | 4.51e-01 | **5.52e-02** | <0.001 | L |
| Zacharov ° | 3.34e+02 | **4.30e-01** | 5.47e+02 | **1.54e+00** | 5.88e+02 | **2.00e+00** | 1.46e+02 | **1.35e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.54e+00 | **4.00e-01** | 1.60e+00 | **4.98e-01** | 3.63e-01 | <0.001 | W |

**Table A158. Unshifted mathematical functions, D = 80, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 1.66e-06 | 0 | 6.36e-06 | 0 | 0.166 | T |
| Ackley01 ° | 1.39e+01 | **0** | 1.55e+01 | **0** | 1.56e+01 | **0** | 8.06e-01 | **0** | <0.001 | L |
| Alpine01 ° | 6.67e-03 | **0** | 1.81e-01 | **1.31e-04** | 9.27e-01 | **9.59e-04** | 1.40e+00 | **1.31e-03** | <0.001 | L |
| Alpine02 ‡ | **-3.18e+28** | -6.77e+27 | **-1.58e+27** | -4.78e+25 | **-6.86e+27** | -6.42e+26 | **1.04e+28** | 1.39e+27 | <0.001 | W |
| Brown ° | 2.13e-05 | **0** | 1.85e-03 | **0** | 5.07e-01 | **0** | 1.73e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 3.44e-06 | **0** | 9.03e-02 | **0** | 3.53e+04 | **0** | 1.21e+05 | **0** | <0.001 | L |
| Cigar ° | 1.27e+03 | **0** | 5.92e+04 | **0** | 4.79e+07 | **0** | 1.89e+08 | **0** | <0.001 | L |
| CosineMixture | **0** | 2.90e+00 | **0** | 6.24e+00 | **0** | 6.20e+00 | **0** | 1.41e+00 | <0.001 | W |
| Csendes ° | 4.70e-07 | **0** | 1.43e-06 | **0** | 1.47e-06 | **0** | 7.22e-07 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **3.36e-01** | 3.52e-01 | **3.52e-01** | 3.99e-01 | **3.52e-01** | 4.02e-01 | **7.77e-03** | 3.74e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **3.92e+00** | 1.57e+01 | **7.68e+00** | 1.50e+01 | **7.51e+00** | 3.23e+00 | **2.47e+00** | <0.001 | L |
| DixonPrice | 1.46e+01 | **6.67e-01** | 3.67e+01 | **6.67e-01** | 4.69e+01 | **6.67e-01** | 2.76e+01 | **1.61e-05** | <0.001 | L |
| DropWave ° | -3.52e-02 | **-7.86e-01** | -2.68e-02 | **-6.19e-01** | -2.69e-02 | **-6.69e-01** | 4.95e-03 | **7.75e-02** | <0.001 | L |
| EggHolder ‡ | **-4.41e+04** | -3.20e+04 | **-3.79e+04** | -2.80e+04 | **-3.77e+04** | -2.56e+04 | **2.74e+03** | 6.74e+03 | <0.001 | W |
| Exponential ° | 1.95e-08 | **0** | 9.87e-06 | **0** | 6.16e-03 | **0** | 1.99e-02 | **0** | <0.001 | L |
| Griewank ° | 4.02e-05 | **0** | 1.81e-01 | **0** | 2.24e-01 | **1.34e-03** | 2.38e-01 | **4.13e-03** | <0.001 | L |
| Infinity ° | 4.70e-07 | **0** | 1.43e-06 | **0** | 1.47e-06 | **0** | 7.22e-07 | **0** | <0.001 | L |
| Levy03 | 1.17e-05 | 5.48e-01 | 9.95e-03 | 1.02e+00 | 1.14e+00 | 1.11e+00 | 1.95e+00 | 4.26e-01 | 1.000 | T |
| Mishra01 | **0** | 1.33e+00 | **0** | 1.40e+04 | **4.67e-01** | 8.03e+06 | **1.78e+00** | 4.06e+07 | <0.001 | W |
| Mishra02 | **1.89e-07** | 8.15e+02 | **1.89e-07** | 1.99e+04 | **2.98e-01** | 2.89e+07 | **1.31e+00** | 1.51e+08 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 3.47e-08 | 1.55e-07 | 2.15e-07 | 1.48e-06 | 3.29e-07 | 5.04e-06 | 0.687 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 3.59e+03 | **0** | 5.35e+03 | **0** | 5.50e+03 | **5.21e+02** | 1.16e+03 | **1.98e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 7.78e-13 | **1.87e-32** | 4.41e-09 | **4.12e-32** | 7.41e-06 | **9.04e-32** | 2.88e-05 | <0.001 | W |
| Qing | **8.47e+00** | 1.72e+04 | **6.48e+02** | 2.89e+04 | **1.43e+04** | 2.94e+04 | **3.50e+04** | 7.29e+03 | 0.002 | W |
| Quintic | **6.33e-02** | 4.38e+01 | **1.04e+01** | 7.56e+01 | **1.73e+01** | 8.15e+01 | **2.19e+01** | 2.19e+01 | <0.001 | W |
| Rana ‡ | **-3.68e+04** | -1.82e+04 | **-3.58e+04** | -7.81e+03 | **-3.58e+04** | -9.08e+03 | **7.71e+02** | 3.26e+03 | <0.001 | W |
| Salomon ° | 8.60e+00 | **2.00e-01** | 1.18e+01 | **3.00e-01** | 1.19e+01 | **3.17e-01** | 2.19e+00 | **4.61e-02** | <0.001 | L |
| YaoLiu04 ° | 3.75e+00 | **4.00e-04** | 4.78e+00 | **5.94e-03** | 4.75e+00 | **1.30e-02** | 5.19e-01 | **1.79e-02** | <0.001 | L |
| Zacharov ° | 5.05e+02 | **2.66e-02** | 7.91e+02 | **1.23e-01** | 8.31e+02 | **1.54e-01** | 2.22e+02 | **1.19e-01** | <0.001 | L |
| ZeroSum ° | **0** | 1.04e+00 | **0** | 1.49e+00 | **1.00e-01** | 1.50e+00 | **3.05e-01** | 3.05e-01 | <0.001 | W |

**Table A159. Unshifted mathematical functions, D = 80, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | 0 | 0 | 0 | 2.31e-07 | 0 | 1.20e-06 | 0 | 0.407 | T |
| Ackley01 ° | 1.38e+01 | **0** | 1.68e+01 | **0** | 1.67e+01 | **0** | 1.11e+00 | **0** | <0.001 | L |
| Alpine01 ° | 2.20e-03 | **0** | 7.23e-02 | **9.95e-05** | 7.43e-01 | **6.28e-04** | 1.76e+00 | **1.06e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.96e+28** | -6.44e+27 | **-8.28e+26** | -9.60e+24 | **-3.31e+27** | -5.48e+26 | **5.30e+27** | 1.46e+27 | <0.001 | W |
| Brown ° | 1.52e-05 | **0** | 1.22e-03 | **0** | 3.47e-01 | **0** | 1.34e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 8.75e-08 | **0** | 2.30e-02 | **0** | 5.38e+02 | **0** | 1.72e+03 | **0** | <0.001 | L |
| Cigar ° | 1.28e+02 | **0** | 2.22e+04 | **0** | 1.46e+06 | **0** | 3.79e+06 | **0** | <0.001 | L |
| CosineMixture | **0** | 4.50e+00 | **0** | 7.58e+00 | **0** | 7.39e+00 | **0** | 1.69e+00 | <0.001 | W |
| Csendes ° | 2.47e-07 | **0** | 1.72e-06 | **0** | 9.41e-06 | **0** | 3.21e-05 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.90e-01** | 3.55e-01 | **3.52e-01** | 3.91e-01 | **3.54e-01** | 3.94e-01 | **2.01e-02** | 3.06e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **3.92e+00** | 1.90e+01 | **5.64e+00** | 1.83e+01 | **6.42e+00** | 3.65e+00 | **2.41e+00** | <0.001 | L |
| DixonPrice | 1.72e+01 | **6.67e-01** | 3.81e+01 | **6.67e-01** | 1.15e+02 | **6.67e-01** | 1.67e+02 | **3.46e-06** | <0.001 | L |
| DropWave ° | -2.47e-02 | **-7.86e-01** | -1.96e-02 | **-7.86e-01** | -1.90e-02 | **-7.14e-01** | 3.54e-03 | **8.38e-02** | <0.001 | L |
| EggHolder ‡ | **-4.39e+04** | -3.29e+04 | **-3.60e+04** | -2.54e+04 | **-3.67e+04** | -2.33e+04 | **3.32e+03** | 7.39e+03 | <0.001 | W |
| Exponential ° | 1.19e-07 | **0** | 4.92e-06 | **0** | 9.17e-04 | **0** | 4.51e-03 | **0** | <0.001 | L |
| Griewank ° | 2.72e-02 | **0** | 2.31e-01 | **0** | 3.20e-01 | **1.90e-03** | 2.72e-01 | **5.01e-03** | <0.001 | L |
| Infinity ° | 2.47e-07 | **0** | 1.72e-06 | **0** | 9.41e-06 | **0** | 3.21e-05 | **0** | <0.001 | L |
| Levy03 | 2.92e-06 | 4.46e-01 | 2.95e-03 | 1.39e+00 | 8.06e-01 | 1.43e+00 | 1.63e+00 | 5.31e-01 | 0.074 | T |
| Mishra01 | **0** | 6.87e+02 | **0** | 2.08e+06 | **4.67e-01** | 8.47e+09 | **1.78e+00** | 3.71e+10 | <0.001 | W |
| Mishra02 | **1.89e-07** | 2.07e+02 | **1.89e-07** | 7.95e+05 | **7.00e-01** | 2.75e+08 | **2.14e+00** | 1.05e+09 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | 0 | 0 | 2.66e-08 | 5.90e-08 | 7.34e-08 | 3.77e-07 | 1.12e-07 | 8.01e-07 | 0.407 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.48e+03 | **0** | 2.79e+03 | **0** | 3.55e+03 | **0** | 1.92e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.15e-12 | **1.87e-32** | 3.53e-09 | **3.52e-32** | 9.42e-06 | **9.15e-32** | 2.91e-05 | <0.001 | W |
| Qing | 8.75e+00 | 1.76e+04 | 1.77e+03 | 4.13e+04 | 4.14e+07 | 4.04e+04 | 2.03e+08 | 8.51e+03 | 0.682 | T |
| Quintic | **1.03e-01** | 5.12e+01 | **9.68e+00** | 8.59e+01 | **2.07e+01** | 8.48e+01 | **4.81e+01** | 1.71e+01 | <0.001 | W |
| Rana ‡ | **-3.66e+04** | -1.94e+04 | **-3.45e+04** | -8.11e+03 | **-3.43e+04** | -1.03e+04 | **1.30e+03** | 4.45e+03 | <0.001 | W |
| Salomon ° | 1.22e+01 | **2.00e-01** | 1.72e+01 | **3.00e-01** | 1.74e+01 | **3.00e-01** | 2.42e+00 | **5.25e-02** | <0.001 | L |
| YaoLiu04 ° | 4.18e+00 | **4.63e-07** | 5.32e+00 | **1.26e-04** | 5.39e+00 | **1.36e-03** | 6.45e-01 | **4.18e-03** | <0.001 | L |
| Zacharov ° | 4.82e+02 | **4.26e-04** | 8.51e+02 | **4.18e-03** | 8.91e+02 | **6.94e-03** | 1.90e+02 | **1.13e-02** | <0.001 | L |
| ZeroSum ° | **0** | 1.12e+00 | **0** | 1.59e+00 | **3.33e-02** | 1.67e+00 | **1.83e-01** | 3.33e-01 | <0.001 | W |

**Table A160. Unshifted mathematical functions, D = 80, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 1.73e-06 | **0** | 6.48e-05 | **0** | 1.80e-04 | **0** | <0.001 | L |
| Ackley01 ° | 1.60e+01 | **0** | 1.80e+01 | **0** | 1.79e+01 | **0** | 8.53e-01 | **0** | <0.001 | L |
| Alpine01 ° | 1.13e-02 | **0** | 2.03e+00 | **2.81e-05** | 3.20e+00 | **3.07e-04** | 3.13e+00 | **4.94e-04** | <0.001 | L |
| Alpine02 ‡ | **-1.67e+28** | -4.43e+26 | **-1.10e+26** | -1.55e+24 | **-1.39e+27** | -3.75e+25 | **3.77e+27** | 9.21e+25 | <0.001 | W |
| Brown ° | 5.15e-02 | **0** | 4.59e+00 | **0** | 1.06e+01 | **0** | 1.37e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 4.69e-02 | **0** | 2.55e+05 | **0** | 4.84e+06 | **0** | 1.04e+07 | **0** | <0.001 | L |
| Cigar ° | 5.54e+05 | **0** | 3.75e+08 | **0** | 8.92e+08 | **0** | 1.37e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 6.52e+00 | **0** | 1.05e+01 | **0** | 1.07e+01 | **0** | 2.08e+00 | <0.001 | W |
| Csendes ° | 1.04e-06 | **0** | 4.06e-04 | **0** | 1.15e-02 | **0** | 4.37e-02 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.39e-107 | 1.39e-107 | 1.000 | T |
| Deceptive | **2.99e-01** | 3.43e-01 | **3.62e-01** | 3.96e-01 | **3.61e-01** | 3.97e-01 | **3.39e-02** | 2.93e-02 | 0.001 | W |
| DeflectedCorrugatedSpring | 1.57e+01 | **2.51e+00** | 2.26e+01 | **1.27e+01** | 2.24e+01 | **1.02e+01** | 3.34e+00 | **3.96e+00** | <0.001 | L |
| DixonPrice | 5.55e+01 | **6.67e-01** | 1.51e+03 | **6.67e-01** | 2.51e+04 | **6.67e-01** | 5.75e+04 | **4.67e-07** | <0.001 | L |
| DropWave ° | -1.96e-02 | **-7.86e-01** | -1.36e-02 | **-7.86e-01** | -1.41e-02 | **-7.69e-01** | 3.16e-03 | **5.07e-02** | <0.001 | L |
| EggHolder ‡ | **-3.93e+04** | -2.99e+04 | **-3.48e+04** | -2.53e+04 | **-3.47e+04** | -2.52e+04 | **3.49e+03** | 3.49e+03 | <0.001 | W |
| Exponential ° | 1.78e-06 | **0** | 2.67e-02 | **0** | 5.61e-02 | **0** | 6.96e-02 | **0** | <0.001 | L |
| Griewank ° | 3.94e-02 | **0** | 9.94e-01 | **0** | 1.18e+00 | **2.69e-03** | 7.98e-01 | **5.59e-03** | <0.001 | L |
| Infinity ° | 1.04e-06 | **0** | 4.06e-04 | **0** | 1.15e-02 | **0** | 4.37e-02 | **0** | <0.001 | L |
| Levy03 | 1.05e-03 | **1.63e+00** | 5.13e+00 | **2.45e+00** | 6.50e+00 | **2.62e+00** | 5.88e+00 | **6.57e-01** | 0.025 | L |
| Mishra01 | **0** | 3.71e+05 | **7.00e+00** | 2.72e+10 | **3.73e+01** | 3.08e+19 | **1.14e+02** | 1.69e+20 | <0.001 | W |
| Mishra02 | **1.89e-07** | 3.77e+04 | **1.89e-07** | 2.07e+10 | **6.70e+00** | 3.83e+13 | **1.57e+01** | 1.39e+14 | <0.001 | W |
| Mishra07 ‡ | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | inf | inf | 1.000 | T |
| Mishra11 ° | **0** | 0 | **0** | 5.73e-08 | **7.64e-08** | 2.71e-02 | **2.83e-07** | 1.39e-01 | 0.012 | W |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 6.89e+02 | **0** | 1.44e+03 | **0** | 1.61e+03 | **0** | 6.71e+02 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.74e-11 | **4.87e-32** | 2.81e-09 | **5.38e-03** | 5.60e-06 | **2.04e-02** | 2.15e-05 | 0.012 | W |
| Qing | 2.21e+05 | **3.65e+04** | 5.55e+07 | **4.96e+04** | 2.10e+09 | **4.92e+04** | 4.32e+09 | **7.48e+03** | <0.001 | L |
| Quintic | 1.30e+01 | **7.41e+01** | 2.89e+02 | **1.11e+02** | 2.18e+03 | **1.14e+02** | 4.33e+03 | **2.37e+01** | 0.001 | L |
| Rana ‡ | **-3.38e+04** | -1.96e+04 | **-3.04e+04** | -7.86e+03 | **-3.06e+04** | -1.02e+04 | **1.93e+03** | 4.36e+03 | <0.001 | W |
| Salomon ° | 1.98e+01 | **2.00e-01** | 2.45e+01 | **3.00e-01** | 2.48e+01 | **2.57e-01** | 2.56e+00 | **5.04e-02** | <0.001 | L |
| YaoLiu04 ° | 5.07e+00 | **0** | 6.38e+00 | **5.83e-07** | 6.46e+00 | **6.60e-06** | 6.67e-01 | **1.88e-05** | <0.001 | L |
| Zacharov ° | 4.18e+02 | **7.23e-07** | 8.31e+02 | **4.59e-05** | 7.93e+02 | **8.22e-05** | 1.88e+02 | **8.97e-05** | <0.001 | L |
| ZeroSum ° | **0** | 1.15e+00 | **0** | 1.47e+00 | **6.67e-02** | 1.47e+00 | **2.54e-01** | 2.36e-01 | <0.001 | W |

**Table A161. Unshifted mathematical functions, D = 120, profile 10 × 5000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | **3.77e-03** | 4.97e-03 | **6.17e-03** | 9.22e-03 | **6.45e-03** | 8.88e-03 | **1.84e-03** | 2.34e-03 | 0.002 | W |
| Ackley01 ° | 1.60e+01 | **1.43e+01** | 1.71e+01 | **1.52e+01** | 1.72e+01 | **1.52e+01** | 6.85e-01 | **4.33e-01** | <0.001 | L |
| Alpine01 ° | **7.15e+01** | 8.58e+01 | **8.80e+01** | 1.01e+02 | **8.78e+01** | 1.01e+02 | **7.23e+00** | 1.02e+01 | <0.001 | W |
| Alpine02 ‡ | **-5.31e+32** | -3.44e+27 | **-1.30e+30** | -1.04e+22 | **-4.25e+31** | -1.19e+26 | **1.06e+32** | 6.27e+26 | <0.001 | W |
| Brown ° | 3.29e+02 | **1.38e+02** | 7.73e+02 | **2.19e+02** | 7.59e+02 | **2.37e+02** | 2.91e+02 | **8.73e+01** | <0.001 | L |
| ChungReynolds ° | 9.11e+08 | **5.27e+08** | 1.30e+09 | **8.30e+08** | 1.36e+09 | **8.18e+08** | 3.68e+08 | **1.80e+08** | <0.001 | L |
| Cigar ° | 2.89e+10 | **2.12e+10** | 3.62e+10 | **2.71e+10** | 3.69e+10 | **2.75e+10** | 4.34e+09 | **3.18e+09** | <0.001 | L |
| CosineMixture | **1.20e+01** | 4.33e+01 | **1.40e+01** | 5.39e+01 | **1.40e+01** | 5.23e+01 | **1.08e+00** | 3.78e+00 | <0.001 | W |
| Csendes ° | 5.46e-02 | **1.85e-02** | 1.02e-01 | **6.44e-02** | 1.12e-01 | **6.46e-02** | 4.01e-02 | **2.27e-02** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **6.36e-01** | 7.28e-01 | **7.00e-01** | 7.45e-01 | **7.01e-01** | 7.45e-01 | **3.52e-02** | 7.24e-03 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **1.00e+01** | 1.27e+01 | **1.14e+01** | 1.42e+01 | **1.21e+01** | 2.22e+00 | **1.95e+00** | <0.001 | L |
| DixonPrice | 3.19e+05 | **2.59e+05** | 8.60e+05 | **4.73e+05** | 8.23e+05 | **4.79e+05** | 2.47e+05 | **1.18e+05** | <0.001 | L |
| DropWave ° | -3.20e-02 | **-3.89e-02** | -2.46e-02 | **-3.20e-02** | -2.42e-02 | **-3.18e-02** | 2.68e-03 | **3.57e-03** | <0.001 | L |
| EggHolder ‡ | **-1.56e+04** | -1.44e+04 | **-1.33e+04** | -1.25e+04 | **-1.34e+04** | -1.26e+04 | **1.16e+03** | 9.68e+02 | 0.004 | W |
| Exponential ° | 7.46e-01 | **6.83e-01** | 8.52e-01 | **7.63e-01** | 8.49e-01 | **7.56e-01** | 3.93e-02 | **3.90e-02** | <0.001 | L |
| Griewank ° | 7.70e+00 | **6.74e+00** | 1.00e+01 | **8.20e+00** | 1.02e+01 | **8.11e+00** | 1.34e+00 | **7.96e-01** | <0.001 | L |
| Infinity ° | 5.46e-02 | **1.85e-02** | 1.02e-01 | **6.44e-02** | 1.12e-01 | **6.46e-02** | 4.01e-02 | **2.27e-02** | <0.001 | L |
| Levy03 | 9.84e+01 | 7.34e+01 | 1.15e+02 | 1.21e+02 | 1.21e+02 | 1.21e+02 | 1.56e+01 | 2.46e+01 | 1.000 | T |
| Mishra01 | **1.31e+15** | 1.01e+29 | **4.16e+19** | 1.72e+33 | **1.63e+25** | 7.66e+36 | **7.53e+25** | 2.91e+37 | <0.001 | W |
| Mishra02 | **4.10e+15** | 7.83e+29 | **1.28e+19** | 4.25e+33 | **1.81e+22** | 2.69e+35 | **6.53e+22** | 8.87e+35 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.50e-07 | 1.96e-07 | 4.97e-06 | 4.40e-06 | 1.29e-05 | 1.27e-05 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 7.47e-08 | 2.22e-03 | 3.97e-07 | 1.21e-02 | 0.828 | T |
| NeedleEye ° | 1.20e+04 | 1.21e+04 | 1.21e+04 | 1.22e+04 | 1.21e+04 | 1.22e+04 | 5.27e+01 | 5.15e+01 | 0.616 | T |
| Parsopoulos ‡ | 4.12e-15 | 5.71e-10 | 2.75e-07 | 1.57e-05 | 3.52e-05 | 5.71e-05 | 4.98e-05 | 8.08e-05 | 0.259 | T |
| Qing | 1.37e+10 | **9.12e+09** | 2.08e+10 | **1.35e+10** | 2.29e+10 | **1.35e+10** | 6.39e+09 | **2.92e+09** | <0.001 | L |
| Quintic | 4.93e+03 | **3.06e+03** | 1.47e+04 | **7.20e+03** | 1.47e+04 | **7.40e+03** | 4.94e+03 | **2.29e+03** | <0.001 | L |
| Rana ‡ | **-1.56e+04** | -1.05e+04 | **-1.25e+04** | -8.37e+03 | **-1.25e+04** | -8.32e+03 | **1.14e+03** | 6.81e+02 | <0.001 | W |
| Salomon ° | 1.87e+01 | **1.54e+01** | 2.21e+01 | **1.77e+01** | 2.19e+01 | **1.80e+01** | 1.72e+00 | **1.50e+00** | <0.001 | L |
| YaoLiu04 ° | 4.59e+00 | 4.08e+00 | 5.04e+00 | 5.19e+00 | 5.11e+00 | 5.11e+00 | 3.41e-01 | 5.29e-01 | 1.000 | T |
| Zacharov ° | 8.34e+02 | **5.62e+02** | 9.78e+02 | **6.35e+02** | 1.02e+03 | **6.60e+02** | 1.35e+02 | **7.05e+01** | <0.001 | L |
| ZeroSum ° | 1.14e+00 | 1.28e+00 | 2.26e+00 | 2.26e+00 | 2.23e+00 | 2.25e+00 | 7.17e-01 | 5.83e-01 | 1.000 | T |

**Table A162. Unshifted mathematical functions, D = 120, profile 25 × 2000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 7.16e-04 | **1.83e-04** | 1.25e-03 | **3.42e-04** | 1.38e-03 | **3.63e-04** | 5.17e-04 | **1.22e-04** | <0.001 | L |
| Ackley01 ° | 1.32e+01 | **7.50e+00** | 1.51e+01 | **8.27e+00** | 1.51e+01 | **8.30e+00** | 8.27e-01 | **4.46e-01** | <0.001 | L |
| Alpine01 ° | 3.61e+01 | 3.14e+01 | 4.75e+01 | 4.80e+01 | 4.74e+01 | 4.98e+01 | 5.38e+00 | 8.80e+00 | 1.000 | T |
| Alpine02 ‡ | **-3.44e+39** | -3.13e+36 | **-1.71e+38** | -2.22e+31 | **-6.44e+38** | -1.07e+35 | **9.56e+38** | 5.71e+35 | <0.001 | W |
| Brown ° | 1.29e+02 | **1.29e+01** | 2.20e+02 | **1.81e+01** | 2.44e+02 | **1.88e+01** | 6.99e+01 | **3.71e+00** | <0.001 | L |
| ChungReynolds ° | 1.22e+08 | **5.77e+06** | 2.48e+08 | **1.35e+07** | 2.49e+08 | **1.35e+07** | 8.18e+07 | **4.63e+06** | <0.001 | L |
| Cigar ° | 8.48e+09 | **2.47e+09** | 1.54e+10 | **3.39e+09** | 1.53e+10 | **3.52e+09** | 2.42e+09 | **6.78e+08** | <0.001 | L |
| CosineMixture | **4.83e+00** | 2.14e+01 | **6.81e+00** | 2.50e+01 | **6.91e+00** | 2.53e+01 | **9.19e-01** | 2.11e+00 | <0.001 | W |
| Csendes ° | 5.45e-03 | **1.95e-04** | 1.71e-02 | **7.32e-04** | 1.77e-02 | **8.33e-04** | 7.84e-03 | **4.01e-04** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **4.69e-01** | 5.20e-01 | **5.32e-01** | 7.51e-01 | **5.36e-01** | 7.28e-01 | **3.14e-02** | 6.42e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **5.64e+00** | 1.27e+01 | **8.85e+00** | 1.40e+01 | **9.17e+00** | 1.87e+00 | **2.07e+00** | <0.001 | L |
| DixonPrice | 7.95e+04 | **9.61e+03** | 2.01e+05 | **1.57e+04** | 1.98e+05 | **1.74e+04** | 5.70e+04 | **6.04e+03** | <0.001 | L |
| DropWave ° | -4.31e-02 | **-1.27e-01** | -3.44e-02 | **-9.21e-02** | -3.41e-02 | **-8.92e-02** | 5.38e-03 | **1.24e-02** | <0.001 | L |
| EggHolder ‡ | **-4.09e+04** | -2.95e+04 | **-1.57e+04** | -1.26e+04 | **-1.90e+04** | -1.33e+04 | **7.49e+03** | 3.23e+03 | <0.001 | W |
| Exponential ° | 3.82e-01 | **1.13e-01** | 5.71e-01 | **1.68e-01** | 5.72e-01 | **1.65e-01** | 8.25e-02 | **2.59e-02** | <0.001 | L |
| Griewank ° | 3.86e+00 | **1.60e+00** | 5.01e+00 | **1.92e+00** | 5.07e+00 | **1.90e+00** | 7.41e-01 | **1.56e-01** | <0.001 | L |
| Infinity ° | 5.45e-03 | **1.95e-04** | 1.71e-02 | **7.32e-04** | 1.77e-02 | **8.33e-04** | 7.84e-03 | **4.01e-04** | <0.001 | L |
| Levy03 | 4.17e+01 | **1.21e+01** | 7.26e+01 | **2.57e+01** | 7.23e+01 | **2.86e+01** | 1.26e+01 | **1.22e+01** | <0.001 | L |
| Mishra01 | **2.01e+01** | 2.33e+09 | **5.03e+01** | 5.34e+16 | **7.11e+01** | 2.49e+20 | **8.46e+01** | 1.22e+21 | <0.001 | W |
| Mishra02 | **1.44e+01** | 1.56e+12 | **4.68e+01** | 2.81e+16 | **1.33e+02** | 7.71e+19 | **2.66e+02** | 3.59e+20 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.41e-07 | 4.78e-08 | 6.07e-07 | 8.75e-07 | 7.98e-07 | 2.31e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.18e+04 | 1.18e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 5.71e+01 | 8.12e+01 | 1.000 | T |
| Parsopoulos ‡ | 2.23e-25 | 2.19e-10 | 3.57e-14 | 1.37e-06 | 4.93e-05 | 3.43e-05 | 1.16e-04 | 6.32e-05 | 1.000 | T |
| Qing | 3.13e+09 | **1.33e+08** | 6.19e+09 | **4.32e+08** | 6.24e+09 | **4.49e+08** | 1.88e+09 | **1.54e+08** | <0.001 | L |
| Quintic | 1.16e+03 | **3.23e+02** | 2.99e+03 | **4.12e+02** | 2.95e+03 | **4.08e+02** | 1.09e+03 | **3.24e+01** | <0.001 | L |
| Rana ‡ | **-2.54e+04** | -9.46e+03 | **-2.00e+04** | -8.32e+03 | **-2.00e+04** | -8.37e+03 | **2.04e+03** | 4.63e+02 | <0.001 | W |
| Salomon ° | 1.29e+01 | **6.70e+00** | 1.62e+01 | **7.45e+00** | 1.61e+01 | **7.49e+00** | 1.28e+00 | **4.76e-01** | <0.001 | L |
| YaoLiu04 ° | 3.86e+00 | **3.19e+00** | 4.66e+00 | **3.90e+00** | 4.66e+00 | **4.00e+00** | 3.10e-01 | **4.39e-01** | <0.001 | L |
| Zacharov ° | 6.93e+02 | **3.11e+02** | 1.05e+03 | **4.08e+02** | 1.06e+03 | **4.10e+02** | 1.27e+02 | **5.61e+01** | <0.001 | L |
| ZeroSum ° | 1.17e+00 | 1.08e+00 | 1.78e+00 | 1.85e+00 | 2.08e+00 | 2.03e+00 | 7.92e-01 | 6.44e-01 | 1.000 | T |

**Table A163. Unshifted mathematical functions, D = 120, profile 50 × 1000.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.57e-04 | **7.06e-06** | 4.67e-04 | **1.17e-05** | 4.88e-04 | **1.19e-05** | 2.21e-04 | **3.40e-06** | <0.001 | L |
| Ackley01 ° | 1.16e+01 | **3.45e+00** | 1.44e+01 | **3.59e+00** | 1.44e+01 | **3.59e+00** | 1.19e+00 | **8.25e-02** | <0.001 | L |
| Alpine01 ° | 2.21e+01 | **1.05e+01** | 3.28e+01 | **1.48e+01** | 3.27e+01 | **1.60e+01** | 5.25e+00 | **4.44e+00** | <0.001 | L |
| Alpine02 ‡ | **-1.90e+42** | -2.84e+39 | **-4.14e+40** | -4.21e+35 | **-2.07e+41** | -1.05e+38 | **4.66e+41** | 5.17e+38 | <0.001 | W |
| Brown ° | 4.67e+01 | **3.78e-01** | 7.92e+01 | **7.15e-01** | 9.13e+01 | **7.28e-01** | 3.52e+01 | **2.42e-01** | <0.001 | L |
| ChungReynolds ° | 2.39e+07 | **8.55e+03** | 6.13e+07 | **2.20e+04** | 7.60e+07 | **2.25e+04** | 3.73e+07 | **1.00e+04** | <0.001 | L |
| Cigar ° | 4.88e+09 | **8.71e+07** | 8.08e+09 | **1.41e+08** | 8.26e+09 | **1.38e+08** | 1.89e+09 | **2.60e+07** | <0.001 | L |
| CosineMixture | **2.08e+00** | 1.33e+01 | **4.06e+00** | 1.80e+01 | **4.00e+00** | 1.82e+01 | **8.72e-01** | 2.12e+00 | <0.001 | W |
| Csendes ° | 1.48e-03 | **4.80e-07** | 4.10e-03 | **1.83e-06** | 5.50e-03 | **2.16e-06** | 3.58e-03 | **1.60e-06** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.74e-01** | 4.70e-01 | **4.27e-01** | 7.02e-01 | **4.21e-01** | 6.45e-01 | **2.84e-02** | 1.21e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.00e+01 | **5.64e+00** | 1.57e+01 | **1.00e+01** | 1.49e+01 | **9.54e+00** | 2.36e+00 | **2.69e+00** | <0.001 | L |
| DixonPrice | 3.69e+04 | **1.79e+02** | 6.85e+04 | **2.95e+02** | 6.80e+04 | **3.10e+02** | 1.78e+04 | **8.57e+01** | <0.001 | L |
| DropWave ° | -4.31e-02 | **-2.89e-01** | -3.36e-02 | **-1.86e-01** | -3.26e-02 | **-2.05e-01** | 5.00e-03 | **2.95e-02** | <0.001 | L |
| EggHolder ‡ | **-4.43e+04** | -3.32e+04 | **-1.77e+04** | -1.30e+04 | **-2.36e+04** | -1.48e+04 | **1.08e+04** | 5.85e+03 | <0.001 | W |
| Exponential ° | 2.55e-01 | **4.61e-03** | 3.78e-01 | **7.40e-03** | 3.65e-01 | **7.29e-03** | 7.25e-02 | **1.63e-03** | <0.001 | L |
| Griewank ° | 2.25e+00 | **7.34e-01** | 2.96e+00 | **9.16e-01** | 3.09e+00 | **9.10e-01** | 4.80e-01 | **8.14e-02** | <0.001 | L |
| Infinity ° | 1.48e-03 | **4.80e-07** | 4.10e-03 | **1.83e-06** | 5.50e-03 | **2.16e-06** | 3.58e-03 | **1.60e-06** | <0.001 | L |
| Levy03 | 3.20e+01 | **3.37e+00** | 4.82e+01 | **7.54e+00** | 5.09e+01 | **7.68e+00** | 1.03e+01 | **2.67e+00** | <0.001 | L |
| Mishra01 | **1.58e-01** | 1.49e+09 | **3.51e-01** | 2.83e+12 | **4.37e-01** | 4.35e+15 | **2.72e-01** | 1.74e+16 | <0.001 | W |
| Mishra02 | **1.89e-01** | 3.72e+08 | **3.56e-01** | 8.13e+12 | **4.01e-01** | 5.96e+15 | **1.80e-01** | 1.47e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.68e-07 | 1.74e-07 | 6.00e-07 | 1.60e-06 | 1.00e-06 | 5.48e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.18e+04 | **1.17e+04** | 1.19e+04 | **1.18e+04** | 1.20e+04 | **1.19e+04** | 8.38e+01 | **9.52e+01** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 8.49e-13 | 6.55e-19 | 4.15e-08 | 3.10e-05 | 2.18e-05 | 7.09e-05 | 5.78e-05 | 1.000 | T |
| Qing | 9.05e+08 | **3.99e+05** | 2.04e+09 | **1.43e+06** | 2.06e+09 | **1.70e+06** | 6.62e+08 | **1.02e+06** | <0.001 | L |
| Quintic | 4.49e+02 | **3.00e+02** | 8.63e+02 | **3.52e+02** | 8.97e+02 | **3.52e+02** | 2.84e+02 | **2.90e+01** | <0.001 | L |
| Rana ‡ | **-3.90e+04** | -1.05e+04 | **-3.26e+04** | -8.71e+03 | **-3.21e+04** | -8.70e+03 | **4.45e+03** | 6.55e+02 | <0.001 | W |
| Salomon ° | 1.03e+01 | **2.10e+00** | 1.33e+01 | **2.40e+00** | 1.34e+01 | **2.35e+00** | 1.30e+00 | **1.85e-01** | <0.001 | L |
| YaoLiu04 ° | 3.98e+00 | **2.80e+00** | 4.68e+00 | **3.19e+00** | 4.72e+00 | **3.41e+00** | 3.47e-01 | **5.71e-01** | <0.001 | L |
| Zacharov ° | 9.15e+02 | **1.87e+02** | 1.11e+03 | **2.76e+02** | 1.11e+03 | **2.79e+02** | 1.29e+02 | **4.69e+01** | <0.001 | L |
| ZeroSum ° | 1.18e+00 | **1.14e+00** | 2.38e+00 | **1.77e+00** | 2.45e+00 | **1.83e+00** | 8.91e-01 | **5.24e-01** | 0.009 | L |

**Table A164. Unshifted mathematical functions, D = 120, profile 100 × 500.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.51e-05 | **4.53e-07** | 9.22e-05 | **9.04e-07** | 1.17e-04 | **1.00e-06** | 8.50e-05 | **3.83e-07** | <0.001 | L |
| Ackley01 ° | 1.14e+01 | **7.27e-02** | 1.49e+01 | **9.21e-02** | 1.49e+01 | **9.83e-02** | 1.23e+00 | **1.79e-02** | <0.001 | L |
| Alpine01 ° | 1.50e+01 | **8.48e-02** | 2.14e+01 | **4.46e-01** | 2.21e+01 | **1.25e+00** | 5.05e+00 | **1.52e+00** | <0.001 | L |
| Alpine02 ‡ | **-1.11e+43** | -7.59e+38 | **-1.66e+41** | -1.55e+37 | **-1.14e+42** | -1.00e+38 | **2.50e+42** | 2.02e+38 | <0.001 | W |
| Brown ° | 2.29e+01 | **9.82e-04** | 4.32e+01 | **2.27e-03** | 4.69e+01 | **2.30e-03** | 1.87e+01 | **9.11e-04** | <0.001 | L |
| ChungReynolds ° | 3.78e+06 | **4.86e-02** | 2.45e+07 | **1.91e-01** | 2.74e+07 | **1.86e-01** | 1.62e+07 | **1.06e-01** | <0.001 | L |
| Cigar ° | 2.10e+09 | **1.47e+05** | 3.99e+09 | **3.93e+05** | 4.35e+09 | **4.11e+05** | 1.53e+09 | **1.58e+05** | <0.001 | L |
| CosineMixture | **2.98e-04** | 1.32e+01 | **1.96e+00** | 1.63e+01 | **1.97e+00** | 1.63e+01 | **1.20e+00** | 1.57e+00 | <0.001 | W |
| Csendes ° | 1.85e-04 | **0** | 6.98e-04 | **0** | 9.90e-04 | **0** | 6.91e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 4.39e-01 | **3.54e-01** | 4.92e-01 | **3.54e-01** | 5.64e-01 | **4.59e-03** | 1.34e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **5.64e+00** | 1.57e+01 | **1.00e+01** | 1.57e+01 | **1.04e+01** | 2.57e+00 | **2.57e+00** | <0.001 | L |
| DixonPrice | 9.89e+03 | **2.05e+00** | 2.35e+04 | **3.27e+00** | 2.40e+04 | **3.31e+00** | 8.73e+03 | **8.68e-01** | <0.001 | L |
| DropWave ° | -3.52e-02 | **-4.78e-01** | -2.58e-02 | **-3.69e-01** | -2.64e-02 | **-3.49e-01** | 4.70e-03 | **4.44e-02** | <0.001 | L |
| EggHolder ‡ | **-5.38e+04** | -4.00e+04 | **-4.43e+04** | -1.42e+04 | **-3.67e+04** | -2.23e+04 | **1.53e+04** | 1.17e+04 | <0.001 | W |
| Exponential ° | 1.04e-01 | **1.10e-05** | 1.86e-01 | **2.19e-05** | 1.99e-01 | **2.09e-05** | 6.56e-02 | **5.58e-06** | <0.001 | L |
| Griewank ° | 1.47e+00 | **3.18e-03** | 1.97e+00 | **5.68e-03** | 2.11e+00 | **1.54e-02** | 3.99e-01 | **2.03e-02** | <0.001 | L |
| Infinity ° | 1.85e-04 | **0** | 6.98e-04 | **0** | 9.90e-04 | **0** | 6.91e-04 | **0** | <0.001 | L |
| Levy03 | 2.09e+01 | **1.93e+00** | 3.51e+01 | **2.51e+00** | 3.69e+01 | **2.65e+00** | 1.14e+01 | **5.48e-01** | <0.001 | L |
| Mishra01 | **5.15e-04** | 1.80e+06 | **3.23e-03** | 7.26e+10 | **2.30e-01** | 3.97e+15 | **1.23e+00** | 2.13e+16 | <0.001 | W |
| Mishra02 | **9.55e-04** | 1.81e+07 | **3.01e-03** | 8.51e+10 | **2.37e-01** | 1.30e+15 | **1.28e+00** | 6.06e+15 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 1.06e-07 | 1.69e-07 | 9.53e-07 | 6.07e-06 | 2.40e-06 | 2.74e-05 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.17e+04 | **1.12e+04** | 1.19e+04 | **1.16e+04** | 1.19e+04 | **1.16e+04** | 1.34e+02 | **2.01e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.03e-11 | **1.87e-32** | 7.45e-08 | **1.26e-05** | 3.14e-05 | **4.72e-05** | 6.22e-05 | 0.042 | W |
| Qing | 1.19e+08 | **5.46e+04** | 5.87e+08 | **9.26e+04** | 6.31e+08 | **9.83e+04** | 3.75e+08 | **2.27e+04** | <0.001 | L |
| Quintic | 2.35e+02 | **2.44e+02** | 4.61e+02 | **2.94e+02** | 5.68e+02 | **2.91e+02** | 2.84e+02 | **2.91e+01** | <0.001 | L |
| Rana ‡ | **-5.54e+04** | -1.15e+04 | **-5.49e+04** | -9.02e+03 | **-5.42e+04** | -9.00e+03 | **2.07e+03** | 8.06e+02 | <0.001 | W |
| Salomon ° | 9.20e+00 | **7.00e-01** | 1.14e+01 | **9.00e-01** | 1.18e+01 | **8.70e-01** | 1.73e+00 | **8.77e-02** | <0.001 | L |
| YaoLiu04 ° | 3.80e+00 | **1.72e+00** | 4.51e+00 | **2.42e+00** | 4.55e+00 | **2.56e+00** | 4.08e-01 | **5.97e-01** | <0.001 | L |
| Zacharov ° | 8.45e+02 | **1.21e+02** | 1.16e+03 | **1.99e+02** | 1.16e+03 | **1.96e+02** | 1.83e+02 | **3.66e+01** | <0.001 | L |
| ZeroSum ° | 1.29e+00 | **1.10e+00** | 2.37e+00 | **1.73e+00** | 2.50e+00 | **1.83e+00** | 7.91e-01 | **5.13e-01** | 0.003 | L |

**Table A165. Unshifted mathematical functions, D = 120, profile 200 × 250.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.07e-06 | **2.77e-08** | 3.13e-05 | **8.40e-08** | 5.94e-05 | **8.63e-08** | 6.48e-05 | **3.37e-08** | <0.001 | L |
| Ackley01 ° | 1.25e+01 | **2.41e-04** | 1.61e+01 | **3.59e-04** | 1.59e+01 | **3.80e-04** | 1.13e+00 | **8.60e-05** | <0.001 | L |
| Alpine01 ° | 7.04e+00 | **2.03e-02** | 1.44e+01 | **3.17e-02** | 1.57e+01 | **3.01e-02** | 5.08e+00 | **5.98e-03** | <0.001 | L |
| Alpine02 ‡ | **-1.10e+43** | -9.45e+40 | **-1.22e+41** | -1.40e+36 | **-1.05e+42** | -3.30e+39 | **2.70e+42** | 1.72e+40 | <0.001 | W |
| Brown ° | 1.10e+01 | **2.35e-08** | 2.14e+01 | **4.56e-08** | 2.63e+01 | **4.93e-08** | 1.48e+01 | **2.08e-08** | <0.001 | L |
| ChungReynolds ° | 2.35e+05 | **0** | 4.95e+06 | **0** | 5.99e+06 | **0** | 4.94e+06 | **0** | <0.001 | L |
| Cigar ° | 6.53e+08 | **5.70e+00** | 2.79e+09 | **1.41e+01** | 3.05e+09 | **1.30e+01** | 1.70e+09 | **4.63e+00** | <0.001 | L |
| CosineMixture | **0** | 9.97e+00 | **4.19e-01** | 1.43e+01 | **7.76e-01** | 1.48e+01 | **9.04e-01** | 2.19e+00 | <0.001 | W |
| Csendes ° | 1.63e-05 | **0** | 9.63e-05 | **0** | 1.44e-04 | **0** | 2.28e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.41e-01** | 4.18e-01 | **3.53e-01** | 4.59e-01 | **3.54e-01** | 4.97e-01 | **5.86e-03** | 1.07e-01 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **1.00e+01** | 1.57e+01 | **1.27e+01** | 1.72e+01 | **1.39e+01** | 2.70e+00 | **3.15e+00** | 0.012 | L |
| DixonPrice | 9.46e+02 | **6.67e-01** | 1.06e+04 | **6.68e-01** | 1.29e+04 | **7.23e-01** | 1.16e+04 | **1.26e-01** | <0.001 | L |
| DropWave ° | -3.89e-02 | **-6.19e-01** | -2.28e-02 | **-4.78e-01** | -2.30e-02 | **-4.43e-01** | 4.71e-03 | **6.30e-02** | <0.001 | L |
| EggHolder ‡ | **-5.63e+04** | -4.13e+04 | **-5.10e+04** | -3.23e+04 | **-4.65e+04** | -2.66e+04 | **1.09e+04** | 1.15e+04 | <0.001 | W |
| Exponential ° | 3.97e-02 | **0** | 1.05e-01 | **0** | 1.21e-01 | **0** | 6.97e-02 | **0** | <0.001 | L |
| Griewank ° | 1.09e+00 | **7.61e-08** | 1.50e+00 | **1.40e-07** | 1.60e+00 | **3.18e-03** | 4.14e-01 | **7.35e-03** | <0.001 | L |
| Infinity ° | 1.63e-05 | **0** | 9.63e-05 | **0** | 1.44e-04 | **0** | 2.28e-04 | **0** | <0.001 | L |
| Levy03 | 6.15e+00 | **1.61e+00** | 2.14e+01 | **2.20e+00** | 2.15e+01 | **2.27e+00** | 8.63e+00 | **4.29e-01** | <0.001 | L |
| Mishra01 | **4.24e-08** | 1.76e+05 | **1.74e-07** | 2.06e+11 | **2.48e-07** | 6.11e+15 | **2.65e-07** | 3.30e+16 | <0.001 | W |
| Mishra02 | **0** | 5.22e+07 | **1.51e-07** | 1.55e+11 | **2.50e-07** | 2.86e+17 | **2.71e-07** | 1.57e+18 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 6.81e-08 | 8.68e-08 | 6.45e-07 | 6.21e-07 | 1.93e-06 | 2.11e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.15e+04 | **1.05e+04** | 1.17e+04 | **1.11e+04** | 1.18e+04 | **1.11e+04** | 1.32e+02 | **4.08e+02** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 5.13e-12 | 1.87e-32 | 1.69e-08 | 2.92e-06 | 6.43e-06 | 8.74e-06 | 2.42e-05 | 0.059 | T |
| Qing | 2.10e+07 | **9.03e+04** | 1.36e+08 | **1.41e+05** | 2.05e+08 | **1.40e+05** | 2.14e+08 | **2.46e+04** | <0.001 | L |
| Quintic | 1.73e+02 | **1.86e+02** | 3.48e+02 | **2.49e+02** | 4.65e+02 | **2.46e+02** | 3.51e+02 | **2.67e+01** | <0.001 | L |
| Rana ‡ | **-5.54e+04** | -2.41e+04 | **-5.46e+04** | -8.90e+03 | **-5.45e+04** | -9.92e+03 | **8.37e+02** | 3.37e+03 | <0.001 | W |
| Salomon ° | 9.60e+00 | **4.00e-01** | 1.22e+01 | **6.00e-01** | 1.25e+01 | **5.67e-01** | 1.67e+00 | **6.06e-02** | <0.001 | L |
| YaoLiu04 ° | 4.00e+00 | **1.04e+00** | 4.88e+00 | **1.65e+00** | 4.81e+00 | **1.79e+00** | 3.68e-01 | **5.27e-01** | <0.001 | L |
| Zacharov ° | 6.82e+02 | **7.09e+01** | 1.01e+03 | **1.40e+02** | 1.04e+03 | **1.40e+02** | 2.00e+02 | **3.24e+01** | <0.001 | L |
| ZeroSum ° | 1.01e+00 | 1.16e+00 | 1.34e+00 | 1.57e+00 | 1.66e+00 | 1.75e+00 | 8.48e-01 | 4.31e-01 | 0.402 | T |

**Table A166. Unshifted mathematical functions, D = 120, profile 250 × 200.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 1.62e-06 | **1.84e-08** | 2.78e-05 | **3.55e-08** | 2.98e-05 | **4.62e-08** | 2.23e-05 | **2.59e-08** | <0.001 | L |
| Ackley01 ° | 1.35e+01 | **2.14e-05** | 1.58e+01 | **3.35e-05** | 1.59e+01 | **3.49e-05** | 9.06e-01 | **8.05e-06** | <0.001 | L |
| Alpine01 ° | 8.67e+00 | **1.28e-02** | 1.30e+01 | **2.13e-02** | 1.37e+01 | **2.16e-02** | 3.19e+00 | **4.28e-03** | <0.001 | L |
| Alpine02 ‡ | **-5.39e+42** | -5.03e+39 | **-1.93e+41** | -1.93e+36 | **-6.42e+41** | -2.29e+38 | **1.24e+42** | 9.18e+38 | <0.001 | W |
| Brown ° | 5.32e+00 | **0** | 1.77e+01 | **0** | 1.73e+01 | **0** | 7.66e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 4.20e+04 | **0** | 1.67e+06 | **0** | 3.12e+06 | **0** | 4.15e+06 | **0** | <0.001 | L |
| Cigar ° | 4.29e+08 | **4.05e-02** | 1.93e+09 | **7.82e-02** | 1.95e+09 | **9.18e-02** | 1.26e+09 | **4.52e-02** | <0.001 | L |
| CosineMixture | **0** | 9.94e+00 | **4.60e-02** | 1.46e+01 | **4.35e-01** | 1.48e+01 | **6.74e-01** | 2.47e+00 | <0.001 | W |
| Csendes ° | 4.50e-06 | **0** | 7.85e-05 | **0** | 2.01e-04 | **0** | 3.45e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.90e-01 | **3.52e-01** | 4.45e-01 | **3.54e-01** | 4.63e-01 | **4.94e-03** | 7.98e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **1.00e+01** | 1.90e+01 | **1.57e+01** | 1.82e+01 | **1.50e+01** | 3.33e+00 | **3.12e+00** | 0.005 | L |
| DixonPrice | 1.09e+03 | **6.67e-01** | 5.44e+03 | **6.67e-01** | 8.38e+03 | **6.67e-01** | 8.05e+03 | **1.60e-03** | <0.001 | L |
| DropWave ° | -3.20e-02 | **-6.19e-01** | -2.28e-02 | **-4.78e-01** | -2.19e-02 | **-4.69e-01** | 4.61e-03 | **5.78e-02** | <0.001 | L |
| EggHolder ‡ | **-5.86e+04** | -4.36e+04 | **-5.16e+04** | -3.13e+04 | **-5.09e+04** | -2.62e+04 | **5.26e+03** | 1.22e+04 | <0.001 | W |
| Exponential ° | 1.55e-02 | **0** | 8.67e-02 | **0** | 8.94e-02 | **0** | 5.10e-02 | **0** | <0.001 | L |
| Griewank ° | 1.14e+00 | **0** | 1.43e+00 | **0** | 1.48e+00 | **1.88e-03** | 2.80e-01 | **5.73e-03** | <0.001 | L |
| Infinity ° | 4.50e-06 | **0** | 7.85e-05 | **0** | 2.01e-04 | **0** | 3.45e-04 | **0** | <0.001 | L |
| Levy03 | 5.31e+00 | **1.27e+00** | 1.85e+01 | **2.37e+00** | 1.93e+01 | **2.32e+00** | 9.20e+00 | **6.02e-01** | <0.001 | L |
| Mishra01 | **0** | 1.42e+05 | **0** | 5.62e+12 | **0** | 1.11e+16 | **0** | 5.35e+16 | <0.001 | W |
| Mishra02 | **2.72e-07** | 4.29e+06 | **2.82e-07** | 1.55e+11 | **2.81e-07** | 5.40e+15 | **0** | 2.92e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 7.07e-08 | 6.81e-08 | 2.72e-07 | 1.29e-06 | 6.76e-07 | 4.34e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.14e+04 | **1.00e+04** | 1.17e+04 | **1.08e+04** | 1.17e+04 | **1.09e+04** | 2.18e+02 | **5.42e+02** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 2.66e-11 | **1.87e-32** | 1.83e-08 | **2.15e-06** | 1.65e-05 | **9.81e-06** | 5.41e-05 | <0.001 | W |
| Qing | 3.41e+06 | **9.83e+04** | 8.44e+07 | **1.42e+05** | 1.95e+08 | **1.42e+05** | 5.84e+08 | **2.09e+04** | <0.001 | L |
| Quintic | 1.41e+02 | 1.78e+02 | 2.60e+02 | 2.51e+02 | 3.59e+02 | 2.40e+02 | 2.52e+02 | 3.56e+01 | 0.402 | T |
| Rana ‡ | **-5.53e+04** | -2.59e+04 | **-5.47e+04** | -8.93e+03 | **-5.44e+04** | -1.06e+04 | **1.13e+03** | 4.86e+03 | <0.001 | W |
| Salomon ° | 8.10e+00 | **4.00e-01** | 1.19e+01 | **5.00e-01** | 1.19e+01 | **5.30e-01** | 1.91e+00 | **5.96e-02** | <0.001 | L |
| YaoLiu04 ° | 4.21e+00 | **7.77e-01** | 4.81e+00 | **1.58e+00** | 4.80e+00 | **1.58e+00** | 2.99e-01 | **5.03e-01** | <0.001 | L |
| Zacharov ° | 7.84e+02 | **6.79e+01** | 1.13e+03 | **1.17e+02** | 1.16e+03 | **1.20e+02** | 2.49e+02 | **2.70e+01** | <0.001 | L |
| ZeroSum ° | **1.00e+00** | 1.27e+00 | **1.20e+00** | 1.72e+00 | **1.26e+00** | 1.70e+00 | **2.62e-01** | 2.86e-01 | <0.001 | W |

**Table A167. Unshifted mathematical functions, D = 120, profile 500 × 100.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.09e-08 | **0** | 8.06e-06 | **0** | 2.20e-05 | **0** | 4.02e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.41e+01 | **0** | 1.62e+01 | **0** | 1.63e+01 | **0** | 7.96e-01 | **0** | <0.001 | L |
| Alpine01 ° | 2.39e+00 | **1.94e-04** | 8.44e+00 | **8.65e-03** | 8.88e+00 | **7.76e-03** | 4.14e+00 | **2.76e-03** | <0.001 | L |
| Alpine02 ‡ | **-7.17e+42** | -4.21e+39 | **-5.17e+40** | -4.42e+35 | **-6.00e+41** | -3.53e+38 | **1.42e+42** | 9.91e+38 | <0.001 | W |
| Brown ° | 6.47e-01 | **0** | 1.10e+01 | **0** | 1.13e+01 | **0** | 9.30e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 6.33e+04 | **0** | 1.14e+06 | **0** | 2.41e+06 | **0** | 4.27e+06 | **0** | <0.001 | L |
| Cigar ° | 1.17e+08 | **0** | 9.35e+08 | **0** | 1.54e+09 | **0** | 1.78e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 9.37e+00 | **0** | 1.49e+01 | **4.01e-02** | 1.49e+01 | **1.18e-01** | 2.00e+00 | <0.001 | W |
| Csendes ° | 2.43e-06 | **0** | 2.52e-05 | **0** | 6.86e-05 | **0** | 1.40e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.44e-01** | 3.86e-01 | **3.53e-01** | 4.24e-01 | **3.56e-01** | 4.33e-01 | **8.59e-03** | 6.84e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.27e+01 | **1.00e+01** | 2.08e+01 | **1.57e+01** | 2.04e+01 | **1.56e+01** | 3.51e+00 | **3.49e+00** | <0.001 | L |
| DixonPrice | 3.73e+02 | **6.67e-01** | 4.52e+03 | **6.67e-01** | 7.61e+03 | **6.67e-01** | 1.08e+04 | **2.73e-05** | <0.001 | L |
| DropWave ° | -2.11e-02 | **-6.19e-01** | -1.60e-02 | **-4.78e-01** | -1.66e-02 | **-5.04e-01** | 2.29e-03 | **7.05e-02** | <0.001 | L |
| EggHolder ‡ | **-6.09e+04** | -4.21e+04 | **-5.32e+04** | -3.52e+04 | **-5.41e+04** | -3.08e+04 | **3.48e+03** | 1.04e+04 | <0.001 | W |
| Exponential ° | 3.09e-03 | **0** | 3.71e-02 | **0** | 5.42e-02 | **0** | 5.94e-02 | **0** | <0.001 | L |
| Griewank ° | 3.41e-01 | **0** | 1.26e+00 | **0** | 1.34e+00 | **5.20e-04** | 3.96e-01 | **2.85e-03** | <0.001 | L |
| Infinity ° | 2.43e-06 | **0** | 2.52e-05 | **0** | 6.86e-05 | **0** | 1.40e-04 | **0** | <0.001 | L |
| Levy03 | 1.96e+00 | **2.04e+00** | 1.01e+01 | **2.73e+00** | 9.82e+00 | **2.86e+00** | 4.46e+00 | **6.41e-01** | <0.001 | L |
| Mishra01 | **0** | 4.17e+06 | **0** | 1.55e+13 | **0** | 1.74e+19 | **0** | 8.99e+19 | <0.001 | W |
| Mishra02 | **2.84e-07** | 4.01e+07 | **2.84e-07** | 2.99e+13 | **2.84e-07** | 1.61e+16 | **0** | 4.82e+16 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 7.59e-08 | 1.71e-07 | 3.29e-07 | 6.41e-07 | 5.63e-07 | 1.78e-06 | 1.000 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 1.03e+04 | **0** | 1.14e+04 | **5.81e+03** | 1.13e+04 | **5.81e+03** | 5.33e+02 | **3.84e+03** | <0.001 | L |
| Parsopoulos ‡ | 3.75e-33 | 8.80e-11 | 1.87e-32 | 9.28e-09 | 6.31e-06 | 4.06e-05 | 2.48e-05 | 8.50e-05 | 0.117 | T |
| Qing | 2.46e+05 | **9.09e+04** | 2.62e+07 | **1.57e+05** | 2.84e+08 | **1.53e+05** | 6.40e+08 | **2.95e+04** | <0.001 | L |
| Quintic | 7.31e+01 | 1.15e+02 | 2.29e+02 | 2.20e+02 | 4.15e+02 | 2.12e+02 | 4.09e+02 | 4.93e+01 | 0.231 | T |
| Rana ‡ | **-5.52e+04** | -2.53e+04 | **-5.35e+04** | -9.28e+03 | **-5.33e+04** | -1.15e+04 | **1.30e+03** | 5.62e+03 | <0.001 | W |
| Salomon ° | 9.80e+00 | **4.00e-01** | 1.40e+01 | **5.00e-01** | 1.43e+01 | **4.60e-01** | 2.23e+00 | **5.63e-02** | <0.001 | L |
| YaoLiu04 ° | 4.40e+00 | **3.05e-01** | 5.15e+00 | **7.98e-01** | 5.18e+00 | **8.34e-01** | 4.23e-01 | **3.78e-01** | <0.001 | L |
| Zacharov ° | 9.32e+02 | **1.91e+01** | 1.34e+03 | **7.30e+01** | 1.39e+03 | **7.19e+01** | 2.71e+02 | **2.34e+01** | <0.001 | L |
| ZeroSum ° | **0** | 1.17e+00 | **0** | 1.69e+00 | **4.00e-01** | 1.78e+00 | **4.98e-01** | 3.97e-01 | <0.001 | W |

**Table A168. Unshifted mathematical functions, D = 120, profile 1000 × 50.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 1.46e-06 | **0** | 1.56e-05 | **0** | 3.23e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.42e+01 | **0** | 1.67e+01 | **0** | 1.67e+01 | **0** | 6.97e-01 | **0** | <0.001 | L |
| Alpine01 ° | 1.58e+00 | **0** | 6.36e+00 | **1.19e-03** | 6.85e+00 | **1.58e-03** | 3.21e+00 | **2.07e-03** | <0.001 | L |
| Alpine02 ‡ | **-2.15e+43** | -1.07e+39 | **-1.58e+40** | -2.43e+35 | **-1.19e+42** | -8.06e+37 | **4.16e+42** | 2.53e+38 | <0.001 | W |
| Brown ° | 9.89e-02 | **0** | 5.59e+00 | **0** | 8.03e+00 | **0** | 8.08e+00 | **0** | <0.001 | L |
| ChungReynolds ° | 4.99e+02 | **0** | 6.76e+05 | **0** | 2.61e+06 | **0** | 4.83e+06 | **0** | <0.001 | L |
| Cigar ° | 1.15e+07 | **0** | 5.95e+08 | **0** | 8.85e+08 | **0** | 9.43e+08 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.13e+01 | **0** | 1.61e+01 | **1.80e-02** | 1.62e+01 | **7.95e-02** | 2.39e+00 | <0.001 | W |
| Csendes ° | 7.79e-07 | **0** | 5.97e-06 | **0** | 8.59e-05 | **0** | 2.82e-04 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.28e-01** | 3.81e-01 | **3.56e-01** | 4.16e-01 | **3.55e-01** | 4.18e-01 | **1.22e-02** | 2.24e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.90e+01 | **7.68e+00** | 2.26e+01 | **1.57e+01** | 2.31e+01 | **1.54e+01** | 2.93e+00 | **3.80e+00** | <0.001 | L |
| DixonPrice | 3.26e+02 | **6.67e-01** | 2.49e+03 | **6.67e-01** | 4.42e+03 | **6.67e-01** | 5.87e+03 | **2.63e-05** | <0.001 | L |
| DropWave ° | -1.96e-02 | **-7.86e-01** | -1.32e-02 | **-6.19e-01** | -1.35e-02 | **-5.83e-01** | 2.52e-03 | **7.60e-02** | <0.001 | L |
| EggHolder ‡ | **-5.80e+04** | -4.23e+04 | **-5.17e+04** | -3.58e+04 | **-5.15e+04** | -2.99e+04 | **3.46e+03** | 1.17e+04 | <0.001 | W |
| Exponential ° | 6.52e-04 | **0** | 4.74e-02 | **0** | 5.46e-02 | **0** | 4.67e-02 | **0** | <0.001 | L |
| Griewank ° | 5.77e-01 | **0** | 1.05e+00 | **0** | 1.07e+00 | **9.10e-04** | 3.00e-01 | **3.47e-03** | <0.001 | L |
| Infinity ° | 7.79e-07 | **0** | 5.97e-06 | **0** | 8.59e-05 | **0** | 2.82e-04 | **0** | <0.001 | L |
| Levy03 | 3.72e-01 | **2.22e+00** | 6.43e+00 | **3.93e+00** | 7.14e+00 | **3.76e+00** | 4.75e+00 | **8.53e-01** | 0.007 | L |
| Mishra01 | **0** | 3.48e+08 | **0** | 3.15e+14 | **2.33e-01** | 1.18e+23 | **1.28e+00** | 4.52e+23 | <0.001 | W |
| Mishra02 | **2.84e-07** | 1.45e+08 | **2.84e-07** | 2.93e+13 | **4.67e-01** | 5.17e+29 | **1.78e+00** | 2.83e+30 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 4.06e-08 | 1.97e-07 | 1.38e-07 | 4.77e-06 | 1.90e-07 | 2.19e-05 | 0.097 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 7.74e+03 | **0** | 1.01e+04 | **0** | 9.93e+03 | **1.42e+03** | 1.30e+03 | **3.75e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 8.60e-12 | **3.37e-32** | 7.73e-09 | **8.51e-07** | 1.85e-05 | **4.29e-06** | 7.15e-05 | 0.014 | W |
| Qing | 1.77e+05 | **1.21e+05** | 1.07e+07 | **1.63e+05** | 2.22e+08 | **1.61e+05** | 5.68e+08 | **2.17e+04** | <0.001 | L |
| Quintic | 4.91e+01 | **1.30e+02** | 3.17e+02 | **1.84e+02** | 6.66e+02 | **1.92e+02** | 9.16e+02 | **3.80e+01** | 0.042 | L |
| Rana ‡ | **-5.52e+04** | -2.54e+04 | **-5.25e+04** | -9.54e+03 | **-5.23e+04** | -1.18e+04 | **1.42e+03** | 5.64e+03 | <0.001 | W |
| Salomon ° | 1.39e+01 | **3.00e-01** | 1.93e+01 | **4.00e-01** | 1.92e+01 | **4.17e-01** | 2.63e+00 | **5.31e-02** | <0.001 | L |
| YaoLiu04 ° | 4.73e+00 | **6.71e-02** | 5.51e+00 | **4.87e-01** | 5.50e+00 | **5.55e-01** | 4.36e-01 | **4.33e-01** | <0.001 | L |
| Zacharov ° | 1.08e+03 | **1.07e+01** | 1.53e+03 | **2.35e+01** | 1.55e+03 | **2.65e+01** | 2.37e+02 | **1.16e+01** | <0.001 | L |
| ZeroSum ° | **0** | 1.28e+00 | **0** | 1.73e+00 | **1.00e-01** | 1.72e+00 | **3.05e-01** | 2.44e-01 | <0.001 | W |

**Table A169. Unshifted mathematical functions, D = 120, profile 2000 × 25.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 0 | **0** | 3.91e-06 | **0** | 1.96e-05 | **0** | 4.13e-05 | **0** | <0.001 | L |
| Ackley01 ° | 1.58e+01 | **0** | 1.76e+01 | **0** | 1.75e+01 | **0** | 6.01e-01 | **0** | <0.001 | L |
| Alpine01 ° | 4.17e-01 | **0** | 6.10e+00 | **1.04e-04** | 7.04e+00 | **3.46e-04** | 4.56e+00 | **6.62e-04** | <0.001 | L |
| Alpine02 ‡ | **-4.65e+42** | -4.51e+38 | **-2.04e+40** | -1.32e+35 | **-3.42e+41** | -1.89e+37 | **1.01e+42** | 8.27e+37 | <0.001 | W |
| Brown ° | 1.58e-01 | **0** | 8.24e+00 | **0** | 1.12e+01 | **0** | 1.03e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 1.42e+02 | **0** | 4.46e+05 | **0** | 5.98e+06 | **0** | 1.25e+07 | **0** | <0.001 | L |
| Cigar ° | 8.73e+06 | **0** | 4.65e+08 | **0** | 1.11e+09 | **0** | 1.40e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.54e+01 | **0** | 1.82e+01 | **0** | 1.84e+01 | **0** | 2.33e+00 | <0.001 | W |
| Csendes ° | 1.63e-06 | **0** | 1.95e-05 | **0** | 6.64e-04 | **0** | 3.15e-03 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **3.22e-01** | 3.74e-01 | **3.60e-01** | 4.06e-01 | **3.65e-01** | 4.12e-01 | **2.26e-02** | 3.82e-02 | <0.001 | W |
| DeflectedCorrugatedSpring | 1.90e+01 | **1.00e+01** | 2.65e+01 | **1.90e+01** | 2.75e+01 | **1.89e+01** | 3.51e+00 | **4.49e+00** | <0.001 | L |
| DixonPrice | 1.97e+02 | **6.67e-01** | 2.87e+03 | **6.67e-01** | 6.98e+04 | **6.67e-01** | 2.75e+05 | **8.97e-07** | <0.001 | L |
| DropWave ° | -1.60e-02 | **-7.86e-01** | -1.11e-02 | **-6.19e-01** | -1.13e-02 | **-5.92e-01** | 1.67e-03 | **7.08e-02** | <0.001 | L |
| EggHolder ‡ | **-5.67e+04** | -4.32e+04 | **-4.99e+04** | -3.60e+04 | **-5.06e+04** | -3.19e+04 | **2.62e+03** | 1.11e+04 | <0.001 | W |
| Exponential ° | 1.55e-04 | **0** | 3.09e-02 | **0** | 5.20e-02 | **0** | 8.94e-02 | **0** | <0.001 | L |
| Griewank ° | 3.49e-01 | **0** | 1.15e+00 | **0** | 1.33e+00 | **3.36e-03** | 6.23e-01 | **7.12e-03** | <0.001 | L |
| Infinity ° | 1.63e-06 | **0** | 1.95e-05 | **0** | 6.64e-04 | **0** | 3.15e-03 | **0** | <0.001 | L |
| Levy03 | 1.02e+00 | **3.55e+00** | 8.86e+00 | **4.30e+00** | 9.08e+00 | **4.45e+00** | 5.42e+00 | **7.63e-01** | <0.001 | L |
| Mishra01 | **0** | 6.69e+12 | **0** | 7.59e+18 | **9.33e-01** | 3.95e+27 | **2.42e+00** | 2.07e+28 | <0.001 | W |
| Mishra02 | **2.84e-07** | 2.23e+10 | **2.84e-07** | 2.00e+19 | **3.30e+00** | 6.05e+24 | **1.14e+01** | 3.31e+25 | <0.001 | W |
| Mishra11 ° | 0 | 0 | 2.22e-08 | 8.76e-08 | 1.71e-07 | 1.10e-06 | 4.73e-07 | 1.96e-06 | 0.103 | T |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 5.05e+03 | **0** | 8.03e+03 | **0** | 8.26e+03 | **4.02e+02** | 2.02e+03 | **2.20e+03** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 3.76e-13 | **3.37e-32** | 3.73e-09 | **3.80e-06** | 5.41e-06 | **2.08e-05** | 2.23e-05 | <0.001 | W |
| Qing | 2.78e+05 | **1.38e+05** | 1.14e+07 | **1.96e+05** | 4.94e+08 | **1.90e+05** | 1.48e+09 | **2.80e+04** | <0.001 | L |
| Quintic | 2.34e+01 | **1.55e+02** | 3.70e+02 | **1.90e+02** | 7.97e+02 | **2.00e+02** | 1.40e+03 | **3.14e+01** | 0.020 | L |
| Rana ‡ | **-5.32e+04** | -2.41e+04 | **-5.03e+04** | -9.44e+03 | **-4.97e+04** | -1.20e+04 | **2.52e+03** | 5.37e+03 | <0.001 | W |
| Salomon ° | 1.53e+01 | **3.00e-01** | 2.48e+01 | **4.00e-01** | 2.45e+01 | **3.63e-01** | 3.03e+00 | **5.56e-02** | <0.001 | L |
| YaoLiu04 ° | 5.10e+00 | **2.70e-02** | 6.21e+00 | **2.14e-01** | 6.13e+00 | **2.87e-01** | 4.48e-01 | **2.17e-01** | <0.001 | L |
| Zacharov ° | 1.16e+03 | **2.60e+00** | 1.76e+03 | **1.21e+01** | 1.78e+03 | **1.16e+01** | 3.09e+02 | **6.46e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.09e+00 | **0** | 1.52e+00 | **1.00e-01** | 1.57e+00 | **3.05e-01** | 3.17e-01 | <0.001 | W |

**Table A170. Unshifted mathematical functions, D = 120, profile 5000 × 10.**

| Problem | Best LCGWO | Best GWO | Med. LCGWO | Med. GWO | Mean LCGWO | Mean GWO | Std LCGWO | Std GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|
| AMGM ° | 3.14e-06 | **0** | 2.54e-04 | **0** | 3.15e-04 | **0** | 3.15e-04 | **0** | <0.001 | L |
| Ackley01 ° | 1.70e+01 | **0** | 1.82e+01 | **0** | 1.82e+01 | **0** | 6.42e-01 | **0** | <0.001 | L |
| Alpine01 ° | 3.96e+00 | **0** | 1.36e+01 | **8.86e-05** | 1.42e+01 | **5.19e-04** | 5.27e+00 | **1.04e-03** | <0.001 | L |
| Alpine02 ‡ | **-9.65e+40** | -9.59e+37 | **-6.25e+38** | -6.23e+33 | **-5.21e+39** | -1.02e+37 | **1.76e+40** | 2.70e+37 | <0.001 | W |
| Brown ° | 8.01e+00 | **0** | 4.55e+01 | **0** | 4.64e+01 | **0** | 2.47e+01 | **0** | <0.001 | L |
| ChungReynolds ° | 8.89e+05 | **0** | 3.73e+07 | **0** | 5.71e+07 | **0** | 5.77e+07 | **0** | <0.001 | L |
| Cigar ° | 8.81e+08 | **0** | 4.89e+09 | **0** | 5.16e+09 | **0** | 3.09e+09 | **0** | <0.001 | L |
| CosineMixture | **0** | 1.68e+01 | **0** | 2.15e+01 | **0** | 2.19e+01 | **0** | 2.57e+00 | <0.001 | W |
| Csendes ° | 1.05e-04 | **0** | 3.18e-02 | **0** | 8.59e-02 | **0** | 1.28e-01 | **0** | <0.001 | L |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 6.93e-108 | 6.93e-108 | 1.000 | T |
| Deceptive | **2.98e-01** | 3.73e-01 | **3.89e-01** | 4.13e-01 | **3.87e-01** | 4.18e-01 | **4.04e-02** | 2.94e-02 | 0.009 | W |
| DeflectedCorrugatedSpring | 2.26e+01 | **1.57e+01** | 3.07e+01 | **2.26e+01** | 3.36e+01 | **2.12e+01** | 6.07e+00 | **3.55e+00** | <0.001 | L |
| DixonPrice | 1.75e+04 | **6.67e-01** | 1.43e+05 | **6.67e-01** | 2.86e+05 | **6.67e-01** | 3.13e+05 | **9.58e-07** | <0.001 | L |
| DropWave ° | -1.25e-02 | **-7.86e-01** | -8.61e-03 | **-6.19e-01** | -9.08e-03 | **-6.87e-01** | 1.64e-03 | **9.16e-02** | <0.001 | L |
| EggHolder ‡ | **-5.84e+04** | -4.29e+04 | **-4.64e+04** | -3.54e+04 | **-4.73e+04** | -3.16e+04 | **4.24e+03** | 9.16e+03 | <0.001 | W |
| Exponential ° | 9.62e-02 | **0** | 2.80e-01 | **0** | 2.76e-01 | **0** | 1.19e-01 | **0** | <0.001 | L |
| Griewank ° | 1.08e+00 | **0** | 2.68e+00 | **0** | 2.77e+00 | **1.53e-03** | 9.98e-01 | **4.78e-03** | <0.001 | L |
| Infinity ° | 1.05e-04 | **0** | 3.18e-02 | **0** | 8.59e-02 | **0** | 1.28e-01 | **0** | <0.001 | L |
| Levy03 | 5.70e+00 | **4.82e+00** | 1.73e+01 | **6.64e+00** | 2.15e+01 | **6.72e+00** | 1.28e+01 | **1.30e+00** | <0.001 | L |
| Mishra01 | **0** | 1.77e+18 | **7.00e+00** | 1.36e+25 | **7.02e+04** | 1.15e+32 | **3.83e+05** | 5.57e+32 | <0.001 | W |
| Mishra02 | **2.84e-07** | 5.67e+16 | **6.20e+01** | 7.32e+25 | **4.33e+03** | 4.39e+33 | **2.14e+04** | 1.31e+34 | <0.001 | W |
| Mishra11 ° | **0** | 0 | **0** | 6.05e-08 | **6.76e-08** | 3.83e-07 | **2.06e-07** | 8.87e-07 | 0.010 | W |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.000 | T |
| NeedleEye ° | 3.85e+03 | **0** | 5.33e+03 | **0** | 5.94e+03 | **0** | 1.89e+03 | **0** | <0.001 | L |
| Parsopoulos ‡ | **3.75e-33** | 9.35e-11 | **1.87e-32** | 4.92e-09 | **4.46e-06** | 6.07e-06 | **2.45e-05** | 2.79e-05 | <0.001 | W |
| Qing | 2.99e+08 | **1.80e+05** | 4.77e+09 | **2.41e+05** | 8.10e+09 | **2.42e+05** | 1.28e+10 | **3.49e+04** | <0.001 | L |
| Quintic | 1.02e+02 | **1.86e+02** | 7.04e+03 | **2.29e+02** | 9.05e+03 | **2.27e+02** | 9.79e+03 | **2.59e+01** | <0.001 | L |
| Rana ‡ | **-4.68e+04** | -2.28e+04 | **-4.24e+04** | -9.10e+03 | **-4.26e+04** | -1.16e+04 | **2.65e+03** | 5.24e+03 | <0.001 | W |
| Salomon ° | 2.80e+01 | **2.00e-01** | 3.24e+01 | **3.00e-01** | 3.32e+01 | **3.10e-01** | 3.04e+00 | **4.81e-02** | <0.001 | L |
| YaoLiu04 ° | 5.58e+00 | **2.25e-03** | 7.04e+00 | **4.19e-02** | 7.02e+00 | **1.10e-01** | 6.33e-01 | **1.45e-01** | <0.001 | L |
| Zacharov ° | 1.34e+03 | **2.72e-01** | 1.98e+03 | **1.39e+00** | 1.95e+03 | **1.97e+00** | 3.24e+02 | **2.33e+00** | <0.001 | L |
| ZeroSum ° | **0** | 1.07e+00 | **0** | 1.44e+00 | **2.47e-01** | 1.54e+00 | **8.45e-01** | 3.22e-01 | <0.001 | W |

### Engineering problems

30 runs per algorithm, 50,000 evaluations, the same seeds (1000-1029) for both algorithms; profiles are epochs × population. LCGWO is the proposed algorithm and GWO the baseline. $p_\mathrm{Holm}$: two-sided paired Wilcoxon signed-rank test, Holm-adjusted within suite, dimension and profile; outcome W, T, L from the side of LCGWO at α = 0.05. **Bold** marks all cells of an arm only when that arm is significantly better (outcome W: LCGWO; L: GWO); ties have no bold. Values that print alike can differ beyond the three digits shown. Feas: runs with total violation CV $\le 10^{-6}$ (%). CV: mean total violation over the 30 runs. RobotGripperProblem duplicates SCPP and is excluded from the tests (no bold, no outcome). Med. feas.: median objective over the feasible runs ('–' when no run is feasible). The test ranks the 60 runs of the two algorithms feasibility first (infeasible runs by violation, feasible by objective).

**Table A171. Engineering problems, own dimension, profile 10 × 5000.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | **0** | 4.53e+01 | **4.09e+01** | – | **–** | 0.031 | L |
| CCSDP | 100 | 100 | 0 | 0 | 1.27e-02 | 1.28e-02 | 0.975 | T |
| HENDC1P | **0** | 0 | **4.18e+02** | 2.62e+04 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **1.32e+04** | 7.15e+04 | **–** | – | <0.001 | W |
| HPP | 0 | 0 | 5.46e+00 | 7.26e-01 | – | – | 0.934 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.47e+04 | **3.93e+04** | <0.001 | L |
| ODIRSP | **90** | 93 | **9.69e-02** | 6.66e-02 | **3.95e-01** | 3.05e+00 | <0.001 | W |
| OOAUP | 50 | 47 | 1.20e+00 | 1.58e+01 | -3.18e+03 | -3.44e+03 | 1.000 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.32e-01 | 5.33e-01 | 1.000 | T |
| PINBNSP | 0 | **0** | 9.65e+01 | **7.77e+01** | – | **–** | <0.001 | L |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.57e+00 | 3.57e+00 | 0.129 | T |
| PSADP | 3 | 3 | 5.26e-05 | 5.51e-05 | 2.59e+00 | 2.62e+00 | 1.000 | T |
| PVDP | 100 | **100** | 0 | **0** | 6.37e+03 | **6.09e+03** | 0.023 | L |
| RNDP | 0 | 7 | 2.70e-04 | 2.09e-03 | – | 0 | 1.000 | T |
| SCPP | **0** | 0 | **1.33e-04** | 8.03e-04 | **–** | – | <0.001 | W |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.68e+00** | 1.69e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **3.00e+03** | 3.03e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 1.33e-04 | 8.03e-04 | – | – | – | – |

**Table A172. Engineering problems, own dimension, profile 25 × 2000.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | 0 | 3.58e+01 | 3.63e+01 | – | – | 1.000 | T |
| CCSDP | 100 | 100 | 0 | 0 | 1.29e-02 | 1.27e-02 | 0.513 | T |
| HENDC1P | **0** | 0 | **5.32e+01** | 1.76e+04 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **2.14e+02** | 4.34e+04 | **–** | – | <0.001 | W |
| HPP | 3 | 0 | 1.25e+00 | 1.38e-01 | 0 | – | 1.000 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 2.03e-09 | **0** | 4.32e+04 | **3.89e+04** | <0.001 | L |
| ODIRSP | 93 | 93 | 6.46e-02 | 6.46e-02 | 3.47e-02 | 4.40e-02 | 0.316 | T |
| OOAUP | 87 | 87 | 7.41e-01 | 4.37e-01 | -3.30e+03 | -3.92e+03 | 0.744 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.32e-01 | 5.34e-01 | 1.000 | T |
| PINBNSP | 0 | **0** | 6.54e+01 | **5.50e+01** | – | **–** | 0.004 | L |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.58e+00 | 3.56e+00 | 1.000 | T |
| PSADP | 3 | 0 | 6.36e-05 | 4.49e-05 | 2.63e+00 | – | 0.513 | T |
| PVDP | 100 | **100** | 0 | **0** | 6.09e+03 | **6.07e+03** | 0.016 | L |
| RNDP | 0 | 0 | 2.93e-04 | 8.00e-04 | – | – | 1.000 | T |
| SCPP | 0 | 0 | 2.84e-04 | 3.98e-04 | – | – | 0.989 | T |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.68e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.02e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.84e-04 | 3.98e-04 | – | – | – | – |

**Table A173. Engineering problems, own dimension, profile 50 × 1000.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | 0 | 0 | 3.15e+01 | 3.35e+01 | – | – | 1.000 | T |
| CCSDP | 100 | **100** | 0 | **0** | 1.28e-02 | **1.27e-02** | 0.016 | L |
| HENDC1P | **0** | 0 | **1.52e+01** | 1.18e+04 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **2.28e+00** | 2.66e+04 | **–** | – | <0.001 | W |
| HPP | 13 | 0 | 1.24e+00 | 1.08e-01 | 0 | – | 0.503 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.24e+04 | **3.88e+04** | 0.009 | L |
| ODIRSP | 97 | 87 | 3.23e-02 | 1.29e-01 | 3.83e-02 | 3.59e-02 | 1.000 | T |
| OOAUP | 97 | 77 | 1.55e-01 | 9.83e-01 | -3.88e+03 | -4.31e+03 | 1.000 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.31e-01 | 5.36e-01 | 1.000 | T |
| PINBNSP | 0 | 0 | 5.74e+01 | 4.93e+01 | – | – | 0.082 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.58e+00 | 3.56e+00 | 0.679 | T |
| PSADP | 0 | **0** | 8.02e-05 | **5.05e-05** | – | **–** | 0.006 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.37e+03 | **6.06e+03** | 0.006 | L |
| RNDP | 0 | 0 | 3.09e-04 | 4.37e-04 | – | – | 0.053 | T |
| SCPP | 0 | **0** | 2.91e-04 | **2.30e-04** | – | **–** | 0.006 | L |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.91e-04 | 2.30e-04 | – | – | – | – |

**Table A174. Engineering problems, own dimension, profile 100 × 500.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.64e+01** | 3.46e+01 | **–** | – | 0.005 | W |
| CCSDP | 100 | 100 | 0 | 0 | 1.28e-02 | 1.27e-02 | 0.179 | T |
| HENDC1P | **0** | 0 | **2.17e+01** | 9.55e+03 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **3.33e+03** | 1.72e+04 | **–** | – | <0.001 | W |
| HPP | 10 | 7 | 2.46e-01 | 8.09e-02 | 1.00e+02 | 5.00e+01 | 0.650 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 1.60e-11 | **0** | 4.20e+04 | **3.87e+04** | 0.017 | L |
| ODIRSP | 87 | 90 | 1.29e-01 | 9.69e-02 | 3.23e-02 | 3.67e-02 | 0.650 | T |
| OOAUP | 100 | 87 | 0 | 2.35e-01 | -3.72e+03 | -4.32e+03 | 0.650 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.31e-01 | 5.30e-01 | 0.888 | T |
| PINBNSP | 0 | 0 | 5.31e+01 | 4.79e+01 | – | – | 0.232 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.58e+00 | 3.90e+00 | 0.232 | T |
| PSADP | 0 | **3** | 8.51e-05 | **4.89e-05** | – | **2.56e+00** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | 0 | 0 | 3.54e-04 | 4.43e-04 | – | – | 0.650 | T |
| SCPP | 0 | **0** | 2.94e-04 | **1.75e-04** | – | **–** | <0.001 | L |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.94e-04 | 1.75e-04 | – | – | – | – |

**Table A175. Engineering problems, own dimension, profile 200 × 250.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.15e+01** | 3.64e+01 | **–** | – | <0.001 | W |
| CCSDP | 100 | 100 | 0 | 0 | 1.28e-02 | 1.27e-02 | 0.199 | T |
| HENDC1P | **0** | 0 | **2.29e+01** | 9.29e+03 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.41e-04** | 1.32e+04 | **–** | – | <0.001 | W |
| HPP | 20 | 7 | 9.17e-01 | 2.33e-02 | 0 | 5.00e+01 | 0.847 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 1.18e-16 | **0** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 87 | 97 | 1.29e-01 | 3.23e-02 | 3.43e-02 | 4.27e-02 | 1.000 | T |
| OOAUP | 100 | 87 | 0 | 1.79e-01 | -4.42e+03 | -4.40e+03 | 1.000 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.38e-01 | 5.36e-01 | 0.847 | T |
| PINBNSP | 0 | 0 | 4.50e+01 | 4.81e+01 | – | – | 0.847 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.64e+00 | 3.88e+00 | 1.000 | T |
| PSADP | 0 | **3** | 9.56e-05 | **5.36e-05** | – | **2.56e+00** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | 0 | **0** | 3.80e-04 | **2.99e-04** | – | **–** | 0.004 | L |
| SCPP | 0 | **0** | 2.95e-04 | **1.55e-04** | – | **–** | <0.001 | L |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | 0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.95e-04 | 1.55e-04 | – | – | – | – |

**Table A176. Engineering problems, own dimension, profile 250 × 200.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.23e+01** | 3.71e+01 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.31e-02 | **1.27e-02** | 0.001 | L |
| HENDC1P | **0** | 0 | **9.18e+00** | 7.64e+04 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.53e-04** | 9.93e+03 | **–** | – | <0.001 | W |
| HPP | 17 | 10 | 1.58e+00 | 1.96e-01 | 0 | 1.00e+02 | 1.000 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 90 | **90** | 9.69e-02 | **9.69e-02** | 6.51e-02 | **3.94e-02** | 0.003 | L |
| OOAUP | 93 | 80 | 1.83e-01 | 8.18e-01 | -4.42e+03 | -4.35e+03 | 0.899 | T |
| PGTDOP | 100 | 100 | 0 | 0 | 5.34e-01 | 5.37e-01 | 1.000 | T |
| PINBNSP | 0 | 0 | 4.77e+01 | 4.87e+01 | – | – | 0.825 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.64e+00 | 3.90e+00 | 1.000 | T |
| PSADP | 0 | **0** | 9.90e-05 | **6.17e-05** | – | **–** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.41e+03 | **6.06e+03** | 0.003 | L |
| RNDP | 0 | 7 | 3.64e-04 | 3.23e-04 | – | 0 | 0.624 | T |
| SCPP | 0 | **0** | 2.86e-04 | **1.24e-04** | – | **–** | <0.001 | L |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | **100** | 100 | **0** | 0 | **1.67e+00** | 1.67e+00 | <0.001 | W |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.86e-04 | 1.24e-04 | – | – | – | – |

**Table A177. Engineering problems, own dimension, profile 500 × 100.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.06e+01** | 3.31e+01 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.32e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **6.67e+04** | 7.02e+04 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **6.03e+03** | 3.40e+04 | **–** | – | <0.001 | W |
| HPP | 13 | 10 | 7.09e-01 | 1.94e-01 | 1.00e+02 | 1.00e+02 | 0.110 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.20e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 83 | 97 | 1.61e-01 | 3.23e-02 | 6.17e-02 | 4.52e-02 | 0.131 | T |
| OOAUP | 93 | 73 | 1.86e-01 | 3.05e+00 | -3.72e+03 | -4.47e+03 | 0.501 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 5.42e-01 | **5.34e-01** | 0.012 | L |
| PINBNSP | 0 | 0 | 4.40e+01 | 4.74e+01 | – | – | 0.533 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | 100 | 100 | 0 | 0 | 3.64e+00 | 3.90e+00 | 0.501 | T |
| PSADP | 0 | **3** | 9.50e-05 | **5.31e-05** | – | **2.68e+00** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.41e+03 | **6.06e+03** | 0.001 | L |
| RNDP | 0 | **3** | 3.70e-04 | **2.19e-04** | – | **0** | <0.001 | L |
| SCPP | 0 | **0** | 2.97e-04 | **1.53e-04** | – | **–** | <0.001 | L |
| TBTDP | **100** | 100 | **0** | 0 | **2.64e+02** | 2.64e+02 | <0.001 | W |
| WBDP | 100 | 100 | 0 | 0 | 1.67e+00 | 1.67e+00 | 0.533 | T |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.01e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.97e-04 | 1.53e-04 | – | – | – | – |

**Table A178. Engineering problems, own dimension, profile 1000 × 50.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.07e+01** | 3.49e+01 | **–** | – | 0.003 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.35e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **4.46e+00** | 2.72e+05 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **4.76e-04** | 3.09e+04 | **–** | – | <0.001 | W |
| HPP | 3 | 3 | 1.61e+00 | 3.13e-02 | 1.00e+02 | 1.00e+02 | 0.685 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.20e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 90 | **93** | 9.69e-02 | **6.46e-02** | 6.89e-02 | **4.30e-02** | 0.024 | L |
| OOAUP | 90 | 80 | 3.14e-01 | 6.48e-01 | -3.72e+03 | -4.48e+03 | 0.193 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 5.41e-01 | **5.36e-01** | 0.049 | L |
| PINBNSP | 0 | 0 | 4.44e+01 | 5.00e+01 | – | – | 0.685 | T |
| PS01P | **100** | 100 | **0** | 0 | **2.00e+00** | 2.00e+00 | <0.001 | W |
| PS02P | **100** | 100 | **0** | 0 | **3.90e+00** | 4.41e+00 | 0.007 | W |
| PSADP | 0 | **0** | 9.90e-05 | **5.24e-05** | – | **–** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.41e+03 | **6.06e+03** | <0.001 | L |
| RNDP | 3 | **7** | 3.76e-04 | **2.32e-04** | 0 | **0** | <0.001 | L |
| SCPP | 0 | **0** | 2.97e-04 | **1.35e-04** | – | **–** | <0.001 | L |
| TBTDP | 100 | 100 | 0 | 0 | 2.64e+02 | 2.64e+02 | 0.685 | T |
| WBDP | 100 | 100 | 0 | 0 | 1.70e+00 | 1.67e+00 | 0.685 | T |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.00e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.97e-04 | 1.35e-04 | – | – | – | – |

**Table A179. Engineering problems, own dimension, profile 2000 × 25.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.16e+01** | 3.72e+01 | **–** | – | 0.004 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.34e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | **0** | 0 | **6.67e+04** | 2.75e+05 | **–** | – | <0.001 | W |
| HENDC2P | **0** | 0 | **1.98e+04** | 1.63e+05 | **–** | – | 0.001 | W |
| HPP | 17 | 7 | 4.61e-01 | 1.68e-02 | 0 | 5.00e+01 | 0.565 | T |
| MDCBDP | **100** | 100 | **0** | 0 | **2.35e-01** | 2.35e-01 | <0.001 | W |
| MPBP | 100 | **100** | 0 | **0** | 4.19e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 67 | **93** | 3.23e-01 | **6.46e-02** | 1.01e-01 | **4.42e-02** | 0.002 | L |
| OOAUP | 67 | 60 | 1.49e+00 | 1.02e+00 | -4.36e+03 | -4.51e+03 | 0.268 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 5.47e-01 | **5.34e-01** | 0.009 | L |
| PINBNSP | **0** | 0 | **3.86e+01** | 5.46e+01 | **–** | – | 0.008 | W |
| PS01P | 100 | 100 | 0 | 0 | 2.00e+00 | 2.00e+00 | 0.055 | T |
| PS02P | 100 | 100 | 0 | 0 | 4.00e+00 | 3.90e+00 | 0.294 | T |
| PSADP | 0 | **0** | 9.78e-05 | **6.28e-05** | – | **–** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.59e+03 | **6.06e+03** | 0.001 | L |
| RNDP | 0 | **3** | 3.94e-04 | **2.13e-04** | – | **0** | <0.001 | L |
| SCPP | 0 | **0** | 2.97e-04 | **1.23e-04** | – | **–** | <0.001 | L |
| TBTDP | 100 | **100** | 0 | **0** | 2.64e+02 | **2.64e+02** | 0.023 | L |
| WBDP | 100 | 100 | 0 | 0 | 1.81e+00 | 1.67e+00 | 0.072 | T |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.00e+03 | <0.001 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 2.97e-04 | 1.23e-04 | – | – | – | – |

**Table A180. Engineering problems, own dimension, profile 5000 × 10.**

| Problem | Feas LCGWO | Feas GWO | CV LCGWO | CV GWO | Med. feas. LCGWO | Med. feas. GWO | p_Holm | Outcome |
|:--|--:|--:|--:|--:|--:|--:|--:|:-:|
| BPSP | **0** | 0 | **2.46e+01** | 4.43e+01 | **–** | – | <0.001 | W |
| CCSDP | 100 | **100** | 0 | **0** | 1.43e-02 | **1.27e-02** | <0.001 | L |
| HENDC1P | 0 | **0** | 5.34e+05 | **2.05e+05** | – | **–** | 0.002 | L |
| HENDC2P | **0** | 0 | **2.75e+04** | 1.32e+05 | **–** | – | 0.038 | W |
| HPP | 7 | **0** | 1.07e+01 | **7.87e-02** | 0 | **–** | 0.001 | L |
| MDCBDP | 100 | 100 | 0 | 0 | 2.35e-01 | 2.35e-01 | 0.245 | T |
| MPBP | 100 | **100** | 0 | **0** | 4.23e+04 | **3.86e+04** | <0.001 | L |
| ODIRSP | 70 | **90** | 2.91e-01 | **9.69e-02** | 1.16e-01 | **4.53e-02** | <0.001 | L |
| OOAUP | 50 | 43 | 3.39e+00 | 7.67e+00 | -2.47e+03 | -4.50e+03 | 0.658 | T |
| PGTDOP | 100 | **100** | 0 | **0** | 7.83e-01 | **5.37e-01** | <0.001 | L |
| PINBNSP | 0 | 0 | 5.60e+01 | 5.01e+01 | – | – | 0.112 | T |
| PS01P | 100 | 100 | 0 | 0 | 2.00e+00 | 2.00e+00 | 0.245 | T |
| PS02P | 100 | 100 | 0 | 0 | 4.61e+00 | 4.07e+00 | 0.245 | T |
| PSADP | 0 | **0** | 9.90e-05 | **7.96e-05** | – | **–** | <0.001 | L |
| PVDP | 100 | **100** | 0 | **0** | 6.86e+03 | **6.06e+03** | <0.001 | L |
| RNDP | 0 | **7** | 3.79e-04 | **4.88e-04** | – | **0** | <0.001 | L |
| SCPP | 0 | **0** | 1.63e-03 | **1.11e-04** | – | **–** | <0.001 | L |
| TBTDP | 100 | **100** | 0 | **0** | 2.64e+02 | **2.64e+02** | <0.001 | L |
| WBDP | 100 | **100** | 0 | **0** | 2.32e+00 | **1.67e+00** | <0.001 | L |
| WMSRP | **100** | 100 | **0** | 0 | **2.99e+03** | 3.00e+03 | 0.012 | W |
| RobotGripperProblem (duplicate of SCPP; not tested) | 0 | 0 | 1.63e-03 | 1.11e-04 | – | – | – | – |

## Appendix B. Ablation Tests

W/T/L from the side of the first arm of each contrast (paired Wilcoxon signed-rank, Holm within contrast, suite, dimension and profile; each contrast is its own family). Mean A12: mean Vargha-Delaney A12 over the problems of the row, the probability that the first arm is better (0.5 = no difference). Rows are profiles (epochs × population); no per-problem values.

### LC-noMem vs GWO (schedule only)

**Table B1. LC-noMem vs GWO, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 1 | 0 | 0.885 |
| 25 × 2000 | 9 | 2 | 0 | 0.904 |
| 50 × 1000 | 11 | 0 | 0 | 0.924 |
| 100 × 500 | 11 | 0 | 0 | 0.933 |
| 200 × 250 | 11 | 0 | 0 | 0.937 |
| 250 × 200 | 11 | 0 | 0 | 0.932 |
| 500 × 100 | 11 | 0 | 0 | 0.905 |
| 1000 × 50 | 9 | 2 | 0 | 0.867 |
| 2000 × 25 | 7 | 3 | 1 | 0.765 |
| 5000 × 10 | 0 | 0 | 11 | 0.081 |

**Table B2. LC-noMem vs GWO, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 2 | 0 | 0.769 |
| 25 × 2000 | 11 | 0 | 0 | 0.951 |
| 50 × 1000 | 11 | 0 | 0 | 0.960 |
| 100 × 500 | 10 | 1 | 0 | 0.936 |
| 200 × 250 | 11 | 0 | 0 | 0.958 |
| 250 × 200 | 11 | 0 | 0 | 0.955 |
| 500 × 100 | 11 | 0 | 0 | 0.924 |
| 1000 × 50 | 8 | 3 | 0 | 0.858 |
| 2000 × 25 | 7 | 3 | 1 | 0.735 |
| 5000 × 10 | 0 | 0 | 11 | 0.049 |

**Table B3. LC-noMem vs GWO, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 7 | 0 | 0.617 |
| 25 × 2000 | 10 | 1 | 0 | 0.916 |
| 50 × 1000 | 10 | 1 | 0 | 0.906 |
| 100 × 500 | 11 | 0 | 0 | 0.943 |
| 200 × 250 | 11 | 0 | 0 | 0.957 |
| 250 × 200 | 10 | 1 | 0 | 0.920 |
| 500 × 100 | 11 | 0 | 0 | 0.914 |
| 1000 × 50 | 9 | 2 | 0 | 0.859 |
| 2000 × 25 | 6 | 4 | 1 | 0.679 |
| 5000 × 10 | 0 | 0 | 11 | 0.007 |

**Table B4. LC-noMem vs GWO, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 0 | 0.572 |
| 25 × 2000 | 10 | 0 | 1 | 0.805 |
| 50 × 1000 | 10 | 0 | 1 | 0.892 |
| 100 × 500 | 10 | 0 | 1 | 0.899 |
| 200 × 250 | 10 | 0 | 1 | 0.882 |
| 250 × 200 | 10 | 1 | 0 | 0.880 |
| 500 × 100 | 10 | 1 | 0 | 0.884 |
| 1000 × 50 | 9 | 1 | 1 | 0.842 |
| 2000 × 25 | 3 | 7 | 1 | 0.591 |
| 5000 × 10 | 0 | 0 | 11 | 0.005 |

**Table B5. LC-noMem vs GWO, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 0 | 0.576 |
| 25 × 2000 | 5 | 5 | 1 | 0.624 |
| 50 × 1000 | 10 | 0 | 1 | 0.833 |
| 100 × 500 | 10 | 0 | 1 | 0.883 |
| 200 × 250 | 10 | 0 | 1 | 0.863 |
| 250 × 200 | 10 | 0 | 1 | 0.873 |
| 500 × 100 | 9 | 1 | 1 | 0.825 |
| 1000 × 50 | 8 | 1 | 2 | 0.737 |
| 2000 × 25 | 0 | 6 | 5 | 0.322 |
| 5000 × 10 | 0 | 0 | 11 | 0.000 |

**Table B6. LC-noMem vs GWO, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 0 | 0.553 |
| 25 × 2000 | 1 | 9 | 1 | 0.539 |
| 50 × 1000 | 10 | 0 | 1 | 0.734 |
| 100 × 500 | 10 | 0 | 1 | 0.864 |
| 200 × 250 | 10 | 0 | 1 | 0.874 |
| 250 × 200 | 10 | 0 | 1 | 0.868 |
| 500 × 100 | 9 | 0 | 2 | 0.826 |
| 1000 × 50 | 8 | 1 | 2 | 0.691 |
| 2000 × 25 | 0 | 2 | 9 | 0.158 |
| 5000 × 10 | 0 | 0 | 11 | 0.000 |

**Table B7. LC-noMem vs GWO, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 13 | 17 | 0 | 0.682 |
| 25 × 2000 | 12 | 18 | 0 | 0.744 |
| 50 × 1000 | 19 | 10 | 1 | 0.746 |
| 100 × 500 | 14 | 16 | 0 | 0.727 |
| 200 × 250 | 14 | 15 | 1 | 0.726 |
| 250 × 200 | 14 | 14 | 2 | 0.703 |
| 500 × 100 | 10 | 17 | 3 | 0.670 |
| 1000 × 50 | 10 | 18 | 2 | 0.636 |
| 2000 × 25 | 9 | 16 | 5 | 0.570 |
| 5000 × 10 | 1 | 7 | 22 | 0.212 |

**Table B8. LC-noMem vs GWO, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 19 | 1 | 0.654 |
| 25 × 2000 | 14 | 15 | 1 | 0.722 |
| 50 × 1000 | 14 | 15 | 1 | 0.721 |
| 100 × 500 | 17 | 12 | 1 | 0.728 |
| 200 × 250 | 15 | 14 | 1 | 0.711 |
| 250 × 200 | 16 | 13 | 1 | 0.719 |
| 500 × 100 | 13 | 16 | 1 | 0.689 |
| 1000 × 50 | 16 | 10 | 4 | 0.653 |
| 2000 × 25 | 11 | 12 | 7 | 0.528 |
| 5000 × 10 | 1 | 1 | 28 | 0.137 |

**Table B9. LC-noMem vs GWO, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 27 | 0 | 0.567 |
| 25 × 2000 | 15 | 14 | 1 | 0.666 |
| 50 × 1000 | 16 | 13 | 1 | 0.733 |
| 100 × 500 | 16 | 13 | 1 | 0.729 |
| 200 × 250 | 18 | 11 | 1 | 0.735 |
| 250 × 200 | 17 | 11 | 2 | 0.708 |
| 500 × 100 | 15 | 13 | 2 | 0.676 |
| 1000 × 50 | 11 | 15 | 4 | 0.629 |
| 2000 × 25 | 4 | 18 | 8 | 0.473 |
| 5000 × 10 | 1 | 2 | 27 | 0.091 |

**Table B10. LC-noMem vs GWO, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 27 | 2 | 0.538 |
| 25 × 2000 | 9 | 19 | 2 | 0.610 |
| 50 × 1000 | 16 | 11 | 3 | 0.684 |
| 100 × 500 | 15 | 13 | 2 | 0.722 |
| 200 × 250 | 19 | 8 | 3 | 0.725 |
| 250 × 200 | 18 | 10 | 2 | 0.741 |
| 500 × 100 | 16 | 12 | 2 | 0.688 |
| 1000 × 50 | 10 | 15 | 5 | 0.627 |
| 2000 × 25 | 5 | 14 | 11 | 0.410 |
| 5000 × 10 | 0 | 4 | 26 | 0.080 |

**Table B11. LC-noMem vs GWO, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 26 | 3 | 0.495 |
| 25 × 2000 | 5 | 20 | 5 | 0.537 |
| 50 × 1000 | 13 | 13 | 4 | 0.601 |
| 100 × 500 | 18 | 8 | 4 | 0.681 |
| 200 × 250 | 20 | 6 | 4 | 0.713 |
| 250 × 200 | 20 | 6 | 4 | 0.730 |
| 500 × 100 | 18 | 7 | 5 | 0.687 |
| 1000 × 50 | 14 | 10 | 6 | 0.592 |
| 2000 × 25 | 0 | 15 | 15 | 0.244 |
| 5000 × 10 | 0 | 3 | 27 | 0.059 |

**Table B12. LC-noMem vs GWO, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 32 | 0 | 0.578 |
| 25 × 2000 | 10 | 25 | 1 | 0.649 |
| 50 × 1000 | 15 | 21 | 0 | 0.675 |
| 100 × 500 | 11 | 25 | 0 | 0.635 |
| 200 × 250 | 10 | 26 | 0 | 0.626 |
| 250 × 200 | 11 | 24 | 1 | 0.629 |
| 500 × 100 | 9 | 27 | 0 | 0.615 |
| 1000 × 50 | 8 | 26 | 2 | 0.590 |
| 2000 × 25 | 6 | 21 | 9 | 0.505 |
| 5000 × 10 | 2 | 6 | 28 | 0.170 |

**Table B13. LC-noMem vs GWO, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 31 | 1 | 0.577 |
| 25 × 2000 | 13 | 21 | 2 | 0.627 |
| 50 × 1000 | 12 | 20 | 4 | 0.619 |
| 100 × 500 | 13 | 20 | 3 | 0.634 |
| 200 × 250 | 12 | 19 | 5 | 0.613 |
| 250 × 200 | 12 | 20 | 4 | 0.604 |
| 500 × 100 | 12 | 20 | 4 | 0.611 |
| 1000 × 50 | 12 | 19 | 5 | 0.559 |
| 2000 × 25 | 9 | 11 | 16 | 0.410 |
| 5000 × 10 | 3 | 5 | 28 | 0.164 |

**Table B14. LC-noMem vs GWO, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 27 | 4 | 0.482 |
| 25 × 2000 | 14 | 14 | 7 | 0.544 |
| 50 × 1000 | 12 | 13 | 10 | 0.543 |
| 100 × 500 | 12 | 15 | 8 | 0.571 |
| 200 × 250 | 13 | 14 | 8 | 0.570 |
| 250 × 200 | 12 | 16 | 7 | 0.576 |
| 500 × 100 | 12 | 13 | 10 | 0.552 |
| 1000 × 50 | 10 | 12 | 13 | 0.480 |
| 2000 × 25 | 7 | 5 | 23 | 0.306 |
| 5000 × 10 | 2 | 5 | 28 | 0.138 |

**Table B15. LC-noMem vs GWO, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 17 | 17 | 0.335 |
| 25 × 2000 | 8 | 9 | 18 | 0.380 |
| 50 × 1000 | 12 | 8 | 15 | 0.417 |
| 100 × 500 | 12 | 6 | 17 | 0.451 |
| 200 × 250 | 11 | 7 | 17 | 0.463 |
| 250 × 200 | 12 | 7 | 16 | 0.458 |
| 500 × 100 | 9 | 9 | 17 | 0.427 |
| 1000 × 50 | 9 | 8 | 18 | 0.371 |
| 2000 × 25 | 7 | 6 | 22 | 0.274 |
| 5000 × 10 | 2 | 6 | 27 | 0.142 |

**Table B16. LC-noMem vs GWO, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 12 | 20 | 0.262 |
| 25 × 2000 | 6 | 6 | 21 | 0.282 |
| 50 × 1000 | 7 | 8 | 18 | 0.317 |
| 100 × 500 | 8 | 7 | 18 | 0.353 |
| 200 × 250 | 9 | 7 | 17 | 0.395 |
| 250 × 200 | 10 | 7 | 16 | 0.400 |
| 500 × 100 | 9 | 5 | 19 | 0.380 |
| 1000 × 50 | 8 | 5 | 20 | 0.325 |
| 2000 × 25 | 8 | 4 | 21 | 0.303 |
| 5000 × 10 | 2 | 6 | 25 | 0.147 |

**Table B17. LC-noMem vs GWO, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 11 | 20 | 0.243 |
| 25 × 2000 | 6 | 6 | 20 | 0.264 |
| 50 × 1000 | 7 | 4 | 21 | 0.266 |
| 100 × 500 | 7 | 6 | 19 | 0.290 |
| 200 × 250 | 8 | 5 | 19 | 0.326 |
| 250 × 200 | 7 | 6 | 19 | 0.320 |
| 500 × 100 | 7 | 7 | 18 | 0.325 |
| 1000 × 50 | 9 | 2 | 21 | 0.313 |
| 2000 × 25 | 8 | 3 | 21 | 0.287 |
| 5000 × 10 | 3 | 4 | 25 | 0.136 |

**Table B18. LC-noMem vs GWO, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 8 | 11 | 1 | 0.670 |
| 25 × 2000 | 8 | 9 | 3 | 0.648 |
| 50 × 1000 | 10 | 6 | 4 | 0.654 |
| 100 × 500 | 9 | 6 | 5 | 0.615 |
| 200 × 250 | 8 | 7 | 5 | 0.599 |
| 250 × 200 | 8 | 6 | 6 | 0.580 |
| 500 × 100 | 8 | 5 | 7 | 0.545 |
| 1000 × 50 | 6 | 5 | 9 | 0.466 |
| 2000 × 25 | 4 | 3 | 13 | 0.353 |
| 5000 × 10 | 0 | 2 | 18 | 0.117 |

### LC-full vs LC-noMem (memory total)

**Table B19. LC-full vs LC-noMem, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 10 | 1 | 0.403 |
| 25 × 2000 | 0 | 10 | 1 | 0.484 |
| 50 × 1000 | 0 | 7 | 4 | 0.389 |
| 100 × 500 | 0 | 11 | 0 | 0.467 |
| 200 × 250 | 0 | 11 | 0 | 0.496 |
| 250 × 200 | 0 | 11 | 0 | 0.507 |
| 500 × 100 | 0 | 10 | 1 | 0.493 |
| 1000 × 50 | 0 | 11 | 0 | 0.486 |
| 2000 × 25 | 3 | 8 | 0 | 0.570 |
| 5000 × 10 | 9 | 2 | 0 | 0.890 |

**Table B20. LC-full vs LC-noMem, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 6 | 5 | 0.306 |
| 25 × 2000 | 0 | 8 | 3 | 0.313 |
| 50 × 1000 | 0 | 8 | 3 | 0.397 |
| 100 × 500 | 0 | 7 | 4 | 0.374 |
| 200 × 250 | 0 | 7 | 4 | 0.381 |
| 250 × 200 | 0 | 7 | 4 | 0.409 |
| 500 × 100 | 0 | 7 | 4 | 0.363 |
| 1000 × 50 | 1 | 8 | 2 | 0.454 |
| 2000 × 25 | 5 | 5 | 1 | 0.652 |
| 5000 × 10 | 10 | 1 | 0 | 0.900 |

**Table B21. LC-full vs LC-noMem, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 2 | 8 | 0.306 |
| 25 × 2000 | 1 | 3 | 7 | 0.254 |
| 50 × 1000 | 1 | 2 | 8 | 0.265 |
| 100 × 500 | 0 | 6 | 5 | 0.299 |
| 200 × 250 | 0 | 6 | 5 | 0.315 |
| 250 × 200 | 2 | 5 | 4 | 0.361 |
| 500 × 100 | 2 | 4 | 5 | 0.358 |
| 1000 × 50 | 3 | 4 | 4 | 0.481 |
| 2000 × 25 | 7 | 1 | 3 | 0.690 |
| 5000 × 10 | 8 | 3 | 0 | 0.873 |

**Table B22. LC-full vs LC-noMem, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 1 | 9 | 0.249 |
| 25 × 2000 | 0 | 2 | 9 | 0.189 |
| 50 × 1000 | 0 | 1 | 10 | 0.150 |
| 100 × 500 | 0 | 1 | 10 | 0.178 |
| 200 × 250 | 1 | 5 | 5 | 0.284 |
| 250 × 200 | 0 | 7 | 4 | 0.329 |
| 500 × 100 | 5 | 2 | 4 | 0.447 |
| 1000 × 50 | 6 | 1 | 4 | 0.612 |
| 2000 × 25 | 7 | 0 | 4 | 0.684 |
| 5000 × 10 | 10 | 1 | 0 | 0.928 |

**Table B23. LC-full vs LC-noMem, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 0 | 9 | 0.247 |
| 25 × 2000 | 1 | 1 | 9 | 0.197 |
| 50 × 1000 | 0 | 0 | 11 | 0.133 |
| 100 × 500 | 0 | 0 | 11 | 0.122 |
| 200 × 250 | 0 | 6 | 5 | 0.223 |
| 250 × 200 | 0 | 6 | 5 | 0.263 |
| 500 × 100 | 2 | 5 | 4 | 0.471 |
| 1000 × 50 | 7 | 0 | 4 | 0.644 |
| 2000 × 25 | 7 | 2 | 2 | 0.747 |
| 5000 × 10 | 10 | 1 | 0 | 0.947 |

**Table B24. LC-full vs LC-noMem, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 1 | 9 | 0.220 |
| 25 × 2000 | 0 | 2 | 9 | 0.178 |
| 50 × 1000 | 0 | 1 | 10 | 0.116 |
| 100 × 500 | 0 | 1 | 10 | 0.125 |
| 200 × 250 | 0 | 1 | 10 | 0.154 |
| 250 × 200 | 0 | 2 | 9 | 0.193 |
| 500 × 100 | 0 | 8 | 3 | 0.352 |
| 1000 × 50 | 7 | 1 | 3 | 0.665 |
| 2000 × 25 | 8 | 1 | 2 | 0.785 |
| 5000 × 10 | 10 | 1 | 0 | 0.946 |

**Table B25. LC-full vs LC-noMem, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 27 | 2 | 0.474 |
| 25 × 2000 | 0 | 28 | 2 | 0.440 |
| 50 × 1000 | 0 | 26 | 4 | 0.439 |
| 100 × 500 | 1 | 27 | 2 | 0.457 |
| 200 × 250 | 3 | 25 | 2 | 0.478 |
| 250 × 200 | 2 | 25 | 3 | 0.485 |
| 500 × 100 | 1 | 29 | 0 | 0.478 |
| 1000 × 50 | 0 | 27 | 3 | 0.457 |
| 2000 × 25 | 2 | 28 | 0 | 0.535 |
| 5000 × 10 | 16 | 14 | 0 | 0.752 |

**Table B26. LC-full vs LC-noMem, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 20 | 6 | 0.473 |
| 25 × 2000 | 2 | 24 | 4 | 0.455 |
| 50 × 1000 | 4 | 21 | 5 | 0.453 |
| 100 × 500 | 4 | 18 | 8 | 0.430 |
| 200 × 250 | 3 | 20 | 7 | 0.445 |
| 250 × 200 | 2 | 22 | 6 | 0.441 |
| 500 × 100 | 7 | 17 | 6 | 0.486 |
| 1000 × 50 | 4 | 22 | 4 | 0.514 |
| 2000 × 25 | 11 | 16 | 3 | 0.617 |
| 5000 × 10 | 24 | 5 | 1 | 0.852 |

**Table B27. LC-full vs LC-noMem, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 21 | 5 | 0.493 |
| 25 × 2000 | 6 | 18 | 6 | 0.441 |
| 50 × 1000 | 3 | 20 | 7 | 0.414 |
| 100 × 500 | 2 | 19 | 9 | 0.419 |
| 200 × 250 | 4 | 16 | 10 | 0.406 |
| 250 × 200 | 2 | 19 | 9 | 0.429 |
| 500 × 100 | 7 | 15 | 8 | 0.484 |
| 1000 × 50 | 7 | 17 | 6 | 0.545 |
| 2000 × 25 | 16 | 9 | 5 | 0.662 |
| 5000 × 10 | 23 | 5 | 2 | 0.834 |

**Table B28. LC-full vs LC-noMem, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 5 | 15 | 10 | 0.418 |
| 25 × 2000 | 4 | 18 | 8 | 0.451 |
| 50 × 1000 | 5 | 15 | 10 | 0.415 |
| 100 × 500 | 6 | 13 | 11 | 0.414 |
| 200 × 250 | 7 | 15 | 8 | 0.447 |
| 250 × 200 | 6 | 17 | 7 | 0.440 |
| 500 × 100 | 10 | 12 | 8 | 0.511 |
| 1000 × 50 | 14 | 9 | 7 | 0.601 |
| 2000 × 25 | 19 | 7 | 4 | 0.709 |
| 5000 × 10 | 24 | 3 | 3 | 0.844 |

**Table B29. LC-full vs LC-noMem, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 14 | 13 | 0.337 |
| 25 × 2000 | 4 | 15 | 11 | 0.399 |
| 50 × 1000 | 5 | 14 | 11 | 0.417 |
| 100 × 500 | 8 | 9 | 13 | 0.425 |
| 200 × 250 | 7 | 9 | 14 | 0.435 |
| 250 × 200 | 8 | 10 | 12 | 0.446 |
| 500 × 100 | 11 | 13 | 6 | 0.547 |
| 1000 × 50 | 16 | 9 | 5 | 0.661 |
| 2000 × 25 | 22 | 6 | 2 | 0.800 |
| 5000 × 10 | 24 | 5 | 1 | 0.876 |

**Table B30. LC-full vs LC-noMem, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 34 | 1 | 0.494 |
| 25 × 2000 | 1 | 34 | 1 | 0.494 |
| 50 × 1000 | 1 | 32 | 3 | 0.457 |
| 100 × 500 | 1 | 32 | 3 | 0.472 |
| 200 × 250 | 2 | 34 | 0 | 0.486 |
| 250 × 200 | 2 | 33 | 1 | 0.498 |
| 500 × 100 | 2 | 33 | 1 | 0.487 |
| 1000 × 50 | 3 | 31 | 2 | 0.497 |
| 2000 × 25 | 4 | 29 | 3 | 0.543 |
| 5000 × 10 | 23 | 13 | 0 | 0.808 |

**Table B31. LC-full vs LC-noMem, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 18 | 11 | 0.472 |
| 25 × 2000 | 5 | 21 | 10 | 0.444 |
| 50 × 1000 | 1 | 27 | 8 | 0.414 |
| 100 × 500 | 1 | 27 | 8 | 0.419 |
| 200 × 250 | 2 | 24 | 10 | 0.423 |
| 250 × 200 | 2 | 24 | 10 | 0.422 |
| 500 × 100 | 2 | 24 | 10 | 0.423 |
| 1000 × 50 | 4 | 25 | 7 | 0.463 |
| 2000 × 25 | 12 | 21 | 3 | 0.635 |
| 5000 × 10 | 24 | 11 | 1 | 0.838 |

**Table B32. LC-full vs LC-noMem, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 19 | 9 | 0.524 |
| 25 × 2000 | 6 | 20 | 9 | 0.479 |
| 50 × 1000 | 5 | 21 | 9 | 0.434 |
| 100 × 500 | 4 | 20 | 11 | 0.403 |
| 200 × 250 | 4 | 20 | 11 | 0.401 |
| 250 × 200 | 4 | 21 | 10 | 0.403 |
| 500 × 100 | 3 | 25 | 7 | 0.450 |
| 1000 × 50 | 10 | 20 | 5 | 0.553 |
| 2000 × 25 | 23 | 10 | 2 | 0.759 |
| 5000 × 10 | 29 | 6 | 0 | 0.898 |

**Table B33. LC-full vs LC-noMem, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 21 | 5 | 0.559 |
| 25 × 2000 | 9 | 20 | 6 | 0.504 |
| 50 × 1000 | 6 | 13 | 16 | 0.391 |
| 100 × 500 | 7 | 12 | 16 | 0.388 |
| 200 × 250 | 7 | 16 | 12 | 0.411 |
| 250 × 200 | 6 | 18 | 11 | 0.438 |
| 500 × 100 | 7 | 21 | 7 | 0.526 |
| 1000 × 50 | 17 | 12 | 6 | 0.652 |
| 2000 × 25 | 21 | 8 | 6 | 0.748 |
| 5000 × 10 | 26 | 9 | 0 | 0.883 |

**Table B34. LC-full vs LC-noMem, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 11 | 16 | 6 | 0.573 |
| 25 × 2000 | 13 | 14 | 6 | 0.580 |
| 50 × 1000 | 7 | 17 | 9 | 0.464 |
| 100 × 500 | 5 | 14 | 14 | 0.382 |
| 200 × 250 | 5 | 14 | 14 | 0.395 |
| 250 × 200 | 5 | 18 | 10 | 0.412 |
| 500 × 100 | 9 | 20 | 4 | 0.563 |
| 1000 × 50 | 19 | 8 | 6 | 0.699 |
| 2000 × 25 | 20 | 11 | 2 | 0.785 |
| 5000 × 10 | 28 | 5 | 0 | 0.906 |

**Table B35. LC-full vs LC-noMem, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 16 | 11 | 5 | 0.661 |
| 25 × 2000 | 16 | 13 | 3 | 0.694 |
| 50 × 1000 | 13 | 11 | 8 | 0.576 |
| 100 × 500 | 7 | 13 | 12 | 0.463 |
| 200 × 250 | 7 | 13 | 12 | 0.457 |
| 250 × 200 | 8 | 14 | 10 | 0.475 |
| 500 × 100 | 8 | 19 | 5 | 0.555 |
| 1000 × 50 | 18 | 11 | 3 | 0.747 |
| 2000 × 25 | 26 | 5 | 1 | 0.857 |
| 5000 × 10 | 27 | 4 | 1 | 0.913 |

**Table B36. LC-full vs LC-noMem, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 17 | 2 | 0.474 |
| 25 × 2000 | 0 | 15 | 5 | 0.425 |
| 50 × 1000 | 0 | 15 | 5 | 0.422 |
| 100 × 500 | 0 | 17 | 3 | 0.435 |
| 200 × 250 | 1 | 15 | 4 | 0.422 |
| 250 × 200 | 1 | 15 | 4 | 0.458 |
| 500 × 100 | 0 | 17 | 3 | 0.456 |
| 1000 × 50 | 2 | 16 | 2 | 0.513 |
| 2000 × 25 | 6 | 12 | 2 | 0.559 |
| 5000 × 10 | 11 | 9 | 0 | 0.740 |

### LC-full vs LC-noUpd (adaptation)

**Table B37. LC-full vs LC-noUpd, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 11 | 0 | 0.480 |
| 25 × 2000 | 0 | 10 | 1 | 0.421 |
| 50 × 1000 | 0 | 10 | 1 | 0.416 |
| 100 × 500 | 0 | 11 | 0 | 0.504 |
| 200 × 250 | 0 | 11 | 0 | 0.551 |
| 250 × 200 | 0 | 11 | 0 | 0.555 |
| 500 × 100 | 0 | 11 | 0 | 0.562 |
| 1000 × 50 | 1 | 10 | 0 | 0.569 |
| 2000 × 25 | 3 | 8 | 0 | 0.605 |
| 5000 × 10 | 10 | 1 | 0 | 0.791 |

**Table B38. LC-full vs LC-noUpd, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 11 | 0 | 0.555 |
| 25 × 2000 | 2 | 8 | 1 | 0.577 |
| 50 × 1000 | 4 | 6 | 1 | 0.596 |
| 100 × 500 | 1 | 9 | 1 | 0.547 |
| 200 × 250 | 4 | 7 | 0 | 0.597 |
| 250 × 200 | 2 | 9 | 0 | 0.614 |
| 500 × 100 | 4 | 7 | 0 | 0.669 |
| 1000 × 50 | 7 | 4 | 0 | 0.714 |
| 2000 × 25 | 5 | 6 | 0 | 0.726 |
| 5000 × 10 | 11 | 0 | 0 | 0.882 |

**Table B39. LC-full vs LC-noUpd, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 9 | 0 | 0.575 |
| 25 × 2000 | 7 | 3 | 1 | 0.693 |
| 50 × 1000 | 7 | 3 | 1 | 0.676 |
| 100 × 500 | 5 | 5 | 1 | 0.676 |
| 200 × 250 | 6 | 5 | 0 | 0.696 |
| 250 × 200 | 6 | 5 | 0 | 0.679 |
| 500 × 100 | 5 | 6 | 0 | 0.678 |
| 1000 × 50 | 5 | 6 | 0 | 0.708 |
| 2000 × 25 | 8 | 3 | 0 | 0.732 |
| 5000 × 10 | 10 | 1 | 0 | 0.891 |

**Table B40. LC-full vs LC-noUpd, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 0 | 0.592 |
| 25 × 2000 | 9 | 1 | 1 | 0.723 |
| 50 × 1000 | 9 | 1 | 1 | 0.757 |
| 100 × 500 | 10 | 0 | 1 | 0.786 |
| 200 × 250 | 8 | 3 | 0 | 0.803 |
| 250 × 200 | 8 | 3 | 0 | 0.773 |
| 500 × 100 | 7 | 3 | 1 | 0.772 |
| 1000 × 50 | 8 | 2 | 1 | 0.793 |
| 2000 × 25 | 8 | 3 | 0 | 0.819 |
| 5000 × 10 | 11 | 0 | 0 | 0.930 |

**Table B41. LC-full vs LC-noUpd, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 0 | 0.582 |
| 25 × 2000 | 10 | 0 | 1 | 0.714 |
| 50 × 1000 | 9 | 1 | 1 | 0.768 |
| 100 × 500 | 10 | 0 | 1 | 0.809 |
| 200 × 250 | 10 | 0 | 1 | 0.841 |
| 250 × 200 | 9 | 1 | 1 | 0.854 |
| 500 × 100 | 10 | 0 | 1 | 0.822 |
| 1000 × 50 | 8 | 2 | 1 | 0.823 |
| 2000 × 25 | 10 | 0 | 1 | 0.860 |
| 5000 × 10 | 11 | 0 | 0 | 0.943 |

**Table B42. LC-full vs LC-noUpd, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 11 | 0 | 0.559 |
| 25 × 2000 | 8 | 2 | 1 | 0.666 |
| 50 × 1000 | 10 | 0 | 1 | 0.753 |
| 100 × 500 | 10 | 0 | 1 | 0.819 |
| 200 × 250 | 10 | 0 | 1 | 0.811 |
| 250 × 200 | 10 | 0 | 1 | 0.829 |
| 500 × 100 | 10 | 0 | 1 | 0.834 |
| 1000 × 50 | 10 | 0 | 1 | 0.855 |
| 2000 × 25 | 10 | 0 | 1 | 0.865 |
| 5000 × 10 | 11 | 0 | 0 | 0.950 |

**Table B43. LC-full vs LC-noUpd, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 30 | 0 | 0.496 |
| 25 × 2000 | 0 | 30 | 0 | 0.480 |
| 50 × 1000 | 0 | 30 | 0 | 0.475 |
| 100 × 500 | 1 | 28 | 1 | 0.511 |
| 200 × 250 | 2 | 28 | 0 | 0.526 |
| 250 × 200 | 1 | 28 | 1 | 0.535 |
| 500 × 100 | 0 | 29 | 1 | 0.554 |
| 1000 × 50 | 2 | 27 | 1 | 0.552 |
| 2000 × 25 | 4 | 26 | 0 | 0.593 |
| 5000 × 10 | 11 | 19 | 0 | 0.663 |

**Table B44. LC-full vs LC-noUpd, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 30 | 0 | 0.519 |
| 25 × 2000 | 1 | 28 | 1 | 0.529 |
| 50 × 1000 | 1 | 28 | 1 | 0.510 |
| 100 × 500 | 3 | 24 | 3 | 0.539 |
| 200 × 250 | 3 | 27 | 0 | 0.549 |
| 250 × 200 | 3 | 27 | 0 | 0.574 |
| 500 × 100 | 3 | 27 | 0 | 0.582 |
| 1000 × 50 | 7 | 22 | 1 | 0.610 |
| 2000 × 25 | 11 | 18 | 1 | 0.655 |
| 5000 × 10 | 21 | 9 | 0 | 0.766 |

**Table B45. LC-full vs LC-noUpd, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 30 | 0 | 0.533 |
| 25 × 2000 | 3 | 27 | 0 | 0.529 |
| 50 × 1000 | 4 | 24 | 2 | 0.543 |
| 100 × 500 | 3 | 25 | 2 | 0.551 |
| 200 × 250 | 4 | 24 | 2 | 0.572 |
| 250 × 200 | 5 | 23 | 2 | 0.571 |
| 500 × 100 | 10 | 19 | 1 | 0.604 |
| 1000 × 50 | 11 | 18 | 1 | 0.643 |
| 2000 × 25 | 17 | 12 | 1 | 0.690 |
| 5000 × 10 | 19 | 11 | 0 | 0.791 |

**Table B46. LC-full vs LC-noUpd, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 29 | 0 | 0.525 |
| 25 × 2000 | 5 | 23 | 2 | 0.549 |
| 50 × 1000 | 6 | 20 | 4 | 0.545 |
| 100 × 500 | 8 | 18 | 4 | 0.563 |
| 200 × 250 | 10 | 18 | 2 | 0.607 |
| 250 × 200 | 12 | 16 | 2 | 0.625 |
| 500 × 100 | 12 | 17 | 1 | 0.666 |
| 1000 × 50 | 19 | 10 | 1 | 0.713 |
| 2000 × 25 | 20 | 9 | 1 | 0.745 |
| 5000 × 10 | 25 | 5 | 0 | 0.849 |

**Table B47. LC-full vs LC-noUpd, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 28 | 1 | 0.549 |
| 25 × 2000 | 11 | 19 | 0 | 0.620 |
| 50 × 1000 | 10 | 16 | 4 | 0.615 |
| 100 × 500 | 16 | 10 | 4 | 0.624 |
| 200 × 250 | 17 | 11 | 2 | 0.674 |
| 250 × 200 | 14 | 15 | 1 | 0.678 |
| 500 × 100 | 19 | 10 | 1 | 0.721 |
| 1000 × 50 | 23 | 6 | 1 | 0.773 |
| 2000 × 25 | 21 | 9 | 0 | 0.816 |
| 5000 × 10 | 25 | 5 | 0 | 0.901 |

**Table B48. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 36 | 0 | 0.482 |
| 25 × 2000 | 0 | 34 | 2 | 0.431 |
| 50 × 1000 | 0 | 32 | 4 | 0.420 |
| 100 × 500 | 0 | 34 | 2 | 0.455 |
| 200 × 250 | 0 | 35 | 1 | 0.486 |
| 250 × 200 | 0 | 36 | 0 | 0.494 |
| 500 × 100 | 1 | 33 | 2 | 0.519 |
| 1000 × 50 | 3 | 33 | 0 | 0.548 |
| 2000 × 25 | 3 | 32 | 1 | 0.554 |
| 5000 × 10 | 11 | 24 | 1 | 0.648 |

**Table B49. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 6 | 30 | 0 | 0.552 |
| 25 × 2000 | 5 | 29 | 2 | 0.550 |
| 50 × 1000 | 5 | 28 | 3 | 0.532 |
| 100 × 500 | 6 | 26 | 4 | 0.528 |
| 200 × 250 | 7 | 27 | 2 | 0.543 |
| 250 × 200 | 4 | 30 | 2 | 0.557 |
| 500 × 100 | 7 | 27 | 2 | 0.591 |
| 1000 × 50 | 9 | 25 | 2 | 0.596 |
| 2000 × 25 | 9 | 25 | 2 | 0.618 |
| 5000 × 10 | 21 | 13 | 2 | 0.744 |

**Table B50. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 28 | 0 | 0.585 |
| 25 × 2000 | 13 | 20 | 2 | 0.636 |
| 50 × 1000 | 12 | 20 | 3 | 0.608 |
| 100 × 500 | 9 | 22 | 4 | 0.596 |
| 200 × 250 | 9 | 24 | 2 | 0.610 |
| 250 × 200 | 9 | 24 | 2 | 0.589 |
| 500 × 100 | 9 | 24 | 2 | 0.621 |
| 1000 × 50 | 7 | 27 | 1 | 0.623 |
| 2000 × 25 | 11 | 23 | 1 | 0.661 |
| 5000 × 10 | 23 | 12 | 0 | 0.806 |

**Table B51. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 28 | 0 | 0.571 |
| 25 × 2000 | 11 | 21 | 3 | 0.613 |
| 50 × 1000 | 15 | 16 | 4 | 0.621 |
| 100 × 500 | 15 | 15 | 5 | 0.632 |
| 200 × 250 | 16 | 17 | 2 | 0.664 |
| 250 × 200 | 14 | 19 | 2 | 0.677 |
| 500 × 100 | 17 | 15 | 3 | 0.690 |
| 1000 × 50 | 14 | 19 | 2 | 0.681 |
| 2000 × 25 | 21 | 13 | 1 | 0.728 |
| 5000 × 10 | 21 | 14 | 0 | 0.795 |

**Table B52. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 29 | 0 | 0.554 |
| 25 × 2000 | 9 | 20 | 4 | 0.589 |
| 50 × 1000 | 14 | 15 | 4 | 0.626 |
| 100 × 500 | 18 | 11 | 4 | 0.661 |
| 200 × 250 | 18 | 11 | 4 | 0.673 |
| 250 × 200 | 18 | 12 | 3 | 0.679 |
| 500 × 100 | 20 | 10 | 3 | 0.720 |
| 1000 × 50 | 20 | 10 | 3 | 0.716 |
| 2000 × 25 | 18 | 14 | 1 | 0.740 |
| 5000 × 10 | 22 | 10 | 1 | 0.811 |

**Table B53. LC-full vs LC-noUpd, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 4 | 28 | 0 | 0.560 |
| 25 × 2000 | 9 | 21 | 2 | 0.601 |
| 50 × 1000 | 17 | 10 | 5 | 0.606 |
| 100 × 500 | 16 | 13 | 3 | 0.665 |
| 200 × 250 | 17 | 13 | 2 | 0.687 |
| 250 × 200 | 21 | 8 | 3 | 0.725 |
| 500 × 100 | 20 | 9 | 3 | 0.731 |
| 1000 × 50 | 18 | 11 | 3 | 0.731 |
| 2000 × 25 | 20 | 10 | 2 | 0.745 |
| 5000 × 10 | 20 | 11 | 1 | 0.796 |

**Table B54. LC-full vs LC-noUpd, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 19 | 1 | 0.505 |
| 25 × 2000 | 2 | 14 | 4 | 0.452 |
| 50 × 1000 | 1 | 17 | 2 | 0.519 |
| 100 × 500 | 2 | 16 | 2 | 0.538 |
| 200 × 250 | 1 | 18 | 1 | 0.518 |
| 250 × 200 | 1 | 18 | 1 | 0.503 |
| 500 × 100 | 4 | 14 | 2 | 0.535 |
| 1000 × 50 | 3 | 15 | 2 | 0.557 |
| 2000 × 25 | 6 | 13 | 1 | 0.602 |
| 5000 × 10 | 10 | 10 | 0 | 0.706 |

### LC-noUpd vs LC-noMem (cauchy)

**Table B55. LC-noUpd vs LC-noMem, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 10 | 1 | 0.414 |
| 25 × 2000 | 1 | 10 | 0 | 0.590 |
| 50 × 1000 | 0 | 11 | 0 | 0.493 |
| 100 × 500 | 0 | 11 | 0 | 0.470 |
| 200 × 250 | 0 | 8 | 3 | 0.453 |
| 250 × 200 | 0 | 9 | 2 | 0.461 |
| 500 × 100 | 0 | 8 | 3 | 0.447 |
| 1000 × 50 | 1 | 6 | 4 | 0.438 |
| 2000 × 25 | 2 | 6 | 3 | 0.465 |
| 5000 × 10 | 7 | 4 | 0 | 0.793 |

**Table B56. LC-noUpd vs LC-noMem, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 4 | 7 | 0.267 |
| 25 × 2000 | 0 | 3 | 8 | 0.256 |
| 50 × 1000 | 0 | 7 | 4 | 0.339 |
| 100 × 500 | 0 | 7 | 4 | 0.358 |
| 200 × 250 | 0 | 6 | 5 | 0.313 |
| 250 × 200 | 0 | 7 | 4 | 0.318 |
| 500 × 100 | 0 | 5 | 6 | 0.263 |
| 1000 × 50 | 0 | 6 | 5 | 0.314 |
| 2000 × 25 | 4 | 2 | 5 | 0.487 |
| 5000 × 10 | 7 | 4 | 0 | 0.779 |

**Table B57. LC-noUpd vs LC-noMem, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 1 | 9 | 0.255 |
| 25 × 2000 | 0 | 1 | 10 | 0.162 |
| 50 × 1000 | 0 | 2 | 9 | 0.200 |
| 100 × 500 | 0 | 3 | 8 | 0.228 |
| 200 × 250 | 0 | 4 | 7 | 0.224 |
| 250 × 200 | 1 | 3 | 7 | 0.248 |
| 500 × 100 | 0 | 4 | 7 | 0.235 |
| 1000 × 50 | 1 | 6 | 4 | 0.331 |
| 2000 × 25 | 6 | 1 | 4 | 0.585 |
| 5000 × 10 | 7 | 3 | 1 | 0.762 |

**Table B58. LC-noUpd vs LC-noMem, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 2 | 9 | 0.198 |
| 25 × 2000 | 0 | 1 | 10 | 0.114 |
| 50 × 1000 | 0 | 1 | 10 | 0.081 |
| 100 × 500 | 0 | 1 | 10 | 0.104 |
| 200 × 250 | 0 | 2 | 9 | 0.155 |
| 250 × 200 | 0 | 3 | 8 | 0.143 |
| 500 × 100 | 0 | 1 | 10 | 0.167 |
| 1000 × 50 | 0 | 7 | 4 | 0.366 |
| 2000 × 25 | 7 | 0 | 4 | 0.585 |
| 5000 × 10 | 7 | 3 | 1 | 0.780 |

**Table B59. LC-noUpd vs LC-noMem, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 0 | 9 | 0.208 |
| 25 × 2000 | 0 | 2 | 9 | 0.135 |
| 50 × 1000 | 0 | 0 | 11 | 0.066 |
| 100 × 500 | 0 | 1 | 10 | 0.059 |
| 200 × 250 | 1 | 0 | 10 | 0.107 |
| 250 × 200 | 0 | 1 | 10 | 0.087 |
| 500 × 100 | 0 | 1 | 10 | 0.134 |
| 1000 × 50 | 0 | 7 | 4 | 0.283 |
| 2000 × 25 | 7 | 0 | 4 | 0.595 |
| 5000 × 10 | 9 | 2 | 0 | 0.832 |

**Table B60. LC-noUpd vs LC-noMem, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 1 | 9 | 0.209 |
| 25 × 2000 | 1 | 0 | 10 | 0.137 |
| 50 × 1000 | 1 | 0 | 10 | 0.086 |
| 100 × 500 | 1 | 0 | 10 | 0.093 |
| 200 × 250 | 1 | 0 | 10 | 0.088 |
| 250 × 200 | 1 | 0 | 10 | 0.100 |
| 500 × 100 | 1 | 0 | 10 | 0.118 |
| 1000 × 50 | 1 | 3 | 7 | 0.308 |
| 2000 × 25 | 7 | 2 | 2 | 0.660 |
| 5000 × 10 | 9 | 2 | 0 | 0.854 |

**Table B61. LC-noUpd vs LC-noMem, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 29 | 1 | 0.479 |
| 25 × 2000 | 0 | 26 | 4 | 0.456 |
| 50 × 1000 | 1 | 27 | 2 | 0.467 |
| 100 × 500 | 2 | 24 | 4 | 0.452 |
| 200 × 250 | 2 | 25 | 3 | 0.452 |
| 250 × 200 | 1 | 27 | 2 | 0.459 |
| 500 × 100 | 2 | 25 | 3 | 0.434 |
| 1000 × 50 | 0 | 25 | 5 | 0.406 |
| 2000 × 25 | 1 | 27 | 2 | 0.458 |
| 5000 × 10 | 11 | 18 | 1 | 0.655 |

**Table B62. LC-noUpd vs LC-noMem, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 5 | 19 | 6 | 0.455 |
| 25 × 2000 | 3 | 19 | 8 | 0.437 |
| 50 × 1000 | 3 | 21 | 6 | 0.455 |
| 100 × 500 | 3 | 17 | 10 | 0.407 |
| 200 × 250 | 4 | 16 | 10 | 0.412 |
| 250 × 200 | 1 | 22 | 7 | 0.391 |
| 500 × 100 | 3 | 19 | 8 | 0.421 |
| 1000 × 50 | 1 | 23 | 6 | 0.419 |
| 2000 × 25 | 6 | 18 | 6 | 0.517 |
| 5000 × 10 | 15 | 13 | 2 | 0.730 |

**Table B63. LC-noUpd vs LC-noMem, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 18 | 9 | 0.464 |
| 25 × 2000 | 4 | 17 | 9 | 0.425 |
| 50 × 1000 | 3 | 17 | 10 | 0.393 |
| 100 × 500 | 1 | 22 | 7 | 0.391 |
| 200 × 250 | 2 | 16 | 12 | 0.369 |
| 250 × 200 | 1 | 20 | 9 | 0.382 |
| 500 × 100 | 1 | 19 | 10 | 0.390 |
| 1000 × 50 | 4 | 20 | 6 | 0.437 |
| 2000 × 25 | 10 | 16 | 4 | 0.561 |
| 5000 × 10 | 19 | 10 | 1 | 0.758 |

**Table B64. LC-noUpd vs LC-noMem, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 16 | 12 | 0.403 |
| 25 × 2000 | 3 | 19 | 8 | 0.433 |
| 50 × 1000 | 6 | 15 | 9 | 0.420 |
| 100 × 500 | 5 | 13 | 12 | 0.391 |
| 200 × 250 | 5 | 13 | 12 | 0.387 |
| 250 × 200 | 3 | 14 | 13 | 0.366 |
| 500 × 100 | 4 | 15 | 11 | 0.364 |
| 1000 × 50 | 4 | 18 | 8 | 0.435 |
| 2000 × 25 | 15 | 11 | 4 | 0.624 |
| 5000 × 10 | 21 | 7 | 2 | 0.780 |

**Table B65. LC-noUpd vs LC-noMem, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 11 | 16 | 0.320 |
| 25 × 2000 | 2 | 15 | 13 | 0.329 |
| 50 × 1000 | 5 | 12 | 13 | 0.370 |
| 100 × 500 | 4 | 14 | 12 | 0.385 |
| 200 × 250 | 6 | 9 | 15 | 0.353 |
| 250 × 200 | 3 | 14 | 13 | 0.347 |
| 500 × 100 | 4 | 12 | 14 | 0.364 |
| 1000 × 50 | 5 | 17 | 8 | 0.443 |
| 2000 × 25 | 18 | 9 | 3 | 0.722 |
| 5000 × 10 | 23 | 5 | 2 | 0.830 |

**Table B66. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 33 | 1 | 0.512 |
| 25 × 2000 | 5 | 30 | 1 | 0.559 |
| 50 × 1000 | 4 | 31 | 1 | 0.542 |
| 100 × 500 | 2 | 34 | 0 | 0.516 |
| 200 × 250 | 2 | 32 | 2 | 0.502 |
| 250 × 200 | 2 | 31 | 3 | 0.501 |
| 500 × 100 | 2 | 31 | 3 | 0.485 |
| 1000 × 50 | 1 | 30 | 5 | 0.467 |
| 2000 × 25 | 4 | 30 | 2 | 0.512 |
| 5000 × 10 | 21 | 14 | 1 | 0.765 |

**Table B67. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 20 | 9 | 0.473 |
| 25 × 2000 | 4 | 18 | 14 | 0.402 |
| 50 × 1000 | 2 | 20 | 14 | 0.397 |
| 100 × 500 | 2 | 23 | 11 | 0.404 |
| 200 × 250 | 2 | 23 | 11 | 0.403 |
| 250 × 200 | 2 | 23 | 11 | 0.403 |
| 500 × 100 | 2 | 26 | 8 | 0.397 |
| 1000 × 50 | 2 | 26 | 8 | 0.413 |
| 2000 × 25 | 8 | 24 | 4 | 0.570 |
| 5000 × 10 | 23 | 13 | 0 | 0.801 |

**Table B68. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 15 | 11 | 0.498 |
| 25 × 2000 | 5 | 13 | 17 | 0.383 |
| 50 × 1000 | 5 | 13 | 17 | 0.362 |
| 100 × 500 | 5 | 14 | 16 | 0.342 |
| 200 × 250 | 3 | 16 | 16 | 0.353 |
| 250 × 200 | 3 | 17 | 15 | 0.353 |
| 500 × 100 | 4 | 19 | 12 | 0.372 |
| 1000 × 50 | 5 | 22 | 8 | 0.468 |
| 2000 × 25 | 19 | 11 | 5 | 0.687 |
| 5000 × 10 | 24 | 11 | 0 | 0.838 |

**Table B69. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 18 | 7 | 0.531 |
| 25 × 2000 | 9 | 13 | 13 | 0.449 |
| 50 × 1000 | 8 | 9 | 18 | 0.359 |
| 100 × 500 | 7 | 9 | 19 | 0.349 |
| 200 × 250 | 9 | 8 | 18 | 0.361 |
| 250 × 200 | 7 | 10 | 18 | 0.347 |
| 500 × 100 | 5 | 14 | 16 | 0.354 |
| 1000 × 50 | 8 | 18 | 9 | 0.510 |
| 2000 × 25 | 21 | 9 | 5 | 0.701 |
| 5000 × 10 | 25 | 10 | 0 | 0.842 |

**Table B70. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 18 | 6 | 0.557 |
| 25 × 2000 | 10 | 16 | 7 | 0.545 |
| 50 × 1000 | 8 | 10 | 15 | 0.426 |
| 100 × 500 | 6 | 10 | 17 | 0.341 |
| 200 × 250 | 6 | 8 | 19 | 0.334 |
| 250 × 200 | 5 | 11 | 17 | 0.341 |
| 500 × 100 | 5 | 12 | 16 | 0.371 |
| 1000 × 50 | 6 | 20 | 7 | 0.507 |
| 2000 × 25 | 22 | 9 | 2 | 0.758 |
| 5000 × 10 | 27 | 5 | 1 | 0.865 |

**Table B71. LC-noUpd vs LC-noMem, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 17 | 10 | 5 | 0.649 |
| 25 × 2000 | 15 | 13 | 4 | 0.667 |
| 50 × 1000 | 14 | 8 | 10 | 0.536 |
| 100 × 500 | 10 | 8 | 14 | 0.412 |
| 200 × 250 | 9 | 6 | 17 | 0.386 |
| 250 × 200 | 9 | 6 | 17 | 0.374 |
| 500 × 100 | 6 | 10 | 16 | 0.390 |
| 1000 × 50 | 7 | 22 | 3 | 0.582 |
| 2000 × 25 | 26 | 4 | 2 | 0.831 |
| 5000 × 10 | 28 | 3 | 1 | 0.898 |

**Table B72. LC-noUpd vs LC-noMem, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 17 | 1 | 0.476 |
| 25 × 2000 | 5 | 12 | 3 | 0.523 |
| 50 × 1000 | 1 | 14 | 5 | 0.435 |
| 100 × 500 | 1 | 14 | 5 | 0.411 |
| 200 × 250 | 1 | 12 | 7 | 0.401 |
| 250 × 200 | 1 | 15 | 4 | 0.448 |
| 500 × 100 | 0 | 17 | 3 | 0.409 |
| 1000 × 50 | 0 | 18 | 2 | 0.425 |
| 2000 × 25 | 1 | 17 | 2 | 0.468 |
| 5000 × 10 | 4 | 15 | 1 | 0.586 |

### LC-full vs LC-lin (schedule mem)

**Table B73. LC-full vs LC-lin, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 11 | 0 | 0.525 |
| 25 × 2000 | 1 | 9 | 1 | 0.498 |
| 50 × 1000 | 0 | 11 | 0 | 0.469 |
| 100 × 500 | 0 | 11 | 0 | 0.507 |
| 200 × 250 | 0 | 11 | 0 | 0.534 |
| 250 × 200 | 1 | 10 | 0 | 0.523 |
| 500 × 100 | 0 | 11 | 0 | 0.510 |
| 1000 × 50 | 0 | 11 | 0 | 0.516 |
| 2000 × 25 | 0 | 11 | 0 | 0.526 |
| 5000 × 10 | 0 | 11 | 0 | 0.507 |

**Table B74. LC-full vs LC-lin, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 6 | 5 | 0 | 0.696 |
| 25 × 2000 | 6 | 4 | 1 | 0.713 |
| 50 × 1000 | 4 | 6 | 1 | 0.630 |
| 100 × 500 | 1 | 10 | 0 | 0.609 |
| 200 × 250 | 1 | 10 | 0 | 0.591 |
| 250 × 200 | 4 | 7 | 0 | 0.618 |
| 500 × 100 | 1 | 10 | 0 | 0.576 |
| 1000 × 50 | 1 | 10 | 0 | 0.594 |
| 2000 × 25 | 0 | 11 | 0 | 0.526 |
| 5000 × 10 | 1 | 10 | 0 | 0.553 |

**Table B75. LC-full vs LC-lin, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 8 | 3 | 0 | 0.750 |
| 25 × 2000 | 9 | 1 | 1 | 0.822 |
| 50 × 1000 | 8 | 2 | 1 | 0.753 |
| 100 × 500 | 5 | 6 | 0 | 0.694 |
| 200 × 250 | 4 | 7 | 0 | 0.627 |
| 250 × 200 | 1 | 10 | 0 | 0.628 |
| 500 × 100 | 3 | 8 | 0 | 0.592 |
| 1000 × 50 | 1 | 10 | 0 | 0.577 |
| 2000 × 25 | 1 | 10 | 0 | 0.562 |
| 5000 × 10 | 1 | 10 | 0 | 0.574 |

**Table B76. LC-full vs LC-lin, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 1 | 0 | 0.743 |
| 25 × 2000 | 10 | 0 | 1 | 0.875 |
| 50 × 1000 | 10 | 0 | 1 | 0.839 |
| 100 × 500 | 10 | 0 | 1 | 0.803 |
| 200 × 250 | 5 | 6 | 0 | 0.735 |
| 250 × 200 | 6 | 5 | 0 | 0.714 |
| 500 × 100 | 4 | 7 | 0 | 0.654 |
| 1000 × 50 | 3 | 8 | 0 | 0.635 |
| 2000 × 25 | 4 | 7 | 0 | 0.626 |
| 5000 × 10 | 2 | 9 | 0 | 0.624 |

**Table B77. LC-full vs LC-lin, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 2 | 0 | 0.766 |
| 25 × 2000 | 10 | 0 | 1 | 0.866 |
| 50 × 1000 | 10 | 0 | 1 | 0.849 |
| 100 × 500 | 9 | 2 | 0 | 0.790 |
| 200 × 250 | 8 | 3 | 0 | 0.785 |
| 250 × 200 | 8 | 3 | 0 | 0.781 |
| 500 × 100 | 7 | 4 | 0 | 0.722 |
| 1000 × 50 | 4 | 7 | 0 | 0.696 |
| 2000 × 25 | 7 | 4 | 0 | 0.689 |
| 5000 × 10 | 2 | 9 | 0 | 0.618 |

**Table B78. LC-full vs LC-lin, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 2 | 0 | 0.736 |
| 25 × 2000 | 10 | 0 | 1 | 0.856 |
| 50 × 1000 | 10 | 0 | 1 | 0.839 |
| 100 × 500 | 9 | 2 | 0 | 0.816 |
| 200 × 250 | 7 | 4 | 0 | 0.746 |
| 250 × 200 | 8 | 3 | 0 | 0.751 |
| 500 × 100 | 6 | 5 | 0 | 0.709 |
| 1000 × 50 | 2 | 9 | 0 | 0.674 |
| 2000 × 25 | 5 | 6 | 0 | 0.688 |
| 5000 × 10 | 4 | 7 | 0 | 0.605 |

**Table B79. LC-full vs LC-lin, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 28 | 0 | 0.525 |
| 25 × 2000 | 0 | 30 | 0 | 0.469 |
| 50 × 1000 | 0 | 30 | 0 | 0.503 |
| 100 × 500 | 0 | 30 | 0 | 0.520 |
| 200 × 250 | 0 | 30 | 0 | 0.534 |
| 250 × 200 | 1 | 29 | 0 | 0.526 |
| 500 × 100 | 1 | 29 | 0 | 0.537 |
| 1000 × 50 | 3 | 27 | 0 | 0.535 |
| 2000 × 25 | 4 | 26 | 0 | 0.556 |
| 5000 × 10 | 3 | 27 | 0 | 0.528 |

**Table B80. LC-full vs LC-lin, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 8 | 22 | 0 | 0.586 |
| 25 × 2000 | 4 | 26 | 0 | 0.583 |
| 50 × 1000 | 3 | 24 | 3 | 0.532 |
| 100 × 500 | 1 | 29 | 0 | 0.554 |
| 200 × 250 | 0 | 30 | 0 | 0.540 |
| 250 × 200 | 2 | 28 | 0 | 0.542 |
| 500 × 100 | 3 | 27 | 0 | 0.526 |
| 1000 × 50 | 2 | 28 | 0 | 0.539 |
| 2000 × 25 | 3 | 27 | 0 | 0.546 |
| 5000 × 10 | 2 | 28 | 0 | 0.517 |

**Table B81. LC-full vs LC-lin, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 11 | 19 | 0 | 0.584 |
| 25 × 2000 | 6 | 24 | 0 | 0.583 |
| 50 × 1000 | 7 | 23 | 0 | 0.591 |
| 100 × 500 | 6 | 24 | 0 | 0.567 |
| 200 × 250 | 6 | 24 | 0 | 0.560 |
| 250 × 200 | 5 | 24 | 1 | 0.542 |
| 500 × 100 | 4 | 26 | 0 | 0.565 |
| 1000 × 50 | 4 | 26 | 0 | 0.561 |
| 2000 × 25 | 3 | 27 | 0 | 0.549 |
| 5000 × 10 | 2 | 28 | 0 | 0.555 |

**Table B82. LC-full vs LC-lin, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 11 | 19 | 0 | 0.628 |
| 25 × 2000 | 11 | 19 | 0 | 0.622 |
| 50 × 1000 | 11 | 17 | 2 | 0.608 |
| 100 × 500 | 8 | 21 | 1 | 0.619 |
| 200 × 250 | 9 | 21 | 0 | 0.620 |
| 250 × 200 | 12 | 18 | 0 | 0.624 |
| 500 × 100 | 7 | 23 | 0 | 0.603 |
| 1000 × 50 | 10 | 20 | 0 | 0.604 |
| 2000 × 25 | 7 | 23 | 0 | 0.584 |
| 5000 × 10 | 5 | 25 | 0 | 0.579 |

**Table B83. LC-full vs LC-lin, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 20 | 10 | 0 | 0.666 |
| 25 × 2000 | 19 | 10 | 1 | 0.728 |
| 50 × 1000 | 17 | 12 | 1 | 0.702 |
| 100 × 500 | 16 | 13 | 1 | 0.676 |
| 200 × 250 | 14 | 15 | 1 | 0.650 |
| 250 × 200 | 12 | 18 | 0 | 0.656 |
| 500 × 100 | 12 | 18 | 0 | 0.622 |
| 1000 × 50 | 10 | 19 | 1 | 0.620 |
| 2000 × 25 | 10 | 20 | 0 | 0.637 |
| 5000 × 10 | 11 | 19 | 0 | 0.626 |

**Table B84. LC-full vs LC-lin, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 36 | 0 | 0.502 |
| 25 × 2000 | 2 | 31 | 3 | 0.475 |
| 50 × 1000 | 1 | 34 | 1 | 0.489 |
| 100 × 500 | 1 | 34 | 1 | 0.476 |
| 200 × 250 | 0 | 36 | 0 | 0.488 |
| 250 × 200 | 0 | 36 | 0 | 0.498 |
| 500 × 100 | 0 | 36 | 0 | 0.492 |
| 1000 × 50 | 0 | 36 | 0 | 0.492 |
| 2000 × 25 | 0 | 36 | 0 | 0.492 |
| 5000 × 10 | 1 | 35 | 0 | 0.519 |

**Table B85. LC-full vs LC-lin, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 15 | 20 | 1 | 0.665 |
| 25 × 2000 | 12 | 22 | 2 | 0.611 |
| 50 × 1000 | 8 | 27 | 1 | 0.603 |
| 100 × 500 | 7 | 27 | 2 | 0.557 |
| 200 × 250 | 3 | 32 | 1 | 0.541 |
| 250 × 200 | 5 | 30 | 1 | 0.540 |
| 500 × 100 | 2 | 34 | 0 | 0.523 |
| 1000 × 50 | 2 | 34 | 0 | 0.519 |
| 2000 × 25 | 1 | 35 | 0 | 0.526 |
| 5000 × 10 | 1 | 35 | 0 | 0.521 |

**Table B86. LC-full vs LC-lin, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 21 | 14 | 0 | 0.684 |
| 25 × 2000 | 21 | 13 | 1 | 0.743 |
| 50 × 1000 | 16 | 17 | 2 | 0.642 |
| 100 × 500 | 8 | 26 | 1 | 0.611 |
| 200 × 250 | 8 | 26 | 1 | 0.591 |
| 250 × 200 | 6 | 28 | 1 | 0.567 |
| 500 × 100 | 2 | 33 | 0 | 0.555 |
| 1000 × 50 | 3 | 32 | 0 | 0.536 |
| 2000 × 25 | 2 | 33 | 0 | 0.536 |
| 5000 × 10 | 1 | 34 | 0 | 0.544 |

**Table B87. LC-full vs LC-lin, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 20 | 15 | 0 | 0.673 |
| 25 × 2000 | 21 | 12 | 2 | 0.728 |
| 50 × 1000 | 20 | 12 | 3 | 0.707 |
| 100 × 500 | 14 | 20 | 1 | 0.659 |
| 200 × 250 | 11 | 22 | 2 | 0.629 |
| 250 × 200 | 11 | 23 | 1 | 0.623 |
| 500 × 100 | 9 | 26 | 0 | 0.598 |
| 1000 × 50 | 6 | 29 | 0 | 0.574 |
| 2000 × 25 | 9 | 26 | 0 | 0.589 |
| 5000 × 10 | 2 | 33 | 0 | 0.562 |

**Table B88. LC-full vs LC-lin, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 21 | 12 | 0 | 0.664 |
| 25 × 2000 | 21 | 10 | 2 | 0.739 |
| 50 × 1000 | 21 | 11 | 1 | 0.738 |
| 100 × 500 | 19 | 12 | 2 | 0.700 |
| 200 × 250 | 17 | 14 | 2 | 0.652 |
| 250 × 200 | 14 | 19 | 0 | 0.640 |
| 500 × 100 | 5 | 28 | 0 | 0.609 |
| 1000 × 50 | 6 | 27 | 0 | 0.609 |
| 2000 × 25 | 8 | 25 | 0 | 0.621 |
| 5000 × 10 | 2 | 31 | 0 | 0.556 |

**Table B89. LC-full vs LC-lin, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 20 | 11 | 1 | 0.653 |
| 25 × 2000 | 21 | 10 | 1 | 0.749 |
| 50 × 1000 | 21 | 9 | 2 | 0.738 |
| 100 × 500 | 19 | 11 | 2 | 0.713 |
| 200 × 250 | 15 | 15 | 2 | 0.666 |
| 250 × 200 | 18 | 13 | 1 | 0.693 |
| 500 × 100 | 12 | 20 | 0 | 0.638 |
| 1000 × 50 | 6 | 26 | 0 | 0.623 |
| 2000 × 25 | 4 | 28 | 0 | 0.613 |
| 5000 × 10 | 6 | 26 | 0 | 0.570 |

**Table B90. LC-full vs LC-lin, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 18 | 2 | 0.494 |
| 25 × 2000 | 4 | 12 | 4 | 0.479 |
| 50 × 1000 | 3 | 17 | 0 | 0.561 |
| 100 × 500 | 1 | 19 | 0 | 0.569 |
| 200 × 250 | 0 | 19 | 1 | 0.519 |
| 250 × 200 | 2 | 17 | 1 | 0.550 |
| 500 × 100 | 0 | 19 | 1 | 0.512 |
| 1000 × 50 | 0 | 19 | 1 | 0.508 |
| 2000 × 25 | 2 | 18 | 0 | 0.530 |
| 5000 × 10 | 1 | 19 | 0 | 0.530 |

### LC-noMem vs LC-lin-noMem (schedule nomem)

**Table B91. LC-noMem vs LC-lin-noMem, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 6 | 5 | 0 | 0.681 |
| 25 × 2000 | 5 | 6 | 0 | 0.657 |
| 50 × 1000 | 4 | 7 | 0 | 0.675 |
| 100 × 500 | 5 | 5 | 1 | 0.597 |
| 200 × 250 | 0 | 11 | 0 | 0.537 |
| 250 × 200 | 1 | 10 | 0 | 0.530 |
| 500 × 100 | 1 | 10 | 0 | 0.524 |
| 1000 × 50 | 1 | 10 | 0 | 0.572 |
| 2000 × 25 | 4 | 7 | 0 | 0.619 |
| 5000 × 10 | 0 | 11 | 0 | 0.518 |

**Table B92. LC-noMem vs LC-lin-noMem, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 1 | 0 | 0.797 |
| 25 × 2000 | 8 | 3 | 0 | 0.853 |
| 50 × 1000 | 8 | 3 | 0 | 0.819 |
| 100 × 500 | 7 | 4 | 0 | 0.793 |
| 200 × 250 | 6 | 5 | 0 | 0.769 |
| 250 × 200 | 6 | 5 | 0 | 0.746 |
| 500 × 100 | 5 | 6 | 0 | 0.742 |
| 1000 × 50 | 5 | 6 | 0 | 0.746 |
| 2000 × 25 | 6 | 5 | 0 | 0.781 |
| 5000 × 10 | 1 | 10 | 0 | 0.527 |

**Table B93. LC-noMem vs LC-lin-noMem, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 2 | 0 | 0.826 |
| 25 × 2000 | 9 | 2 | 0 | 0.897 |
| 50 × 1000 | 10 | 0 | 1 | 0.877 |
| 100 × 500 | 9 | 2 | 0 | 0.871 |
| 200 × 250 | 9 | 2 | 0 | 0.876 |
| 250 × 200 | 8 | 3 | 0 | 0.826 |
| 500 × 100 | 9 | 2 | 0 | 0.843 |
| 1000 × 50 | 8 | 3 | 0 | 0.798 |
| 2000 × 25 | 9 | 2 | 0 | 0.813 |
| 5000 × 10 | 0 | 11 | 0 | 0.544 |

**Table B94. LC-noMem vs LC-lin-noMem, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 2 | 0 | 0.797 |
| 25 × 2000 | 10 | 1 | 0 | 0.921 |
| 50 × 1000 | 10 | 0 | 1 | 0.919 |
| 100 × 500 | 10 | 0 | 1 | 0.904 |
| 200 × 250 | 9 | 2 | 0 | 0.877 |
| 250 × 200 | 10 | 1 | 0 | 0.888 |
| 500 × 100 | 11 | 0 | 0 | 0.892 |
| 1000 × 50 | 10 | 1 | 0 | 0.891 |
| 2000 × 25 | 10 | 1 | 0 | 0.833 |
| 5000 × 10 | 1 | 10 | 0 | 0.542 |

**Table B95. LC-noMem vs LC-lin-noMem, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 11 | 0 | 0 | 0.803 |
| 25 × 2000 | 10 | 1 | 0 | 0.935 |
| 50 × 1000 | 10 | 1 | 0 | 0.946 |
| 100 × 500 | 10 | 1 | 0 | 0.940 |
| 200 × 250 | 10 | 1 | 0 | 0.913 |
| 250 × 200 | 10 | 1 | 0 | 0.926 |
| 500 × 100 | 10 | 1 | 0 | 0.919 |
| 1000 × 50 | 11 | 0 | 0 | 0.911 |
| 2000 × 25 | 10 | 1 | 0 | 0.845 |
| 5000 × 10 | 1 | 10 | 0 | 0.554 |

**Table B96. LC-noMem vs LC-lin-noMem, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 10 | 1 | 0 | 0.806 |
| 25 × 2000 | 10 | 1 | 0 | 0.940 |
| 50 × 1000 | 10 | 1 | 0 | 0.949 |
| 100 × 500 | 10 | 1 | 0 | 0.943 |
| 200 × 250 | 10 | 0 | 1 | 0.936 |
| 250 × 200 | 10 | 0 | 1 | 0.926 |
| 500 × 100 | 11 | 0 | 0 | 0.934 |
| 1000 × 50 | 11 | 0 | 0 | 0.906 |
| 2000 × 25 | 11 | 0 | 0 | 0.884 |
| 5000 × 10 | 2 | 9 | 0 | 0.571 |

**Table B97. LC-noMem vs LC-lin-noMem, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 27 | 0 | 0.560 |
| 25 × 2000 | 3 | 27 | 0 | 0.580 |
| 50 × 1000 | 1 | 29 | 0 | 0.582 |
| 100 × 500 | 6 | 24 | 0 | 0.591 |
| 200 × 250 | 6 | 24 | 0 | 0.578 |
| 250 × 200 | 2 | 28 | 0 | 0.549 |
| 500 × 100 | 4 | 26 | 0 | 0.568 |
| 1000 × 50 | 6 | 24 | 0 | 0.597 |
| 2000 × 25 | 8 | 22 | 0 | 0.606 |
| 5000 × 10 | 0 | 30 | 0 | 0.509 |

**Table B98. LC-noMem vs LC-lin-noMem, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 11 | 19 | 0 | 0.632 |
| 25 × 2000 | 13 | 17 | 0 | 0.667 |
| 50 × 1000 | 8 | 22 | 0 | 0.651 |
| 100 × 500 | 10 | 20 | 0 | 0.662 |
| 200 × 250 | 12 | 18 | 0 | 0.641 |
| 250 × 200 | 9 | 21 | 0 | 0.625 |
| 500 × 100 | 7 | 23 | 0 | 0.617 |
| 1000 × 50 | 11 | 19 | 0 | 0.644 |
| 2000 × 25 | 9 | 21 | 0 | 0.622 |
| 5000 × 10 | 1 | 29 | 0 | 0.537 |

**Table B99. LC-noMem vs LC-lin-noMem, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 13 | 16 | 1 | 0.619 |
| 25 × 2000 | 17 | 13 | 0 | 0.695 |
| 50 × 1000 | 17 | 13 | 0 | 0.714 |
| 100 × 500 | 14 | 16 | 0 | 0.691 |
| 200 × 250 | 16 | 14 | 0 | 0.717 |
| 250 × 200 | 13 | 16 | 1 | 0.691 |
| 500 × 100 | 13 | 17 | 0 | 0.694 |
| 1000 × 50 | 14 | 16 | 0 | 0.703 |
| 2000 × 25 | 13 | 17 | 0 | 0.657 |
| 5000 × 10 | 1 | 29 | 0 | 0.537 |

**Table B100. LC-noMem vs LC-lin-noMem, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 18 | 12 | 0 | 0.682 |
| 25 × 2000 | 17 | 13 | 0 | 0.730 |
| 50 × 1000 | 16 | 14 | 0 | 0.741 |
| 100 × 500 | 19 | 9 | 2 | 0.755 |
| 200 × 250 | 20 | 10 | 0 | 0.758 |
| 250 × 200 | 20 | 9 | 1 | 0.762 |
| 500 × 100 | 19 | 10 | 1 | 0.739 |
| 1000 × 50 | 21 | 9 | 0 | 0.767 |
| 2000 × 25 | 21 | 9 | 0 | 0.705 |
| 5000 × 10 | 4 | 26 | 0 | 0.566 |

**Table B101. LC-noMem vs LC-lin-noMem, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 23 | 7 | 0 | 0.759 |
| 25 × 2000 | 24 | 6 | 0 | 0.846 |
| 50 × 1000 | 24 | 4 | 2 | 0.840 |
| 100 × 500 | 23 | 7 | 0 | 0.844 |
| 200 × 250 | 25 | 3 | 2 | 0.858 |
| 250 × 200 | 25 | 3 | 2 | 0.864 |
| 500 × 100 | 25 | 5 | 0 | 0.860 |
| 1000 × 50 | 24 | 6 | 0 | 0.853 |
| 2000 × 25 | 23 | 7 | 0 | 0.788 |
| 5000 × 10 | 4 | 26 | 0 | 0.551 |

**Table B102. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 9 | 27 | 0 | 0.590 |
| 25 × 2000 | 10 | 24 | 2 | 0.571 |
| 50 × 1000 | 11 | 23 | 2 | 0.596 |
| 100 × 500 | 9 | 25 | 2 | 0.563 |
| 200 × 250 | 4 | 30 | 2 | 0.515 |
| 250 × 200 | 4 | 30 | 2 | 0.514 |
| 500 × 100 | 1 | 32 | 3 | 0.494 |
| 1000 × 50 | 2 | 32 | 2 | 0.514 |
| 2000 × 25 | 4 | 30 | 2 | 0.522 |
| 5000 × 10 | 0 | 34 | 2 | 0.497 |

**Table B103. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 19 | 16 | 1 | 0.709 |
| 25 × 2000 | 20 | 15 | 1 | 0.748 |
| 50 × 1000 | 22 | 12 | 2 | 0.740 |
| 100 × 500 | 18 | 17 | 1 | 0.718 |
| 200 × 250 | 16 | 19 | 1 | 0.662 |
| 250 × 200 | 17 | 17 | 2 | 0.656 |
| 500 × 100 | 12 | 22 | 2 | 0.643 |
| 1000 × 50 | 16 | 18 | 2 | 0.673 |
| 2000 × 25 | 14 | 20 | 2 | 0.687 |
| 5000 × 10 | 0 | 34 | 2 | 0.486 |

**Table B104. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 21 | 14 | 0 | 0.725 |
| 25 × 2000 | 25 | 9 | 1 | 0.803 |
| 50 × 1000 | 25 | 9 | 1 | 0.801 |
| 100 × 500 | 22 | 12 | 1 | 0.794 |
| 200 × 250 | 23 | 11 | 1 | 0.792 |
| 250 × 200 | 25 | 9 | 1 | 0.794 |
| 500 × 100 | 25 | 9 | 1 | 0.784 |
| 1000 × 50 | 23 | 11 | 1 | 0.773 |
| 2000 × 25 | 18 | 16 | 1 | 0.730 |
| 5000 × 10 | 0 | 32 | 3 | 0.507 |

**Table B105. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 21 | 13 | 1 | 0.721 |
| 25 × 2000 | 22 | 11 | 2 | 0.774 |
| 50 × 1000 | 22 | 11 | 2 | 0.796 |
| 100 × 500 | 23 | 11 | 1 | 0.800 |
| 200 × 250 | 25 | 9 | 1 | 0.822 |
| 250 × 200 | 24 | 9 | 2 | 0.797 |
| 500 × 100 | 26 | 8 | 1 | 0.822 |
| 1000 × 50 | 24 | 10 | 1 | 0.798 |
| 2000 × 25 | 26 | 8 | 1 | 0.766 |
| 5000 × 10 | 2 | 31 | 2 | 0.519 |

**Table B106. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 18 | 14 | 1 | 0.721 |
| 25 × 2000 | 21 | 11 | 1 | 0.777 |
| 50 × 1000 | 23 | 9 | 1 | 0.791 |
| 100 × 500 | 23 | 8 | 2 | 0.802 |
| 200 × 250 | 23 | 8 | 2 | 0.805 |
| 250 × 200 | 23 | 9 | 1 | 0.809 |
| 500 × 100 | 24 | 8 | 1 | 0.807 |
| 1000 × 50 | 25 | 7 | 1 | 0.808 |
| 2000 × 25 | 23 | 8 | 2 | 0.759 |
| 5000 × 10 | 0 | 32 | 1 | 0.540 |

**Table B107. LC-noMem vs LC-lin-noMem, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 20 | 10 | 2 | 0.702 |
| 25 × 2000 | 20 | 9 | 3 | 0.751 |
| 50 × 1000 | 21 | 8 | 3 | 0.787 |
| 100 × 500 | 22 | 8 | 2 | 0.791 |
| 200 × 250 | 22 | 8 | 2 | 0.811 |
| 250 × 200 | 23 | 7 | 2 | 0.802 |
| 500 × 100 | 25 | 6 | 1 | 0.818 |
| 1000 × 50 | 24 | 7 | 1 | 0.825 |
| 2000 × 25 | 24 | 7 | 1 | 0.778 |
| 5000 × 10 | 6 | 25 | 1 | 0.559 |

**Table B108. LC-noMem vs LC-lin-noMem, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 15 | 2 | 0.528 |
| 25 × 2000 | 4 | 14 | 2 | 0.549 |
| 50 × 1000 | 5 | 15 | 0 | 0.639 |
| 100 × 500 | 5 | 15 | 0 | 0.647 |
| 200 × 250 | 7 | 13 | 0 | 0.640 |
| 250 × 200 | 6 | 14 | 0 | 0.631 |
| 500 × 100 | 6 | 13 | 1 | 0.621 |
| 1000 × 50 | 5 | 13 | 2 | 0.583 |
| 2000 × 25 | 3 | 16 | 1 | 0.576 |
| 5000 × 10 | 0 | 20 | 0 | 0.506 |

### LC-lin-noMem vs GWO (invariant)

**Table B109. LC-lin-noMem vs GWO, Shifted functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 7 | 4 | 0 | 0.793 |
| 25 × 2000 | 9 | 2 | 0 | 0.891 |
| 50 × 1000 | 11 | 0 | 0 | 0.907 |
| 100 × 500 | 11 | 0 | 0 | 0.909 |
| 200 × 250 | 11 | 0 | 0 | 0.910 |
| 250 × 200 | 9 | 2 | 0 | 0.910 |
| 500 × 100 | 9 | 2 | 0 | 0.889 |
| 1000 × 50 | 7 | 4 | 0 | 0.836 |
| 2000 × 25 | 4 | 6 | 1 | 0.684 |
| 5000 × 10 | 0 | 0 | 11 | 0.087 |

**Table B110. LC-lin-noMem vs GWO, Shifted functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 11 | 0 | 0.440 |
| 25 × 2000 | 9 | 2 | 0 | 0.872 |
| 50 × 1000 | 11 | 0 | 0 | 0.929 |
| 100 × 500 | 10 | 1 | 0 | 0.926 |
| 200 × 250 | 11 | 0 | 0 | 0.935 |
| 250 × 200 | 11 | 0 | 0 | 0.933 |
| 500 × 100 | 11 | 0 | 0 | 0.885 |
| 1000 × 50 | 6 | 5 | 0 | 0.833 |
| 2000 × 25 | 4 | 5 | 2 | 0.588 |
| 5000 × 10 | 0 | 0 | 11 | 0.041 |

**Table B111. LC-lin-noMem vs GWO, Shifted functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 2 | 9 | 0.263 |
| 25 × 2000 | 4 | 6 | 1 | 0.578 |
| 50 × 1000 | 7 | 4 | 0 | 0.759 |
| 100 × 500 | 10 | 1 | 0 | 0.879 |
| 200 × 250 | 11 | 0 | 0 | 0.901 |
| 250 × 200 | 9 | 2 | 0 | 0.866 |
| 500 × 100 | 10 | 1 | 0 | 0.862 |
| 1000 × 50 | 7 | 4 | 0 | 0.780 |
| 2000 × 25 | 0 | 6 | 5 | 0.371 |
| 5000 × 10 | 0 | 0 | 11 | 0.004 |

**Table B112. LC-lin-noMem vs GWO, Shifted functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 3 | 8 | 0.269 |
| 25 × 2000 | 0 | 1 | 10 | 0.192 |
| 50 × 1000 | 0 | 7 | 4 | 0.336 |
| 100 × 500 | 4 | 5 | 2 | 0.586 |
| 200 × 250 | 6 | 5 | 0 | 0.714 |
| 250 × 200 | 5 | 6 | 0 | 0.692 |
| 500 × 100 | 4 | 6 | 1 | 0.684 |
| 1000 × 50 | 3 | 6 | 2 | 0.535 |
| 2000 × 25 | 0 | 1 | 10 | 0.188 |
| 5000 × 10 | 0 | 0 | 11 | 0.005 |

**Table B113. LC-lin-noMem vs GWO, Shifted functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 0 | 11 | 0.255 |
| 25 × 2000 | 0 | 0 | 11 | 0.061 |
| 50 × 1000 | 0 | 0 | 11 | 0.081 |
| 100 × 500 | 0 | 0 | 11 | 0.152 |
| 200 × 250 | 0 | 8 | 3 | 0.304 |
| 250 × 200 | 0 | 6 | 5 | 0.353 |
| 500 × 100 | 0 | 7 | 4 | 0.355 |
| 1000 × 50 | 0 | 6 | 5 | 0.269 |
| 2000 × 25 | 0 | 0 | 11 | 0.049 |
| 5000 × 10 | 0 | 0 | 11 | 0.000 |

**Table B114. LC-lin-noMem vs GWO, Shifted functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 1 | 10 | 0.236 |
| 25 × 2000 | 0 | 0 | 11 | 0.034 |
| 50 × 1000 | 0 | 0 | 11 | 0.017 |
| 100 × 500 | 0 | 0 | 11 | 0.024 |
| 200 × 250 | 0 | 0 | 11 | 0.090 |
| 250 × 200 | 0 | 1 | 10 | 0.125 |
| 500 × 100 | 0 | 0 | 11 | 0.141 |
| 1000 × 50 | 0 | 0 | 11 | 0.059 |
| 2000 × 25 | 0 | 0 | 11 | 0.004 |
| 5000 × 10 | 0 | 0 | 11 | 0.000 |

**Table B115. LC-lin-noMem vs GWO, CEC2014, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 6 | 24 | 0 | 0.630 |
| 25 × 2000 | 11 | 19 | 0 | 0.691 |
| 50 × 1000 | 11 | 19 | 0 | 0.709 |
| 100 × 500 | 9 | 21 | 0 | 0.675 |
| 200 × 250 | 13 | 15 | 2 | 0.691 |
| 250 × 200 | 13 | 15 | 2 | 0.695 |
| 500 × 100 | 10 | 17 | 3 | 0.643 |
| 1000 × 50 | 9 | 20 | 1 | 0.593 |
| 2000 × 25 | 6 | 17 | 7 | 0.489 |
| 5000 × 10 | 1 | 6 | 23 | 0.210 |

**Table B116. LC-lin-noMem vs GWO, CEC2014, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 25 | 2 | 0.535 |
| 25 × 2000 | 9 | 20 | 1 | 0.612 |
| 50 × 1000 | 8 | 21 | 1 | 0.634 |
| 100 × 500 | 7 | 22 | 1 | 0.624 |
| 200 × 250 | 8 | 21 | 1 | 0.629 |
| 250 × 200 | 10 | 18 | 2 | 0.655 |
| 500 × 100 | 8 | 21 | 1 | 0.628 |
| 1000 × 50 | 8 | 19 | 3 | 0.567 |
| 2000 × 25 | 4 | 17 | 9 | 0.436 |
| 5000 × 10 | 1 | 1 | 28 | 0.123 |

**Table B117. LC-lin-noMem vs GWO, CEC2014, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 22 | 7 | 0.444 |
| 25 × 2000 | 2 | 24 | 4 | 0.507 |
| 50 × 1000 | 6 | 21 | 3 | 0.572 |
| 100 × 500 | 8 | 19 | 3 | 0.589 |
| 200 × 250 | 9 | 19 | 2 | 0.583 |
| 250 × 200 | 7 | 18 | 5 | 0.565 |
| 500 × 100 | 9 | 17 | 4 | 0.538 |
| 1000 × 50 | 4 | 19 | 7 | 0.472 |
| 2000 × 25 | 1 | 17 | 12 | 0.326 |
| 5000 × 10 | 0 | 2 | 28 | 0.078 |

**Table B118. LC-lin-noMem vs GWO, CEC2014, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 17 | 13 | 0.363 |
| 25 × 2000 | 2 | 17 | 11 | 0.377 |
| 50 × 1000 | 2 | 21 | 7 | 0.435 |
| 100 × 500 | 4 | 19 | 7 | 0.490 |
| 200 × 250 | 5 | 20 | 5 | 0.509 |
| 250 × 200 | 7 | 17 | 6 | 0.515 |
| 500 × 100 | 5 | 19 | 6 | 0.488 |
| 1000 × 50 | 1 | 20 | 9 | 0.401 |
| 2000 × 25 | 0 | 14 | 16 | 0.252 |
| 5000 × 10 | 1 | 2 | 27 | 0.071 |

**Table B119. LC-lin-noMem vs GWO, CEC2014, D = 100.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 0 | 12 | 18 | 0.261 |
| 25 × 2000 | 0 | 6 | 24 | 0.164 |
| 50 × 1000 | 0 | 13 | 17 | 0.204 |
| 100 × 500 | 0 | 15 | 15 | 0.248 |
| 200 × 250 | 1 | 16 | 13 | 0.313 |
| 250 × 200 | 2 | 13 | 15 | 0.314 |
| 500 × 100 | 2 | 16 | 12 | 0.310 |
| 1000 × 50 | 0 | 10 | 20 | 0.235 |
| 2000 × 25 | 0 | 4 | 26 | 0.105 |
| 5000 × 10 | 0 | 3 | 27 | 0.058 |

**Table B120. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 10.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 34 | 1 | 0.476 |
| 25 × 2000 | 6 | 25 | 5 | 0.576 |
| 50 × 1000 | 9 | 23 | 4 | 0.606 |
| 100 × 500 | 10 | 22 | 4 | 0.615 |
| 200 × 250 | 11 | 23 | 2 | 0.636 |
| 250 × 200 | 12 | 22 | 2 | 0.638 |
| 500 × 100 | 8 | 27 | 1 | 0.628 |
| 1000 × 50 | 9 | 23 | 4 | 0.585 |
| 2000 × 25 | 8 | 19 | 9 | 0.490 |
| 5000 × 10 | 3 | 5 | 28 | 0.177 |

**Table B121. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 20.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 2 | 18 | 16 | 0.349 |
| 25 × 2000 | 3 | 18 | 15 | 0.350 |
| 50 × 1000 | 8 | 13 | 15 | 0.405 |
| 100 × 500 | 9 | 16 | 11 | 0.489 |
| 200 × 250 | 11 | 14 | 11 | 0.516 |
| 250 × 200 | 12 | 13 | 11 | 0.527 |
| 500 × 100 | 12 | 14 | 10 | 0.519 |
| 1000 × 50 | 10 | 8 | 18 | 0.425 |
| 2000 × 25 | 8 | 5 | 23 | 0.314 |
| 5000 × 10 | 4 | 4 | 28 | 0.179 |

**Table B122. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 30.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 13 | 21 | 0.277 |
| 25 × 2000 | 1 | 15 | 19 | 0.252 |
| 50 × 1000 | 5 | 12 | 18 | 0.338 |
| 100 × 500 | 9 | 9 | 17 | 0.359 |
| 200 × 250 | 9 | 6 | 20 | 0.373 |
| 250 × 200 | 9 | 7 | 19 | 0.360 |
| 500 × 100 | 9 | 8 | 18 | 0.358 |
| 1000 × 50 | 9 | 5 | 21 | 0.335 |
| 2000 × 25 | 4 | 9 | 22 | 0.253 |
| 5000 × 10 | 4 | 3 | 28 | 0.160 |

**Table B123. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 50.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 12 | 22 | 0.226 |
| 25 × 2000 | 2 | 8 | 25 | 0.203 |
| 50 × 1000 | 2 | 10 | 23 | 0.224 |
| 100 × 500 | 5 | 8 | 22 | 0.268 |
| 200 × 250 | 7 | 6 | 22 | 0.286 |
| 250 × 200 | 9 | 4 | 22 | 0.300 |
| 500 × 100 | 8 | 5 | 22 | 0.288 |
| 1000 × 50 | 8 | 5 | 22 | 0.289 |
| 2000 × 25 | 6 | 7 | 22 | 0.259 |
| 5000 × 10 | 4 | 4 | 27 | 0.155 |

**Table B124. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 80.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 1 | 10 | 22 | 0.184 |
| 25 × 2000 | 1 | 8 | 24 | 0.189 |
| 50 × 1000 | 5 | 5 | 23 | 0.213 |
| 100 × 500 | 5 | 7 | 21 | 0.245 |
| 200 × 250 | 7 | 5 | 21 | 0.292 |
| 250 × 200 | 7 | 6 | 20 | 0.300 |
| 500 × 100 | 7 | 6 | 20 | 0.305 |
| 1000 × 50 | 7 | 6 | 20 | 0.309 |
| 2000 × 25 | 7 | 5 | 21 | 0.273 |
| 5000 × 10 | 4 | 3 | 26 | 0.159 |

**Table B125. LC-lin-noMem vs GWO, Unshifted mathematical functions, D = 120.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 3 | 5 | 24 | 0.199 |
| 25 × 2000 | 1 | 9 | 22 | 0.189 |
| 50 × 1000 | 3 | 6 | 23 | 0.210 |
| 100 × 500 | 3 | 8 | 21 | 0.245 |
| 200 × 250 | 7 | 5 | 20 | 0.279 |
| 250 × 200 | 6 | 6 | 20 | 0.287 |
| 500 × 100 | 7 | 4 | 21 | 0.296 |
| 1000 × 50 | 8 | 3 | 21 | 0.285 |
| 2000 × 25 | 7 | 3 | 22 | 0.256 |
| 5000 × 10 | 3 | 4 | 25 | 0.150 |

**Table B126. LC-lin-noMem vs GWO, Engineering problems, own dimension.**

| Profile | W | T | L | Mean A12 |
|:--|--:|--:|--:|--:|
| 10 × 5000 | 8 | 8 | 4 | 0.616 |
| 25 × 2000 | 7 | 8 | 5 | 0.581 |
| 50 × 1000 | 7 | 9 | 4 | 0.589 |
| 100 × 500 | 7 | 8 | 5 | 0.555 |
| 200 × 250 | 8 | 6 | 6 | 0.564 |
| 250 × 200 | 8 | 6 | 6 | 0.531 |
| 500 × 100 | 5 | 8 | 7 | 0.477 |
| 1000 × 50 | 4 | 5 | 11 | 0.390 |
| 2000 × 25 | 3 | 4 | 13 | 0.291 |
| 5000 × 10 | 0 | 2 | 18 | 0.115 |



## References {-}

Arcuri, A., & Briand, L. (2011). A practical guide for using statistical tests to assess randomized algorithms in software engineering. In *Proceedings of the 33rd International Conference on Software Engineering (ICSE)*, 1–10. doi:[10.1145/1985793.1985795](https://doi.org/10.1145/1985793.1985795)

Awad, N. H., Ali, M. Z., Liang, J. J., Qu, B. Y., & Suganthan, P. N. (2016). *Problem Definitions and Evaluation Criteria for the CEC 2017 Special Session and Competition on Single Objective Bound Constrained Real-Parameter Numerical Optimization.* Technical Report, Nanyang Technological University, Singapore, November 2016. *(IEEE CEC 2017)*

Barr, R. S., Golden, B. L., Kelly, J. P., Resende, M. G. C., & Stewart, W. R. (1995). Designing and reporting on computational experiments with heuristic methods. *Journal of Heuristics*, 1(1), 9–32. doi:[10.1007/bf02430363](https://doi.org/10.1007/bf02430363)

Bartz-Beielstein, T., Doerr, C., van den Berg, D., Bossek, J., Chandrasekaran, S., Eftimov, T., Fischbach, A., Kerschke, P., La Cava, W., López-Ibáñez, M., Malan, K. M., Moore, J. H., Naujoks, B., Orzechowski, P., Volz, V., Wagner, M., & Weise, T. (2020). Benchmarking in optimization: Best practice and open issues. *arXiv preprint*. arXiv: `2007.03488`

Beiranvand, V., Hare, W., & Lucet, Y. (2017). Best practices for comparing optimization algorithms. *Optimization and Engineering*, 18(4), 815–848. doi:[10.1007/s11081-017-9366-1](https://doi.org/10.1007/s11081-017-9366-1)

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. doi:[10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

Brest, J., Maučec, M. S., & Bošković, B. (2017). Single objective real-parameter optimization: Algorithm jSO. In *2017 IEEE Congress on Evolutionary Computation (CEC)*, 1311–1318. doi:[10.1109/CEC.2017.7969456](https://doi.org/10.1109/CEC.2017.7969456) *(jSO)*

Camacho Villalón, C. L., Stützle, T., & Dorigo, M. (2020). Grey Wolf, Firefly and Bat Algorithms: Three Widespread Algorithms that Do Not Contain Any Novelty. *Lecture Notes in Computer Science*, 121–133. doi:[10.1007/978-3-030-60376-2_10](https://doi.org/10.1007/978-3-030-60376-2_10)

Camacho-Villalón, C. L., Dorigo, M., & Stützle, T. (2022). Exposing the grey wolf, moth‐flame, whale, firefly, bat, and antlion algorithms: six misleading optimization techniques inspired by bestial metaphors. *International Transactions in Operational Research*, 30(6), 2945–2971. doi:[10.1111/itor.13176](https://doi.org/10.1111/itor.13176)

Camacho-Villalón, C. L., Stützle, T., & Dorigo, M. (2026). Beyond metaphors: rethinking metaphors in metaheuristics algorithm design. *npj Artificial Intelligence*, 2(1), 34. doi:[10.1038/s44387-026-00089-z](https://doi.org/10.1038/s44387-026-00089-z)

Carrasco, J., García, S., Rueda, M., Das, S., & Herrera, F. (2020). Recent trends in the use of statistical tests for comparing swarm and evolutionary computing algorithms: Practical guidelines and a critical review. *Swarm and Evolutionary Computation*, 54, 100665. doi:[10.1016/j.swevo.2020.100665](https://doi.org/10.1016/j.swevo.2020.100665)

Črepinšek, M., Liu, S. H., & Mernik, M. (2013). Exploration and exploitation in evolutionary algorithms. *ACM Computing Surveys*, 45(3), 1–33. doi:[10.1145/2480741.2480752](https://doi.org/10.1145/2480741.2480752)

Del Ser, J., Osaba, E., Molina, D., Yang, X. S., Salcedo-Sanz, S., Camacho, D., Das, S., Suganthan, P. N., Coello Coello, C. A., & Herrera, F. (2019). Bio-inspired computation: Where we stand and what's next. *Swarm and Evolutionary Computation*, 48, 220–250. doi:[10.1016/j.swevo.2019.04.008](https://doi.org/10.1016/j.swevo.2019.04.008)

Derrac, J., García, S., Molina, D., & Herrera, F. (2011). A practical tutorial on the use of nonparametric statistical tests as a methodology for comparing evolutionary and swarm intelligence algorithms. *Swarm and Evolutionary Computation*, 1(1), 3–18. doi:[10.1016/j.swevo.2011.02.002](https://doi.org/10.1016/j.swevo.2011.02.002)

Dhiman, R., Sood, M., & Thakur, J. (2026). A decade survey on exploration-exploitation trade-off in Metaheuristics: A proposal for conceptual framework-based validation model. *Computer Science Review*, 61, 100944. doi:[10.1016/j.cosrev.2026.100944](https://doi.org/10.1016/j.cosrev.2026.100944)

Doerr, C., Wang, H., Ye, F., van Rijn, S., & Bäck, T. (2018). IOHprofiler: A benchmarking and profiling tool for iterative optimization heuristics. *arXiv preprint*. arXiv: `1810.05281`

Dolan, E. D., & Moré, J. J. (2002). Benchmarking optimization software with performance profiles. *Mathematical Programming*, 91(2), 201–213. doi:[10.1007/s101070100263](https://doi.org/10.1007/s101070100263)

Eftimov, T., Korošec, P., & Koroušić Seljak, B. (2017). A Novel Approach to statistical comparison of meta-heuristic stochastic optimization algorithms using deep statistics. *Information Sciences*, 417, 186–215. doi:[10.1016/j.ins.2017.07.015](https://doi.org/10.1016/j.ins.2017.07.015)

Faris, H., Aljarah, I., Al-Betar, M. A., & Mirjalili, S. (2018). Grey wolf optimizer: a review of recent variants and applications. *Neural Computing and Applications*, 30(2), 413–435. doi:[10.1007/s00521-017-3272-5](https://doi.org/10.1007/s00521-017-3272-5) *(GWO Review)*

García, S., Molina, D., Lozano, M., & Herrera, F. (2009). A study on the use of non-parametric tests for analyzing the evolutionary algorithms' behaviour: a case study on the CEC'2005 Special Session on Real Parameter Optimization. *Journal of Heuristics*, 15(6), 617–644. doi:[10.1007/s10732-008-9080-4](https://doi.org/10.1007/s10732-008-9080-4)

Gould, N., & Scott, J. (2016). A Note on Performance Profiles for Benchmarking Software. *ACM Transactions on Mathematical Software*, 43(2), 1–5. doi:[10.1145/2950048](https://doi.org/10.1145/2950048)

Hansen, N., & Ostermeier, A. (2001). Completely derandomized self-adaptation in evolution strategies. *Evolutionary Computation*, 9(2), 159–195. doi:[10.1162/106365601750190398](https://doi.org/10.1162/106365601750190398) *(CMA-ES)*

Hansen, N., Auger, A., Ros, R., Mersmann, O., Tušar, T., & Brockhoff, D. (2020). COCO: a platform for comparing continuous optimizers in a black-box setting. *Optimization Methods and Software*, 36(1), 114–144. doi:[10.1080/10556788.2020.1808977](https://doi.org/10.1080/10556788.2020.1808977)

Hansen, N., Auger, A., Brockhoff, D., & Tusar, T. (2022). Anytime Performance Assessment in Blackbox Optimization Benchmarking. *IEEE Transactions on Evolutionary Computation*, 26(6), 1293–1305. doi:[10.1109/tevc.2022.3210897](https://doi.org/10.1109/tevc.2022.3210897)

Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70. JSTOR: <https://www.jstor.org/stable/4615733>

Hooker, J. N. (1995). Testing heuristics: We have it all wrong. *Journal of Heuristics*, 1(1), 33–42. doi:[10.1007/bf02430364](https://doi.org/10.1007/bf02430364)

Kononova, A. V., Corne, D. W., De Wilde, P., Shneer, V., & Caraffini, F. (2015). Structural bias in population-based algorithms. *Information Sciences*, 298, 468–490. doi:[10.1016/j.ins.2014.11.035](https://doi.org/10.1016/j.ins.2014.11.035)

Kůdela, J. (2022). A critical problem in benchmarking and analysis of evolutionary computation methods. *Nature Machine Intelligence*, 4(12), 1238–1245. doi:[10.1038/s42256-022-00579-0](https://doi.org/10.1038/s42256-022-00579-0)

Kumar, A., Price, K. V., Mohamed, A. W., Hadi, A. A., & Suganthan, P. N. (2021). *Problem Definitions and Evaluation Criteria for the CEC 2022 Special Session and Competition on Single Objective Bound Constrained Numerical Optimization.* Technical Report, Nanyang Technological University, Singapore. *(IEEE CEC 2022)*

Liang, J. J., Qu, B. Y., & Suganthan, P. N. (2013). *Problem Definitions and Evaluation Criteria for the CEC 2014 Special Session and Competition on Single Objective Real-Parameter Numerical Optimization.* Technical Report 201311, Computational Intelligence Laboratory, Zhengzhou University, Zhengzhou, China, and Nanyang Technological University, Singapore, December 2013. *(IEEE CEC 2014)*

Long, W., Jiao, J., Liang, X.-M., & Tang, M.-Z. (2018). Inspired grey wolf optimizer for solving large-scale function optimization problems. *Applied Mathematical Modelling*, 60, 112–126. doi:[10.1016/j.apm.2018.03.005](https://doi.org/10.1016/j.apm.2018.03.005) *(IGWO — Nonlinear Convergence)*

Makhadmeh, S. N., Al-Betar, M. A., Doush, I. A., Awadallah, M. A., Kassaymeh, S., Mirjalili, S., & Zitar, R. A. (2024). Recent Advances in Grey Wolf Optimizer, its Versions and Applications: Review. *IEEE Access*, 12, 22991–23028. doi:[10.1109/access.2023.3304889](https://doi.org/10.1109/access.2023.3304889)

Mirjalili, S., Mirjalili, S. M., & Lewis, A. (2014). Grey Wolf Optimizer. *Advances in Engineering Software*, 69, 46–61. doi:[10.1016/j.advengsoft.2013.12.007](https://doi.org/10.1016/j.advengsoft.2013.12.007) *(Canonical GWO)*

Mittal, N., Singh, U., & Sohi, B. S. (2016). Modified Grey Wolf Optimizer for global engineering optimization. *Applied Computational Intelligence and Soft Computing*, 2016, Article 7950348, 1–16. doi:[10.1155/2016/7950348](https://doi.org/10.1155/2016/7950348) *(mGWO — Exponential Decay)*

Molina, D., Moreno-Garcia, F., & Herrera, F. (2017). Analysis among winners of different IEEE CEC competitions on real-parameters optimization: Is there always improvement?. *2017 IEEE Congress on Evolutionary Computation (CEC)*, 805–812. doi:[10.1109/cec.2017.7969392](https://doi.org/10.1109/cec.2017.7969392)

Molina, D., Poyatos, J., Ser, J. D., García, S., Hussain, A., & Herrera, F. (2020). Comprehensive Taxonomies of Nature- and Bio-inspired Optimization: Inspiration Versus Algorithmic Behavior, Critical Analysis Recommendations. *Cognitive Computation*, 12(5), 897–939. doi:[10.1007/s12559-020-09730-8](https://doi.org/10.1007/s12559-020-09730-8)

Morales-Castañeda, B., Zaldívar, D., Cuevas, E., Fausto, F., & Rodríguez, A. (2020). A better balance in metaheuristic algorithms: Does it exist?. *Swarm and Evolutionary Computation*, 54, 100671. doi:[10.1016/j.swevo.2020.100671](https://doi.org/10.1016/j.swevo.2020.100671)

Moré, J. J., & Wild, S. M. (2009). Benchmarking Derivative-Free Optimization Algorithms. *SIAM Journal on Optimization*, 20(1), 172–191. doi:[10.1137/080724083](https://doi.org/10.1137/080724083)

Nadimi-Shahraki, M.-H., Taghian, S., & Mirjalili, S. (2021). An improved grey wolf optimizer for solving engineering problems. *Expert Systems with Applications*, 166, Article 113917. doi:[10.1016/j.eswa.2020.113917](https://doi.org/10.1016/j.eswa.2020.113917) *(I-GWO — Dimension Learning-Based Hunting)*

Neri, F., & Tirronen, V. (2009). Recent advances in differential evolution: a survey and experimental analysis. *Artificial Intelligence Review*, 33(1-2), 61–106. doi:[10.1007/s10462-009-9137-2](https://doi.org/10.1007/s10462-009-9137-2)

Niu, P., Niu, S., Liu, N., & Chang, L. (2019). The defect of the Grey Wolf optimization algorithm and its verification method. *Knowledge-Based Systems*, 171, 37–43. doi:[10.1016/j.knosys.2019.01.018](https://doi.org/10.1016/j.knosys.2019.01.018)

Piotrowski, A. P., Napiórkowski, J. J., & Rowiński, P. M. (2014). How novel is the "novel" black hole optimization approach? *Information Sciences*, 267, 191–200. doi:[10.1016/j.ins.2014.01.026](https://doi.org/10.1016/j.ins.2014.01.026)

Piotrowski, A. P., Napiorkowski, M. J., Napiorkowski, J. J., & Rowinski, P. M. (2017). Swarm intelligence and evolutionary algorithms: Performance versus speed. *Information Sciences*, 384, 34–85. doi:[10.1016/j.ins.2016.12.028](https://doi.org/10.1016/j.ins.2016.12.028)

Rezaei, H., Bozorg-Haddad, O., & Chu, X. (2018). Grey Wolf Optimization (GWO) algorithm. In O. Bozorg-Haddad (Ed.), *Advanced Optimization by Nature-Inspired Algorithms*, Studies in Computational Intelligence, Vol. 720, 81–91. Springer, Singapore. doi:[10.1007/978-981-10-5221-7_9](https://doi.org/10.1007/978-981-10-5221-7_9)

Sörensen, K. (2015). Metaheuristics—the metaphor exposed. *International Transactions in Operational Research*, 22(1), 3–18. doi:[10.1111/itor.12001](https://doi.org/10.1111/itor.12001)

Stanovov, V., Akhmedova, S., & Semenkin, E. (2021). NL-SHADE-RSP algorithm with adaptive archive and selective pressure for CEC 2021 numerical optimization. In *2021 IEEE Congress on Evolutionary Computation (CEC)*, 809–816. doi:[10.1109/CEC45853.2021.9504959](https://doi.org/10.1109/CEC45853.2021.9504959) *(NL-SHADE-RSP)*

Storn, R., & Price, K. (1997). Differential evolution–a simple and efficient heuristic for global optimization over continuous spaces. *Journal of Global Optimization*, 11(4), 341–359. doi:[10.1023/A:1008202821328](https://doi.org/10.1023/A:1008202821328) *(DE)*

Swan, J., Adriaensen, S., Brownlee, A. E., Hammond, K., Johnson, C. G., Kheiri, A., Krawiec, F., Merelo, J., Minku, L. L., Özcan, E., Pappa, G. L., García-Sánchez, P., Sörensen, K., Voß, S., Wagner, M., & White, D. R. (2022). Metaheuristics “In the Large”. *European Journal of Operational Research*, 297(2), 393–406. doi:[10.1016/j.ejor.2021.05.042](https://doi.org/10.1016/j.ejor.2021.05.042)

Tanabe, R., & Fukunaga, A. (2013). Success-history based parameter adaptation for differential evolution. In *2013 IEEE Congress on Evolutionary Computation (CEC)*, 71–78. doi:[10.1109/CEC.2013.6557555](https://doi.org/10.1109/CEC.2013.6557555) *(SHADE)*

Tanabe, R., & Fukunaga, A. S. (2014). Improving the search performance of SHADE using linear population size reduction. In *2014 IEEE Congress on Evolutionary Computation (CEC)*, 1658–1665. doi:[10.1109/CEC.2014.6900380](https://doi.org/10.1109/CEC.2014.6900380) *(L-SHADE)*

Van Thieu, N. (2024). Opfunu: An open-source Python library for optimization benchmark functions. *Journal of Open Research Software*, 12(1), 8. doi:[10.5334/jors.508](https://doi.org/10.5334/jors.508) *(Opfunu)*

Vargha, A., & Delaney, H. D. (2000). A critique and improvement of the CL common language effect size statistics of McGraw and Wong. *Journal of Educational and Behavioral Statistics*, 25(2), 101–132. doi:[10.3102/10769986025002101](https://doi.org/10.3102/10769986025002101)

Wang, H., Vermetten, D., Ye, F., Doerr, C., & Bäck, T. (2022). IOHanalyzer: Detailed Performance Analyses for Iterative Optimization Heuristics. *ACM Transactions on Evolutionary Learning and Optimization*, 2(1), 1–29. doi:[10.1145/3510426](https://doi.org/10.1145/3510426)

Wang, C. H., Hu, K., Wu, X., & Ou, Y. (2025). Rethinking Metaheuristics: Unveiling the Myth of “Novelty” in Metaheuristic Algorithms. *Mathematics*, 13(13), 2158. doi:[10.3390/math13132158](https://doi.org/10.3390/math13132158)

Weise, T., Chiong, R., & Tang, K. (2012). Evolutionary Optimization: Pitfalls and Booby Traps. *Journal of Computer Science and Technology*, 27(5), 907–936. doi:[10.1007/s11390-012-1274-4](https://doi.org/10.1007/s11390-012-1274-4)

Wilcoxon, F. (1945). Individual comparisons by ranking methods. *Biometrics Bulletin*, 1(6), 80–83. doi:[10.2307/3001968](https://doi.org/10.2307/3001968)

Wolpert, D. H., & Macready, W. G. (1997). No free lunch theorems for optimization. *IEEE Transactions on Evolutionary Computation*, 1(1), 67–82. doi:[10.1109/4235.585893](https://doi.org/10.1109/4235.585893)
