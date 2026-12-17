---
title: "How Budget Split and Optimum Location Shape Conclusions About a Grey Wolf Optimizer Variant: An Evaluation at a Fixed Evaluation Budget"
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

We ask how the split of a fixed evaluation budget between epochs and population, and the location of the optimum, change the conclusions one draws about a variant of the Grey Wolf Optimizer. The case study is GWO_LN, designed to lower the final error of GWO by a nonlinear schedule for $a$ and by scaling $\mathbf{C}$ with $a$. It is evaluated against GWO (with greedy replacement) and ILSMGWO. Each algorithm gets exactly 50000 evaluations and 15 paired runs per problem, split ten ways, on unshifted functions, shifted functions, CEC2014 and 20 engineering problems. Each dimension is analyzed separately with exact paired tests, Holm correction and Friedman tests. The profile $5000 \times 10$ is confirmatory but was chosen on earlier data, and nine are exploratory. At $5000 \times 10$ GWO_LN has no significant win against GWO in any suite at any dimension except two CEC2014 cells, and a global Holm correction gives 0/373/24 of 397. Gains appear only in exploratory profiles with few epochs, mainly on origin-centered functions: at $10 \times 5000$ LN against GWO is 59/48/5 on the origin group and 1/58/7 on the shifted suite (summaries over dimensions), and a post hoc matched analysis shows the same drop in the four profiles with the fewest epochs. ILSMGWO beats both on shifted, off-origin and CEC2014 functions in most profiles. No ablation and no state-of-the-art comparator were run, the lessons rest on one variant, and a pre-registered replication and two further variants are pending `\textcolor{red}{[pending: data]}`{=latex}.

*Index Terms*—Grey wolf optimizer, control-parameter schedule, fixed-budget benchmarking, shifted functions, center bias, nonparametric statistical tests.




## 1. Introduction

Many problems in engineering and data analysis reduce to minimizing a function $f:\mathbb{R}^D \to \mathbb{R}$ over a box when $f$ can only be evaluated and each evaluation is costly. Population-based metaheuristics are a common choice for this task. One of the most applied is the Grey Wolf Optimizer (GWO; Mirjalili et al., 2014), which has a large literature of variants and applications (Faris et al., 2018; Makhadmeh et al., 2024).

GWO keeps a population of candidate solutions. In each update it ranks the population and takes the three best members as leaders. Each member then builds one candidate per leader, by stepping from the leader by a randomized fraction of the distance between the leader and itself, and moves to the mean of the three candidates. A scalar $a$ sets the size of the steps. It decreases linearly from 2 to 0 over the run, so steps are large early and small late. A second random coefficient, $\mathbf{C} = 2\,\mathbf{r}_2$ with $\mathbf{r}_2$ uniform on $[0,1]^D$, rescales each leader coordinate before the distance is taken, and its mean is 1 throughout the run. Both choices are deliberate. Mirjalili et al. (2014) describe the linear decrease of $a$ as the device that shifts the search from exploration to exploitation, and they keep $\mathbf{C}$ random in every update so that the leaders' influence is stochastic. The experiments in this paper do not use the original update literally. They use GWO with greedy replacement: a member is replaced by its candidate only when the candidate is better. We call this baseline GWO (with greedy replacement) and never the original. Section 3 gives its equations.

Four lines of criticism bear on GWO and on any change to it.

- *Whether the methods are new.* Camacho Villalón et al. (2020) argue that GWO contains no component that is new relative to earlier methods, and Camacho-Villalón et al. (2022) argue that its metaphor misleads readers about what the update does, in line with the general case made by Sörensen (2015). We accept both. In this paper GWO is a population method with a step-size schedule, and no result is explained through the metaphor.
- *Position of the optimum.* Niu et al. (2019) report that GWO degrades when the optimum is moved away from the origin. Kůdela (2022) shows that methods biased toward the center of the domain look strong on suites whose optima sit there, and Kononova et al. (2015) study structural bias in population-based algorithms more generally. A win on an origin-centered function is therefore weak evidence.
- *The schedule has been revisited before.* Mittal et al. (2016) replaced the linear decrease with an exponential-type decay, and Long et al. (2018) used a nonlinear control parameter for large-scale problems. The reviews cited above list many more variants. These changes are not shown to be defects of the linear schedule. They show that its timing is an open design question.
- *Budget split.* Piotrowski et al. (2017) show that the performance of swarm and evolutionary algorithms depends on the number of evaluations allowed. How a fixed budget is divided between the number of epochs and the population size has been studied for other algorithms `\textcolor{red}{[pending: ref]}`{=latex}, and we have not found a study for GWO.

Against this background we evaluate GWO_LN (GWOLN), a variant of GWO (with greedy replacement). The study began as a test of whether this variant, which was designed with the aim of lowering the final error of GWO, does so, and it reports where the variant does and does not. The design starts from one idea: the coefficient $\mathbf{C}$ should be a control variable tied to the schedule, as the step coefficient $\mathbf{A}$ already is. GWO_LN changes two things relative to GWO (with greedy replacement). The schedule becomes $a(t) = 2\bigl(1 - (t/T)^{\ln(\max(t,2))}\bigr)$ for update $t$ of $T$. The coefficient becomes $\mathbf{C} = a\,\mathbf{r}_2$ instead of $2\,\mathbf{r}_2$, so it is scaled by the same parameter that scales the step coefficient $\mathbf{A} = a(2\mathbf{r}_1 - 1)$. Both are the replacements of choices that Mirjalili et al. (2014) made on purpose. We treat GWO_LN as a revisit of those choices. Section 3 derives the equations and analyzes what the changes do. Two properties are worth stating here because they limit what the changes can be expected to do. First, with $\mathbf{C} = a\,\mathbf{r}_2$ the distance in the update tends to $|\mathbf{X}|$, the position measured from the origin, as $a \to 0$. GWO_LN therefore does not remove the dependence of GWO on the origin, and it is not designed to. Second, the two changes are made together, and no experiment here separates them.

We also include ILSMGWO as a comparator that was declared before the run. It is a GWO-family method whose update is translation-equivariant (the clipping to the box and the initialization in it are not), with a different schedule, a different scaling of the step and an adaptive memory for its two coefficients. It changes several things at once, so it is a comparator and not an ablation of GWO_LN. It tells us whether a method whose update has no dependence on the origin by construction does better than GWO_LN on the same problems.

Every deficiency above leads to a hypothesis, a test and the place where the answer appears. Table 1 lists them. The hypotheses H1 to H5 were formulated before the analysis of this sweep. No time-stamped registration of them exists, and Table 1 in this form was written after the data. An earlier protocol, drafted on 4 December 2026 and never run, had a different hypothesis set (H1 to H8) built on a factorial design (schedule and coupling contrasts), a population of 50 as primary setting and CEC2017 as a primary suite. The results column gives the outcome from Section 5 (Table 23).

**Table 1.** Map from deficiency to hypothesis, test and evidence. LN, ILS and GWO are GWO_LN, ILSMGWO and GWO (with greedy replacement). Sections and appendix tables are given by number; the results column summarizes Section 5.

| Deficiency or open question | Hypothesis | Test | Table or figure | Result |
|---|---|---|---|---|
| The linear schedule fixes one timing for every budget (Mirjalili et al., 2014); earlier nonlinear schedules exist (Mittal et al., 2016; Long et al., 2018). $\mathbf{C} = 2\,\mathbf{r}_2$ has mean 1 and does not follow the schedule | H1: the schedule of GWO_LN (a long phase with large $a$, then a fast decrease) together with $\mathbf{C} = a\,\mathbf{r}_2$ changes the final error relative to GWO, through timing and through late exploitation. The two changes are one joint hypothesis, because no ablation was run | LN vs GWO, paired Wilcoxon with Holm, per suite, dimension and profile; Friedman with Iman–Davenport per dimension; $A_{12}$ | Tables 10 to 18 and S3; Appendices A and B | Supported: at $5000 \times 10$ almost all significant differences go against GWO_LN; across exploratory profiles they go both ways; the timing and late-exploitation part is untested (Section 5) |
| The design expectation behind GWO_LN | Design expectation (not one of H1 to H5): GWO_LN lowers the final error of GWO | As for H1 | Tables 10 to 18 | Not supported at the confirmatory profile: no win in any suite at any $D$ except two CEC2014 cells (Section 5) |
| Results depend on the position of the optimum (Niu et al., 2019; Kůdela, 2022; Kononova et al., 2015) | H2: GWO_LN's gains over GWO persist when the optimum is shifted away from the origin | LN vs GWO, origin-centered functions against their shifted versions and against the math groups by optimum location | Landscape figure (Section 4); Tables 8, 9 and 11, Figure 3 | Not supported (exploratory). The pre-declared comparison of the origin group with the shifted suite gives 59/48/5 against 1/58/7 at $10 \times 5000$ (summaries over $D$), and a post hoc matched analysis of 8 functions agrees. The confirmatory basis is pending `\textcolor{red}{[pending: data]}`{=latex} (Section 5.1) |
| Performance depends on how a fixed budget is split (Piotrowski et al., 2017, for the number of evaluations; the split for GWO is examined here) | H3: the direction and size of the difference between LN and GWO depend on the profile and on $D$ | Ten budget profiles from $10 \times 5000$ to $5000 \times 10$ analyzed the same way; confirmatory profile $5000 \times 10$ (designated before this sweep, but chosen as the best configuration of an earlier pilot), the other nine exploratory | Tables 11, 13, 15 and 18, Figure 3; Appendix A | Consistent with (descriptive; no profile × algorithm test; exploratory) (Section 5) |
| Evidence on constrained, mixed real problems is scarce | H4: on 20 engineering problems, with feasibility ranked first, GWO_LN differs from GWO in feasibility rate, violation or objective; the direction is open and may differ from the unconstrained suites | Feasibility rate, violation and best objective, feasible run before infeasible run | Tables 19 to 21; Appendix A | Supported, against GWO_LN: no win in any profile and losses on the solvable problems; at $5000 \times 10$ the differences are in the objective and mean feasibility is equal (Section 5.4) |
| A GWO-family method with a translation-equivariant update may be the stronger reference | H5: ILSMGWO is competitive with or better than GWO_LN | ILS vs LN and ILS vs GWO, same protocol | Tables 10, 12, 14, 17, 20, S4 and S5; Appendix A | Partially supported: ILS is better on shifted, off-origin and CEC2014 functions in most profiles, including $5000 \times 10$, and worse on origin-centered functions (at $5000 \times 10$ ILS vs LN 9/39/64, ILS vs GWO 7/41/64) and noisy functions, on the solvable engineering problems at $5000 \times 10$, and on shifted and CEC2014 functions at high $D$ with few epochs (Sections 5.1 to 5.4) |

The design is fixed. LN, ILS and GWO each receive exactly 50,000 function evaluations per run, 15 runs per problem and the same seeds. The initial population counts toward the budget. Ten budget profiles divide it between epochs and population size, from $10 \times 5000$ to $5000 \times 10$. The problems come from four suites: unconstrained analytical functions at $D = 10$ to $120$, 11 shifted functions, 8 of which also appear unshifted (a seeded random shift per coordinate, $o_d \sim U(0.8\,l_d, 0.8\,u_d)$, the same vector for all three algorithms), the 30 CEC2014 functions at $D = 10$ to $100$, and 20 engineering problems. The descriptive tables of every problem are in Appendix A, the Friedman tables in Appendix B, and every pairwise test in Supplementary Data D1. The main finding is the confirmatory one. At $5000 \times 10$ GWO_LN has no significant win against GWO in any suite at any dimension, except two CEC2014 cells (at $D = 30$ and 50). A Holm correction over the whole set of 397 LN-against-GWO tests of the five groups at this profile gives @{global-holm:LN-GWO:evidence:5000x10}, so the confirmatory count is no win and 24 losses. Wins appear only in the exploratory profiles with few epochs, mainly where the optimum sits at the origin. In the pre-declared comparison of the origin group with the shifted suite at $10 \times 5000$, LN against GWO is @{wtl-sum:LN-GWO:origin:10x5000} on the origin group and @{wtl-sum:LN-GWO:shifted:10x5000} on the shifted suite (summaries over $D$, defined in Section 5).

The result at the confirmatory profile does not favor GWO_LN, so the paper is written as an evaluation study. Its question is how the split of a fixed budget between epochs and population, and the location of the optimum, change the conclusions one draws about a GWO variant. GWO_LN, GWO (with greedy replacement) and ILSMGWO are the case study. The hypotheses H1 to H5 of Table 1 were formulated before the analysis of this sweep and are kept here with their outcomes. Only the framing changed after the analysis.

For ILSMGWO the main finding is that it is better than both on shifted, off-origin and CEC2014 functions in most profiles, including $5000 \times 10$ (Section 5), and worse on origin-centered and noisy functions.

The contributions, each limited to what the evidence supports, are these.

1. A case study: a sweep of three GWO-family algorithms at a fixed 50,000 evaluations over ten splits of the budget between epochs and population, from $10 \times 5000$ to $5000 \times 10$, with 15 paired runs per cell (Sections 4 and 5).
2. A comparison of origin-centered and shifted functions, including a post hoc matched analysis of the 8 functions present in both versions, which indicates that the few-epoch gains of GWO_LN largely vanish when the optimum is shifted (Section 5.1).
3. A reporting protocol: exact paired tests with the Holm correction within each suite, dimension, profile and pair and no pooling over dimensions; ties classified as ceiling, floor-like or unresolved; a split of the engineering problems into solvable and never-feasible; and complete per-test files (Appendices A and B, Supplementary Data D1).
4. A pre-registered confirmatory replication of the origin-versus-shifted comparison, with a moved-bounds control, and two published variants run through the same sweep (Section 4.7). `\textcolor{red}{[pending: data]}`{=latex} `\textcolor{red}{[pending: data]}`{=latex}

We do not claim that GWO_LN is better than GWO in general. The no free lunch theorems (Wolpert & Macready, 1997) rule out such a claim over all problems. We also make no claim about rotation invariance, about the established state-of-the-art algorithms, or about the metaphor. The study has these limits. There is no state-of-the-art comparator (L-SHADE, NL-SHADE-RSP, CMA-ES). There is no factorial ablation of the timing of the schedule against $\mathbf{C} = a\,\mathbf{r}_2$. There are 15 runs per cell. ILSMGWO is the only other GWO-family method in the main sweep, and it has its own memory, so the lessons of Section 6 rest on one variant until the runs of Section 4.7 are available `\textcolor{red}{[pending: data]}`{=latex}. The stated $f^*$ of some opfunu functions is unverified. The budget of 50,000 evaluations is smaller than the one the CEC2014 protocol prescribes for its functions, so we make no comparison with published CEC2014 numbers (Liang et al., 2013). L-SHADE, jSO, NL-SHADE-RSP, CMA-ES, other GWO variants, the CEC2017 and CEC2022 suites and a factorial ablation were not run. Section 4.8 lists them as future work.

The rest of the paper is organized as follows. Section 2 reviews related work. Section 3 states the three algorithms and the rationale for GWO_LN. Section 4 describes the problems, budgets, measures and statistical protocol, and lists the threats to validity. Section 5 reports the results one dimension at a time, with shifted problems first. Section 6 discusses what the results mean for how a GWO variant should be evaluated, and what they cannot show, and Section 7 concludes. Appendix A holds the descriptive tables, Appendix B the Friedman tables, and the supplement the remaining summary tables.




## 2. Related Work

This section covers the Grey Wolf Optimizer and its variants (Section 2.1), the criticism of GWO and of metaphor-based metaheuristics (Section 2.2), nonlinear schedules for the control parameter (Section 2.3), bias toward the center of the search space (Section 2.4) and benchmarking practice (Section 2.5). Section 2.6 states what this paper does and does not do.

### 2.1 The Grey Wolf Optimizer and its variants

Mirjalili et al. (2014) introduced the Grey Wolf Optimizer (GWO) for continuous optimization, and Rezaei et al. (2018) give a textbook account. Without the narrative, GWO keeps a population of candidate solutions and, at each update, picks the three best. Every solution then moves to the mean of three points, each one a randomized step relative to one leader. For a leader $L \in \{\alpha, \beta, \delta\}$ the step is $\mathbf{X}'_L = \mathbf{X}_L - \mathbf{A}_L \odot |\mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X}|$. The entries of $\mathbf{A}_L$ are drawn uniformly from $[-a, a]$ and those of $\mathbf{C}_L$ uniformly from $[0, 2]$. The scalar $a$ falls linearly from 2 to 0 over the run, so steps around the leaders are large early and contract late. Section 3 gives the full formulation.

Faris et al. (2018) and Makhadmeh et al. (2024) review the many modified, hybridized and application-specific variants. Two groups matter here. The first keeps the move and changes the schedule of $a$ (Section 2.3). The second changes the move itself. Long et al. (2018) introduced an inspired GWO (IGWO) for large-scale problems that combines a nonlinear control of $a$ with a modified position update `\textcolor{red}{[pending: check]}`{=latex}. Nadimi-Shahraki et al. (2021) introduced an improved grey wolf optimizer (I-GWO), with a dimension learning-based hunting step: each solution builds a second candidate from information shared with neighbours, and the better of the two is kept. I-GWO builds more than one candidate per solution, so its cost per update differs from GWO's, and comparisons with it have to be made at equal numbers of function evaluations. IGWO and I-GWO are different algorithms despite the similar names. None of mGWO, IGWO or I-GWO was run in the main sweep; mGWO and I-GWO are part of the pre-registered runs of Section 4.7, and IGWO is future work (Section 4.8).

The variant under evaluation is GWO_LN (GWOLN). Relative to the GWO that serves as baseline in our experiments, GWO with greedy replacement (linear $a$, $\mathbf{C}_L = 2\mathbf{r}_2$, a solution replaced only when the new position is better), it changes two things: the schedule of $a$, and the coupling $\mathbf{C}_L = a\,\mathbf{r}_2$. Section 3 states both exactly. We also run a third algorithm, ILSMGWO, as a pre-declared reference. It is a GWO-family method whose search does not depend on where the origin lies: it uses the step $\mathbf{X}_L - A\,C\,|\mathbf{X}_L - \mathbf{X}|$ and scales $A$ and $C$ by factors drawn from a shared success-history memory of the kind used in the SHADE line of differential evolution (Tanabe & Fukunaga, 2013, 2014). ILSMGWO is a comparator. It changes the move, the schedule, the scaling and the memory at once, and Section 4.3 defines it.

### 2.2 Critiques of GWO and of metaphor-based metaheuristics

A long line of criticism holds that many recent metaheuristics hide behind a metaphor. Sörensen (2015) made the general case: a vocabulary of animals or physical processes makes it hard to see whether a method differs from existing ones. Piotrowski et al. (2014) questioned how new the black hole optimization approach is. Molina et al. (2020) built two taxonomies of nature- and bio-inspired algorithms, one by inspiration and one by algorithmic behavior, and recommend analysis by behavior. Wang et al. (2025) revisit the myth of novelty, Swan et al. (2022) argue for treating metaheuristics as reusable components, and Camacho-Villalón et al. (2026) rethink the role of metaphors in design.

GWO is a named target. Camacho Villalón et al. (2020) analyzed GWO together with the firefly and bat algorithms and argued that none contains a component that is new relative to earlier methods. Camacho-Villalón et al. (2022) extended the argument to six algorithms inspired by animals, GWO among them, and called them misleading techniques: the metaphor suggests mechanisms that the equations do not implement, and the equations recombine known operators. We accept the central point. GWO, and therefore GWO_LN, is a population method that moves solutions by randomized steps relative to the current best solutions, with a step-size schedule. We use that description throughout and do not explain any result through the metaphor.

The critique also bears on how GWO_LN should be presented. It is a change to two parameters of an existing method, and we claim no new mechanism. Mirjalili et al. (2014) chose the linear $a$ and the random $\mathbf{C}$ on purpose, as devices for balancing wide and narrow search and for stochastic emphasis of the leaders. The paper revisits those choices and does not treat them as errors. ILSMGWO recombines known components (a leader-based step, a nonlinear schedule, a success-history memory), and we report it as such.

### 2.3 Nonlinear schedules for the control parameter

The schedule of $a$ is the most common target of GWO modifications. Mittal et al. (2016) introduced the modified GWO (mGWO), in which $a$ follows a nonlinear, exponential-type decay instead of a linear one. Long et al. (2018) combined a nonlinear control of $a$ with a change of the position update. Faris et al. (2018) and Makhadmeh et al. (2024) list further schedule variants `\textcolor{red}{[pending: ref]}`{=latex}. GWO_LN is therefore the latest of several revisits of the same parameter. What distinguishes it, if anything, is the specific shape and the coupling of $\mathbf{C}$ to $a$, since the idea of a nonlinear schedule is old.

The premise behind all of them is that the timing of the transition from large to small steps affects the result under a fixed budget. Whether the premise holds is not obvious. The claim that a schedule "balances exploration and exploitation" is usually argued through the threshold $|A| > 1$ `\textcolor{red}{[pending: ref]}`{=latex}. Exploration and exploitation are seldom measured directly (Črepinšek et al., 2013; Morales-Castañeda et al., 2020; Dhiman et al., 2026). We therefore treat the benefit of GWO_LN's timing as a hypothesis that the data can reject, and Section 4 fixes the tests before the results are read.

### 2.4 Center bias and structural bias

Many benchmark functions have their optimum at the origin, which is also the center of a symmetric domain. Kůdela (2022) showed that algorithms with a bias toward the center of the search space can look strong on such functions and that the results say little about other problems. Kononova et al. (2015) define structural bias more generally: a tendency of population-based algorithms to concentrate on particular regions of the search space whatever the objective, which can be tested on a function that carries no information about where good solutions lie. For GWO, Niu et al. (2019) reported that its performance degrades when the optimum of a test function is moved away from the origin. We cite that work only for the observed degradation.

The mechanism we examine is our own analysis (Section 3). In the step $|\mathbf{C}_L \odot \mathbf{X}_L - \mathbf{X}|$ the term $\mathbf{C}_L \odot \mathbf{X}_L$ depends on the leader's coordinates measured from the origin. With $\mathbf{C}_L = a\,\mathbf{r}_2$ and $a \to 0$ the step tends to $|\mathbf{X}|$. Averaging the three leader-based points is translation-equivariant and is not the source. GWO_LN's two changes do not target this dependence. The question for the origin is therefore whether GWO_LN's gains over GWO survive when the optimum is moved away from the origin, and Section 4 tests that with shifted functions. ILSMGWO is included because its step does not contain the term.

Shifting the optimum while leaving the bounds in place separates the effects only partly: the origin, the domain center and the mean of a uniform initial population still coincide. Section 4.6 returns to this limit.

### 2.5 Benchmarking practice

**Methodology.** Guidance on computational experiments with heuristics goes back to Barr et al. (1995) and Hooker (1995). Beiranvand et al. (2017) collect best practices, Bartz-Beielstein et al. (2020) review benchmarking and its open issues, and Weise et al. (2012) catalogue pitfalls. A recurring point is that comparators need comparable configuration effort (Eiben & Smit, 2011; Hutter et al., 2009; López-Ibáñez et al., 2016). Piotrowski et al. (2017) compared swarm and evolutionary algorithms under different limits on function calls, and the title of that study, performance versus speed, states the lesson: a result obtained at one budget describes that budget. We therefore run ten budget profiles and report all of them.

**Views of performance.** A fixed-budget view reports the quality reached after a given number of evaluations. A fixed-target view reports the evaluations needed to reach a quality. COCO (Hansen et al., 2020) is built around the second view, Hansen et al. (2022) argue for anytime assessment, and IOHprofiler and IOHanalyzer (Doerr et al., 2018; Wang et al., 2022) support both. Our analysis is fixed-budget. Performance profiles (Dolan & Moré, 2002) and data profiles (Moré & Wild, 2009) aggregate over problem sets, and Gould & Scott (2016) show how they should be read when more than two solvers are compared. We report per problem and per dimension, so we do not use them.

**What a conclusion depends on.** Three bodies of work bear on how far a result about one GWO variant can be trusted. The budget limits what a result describes (Piotrowski et al., 2017, above). Bartz-Beielstein et al. (2020) list the open issues of benchmarking, among them the choice of problems and the reporting of results, and Molina et al. (2017) compared the winners of several competition editions. The location of the optimum limits what a win says: an algorithm that gravitates to the center of the box is helped on origin-centered functions (Kůdela, 2022; Kononova et al., 2015), and GWO has been reported to degrade when the optimum is moved (Niu et al., 2019). A third question is how a fixed number of evaluations should be divided between the number of epochs and the population size. The budget study cited above varies the number of evaluations, and the effect of population size has been studied for other swarm and evolutionary algorithms `\textcolor{red}{[pending: ref]}`{=latex}. We have not found a study of this split for GWO, but we have not searched systematically. This paper combines the three: ten splits of one budget, matched centered and shifted problems, and a report for each dimension.

**Statistics.** The field has largely adopted non-parametric tests. García et al. (2009) and Derrac et al. (2011) set out the usual procedure: the Wilcoxon signed-rank test (Wilcoxon, 1945) for pairs, and the Friedman test (Friedman, 1937, 1940) with the Iman–Davenport correction (Iman & Davenport, 1980) for several algorithms. Multiplicity is controlled with the Holm procedure (Holm, 1979) or, for the false discovery rate, the Benjamini–Hochberg procedure (Benjamini & Hochberg, 1995). Carrasco et al. (2020) review use and misuse, and Eftimov et al. (2017) compare whole distributions. A significant $p$-value does not show the size of a difference, so Arcuri & Briand (2011, 2012) recommend the Vargha–Delaney $\hat{A}_{12}$ (Vargha & Delaney, 2000) alongside each test. Section 4.5 states our protocol.

**Test beds.** The CEC competitions supply the usual suites. The 2014 suite (Liang et al., 2013) defines shifted, and for most functions rotated, problems on $[-100, 100]^D$ with a budget of $10^4 D$ evaluations. Later editions follow the same pattern (Awad et al., 2016; Kumar et al., 2021). Molina et al. (2017) compared the winners of several editions to ask whether each new winner is better than its predecessors. Several winners are differential evolution variants. L-SHADE (Tanabe & Fukunaga, 2014), a SHADE variant with linear population-size reduction (Tanabe & Fukunaga, 2013), won CEC 2014. jSO (Brest et al., 2017) refines it, and NL-SHADE-RSP (Stanovov et al., 2021) won CEC 2021. CMA-ES (Hansen & Ostermeier, 2001) adapts the full covariance matrix and, with restarts, handles multimodal problems (Auger & Hansen, 2005; Hansen, 2009). Neri & Tirronen (2009) survey DE variants and Storn & Price (1997) define DE itself. A GWO variant should not be expected to match these methods, and the no free lunch theorems (Wolpert & Macready, 1997) rule out claims of general superiority. None of them was run here (Section 4.8).

For constrained engineering problems the suite is the real-world constrained collection implemented in the enoppy library `\textcolor{red}{[pending: ref]}`{=latex}. Constraint-handling methods (penalty functions, feasibility rules) are a field of their own `\textcolor{red}{[pending: ref]}`{=latex}. Our algorithms use a static penalty and do not handle constraints in any more elaborate way (Section 4.1).

### 2.6 Position of this paper

This paper is an evaluation study. It introduces no new metaphor and no new algorithm family. It evaluates GWO_LN, a change to the schedule of $a$ and to the coupling of $\mathbf{C}$, against GWO with greedy replacement and against ILSMGWO as a pre-declared GWO-family reference, on four suites, at ten budget profiles, with the same analysis everywhere. The study began as a test of a variant designed to lower the final error of GWO, and it reports where that variant does and does not help. Three questions organize it. Does the timing of GWO_LN's schedule help? Does $\mathbf{C} = a\,\mathbf{r}_2$ help late exploitation? Do any gains hold when the optimum is shifted, or are they an artifact of the origin? Any of the three may come out negative, and negative results are reported like positive ones. If ILSMGWO is better than GWO_LN, we say so. The wider question is how the split of a fixed budget and the location of the optimum change the conclusions one draws about a GWO variant.

The critiques of Section 2.2 place three obligations on a study of a GWO variant: describe the change at the level of operators and parameters, test on problems whose optimum is not at the origin, and compare fairly at equal numbers of evaluations with comparators a reader would accept. We meet the first in Section 3. We meet the second with a shifted suite, a CEC suite and engineering problems, within the limits of Section 4.6. We meet the third in part: the budget is equal for all algorithms and stated in full, but the comparison set contains only GWO-family methods, and the state-of-the-art methods of Section 2.5 remain future work.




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

![The control parameter $a$ against $t/T$ for GWO_LN (solid, all ten horizons) and for GWO (dashed).](figures/fig_schedule.pdf){width=100%}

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




## 4. Experimental Design

We evaluate GWO_LN (GWOLN), the variant under evaluation, against GWO with greedy replacement and ILSMGWO on four problem suites, at ten budget profiles of the same total number of function evaluations. All three algorithms receive the same budget, seeds and initial populations. The design does not follow the CEC protocol, and its numbers are not comparable with published CEC tables (Section 4.6).

### 4.1 Problem suites

Table 3 summarizes the suites. Every table of wins, ties and losses, every effect size and every rank is computed per dimension (and per profile). Nothing is pooled over dimensions.

**Table 3.** Problem suites: source, number of problems, dimensions, optimal value and what each suite is for. Cell counts are function-dimension cells.

| Suite | Source | Problems | Dimensions $D$ | $f^*$ | Purpose |
|---|---|---|---|---|---|
| math | opfunu name-based functions (Van Thieu, 2024) | 38 functions, 219 cells | 10, 20, 30, 50, 80, 120 | known or best known, per function | breadth; groups by optimum location |
| shifted | the same library, 11 functions wrapped with a shift | 11 functions, 66 cells | 10, 20, 30, 50, 80, 120 | 0 | whether results hold when the optimum is off the origin |
| CEC2014 | opfunu `cec2014` (Liang et al., 2013) | 30 functions, 150 cells | 10, 20, 30, 50, 100 | $100k$ for function $k$ | shifted and rotated standard suite |
| engineering | enoppy RWCO 2020 problems `\textcolor{red}{[pending: ref]}`{=latex} | 20 distinct problems | fixed per problem (2 to 48) | best known, not read from code | constrained problems |

#### 4.1.1 Mathematical functions, grouped by optimum location

The math suite takes the functions that the opfunu library provides by name. We label each function-dimension cell by where its optimum lies, evaluating the function at the origin and at the library's stated optimum $\mathbf{x}^*$ (`optima.csv`). In the *origin* group, $f(\mathbf{0})$ equals $f^*$ within a tolerance of $10^{-6}\max(1, |f^*|)$. In the *off-origin* group, $f(\mathbf{x}^*)$ matches $f^*$ but $f(\mathbf{0})$ does not. In the *unverified* group, neither does, so the stated $f^*$ is not confirmed by the library's own optimum. Quartic and XinSheYang01, whose noise is additive and multiplicative respectively, form a *noisy* group. Table 4 lists the groups. The labels were assigned from evaluations, not from the function formulas. Only one function changes group between dimensions: Mishra07, $(\prod_d x_d - D!)^2$, is unverified at $D = 10$ and $D = 20$ and *degenerate* at $D = 30$, 50 and 80. Its $f^* = 0$ needs $\prod_d x_d = D!$ inside $[-10, 10]^D$, whose largest possible product is $10^D$, and $D! > 10^D$ for $D \ge 25$, so the stated optimum is unreachable. The rule was adopted after the tests were computed, on a criterion that does not depend on the outcomes (the inequality above). It is therefore not a pre-registered exclusion. Its effect on the main comparison is small: LN against GWO on the three degenerate cells at $5000 \times 10$ is 0/2/1 summed over the three cells. The three degenerate cells are left out of every count in the text, with a footnote where a group count is given; they stay in Appendix A. The cells per group and dimension are, for the origin group, 19 at each of $D = 10$, 20, 30 and 50 and 18 at $D = 80$ and 120; for the off-origin group, 9 at every dimension; for the unverified group, 8 at $D = 10$ and 20, 6 at $D = 30$ and 50, and 5 at $D = 80$ and 120; for the noisy group, 2 at every dimension; and 1 degenerate cell at each of $D = 30$, 50 and 80.

**Table 4.** Math suite: groups by optimum location, with the number of functions and of function-dimension cells run. Mishra07 is counted once as a function, under unverified, and its cells at $D = 30, 50, 80$ are in the degenerate row. The five groups together hold the 219 cells of the suite.

| Group | Functions | Cells | Members |
|---|---|---|---|
| origin | 19 | 112 | AMGM, Ackley01, Alpine01, Brown, ChungReynolds, Cigar, Csendes, DropWave, Exponential, Griewank, Infinity, Katsuura, Mishra11, MultiModal, NeedleEye, Salomon, YaoLiu04, Zacharov, ZeroSum |
| off-origin (unshifted) | 9 | 54 | CosineMixture, Deceptive, DeflectedCorrugatedSpring, DixonPrice, Levy03, Mishra01, Mishra02, Qing, Quintic |
| unverified $f^*$ | 8 | 38 | Alpine02, Deb01, EggHolder, LennardJones, Mishra07 (at $D = 10, 20$ only), OddSquare, Parsopoulos, Rana |
| degenerate | — (Mishra07, counted under unverified) | 3 | Mishra07 at $D = 30, 50, 80$ |
| noisy | 2 | 12 | Quartic, XinSheYang01 |

Two points about the table. First, the off-origin group is not shifted: its optima lie away from the origin because of the formulas, with no shift applied. It is a weak test of origin dependence. The shifted suite is the test. Second, XinSheYang01 satisfies $f(\mathbf{0}) = f^*$ because its multiplicative noise vanishes at the origin, so `optima.csv` lists it with the origin group, but the analysis moves it to the noisy group: away from the optimum the noise biases the value a run keeps. Quartic adds a non-vanishing noise term at every evaluation. A greedy run keeps the lowest noisy value it has seen, so its stored error is not $f - f^*$. We report the noisy group separately and draw no conclusion from it.

The wins that come from origin-centered functions are weak evidence about search quality. Kůdela (2022) describes why, and the mechanism for GWO is analyzed in Section 3. We report the origin group separately from the others for that reason.

#### 4.1.2 Shifted functions

The shifted suite has 11 functions: Ackley01, Sphere, Rastrigin, Rosenbrock, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon and Zacharov. Each is evaluated as $f_{\text{shift}}(\mathbf{x}) = f(\mathbf{x} - \mathbf{o})$ with the same dimensions as the math suite and $f^* = 0$, so the optimum moves to $\mathbf{x}^* + \mathbf{o}$. The bounds of the base function are kept. The shift is a seeded random vector, drawn once per function and dimension, with each coordinate $o_d \sim U(0.8\,l_d,\ 0.8\,u_d)$, such that $\mathbf{x}^* + \mathbf{o}$ lies inside the bounds. The same vector is used by all three algorithms and all runs. The seed is $(2014, D, \text{function index})$, and coordinates that would put $\mathbf{x}^* + \mathbf{o}$ outside the bounds are redrawn. The vectors are saved in `shift_vectors.csv` (columns problem, dim, coordinate, shift, x_global), which accompanies the data.

**Table 5.** Shifted suite: base function and search domain (identical in every coordinate). Every function uses the shift rule above, $o_d \sim U(0.8\,l_d, 0.8\,u_d)$ per coordinate, and has $f^* = 0$.

| Function | Domain | $f^*$ |
|---|---|---|
| Ackley01 | $[-35, 35]$ | 0 |
| Sphere | $[-100, 100]$ | 0 |
| Rastrigin | $[-5.12, 5.12]$ | 0 |
| Rosenbrock | $[-30, 30]$ | 0 |
| Alpine01 | $[-10, 10]$ | 0 |
| ChungReynolds | $[-100, 100]$ | 0 |
| Csendes | $[-1, 1]$ | 0 |
| DixonPrice | $[-10, 10]$ | 0 |
| Griewank | $[-100, 100]$ | 0 |
| Salomon | $[-100, 100]$ | 0 |
| Zacharov | $[-5, 10]$ | 0 |

Because the bounds do not move with the function, the origin, the center of the domain and the mean of a uniform initial population still coincide. A shifted function therefore separates origin dependence from translation only in part (Section 4.6).

#### 4.1.3 CEC2014

The CEC2014 suite (Liang et al., 2013) has 30 single-objective functions on $[-100, 100]^D$ with $f^* = 100k$ for function $k$. They fall in four classes: unimodal ($k = 1$–$3$), simple multimodal ($k = 4$–$16$), hybrid ($k = 17$–$22$) and composition ($k = 23$–$30$). Most are shifted and rotated, and a few are shifted only. We run $D \in \{10, 20, 30, 50, 100\}$. The official dimensions are 10, 30, 50 and 100; $D = 20$ comes from the library and has no counterpart in the competition. The error of a run is $f - 100k$.

#### 4.1.4 Engineering problems

The engineering suite has 20 distinct constrained problems from the enoppy implementation of the RWCO 2020 collection `\textcolor{red}{[pending: ref]}`{=latex}. The sweep ran 21 problems, and RobotGripperProblem is dropped as a duplicate: it is a line-for-line copy of StepConePulleyProblem (SCPP), which stays in the suite. PDP, PFSP and TRP were not run in this sweep `\textcolor{red}{[pending: check]}`{=latex}. Table 6 defines the 20 problems. Dimensions, constraint counts and bounds are read from the code of the library as run. Integer variables are those the library enforces by truncating the position before evaluation, so the column describes the code and may differ from the integer variables of the original problem statement. The best known value is not stored in the library (`f_global` is empty for every problem), so the last column of Table 6 reads "not reported" for every problem. We do not report a distance to the best known value.

After the sweep the 20 problems were split in two. The split is post hoc and describes the outcome. Five problems, BPSP, HENDC1P, HENDC2P, PINBNSP and SCPP, never had a feasible run for any algorithm at any of the ten profiles. They are the *never-feasible* group, and the three algorithms are compared on them only by constraint violation. The other 15 form the *solvable* group, defined as follows: at least one feasible run by some algorithm at some profile. A solvable problem can still have 0% feasibility at a given profile for all three algorithms, as PSADP does at 5000 × 10. The 15 and 5 problems are counted in the ledger.

**Table 6.** Engineering problems as run: dimension $D$, number of inequality and equality constraints, integer variables as enforced by the library, range of the variable bounds (smallest lower and largest upper bound over the variables; per-variable bounds are in the library) and best known objective value.

| Problem | $D$ | Ineq. | Eq. | Integer vars. | Bounds (range) | Best known |
|---|---|---|---|---|---|---|
| BPSP, blending-pooling-separation | 38 | 0 | 32 | 0 | $[0, 150]$ | not reported |
| CCSDP, tension/compression spring | 3 | 4 | 0 | 0 | $[0.05, 15]$ | not reported |
| HENDC1P, heat exchanger network, case 1 | 9 | 0 | 8 | 0 | $[0, 2\times10^{6}]$ | not reported |
| HENDC2P, heat exchanger network, case 2 | 11 | 0 | 9 | 0 | $[0, 2.05\times10^{6}]$ | not reported |
| HPP, Haverly pooling | 9 | 2 | 4 | 0 | $[0, 200]$ | not reported |
| MDCBDP, multiple disk clutch brake | 5 | 8 | 0 | 0 | $[0, 1000.99]$ | not reported |
| MPBP, multi-product batch plant | 10 | 13 | 0 | 3 | $[1, 2500]$ | not reported |
| ODIRSP, industrial refrigeration system | 14 | 15 | 0 | 0 | $[0.001, 5]$ | not reported |
| OOAUP, alkylation unit operation | 7 | 14 | 0 | 0 | $[0, 4000]$ | not reported |
| PGTDOP, planetary gear train | 9 | 10 | 1 | 9 | $[0, 124.99]$ | not reported |
| PINBNSP, propane-isobutane-n-butane separation | 48 | 0 | 38 | 0 | $[0, 150]$ | not reported |
| PS01P, process synthesis 01 | 2 | 2 | 0 | 1 | $[0, 1.99]$ | not reported |
| PS02P, process synthesis 02 | 7 | 9 | 0 | 4 | $[0, 100]$ | not reported |
| PSADP, process synthesis and design | 3 | 1 | 1 | 1 | $[0, 1.99]$ | not reported |
| PVDP, pressure vessel | 4 | 4 | 0 | 2 | $[1, 200]$ | not reported |
| RNDP, reactor network | 6 | 1 | 4 | 0 | $[0, 1]$ | not reported |
| SCPP, step-cone pulley | 5 | 8 | 3 | 0 | $[0, 90]$ | not reported |
| TBTDP, three-bar truss | 2 | 3 | 0 | 0 | $[0, 1]$ | not reported |
| WBDP, welded beam | 4 | 5 | 0 | 0 | $[0.1, 10]$ | not reported |
| WMSRP, speed reducer weight | 7 | 11 | 0 | 0 | $[0.7, 28]$ | not reported |

The search minimizes the library's penalized objective, $f(\mathbf{x}) + w \sum_k \max(0, c_k(\mathbf{x}))$ with $w = 10^{8}$. The terms $c_k$ are the inequality values $g_k$ and, for equalities, $|h_k| - \varepsilon$ with $\varepsilon = 10^{-4}$. Integer variables are truncated toward zero inside the evaluation. The penalty is static, and the algorithms contain no constraint-handling rule. Feasibility enters only the analysis. A run is called feasible when every $g_k \le 0$ and every $|h_k| \le 10^{-6}$, and the analysis treats feasibility first (Section 4.5). The two tolerances for equalities differ, which is a threat to validity (Section 4.6).

### 4.2 Landscape figure

Figure 2 shows four functions. Panels (a1–a4) are surfaces and (b1–b4) the matching contour maps, with the origin marked × and the optimum $\mathbf{x}^*$ marked $\star$. Ackley01 on $[-35, 35]^2$ and Griewank on $[-100, 100]^2$ are drawn for two variables, and their optima coincide with the origin. The third and fourth panels are two-dimensional slices of $D = 10$ problems through $\mathbf{x}^*$: coordinates 1 and 2 vary over the bounds and coordinates 3–10 are fixed at $\mathbf{x}^*$. The third is the run's shifted Ackley01, whose first two shift coordinates are $(4.11, -18.15)$, and the fourth is CEC2014 F10, the shifted Schwefel function with $f^* = 1000$. A two-dimensional view does not show how a function behaves at higher $D$.

![Landscapes of Ackley01 (a1, b1) and Griewank (a2, b2) in two variables, and of two-dimensional slices through $\mathbf{x}^*$ of the $D = 10$ shifted Ackley01 with the run's shift (a3, b3) and CEC2014 F10, shifted Schwefel with $f^* = 1000$ (a4, b4). Top: surfaces. Bottom: contour maps. The origin is marked ×, the optimum $\mathbf{x}^*$ $\star$. In the slices, coordinates 1 and 2 vary over the bounds and coordinates 3–10 are fixed at $\mathbf{x}^*$.](figures/fig_landscape.pdf)

**Figure 2.** Landscape figure. Ackley01 is nearly flat away from a narrow central funnel, and Griewank has a wide basin with regular ripples. The shifted Ackley01 slice has the same shape as Ackley01 with the funnel moved off the origin. A slice at $D = 10$ is not the function at $D = 10$.

### 4.3 Algorithms and budget profiles

All three algorithms minimize over the box $[\mathbf{l}, \mathbf{u}]$, start from a uniform random population, clip positions to the bounds and replace an agent only when its new position is better. Each update $t$ ranks the population and takes the three best agents as leaders $\mathbf{X}_1, \mathbf{X}_2, \mathbf{X}_3$. The new position of an agent is the mean of three points $\mathbf{Y}_j$, one per leader.

*GWO with greedy replacement.* $a = 2(1 - t/T)$ falls linearly from 2 to 0, $\mathbf{A}_j = a(2\mathbf{r}_1 - 1)$, $\mathbf{C}_j = 2\mathbf{r}_2$ and $\mathbf{Y}_j = \mathbf{X}_j - \mathbf{A}_j \odot |\mathbf{C}_j \odot \mathbf{X}_j - \mathbf{x}|$. We call it GWO (with greedy replacement) and not the original, because the original of Mirjalili et al. (2014) replaces every agent unconditionally.

*GWO_LN.* The move is the same, with $a = 2\bigl(1 - (t/T)^{\ln(\max(t, 2))}\bigr)$ and $\mathbf{C}_j = a\,\mathbf{r}_2$. The $\max(t, 2)$ avoids $\ln 1 = 0$, which would give $a = 0$ at the first update.

In all three schedules the horizon is $T = E - 1$, because the initial population costs one epoch. Updates run for $t = 1, \dots, T$, and $a = 0$ at the last update. GWO's schedule is therefore $a = 2 - 2t/T$.

*ILSMGWO.* $a = 2\bigl(1 - (t/T)^{\ln(t + 1)}\bigr)$. The point is $\mathbf{Y}_j = \mathbf{X}_j - A\,C\,|\mathbf{X}_j - \mathbf{x}|$ with $A = 2 f_A\, a\,(2r - 1)$ and $C = 4 f_C\, r$, drawn per coordinate. The factors $f_A$ and $f_C$ are drawn from one shared memory of $H = 6$ slots, which starts at 0.5, by a truncated Cauchy distribution with scale 0.1. Both factors are drawn from the memory and both update it, from the agents whose candidate was accepted, by a weighted Lehmer mean in the manner of L-SHADE (Tanabe & Fukunaga, 2014). The step has no term that depends on where the origin lies. ILSMGWO is a pre-declared reference from the GWO family whose update is translation-equivariant (the clipping to the box and the initialization in it are not). It is a comparator, since it changes the move, the schedule, the scaling and the memory together. If it is better than GWO_LN, the results say so.

The algorithms have no tuned parameters beyond the number of epochs $E$ and the population size $N$, apart from ILSMGWO's memory ($H = 6$, initial value 0.5, Cauchy scale 0.1), which follows its design and was not tuned here.

*Budget.* Every run is limited to exactly 50,000 function evaluations, and the initial population counts toward the limit. A profile $E \times N$ with $E \cdot N = 50{,}000$ therefore evolves $E - 1$ generations. Table 7 lists the ten profiles, and all ten are reported with the same analysis. No profile is chosen after the results are seen.

**Table 7.** Budget profiles (epochs $E$ × population $N$), generations evolved after the initial population, and evaluations per run.

| Profile $E \times N$ | Generations ($E - 1$) | Evaluations |
|---|---|---|
| 10 × 5000 | 9 | 50,000 |
| 25 × 2000 | 24 | 50,000 |
| 50 × 1000 | 49 | 50,000 |
| 100 × 500 | 99 | 50,000 |
| 200 × 250 | 199 | 50,000 |
| 250 × 200 | 249 | 50,000 |
| 500 × 100 | 499 | 50,000 |
| 1000 × 50 | 999 | 50,000 |
| 2000 × 25 | 1999 | 50,000 |
| 5000 × 10 | 4999 | 50,000 |

Each configuration is run 15 times. Run $i$ uses seed $42 + i$ for all three algorithms, and the three start from the same initial population, because the uniform initialization is the first use of the random generator. The runs are therefore paired by seed, which is what the paired tests of Section 4.5 need. The random streams need not stay aligned after initialization, so the pairing is exact only at the start. The budget is the same at every $D$ and does not scale with the dimension (Section 4.6). Cell counts are in Table 3. Every cell present in the sweep output has 15 runs and exactly 50,000 evaluations; the nine math cells absent from the output are listed in Section 4.6.

The profile 5000 × 10 is called confirmatory. It was designated before this sweep, but it was chosen as the best configuration of an earlier pilot, so it is not independent of earlier looks at the data (Section 4.6). The other nine profiles are exploratory (Section 4.5).

### 4.4 Measures

The error of a run is $e = f(\mathbf{x}_{\text{best}}) - f^*$ for the math, shifted and CEC2014 suites. Values within $10^{-8}$ of $f^*$ are set to $f^*$, which is the CEC convention (Liang et al., 2013; Awad et al., 2016; Kumar et al., 2021), and a run succeeds when $e \le 10^{-8}$. For each configuration we report the best, median, mean and standard deviation of the final error and the success rate over the 15 runs. Raw values are stored, and the floor is applied to each run in the analysis, before any mean is taken. Quartic is reported separately (Section 4.1.1).

For the engineering problems $f^*$ is not available (Table 6), so the measure is the final objective value of the penalized function together with two feasibility measures: the share of runs that end feasible and the mean constraint violation. A run is feasible when its constraint violation is at most $10^{-6}$, where the violation is $\sum_k \max(0, g_k) + \sum_k \max(0, |h_k| - 10^{-6})$ as written by the framework; this is the only definition of feasibility used. The summary reports the best, median, mean and standard deviation of the penalized objective over all 15 runs, and the feasibility rate and violation separately.

The analysis is fixed-budget. Each run contributes its final value, and tests use these per-run values. Per-run results are kept, so exact re-testing and $\hat{A}_{12}$ are possible. The study reports final values only. It does not analyze evaluations to a target or expected running time, because both depend on a threshold that we do not fix, and it does not use the anytime measures that the output files contain (the normalized area under the curve, the evaluations to target). The per-epoch curves are means, so the effect of where the budget stops cannot be read from medians or quantiles. The additional runs of Section 4.7 store per-run trajectories. For each problem the run stores the mean over the 15 runs, per epoch, of the best fitness, the diversity and the share of exploration. The curves are stored by the benchmark framework as one file per problem with per-epoch means over the 15 runs. Convergence plots are therefore mean curves, with no medians or interquartile bands.

### 4.5 Statistical protocol

A *block* is one suite at one dimension and one profile; engineering has one block per profile. A *pair* is one of GWO_LN against GWO, ILSMGWO against GWO and ILSMGWO against GWO_LN. The protocol follows the usual non-parametric practice (García et al., 2009; Derrac et al., 2011; Carrasco et al., 2020).

*Confirmatory and exploratory profiles.* The profile 5000 × 10 is confirmatory: its hypotheses and tests were declared before the run. The other nine profiles are exploratory and are reported with the same tables. No claim rests on a single exploratory cell; claims that rest on exploratory profiles (H2, H3) are labeled exploratory, and we state patterns that recur across profiles and dimensions rather than a single significant cell.

*Pairwise tests.* For each problem and pair we compare the 15 final values, paired by seed, with a two-sided Wilcoxon signed-rank test (Wilcoxon, 1945) at $\alpha = 0.05$. If every difference is zero, the pair is a tie and $p = 1$. Otherwise zero differences are dropped and tied absolute differences get midranks. The statistic is the signed-rank sum, and its $p$-value is exact: it comes from enumerating all $2^n$ sign flips ($n \le 15$), never from the normal approximation. The paired test is valid because seeds and initial populations are shared, although the random streams need not stay aligned after initialization. When all 15 differences are nonzero the smallest possible two-sided $p$ is $2^{-14}$, so the Holm procedure (Holm, 1979) can reject, but the power to detect a small effect is limited.

*Multiplicity.* The Holm correction is applied within one pair, one suite, one dimension and one profile, across all problems of that block. The family sizes are 11 shifted functions, 30 CEC2014 functions, 20 engineering problems and 34 to 38 math functions, depending on the dimension. The block contains every cell of the suite at that dimension and profile, so the noisy, unverified and degenerate math cells and the five never-feasible engineering problems are inside the Holm family even though they are left out of claims. Groups of the math suite are reporting strata that do not form separate Holm families. No correction is made across blocks, profiles, suites or pairs. This is a stated choice. The exploratory profiles multiply the number of uncorrected blocks, and the confirmatory profile is still uncorrected across dimensions, suites and pairs. As a robustness check at the confirmatory profile only, LN against GWO is also corrected once over the pooled tests of the five evidence groups (origin, off-origin, shifted, CEC2014 and solvable engineering; 397 tests) with the Holm procedure, and with the Benjamini–Hochberg procedure for the false discovery rate (Section 5). We call these the global Holm and global BH counts.

*Win, tie, loss.* From the first algorithm's side, a problem is a tie if the Holm-adjusted $p \ge 0.05$, and otherwise a win or a loss by the sign of the signed-rank sum. Ties are classed after the test: a ceiling tie has 100% success for both algorithms, a floor-like tie has 0% success for both and an $\hat{A}_{12}$ within 0.1 of 0.5 (a proxy for two algorithms stuck at a similar level far from $f^*$), and every other tie is unresolved (Section 5.8).

*Ranks across problems.* For each block we rank the three algorithms on each problem by the mean of the 15 final values (each run floored at $f^*$ as above) and apply the Friedman test (Friedman, 1937, 1940) with the Iman–Davenport correction (Iman & Davenport, 1980). Ties get average ranks, in engineering as well. Ranks are per dimension and profile: pooling dimensions would average a dimension where an algorithm helps with one where it hurts, and would treat the cells of one function as independent. For engineering problems the ranking is by feasibility rate (higher first) and then by the mean penalized value, with average ranks for ties. The never-feasible problems are therefore ranked by mean penalized value in the 20-problem engineering set, unlike the pairwise tests, which compare them by violation. The Friedman test is run on six sets, each at one dimension and one profile: origin, off-origin, shifted, CEC2014, engineering (20 problems) and engineering-solvable (15 problems). The noisy, unverified and degenerate groups are not ranked. Friedman ranks answer a different question from the pairwise tests, which look at runs, and the two can disagree.

*Effect size.* For each problem and pair we compute the Vargha–Delaney $\hat{A}_{12}$ (Vargha & Delaney, 2000) over all $15 \times 15$ pairs of runs (it is an unpaired effect size, and it does not use the pairing by seed), on the same ordering as the tests (for engineering, the feasibility-first ordering below), as $P(\text{first better}) + \tfrac{1}{2} P(\text{equal})$, so values above 0.5 favor the first algorithm. We report the median per group, separately for each dimension and profile. A significant test with $\hat{A}_{12}$ near 0.5 is a small effect.

*Feasibility first.* For engineering problems runs are ordered lexicographically: a feasible run beats an infeasible one, two feasible runs compare by objective, and two infeasible runs compare by violation. When every run of both algorithms in a pair is feasible, the Wilcoxon test above is applied to the objective. Otherwise we apply an exact two-sided sign test to the per-seed wins and losses of this ordering. This is an analysis rule, not a selection rule: the algorithms select by the penalized objective alone. The per-run files record the constraint violation and the feasibility flag.

*Reading the tables.* A result is shown in bold when it is significantly better than both other algorithms (Holm-adjusted $p < 0.05$ in both pairs). For engineering problems it must also have the highest feasibility rate, above zero. Appendix A gives the descriptive statistics of every problem, dimension and profile, with bold winners; Appendix B gives the Friedman tables; and Supplementary Data D1 gives every pairwise test with its $p$-value, Holm-adjusted $p$-value, $\hat{A}_{12}$ and outcome.

*Shifted against centered.* The origin question is whether GWO_LN's gains over GWO hold on shifted problems. We compare the win-tie-loss pattern of GWO_LN against GWO on the origin group of the math suite with the pattern on the shifted suite, at the same dimension and profile, in per-dimension tables of both. The comparison of the origin group with the shifted suite is descriptive, as pre-declared, and no interaction test is run. The analysis on the 8 functions present both unshifted and shifted (Section 5.1) was not pre-declared: it was added after the first review of these data, and it is a post hoc sensitivity check. It reuses the Holm outcomes of the full suite blocks, with no second correction, so its families differ in size between the two versions (the unshifted blocks are larger than the shifted ones). A pre-registered replication with equal families is described in Section 4.7.

### 4.6 Threats to validity

*Budget.* The budget is 50,000 evaluations at every dimension, against $10^4 D$ in CEC. As a fraction of the CEC allowance it is 1/2 at $D = 10$, 1/4 at 20, 1/6 at 30, 1/10 at 50, 1/16 at 80, 1/20 at 100 and 1/24 at 120. Results describe performance under a restricted budget, and at high $D$ the early part of the search. They cannot be compared with published CEC2014 numbers. Profiles with a very large population, such as 10 × 5000, evolve only nine generations, and at $D = 120$ they are close to random search.

*Rotation.* None of the three algorithms is invariant to rotation. GWO, GWO_LN and ILSMGWO draw their coefficients per coordinate. The math and shifted suites are not rotated, so they may favor coordinate-wise search. Only CEC2014 contains rotated functions.

*Shift.* Each shifted function has one fixed random shift per dimension, so a result on a function is a result for one optimum location. The bounds are not moved, and the origin, the domain center and the initial-population mean coincide, so shifting separates origin dependence from translation only in part. The math off-origin group is unshifted: its optima lie off the origin because of the formulas and need not be far from it.

*Noise.* Quartic has additive noise that does not vanish at the optimum, and XinSheYang01 has multiplicative noise. Neither supports a claim on search quality.

*Statistics.* With 15 runs the power to detect small effects is limited; the pilot used 30 runs, and the 15 runs here were the size of the sweep and was not set by a power calculation. The additional runs of Section 4.7 use 30. Effect sizes come without confidence intervals; the additional runs add bootstrap intervals. Several choices here are conservative within a block and permissive across blocks, as the multiplicity paragraph of Section 4.5 states. Problems in the same suite are not independent samples of a population of problems, so the Friedman test describes this set of problems only.

*Confirmatory profile and the pilot.* The profile 5000 × 10 was designated confirmatory before this sweep, but it was chosen as the best configuration observed in an earlier pilot. The pilot used six regimes (from 5000 × 10 to 10 × 5000), 14 analytical functions, 30 runs per cell and stored aggregate statistics only. The notes of the collaborator review record that 5000 × 10 was "the best configuration observed", and an earlier brief records that the reference regime was chosen after the runs were inspected `\textcolor{red}{[pending: author]}`{=latex}. The pilot is superseded because it stored no per-run values, so it allowed neither paired tests nor effect sizes, and because it used a different function set and no shifted or constrained problems. What it suggested about the questions is not documented beyond that choice. In this sweep GWO_LN has no significant win at 5000 × 10 in any suite except two CEC2014 cells (Section 5), so the pilot's preference for this regime did not replicate. We treat it as a non-replication.

*Algorithms.* Because $a = 0$ at the last update, the final update is a pure contraction onto the leaders' mean for all three schedules. ILSMGWO differs from GWO in four things at once, so a difference between ILSMGWO and GWO_LN cannot be attributed to one of them, and the paper includes no factorial ablation. GWO_LN's two changes, the schedule and the coupling, are also tested together.

*Engineering.* The search and the analysis use different tolerances for equality constraints ($\varepsilon = 10^{-4}$ in the search, $10^{-6}$ in the feasibility rule), so a run can minimize the penalized objective and still be called infeasible. Feasibility has a single definition in the analysis (violation at most $10^{-6}$), and the search does not use it. We checked the sensitivity to this choice by recomputing feasibility at the search tolerance, $10^{-4}$: 16 of 600 engineering outcomes change, all on PSADP and all involving ILSMGWO, LN against GWO stays at 0/121/79 (identical to the main analysis), and the never-feasible set shrinks to BPSP_38D, HENDC2P_11D, PINBNSP_48D, because SCPP and HENDC1P become solvable at $10^{-4}$. The never-feasible group is therefore a result at the stricter tolerance. The analysis also switches between the Wilcoxon test and the exact sign test, depending on whether any run of a pair is infeasible, so tests of different power are applied to different problems of one block. Integer variables are truncated inside the evaluation. The truncation happens inside the evaluation and the stored row is the truncated one: re-evaluating the stored best point gave bit-identical values for all three algorithms on MPBP, PS01P, PS02P, PSADP and PVDP. PGTDOP and SCPP run on versions repaired by the experiment framework: in PGTDOP the upstream evaluation unpacks seven names from six values, and in SCPP the equality constraints come back as a nested array that is flattened. The repairs leave the algebra unchanged. The penalty weight $10^{8}$ is large, and no constraint-handling method other than the static penalty is used. The best known values are not read from the library, so no distance to the optimum is reported and the best known column of Table 6 reads "not reported".

*Data.* The math suite has 219 of the 228 cells of its 38-function, six-dimension grid. Nine cells have no result in the sweep output (from `metrics.csv`): Katsuura and LennardJones at $D = 80$ and 120, OddSquare at $D = 30$, 50, 80 and 120, and Mishra07 at $D = 120$ `\textcolor{red}{[pending: check]}`{=latex}. The shifted suite has 66 cells, CEC2014 has 150, and engineering has 20.

### 4.7 Confirmatory replication and additional variants (pre-registered)

After the analysis of the sweep described above, and in response to the review of this evaluation, we registered a second set of runs on 2026-12-10 (file `docs/experiments/prereg_v3.md`, frozen when written, sha256 recorded in the request to the benchmark owner). Registration therefore comes after the v2 analysis, and the results are pending. `\textcolor{red}{[pending: data]}`{=latex} `\textcolor{red}{[pending: data]}`{=latex}

*Part A, confirmatory replication of the matched comparison.* The eight functions of Section 5.1 are run at $D = 10$, 20, 30, 50, 80 and 120 in three versions: unshifted with the library's bounds; shifted with fresh shift vectors, drawn with new seeds and not the seeds of the sweep above; and unshifted with the box translated by 0.3 of its width, so that the optimum stays inside the box while the origin, the center of the box and the mean of the initial population no longer coincide. The primary profile is $10 \times 5000$, and $100 \times 500$ and $5000 \times 10$ are secondary. Each cell has 30 runs with shared seeds and identical initial populations within a version, and exactly 50,000 evaluations. The primary hypothesis is directional: for each function and dimension at $10 \times 5000$, let $\Delta$ be $\hat{A}_{12}$ of LN against GWO on the unshifted version minus the same on the shifted version, and test that the median of $\Delta$ is above zero with an exact one-sided sign test over the 48 cells, zeros dropped, $\alpha = 0.05$. The secondary hypotheses repeat the test at the two other profiles with the Holm correction; compare the unshifted version with the moved-bounds version with a two-sided sign test whose readings are declared in advance (no difference, the gain follows the coordinate origin as in equation (11); a difference, it follows the center of the box and the initial population; a reversed difference has no prepared reading); and report per-cell outcomes with Holm families of equal size on all sides, $\hat{A}_{12}$ with bootstrap intervals, and ties classified as ceiling, floor or unresolved against the best value of the initial population.

*Part B, additional variants.* mGWO (Mittal et al., 2016) and I-GWO (Nadimi-Shahraki et al., 2021), implemented from the papers, are run through the design of this sweep: the same suites and ten profiles, 15 runs, the same seeds and shift vectors, each compared with GWO in its own Holm family, with a five-algorithm Friedman test next to the published three-algorithm one. Three descriptive questions are declared for each variant against GWO: whether net wins on the origin group are larger at $10 \times 5000$ than at $5000 \times 10$ at four of the six dimensions at least; whether net wins on the shifted suite and on CEC2014 are zero or negative in every profile at every dimension; and whether both hold in the same direction as for GWO_LN, in which case the pattern is not specific to GWO_LN. The runs store per-run trajectories and the best value of the initial population. Nothing in Sections 5 and 6 depends on these runs yet.

### 4.8 Future work (not run)

None of the following has been run, and no result for it appears in this paper. First, the variants mGWO (Mittal et al., 2016), IGWO (Long et al., 2018) and I-GWO (Nadimi-Shahraki et al., 2021), each checked against its paper. Second, the CEC2017 and CEC2022 suites (Awad et al., 2016; Kumar et al., 2021). Third, state-of-the-art comparators with their authors' defaults at the CEC budgets: L-SHADE (Tanabe & Fukunaga, 2014), jSO (Brest et al., 2017), NL-SHADE-RSP (Stanovov et al., 2021) and CMA-ES (Hansen & Ostermeier, 2001). Fourth, a factorial ablation of the two changes of GWO_LN, crossing the schedule (linear or GWO_LN) with the coupling of $\mathbf{C}$ ($2\mathbf{r}_2$ or $a\,\mathbf{r}_2$), with greedy replacement as a third factor against a GWO that replaces unconditionally. Fifth, budgets that scale with $D$ and rotated versions of the math functions.




## 5. Results

This section reports the wins, ties and losses (W/T/L) of the three pairs, one dimension at a time. A cell counts the problems of one group at one dimension and one profile on which the first-named algorithm is significantly better (W), not distinguishable (T) or significantly worse (L), after the Holm correction of Section 4.5. The pairs are LN vs GWO, ILS vs GWO and ILS vs LN; in the last, a W means that ILS wins, so a column of Ws there counts against GWO_LN. A tie is a test result. With 15 runs it also covers differences the test cannot resolve, and in the origin group many ties are cases in which both algorithms reach $f^*$ in every run (Section 5.8). A count given without a dimension is a *summary*: a sum over dimensions that adds cells of different dimensions. A summary is not a test, and no claim rests on one alone. Holm families have 11 to 38 problems, depending on suite and dimension, and the noisy, unverified and degenerate cells are inside them (Section 4.5). The sweep ran 13650 tests, 297 of them exact sign tests on engineering pairs with at least one infeasible run, and every configuration has 15 runs and 50000 evaluations.

Each subsection leads with the confirmatory profile 5000 × 10, which was designated before this sweep but chosen on earlier data (Section 4.6), and then summarizes the nine exploratory profiles. The Holm correction is not applied across profiles, so isolated exploratory cells are weak evidence. The tables here give counts without bold. Appendix A gives the descriptive tables with the winners in bold, Appendix B the Friedman tables for all profiles, and Supplementary Data D1 every pairwise test. Tables S1 to S5 (Supplementary Tables) hold the Friedman tables of the two extreme profiles and the summaries over dimensions.

*The confirmatory count.* At 5000 × 10 GWO_LN has no significant win against GWO in any suite at any dimension, except two CEC2014 cells (one at $D = 30$ and one at $D = 50$; CEC2014 2/129/19). A single Holm correction over the 397 LN-against-GWO tests of the five evidence groups at this profile gives 0/373/24 of 397: origin 0/105/7, off-origin 0/50/4, shifted 0/64/2, CEC2014 0/142/8 and solvable engineering 0/12/3. This is the confirmatory count: no win and 24 losses, and the two CEC2014 wins do not survive it. With the Benjamini–Hochberg procedure over the same tests the count is 7/323/67 of 397. The uncorrected signs of the paired differences are 92 favor LN / 232 favor GWO / 73 zero. Adding the groups that carry no claims gives 0/434/21 of 455 (Holm) and 7/369/79 of 455 (BH). The sums of the per-dimension Holm outcomes (Table S3) are 2 wins and 49 losses for the five evidence groups. The confirmatory count is the global Holm one.

There are 11 shifted functions, 8 of which also appear unshifted in the math suite. Section 5.1 comes first because the origin question is the first thing to settle (Section 4.5).

### 5.1 Shifted functions

*The pre-declared comparison.* The origin question was pre-declared as a comparison of the origin group of the math suite with the shifted suite, at the same dimension and profile, without an interaction test (Section 4.5). Table 8 gives it for LN against GWO at the profile with the fewest epochs and at the confirmatory profile. The two sides have different Holm families (19 and 11 problems per dimension), and the origin side holds functions that the shifted suite does not.

**Table 8.** Origin group against shifted suite, LN vs GWO: W/T/L per dimension at 10 × 5000 and at 5000 × 10 (confirmatory). The origin group has 19 functions per dimension (18 at $D = 80$ and 120) and the shifted suite 11. The last row is a summary.

| $D$ | Origin 10 × 5000 | Shifted 10 × 5000 | Origin 5000 × 10 | Shifted 5000 × 10 |
|---|---|---|---|---|
| $10$ | 3/15/1 | 0/6/5 | 0/18/1 | 0/9/2 |
| $20$ | 9/9/1 | 0/9/2 | 0/19/0 | 0/10/1 |
| $30$ | 10/8/1 | 0/11/0 | 0/18/1 | 0/10/1 |
| $50$ | 12/5/2 | 0/11/0 | 0/17/2 | 0/11/0 |
| $80$ | 13/5/0 | 1/10/0 | 0/15/3 | 0/10/1 |
| $120$ | 12/6/0 | 0/11/0 | 0/15/3 | 0/10/1 |
| All $D$ (summary) | 59/48/5 | 1/58/7 | 0/102/10 | 0/60/6 |


At 10 × 5000 LN beats GWO on origin functions at every dimension (59/48/5) and on shifted functions at one (1/58/7). Per dimension the origin group has 9 to 13 wins at $D \ge 20$, for example 12/5/2 at $D = 50$, against 0/11/0 on the shifted suite. At 5000 × 10 neither side has a win: origin 0/102/10, shifted 0/60/6. The difference between the two sides at 10 × 5000 is therefore an exploratory result, and the confirmatory basis is pending `\textcolor{red}{[pending: data]}`{=latex}.

*The matched set (post hoc).* Eight functions exist in both the math suite and the shifted suite: Ackley01, Alpine01, ChungReynolds, Csendes, DixonPrice, Griewank, Salomon and Zacharov, which give 48 function-dimension cells per version. This analysis was added after the first review of the data and is post hoc. Seven of the eight are in the origin group; DixonPrice is in the off-origin group, so the unshifted side is not purely origin-centered. Sphere, Rastrigin and Rosenbrock exist only shifted and are not in the match. The outcomes are the Holm outcomes of the full suite blocks, with no second correction, so the unshifted blocks (34 to 38 functions) and the shifted blocks (11) have different families (Section 4.5). Table 9 gives the matched comparison per dimension.

**Table 9.** Matched functions (post hoc), LN vs GWO: W/T/L per dimension on the 8 functions present both unshifted (U) and shifted (S), at the four profiles with the fewest epochs and at 5000 × 10 (confirmatory). The last row is a summary.

| $D$ | 10 × 5000 U | 10 × 5000 S | 25 × 2000 U | 25 × 2000 S | 50 × 1000 U | 50 × 1000 S | 100 × 500 U | 100 × 500 S | 5000 × 10 U | 5000 × 10 S |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 2/6/0 | 0/4/4 | 2/6/0 | 0/2/6 | 1/7/0 | 0/4/4 | 0/7/1 | 0/5/3 | 0/8/0 | 0/7/1 |
| $20$ | 6/2/0 | 0/6/2 | 4/4/0 | 0/4/4 | 2/6/0 | 0/5/3 | 1/7/0 | 0/3/5 | 0/8/0 | 0/8/0 |
| $30$ | 7/1/0 | 0/8/0 | 6/2/0 | 0/7/1 | 3/4/1 | 0/6/2 | 1/6/1 | 0/5/3 | 0/8/0 | 0/8/0 |
| $50$ | 7/1/0 | 0/8/0 | 7/1/0 | 0/7/1 | 5/2/1 | 0/5/3 | 3/4/1 | 0/4/4 | 0/8/0 | 0/8/0 |
| $80$ | 7/1/0 | 1/7/0 | 7/1/0 | 0/8/0 | 7/0/1 | 0/7/1 | 4/3/1 | 0/6/2 | 0/7/1 | 0/8/0 |
| $120$ | 7/1/0 | 0/8/0 | 7/1/0 | 5/3/0 | 7/0/1 | 1/6/1 | 5/2/1 | 0/6/2 | 0/6/2 | 0/8/0 |
| All $D$ (summary) | 36/12/0 | 1/41/6 | 33/15/0 | 5/31/12 | 25/19/4 | 1/33/14 | 14/29/5 | 0/29/19 | 0/45/3 | 0/47/1 |


At 10 × 5000 the matched summary is 36/12/0 unshifted and 1/41/6 shifted. The same drop appears in the next three profiles: 25 × 2000 goes from 33/15/0 to 5/31/12, 50 × 1000 from 25/19/4 to 1/33/14 and 100 × 500 from 14/29/5 to 0/29/19. From 200 × 250 on the unshifted side has few wins (8/35/5 at 200 × 250), and at 5000 × 10 neither version has a win (0/45/3 unshifted and 0/47/1 shifted). Per dimension (Table 9), the shifted versions have no win in these four profiles except $D = 80$ at 10 × 5000 (1), $D = 120$ at 25 × 2000 (5/3/0) and $D = 120$ at 50 × 1000 (1/6/1), while the unshifted versions have wins at most dimensions (for example 7/1/0 at $D = 50$ and 25 × 2000). The largest exception is $D = 120$ at 25 × 2000, shifted against 7/1/0 unshifted. The gains therefore largely, but not entirely, fail to carry over to the shifted versions.

*The shifted suite.* The 11 shifted functions give 66 cells. Table 10 shows the three pairs at the confirmatory profile.

**Table 10.** Shifted suite at the confirmatory profile 5000 × 10: W/T/L per dimension (11 functions each). In ILS vs LN, W means that ILS wins.

| $D$ | LN vs GWO | ILS vs GWO | ILS vs LN |
|---|---|---|---|
| $10$ | 0/9/2 | 6/3/2 | 6/3/2 |
| $20$ | 0/10/1 | 6/2/3 | 8/1/2 |
| $30$ | 0/10/1 | 6/2/3 | 7/2/2 |
| $50$ | 0/11/0 | 7/0/4 | 7/1/3 |
| $80$ | 0/10/1 | 7/0/4 | 7/1/3 |
| $120$ | 0/10/1 | 6/1/4 | 6/2/3 |


At 5000 × 10 LN has no win at any dimension and loses on 1 to 2 functions at each dimension except $D = 50$, where it loses none. ILS wins against GWO on 6 or 7 of the 11 functions at every dimension, and loses on 2 to 4. Against LN the pattern is the same: ILS wins on 6 to 8 functions at each dimension and loses on 2 or 3. The median $\hat{A}_{12}$ of ILS against LN on the shifted functions at this profile is between 0.84 and 0.98 over the six dimensions, and for LN against GWO between 0.35 and 0.55 (ledger ids `a12:ILS-LN:shifted:<D>:5000x10` and `a12:LN-GWO:shifted:<D>:5000x10`, for example 0.98 and 0.44 at $D = 50$).

Table 11 gives LN against GWO at every profile. LN has no win at any dimension in the seven profiles from 100 × 500 to 5000 × 10. Wins occur in three profiles only: one function at $D = 80$ at 10 × 5000, one at $D = 80$ and five at $D = 120$ at 25 × 2000, and one at $D = 120$ at 50 × 1000. At $D = 10$ LN loses on at least 2 functions in every profile, and on 7 of 11 at 25 × 2000.

**Table 11.** Shifted suite, LN vs GWO: W/T/L per dimension at the ten profiles. The last column is the confirmatory profile.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 0/6/5 | 0/4/7 | 0/6/5 | 0/6/5 | 0/7/4 | 0/5/6 | 0/8/3 | 0/7/4 | 0/9/2 | 0/9/2 |
| $20$ | 0/9/2 | 0/6/5 | 0/7/4 | 0/5/6 | 0/9/2 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 |
| $30$ | 0/11/0 | 0/9/2 | 0/9/2 | 0/7/4 | 0/10/1 | 0/10/1 | 0/10/1 | 0/10/1 | 0/11/0 | 0/10/1 |
| $50$ | 0/11/0 | 0/9/2 | 0/7/4 | 0/6/5 | 0/8/3 | 0/9/2 | 0/10/1 | 0/10/1 | 0/11/0 | 0/11/0 |
| $80$ | 1/10/0 | 1/9/1 | 0/9/2 | 0/8/3 | 0/10/1 | 0/8/3 | 0/9/2 | 0/10/1 | 0/9/2 | 0/10/1 |
| $120$ | 0/11/0 | 5/5/1 | 1/8/2 | 0/8/3 | 0/9/2 | 0/8/3 | 0/9/2 | 0/9/2 | 0/10/1 | 0/10/1 |


ILS against GWO on the shifted suite wins in every profile at $D = 10$ and 20, and in the profiles from 100 × 500 to 5000 × 10 at every dimension (ledger ids `wtl:ILS-GWO:shifted:<D>:<profile>`). It does not do so when epochs are few and $D$ is high: at 10 × 5000 from $D = 30$ and at 25 × 2000 from $D = 80$ the cells are mostly losses, for example at 10 × 5000 the cell is 0/3/8 at $D = 120$ and 0/4/7 at $D = 80$, and at 25 × 2000 it is 0/5/6 at $D = 120$. Against LN it behaves the same way: 2/0/9 at $D = 120$ and 10 × 5000, 2/2/7 at $D = 80$. Summed over dimensions, ILS against GWO is 13/32/21 at 10 × 5000 and 38/8/20 at 5000 × 10, and ILS against LN is 23/19/24 and 41/10/15 (Tables S4 and S5 give all profiles).

### 5.2 Unshifted math functions, by group

The math suite has 219 cells in four reported groups, by the location of the optimum (Section 4.1.1). Counts in the text leave out the three degenerate cells of Mishra07.[^deg]

[^deg]: Mishra07 at $D = 30$, 50 and 80 is the *degenerate* group. Its $f^* = 0$ is unreachable inside $[-10, 10]^D$ because $D! > 10^D$ for $D \ge 25$, a criterion adopted after the tests were computed, which does not depend on the outcomes (Section 4.1.1). The cells are excluded from every count in the text. For completeness, LN vs GWO over the ten profiles and the three cells is 0/20/10 (ILS vs GWO 10/20/0, ILS vs LN 10/20/0). These are not evidence of progress: at $D = 30$ the runs lie close together near $(30!)^2$. Appendix A lists them.

#### 5.2.1 Origin group

The origin group has 112 cells (19 functions at $D \le 50$, 18 at $D = 80$ and 120; Table 4). Table 12 gives the confirmatory profile.

**Table 12.** Origin group at 5000 × 10: W/T/L per dimension (19 functions at $D = 10$ to 50, 18 at 80 and 120). In ILS vs LN, W means that ILS wins.

| $D$ | LN vs GWO | ILS vs GWO | ILS vs LN |
|---|---|---|---|
| $10$ | 0/18/1 | 1/12/6 | 1/12/6 |
| $20$ | 0/19/0 | 2/9/8 | 1/10/8 |
| $30$ | 0/18/1 | 1/10/8 | 2/9/8 |
| $50$ | 0/17/2 | 1/6/12 | 2/4/13 |
| $80$ | 0/15/3 | 1/2/15 | 2/2/14 |
| $120$ | 0/15/3 | 1/2/15 | 1/2/15 |


At 5000 × 10 LN has no win against GWO at any dimension. It loses on 1 function at $D = 10$ and 30, none at $D = 20$, 2 at $D = 50$ and 3 at $D = 80$ and 120. The median $\hat{A}_{12}$ is 0.5 at every dimension (for example at $D = 50$), because most functions are tied. ILS does worse: against GWO it is 1/6/12 at $D = 50$ and 1/2/15 at $D = 120$, and against LN it is 2/4/13 and 1/2/15. The median $\hat{A}_{12}$ of ILS against GWO falls from 0.43 at $D = 30$ to 0.03 at $D = 50$.

Table 13 shows that LN's wins over GWO on origin functions are a property of the profiles with few epochs. At 10 × 5000 LN wins on 9 functions at $D = 20$, 10 at $D = 30$, 12 at $D = 50$, 13 at $D = 80$ and 12 at $D = 120$, and on 3 at $D = 10$. At 100 × 500 they are 8 or fewer at every dimension, and from 200 × 250 onward at most 4. From 500 × 100 on they are at most 1 at any dimension. The median $\hat{A}_{12}$ at 10 × 5000 rises with dimension, from 0.53 at $D = 10$ to 0.78 at $D = 20$ and 0.95 at $D = 120$. LN also loses on origin functions in the profiles from 100 × 500 onward, on up to 5 functions at one dimension (1/12/5 at $D = 120$ and 500 × 100).

**Table 13.** Origin group, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 3/15/1 | 4/15/0 | 3/15/1 | 0/16/3 | 0/18/1 | 0/18/1 | 0/17/2 | 0/18/1 | 0/17/2 | 0/18/1 |
| $20$ | 9/9/1 | 8/10/1 | 4/14/1 | 3/15/1 | 1/18/0 | 0/19/0 | 0/18/1 | 0/19/0 | 0/19/0 | 0/19/0 |
| $30$ | 10/8/1 | 10/8/1 | 8/9/2 | 3/13/3 | 2/15/2 | 1/16/2 | 0/17/2 | 0/18/1 | 0/18/1 | 0/18/1 |
| $50$ | 12/5/2 | 13/5/1 | 8/9/2 | 5/11/3 | 3/13/3 | 0/17/2 | 1/16/2 | 0/17/2 | 0/16/3 | 0/17/2 |
| $80$ | 13/5/0 | 11/6/1 | 11/4/3 | 7/8/3 | 3/12/3 | 3/11/4 | 1/13/4 | 1/13/4 | 1/13/4 | 0/15/3 |
| $120$ | 12/6/0 | 11/5/2 | 11/4/3 | 8/7/3 | 4/11/3 | 3/12/3 | 1/12/5 | 1/14/3 | 1/13/4 | 0/15/3 |


ILS against GWO on origin functions is mostly tied at $D = 10$ and mixed at $D = 20$ and 30 (for example 0/19/0 at $D = 10$ and 10 × 5000). From $D = 50$ it loses more functions than it wins in every profile (ledger ids `wtl:ILS-GWO:origin:<D>:<profile>`; for example 0/4/14 at $D = 80$ and 25 × 2000). ILS against LN loses more than it wins at $D \ge 20$ in every profile. At $D = 10$ it is mostly ties (1/17/1 at 100 × 500).

#### 5.2.2 Off-origin group

This group has 54 cells (9 functions at six dimensions). Its optima are away from the origin because of the formulas and without a shift, so it is a weak test of origin dependence (Section 4.1.1). Table 14 gives the confirmatory profile.

**Table 14.** Off-origin group at 5000 × 10: W/T/L per dimension (9 functions). In ILS vs LN, W means that ILS wins.

| $D$ | LN vs GWO | ILS vs GWO | ILS vs LN |
|---|---|---|---|
| $10$ | 0/9/0 | 3/5/1 | 3/5/1 |
| $20$ | 0/9/0 | 6/2/1 | 7/1/1 |
| $30$ | 0/7/2 | 4/4/1 | 5/3/1 |
| $50$ | 0/8/1 | 3/4/2 | 4/3/2 |
| $80$ | 0/8/1 | 4/2/3 | 4/2/3 |
| $120$ | 0/5/4 | 4/0/5 | 4/1/4 |


LN has no win against GWO at 5000 × 10 at any dimension, and loses on 2 functions at $D = 30$, 1 at $D = 50$, 1 at $D = 80$ and 4 at $D = 120$. The median $\hat{A}_{12}$ of LN against GWO is below 0.5 at every dimension, between 0.13 at $D = 120$ and 0.37 at $D = 10$. ILS against GWO has more wins than losses at $D = 10$ to 80 and fewer at $D = 120$ (4/0/5).

At exploratory profiles LN does win on this group, but less than on the origin group (Table 15). There are wins in the profiles with up to 100 × 500: at 10 × 5000 on 1 to 4 functions, at 25 × 2000 on up to 4, at 50 × 1000 on up to 4 and at 100 × 500 on up to 2. They are mostly at $D \ge 30$. From 200 × 250 onward there is at most 1 win per dimension. LN also loses on this group at many profile and dimension pairs, for example 0/4/5 at $D = 20$ and 100 × 500, and 0/5/4 at $D = 120$ and 2000 × 25. The median $\hat{A}_{12}$ at 10 × 5000 is 0.2 at $D = 20$ and 0.75 at $D = 120$. ILS against GWO on off-origin functions wins more than it loses at $D = 10$, 20 and 30 in nearly every profile, at $D = 50$ in most, and has mixed results at $D = 80$ and 120 (ledger ids `wtl:ILS-GWO:off-origin:<D>:<profile>`, for example 6/2/1 and 4/0/5). Against LN the picture is similar (7/1/1 at $D = 20$ and 5000 × 10).

Summed over dimensions, LN against GWO on the off-origin group is 16/28/10 at 10 × 5000 and 13/31/10 at 25 × 2000, a net gain (wins minus losses) of 6 and 3 against 54 and 51 on the origin group (59/48/5 and 57/49/6), and the net is negative from 50 × 1000 on. The off-origin group is therefore a weak exception to the origin pattern, with few wins. On the shifted suite and CEC2014 the net is negative in every profile, and it is negative on the solvable engineering problems too (ledger ids `wtl-sum:LN-GWO:<group>:<profile>`).

**Table 15.** Off-origin group, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 1/7/1 | 0/8/1 | 0/7/2 | 0/7/2 | 0/7/2 | 0/6/3 | 0/6/3 | 0/6/3 | 0/7/2 | 0/9/0 |
| $20$ | 2/3/4 | 1/5/3 | 0/5/4 | 0/4/5 | 0/4/5 | 0/5/4 | 0/5/4 | 0/4/5 | 0/8/1 | 0/9/0 |
| $30$ | 3/4/2 | 2/6/1 | 1/5/3 | 0/5/4 | 0/6/3 | 0/4/5 | 0/8/1 | 0/7/2 | 0/8/1 | 0/7/2 |
| $50$ | 2/6/1 | 4/1/4 | 3/5/1 | 2/6/1 | 0/7/2 | 0/5/4 | 0/8/1 | 0/9/0 | 0/9/0 | 0/8/1 |
| $80$ | 4/4/1 | 3/5/1 | 3/4/2 | 2/6/1 | 0/6/3 | 1/5/3 | 0/7/2 | 1/6/2 | 0/8/1 | 0/8/1 |
| $120$ | 4/4/1 | 3/6/0 | 4/2/3 | 2/4/3 | 1/6/2 | 0/7/2 | 0/7/2 | 0/6/3 | 0/5/4 | 0/5/4 |


#### 5.2.3 Unverified and noisy groups

The unverified group (38 cells without the degenerate ones) is the set of functions whose stated $f^*$ the library's own optimum does not confirm. The noisy group (12 cells) has Quartic and XinSheYang01. Neither is used as evidence about search quality; both are reported so that nothing is left out. Table 16 gives the confirmatory profile.

**Table 16.** Unverified and noisy groups at 5000 × 10: W/T/L per dimension. Unverified has 8, 8, 6, 6, 5 and 5 cells at $D = 10$ to 120 and noisy has 2 at each dimension. The degenerate Mishra07 cells are excluded.

| $D$ | unverified: LN vs GWO | unverified: ILS vs GWO | unverified: ILS vs LN | noisy: LN vs GWO | noisy: ILS vs GWO | noisy: ILS vs LN |
|---|---|---|---|---|---|---|
| $10$ | 0/7/1 | 2/4/2 | 2/4/2 | 0/2/0 | 0/0/2 | 0/0/2 |
| $20$ | 0/7/1 | 1/5/2 | 2/5/1 | 0/2/0 | 0/0/2 | 0/0/2 |
| $30$ | 0/6/0 | 2/4/0 | 2/4/0 | 0/2/0 | 0/0/2 | 0/0/2 |
| $50$ | 0/4/2 | 2/3/1 | 4/2/0 | 0/2/0 | 0/0/2 | 0/0/2 |
| $80$ | 0/4/1 | 2/3/0 | 4/1/0 | 0/2/0 | 0/0/2 | 0/0/2 |
| $120$ | 0/3/2 | 3/2/0 | 3/2/0 | 0/2/0 | 0/0/2 | 0/0/2 |


On the unverified group LN has no win in any dimension and profile (ledger ids `wtl:LN-GWO:unverified:<D>:<profile>`; no win in any profile, for example 0/36/2 at 10 × 5000 and 0/31/7 at 5000 × 10). ILS has more wins than losses against both on this group in most cells, for example 3/2/0 and 3/2/0 at $D = 120$ and 5000 × 10. On the noisy group LN against GWO has wins in the profiles with few epochs, up to 50 × 1000 (for example 2/0/0 at $D = 50$ and 10 × 5000), and ties or an occasional loss elsewhere. ILS loses on noisy functions against both: at 5000 × 10 the cell is 0/0/2 at $D = 10$ and the same at every dimension, for ILS vs GWO and for ILS vs LN. Section 6.2 says why this group is not evidence.

### 5.3 CEC2014

CEC2014 has 30 functions at five dimensions, 150 cells. The functions are shifted, and most are also rotated. Table 17 gives the confirmatory profile.

**Table 17.** CEC2014 at 5000 × 10: W/T/L per dimension (30 functions). In ILS vs LN, W means that ILS wins.

| $D$ | LN vs GWO | ILS vs GWO | ILS vs LN |
|---|---|---|---|
| $10$ | 0/26/4 | 3/24/3 | 5/22/3 |
| $20$ | 0/29/1 | 9/15/6 | 11/15/4 |
| $30$ | 1/26/3 | 9/14/7 | 13/13/4 |
| $50$ | 1/25/4 | 11/13/6 | 12/14/4 |
| $100$ | 0/23/7 | 14/8/8 | 15/10/5 |


At 5000 × 10 LN has two wins against GWO in the whole suite: one at $D = 30$ and one at $D = 50$. It loses on 1 to 7 functions per dimension, the most at $D = 100$ (0/23/7). ILS against GWO has more wins than losses at every dimension except $D = 10$, where it is 3/24/3, and is 14/8/8 at $D = 100$. ILS against LN is 5/22/3 at $D = 10$ and 15/10/5 at $D = 100$. The median $\hat{A}_{12}$ of ILS against GWO rises from 0.37 at $D = 10$ to 0.77 at $D = 100$.

Across the exploratory profiles (Table 18) LN's wins are few. The most is 3 functions, at $D = 30$ and 25 × 2000 and at $D = 100$ at 10 × 5000 and 25 × 2000. At $D = 100$ it loses on 7 to 12 functions from 100 × 500 onward (for example 1/17/12 at 200 × 250). ILS against GWO wins on more functions than it loses in nearly every cell. The exceptions are the profiles with few epochs at high dimension: at $D = 100$ it is 1/20/9 at 10 × 5000, and ILS against LN is 1/17/12 there. At $D = 50$ and 10 × 5000 both ILS pairs are mostly ties (2/27/1).

**Table 18.** CEC2014, LN vs GWO: W/T/L per dimension at the ten profiles.

| $D$ | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $10$ | 0/27/3 | 0/25/5 | 1/24/5 | 0/27/3 | 0/27/3 | 0/28/2 | 0/29/1 | 0/28/2 | 0/29/1 | 0/26/4 |
| $20$ | 0/26/4 | 1/25/4 | 0/26/4 | 1/22/7 | 1/24/5 | 0/25/5 | 0/26/4 | 0/27/3 | 0/28/2 | 0/29/1 |
| $30$ | 1/27/2 | 3/23/4 | 1/26/3 | 1/24/5 | 0/26/4 | 0/28/2 | 0/28/2 | 0/28/2 | 0/28/2 | 1/26/3 |
| $50$ | 1/27/2 | 2/24/4 | 1/21/8 | 1/22/7 | 1/25/4 | 0/28/2 | 0/26/4 | 0/27/3 | 0/26/4 | 1/25/4 |
| $100$ | 3/26/1 | 3/23/4 | 2/22/6 | 1/18/11 | 1/17/12 | 1/17/12 | 1/19/10 | 1/20/9 | 0/22/8 | 0/23/7 |


### 5.4 Engineering problems

The engineering suite has 20 problems, each with a fixed dimension, and so one block per profile and no per-dimension table. As described in Section 4.1.4 the 20 split after the sweep into 15 solvable problems and 5 that were never feasible for any algorithm at any profile: BPSP_38D, HENDC1P_9D, HENDC2P_11D, PINBNSP_48D, SCPP_5D. A solvable problem has at least one feasible run somewhere, and can still be infeasible for all three algorithms at a given profile. Pairs with an infeasible run are compared by the exact sign test on per-seed lexicographic comparisons (feasible before infeasible, then objective, then violation). The five never-feasible problems are compared only by violation. Section 5.8 gives the sensitivity of these outcomes to the tolerance for equality constraints.

*The 15 solvable problems.* Table 19 lists every problem at 5000 × 10 with the feasibility rate of each algorithm and the outcome of the three pairs. Table 20 gives the W/T/L over the 15 and over the 5 for all profiles.

**Table 19.** Engineering problems at 5000 × 10: feasibility rate (%) of LN, ILS and GWO, and the outcome of each pair (W, T or L, first-named algorithm's side). The first 15 rows are solvable problems; the last 5 are never feasible (rates are 0 by definition, and the outcomes there compare violation only).

| Problem, $D$ | Feas. LN | Feas. ILS | Feas. GWO | LN vs GWO | ILS vs GWO | ILS vs LN |
|---|---|---|---|---|---|---|
| CCSDP 3D | 100.0 | 100.0 | 100.0 | L | L | T |
| HPP 9D | 6.7 | 0.0 | 0.0 | T | L | T |
| MDCBDP 5D | 100.0 | 100.0 | 100.0 | L | T | T |
| MPBP 10D | 100.0 | 100.0 | 100.0 | T | L | L |
| ODIRSP 14D | 93.3 | 80.0 | 80.0 | T | T | T |
| OOAUP 7D | 20.0 | 53.3 | 46.7 | T | T | T |
| PGTDOP 9D | 100.0 | 100.0 | 100.0 | T | L | L |
| PS01P 2D | 100.0 | 100.0 | 100.0 | L | T | T |
| PS02P 7D | 100.0 | 100.0 | 100.0 | T | T | T |
| PSADP 3D | 0.0 | 0.0 | 0.0 | T | L | L |
| PVDP 4D | 100.0 | 100.0 | 100.0 | T | L | L |
| RNDP 6D | 6.7 | 0.0 | 0.0 | T | T | T |
| TBTDP 2D | 100.0 | 100.0 | 100.0 | L | L | L |
| WBDP 4D | 100.0 | 100.0 | 100.0 | L | L | L |
| WMSRP 7D | 100.0 | 100.0 | 100.0 | L | T | W |
| BPSP 38D | 0.0 | 0.0 | 0.0 | T | W | W |
| HENDC1P 9D | 0.0 | 0.0 | 0.0 | T | T | T |
| HENDC2P 11D | 0.0 | 0.0 | 0.0 | L | T | T |
| PINBNSP 48D | 0.0 | 0.0 | 0.0 | T | T | T |
| SCPP 5D | 0.0 | 0.0 | 0.0 | T | L | T |


**Table 20.** Engineering at the ten profiles: W/T/L over the 15 solvable problems and over the 5 never-feasible problems, for the three pairs. Never-feasible pairs are compared by violation.

| Profile | 15 solvable: LN vs GWO | 15 solvable: ILS vs GWO | 15 solvable: ILS vs LN | 5 never feasible: LN vs GWO | 5 never feasible: ILS vs GWO | 5 never feasible: ILS vs LN |
|---|---|---|---|---|---|---|
| 10 × 5000 | 0/9/6 | 5/8/2 | 5/10/0 | 0/3/2 | 3/1/1 | 3/2/0 |
| 25 × 2000 | 0/9/6 | 5/9/1 | 5/10/0 | 0/3/2 | 2/3/0 | 3/2/0 |
| 50 × 1000 | 0/10/5 | 5/8/2 | 6/6/3 | 0/3/2 | 2/3/0 | 3/2/0 |
| 100 × 500 | 0/10/5 | 4/7/4 | 5/7/3 | 0/3/2 | 2/2/1 | 3/2/0 |
| 200 × 250 | 0/7/8 | 4/9/2 | 4/8/3 | 0/2/3 | 3/1/1 | 3/2/0 |
| 250 × 200 | 0/9/6 | 4/7/4 | 5/7/3 | 0/3/2 | 2/2/1 | 4/1/0 |
| 500 × 100 | 0/10/5 | 4/7/4 | 4/7/4 | 0/3/2 | 2/2/1 | 4/1/0 |
| 1000 × 50 | 0/8/7 | 2/8/5 | 3/9/3 | 0/3/2 | 2/2/1 | 4/1/0 |
| 2000 × 25 | 0/9/6 | 1/9/5 | 2/11/2 | 0/4/1 | 2/2/1 | 3/2/0 |
| 5000 × 10 | 0/9/6 | 0/7/8 | 1/8/6 | 0/4/1 | 1/3/1 | 1/4/0 |


LN has no win against GWO in any profile, on the solvable problems or on the never-feasible ones (Table 20). On the solvable problems it loses on 5 to 8 problems per profile, and 0/9/6 at 5000 × 10. At the confirmatory profile the six losses are CCSDP, MDCBDP, PS01P, TBTDP, WBDP and WMSRP (the three outcomes in Table 19), and all six have a feasibility rate of 100 for both algorithms, so at this profile the losses are differences in the objective. At other profiles a loss can also come from feasibility: ODIRSP at 50 × 1000 is a loss with a feasibility rate of 80.0% for LN against 86.7% for GWO. They are small in size: for example the median penalized value of WBDP is 1.679 for LN and 1.672 for GWO, and for CCSDP 0.01276 and 0.01272. The median $\hat{A}_{12}$ of LN against GWO on the solvable problems is 0.24 at 5000 × 10 and 0.23 at 10 × 5000. On the never-feasible problems LN loses on 1 to 3 problems per profile. LN has no win on them in any profile.

ILS against GWO on the solvable problems wins more than it loses at 10 × 5000 (5/8/2), 25 × 2000, 50 × 1000 and 200 × 250, is even at 100 × 500, 250 × 200 and 500 × 100, and loses more from 1000 × 50 onward, ending with 0/7/8 at 5000 × 10. ILS against LN is 5/10/0 at 10 × 5000 and 1/8/6 at 5000 × 10, so ILS loses to LN on the solvable engineering problems in the confirmatory profile. On the never-feasible problems ILS has more wins than losses on violation against GWO in nine of the ten profiles (1/3/1 at 5000 × 10, which is even) and against LN in every profile (1/4/0 at 5000 × 10).

*Feasibility rates.* Table 21 gives the mean feasibility rate over the 15 solvable problems, by algorithm and profile. The rates differ by a few points. At 5000 × 10 LN and GWO have the same rate (75.1% and 75.1%), and ILS has 75.6%. LN's rate is below GWO's in seven profiles and above it in two (200 × 250 and 500 × 100). The rates are descriptive and untested. At 5000 × 10 the LN-GWO differences in Table 20 therefore come from the objective values on problems that both algorithms solve, and the mean feasibility rate does not carry them. At problem level the rates do differ at 5000 × 10: ODIRSP is 93.3% for LN and 80.0% for GWO, OOAUP is 20.0% against 46.7%, and ILS reaches 53.3% there. HPP and RNDP are feasible only for LN (6.7% for LN against 0.0% for GWO and 0.0% for ILS on HPP), and PSADP is infeasible for all three.

**Table 21.** Mean feasibility rate (%) over the 15 solvable problems, by algorithm and profile.

| Profile | LN | ILS | GWO |
|---|---|---|---|
| 10 × 5000 | 74.2 | 76.9 | 76.4 |
| 25 × 2000 | 75.6 | 79.6 | 77.8 |
| 50 × 1000 | 76.9 | 80.0 | 78.7 |
| 100 × 500 | 74.7 | 78.7 | 78.2 |
| 200 × 250 | 78.7 | 81.3 | 77.3 |
| 250 × 200 | 77.3 | 79.6 | 78.2 |
| 500 × 100 | 80.9 | 80.9 | 78.2 |
| 1000 × 50 | 77.3 | 77.8 | 78.7 |
| 2000 × 25 | 77.3 | 78.2 | 79.6 |
| 5000 × 10 | 75.1 | 75.6 | 75.1 |


### 5.5 Overview of LN against GWO

Figure 3 puts the LN-GWO results of Sections 5.1 to 5.4 side by side, one dimension and one profile per cell.

![Wins minus losses of GWO_LN against GWO (Holm) per dimension and profile, in five panels: origin group, off-origin group, shifted suite, CEC2014 and the 15 solvable engineering problems. The number in a cell is wins minus losses, and the color is that number divided by the number of problems in the cell, from red (all losses) to blue (all wins).](figures/fig_outcomes.pdf){width=100%}

**Figure 3.** Outcomes of LN against GWO. The horizontal ticks give the profile as $E \times N$ (epochs $\times$ population); the confirmatory column 5000 × 10 is outlined. A hatched "=" marks a cell in which every problem is tied, and a printed 0 marks a cell in which wins and losses balance. The unverified, noisy and degenerate groups and the five never-feasible engineering problems are not shown. Blue marks the origin group in the profiles with few epochs, at every dimension (+2 to +4 at $D = 10$, more at $D \ge 20$). Blue also appears in the off-origin group at $D \ge 80$ with few epochs, in the shifted suite at $D = 120$ and 25 × 2000 (+4), and in CEC2014 at $D = 100$ and 10 × 5000 (+2). Red covers most of the remaining cells and all of the engineering panel.

Over all ten profiles LN against GWO has 214/792/114 on origin functions, 49/357/134 off-origin, 8/521/131 on shifted functions, 31/1250/219 on CEC2014 and 0/90/60 on the solvable engineering problems (Tables S3 to S5 give every profile). ILS against GWO and against LN has more wins than losses on the shifted, off-origin and CEC2014 groups in most profiles, including 5000 × 10: shifted 38/8/20 and 41/10/15, off-origin 24/17/13 and 27/15/12, and CEC2014 46/74/30 and 56/74/20. It has fewer on origin functions and on noisy functions in nearly all profiles (Tables S4 and S5).

### 5.6 Friedman ranks per dimension

For each set, dimension and profile the three algorithms are ranked on the mean over runs and the ranks are tested with Friedman and Iman–Davenport (Section 4.5). A lower rank is better. The sets are origin, off-origin, shifted, CEC2014, engineering (20 problems) and engineering-solvable (15). For engineering the ranks use feasibility rate first and then the mean penalized value, so the never-feasible problems in the 20-problem set are ranked by mean penalized value, while the pairwise tests compare them by violation. Tied ranks are averaged. The p-values are not corrected across tests, and a significant result says that the three algorithms are not equal without saying which pair differs. Appendix B gives all profiles, Table S1 the confirmatory profile and Table S2 10 × 5000.

At 5000 × 10 the rank tests are significant at the 0.05 level for the origin group at $D \ge 30$, for CEC2014 at $D \ge 20$ and for the engineering sets. They are not significant for the shifted suite at any dimension or for the off-origin group (the smallest p is 2.56 / 1.44 / 2.00; F_ID = 3.57; p = 0.0522 at $D = 20$). The origin result is about ILS: at $D = 50$ the ranks are 1.71 / 2.74 / 1.55; F_ID = 12.69; p = 6.76e-05, so ILS is last and LN and GWO are close, as at $D = 30$, 80 and 120. For CEC2014, LN has the highest (worst) rank at $D = 20$ to 100 and ILS the best (for example 2.47 / 1.70 / 1.83; F_ID = 5.85; p = 0.00486 at $D = 50$). For the 15 solvable engineering problems GWO is first and ILS last (2.07 / 2.60 / 1.33; F_ID = 9.51; p = 0.000706).

At 10 × 5000 the origin group is significant at $D \ge 30$, with LN first (1.17 / 2.61 / 2.22; F_ID = 21.52; p = 9.15e-07 at $D = 80$). The shifted suite is significant at $D = 10$, 20, 50, 80 and 120, with LN last at $D = 10$ (2.91 / 1.09 / 2.00; F_ID = 47.62; p = 2.48e-08) and 20 and ILS last at $D = 50$ to 120 (for example 1.64 / 2.64 / 1.73; F_ID = 4.40; p = 0.026). CEC2014 is significant at $D = 10$, 20 and 100, with ILS first at $D = 10$ (2.60 / 1.40 / 2.00; F_ID = 16.31; p = 2.39e-06) and last at $D = 100$ (1.60 / 2.67 / 1.73; F_ID = 14.79; p = 6.44e-06).

### 5.7 Convergence

Figure 4 shows the mean best error over the 15 runs at $D = 30$ and 5000 × 10, for four cells: Ackley01 without and with a shift, shifted Rastrigin, and CEC2014 F10 (shifted Schwefel). They are means because the sweep stores only per-epoch means (Section 4.4). The curves are therefore not medians, and a mean can differ from what the median-based tests see.

![Mean best error over 15 runs against evaluations at $D = 30$ and profile 5000 × 10 for GWO_LN, ILSMGWO and GWO, on Ackley01 (unshifted), shifted Ackley01, shifted Rastrigin and CEC2014 F10 (shifted Schwefel, $f^* = 1000$). The vertical axes are logarithmic.](figures/fig_convergence.pdf){width=100%}

**Figure 4.** Convergence curves. These are means. The Holm outcomes of the four cells are, for LN vs GWO, ILS vs GWO and ILS vs LN: Ackley01 unshifted T, L, L; shifted Ackley01 T, L, L; shifted Rastrigin L, L, T; CEC2014 F10 T, T, T. A W means the first-named algorithm wins.

On unshifted Ackley01 LN and GWO fall below the success threshold in the first few thousand evaluations (the mean curves reach about 1e-15, 1.776e-15 for LN, before the floor of Section 4.4 is applied) and their curves coincide: both have a success rate of 100.0% and 100.0%, and the pair is a tie. ILS stalls at a high error (success rate 0.0%) and loses to both. In the three other cells no algorithm reaches the threshold in any run (success rate 0.0% for GWO on shifted Ackley01). LN's mean curve ends below GWO's on shifted Ackley01 and above it on shifted Rastrigin and F10, while the tests give T for shifted Ackley01 and F10 and L for Rastrigin. On F10 the mean curve of GWO ends visibly below the other two, yet the Holm outcome is a tie in all three pairs; the median final errors are 2922.0 for LN, 3209.0 for ILS and 2235.0 for GWO. The Holm family of this block holds 30 functions, so the threshold for a single function is strict, and 15 runs have limited power. On shifted Rastrigin and on F10 ILS drops fastest in the first evaluations and then flattens, an observation of the curves that this paper does not explain.

### 5.8 Tie classes and tolerance sensitivity

*Tie classes.* A tie in LN vs GWO is classed as a ceiling tie when both algorithms reach $f^*$ in all 15 runs (100% success), as floor-like when both have 0% success and the $\hat{A}_{12}$ of the pair lies within 0.1 of 0.5, and as unresolved otherwise. Floor-like is a proxy: it says that both algorithms end far from $f^*$ at a similar level, and it will be replaced by a comparison with the best value of the initial population in the replication (Section 4.7). Table 22 gives the classes at the two extreme profiles.

**Table 22.** Tie classes of LN vs GWO (ceiling / floor-like / unresolved of the ties) at 10 × 5000 and at 5000 × 10, by group.

| Group | 10 × 5000 | 5000 × 10 |
|---|---|---|
| Origin | 7 ceiling / 14 floor-like / 27 unresolved of 48 ties | 68 ceiling / 5 floor-like / 29 unresolved of 102 ties |
| Off-origin | 1 ceiling / 11 floor-like / 16 unresolved of 28 ties | 2 ceiling / 13 floor-like / 31 unresolved of 46 ties |
| Shifted | 1 ceiling / 34 floor-like / 23 unresolved of 58 ties | 0 ceiling / 30 floor-like / 30 unresolved of 60 ties |
| CEC2014 | 0 ceiling / 68 floor-like / 65 unresolved of 133 ties | 0 ceiling / 50 floor-like / 79 unresolved of 129 ties |


At 5000 × 10 the origin group holds 68 of 102 ties ceiling ties, and the shifted suite and CEC2014 hold none (0 ceiling / 30 floor-like / 30 unresolved of 60 ties). In the shifted suite at 10 × 5000, 1 ceiling / 34 floor-like / 23 unresolved of 58 ties. Over the four groups, all profiles and all dimensions the ceiling ties are 460 of 2920 ties. The count including the unverified, noisy and degenerate groups is 495 of 3362 ties.

*Tolerance for equality constraints.* The analysis calls a run feasible at a violation of at most 1e-6, while the search tolerance for equalities is 1e-4 (Section 4.6). Recomputing feasibility at 1e-4 changes 16 of 600 engineering pair outcomes. LN against GWO over all profiles is then 0/121/79, identical to the main analysis, ILS against GWO is 61/100/39 and ILS against LN 78/102/20. The never-feasible set at this tolerance is BPSP_38D, HENDC2P_11D, PINBNSP_48D, because SCPP and HENDC1P become solvable. The split of Section 4.1.4 therefore depends on the tolerance. We report this as a threat to validity (Section 6.6), together with the change from the Wilcoxon test to the sign test for pairs with an infeasible run (Section 4.5).

### 5.9 Hypothesis outcomes

Table 23 states what each hypothesis of Table 1 receives from the evidence above.

**Table 23.** Outcomes of the hypotheses of Table 1 and of the design expectation.

| Hypothesis | Outcome | Basis |
|---|---|---|
| Design expectation: GWO_LN lowers the final error of GWO | Not supported at the confirmatory profile: no significant win in any suite at any $D$ except two CEC2014 cells, and no win after the global Holm correction (0/373/24 of 397) | Tables 10 to 18, Section 5 intro |
| H1: LN changes the final error relative to GWO | Supported: at 5000 × 10 almost all significant differences go against GWO_LN; across exploratory profiles they go both ways; the timing and late-exploitation part is untested | Tables 10 to 18, S3 |
| H2: LN's gains persist when the optimum is shifted | Not supported (exploratory): origin group 59/48/5 against shifted suite 1/58/7 at 10 × 5000, and the post hoc matched analysis agrees, with one exception at $D = 120$ and 25 × 2000. At 5000 × 10 there is no gain on either side. The confirmatory basis is pending `\textcolor{red}{[pending: data]}`{=latex} | Tables 8, 9 and 11, Figure 3 |
| H3: direction and size depend on profile and $D$ | Consistent with the data (descriptive; no profile × algorithm test; exploratory) | Tables 11, 13, 15 and 18, Figure 3 |
| H4: on engineering problems LN differs from GWO | Supported, against LN: no win in any profile and several losses. At 5000 × 10 the differences are in the objective and mean feasibility is equal | Tables 19 to 21, Section 5.8 |
| H5: ILS is competitive with or better than LN | Partially supported. ILS is better than both on shifted, off-origin and CEC2014 functions in most profiles, including 5000 × 10. It is worse on origin-centered functions at 5000 × 10 (ILS vs LN 9/39/64, ILS vs GWO 7/41/64), on noisy functions, on the solvable engineering problems at 5000 × 10, and on shifted and CEC2014 functions at high $D$ with few epochs | Tables 10, 12, 14, 17, 20, S4 and S5 |




## 6. Discussion

This section separates what the data show from what might explain them, lists what the design cannot separate, states what cannot be concluded, and asks what the results mean for evaluating a GWO variant. The results are in Section 5. Statements are untested unless marked otherwise.

### 6.1 A possible mechanism, not tested

The pattern in Section 5.1 raises one question: does the combination of the schedule of GWO_LN with $\mathbf{C} = a\,\mathbf{r}_2$ bias the search toward the origin, which here is also the center of the box and the mean of the initial population? Section 3 gives the algebra behind the question. As $a \to 0$ the distance in the update tends to $|\mathbf{X}|$ (equation (11)), so late steps scale with the position measured from the origin instead of the distance from the leader. For a population near an optimum at the origin the steps shrink with the distance to the optimum. For a population near a shifted optimum they do not. GWO has the same dependence at about half the expected magnitude.

The gains of LN are in the profiles with the fewest epochs, 10 × 5000 and 25 × 2000, which have $T = 9$ and $T = 24$ updates. In these profiles the largest value of $a$ in GWO_LN is 1.564 and 1.840 (Table 2), so the "long phase with $a$ near 2" is not reached in the first of them. The schedule changes how many updates are spent at large steps compared with GWO, a timing difference that does not depend on where the optimum is.

The evidence bears on both routes, and neither is settled. Against a purely location-free timing effect stands the post hoc matched comparison: the same functions, run with the same schedule, show wins when the optimum is at the origin and largely none when it is shifted (Table 9). Against a pure origin-bias account stand two observations: LN also wins on off-origin functions in the profiles with few epochs (16/28/10 at 10 × 5000, net +6), whose optima are away from the origin although not shifted, and it wins on the shifted suite at $D = 120$ and 25 × 2000 (5/5/1). An account in which timing effects depend on where the optimum is would fit all four observations, and so would several others.

No experiment here isolates the mechanism. The schedule and the coupling of $\mathbf{C}$ were changed together and no ablation was run, so the data cannot say whether the schedule, the coupling or their product produces the pattern. Three experiments would separate the routes: a factorial ablation of the schedule and the coupling, a shifted suite in which the bounds are moved with the optimum so that the origin, the center of the box and the mean of the initial population no longer coincide, and rotated functions. The second is the moved-bounds control of the replication (Section 4.7, `\textcolor{red}{[pending: data]}`{=latex}). The ablation and the rotated functions were not run (Section 4.8).

### 6.2 Confounds

*Origin, center and initial population coincide.* The bounds were not moved when the functions were shifted, so shifting separates dependence on the origin from translation only in part (Section 4.6). An algorithm that contracts toward the center of the box or toward the mean of its initial population is helped on an origin-centered function and not on a shifted one. The two cannot be told apart here (Kůdela, 2022; Kononova et al., 2015).

*Two changes at once.* GWO_LN changes the timing of $a$ and the scaling of $\mathbf{C}$ jointly, so no effect in Section 5 is attributed to one of them (Section 3.4).

*The confirmatory profile.* The profile 5000 × 10 was designated before this sweep and chosen on an earlier pilot (Section 4.6). The pilot's preference for it did not replicate: at this profile GWO_LN has no significant win in any suite except two CEC2014 cells (Section 5). Nine of the ten profiles are exploratory, the Holm correction is not applied across profiles, and the contrast between shifted and unshifted functions, which is the evidence for H2, and the profile dependence behind H3 rest on exploratory profiles only. The matched analysis is also post hoc and its Holm families differ in size between the two versions (Section 5.1).

*One comparator with its own memory.* ILSMGWO differs from GWO in the schedule, the scaling of the step, the scaling of $\mathbf{C}$ and an adaptive memory, so its results say that this combination does better on some groups, without saying which part is responsible (Section 4.6). Its update is translation-equivariant, yet it loses on origin-centered functions at $D \ge 50$ in every profile (Table 12 and the ledger ids `wtl:ILS-GWO:origin:<D>:<profile>`). That is consistent with equation (11) of Section 3.4 if GWO and GWO_LN gain on origin-centered functions from an origin dependence that ILSMGWO lacks. This was not tested.

*The post hoc matched set is small.* It has eight functions, one fixed shift per function and dimension, and its unshifted side holds DixonPrice from the off-origin group. Sphere, Rastrigin and Rosenbrock exist only shifted. The comparison was not tested for interaction (Section 4.5).

*Noisy and degenerate cells.* A greedy run keeps the lowest noisy value it has seen, so the stored error on noisy functions is not $f - f^*$, and LN's wins and ILS's losses on this group (Table 16) are not evidence about search quality. Mishra07 at $D \ge 30$ was set aside as degenerate after the tests were computed, on a criterion that does not depend on the outcomes (Section 4.1.1). At 5000 × 10 its effect on LN against GWO is 0/2/1, so it does not change the main reading.

### 6.3 Ties and the floor

A tie in Section 5 is a test result. In many origin-group cells both algorithms reach $f^*$ in all runs and the pair is tied because there is nothing to separate, as for Ackley01 at $D = 30$ and 5000 × 10, where LN and GWO have success rates of 100.0% and 100.0%. Section 5.8 classes the ties: at 5000 × 10 68 ceiling / 5 floor-like / 29 unresolved of 102 ties in the origin group, and none are ceiling ties in the shifted suite or CEC2014 (0 ceiling / 30 floor-like / 30 unresolved of 60 ties and 0 ceiling / 50 floor-like / 79 unresolved of 129 ties). Most ties outside the origin group are floor-like or unresolved. A floor-like tie says that both algorithms end far from $f^*$ at a similar level, so a difference could exist in how far each has come from the initial population. The class is a proxy, because it does not compare the final value with the best value of the initial population or with random search, and the replication adds that reference `\textcolor{red}{[pending: data]}`{=latex}. Over the four groups and all profiles the ceiling ties are 460 of 2920 ties. Including the unverified, noisy and degenerate groups and the engineering problems the count is 495 of 3362 ties. This matters when "0 wins" reads as "no gain": on origin-centered functions there was often no room for a gain at this budget, and elsewhere a gain could exist but could not be resolved.

### 6.4 Power

With 15 runs the exact two-sided Wilcoxon test has a smallest possible $p$ of about $6.1\times10^{-5}$ ($2^{-14}$), reached only when all 15 differences have the same sign. A difference must be consistent in sign over most runs to survive the Holm correction in a block of 11 to 38 problems. The exact two-sided sign test used for engineering pairs with an infeasible run needs at least 12 wins out of 15 to reach $p < 0.05$ without any correction. At the first step of the Holm procedure in an engineering block with 20 problems the threshold is 0.0025, and the test then needs 14 of 15 seeds, assuming no tied seeds. Small, real differences in the objective, such as those on the engineering problems of Table 19, can be found only if they are very consistent, and many of the "ties" of Section 5 may reflect low power. The A12 values in the text are medians per group and say little about single cells. $\hat{A}_{12}$ is computed over all 15 × 15 pairs of runs and does not use the pairing by seed. No confidence interval or equivalence bound is reported for it. The replication uses 30 runs and bootstrap intervals (Section 4.7).

### 6.5 Engineering

LN's losses on the solvable engineering problems are small in relative objective (about 0.4% for WBDP, 1.679 against 1.672 in median penalized value at 5000 × 10) but consistent across seeds (median $\hat{A}_{12}$ 0.24). Mean feasibility rates at 5000 × 10 are equal for LN and GWO, but per problem they differ in opposite directions: ODIRSP is at 93.3% for LN against 80.0% for GWO, and OOAUP at 20.0% against 46.7%. The penalty weight is large, the only constraint handling is the static penalty, and the search and analysis tolerances for equality constraints differ (Section 5.8). The best known values are not reported, so no result says how far any run is from the optimum. The five never-feasible problems are compared only by violation, and the split into 15 and 5 was made after the results and depends on the tolerance (Section 4.1.4). H4 holds in the sense that LN differs from GWO, against LN.

### 6.6 Limitations

- No state-of-the-art comparator was run: not L-SHADE, jSO, NL-SHADE-RSP or CMA-ES (Section 4.8). Whether any GWO-family method is competitive with them under the same budget is not tested.
- No ablation was run, so the contribution of the schedule and of the coupling cannot be separated.
- ILSMGWO is the only other GWO-family method, and it changes several things at once, so it cannot isolate which component matters. The lessons of Section 6.8 rest on one variant, GWO_LN, until the additional variants are run `\textcolor{red}{[pending: data]}`{=latex}.
- The opfunu $f^*$ is unverified for some functions: the stated $f^*$ of the unverified group is not confirmed by the library for those functions, and 9 cells of the math grid have no result `\textcolor{red}{[pending: check]}`{=latex}.
- The budget is 50,000 evaluations at every dimension, which is smaller than the CEC2014 allowance, so nothing here compares with published CEC2014 numbers.
- None of the algorithms is rotation-invariant, and only CEC2014 contains rotated functions.
- There is one fixed shift per function and dimension, and the bounds are not moved.
- There are 15 runs per cell, below the 30 of the pilot, and the replication of Section 4.7 uses 30. No interval or equivalence bound accompanies the effect sizes of this sweep.
- Only final values are tested. The sweep stores only per-epoch means, and GWO_LN drops mainly in the last part of the budget (Figure 4), so a final-value comparison is sensitive to where the budget stops. The anytime measures in the metrics files are not analyzed here, and the replication stores per-run trajectories.
- The engineering outcomes depend on the tolerance for equality constraints and on the switch from the Wilcoxon test to the sign test for pairs with an infeasible run (Section 5.8).

### 6.7 What cannot be concluded

These results do not show that GWO_LN is better than GWO in general. Under this design, GWO_LN has no significant win at the confirmatory profile except two CEC2014 cells and no win after the global Holm correction (0/373/24 of 397). Its wins appear in exploratory profiles with few epochs and a large population, mainly on origin-centered functions, and they largely do not carry over to the shifted versions of the same functions (Section 5.1). A reader who works with a budget close to 5000 × 10, with optima away from the origin or with constrained problems has no evidence here for choosing GWO_LN over GWO, and for engineering problems the evidence points against it. The mechanism of Section 6.1 remains a hypothesis.

### 6.8 What the results mean for evaluating GWO variants

The case study shows ways in which a conclusion about a GWO variant can change with the design of the evaluation. They are observations about one variant in one sweep. The two largest rest on the same functions: the budget-split sign change appears essentially on origin-centered functions only, where LN's count at 10 × 5000 is 59/48/5 and at 5000 × 10 0/102/10. Off-origin functions are a weak exception (16/28/10 at 10 × 5000 and 0/46/8 at 5000 × 10). On the shifted suite and CEC2014 LN is net negative in every profile (Section 5.2), so there is no sign change to report. The first two lessons below are therefore not independent evidence, and whether they hold for other variants is pending `\textcolor{red}{[pending: data]}`{=latex}.

*The budget split changes the sign of the conclusion on origin-centered functions.* Judged only at 10 × 5000, GWO_LN looks favorable there, and judged only at 5000 × 10 it does not. A study that reports one split reports one of these. Of the ten splits, the one designated in advance happened to be the less favorable.

*The location of the optimum changes the conclusion.* On the matched functions of the post hoc analysis the same variant at the same profile has a different outcome unshifted and shifted (Section 5.1). A suite of origin-centered functions alone would have reported the favorable one. This agrees with the warnings about center bias (Kůdela, 2022; Kononova et al., 2015) and with the degradation of GWO under shifted optima reported by Niu et al. (2019), although the design here cannot say why it happens (Section 6.1).

*Ties differ in meaning.* In the origin group at 5000 × 10 most ties are ceiling ties, and in the shifted suite and CEC2014 there are none (Section 5.8). Counting them together would treat a ceiling and a lack of power alike.

*Pooling over dimensions hides the pattern.* At 10 × 5000 the origin group gives 3/15/1 at $D = 10$ and 13/5/0 at $D = 80$. A sum over dimensions would give one number for two different situations and would count the cells of one function as independent. We report each dimension.

Two points concern the protocol. A profile chosen on earlier data is not a clean confirmatory test. A design that fixes the profile before any data exist would remove the doubt. An evaluation limited to GWO-family comparators cannot say whether any of these variants is competitive with the methods that win CEC competitions (Section 6.6).




## 7. Conclusions

This evaluation study began as a test of a variant designed to lower the final error of GWO, and reports where it does and does not. We compared GWO_LN, GWO (with greedy replacement) and ILSMGWO at 50,000 exact evaluations, 15 paired runs and ten ways of splitting the budget, on unshifted math functions, shifted functions, CEC2014 and engineering problems, one dimension at a time. The findings hold under that design.

1. At the confirmatory profile 5000 × 10, GWO_LN has no significant win against GWO in any suite at any dimension except two CEC2014 cells. One Holm correction over the 397 tests of the five evidence groups gives 0/373/24 of 397, so the confirmatory count is no win and 24 losses.
2. In the exploratory profiles with few epochs and a large population GWO_LN beats GWO, mainly on origin-centered functions at $D \ge 20$ (Section 5.1). The wins fade as epochs increase. Off-origin functions are a weak exception, and on shifted functions and CEC2014 LN is net negative in every profile.
3. The exploratory wins largely do not carry over to shifted functions. In the pre-declared comparison at 10 × 5000 the origin group gives 59/48/5 and the shifted suite 1/58/7, and a post hoc analysis of 8 matched functions gives the same direction in the four profiles with the fewest epochs (Section 5.1). At 5000 × 10 there is no gain on either side. The confirmatory basis for this contrast is pending `\textcolor{red}{[pending: data]}`{=latex}. A possible mechanism, an origin bias of the update joined to the schedule, is an untested hypothesis, because no ablation was run.
4. On the engineering problems GWO_LN has no win in any profile and loses on 5 to 8 of the 15 solvable problems per profile. At 5000 × 10 the differences are in the objective, and mean feasibility is equal to GWO's (75.1% and 75.1%). The outcomes depend on the tolerance for equality constraints (Section 5.8).
5. ILSMGWO is better than GWO and GWO_LN on shifted, off-origin and CEC2014 functions in most profiles, including 5000 × 10 (Section 5.5), and worse on origin-centered and noisy functions, on the solvable engineering problems at 5000 × 10, and on shifted and CEC2014 functions at high dimension with few epochs. It changes several things at once, so the result cannot be attributed to one of them.

The contributions are the case study above and the reporting protocol of Section 1, each element of which changed a conclusion here. The lessons rest on one variant. A pre-registered replication and two further variants (mGWO and I-GWO) are specified in Section 4.7, and their results are pending `\textcolor{red}{[pending: data]}`{=latex} `\textcolor{red}{[pending: data]}`{=latex}.

Hypothesis H1 is supported (at 5000 × 10 almost all significant differences go against GWO_LN, and across exploratory profiles they go both ways; the timing part is untested). H2 is not supported on exploratory evidence, H3 is consistent with the data descriptively, H4 is supported against GWO_LN, and H5 is partially supported (Table 23).

The conclusions are limited by the following. The shift keeps the origin, the center of the box and the initial population together, the two changes of GWO_LN were made together, 15 runs limit the power, many ties may reflect low power or a floor, and the confirmatory profile was chosen on earlier data. No state-of-the-art comparator and no ablation were run (Section 6.6).

Further work, listed in Section 4.8, is a factorial ablation of the schedule and the coupling of $\mathbf{C}$; rotated functions; the CEC2017 and CEC2022 suites; budgets that scale with $D$; and L-SHADE, jSO, NL-SHADE-RSP and CMA-ES as comparators.

### Data and code availability

The per-run results, the shift vectors, the analysis scripts and the claims ledger of this study are kept in the project repository and the benchmark output folder of the sweep. `\textcolor{red}{[pending: author]}`{=latex} Appendix A gives the descriptive tables, Appendix B the Friedman tables and Supplementary Data D1 every pairwise test, all generated from the ledger inputs by script.




## Appendix A. Complete results {-}



```{=latex}
\landscape
```

### Shifted functions

15 runs per algorithm, 50,000 evaluations, the same seeds for the three algorithms; profiles are epochs × population. **Bold** marks median and mean only for an algorithm significantly better than both others (exact paired Wilcoxon signed-rank test, Holm within suite, dimension, profile and pair, α = 0.05); otherwise nothing is bold. Values that print alike can differ beyond the three digits shown. Errors $f - f^*$; below $10^{-8}$ shown as 0. SR: runs reaching $10^{-8}$ (%).

```{=latex}
\AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{2pt}}
```

**Table A1. Shifted functions, profile 10 × 5000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 2.02e+00 | 4.71e-02 | 9.69e-01 | 2.91e+00 | **1.41e-01** | 1.84e+00 | 2.87e+00 | **1.34e-01** | 1.75e+00 | 4.38e-01 | 5.83e-02 | 4.87e-01 | 0 | 0 | 0 |
| Alpine01 | 7.18e-02 | 5.64e-03 | 1.27e-02 | 2.69e-01 | **1.03e-02** | 1.19e-01 | 4.75e-01 | **3.72e-02** | 2.30e-01 | 5.49e-01 | 8.36e-02 | 3.52e-01 | 0 | 0 | 0 |
| ChungReynolds | 5.31e+00 | 9.21e-06 | 5.34e-01 | 4.95e+01 | **1.31e-03** | 4.41e+00 | 8.71e+01 | **1.97e-03** | 7.81e+00 | 8.74e+01 | 1.94e-03 | 9.27e+00 | 0 | 0 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| DixonPrice | 9.31e-01 | 3.86e-01 | 7.11e-01 | 1.44e+00 | **7.01e-01** | 8.50e-01 | 1.34e+00 | **6.80e-01** | 8.66e-01 | 2.77e-01 | 8.80e-02 | 1.14e-01 | 0 | 0 | 0 |
| Griewank | 4.55e-01 | 7.12e-02 | 3.57e-01 | 6.55e-01 | **2.81e-01** | 5.91e-01 | 6.38e-01 | **3.29e-01** | 5.84e-01 | 1.19e-01 | 1.77e-01 | 1.44e-01 | 0 | 0 | 0 |
| Rastrigin | 1.49e+01 | 4.02e+00 | 5.16e+00 | 2.45e+01 | 1.05e+01 | 1.52e+01 | 2.40e+01 | 1.23e+01 | 1.71e+01 | 5.89e+00 | 7.23e+00 | 8.46e+00 | 0 | 0 | 0 |
| Rosenbrock | 1.60e+01 | 8.78e+00 | 7.77e+00 | 1.36e+02 | 4.81e+01 | 9.28e+01 | 1.13e+02 | 7.54e+01 | 9.10e+01 | 6.72e+01 | 7.31e+01 | 7.36e+01 | 0 | 0 | 0 |
| Salomon | 2.03e-01 | 9.99e-02 | 2.00e-01 | 5.03e-01 | **2.00e-01** | 2.13e-01 | 5.03e-01 | **1.59e-01** | 2.64e-01 | 1.31e-01 | 4.90e-02 | 8.89e-02 | 0 | 0 | 0 |
| Sphere | 5.78e+00 | 2.04e-02 | 7.78e-01 | 1.25e+01 | **5.40e-02** | 1.95e+00 | 1.32e+01 | **6.33e-02** | 1.84e+00 | 5.50e+00 | 3.68e-02 | 5.43e-01 | 0 | 0 | 0 |
| Zacharov | 1.89e-02 | 1.72e-03 | 1.14e-02 | 9.98e-02 | **1.01e-02** | 2.36e-02 | 1.18e-01 | **1.74e-02** | 4.29e-02 | 8.50e-02 | 1.54e-02 | 4.43e-02 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 3.79e+00 | 3.06e+00 | 2.82e+00 | 4.80e+00 | 3.54e+00 | 3.78e+00 | 4.83e+00 | 3.66e+00 | 3.90e+00 | 7.02e-01 | 4.41e-01 | 8.52e-01 | 0 | 0 | 0 |
| Alpine01 | 1.49e+00 | 6.82e-01 | 2.60e-01 | 3.59e+00 | 1.56e+00 | 1.76e+00 | 3.98e+00 | 1.77e+00 | 1.97e+00 | 2.73e+00 | 1.03e+00 | 1.31e+00 | 0 | 0 | 0 |
| ChungReynolds | 2.70e+03 | 2.76e+02 | 4.59e+02 | 7.72e+03 | **1.28e+03** | 6.89e+03 | 7.86e+03 | **1.57e+03** | 7.97e+03 | 3.66e+03 | 1.04e+03 | 5.64e+03 | 0 | 0 | 0 |
| Csendes | 0 | 0 | 0 | 3.55e-08 | 5.03e-08 | 4.81e-08 | 9.45e-08 | 1.33e-07 | 3.26e-07 | 1.80e-07 | 2.61e-07 | 7.17e-07 | 7 | 7 | 27 |
| DixonPrice | 1.91e+01 | 4.29e+00 | 4.57e+00 | 1.08e+02 | **1.06e+01** | 1.11e+02 | 1.38e+02 | **1.33e+01** | 1.56e+02 | 9.59e+01 | 8.44e+00 | 1.37e+02 | 0 | 0 | 0 |
| Griewank | 9.70e-01 | 4.33e-01 | 5.46e-01 | 1.02e+00 | 9.01e-01 | 9.85e-01 | 1.02e+00 | 8.46e-01 | 9.50e-01 | 2.24e-02 | 1.84e-01 | 1.29e-01 | 0 | 0 | 0 |
| Rastrigin | 6.46e+01 | 2.87e+01 | 3.98e+01 | 8.19e+01 | **5.18e+01** | 6.93e+01 | 8.72e+01 | **5.33e+01** | 8.02e+01 | 1.57e+01 | 2.07e+01 | 2.77e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.58e+02 | 4.93e+02 | 6.16e+02 | 1.35e+04 | **1.64e+03** | 7.45e+03 | 1.17e+04 | **2.19e+03** | 1.16e+04 | 9.18e+03 | 1.44e+03 | 1.20e+04 | 0 | 0 | 0 |
| Salomon | 1.21e+00 | 8.00e-01 | 6.05e-01 | 1.44e+00 | 1.21e+00 | 1.07e+00 | 1.50e+00 | 1.25e+00 | 1.21e+00 | 2.37e-01 | 2.70e-01 | 3.99e-01 | 0 | 0 | 0 |
| Sphere | 4.42e+01 | 1.89e+01 | 1.91e+01 | 9.45e+01 | 4.34e+01 | 6.23e+01 | 1.24e+02 | 4.03e+01 | 1.04e+02 | 9.67e+01 | 1.72e+01 | 1.06e+02 | 0 | 0 | 0 |
| Zacharov | 1.07e+00 | 1.97e+00 | 8.00e-01 | 2.72e+00 | 4.40e+00 | 2.14e+00 | 3.33e+00 | 4.71e+00 | 2.93e+00 | 2.17e+00 | 2.49e+00 | 2.29e+00 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 4.75e+00 | 5.77e+00 | 5.28e+00 | 6.40e+00 | 6.47e+00 | 6.39e+00 | 6.58e+00 | 6.74e+00 | 6.68e+00 | 9.25e-01 | 7.97e-01 | 8.20e-01 | 0 | 0 | 0 |
| Alpine01 | 5.00e+00 | 3.17e+00 | 5.45e+00 | 1.08e+01 | 7.11e+00 | 1.15e+01 | 1.12e+01 | 7.79e+00 | 1.22e+01 | 4.64e+00 | 2.91e+00 | 6.78e+00 | 0 | 0 | 0 |
| ChungReynolds | 3.25e+04 | 4.89e+04 | 2.42e+04 | 1.86e+05 | 2.36e+05 | 1.82e+05 | 2.28e+05 | 2.48e+05 | 3.30e+05 | 1.82e+05 | 1.44e+05 | 3.93e+05 | 0 | 0 | 0 |
| Csendes | 3.64e-06 | 1.85e-05 | 1.09e-05 | 2.19e-05 | 1.31e-04 | 5.93e-05 | 3.08e-05 | 2.05e-04 | 6.85e-05 | 2.81e-05 | 1.93e-04 | 4.54e-05 | 0 | 0 | 0 |
| DixonPrice | 1.06e+02 | 1.27e+02 | 2.74e+01 | 3.60e+02 | 6.50e+02 | 3.01e+02 | 4.55e+02 | 1.03e+03 | 3.79e+02 | 3.07e+02 | 9.57e+02 | 2.77e+02 | 0 | 0 | 0 |
| Griewank | 1.04e+00 | 1.06e+00 | 9.99e-01 | 1.09e+00 | 1.10e+00 | 1.07e+00 | 1.10e+00 | 1.11e+00 | 1.09e+00 | 4.08e-02 | 3.58e-02 | 6.20e-02 | 0 | 0 | 0 |
| Rastrigin | 1.25e+02 | 5.47e+01 | 9.60e+01 | 1.77e+02 | 1.22e+02 | 1.53e+02 | 1.73e+02 | 1.32e+02 | 1.57e+02 | 2.67e+01 | 4.99e+01 | 3.66e+01 | 0 | 0 | 0 |
| Rosenbrock | 8.08e+03 | 2.32e+04 | 7.33e+03 | 3.20e+04 | 6.20e+04 | 3.62e+04 | 4.95e+04 | 8.55e+04 | 5.69e+04 | 4.30e+04 | 6.33e+04 | 5.22e+04 | 0 | 0 | 0 |
| Salomon | 2.18e+00 | 2.40e+00 | 2.20e+00 | 3.22e+00 | 3.20e+00 | 2.91e+00 | 3.26e+00 | 3.31e+00 | 2.90e+00 | 7.07e-01 | 6.19e-01 | 5.17e-01 | 0 | 0 | 0 |
| Sphere | 1.89e+02 | 2.46e+02 | 2.05e+02 | 5.67e+02 | 5.58e+02 | 3.41e+02 | 6.11e+02 | 5.37e+02 | 4.53e+02 | 3.20e+02 | 1.69e+02 | 2.32e+02 | 0 | 0 | 0 |
| Zacharov | 8.66e+00 | 2.70e+01 | 2.67e+01 | 2.87e+01 | 5.05e+01 | 3.41e+01 | 3.18e+01 | 5.47e+01 | 3.43e+01 | 1.42e+01 | 2.01e+01 | 6.45e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 9.10e+00 | 1.26e+01 | 9.44e+00 | 1.30e+01 | 1.47e+01 | 1.31e+01 | 1.28e+01 | 1.48e+01 | 1.27e+01 | 1.76e+00 | 1.43e+00 | 1.95e+00 | 0 | 0 | 0 |
| Alpine01 | 2.29e+01 | 2.13e+01 | 1.95e+01 | 3.94e+01 | 3.30e+01 | 3.40e+01 | 3.69e+01 | 3.17e+01 | 3.44e+01 | 1.05e+01 | 5.85e+00 | 8.88e+00 | 0 | 0 | 0 |
| ChungReynolds | 2.83e+06 | 9.48e+06 | 5.38e+06 | 9.66e+06 | 1.69e+07 | 1.17e+07 | 1.17e+07 | 2.14e+07 | 1.53e+07 | 8.63e+06 | 1.04e+07 | 9.73e+06 | 0 | 0 | 0 |
| Csendes | 1.12e-03 | 4.64e-03 | 6.13e-04 | 5.44e-03 | 9.47e-03 | 4.19e-03 | 6.69e-03 | 1.11e-02 | 6.71e-03 | 4.37e-03 | 6.01e-03 | 7.01e-03 | 0 | 0 | 0 |
| DixonPrice | 7.96e+03 | 1.70e+04 | 1.02e+04 | 1.70e+04 | 3.54e+04 | 2.31e+04 | 2.19e+04 | 3.59e+04 | 2.84e+04 | 1.21e+04 | 1.20e+04 | 1.88e+04 | 0 | 0 | 0 |
| Griewank | 1.52e+00 | 1.98e+00 | 1.28e+00 | 2.06e+00 | 2.55e+00 | 1.99e+00 | 2.11e+00 | 2.50e+00 | 2.05e+00 | 4.05e-01 | 2.40e-01 | 4.97e-01 | 0 | 0 | 0 |
| Rastrigin | 2.81e+02 | 1.79e+02 | 2.74e+02 | 3.84e+02 | **2.77e+02** | 3.61e+02 | 3.78e+02 | **2.70e+02** | 3.59e+02 | 5.13e+01 | 3.78e+01 | 5.77e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.90e+05 | 1.03e+06 | 3.61e+05 | 8.36e+05 | 2.50e+06 | 1.31e+06 | 1.06e+06 | 2.83e+06 | 1.71e+06 | 6.80e+05 | 1.17e+06 | 1.26e+06 | 0 | 0 | 0 |
| Salomon | 6.40e+00 | 7.80e+00 | 5.32e+00 | 7.70e+00 | 9.23e+00 | 7.57e+00 | 8.01e+00 | 9.34e+00 | 7.61e+00 | 1.43e+00 | 9.13e-01 | 1.16e+00 | 0 | 0 | 0 |
| Sphere | 2.28e+03 | 3.31e+03 | 2.48e+03 | 4.15e+03 | 5.38e+03 | 4.57e+03 | 4.57e+03 | 5.78e+03 | 5.04e+03 | 1.67e+03 | 1.70e+03 | 1.62e+03 | 0 | 0 | 0 |
| Zacharov | 1.04e+02 | 1.95e+02 | 1.21e+02 | 2.03e+02 | 2.94e+02 | 2.23e+02 | 2.03e+02 | 3.07e+02 | 2.20e+02 | 4.81e+01 | 6.98e+01 | 6.24e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 1.58e+01 | 1.70e+01 | 1.52e+01 | 1.78e+01 | 1.91e+01 | 1.76e+01 | 1.77e+01 | 1.91e+01 | 1.76e+01 | 8.35e-01 | 7.62e-01 | 1.05e+00 | 0 | 0 | 0 |
| Alpine01 | 6.73e+01 | 5.23e+01 | 5.67e+01 | 7.98e+01 | 6.60e+01 | 7.08e+01 | 8.11e+01 | 6.62e+01 | 7.41e+01 | 1.12e+01 | 8.22e+00 | 1.38e+01 | 0 | 0 | 0 |
| ChungReynolds | 2.12e+08 | 2.75e+08 | 1.83e+08 | 4.46e+08 | 6.53e+08 | 3.74e+08 | 4.44e+08 | 6.38e+08 | 3.99e+08 | 1.41e+08 | 1.76e+08 | 1.40e+08 | 0 | 0 | 0 |
| Csendes | 8.19e-02 | 1.19e-01 | 7.52e-02 | 1.79e-01 | 2.38e-01 | 1.73e-01 | 1.86e-01 | 2.52e-01 | 1.89e-01 | 6.22e-02 | 1.03e-01 | 9.38e-02 | 0 | 0 | 0 |
| DixonPrice | 1.93e+05 | 3.17e+05 | 2.43e+05 | **2.78e+05** | 5.12e+05 | 4.20e+05 | **3.25e+05** | 5.31e+05 | 4.75e+05 | 1.41e+05 | 1.80e+05 | 1.78e+05 | 0 | 0 | 0 |
| Griewank | 5.04e+00 | 7.01e+00 | 4.81e+00 | 6.59e+00 | 8.06e+00 | 6.47e+00 | 6.96e+00 | 8.49e+00 | 6.67e+00 | 1.71e+00 | 1.03e+00 | 1.28e+00 | 0 | 0 | 0 |
| Rastrigin | 5.80e+02 | 4.89e+02 | 4.94e+02 | 6.93e+02 | 5.94e+02 | 6.45e+02 | 7.07e+02 | 6.08e+02 | 6.37e+02 | 7.33e+01 | 7.06e+01 | 5.50e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.05e+07 | 2.33e+07 | 1.06e+07 | 2.42e+07 | 4.36e+07 | 2.57e+07 | 2.55e+07 | 4.19e+07 | 2.59e+07 | 1.01e+07 | 1.12e+07 | 9.42e+06 | 0 | 0 | 0 |
| Salomon | 1.40e+01 | 1.78e+01 | 1.43e+01 | 1.67e+01 | 1.99e+01 | 1.64e+01 | 1.65e+01 | 2.00e+01 | 1.63e+01 | 1.16e+00 | 1.06e+00 | 1.18e+00 | 0 | 0 | 0 |
| Sphere | 1.89e+04 | 2.55e+04 | 2.04e+04 | 3.16e+04 | 3.21e+04 | 2.61e+04 | 3.03e+04 | 3.26e+04 | 2.71e+04 | 5.09e+03 | 5.40e+03 | 4.33e+03 | 0 | 0 | 0 |
| Zacharov | 5.97e+02 | 6.74e+02 | 5.86e+02 | 6.84e+02 | 8.95e+02 | 7.48e+02 | 6.85e+02 | 8.96e+02 | 7.30e+02 | 6.84e+01 | 1.01e+02 | 7.51e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.78e+01 | 2.01e+01 | 1.79e+01 | 1.94e+01 | 2.04e+01 | 1.93e+01 | 1.93e+01 | 2.04e+01 | 1.92e+01 | 5.59e-01 | 1.88e-01 | 4.68e-01 | 0 | 0 | 0 |
| Alpine01 | 1.16e+02 | 1.12e+02 | 1.03e+02 | 1.48e+02 | 1.31e+02 | 1.34e+02 | 1.47e+02 | 1.32e+02 | 1.41e+02 | 1.63e+01 | 1.66e+01 | 2.11e+01 | 0 | 0 | 0 |
| ChungReynolds | 1.98e+09 | 4.13e+09 | 2.53e+09 | 4.22e+09 | 6.59e+09 | 4.65e+09 | 4.04e+09 | 6.51e+09 | 4.49e+09 | 1.02e+09 | 1.39e+09 | 1.10e+09 | 0 | 0 | 0 |
| Csendes | 4.37e-01 | 6.38e-01 | 4.92e-01 | 8.59e-01 | 1.23e+00 | 9.82e-01 | 9.21e-01 | 1.31e+00 | 1.12e+00 | 2.78e-01 | 4.93e-01 | 4.34e-01 | 0 | 0 | 0 |
| DixonPrice | 2.66e+06 | 3.19e+06 | 3.87e+06 | 4.88e+06 | 6.17e+06 | 4.35e+06 | 4.64e+06 | 5.91e+06 | 4.69e+06 | 9.78e+05 | 1.11e+06 | 8.00e+05 | 0 | 0 | 0 |
| Griewank | 1.40e+01 | 1.89e+01 | 1.48e+01 | 1.80e+01 | 2.21e+01 | 1.79e+01 | 1.81e+01 | 2.19e+01 | 1.80e+01 | 2.35e+00 | 1.86e+00 | 2.03e+00 | 0 | 0 | 0 |
| Rastrigin | 1.13e+03 | 1.00e+03 | 1.08e+03 | 1.24e+03 | 1.12e+03 | 1.17e+03 | 1.25e+03 | 1.13e+03 | 1.17e+03 | 6.11e+01 | 8.96e+01 | 6.23e+01 | 0 | 0 | 0 |
| Rosenbrock | 6.62e+07 | 8.23e+07 | 7.66e+07 | 1.08e+08 | 1.50e+08 | 1.18e+08 | 1.10e+08 | 1.54e+08 | 1.24e+08 | 2.69e+07 | 3.08e+07 | 2.27e+07 | 0 | 0 | 0 |
| Salomon | 2.53e+01 | 2.86e+01 | 2.49e+01 | 2.76e+01 | 3.00e+01 | 2.68e+01 | 2.74e+01 | 3.08e+01 | 2.71e+01 | 1.29e+00 | 1.47e+00 | 1.39e+00 | 0 | 0 | 0 |
| Sphere | 5.39e+04 | 6.57e+04 | 5.17e+04 | 6.21e+04 | 7.89e+04 | 6.74e+04 | 6.52e+04 | 8.03e+04 | 6.60e+04 | 9.00e+03 | 9.34e+03 | 1.03e+04 | 0 | 0 | 0 |
| Zacharov | 1.21e+03 | 1.41e+03 | 1.34e+03 | 1.51e+03 | 1.83e+03 | 1.54e+03 | 1.50e+03 | 1.81e+03 | 1.55e+03 | 1.54e+02 | 1.90e+02 | 1.22e+02 | 0 | 0 | 0 |

**Table A2. Shifted functions, profile 25 × 2000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 1.83e+00 | 4.01e-05 | 4.35e-01 | 2.68e+00 | **8.65e-05** | 9.19e-01 | 2.66e+00 | **1.14e-04** | 9.67e-01 | 4.67e-01 | 8.16e-05 | 4.15e-01 | 0 | 0 | 0 |
| Alpine01 | 3.22e-02 | 1.36e-05 | 1.09e-02 | 7.65e-02 | **5.09e-05** | 4.55e-02 | 1.25e-01 | **1.14e-04** | 6.71e-02 | 1.25e-01 | 1.80e-04 | 6.28e-02 | 0 | 0 | 0 |
| ChungReynolds | 1.09e+01 | 0 | 3.52e-02 | 4.01e+01 | **0** | 7.98e-01 | 7.96e+01 | **0** | 8.12e+00 | 9.17e+01 | 0 | 1.88e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| DixonPrice | 7.98e-01 | 2.83e-01 | 6.75e-01 | 1.10e+00 | **6.67e-01** | 6.85e-01 | 1.18e+00 | **6.41e-01** | 6.89e-01 | 2.78e-01 | 9.92e-02 | 1.61e-02 | 0 | 0 | 0 |
| Griewank | 4.82e-01 | 4.60e-02 | 2.98e-01 | 6.50e-01 | **1.04e-01** | 3.93e-01 | 6.20e-01 | **1.22e-01** | 4.75e-01 | 7.82e-02 | 6.90e-02 | 1.62e-01 | 0 | 0 | 0 |
| Rastrigin | 6.80e+00 | 2.18e+00 | 4.45e+00 | 2.36e+01 | **6.97e+00** | 1.05e+01 | 2.22e+01 | **8.25e+00** | 1.65e+01 | 7.53e+00 | 6.11e+00 | 1.09e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.97e+01 | 1.35e+00 | 8.13e+00 | 3.47e+01 | 7.52e+00 | 1.74e+01 | 6.78e+01 | 2.41e+01 | 4.49e+01 | 6.72e+01 | 4.74e+01 | 4.57e+01 | 0 | 0 | 0 |
| Salomon | 3.06e-01 | 9.99e-02 | 9.99e-02 | 4.18e-01 | **9.99e-02** | 1.07e-01 | 4.23e-01 | **1.13e-01** | 1.90e-01 | 5.81e-02 | 3.52e-02 | 1.33e-01 | 0 | 0 | 0 |
| Sphere | 2.70e+00 | 0 | 1.28e-01 | 6.01e+00 | **9.10e-08** | 3.07e-01 | 6.61e+00 | **1.00e-07** | 3.14e-01 | 2.84e+00 | 9.66e-08 | 1.32e-01 | 0 | 20 | 0 |
| Zacharov | 2.73e-02 | 1.54e-05 | 3.08e-03 | 7.95e-02 | **1.00e-04** | 1.16e-02 | 8.11e-02 | **2.77e-04** | 1.99e-02 | 4.17e-02 | 6.54e-04 | 1.58e-02 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 3.18e+00 | 5.74e-02 | 1.35e+00 | 3.90e+00 | **1.58e-01** | 1.97e+00 | 3.90e+00 | **5.92e-01** | 2.12e+00 | 5.10e-01 | 6.01e-01 | 5.48e-01 | 0 | 0 | 0 |
| Alpine01 | 3.90e-01 | 6.87e-03 | 6.34e-02 | 1.69e+00 | **1.14e-02** | 5.17e-01 | 2.53e+00 | **4.99e-02** | 6.86e-01 | 2.34e+00 | 1.01e-01 | 8.58e-01 | 0 | 0 | 0 |
| ChungReynolds | 4.55e+02 | 6.94e-06 | 6.00e+01 | 3.82e+03 | **3.50e-04** | 8.48e+02 | 6.42e+03 | **1.93e-03** | 1.49e+03 | 8.57e+03 | 3.78e-03 | 1.91e+03 | 0 | 0 | 0 |
| Csendes | 0 | 0 | 0 | 2.58e-08 | 0 | 0 | 3.92e-08 | 0 | 0 | 4.63e-08 | 0 | 0 | 33 | 100 | 93 |
| DixonPrice | 7.31e+00 | 6.73e-01 | 2.09e+00 | 3.00e+01 | **7.90e-01** | 1.31e+01 | 6.11e+01 | **9.62e-01** | 4.29e+01 | 7.43e+01 | 3.42e-01 | 5.38e+01 | 0 | 0 | 0 |
| Griewank | 7.72e-01 | 1.45e-03 | 2.67e-01 | 1.02e+00 | **1.82e-02** | 5.81e-01 | 9.87e-01 | **1.86e-02** | 6.31e-01 | 6.58e-02 | 1.21e-02 | 1.99e-01 | 0 | 0 | 0 |
| Rastrigin | 5.15e+01 | 1.52e+01 | 1.50e+01 | 9.76e+01 | 2.12e+01 | 3.31e+01 | 8.98e+01 | 2.41e+01 | 3.45e+01 | 2.65e+01 | 7.77e+00 | 1.45e+01 | 0 | 0 | 0 |
| Rosenbrock | 5.46e+02 | 1.89e+01 | 1.42e+02 | 1.94e+03 | **7.21e+01** | 1.06e+03 | 8.75e+03 | **1.30e+02** | 3.81e+03 | 1.85e+04 | 2.48e+02 | 8.22e+03 | 0 | 0 | 0 |
| Salomon | 8.01e-01 | 2.09e-01 | 4.90e-01 | 1.20e+00 | **3.00e-01** | 1.10e+00 | 1.24e+00 | **3.21e-01** | 9.99e-01 | 2.29e-01 | 5.45e-02 | 2.55e-01 | 0 | 0 | 0 |
| Sphere | 3.38e+01 | 3.59e-03 | 4.22e+00 | 5.32e+01 | **1.78e-02** | 1.13e+01 | 7.71e+01 | **2.11e-02** | 5.35e+01 | 6.54e+01 | 1.34e-02 | 1.30e+02 | 0 | 0 | 0 |
| Zacharov | 6.89e-01 | 5.29e-01 | 3.16e-01 | 1.31e+00 | 1.33e+00 | 5.66e-01 | 1.63e+00 | 1.61e+00 | 8.51e-01 | 7.85e-01 | 9.68e-01 | 6.31e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 4.34e+00 | 1.54e+00 | 3.45e+00 | 4.74e+00 | **2.10e+00** | 4.66e+00 | 4.99e+00 | **2.22e+00** | 4.76e+00 | 6.22e-01 | 5.83e-01 | 1.07e+00 | 0 | 0 | 0 |
| Alpine01 | 1.20e+00 | 1.38e-01 | 3.58e-01 | 3.03e+00 | **4.20e-01** | 1.83e+00 | 3.49e+00 | **5.96e-01** | 1.94e+00 | 1.64e+00 | 7.20e-01 | 1.29e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.09e+04 | 1.05e+01 | 1.66e+03 | 5.07e+04 | **4.74e+01** | 3.83e+04 | 8.56e+04 | **6.18e+01** | 6.47e+04 | 8.08e+04 | 5.54e+01 | 5.44e+04 | 0 | 0 | 0 |
| Csendes | 3.42e-07 | 0 | 0 | 4.23e-06 | **5.31e-08** | 6.20e-07 | 7.81e-06 | **1.24e-07** | 4.23e-06 | 1.16e-05 | 2.06e-07 | 7.89e-06 | 0 | 20 | 7 |
| DixonPrice | 2.37e+01 | 5.57e+00 | 9.02e+00 | 9.62e+01 | **1.14e+01** | 4.23e+01 | 1.03e+02 | **1.30e+01** | 7.40e+01 | 6.13e+01 | 6.37e+00 | 9.66e+01 | 0 | 0 | 0 |
| Griewank | 9.98e-01 | 8.92e-02 | 7.76e-01 | 1.05e+00 | **1.89e-01** | 1.02e+00 | 1.05e+00 | **2.27e-01** | 9.96e-01 | 2.26e-02 | 1.08e-01 | 7.13e-02 | 0 | 0 | 0 |
| Rastrigin | 8.26e+01 | 3.49e+01 | 2.96e+01 | 1.65e+02 | 5.86e+01 | 6.00e+01 | 1.52e+02 | 5.87e+01 | 7.68e+01 | 4.02e+01 | 1.46e+01 | 5.04e+01 | 0 | 0 | 0 |
| Rosenbrock | 5.80e+03 | 1.67e+02 | 9.97e+02 | 1.28e+04 | **5.84e+02** | 8.23e+03 | 2.28e+04 | **7.75e+02** | 1.15e+04 | 2.24e+04 | 5.58e+02 | 9.65e+03 | 0 | 0 | 0 |
| Salomon | 1.70e+00 | 7.00e-01 | 8.59e-01 | 2.34e+00 | **9.00e-01** | 1.70e+00 | 2.28e+00 | **9.07e-01** | 1.80e+00 | 3.28e-01 | 1.26e-01 | 4.37e-01 | 0 | 0 | 0 |
| Sphere | 1.34e+02 | 1.57e+00 | 4.34e+01 | 3.09e+02 | **2.98e+00** | 1.43e+02 | 3.03e+02 | **5.05e+00** | 1.78e+02 | 7.68e+01 | 4.35e+00 | 1.26e+02 | 0 | 0 | 0 |
| Zacharov | 5.45e+00 | 1.46e+01 | 9.47e-01 | 8.33e+00 | 2.17e+01 | 8.10e+00 | 9.54e+00 | 2.50e+01 | 8.17e+00 | 3.47e+00 | 9.44e+00 | 3.84e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.86e+00 | 5.58e+00 | 4.25e+00 | 7.86e+00 | 8.11e+00 | 7.49e+00 | 7.88e+00 | 8.05e+00 | 7.54e+00 | 1.03e+00 | 1.54e+00 | 1.89e+00 | 0 | 0 | 0 |
| Alpine01 | 9.61e+00 | 3.27e+00 | 5.99e+00 | 2.21e+01 | **6.56e+00** | 1.11e+01 | 2.36e+01 | **6.53e+00** | 1.08e+01 | 9.36e+00 | 2.17e+00 | 2.85e+00 | 0 | 0 | 0 |
| ChungReynolds | 4.42e+05 | 4.16e+04 | 1.29e+05 | 1.63e+06 | **2.88e+05** | 1.46e+06 | 1.68e+06 | **3.30e+05** | 1.88e+06 | 8.96e+05 | 2.01e+05 | 1.71e+06 | 0 | 0 | 0 |
| Csendes | 3.23e-05 | 2.13e-05 | 4.34e-05 | 9.15e-05 | 6.15e-05 | 1.30e-04 | 9.28e-05 | 1.05e-04 | 4.39e-04 | 4.99e-05 | 9.27e-05 | 6.88e-04 | 0 | 0 | 0 |
| DixonPrice | 1.59e+03 | 4.75e+02 | 1.40e+02 | 3.50e+03 | **1.41e+03** | 3.67e+03 | 4.25e+03 | **1.58e+03** | 3.64e+03 | 3.01e+03 | 1.02e+03 | 2.18e+03 | 0 | 0 | 0 |
| Griewank | 1.17e+00 | 1.07e+00 | 1.09e+00 | 1.35e+00 | **1.15e+00** | 1.28e+00 | 1.38e+00 | **1.16e+00** | 1.35e+00 | 1.91e-01 | 6.62e-02 | 2.19e-01 | 0 | 0 | 0 |
| Rastrigin | 2.58e+02 | 1.11e+02 | 1.25e+02 | 3.47e+02 | 1.72e+02 | 1.75e+02 | 3.43e+02 | 1.65e+02 | 1.90e+02 | 4.86e+01 | 3.04e+01 | 7.32e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.29e+04 | 2.82e+04 | 2.28e+04 | 1.96e+05 | **7.25e+04** | 3.00e+05 | 2.80e+05 | **1.02e+05** | 3.15e+05 | 2.28e+05 | 6.61e+04 | 2.36e+05 | 0 | 0 | 0 |
| Salomon | 3.27e+00 | 2.60e+00 | 2.40e+00 | 4.58e+00 | 4.00e+00 | 4.10e+00 | 4.69e+00 | 4.00e+00 | 4.16e+00 | 6.89e-01 | 7.47e-01 | 9.70e-01 | 0 | 0 | 0 |
| Sphere | 7.25e+02 | 2.65e+02 | 3.76e+02 | 1.37e+03 | **5.56e+02** | 1.15e+03 | 1.29e+03 | **5.55e+02** | 1.22e+03 | 3.91e+02 | 1.73e+02 | 6.68e+02 | 0 | 0 | 0 |
| Zacharov | 4.93e+01 | 1.46e+02 | 4.44e+01 | 8.80e+01 | 2.26e+02 | 8.44e+01 | 9.09e+01 | 2.42e+02 | 9.58e+01 | 2.58e+01 | 6.37e+01 | 3.59e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 9.23e+00 | 1.24e+01 | 8.76e+00 | 1.21e+01 | 1.71e+01 | 1.25e+01 | 1.18e+01 | 1.67e+01 | 1.22e+01 | 1.30e+00 | 2.25e+00 | 1.97e+00 | 0 | 0 | 0 |
| Alpine01 | 2.65e+01 | 2.11e+01 | 1.67e+01 | 3.79e+01 | 2.91e+01 | 2.94e+01 | 3.92e+01 | 2.94e+01 | 3.05e+01 | 1.02e+01 | 4.25e+00 | 6.51e+00 | 0 | 0 | 0 |
| ChungReynolds | 6.43e+06 | 1.92e+07 | 1.33e+07 | 2.52e+07 | 4.53e+07 | 4.03e+07 | 2.59e+07 | 4.63e+07 | 4.47e+07 | 1.42e+07 | 1.96e+07 | 2.58e+07 | 0 | 0 | 0 |
| Csendes | 2.05e-03 | 8.53e-03 | 6.78e-04 | 4.85e-03 | 1.64e-02 | 1.58e-02 | 7.41e-03 | 2.21e-02 | 1.89e-02 | 7.53e-03 | 1.16e-02 | 2.24e-02 | 0 | 0 | 0 |
| DixonPrice | 1.95e+04 | 2.84e+04 | 3.12e+04 | 4.45e+04 | 5.34e+04 | 5.65e+04 | 5.06e+04 | 6.66e+04 | 6.52e+04 | 2.39e+04 | 4.35e+04 | 3.03e+04 | 0 | 0 | 0 |
| Griewank | 1.87e+00 | 2.31e+00 | 1.56e+00 | 2.31e+00 | 2.90e+00 | 2.42e+00 | 2.39e+00 | 2.98e+00 | 2.58e+00 | 3.55e-01 | 4.03e-01 | 6.75e-01 | 0 | 0 | 0 |
| Rastrigin | 4.24e+02 | 3.18e+02 | 2.82e+02 | 5.83e+02 | 3.45e+02 | 4.02e+02 | 5.74e+02 | 3.57e+02 | 4.09e+02 | 8.58e+01 | 3.07e+01 | 1.03e+02 | 0 | 0 | 0 |
| Rosenbrock | 1.09e+06 | 2.00e+06 | 1.47e+06 | **2.22e+06** | 5.88e+06 | 3.77e+06 | **2.62e+06** | 5.39e+06 | 4.20e+06 | 1.45e+06 | 2.04e+06 | 2.36e+06 | 0 | 0 | 0 |
| Salomon | 7.30e+00 | 1.03e+01 | 6.30e+00 | 8.90e+00 | 1.13e+01 | 8.60e+00 | 8.95e+00 | 1.16e+01 | 8.75e+00 | 1.11e+00 | 1.13e+00 | 1.76e+00 | 0 | 0 | 0 |
| Sphere | 2.38e+03 | 5.40e+03 | 2.75e+03 | 5.16e+03 | 8.54e+03 | 5.79e+03 | 5.54e+03 | 8.52e+03 | 6.35e+03 | 2.51e+03 | 1.73e+03 | 3.02e+03 | 0 | 0 | 0 |
| Zacharov | 3.60e+02 | 6.40e+02 | 4.24e+02 | 4.77e+02 | 8.47e+02 | 5.07e+02 | 4.79e+02 | 8.58e+02 | 5.23e+02 | 9.62e+01 | 1.30e+02 | 7.29e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.33e+01 | 1.88e+01 | 1.55e+01 | **1.49e+01** | 1.96e+01 | 1.66e+01 | **1.49e+01** | 1.96e+01 | 1.66e+01 | 8.37e-01 | 5.58e-01 | 8.28e-01 | 0 | 0 | 0 |
| Alpine01 | 7.88e+01 | 6.07e+01 | 5.85e+01 | 8.99e+01 | 7.40e+01 | 7.65e+01 | 9.22e+01 | 7.55e+01 | 8.39e+01 | 9.26e+00 | 7.84e+00 | 2.40e+01 | 0 | 0 | 0 |
| ChungReynolds | 1.41e+08 | 5.17e+08 | 2.52e+08 | **3.16e+08** | 9.81e+08 | 6.21e+08 | **3.56e+08** | 9.96e+08 | 6.60e+08 | 1.76e+08 | 3.40e+08 | 3.12e+08 | 0 | 0 | 0 |
| Csendes | 4.05e-02 | 9.63e-02 | 8.34e-02 | **8.30e-02** | 2.57e-01 | 2.31e-01 | **9.26e-02** | 2.57e-01 | 2.34e-01 | 4.07e-02 | 1.15e-01 | 1.05e-01 | 0 | 0 | 0 |
| DixonPrice | 1.87e+05 | 7.79e+05 | 5.47e+05 | **5.10e+05** | 1.38e+06 | 1.04e+06 | **5.28e+05** | 1.37e+06 | 1.00e+06 | 2.37e+05 | 4.53e+05 | 2.60e+05 | 0 | 0 | 0 |
| Griewank | 3.89e+00 | 8.24e+00 | 4.93e+00 | **5.11e+00** | 1.09e+01 | 6.51e+00 | **5.10e+00** | 1.03e+01 | 6.85e+00 | 9.07e-01 | 1.41e+00 | 1.37e+00 | 0 | 0 | 0 |
| Rastrigin | 8.89e+02 | 6.37e+02 | 6.60e+02 | 1.04e+03 | 8.01e+02 | 7.70e+02 | 1.09e+03 | 7.88e+02 | 8.10e+02 | 1.37e+02 | 6.53e+01 | 1.76e+02 | 0 | 0 | 0 |
| Rosenbrock | 6.01e+06 | 2.00e+07 | 1.38e+07 | 1.58e+07 | 3.64e+07 | 2.53e+07 | 1.81e+07 | 3.90e+07 | 2.78e+07 | 7.34e+06 | 1.16e+07 | 1.27e+07 | 0 | 0 | 0 |
| Salomon | 1.41e+01 | 1.90e+01 | 1.39e+01 | 1.57e+01 | 2.26e+01 | 1.74e+01 | 1.61e+01 | 2.24e+01 | 1.69e+01 | 1.74e+00 | 1.65e+00 | 1.46e+00 | 0 | 0 | 0 |
| Sphere | 1.46e+04 | 2.31e+04 | 1.68e+04 | 2.18e+04 | 3.30e+04 | 2.62e+04 | 2.15e+04 | 3.38e+04 | 2.56e+04 | 4.92e+03 | 5.24e+03 | 4.61e+03 | 0 | 0 | 0 |
| Zacharov | 1.03e+03 | 1.37e+03 | 1.06e+03 | 1.24e+03 | 1.66e+03 | 1.41e+03 | 1.26e+03 | 1.63e+03 | 1.35e+03 | 1.23e+02 | 1.73e+02 | 1.85e+02 | 0 | 0 | 0 |

**Table A3. Shifted functions, profile 50 × 1000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 1.24e+00 | 0 | 1.50e-01 | 2.25e+00 | **2.18e-08** | 6.15e-01 | 2.17e+00 | **2.65e-08** | 8.85e-01 | 3.56e-01 | 2.26e-08 | 6.65e-01 | 0 | 27 | 0 |
| Alpine01 | 2.40e-02 | 0 | 6.33e-03 | 7.70e-02 | 0 | 1.17e-02 | 1.40e-01 | 2.28e-02 | 2.04e-01 | 1.33e-01 | 6.02e-02 | 5.59e-01 | 0 | 53 | 0 |
| ChungReynolds | 2.49e+00 | 0 | 6.84e-03 | 1.82e+01 | **0** | 1.45e-01 | 6.67e+01 | **0** | 1.01e+01 | 9.37e+01 | 0 | 2.12e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.29e-08 | 0 | 1.24e-08 | 87 | 100 | 87 |
| DixonPrice | 7.37e-01 | 1.44e-06 | 6.69e-01 | 1.03e+00 | **6.67e-01** | 6.73e-01 | 9.71e-01 | **6.22e-01** | 6.78e-01 | 1.59e-01 | 1.72e-01 | 1.75e-02 | 0 | 0 | 0 |
| Griewank | 3.91e-01 | 1.97e-02 | 1.35e-01 | 6.57e-01 | **6.39e-02** | 5.11e-01 | 6.79e-01 | **9.21e-02** | 5.01e-01 | 1.60e-01 | 9.19e-02 | 1.70e-01 | 0 | 0 | 0 |
| Rastrigin | 8.54e+00 | 1.99e+00 | 4.99e+00 | 2.04e+01 | **4.98e+00** | 2.03e+01 | 2.12e+01 | **5.22e+00** | 1.72e+01 | 7.17e+00 | 2.86e+00 | 9.56e+00 | 0 | 0 | 0 |
| Rosenbrock | 1.20e+01 | 1.45e+00 | 9.62e+00 | 2.14e+01 | 5.28e+00 | 2.73e+01 | 4.21e+01 | 2.12e+01 | 7.28e+01 | 5.82e+01 | 3.34e+01 | 7.43e+01 | 0 | 0 | 0 |
| Salomon | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.06e-01 | **9.99e-02** | 1.04e-01 | 3.27e-01 | **9.99e-02** | 1.58e-01 | 6.94e-02 | 3.07e-08 | 8.18e-02 | 0 | 0 | 0 |
| Sphere | 2.34e+00 | 0 | 2.63e-02 | 3.65e+00 | **0** | 1.02e-01 | 4.67e+00 | **0** | 1.10e-01 | 2.26e+00 | 0 | 5.74e-02 | 0 | 100 | 0 |
| Zacharov | 1.05e-02 | 0 | 2.17e-03 | 5.98e-02 | **1.56e-07** | 1.76e-02 | 8.25e-02 | **1.24e-06** | 2.87e-02 | 6.36e-02 | 3.81e-06 | 3.07e-02 | 0 | 13 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 2.94e+00 | 1.48e-04 | 1.02e+00 | 3.57e+00 | **1.29e-03** | 2.00e+00 | 3.69e+00 | **3.95e-01** | 2.15e+00 | 6.84e-01 | 6.78e-01 | 9.45e-01 | 0 | 0 | 0 |
| Alpine01 | 5.62e-01 | 5.11e-05 | 3.02e-02 | 1.72e+00 | **2.15e-04** | 1.66e-01 | 2.59e+00 | **6.94e-04** | 2.81e-01 | 2.11e+00 | 1.30e-03 | 3.18e-01 | 0 | 0 | 0 |
| ChungReynolds | 4.88e+02 | 0 | 1.35e+01 | 2.77e+03 | **0** | 1.51e+03 | 5.61e+03 | **0** | 2.15e+03 | 7.48e+03 | 0 | 3.04e+03 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 4.27e-08 | 0 | 0 | 4.78e-07 | 0 | 1.80e-08 | 1.06e-06 | 0 | 4.02e-08 | 33 | 100 | 80 |
| DixonPrice | 3.29e+00 | 1.75e-02 | 1.16e+00 | 1.92e+01 | **6.81e-01** | 6.62e+00 | 6.84e+01 | **8.13e-01** | 7.53e+01 | 1.06e+02 | 4.73e-01 | 1.02e+02 | 0 | 0 | 0 |
| Griewank | 8.76e-01 | 1.63e-08 | 1.17e-01 | 9.88e-01 | **9.86e-03** | 6.06e-01 | 9.82e-01 | **1.21e-02** | 6.41e-01 | 4.24e-02 | 1.35e-02 | 2.68e-01 | 0 | 0 | 0 |
| Rastrigin | 3.48e+01 | 1.79e+01 | 1.22e+01 | 6.92e+01 | 2.39e+01 | 2.71e+01 | 7.47e+01 | 3.19e+01 | 3.45e+01 | 2.18e+01 | 2.44e+01 | 2.46e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.37e+02 | 1.40e+01 | 1.28e+02 | 8.36e+02 | **1.93e+01** | 3.52e+02 | 1.25e+03 | **4.23e+01** | 9.55e+02 | 1.50e+03 | 2.75e+01 | 1.13e+03 | 0 | 0 | 0 |
| Salomon | 7.04e-01 | 2.00e-01 | 5.00e-01 | 1.10e+00 | **3.00e-01** | 9.00e-01 | 1.13e+00 | **3.07e-01** | 9.47e-01 | 2.38e-01 | 4.58e-02 | 3.29e-01 | 0 | 0 | 0 |
| Sphere | 1.90e+01 | 7.37e-07 | 1.41e+00 | 5.51e+01 | **1.94e-06** | 5.46e+00 | 8.78e+01 | **3.11e-06** | 3.97e+01 | 7.91e+01 | 2.67e-06 | 7.96e+01 | 0 | 0 | 0 |
| Zacharov | 2.77e-01 | 1.09e-01 | 1.11e-01 | 1.40e+00 | 3.12e-01 | 9.35e-01 | 1.33e+00 | 5.98e-01 | 1.10e+00 | 7.18e-01 | 5.46e-01 | 6.77e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.73e+00 | 1.82e-02 | 2.28e+00 | 4.85e+00 | **1.91e+00** | 3.35e+00 | 4.80e+00 | **1.76e+00** | 3.67e+00 | 7.65e-01 | 6.47e-01 | 1.04e+00 | 0 | 0 | 0 |
| Alpine01 | 1.02e+00 | 4.30e-03 | 3.46e-01 | 2.07e+00 | **2.39e-02** | 1.02e+00 | 2.54e+00 | **2.33e-01** | 1.58e+00 | 1.43e+00 | 3.67e-01 | 1.43e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.06e+04 | 1.48e-05 | 3.48e+03 | 7.33e+04 | **1.11e-04** | 2.10e+04 | 1.27e+05 | **4.84e-04** | 6.92e+04 | 1.27e+05 | 9.51e-04 | 1.45e+05 | 0 | 0 | 0 |
| Csendes | 1.24e-07 | 0 | 0 | 5.42e-06 | **0** | 1.89e-06 | 1.49e-05 | **0** | 6.20e-06 | 1.65e-05 | 1.07e-08 | 1.26e-05 | 0 | 93 | 7 |
| DixonPrice | 1.27e+01 | 1.13e+00 | 8.41e+00 | 1.01e+02 | **3.57e+00** | 4.33e+01 | 1.27e+02 | **4.02e+00** | 8.11e+01 | 9.54e+01 | 1.89e+00 | 7.92e+01 | 0 | 0 | 0 |
| Griewank | 9.76e-01 | 1.52e-04 | 8.07e-01 | 1.05e+00 | **1.01e-02** | 9.97e-01 | 1.05e+00 | **1.48e-02** | 9.78e-01 | 4.08e-02 | 1.70e-02 | 7.41e-02 | 0 | 0 | 0 |
| Rastrigin | 6.59e+01 | 3.19e+01 | 2.76e+01 | 1.18e+02 | 5.19e+01 | 5.75e+01 | 1.29e+02 | 5.05e+01 | 7.60e+01 | 4.51e+01 | 9.63e+00 | 5.67e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.60e+03 | 5.98e+01 | 2.41e+03 | 1.59e+04 | **1.41e+02** | 1.61e+04 | 1.93e+04 | **1.64e+02** | 2.77e+04 | 1.04e+04 | 1.11e+02 | 2.78e+04 | 0 | 0 | 0 |
| Salomon | 1.60e+00 | 3.00e-01 | 1.10e+00 | 2.28e+00 | **5.00e-01** | 1.80e+00 | 2.32e+00 | **5.73e-01** | 1.95e+00 | 5.77e-01 | 2.09e-01 | 5.60e-01 | 0 | 0 | 0 |
| Sphere | 1.24e+02 | 3.62e-03 | 1.40e+01 | 1.63e+02 | **1.47e-02** | 1.09e+02 | 2.23e+02 | **1.34e-02** | 1.29e+02 | 1.10e+02 | 8.00e-03 | 9.12e+01 | 0 | 0 | 0 |
| Zacharov | 5.05e+00 | 7.77e+00 | 2.07e+00 | 8.05e+00 | 2.69e+01 | 4.80e+00 | 8.12e+00 | 2.96e+01 | 6.05e+00 | 3.15e+00 | 1.73e+01 | 3.06e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.73e+00 | 3.87e+00 | 4.32e+00 | 7.18e+00 | 5.76e+00 | 6.11e+00 | 7.16e+00 | 6.22e+00 | 6.28e+00 | 1.10e+00 | 1.65e+00 | 1.59e+00 | 0 | 0 | 0 |
| Alpine01 | 7.07e+00 | 7.98e-01 | 1.33e+00 | 1.22e+01 | **1.86e+00** | 5.03e+00 | 1.28e+01 | **2.34e+00** | 5.89e+00 | 4.99e+00 | 1.81e+00 | 2.62e+00 | 0 | 0 | 0 |
| ChungReynolds | 4.75e+05 | 4.41e+01 | 1.22e+05 | 1.10e+06 | **8.28e+02** | 8.98e+05 | 1.44e+06 | **3.26e+03** | 1.27e+06 | 1.30e+06 | 5.46e+03 | 1.20e+06 | 0 | 0 | 0 |
| Csendes | 3.96e-05 | 7.04e-07 | 2.40e-06 | 9.31e-05 | **3.93e-06** | 4.36e-05 | 1.52e-04 | **3.75e-06** | 8.65e-05 | 1.42e-04 | 2.97e-06 | 1.36e-04 | 0 | 0 | 0 |
| DixonPrice | 9.74e+02 | 3.06e+01 | 4.63e+02 | 2.09e+03 | **1.28e+02** | 2.68e+03 | 2.71e+03 | **1.67e+02** | 3.91e+03 | 1.69e+03 | 1.30e+02 | 4.78e+03 | 0 | 0 | 0 |
| Griewank | 1.16e+00 | 2.36e-01 | 1.03e+00 | 1.22e+00 | **5.98e-01** | 1.13e+00 | 1.27e+00 | **6.00e-01** | 1.14e+00 | 1.30e-01 | 1.95e-01 | 9.68e-02 | 0 | 0 | 0 |
| Rastrigin | 1.88e+02 | 1.01e+02 | 1.05e+02 | 3.45e+02 | 1.33e+02 | 1.51e+02 | 3.29e+02 | 1.40e+02 | 1.81e+02 | 8.12e+01 | 3.29e+01 | 8.91e+01 | 0 | 0 | 0 |
| Rosenbrock | 4.05e+04 | 1.28e+03 | 2.43e+04 | 2.73e+05 | **2.91e+03** | 1.33e+05 | 2.64e+05 | **4.29e+03** | 2.08e+05 | 1.48e+05 | 3.34e+03 | 1.71e+05 | 0 | 0 | 0 |
| Salomon | 3.31e+00 | 1.30e+00 | 1.90e+00 | 4.14e+00 | **2.50e+00** | 3.40e+00 | 4.20e+00 | **2.64e+00** | 3.45e+00 | 5.66e-01 | 6.80e-01 | 8.96e-01 | 0 | 0 | 0 |
| Sphere | 5.50e+02 | 9.44e+00 | 4.15e+02 | 1.05e+03 | **2.97e+01** | 6.64e+02 | 1.09e+03 | **5.03e+01** | 8.50e+02 | 4.59e+02 | 4.74e+01 | 5.47e+02 | 0 | 0 | 0 |
| Zacharov | 4.54e+01 | 1.17e+02 | 3.37e+01 | 7.75e+01 | 2.20e+02 | 5.58e+01 | 8.23e+01 | 2.19e+02 | 6.09e+01 | 2.85e+01 | 6.20e+01 | 1.90e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 9.06e+00 | 1.05e+01 | 7.80e+00 | 1.05e+01 | 1.47e+01 | 1.08e+01 | 1.03e+01 | 1.40e+01 | 1.05e+01 | 6.05e-01 | 2.25e+00 | 1.77e+00 | 0 | 0 | 0 |
| Alpine01 | 1.95e+01 | 7.53e+00 | 6.08e+00 | 2.70e+01 | 1.41e+01 | 1.98e+01 | 3.01e+01 | 1.42e+01 | 1.79e+01 | 9.43e+00 | 4.10e+00 | 4.91e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.04e+07 | 1.73e+06 | 3.79e+06 | 2.00e+07 | **5.88e+06** | 1.95e+07 | 2.32e+07 | **6.61e+06** | 2.27e+07 | 1.59e+07 | 3.75e+06 | 1.79e+07 | 0 | 0 | 0 |
| Csendes | 1.14e-03 | 4.07e-04 | 1.25e-03 | 2.41e-03 | **9.75e-04** | 2.59e-03 | 2.57e-03 | **1.36e-03** | 5.03e-03 | 1.25e-03 | 1.00e-03 | 4.76e-03 | 0 | 0 | 0 |
| DixonPrice | 1.21e+04 | 3.39e+03 | 3.84e+03 | 2.58e+04 | **6.15e+03** | 2.57e+04 | 3.57e+04 | **6.25e+03** | 3.62e+04 | 3.40e+04 | 2.17e+03 | 2.76e+04 | 0 | 0 | 0 |
| Griewank | 1.63e+00 | 1.27e+00 | 1.40e+00 | 2.08e+00 | **1.51e+00** | 1.96e+00 | 2.10e+00 | **1.52e+00** | 1.97e+00 | 3.26e-01 | 1.79e-01 | 4.02e-01 | 0 | 0 | 0 |
| Rastrigin | 3.62e+02 | 2.47e+02 | 2.24e+02 | 5.03e+02 | 3.01e+02 | 3.12e+02 | 4.99e+02 | 3.02e+02 | 3.06e+02 | 8.50e+01 | 3.93e+01 | 4.49e+01 | 0 | 0 | 0 |
| Rosenbrock | 6.85e+05 | 1.90e+05 | 3.79e+05 | 1.32e+06 | **5.50e+05** | 1.26e+06 | 1.63e+06 | **6.73e+05** | 1.49e+06 | 1.01e+06 | 4.64e+05 | 8.48e+05 | 0 | 0 | 0 |
| Salomon | 6.02e+00 | 6.10e+00 | 4.40e+00 | 6.94e+00 | 7.30e+00 | 8.00e+00 | 7.42e+00 | 7.67e+00 | 7.85e+00 | 1.21e+00 | 1.20e+00 | 2.06e+00 | 0 | 0 | 0 |
| Sphere | 2.19e+03 | 1.52e+03 | 1.43e+03 | 3.13e+03 | 2.25e+03 | 2.76e+03 | 3.45e+03 | 2.44e+03 | 4.10e+03 | 1.09e+03 | 7.99e+02 | 2.53e+03 | 0 | 0 | 0 |
| Zacharov | 3.44e+02 | 6.01e+02 | 3.00e+02 | 4.32e+02 | 9.18e+02 | 4.14e+02 | 4.38e+02 | 8.87e+02 | 4.24e+02 | 7.52e+01 | 1.18e+02 | 7.96e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.12e+01 | 1.72e+01 | 1.11e+01 | 1.22e+01 | 1.92e+01 | 1.46e+01 | 1.25e+01 | 1.90e+01 | 1.45e+01 | 1.27e+00 | 9.53e-01 | 1.31e+00 | 0 | 0 | 0 |
| Alpine01 | 5.74e+01 | 3.37e+01 | 3.17e+01 | 7.96e+01 | 4.65e+01 | 5.28e+01 | 7.93e+01 | 4.73e+01 | 5.49e+01 | 1.56e+01 | 6.81e+00 | 1.02e+01 | 0 | 0 | 0 |
| ChungReynolds | 7.96e+07 | 9.02e+07 | 1.05e+08 | 1.41e+08 | 2.17e+08 | 2.25e+08 | 1.59e+08 | 2.72e+08 | 2.49e+08 | 7.48e+07 | 1.61e+08 | 1.27e+08 | 0 | 0 | 0 |
| Csendes | 1.66e-02 | 2.32e-02 | 2.70e-02 | 2.70e-02 | 4.37e-02 | 7.70e-02 | 3.45e-02 | 5.48e-02 | 8.75e-02 | 1.84e-02 | 3.25e-02 | 4.58e-02 | 0 | 0 | 0 |
| DixonPrice | 1.13e+05 | 2.18e+05 | 1.48e+05 | 2.05e+05 | 4.28e+05 | 3.73e+05 | 2.92e+05 | 4.20e+05 | 3.98e+05 | 2.51e+05 | 1.48e+05 | 2.19e+05 | 0 | 0 | 0 |
| Griewank | 3.08e+00 | 3.67e+00 | 3.52e+00 | 3.89e+00 | 4.84e+00 | 4.66e+00 | 3.93e+00 | 5.18e+00 | 4.60e+00 | 6.58e-01 | 1.12e+00 | 6.34e-01 | 0 | 0 | 0 |
| Rastrigin | 8.19e+02 | 5.41e+02 | 5.40e+02 | 9.53e+02 | 7.09e+02 | **6.02e+02** | 9.96e+02 | 6.95e+02 | **6.13e+02** | 1.40e+02 | 6.02e+01 | 6.45e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.15e+06 | 6.21e+06 | 2.57e+06 | 8.15e+06 | 1.18e+07 | 1.27e+07 | 9.43e+06 | 1.28e+07 | 1.18e+07 | 4.90e+06 | 5.87e+06 | 5.84e+06 | 0 | 0 | 0 |
| Salomon | 1.11e+01 | 1.51e+01 | 1.05e+01 | 1.30e+01 | 1.79e+01 | 1.28e+01 | 1.30e+01 | 1.80e+01 | 1.29e+01 | 1.01e+00 | 1.93e+00 | 1.83e+00 | 0 | 0 | 0 |
| Sphere | 8.67e+03 | 1.10e+04 | 9.99e+03 | 1.57e+04 | 1.70e+04 | 1.45e+04 | 1.45e+04 | 1.73e+04 | 1.65e+04 | 3.68e+03 | 3.94e+03 | 5.82e+03 | 0 | 0 | 0 |
| Zacharov | 9.88e+02 | 1.19e+03 | 9.01e+02 | 1.21e+03 | 1.76e+03 | 1.10e+03 | 1.25e+03 | 1.71e+03 | 1.16e+03 | 2.44e+02 | 2.30e+02 | 1.95e+02 | 0 | 0 | 0 |

**Table A4. Shifted functions, profile 100 × 500.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 6.82e-01 | 0 | 6.85e-02 | 1.53e+00 | **0** | 2.93e-01 | 1.69e+00 | **0** | 7.48e-01 | 7.16e-01 | 0 | 7.43e-01 | 0 | 100 | 0 |
| Alpine01 | 1.54e-02 | 0 | 6.44e-03 | 1.22e-01 | 0 | 3.24e-02 | 2.76e-01 | 7.14e-02 | 3.61e-02 | 3.84e-01 | 2.33e-01 | 2.57e-02 | 0 | 87 | 0 |
| ChungReynolds | 6.47e-01 | 0 | 6.27e-04 | 1.93e+01 | **0** | 3.65e+00 | 5.27e+01 | **0** | 5.60e+01 | 8.67e+01 | 0 | 1.00e+02 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.46e-08 | 93 | 100 | 80 |
| DixonPrice | 7.12e-01 | 6.67e-01 | 6.67e-01 | 7.76e-01 | **6.67e-01** | 6.69e-01 | 7.86e-01 | **6.67e-01** | 6.70e-01 | 7.47e-02 | 0 | 3.60e-03 | 0 | 0 | 0 |
| Griewank | 4.46e-01 | 2.46e-02 | 9.79e-02 | 6.36e-01 | **7.13e-02** | 5.28e-01 | 6.47e-01 | **9.92e-02** | 5.01e-01 | 1.02e-01 | 1.34e-01 | 1.75e-01 | 0 | 0 | 0 |
| Rastrigin | 5.97e+00 | 2.98e+00 | 4.02e+00 | 2.71e+01 | 4.97e+00 | 9.98e+00 | 2.36e+01 | 6.65e+00 | 1.39e+01 | 7.99e+00 | 4.84e+00 | 9.13e+00 | 0 | 0 | 0 |
| Rosenbrock | 9.24e+00 | 8.37e-02 | 2.25e+00 | 3.56e+01 | **4.57e+00** | 1.46e+01 | 6.11e+01 | **4.68e+00** | 4.15e+01 | 5.95e+01 | 1.67e+00 | 4.86e+01 | 0 | 0 | 0 |
| Salomon | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.16e-01 | **9.99e-02** | 2.00e-01 | 3.69e-01 | **1.13e-01** | 2.93e-01 | 1.72e-01 | 3.52e-02 | 3.22e-01 | 0 | 0 | 0 |
| Sphere | 1.26e+00 | 0 | 1.02e-02 | 2.47e+00 | **0** | 4.65e-02 | 2.51e+00 | **0** | 4.82e-02 | 1.09e+00 | 0 | 3.14e-02 | 0 | 100 | 0 |
| Zacharov | 2.19e-02 | 0 | 3.84e-04 | 6.21e-02 | **0** | 1.21e-02 | 8.52e-02 | **0** | 1.97e-02 | 7.15e-02 | 0 | 1.72e-02 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 1.90e+00 | 1.26e-08 | 3.12e-01 | 3.33e+00 | **3.97e-07** | 1.93e+00 | 3.57e+00 | **2.44e-01** | 1.88e+00 | 1.07e+00 | 6.47e-01 | 6.96e-01 | 0 | 0 | 0 |
| Alpine01 | 3.19e-01 | 1.60e-08 | 2.16e-02 | 9.56e-01 | 1.24e-07 | 1.40e-01 | 1.37e+00 | 1.08e-01 | 1.88e-01 | 1.31e+00 | 2.46e-01 | 1.61e-01 | 0 | 0 | 0 |
| ChungReynolds | 5.24e+02 | 0 | 1.17e+02 | 2.43e+03 | **0** | 2.56e+03 | 3.15e+03 | **0** | 4.19e+03 | 2.08e+03 | 0 | 5.44e+03 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 1.41e-08 | 0 | 0 | 3.95e-08 | 0 | 0 | 5.54e-08 | 0 | 0 | 40 | 100 | 100 |
| DixonPrice | 4.97e+00 | 5.08e-06 | 1.13e+00 | 1.75e+01 | **6.67e-01** | 4.89e+00 | 4.62e+01 | **6.68e-01** | 5.82e+01 | 6.53e+01 | 2.57e-01 | 9.42e+01 | 0 | 0 | 0 |
| Griewank | 7.90e-01 | 0 | 8.05e-02 | 9.71e-01 | **1.48e-02** | 5.11e-01 | 9.41e-01 | **1.69e-02** | 5.82e-01 | 7.19e-02 | 1.72e-02 | 3.02e-01 | 0 | 40 | 0 |
| Rastrigin | 2.21e+01 | 1.29e+01 | 1.75e+01 | 8.65e+01 | 2.19e+01 | 3.23e+01 | 7.05e+01 | 2.50e+01 | 4.21e+01 | 3.23e+01 | 1.04e+01 | 2.92e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.89e+02 | 1.36e+01 | 1.09e+02 | 8.62e+02 | **1.66e+01** | 3.69e+02 | 4.40e+03 | **2.54e+01** | 8.63e+02 | 8.26e+03 | 2.04e+01 | 9.52e+02 | 0 | 0 | 0 |
| Salomon | 7.02e-01 | 2.00e-01 | 5.00e-01 | 1.00e+00 | **3.00e-01** | 7.00e-01 | 1.11e+00 | **2.73e-01** | 7.40e-01 | 3.65e-01 | 7.04e-02 | 2.26e-01 | 0 | 0 | 0 |
| Sphere | 1.33e+01 | 0 | 4.25e-01 | 3.32e+01 | **0** | 2.66e+00 | 4.32e+01 | **0** | 5.48e+00 | 2.86e+01 | 0 | 9.33e+00 | 0 | 100 | 0 |
| Zacharov | 5.07e-01 | 7.97e-04 | 9.29e-02 | 1.27e+00 | **9.03e-03** | 9.30e-01 | 1.53e+00 | **1.90e-02** | 1.02e+00 | 1.23e+00 | 2.30e-02 | 8.66e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 4.17e+00 | 7.84e-04 | 1.58e+00 | 4.96e+00 | **1.78e+00** | 3.91e+00 | 5.19e+00 | **1.85e+00** | 4.01e+00 | 7.63e-01 | 8.27e-01 | 1.24e+00 | 0 | 0 | 0 |
| Alpine01 | 6.03e-01 | 9.64e-05 | 3.05e-01 | 2.58e+00 | **1.75e-03** | 7.16e-01 | 2.68e+00 | **2.95e-01** | 1.49e+00 | 1.39e+00 | 6.29e-01 | 1.72e+00 | 0 | 0 | 0 |
| ChungReynolds | 9.12e+03 | 0 | 4.68e+02 | 7.70e+04 | **0** | 1.35e+04 | 8.87e+04 | **0** | 2.18e+04 | 7.70e+04 | 0 | 2.22e+04 | 0 | 100 | 0 |
| Csendes | 1.80e-07 | 0 | 0 | 5.95e-06 | **0** | 2.71e-06 | 1.98e-05 | **0** | 5.30e-06 | 2.04e-05 | 0 | 6.48e-06 | 0 | 100 | 7 |
| DixonPrice | 3.82e+01 | 6.67e-01 | 9.24e+00 | 1.12e+02 | **1.23e+00** | 4.29e+01 | 1.47e+02 | **1.85e+00** | 2.57e+02 | 1.17e+02 | 1.47e+00 | 7.10e+02 | 0 | 0 | 0 |
| Griewank | 8.65e-01 | 0 | 6.86e-01 | 1.04e+00 | **7.40e-03** | 9.32e-01 | 1.03e+00 | **1.18e-02** | 9.12e-01 | 7.28e-02 | 1.73e-02 | 1.07e-01 | 0 | 7 | 0 |
| Rastrigin | 6.34e+01 | 4.08e+01 | 2.70e+01 | 1.48e+02 | 6.67e+01 | 5.56e+01 | 1.47e+02 | 6.33e+01 | 7.75e+01 | 5.16e+01 | 1.41e+01 | 5.27e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.33e+03 | 1.38e+01 | 2.18e+02 | 1.06e+04 | **8.06e+01** | 7.65e+03 | 1.48e+04 | **7.70e+01** | 1.27e+04 | 1.29e+04 | 5.05e+01 | 1.62e+04 | 0 | 0 | 0 |
| Salomon | 1.60e+00 | 3.00e-01 | 1.00e+00 | 2.10e+00 | **6.00e-01** | 1.90e+00 | 2.16e+00 | **5.73e-01** | 1.97e+00 | 4.00e-01 | 1.75e-01 | 6.49e-01 | 0 | 0 | 0 |
| Sphere | 5.43e+01 | 2.48e-07 | 6.60e+00 | 3.03e+02 | **1.54e-06** | 8.28e+01 | 3.15e+02 | **1.92e-06** | 1.53e+02 | 1.98e+02 | 1.52e-06 | 1.60e+02 | 0 | 0 | 0 |
| Zacharov | 4.80e+00 | 1.69e+00 | 1.59e+00 | 8.44e+00 | 1.43e+01 | **4.00e+00** | 8.92e+00 | 1.26e+01 | **4.87e+00** | 3.48e+00 | 6.10e+00 | 3.55e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 6.01e+00 | 3.68e+00 | 4.20e+00 | 6.63e+00 | 5.71e+00 | 5.76e+00 | 7.22e+00 | 6.18e+00 | 6.02e+00 | 1.21e+00 | 1.79e+00 | 1.43e+00 | 0 | 0 | 0 |
| Alpine01 | 6.02e+00 | 1.78e-01 | 2.17e+00 | 1.10e+01 | **1.65e+00** | 4.48e+00 | 1.54e+01 | **1.53e+00** | 5.09e+00 | 1.06e+01 | 1.04e+00 | 2.96e+00 | 0 | 0 | 0 |
| ChungReynolds | 4.16e+05 | 3.01e-02 | 9.81e+04 | 8.52e+05 | **3.82e-01** | 6.55e+05 | 2.39e+06 | **1.53e+03** | 1.59e+06 | 2.99e+06 | 5.89e+03 | 1.94e+06 | 0 | 0 | 0 |
| Csendes | 2.07e-05 | 1.18e-07 | 2.33e-06 | 8.97e-05 | **5.94e-07** | 1.82e-05 | 1.56e-04 | **5.49e-07** | 3.60e-05 | 1.76e-04 | 3.47e-07 | 3.62e-05 | 0 | 0 | 0 |
| DixonPrice | 8.36e+02 | 1.16e+01 | 8.46e+02 | 3.23e+03 | **2.48e+01** | 2.18e+03 | 3.64e+03 | **2.82e+01** | 2.57e+03 | 2.15e+03 | 1.37e+01 | 1.76e+03 | 0 | 0 | 0 |
| Griewank | 1.10e+00 | 3.15e-03 | 8.23e-01 | 1.22e+00 | **5.17e-02** | 1.18e+00 | 1.24e+00 | **1.35e-01** | 1.14e+00 | 1.22e-01 | 2.28e-01 | 1.66e-01 | 0 | 0 | 0 |
| Rastrigin | 1.76e+02 | 1.15e+02 | 7.13e+01 | 2.82e+02 | 1.65e+02 | **1.35e+02** | 2.96e+02 | 1.68e+02 | **1.33e+02** | 7.87e+01 | 2.88e+01 | 2.57e+01 | 0 | 0 | 0 |
| Rosenbrock | 5.24e+04 | 2.19e+02 | 1.90e+04 | 1.74e+05 | **4.69e+02** | 1.46e+05 | 2.68e+05 | **7.00e+02** | 1.39e+05 | 2.58e+05 | 6.26e+02 | 9.34e+04 | 0 | 0 | 0 |
| Salomon | 2.80e+00 | 8.00e-01 | 2.00e+00 | 3.81e+00 | **1.90e+00** | 3.10e+00 | 4.02e+00 | **2.26e+00** | 3.33e+00 | 8.43e-01 | 1.25e+00 | 9.91e-01 | 0 | 0 | 0 |
| Sphere | 4.52e+02 | 5.65e-02 | 2.47e+02 | 8.55e+02 | **1.50e+00** | 6.36e+02 | 1.06e+03 | **8.90e+00** | 9.93e+02 | 5.65e+02 | 1.88e+01 | 7.33e+02 | 0 | 0 | 0 |
| Zacharov | 5.16e+01 | 8.70e+01 | 2.50e+01 | 7.53e+01 | 1.56e+02 | **4.86e+01** | 7.56e+01 | 1.62e+02 | **5.10e+01** | 1.50e+01 | 4.81e+01 | 1.62e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 9.03e+00 | 1.18e+01 | 6.98e+00 | 1.02e+01 | 1.53e+01 | 9.87e+00 | 1.02e+01 | 1.56e+01 | 9.55e+00 | 8.87e-01 | 2.20e+00 | 1.55e+00 | 0 | 0 | 0 |
| Alpine01 | 2.05e+01 | 3.52e+00 | 9.50e+00 | 2.99e+01 | **8.81e+00** | 1.51e+01 | 3.44e+01 | **8.62e+00** | 1.48e+01 | 1.10e+01 | 2.85e+00 | 2.55e+00 | 0 | 0 | 0 |
| ChungReynolds | 5.85e+06 | 2.53e+03 | 4.39e+06 | 1.61e+07 | **2.37e+05** | 1.88e+07 | 2.01e+07 | **1.16e+06** | 1.96e+07 | 1.30e+07 | 2.10e+06 | 1.14e+07 | 0 | 0 | 0 |
| Csendes | 9.23e-04 | 3.04e-06 | 6.37e-04 | 2.46e-03 | **4.59e-05** | 2.27e-03 | 3.95e-03 | **7.62e-05** | 3.13e-03 | 2.97e-03 | 9.41e-05 | 2.61e-03 | 0 | 0 | 0 |
| DixonPrice | 1.38e+04 | 4.48e+02 | 3.26e+03 | 3.49e+04 | **1.09e+03** | 1.72e+04 | 4.27e+04 | **1.87e+03** | 3.75e+04 | 2.46e+04 | 1.73e+03 | 4.03e+04 | 0 | 0 | 0 |
| Griewank | 1.52e+00 | 1.04e+00 | 1.48e+00 | 2.21e+00 | **1.16e+00** | 1.83e+00 | 2.19e+00 | **1.19e+00** | 1.91e+00 | 3.62e-01 | 1.48e-01 | 3.78e-01 | 0 | 0 | 0 |
| Rastrigin | 4.00e+02 | 2.55e+02 | 1.98e+02 | 4.99e+02 | 2.94e+02 | **2.76e+02** | 5.48e+02 | 3.01e+02 | **2.70e+02** | 1.29e+02 | 3.29e+01 | 3.65e+01 | 0 | 0 | 0 |
| Rosenbrock | 6.77e+05 | 1.76e+04 | 1.96e+05 | 1.57e+06 | **6.19e+04** | 1.40e+06 | 1.77e+06 | **1.23e+05** | 1.47e+06 | 8.71e+05 | 1.73e+05 | 1.14e+06 | 0 | 0 | 0 |
| Salomon | 5.90e+00 | 4.50e+00 | 3.80e+00 | 7.80e+00 | 7.40e+00 | 7.60e+00 | 7.84e+00 | 7.51e+00 | 7.29e+00 | 1.42e+00 | 1.39e+00 | 1.45e+00 | 0 | 0 | 0 |
| Sphere | 2.34e+03 | 2.77e+02 | 1.09e+03 | 4.13e+03 | **7.54e+02** | 3.42e+03 | 4.23e+03 | **9.12e+02** | 3.32e+03 | 1.61e+03 | 6.29e+02 | 1.51e+03 | 0 | 0 | 0 |
| Zacharov | 3.36e+02 | 4.90e+02 | 2.48e+02 | 4.63e+02 | 7.32e+02 | **3.76e+02** | 4.49e+02 | 7.33e+02 | **3.74e+02** | 8.40e+01 | 1.43e+02 | 8.26e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.14e+01 | 1.75e+01 | 1.08e+01 | 1.25e+01 | 1.89e+01 | 1.28e+01 | 1.26e+01 | 1.89e+01 | 1.32e+01 | 8.92e-01 | 5.80e-01 | 1.84e+00 | 0 | 0 | 0 |
| Alpine01 | 4.50e+01 | 1.98e+01 | 2.88e+01 | 7.29e+01 | **3.25e+01** | 4.27e+01 | 7.64e+01 | **3.29e+01** | 4.41e+01 | 2.26e+01 | 7.32e+00 | 1.03e+01 | 0 | 0 | 0 |
| ChungReynolds | 6.42e+07 | 1.19e+07 | 7.98e+07 | 1.80e+08 | **5.85e+07** | 1.22e+08 | 1.96e+08 | **6.10e+07** | 1.53e+08 | 1.16e+08 | 3.46e+07 | 7.91e+07 | 0 | 0 | 0 |
| Csendes | 1.22e-02 | 2.00e-03 | 9.33e-03 | 3.41e-02 | **6.61e-03** | 4.33e-02 | 3.56e-02 | **1.11e-02** | 4.15e-02 | 1.65e-02 | 1.18e-02 | 2.20e-02 | 0 | 0 | 0 |
| DixonPrice | 1.16e+05 | 2.77e+04 | 7.66e+04 | 2.17e+05 | **8.50e+04** | 3.15e+05 | 2.56e+05 | **9.75e+04** | 3.43e+05 | 1.55e+05 | 5.49e+04 | 1.95e+05 | 0 | 0 | 0 |
| Griewank | 3.14e+00 | 2.14e+00 | 2.49e+00 | 4.79e+00 | 3.62e+00 | 3.64e+00 | 4.57e+00 | 3.44e+00 | 3.83e+00 | 9.55e-01 | 8.71e-01 | 8.24e-01 | 0 | 0 | 0 |
| Rastrigin | 7.48e+02 | 4.89e+02 | 4.85e+02 | 8.56e+02 | 6.59e+02 | 5.65e+02 | 9.28e+02 | 6.46e+02 | 5.75e+02 | 1.70e+02 | 7.14e+01 | 6.17e+01 | 0 | 0 | 0 |
| Rosenbrock | 4.58e+06 | 1.47e+06 | 2.67e+06 | 6.87e+06 | 3.09e+06 | 7.22e+06 | 9.11e+06 | 3.85e+06 | 7.49e+06 | 4.26e+06 | 2.68e+06 | 3.55e+06 | 0 | 0 | 0 |
| Salomon | 1.14e+01 | 1.24e+01 | 1.00e+01 | 1.32e+01 | 1.46e+01 | 1.35e+01 | 1.34e+01 | 1.54e+01 | 1.35e+01 | 1.27e+00 | 2.23e+00 | 2.08e+00 | 0 | 0 | 0 |
| Sphere | 8.03e+03 | 3.17e+03 | 6.47e+03 | 1.28e+04 | **6.67e+03** | 1.46e+04 | 1.41e+04 | **8.12e+03** | 1.44e+04 | 3.29e+03 | 4.72e+03 | 3.94e+03 | 0 | 0 | 0 |
| Zacharov | 1.00e+03 | 1.12e+03 | 8.80e+02 | 1.24e+03 | 1.64e+03 | **1.04e+03** | 1.26e+03 | 1.63e+03 | **1.06e+03** | 1.56e+02 | 2.23e+02 | 1.15e+02 | 0 | 0 | 0 |

**Table A5. Shifted functions, profile 200 × 250.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 3.91e-01 | 0 | 5.95e-02 | 1.76e+00 | **0** | 1.20e+00 | 1.53e+00 | **0** | 8.90e-01 | 5.78e-01 | 0 | 6.75e-01 | 0 | 100 | 0 |
| Alpine01 | 1.48e-02 | 0 | 2.83e-03 | 5.59e-02 | 0 | 8.48e-03 | 1.43e-01 | 1.31e-01 | 6.24e-02 | 2.01e-01 | 3.23e-01 | 1.02e-01 | 0 | 80 | 0 |
| ChungReynolds | 9.45e-01 | 0 | 2.39e-04 | 4.01e+00 | **0** | 1.97e-01 | 5.20e+01 | **0** | 3.11e+01 | 8.13e+01 | 0 | 7.04e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 2.52e-08 | 0 | 0 | 5.83e-08 | 0 | 1.46e-08 | 67 | 100 | 80 |
| DixonPrice | 6.84e-01 | 6.67e-01 | 6.67e-01 | 7.67e-01 | **6.67e-01** | 6.68e-01 | 7.66e-01 | **6.67e-01** | 6.69e-01 | 5.65e-02 | 0 | 3.13e-03 | 0 | 0 | 0 |
| Griewank | 4.15e-01 | 1.72e-02 | 2.49e-01 | 6.40e-01 | **9.10e-02** | 4.92e-01 | 6.66e-01 | **8.77e-02** | 4.76e-01 | 1.47e-01 | 4.85e-02 | 1.37e-01 | 0 | 0 | 0 |
| Rastrigin | 1.65e+01 | 1.99e+00 | 3.05e+00 | 2.35e+01 | **4.97e+00** | 9.98e+00 | 2.38e+01 | **5.12e+00** | 1.41e+01 | 5.00e+00 | 2.01e+00 | 1.02e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.32e+01 | 8.45e-01 | 7.91e+00 | 1.80e+01 | **3.50e+00** | 1.35e+01 | 5.15e+01 | **3.66e+00** | 3.04e+01 | 5.45e+01 | 1.77e+00 | 3.77e+01 | 0 | 0 | 0 |
| Salomon | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.00e-01 | **9.99e-02** | 2.00e-01 | 2.94e-01 | **1.40e-01** | 2.33e-01 | 9.01e-02 | 5.07e-02 | 1.91e-01 | 0 | 0 | 0 |
| Sphere | 5.32e-01 | 0 | 5.50e-03 | 9.14e-01 | **0** | 1.43e-02 | 1.00e+00 | **0** | 1.59e-02 | 3.01e-01 | 0 | 9.49e-03 | 0 | 100 | 0 |
| Zacharov | 1.31e-02 | 0 | 5.80e-04 | 5.22e-02 | **0** | 9.62e-03 | 9.35e-02 | **0** | 1.86e-02 | 1.42e-01 | 0 | 2.34e-02 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 2.29e+00 | 0 | 1.73e-01 | 2.88e+00 | **0** | 1.98e+00 | 3.10e+00 | **6.65e-01** | 2.26e+00 | 8.21e-01 | 7.65e-01 | 1.37e+00 | 0 | 53 | 0 |
| Alpine01 | 6.57e-02 | 0 | 3.33e-02 | 8.49e-01 | 0 | 1.03e-01 | 2.22e+00 | 1.38e-01 | 2.00e-01 | 2.98e+00 | 2.04e-01 | 3.06e-01 | 0 | 67 | 0 |
| ChungReynolds | 5.11e+02 | 0 | 1.81e+01 | 3.62e+03 | **0** | 1.13e+03 | 9.23e+03 | **0** | 6.15e+03 | 1.31e+04 | 0 | 1.20e+04 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 3.37e-08 | 0 | 0 | 9.79e-08 | 0 | 1.73e-07 | 1.65e-07 | 0 | 6.19e-07 | 27 | 93 | 80 |
| DixonPrice | 3.30e+00 | 6.67e-01 | 1.41e+00 | 1.72e+01 | **6.67e-01** | 1.67e+01 | 5.75e+01 | **6.67e-01** | 6.43e+01 | 8.58e+01 | 9.31e-07 | 8.28e+01 | 0 | 0 | 0 |
| Griewank | 6.87e-01 | 0 | 1.44e-01 | 9.60e-01 | **9.86e-03** | 5.87e-01 | 9.44e-01 | **1.18e-02** | 6.19e-01 | 8.19e-02 | 9.68e-03 | 2.49e-01 | 0 | 20 | 0 |
| Rastrigin | 1.55e+01 | 1.99e+01 | 1.30e+01 | 9.23e+01 | 2.59e+01 | 3.15e+01 | 7.56e+01 | 2.98e+01 | 3.41e+01 | 3.74e+01 | 9.31e+00 | 2.05e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.75e+02 | 3.99e+00 | 7.45e+01 | 2.67e+03 | **1.38e+01** | 1.24e+03 | 5.42e+03 | **2.34e+01** | 1.46e+03 | 1.31e+04 | 2.42e+01 | 1.34e+03 | 0 | 0 | 0 |
| Salomon | 6.00e-01 | 2.00e-01 | 4.00e-01 | 1.00e+00 | **3.00e-01** | 1.30e+00 | 1.15e+00 | **3.33e-01** | 1.27e+00 | 5.25e-01 | 9.00e-02 | 5.21e-01 | 0 | 0 | 0 |
| Sphere | 1.02e+01 | 0 | 3.63e-01 | 2.27e+01 | **0** | 1.09e+00 | 4.57e+01 | **0** | 3.88e+01 | 4.83e+01 | 0 | 7.99e+01 | 0 | 100 | 0 |
| Zacharov | 4.73e-01 | 1.78e-06 | 8.57e-02 | 1.70e+00 | **2.91e-04** | 1.13e+00 | 1.89e+00 | **2.57e-03** | 1.31e+00 | 1.18e+00 | 6.53e-03 | 1.17e+00 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.17e+00 | 1.16e+00 | 1.69e+00 | 4.78e+00 | 2.58e+00 | 3.33e+00 | 4.65e+00 | 2.75e+00 | 3.40e+00 | 6.95e-01 | 1.14e+00 | 9.02e-01 | 0 | 0 | 0 |
| Alpine01 | 1.09e+00 | 2.90e-07 | 4.94e-01 | 1.81e+00 | **1.15e-05** | 1.63e+00 | 2.21e+00 | **7.64e-02** | 2.65e+00 | 1.13e+00 | 1.76e-01 | 4.16e+00 | 0 | 0 | 0 |
| ChungReynolds | 3.30e+03 | 0 | 3.64e+02 | 1.52e+04 | **0** | 1.88e+04 | 4.91e+04 | **0** | 2.90e+04 | 1.04e+05 | 0 | 3.87e+04 | 0 | 100 | 0 |
| Csendes | 1.62e-07 | 0 | 0 | 6.80e-06 | **3.53e-08** | 2.85e-06 | 3.66e-05 | **3.79e-08** | 1.86e-05 | 9.16e-05 | 4.43e-08 | 2.26e-05 | 0 | 33 | 7 |
| DixonPrice | 1.86e+01 | 5.52e-04 | 1.21e+01 | 1.46e+02 | **6.67e-01** | 1.23e+02 | 2.07e+02 | **9.02e-01** | 1.44e+02 | 2.44e+02 | 6.79e-01 | 1.32e+02 | 0 | 0 | 0 |
| Griewank | 9.71e-01 | 0 | 4.89e-01 | 1.04e+00 | **1.23e-02** | 1.01e+00 | 1.05e+00 | **2.06e-02** | 9.56e-01 | 6.99e-02 | 2.31e-02 | 1.55e-01 | 0 | 40 | 0 |
| Rastrigin | 6.06e+01 | 3.18e+01 | 2.17e+01 | 1.41e+02 | 6.37e+01 | 5.67e+01 | 1.34e+02 | 6.42e+01 | 7.16e+01 | 5.80e+01 | 2.06e+01 | 4.48e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.36e+03 | 1.38e+01 | 8.28e+02 | 9.28e+03 | **7.44e+01** | 3.23e+03 | 1.67e+04 | **6.41e+01** | 1.90e+04 | 1.74e+04 | 3.63e+01 | 4.19e+04 | 0 | 0 | 0 |
| Salomon | 1.60e+00 | 4.00e-01 | 1.20e+00 | 2.20e+00 | **6.00e-01** | 1.80e+00 | 2.18e+00 | **5.60e-01** | 1.94e+00 | 4.44e-01 | 1.35e-01 | 5.76e-01 | 0 | 0 | 0 |
| Sphere | 1.08e+02 | 0 | 6.00e+00 | 2.51e+02 | **0** | 1.49e+02 | 3.12e+02 | **0** | 2.14e+02 | 2.27e+02 | 0 | 2.27e+02 | 0 | 100 | 0 |
| Zacharov | 4.10e+00 | 8.37e-01 | 2.45e+00 | 8.22e+00 | 2.05e+00 | 4.93e+00 | 8.40e+00 | 3.66e+00 | 5.66e+00 | 3.05e+00 | 4.44e+00 | 2.45e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.70e+00 | 3.59e+00 | 4.98e+00 | 7.42e+00 | 7.84e+00 | 7.18e+00 | 7.38e+00 | 7.68e+00 | 7.50e+00 | 1.04e+00 | 3.19e+00 | 1.81e+00 | 0 | 0 | 0 |
| Alpine01 | 4.90e+00 | 1.56e-03 | 2.54e+00 | 1.10e+01 | **1.09e-01** | 5.28e+00 | 1.03e+01 | **6.06e-01** | 6.69e+00 | 3.53e+00 | 9.35e-01 | 3.47e+00 | 0 | 0 | 0 |
| ChungReynolds | 3.04e+05 | 1.35e-08 | 2.35e+05 | 1.38e+06 | **2.27e-06** | 1.29e+06 | 1.96e+06 | **3.06e-04** | 1.45e+06 | 1.68e+06 | 7.81e-04 | 1.18e+06 | 0 | 0 | 0 |
| Csendes | 9.65e-06 | 1.30e-08 | 1.33e-06 | 9.58e-05 | **5.89e-07** | 4.56e-05 | 2.28e-04 | **6.53e-07** | 1.09e-04 | 2.60e-04 | 5.42e-07 | 2.06e-04 | 0 | 0 | 0 |
| DixonPrice | 7.66e+02 | 1.06e+00 | 2.85e+02 | 4.03e+03 | **8.39e+00** | 1.67e+03 | 4.00e+03 | **1.10e+01** | 2.38e+03 | 2.50e+03 | 9.39e+00 | 1.90e+03 | 0 | 0 | 0 |
| Griewank | 1.11e+00 | 3.03e-05 | 7.96e-01 | 1.26e+00 | **4.18e-02** | 1.11e+00 | 1.30e+00 | **6.54e-02** | 1.14e+00 | 1.60e-01 | 7.48e-02 | 2.07e-01 | 0 | 0 | 0 |
| Rastrigin | 1.40e+02 | 1.27e+02 | 8.48e+01 | 2.19e+02 | 1.59e+02 | **1.38e+02** | 2.36e+02 | 1.65e+02 | **1.43e+02** | 7.27e+01 | 2.73e+01 | 7.07e+01 | 0 | 0 | 0 |
| Rosenbrock | 6.68e+04 | 4.42e+01 | 1.27e+04 | 3.40e+05 | **2.11e+02** | 1.01e+05 | 3.54e+05 | **2.15e+02** | 1.17e+05 | 2.46e+05 | 9.39e+01 | 9.74e+04 | 0 | 0 | 0 |
| Salomon | 2.90e+00 | 1.30e+00 | 2.00e+00 | 4.10e+00 | **2.00e+00** | 4.40e+00 | 4.00e+00 | **2.25e+00** | 4.07e+00 | 7.49e-01 | 6.70e-01 | 1.14e+00 | 0 | 0 | 0 |
| Sphere | 7.12e+02 | 2.82e-04 | 1.92e+02 | 1.29e+03 | **4.77e-03** | 6.56e+02 | 1.25e+03 | **2.39e-02** | 7.63e+02 | 4.46e+02 | 4.43e-02 | 4.50e+02 | 0 | 0 | 0 |
| Zacharov | 3.26e+01 | 6.54e+01 | 2.73e+01 | 7.55e+01 | 1.15e+02 | 6.25e+01 | 7.99e+01 | 1.34e+02 | 6.14e+01 | 2.60e+01 | 6.07e+01 | 2.04e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 8.98e+00 | 1.15e+01 | 7.69e+00 | 1.01e+01 | 1.77e+01 | 9.48e+00 | 1.03e+01 | 1.72e+01 | 1.03e+01 | 9.54e-01 | 2.47e+00 | 1.72e+00 | 0 | 0 | 0 |
| Alpine01 | 1.62e+01 | 9.45e-01 | 9.00e+00 | 2.09e+01 | **4.81e+00** | 1.54e+01 | 2.18e+01 | **5.29e+00** | 1.61e+01 | 4.32e+00 | 2.97e+00 | 4.57e+00 | 0 | 0 | 0 |
| ChungReynolds | 9.61e+06 | 5.08e+02 | 4.95e+06 | 2.56e+07 | **5.47e+03** | 1.15e+07 | 3.09e+07 | **8.96e+04** | 1.95e+07 | 1.82e+07 | 2.55e+05 | 1.88e+07 | 0 | 0 | 0 |
| Csendes | 7.11e-04 | 7.58e-07 | 1.24e-03 | 2.98e-03 | **2.38e-06** | 2.34e-03 | 6.28e-03 | **7.91e-06** | 4.29e-03 | 1.07e-02 | 2.00e-05 | 4.43e-03 | 0 | 0 | 0 |
| DixonPrice | 1.17e+04 | 7.95e+01 | 5.91e+03 | 4.19e+04 | **3.58e+02** | 2.24e+04 | 4.99e+04 | **7.41e+02** | 2.78e+04 | 3.14e+04 | 1.09e+03 | 1.96e+04 | 0 | 0 | 0 |
| Griewank | 1.39e+00 | 2.01e-01 | 1.50e+00 | 2.09e+00 | **3.95e-01** | 1.91e+00 | 2.19e+00 | **5.47e-01** | 1.91e+00 | 5.75e-01 | 2.92e-01 | 2.95e-01 | 0 | 0 | 0 |
| Rastrigin | 3.01e+02 | 2.34e+02 | 2.01e+02 | 3.76e+02 | 3.17e+02 | **2.65e+02** | 4.21e+02 | 3.15e+02 | **2.64e+02** | 1.38e+02 | 5.56e+01 | 3.99e+01 | 0 | 0 | 0 |
| Rosenbrock | 8.17e+05 | 2.34e+03 | 3.62e+05 | 2.65e+06 | **1.24e+04** | 1.96e+06 | 3.22e+06 | **3.29e+04** | 2.18e+06 | 1.92e+06 | 6.21e+04 | 1.88e+06 | 0 | 0 | 0 |
| Salomon | 6.20e+00 | 2.80e+00 | 4.80e+00 | 7.70e+00 | 6.80e+00 | 6.60e+00 | 8.13e+00 | 7.82e+00 | 6.71e+00 | 1.50e+00 | 3.07e+00 | 1.23e+00 | 0 | 0 | 0 |
| Sphere | 1.97e+03 | 1.06e+01 | 1.91e+03 | 3.92e+03 | **9.82e+01** | 3.64e+03 | 4.80e+03 | **1.61e+02** | 3.86e+03 | 2.66e+03 | 2.02e+02 | 1.43e+03 | 0 | 0 | 0 |
| Zacharov | 3.49e+02 | 5.41e+02 | 2.16e+02 | 4.20e+02 | 6.62e+02 | 3.29e+02 | 4.38e+02 | 6.84e+02 | 3.27e+02 | 7.02e+01 | 1.17e+02 | 8.88e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.12e+01 | 1.82e+01 | 1.18e+01 | 1.33e+01 | 1.92e+01 | 1.33e+01 | 1.30e+01 | 1.91e+01 | 1.33e+01 | 1.03e+00 | 4.29e-01 | 9.54e-01 | 0 | 0 | 0 |
| Alpine01 | 4.62e+01 | 1.87e+01 | 3.20e+01 | 6.07e+01 | **2.33e+01** | 4.24e+01 | 6.46e+01 | **2.41e+01** | 4.83e+01 | 1.49e+01 | 4.55e+00 | 2.39e+01 | 0 | 0 | 0 |
| ChungReynolds | 7.65e+07 | 8.00e+05 | 6.74e+07 | 2.47e+08 | **3.82e+07** | 1.43e+08 | 2.43e+08 | **4.68e+07** | 1.71e+08 | 1.09e+08 | 6.22e+07 | 1.01e+08 | 0 | 0 | 0 |
| Csendes | 1.40e-02 | 2.53e-04 | 7.74e-03 | 3.23e-02 | **1.48e-03** | 3.99e-02 | 4.58e-02 | **4.03e-03** | 4.01e-02 | 4.22e-02 | 5.26e-03 | 2.38e-02 | 0 | 0 | 0 |
| DixonPrice | 1.33e+05 | 9.69e+03 | 6.51e+04 | 3.47e+05 | **3.73e+04** | 2.55e+05 | 3.17e+05 | **6.71e+04** | 3.55e+05 | 1.19e+05 | 7.72e+04 | 2.58e+05 | 0 | 0 | 0 |
| Griewank | 3.12e+00 | 1.32e+00 | 3.24e+00 | 4.28e+00 | **2.28e+00** | 4.54e+00 | 4.39e+00 | **2.19e+00** | 4.41e+00 | 9.66e-01 | 4.93e-01 | 8.93e-01 | 0 | 0 | 0 |
| Rastrigin | 6.52e+02 | 5.32e+02 | 4.84e+02 | 7.68e+02 | 6.52e+02 | **5.59e+02** | 7.94e+02 | 6.42e+02 | **5.60e+02** | 1.41e+02 | 6.71e+01 | 4.59e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.85e+06 | 1.30e+05 | 3.03e+06 | 1.14e+07 | **7.09e+05** | 9.13e+06 | 1.11e+07 | **1.84e+06** | 1.27e+07 | 4.83e+06 | 3.11e+06 | 7.88e+06 | 0 | 0 | 0 |
| Salomon | 1.07e+01 | 1.06e+01 | 1.14e+01 | 1.37e+01 | 1.53e+01 | 1.33e+01 | 1.38e+01 | 1.48e+01 | 1.41e+01 | 1.63e+00 | 2.32e+00 | 2.12e+00 | 0 | 0 | 0 |
| Sphere | 8.37e+03 | 1.04e+03 | 7.12e+03 | 1.65e+04 | **3.61e+03** | 1.32e+04 | 1.71e+04 | **4.17e+03** | 1.30e+04 | 5.06e+03 | 2.66e+03 | 4.29e+03 | 0 | 0 | 0 |
| Zacharov | 1.10e+03 | 1.27e+03 | 8.11e+02 | 1.26e+03 | 1.63e+03 | **9.51e+02** | 1.25e+03 | 1.65e+03 | **9.77e+02** | 1.13e+02 | 2.49e+02 | 1.06e+02 | 0 | 0 | 0 |

**Table A6. Shifted functions, profile 250 × 200.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 5.74e-01 | 0 | 6.58e-02 | 1.61e+00 | **0** | 5.59e-01 | 1.76e+00 | **1.10e-01** | 7.29e-01 | 7.53e-01 | 4.25e-01 | 6.14e-01 | 0 | 93 | 0 |
| Alpine01 | 1.55e-02 | 0 | 4.68e-03 | 7.75e-02 | 0 | 3.91e-02 | 8.71e-02 | 2.00e-01 | 8.40e-02 | 8.68e-02 | 4.00e-01 | 8.92e-02 | 0 | 60 | 0 |
| ChungReynolds | 6.38e-01 | 0 | 1.54e-03 | 4.49e+00 | **0** | 4.07e-01 | 1.95e+01 | **0** | 3.10e+01 | 2.59e+01 | 0 | 5.04e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.69e-08 | 1.13e-08 | 0 | 1.24e-07 | 93 | 100 | 80 |
| DixonPrice | 7.09e-01 | 0 | 6.67e-01 | 7.42e-01 | **6.67e-01** | 6.68e-01 | 7.66e-01 | **5.78e-01** | 6.68e-01 | 7.12e-02 | 2.35e-01 | 9.76e-04 | 0 | 13 | 0 |
| Griewank | 5.70e-01 | 1.97e-02 | 1.04e-01 | 6.63e-01 | **6.39e-02** | 4.64e-01 | 6.90e-01 | **5.97e-02** | 4.02e-01 | 1.06e-01 | 2.93e-02 | 1.71e-01 | 0 | 0 | 0 |
| Rastrigin | 9.48e+00 | 2.98e+00 | 2.07e+00 | 2.41e+01 | **6.96e+00** | 1.39e+01 | 2.34e+01 | **6.90e+00** | 1.75e+01 | 6.86e+00 | 2.97e+00 | 1.09e+01 | 0 | 0 | 0 |
| Rosenbrock | 9.75e+00 | 7.78e-01 | 4.98e+00 | 2.67e+01 | **2.47e+00** | 1.03e+01 | 5.80e+01 | **3.55e+00** | 3.25e+01 | 6.31e+01 | 2.45e+00 | 4.77e+01 | 0 | 0 | 0 |
| Salomon | 1.39e-01 | 9.99e-02 | 9.99e-02 | 2.06e-01 | **9.99e-02** | 2.00e-01 | 2.49e-01 | **1.27e-01** | 1.80e-01 | 8.31e-02 | 5.94e-02 | 7.75e-02 | 0 | 0 | 0 |
| Sphere | 3.63e-01 | 0 | 1.64e-03 | 8.27e-01 | **0** | 7.48e-03 | 8.58e-01 | **0** | 8.03e-03 | 3.81e-01 | 0 | 2.91e-03 | 0 | 100 | 0 |
| Zacharov | 5.86e-03 | 0 | 9.78e-04 | 6.28e-02 | **0** | 1.58e-02 | 8.21e-02 | **0** | 2.14e-02 | 9.51e-02 | 0 | 2.22e-02 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 1.65e+00 | 0 | 8.87e-01 | 3.07e+00 | 1.65e+00 | 1.88e+00 | 3.15e+00 | 1.50e+00 | 2.28e+00 | 9.46e-01 | 1.05e+00 | 1.24e+00 | 0 | 20 | 0 |
| Alpine01 | 9.62e-02 | 0 | 4.32e-02 | 5.91e-01 | **0** | 1.67e-01 | 2.27e+00 | **3.20e-02** | 1.35e+00 | 2.94e+00 | 1.24e-01 | 2.63e+00 | 0 | 93 | 0 |
| ChungReynolds | 6.50e+02 | 0 | 3.49e+02 | 3.97e+03 | **0** | 4.65e+03 | 8.72e+03 | **0** | 1.35e+04 | 1.13e+04 | 0 | 2.81e+04 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 1.46e-08 | 0 | 0 | 4.64e-07 | 0 | 6.15e-07 | 1.30e-06 | 0 | 1.23e-06 | 27 | 93 | 60 |
| DixonPrice | 2.12e+00 | 1.85e-07 | 1.16e+00 | 3.10e+01 | **6.67e-01** | 7.13e+00 | 7.21e+01 | **6.49e-01** | 4.48e+01 | 8.82e+01 | 2.06e-01 | 7.23e+01 | 0 | 0 | 0 |
| Griewank | 5.34e-01 | 0 | 1.63e-01 | 9.09e-01 | **2.71e-02** | 5.33e-01 | 9.04e-01 | **2.54e-02** | 5.46e-01 | 1.32e-01 | 1.96e-02 | 3.08e-01 | 0 | 13 | 0 |
| Rastrigin | 1.59e+01 | 1.49e+01 | 1.33e+01 | 4.91e+01 | 3.48e+01 | 2.68e+01 | 5.84e+01 | 3.50e+01 | 3.31e+01 | 3.07e+01 | 1.08e+01 | 2.07e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.73e+02 | 5.11e-01 | 6.20e+01 | 1.69e+03 | **1.37e+01** | 4.99e+02 | 4.37e+03 | **2.02e+01** | 9.84e+02 | 8.91e+03 | 1.98e+01 | 1.15e+03 | 0 | 0 | 0 |
| Salomon | 5.00e-01 | 2.00e-01 | 4.00e-01 | 8.99e-01 | **4.00e-01** | 9.00e-01 | 9.10e-01 | **3.80e-01** | 9.47e-01 | 2.72e-01 | 8.62e-02 | 3.93e-01 | 0 | 0 | 0 |
| Sphere | 1.12e+01 | 0 | 1.32e-01 | 4.55e+01 | **0** | 5.43e-01 | 8.03e+01 | **0** | 2.63e+01 | 9.39e+01 | 0 | 6.79e+01 | 0 | 100 | 0 |
| Zacharov | 3.67e-01 | 1.58e-06 | 2.57e-01 | 2.30e+00 | **3.67e-05** | 1.36e+00 | 3.06e+00 | **1.05e-03** | 2.25e+00 | 3.02e+00 | 2.18e-03 | 2.88e+00 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.29e+00 | 1.34e+00 | 2.62e+00 | 4.39e+00 | 2.66e+00 | 3.71e+00 | 4.32e+00 | 3.18e+00 | 3.75e+00 | 7.29e-01 | 1.88e+00 | 8.80e-01 | 0 | 0 | 0 |
| Alpine01 | 5.45e-01 | 0 | 3.43e-01 | 1.85e+00 | **1.24e-07** | 9.01e-01 | 2.48e+00 | **2.63e-01** | 1.20e+00 | 2.61e+00 | 7.19e-01 | 8.06e-01 | 0 | 13 | 0 |
| ChungReynolds | 5.26e+03 | 0 | 6.06e+02 | 4.02e+04 | **0** | 1.28e+04 | 4.48e+04 | **0** | 7.37e+04 | 3.52e+04 | 0 | 1.80e+05 | 0 | 100 | 0 |
| Csendes | 2.35e-07 | 0 | 0 | 3.45e-06 | **8.98e-08** | 2.12e-06 | 1.54e-05 | **1.01e-07** | 1.86e-05 | 2.27e-05 | 1.32e-07 | 2.61e-05 | 0 | 33 | 7 |
| DixonPrice | 2.16e+01 | 5.99e-05 | 4.17e+00 | 1.43e+02 | **6.67e-01** | 6.64e+01 | 3.02e+02 | **6.82e-01** | 8.25e+01 | 6.21e+02 | 2.27e-01 | 8.12e+01 | 0 | 0 | 0 |
| Griewank | 9.24e-01 | 0 | 6.20e-01 | 1.03e+00 | **9.86e-03** | 9.76e-01 | 1.01e+00 | **2.17e-02** | 9.25e-01 | 4.34e-02 | 2.97e-02 | 1.39e-01 | 0 | 47 | 0 |
| Rastrigin | 6.23e+01 | 2.89e+01 | 3.99e+01 | 1.11e+02 | 6.87e+01 | 5.87e+01 | 1.23e+02 | 6.75e+01 | 6.81e+01 | 5.09e+01 | 2.06e+01 | 4.18e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.82e+03 | 4.05e+00 | 4.39e+02 | 1.95e+04 | **7.57e+01** | 6.34e+03 | 2.52e+04 | **5.51e+01** | 1.75e+04 | 1.94e+04 | 4.01e+01 | 2.46e+04 | 0 | 0 | 0 |
| Salomon | 1.40e+00 | 5.00e-01 | 9.00e-01 | 2.30e+00 | **6.00e-01** | 1.90e+00 | 2.25e+00 | **8.13e-01** | 2.04e+00 | 3.20e-01 | 6.72e-01 | 6.78e-01 | 0 | 0 | 0 |
| Sphere | 4.35e+01 | 0 | 4.11e+00 | 2.98e+02 | **0** | 2.39e+02 | 3.18e+02 | **0** | 2.77e+02 | 2.34e+02 | 0 | 2.63e+02 | 0 | 100 | 0 |
| Zacharov | 3.28e+00 | 1.09e-01 | 2.52e+00 | 1.05e+01 | **1.39e+00** | 7.59e+00 | 9.32e+00 | **2.40e+00** | 9.48e+00 | 3.54e+00 | 2.94e+00 | 1.09e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.87e+00 | 3.89e+00 | 4.34e+00 | 7.34e+00 | 8.21e+00 | 6.27e+00 | 7.59e+00 | 9.13e+00 | 6.55e+00 | 1.31e+00 | 3.99e+00 | 1.74e+00 | 0 | 0 | 0 |
| Alpine01 | 3.23e+00 | 1.70e-03 | 2.64e+00 | 9.34e+00 | **1.94e-01** | 6.07e+00 | 1.13e+01 | **5.51e-01** | 5.84e+00 | 9.80e+00 | 6.46e-01 | 1.91e+00 | 0 | 0 | 0 |
| ChungReynolds | 7.45e+04 | 0 | 3.09e+05 | 1.44e+06 | **8.38e-08** | 1.53e+06 | 1.73e+06 | **1.95e-06** | 2.64e+06 | 1.28e+06 | 6.25e-06 | 3.20e+06 | 0 | 40 | 0 |
| Csendes | 2.95e-05 | 1.59e-07 | 1.05e-06 | 8.62e-05 | **1.06e-06** | 5.70e-05 | 1.94e-04 | **8.85e-07** | 1.71e-04 | 1.94e-04 | 5.45e-07 | 2.34e-04 | 0 | 0 | 0 |
| DixonPrice | 1.48e+03 | 1.97e+00 | 4.46e+02 | 5.04e+03 | **5.95e+00** | 1.98e+03 | 4.93e+03 | **7.55e+00** | 2.59e+03 | 2.07e+03 | 4.46e+00 | 1.94e+03 | 0 | 0 | 0 |
| Griewank | 1.09e+00 | 4.15e-07 | 9.65e-01 | 1.28e+00 | **7.86e-02** | 1.14e+00 | 1.30e+00 | **9.20e-02** | 1.26e+00 | 1.83e-01 | 8.95e-02 | 2.40e-01 | 0 | 0 | 0 |
| Rastrigin | 1.52e+02 | 1.03e+02 | 9.51e+01 | 2.17e+02 | 1.71e+02 | **1.35e+02** | 2.60e+02 | 1.63e+02 | **1.37e+02** | 1.03e+02 | 3.47e+01 | 3.10e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.50e+04 | 8.56e+01 | 2.48e+04 | 2.13e+05 | **2.36e+02** | 2.33e+05 | 3.56e+05 | **2.62e+02** | 2.13e+05 | 3.18e+05 | 1.49e+02 | 1.27e+05 | 0 | 0 | 0 |
| Salomon | 2.80e+00 | 9.00e-01 | 2.80e+00 | 3.90e+00 | **2.40e+00** | 4.10e+00 | 4.03e+00 | **2.73e+00** | 4.39e+00 | 7.79e-01 | 1.45e+00 | 1.31e+00 | 0 | 0 | 0 |
| Sphere | 4.13e+02 | 3.96e-06 | 2.75e+02 | 1.07e+03 | **6.61e-05** | 9.53e+02 | 1.27e+03 | **7.40e-01** | 9.73e+02 | 6.86e+02 | 2.86e+00 | 5.82e+02 | 0 | 0 | 0 |
| Zacharov | 3.90e+01 | 7.06e+01 | 1.60e+01 | 7.69e+01 | 1.11e+02 | 4.85e+01 | 7.38e+01 | 1.37e+02 | 5.12e+01 | 1.92e+01 | 5.75e+01 | 2.37e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 8.78e+00 | 1.30e+01 | 7.20e+00 | 1.06e+01 | 1.80e+01 | 1.16e+01 | 1.06e+01 | 1.71e+01 | 1.12e+01 | 1.13e+00 | 2.05e+00 | 1.91e+00 | 0 | 0 | 0 |
| Alpine01 | 1.66e+01 | 1.00e+00 | 6.85e+00 | 2.47e+01 | **3.28e+00** | 1.54e+01 | 2.75e+01 | **3.80e+00** | 1.72e+01 | 8.28e+00 | 2.26e+00 | 6.82e+00 | 0 | 0 | 0 |
| ChungReynolds | 5.87e+06 | 3.69e+00 | 8.90e+06 | 2.77e+07 | **1.69e+02** | 2.69e+07 | 2.80e+07 | **1.50e+05** | 3.13e+07 | 1.38e+07 | 5.14e+05 | 2.11e+07 | 0 | 0 | 0 |
| Csendes | 1.60e-03 | 5.37e-07 | 6.45e-05 | 3.40e-03 | **1.48e-06** | 1.31e-03 | 7.26e-03 | **1.50e-06** | 2.15e-03 | 1.03e-02 | 7.38e-07 | 1.96e-03 | 0 | 0 | 0 |
| DixonPrice | 1.10e+04 | 5.31e+01 | 4.26e+03 | 3.94e+04 | **1.85e+02** | 2.83e+04 | 5.25e+04 | **2.18e+02** | 3.63e+04 | 3.91e+04 | 1.29e+02 | 3.72e+04 | 0 | 0 | 0 |
| Griewank | 1.56e+00 | 8.33e-02 | 1.33e+00 | 2.27e+00 | **3.83e-01** | 2.21e+00 | 2.21e+00 | **5.31e-01** | 2.24e+00 | 4.13e-01 | 3.72e-01 | 4.41e-01 | 0 | 0 | 0 |
| Rastrigin | 2.82e+02 | 2.33e+02 | 2.17e+02 | 3.73e+02 | 3.40e+02 | **2.79e+02** | 4.32e+02 | 3.27e+02 | **2.83e+02** | 1.42e+02 | 4.82e+01 | 3.99e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.87e+05 | 8.72e+02 | 5.55e+05 | 2.31e+06 | **3.08e+03** | 2.21e+06 | 2.34e+06 | **3.87e+04** | 2.52e+06 | 1.05e+06 | 1.12e+05 | 1.56e+06 | 0 | 0 | 0 |
| Salomon | 6.60e+00 | 4.00e+00 | 5.60e+00 | 8.10e+00 | 7.20e+00 | 6.90e+00 | 8.14e+00 | 7.27e+00 | 7.41e+00 | 7.78e-01 | 2.19e+00 | 1.73e+00 | 0 | 0 | 0 |
| Sphere | 2.05e+03 | 1.24e+00 | 1.22e+03 | 4.71e+03 | **1.84e+01** | 4.43e+03 | 5.12e+03 | **1.89e+02** | 4.85e+03 | 2.44e+03 | 4.08e+02 | 2.85e+03 | 0 | 0 | 0 |
| Zacharov | 3.27e+02 | 4.95e+02 | 2.32e+02 | 4.39e+02 | 6.74e+02 | **3.51e+02** | 4.56e+02 | 6.99e+02 | **3.62e+02** | 6.84e+01 | 1.27e+02 | 7.32e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.18e+01 | 1.85e+01 | 1.10e+01 | 1.32e+01 | 1.91e+01 | 1.36e+01 | 1.33e+01 | 1.91e+01 | 1.34e+01 | 8.10e-01 | 2.74e-01 | 1.18e+00 | 0 | 0 | 0 |
| Alpine01 | 4.79e+01 | 1.20e+01 | 2.95e+01 | 6.34e+01 | **1.90e+01** | 4.61e+01 | 6.44e+01 | **1.93e+01** | 4.44e+01 | 9.71e+00 | 4.75e+00 | 8.46e+00 | 0 | 0 | 0 |
| ChungReynolds | 7.91e+07 | 1.32e+05 | 6.10e+07 | 2.25e+08 | **3.93e+06** | 2.20e+08 | 2.79e+08 | **1.66e+07** | 2.31e+08 | 1.62e+08 | 2.65e+07 | 9.44e+07 | 0 | 0 | 0 |
| Csendes | 1.43e-02 | 1.46e-04 | 1.52e-02 | 3.31e-02 | **5.62e-04** | 2.96e-02 | 5.15e-02 | **5.94e-04** | 5.90e-02 | 5.19e-02 | 4.73e-04 | 7.22e-02 | 0 | 0 | 0 |
| DixonPrice | 8.26e+04 | 4.42e+03 | 1.40e+05 | 3.79e+05 | **2.66e+04** | 2.68e+05 | 4.28e+05 | **9.88e+04** | 3.29e+05 | 2.77e+05 | 2.29e+05 | 1.95e+05 | 0 | 0 | 0 |
| Griewank | 3.19e+00 | 1.15e+00 | 2.47e+00 | 4.93e+00 | **1.66e+00** | 5.19e+00 | 4.83e+00 | **2.06e+00** | 4.96e+00 | 9.62e-01 | 1.27e+00 | 1.38e+00 | 0 | 0 | 0 |
| Rastrigin | 6.42e+02 | 5.35e+02 | 5.07e+02 | 7.87e+02 | 6.60e+02 | **5.85e+02** | 8.14e+02 | 6.49e+02 | **5.83e+02** | 1.54e+02 | 5.88e+01 | 4.68e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.38e+06 | 2.01e+05 | 4.45e+06 | 1.11e+07 | **8.03e+05** | 9.85e+06 | 1.24e+07 | **1.64e+06** | 1.33e+07 | 6.57e+06 | 2.37e+06 | 7.88e+06 | 0 | 0 | 0 |
| Salomon | 1.09e+01 | 1.05e+01 | 8.70e+00 | 1.38e+01 | 1.60e+01 | 1.37e+01 | 1.38e+01 | 1.61e+01 | 1.36e+01 | 1.36e+00 | 3.37e+00 | 2.07e+00 | 0 | 0 | 0 |
| Sphere | 1.20e+04 | 7.74e+02 | 7.02e+03 | 1.61e+04 | **4.73e+03** | 1.62e+04 | 1.67e+04 | **4.75e+03** | 1.61e+04 | 2.94e+03 | 3.38e+03 | 5.09e+03 | 0 | 0 | 0 |
| Zacharov | 9.14e+02 | 1.14e+03 | 7.87e+02 | 1.28e+03 | 1.54e+03 | **9.76e+02** | 1.29e+03 | 1.53e+03 | **1.01e+03** | 1.44e+02 | 2.18e+02 | 1.50e+02 | 0 | 0 | 0 |

**Table A7. Shifted functions, profile 500 × 100.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 8.57e-01 | 0 | 7.72e-02 | 1.52e+00 | **0** | 1.17e+00 | 1.72e+00 | **7.70e-02** | 1.11e+00 | 7.06e-01 | 2.98e-01 | 1.12e+00 | 0 | 93 | 0 |
| Alpine01 | 1.24e-02 | 0 | 1.50e-03 | 5.35e-02 | **0** | 7.62e-03 | 7.24e-02 | **1.14e-02** | 4.71e-02 | 7.46e-02 | 4.42e-02 | 6.89e-02 | 0 | 93 | 0 |
| ChungReynolds | 1.65e-01 | 0 | 5.14e-06 | 2.33e+00 | **0** | 1.70e+00 | 1.92e+01 | **0** | 5.15e+01 | 2.78e+01 | 0 | 9.95e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 2.96e-08 | 0 | 0 | 1.02e-07 | 0 | 1.60e-08 | 87 | 100 | 73 |
| DixonPrice | 6.76e-01 | 0 | 6.67e-01 | 7.09e-01 | **6.67e-01** | 6.67e-01 | 7.20e-01 | **5.33e-01** | 6.67e-01 | 4.14e-02 | 2.76e-01 | 7.49e-04 | 0 | 20 | 0 |
| Griewank | 2.47e-01 | 2.21e-02 | 1.03e-01 | 6.95e-01 | **5.65e-02** | 3.95e-01 | 6.24e-01 | **5.84e-02** | 3.89e-01 | 2.01e-01 | 3.00e-02 | 2.52e-01 | 0 | 0 | 0 |
| Rastrigin | 8.30e+00 | 2.98e+00 | 4.98e+00 | 2.31e+01 | 6.96e+00 | 1.38e+01 | 2.25e+01 | 8.95e+00 | 1.33e+01 | 5.78e+00 | 5.38e+00 | 6.91e+00 | 0 | 0 | 0 |
| Rosenbrock | 9.74e+00 | 1.38e-01 | 9.17e+00 | 2.19e+01 | **1.07e+00** | 6.02e+01 | 5.41e+01 | **9.14e+00** | 6.43e+01 | 6.59e+01 | 2.63e+01 | 5.51e+01 | 0 | 0 | 0 |
| Salomon | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.00e-01 | 9.99e-02 | 9.99e-02 | 3.27e-01 | 1.47e-01 | 1.53e-01 | 1.28e-01 | 5.16e-02 | 6.40e-02 | 0 | 0 | 0 |
| Sphere | 1.50e-01 | 0 | 1.29e-03 | 3.26e-01 | **0** | 5.05e-03 | 3.55e-01 | **0** | 4.79e-03 | 1.53e-01 | 0 | 2.15e-03 | 0 | 100 | 0 |
| Zacharov | 1.63e-02 | 0 | 1.58e-03 | 6.72e-02 | **0** | 2.12e-02 | 8.23e-02 | **0** | 1.04e-01 | 6.09e-02 | 0 | 2.66e-01 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 1.68e+00 | 0 | 8.66e-01 | 3.12e+00 | 1.84e+00 | 1.70e+00 | 3.23e+00 | 1.76e+00 | 1.78e+00 | 1.07e+00 | 1.09e+00 | 6.71e-01 | 0 | 20 | 0 |
| Alpine01 | 2.29e-01 | 0 | 3.68e-02 | 7.07e-01 | 0 | 3.10e-01 | 1.50e+00 | 1.33e-01 | 7.43e-01 | 2.07e+00 | 2.20e-01 | 1.21e+00 | 0 | 60 | 0 |
| ChungReynolds | 7.07e+02 | 0 | 1.80e+01 | 2.72e+03 | **0** | 1.87e+03 | 7.13e+03 | **0** | 4.41e+03 | 1.54e+04 | 0 | 7.62e+03 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 2.14e-06 | 0 | 0 | 1.68e-06 | 1.20e-08 | 2.20e-07 | 1.60e-06 | 3.07e-08 | 6.64e-07 | 33 | 80 | 80 |
| DixonPrice | 3.97e+00 | 0 | 2.22e+00 | 1.64e+01 | **6.67e-01** | 7.19e+00 | 4.59e+01 | **5.78e-01** | 6.22e+01 | 6.49e+01 | 2.35e-01 | 9.63e+01 | 0 | 13 | 0 |
| Griewank | 3.84e-01 | 0 | 1.14e-01 | 9.13e-01 | **1.48e-02** | 7.58e-01 | 8.74e-01 | **2.47e-02** | 6.58e-01 | 1.54e-01 | 2.64e-02 | 2.36e-01 | 0 | 27 | 0 |
| Rastrigin | 3.00e+01 | 1.99e+01 | 1.59e+01 | 9.21e+01 | 3.48e+01 | 3.18e+01 | 7.33e+01 | 3.48e+01 | 4.24e+01 | 3.16e+01 | 7.89e+00 | 3.50e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.40e+02 | 7.22e+00 | 8.37e+01 | 2.14e+03 | **1.20e+01** | 1.63e+03 | 1.15e+04 | **1.13e+01** | 2.34e+03 | 2.08e+04 | 2.72e+00 | 3.36e+03 | 0 | 0 | 0 |
| Salomon | 6.00e-01 | 2.00e-01 | 4.00e-01 | 1.40e+00 | **4.00e-01** | 1.00e+00 | 1.39e+00 | **3.80e-01** | 1.12e+00 | 5.77e-01 | 1.15e-01 | 5.70e-01 | 0 | 0 | 0 |
| Sphere | 3.87e+00 | 0 | 1.04e-01 | 4.47e+01 | **0** | 3.93e-01 | 1.07e+02 | **0** | 3.19e+01 | 1.24e+02 | 0 | 7.89e+01 | 0 | 100 | 0 |
| Zacharov | 8.22e-01 | 0 | 6.42e-02 | 1.73e+00 | **7.18e-07** | 9.76e-01 | 2.42e+00 | **2.33e-04** | 1.10e+00 | 1.95e+00 | 8.11e-04 | 6.86e-01 | 0 | 27 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.11e+00 | 1.90e+00 | 2.59e+00 | 4.64e+00 | 3.16e+00 | 4.31e+00 | 4.60e+00 | 4.34e+00 | 4.40e+00 | 8.11e-01 | 2.56e+00 | 1.25e+00 | 0 | 0 | 0 |
| Alpine01 | 5.15e-01 | 0 | 1.51e-01 | 1.97e+00 | **0** | 1.22e+00 | 3.27e+00 | **2.38e-01** | 1.15e+00 | 3.84e+00 | 4.56e-01 | 7.61e-01 | 0 | 60 | 0 |
| ChungReynolds | 5.71e+03 | 0 | 1.17e+03 | 2.34e+04 | **0** | 3.38e+04 | 4.49e+04 | **0** | 1.01e+05 | 4.58e+04 | 0 | 1.85e+05 | 0 | 100 | 0 |
| Csendes | 1.46e-07 | 0 | 0 | 1.24e-05 | 1.43e-07 | 1.83e-06 | 2.91e-05 | 2.51e-07 | 1.31e-05 | 3.01e-05 | 2.54e-07 | 1.66e-05 | 0 | 27 | 7 |
| DixonPrice | 1.65e+01 | 6.67e-01 | 3.56e+00 | 1.47e+02 | **6.67e-01** | 9.12e+01 | 1.78e+02 | **7.14e-01** | 4.10e+02 | 1.48e+02 | 1.84e-01 | 1.11e+03 | 0 | 0 | 0 |
| Griewank | 8.22e-01 | 0 | 7.15e-01 | 1.02e+00 | **3.44e-02** | 9.07e-01 | 9.89e-01 | **3.47e-02** | 9.47e-01 | 7.32e-02 | 3.49e-02 | 1.90e-01 | 0 | 27 | 0 |
| Rastrigin | 5.46e+01 | 4.78e+01 | 4.12e+01 | 1.46e+02 | 8.06e+01 | 6.57e+01 | 1.30e+02 | 8.09e+01 | 6.31e+01 | 4.14e+01 | 2.13e+01 | 1.64e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.07e+03 | 3.79e+00 | 1.46e+02 | 1.57e+04 | **2.30e+01** | 5.02e+03 | 2.31e+04 | **4.92e+01** | 1.06e+04 | 2.46e+04 | 4.61e+01 | 1.50e+04 | 0 | 0 | 0 |
| Salomon | 1.20e+00 | 6.00e-01 | 1.00e+00 | 2.30e+00 | **8.00e-01** | 1.90e+00 | 2.17e+00 | **1.07e+00** | 2.06e+00 | 5.39e-01 | 7.23e-01 | 6.72e-01 | 0 | 0 | 0 |
| Sphere | 2.81e+01 | 0 | 1.25e+01 | 2.88e+02 | **0** | 1.29e+02 | 2.75e+02 | **0** | 1.50e+02 | 2.14e+02 | 0 | 1.16e+02 | 0 | 100 | 0 |
| Zacharov | 8.29e+00 | 5.74e-01 | 3.00e+00 | 1.02e+01 | 1.46e+01 | 5.88e+00 | 1.33e+01 | 1.75e+01 | 7.45e+00 | 7.32e+00 | 1.58e+01 | 4.41e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.26e+00 | 5.49e+00 | 4.13e+00 | 6.79e+00 | 9.30e+00 | 7.79e+00 | 7.19e+00 | 9.43e+00 | 7.23e+00 | 1.45e+00 | 2.08e+00 | 1.72e+00 | 0 | 0 | 0 |
| Alpine01 | 4.04e+00 | 4.22e-05 | 2.33e+00 | 8.22e+00 | **2.55e-03** | 5.43e+00 | 1.20e+01 | **3.06e-01** | 5.63e+00 | 9.89e+00 | 5.62e-01 | 2.26e+00 | 0 | 0 | 0 |
| ChungReynolds | 3.69e+05 | 0 | 5.93e+05 | 1.98e+06 | **0** | 1.38e+06 | 2.33e+06 | **0** | 1.78e+06 | 1.99e+06 | 0 | 1.11e+06 | 0 | 100 | 0 |
| Csendes | 1.29e-05 | 8.91e-08 | 3.68e-06 | 1.12e-04 | **6.34e-07** | 7.16e-05 | 5.79e-04 | **7.16e-07** | 4.62e-04 | 1.04e-03 | 4.11e-07 | 7.29e-04 | 0 | 0 | 0 |
| DixonPrice | 1.90e+03 | 6.68e-01 | 2.03e+03 | 4.07e+03 | **4.39e+00** | 4.63e+03 | 4.25e+03 | **3.82e+00** | 6.13e+03 | 1.84e+03 | 1.99e+00 | 5.16e+03 | 0 | 0 | 0 |
| Griewank | 1.13e+00 | 0 | 9.13e-01 | 1.34e+00 | **1.20e-01** | 1.22e+00 | 1.37e+00 | **1.88e-01** | 1.30e+00 | 2.40e-01 | 2.08e-01 | 2.70e-01 | 0 | 7 | 0 |
| Rastrigin | 1.48e+02 | 1.30e+02 | 1.08e+02 | 3.13e+02 | 1.74e+02 | **1.50e+02** | 2.85e+02 | 1.78e+02 | **1.47e+02** | 9.89e+01 | 3.81e+01 | 2.37e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.30e+05 | 4.57e+01 | 4.87e+03 | 3.19e+05 | **1.44e+02** | 1.96e+05 | 3.53e+05 | **1.86e+02** | 2.55e+05 | 1.72e+05 | 1.61e+02 | 3.10e+05 | 0 | 0 | 0 |
| Salomon | 3.10e+00 | 1.60e+00 | 2.60e+00 | 4.60e+00 | 3.80e+00 | 4.10e+00 | 4.88e+00 | 3.95e+00 | 4.03e+00 | 1.45e+00 | 2.01e+00 | 8.64e-01 | 0 | 0 | 0 |
| Sphere | 4.99e+02 | 0 | 3.73e+02 | 8.78e+02 | **6.54e-08** | 1.00e+03 | 1.07e+03 | **2.70e-07** | 1.06e+03 | 4.31e+02 | 5.72e-07 | 4.78e+02 | 0 | 27 | 0 |
| Zacharov | 5.65e+01 | 8.33e+01 | 2.27e+01 | 7.71e+01 | 2.07e+02 | 7.05e+01 | 8.09e+01 | 2.31e+02 | 7.57e+01 | 1.92e+01 | 1.07e+02 | 3.61e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 9.62e+00 | 1.42e+01 | 9.51e+00 | 1.13e+01 | 1.86e+01 | 1.11e+01 | 1.13e+01 | 1.83e+01 | 1.14e+01 | 1.16e+00 | 1.22e+00 | 1.20e+00 | 0 | 0 | 0 |
| Alpine01 | 1.24e+01 | 1.02e-01 | 1.10e+01 | 2.04e+01 | **1.39e+00** | 1.55e+01 | 2.11e+01 | **1.85e+00** | 1.59e+01 | 4.18e+00 | 1.44e+00 | 3.31e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.85e+07 | 1.82e-02 | 7.98e+06 | 3.49e+07 | **1.66e+00** | 2.66e+07 | 5.36e+07 | **1.39e+05** | 2.98e+07 | 5.60e+07 | 4.66e+05 | 2.14e+07 | 0 | 0 | 0 |
| Csendes | 1.69e-03 | 8.29e-07 | 1.04e-03 | 4.54e-03 | **1.88e-06** | 2.85e-03 | 5.90e-03 | **2.18e-06** | 5.56e-03 | 4.35e-03 | 1.24e-06 | 8.15e-03 | 0 | 0 | 0 |
| DixonPrice | 1.70e+04 | 2.26e+01 | 9.99e+03 | 4.54e+04 | **8.57e+01** | 3.45e+04 | 6.46e+04 | **4.34e+02** | 5.01e+04 | 7.03e+04 | 1.19e+03 | 5.35e+04 | 0 | 0 | 0 |
| Griewank | 1.82e+00 | 1.04e-02 | 1.32e+00 | 2.47e+00 | **3.29e-01** | 1.91e+00 | 2.47e+00 | **4.45e-01** | 2.21e+00 | 5.26e-01 | 3.74e-01 | 6.31e-01 | 0 | 0 | 0 |
| Rastrigin | 2.90e+02 | 2.94e+02 | 2.27e+02 | 3.70e+02 | 3.45e+02 | **2.74e+02** | 4.11e+02 | 3.48e+02 | **2.91e+02** | 1.23e+02 | 4.09e+01 | 8.59e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.52e+06 | 3.26e+02 | 9.68e+05 | 2.87e+06 | **1.45e+03** | 2.49e+06 | 3.84e+06 | **1.81e+04** | 3.78e+06 | 2.45e+06 | 6.23e+04 | 2.73e+06 | 0 | 0 | 0 |
| Salomon | 6.50e+00 | 6.40e+00 | 4.30e+00 | 9.11e+00 | 1.00e+01 | 7.90e+00 | 9.17e+00 | 9.85e+00 | 8.17e+00 | 1.65e+00 | 2.32e+00 | 2.31e+00 | 0 | 0 | 0 |
| Sphere | 2.50e+03 | 1.38e-01 | 2.46e+03 | 5.22e+03 | **7.49e+00** | 6.13e+03 | 5.41e+03 | **3.59e+01** | 6.27e+03 | 2.20e+03 | 5.55e+01 | 3.04e+03 | 0 | 0 | 0 |
| Zacharov | 2.60e+02 | 5.99e+02 | 2.04e+02 | 4.47e+02 | 8.68e+02 | 3.38e+02 | 4.48e+02 | 8.86e+02 | 3.46e+02 | 8.40e+01 | 1.96e+02 | 8.23e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.26e+01 | 1.84e+01 | 1.22e+01 | 1.40e+01 | 1.92e+01 | 1.44e+01 | 1.39e+01 | 1.91e+01 | 1.43e+01 | 8.35e-01 | 4.00e-01 | 9.98e-01 | 0 | 0 | 0 |
| Alpine01 | 4.74e+01 | 5.16e+00 | 3.47e+01 | 6.75e+01 | **1.59e+01** | 4.77e+01 | 6.83e+01 | **1.39e+01** | 5.03e+01 | 1.45e+01 | 5.23e+00 | 1.17e+01 | 0 | 0 | 0 |
| ChungReynolds | 6.03e+07 | 6.20e+03 | 9.94e+07 | 3.02e+08 | **3.04e+06** | 3.29e+08 | 3.40e+08 | **3.57e+07** | 3.46e+08 | 1.62e+08 | 6.19e+07 | 1.63e+08 | 0 | 0 | 0 |
| Csendes | 1.98e-02 | 2.84e-06 | 3.61e-02 | 5.37e-02 | **3.91e-04** | 7.11e-02 | 6.71e-02 | **3.69e-04** | 9.02e-02 | 3.96e-02 | 4.33e-04 | 7.64e-02 | 0 | 0 | 0 |
| DixonPrice | 9.70e+04 | 9.14e+02 | 7.13e+04 | 3.78e+05 | **5.41e+04** | 4.65e+05 | 5.54e+05 | **8.86e+04** | 5.34e+05 | 3.94e+05 | 1.28e+05 | 3.36e+05 | 0 | 0 | 0 |
| Griewank | 3.78e+00 | 1.08e+00 | 4.13e+00 | 5.74e+00 | **1.51e+00** | 5.15e+00 | 5.40e+00 | **1.84e+00** | 5.35e+00 | 1.27e+00 | 7.39e-01 | 1.05e+00 | 0 | 0 | 0 |
| Rastrigin | 6.29e+02 | 5.49e+02 | 5.38e+02 | 7.53e+02 | 6.29e+02 | 5.91e+02 | 8.20e+02 | 6.39e+02 | 6.11e+02 | 2.04e+02 | 5.37e+01 | 5.90e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.26e+06 | 5.01e+04 | 3.98e+06 | 1.42e+07 | **2.38e+05** | 1.21e+07 | 1.64e+07 | **7.57e+05** | 1.51e+07 | 8.44e+06 | 8.85e+05 | 1.06e+07 | 0 | 0 | 0 |
| Salomon | 1.25e+01 | 1.36e+01 | 1.32e+01 | 1.50e+01 | 1.67e+01 | 1.47e+01 | 1.54e+01 | 1.80e+01 | 1.49e+01 | 1.85e+00 | 3.34e+00 | 1.16e+00 | 0 | 0 | 0 |
| Sphere | 1.48e+04 | 4.82e+02 | 1.13e+04 | 2.12e+04 | **3.10e+03** | 1.78e+04 | 2.05e+04 | **2.98e+03** | 1.89e+04 | 3.19e+03 | 1.69e+03 | 4.74e+03 | 0 | 0 | 0 |
| Zacharov | 1.13e+03 | 1.51e+03 | 7.98e+02 | 1.34e+03 | 1.81e+03 | **9.97e+02** | 1.32e+03 | 1.83e+03 | **9.71e+02** | 1.22e+02 | 1.81e+02 | 1.17e+02 | 0 | 0 | 0 |

**Table A8. Shifted functions, profile 1000 × 50.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 2.79e-01 | 0 | 3.55e-02 | 1.28e+00 | 0 | 4.23e-01 | 1.30e+00 | 4.95e-01 | 7.05e-01 | 7.54e-01 | 6.39e-01 | 6.32e-01 | 0 | 60 | 0 |
| Alpine01 | 1.33e-02 | 0 | 2.78e-03 | 1.28e-01 | 0 | 6.32e-02 | 2.16e-01 | 1.69e-01 | 1.11e-01 | 2.31e-01 | 3.82e-01 | 1.49e-01 | 0 | 73 | 0 |
| ChungReynolds | 4.69e-02 | 0 | 1.51e-05 | 3.35e+00 | **0** | 5.35e-02 | 4.30e+01 | **0** | 3.60e+01 | 8.28e+01 | 0 | 7.38e+01 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 6.54e-08 | 0 | 1.04e-07 | 1.69e-07 | 0 | 1.97e-07 | 87 | 100 | 60 |
| DixonPrice | 6.71e-01 | 0 | 6.67e-01 | 7.07e-01 | **6.67e-01** | 6.67e-01 | 4.65e+00 | **5.33e-01** | 6.67e-01 | 1.51e+01 | 2.76e-01 | 1.08e-03 | 0 | 20 | 0 |
| Griewank | 5.48e-01 | 3.20e-02 | 1.36e-01 | 6.93e-01 | **7.87e-02** | 4.77e-01 | 6.86e-01 | **9.07e-02** | 4.01e-01 | 8.46e-02 | 5.34e-02 | 1.94e-01 | 0 | 0 | 0 |
| Rastrigin | 1.24e+01 | 4.97e+00 | 3.98e+00 | 2.15e+01 | 1.09e+01 | 1.31e+01 | 2.20e+01 | 1.11e+01 | 1.32e+01 | 5.48e+00 | 5.74e+00 | 7.11e+00 | 0 | 0 | 0 |
| Rosenbrock | 8.44e+00 | 2.86e-04 | 7.97e+00 | 7.25e+01 | **2.88e-01** | 2.05e+01 | 8.29e+01 | **5.75e+00** | 8.79e+01 | 7.22e+01 | 1.79e+01 | 1.42e+02 | 0 | 0 | 0 |
| Salomon | 1.22e-01 | 9.99e-02 | 9.99e-02 | 2.50e-01 | 2.00e-01 | 2.00e-01 | 3.92e-01 | 2.13e-01 | 4.07e-01 | 3.10e-01 | 6.40e-02 | 3.90e-01 | 0 | 0 | 0 |
| Sphere | 8.17e-02 | 0 | 2.86e-04 | 2.01e-01 | **0** | 1.89e-03 | 2.53e-01 | **0** | 2.04e-03 | 2.01e-01 | 0 | 1.24e-03 | 0 | 100 | 0 |
| Zacharov | 1.50e-02 | 0 | 2.39e-04 | 4.91e-02 | **0** | 1.01e-02 | 8.87e-02 | **0** | 1.86e-02 | 1.35e-01 | 0 | 2.06e-02 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 1.72e+00 | 1.16e+00 | 1.09e+00 | 3.15e+00 | 2.58e+00 | 2.26e+00 | 3.64e+00 | 2.77e+00 | 3.29e+00 | 1.60e+00 | 1.57e+00 | 2.16e+00 | 0 | 0 | 0 |
| Alpine01 | 7.66e-02 | 0 | 1.72e-02 | 9.24e-01 | 7.40e-02 | 4.38e-01 | 2.00e+00 | 4.59e-01 | 5.18e-01 | 2.38e+00 | 8.50e-01 | 4.46e-01 | 0 | 47 | 0 |
| ChungReynolds | 1.93e+02 | 0 | 1.69e+00 | 3.74e+03 | **0** | 2.19e+03 | 1.14e+04 | **0** | 2.77e+04 | 1.45e+04 | 0 | 7.13e+04 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 1.16e-07 | 3.53e-08 | 0 | 4.86e-07 | 1.51e-07 | 6.60e-07 | 1.14e-06 | 2.15e-07 | 1.28e-06 | 33 | 33 | 60 |
| DixonPrice | 4.21e+00 | 6.67e-01 | 1.68e+00 | 5.20e+01 | **6.67e-01** | 2.19e+01 | 6.95e+01 | **6.67e-01** | 9.13e+01 | 5.76e+01 | 0 | 9.72e+01 | 0 | 0 | 0 |
| Griewank | 4.48e-01 | 0 | 4.55e-02 | 9.26e-01 | **1.72e-02** | 7.43e-01 | 8.94e-01 | **2.72e-02** | 6.94e-01 | 1.79e-01 | 2.75e-02 | 2.68e-01 | 0 | 20 | 0 |
| Rastrigin | 2.97e+01 | 1.59e+01 | 2.03e+01 | 8.44e+01 | 3.98e+01 | 3.24e+01 | 7.22e+01 | 3.98e+01 | 3.68e+01 | 2.91e+01 | 1.36e+01 | 1.82e+01 | 0 | 0 | 0 |
| Rosenbrock | 9.99e+01 | 6.21e-02 | 9.53e+01 | 1.16e+03 | **4.47e+00** | 2.67e+03 | 2.03e+03 | **5.97e+00** | 6.25e+03 | 1.81e+03 | 5.02e+00 | 1.12e+04 | 0 | 0 | 0 |
| Salomon | 9.00e-01 | 2.00e-01 | 4.00e-01 | 1.20e+00 | 7.00e-01 | 8.00e-01 | 1.21e+00 | 8.73e-01 | 1.07e+00 | 2.38e-01 | 6.71e-01 | 5.55e-01 | 0 | 0 | 0 |
| Sphere | 7.40e+00 | 0 | 9.65e-02 | 3.19e+01 | **0** | 7.38e-01 | 1.02e+02 | **0** | 6.06e+01 | 1.15e+02 | 0 | 9.19e+01 | 0 | 100 | 0 |
| Zacharov | 1.31e+00 | 0 | 5.16e-02 | 2.91e+00 | **3.01e-05** | 2.01e+00 | 4.13e+00 | **3.69e-02** | 2.55e+00 | 2.67e+00 | 9.86e-02 | 2.01e+00 | 0 | 13 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.63e+00 | 4.30e+00 | 2.39e+00 | 5.63e+00 | 6.40e+00 | 4.10e+00 | 5.45e+00 | 8.52e+00 | 4.32e+00 | 1.09e+00 | 3.80e+00 | 1.43e+00 | 0 | 0 | 0 |
| Alpine01 | 3.01e-01 | 0 | 3.76e-01 | 2.08e+00 | **0** | 1.13e+00 | 3.07e+00 | **4.22e-02** | 1.68e+00 | 3.09e+00 | 1.63e-01 | 1.21e+00 | 0 | 93 | 0 |
| ChungReynolds | 1.39e+04 | 0 | 1.07e+03 | 7.78e+04 | **0** | 3.22e+04 | 3.75e+05 | **0** | 3.37e+05 | 5.36e+05 | 0 | 9.70e+05 | 0 | 100 | 0 |
| Csendes | 1.65e-07 | 0 | 5.01e-07 | 4.11e-06 | **5.22e-07** | 2.97e-05 | 2.86e-05 | **5.81e-07** | 3.31e-05 | 3.41e-05 | 5.81e-07 | 2.62e-05 | 0 | 7 | 0 |
| DixonPrice | 3.37e+01 | 6.67e-01 | 5.50e+00 | 1.33e+02 | **6.67e-01** | 9.00e+01 | 7.00e+02 | **6.91e-01** | 1.24e+03 | 1.39e+03 | 9.52e-02 | 2.51e+03 | 0 | 0 | 0 |
| Griewank | 9.15e-01 | 0 | 6.26e-01 | 1.03e+00 | **1.48e-02** | 9.77e-01 | 1.02e+00 | **4.04e-02** | 9.99e-01 | 5.62e-02 | 5.89e-02 | 1.72e-01 | 0 | 20 | 0 |
| Rastrigin | 5.17e+01 | 4.08e+01 | 5.10e+01 | 1.55e+02 | 7.76e+01 | 6.85e+01 | 1.46e+02 | 8.66e+01 | 7.32e+01 | 5.56e+01 | 2.85e+01 | 1.99e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.34e+03 | 4.42e+00 | 3.03e+02 | 1.95e+04 | **2.22e+01** | 6.77e+03 | 6.46e+04 | **3.81e+01** | 3.35e+04 | 9.20e+04 | 3.21e+01 | 5.20e+04 | 0 | 0 | 0 |
| Salomon | 1.60e+00 | 1.00e+00 | 9.00e-01 | 2.40e+00 | 1.90e+00 | 2.10e+00 | 2.40e+00 | 2.70e+00 | 2.29e+00 | 4.55e-01 | 1.51e+00 | 9.97e-01 | 0 | 0 | 0 |
| Sphere | 5.67e+01 | 0 | 2.43e+01 | 2.16e+02 | **0** | 1.88e+02 | 3.41e+02 | **0** | 2.72e+02 | 2.71e+02 | 0 | 2.74e+02 | 0 | 100 | 0 |
| Zacharov | 3.69e+00 | 9.33e-01 | 4.22e+00 | 8.71e+00 | 9.96e+00 | 1.07e+01 | 1.27e+01 | 1.56e+01 | 1.46e+01 | 8.45e+00 | 1.68e+01 | 9.64e+00 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 4.79e+00 | 8.77e+00 | 5.65e+00 | 9.03e+00 | 1.73e+01 | 8.58e+00 | 8.51e+00 | 1.64e+01 | 8.96e+00 | 1.89e+00 | 3.11e+00 | 2.12e+00 | 0 | 0 | 0 |
| Alpine01 | 6.19e+00 | 5.92e-07 | 1.77e+00 | 7.53e+00 | **8.90e-04** | 6.04e+00 | 8.94e+00 | **4.72e-01** | 6.65e+00 | 2.95e+00 | 1.15e+00 | 3.41e+00 | 0 | 0 | 0 |
| ChungReynolds | 6.83e+05 | 0 | 7.98e+05 | 4.43e+06 | **0** | 2.67e+06 | 4.61e+06 | **0** | 2.97e+06 | 3.29e+06 | 0 | 1.86e+06 | 0 | 100 | 0 |
| Csendes | 6.20e-05 | 8.32e-08 | 4.63e-06 | 6.64e-04 | **7.16e-07** | 1.15e-04 | 1.38e-03 | **8.86e-07** | 5.79e-04 | 2.07e-03 | 6.88e-07 | 7.55e-04 | 0 | 0 | 0 |
| DixonPrice | 1.83e+03 | 1.41e+00 | 9.32e+02 | 4.75e+03 | **5.84e+00** | 3.31e+03 | 7.15e+03 | **6.27e+00** | 5.28e+03 | 4.89e+03 | 2.65e+00 | 6.87e+03 | 0 | 0 | 0 |
| Griewank | 1.15e+00 | 0 | 1.05e+00 | 1.70e+00 | **1.26e-01** | 1.41e+00 | 1.75e+00 | **1.69e-01** | 1.44e+00 | 4.33e-01 | 1.57e-01 | 3.47e-01 | 0 | 7 | 0 |
| Rastrigin | 1.37e+02 | 1.65e+02 | 1.21e+02 | 1.90e+02 | 1.98e+02 | **1.56e+02** | 2.25e+02 | 2.02e+02 | **1.68e+02** | 8.97e+01 | 3.24e+01 | 6.35e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.73e+04 | 7.86e+01 | 4.43e+03 | 4.19e+05 | **1.16e+02** | 4.75e+05 | 4.62e+05 | **1.59e+02** | 4.97e+05 | 2.35e+05 | 1.56e+02 | 4.42e+05 | 0 | 0 | 0 |
| Salomon | 3.49e+00 | 3.70e+00 | 3.40e+00 | 4.89e+00 | 6.30e+00 | 5.30e+00 | 5.33e+00 | 6.82e+00 | 5.19e+00 | 1.62e+00 | 2.57e+00 | 1.08e+00 | 0 | 0 | 0 |
| Sphere | 5.72e+02 | 0 | 5.70e+02 | 1.23e+03 | **0** | 1.45e+03 | 1.68e+03 | **1.08e-07** | 1.72e+03 | 1.03e+03 | 4.15e-07 | 9.70e+02 | 0 | 87 | 0 |
| Zacharov | 4.66e+01 | 8.53e+01 | 6.86e+01 | 9.93e+01 | 3.23e+02 | 1.11e+02 | 1.03e+02 | 3.35e+02 | 1.19e+02 | 3.40e+01 | 1.27e+02 | 4.98e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 1.07e+01 | 1.82e+01 | 1.00e+01 | 1.24e+01 | 1.91e+01 | 1.25e+01 | 1.26e+01 | 1.91e+01 | 1.24e+01 | 1.19e+00 | 4.22e-01 | 1.17e+00 | 0 | 0 | 0 |
| Alpine01 | 1.50e+01 | 2.30e-02 | 1.13e+01 | 2.30e+01 | **7.82e-01** | 2.00e+01 | 2.38e+01 | **1.02e+00** | 1.98e+01 | 4.98e+00 | 1.05e+00 | 5.14e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.31e+07 | 8.92e-04 | 9.13e+06 | 4.64e+07 | **1.89e-01** | 5.39e+07 | 5.65e+07 | **1.64e+02** | 5.80e+07 | 4.18e+07 | 4.39e+02 | 3.72e+07 | 0 | 0 | 0 |
| Csendes | 1.94e-03 | 3.79e-07 | 2.03e-03 | 6.80e-03 | **1.89e-06** | 7.25e-03 | 7.50e-03 | **4.49e-06** | 4.08e-02 | 3.77e-03 | 1.12e-05 | 1.07e-01 | 0 | 0 | 0 |
| DixonPrice | 2.33e+04 | 1.83e+01 | 1.23e+03 | 6.47e+04 | **4.60e+01** | 4.80e+04 | 7.65e+04 | **3.48e+02** | 7.18e+04 | 4.56e+04 | 9.20e+02 | 6.80e+04 | 0 | 0 | 0 |
| Griewank | 1.91e+00 | 8.19e-03 | 1.82e+00 | 3.00e+00 | **3.95e-01** | 3.40e+00 | 3.11e+00 | **4.16e-01** | 3.11e+00 | 9.01e-01 | 3.51e-01 | 7.33e-01 | 0 | 0 | 0 |
| Rastrigin | 2.85e+02 | 2.69e+02 | 1.84e+02 | 3.88e+02 | 3.36e+02 | **2.69e+02** | 4.27e+02 | 3.36e+02 | **2.69e+02** | 1.35e+02 | 4.52e+01 | 4.74e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.62e+06 | 3.00e+02 | 3.03e+06 | 5.79e+06 | **7.56e+02** | 6.86e+06 | 7.89e+06 | **1.46e+04** | 1.11e+07 | 4.83e+06 | 4.63e+04 | 1.10e+07 | 0 | 0 | 0 |
| Salomon | 7.00e+00 | 6.40e+00 | 6.20e+00 | 1.02e+01 | 1.50e+01 | 1.05e+01 | 1.04e+01 | 1.38e+01 | 1.02e+01 | 1.50e+00 | 4.13e+00 | 2.03e+00 | 0 | 0 | 0 |
| Sphere | 2.59e+03 | 7.15e-03 | 2.88e+03 | 5.44e+03 | **1.77e+00** | 8.33e+03 | 6.37e+03 | **1.77e+02** | 8.74e+03 | 3.31e+03 | 4.51e+02 | 4.29e+03 | 0 | 0 | 0 |
| Zacharov | 3.16e+02 | 8.41e+02 | 3.49e+02 | 4.59e+02 | 1.18e+03 | 4.31e+02 | 4.78e+02 | 1.24e+03 | 4.34e+02 | 8.51e+01 | 2.76e+02 | 8.80e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.31e+01 | 1.85e+01 | 1.31e+01 | 1.49e+01 | 1.94e+01 | 1.49e+01 | 1.49e+01 | 1.92e+01 | 1.50e+01 | 9.32e-01 | 3.11e-01 | 9.99e-01 | 0 | 0 | 0 |
| Alpine01 | 5.05e+01 | 3.56e+00 | 3.05e+01 | 6.43e+01 | **1.15e+01** | 4.66e+01 | 6.79e+01 | **1.04e+01** | 4.81e+01 | 1.13e+01 | 4.14e+00 | 1.14e+01 | 0 | 0 | 0 |
| ChungReynolds | 3.49e+08 | 2.02e+04 | 1.39e+08 | 5.66e+08 | **6.71e+06** | 3.63e+08 | 5.28e+08 | **2.29e+07** | 4.03e+08 | 1.28e+08 | 3.96e+07 | 1.86e+08 | 0 | 0 | 0 |
| Csendes | 3.41e-02 | 3.05e-06 | 2.58e-02 | 9.14e-02 | **1.70e-05** | 8.23e-02 | 1.01e-01 | **2.24e-04** | 1.17e-01 | 6.16e-02 | 5.42e-04 | 8.37e-02 | 0 | 0 | 0 |
| DixonPrice | 2.51e+05 | 5.20e+02 | 2.52e+05 | 7.15e+05 | **7.99e+03** | 7.66e+05 | 7.31e+05 | **1.34e+05** | 9.51e+05 | 3.00e+05 | 2.52e+05 | 6.17e+05 | 0 | 0 | 0 |
| Griewank | 4.83e+00 | 7.46e-01 | 3.17e+00 | 6.76e+00 | **1.21e+00** | 6.68e+00 | 6.98e+00 | **1.55e+00** | 6.83e+00 | 1.23e+00 | 8.26e-01 | 2.44e+00 | 0 | 0 | 0 |
| Rastrigin | 6.37e+02 | 5.27e+02 | 5.12e+02 | 7.29e+02 | 6.54e+02 | **6.01e+02** | 8.03e+02 | 6.62e+02 | **6.06e+02** | 1.99e+02 | 7.36e+01 | 5.79e+01 | 0 | 0 | 0 |
| Rosenbrock | 8.15e+06 | 3.87e+03 | 9.70e+06 | 2.02e+07 | **2.43e+05** | 2.85e+07 | 2.00e+07 | **6.68e+05** | 3.05e+07 | 8.04e+06 | 8.92e+05 | 1.53e+07 | 0 | 0 | 0 |
| Salomon | 1.47e+01 | 1.82e+01 | 1.35e+01 | 1.84e+01 | 2.48e+01 | 1.74e+01 | 1.79e+01 | 2.47e+01 | 1.76e+01 | 1.86e+00 | 3.23e+00 | 2.07e+00 | 0 | 0 | 0 |
| Sphere | 1.71e+04 | 5.59e+01 | 1.64e+04 | 2.35e+04 | **4.23e+02** | 2.50e+04 | 2.52e+04 | **8.90e+02** | 2.55e+04 | 6.05e+03 | 1.35e+03 | 7.30e+03 | 0 | 0 | 0 |
| Zacharov | 9.95e+02 | 1.75e+03 | 7.44e+02 | 1.26e+03 | 2.21e+03 | 9.98e+02 | 1.27e+03 | 2.23e+03 | 1.02e+03 | 1.40e+02 | 3.27e+02 | 1.79e+02 | 0 | 0 | 0 |

**Table A9. Shifted functions, profile 2000 × 25.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 2.59e-01 | 0 | 1.47e-02 | 1.58e+00 | 1.65e+00 | 1.16e+00 | 1.53e+00 | 1.78e+00 | 8.59e-01 | 6.87e-01 | 1.63e+00 | 6.62e-01 | 0 | 27 | 0 |
| Alpine01 | 1.11e-02 | 0 | 5.52e-04 | 2.12e-01 | 0 | 1.87e-01 | 3.86e-01 | 2.59e-01 | 2.14e-01 | 4.75e-01 | 4.35e-01 | 2.37e-01 | 0 | 53 | 0 |
| ChungReynolds | 1.04e+00 | 0 | 2.24e-05 | 1.64e+01 | **0** | 1.83e+01 | 4.87e+01 | **0** | 8.65e+01 | 7.33e+01 | 0 | 1.14e+02 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 0 | 0 | 0 | 5.69e-08 | 0 | 4.71e-08 | 1.15e-07 | 0 | 1.22e-07 | 53 | 93 | 53 |
| DixonPrice | 6.72e-01 | 0 | 6.67e-01 | 6.85e-01 | **6.67e-01** | 6.67e-01 | 7.13e-01 | **6.22e-01** | 4.43e+00 | 6.72e-02 | 1.72e-01 | 1.46e+01 | 0 | 7 | 0 |
| Griewank | 2.69e-01 | 1.72e-02 | 5.73e-02 | 6.57e-01 | **5.66e-02** | 4.61e-01 | 6.35e-01 | **7.97e-02** | 4.39e-01 | 1.87e-01 | 4.54e-02 | 2.56e-01 | 0 | 0 | 0 |
| Rastrigin | 1.83e+00 | 3.98e+00 | 3.98e+00 | 2.36e+01 | 1.29e+01 | 1.03e+01 | 2.23e+01 | 1.31e+01 | 1.12e+01 | 6.47e+00 | 6.27e+00 | 6.63e+00 | 0 | 0 | 0 |
| Rosenbrock | 7.00e+00 | 8.12e-03 | 4.81e+00 | 9.43e+01 | **2.10e-01** | 1.02e+01 | 9.08e+01 | **1.56e+00** | 5.45e+01 | 7.77e+01 | 2.58e+00 | 6.21e+01 | 0 | 0 | 0 |
| Salomon | 2.00e-01 | 2.00e-01 | 9.99e-02 | 3.00e-01 | 3.00e-01 | 9.99e-02 | 3.06e-01 | 3.53e-01 | 2.80e-01 | 1.02e-01 | 1.36e-01 | 5.12e-01 | 0 | 0 | 0 |
| Sphere | 5.01e-02 | 0 | 3.94e-04 | 1.58e-01 | **0** | 9.38e-04 | 1.92e-01 | **0** | 1.22e-03 | 1.19e-01 | 0 | 7.97e-04 | 0 | 100 | 0 |
| Zacharov | 1.23e-02 | 0 | 7.73e-04 | 4.84e-02 | **0** | 3.42e-02 | 1.44e-01 | **0** | 1.73e-01 | 2.99e-01 | 0 | 5.33e-01 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 1.97e+00 | 2.45e+00 | 8.61e-01 | 3.21e+00 | 4.55e+00 | 3.88e+00 | 4.26e+00 | 5.64e+00 | 3.69e+00 | 2.06e+00 | 2.83e+00 | 2.40e+00 | 0 | 0 | 0 |
| Alpine01 | 1.47e-01 | 0 | 3.67e-02 | 9.47e-01 | **0** | 4.16e-01 | 1.98e+00 | **8.19e-02** | 1.30e+00 | 2.34e+00 | 2.34e-01 | 2.94e+00 | 0 | 87 | 0 |
| ChungReynolds | 6.94e+02 | 0 | 1.54e+02 | 2.33e+03 | **0** | 2.77e+04 | 1.50e+04 | **0** | 4.47e+04 | 2.48e+04 | 0 | 5.64e+04 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 1.15e-07 | 1.62e-07 | 1.14e-07 | 8.92e-07 | 3.52e-07 | 4.47e-06 | 1.83e-06 | 3.78e-07 | 1.36e-05 | 40 | 20 | 47 |
| DixonPrice | 3.87e+00 | 0 | 1.67e+00 | 1.19e+02 | **6.67e-01** | 6.93e+00 | 1.24e+02 | **5.33e-01** | 1.21e+02 | 1.21e+02 | 2.76e-01 | 1.35e+02 | 0 | 20 | 0 |
| Griewank | 6.92e-01 | 0 | 2.42e-01 | 9.45e-01 | **1.97e-02** | 7.69e-01 | 9.07e-01 | **4.02e-02** | 7.22e-01 | 1.25e-01 | 4.60e-02 | 2.17e-01 | 0 | 20 | 0 |
| Rastrigin | 2.96e+01 | 2.59e+01 | 1.46e+01 | 7.79e+01 | 5.57e+01 | **3.52e+01** | 6.80e+01 | 5.82e+01 | **3.47e+01** | 2.73e+01 | 2.10e+01 | 1.19e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.96e+02 | 3.83e-03 | 2.69e+02 | 8.33e+03 | **6.72e+00** | 3.24e+04 | 2.30e+04 | **6.80e+00** | 2.73e+04 | 2.82e+04 | 4.63e+00 | 2.84e+04 | 0 | 0 | 0 |
| Salomon | 8.00e-01 | 1.00e+00 | 5.00e-01 | 1.60e+00 | 2.40e+00 | 1.70e+00 | 1.54e+00 | 2.50e+00 | 1.72e+00 | 4.65e-01 | 1.28e+00 | 1.05e+00 | 0 | 0 | 0 |
| Sphere | 7.98e+00 | 0 | 5.55e-02 | 1.26e+02 | **0** | 4.77e-01 | 1.80e+02 | **0** | 1.43e+02 | 2.05e+02 | 0 | 1.87e+02 | 0 | 100 | 0 |
| Zacharov | 9.83e-01 | 0 | 2.63e-01 | 2.73e+00 | **6.17e-05** | 2.50e+00 | 4.48e+00 | **5.26e-01** | 6.62e+00 | 3.56e+00 | 1.97e+00 | 8.66e+00 | 0 | 13 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 3.86e+00 | 4.21e+00 | 3.28e+00 | 6.70e+00 | 1.04e+01 | 5.68e+00 | 6.70e+00 | 1.08e+01 | 6.04e+00 | 1.75e+00 | 3.94e+00 | 2.78e+00 | 0 | 0 | 0 |
| Alpine01 | 7.74e-01 | 0 | 6.48e-01 | 3.06e+00 | **0** | 2.01e+00 | 4.86e+00 | **2.75e-01** | 2.19e+00 | 4.15e+00 | 6.08e-01 | 1.48e+00 | 0 | 73 | 0 |
| ChungReynolds | 6.89e+03 | 0 | 8.66e+02 | 7.32e+04 | **0** | 3.70e+05 | 3.97e+05 | **0** | 5.54e+05 | 6.25e+05 | 0 | 7.26e+05 | 0 | 100 | 0 |
| Csendes | 1.00e-06 | 5.60e-08 | 1.99e-08 | 5.03e-05 | **5.87e-07** | 1.70e-05 | 6.75e-05 | **5.64e-07** | 4.88e-05 | 9.32e-05 | 3.72e-07 | 1.02e-04 | 0 | 0 | 0 |
| DixonPrice | 1.46e+01 | 0 | 6.51e+00 | 2.41e+02 | **6.67e-01** | 2.83e+02 | 5.87e+02 | **5.33e-01** | 1.80e+03 | 1.23e+03 | 2.76e-01 | 3.32e+03 | 0 | 20 | 0 |
| Griewank | 7.82e-01 | 0 | 6.95e-01 | 1.03e+00 | **1.97e-02** | 1.01e+00 | 1.05e+00 | **6.08e-02** | 1.00e+00 | 1.55e-01 | 1.02e-01 | 1.93e-01 | 0 | 47 | 0 |
| Rastrigin | 3.81e+01 | 6.17e+01 | 4.81e+01 | 7.72e+01 | 8.56e+01 | 7.09e+01 | 1.06e+02 | 9.40e+01 | 7.07e+01 | 5.77e+01 | 2.00e+01 | 1.35e+01 | 0 | 0 | 0 |
| Rosenbrock | 7.95e+02 | 2.72e-02 | 2.89e+03 | 3.08e+04 | **2.30e+01** | 7.57e+04 | 4.93e+04 | **4.21e+01** | 1.38e+05 | 4.59e+04 | 3.18e+01 | 2.50e+05 | 0 | 0 | 0 |
| Salomon | 1.70e+00 | 1.30e+00 | 1.50e+00 | 2.70e+00 | 3.60e+00 | 2.70e+00 | 3.08e+00 | 4.15e+00 | 2.99e+00 | 9.37e-01 | 2.55e+00 | 1.24e+00 | 0 | 0 | 0 |
| Sphere | 8.15e+01 | 0 | 5.18e+01 | 5.43e+02 | **0** | 2.84e+02 | 6.63e+02 | **0** | 7.36e+02 | 7.28e+02 | 0 | 1.34e+03 | 0 | 100 | 0 |
| Zacharov | 1.03e+01 | 3.32e-01 | 3.18e+00 | 1.83e+01 | 2.43e+01 | 2.20e+01 | 2.34e+01 | 4.93e+01 | 3.21e+01 | 1.29e+01 | 6.65e+01 | 2.58e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 5.80e+00 | 1.33e+01 | 7.65e+00 | 1.11e+01 | 1.86e+01 | 1.00e+01 | 1.09e+01 | 1.79e+01 | 1.02e+01 | 2.53e+00 | 1.98e+00 | 1.65e+00 | 0 | 0 | 0 |
| Alpine01 | 4.17e+00 | 0 | 2.01e+00 | 8.74e+00 | **1.90e-05** | 7.53e+00 | 1.09e+01 | **7.73e-01** | 7.46e+00 | 9.05e+00 | 1.54e+00 | 3.95e+00 | 0 | 7 | 0 |
| ChungReynolds | 6.67e+05 | 0 | 6.18e+05 | 6.54e+06 | **0** | 7.33e+06 | 9.33e+06 | **0** | 1.45e+07 | 8.34e+06 | 0 | 1.76e+07 | 0 | 100 | 0 |
| Csendes | 2.22e-05 | 2.45e-07 | 9.21e-06 | 1.20e-03 | **1.47e-06** | 1.65e-03 | 1.85e-03 | **1.22e-06** | 2.24e-03 | 2.04e-03 | 7.53e-07 | 2.28e-03 | 0 | 0 | 0 |
| DixonPrice | 1.96e+03 | 6.67e-01 | 2.97e+03 | 1.78e+04 | **3.55e+00** | 2.14e+04 | 2.13e+04 | **6.23e+02** | 2.22e+04 | 2.06e+04 | 2.40e+03 | 1.93e+04 | 0 | 0 | 0 |
| Griewank | 1.27e+00 | 0 | 9.54e-01 | 1.55e+00 | **6.38e-02** | 1.42e+00 | 1.76e+00 | **1.32e-01** | 1.47e+00 | 5.04e-01 | 1.90e-01 | 3.83e-01 | 0 | 13 | 0 |
| Rastrigin | 1.40e+02 | 1.62e+02 | 1.23e+02 | 2.07e+02 | 2.40e+02 | 1.60e+02 | 2.50e+02 | 2.36e+02 | 1.77e+02 | 8.24e+01 | 4.77e+01 | 5.51e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.64e+05 | 6.36e+00 | 1.50e+05 | 7.14e+05 | **9.19e+01** | 4.50e+05 | 7.33e+05 | **1.24e+02** | 6.19e+05 | 4.42e+05 | 7.60e+01 | 4.34e+05 | 0 | 0 | 0 |
| Salomon | 4.20e+00 | 5.70e+00 | 3.90e+00 | 6.20e+00 | 1.15e+01 | 6.50e+00 | 6.23e+00 | 1.11e+01 | 6.41e+00 | 1.34e+00 | 3.04e+00 | 1.63e+00 | 0 | 0 | 0 |
| Sphere | 1.19e+03 | 0 | 1.06e+03 | 2.41e+03 | **0** | 2.19e+03 | 2.90e+03 | **0** | 2.83e+03 | 1.77e+03 | 0 | 2.00e+03 | 0 | 100 | 0 |
| Zacharov | 6.61e+01 | 1.76e+02 | 5.14e+01 | 1.12e+02 | 3.54e+02 | 1.30e+02 | 1.12e+02 | 3.81e+02 | 1.27e+02 | 2.63e+01 | 1.80e+02 | 4.32e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 1.14e+01 | 1.84e+01 | 1.12e+01 | 1.36e+01 | 1.93e+01 | 1.41e+01 | 1.38e+01 | 1.92e+01 | 1.41e+01 | 1.26e+00 | 3.83e-01 | 1.37e+00 | 0 | 0 | 0 |
| Alpine01 | 1.76e+01 | 1.17e-02 | 1.17e+01 | 2.61e+01 | **4.61e-01** | 2.02e+01 | 2.72e+01 | **1.18e+00** | 2.01e+01 | 6.34e+00 | 1.40e+00 | 4.26e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.61e+07 | 3.61e-05 | 1.23e+07 | 1.04e+08 | **8.99e-02** | 9.17e+07 | 1.26e+08 | **2.04e+01** | 1.18e+08 | 8.86e+07 | 5.23e+01 | 1.02e+08 | 0 | 0 | 0 |
| Csendes | 2.91e-03 | 5.76e-07 | 2.05e-03 | 1.54e-02 | **1.75e-06** | 1.84e-02 | 2.73e-02 | **4.30e-05** | 2.30e-02 | 2.85e-02 | 1.58e-04 | 1.86e-02 | 0 | 0 | 0 |
| DixonPrice | 2.33e+04 | 1.82e+01 | 3.73e+04 | 1.41e+05 | **4.81e+01** | 1.11e+05 | 1.60e+05 | **5.04e+02** | 1.16e+05 | 1.16e+05 | 9.65e+02 | 5.72e+04 | 0 | 0 | 0 |
| Griewank | 2.49e+00 | 1.27e-02 | 1.57e+00 | 3.81e+00 | **2.04e-01** | 3.92e+00 | 3.75e+00 | **3.19e-01** | 4.04e+00 | 9.84e-01 | 2.44e-01 | 1.39e+00 | 0 | 0 | 0 |
| Rastrigin | 2.87e+02 | 3.45e+02 | 2.50e+02 | 3.78e+02 | 4.12e+02 | **2.86e+02** | 4.10e+02 | 4.14e+02 | **2.95e+02** | 1.01e+02 | 3.79e+01 | 3.74e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.57e+06 | 3.04e+02 | 3.07e+06 | 1.04e+07 | **8.32e+02** | 9.78e+06 | 9.81e+06 | **8.23e+04** | 1.16e+07 | 5.30e+06 | 3.13e+05 | 9.01e+06 | 0 | 0 | 0 |
| Salomon | 9.00e+00 | 1.73e+01 | 8.80e+00 | 1.15e+01 | 2.26e+01 | 1.19e+01 | 1.22e+01 | 2.27e+01 | 1.21e+01 | 2.24e+00 | 3.93e+00 | 2.10e+00 | 0 | 0 | 0 |
| Sphere | 3.71e+03 | 2.46e-04 | 3.59e+03 | 9.71e+03 | **1.43e-01** | 9.71e+03 | 1.03e+04 | **2.70e+02** | 9.30e+03 | 4.67e+03 | 9.73e+02 | 3.59e+03 | 0 | 0 | 0 |
| Zacharov | 3.42e+02 | 9.29e+02 | 2.66e+02 | 4.89e+02 | 1.17e+03 | 4.72e+02 | 4.90e+02 | 1.21e+03 | 4.50e+02 | 9.30e+01 | 1.96e+02 | 8.21e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.49e+01 | 1.93e+01 | 1.50e+01 | 1.63e+01 | 1.95e+01 | 1.61e+01 | 1.63e+01 | 1.95e+01 | 1.62e+01 | 7.83e-01 | 1.19e-01 | 7.05e-01 | 0 | 0 | 0 |
| Alpine01 | 4.31e+01 | 3.35e+00 | 3.60e+01 | 6.24e+01 | **9.19e+00** | 5.42e+01 | 6.76e+01 | **1.08e+01** | 5.63e+01 | 2.22e+01 | 5.08e+00 | 1.05e+01 | 0 | 0 | 0 |
| ChungReynolds | 3.48e+08 | 8.47e+01 | 3.45e+08 | 7.95e+08 | **8.23e+06** | 9.39e+08 | 8.49e+08 | **1.96e+07** | 8.56e+08 | 3.96e+08 | 2.96e+07 | 3.11e+08 | 0 | 0 | 0 |
| Csendes | 6.75e-02 | 5.22e-06 | 5.66e-02 | 1.82e-01 | **3.79e-05** | 8.50e-02 | 2.22e-01 | **5.63e-03** | 1.31e-01 | 1.40e-01 | 1.15e-02 | 8.86e-02 | 0 | 0 | 0 |
| DixonPrice | 5.43e+05 | 3.76e+02 | 5.27e+05 | 1.15e+06 | **8.46e+03** | 1.30e+06 | 1.14e+06 | **4.29e+04** | 1.42e+06 | 4.26e+05 | 8.30e+04 | 7.01e+05 | 0 | 0 | 0 |
| Griewank | 7.28e+00 | 8.13e-01 | 3.93e+00 | 8.90e+00 | **1.11e+00** | 8.69e+00 | 9.08e+00 | **1.42e+00** | 8.59e+00 | 1.42e+00 | 7.76e-01 | 2.23e+00 | 0 | 0 | 0 |
| Rastrigin | 6.66e+02 | 6.49e+02 | 5.59e+02 | 7.60e+02 | 7.40e+02 | **6.34e+02** | 8.22e+02 | 7.45e+02 | **6.42e+02** | 1.60e+02 | 5.50e+01 | 5.36e+01 | 0 | 0 | 0 |
| Rosenbrock | 9.05e+06 | 7.25e+03 | 1.47e+07 | 4.69e+07 | **1.66e+05** | 3.68e+07 | 4.47e+07 | **2.34e+06** | 3.90e+07 | 2.06e+07 | 3.52e+06 | 1.57e+07 | 0 | 0 | 0 |
| Salomon | 1.70e+01 | 2.68e+01 | 1.71e+01 | 1.89e+01 | 3.42e+01 | 1.98e+01 | 1.97e+01 | 3.25e+01 | 2.00e+01 | 2.12e+00 | 3.83e+00 | 1.67e+00 | 0 | 0 | 0 |
| Sphere | 2.66e+04 | 1.22e+01 | 2.22e+04 | 3.27e+04 | **4.65e+02** | 3.11e+04 | 3.32e+04 | **2.20e+03** | 3.28e+04 | 6.18e+03 | 2.50e+03 | 7.36e+03 | 0 | 0 | 0 |
| Zacharov | 9.63e+02 | 1.56e+03 | 9.59e+02 | 1.19e+03 | 2.22e+03 | 1.13e+03 | 1.21e+03 | 2.32e+03 | 1.14e+03 | 1.59e+02 | 4.29e+02 | 1.13e+02 | 0 | 0 | 0 |

**Table A10. Shifted functions, profile 5000 × 10.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| Ackley01 | 2.96e-01 | 2.58e+00 | 6.60e-02 | 1.33e+00 | 5.19e+00 | 1.19e+00 | 1.54e+00 | 7.47e+00 | 1.80e+00 | 1.73e+00 | 5.60e+00 | 2.10e+00 | 0 | 0 | 0 |
| Alpine01 | 4.07e-02 | 0 | 8.51e-03 | 2.29e-01 | 0 | 8.99e-02 | 2.19e-01 | 4.45e-01 | 1.73e-01 | 1.50e-01 | 8.52e-01 | 2.14e-01 | 0 | 53 | 0 |
| ChungReynolds | 4.17e-02 | 0 | 8.36e-06 | 2.35e+01 | **0** | 1.06e+00 | 9.62e+03 | **0** | 8.74e+03 | 3.19e+04 | 0 | 2.84e+04 | 0 | 100 | 0 |
| Csendes | 0 | 0 | 0 | 3.53e-08 | 1.23e-07 | 0 | 1.40e-07 | 2.59e-07 | 1.15e-07 | 1.75e-07 | 2.52e-07 | 1.86e-07 | 40 | 27 | 53 |
| DixonPrice | 6.69e-01 | 0 | 6.67e-01 | 7.18e-01 | **6.67e-01** | 6.67e-01 | 4.16e+00 | **9.55e-01** | 2.29e+01 | 1.33e+01 | 1.88e+00 | 5.96e+01 | 0 | 27 | 0 |
| Griewank | 5.06e-01 | 1.72e-02 | 8.67e-02 | 6.72e-01 | **1.11e-01** | 4.82e-01 | 6.84e-01 | **1.60e-01** | 4.79e-01 | 9.11e-02 | 1.73e-01 | 2.09e-01 | 0 | 0 | 0 |
| Rastrigin | 4.06e+00 | 1.29e+01 | 5.00e+00 | 2.26e+01 | 2.49e+01 | 1.39e+01 | 2.28e+01 | 2.90e+01 | 1.66e+01 | 7.79e+00 | 1.46e+01 | 7.60e+00 | 0 | 0 | 0 |
| Rosenbrock | 2.11e+01 | 3.78e-02 | 1.12e+01 | 1.38e+02 | **7.37e-01** | 1.28e+02 | 1.81e+02 | **6.78e+00** | 3.07e+02 | 2.70e+02 | 1.61e+01 | 6.25e+02 | 0 | 0 | 0 |
| Salomon | 9.99e-02 | 3.00e-01 | 9.99e-02 | 3.00e-01 | 1.00e+00 | 2.00e-01 | 5.07e-01 | 1.31e+00 | 5.58e-01 | 5.44e-01 | 1.08e+00 | 8.52e-01 | 0 | 0 | 0 |
| Sphere | 6.45e-02 | 0 | 1.71e-04 | 1.25e-01 | **0** | 9.10e-04 | 1.39e-01 | **0** | 8.70e-04 | 5.84e-02 | 0 | 6.07e-04 | 0 | 100 | 0 |
| Zacharov | 1.30e-02 | 0 | 9.39e-04 | 8.24e-01 | **0** | 1.13e-02 | 1.05e+00 | **0** | 1.63e+00 | 1.15e+00 | 0 | 3.01e+00 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| Ackley01 | 2.64e+00 | 1.09e+01 | 1.95e+00 | 5.05e+00 | 1.66e+01 | 5.29e+00 | 5.04e+00 | 1.54e+01 | 5.44e+00 | 1.67e+00 | 3.00e+00 | 2.57e+00 | 0 | 0 | 0 |
| Alpine01 | 3.62e-02 | 0 | 5.01e-02 | 1.67e+00 | 2.72e-08 | 8.92e-01 | 3.07e+00 | 3.31e-01 | 8.60e-01 | 3.30e+00 | 8.89e-01 | 7.58e-01 | 0 | 33 | 0 |
| ChungReynolds | 1.61e+03 | 0 | 4.81e+02 | 2.29e+04 | **0** | 3.90e+04 | 4.65e+05 | **0** | 7.66e+05 | 8.16e+05 | 0 | 1.92e+06 | 0 | 100 | 0 |
| Csendes | 0 | 3.37e-08 | 0 | 3.32e-06 | 3.07e-07 | 5.98e-07 | 9.52e-06 | 3.93e-07 | 1.60e-06 | 1.68e-05 | 3.36e-07 | 1.87e-06 | 7 | 0 | 27 |
| DixonPrice | 5.26e+00 | 0 | 3.47e+00 | 2.42e+02 | **6.67e-01** | 1.44e+02 | 8.16e+02 | **6.65e+01** | 4.34e+02 | 1.45e+03 | 2.55e+02 | 1.16e+03 | 0 | 13 | 0 |
| Griewank | 6.37e-01 | 0 | 2.72e-01 | 1.01e+00 | **7.34e-02** | 9.67e-01 | 1.03e+00 | **2.44e-01** | 9.60e-01 | 1.60e-01 | 4.73e-01 | 3.21e-01 | 0 | 13 | 0 |
| Rastrigin | 4.36e+01 | 3.58e+01 | 2.00e+01 | 7.79e+01 | 7.06e+01 | **3.64e+01** | 7.78e+01 | 7.26e+01 | **3.91e+01** | 2.30e+01 | 2.59e+01 | 1.26e+01 | 0 | 0 | 0 |
| Rosenbrock | 2.88e+02 | 2.01e-01 | 2.79e+02 | 3.41e+04 | **1.29e+01** | 3.36e+04 | 3.64e+04 | 9.89e+04 | 3.00e+04 | 3.44e+04 | 3.82e+05 | 2.81e+04 | 0 | 0 | 0 |
| Salomon | 5.00e-01 | 1.40e+00 | 7.00e-01 | 1.90e+00 | 6.40e+00 | 1.90e+00 | 2.26e+00 | 7.14e+00 | 1.97e+00 | 1.29e+00 | 3.17e+00 | 1.09e+00 | 0 | 0 | 0 |
| Sphere | 8.20e+00 | 0 | 3.44e-02 | 3.95e+02 | **0** | 2.37e+02 | 8.94e+02 | **0** | 3.91e+02 | 1.96e+03 | 0 | 3.96e+02 | 0 | 100 | 0 |
| Zacharov | 1.53e+00 | 2.44e-08 | 1.57e+00 | 9.10e+00 | **6.05e-06** | 1.23e+01 | 8.80e+00 | 1.84e+01 | 1.35e+01 | 5.78e+00 | 6.75e+01 | 9.92e+00 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| Ackley01 | 4.35e+00 | 1.20e+01 | 6.44e+00 | 8.63e+00 | 1.70e+01 | 9.06e+00 | 8.62e+00 | 1.66e+01 | 9.42e+00 | 2.47e+00 | 2.25e+00 | 1.79e+00 | 0 | 0 | 0 |
| Alpine01 | 1.18e+00 | 0 | 7.27e-01 | 2.74e+00 | **3.40e-04** | 2.52e+00 | 4.92e+00 | **5.80e-01** | 2.91e+00 | 5.51e+00 | 8.14e-01 | 1.67e+00 | 0 | 13 | 0 |
| ChungReynolds | 7.37e+03 | 0 | 1.02e+04 | 9.96e+05 | **0** | 1.32e+06 | 2.77e+06 | **9.37e+00** | 5.96e+06 | 5.24e+06 | 3.63e+01 | 9.56e+06 | 0 | 93 | 0 |
| Csendes | 2.41e-05 | 7.01e-08 | 1.62e-06 | 8.58e-05 | 6.37e-07 | 4.63e-05 | 1.29e-03 | 5.31e-04 | 3.30e-04 | 2.13e-03 | 1.42e-03 | 1.04e-03 | 0 | 0 | 0 |
| DixonPrice | 2.89e+01 | 7.91e-07 | 2.55e+01 | 3.64e+02 | **6.67e-01** | 4.03e+02 | 3.36e+03 | **8.71e+01** | 5.68e+03 | 4.16e+03 | 3.08e+02 | 8.79e+03 | 0 | 0 | 0 |
| Griewank | 9.64e-01 | 1.48e-02 | 8.88e-01 | 1.12e+00 | **1.00e-01** | 1.44e+00 | 1.19e+00 | **2.82e-01** | 1.38e+00 | 2.02e-01 | 5.81e-01 | 3.19e-01 | 0 | 0 | 0 |
| Rastrigin | 5.84e+01 | 8.06e+01 | 5.25e+01 | 1.06e+02 | 1.31e+02 | **7.13e+01** | 1.21e+02 | 1.29e+02 | **7.67e+01** | 4.31e+01 | 2.52e+01 | 2.02e+01 | 0 | 0 | 0 |
| Rosenbrock | 1.94e+03 | 4.61e+00 | 7.30e+02 | 2.18e+05 | **7.26e+01** | 5.91e+04 | 4.08e+05 | **6.06e+01** | 4.18e+05 | 5.78e+05 | 3.53e+01 | 7.49e+05 | 0 | 0 | 0 |
| Salomon | 2.50e+00 | 8.40e+00 | 2.50e+00 | 5.30e+00 | 1.32e+01 | 4.00e+00 | 5.98e+00 | 1.30e+01 | 4.72e+00 | 2.71e+00 | 2.72e+00 | 2.08e+00 | 0 | 0 | 0 |
| Sphere | 1.96e+02 | 0 | 7.21e+01 | 1.53e+03 | **0** | 1.21e+03 | 2.33e+03 | **1.20e-08** | 1.25e+03 | 2.20e+03 | 4.38e-08 | 9.87e+02 | 0 | 93 | 0 |
| Zacharov | 1.02e+01 | 9.30e-01 | 7.20e+00 | 3.89e+01 | 9.86e+00 | 3.20e+01 | 4.45e+01 | 4.43e+01 | 3.57e+01 | 2.83e+01 | 7.56e+01 | 1.87e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| Ackley01 | 9.59e+00 | 1.76e+01 | 1.11e+01 | 1.47e+01 | 1.93e+01 | 1.43e+01 | 1.41e+01 | 1.92e+01 | 1.44e+01 | 2.51e+00 | 6.74e-01 | 1.45e+00 | 0 | 0 | 0 |
| Alpine01 | 5.56e+00 | 1.28e-04 | 6.17e+00 | 1.19e+01 | **6.18e-01** | 9.42e+00 | 1.19e+01 | **1.39e+00** | 1.02e+01 | 3.85e+00 | 1.70e+00 | 3.17e+00 | 0 | 0 | 0 |
| ChungReynolds | 5.97e+06 | 0 | 3.20e+06 | 3.53e+07 | **5.60e-06** | 3.65e+07 | 6.11e+07 | **2.69e+06** | 4.30e+07 | 8.33e+07 | 1.02e+07 | 3.58e+07 | 0 | 40 | 0 |
| Csendes | 2.05e-03 | 4.11e-07 | 3.08e-03 | 6.91e-03 | **2.15e-06** | 6.55e-03 | 8.59e-03 | **3.41e-05** | 2.11e-02 | 5.32e-03 | 1.18e-04 | 3.83e-02 | 0 | 0 | 0 |
| DixonPrice | 1.69e+04 | 4.55e+00 | 4.83e+03 | 5.48e+04 | **1.40e+01** | 3.96e+04 | 7.23e+04 | **9.17e+02** | 6.76e+04 | 6.45e+04 | 3.35e+03 | 8.68e+04 | 0 | 0 | 0 |
| Griewank | 1.48e+00 | 1.46e-02 | 1.19e+00 | 3.41e+00 | **3.69e-01** | 2.84e+00 | 3.67e+00 | **7.65e-01** | 3.09e+00 | 1.29e+00 | 7.68e-01 | 1.18e+00 | 0 | 0 | 0 |
| Rastrigin | 1.87e+02 | 1.55e+02 | 1.38e+02 | 2.37e+02 | 2.82e+02 | 1.78e+02 | 2.67e+02 | 2.70e+02 | 1.93e+02 | 7.60e+01 | 6.47e+01 | 6.03e+01 | 0 | 0 | 0 |
| Rosenbrock | 8.07e+05 | 7.71e+01 | 7.11e+05 | 2.25e+06 | **4.73e+02** | 1.14e+06 | 2.75e+06 | **1.94e+04** | 2.98e+06 | 2.03e+06 | 6.58e+04 | 3.10e+06 | 0 | 0 | 0 |
| Salomon | 6.20e+00 | 1.56e+01 | 6.30e+00 | 9.70e+00 | 2.19e+01 | 9.50e+00 | 1.00e+01 | 2.27e+01 | 9.37e+00 | 2.09e+00 | 3.95e+00 | 2.03e+00 | 0 | 0 | 0 |
| Sphere | 1.46e+03 | 0 | 1.79e+03 | 6.02e+03 | **9.81e-01** | 6.08e+03 | 8.59e+03 | **2.53e+02** | 7.26e+03 | 5.60e+03 | 6.39e+02 | 5.68e+03 | 0 | 7 | 0 |
| Zacharov | 8.47e+01 | 1.16e+02 | 9.62e+01 | 1.48e+02 | 2.82e+02 | 1.84e+02 | 1.51e+02 | 2.72e+02 | 1.81e+02 | 5.47e+01 | 9.94e+01 | 6.03e+01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| Ackley01 | 1.48e+01 | 1.93e+01 | 1.52e+01 | 1.62e+01 | 1.96e+01 | 1.71e+01 | 1.62e+01 | 1.96e+01 | 1.68e+01 | 6.47e-01 | 1.29e-01 | 9.70e-01 | 0 | 0 | 0 |
| Alpine01 | 2.32e+01 | 2.81e-02 | 1.67e+01 | 3.45e+01 | **7.38e+00** | 2.68e+01 | 3.66e+01 | **7.66e+00** | 2.66e+01 | 1.14e+01 | 6.78e+00 | 7.08e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.81e+08 | 2.12e+00 | 1.65e+08 | 4.13e+08 | **5.54e+04** | 4.95e+08 | 4.62e+08 | **3.32e+06** | 4.92e+08 | 2.53e+08 | 6.56e+06 | 2.05e+08 | 0 | 0 | 0 |
| Csendes | 6.05e-03 | 5.54e-05 | 5.62e-02 | 6.56e-02 | **4.80e-03** | 9.02e-02 | 1.07e-01 | **3.85e-02** | 1.68e-01 | 9.61e-02 | 1.11e-01 | 1.50e-01 | 0 | 0 | 0 |
| DixonPrice | 1.90e+05 | 1.03e+02 | 1.74e+05 | 5.24e+05 | **5.43e+03** | 4.07e+05 | 5.19e+05 | **1.96e+04** | 4.22e+05 | 2.74e+05 | 4.26e+04 | 2.23e+05 | 0 | 0 | 0 |
| Griewank | 3.31e+00 | 1.93e-01 | 3.70e+00 | 5.69e+00 | **9.04e-01** | 7.03e+00 | 6.25e+00 | **1.87e+00** | 6.82e+00 | 1.59e+00 | 2.06e+00 | 1.77e+00 | 0 | 0 | 0 |
| Rastrigin | 3.17e+02 | 3.43e+02 | 2.90e+02 | 3.79e+02 | 4.98e+02 | **3.33e+02** | 4.06e+02 | 4.71e+02 | **3.37e+02** | 8.55e+01 | 8.41e+01 | 3.46e+01 | 0 | 0 | 0 |
| Rosenbrock | 4.47e+06 | 3.67e+03 | 1.00e+07 | 2.59e+07 | **5.00e+05** | 2.38e+07 | 2.70e+07 | **3.39e+06** | 2.98e+07 | 1.61e+07 | 6.90e+06 | 1.67e+07 | 0 | 0 | 0 |
| Salomon | 1.36e+01 | 2.71e+01 | 1.36e+01 | 1.60e+01 | 3.53e+01 | 1.63e+01 | 1.62e+01 | 3.56e+01 | 1.68e+01 | 1.63e+00 | 4.17e+00 | 2.08e+00 | 0 | 0 | 0 |
| Sphere | 1.36e+04 | 1.00e+01 | 1.06e+04 | 2.45e+04 | **3.89e+02** | 2.53e+04 | 2.63e+04 | **1.51e+03** | 2.62e+04 | 7.48e+03 | 2.24e+03 | 1.04e+04 | 0 | 0 | 0 |
| Zacharov | 4.19e+02 | 6.45e+02 | 4.26e+02 | 4.93e+02 | 9.75e+02 | 5.28e+02 | 5.30e+02 | 9.93e+02 | 5.45e+02 | 7.51e+01 | 2.04e+02 | 7.69e+01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| Ackley01 | 1.68e+01 | 1.95e+01 | 1.66e+01 | 1.80e+01 | 1.97e+01 | 1.78e+01 | 1.79e+01 | 1.97e+01 | 1.77e+01 | 5.43e-01 | 1.25e-01 | 5.92e-01 | 0 | 0 | 0 |
| Alpine01 | 5.78e+01 | 5.55e+00 | 4.74e+01 | 8.04e+01 | **2.11e+01** | 6.71e+01 | 8.05e+01 | **2.17e+01** | 6.36e+01 | 1.51e+01 | 8.92e+00 | 9.81e+00 | 0 | 0 | 0 |
| ChungReynolds | 1.60e+09 | 7.44e+04 | 1.32e+09 | 2.63e+09 | **7.81e+07** | 2.81e+09 | 2.61e+09 | **1.29e+08** | 2.70e+09 | 8.34e+08 | 1.36e+08 | 9.63e+08 | 0 | 0 | 0 |
| Csendes | 1.01e-01 | 2.53e-03 | 1.63e-01 | 5.21e-01 | 4.80e-02 | 4.81e-01 | 6.81e-01 | 3.53e-01 | 5.25e-01 | 4.95e-01 | 5.58e-01 | 3.46e-01 | 0 | 0 | 0 |
| DixonPrice | 1.46e+06 | 1.93e+04 | 1.81e+06 | 3.17e+06 | **1.25e+06** | 3.46e+06 | 3.38e+06 | **1.56e+06** | 3.56e+06 | 1.10e+06 | 1.31e+06 | 9.77e+05 | 0 | 0 | 0 |
| Griewank | 1.18e+01 | 3.06e+00 | 1.07e+01 | 1.58e+01 | **4.43e+00** | 1.54e+01 | 1.51e+01 | **5.73e+00** | 1.53e+01 | 2.24e+00 | 2.77e+00 | 2.17e+00 | 0 | 0 | 0 |
| Rastrigin | 7.01e+02 | 6.57e+02 | 5.92e+02 | 8.44e+02 | 9.20e+02 | **7.07e+02** | 8.92e+02 | 9.05e+02 | **7.14e+02** | 1.56e+02 | 1.12e+02 | 7.11e+01 | 0 | 0 | 0 |
| Rosenbrock | 3.93e+07 | 1.60e+05 | 3.26e+07 | 6.88e+07 | **1.82e+07** | 6.18e+07 | 7.84e+07 | **3.39e+07** | 8.57e+07 | 3.17e+07 | 4.20e+07 | 4.50e+07 | 0 | 0 | 0 |
| Salomon | 2.14e+01 | 4.08e+01 | 2.16e+01 | 2.42e+01 | 4.80e+01 | 2.62e+01 | 2.49e+01 | 4.85e+01 | 2.57e+01 | 1.93e+00 | 3.93e+00 | 1.87e+00 | 0 | 0 | 0 |
| Sphere | 3.86e+04 | 3.30e+03 | 3.33e+04 | 4.75e+04 | **1.61e+04** | 4.65e+04 | 4.90e+04 | **1.41e+04** | 4.63e+04 | 8.19e+03 | 7.13e+03 | 9.40e+03 | 0 | 0 | 0 |
| Zacharov | 1.08e+03 | 1.49e+03 | 9.56e+02 | 1.34e+03 | 2.14e+03 | 1.12e+03 | 1.28e+03 | 2.12e+03 | 1.12e+03 | 1.32e+02 | 4.28e+02 | 1.07e+02 | 0 | 0 | 0 |

```{=latex}
\endlandscape
```


```{=latex}
\landscape
```

### CEC2014

15 runs per algorithm, 50,000 evaluations, the same seeds for the three algorithms; profiles are epochs × population. **Bold** marks median and mean only for an algorithm significantly better than both others (exact paired Wilcoxon signed-rank test, Holm within suite, dimension, profile and pair, α = 0.05); otherwise nothing is bold. Values that print alike can differ beyond the three digits shown. Errors $f - f^*$ with $f^* = 100k$ for function F$k$. SR: runs reaching $10^{-8}$ (%).

```{=latex}
\AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{2pt}}
```

**Table A11. CEC2014, profile 10 × 5000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 2.18e+02 | 3.78e+01 | 2.56e+02 | 1.09e+03 | 6.90e+02 | 1.04e+03 | 1.05e+03 | 7.86e+02 | 1.05e+03 | 3.91e+02 | 4.20e+02 | 3.24e+02 | 0 | 0 | 0 |
| F11 | 5.93e+02 | 5.75e+01 | 2.20e+02 | 9.90e+02 | 1.20e+03 | 9.36e+02 | 1.07e+03 | 1.03e+03 | 9.83e+02 | 2.89e+02 | 5.19e+02 | 4.31e+02 | 0 | 0 | 0 |
| F12 | 9.66e-01 | 8.85e-01 | 9.14e-01 | 1.26e+00 | 1.34e+00 | 1.29e+00 | 1.35e+00 | 1.34e+00 | 1.33e+00 | 2.80e-01 | 2.39e-01 | 1.95e-01 | 0 | 0 | 0 |
| F13 | 1.38e-01 | 1.14e-01 | 1.35e-01 | 2.36e-01 | 1.59e-01 | 2.05e-01 | 2.28e-01 | 1.72e-01 | 2.18e-01 | 4.51e-02 | 6.09e-02 | 5.75e-02 | 0 | 0 | 0 |
| F14 | 1.17e-01 | 1.20e-01 | 1.30e-01 | 2.65e-01 | 2.71e-01 | 2.90e-01 | 2.45e-01 | 2.70e-01 | 2.81e-01 | 7.97e-02 | 1.16e-01 | 8.44e-02 | 0 | 0 | 0 |
| F15 | 1.81e+00 | 1.12e+00 | 1.56e+00 | 2.66e+00 | 2.00e+00 | 2.40e+00 | 2.63e+00 | 1.97e+00 | 2.31e+00 | 3.98e-01 | 4.73e-01 | 3.13e-01 | 0 | 0 | 0 |
| F16 | 2.06e+00 | 1.95e+00 | 1.32e+00 | 2.64e+00 | 2.75e+00 | 2.59e+00 | 2.63e+00 | 2.74e+00 | 2.52e+00 | 3.67e-01 | 3.50e-01 | 4.76e-01 | 0 | 0 | 0 |
| F17 | 7.45e+03 | 4.09e+03 | 3.89e+03 | 1.31e+04 | 9.43e+03 | 1.39e+04 | 1.43e+04 | 9.68e+03 | 1.42e+04 | 5.62e+03 | 4.03e+03 | 7.12e+03 | 0 | 0 | 0 |
| F18 | 1.24e+04 | 7.05e+02 | 1.65e+04 | 2.32e+04 | **2.46e+03** | 2.68e+04 | 2.16e+04 | **3.00e+03** | 2.77e+04 | 5.58e+03 | 1.89e+03 | 1.06e+04 | 0 | 0 | 0 |
| F19 | 1.03e+01 | 2.31e+00 | 7.04e+00 | 1.38e+01 | 8.01e+00 | 1.29e+01 | 1.49e+01 | 1.12e+01 | 1.53e+01 | 3.58e+00 | 8.28e+00 | 9.52e+00 | 0 | 0 | 0 |
| F1 | 2.34e+05 | 2.92e+04 | 1.84e+05 | 7.76e+05 | **1.18e+05** | 9.73e+05 | 1.47e+06 | **2.71e+05** | 1.20e+06 | 1.20e+06 | 2.89e+05 | 1.09e+06 | 0 | 0 | 0 |
| F20 | 5.93e+03 | 4.35e+03 | 9.51e+03 | 2.39e+04 | 2.03e+04 | 2.50e+04 | 2.80e+04 | 1.92e+04 | 2.66e+04 | 1.57e+04 | 1.18e+04 | 1.16e+04 | 0 | 0 | 0 |
| F21 | 3.25e+03 | 2.79e+02 | 2.13e+03 | 7.79e+03 | **7.73e+02** | 8.66e+03 | 1.07e+04 | **1.06e+03** | 8.60e+03 | 5.39e+03 | 8.75e+02 | 3.22e+03 | 0 | 0 | 0 |
| F22 | 2.63e+01 | 2.26e+01 | 2.33e+01 | 3.61e+01 | 2.51e+01 | 2.44e+02 | 1.36e+02 | 1.26e+02 | 1.58e+02 | 1.16e+02 | 1.13e+02 | 1.11e+02 | 0 | 0 | 0 |
| F23 | 2.42e+02 | 2.05e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.42e+02 | 2.38e+02 | 2.42e+02 | 7.23e-03 | 1.23e+01 | 4.24e-03 | 0 | 0 | 0 |
| F24 | 1.16e+02 | 1.10e+02 | 1.12e+02 | 1.32e+02 | 1.18e+02 | 1.21e+02 | 1.31e+02 | 1.18e+02 | 1.24e+02 | 8.27e+00 | 5.54e+00 | 9.64e+00 | 0 | 0 | 0 |
| F25 | 1.48e+02 | 1.56e+02 | 1.43e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 1.94e+02 | 1.98e+02 | 1.97e+02 | 1.71e+01 | 1.17e+01 | 1.49e+01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 3.39e-02 | 6.69e-02 | 5.49e-02 | 0 | 0 | 0 |
| F27 | 3.97e+00 | 3.43e+00 | 3.93e+00 | 5.39e+00 | 5.21e+00 | 5.23e+00 | 1.12e+02 | 5.79e+01 | 5.73e+01 | 1.83e+02 | 1.39e+02 | 1.38e+02 | 0 | 0 | 0 |
| F28 | 3.74e+02 | 3.69e+02 | 3.72e+02 | 4.03e+02 | 3.72e+02 | 3.75e+02 | 4.47e+02 | 3.91e+02 | 4.09e+02 | 8.05e+01 | 4.06e+01 | 5.79e+01 | 0 | 0 | 0 |
| F29 | 4.51e+06 | 4.50e+06 | 4.51e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.63e+06 | 5.15e+06 | 5.34e+06 | 7.63e+05 | 3.35e+05 | 6.95e+05 | 0 | 0 | 0 |
| F2 | 1.55e+06 | 6.18e+03 | 2.67e+05 | 5.86e+06 | **1.93e+04** | 7.42e+05 | 6.58e+06 | **3.67e+04** | 9.64e+05 | 2.94e+06 | 5.22e+04 | 6.05e+05 | 0 | 0 | 0 |
| F30 | 6.69e+03 | 5.50e+03 | 6.49e+03 | 9.93e+04 | 6.63e+04 | 7.29e+04 | 1.53e+05 | 7.23e+04 | 1.23e+05 | 1.36e+05 | 5.79e+04 | 1.04e+05 | 0 | 0 | 0 |
| F3 | 1.45e+02 | 1.15e+02 | 5.64e+02 | 1.52e+03 | 1.27e+03 | 1.73e+03 | 1.55e+03 | 1.83e+03 | 1.90e+03 | 1.03e+03 | 1.82e+03 | 9.30e+02 | 0 | 0 | 0 |
| F4 | 9.05e+00 | 1.15e+00 | 2.48e+00 | 3.53e+01 | 3.48e+01 | 3.50e+01 | 3.04e+01 | 2.77e+01 | 2.81e+01 | 1.05e+01 | 1.62e+01 | 1.28e+01 | 0 | 0 | 0 |
| F5 | 6.16e+00 | 5.95e+00 | 4.26e+00 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 1.94e+01 | 1.94e+01 | 1.94e+01 | 3.68e+00 | 3.74e+00 | 4.17e+00 | 0 | 0 | 0 |
| F6 | 1.39e+00 | 5.66e-01 | 1.08e+00 | 1.96e+00 | 1.69e+00 | 1.62e+00 | 2.19e+00 | 1.92e+00 | 1.97e+00 | 7.37e-01 | 1.06e+00 | 1.01e+00 | 0 | 0 | 0 |
| F7 | 1.09e+00 | 1.01e-01 | 7.37e-01 | 1.17e+00 | **5.04e-01** | 1.01e+00 | 1.18e+00 | **4.79e-01** | 9.92e-01 | 5.89e-02 | 1.92e-01 | 1.10e-01 | 0 | 0 | 0 |
| F8 | 1.02e+01 | 2.20e+00 | 4.82e+00 | 2.24e+01 | 9.59e+00 | 1.70e+01 | 2.10e+01 | 1.12e+01 | 1.69e+01 | 7.58e+00 | 7.11e+00 | 6.57e+00 | 0 | 0 | 0 |
| F9 | 6.10e+00 | 4.08e+00 | 6.97e+00 | 2.38e+01 | 1.28e+01 | 2.29e+01 | 2.34e+01 | 1.64e+01 | 2.24e+01 | 7.47e+00 | 1.05e+01 | 8.85e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 2.12e+03 | 1.77e+03 | 1.37e+03 | 3.53e+03 | 3.48e+03 | 3.52e+03 | 3.54e+03 | 3.52e+03 | 3.32e+03 | 5.85e+02 | 6.45e+02 | 7.72e+02 | 0 | 0 | 0 |
| F11 | 2.90e+03 | 3.29e+03 | 2.34e+03 | 3.89e+03 | 3.92e+03 | 3.75e+03 | 3.68e+03 | 3.96e+03 | 3.64e+03 | 5.38e+02 | 2.55e+02 | 6.67e+02 | 0 | 0 | 0 |
| F12 | 1.52e+00 | 1.52e+00 | 1.48e+00 | 2.30e+00 | 2.36e+00 | 2.08e+00 | 2.16e+00 | 2.34e+00 | 2.07e+00 | 3.92e-01 | 3.68e-01 | 3.92e-01 | 0 | 0 | 0 |
| F13 | 2.31e-01 | 2.04e-01 | 2.19e-01 | 3.05e-01 | 4.16e-01 | 3.17e-01 | 3.26e-01 | 4.05e-01 | 3.19e-01 | 5.87e-02 | 1.25e-01 | 6.27e-02 | 0 | 0 | 0 |
| F14 | 3.13e-01 | 2.88e-01 | 3.07e-01 | 3.61e-01 | 3.29e-01 | 3.67e-01 | 4.16e-01 | 3.79e-01 | 4.59e-01 | 1.58e-01 | 1.23e-01 | 1.89e-01 | 0 | 0 | 0 |
| F15 | 9.20e+00 | 6.91e+00 | 7.83e+00 | 1.08e+01 | 1.20e+01 | 9.87e+00 | 1.13e+01 | 1.13e+01 | 9.66e+00 | 1.32e+00 | 2.99e+00 | 1.13e+00 | 0 | 0 | 0 |
| F16 | 6.37e+00 | 6.78e+00 | 6.10e+00 | 7.07e+00 | 7.09e+00 | 7.14e+00 | 7.03e+00 | 7.19e+00 | 7.09e+00 | 3.94e-01 | 3.07e-01 | 3.25e-01 | 0 | 0 | 0 |
| F17 | 9.48e+04 | 4.17e+04 | 6.24e+04 | 1.57e+05 | 1.58e+05 | 1.45e+05 | 2.21e+05 | 2.59e+05 | 1.66e+05 | 1.35e+05 | 2.75e+05 | 8.90e+04 | 0 | 0 | 0 |
| F18 | 3.34e+05 | 2.56e+04 | 9.12e+04 | 5.18e+05 | **4.64e+04** | 1.56e+05 | 6.62e+05 | **5.05e+04** | 1.64e+05 | 4.52e+05 | 1.51e+04 | 6.21e+04 | 0 | 0 | 0 |
| F19 | 4.93e+01 | 1.26e+01 | 2.21e+01 | 2.28e+02 | **1.55e+01** | 6.44e+01 | 3.28e+02 | **1.68e+01** | 7.63e+01 | 3.04e+02 | 4.33e+00 | 5.30e+01 | 0 | 0 | 0 |
| F1 | 3.92e+06 | 4.76e+05 | 1.76e+06 | 1.07e+07 | **2.19e+06** | 7.70e+06 | 1.12e+07 | **2.24e+06** | 8.82e+06 | 5.09e+06 | 1.09e+06 | 4.76e+06 | 0 | 0 | 0 |
| F20 | 6.04e+04 | 3.64e+04 | 3.34e+04 | 1.15e+05 | 6.43e+04 | 1.02e+05 | 1.20e+05 | 7.08e+04 | 1.01e+05 | 4.28e+04 | 2.74e+04 | 4.88e+04 | 0 | 0 | 0 |
| F21 | 5.12e+05 | 2.91e+04 | 6.92e+04 | 1.07e+06 | **1.90e+05** | 1.03e+06 | 1.27e+06 | **2.82e+05** | 1.30e+06 | 7.55e+05 | 2.47e+05 | 1.01e+06 | 0 | 0 | 0 |
| F22 | 7.42e+02 | 1.32e+02 | 1.18e+03 | 1.96e+03 | **5.84e+02** | 2.06e+03 | 1.89e+03 | **6.89e+02** | 2.26e+03 | 7.45e+02 | 3.85e+02 | 1.03e+03 | 0 | 0 | 0 |
| F23 | 1.99e+02 | 1.99e+02 | 2.04e+02 | 2.22e+02 | 2.21e+02 | 2.23e+02 | 2.18e+02 | 2.16e+02 | 2.19e+02 | 8.23e+00 | 8.59e+00 | 6.57e+00 | 0 | 0 | 0 |
| F24 | 2.14e+02 | 2.15e+02 | 2.15e+02 | 2.17e+02 | 2.21e+02 | 2.16e+02 | 2.16e+02 | 2.21e+02 | 2.17e+02 | 1.15e+00 | 3.92e+00 | 1.44e+00 | 0 | 0 | 0 |
| F25 | 2.05e+02 | 2.04e+02 | 2.04e+02 | 2.06e+02 | 2.06e+02 | 2.05e+02 | 2.06e+02 | 2.06e+02 | 2.05e+02 | 1.24e+00 | 1.50e+00 | 9.48e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.02e-01 | 5.54e-02 | 8.39e-02 | 0 | 0 | 0 |
| F27 | 4.03e+02 | 4.02e+02 | 4.02e+02 | 4.10e+02 | 4.04e+02 | 4.08e+02 | 4.17e+02 | 4.14e+02 | 4.11e+02 | 2.89e+01 | 3.44e+01 | 7.12e+00 | 0 | 0 | 0 |
| F28 | 8.07e+02 | 6.47e+02 | 6.58e+02 | 9.38e+02 | 7.45e+02 | 8.39e+02 | 1.01e+03 | 8.07e+02 | 8.89e+02 | 2.13e+02 | 1.45e+02 | 2.23e+02 | 0 | 0 | 0 |
| F29 | 8.77e+03 | 8.70e+03 | 1.35e+04 | 1.48e+05 | 2.78e+04 | 3.02e+04 | 1.72e+05 | 3.98e+04 | 5.52e+04 | 1.86e+05 | 3.39e+04 | 7.27e+04 | 0 | 0 | 0 |
| F2 | 4.98e+07 | 1.30e+07 | 1.81e+07 | 1.13e+08 | **2.80e+07** | 1.03e+08 | 1.15e+08 | **3.42e+07** | 9.73e+07 | 4.70e+07 | 1.62e+07 | 5.74e+07 | 0 | 0 | 0 |
| F30 | 3.60e+05 | 3.94e+05 | 2.39e+05 | 3.08e+06 | 2.49e+06 | 4.57e+06 | 9.48e+06 | 3.55e+06 | 2.93e+07 | 1.30e+07 | 2.61e+06 | 4.14e+07 | 0 | 0 | 0 |
| F3 | 2.40e+03 | 2.63e+03 | 3.50e+03 | 7.41e+03 | 7.63e+03 | 8.20e+03 | 7.86e+03 | 7.46e+03 | 8.07e+03 | 3.35e+03 | 3.13e+03 | 2.62e+03 | 0 | 0 | 0 |
| F4 | 4.02e+01 | 3.24e+01 | 4.52e+01 | 1.05e+02 | 9.96e+01 | 9.68e+01 | 1.12e+02 | 1.01e+02 | 1.05e+02 | 4.83e+01 | 4.34e+01 | 4.73e+01 | 0 | 0 | 0 |
| F5 | 2.06e+01 | 2.07e+01 | 2.06e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 2.08e+01 | 8.02e-02 | 3.91e-02 | 7.53e-02 | 0 | 0 | 0 |
| F6 | 7.06e+00 | 4.54e+00 | 5.25e+00 | 9.12e+00 | 7.09e+00 | 7.85e+00 | 9.35e+00 | 7.41e+00 | 7.86e+00 | 1.35e+00 | 1.47e+00 | 1.51e+00 | 0 | 0 | 0 |
| F7 | 1.82e+00 | 1.19e+00 | 1.18e+00 | 2.55e+00 | **1.46e+00** | 2.09e+00 | 2.58e+00 | **1.50e+00** | 2.47e+00 | 4.94e-01 | 2.51e-01 | 9.52e-01 | 0 | 0 | 0 |
| F8 | 7.15e+01 | 3.33e+01 | 1.80e+01 | 9.60e+01 | 4.34e+01 | 7.71e+01 | 9.45e+01 | 5.01e+01 | 6.88e+01 | 1.42e+01 | 1.92e+01 | 3.01e+01 | 0 | 0 | 0 |
| F9 | 6.06e+01 | 3.29e+01 | 5.02e+01 | 9.91e+01 | 4.86e+01 | 8.21e+01 | 9.60e+01 | 5.83e+01 | 8.42e+01 | 1.79e+01 | 2.63e+01 | 2.22e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 4.37e+03 | 4.87e+03 | 5.30e+03 | 6.13e+03 | 6.40e+03 | 6.61e+03 | 6.27e+03 | 6.26e+03 | 6.46e+03 | 1.08e+03 | 6.44e+02 | 7.29e+02 | 0 | 0 | 0 |
| F11 | 5.88e+03 | 6.12e+03 | 4.66e+03 | 7.01e+03 | 7.41e+03 | 7.08e+03 | 6.95e+03 | 7.32e+03 | 7.04e+03 | 5.84e+02 | 4.62e+02 | 7.98e+02 | 0 | 0 | 0 |
| F12 | 2.04e+00 | 2.04e+00 | 2.04e+00 | 2.88e+00 | 3.23e+00 | 2.85e+00 | 2.78e+00 | 3.08e+00 | 2.86e+00 | 4.45e-01 | 4.00e-01 | 3.58e-01 | 0 | 0 | 0 |
| F13 | 4.05e-01 | 3.28e-01 | 3.40e-01 | 5.15e-01 | 4.97e-01 | 4.34e-01 | 5.16e-01 | 4.99e-01 | 4.42e-01 | 6.94e-02 | 1.08e-01 | 7.10e-02 | 0 | 0 | 0 |
| F14 | 2.72e-01 | 2.85e-01 | 2.82e-01 | 3.74e-01 | 3.55e-01 | 3.55e-01 | 4.34e-01 | 4.13e-01 | 6.78e-01 | 1.92e-01 | 1.65e-01 | 1.24e+00 | 0 | 0 | 0 |
| F15 | 2.02e+01 | 2.32e+01 | 1.71e+01 | 2.77e+01 | 6.00e+01 | 2.76e+01 | 2.92e+01 | 5.88e+01 | 2.86e+01 | 8.67e+00 | 3.24e+01 | 9.33e+00 | 0 | 0 | 0 |
| F16 | 1.16e+01 | 1.15e+01 | 1.14e+01 | 1.23e+01 | 1.27e+01 | 1.21e+01 | 1.22e+01 | 1.25e+01 | 1.20e+01 | 3.91e-01 | 4.57e-01 | 3.96e-01 | 0 | 0 | 0 |
| F17 | 3.32e+05 | 1.09e+05 | 2.44e+05 | 1.49e+06 | 9.81e+05 | 9.33e+05 | 1.44e+06 | 1.14e+06 | 1.19e+06 | 7.31e+05 | 8.20e+05 | 8.40e+05 | 0 | 0 | 0 |
| F18 | 1.07e+06 | 4.74e+04 | 2.92e+05 | 5.77e+06 | **7.35e+04** | 9.65e+05 | 6.38e+06 | **7.18e+04** | 9.84e+05 | 3.06e+06 | 1.22e+04 | 3.81e+05 | 0 | 0 | 0 |
| F19 | 3.72e+03 | 3.69e+01 | 2.76e+02 | 1.50e+04 | **2.59e+02** | 3.10e+03 | 8.64e+04 | **1.09e+03** | 7.11e+04 | 1.30e+05 | 2.17e+03 | 1.17e+05 | 0 | 0 | 0 |
| F1 | 2.36e+07 | 2.66e+07 | 1.19e+07 | 5.30e+07 | 5.46e+07 | 4.35e+07 | 5.65e+07 | 5.63e+07 | 4.65e+07 | 2.41e+07 | 2.15e+07 | 1.69e+07 | 0 | 0 | 0 |
| F20 | 9.02e+04 | 6.75e+04 | 7.08e+04 | 3.16e+05 | 1.04e+05 | 1.20e+05 | 3.75e+05 | 1.09e+05 | 4.13e+05 | 2.41e+05 | 2.74e+04 | 1.14e+06 | 0 | 0 | 0 |
| F21 | 3.63e+05 | 9.20e+04 | 1.33e+05 | 1.12e+06 | 7.81e+05 | 1.23e+06 | 1.29e+06 | 1.05e+06 | 1.60e+06 | 7.08e+05 | 1.10e+06 | 1.39e+06 | 0 | 0 | 0 |
| F22 | 2.30e+03 | 1.30e+03 | 2.28e+03 | 3.29e+03 | **2.53e+03** | 3.77e+03 | 3.48e+03 | **2.53e+03** | 4.18e+03 | 9.57e+02 | 6.01e+02 | 1.45e+03 | 0 | 0 | 0 |
| F23 | 2.39e+02 | 2.40e+02 | 2.41e+02 | **2.44e+02** | 2.49e+02 | 2.47e+02 | **2.44e+02** | 2.48e+02 | 2.48e+02 | 3.23e+00 | 4.51e+00 | 4.80e+00 | 0 | 0 | 0 |
| F24 | 2.31e+02 | 2.45e+02 | 2.42e+02 | 2.45e+02 | 2.54e+02 | 2.48e+02 | 2.43e+02 | 2.54e+02 | 2.47e+02 | 5.91e+00 | 4.91e+00 | 3.89e+00 | 0 | 0 | 0 |
| F25 | 2.18e+02 | 2.16e+02 | 2.14e+02 | 2.21e+02 | 2.27e+02 | 2.22e+02 | 2.22e+02 | 2.26e+02 | 2.22e+02 | 2.92e+00 | 4.61e+00 | 3.73e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.00e+02 | 9.23e-02 | 1.16e-01 | 1.12e-01 | 0 | 0 | 0 |
| F27 | 4.74e+02 | 4.83e+02 | 4.47e+02 | 7.80e+02 | 8.12e+02 | 7.57e+02 | 7.91e+02 | 8.00e+02 | 7.23e+02 | 1.42e+02 | 1.16e+02 | 1.23e+02 | 0 | 0 | 0 |
| F28 | 1.29e+03 | 1.02e+03 | 1.11e+03 | 1.75e+03 | 1.14e+03 | 1.38e+03 | 2.35e+03 | 1.46e+03 | 1.62e+03 | 1.30e+03 | 7.56e+02 | 8.75e+02 | 0 | 0 | 0 |
| F29 | 3.83e+05 | 8.41e+05 | 1.63e+06 | 1.26e+07 | 1.27e+07 | 1.72e+07 | 1.59e+07 | 1.30e+07 | 1.80e+07 | 1.90e+07 | 8.66e+06 | 1.43e+07 | 0 | 0 | 0 |
| F2 | 3.55e+08 | 7.90e+08 | 2.26e+08 | 1.03e+09 | 1.25e+09 | 8.11e+08 | 1.13e+09 | 1.33e+09 | 1.11e+09 | 5.54e+08 | 4.05e+08 | 7.69e+08 | 0 | 0 | 0 |
| F30 | 4.04e+07 | 2.94e+07 | 9.30e+07 | 2.77e+08 | **1.44e+08** | 2.22e+08 | 2.86e+08 | **1.52e+08** | 2.49e+08 | 1.35e+08 | 8.03e+07 | 1.17e+08 | 0 | 0 | 0 |
| F3 | 9.33e+03 | 1.91e+04 | 1.37e+04 | 2.73e+04 | 2.97e+04 | 2.51e+04 | 2.63e+04 | 3.17e+04 | 2.62e+04 | 8.27e+03 | 9.48e+03 | 7.88e+03 | 0 | 0 | 0 |
| F4 | 1.23e+02 | 1.43e+02 | 1.82e+02 | 2.26e+02 | 2.31e+02 | 2.37e+02 | 2.38e+02 | 2.55e+02 | 2.47e+02 | 5.57e+01 | 8.34e+01 | 4.54e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.09e+01 | 2.09e+01 | 2.11e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.38e-02 | 5.29e-02 | 4.81e-02 | 0 | 0 | 0 |
| F6 | 1.51e+01 | 1.79e+01 | 1.54e+01 | 2.06e+01 | 2.18e+01 | 2.00e+01 | 2.05e+01 | 2.23e+01 | 1.98e+01 | 2.73e+00 | 3.28e+00 | 2.96e+00 | 0 | 0 | 0 |
| F7 | 5.00e+00 | 5.30e+00 | 4.28e+00 | 9.81e+00 | 1.08e+01 | 7.87e+00 | 1.01e+01 | 1.08e+01 | 9.24e+00 | 3.73e+00 | 3.15e+00 | 3.88e+00 | 0 | 0 | 0 |
| F8 | 1.29e+02 | 8.04e+01 | 9.20e+01 | 1.89e+02 | 1.27e+02 | 1.59e+02 | 1.79e+02 | 1.20e+02 | 1.52e+02 | 2.73e+01 | 2.66e+01 | 3.75e+01 | 0 | 0 | 0 |
| F9 | 1.52e+02 | 9.54e+01 | 1.05e+02 | 1.94e+02 | 1.44e+02 | 2.02e+02 | 1.91e+02 | 1.50e+02 | 1.80e+02 | 2.41e+01 | 3.86e+01 | 4.35e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 9.24e+03 | 9.39e+03 | 9.51e+03 | 1.30e+04 | 1.26e+04 | 1.34e+04 | 1.27e+04 | 1.25e+04 | 1.30e+04 | 1.42e+03 | 1.08e+03 | 1.31e+03 | 0 | 0 | 0 |
| F11 | 1.20e+04 | 1.03e+04 | 1.07e+04 | 1.35e+04 | 1.41e+04 | 1.40e+04 | 1.36e+04 | 1.37e+04 | 1.37e+04 | 7.79e+02 | 1.09e+03 | 1.01e+03 | 0 | 0 | 0 |
| F12 | 3.33e+00 | 3.54e+00 | 3.28e+00 | 4.11e+00 | 4.09e+00 | 4.06e+00 | 4.01e+00 | 4.11e+00 | 4.06e+00 | 3.18e-01 | 2.54e-01 | 4.14e-01 | 0 | 0 | 0 |
| F13 | 5.32e-01 | 5.19e-01 | 4.86e-01 | 7.34e-01 | 8.76e-01 | 6.37e-01 | 9.80e-01 | 1.28e+00 | 7.95e-01 | 5.71e-01 | 7.88e-01 | 4.80e-01 | 0 | 0 | 0 |
| F14 | 4.07e+00 | 2.03e+01 | 8.89e+00 | 1.71e+01 | 2.79e+01 | 2.10e+01 | 1.81e+01 | 3.00e+01 | 2.09e+01 | 8.47e+00 | 5.75e+00 | 8.40e+00 | 0 | 0 | 0 |
| F15 | 3.10e+02 | 5.49e+02 | 6.55e+02 | 1.63e+03 | 3.49e+03 | 2.48e+03 | 2.78e+03 | 5.33e+03 | 3.35e+03 | 3.34e+03 | 4.93e+03 | 3.48e+03 | 0 | 0 | 0 |
| F16 | 2.15e+01 | 2.15e+01 | 2.13e+01 | 2.20e+01 | 2.22e+01 | 2.22e+01 | 2.21e+01 | 2.23e+01 | 2.22e+01 | 5.21e-01 | 4.16e-01 | 6.31e-01 | 0 | 0 | 0 |
| F17 | 2.54e+06 | 2.39e+06 | 2.01e+06 | 6.83e+06 | 7.52e+06 | 6.29e+06 | 7.29e+06 | 7.13e+06 | 6.78e+06 | 3.79e+06 | 3.37e+06 | 3.82e+06 | 0 | 0 | 0 |
| F18 | 8.22e+06 | 5.53e+05 | 2.61e+06 | 1.60e+07 | **9.80e+05** | 4.54e+06 | 1.76e+07 | **1.13e+06** | 4.95e+06 | 7.13e+06 | 4.41e+05 | 1.73e+06 | 0 | 0 | 0 |
| F19 | 1.54e+04 | 1.15e+03 | 2.20e+03 | 7.44e+04 | 5.50e+03 | 1.39e+04 | 8.74e+04 | 2.17e+04 | 7.66e+04 | 5.97e+04 | 3.79e+04 | 1.45e+05 | 0 | 0 | 0 |
| F1 | 7.89e+07 | 7.07e+07 | 7.30e+07 | 1.24e+08 | 1.46e+08 | 1.46e+08 | 1.53e+08 | 1.55e+08 | 1.55e+08 | 5.59e+07 | 4.91e+07 | 5.78e+07 | 0 | 0 | 0 |
| F20 | 3.92e+05 | 1.85e+05 | 9.47e+04 | 3.82e+06 | 1.33e+06 | 1.45e+08 | 5.49e+08 | 1.22e+08 | 8.78e+08 | 9.74e+08 | 3.62e+08 | 1.29e+09 | 0 | 0 | 0 |
| F21 | 3.12e+06 | 4.92e+06 | 3.79e+06 | 1.96e+07 | 1.09e+07 | 2.03e+07 | 2.18e+07 | 1.27e+07 | 2.09e+07 | 1.52e+07 | 7.47e+06 | 1.26e+07 | 0 | 0 | 0 |
| F22 | 4.57e+03 | 3.34e+03 | 3.63e+03 | 6.36e+03 | 4.39e+03 | 5.28e+03 | 1.21e+04 | 4.56e+03 | 5.34e+03 | 1.21e+04 | 8.68e+02 | 9.50e+02 | 0 | 0 | 0 |
| F23 | 2.44e+02 | 2.57e+02 | 2.50e+02 | **2.50e+02** | 2.68e+02 | 2.62e+02 | **2.51e+02** | 2.70e+02 | 2.62e+02 | 3.77e+00 | 9.93e+00 | 6.42e+00 | 0 | 0 | 0 |
| F24 | 3.20e+02 | 3.39e+02 | 3.21e+02 | 3.26e+02 | 3.50e+02 | 3.33e+02 | 3.26e+02 | 3.51e+02 | 3.33e+02 | 5.69e+00 | 8.73e+00 | 7.38e+00 | 0 | 0 | 0 |
| F25 | 2.39e+02 | 2.53e+02 | 2.40e+02 | 2.51e+02 | 2.65e+02 | 2.53e+02 | 2.52e+02 | 2.64e+02 | 2.55e+02 | 6.89e+00 | 7.64e+00 | 9.38e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.22e+02 | 1.01e+02 | 1.08e+02 | 4.34e+01 | 1.08e+00 | 2.69e+01 | 0 | 0 | 0 |
| F27 | 9.09e+02 | 9.53e+02 | 1.26e+03 | 1.45e+03 | 1.45e+03 | 1.47e+03 | 1.43e+03 | 1.42e+03 | 1.49e+03 | 1.71e+02 | 1.50e+02 | 2.39e+02 | 0 | 0 | 0 |
| F28 | 3.77e+03 | 1.98e+03 | 2.35e+03 | 4.95e+03 | **2.78e+03** | 4.31e+03 | 5.33e+03 | **2.90e+03** | 4.22e+03 | 1.01e+03 | 7.10e+02 | 1.19e+03 | 0 | 0 | 0 |
| F29 | 6.11e+07 | 1.02e+08 | 1.19e+08 | 1.94e+08 | 1.99e+08 | 2.46e+08 | 1.88e+08 | 2.35e+08 | 2.56e+08 | 8.87e+07 | 1.12e+08 | 9.53e+07 | 0 | 0 | 0 |
| F2 | 4.77e+09 | 6.29e+09 | 2.93e+09 | 1.04e+10 | 1.10e+10 | 8.17e+09 | 1.04e+10 | 1.12e+10 | 8.67e+09 | 4.45e+09 | 2.87e+09 | 3.89e+09 | 0 | 0 | 0 |
| F30 | 1.06e+08 | 2.36e+08 | 3.03e+08 | 5.88e+08 | 6.37e+08 | 1.09e+09 | 7.94e+08 | 6.78e+08 | 1.31e+09 | 5.61e+08 | 2.94e+08 | 7.34e+08 | 0 | 0 | 0 |
| F3 | 4.52e+04 | 6.29e+04 | 4.44e+04 | 6.40e+04 | 9.12e+04 | 7.81e+04 | 6.87e+04 | 8.70e+04 | 7.41e+04 | 1.44e+04 | 1.65e+04 | 1.63e+04 | 0 | 0 | 0 |
| F4 | 8.12e+02 | 8.96e+02 | 7.26e+02 | 1.02e+03 | 1.41e+03 | 1.14e+03 | 1.21e+03 | 1.39e+03 | 1.15e+03 | 4.44e+02 | 3.05e+02 | 2.81e+02 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.34e-02 | 4.99e-02 | 3.38e-02 | 0 | 0 | 0 |
| F6 | 4.23e+01 | 4.50e+01 | 4.16e+01 | 4.67e+01 | 4.82e+01 | 4.75e+01 | 4.66e+01 | 4.87e+01 | 4.72e+01 | 2.71e+00 | 2.41e+00 | 3.01e+00 | 0 | 0 | 0 |
| F7 | 3.75e+01 | 5.60e+01 | 3.15e+01 | 7.74e+01 | 9.37e+01 | 9.32e+01 | 8.72e+01 | 9.35e+01 | 9.28e+01 | 3.85e+01 | 2.43e+01 | 3.59e+01 | 0 | 0 | 0 |
| F8 | 3.39e+02 | 2.22e+02 | 2.50e+02 | 3.87e+02 | 3.10e+02 | 3.52e+02 | 3.91e+02 | 3.14e+02 | 3.48e+02 | 2.86e+01 | 5.53e+01 | 6.18e+01 | 0 | 0 | 0 |
| F9 | 3.60e+02 | 2.97e+02 | 2.96e+02 | 4.16e+02 | 3.84e+02 | 3.83e+02 | 4.24e+02 | 3.67e+02 | 3.77e+02 | 3.45e+01 | 4.56e+01 | 5.24e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 2.72e+04 | 2.61e+04 | 2.59e+04 | 3.01e+04 | 2.92e+04 | 3.02e+04 | 3.00e+04 | 2.92e+04 | 2.96e+04 | 1.46e+03 | 1.79e+03 | 1.92e+03 | 0 | 0 | 0 |
| F11 | 2.95e+04 | 2.65e+04 | 2.71e+04 | 3.09e+04 | 3.16e+04 | 3.11e+04 | 3.09e+04 | 3.09e+04 | 3.07e+04 | 9.50e+02 | 1.81e+03 | 1.25e+03 | 0 | 0 | 0 |
| F12 | 4.29e+00 | 4.40e+00 | 3.71e+00 | 4.68e+00 | 4.77e+00 | 4.72e+00 | 4.69e+00 | 4.79e+00 | 4.63e+00 | 2.57e-01 | 2.02e-01 | 3.58e-01 | 0 | 0 | 0 |
| F13 | 3.38e+00 | 4.28e+00 | 3.55e+00 | 4.22e+00 | 4.53e+00 | 4.32e+00 | 4.20e+00 | 4.69e+00 | 4.27e+00 | 3.61e-01 | 3.80e-01 | 3.76e-01 | 0 | 0 | 0 |
| F14 | 1.52e+02 | 1.92e+02 | 1.24e+02 | 1.93e+02 | 2.34e+02 | 1.97e+02 | 2.00e+02 | 2.35e+02 | 2.01e+02 | 3.38e+01 | 3.38e+01 | 3.66e+01 | 0 | 0 | 0 |
| F15 | 2.88e+04 | 1.53e+05 | 2.65e+04 | 1.52e+05 | 3.54e+05 | 1.19e+05 | 1.84e+05 | 4.58e+05 | 1.81e+05 | 1.28e+05 | 2.73e+05 | 1.37e+05 | 0 | 0 | 0 |
| F16 | 4.53e+01 | 4.62e+01 | 4.58e+01 | 4.66e+01 | 4.71e+01 | 4.69e+01 | 4.65e+01 | 4.69e+01 | 4.68e+01 | 5.42e-01 | 3.76e-01 | 4.42e-01 | 0 | 0 | 0 |
| F17 | 1.98e+07 | 4.84e+07 | 1.81e+07 | 4.82e+07 | 7.08e+07 | 4.75e+07 | 5.83e+07 | 7.65e+07 | 5.64e+07 | 3.37e+07 | 2.67e+07 | 2.61e+07 | 0 | 0 | 0 |
| F18 | 9.45e+07 | 2.16e+08 | 6.21e+07 | 1.92e+08 | 3.94e+08 | 1.39e+08 | 2.06e+08 | 3.96e+08 | 1.62e+08 | 8.29e+07 | 1.55e+08 | 1.07e+08 | 0 | 0 | 0 |
| F19 | 4.25e+05 | 1.81e+06 | 3.34e+05 | 2.02e+06 | 8.65e+06 | 1.37e+06 | 2.01e+06 | 1.19e+07 | 1.52e+06 | 1.17e+06 | 1.03e+07 | 1.00e+06 | 0 | 0 | 0 |
| F1 | 3.99e+08 | 4.12e+08 | 4.86e+08 | 6.72e+08 | 8.29e+08 | 6.94e+08 | 6.83e+08 | 7.83e+08 | 7.02e+08 | 1.87e+08 | 1.75e+08 | 1.83e+08 | 0 | 0 | 0 |
| F20 | 1.02e+08 | 3.92e+10 | 7.18e+08 | 2.15e+10 | 1.40e+11 | 4.86e+09 | 5.88e+10 | 3.49e+11 | 3.38e+10 | 7.80e+10 | 5.65e+11 | 7.13e+10 | 0 | 0 | 0 |
| F21 | 4.61e+07 | 7.23e+07 | 4.29e+07 | 1.20e+08 | 2.39e+08 | 1.75e+08 | 1.24e+08 | 2.55e+08 | 1.61e+08 | 6.91e+07 | 1.19e+08 | 7.91e+07 | 0 | 0 | 0 |
| F22 | 1.49e+04 | 7.88e+04 | 8.61e+03 | 6.53e+05 | 5.63e+06 | 3.41e+04 | 1.12e+06 | 2.20e+07 | 3.41e+05 | 1.63e+06 | 4.51e+07 | 6.76e+05 | 0 | 0 | 0 |
| F23 | 2.64e+02 | 2.90e+02 | 2.81e+02 | **2.70e+02** | 3.15e+02 | 3.01e+02 | **2.73e+02** | 3.17e+02 | 3.05e+02 | 8.01e+00 | 2.06e+01 | 1.59e+01 | 0 | 0 | 0 |
| F24 | 5.45e+02 | 6.10e+02 | 5.73e+02 | **5.63e+02** | 6.68e+02 | 6.03e+02 | **5.65e+02** | 6.71e+02 | 6.08e+02 | 1.07e+01 | 3.80e+01 | 2.50e+01 | 0 | 0 | 0 |
| F25 | 3.30e+02 | 3.44e+02 | 3.32e+02 | 3.64e+02 | 3.75e+02 | 3.73e+02 | 3.61e+02 | 3.79e+02 | 3.76e+02 | 1.70e+01 | 2.70e+01 | 2.01e+01 | 0 | 0 | 0 |
| F26 | 2.17e+02 | 2.23e+02 | 2.26e+02 | **2.25e+02** | 2.32e+02 | 2.40e+02 | **2.25e+02** | 2.35e+02 | 2.38e+02 | 5.67e+00 | 9.43e+00 | 6.49e+00 | 0 | 0 | 0 |
| F27 | 2.96e+03 | 3.11e+03 | 2.96e+03 | 3.17e+03 | 3.32e+03 | 3.12e+03 | 3.16e+03 | 3.30e+03 | 3.15e+03 | 1.16e+02 | 1.31e+02 | 1.29e+02 | 0 | 0 | 0 |
| F28 | 1.41e+04 | 8.30e+03 | 1.13e+04 | 1.72e+04 | **1.05e+04** | 1.37e+04 | 1.69e+04 | **1.03e+04** | 1.35e+04 | 1.84e+03 | 1.27e+03 | 1.39e+03 | 0 | 0 | 0 |
| F29 | 2.18e+09 | 2.37e+09 | 2.14e+09 | 3.59e+09 | 4.40e+09 | 3.83e+09 | 3.63e+09 | 4.21e+09 | 3.99e+09 | 8.47e+08 | 9.67e+08 | 1.04e+09 | 0 | 0 | 0 |
| F2 | 4.55e+10 | 6.05e+10 | 5.27e+10 | 6.56e+10 | 7.98e+10 | 6.76e+10 | 6.83e+10 | 8.23e+10 | 7.06e+10 | 1.41e+10 | 1.15e+10 | 1.06e+10 | 0 | 0 | 0 |
| F30 | 1.08e+10 | 6.85e+09 | 9.42e+09 | 1.62e+10 | 2.12e+10 | 2.26e+10 | 1.99e+10 | 2.36e+10 | 2.43e+10 | 1.25e+10 | 1.33e+10 | 1.19e+10 | 0 | 0 | 0 |
| F3 | 1.65e+05 | 2.06e+05 | 1.93e+05 | 2.10e+05 | 2.38e+05 | 2.36e+05 | 2.11e+05 | 2.47e+05 | 2.31e+05 | 2.57e+04 | 3.38e+04 | 2.93e+04 | 0 | 0 | 0 |
| F4 | 4.92e+03 | 5.44e+03 | 5.21e+03 | 6.87e+03 | 9.78e+03 | 7.30e+03 | 7.12e+03 | 9.77e+03 | 7.36e+03 | 1.33e+03 | 2.22e+03 | 1.42e+03 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.32e-02 | 2.17e-02 | 3.00e-02 | 0 | 0 | 0 |
| F6 | 1.01e+02 | 1.13e+02 | 9.74e+01 | 1.10e+02 | 1.20e+02 | 1.17e+02 | 1.15e+02 | 1.21e+02 | 1.17e+02 | 8.76e+00 | 5.82e+00 | 6.80e+00 | 0 | 0 | 0 |
| F7 | 5.46e+02 | 5.62e+02 | 4.71e+02 | 6.59e+02 | 8.36e+02 | 6.67e+02 | 6.71e+02 | 8.15e+02 | 6.76e+02 | 6.84e+01 | 1.04e+02 | 1.12e+02 | 0 | 0 | 0 |
| F8 | 8.54e+02 | 7.73e+02 | 8.10e+02 | 1.01e+03 | 9.50e+02 | 9.39e+02 | 1.00e+03 | 9.36e+02 | 9.39e+02 | 7.93e+01 | 7.61e+01 | 9.14e+01 | 0 | 0 | 0 |
| F9 | 9.77e+02 | 8.81e+02 | 8.98e+02 | 1.09e+03 | 1.03e+03 | 1.06e+03 | 1.10e+03 | 1.07e+03 | 1.03e+03 | 6.36e+01 | 1.15e+02 | 7.59e+01 | 0 | 0 | 0 |

**Table A12. CEC2014, profile 25 × 2000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 1.16e+02 | 6.07e+01 | 5.38e+01 | 6.62e+02 | 1.72e+02 | 6.48e+02 | 6.21e+02 | 3.78e+02 | 5.68e+02 | 3.30e+02 | 3.93e+02 | 4.00e+02 | 0 | 0 | 0 |
| F11 | 2.17e+02 | 2.44e+02 | 2.72e+01 | 1.04e+03 | 1.18e+03 | 6.25e+02 | 9.28e+02 | 9.99e+02 | 7.84e+02 | 4.05e+02 | 4.43e+02 | 4.80e+02 | 0 | 0 | 0 |
| F12 | 9.56e-01 | 1.01e+00 | 9.44e-01 | 1.25e+00 | 1.27e+00 | 1.28e+00 | 1.28e+00 | 1.29e+00 | 1.29e+00 | 1.88e-01 | 1.81e-01 | 1.84e-01 | 0 | 0 | 0 |
| F13 | 1.72e-01 | 8.76e-02 | 1.00e-01 | 2.52e-01 | 1.53e-01 | 1.64e-01 | 2.34e-01 | 1.66e-01 | 1.65e-01 | 3.83e-02 | 6.94e-02 | 3.74e-02 | 0 | 0 | 0 |
| F14 | 1.03e-01 | 1.37e-01 | 1.06e-01 | 1.97e-01 | 2.33e-01 | 1.79e-01 | 2.10e-01 | 2.14e-01 | 2.02e-01 | 7.64e-02 | 5.30e-02 | 7.09e-02 | 0 | 0 | 0 |
| F15 | 2.17e+00 | 6.57e-01 | 1.38e+00 | 3.04e+00 | 1.99e+00 | 2.07e+00 | 2.96e+00 | 1.78e+00 | 2.10e+00 | 3.97e-01 | 7.37e-01 | 5.69e-01 | 0 | 0 | 0 |
| F16 | 1.20e+00 | 1.71e+00 | 1.46e+00 | 2.48e+00 | 2.54e+00 | 2.10e+00 | 2.36e+00 | 2.51e+00 | 2.15e+00 | 4.42e-01 | 3.85e-01 | 4.76e-01 | 0 | 0 | 0 |
| F17 | 5.02e+03 | 1.77e+03 | 4.33e+03 | 1.46e+04 | **3.79e+03** | 9.29e+03 | 1.48e+04 | **4.49e+03** | 1.12e+04 | 8.32e+03 | 2.33e+03 | 6.46e+03 | 0 | 0 | 0 |
| F18 | 7.63e+03 | 1.92e+01 | 7.56e+03 | 2.23e+04 | **6.22e+02** | 2.46e+04 | 2.28e+04 | **6.84e+02** | 2.49e+04 | 8.76e+03 | 6.11e+02 | 8.78e+03 | 0 | 0 | 0 |
| F19 | 1.01e+01 | 2.96e+00 | 6.18e+00 | 1.48e+01 | 6.18e+00 | 9.80e+00 | 1.66e+01 | 7.50e+00 | 1.14e+01 | 6.07e+00 | 4.34e+00 | 5.12e+00 | 0 | 0 | 0 |
| F1 | 2.39e+05 | 3.81e+03 | 1.00e+05 | 1.03e+06 | **3.00e+04** | 5.56e+05 | 9.63e+05 | **4.92e+04** | 9.78e+05 | 4.94e+05 | 5.37e+04 | 9.97e+05 | 0 | 0 | 0 |
| F20 | 6.56e+03 | 1.33e+03 | 4.98e+03 | 2.15e+04 | **1.07e+04** | 2.44e+04 | 2.13e+04 | **1.07e+04** | 2.23e+04 | 8.77e+03 | 7.77e+03 | 1.19e+04 | 0 | 0 | 0 |
| F21 | 1.10e+03 | 6.12e+01 | 1.84e+03 | 5.49e+03 | **3.13e+02** | 6.49e+03 | 5.85e+03 | **3.23e+02** | 6.30e+03 | 3.34e+03 | 1.60e+02 | 3.03e+03 | 0 | 0 | 0 |
| F22 | 2.50e+01 | 2.03e+01 | 2.28e+01 | 2.42e+02 | 2.45e+01 | 2.41e+02 | 1.47e+02 | 1.24e+02 | 1.60e+02 | 1.11e+02 | 1.12e+02 | 1.15e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.42e+02 | 2.17e+02 | 2.42e+02 | 2.31e+02 | 2.10e+01 | 4.69e-08 | 1.88e+01 | 0 | 0 | 0 |
| F24 | 1.07e+02 | 1.08e+02 | 1.08e+02 | 1.24e+02 | 1.14e+02 | 1.16e+02 | 1.23e+02 | 1.15e+02 | 1.18e+02 | 8.51e+00 | 6.90e+00 | 1.00e+01 | 0 | 0 | 0 |
| F25 | 1.59e+02 | 1.90e+02 | 1.60e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 1.98e+02 | 2.00e+02 | 1.98e+02 | 1.08e+01 | 2.89e+00 | 1.04e+01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.18e-02 | 4.90e-02 | 7.45e-02 | 0 | 0 | 0 |
| F27 | 3.74e+00 | 3.41e+00 | 3.46e+00 | 4.00e+02 | 4.00e+02 | 5.64e+00 | 2.16e+02 | 2.15e+02 | 1.90e+02 | 2.05e+02 | 2.05e+02 | 2.05e+02 | 0 | 0 | 0 |
| F28 | 3.79e+02 | 3.69e+02 | 3.58e+02 | 3.89e+02 | 3.78e+02 | 3.70e+02 | 4.07e+02 | 3.98e+02 | 3.84e+02 | 3.57e+01 | 4.60e+01 | 3.65e+01 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | **5.31e+06** | 5.31e+06 | 5.58e+06 | **5.07e+06** | 5.57e+06 | 8.14e+05 | 4.38e+05 | 7.20e+05 | 0 | 0 | 0 |
| F2 | 1.92e+06 | 9.02e+00 | 1.16e+05 | 4.45e+06 | **1.26e+03** | 1.60e+05 | 4.61e+06 | **1.25e+03** | 1.80e+05 | 1.78e+06 | 1.22e+03 | 6.13e+04 | 0 | 0 | 0 |
| F30 | 5.43e+03 | 3.31e+03 | 2.01e+04 | 7.97e+04 | 4.93e+04 | 6.48e+04 | 7.72e+04 | 4.21e+04 | 7.42e+04 | 5.24e+04 | 3.35e+04 | 4.37e+04 | 0 | 0 | 0 |
| F3 | 1.19e+02 | 5.60e+01 | 9.80e+01 | 3.46e+02 | 1.12e+03 | 3.16e+02 | 6.07e+02 | 1.33e+03 | 4.91e+02 | 5.79e+02 | 1.04e+03 | 4.93e+02 | 0 | 0 | 0 |
| F4 | 5.31e+00 | 3.10e-02 | 6.35e+00 | 3.54e+01 | 3.48e+01 | 3.53e+01 | 2.96e+01 | 2.82e+01 | 3.15e+01 | 1.21e+01 | 1.37e+01 | 9.95e+00 | 0 | 0 | 0 |
| F5 | 2.03e+01 | 2.02e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 7.31e-02 | 9.16e-02 | 5.36e-02 | 0 | 0 | 0 |
| F6 | 1.03e+00 | 5.96e-02 | 5.78e-01 | 1.65e+00 | 1.01e+00 | 1.09e+00 | 1.94e+00 | 1.32e+00 | 1.33e+00 | 7.73e-01 | 1.07e+00 | 6.22e-01 | 0 | 0 | 0 |
| F7 | 1.03e+00 | 3.70e-02 | 5.74e-01 | 1.11e+00 | **1.65e-01** | 8.23e-01 | 1.12e+00 | **2.33e-01** | 7.87e-01 | 7.32e-02 | 1.81e-01 | 1.27e-01 | 0 | 0 | 0 |
| F8 | 3.71e+00 | 1.00e+00 | 2.18e+00 | 2.44e+01 | 4.98e+00 | 1.35e+01 | 2.04e+01 | 4.98e+00 | 1.75e+01 | 8.66e+00 | 2.26e+00 | 1.16e+01 | 0 | 0 | 0 |
| F9 | 1.07e+01 | 4.97e+00 | 2.15e+00 | 2.33e+01 | 7.15e+00 | 1.47e+01 | 2.18e+01 | 9.77e+00 | 1.68e+01 | 7.13e+00 | 8.05e+00 | 9.44e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 1.16e+03 | 5.58e+02 | 8.59e+02 | 3.17e+03 | 2.96e+03 | 2.15e+03 | 2.97e+03 | 2.40e+03 | 2.29e+03 | 9.36e+02 | 1.17e+03 | 1.15e+03 | 0 | 0 | 0 |
| F11 | 2.32e+03 | 4.37e+02 | 7.16e+02 | 3.85e+03 | 3.67e+03 | 1.52e+03 | 3.63e+03 | 3.06e+03 | 1.76e+03 | 5.73e+02 | 1.39e+03 | 9.63e+02 | 0 | 0 | 0 |
| F12 | 1.78e+00 | 1.53e+00 | 1.46e+00 | 2.14e+00 | 2.36e+00 | 2.08e+00 | 2.21e+00 | 2.25e+00 | 2.05e+00 | 2.51e-01 | 4.04e-01 | 3.24e-01 | 0 | 0 | 0 |
| F13 | 2.41e-01 | 2.08e-01 | 1.57e-01 | 3.44e-01 | 2.92e-01 | 2.54e-01 | 3.54e-01 | 3.15e-01 | 2.86e-01 | 9.22e-02 | 8.96e-02 | 8.32e-02 | 0 | 0 | 0 |
| F14 | 3.20e-01 | 1.80e-01 | 2.48e-01 | 7.87e-01 | 3.26e-01 | 6.03e-01 | 6.66e-01 | 3.38e-01 | 5.20e-01 | 2.39e-01 | 9.70e-02 | 2.04e-01 | 0 | 0 | 0 |
| F15 | 7.68e+00 | 1.82e+00 | 6.49e+00 | 1.00e+01 | 7.27e+00 | 8.18e+00 | 1.03e+01 | 7.11e+00 | 8.50e+00 | 1.51e+00 | 2.98e+00 | 1.33e+00 | 0 | 0 | 0 |
| F16 | 6.32e+00 | 6.58e+00 | 5.31e+00 | 7.02e+00 | 7.12e+00 | 6.90e+00 | 7.01e+00 | 7.09e+00 | 6.82e+00 | 3.92e-01 | 3.77e-01 | 6.18e-01 | 0 | 0 | 0 |
| F17 | 4.79e+04 | 2.60e+04 | 5.21e+04 | 8.71e+04 | 5.28e+04 | 8.42e+04 | 1.48e+05 | 7.88e+04 | 9.47e+04 | 9.95e+04 | 6.36e+04 | 3.53e+04 | 0 | 0 | 0 |
| F18 | 2.35e+05 | 3.46e+04 | 5.61e+04 | 4.19e+05 | **4.30e+04** | 8.84e+04 | 4.95e+05 | **4.91e+04** | 9.24e+04 | 2.31e+05 | 1.15e+04 | 2.93e+04 | 0 | 0 | 0 |
| F19 | 6.25e+01 | 7.32e+00 | 2.11e+01 | 2.94e+02 | **1.29e+01** | 1.16e+02 | 4.14e+02 | **1.21e+01** | 1.40e+02 | 3.67e+02 | 2.19e+00 | 1.59e+02 | 0 | 0 | 0 |
| F1 | 2.17e+06 | 3.24e+05 | 1.04e+06 | 4.99e+06 | **7.36e+05** | 4.67e+06 | 5.32e+06 | **7.24e+05** | 4.80e+06 | 2.06e+06 | 2.26e+05 | 2.43e+06 | 0 | 0 | 0 |
| F20 | 5.50e+04 | 1.94e+04 | 3.92e+04 | 1.22e+05 | **4.17e+04** | 1.05e+05 | 1.30e+05 | **4.68e+04** | 1.00e+05 | 4.41e+04 | 2.55e+04 | 3.72e+04 | 0 | 0 | 0 |
| F21 | 1.39e+05 | 7.56e+03 | 1.15e+05 | 8.54e+05 | **2.29e+04** | 4.21e+05 | 8.30e+05 | **4.13e+04** | 1.11e+06 | 5.19e+05 | 4.59e+04 | 1.30e+06 | 0 | 0 | 0 |
| F22 | 2.35e+02 | 4.19e+01 | 4.47e+02 | 2.08e+03 | **1.93e+02** | 1.42e+03 | 1.83e+03 | **2.49e+02** | 1.52e+03 | 8.84e+02 | 1.96e+02 | 8.74e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 1.94e+02 | 1.98e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 1.37e+01 | 1.40e+01 | 1.31e+01 | 0 | 0 | 0 |
| F24 | 2.01e+02 | 2.13e+02 | 2.04e+02 | **2.04e+02** | 2.15e+02 | 2.12e+02 | **2.07e+02** | 2.17e+02 | 2.12e+02 | 5.10e+00 | 3.54e+00 | 2.89e+00 | 0 | 0 | 0 |
| F25 | 2.03e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 5.90e-01 | 1.29e+00 | 7.78e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.03e-02 | 8.43e-02 | 9.09e-02 | 0 | 0 | 0 |
| F27 | 4.04e+02 | 3.46e+02 | 3.66e+02 | 4.11e+02 | 4.02e+02 | 4.04e+02 | 4.24e+02 | 4.06e+02 | 4.00e+02 | 3.00e+01 | 2.46e+01 | 1.50e+01 | 0 | 0 | 0 |
| F28 | 7.03e+02 | 5.92e+02 | 5.99e+02 | 7.46e+02 | 7.18e+02 | 6.99e+02 | 7.98e+02 | 6.86e+02 | 7.18e+02 | 1.18e+02 | 6.76e+01 | 8.50e+01 | 0 | 0 | 0 |
| F29 | 1.57e+04 | 2.33e+03 | 4.36e+03 | 4.96e+04 | **5.58e+03** | 9.52e+03 | 4.99e+04 | **7.06e+03** | 3.87e+05 | 2.53e+04 | 4.26e+03 | 1.30e+06 | 0 | 0 | 0 |
| F2 | 3.04e+07 | 1.23e+04 | 4.90e+06 | 6.99e+07 | **2.16e+04** | 3.19e+07 | 8.66e+07 | **3.89e+04** | 4.00e+07 | 5.92e+07 | 3.47e+04 | 2.76e+07 | 0 | 0 | 0 |
| F30 | 1.37e+05 | 1.10e+05 | 6.07e+04 | 3.61e+05 | 1.52e+05 | 2.18e+05 | 6.63e+05 | 2.01e+05 | 1.46e+06 | 5.79e+05 | 1.28e+05 | 2.12e+06 | 0 | 0 | 0 |
| F3 | 1.73e+03 | 3.45e+02 | 1.08e+03 | 4.84e+03 | 4.24e+03 | 3.91e+03 | 5.12e+03 | 4.01e+03 | 4.32e+03 | 2.30e+03 | 3.17e+03 | 2.50e+03 | 0 | 0 | 0 |
| F4 | 2.30e+01 | 8.91e+00 | 2.37e+01 | 4.71e+01 | 2.42e+01 | 4.07e+01 | 5.99e+01 | 4.90e+01 | 5.59e+01 | 3.38e+01 | 3.84e+01 | 3.22e+01 | 0 | 0 | 0 |
| F5 | 2.05e+01 | 2.04e+01 | 2.06e+01 | 2.08e+01 | 2.07e+01 | 2.08e+01 | 2.08e+01 | 2.07e+01 | 2.08e+01 | 8.42e-02 | 9.24e-02 | 6.98e-02 | 0 | 0 | 0 |
| F6 | 3.70e+00 | 2.77e+00 | 2.45e+00 | 5.68e+00 | 4.28e+00 | 4.12e+00 | 5.94e+00 | 4.46e+00 | 4.07e+00 | 1.92e+00 | 1.14e+00 | 8.50e-01 | 0 | 0 | 0 |
| F7 | 1.33e+00 | 5.60e-02 | 1.19e+00 | 2.10e+00 | **1.38e-01** | 1.65e+00 | 2.13e+00 | **1.83e-01** | 1.90e+00 | 6.22e-01 | 1.33e-01 | 8.54e-01 | 0 | 0 | 0 |
| F8 | 4.81e+01 | 1.28e+01 | 1.87e+01 | 7.19e+01 | 2.14e+01 | 3.06e+01 | 7.90e+01 | 2.26e+01 | 4.63e+01 | 2.26e+01 | 6.75e+00 | 3.21e+01 | 0 | 0 | 0 |
| F9 | 4.88e+01 | 1.16e+01 | 1.23e+01 | 9.82e+01 | 3.09e+01 | 2.92e+01 | 9.03e+01 | 3.27e+01 | 5.42e+01 | 1.90e+01 | 1.48e+01 | 3.86e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 2.96e+03 | 2.32e+03 | 2.44e+03 | 5.87e+03 | 6.39e+03 | 3.43e+03 | 5.43e+03 | 5.93e+03 | 4.45e+03 | 1.34e+03 | 1.35e+03 | 1.87e+03 | 0 | 0 | 0 |
| F11 | 5.96e+03 | 5.63e+03 | 4.17e+03 | 7.00e+03 | 7.24e+03 | 6.87e+03 | 6.93e+03 | 7.10e+03 | 6.46e+03 | 5.31e+02 | 7.14e+02 | 1.26e+03 | 0 | 0 | 0 |
| F12 | 2.04e+00 | 2.04e+00 | 2.04e+00 | 2.93e+00 | 2.99e+00 | 2.81e+00 | 2.85e+00 | 2.99e+00 | 2.83e+00 | 3.34e-01 | 3.40e-01 | 4.00e-01 | 0 | 0 | 0 |
| F13 | 3.92e-01 | 3.58e-01 | 3.00e-01 | 4.95e-01 | 4.63e-01 | 3.97e-01 | 5.19e-01 | 4.54e-01 | 4.10e-01 | 9.22e-02 | 7.29e-02 | 1.05e-01 | 0 | 0 | 0 |
| F14 | 2.44e-01 | 2.32e-01 | 2.60e-01 | 4.12e-01 | 3.43e-01 | 4.07e-01 | 5.75e-01 | 3.39e-01 | 5.95e-01 | 3.08e-01 | 6.43e-02 | 3.03e-01 | 0 | 0 | 0 |
| F15 | 1.71e+01 | 7.36e+00 | 1.39e+01 | 2.01e+01 | 2.01e+01 | 1.72e+01 | 2.05e+01 | 1.94e+01 | 1.82e+01 | 1.76e+00 | 5.34e+00 | 2.41e+00 | 0 | 0 | 0 |
| F16 | 1.11e+01 | 1.16e+01 | 1.08e+01 | 1.20e+01 | 1.26e+01 | 1.20e+01 | 1.20e+01 | 1.25e+01 | 1.18e+01 | 4.31e-01 | 5.24e-01 | 4.93e-01 | 0 | 0 | 0 |
| F17 | 1.69e+05 | 8.77e+04 | 1.14e+05 | 6.12e+05 | 2.08e+05 | 8.68e+05 | 9.41e+05 | 3.34e+05 | 9.52e+05 | 7.56e+05 | 2.70e+05 | 6.44e+05 | 0 | 0 | 0 |
| F18 | 9.51e+05 | 4.39e+04 | 1.83e+05 | 3.42e+06 | **7.28e+04** | 2.36e+05 | 3.35e+06 | **7.10e+04** | 2.99e+05 | 1.88e+06 | 1.78e+04 | 1.11e+05 | 0 | 0 | 0 |
| F19 | 1.64e+03 | 1.18e+01 | 8.12e+01 | 8.29e+03 | 1.32e+02 | 3.88e+03 | 3.05e+04 | 2.10e+02 | 2.84e+04 | 4.66e+04 | 2.66e+02 | 4.36e+04 | 0 | 0 | 0 |
| F1 | 1.81e+07 | 6.06e+06 | 4.51e+06 | 3.26e+07 | 1.63e+07 | 2.80e+07 | 3.83e+07 | 2.05e+07 | 3.38e+07 | 1.70e+07 | 1.11e+07 | 2.58e+07 | 0 | 0 | 0 |
| F20 | 6.16e+04 | 5.21e+04 | 7.38e+04 | 1.27e+05 | **8.71e+04** | 1.42e+05 | 1.33e+05 | **9.19e+04** | 1.35e+05 | 3.88e+04 | 3.05e+04 | 4.54e+04 | 0 | 0 | 0 |
| F21 | 2.16e+05 | 3.67e+04 | 1.05e+05 | 5.22e+05 | **5.20e+04** | 5.13e+05 | 6.49e+05 | **9.91e+04** | 8.08e+05 | 3.72e+05 | 9.43e+04 | 5.60e+05 | 0 | 0 | 0 |
| F22 | 1.93e+03 | 2.09e+02 | 1.00e+03 | 3.88e+03 | **1.02e+03** | 3.83e+03 | 3.86e+03 | **1.03e+03** | 3.39e+03 | 1.18e+03 | 4.93e+02 | 1.26e+03 | 0 | 0 | 0 |
| F23 | 2.24e+02 | 2.27e+02 | 2.29e+02 | **2.27e+02** | 2.40e+02 | 2.38e+02 | **2.29e+02** | 2.39e+02 | 2.36e+02 | 4.25e+00 | 3.66e+00 | 4.10e+00 | 0 | 0 | 0 |
| F24 | 2.04e+02 | 2.28e+02 | 2.15e+02 | **2.13e+02** | 2.46e+02 | 2.23e+02 | **2.12e+02** | 2.45e+02 | 2.23e+02 | 3.79e+00 | 7.25e+00 | 4.17e+00 | 0 | 0 | 0 |
| F25 | 2.10e+02 | 2.19e+02 | 2.10e+02 | 2.14e+02 | 2.24e+02 | 2.14e+02 | 2.14e+02 | 2.24e+02 | 2.15e+02 | 2.50e+00 | 3.13e+00 | 3.31e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 9.04e-02 | 1.17e-01 | 9.57e-02 | 0 | 0 | 0 |
| F27 | 5.97e+02 | 4.60e+02 | 5.50e+02 | 6.79e+02 | 7.16e+02 | 6.29e+02 | 6.94e+02 | 7.25e+02 | 6.42e+02 | 5.84e+01 | 1.38e+02 | 7.93e+01 | 0 | 0 | 0 |
| F28 | 1.02e+03 | 7.73e+02 | 8.73e+02 | 1.12e+03 | 9.78e+02 | 9.96e+02 | 1.16e+03 | 9.82e+02 | 1.02e+03 | 1.42e+02 | 1.44e+02 | 1.50e+02 | 0 | 0 | 0 |
| F29 | 3.17e+05 | 1.76e+05 | 5.84e+04 | 1.36e+06 | 4.95e+05 | 1.54e+06 | 3.05e+06 | 9.24e+05 | 5.65e+06 | 4.34e+06 | 1.31e+06 | 6.04e+06 | 0 | 0 | 0 |
| F2 | 1.81e+08 | 1.10e+07 | 1.45e+08 | 4.29e+08 | **1.77e+07** | 3.49e+08 | 5.15e+08 | **2.40e+07** | 3.53e+08 | 2.99e+08 | 1.35e+07 | 1.62e+08 | 0 | 0 | 0 |
| F30 | 5.37e+06 | 1.89e+05 | 1.59e+07 | 3.38e+07 | 2.02e+07 | 5.51e+07 | 4.30e+07 | 2.48e+07 | 8.33e+07 | 3.59e+07 | 2.79e+07 | 8.62e+07 | 0 | 0 | 0 |
| F3 | 6.27e+03 | 1.19e+03 | 7.59e+03 | 1.15e+04 | 1.39e+04 | 1.21e+04 | 1.25e+04 | 1.26e+04 | 1.43e+04 | 4.97e+03 | 8.44e+03 | 5.30e+03 | 0 | 0 | 0 |
| F4 | 1.36e+02 | 9.78e+01 | 1.38e+02 | 1.74e+02 | 1.52e+02 | 1.66e+02 | 1.76e+02 | 1.53e+02 | 1.71e+02 | 2.04e+01 | 2.93e+01 | 3.05e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 6.37e-02 | 3.45e-02 | 5.19e-02 | 0 | 0 | 0 |
| F6 | 1.18e+01 | 9.12e+00 | 1.03e+01 | 1.49e+01 | 1.51e+01 | 1.39e+01 | 1.49e+01 | 1.54e+01 | 1.36e+01 | 1.69e+00 | 2.64e+00 | 1.90e+00 | 0 | 0 | 0 |
| F7 | 3.10e+00 | 1.00e+00 | 1.56e+00 | 4.85e+00 | **1.19e+00** | 3.87e+00 | 5.18e+00 | **1.21e+00** | 4.30e+00 | 1.65e+00 | 1.49e-01 | 1.72e+00 | 0 | 0 | 0 |
| F8 | 9.94e+01 | 3.91e+01 | 4.32e+01 | 1.54e+02 | 6.07e+01 | 7.25e+01 | 1.55e+02 | 6.19e+01 | 8.41e+01 | 3.31e+01 | 1.43e+01 | 4.52e+01 | 0 | 0 | 0 |
| F9 | 7.70e+01 | 3.50e+01 | 4.89e+01 | 2.00e+02 | 8.32e+01 | 1.06e+02 | 1.86e+02 | 8.82e+01 | 1.16e+02 | 4.09e+01 | 4.91e+01 | 5.31e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 9.67e+03 | 7.60e+03 | 6.17e+03 | 1.29e+04 | 1.28e+04 | 7.89e+03 | 1.26e+04 | 1.24e+04 | 1.00e+04 | 1.21e+03 | 1.53e+03 | 3.19e+03 | 0 | 0 | 0 |
| F11 | 1.22e+04 | 7.44e+03 | 9.65e+03 | 1.35e+04 | 1.38e+04 | 1.36e+04 | 1.36e+04 | 1.33e+04 | 1.27e+04 | 6.27e+02 | 1.74e+03 | 1.70e+03 | 0 | 0 | 0 |
| F12 | 3.09e+00 | 3.22e+00 | 3.21e+00 | 4.07e+00 | 3.98e+00 | 3.94e+00 | 3.96e+00 | 4.02e+00 | 3.80e+00 | 4.10e-01 | 3.04e-01 | 3.51e-01 | 0 | 0 | 0 |
| F13 | 6.43e-01 | 5.12e-01 | 4.83e-01 | 8.01e-01 | 6.28e-01 | 6.15e-01 | 7.87e-01 | 6.27e-01 | 6.32e-01 | 9.63e-02 | 9.20e-02 | 9.17e-02 | 0 | 0 | 0 |
| F14 | 3.11e-01 | 3.20e-01 | 3.03e-01 | 4.91e-01 | **3.47e-01** | 4.19e-01 | 1.08e+00 | **3.84e-01** | 3.03e+00 | 1.86e+00 | 9.66e-02 | 5.72e+00 | 0 | 0 | 0 |
| F15 | 4.28e+01 | 6.93e+01 | 4.52e+01 | 9.01e+01 | 1.30e+02 | 8.84e+01 | 9.23e+01 | 2.49e+02 | 1.00e+02 | 4.13e+01 | 2.13e+02 | 6.47e+01 | 0 | 0 | 0 |
| F16 | 2.12e+01 | 2.09e+01 | 2.08e+01 | 2.20e+01 | 2.26e+01 | 2.15e+01 | 2.20e+01 | 2.23e+01 | 2.17e+01 | 4.74e-01 | 7.53e-01 | 6.59e-01 | 0 | 0 | 0 |
| F17 | 1.85e+06 | 8.35e+05 | 1.23e+06 | 4.57e+06 | **2.08e+06** | 4.22e+06 | 4.87e+06 | **2.25e+06** | 3.85e+06 | 2.24e+06 | 8.89e+05 | 1.19e+06 | 0 | 0 | 0 |
| F18 | 6.32e+06 | 1.02e+05 | 5.44e+05 | 8.90e+06 | **1.32e+05** | 9.47e+05 | 1.00e+07 | **1.37e+05** | 1.08e+06 | 4.18e+06 | 2.31e+04 | 3.75e+05 | 0 | 0 | 0 |
| F19 | 4.37e+03 | 4.35e+01 | 2.69e+02 | 2.70e+04 | 4.94e+02 | 3.25e+03 | 4.79e+04 | 1.74e+03 | 1.07e+04 | 5.48e+04 | 2.35e+03 | 1.54e+04 | 0 | 0 | 0 |
| F1 | 2.80e+07 | 1.87e+07 | 2.97e+07 | 5.88e+07 | **3.79e+07** | 7.11e+07 | 6.40e+07 | **4.10e+07** | 7.40e+07 | 2.13e+07 | 1.81e+07 | 2.11e+07 | 0 | 0 | 0 |
| F20 | 1.89e+05 | 1.22e+05 | 1.57e+05 | 4.22e+06 | **1.81e+05** | 2.68e+05 | 3.86e+08 | **1.81e+05** | 2.61e+07 | 6.65e+08 | 3.98e+04 | 7.28e+07 | 0 | 0 | 0 |
| F21 | 1.83e+06 | 5.41e+05 | 6.89e+05 | 5.07e+06 | **1.26e+06** | 4.89e+06 | 6.65e+06 | **2.20e+06** | 8.56e+06 | 4.89e+06 | 2.25e+06 | 8.57e+06 | 0 | 0 | 0 |
| F22 | 3.28e+03 | 2.38e+03 | 3.83e+03 | 5.04e+03 | **3.86e+03** | 5.48e+03 | 6.22e+03 | **3.56e+03** | 5.54e+03 | 3.07e+03 | 7.45e+02 | 1.22e+03 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.38e+02 | 2.36e+02 | **2.36e+02** | 2.42e+02 | 2.38e+02 | **2.36e+02** | 2.43e+02 | 2.39e+02 | 2.51e-01 | 3.50e+00 | 1.81e+00 | 0 | 0 | 0 |
| F24 | 2.64e+02 | 3.02e+02 | 2.68e+02 | **2.73e+02** | 3.19e+02 | 2.93e+02 | **2.74e+02** | 3.18e+02 | 2.91e+02 | 5.77e+00 | 7.89e+00 | 1.13e+01 | 0 | 0 | 0 |
| F25 | 2.27e+02 | 2.40e+02 | 2.29e+02 | 2.33e+02 | 2.51e+02 | 2.39e+02 | 2.33e+02 | 2.49e+02 | 2.38e+02 | 3.32e+00 | 4.92e+00 | 5.26e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.35e+02 | 1.21e+02 | 1.35e+02 | 4.95e+01 | 4.20e+01 | 4.98e+01 | 0 | 0 | 0 |
| F27 | 9.75e+02 | 1.13e+03 | 9.13e+02 | 1.15e+03 | 1.27e+03 | 1.08e+03 | 1.16e+03 | 1.29e+03 | 1.06e+03 | 1.19e+02 | 1.00e+02 | 6.85e+01 | 0 | 0 | 0 |
| F28 | 1.90e+03 | 1.40e+03 | 1.64e+03 | 2.50e+03 | **1.60e+03** | 1.95e+03 | 2.56e+03 | **1.68e+03** | 2.33e+03 | 5.97e+02 | 2.49e+02 | 8.29e+02 | 0 | 0 | 0 |
| F29 | 9.62e+06 | 2.20e+06 | 2.66e+06 | 3.14e+07 | **1.07e+07** | 7.35e+07 | 5.09e+07 | **2.66e+07** | 8.23e+07 | 4.10e+07 | 3.12e+07 | 6.80e+07 | 0 | 0 | 0 |
| F2 | 1.31e+09 | 7.61e+08 | 5.73e+08 | 2.94e+09 | 1.24e+09 | 2.07e+09 | 3.31e+09 | 1.44e+09 | 2.68e+09 | 1.63e+09 | 6.63e+08 | 1.84e+09 | 0 | 0 | 0 |
| F30 | 3.98e+07 | 5.27e+07 | 4.26e+07 | 2.83e+08 | **1.13e+08** | 3.81e+08 | 3.26e+08 | **1.19e+08** | 4.11e+08 | 1.79e+08 | 5.50e+07 | 2.63e+08 | 0 | 0 | 0 |
| F3 | 2.60e+04 | 4.70e+04 | 3.02e+04 | 4.33e+04 | 6.65e+04 | 4.90e+04 | 4.27e+04 | 6.56e+04 | 5.11e+04 | 8.74e+03 | 1.36e+04 | 1.17e+04 | 0 | 0 | 0 |
| F4 | 2.74e+02 | 3.11e+02 | 2.62e+02 | 4.21e+02 | 4.15e+02 | 4.04e+02 | 4.33e+02 | 4.35e+02 | 4.35e+02 | 9.74e+01 | 1.04e+02 | 1.22e+02 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.35e-02 | 3.38e-02 | 4.19e-02 | 0 | 0 | 0 |
| F6 | 2.87e+01 | 3.39e+01 | 2.48e+01 | 3.29e+01 | 3.87e+01 | 3.10e+01 | 3.35e+01 | 3.94e+01 | 3.12e+01 | 3.58e+00 | 3.95e+00 | 4.07e+00 | 0 | 0 | 0 |
| F7 | 1.63e+01 | 5.64e+00 | 9.24e+00 | 2.57e+01 | 1.16e+01 | 2.41e+01 | 3.05e+01 | 1.25e+01 | 2.31e+01 | 1.31e+01 | 4.93e+00 | 9.85e+00 | 0 | 0 | 0 |
| F8 | 2.88e+02 | 1.35e+02 | 1.31e+02 | 3.81e+02 | 1.69e+02 | 1.78e+02 | 3.68e+02 | 1.73e+02 | 1.96e+02 | 3.91e+01 | 2.66e+01 | 5.79e+01 | 0 | 0 | 0 |
| F9 | 3.11e+02 | 1.56e+02 | 1.96e+02 | 4.14e+02 | 2.21e+02 | 2.46e+02 | 4.01e+02 | 2.37e+02 | 2.73e+02 | 3.99e+01 | 5.22e+01 | 7.93e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 2.40e+04 | 1.66e+04 | 1.74e+04 | 2.97e+04 | 2.91e+04 | 2.98e+04 | 2.90e+04 | 2.56e+04 | 2.54e+04 | 1.72e+03 | 6.01e+03 | 6.03e+03 | 0 | 0 | 0 |
| F11 | 2.93e+04 | 3.04e+04 | 2.34e+04 | 3.05e+04 | 3.14e+04 | 3.08e+04 | 3.07e+04 | 3.15e+04 | 3.00e+04 | 7.27e+02 | 7.27e+02 | 2.34e+03 | 0 | 0 | 0 |
| F12 | 4.23e+00 | 3.52e+00 | 4.18e+00 | 4.72e+00 | 4.67e+00 | 4.64e+00 | 4.67e+00 | 4.58e+00 | 4.66e+00 | 2.85e-01 | 3.29e-01 | 2.72e-01 | 0 | 0 | 0 |
| F13 | 7.00e-01 | 5.90e-01 | 6.68e-01 | 8.65e-01 | 7.76e-01 | 8.03e-01 | 8.96e-01 | 1.28e+00 | 1.17e+00 | 2.10e-01 | 7.64e-01 | 7.01e-01 | 0 | 0 | 0 |
| F14 | 4.27e+01 | 5.44e+01 | 3.84e+01 | 5.90e+01 | 8.19e+01 | 6.18e+01 | 5.81e+01 | 8.37e+01 | 6.59e+01 | 1.20e+01 | 1.63e+01 | 1.85e+01 | 0 | 0 | 0 |
| F15 | 1.13e+03 | 1.08e+04 | 4.26e+03 | **4.28e+03** | 3.99e+04 | 1.57e+04 | **5.74e+03** | 5.14e+04 | 2.39e+04 | 3.18e+03 | 3.26e+04 | 2.96e+04 | 0 | 0 | 0 |
| F16 | 4.57e+01 | 4.56e+01 | 4.55e+01 | 4.65e+01 | 4.70e+01 | 4.64e+01 | 4.64e+01 | 4.69e+01 | 4.64e+01 | 4.92e-01 | 5.04e-01 | 3.76e-01 | 0 | 0 | 0 |
| F17 | 1.94e+07 | 1.32e+07 | 1.33e+07 | 3.05e+07 | 3.38e+07 | 2.77e+07 | 3.47e+07 | 3.99e+07 | 2.81e+07 | 1.34e+07 | 1.90e+07 | 1.05e+07 | 0 | 0 | 0 |
| F18 | 7.36e+07 | 1.62e+06 | 8.49e+06 | 9.18e+07 | 4.69e+06 | 1.34e+07 | 1.06e+08 | 6.88e+06 | 1.36e+07 | 3.94e+07 | 5.90e+06 | 4.55e+06 | 0 | 0 | 0 |
| F19 | 1.34e+05 | 2.21e+03 | 4.39e+03 | 4.48e+05 | 1.33e+05 | 9.67e+04 | 6.81e+05 | 5.97e+05 | 3.14e+05 | 4.84e+05 | 9.57e+05 | 7.14e+05 | 0 | 0 | 0 |
| F1 | 2.64e+08 | 2.16e+08 | 2.58e+08 | 4.76e+08 | 3.28e+08 | 4.46e+08 | 4.54e+08 | 3.43e+08 | 4.27e+08 | 1.02e+08 | 8.03e+07 | 8.33e+07 | 0 | 0 | 0 |
| F20 | 4.26e+06 | 1.52e+06 | 1.94e+06 | 1.10e+09 | 1.76e+08 | 1.03e+08 | 1.64e+09 | 9.47e+08 | 4.89e+08 | 1.68e+09 | 2.13e+09 | 7.86e+08 | 0 | 0 | 0 |
| F21 | 2.99e+07 | 3.64e+07 | 2.19e+07 | 4.93e+07 | 4.90e+07 | 5.28e+07 | 6.28e+07 | 5.45e+07 | 5.39e+07 | 3.53e+07 | 2.01e+07 | 1.99e+07 | 0 | 0 | 0 |
| F22 | 2.40e+04 | 6.90e+03 | 6.71e+03 | 2.95e+05 | 8.06e+03 | 8.59e+03 | 4.42e+05 | 8.36e+03 | 8.78e+03 | 4.61e+05 | 1.15e+03 | 9.47e+02 | 0 | 0 | 0 |
| F23 | 2.12e+02 | 2.47e+02 | 2.26e+02 | **2.15e+02** | 2.60e+02 | 2.32e+02 | **2.15e+02** | 2.59e+02 | 2.33e+02 | 2.63e+00 | 6.65e+00 | 4.21e+00 | 0 | 0 | 0 |
| F24 | 4.30e+02 | 5.41e+02 | 4.51e+02 | 4.52e+02 | 5.74e+02 | 4.67e+02 | 4.52e+02 | 5.72e+02 | 4.67e+02 | 1.11e+01 | 1.77e+01 | 8.52e+00 | 0 | 0 | 0 |
| F25 | 2.99e+02 | 3.18e+02 | 3.03e+02 | 3.21e+02 | 3.33e+02 | 3.18e+02 | 3.24e+02 | 3.46e+02 | 3.18e+02 | 1.63e+01 | 2.72e+01 | 1.24e+01 | 0 | 0 | 0 |
| F26 | 2.10e+02 | 2.09e+02 | 2.12e+02 | 2.17e+02 | 2.14e+02 | 2.18e+02 | 2.17e+02 | 2.14e+02 | 2.19e+02 | 4.00e+00 | 3.93e+00 | 6.43e+00 | 0 | 0 | 0 |
| F27 | 2.37e+03 | 2.68e+03 | 2.25e+03 | 2.57e+03 | 2.92e+03 | 2.34e+03 | 2.62e+03 | 2.93e+03 | 2.40e+03 | 1.53e+02 | 1.79e+02 | 1.42e+02 | 0 | 0 | 0 |
| F28 | 6.22e+03 | 3.80e+03 | 6.51e+03 | 9.65e+03 | **6.04e+03** | 8.62e+03 | 9.34e+03 | **5.72e+03** | 8.74e+03 | 1.77e+03 | 1.07e+03 | 1.37e+03 | 0 | 0 | 0 |
| F29 | 7.30e+08 | 5.80e+08 | 8.14e+08 | 1.30e+09 | 1.69e+09 | 1.54e+09 | 1.31e+09 | 1.67e+09 | 1.59e+09 | 4.45e+08 | 5.73e+08 | 4.41e+08 | 0 | 0 | 0 |
| F2 | 1.41e+10 | 1.93e+10 | 1.38e+10 | **1.98e+10** | 3.22e+10 | 2.51e+10 | **2.06e+10** | 3.11e+10 | 2.69e+10 | 4.59e+09 | 6.33e+09 | 7.55e+09 | 0 | 0 | 0 |
| F30 | 3.52e+09 | 2.11e+09 | 2.09e+09 | 8.84e+09 | **4.30e+09** | 1.01e+10 | 1.24e+10 | **4.87e+09** | 9.04e+09 | 8.00e+09 | 2.42e+09 | 3.50e+09 | 0 | 0 | 0 |
| F3 | 1.23e+05 | 1.68e+05 | 1.28e+05 | 1.56e+05 | 2.03e+05 | 1.72e+05 | 1.56e+05 | 2.09e+05 | 1.72e+05 | 2.10e+04 | 2.97e+04 | 2.71e+04 | 0 | 0 | 0 |
| F4 | 1.27e+03 | 1.99e+03 | 1.40e+03 | 1.80e+03 | 3.11e+03 | 2.07e+03 | 1.75e+03 | 3.35e+03 | 2.26e+03 | 2.52e+02 | 1.00e+03 | 6.21e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 3.08e-02 | 2.49e-02 | 1.46e-02 | 0 | 0 | 0 |
| F6 | 7.85e+01 | 1.05e+02 | 7.84e+01 | 9.25e+01 | 1.09e+02 | 9.11e+01 | 9.21e+01 | 1.11e+02 | 8.94e+01 | 6.48e+00 | 4.25e+00 | 6.14e+00 | 0 | 0 | 0 |
| F7 | 1.33e+02 | 2.03e+02 | 1.54e+02 | 2.09e+02 | 2.82e+02 | 2.51e+02 | 2.04e+02 | 2.86e+02 | 2.39e+02 | 3.39e+01 | 4.13e+01 | 5.80e+01 | 0 | 0 | 0 |
| F8 | 7.26e+02 | 5.41e+02 | 5.07e+02 | 8.39e+02 | 6.15e+02 | 5.68e+02 | 8.38e+02 | 6.12e+02 | 6.42e+02 | 8.29e+01 | 4.81e+01 | 1.45e+02 | 0 | 0 | 0 |
| F9 | 8.71e+02 | 6.96e+02 | 6.16e+02 | 1.04e+03 | 8.15e+02 | 7.00e+02 | 1.03e+03 | 8.12e+02 | 7.30e+02 | 7.74e+01 | 4.49e+01 | 1.08e+02 | 0 | 0 | 0 |

**Table A13. CEC2014, profile 50 × 1000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 6.23e+01 | 2.59e+01 | 3.73e+01 | 5.72e+02 | 1.96e+02 | 3.62e+02 | 5.65e+02 | 2.98e+02 | 4.71e+02 | 3.42e+02 | 2.65e+02 | 4.37e+02 | 0 | 0 | 0 |
| F11 | 5.68e+01 | 4.72e+02 | 1.41e+02 | 1.02e+03 | 1.11e+03 | 3.46e+02 | 9.51e+02 | 1.11e+03 | 6.40e+02 | 3.66e+02 | 4.27e+02 | 5.50e+02 | 0 | 0 | 0 |
| F12 | 8.83e-01 | 6.27e-02 | 8.93e-01 | 1.31e+00 | 1.19e+00 | 1.32e+00 | 1.32e+00 | 1.09e+00 | 1.26e+00 | 2.00e-01 | 3.42e-01 | 2.23e-01 | 0 | 0 | 0 |
| F13 | 1.38e-01 | 8.44e-02 | 9.26e-02 | 2.42e-01 | 1.55e-01 | 1.77e-01 | 2.34e-01 | 1.50e-01 | 1.73e-01 | 4.98e-02 | 4.13e-02 | 4.66e-02 | 0 | 0 | 0 |
| F14 | 4.46e-02 | 6.29e-02 | 6.86e-02 | 1.87e-01 | 1.50e-01 | 2.13e-01 | 2.27e-01 | 1.94e-01 | 2.14e-01 | 1.60e-01 | 8.15e-02 | 1.15e-01 | 0 | 0 | 0 |
| F15 | 1.91e+00 | 5.04e-01 | 1.09e+00 | 2.60e+00 | 8.62e-01 | 1.99e+00 | 2.83e+00 | 1.36e+00 | 1.86e+00 | 8.03e-01 | 8.27e-01 | 4.58e-01 | 0 | 0 | 0 |
| F16 | 1.57e+00 | 1.71e+00 | 1.48e+00 | 2.19e+00 | 2.45e+00 | 2.09e+00 | 2.21e+00 | 2.32e+00 | 2.17e+00 | 4.13e-01 | 3.67e-01 | 4.89e-01 | 0 | 0 | 0 |
| F17 | 5.05e+03 | 7.80e+02 | 4.90e+03 | 1.27e+04 | **1.70e+03** | 1.19e+04 | 1.40e+04 | **2.20e+03** | 1.30e+04 | 6.62e+03 | 1.46e+03 | 5.43e+03 | 0 | 0 | 0 |
| F18 | 1.03e+04 | 2.01e+00 | 4.69e+03 | 2.13e+04 | **5.41e+02** | 2.95e+04 | 2.34e+04 | **1.25e+03** | 2.97e+04 | 1.10e+04 | 1.51e+03 | 1.39e+04 | 0 | 0 | 0 |
| F19 | 6.07e+00 | 1.71e+00 | 4.64e+00 | 1.41e+01 | 5.45e+00 | 9.49e+00 | 1.38e+01 | 7.54e+00 | 9.35e+00 | 3.54e+00 | 4.55e+00 | 2.65e+00 | 0 | 0 | 0 |
| F1 | 1.94e+05 | 3.41e+03 | 2.12e+05 | 7.68e+05 | **1.29e+04** | 5.11e+05 | 7.77e+05 | **4.54e+04** | 5.28e+05 | 5.56e+05 | 5.65e+04 | 3.29e+05 | 0 | 0 | 0 |
| F20 | 1.11e+04 | 1.84e+03 | 6.10e+03 | 2.48e+04 | **6.55e+03** | 2.46e+04 | 2.58e+04 | **6.85e+03** | 2.69e+04 | 1.04e+04 | 3.76e+03 | 1.46e+04 | 0 | 0 | 0 |
| F21 | 1.73e+03 | 1.75e+02 | 1.79e+03 | 6.42e+03 | **2.77e+02** | 6.29e+03 | 5.55e+03 | **3.61e+02** | 7.72e+03 | 2.81e+03 | 1.68e+02 | 6.25e+03 | 0 | 0 | 0 |
| F22 | 2.54e+01 | 2.02e+01 | 2.19e+01 | 2.44e+02 | 2.37e+02 | 2.41e+02 | 1.45e+02 | 1.38e+02 | 1.69e+02 | 1.14e+02 | 1.13e+02 | 1.06e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.00e+02 | 2.00e+02 | **2.00e+02** | 2.42e+02 | 2.42e+02 | **2.00e+02** | 2.39e+02 | 2.25e+02 | 9.11e-07 | 1.09e+01 | 2.12e+01 | 0 | 0 | 0 |
| F24 | 1.08e+02 | 1.10e+02 | 1.09e+02 | 1.24e+02 | 1.15e+02 | 1.19e+02 | 1.25e+02 | 1.16e+02 | 1.20e+02 | 9.59e+00 | 4.78e+00 | 8.19e+00 | 0 | 0 | 0 |
| F25 | 1.48e+02 | 1.55e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 1.97e+02 | 1.98e+02 | 2.01e+02 | 1.35e+01 | 1.17e+01 | 2.75e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.14e-02 | 5.49e-02 | 5.90e-02 | 0 | 0 | 0 |
| F27 | 4.15e+00 | 2.91e+00 | 5.34e+00 | 4.01e+02 | **4.00e+02** | 4.01e+02 | 2.95e+02 | **2.95e+02** | 3.22e+02 | 1.81e+02 | 1.81e+02 | 1.64e+02 | 0 | 0 | 0 |
| F28 | 3.72e+02 | 3.69e+02 | 3.57e+02 | 3.91e+02 | 3.78e+02 | 3.70e+02 | 4.34e+02 | 4.06e+02 | 4.23e+02 | 9.00e+01 | 5.41e+01 | 1.01e+02 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.09e+06 | 5.59e+06 | 8.48e+05 | 3.71e+05 | 8.43e+05 | 0 | 0 | 0 |
| F2 | 7.01e+05 | 2.92e+00 | 1.46e+04 | 1.68e+06 | **7.19e+02** | 5.59e+04 | 1.94e+06 | **1.35e+03** | 7.20e+04 | 8.77e+05 | 1.67e+03 | 6.35e+04 | 0 | 0 | 0 |
| F30 | 4.72e+03 | 2.39e+03 | 6.20e+03 | 5.02e+04 | 7.93e+03 | 4.29e+04 | 4.70e+04 | 3.09e+04 | 8.55e+04 | 2.69e+04 | 3.10e+04 | 1.62e+05 | 0 | 0 | 0 |
| F3 | 1.18e+02 | 7.34e+01 | 2.53e+01 | 5.32e+02 | 5.59e+02 | 3.09e+02 | 7.11e+02 | 9.08e+02 | 5.91e+02 | 5.75e+02 | 9.28e+02 | 7.59e+02 | 0 | 0 | 0 |
| F4 | 1.23e+00 | 3.01e-02 | 5.30e+00 | 3.52e+01 | 3.48e+01 | 3.54e+01 | 2.71e+01 | 2.39e+01 | 3.14e+01 | 1.43e+01 | 1.60e+01 | 1.04e+01 | 0 | 0 | 0 |
| F5 | 2.03e+01 | 2.03e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 7.39e-02 | 6.75e-02 | 6.26e-02 | 0 | 0 | 0 |
| F6 | 1.06e+00 | 1.55e-01 | 5.35e-01 | 1.78e+00 | 2.02e+00 | 8.42e-01 | 1.91e+00 | 1.66e+00 | 1.10e+00 | 6.36e-01 | 1.26e+00 | 5.22e-01 | 0 | 0 | 0 |
| F7 | 1.04e+00 | 3.45e-02 | 5.52e-01 | 1.12e+00 | **1.03e-01** | 8.31e-01 | 1.13e+00 | **1.24e-01** | 8.31e-01 | 9.07e-02 | 9.83e-02 | 1.68e-01 | 0 | 0 | 0 |
| F8 | 5.64e+00 | 1.99e+00 | 3.02e+00 | 2.04e+01 | **4.01e+00** | 1.12e+01 | 1.95e+01 | **5.54e+00** | 1.51e+01 | 6.50e+00 | 3.09e+00 | 8.97e+00 | 0 | 0 | 0 |
| F9 | 7.82e+00 | 2.98e+00 | 3.13e+00 | 2.17e+01 | 8.15e+00 | 9.67e+00 | 2.12e+01 | 9.45e+00 | 1.48e+01 | 8.75e+00 | 3.90e+00 | 1.04e+01 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 8.62e+02 | 3.65e+02 | 6.14e+02 | 3.13e+03 | 1.17e+03 | 9.68e+02 | 2.83e+03 | 1.83e+03 | 1.57e+03 | 1.08e+03 | 1.43e+03 | 1.30e+03 | 0 | 0 | 0 |
| F11 | 1.06e+03 | 4.57e+02 | 1.14e+03 | 3.18e+03 | 3.75e+03 | 1.87e+03 | 3.02e+03 | 3.12e+03 | 2.38e+03 | 9.56e+02 | 1.34e+03 | 1.17e+03 | 0 | 0 | 0 |
| F12 | 1.84e+00 | 2.05e+00 | 1.57e+00 | 2.32e+00 | 2.57e+00 | 2.11e+00 | 2.30e+00 | 2.48e+00 | 2.08e+00 | 2.49e-01 | 2.59e-01 | 2.71e-01 | 0 | 0 | 0 |
| F13 | 2.14e-01 | 2.39e-01 | 2.36e-01 | 3.24e-01 | 3.56e-01 | 3.31e-01 | 3.07e-01 | 3.60e-01 | 3.45e-01 | 4.86e-02 | 7.59e-02 | 9.21e-02 | 0 | 0 | 0 |
| F14 | 2.34e-01 | 2.07e-01 | 1.63e-01 | 7.27e-01 | 2.89e-01 | 3.53e-01 | 6.72e-01 | 3.39e-01 | 4.66e-01 | 1.89e-01 | 1.23e-01 | 2.31e-01 | 0 | 0 | 0 |
| F15 | 8.83e+00 | 1.73e+00 | 4.24e+00 | 1.07e+01 | 3.96e+00 | 8.40e+00 | 1.08e+01 | 5.20e+00 | 7.82e+00 | 1.09e+00 | 3.35e+00 | 2.20e+00 | 0 | 0 | 0 |
| F16 | 6.18e+00 | 6.93e+00 | 6.26e+00 | 6.76e+00 | 7.37e+00 | 6.67e+00 | 6.85e+00 | 7.43e+00 | 6.76e+00 | 4.06e-01 | 3.71e-01 | 3.91e-01 | 0 | 0 | 0 |
| F17 | 6.59e+04 | 2.22e+04 | 2.42e+04 | 1.61e+05 | 6.32e+04 | 9.64e+04 | 1.53e+05 | 6.35e+04 | 1.10e+05 | 7.59e+04 | 3.43e+04 | 7.35e+04 | 0 | 0 | 0 |
| F18 | 6.84e+04 | 2.30e+04 | 2.99e+04 | 4.06e+05 | **4.40e+04** | 6.90e+04 | 4.91e+05 | **4.65e+04** | 8.23e+04 | 2.90e+05 | 1.86e+04 | 3.22e+04 | 0 | 0 | 0 |
| F19 | 6.16e+01 | 9.43e+00 | 1.71e+01 | 1.40e+02 | **1.25e+01** | 2.27e+01 | 3.98e+02 | **1.38e+01** | 4.38e+01 | 6.78e+02 | 4.97e+00 | 5.32e+01 | 0 | 0 | 0 |
| F1 | 2.34e+06 | 1.07e+05 | 5.05e+05 | 5.24e+06 | **3.23e+05** | 4.24e+06 | 5.21e+06 | **3.74e+05** | 5.48e+06 | 1.85e+06 | 2.07e+05 | 5.74e+06 | 0 | 0 | 0 |
| F20 | 5.03e+04 | 6.95e+03 | 4.01e+04 | 1.10e+05 | **2.43e+04** | 9.95e+04 | 1.33e+05 | **2.92e+04** | 9.21e+04 | 7.10e+04 | 1.53e+04 | 3.07e+04 | 0 | 0 | 0 |
| F21 | 1.78e+05 | 4.06e+03 | 3.80e+04 | 5.31e+05 | **1.88e+04** | 3.26e+05 | 6.25e+05 | **2.42e+04** | 5.29e+05 | 4.61e+05 | 1.76e+04 | 5.01e+05 | 0 | 0 | 0 |
| F22 | 1.30e+02 | 3.00e+01 | 3.75e+01 | 2.07e+03 | **1.90e+02** | 8.34e+02 | 2.32e+03 | **2.83e+02** | 1.05e+03 | 1.32e+03 | 2.45e+02 | 8.53e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 1.93e+02 | 1.96e+02 | 2.03e+02 | 2.05e+02 | 2.05e+02 | 1.39e+01 | 1.46e+01 | 1.41e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.13e+02 | 2.00e+02 | 2.00e+02 | 2.14e+02 | 2.09e+02 | 2.01e+02 | 2.15e+02 | 2.07e+02 | 2.98e+00 | 1.68e+00 | 5.44e+00 | 0 | 0 | 0 |
| F25 | 2.03e+02 | 2.02e+02 | 2.03e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 2.04e+02 | 2.05e+02 | 2.04e+02 | 4.84e-01 | 1.71e+00 | 5.88e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.03e-02 | 1.10e-01 | 6.20e-02 | 0 | 0 | 0 |
| F27 | 3.99e+02 | 3.81e+02 | 3.37e+02 | 4.14e+02 | 4.01e+02 | 3.97e+02 | 4.25e+02 | 4.04e+02 | 3.86e+02 | 2.73e+01 | 1.27e+01 | 2.37e+01 | 0 | 0 | 0 |
| F28 | 6.43e+02 | 5.96e+02 | 6.40e+02 | 8.06e+02 | 6.88e+02 | 7.88e+02 | 8.70e+02 | 7.22e+02 | 7.88e+02 | 2.02e+02 | 1.05e+02 | 1.25e+02 | 0 | 0 | 0 |
| F29 | 7.61e+03 | 2.46e+03 | 2.06e+03 | 2.73e+04 | 7.72e+03 | 6.34e+03 | 3.17e+04 | 9.82e+03 | 1.21e+04 | 2.08e+04 | 6.63e+03 | 1.13e+04 | 0 | 0 | 0 |
| F2 | 4.38e+07 | 2.22e+00 | 7.10e+05 | 5.97e+07 | **2.99e+01** | 3.83e+07 | 7.59e+07 | **1.93e+03** | 5.86e+07 | 2.91e+07 | 4.29e+03 | 5.92e+07 | 0 | 0 | 0 |
| F30 | 5.68e+04 | 2.38e+04 | 4.27e+04 | 4.04e+05 | 1.25e+05 | 2.02e+05 | 5.39e+05 | 3.87e+05 | 9.63e+05 | 5.33e+05 | 9.95e+05 | 1.57e+06 | 0 | 0 | 0 |
| F3 | 1.20e+03 | 2.85e+02 | 8.11e+02 | 3.15e+03 | 3.62e+03 | 3.78e+03 | 3.41e+03 | 3.95e+03 | 4.20e+03 | 1.54e+03 | 3.38e+03 | 2.60e+03 | 0 | 0 | 0 |
| F4 | 3.58e+01 | 1.10e-01 | 2.99e+01 | 4.39e+01 | 2.03e+01 | 3.60e+01 | 5.06e+01 | 2.28e+01 | 4.16e+01 | 1.77e+01 | 1.30e+01 | 1.74e+01 | 0 | 0 | 0 |
| F5 | 2.07e+01 | 2.04e+01 | 2.06e+01 | 2.08e+01 | **2.07e+01** | 2.08e+01 | 2.08e+01 | **2.07e+01** | 2.08e+01 | 5.52e-02 | 9.53e-02 | 8.09e-02 | 0 | 0 | 0 |
| F6 | 3.51e+00 | 1.66e+00 | 1.80e+00 | 5.18e+00 | 4.60e+00 | 3.67e+00 | 5.30e+00 | 4.82e+00 | 3.69e+00 | 1.23e+00 | 1.50e+00 | 1.04e+00 | 0 | 0 | 0 |
| F7 | 1.32e+00 | 3.27e-06 | 1.06e+00 | 2.09e+00 | **2.72e-02** | 1.63e+00 | 2.22e+00 | **2.99e-02** | 1.77e+00 | 7.16e-01 | 2.90e-02 | 6.75e-01 | 0 | 0 | 0 |
| F8 | 3.68e+01 | 1.00e+01 | 2.04e+01 | 7.84e+01 | **1.79e+01** | 3.42e+01 | 7.72e+01 | **2.04e+01** | 4.68e+01 | 2.35e+01 | 6.90e+00 | 2.62e+01 | 0 | 0 | 0 |
| F9 | 5.27e+01 | 1.19e+01 | 1.72e+01 | 8.94e+01 | 2.59e+01 | 5.93e+01 | 8.65e+01 | 2.54e+01 | 5.98e+01 | 1.89e+01 | 8.49e+00 | 4.04e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 2.69e+03 | 4.56e+03 | 1.37e+03 | 6.01e+03 | 6.02e+03 | 2.80e+03 | 5.16e+03 | 6.05e+03 | 3.49e+03 | 1.62e+03 | 8.12e+02 | 2.05e+03 | 0 | 0 | 0 |
| F11 | 3.34e+03 | 6.91e+03 | 3.14e+03 | 6.82e+03 | 7.56e+03 | 7.22e+03 | 6.45e+03 | 7.57e+03 | 6.11e+03 | 1.36e+03 | 3.41e+02 | 1.73e+03 | 0 | 0 | 0 |
| F12 | 1.94e+00 | 2.50e+00 | 2.30e+00 | 2.92e+00 | 2.93e+00 | 3.03e+00 | 2.91e+00 | 2.85e+00 | 3.04e+00 | 3.68e-01 | 2.52e-01 | 2.98e-01 | 0 | 0 | 0 |
| F13 | 4.07e-01 | 3.16e-01 | 2.86e-01 | 4.97e-01 | 4.82e-01 | 4.12e-01 | 5.34e-01 | 4.62e-01 | 4.27e-01 | 9.22e-02 | 1.15e-01 | 1.21e-01 | 0 | 0 | 0 |
| F14 | 4.70e-01 | 2.30e-01 | 2.51e-01 | 9.68e-01 | 3.26e-01 | 7.68e-01 | 9.37e-01 | 3.17e-01 | 6.17e-01 | 2.67e-01 | 4.75e-02 | 2.65e-01 | 0 | 0 | 0 |
| F15 | 1.63e+01 | 8.19e+00 | 1.19e+01 | 2.08e+01 | 1.31e+01 | 1.75e+01 | 2.06e+01 | 1.47e+01 | 1.71e+01 | 2.29e+00 | 5.14e+00 | 2.29e+00 | 0 | 0 | 0 |
| F16 | 1.13e+01 | 1.15e+01 | 1.11e+01 | 1.22e+01 | 1.25e+01 | 1.18e+01 | 1.21e+01 | 1.26e+01 | 1.18e+01 | 4.17e-01 | 6.25e-01 | 4.58e-01 | 0 | 0 | 0 |
| F17 | 2.22e+05 | 3.59e+04 | 1.69e+05 | 9.63e+05 | **2.07e+05** | 5.03e+05 | 9.39e+05 | **2.04e+05** | 5.00e+05 | 5.07e+05 | 1.16e+05 | 2.48e+05 | 0 | 0 | 0 |
| F18 | 6.52e+05 | 5.38e+04 | 1.09e+05 | 2.08e+06 | **7.10e+04** | 1.64e+05 | 2.13e+06 | **7.22e+04** | 1.74e+05 | 8.84e+05 | 1.29e+04 | 3.83e+04 | 0 | 0 | 0 |
| F19 | 4.77e+02 | 1.77e+01 | 3.87e+01 | 2.45e+03 | 7.59e+01 | 3.19e+02 | 4.86e+03 | 7.14e+02 | 1.00e+04 | 6.15e+03 | 1.40e+03 | 2.42e+04 | 0 | 0 | 0 |
| F1 | 1.53e+07 | 3.08e+06 | 1.58e+07 | 2.54e+07 | **1.38e+07** | 2.58e+07 | 2.81e+07 | **1.31e+07** | 3.05e+07 | 9.13e+06 | 5.86e+06 | 1.34e+07 | 0 | 0 | 0 |
| F20 | 1.05e+05 | 4.50e+04 | 9.34e+04 | 1.51e+05 | **8.18e+04** | 1.33e+05 | 1.53e+05 | **7.75e+04** | 1.46e+05 | 3.23e+04 | 2.15e+04 | 5.45e+04 | 0 | 0 | 0 |
| F21 | 1.63e+05 | 1.49e+04 | 7.08e+04 | 6.51e+05 | **3.02e+04** | 2.86e+05 | 8.32e+05 | **3.42e+04** | 4.77e+05 | 6.19e+05 | 1.54e+04 | 4.23e+05 | 0 | 0 | 0 |
| F22 | 2.87e+03 | 3.88e+02 | 2.02e+03 | 3.92e+03 | **7.50e+02** | 4.15e+03 | 4.19e+03 | **8.10e+02** | 4.28e+03 | 9.21e+02 | 2.28e+02 | 1.66e+03 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.24e+02 | 2.24e+02 | 2.26e+02 | 2.27e+02 | 2.24e+02 | 2.28e+02 | 2.28e+02 | 1.17e+00 | 5.22e+00 | 3.55e+00 | 0 | 0 | 0 |
| F24 | 2.01e+02 | 2.25e+02 | 2.02e+02 | **2.01e+02** | 2.40e+02 | 2.05e+02 | **2.01e+02** | 2.37e+02 | 2.06e+02 | 3.66e-01 | 7.35e+00 | 4.22e+00 | 0 | 0 | 0 |
| F25 | 2.08e+02 | 2.14e+02 | 2.09e+02 | 2.11e+02 | 2.24e+02 | 2.12e+02 | 2.12e+02 | 2.23e+02 | 2.14e+02 | 3.65e+00 | 5.17e+00 | 2.87e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 7.74e-02 | 8.93e-02 | 9.21e-02 | 0 | 0 | 0 |
| F27 | 5.57e+02 | 4.13e+02 | 5.01e+02 | 6.47e+02 | 6.89e+02 | 5.54e+02 | 6.53e+02 | 6.73e+02 | 5.72e+02 | 4.89e+01 | 1.20e+02 | 5.67e+01 | 0 | 0 | 0 |
| F28 | 9.49e+02 | 8.29e+02 | 8.09e+02 | 1.08e+03 | 8.90e+02 | 9.55e+02 | 1.14e+03 | 8.92e+02 | 1.03e+03 | 2.15e+02 | 3.89e+01 | 1.91e+02 | 0 | 0 | 0 |
| F29 | 1.89e+05 | 1.96e+04 | 3.68e+04 | 5.67e+05 | **1.08e+05** | 1.98e+06 | 1.10e+06 | **1.53e+05** | 6.29e+06 | 1.22e+06 | 1.62e+05 | 8.76e+06 | 0 | 0 | 0 |
| F2 | 2.35e+08 | 2.37e+04 | 3.71e+07 | 5.23e+08 | **9.49e+04** | 2.82e+08 | 5.04e+08 | **1.25e+05** | 3.24e+08 | 1.50e+08 | 1.37e+05 | 3.00e+08 | 0 | 0 | 0 |
| F30 | 5.13e+06 | 5.11e+05 | 1.73e+06 | 3.49e+07 | **3.73e+06** | 3.03e+07 | 5.03e+07 | **1.05e+07** | 3.62e+07 | 3.68e+07 | 1.03e+07 | 3.20e+07 | 0 | 0 | 0 |
| F3 | 5.72e+03 | 2.21e+03 | 5.12e+03 | 1.14e+04 | 7.04e+03 | 8.39e+03 | 1.15e+04 | 9.32e+03 | 9.74e+03 | 3.94e+03 | 6.45e+03 | 3.36e+03 | 0 | 0 | 0 |
| F4 | 1.21e+02 | 9.76e+01 | 1.20e+02 | 1.72e+02 | 1.50e+02 | 1.63e+02 | 1.80e+02 | 1.52e+02 | 1.62e+02 | 3.54e+01 | 4.09e+01 | 2.25e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.76e-02 | 6.23e-02 | 4.55e-02 | 0 | 0 | 0 |
| F6 | 1.03e+01 | 1.25e+01 | 8.65e+00 | 1.43e+01 | 1.88e+01 | 1.16e+01 | 1.44e+01 | 1.86e+01 | 1.16e+01 | 2.73e+00 | 3.74e+00 | 1.59e+00 | 0 | 0 | 0 |
| F7 | 2.61e+00 | 1.06e-01 | 1.49e+00 | 4.95e+00 | **2.11e-01** | 3.37e+00 | 5.14e+00 | **2.53e-01** | 4.14e+00 | 1.73e+00 | 1.34e-01 | 2.61e+00 | 0 | 0 | 0 |
| F8 | 8.98e+01 | 3.58e+01 | 3.70e+01 | 1.51e+02 | 6.09e+01 | 6.61e+01 | 1.56e+02 | 5.97e+01 | 7.85e+01 | 3.64e+01 | 1.14e+01 | 4.92e+01 | 0 | 0 | 0 |
| F9 | 9.86e+01 | 4.68e+01 | 4.31e+01 | 1.98e+02 | 8.06e+01 | 7.19e+01 | 1.92e+02 | 8.38e+01 | 8.66e+01 | 3.52e+01 | 1.98e+01 | 5.10e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 7.88e+03 | 4.01e+03 | 4.58e+03 | 1.26e+04 | 1.23e+04 | 6.66e+03 | 1.20e+04 | 1.01e+04 | 7.68e+03 | 1.83e+03 | 3.45e+03 | 2.84e+03 | 0 | 0 | 0 |
| F11 | 8.99e+03 | 1.34e+04 | 6.38e+03 | 1.38e+04 | 1.39e+04 | 1.32e+04 | 1.32e+04 | 1.40e+04 | 1.21e+04 | 1.36e+03 | 4.00e+02 | 2.69e+03 | 0 | 0 | 0 |
| F12 | 3.10e+00 | 2.98e+00 | 3.65e+00 | 3.98e+00 | 3.95e+00 | 4.13e+00 | 3.90e+00 | 3.95e+00 | 4.09e+00 | 3.10e-01 | 4.32e-01 | 2.81e-01 | 0 | 0 | 0 |
| F13 | 6.00e-01 | 3.68e-01 | 4.33e-01 | 7.69e-01 | 5.63e-01 | 5.77e-01 | 7.73e-01 | 5.67e-01 | 5.79e-01 | 1.17e-01 | 1.28e-01 | 1.01e-01 | 0 | 0 | 0 |
| F14 | 4.35e-01 | 2.42e-01 | 3.20e-01 | 1.07e+00 | 3.74e-01 | 8.84e-01 | 1.67e+00 | 4.38e-01 | 1.82e+00 | 2.38e+00 | 1.96e-01 | 2.87e+00 | 0 | 0 | 0 |
| F15 | 4.13e+01 | 4.53e+01 | 3.92e+01 | 6.58e+01 | 8.20e+01 | 5.56e+01 | 7.35e+01 | 8.19e+01 | 9.96e+01 | 2.93e+01 | 1.83e+01 | 1.01e+02 | 0 | 0 | 0 |
| F16 | 2.05e+01 | 2.14e+01 | 2.11e+01 | 2.15e+01 | 2.24e+01 | 2.15e+01 | 2.16e+01 | 2.24e+01 | 2.17e+01 | 5.20e-01 | 6.04e-01 | 5.96e-01 | 0 | 0 | 0 |
| F17 | 2.28e+06 | 3.97e+05 | 1.51e+06 | 6.00e+06 | **8.98e+05** | 2.67e+06 | 5.55e+06 | **1.03e+06** | 2.92e+06 | 2.26e+06 | 5.71e+05 | 1.39e+06 | 0 | 0 | 0 |
| F18 | 2.12e+06 | 1.00e+05 | 3.79e+05 | 1.03e+07 | **1.35e+05** | 5.23e+05 | 1.00e+07 | **1.36e+05** | 7.71e+05 | 3.93e+06 | 2.12e+04 | 7.62e+05 | 0 | 0 | 0 |
| F19 | 5.88e+03 | 4.30e+01 | 1.20e+02 | 2.18e+04 | 1.13e+02 | 1.74e+03 | 1.66e+05 | 9.01e+02 | 4.83e+03 | 2.84e+05 | 1.41e+03 | 7.17e+03 | 0 | 0 | 0 |
| F1 | 3.17e+07 | 6.92e+06 | 2.60e+07 | 5.22e+07 | **1.91e+07** | 4.91e+07 | 6.19e+07 | **2.05e+07** | 5.30e+07 | 2.14e+07 | 9.52e+06 | 1.96e+07 | 0 | 0 | 0 |
| F20 | 2.94e+05 | 9.31e+04 | 1.40e+05 | 3.52e+06 | **1.68e+05** | 2.75e+05 | 2.93e+08 | **1.70e+05** | 5.15e+06 | 7.12e+08 | 3.03e+04 | 1.30e+07 | 0 | 0 | 0 |
| F21 | 1.67e+06 | 3.52e+05 | 8.21e+05 | 4.30e+06 | **7.80e+05** | 2.55e+06 | 4.83e+06 | **8.90e+05** | 3.65e+06 | 2.67e+06 | 4.04e+05 | 3.39e+06 | 0 | 0 | 0 |
| F22 | 3.40e+03 | 2.13e+03 | 3.25e+03 | 6.04e+03 | **2.87e+03** | 5.02e+03 | 5.75e+03 | **2.88e+03** | 5.03e+03 | 1.43e+03 | 5.07e+02 | 1.15e+03 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.37e+02 | 2.36e+02 | 2.36e+02 | 2.37e+02 | 2.36e+02 | 1.74e-01 | 1.02e+00 | 2.25e-01 | 0 | 0 | 0 |
| F24 | 2.07e+02 | 2.99e+02 | 2.38e+02 | **2.26e+02** | 3.10e+02 | 2.63e+02 | **2.30e+02** | 3.12e+02 | 2.63e+02 | 1.98e+01 | 9.69e+00 | 1.37e+01 | 0 | 0 | 0 |
| F25 | 2.16e+02 | 2.34e+02 | 2.20e+02 | 2.26e+02 | 2.44e+02 | 2.28e+02 | 2.27e+02 | 2.49e+02 | 2.29e+02 | 5.55e+00 | 1.23e+01 | 6.00e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.42e+02 | 1.34e+02 | 1.21e+02 | 5.20e+01 | 4.90e+01 | 4.18e+01 | 0 | 0 | 0 |
| F27 | 8.57e+02 | 1.11e+03 | 7.81e+02 | 1.10e+03 | 1.36e+03 | **9.64e+02** | 1.11e+03 | 1.34e+03 | **9.40e+02** | 9.60e+01 | 1.20e+02 | 9.48e+01 | 0 | 0 | 0 |
| F28 | 1.82e+03 | 1.37e+03 | 1.59e+03 | 2.14e+03 | 1.63e+03 | 1.84e+03 | 2.39e+03 | 1.82e+03 | 2.12e+03 | 6.48e+02 | 4.57e+02 | 6.61e+02 | 0 | 0 | 0 |
| F29 | 2.63e+06 | 3.89e+05 | 1.46e+05 | 1.19e+07 | **2.20e+06** | 1.40e+07 | 2.09e+07 | **3.04e+06** | 3.46e+07 | 2.52e+07 | 3.74e+06 | 4.55e+07 | 0 | 0 | 0 |
| F2 | 1.37e+09 | 3.48e+07 | 2.16e+08 | 2.27e+09 | **1.02e+08** | 1.46e+09 | 2.23e+09 | **1.23e+08** | 1.54e+09 | 6.23e+08 | 7.70e+07 | 8.49e+08 | 0 | 0 | 0 |
| F30 | 3.97e+07 | 1.09e+07 | 7.81e+07 | 2.41e+08 | **3.28e+07** | 2.48e+08 | 2.73e+08 | **5.23e+07** | 2.29e+08 | 2.29e+08 | 4.45e+07 | 1.15e+08 | 0 | 0 | 0 |
| F3 | 2.42e+04 | 3.25e+04 | 1.72e+04 | 3.71e+04 | 5.38e+04 | 3.39e+04 | 4.10e+04 | 6.17e+04 | 3.49e+04 | 1.01e+04 | 2.72e+04 | 1.17e+04 | 0 | 0 | 0 |
| F4 | 2.08e+02 | 2.03e+02 | 1.72e+02 | 3.81e+02 | 3.05e+02 | 3.55e+02 | 3.66e+02 | 3.39e+02 | 3.63e+02 | 1.03e+02 | 8.86e+01 | 1.35e+02 | 0 | 0 | 0 |
| F5 | 2.12e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.13e-02 | 3.78e-02 | 3.08e-02 | 0 | 0 | 0 |
| F6 | 2.25e+01 | 2.88e+01 | 2.15e+01 | 3.12e+01 | 4.04e+01 | 2.84e+01 | 3.17e+01 | 3.89e+01 | 2.78e+01 | 3.51e+00 | 4.32e+00 | 4.29e+00 | 0 | 0 | 0 |
| F7 | 1.09e+01 | 1.49e+00 | 4.15e+00 | 1.64e+01 | **2.66e+00** | 2.44e+01 | 1.85e+01 | **3.17e+00** | 2.29e+01 | 6.06e+00 | 1.44e+00 | 1.07e+01 | 0 | 0 | 0 |
| F8 | 2.36e+02 | 1.01e+02 | 7.68e+01 | 3.39e+02 | 1.52e+02 | 1.52e+02 | 3.39e+02 | 1.60e+02 | 1.84e+02 | 6.66e+01 | 4.39e+01 | 9.54e+01 | 0 | 0 | 0 |
| F9 | 2.46e+02 | 1.30e+02 | 1.41e+02 | 3.90e+02 | 2.21e+02 | 1.84e+02 | 3.70e+02 | 2.25e+02 | 2.06e+02 | 6.31e+01 | 4.36e+01 | 7.88e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 2.13e+04 | 1.18e+04 | 1.38e+04 | 3.03e+04 | 2.84e+04 | 1.90e+04 | 2.85e+04 | 2.36e+04 | 2.23e+04 | 3.35e+03 | 8.29e+03 | 7.02e+03 | 0 | 0 | 0 |
| F11 | 2.78e+04 | 2.27e+04 | 2.04e+04 | 3.15e+04 | 3.17e+04 | 3.14e+04 | 3.11e+04 | 3.10e+04 | 2.94e+04 | 1.08e+03 | 2.38e+03 | 4.21e+03 | 0 | 0 | 0 |
| F12 | 3.97e+00 | 4.30e+00 | 3.98e+00 | 4.71e+00 | 4.67e+00 | 4.63e+00 | 4.56e+00 | 4.64e+00 | 4.61e+00 | 3.30e-01 | 2.14e-01 | 3.14e-01 | 0 | 0 | 0 |
| F13 | 7.04e-01 | 5.32e-01 | 6.74e-01 | 8.84e-01 | 6.48e-01 | 7.73e-01 | 8.85e-01 | 6.78e-01 | 7.74e-01 | 1.21e-01 | 1.04e-01 | 7.80e-02 | 0 | 0 | 0 |
| F14 | 1.10e+01 | 1.11e+01 | 3.84e-01 | 3.00e+01 | 3.14e+01 | 4.52e+01 | 3.19e+01 | 3.65e+01 | 4.57e+01 | 1.25e+01 | 1.42e+01 | 1.98e+01 | 0 | 0 | 0 |
| F15 | 5.96e+02 | 2.12e+03 | 4.10e+02 | 2.37e+03 | 7.17e+03 | 3.30e+03 | 2.65e+03 | 1.08e+04 | 4.36e+03 | 1.49e+03 | 8.65e+03 | 4.05e+03 | 0 | 0 | 0 |
| F16 | 4.55e+01 | 4.60e+01 | 4.52e+01 | 4.65e+01 | 4.69e+01 | 4.62e+01 | 4.65e+01 | 4.70e+01 | 4.62e+01 | 5.14e-01 | 4.61e-01 | 6.29e-01 | 0 | 0 | 0 |
| F17 | 1.62e+07 | 4.03e+06 | 8.18e+06 | 3.27e+07 | 1.36e+07 | 1.99e+07 | 3.21e+07 | 1.50e+07 | 2.07e+07 | 1.18e+07 | 7.01e+06 | 8.48e+06 | 0 | 0 | 0 |
| F18 | 4.00e+07 | 2.29e+05 | 2.73e+06 | 8.44e+07 | **2.84e+05** | 6.75e+06 | 8.42e+07 | **3.19e+05** | 6.97e+06 | 2.58e+07 | 7.80e+04 | 3.63e+06 | 0 | 0 | 0 |
| F19 | 1.61e+05 | 4.66e+02 | 3.56e+03 | 4.53e+05 | **3.28e+03** | 2.35e+05 | 8.86e+05 | **3.45e+04** | 4.19e+05 | 9.48e+05 | 5.69e+04 | 5.17e+05 | 0 | 0 | 0 |
| F1 | 1.97e+08 | 1.45e+08 | 1.93e+08 | 3.24e+08 | **2.11e+08** | 3.37e+08 | 3.78e+08 | **2.13e+08** | 3.48e+08 | 1.31e+08 | 4.26e+07 | 8.81e+07 | 0 | 0 | 0 |
| F20 | 7.51e+06 | 2.73e+05 | 2.81e+05 | 9.30e+08 | 4.97e+05 | 4.24e+05 | 1.29e+09 | 1.30e+06 | 6.17e+07 | 1.28e+09 | 1.81e+06 | 2.36e+08 | 0 | 0 | 0 |
| F21 | 2.02e+07 | 9.99e+06 | 2.34e+07 | 5.51e+07 | **2.46e+07** | 4.89e+07 | 5.97e+07 | **2.39e+07** | 4.38e+07 | 2.97e+07 | 6.81e+06 | 1.48e+07 | 0 | 0 | 0 |
| F22 | 1.31e+04 | 4.91e+03 | 7.11e+03 | 6.47e+04 | **6.65e+03** | 9.29e+03 | 7.10e+05 | **6.91e+03** | 9.13e+03 | 2.30e+06 | 1.17e+03 | 1.34e+03 | 0 | 0 | 0 |
| F23 | 2.01e+02 | 2.28e+02 | 2.04e+02 | **2.02e+02** | 2.41e+02 | 2.06e+02 | **2.02e+02** | 2.41e+02 | 2.06e+02 | 5.23e-01 | 5.05e+00 | 1.14e+00 | 0 | 0 | 0 |
| F24 | 3.27e+02 | 5.05e+02 | 3.80e+02 | **3.75e+02** | 5.40e+02 | 4.14e+02 | **3.73e+02** | 5.45e+02 | 4.09e+02 | 2.79e+01 | 2.76e+01 | 1.40e+01 | 0 | 0 | 0 |
| F25 | 2.81e+02 | 3.01e+02 | 2.85e+02 | 3.00e+02 | 3.29e+02 | 3.03e+02 | 3.03e+02 | 3.34e+02 | 3.02e+02 | 1.53e+01 | 2.00e+01 | 7.95e+00 | 0 | 0 | 0 |
| F26 | 2.07e+02 | 2.06e+02 | 2.08e+02 | 2.14e+02 | 2.08e+02 | 2.10e+02 | 2.15e+02 | 2.09e+02 | 2.10e+02 | 4.62e+00 | 2.50e+00 | 1.78e+00 | 0 | 0 | 0 |
| F27 | 2.27e+03 | 2.60e+03 | 1.95e+03 | 2.50e+03 | 2.97e+03 | 2.25e+03 | 2.51e+03 | 2.93e+03 | 2.25e+03 | 1.47e+02 | 1.82e+02 | 2.14e+02 | 0 | 0 | 0 |
| F28 | 5.23e+03 | 3.29e+03 | 5.16e+03 | 7.11e+03 | **4.72e+03** | 6.51e+03 | 7.37e+03 | **4.77e+03** | 6.93e+03 | 1.43e+03 | 1.09e+03 | 1.30e+03 | 0 | 0 | 0 |
| F29 | 2.92e+08 | 1.90e+08 | 4.21e+08 | 8.63e+08 | 5.96e+08 | 1.04e+09 | 8.85e+08 | 6.58e+08 | 1.04e+09 | 3.05e+08 | 3.22e+08 | 4.63e+08 | 0 | 0 | 0 |
| F2 | 7.81e+09 | 6.95e+09 | 8.75e+09 | 1.52e+10 | 1.36e+10 | 1.58e+10 | 1.62e+10 | 1.35e+10 | 1.65e+10 | 4.99e+09 | 4.66e+09 | 5.65e+09 | 0 | 0 | 0 |
| F30 | 3.11e+09 | 6.30e+08 | 3.41e+09 | 9.08e+09 | **1.86e+09** | 6.22e+09 | 9.68e+09 | **1.79e+09** | 7.12e+09 | 3.45e+09 | 7.04e+08 | 3.30e+09 | 0 | 0 | 0 |
| F3 | 1.12e+05 | 1.42e+05 | 1.04e+05 | 1.61e+05 | 1.95e+05 | 1.38e+05 | 1.57e+05 | 1.91e+05 | 1.41e+05 | 2.82e+04 | 3.42e+04 | 2.44e+04 | 0 | 0 | 0 |
| F4 | 1.11e+03 | 1.14e+03 | 1.01e+03 | 1.37e+03 | 1.48e+03 | 1.43e+03 | 1.44e+03 | 1.59e+03 | 1.46e+03 | 3.49e+02 | 3.68e+02 | 3.36e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.27e-02 | 2.14e-02 | 2.22e-02 | 0 | 0 | 0 |
| F6 | 7.45e+01 | 9.30e+01 | 7.11e+01 | 8.42e+01 | 1.08e+02 | 7.91e+01 | 8.45e+01 | 1.06e+02 | 7.98e+01 | 5.55e+00 | 9.43e+00 | 6.93e+00 | 0 | 0 | 0 |
| F7 | 6.65e+01 | 4.62e+01 | 8.92e+01 | 1.40e+02 | 1.34e+02 | 1.62e+02 | 1.31e+02 | 1.47e+02 | 1.63e+02 | 3.20e+01 | 5.02e+01 | 5.44e+01 | 0 | 0 | 0 |
| F8 | 6.29e+02 | 4.51e+02 | 3.64e+02 | 7.31e+02 | 5.42e+02 | 4.67e+02 | 7.44e+02 | 5.31e+02 | 5.14e+02 | 1.18e+02 | 6.90e+01 | 1.28e+02 | 0 | 0 | 0 |
| F9 | 8.16e+02 | 5.54e+02 | 4.98e+02 | 9.67e+02 | 7.23e+02 | 6.23e+02 | 9.64e+02 | 7.18e+02 | 6.64e+02 | 9.13e+01 | 7.75e+01 | 1.69e+02 | 0 | 0 | 0 |

**Table A14. CEC2014, profile 100 × 500.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 8.82e+01 | 4.34e+01 | 2.75e+01 | 2.89e+02 | 1.59e+02 | 1.93e+02 | 3.87e+02 | 1.76e+02 | 3.28e+02 | 2.56e+02 | 1.33e+02 | 3.25e+02 | 0 | 0 | 0 |
| F11 | 1.44e+02 | 1.25e+02 | 8.90e+01 | 1.08e+03 | 1.30e+03 | 5.03e+02 | 9.73e+02 | 1.15e+03 | 5.97e+02 | 3.96e+02 | 4.29e+02 | 4.34e+02 | 0 | 0 | 0 |
| F12 | 9.17e-01 | 8.87e-01 | 5.31e-01 | 1.38e+00 | 1.33e+00 | 1.34e+00 | 1.30e+00 | 1.35e+00 | 1.28e+00 | 2.20e-01 | 2.30e-01 | 3.24e-01 | 0 | 0 | 0 |
| F13 | 1.16e-01 | 7.68e-02 | 1.12e-01 | 2.50e-01 | 2.00e-01 | 1.84e-01 | 2.48e-01 | 2.08e-01 | 1.95e-01 | 7.07e-02 | 7.15e-02 | 6.30e-02 | 0 | 0 | 0 |
| F14 | 1.24e-01 | 8.12e-02 | 8.44e-02 | 2.22e-01 | 1.76e-01 | 1.80e-01 | 2.08e-01 | 1.85e-01 | 1.86e-01 | 4.85e-02 | 6.20e-02 | 5.66e-02 | 0 | 0 | 0 |
| F15 | 1.58e+00 | 3.77e-01 | 7.63e-01 | 2.51e+00 | 1.15e+00 | 2.24e+00 | 2.61e+00 | 1.21e+00 | 2.21e+00 | 6.21e-01 | 7.37e-01 | 8.96e-01 | 0 | 0 | 0 |
| F16 | 1.65e+00 | 1.84e+00 | 1.26e+00 | 2.41e+00 | 2.31e+00 | 2.06e+00 | 2.43e+00 | 2.35e+00 | 1.94e+00 | 4.01e-01 | 3.05e-01 | 4.64e-01 | 0 | 0 | 0 |
| F17 | 6.26e+03 | 6.48e+02 | 7.98e+03 | 2.19e+04 | **1.40e+03** | 1.25e+04 | 1.89e+04 | **2.45e+03** | 1.61e+04 | 8.45e+03 | 1.94e+03 | 8.46e+03 | 0 | 0 | 0 |
| F18 | 9.30e+03 | 4.38e+00 | 8.86e+03 | 2.36e+04 | **3.62e+02** | 2.66e+04 | 2.43e+04 | **5.96e+02** | 2.82e+04 | 1.27e+04 | 7.65e+02 | 1.26e+04 | 0 | 0 | 0 |
| F19 | 1.04e+01 | 2.00e+00 | 4.97e+00 | 1.31e+01 | 4.53e+00 | 1.05e+01 | 1.53e+01 | 6.87e+00 | 1.04e+01 | 4.79e+00 | 6.15e+00 | 3.72e+00 | 0 | 0 | 0 |
| F1 | 2.81e+05 | 3.08e+02 | 2.43e+05 | 6.82e+05 | **1.41e+04** | 7.11e+05 | 1.11e+06 | **1.99e+04** | 1.14e+06 | 9.96e+05 | 2.11e+04 | 1.04e+06 | 0 | 0 | 0 |
| F20 | 9.59e+03 | 1.27e+03 | 1.20e+04 | 2.13e+04 | **7.00e+03** | 2.81e+04 | 2.89e+04 | **9.40e+03** | 3.04e+04 | 2.12e+04 | 8.15e+03 | 1.36e+04 | 0 | 0 | 0 |
| F21 | 1.54e+03 | 1.84e+01 | 1.28e+03 | 6.29e+03 | **2.74e+02** | 4.25e+03 | 7.22e+03 | **3.32e+02** | 7.42e+03 | 4.99e+03 | 1.92e+02 | 7.56e+03 | 0 | 0 | 0 |
| F22 | 2.48e+01 | 2.02e+01 | 2.15e+01 | 2.66e+01 | 2.17e+01 | 2.49e+01 | 8.80e+01 | 1.08e+02 | 9.62e+01 | 1.00e+02 | 1.10e+02 | 1.05e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.37e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.02e+02 | 2.42e+02 | 2.14e+02 | 9.52e+00 | 1.90e+00 | 2.01e+01 | 0 | 0 | 0 |
| F24 | 1.10e+02 | 1.08e+02 | 1.06e+02 | 1.31e+02 | 1.15e+02 | 1.14e+02 | 1.27e+02 | 1.16e+02 | 1.15e+02 | 9.26e+00 | 4.13e+00 | 4.80e+00 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 2.83e-01 | 6.28e-01 | 1.93e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 3.80e-02 | 5.84e-02 | 5.50e-02 | 0 | 0 | 0 |
| F27 | 3.78e+00 | 3.34e+00 | 3.40e+00 | 4.01e+02 | **4.00e+02** | 4.01e+02 | 3.22e+02 | **3.21e+02** | 3.22e+02 | 1.64e+02 | 1.64e+02 | 1.64e+02 | 0 | 0 | 0 |
| F28 | 3.74e+02 | 3.78e+02 | 3.57e+02 | 3.81e+02 | 3.84e+02 | 3.79e+02 | 4.25e+02 | 4.25e+02 | 4.07e+02 | 5.93e+01 | 5.34e+01 | 5.33e+01 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | **5.31e+06** | 5.31e+06 | 5.16e+06 | **4.99e+06** | 5.40e+06 | 3.10e+05 | 4.11e+05 | 5.91e+05 | 0 | 0 | 0 |
| F2 | 5.37e+05 | 7.83e+00 | 1.27e+04 | 1.29e+06 | **5.65e+02** | 1.92e+04 | 1.32e+06 | **8.67e+02** | 2.73e+05 | 5.87e+05 | 8.57e+02 | 9.63e+05 | 0 | 0 | 0 |
| F30 | 6.18e+03 | 3.47e+03 | 2.18e+04 | 6.60e+04 | 7.09e+03 | 8.97e+04 | 7.79e+04 | 2.47e+04 | 1.18e+05 | 6.62e+04 | 3.44e+04 | 8.67e+04 | 0 | 0 | 0 |
| F3 | 4.37e+01 | 4.45e+01 | 6.39e+01 | 4.82e+02 | 2.55e+02 | 6.02e+02 | 6.91e+02 | 7.40e+02 | 8.37e+02 | 9.16e+02 | 8.29e+02 | 1.10e+03 | 0 | 0 | 0 |
| F4 | 5.18e+00 | 4.26e-01 | 4.74e-01 | 3.54e+01 | **4.61e+00** | 3.50e+01 | 3.14e+01 | **1.58e+01** | 3.09e+01 | 1.04e+01 | 1.61e+01 | 1.12e+01 | 0 | 0 | 0 |
| F5 | 2.02e+01 | 2.02e+01 | 2.03e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 8.83e-02 | 9.85e-02 | 8.12e-02 | 0 | 0 | 0 |
| F6 | 9.30e-01 | 7.33e-02 | 5.28e-01 | 1.84e+00 | 1.99e+00 | 8.36e-01 | 1.82e+00 | 1.87e+00 | 1.02e+00 | 7.20e-01 | 1.16e+00 | 5.98e-01 | 0 | 0 | 0 |
| F7 | 8.37e-01 | 1.23e-02 | 4.55e-01 | 1.05e+00 | **1.25e-01** | 7.46e-01 | 1.12e+00 | **1.35e-01** | 7.62e-01 | 2.17e-01 | 9.42e-02 | 2.30e-01 | 0 | 0 | 0 |
| F8 | 1.84e+00 | 1.99e+00 | 3.05e+00 | 1.96e+01 | 3.98e+00 | 9.14e+00 | 1.83e+01 | 5.46e+00 | 1.20e+01 | 7.67e+00 | 3.51e+00 | 9.53e+00 | 0 | 0 | 0 |
| F9 | 6.34e+00 | 2.98e+00 | 4.00e+00 | 2.85e+01 | 5.97e+00 | 1.25e+01 | 2.52e+01 | 7.03e+00 | 1.62e+01 | 1.05e+01 | 3.50e+00 | 1.17e+01 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 6.28e+02 | 1.74e+02 | 5.27e+02 | 3.00e+03 | 2.37e+03 | 1.28e+03 | 2.79e+03 | 1.95e+03 | 1.63e+03 | 1.12e+03 | 1.40e+03 | 1.05e+03 | 0 | 0 | 0 |
| F11 | 8.07e+02 | 8.12e+02 | 1.54e+02 | 3.44e+03 | 3.46e+03 | 1.12e+03 | 3.18e+03 | 3.16e+03 | 1.90e+03 | 9.07e+02 | 1.05e+03 | 1.40e+03 | 0 | 0 | 0 |
| F12 | 1.48e+00 | 1.61e+00 | 1.37e+00 | 2.17e+00 | 2.45e+00 | 2.33e+00 | 2.12e+00 | 2.29e+00 | 2.20e+00 | 3.09e-01 | 3.46e-01 | 3.99e-01 | 0 | 0 | 0 |
| F13 | 2.81e-01 | 1.95e-01 | 2.11e-01 | 3.02e-01 | 3.54e-01 | 2.93e-01 | 3.37e-01 | 3.60e-01 | 2.96e-01 | 6.44e-02 | 8.75e-02 | 4.63e-02 | 0 | 0 | 0 |
| F14 | 2.48e-01 | 1.92e-01 | 2.08e-01 | 7.73e-01 | **3.16e-01** | 6.42e-01 | 7.25e-01 | **3.47e-01** | 5.48e-01 | 2.51e-01 | 1.12e-01 | 2.31e-01 | 0 | 0 | 0 |
| F15 | 8.29e+00 | 2.59e+00 | 2.69e+00 | 1.05e+01 | 4.40e+00 | 6.95e+00 | 1.03e+01 | 4.74e+00 | 6.55e+00 | 1.29e+00 | 1.92e+00 | 1.90e+00 | 0 | 0 | 0 |
| F16 | 6.55e+00 | 5.54e+00 | 6.43e+00 | 6.99e+00 | 6.88e+00 | 6.85e+00 | 7.03e+00 | 6.86e+00 | 6.87e+00 | 3.40e-01 | 5.91e-01 | 3.32e-01 | 0 | 0 | 0 |
| F17 | 4.93e+04 | 1.52e+04 | 3.53e+04 | 1.15e+05 | 4.46e+04 | 1.03e+05 | 1.28e+05 | 6.20e+04 | 1.13e+05 | 5.37e+04 | 5.12e+04 | 6.17e+04 | 0 | 0 | 0 |
| F18 | 6.50e+04 | 2.25e+04 | 5.92e+04 | 2.11e+05 | **3.86e+04** | 8.99e+04 | 2.51e+05 | **4.41e+04** | 8.86e+04 | 1.15e+05 | 1.70e+04 | 1.87e+04 | 0 | 0 | 0 |
| F19 | 6.05e+01 | 8.02e+00 | 1.47e+01 | 4.32e+02 | 1.20e+01 | 1.91e+01 | 5.98e+02 | 1.37e+01 | 2.02e+01 | 8.08e+02 | 8.00e+00 | 5.13e+00 | 0 | 0 | 0 |
| F1 | 8.54e+05 | 6.88e+04 | 6.62e+05 | 5.44e+06 | **2.81e+05** | 3.20e+06 | 5.39e+06 | **3.38e+05** | 5.32e+06 | 3.04e+06 | 2.01e+05 | 4.88e+06 | 0 | 0 | 0 |
| F20 | 6.25e+04 | 3.23e+03 | 5.72e+04 | 1.09e+05 | **1.79e+04** | 1.13e+05 | 1.27e+05 | **2.47e+04** | 1.09e+05 | 5.68e+04 | 2.13e+04 | 3.82e+04 | 0 | 0 | 0 |
| F21 | 1.68e+05 | 4.61e+03 | 5.67e+04 | 8.67e+05 | **1.31e+04** | 2.66e+05 | 1.08e+06 | **1.27e+04** | 5.79e+05 | 9.18e+05 | 5.87e+03 | 6.48e+05 | 0 | 0 | 0 |
| F22 | 4.94e+02 | 2.72e+01 | 2.95e+01 | 1.69e+03 | 1.70e+02 | 5.26e+02 | 1.92e+03 | 2.02e+02 | 6.99e+02 | 1.14e+03 | 1.82e+02 | 5.70e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 1.93e+02 | 1.94e+02 | 2.07e+02 | 2.07e+02 | 2.03e+02 | 1.47e+01 | 1.49e+01 | 1.39e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.13e+02 | 2.00e+02 | **2.00e+02** | 2.17e+02 | 2.00e+02 | **2.00e+02** | 2.17e+02 | 2.01e+02 | 2.22e-02 | 3.59e+00 | 2.44e+00 | 0 | 0 | 0 |
| F25 | 2.03e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.04e+02 | 2.03e+02 | 2.04e+02 | 2.05e+02 | 2.04e+02 | 6.39e-01 | 2.15e+00 | 7.73e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 7.97e-02 | 7.51e-02 | 5.78e-02 | 0 | 0 | 0 |
| F27 | 3.90e+02 | 3.46e+02 | 3.38e+02 | 4.07e+02 | 4.04e+02 | 3.99e+02 | 4.19e+02 | 4.18e+02 | 3.91e+02 | 2.37e+01 | 4.60e+01 | 2.98e+01 | 0 | 0 | 0 |
| F28 | 6.71e+02 | 6.10e+02 | 5.66e+02 | 7.68e+02 | 8.05e+02 | 7.27e+02 | 8.22e+02 | 7.90e+02 | 7.36e+02 | 1.33e+02 | 1.10e+02 | 1.18e+02 | 0 | 0 | 0 |
| F29 | 5.34e+03 | 1.47e+03 | 1.95e+03 | 2.11e+04 | 5.05e+03 | 9.06e+03 | 2.53e+04 | 7.20e+03 | 3.17e+04 | 2.25e+04 | 6.08e+03 | 8.67e+04 | 0 | 0 | 0 |
| F2 | 1.58e+07 | 1.12e-07 | 1.76e+06 | 7.04e+07 | **2.58e-06** | 5.14e+07 | 7.72e+07 | **3.11e-05** | 7.60e+07 | 4.49e+07 | 7.41e-05 | 7.80e+07 | 0 | 0 | 0 |
| F30 | 6.00e+04 | 2.82e+04 | 3.34e+04 | 1.40e+05 | 8.02e+04 | 2.09e+05 | 3.52e+05 | 1.01e+05 | 1.77e+06 | 4.14e+05 | 5.94e+04 | 3.60e+06 | 0 | 0 | 0 |
| F3 | 7.66e+02 | 4.92e+02 | 1.47e+03 | 4.34e+03 | 3.75e+03 | 3.14e+03 | 3.75e+03 | 3.77e+03 | 4.09e+03 | 1.54e+03 | 3.28e+03 | 2.53e+03 | 0 | 0 | 0 |
| F4 | 3.47e+01 | 1.56e+01 | 2.27e+01 | 4.31e+01 | 2.05e+01 | 4.45e+01 | 4.80e+01 | 3.43e+01 | 5.56e+01 | 1.66e+01 | 3.19e+01 | 3.43e+01 | 0 | 0 | 0 |
| F5 | 2.05e+01 | 2.04e+01 | 2.07e+01 | 2.08e+01 | **2.06e+01** | 2.08e+01 | 2.08e+01 | **2.06e+01** | 2.08e+01 | 1.08e-01 | 1.09e-01 | 6.63e-02 | 0 | 0 | 0 |
| F6 | 3.85e+00 | 2.42e+00 | 1.99e+00 | 4.96e+00 | 5.29e+00 | 4.38e+00 | 5.33e+00 | 5.14e+00 | 4.32e+00 | 1.18e+00 | 1.56e+00 | 1.47e+00 | 0 | 0 | 0 |
| F7 | 1.41e+00 | 0 | 1.16e+00 | 1.76e+00 | **1.72e-02** | 1.68e+00 | 1.98e+00 | **2.52e-02** | 1.98e+00 | 5.42e-01 | 3.11e-02 | 7.63e-01 | 0 | 13 | 0 |
| F8 | 3.04e+01 | 1.29e+01 | 1.41e+01 | 8.85e+01 | 2.59e+01 | 2.60e+01 | 8.21e+01 | 2.54e+01 | 2.78e+01 | 2.45e+01 | 8.91e+00 | 1.08e+01 | 0 | 0 | 0 |
| F9 | 4.23e+01 | 1.49e+01 | 2.22e+01 | 9.11e+01 | 2.59e+01 | 3.23e+01 | 7.89e+01 | 2.53e+01 | 4.76e+01 | 2.28e+01 | 7.71e+00 | 2.85e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 2.62e+03 | 4.35e+02 | 1.34e+03 | 5.21e+03 | 5.13e+03 | 2.29e+03 | 4.93e+03 | 4.47e+03 | 3.04e+03 | 1.54e+03 | 2.41e+03 | 1.95e+03 | 0 | 0 | 0 |
| F11 | 4.33e+03 | 7.07e+03 | 2.13e+03 | 6.99e+03 | 7.53e+03 | 3.80e+03 | 6.81e+03 | 7.53e+03 | 4.72e+03 | 1.01e+03 | 2.27e+02 | 2.13e+03 | 0 | 0 | 0 |
| F12 | 2.31e+00 | 2.31e+00 | 2.58e+00 | 2.90e+00 | 2.95e+00 | 3.02e+00 | 2.89e+00 | 2.90e+00 | 3.03e+00 | 3.22e-01 | 3.67e-01 | 2.10e-01 | 0 | 0 | 0 |
| F13 | 3.87e-01 | 2.25e-01 | 2.83e-01 | 5.10e-01 | 4.42e-01 | 4.19e-01 | 5.26e-01 | 4.28e-01 | 4.28e-01 | 1.08e-01 | 1.22e-01 | 7.60e-02 | 0 | 0 | 0 |
| F14 | 3.21e-01 | 2.38e-01 | 1.98e-01 | 9.92e-01 | 3.01e-01 | 3.42e-01 | 7.75e-01 | 3.08e-01 | 5.44e-01 | 3.44e-01 | 5.38e-02 | 3.19e-01 | 0 | 0 | 0 |
| F15 | 1.30e+01 | 6.52e+00 | 9.04e+00 | 2.10e+01 | **1.17e+01** | 1.82e+01 | 2.00e+01 | **1.21e+01** | 1.71e+01 | 3.06e+00 | 4.40e+00 | 3.31e+00 | 0 | 0 | 0 |
| F16 | 1.15e+01 | 1.12e+01 | 1.06e+01 | 1.22e+01 | 1.23e+01 | **1.18e+01** | 1.22e+01 | 1.23e+01 | **1.17e+01** | 3.41e-01 | 6.64e-01 | 4.96e-01 | 0 | 0 | 0 |
| F17 | 1.80e+05 | 1.90e+04 | 1.31e+05 | 7.29e+05 | **7.59e+04** | 4.79e+05 | 8.44e+05 | **1.17e+05** | 7.20e+05 | 5.26e+05 | 1.12e+05 | 5.37e+05 | 0 | 0 | 0 |
| F18 | 4.25e+05 | 4.13e+04 | 7.63e+04 | 1.02e+06 | **7.05e+04** | 1.09e+05 | 1.08e+06 | **6.94e+04** | 1.64e+05 | 4.73e+05 | 1.72e+04 | 2.06e+05 | 0 | 0 | 0 |
| F19 | 2.18e+02 | 2.01e+01 | 3.42e+01 | 1.65e+03 | 3.45e+01 | 2.15e+02 | 2.21e+04 | 2.77e+02 | 2.25e+03 | 7.27e+04 | 4.61e+02 | 4.17e+03 | 0 | 0 | 0 |
| F1 | 1.28e+07 | 2.19e+06 | 7.74e+06 | 2.79e+07 | **5.01e+06** | 2.74e+07 | 3.37e+07 | **6.01e+06** | 2.58e+07 | 1.76e+07 | 3.51e+06 | 1.10e+07 | 0 | 0 | 0 |
| F20 | 8.69e+04 | 3.10e+04 | 8.05e+04 | 1.59e+05 | **6.66e+04** | 1.14e+05 | 1.60e+05 | **7.22e+04** | 1.13e+05 | 5.19e+04 | 3.35e+04 | 1.91e+04 | 0 | 0 | 0 |
| F21 | 1.33e+05 | 1.72e+04 | 2.32e+04 | 6.63e+05 | **2.87e+04** | 3.45e+05 | 7.23e+05 | **2.95e+04** | 4.86e+05 | 5.49e+05 | 9.12e+03 | 4.31e+05 | 0 | 0 | 0 |
| F22 | 1.98e+03 | 1.57e+02 | 1.84e+03 | 5.11e+03 | **8.84e+02** | 3.38e+03 | 5.12e+03 | **9.67e+02** | 3.87e+03 | 1.90e+03 | 4.79e+02 | 1.37e+03 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.24e+02 | **2.23e+02** | 2.24e+02 | 2.24e+02 | **2.23e+02** | 2.25e+02 | 7.36e-01 | 2.22e-01 | 2.52e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.23e+02 | 2.00e+02 | **2.00e+02** | 2.41e+02 | 2.00e+02 | **2.00e+02** | 2.39e+02 | 2.00e+02 | 3.79e-02 | 7.61e+00 | 2.12e-01 | 0 | 0 | 0 |
| F25 | 2.08e+02 | 2.11e+02 | 2.09e+02 | 2.12e+02 | 2.22e+02 | 2.13e+02 | 2.12e+02 | 2.22e+02 | 2.12e+02 | 2.38e+00 | 6.06e+00 | 2.13e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 1.07e+02 | 1.07e+02 | 6.58e-02 | 2.57e+01 | 2.58e+01 | 0 | 0 | 0 |
| F27 | 5.44e+02 | 6.82e+02 | 4.64e+02 | 6.78e+02 | 7.47e+02 | **5.40e+02** | 6.53e+02 | 7.45e+02 | **5.78e+02** | 6.59e+01 | 4.49e+01 | 8.18e+01 | 0 | 0 | 0 |
| F28 | 9.87e+02 | 8.91e+02 | 7.88e+02 | 1.05e+03 | 9.62e+02 | 9.78e+02 | 1.11e+03 | 9.96e+02 | 1.06e+03 | 1.70e+02 | 1.27e+02 | 2.57e+02 | 0 | 0 | 0 |
| F29 | 9.58e+04 | 4.83e+03 | 8.96e+03 | 1.47e+06 | **2.27e+04** | 7.22e+05 | 2.59e+06 | **2.54e+04** | 3.04e+06 | 3.08e+06 | 1.64e+04 | 5.02e+06 | 0 | 0 | 0 |
| F2 | 1.68e+08 | 6.80e+02 | 2.18e+07 | 3.57e+08 | **9.48e+03** | 2.69e+08 | 4.17e+08 | **9.73e+03** | 2.75e+08 | 1.73e+08 | 6.64e+03 | 1.93e+08 | 0 | 0 | 0 |
| F30 | 6.08e+06 | 4.06e+04 | 5.64e+05 | 2.11e+07 | **5.99e+05** | 1.65e+07 | 2.78e+07 | **1.63e+06** | 2.91e+07 | 1.77e+07 | 3.00e+06 | 3.09e+07 | 0 | 0 | 0 |
| F3 | 4.41e+03 | 8.26e+02 | 1.82e+03 | 9.96e+03 | 4.43e+03 | 7.85e+03 | 9.91e+03 | 7.13e+03 | 8.18e+03 | 3.36e+03 | 5.16e+03 | 3.74e+03 | 0 | 0 | 0 |
| F4 | 1.38e+02 | 8.47e+01 | 1.07e+02 | 1.72e+02 | 1.36e+02 | 1.67e+02 | 1.84e+02 | 1.32e+02 | 1.65e+02 | 3.84e+01 | 2.09e+01 | 3.39e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.09e+01 | 2.08e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 4.81e-02 | 5.94e-02 | 6.69e-02 | 0 | 0 | 0 |
| F6 | 9.14e+00 | 1.49e+01 | 5.66e+00 | 1.34e+01 | 1.81e+01 | **1.05e+01** | 1.33e+01 | 1.89e+01 | **1.05e+01** | 1.60e+00 | 2.78e+00 | 2.96e+00 | 0 | 0 | 0 |
| F7 | 2.55e+00 | 3.83e-04 | 1.36e+00 | 4.26e+00 | **3.30e-03** | 4.01e+00 | 4.90e+00 | **1.16e-02** | 4.64e+00 | 2.11e+00 | 1.45e-02 | 2.78e+00 | 0 | 0 | 0 |
| F8 | 6.40e+01 | 2.49e+01 | 3.52e+01 | 1.52e+02 | 6.37e+01 | 5.49e+01 | 1.42e+02 | 6.30e+01 | 7.52e+01 | 4.32e+01 | 1.89e+01 | 4.88e+01 | 0 | 0 | 0 |
| F9 | 8.46e+01 | 3.28e+01 | 4.93e+01 | 1.98e+02 | 8.36e+01 | 6.87e+01 | 1.80e+02 | 8.26e+01 | 1.07e+02 | 4.37e+01 | 2.49e+01 | 6.75e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 7.32e+03 | 2.69e+03 | 4.18e+03 | 1.28e+04 | 1.18e+04 | 5.78e+03 | 1.22e+04 | 1.03e+04 | 7.30e+03 | 2.00e+03 | 3.91e+03 | 3.36e+03 | 0 | 0 | 0 |
| F11 | 7.19e+03 | 5.54e+03 | 5.03e+03 | 1.38e+04 | 1.41e+04 | 1.28e+04 | 1.32e+04 | 1.35e+04 | 1.03e+04 | 1.74e+03 | 2.27e+03 | 3.94e+03 | 0 | 0 | 0 |
| F12 | 3.53e+00 | 3.09e+00 | 3.60e+00 | 3.98e+00 | 4.02e+00 | 4.11e+00 | 4.02e+00 | 3.98e+00 | 4.16e+00 | 2.93e-01 | 3.73e-01 | 3.60e-01 | 0 | 0 | 0 |
| F13 | 6.06e-01 | 4.58e-01 | 5.34e-01 | 7.94e-01 | 5.83e-01 | 6.32e-01 | 7.90e-01 | 6.06e-01 | 6.42e-01 | 1.10e-01 | 1.01e-01 | 7.46e-02 | 0 | 0 | 0 |
| F14 | 3.79e-01 | 3.07e-01 | 3.02e-01 | 5.55e-01 | **3.71e-01** | 1.00e+00 | 1.03e+00 | **4.40e-01** | 8.71e-01 | 1.07e+00 | 1.72e-01 | 3.35e-01 | 0 | 0 | 0 |
| F15 | 4.27e+01 | 2.59e+01 | 3.81e+01 | 4.95e+01 | 4.93e+01 | 6.22e+01 | 6.84e+01 | 5.15e+01 | 1.88e+02 | 3.95e+01 | 2.16e+01 | 4.34e+02 | 0 | 0 | 0 |
| F16 | 2.13e+01 | 2.13e+01 | 2.02e+01 | 2.20e+01 | 2.23e+01 | 2.14e+01 | 2.21e+01 | 2.23e+01 | 2.13e+01 | 3.56e-01 | 5.00e-01 | 6.76e-01 | 0 | 0 | 0 |
| F17 | 9.38e+05 | 2.16e+05 | 6.77e+05 | 4.94e+06 | **5.61e+05** | 3.19e+06 | 4.63e+06 | **8.25e+05** | 3.71e+06 | 2.09e+06 | 4.89e+05 | 3.06e+06 | 0 | 0 | 0 |
| F18 | 3.10e+06 | 1.10e+05 | 2.16e+05 | 5.99e+06 | **1.24e+05** | 2.66e+05 | 8.04e+06 | **1.29e+05** | 3.00e+05 | 8.29e+06 | 1.76e+04 | 9.74e+04 | 0 | 0 | 0 |
| F19 | 1.36e+03 | 3.37e+01 | 1.18e+02 | 8.25e+03 | **4.98e+01** | 2.00e+03 | 2.93e+04 | **5.70e+02** | 1.38e+04 | 5.58e+04 | 1.65e+03 | 3.21e+04 | 0 | 0 | 0 |
| F1 | 2.83e+07 | 4.85e+06 | 2.69e+07 | 6.44e+07 | **9.87e+06** | 5.18e+07 | 6.60e+07 | **1.06e+07** | 5.21e+07 | 1.88e+07 | 4.38e+06 | 2.39e+07 | 0 | 0 | 0 |
| F20 | 1.66e+05 | 9.78e+04 | 1.75e+05 | 2.87e+05 | **1.55e+05** | 2.04e+05 | 3.31e+08 | **1.55e+05** | 2.25e+05 | 7.77e+08 | 3.28e+04 | 5.12e+04 | 0 | 0 | 0 |
| F21 | 1.01e+06 | 2.23e+05 | 6.74e+05 | 4.16e+06 | **5.17e+05** | 1.65e+06 | 5.38e+06 | **6.53e+05** | 2.57e+06 | 3.97e+06 | 5.00e+05 | 2.50e+06 | 0 | 0 | 0 |
| F22 | 3.00e+03 | 2.00e+03 | 3.51e+03 | 5.52e+03 | **2.70e+03** | 4.80e+03 | 6.01e+03 | **2.74e+03** | 4.81e+03 | 1.64e+03 | 5.36e+02 | 7.56e+02 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 8.94e-02 | 2.05e-01 | 1.56e-01 | 0 | 0 | 0 |
| F24 | 2.01e+02 | 2.94e+02 | 2.03e+02 | **2.01e+02** | 3.06e+02 | 2.07e+02 | **2.02e+02** | 3.07e+02 | 2.06e+02 | 2.23e+00 | 8.91e+00 | 2.51e+00 | 0 | 0 | 0 |
| F25 | 2.22e+02 | 2.31e+02 | 2.21e+02 | 2.28e+02 | 2.52e+02 | 2.26e+02 | 2.28e+02 | 2.54e+02 | 2.26e+02 | 3.69e+00 | 1.05e+01 | 3.70e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.35e+02 | 1.47e+02 | 1.27e+02 | 4.96e+01 | 5.18e+01 | 4.60e+01 | 0 | 0 | 0 |
| F27 | 9.20e+02 | 1.22e+03 | 7.45e+02 | 1.04e+03 | 1.31e+03 | **9.18e+02** | 1.05e+03 | 1.32e+03 | **9.11e+02** | 1.08e+02 | 7.58e+01 | 7.25e+01 | 0 | 0 | 0 |
| F28 | 1.71e+03 | 1.27e+03 | 1.46e+03 | 2.01e+03 | 1.54e+03 | 1.82e+03 | 2.11e+03 | 1.80e+03 | 2.04e+03 | 2.74e+02 | 6.23e+02 | 5.41e+02 | 0 | 0 | 0 |
| F29 | 5.16e+06 | 2.45e+05 | 3.46e+05 | 2.76e+07 | **6.03e+05** | 1.27e+07 | 3.48e+07 | **9.82e+05** | 2.87e+07 | 2.63e+07 | 7.39e+05 | 6.20e+07 | 0 | 0 | 0 |
| F2 | 9.73e+08 | 6.94e+05 | 2.07e+08 | 2.33e+09 | **4.04e+06** | 1.17e+09 | 2.96e+09 | **6.88e+06** | 1.33e+09 | 1.73e+09 | 8.62e+06 | 1.25e+09 | 0 | 0 | 0 |
| F30 | 4.95e+07 | 7.60e+06 | 3.72e+07 | 1.67e+08 | **1.65e+07** | 1.16e+08 | 2.26e+08 | **2.03e+07** | 1.26e+08 | 1.90e+08 | 1.13e+07 | 5.72e+07 | 0 | 0 | 0 |
| F3 | 2.34e+04 | 2.35e+04 | 2.02e+04 | 3.88e+04 | 4.46e+04 | 2.67e+04 | 4.01e+04 | 4.24e+04 | 2.89e+04 | 1.08e+04 | 1.17e+04 | 7.09e+03 | 0 | 0 | 0 |
| F4 | 2.18e+02 | 1.65e+02 | 1.62e+02 | 2.84e+02 | 2.18e+02 | 2.62e+02 | 3.29e+02 | 2.20e+02 | 2.80e+02 | 1.09e+02 | 5.33e+01 | 8.50e+01 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.91e-02 | 3.45e-02 | 3.82e-02 | 0 | 0 | 0 |
| F6 | 2.32e+01 | 3.12e+01 | 2.26e+01 | 3.15e+01 | 4.03e+01 | 2.66e+01 | 3.10e+01 | 3.98e+01 | 2.63e+01 | 3.97e+00 | 4.94e+00 | 1.91e+00 | 0 | 0 | 0 |
| F7 | 1.02e+01 | 3.73e-01 | 8.32e+00 | 1.89e+01 | **1.02e+00** | 1.94e+01 | 2.17e+01 | **9.96e-01** | 2.28e+01 | 1.15e+01 | 3.01e-01 | 1.27e+01 | 0 | 0 | 0 |
| F8 | 1.74e+02 | 9.25e+01 | 1.02e+02 | 3.58e+02 | 1.52e+02 | 1.47e+02 | 3.52e+02 | 1.48e+02 | 1.64e+02 | 7.10e+01 | 2.72e+01 | 7.20e+01 | 0 | 0 | 0 |
| F9 | 2.10e+02 | 1.54e+02 | 1.30e+02 | 4.10e+02 | 2.27e+02 | 1.71e+02 | 3.80e+02 | 2.20e+02 | 1.98e+02 | 7.88e+01 | 3.63e+01 | 9.63e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.88e+04 | 1.10e+04 | 1.21e+04 | 2.95e+04 | 1.47e+04 | 1.48e+04 | 2.81e+04 | 1.67e+04 | 1.72e+04 | 3.47e+03 | 6.36e+03 | 5.87e+03 | 0 | 0 | 0 |
| F11 | 2.52e+04 | 3.05e+04 | 1.48e+04 | 3.11e+04 | 3.18e+04 | 1.92e+04 | 3.07e+04 | 3.18e+04 | 2.29e+04 | 1.87e+03 | 6.62e+02 | 7.51e+03 | 0 | 0 | 0 |
| F12 | 3.99e+00 | 4.27e+00 | 4.11e+00 | 4.62e+00 | 4.76e+00 | 4.66e+00 | 4.52e+00 | 4.74e+00 | 4.59e+00 | 3.06e-01 | 2.26e-01 | 2.62e-01 | 0 | 0 | 0 |
| F13 | 6.73e-01 | 5.57e-01 | 6.54e-01 | 9.02e-01 | **6.76e-01** | 7.78e-01 | 8.78e-01 | **6.88e-01** | 8.00e-01 | 9.30e-02 | 7.63e-02 | 9.61e-02 | 0 | 0 | 0 |
| F14 | 2.52e+01 | 2.91e-01 | 3.39e-01 | 4.19e+01 | **3.50e-01** | 2.86e+01 | 3.91e+01 | **6.55e+00** | 2.63e+01 | 1.03e+01 | 1.13e+01 | 2.55e+01 | 0 | 0 | 0 |
| F15 | 4.42e+02 | 3.21e+02 | 2.09e+02 | 1.63e+03 | 1.42e+03 | 4.22e+03 | 2.04e+03 | 2.32e+03 | 4.55e+03 | 1.31e+03 | 2.39e+03 | 4.18e+03 | 0 | 0 | 0 |
| F16 | 4.53e+01 | 4.61e+01 | 4.47e+01 | 4.63e+01 | 4.71e+01 | 4.61e+01 | 4.63e+01 | 4.70e+01 | 4.60e+01 | 4.98e-01 | 4.90e-01 | 5.09e-01 | 0 | 0 | 0 |
| F17 | 1.40e+07 | 4.12e+06 | 1.08e+07 | 2.91e+07 | **9.13e+06** | 1.98e+07 | 3.33e+07 | **9.84e+06** | 2.13e+07 | 1.50e+07 | 3.57e+06 | 9.63e+06 | 0 | 0 | 0 |
| F18 | 3.13e+07 | 1.51e+05 | 1.17e+06 | 6.51e+07 | **2.48e+05** | 2.76e+06 | 6.58e+07 | **2.45e+05** | 3.49e+06 | 3.44e+07 | 4.17e+04 | 2.65e+06 | 0 | 0 | 0 |
| F19 | 2.37e+04 | 1.17e+02 | 3.21e+02 | 1.86e+05 | **2.82e+02** | 1.42e+04 | 3.12e+05 | **5.98e+02** | 4.53e+04 | 3.65e+05 | 7.34e+02 | 1.00e+05 | 0 | 0 | 0 |
| F1 | 2.32e+08 | 8.84e+07 | 1.74e+08 | 3.73e+08 | **1.54e+08** | 2.70e+08 | 3.76e+08 | **1.54e+08** | 2.92e+08 | 8.16e+07 | 4.83e+07 | 7.85e+07 | 0 | 0 | 0 |
| F20 | 1.56e+06 | 2.17e+05 | 2.97e+05 | 5.21e+07 | **3.10e+05** | 4.42e+05 | 4.41e+08 | **3.00e+05** | 2.59e+07 | 6.57e+08 | 4.74e+04 | 7.16e+07 | 0 | 0 | 0 |
| F21 | 3.24e+07 | 5.90e+06 | 1.38e+07 | 5.38e+07 | **1.45e+07** | 4.30e+07 | 6.24e+07 | **1.34e+07** | 4.29e+07 | 2.19e+07 | 4.89e+06 | 1.53e+07 | 0 | 0 | 0 |
| F22 | 7.61e+03 | 4.06e+03 | 4.99e+03 | 3.70e+04 | **5.67e+03** | 8.91e+03 | 9.61e+04 | **6.15e+03** | 1.63e+04 | 2.24e+05 | 1.41e+03 | 3.03e+04 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.22e+02 | 2.00e+02 | **2.00e+02** | 2.30e+02 | 2.00e+02 | **2.00e+02** | 2.30e+02 | 2.00e+02 | 1.70e-02 | 5.65e+00 | 7.29e-02 | 0 | 0 | 0 |
| F24 | 2.40e+02 | 4.87e+02 | 2.44e+02 | 2.92e+02 | 5.17e+02 | 2.97e+02 | 2.98e+02 | 5.18e+02 | 2.93e+02 | 3.78e+01 | 2.21e+01 | 2.72e+01 | 0 | 0 | 0 |
| F25 | 2.82e+02 | 3.08e+02 | 2.80e+02 | 3.05e+02 | 3.29e+02 | 2.96e+02 | 3.05e+02 | 3.31e+02 | 2.97e+02 | 1.41e+01 | 1.79e+01 | 1.18e+01 | 0 | 0 | 0 |
| F26 | 2.08e+02 | 2.03e+02 | 2.03e+02 | 2.14e+02 | 2.07e+02 | 2.06e+02 | 2.14e+02 | 2.07e+02 | 2.06e+02 | 4.55e+00 | 1.80e+00 | 1.88e+00 | 0 | 0 | 0 |
| F27 | 1.97e+03 | 2.74e+03 | 1.91e+03 | 2.45e+03 | 3.16e+03 | **2.15e+03** | 2.44e+03 | 3.14e+03 | **2.14e+03** | 2.28e+02 | 1.93e+02 | 1.44e+02 | 0 | 0 | 0 |
| F28 | 4.41e+03 | 3.43e+03 | 4.22e+03 | 6.51e+03 | 5.33e+03 | 6.35e+03 | 6.59e+03 | 5.38e+03 | 6.37e+03 | 1.37e+03 | 1.28e+03 | 1.37e+03 | 0 | 0 | 0 |
| F29 | 3.19e+08 | 6.84e+07 | 3.29e+08 | 8.35e+08 | **1.46e+08** | 8.02e+08 | 7.64e+08 | **1.73e+08** | 8.47e+08 | 3.19e+08 | 9.17e+07 | 4.04e+08 | 0 | 0 | 0 |
| F2 | 1.00e+10 | 1.62e+09 | 8.05e+09 | 1.64e+10 | **5.64e+09** | 1.32e+10 | 1.69e+10 | **6.41e+09** | 1.29e+10 | 4.51e+09 | 3.40e+09 | 3.07e+09 | 0 | 0 | 0 |
| F30 | 4.22e+09 | 1.42e+08 | 1.42e+09 | 8.97e+09 | **5.10e+08** | 4.37e+09 | 8.72e+09 | **5.72e+08** | 4.62e+09 | 3.48e+09 | 2.75e+08 | 1.96e+09 | 0 | 0 | 0 |
| F3 | 1.24e+05 | 1.06e+05 | 9.23e+04 | 1.45e+05 | 1.33e+05 | 1.18e+05 | 1.48e+05 | 1.48e+05 | 1.22e+05 | 2.62e+04 | 3.51e+04 | 1.83e+04 | 0 | 0 | 0 |
| F4 | 9.51e+02 | 8.10e+02 | 6.32e+02 | 1.23e+03 | 1.13e+03 | 1.08e+03 | 1.31e+03 | 1.11e+03 | 1.21e+03 | 2.72e+02 | 1.90e+02 | 4.12e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.34e-02 | 3.97e-02 | 2.33e-02 | 0 | 0 | 0 |
| F6 | 7.67e+01 | 1.03e+02 | 6.47e+01 | 8.70e+01 | 1.12e+02 | **7.65e+01** | 8.75e+01 | 1.12e+02 | **7.53e+01** | 6.05e+00 | 5.09e+00 | 6.15e+00 | 0 | 0 | 0 |
| F7 | 9.61e+01 | 3.05e+01 | 6.12e+01 | 1.17e+02 | **4.75e+01** | 1.33e+02 | 1.38e+02 | **5.70e+01** | 1.21e+02 | 5.98e+01 | 2.32e+01 | 3.18e+01 | 0 | 0 | 0 |
| F8 | 5.64e+02 | 4.10e+02 | 3.62e+02 | 7.18e+02 | 4.93e+02 | **4.35e+02** | 7.73e+02 | 5.08e+02 | **4.42e+02** | 1.59e+02 | 6.08e+01 | 5.02e+01 | 0 | 0 | 0 |
| F9 | 6.95e+02 | 4.63e+02 | 4.55e+02 | 8.89e+02 | 6.74e+02 | 5.58e+02 | 9.11e+02 | 6.59e+02 | 6.06e+02 | 1.53e+02 | 8.77e+01 | 1.55e+02 | 0 | 0 | 0 |

**Table A15. CEC2014, profile 200 × 250.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 6.63e+01 | 3.39e+01 | 1.27e+01 | 5.20e+02 | 1.50e+02 | 1.73e+02 | 5.10e+02 | 1.93e+02 | 2.37e+02 | 2.31e+02 | 1.67e+02 | 2.42e+02 | 0 | 0 | 0 |
| F11 | 2.11e+02 | 7.97e+01 | 2.00e+01 | 1.07e+03 | 1.11e+03 | 4.03e+02 | 9.46e+02 | 8.42e+02 | 4.84e+02 | 4.09e+02 | 6.10e+02 | 3.50e+02 | 0 | 0 | 0 |
| F12 | 8.35e-01 | 7.94e-01 | 9.66e-01 | 1.22e+00 | 1.24e+00 | 1.30e+00 | 1.22e+00 | 1.26e+00 | 1.32e+00 | 1.86e-01 | 2.30e-01 | 2.21e-01 | 0 | 0 | 0 |
| F13 | 1.10e-01 | 9.50e-02 | 5.86e-02 | 2.47e-01 | 1.77e-01 | 1.58e-01 | 2.42e-01 | 2.00e-01 | 1.72e-01 | 5.11e-02 | 8.34e-02 | 6.61e-02 | 0 | 0 | 0 |
| F14 | 1.00e-01 | 1.45e-01 | 8.55e-02 | 1.97e-01 | 1.91e-01 | 2.08e-01 | 2.04e-01 | 2.07e-01 | 2.42e-01 | 6.66e-02 | 5.05e-02 | 1.49e-01 | 0 | 0 | 0 |
| F15 | 2.27e+00 | 5.02e-01 | 1.07e+00 | 2.96e+00 | **1.15e+00** | 1.91e+00 | 2.93e+00 | **1.17e+00** | 1.95e+00 | 4.11e-01 | 4.73e-01 | 4.49e-01 | 0 | 0 | 0 |
| F16 | 1.31e+00 | 1.38e+00 | 7.68e-01 | 2.12e+00 | 2.38e+00 | 1.94e+00 | 2.18e+00 | 2.31e+00 | 2.01e+00 | 4.44e-01 | 4.51e-01 | 7.07e-01 | 0 | 0 | 0 |
| F17 | 4.08e+03 | 2.64e+02 | 2.44e+03 | 1.43e+04 | **1.19e+03** | 1.41e+04 | 1.64e+04 | **1.72e+03** | 1.42e+04 | 9.58e+03 | 1.64e+03 | 7.07e+03 | 0 | 0 | 0 |
| F18 | 1.15e+04 | 1.75e+00 | 7.95e+03 | 2.24e+04 | **1.13e+02** | 2.31e+04 | 2.48e+04 | **1.51e+02** | 2.48e+04 | 8.94e+03 | 1.50e+02 | 9.08e+03 | 0 | 0 | 0 |
| F19 | 8.15e+00 | 2.29e+00 | 6.16e+00 | 1.37e+01 | 7.82e+00 | 1.09e+01 | 1.52e+01 | 8.72e+00 | 1.25e+01 | 6.08e+00 | 5.89e+00 | 5.49e+00 | 0 | 0 | 0 |
| F1 | 2.85e+05 | 1.85e+03 | 4.21e+04 | 9.44e+05 | **1.01e+04** | 3.36e+05 | 1.45e+06 | **2.88e+04** | 7.57e+05 | 1.72e+06 | 4.07e+04 | 8.28e+05 | 0 | 0 | 0 |
| F20 | 1.08e+04 | 2.67e+01 | 8.09e+03 | 3.14e+04 | **3.33e+03** | 2.00e+04 | 3.34e+04 | **6.99e+03** | 2.29e+04 | 1.91e+04 | 8.24e+03 | 1.20e+04 | 0 | 0 | 0 |
| F21 | 1.38e+03 | 1.05e+01 | 1.33e+03 | 5.84e+03 | **1.85e+02** | 4.22e+03 | 6.69e+03 | **2.35e+02** | 6.31e+03 | 4.48e+03 | 1.95e+02 | 6.46e+03 | 0 | 0 | 0 |
| F22 | 2.33e+01 | 2.10e+00 | 1.94e+01 | 2.77e+01 | 2.37e+02 | 2.39e+02 | 1.29e+02 | 1.49e+02 | 1.39e+02 | 1.14e+02 | 1.11e+02 | 1.13e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.02e+02 | 2.42e+02 | 2.11e+02 | 9.53e+00 | 0 | 1.93e+01 | 0 | 0 | 0 |
| F24 | 1.05e+02 | 1.12e+02 | 1.09e+02 | 1.31e+02 | 1.20e+02 | 1.16e+02 | 1.27e+02 | 1.20e+02 | 1.19e+02 | 1.20e+01 | 6.20e+00 | 8.84e+00 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 1.46e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 1.97e+02 | 2.01e+02 | 2.21e-01 | 1.42e+01 | 2.18e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.56e-02 | 4.35e-02 | 5.73e-02 | 0 | 0 | 0 |
| F27 | 4.85e+00 | 3.26e+00 | 3.62e+00 | 4.01e+02 | 4.00e+02 | 4.01e+02 | 3.48e+02 | 3.71e+02 | 3.48e+02 | 1.39e+02 | 1.02e+02 | 1.40e+02 | 0 | 0 | 0 |
| F28 | 3.71e+02 | 3.57e+02 | 3.69e+02 | 3.84e+02 | 3.81e+02 | 3.72e+02 | 4.12e+02 | 4.10e+02 | 4.16e+02 | 4.83e+01 | 5.48e+01 | 5.74e+01 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.05e+06 | 5.15e+06 | 5.21e+06 | 4.32e+05 | 6.39e+05 | 6.80e+05 | 0 | 0 | 0 |
| F2 | 3.56e+05 | 3.85e+00 | 2.89e+03 | 5.96e+05 | **2.28e+02** | 8.75e+03 | 6.76e+05 | **7.83e+02** | 9.59e+03 | 2.74e+05 | 1.04e+03 | 5.30e+03 | 0 | 0 | 0 |
| F30 | 5.75e+03 | 3.71e+03 | 1.22e+04 | 4.73e+04 | **5.78e+03** | 7.70e+04 | 4.70e+04 | **1.38e+04** | 2.75e+05 | 3.70e+04 | 1.42e+04 | 7.11e+05 | 0 | 0 | 0 |
| F3 | 1.64e+02 | 3.61e+00 | 6.41e+01 | 4.38e+02 | **2.03e+01** | 5.35e+02 | 4.92e+02 | **6.13e+01** | 6.16e+02 | 2.91e+02 | 9.12e+01 | 4.71e+02 | 0 | 0 | 0 |
| F4 | 7.49e-01 | 3.93e-01 | 9.67e-01 | 3.54e+01 | 3.48e+01 | 3.48e+01 | 3.13e+01 | 2.41e+01 | 2.90e+01 | 1.09e+01 | 1.56e+01 | 1.29e+01 | 0 | 0 | 0 |
| F5 | 2.03e+01 | 2.02e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 7.51e-02 | 1.00e-01 | 6.59e-02 | 0 | 0 | 0 |
| F6 | 7.29e-01 | 3.49e-01 | 4.62e-01 | 1.49e+00 | 2.56e+00 | 1.19e+00 | 1.80e+00 | 2.34e+00 | 1.30e+00 | 8.52e-01 | 1.14e+00 | 8.37e-01 | 0 | 0 | 0 |
| F7 | 7.03e-01 | 2.95e-02 | 2.15e-01 | 9.90e-01 | **7.13e-02** | 7.21e-01 | 1.00e+00 | **8.56e-02** | 6.55e-01 | 1.39e-01 | 4.14e-02 | 2.23e-01 | 0 | 0 | 0 |
| F8 | 5.79e+00 | 2.98e+00 | 1.06e+00 | 1.63e+01 | 5.97e+00 | 9.95e+00 | 1.80e+01 | 6.32e+00 | 1.07e+01 | 8.64e+00 | 3.57e+00 | 7.67e+00 | 0 | 0 | 0 |
| F9 | 8.41e+00 | 1.99e+00 | 3.00e+00 | 2.78e+01 | 8.95e+00 | 1.09e+01 | 2.82e+01 | 1.08e+01 | 1.46e+01 | 8.34e+00 | 6.19e+00 | 9.38e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 9.91e+02 | 4.00e+01 | 5.50e+02 | 2.97e+03 | 5.77e+02 | 9.97e+02 | 2.87e+03 | 1.08e+03 | 1.47e+03 | 9.27e+02 | 1.12e+03 | 1.15e+03 | 0 | 0 | 0 |
| F11 | 3.53e+02 | 4.51e+02 | 6.96e+02 | 3.68e+03 | 1.04e+03 | 1.19e+03 | 2.96e+03 | 1.83e+03 | 1.78e+03 | 1.32e+03 | 1.48e+03 | 1.18e+03 | 0 | 0 | 0 |
| F12 | 1.91e+00 | 1.76e+00 | 1.72e+00 | 2.26e+00 | 2.38e+00 | 2.15e+00 | 2.34e+00 | 2.46e+00 | 2.20e+00 | 2.60e-01 | 3.92e-01 | 2.92e-01 | 0 | 0 | 0 |
| F13 | 2.95e-01 | 1.73e-01 | 1.83e-01 | 3.53e-01 | 3.54e-01 | 2.91e-01 | 3.65e-01 | 3.42e-01 | 3.00e-01 | 5.56e-02 | 1.07e-01 | 6.39e-02 | 0 | 0 | 0 |
| F14 | 2.81e-01 | 1.85e-01 | 1.14e-01 | 7.25e-01 | 3.08e-01 | 6.19e-01 | 6.19e-01 | 3.50e-01 | 4.94e-01 | 2.24e-01 | 1.51e-01 | 2.46e-01 | 0 | 0 | 0 |
| F15 | 7.09e+00 | 2.26e+00 | 3.45e+00 | 1.08e+01 | 4.82e+00 | 7.39e+00 | 1.06e+01 | 5.30e+00 | 7.06e+00 | 1.67e+00 | 2.88e+00 | 2.43e+00 | 0 | 0 | 0 |
| F16 | 6.43e+00 | 5.26e+00 | 5.74e+00 | 6.96e+00 | 6.92e+00 | 6.63e+00 | 6.97e+00 | 6.98e+00 | 6.57e+00 | 2.61e-01 | 7.03e-01 | 4.61e-01 | 0 | 0 | 0 |
| F17 | 4.18e+04 | 1.64e+04 | 4.72e+04 | 1.13e+05 | **3.62e+04** | 1.22e+05 | 1.24e+05 | **4.77e+04** | 1.18e+05 | 6.74e+04 | 3.52e+04 | 5.48e+04 | 0 | 0 | 0 |
| F18 | 8.89e+04 | 1.58e+04 | 6.47e+04 | 1.60e+05 | **4.06e+04** | 8.39e+04 | 1.75e+05 | **4.73e+04** | 8.81e+04 | 7.19e+04 | 1.95e+04 | 1.69e+04 | 0 | 0 | 0 |
| F19 | 3.62e+01 | 7.21e+00 | 1.85e+01 | 1.69e+02 | **1.26e+01** | 2.16e+01 | 2.75e+02 | **1.37e+01** | 2.84e+01 | 4.21e+02 | 4.53e+00 | 1.35e+01 | 0 | 0 | 0 |
| F1 | 1.04e+06 | 1.22e+04 | 1.33e+06 | 4.05e+06 | **9.47e+04** | 4.62e+06 | 4.32e+06 | **1.35e+05** | 4.19e+06 | 2.65e+06 | 1.86e+05 | 1.63e+06 | 0 | 0 | 0 |
| F20 | 1.01e+05 | 2.99e+03 | 7.79e+04 | 1.65e+05 | **1.31e+04** | 1.22e+05 | 1.56e+05 | **1.47e+04** | 1.28e+05 | 3.27e+04 | 7.63e+03 | 3.02e+04 | 0 | 0 | 0 |
| F21 | 8.54e+04 | 3.20e+03 | 4.27e+04 | 6.15e+05 | **8.37e+03** | 5.75e+05 | 7.09e+05 | **1.01e+04** | 7.13e+05 | 4.11e+05 | 7.80e+03 | 6.43e+05 | 0 | 0 | 0 |
| F22 | 1.95e+02 | 2.88e+01 | 7.57e+01 | 9.01e+02 | **6.05e+01** | 3.38e+02 | 1.36e+03 | **1.65e+02** | 5.23e+02 | 1.25e+03 | 1.47e+02 | 5.56e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.94e+02 | 1.93e+02 | 1.94e+02 | 2.01e+02 | 1.99e+02 | 2.07e+02 | 1.30e+01 | 1.19e+01 | 1.47e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.14e+02 | 2.00e+02 | 2.00e+02 | 2.21e+02 | 2.00e+02 | 2.00e+02 | 2.19e+02 | 2.01e+02 | 8.93e-03 | 3.34e+00 | 3.55e+00 | 0 | 0 | 0 |
| F25 | 2.03e+02 | 2.03e+02 | 2.02e+02 | 2.03e+02 | 2.06e+02 | 2.04e+02 | 2.04e+02 | 2.05e+02 | 2.04e+02 | 6.46e-01 | 1.52e+00 | 7.96e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 9.40e-02 | 1.08e-01 | 7.37e-02 | 0 | 0 | 0 |
| F27 | 3.66e+02 | 3.21e+02 | 3.41e+02 | 4.09e+02 | 4.50e+02 | 3.86e+02 | 4.16e+02 | 4.48e+02 | 3.80e+02 | 3.72e+01 | 6.31e+01 | 2.39e+01 | 0 | 0 | 0 |
| F28 | 6.18e+02 | 6.64e+02 | 5.60e+02 | 7.78e+02 | 7.60e+02 | 7.16e+02 | 8.09e+02 | 7.70e+02 | 7.94e+02 | 1.63e+02 | 8.09e+01 | 1.74e+02 | 0 | 0 | 0 |
| F29 | 4.73e+03 | 1.04e+03 | 2.26e+03 | 2.16e+04 | **4.48e+03** | 1.61e+04 | 4.10e+04 | **5.71e+03** | 1.14e+05 | 4.28e+04 | 4.05e+03 | 2.67e+05 | 0 | 0 | 0 |
| F2 | 7.98e+06 | 0 | 1.11e+06 | 6.37e+07 | **0** | 5.23e+07 | 8.75e+07 | **0** | 7.25e+07 | 6.65e+07 | 0 | 5.14e+07 | 0 | 100 | 0 |
| F30 | 5.37e+04 | 1.02e+04 | 3.14e+04 | 2.22e+05 | **4.39e+04** | 1.52e+05 | 3.28e+05 | **4.98e+04** | 9.77e+05 | 2.59e+05 | 2.82e+04 | 2.24e+06 | 0 | 0 | 0 |
| F3 | 1.13e+03 | 5.74e+01 | 9.62e+02 | 3.76e+03 | 8.09e+02 | 3.06e+03 | 3.67e+03 | 1.33e+03 | 3.50e+03 | 1.86e+03 | 1.50e+03 | 2.04e+03 | 0 | 0 | 0 |
| F4 | 2.37e+01 | 1.30e+01 | 3.31e+01 | 4.15e+01 | **1.60e+01** | 4.43e+01 | 4.67e+01 | **1.94e+01** | 4.44e+01 | 2.09e+01 | 1.20e+01 | 6.46e+00 | 0 | 0 | 0 |
| F5 | 2.06e+01 | 2.04e+01 | 2.07e+01 | 2.07e+01 | **2.05e+01** | 2.08e+01 | 2.07e+01 | **2.05e+01** | 2.08e+01 | 7.15e-02 | 9.15e-02 | 4.24e-02 | 0 | 0 | 0 |
| F6 | 2.94e+00 | 1.94e+00 | 1.62e+00 | 5.19e+00 | 5.07e+00 | 3.81e+00 | 5.35e+00 | 5.07e+00 | 3.88e+00 | 1.74e+00 | 1.80e+00 | 1.45e+00 | 0 | 0 | 0 |
| F7 | 1.36e+00 | 9.86e-03 | 1.12e+00 | 1.92e+00 | **2.71e-02** | 1.64e+00 | 2.37e+00 | **2.75e-02** | 2.04e+00 | 1.11e+00 | 1.47e-02 | 1.08e+00 | 0 | 0 | 0 |
| F8 | 2.86e+01 | 1.19e+01 | 1.52e+01 | 6.71e+01 | 3.08e+01 | 4.12e+01 | 6.48e+01 | 3.41e+01 | 5.29e+01 | 2.50e+01 | 1.64e+01 | 3.40e+01 | 0 | 0 | 0 |
| F9 | 2.95e+01 | 2.29e+01 | 1.61e+01 | 9.28e+01 | 3.08e+01 | 3.10e+01 | 8.69e+01 | 3.56e+01 | 3.21e+01 | 2.38e+01 | 1.05e+01 | 1.57e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.53e+03 | 1.14e+03 | 9.41e+02 | 5.41e+03 | 5.07e+03 | 2.46e+03 | 4.71e+03 | 4.47e+03 | 2.75e+03 | 1.83e+03 | 2.02e+03 | 1.60e+03 | 0 | 0 | 0 |
| F11 | 3.81e+03 | 6.92e+03 | 1.98e+03 | 6.87e+03 | 7.59e+03 | 3.54e+03 | 6.53e+03 | 7.52e+03 | 4.53e+03 | 1.20e+03 | 3.29e+02 | 2.22e+03 | 0 | 0 | 0 |
| F12 | 2.20e+00 | 2.54e+00 | 2.41e+00 | 2.77e+00 | 3.04e+00 | 3.01e+00 | 2.81e+00 | 3.04e+00 | 3.02e+00 | 3.25e-01 | 3.06e-01 | 3.48e-01 | 0 | 0 | 0 |
| F13 | 3.96e-01 | 3.49e-01 | 2.83e-01 | 5.23e-01 | 4.75e-01 | 3.61e-01 | 5.31e-01 | 4.58e-01 | 3.63e-01 | 8.86e-02 | 7.08e-02 | 6.71e-02 | 0 | 0 | 0 |
| F14 | 3.78e-01 | 1.48e-01 | 1.91e-01 | 9.84e-01 | 3.02e-01 | 3.35e-01 | 9.28e-01 | 3.10e-01 | 4.81e-01 | 3.02e-01 | 1.14e-01 | 2.90e-01 | 0 | 0 | 0 |
| F15 | 1.72e+01 | 6.07e+00 | 1.39e+01 | 2.03e+01 | **9.97e+00** | 1.74e+01 | 2.02e+01 | **1.09e+01** | 1.95e+01 | 2.31e+00 | 3.36e+00 | 6.67e+00 | 0 | 0 | 0 |
| F16 | 1.17e+01 | 1.14e+01 | 1.06e+01 | 1.22e+01 | 1.20e+01 | 1.18e+01 | 1.21e+01 | 1.22e+01 | 1.17e+01 | 3.62e-01 | 5.64e-01 | 4.50e-01 | 0 | 0 | 0 |
| F17 | 9.62e+04 | 3.15e+04 | 8.13e+04 | 7.44e+05 | **8.18e+04** | 3.43e+05 | 8.40e+05 | **7.52e+04** | 3.41e+05 | 5.51e+05 | 2.79e+04 | 1.93e+05 | 0 | 0 | 0 |
| F18 | 3.09e+05 | 4.52e+04 | 5.60e+04 | 4.93e+05 | **6.76e+04** | 9.35e+04 | 5.64e+05 | **6.52e+04** | 9.50e+04 | 2.41e+05 | 1.12e+04 | 2.42e+04 | 0 | 0 | 0 |
| F19 | 1.72e+02 | 2.23e+01 | 2.82e+01 | 1.96e+03 | 6.56e+01 | 3.26e+02 | 3.43e+03 | 2.03e+02 | 1.29e+03 | 3.99e+03 | 2.91e+02 | 2.19e+03 | 0 | 0 | 0 |
| F1 | 1.38e+07 | 9.26e+05 | 1.07e+07 | 2.65e+07 | **3.04e+06** | 2.66e+07 | 3.29e+07 | **3.71e+06** | 3.06e+07 | 1.89e+07 | 2.19e+06 | 1.43e+07 | 0 | 0 | 0 |
| F20 | 8.83e+04 | 2.40e+04 | 8.20e+04 | 1.32e+05 | **5.97e+04** | 1.27e+05 | 1.42e+05 | **5.65e+04** | 1.36e+05 | 3.57e+04 | 2.01e+04 | 3.88e+04 | 0 | 0 | 0 |
| F21 | 1.66e+05 | 1.00e+04 | 5.05e+04 | 5.19e+05 | **2.99e+04** | 3.50e+05 | 6.96e+05 | **3.18e+04** | 4.36e+05 | 4.82e+05 | 1.54e+04 | 3.21e+05 | 0 | 0 | 0 |
| F22 | 2.03e+03 | 1.84e+02 | 2.38e+03 | 4.63e+03 | **8.40e+02** | 3.19e+03 | 4.98e+03 | **8.52e+02** | 3.34e+03 | 1.85e+03 | 3.19e+02 | 8.02e+02 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.24e+02 | **2.23e+02** | 2.24e+02 | 2.24e+02 | **2.23e+02** | 2.25e+02 | 1.18e+00 | 3.05e-05 | 2.65e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.26e+02 | 2.00e+02 | 2.00e+02 | 2.43e+02 | 2.00e+02 | 2.00e+02 | 2.41e+02 | 2.00e+02 | 3.32e-02 | 7.64e+00 | 3.11e-02 | 0 | 0 | 0 |
| F25 | 2.09e+02 | 2.12e+02 | 2.10e+02 | 2.12e+02 | 2.21e+02 | 2.13e+02 | 2.12e+02 | 2.23e+02 | 2.13e+02 | 3.18e+00 | 8.77e+00 | 2.54e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.00e+02 | 1.21e+02 | 1.07e+02 | 1.07e+02 | 4.15e+01 | 2.58e+01 | 2.57e+01 | 0 | 0 | 0 |
| F27 | 5.49e+02 | 6.43e+02 | 4.89e+02 | 6.33e+02 | 8.14e+02 | 5.66e+02 | 6.43e+02 | 7.99e+02 | 5.79e+02 | 6.79e+01 | 9.89e+01 | 6.67e+01 | 0 | 0 | 0 |
| F28 | 9.45e+02 | 8.32e+02 | 8.57e+02 | 1.06e+03 | 9.60e+02 | 9.24e+02 | 1.06e+03 | 9.72e+02 | 9.49e+02 | 7.87e+01 | 1.02e+02 | 8.82e+01 | 0 | 0 | 0 |
| F29 | 9.74e+04 | 7.03e+03 | 3.37e+04 | 1.75e+06 | **1.51e+04** | 1.42e+06 | 2.78e+06 | **4.61e+04** | 4.40e+06 | 3.74e+06 | 1.13e+05 | 7.94e+06 | 0 | 0 | 0 |
| F2 | 1.42e+08 | 3.12e+00 | 1.02e+08 | 2.41e+08 | **1.66e+02** | 2.95e+08 | 3.26e+08 | **2.79e+02** | 2.96e+08 | 1.66e+08 | 3.09e+02 | 1.31e+08 | 0 | 0 | 0 |
| F30 | 1.76e+06 | 4.22e+04 | 1.01e+06 | 1.89e+07 | **3.31e+05** | 2.05e+07 | 2.63e+07 | **6.65e+05** | 1.95e+07 | 2.03e+07 | 7.78e+05 | 1.32e+07 | 0 | 0 | 0 |
| F3 | 5.17e+03 | 1.41e+01 | 2.35e+03 | 9.72e+03 | **7.53e+02** | 4.78e+03 | 1.12e+04 | **2.46e+03** | 7.23e+03 | 4.75e+03 | 3.67e+03 | 5.25e+03 | 0 | 0 | 0 |
| F4 | 1.46e+02 | 7.39e+01 | 1.22e+02 | 1.63e+02 | **1.05e+02** | 1.65e+02 | 1.73e+02 | **1.08e+02** | 1.66e+02 | 2.31e+01 | 2.65e+01 | 3.42e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 6.60e-02 | 6.25e-02 | 3.70e-02 | 0 | 0 | 0 |
| F6 | 6.75e+00 | 1.51e+01 | 4.49e+00 | 1.42e+01 | 1.98e+01 | 1.13e+01 | 1.33e+01 | 1.97e+01 | 1.03e+01 | 2.91e+00 | 2.71e+00 | 2.75e+00 | 0 | 0 | 0 |
| F7 | 2.87e+00 | 1.82e-07 | 1.57e+00 | 6.08e+00 | **1.23e-02** | 3.57e+00 | 6.06e+00 | **2.54e-02** | 4.03e+00 | 1.73e+00 | 4.90e-02 | 2.36e+00 | 0 | 0 | 0 |
| F8 | 4.76e+01 | 3.18e+01 | 3.84e+01 | 1.12e+02 | 7.36e+01 | 4.67e+01 | 1.22e+02 | 7.03e+01 | 6.42e+01 | 5.54e+01 | 2.54e+01 | 4.57e+01 | 0 | 0 | 0 |
| F9 | 8.17e+01 | 4.88e+01 | 4.58e+01 | 1.98e+02 | 9.35e+01 | 7.05e+01 | 1.76e+02 | 9.22e+01 | 9.39e+01 | 5.02e+01 | 2.18e+01 | 5.64e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 5.98e+03 | 2.63e+03 | 3.47e+03 | 1.19e+04 | 1.23e+04 | 5.28e+03 | 1.06e+04 | 9.13e+03 | 5.98e+03 | 2.42e+03 | 4.58e+03 | 2.66e+03 | 0 | 0 | 0 |
| F11 | 1.28e+04 | 1.17e+04 | 4.74e+03 | 1.38e+04 | 1.42e+04 | 8.48e+03 | 1.38e+04 | 1.39e+04 | 9.82e+03 | 5.29e+02 | 6.95e+02 | 3.84e+03 | 0 | 0 | 0 |
| F12 | 3.46e+00 | 3.57e+00 | 3.45e+00 | 4.03e+00 | 4.00e+00 | 4.06e+00 | 3.97e+00 | 3.97e+00 | 4.03e+00 | 2.94e-01 | 2.79e-01 | 2.86e-01 | 0 | 0 | 0 |
| F13 | 5.73e-01 | 5.08e-01 | 4.58e-01 | 8.43e-01 | 6.31e-01 | 6.78e-01 | 8.19e-01 | 6.37e-01 | 6.65e-01 | 1.08e-01 | 9.32e-02 | 1.13e-01 | 0 | 0 | 0 |
| F14 | 3.87e-01 | 2.37e-01 | 3.51e-01 | 1.10e+00 | 3.64e-01 | 9.93e-01 | 9.70e-01 | 3.57e-01 | 2.21e+00 | 3.75e-01 | 4.18e-02 | 5.80e+00 | 0 | 0 | 0 |
| F15 | 4.47e+01 | 2.24e+01 | 3.89e+01 | 5.98e+01 | 4.45e+01 | 6.87e+01 | 8.09e+01 | 5.04e+01 | 8.99e+01 | 6.27e+01 | 1.74e+01 | 6.15e+01 | 0 | 0 | 0 |
| F16 | 2.09e+01 | 2.11e+01 | 1.95e+01 | 2.20e+01 | 2.20e+01 | 2.15e+01 | 2.19e+01 | 2.20e+01 | 2.15e+01 | 3.44e-01 | 5.39e-01 | 9.01e-01 | 0 | 0 | 0 |
| F17 | 8.07e+05 | 1.97e+05 | 1.10e+06 | 3.53e+06 | **5.53e+05** | 2.92e+06 | 3.70e+06 | **5.04e+05** | 3.38e+06 | 1.81e+06 | 1.92e+05 | 1.61e+06 | 0 | 0 | 0 |
| F18 | 1.79e+06 | 1.13e+05 | 1.85e+05 | 5.12e+06 | **1.41e+05** | 2.39e+05 | 5.64e+06 | **1.36e+05** | 2.47e+05 | 4.46e+06 | 1.81e+04 | 4.32e+04 | 0 | 0 | 0 |
| F19 | 6.54e+02 | 4.90e+01 | 8.11e+01 | 6.80e+03 | 6.23e+01 | 8.25e+02 | 4.87e+04 | 5.93e+02 | 9.39e+03 | 9.06e+04 | 1.76e+03 | 1.73e+04 | 0 | 0 | 0 |
| F1 | 3.31e+07 | 2.49e+06 | 1.89e+07 | 6.42e+07 | **8.70e+06** | 5.15e+07 | 6.83e+07 | **9.27e+06** | 5.35e+07 | 2.54e+07 | 4.93e+06 | 2.47e+07 | 0 | 0 | 0 |
| F20 | 1.73e+05 | 7.30e+04 | 1.63e+05 | 3.30e+05 | **1.47e+05** | 2.36e+05 | 2.11e+07 | **1.46e+05** | 2.50e+05 | 7.81e+07 | 3.72e+04 | 7.20e+04 | 0 | 0 | 0 |
| F21 | 1.28e+06 | 9.43e+04 | 1.41e+06 | 4.75e+06 | **2.92e+05** | 4.23e+06 | 4.95e+06 | **3.97e+05** | 4.89e+06 | 2.46e+06 | 2.44e+05 | 3.27e+06 | 0 | 0 | 0 |
| F22 | 2.94e+03 | 1.72e+03 | 2.71e+03 | 4.63e+03 | **2.35e+03** | 4.59e+03 | 5.17e+03 | **2.43e+03** | 4.65e+03 | 1.22e+03 | 6.73e+02 | 1.08e+03 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 2.36e+02 | 1.76e-01 | 4.16e-01 | 1.74e-01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.94e+02 | 2.00e+02 | **2.00e+02** | 3.08e+02 | 2.01e+02 | **2.00e+02** | 3.08e+02 | 2.01e+02 | 8.35e-02 | 7.73e+00 | 1.62e-01 | 0 | 0 | 0 |
| F25 | 2.23e+02 | 2.37e+02 | 2.19e+02 | 2.29e+02 | 2.49e+02 | 2.28e+02 | 2.30e+02 | 2.54e+02 | 2.28e+02 | 4.00e+00 | 1.18e+01 | 4.41e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 2.01e+02 | 2.01e+02 | 2.00e+02 | 1.68e+02 | 1.74e+02 | 1.54e+02 | 4.94e+01 | 4.60e+01 | 5.17e+01 | 0 | 0 | 0 |
| F27 | 9.28e+02 | 1.17e+03 | 7.74e+02 | 1.05e+03 | 1.37e+03 | **9.51e+02** | 1.06e+03 | 1.37e+03 | **9.25e+02** | 9.78e+01 | 1.06e+02 | 9.50e+01 | 0 | 0 | 0 |
| F28 | 1.56e+03 | 1.37e+03 | 1.42e+03 | 1.89e+03 | 1.51e+03 | 1.58e+03 | 2.21e+03 | 1.66e+03 | 1.73e+03 | 6.44e+02 | 3.96e+02 | 3.47e+02 | 0 | 0 | 0 |
| F29 | 1.93e+06 | 4.91e+04 | 3.72e+05 | 2.21e+07 | **1.87e+05** | 6.74e+06 | 5.13e+07 | **2.38e+05** | 2.11e+07 | 6.73e+07 | 2.16e+05 | 2.53e+07 | 0 | 0 | 0 |
| F2 | 1.01e+09 | 5.20e+03 | 6.51e+08 | 3.07e+09 | **3.59e+04** | 2.35e+09 | 3.15e+09 | **6.03e+04** | 2.58e+09 | 1.24e+09 | 1.11e+05 | 1.69e+09 | 0 | 0 | 0 |
| F30 | 1.55e+07 | 1.43e+06 | 3.43e+07 | 2.20e+08 | **3.39e+06** | 8.09e+07 | 2.20e+08 | **3.96e+06** | 1.02e+08 | 1.30e+08 | 2.43e+06 | 7.21e+07 | 0 | 0 | 0 |
| F3 | 2.74e+04 | 8.27e+03 | 1.56e+04 | 3.46e+04 | 2.46e+04 | 3.08e+04 | 3.97e+04 | 2.50e+04 | 3.00e+04 | 1.01e+04 | 1.27e+04 | 8.37e+03 | 0 | 0 | 0 |
| F4 | 2.18e+02 | 6.92e+01 | 1.87e+02 | 3.45e+02 | **1.93e+02** | 3.34e+02 | 3.58e+02 | **1.83e+02** | 3.47e+02 | 9.07e+01 | 4.44e+01 | 9.96e+01 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.15e-02 | 4.13e-02 | 4.57e-02 | 0 | 0 | 0 |
| F6 | 2.36e+01 | 3.26e+01 | 2.13e+01 | 3.14e+01 | 4.27e+01 | 2.81e+01 | 3.02e+01 | 4.26e+01 | 2.83e+01 | 3.24e+00 | 4.11e+00 | 3.69e+00 | 0 | 0 | 0 |
| F7 | 6.13e+00 | 6.95e-02 | 6.00e+00 | 1.77e+01 | **4.09e-01** | 1.55e+01 | 1.83e+01 | **4.45e-01** | 1.66e+01 | 6.99e+00 | 2.89e-01 | 6.64e+00 | 0 | 0 | 0 |
| F8 | 1.76e+02 | 1.46e+02 | 8.76e+01 | 2.98e+02 | 1.80e+02 | 1.42e+02 | 2.96e+02 | 1.82e+02 | 1.75e+02 | 8.60e+01 | 2.10e+01 | 9.28e+01 | 0 | 0 | 0 |
| F9 | 2.68e+02 | 1.51e+02 | 1.26e+02 | 3.27e+02 | 2.32e+02 | 1.65e+02 | 3.51e+02 | 2.28e+02 | 2.06e+02 | 6.49e+01 | 4.08e+01 | 8.89e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.84e+04 | 9.01e+03 | 1.35e+04 | 2.98e+04 | 1.27e+04 | 1.57e+04 | 2.85e+04 | 1.51e+04 | 1.90e+04 | 3.49e+03 | 6.59e+03 | 6.80e+03 | 0 | 0 | 0 |
| F11 | 3.03e+04 | 2.56e+04 | 1.33e+04 | 3.10e+04 | 3.20e+04 | 2.89e+04 | 3.11e+04 | 3.13e+04 | 2.42e+04 | 6.03e+02 | 1.74e+03 | 7.74e+03 | 0 | 0 | 0 |
| F12 | 4.26e+00 | 4.20e+00 | 4.24e+00 | 4.56e+00 | 4.65e+00 | 4.61e+00 | 4.60e+00 | 4.64e+00 | 4.56e+00 | 2.09e-01 | 2.08e-01 | 2.50e-01 | 0 | 0 | 0 |
| F13 | 7.59e-01 | 4.76e-01 | 6.83e-01 | 9.02e-01 | **6.22e-01** | 8.43e-01 | 9.24e-01 | **6.29e-01** | 8.56e-01 | 8.04e-02 | 8.15e-02 | 1.06e-01 | 0 | 0 | 0 |
| F14 | 5.77e-01 | 2.98e-01 | 3.77e-01 | 4.66e+01 | **3.61e-01** | 3.18e+01 | 4.45e+01 | **1.29e+00** | 2.90e+01 | 1.94e+01 | 3.59e+00 | 1.46e+01 | 0 | 0 | 0 |
| F15 | 4.77e+02 | 2.50e+02 | 5.83e+02 | 2.09e+03 | **6.50e+02** | 2.23e+03 | 4.60e+03 | **7.30e+02** | 2.60e+03 | 5.90e+03 | 2.71e+02 | 1.75e+03 | 0 | 0 | 0 |
| F16 | 4.56e+01 | 4.54e+01 | 4.54e+01 | 4.66e+01 | 4.71e+01 | 4.65e+01 | 4.66e+01 | 4.69e+01 | 4.65e+01 | 4.44e-01 | 6.77e-01 | 4.43e-01 | 0 | 0 | 0 |
| F17 | 1.19e+07 | 2.86e+06 | 8.73e+06 | 2.95e+07 | **4.95e+06** | 1.57e+07 | 3.11e+07 | **5.55e+06** | 1.58e+07 | 1.31e+07 | 2.27e+06 | 4.92e+06 | 0 | 0 | 0 |
| F18 | 2.76e+07 | 2.14e+05 | 6.92e+05 | 5.15e+07 | **2.70e+05** | 2.52e+06 | 6.84e+07 | **2.68e+05** | 4.16e+06 | 5.01e+07 | 3.53e+04 | 4.06e+06 | 0 | 0 | 0 |
| F19 | 1.56e+04 | 1.39e+02 | 9.70e+02 | 1.00e+05 | **1.87e+02** | 4.32e+04 | 6.15e+05 | **1.62e+03** | 3.55e+05 | 7.68e+05 | 2.78e+03 | 6.49e+05 | 0 | 0 | 0 |
| F1 | 2.44e+08 | 7.89e+07 | 1.88e+08 | 3.64e+08 | **1.13e+08** | 2.89e+08 | 3.93e+08 | **1.20e+08** | 3.08e+08 | 1.10e+08 | 2.57e+07 | 8.72e+07 | 0 | 0 | 0 |
| F20 | 8.00e+05 | 2.59e+05 | 2.37e+05 | 6.28e+08 | 3.08e+05 | 3.36e+05 | 1.34e+09 | 3.21e+05 | 1.98e+06 | 1.72e+09 | 4.89e+04 | 6.20e+06 | 0 | 0 | 0 |
| F21 | 2.38e+07 | 6.28e+06 | 1.85e+07 | 5.19e+07 | **9.84e+06** | 2.71e+07 | 6.34e+07 | **1.15e+07** | 3.50e+07 | 2.77e+07 | 5.40e+06 | 1.82e+07 | 0 | 0 | 0 |
| F22 | 7.83e+03 | 4.71e+03 | 6.42e+03 | 1.20e+04 | **6.28e+03** | 8.47e+03 | 1.04e+05 | **6.13e+03** | 1.12e+04 | 3.49e+05 | 7.86e+02 | 1.17e+04 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.15e+02 | 2.00e+02 | **2.00e+02** | 2.24e+02 | 2.00e+02 | **2.00e+02** | 2.23e+02 | 2.00e+02 | 4.06e-05 | 4.69e+00 | 3.62e-04 | 0 | 0 | 0 |
| F24 | 2.02e+02 | 4.77e+02 | 2.03e+02 | 2.06e+02 | 4.98e+02 | 2.06e+02 | 2.09e+02 | 5.00e+02 | 2.06e+02 | 7.46e+00 | 1.77e+01 | 2.45e+00 | 0 | 0 | 0 |
| F25 | 2.91e+02 | 3.07e+02 | 2.04e+02 | 3.06e+02 | 3.23e+02 | **2.91e+02** | 3.09e+02 | 3.27e+02 | **2.84e+02** | 1.42e+01 | 1.53e+01 | 2.43e+01 | 0 | 0 | 0 |
| F26 | 2.05e+02 | 2.02e+02 | 2.01e+02 | 2.11e+02 | 2.05e+02 | 2.03e+02 | 2.13e+02 | 2.05e+02 | 2.04e+02 | 5.35e+00 | 2.46e+00 | 1.44e+00 | 0 | 0 | 0 |
| F27 | 2.01e+03 | 2.79e+03 | 1.91e+03 | 2.39e+03 | 3.21e+03 | **2.10e+03** | 2.39e+03 | 3.19e+03 | **2.13e+03** | 1.74e+02 | 1.86e+02 | 1.49e+02 | 0 | 0 | 0 |
| F28 | 4.85e+03 | 3.43e+03 | 4.99e+03 | 7.71e+03 | **4.62e+03** | 5.96e+03 | 7.56e+03 | **4.80e+03** | 6.07e+03 | 1.51e+03 | 9.21e+02 | 6.61e+02 | 0 | 0 | 0 |
| F29 | 3.57e+08 | 1.15e+07 | 2.02e+08 | 7.09e+08 | **6.70e+07** | 7.17e+08 | 7.50e+08 | **8.50e+07** | 7.05e+08 | 3.45e+08 | 6.19e+07 | 3.05e+08 | 0 | 0 | 0 |
| F2 | 7.53e+09 | 4.72e+08 | 1.20e+10 | 1.55e+10 | **4.57e+09** | 1.52e+10 | 1.62e+10 | **4.72e+09** | 1.79e+10 | 4.28e+09 | 2.22e+09 | 6.93e+09 | 0 | 0 | 0 |
| F30 | 3.51e+09 | 8.03e+07 | 6.88e+08 | 6.32e+09 | **1.39e+08** | 2.57e+09 | 6.54e+09 | **1.74e+08** | 2.92e+09 | 2.42e+09 | 9.55e+07 | 1.12e+09 | 0 | 0 | 0 |
| F3 | 1.21e+05 | 4.94e+04 | 9.71e+04 | 1.73e+05 | **7.09e+04** | 1.20e+05 | 1.73e+05 | **7.19e+04** | 1.18e+05 | 2.66e+04 | 1.50e+04 | 1.31e+04 | 0 | 0 | 0 |
| F4 | 9.31e+02 | 5.65e+02 | 7.46e+02 | 1.31e+03 | **7.53e+02** | 1.05e+03 | 1.39e+03 | **7.95e+02** | 1.18e+03 | 4.25e+02 | 1.85e+02 | 3.42e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.37e-02 | 3.07e-02 | 2.18e-02 | 0 | 0 | 0 |
| F6 | 7.82e+01 | 1.00e+02 | 6.96e+01 | 8.85e+01 | 1.15e+02 | **7.87e+01** | 8.80e+01 | 1.15e+02 | **7.83e+01** | 6.70e+00 | 7.62e+00 | 6.39e+00 | 0 | 0 | 0 |
| F7 | 1.06e+02 | 9.20e+00 | 5.26e+01 | 1.50e+02 | **3.14e+01** | 1.20e+02 | 1.54e+02 | **3.21e+01** | 1.32e+02 | 4.21e+01 | 1.62e+01 | 5.11e+01 | 0 | 0 | 0 |
| F8 | 5.48e+02 | 4.23e+02 | 3.58e+02 | 6.25e+02 | 4.99e+02 | **4.43e+02** | 6.55e+02 | 5.04e+02 | **4.47e+02** | 1.17e+02 | 4.40e+01 | 5.24e+01 | 0 | 0 | 0 |
| F9 | 6.55e+02 | 5.06e+02 | 3.76e+02 | 8.42e+02 | 6.78e+02 | 4.93e+02 | 8.68e+02 | 6.52e+02 | 5.37e+02 | 1.49e+02 | 9.55e+01 | 1.60e+02 | 0 | 0 | 0 |

**Table A16. CEC2014, profile 250 × 200.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 4.13e+01 | 3.05e+01 | 1.91e+01 | 5.61e+02 | 2.59e+02 | 3.07e+02 | 5.19e+02 | 2.76e+02 | 3.93e+02 | 2.65e+02 | 1.95e+02 | 3.28e+02 | 0 | 0 | 0 |
| F11 | 5.16e+01 | 2.69e+01 | 1.23e+01 | 1.13e+03 | 4.48e+02 | 2.95e+02 | 8.77e+02 | 7.56e+02 | 3.95e+02 | 4.98e+02 | 6.27e+02 | 3.39e+02 | 0 | 0 | 0 |
| F12 | 1.05e+00 | 3.16e-01 | 2.46e-01 | 1.36e+00 | 1.11e+00 | 1.32e+00 | 1.38e+00 | 1.09e+00 | 1.29e+00 | 2.00e-01 | 3.44e-01 | 3.22e-01 | 0 | 0 | 0 |
| F13 | 1.60e-01 | 9.36e-02 | 1.02e-01 | 2.59e-01 | 1.57e-01 | 2.01e-01 | 2.49e-01 | 1.73e-01 | 1.85e-01 | 4.98e-02 | 5.53e-02 | 5.24e-02 | 0 | 0 | 0 |
| F14 | 9.37e-02 | 1.34e-01 | 8.88e-02 | 2.14e-01 | 2.49e-01 | 1.89e-01 | 2.07e-01 | 2.63e-01 | 2.00e-01 | 6.72e-02 | 6.41e-02 | 8.58e-02 | 0 | 0 | 0 |
| F15 | 1.92e+00 | 3.18e-01 | 8.90e-01 | 2.85e+00 | 9.76e-01 | 2.12e+00 | 2.76e+00 | 1.19e+00 | 2.03e+00 | 4.29e-01 | 7.68e-01 | 6.83e-01 | 0 | 0 | 0 |
| F16 | 1.10e+00 | 1.33e+00 | 1.60e+00 | 2.30e+00 | 2.21e+00 | 2.14e+00 | 2.25e+00 | 2.11e+00 | 2.23e+00 | 4.62e-01 | 5.23e-01 | 3.77e-01 | 0 | 0 | 0 |
| F17 | 6.09e+03 | 1.52e+02 | 5.66e+03 | 1.55e+04 | **1.00e+03** | 1.81e+04 | 1.59e+04 | **1.41e+03** | 1.54e+04 | 7.24e+03 | 1.33e+03 | 7.44e+03 | 0 | 0 | 0 |
| F18 | 7.45e+03 | 3.73e+00 | 1.05e+04 | 2.18e+04 | **7.14e+01** | 2.54e+04 | 2.02e+04 | **2.20e+02** | 2.42e+04 | 8.23e+03 | 3.14e+02 | 8.65e+03 | 0 | 0 | 0 |
| F19 | 1.04e+01 | 1.94e+00 | 6.40e+00 | 1.49e+01 | 5.39e+00 | 1.13e+01 | 1.85e+01 | 1.09e+01 | 1.35e+01 | 8.65e+00 | 1.58e+01 | 5.74e+00 | 0 | 0 | 0 |
| F1 | 2.67e+05 | 1.55e+03 | 1.77e+05 | 8.22e+05 | **5.71e+03** | 5.17e+05 | 1.12e+06 | **1.28e+04** | 1.09e+06 | 9.33e+05 | 1.36e+04 | 1.32e+06 | 0 | 0 | 0 |
| F20 | 5.63e+03 | 2.05e+01 | 8.21e+03 | 3.35e+04 | **3.64e+03** | 1.81e+04 | 3.34e+04 | **5.76e+03** | 2.24e+04 | 1.99e+04 | 6.98e+03 | 1.19e+04 | 0 | 0 | 0 |
| F21 | 1.80e+03 | 1.16e+01 | 7.28e+02 | 6.23e+03 | **2.19e+02** | 1.01e+04 | 6.98e+03 | **2.44e+02** | 9.05e+03 | 4.32e+03 | 1.73e+02 | 5.64e+03 | 0 | 0 | 0 |
| F22 | 2.42e+01 | 3.54e+00 | 2.28e+01 | 2.40e+02 | 2.38e+02 | 2.39e+02 | 1.42e+02 | 1.93e+02 | 1.68e+02 | 1.12e+02 | 9.26e+01 | 1.05e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.37e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.05e+02 | 2.42e+02 | 2.08e+02 | 1.30e+01 | 1.39e+00 | 1.68e+01 | 0 | 0 | 0 |
| F24 | 1.07e+02 | 1.10e+02 | 1.10e+02 | 1.34e+02 | 1.17e+02 | 1.15e+02 | 1.27e+02 | 1.19e+02 | 1.19e+02 | 1.22e+01 | 6.37e+00 | 8.47e+00 | 0 | 0 | 0 |
| F25 | 1.50e+02 | 1.62e+02 | 1.39e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 1.95e+02 | 1.98e+02 | 1.96e+02 | 1.58e+01 | 1.01e+01 | 1.59e+01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 5.45e-02 | 6.14e-02 | 4.43e-02 | 0 | 0 | 0 |
| F27 | 5.86e+00 | 3.50e+00 | 4.03e+00 | 4.01e+02 | **4.00e+02** | 4.01e+02 | 3.70e+02 | **3.68e+02** | 3.75e+02 | 1.02e+02 | 1.03e+02 | 1.03e+02 | 0 | 0 | 0 |
| F28 | 3.68e+02 | 3.69e+02 | 3.69e+02 | 4.02e+02 | 3.81e+02 | 3.70e+02 | 4.32e+02 | 4.16e+02 | 4.16e+02 | 5.34e+01 | 5.06e+01 | 5.76e+01 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.24e+06 | 5.04e+06 | 5.32e+06 | 6.32e+05 | 4.35e+05 | 7.76e+05 | 0 | 0 | 0 |
| F2 | 4.06e+05 | 2.87e+00 | 3.35e+03 | 5.52e+05 | **2.83e+02** | 1.01e+04 | 7.31e+05 | **9.87e+02** | 9.88e+03 | 3.16e+05 | 1.46e+03 | 4.72e+03 | 0 | 0 | 0 |
| F30 | 5.75e+03 | 3.40e+03 | 6.31e+03 | 4.34e+04 | 5.60e+03 | 6.89e+04 | 5.12e+04 | 2.06e+04 | 7.77e+05 | 3.95e+04 | 3.08e+04 | 2.59e+06 | 0 | 0 | 0 |
| F3 | 1.77e+02 | 2.59e-01 | 1.08e+02 | 7.30e+02 | **2.73e+01** | 4.64e+02 | 8.52e+02 | **6.92e+01** | 5.60e+02 | 6.51e+02 | 1.03e+02 | 3.27e+02 | 0 | 0 | 0 |
| F4 | 5.19e+00 | 1.68e-01 | 4.57e+00 | 3.51e+01 | 3.48e+01 | 3.53e+01 | 3.18e+01 | 1.98e+01 | 3.33e+01 | 9.22e+00 | 1.67e+01 | 7.94e+00 | 0 | 0 | 0 |
| F5 | 2.02e+01 | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 6.57e-02 | 1.05e-01 | 9.92e-02 | 0 | 0 | 0 |
| F6 | 8.74e-01 | 5.64e-01 | 2.57e-01 | 1.38e+00 | 2.37e+00 | **8.11e-01** | 1.81e+00 | 2.45e+00 | **1.10e+00** | 1.03e+00 | 1.37e+00 | 8.30e-01 | 0 | 0 | 0 |
| F7 | 8.62e-01 | 2.95e-02 | 1.77e-01 | 9.72e-01 | **1.28e-01** | 7.88e-01 | 1.09e+00 | **1.41e-01** | 7.72e-01 | 4.37e-01 | 1.05e-01 | 3.22e-01 | 0 | 0 | 0 |
| F8 | 8.84e+00 | 2.98e+00 | 3.99e+00 | 1.82e+01 | 7.96e+00 | 1.20e+01 | 1.95e+01 | 8.51e+00 | 1.38e+01 | 8.08e+00 | 3.24e+00 | 8.64e+00 | 0 | 0 | 0 |
| F9 | 6.58e+00 | 3.98e+00 | 6.00e+00 | 3.10e+01 | 7.96e+00 | 1.15e+01 | 2.49e+01 | 7.85e+00 | 1.68e+01 | 1.19e+01 | 2.99e+00 | 9.91e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 5.06e+02 | 2.71e+02 | 5.39e+02 | 2.92e+03 | 7.56e+02 | 9.74e+02 | 2.52e+03 | 7.75e+02 | 1.41e+03 | 1.14e+03 | 3.59e+02 | 1.08e+03 | 0 | 0 | 0 |
| F11 | 9.67e+02 | 2.04e+02 | 6.12e+02 | 3.64e+03 | 1.21e+03 | 1.02e+03 | 3.15e+03 | 1.98e+03 | 1.44e+03 | 9.32e+02 | 1.56e+03 | 9.74e+02 | 0 | 0 | 0 |
| F12 | 1.74e+00 | 1.82e+00 | 2.13e-01 | 2.27e+00 | 2.53e+00 | 2.36e+00 | 2.23e+00 | 2.46e+00 | 2.20e+00 | 3.02e-01 | 3.28e-01 | 6.25e-01 | 0 | 0 | 0 |
| F13 | 2.09e-01 | 1.82e-01 | 1.78e-01 | 3.30e-01 | 3.59e-01 | 2.77e-01 | 3.77e-01 | 3.66e-01 | 2.77e-01 | 1.25e-01 | 8.79e-02 | 5.17e-02 | 0 | 0 | 0 |
| F14 | 2.22e-01 | 1.98e-01 | 1.81e-01 | 6.44e-01 | 2.98e-01 | 2.92e-01 | 6.03e-01 | 3.35e-01 | 4.06e-01 | 2.66e-01 | 1.25e-01 | 1.98e-01 | 0 | 0 | 0 |
| F15 | 6.10e+00 | 1.96e+00 | 2.35e+00 | 1.04e+01 | 3.72e+00 | 8.40e+00 | 1.03e+01 | 4.90e+00 | 7.80e+00 | 1.69e+00 | 2.61e+00 | 2.68e+00 | 0 | 0 | 0 |
| F16 | 6.15e+00 | 5.77e+00 | 5.94e+00 | 6.76e+00 | 6.73e+00 | 6.98e+00 | 6.74e+00 | 6.68e+00 | 6.88e+00 | 2.89e-01 | 4.29e-01 | 5.24e-01 | 0 | 0 | 0 |
| F17 | 3.70e+04 | 9.07e+03 | 3.22e+04 | 1.01e+05 | **4.32e+04** | 7.96e+04 | 1.39e+05 | **4.64e+04** | 9.79e+04 | 1.03e+05 | 2.29e+04 | 6.76e+04 | 0 | 0 | 0 |
| F18 | 7.59e+04 | 2.13e+04 | 3.59e+04 | 1.88e+05 | **3.66e+04** | 7.77e+04 | 1.69e+05 | **4.35e+04** | 7.91e+04 | 6.09e+04 | 1.90e+04 | 2.97e+04 | 0 | 0 | 0 |
| F19 | 3.02e+01 | 7.18e+00 | 1.53e+01 | 1.09e+02 | **1.33e+01** | 2.33e+01 | 1.55e+02 | **1.34e+01** | 3.68e+01 | 1.38e+02 | 4.27e+00 | 3.45e+01 | 0 | 0 | 0 |
| F1 | 2.14e+06 | 1.39e+04 | 7.62e+05 | 3.94e+06 | **8.61e+04** | 4.49e+06 | 4.26e+06 | **1.08e+05** | 6.03e+06 | 1.78e+06 | 8.64e+04 | 6.61e+06 | 0 | 0 | 0 |
| F20 | 4.05e+04 | 1.92e+03 | 4.09e+04 | 1.19e+05 | **9.26e+03** | 1.20e+05 | 1.14e+05 | **1.27e+04** | 1.09e+05 | 4.47e+04 | 9.33e+03 | 3.15e+04 | 0 | 0 | 0 |
| F21 | 1.54e+05 | 1.84e+03 | 7.37e+04 | 8.62e+05 | **8.61e+03** | 6.55e+05 | 1.02e+06 | **8.99e+03** | 8.70e+05 | 9.21e+05 | 4.15e+03 | 1.17e+06 | 0 | 0 | 0 |
| F22 | 2.99e+02 | 2.60e+01 | 8.38e+01 | 9.96e+02 | **1.12e+02** | 5.67e+02 | 1.49e+03 | **1.56e+02** | 6.62e+02 | 1.35e+03 | 1.35e+02 | 4.25e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 1.96e+02 | 1.93e+02 | 1.97e+02 | 2.07e+02 | 2.03e+02 | 2.07e+02 | 1.46e+01 | 1.41e+01 | 1.45e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.10e+02 | 2.00e+02 | 2.00e+02 | 2.19e+02 | 2.00e+02 | 2.00e+02 | 2.18e+02 | 2.00e+02 | 1.07e-02 | 4.99e+00 | 1.50e-02 | 0 | 0 | 0 |
| F25 | 2.02e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.06e+02 | 2.03e+02 | 2.03e+02 | 2.06e+02 | 2.03e+02 | 6.16e-01 | 2.11e+00 | 4.16e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.92e-02 | 1.24e-01 | 9.35e-02 | 0 | 0 | 0 |
| F27 | 3.72e+02 | 3.98e+02 | 3.29e+02 | 4.06e+02 | 4.82e+02 | **3.61e+02** | 4.24e+02 | 4.65e+02 | **3.69e+02** | 3.89e+01 | 4.86e+01 | 3.22e+01 | 0 | 0 | 0 |
| F28 | 6.51e+02 | 6.89e+02 | 5.76e+02 | 7.70e+02 | 7.84e+02 | 7.59e+02 | 8.39e+02 | 7.96e+02 | 7.99e+02 | 1.41e+02 | 8.13e+01 | 1.56e+02 | 0 | 0 | 0 |
| F29 | 6.27e+03 | 2.52e+03 | 2.56e+03 | 2.47e+04 | 1.33e+04 | 8.67e+03 | 1.38e+05 | 1.15e+04 | 5.31e+04 | 3.21e+05 | 5.34e+03 | 1.69e+05 | 0 | 0 | 0 |
| F2 | 1.42e+07 | 0 | 1.27e+07 | 5.32e+07 | **0** | 7.43e+07 | 1.31e+08 | **0** | 7.23e+07 | 1.67e+08 | 0 | 4.72e+07 | 0 | 100 | 0 |
| F30 | 3.11e+04 | 1.03e+04 | 4.39e+04 | 3.37e+05 | 3.30e+04 | 1.79e+05 | 1.08e+06 | 1.17e+05 | 1.66e+06 | 2.36e+06 | 3.04e+05 | 4.35e+06 | 0 | 0 | 0 |
| F3 | 9.61e+02 | 3.04e+00 | 4.17e+02 | 3.99e+03 | **4.03e+02** | 4.37e+03 | 5.11e+03 | **1.06e+03** | 4.18e+03 | 3.54e+03 | 1.17e+03 | 2.43e+03 | 0 | 0 | 0 |
| F4 | 3.22e+01 | 2.52e-01 | 2.67e+01 | 4.25e+01 | **1.62e+01** | 5.06e+01 | 5.14e+01 | **1.48e+01** | 5.87e+01 | 2.33e+01 | 6.22e+00 | 3.13e+01 | 0 | 0 | 0 |
| F5 | 2.06e+01 | 2.04e+01 | 2.07e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 8.15e-02 | 9.94e-02 | 4.72e-02 | 0 | 0 | 0 |
| F6 | 2.63e+00 | 2.35e+00 | 1.83e+00 | 4.50e+00 | 5.98e+00 | 3.27e+00 | 4.70e+00 | 6.40e+00 | 3.55e+00 | 1.26e+00 | 2.54e+00 | 1.49e+00 | 0 | 0 | 0 |
| F7 | 1.34e+00 | 0 | 9.78e-01 | 1.61e+00 | **1.23e-02** | 1.88e+00 | 2.12e+00 | **2.08e-02** | 1.91e+00 | 1.00e+00 | 2.39e-02 | 8.18e-01 | 0 | 27 | 0 |
| F8 | 2.91e+01 | 1.19e+01 | 1.51e+01 | 8.03e+01 | 2.98e+01 | 2.80e+01 | 7.13e+01 | 2.91e+01 | 4.40e+01 | 2.41e+01 | 1.00e+01 | 2.84e+01 | 0 | 0 | 0 |
| F9 | 3.08e+01 | 1.59e+01 | 2.18e+01 | 4.56e+01 | 3.88e+01 | 3.54e+01 | 6.53e+01 | 3.94e+01 | 5.06e+01 | 3.15e+01 | 1.27e+01 | 3.21e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.45e+03 | 4.98e+02 | 8.82e+02 | 5.61e+03 | 1.93e+03 | 2.25e+03 | 4.99e+03 | 3.05e+03 | 3.60e+03 | 1.45e+03 | 2.41e+03 | 2.30e+03 | 0 | 0 | 0 |
| F11 | 4.31e+03 | 3.33e+03 | 2.11e+03 | 7.15e+03 | 7.40e+03 | 6.66e+03 | 6.89e+03 | 7.12e+03 | 5.43e+03 | 1.01e+03 | 1.12e+03 | 2.26e+03 | 0 | 0 | 0 |
| F12 | 2.14e+00 | 2.42e+00 | 2.44e+00 | 2.76e+00 | 2.77e+00 | 2.94e+00 | 2.79e+00 | 2.88e+00 | 2.97e+00 | 3.11e-01 | 3.59e-01 | 3.27e-01 | 0 | 0 | 0 |
| F13 | 3.83e-01 | 3.13e-01 | 2.75e-01 | 5.33e-01 | 3.91e-01 | 4.22e-01 | 5.53e-01 | 4.49e-01 | 4.27e-01 | 8.44e-02 | 1.46e-01 | 8.52e-02 | 0 | 0 | 0 |
| F14 | 2.56e-01 | 2.22e-01 | 2.68e-01 | 9.87e-01 | 3.30e-01 | 3.67e-01 | 8.42e-01 | 3.19e-01 | 5.37e-01 | 3.44e-01 | 5.02e-02 | 3.00e-01 | 0 | 0 | 0 |
| F15 | 1.67e+01 | 8.68e+00 | 9.15e+00 | 2.15e+01 | 1.73e+01 | 1.28e+01 | 2.09e+01 | 1.63e+01 | 1.54e+01 | 2.31e+00 | 5.57e+00 | 5.57e+00 | 0 | 0 | 0 |
| F16 | 1.15e+01 | 1.17e+01 | 1.11e+01 | 1.21e+01 | 1.21e+01 | 1.16e+01 | 1.20e+01 | 1.21e+01 | 1.17e+01 | 3.73e-01 | 2.57e-01 | 4.39e-01 | 0 | 0 | 0 |
| F17 | 1.53e+05 | 2.91e+04 | 6.36e+04 | 4.53e+05 | **1.12e+05** | 4.30e+05 | 5.83e+05 | **1.21e+05** | 5.47e+05 | 3.93e+05 | 9.94e+04 | 3.35e+05 | 0 | 0 | 0 |
| F18 | 1.36e+05 | 4.16e+04 | 5.51e+04 | 3.93e+05 | **6.35e+04** | 1.05e+05 | 5.22e+05 | **6.54e+04** | 9.91e+04 | 4.77e+05 | 1.59e+04 | 2.13e+04 | 0 | 0 | 0 |
| F19 | 1.06e+02 | 1.93e+01 | 2.88e+01 | 1.90e+03 | 2.77e+01 | 1.28e+02 | 3.66e+03 | 8.39e+01 | 9.83e+02 | 5.00e+03 | 1.33e+02 | 1.59e+03 | 0 | 0 | 0 |
| F1 | 7.27e+06 | 6.00e+05 | 8.20e+06 | 3.02e+07 | **3.36e+06** | 2.98e+07 | 3.35e+07 | **5.16e+06** | 3.00e+07 | 1.58e+07 | 4.76e+06 | 2.08e+07 | 0 | 0 | 0 |
| F20 | 8.84e+04 | 2.67e+04 | 5.53e+04 | 1.24e+05 | **6.25e+04** | 1.43e+05 | 1.32e+05 | **6.07e+04** | 1.40e+05 | 3.04e+04 | 2.77e+04 | 5.92e+04 | 0 | 0 | 0 |
| F21 | 1.23e+05 | 6.37e+03 | 1.02e+05 | 4.00e+05 | **3.24e+04** | 2.64e+05 | 6.73e+05 | **2.99e+04** | 3.56e+05 | 5.96e+05 | 1.30e+04 | 2.69e+05 | 0 | 0 | 0 |
| F22 | 2.66e+03 | 3.82e+02 | 1.79e+03 | 4.59e+03 | **9.01e+02** | 3.80e+03 | 4.93e+03 | **1.06e+03** | 3.84e+03 | 1.88e+03 | 4.76e+02 | 1.16e+03 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.24e+02 | **2.23e+02** | 2.25e+02 | 2.24e+02 | **2.23e+02** | 2.25e+02 | 7.38e-01 | 1.23e-06 | 1.99e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.24e+02 | 2.00e+02 | 2.00e+02 | 2.43e+02 | 2.00e+02 | 2.00e+02 | 2.43e+02 | 2.00e+02 | 2.18e-02 | 6.49e+00 | 1.80e-02 | 0 | 0 | 0 |
| F25 | 2.09e+02 | 2.07e+02 | 2.08e+02 | 2.12e+02 | 2.23e+02 | 2.12e+02 | 2.13e+02 | 2.23e+02 | 2.13e+02 | 3.36e+00 | 8.65e+00 | 2.51e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.21e+02 | 1.20e+02 | 1.20e+02 | 4.14e+01 | 4.13e+01 | 4.13e+01 | 0 | 0 | 0 |
| F27 | 6.01e+02 | 6.38e+02 | 4.84e+02 | 6.60e+02 | 8.29e+02 | **5.78e+02** | 6.64e+02 | 8.05e+02 | **5.88e+02** | 3.90e+01 | 8.92e+01 | 4.97e+01 | 0 | 0 | 0 |
| F28 | 9.23e+02 | 8.72e+02 | 8.02e+02 | 1.01e+03 | 1.01e+03 | 9.52e+02 | 1.09e+03 | 1.04e+03 | 9.59e+02 | 3.03e+02 | 1.35e+02 | 1.05e+02 | 0 | 0 | 0 |
| F29 | 3.45e+04 | 5.53e+03 | 1.09e+04 | 3.38e+05 | **1.41e+04** | 2.14e+05 | 9.77e+05 | **1.66e+04** | 1.58e+06 | 1.30e+06 | 1.32e+04 | 2.91e+06 | 0 | 0 | 0 |
| F2 | 1.64e+08 | 6.53e+00 | 6.09e+07 | 2.95e+08 | **1.63e+02** | 2.66e+08 | 3.41e+08 | **2.27e+02** | 2.92e+08 | 1.76e+08 | 2.15e+02 | 2.19e+08 | 0 | 0 | 0 |
| F30 | 5.53e+06 | 2.67e+04 | 7.19e+05 | 2.76e+07 | **1.40e+05** | 2.72e+07 | 3.67e+07 | **3.70e+05** | 3.21e+07 | 2.94e+07 | 4.62e+05 | 3.29e+07 | 0 | 0 | 0 |
| F3 | 4.92e+03 | 2.91e+01 | 4.03e+03 | 1.06e+04 | **1.13e+03** | 8.44e+03 | 1.15e+04 | **2.62e+03** | 8.83e+03 | 4.35e+03 | 3.73e+03 | 4.00e+03 | 0 | 0 | 0 |
| F4 | 1.59e+02 | 1.23e+01 | 1.24e+02 | 1.75e+02 | **9.77e+01** | 1.62e+02 | 1.79e+02 | **9.89e+01** | 1.68e+02 | 1.33e+01 | 3.50e+01 | 2.77e+01 | 0 | 0 | 0 |
| F5 | 2.10e+01 | 2.08e+01 | 2.10e+01 | 2.10e+01 | 2.09e+01 | 2.11e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 4.69e-02 | 6.33e-02 | 3.70e-02 | 0 | 0 | 0 |
| F6 | 8.35e+00 | 1.27e+01 | 9.67e+00 | 1.27e+01 | 1.95e+01 | 1.02e+01 | 1.33e+01 | 1.96e+01 | 1.13e+01 | 2.91e+00 | 3.62e+00 | 1.81e+00 | 0 | 0 | 0 |
| F7 | 2.35e+00 | 0 | 1.77e+00 | 4.74e+00 | **7.40e-03** | 3.74e+00 | 6.08e+00 | **8.07e-02** | 4.21e+00 | 3.75e+00 | 2.52e-01 | 2.56e+00 | 0 | 13 | 0 |
| F8 | 3.85e+01 | 4.28e+01 | 4.00e+01 | 8.49e+01 | 7.36e+01 | 5.58e+01 | 1.21e+02 | 7.28e+01 | 7.39e+01 | 6.38e+01 | 2.51e+01 | 4.53e+01 | 0 | 0 | 0 |
| F9 | 9.74e+01 | 6.37e+01 | 6.31e+01 | 2.02e+02 | 1.15e+02 | 7.33e+01 | 1.85e+02 | 1.14e+02 | 1.10e+02 | 4.39e+01 | 3.68e+01 | 6.23e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 5.38e+03 | 3.13e+03 | 3.60e+03 | 1.22e+04 | 6.86e+03 | 5.76e+03 | 1.08e+04 | 8.08e+03 | 6.99e+03 | 2.81e+03 | 4.04e+03 | 3.35e+03 | 0 | 0 | 0 |
| F11 | 9.07e+03 | 5.33e+03 | 5.10e+03 | 1.38e+04 | 1.43e+04 | 1.29e+04 | 1.35e+04 | 1.33e+04 | 1.08e+04 | 1.28e+03 | 2.56e+03 | 3.77e+03 | 0 | 0 | 0 |
| F12 | 2.93e+00 | 3.16e+00 | 3.25e+00 | 3.76e+00 | 4.09e+00 | 3.83e+00 | 3.72e+00 | 4.08e+00 | 3.83e+00 | 3.92e-01 | 3.48e-01 | 3.36e-01 | 0 | 0 | 0 |
| F13 | 5.87e-01 | 3.46e-01 | 4.89e-01 | 7.95e-01 | 5.52e-01 | 6.45e-01 | 7.88e-01 | 5.64e-01 | 6.35e-01 | 9.39e-02 | 1.19e-01 | 7.99e-02 | 0 | 0 | 0 |
| F14 | 3.79e-01 | 2.48e-01 | 3.11e-01 | 1.08e+00 | 3.39e-01 | 4.27e-01 | 1.97e+00 | 4.26e-01 | 6.49e-01 | 4.09e+00 | 2.47e-01 | 3.51e-01 | 0 | 0 | 0 |
| F15 | 3.86e+01 | 2.71e+01 | 3.38e+01 | 6.20e+01 | 4.86e+01 | 4.87e+01 | 8.55e+01 | 6.06e+01 | 8.86e+01 | 5.60e+01 | 4.53e+01 | 1.02e+02 | 0 | 0 | 0 |
| F16 | 2.13e+01 | 2.12e+01 | 2.00e+01 | 2.23e+01 | 2.20e+01 | 2.14e+01 | 2.22e+01 | 2.21e+01 | 2.15e+01 | 4.22e-01 | 5.06e-01 | 8.09e-01 | 0 | 0 | 0 |
| F17 | 1.70e+06 | 2.85e+05 | 1.13e+06 | 4.45e+06 | **5.62e+05** | 2.15e+06 | 5.03e+06 | **5.91e+05** | 3.81e+06 | 2.96e+06 | 2.58e+05 | 2.88e+06 | 0 | 0 | 0 |
| F18 | 1.26e+06 | 8.71e+04 | 1.71e+05 | 2.35e+06 | **1.28e+05** | 2.27e+05 | 3.83e+06 | **1.28e+05** | 3.05e+05 | 3.97e+06 | 2.42e+04 | 1.72e+05 | 0 | 0 | 0 |
| F19 | 8.96e+02 | 3.58e+01 | 8.25e+01 | 3.62e+03 | **5.99e+01** | 6.45e+03 | 2.25e+04 | **6.03e+02** | 6.46e+04 | 4.61e+04 | 1.41e+03 | 1.23e+05 | 0 | 0 | 0 |
| F1 | 3.06e+07 | 4.01e+06 | 2.68e+07 | 6.37e+07 | **6.56e+06** | 6.38e+07 | 6.98e+07 | **8.77e+06** | 6.83e+07 | 2.95e+07 | 6.66e+06 | 3.28e+07 | 0 | 0 | 0 |
| F20 | 1.24e+05 | 8.19e+04 | 1.78e+05 | 2.59e+05 | **1.26e+05** | 2.59e+05 | 3.81e+07 | **1.26e+05** | 8.55e+06 | 1.44e+08 | 2.90e+04 | 3.21e+07 | 0 | 0 | 0 |
| F21 | 1.51e+06 | 1.07e+05 | 5.01e+05 | 4.79e+06 | **3.24e+05** | 2.29e+06 | 5.55e+06 | **4.80e+05** | 2.87e+06 | 3.91e+06 | 3.69e+05 | 2.40e+06 | 0 | 0 | 0 |
| F22 | 3.37e+03 | 1.41e+03 | 3.21e+03 | 5.12e+03 | **2.38e+03** | 3.93e+03 | 5.29e+03 | **2.48e+03** | 4.18e+03 | 1.27e+03 | 6.79e+02 | 7.93e+02 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 9.67e-02 | 3.99e-02 | 1.76e-01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.99e+02 | 2.00e+02 | 2.00e+02 | 3.08e+02 | 2.00e+02 | 2.00e+02 | 3.09e+02 | 2.00e+02 | 8.46e-02 | 7.02e+00 | 1.02e-01 | 0 | 0 | 0 |
| F25 | 2.25e+02 | 2.13e+02 | 2.18e+02 | 2.30e+02 | 2.51e+02 | 2.27e+02 | 2.30e+02 | 2.53e+02 | 2.28e+02 | 3.78e+00 | 1.73e+01 | 5.41e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 2.01e+02 | 2.01e+02 | 2.01e+02 | 1.81e+02 | 1.87e+02 | 1.81e+02 | 4.18e+01 | 3.52e+01 | 4.15e+01 | 0 | 0 | 0 |
| F27 | 9.17e+02 | 1.22e+03 | 7.97e+02 | 1.08e+03 | 1.41e+03 | 9.84e+02 | 1.07e+03 | 1.38e+03 | 9.60e+02 | 6.89e+01 | 9.68e+01 | 1.07e+02 | 0 | 0 | 0 |
| F28 | 1.62e+03 | 1.24e+03 | 1.45e+03 | 1.92e+03 | 1.67e+03 | 1.60e+03 | 1.98e+03 | 1.77e+03 | 1.86e+03 | 2.96e+02 | 4.59e+02 | 5.06e+02 | 0 | 0 | 0 |
| F29 | 1.90e+06 | 4.31e+04 | 7.82e+05 | 1.91e+07 | **1.11e+05** | 3.64e+06 | 5.54e+07 | **1.68e+05** | 2.84e+07 | 6.27e+07 | 1.41e+05 | 5.31e+07 | 0 | 0 | 0 |
| F2 | 6.27e+08 | 1.82e+03 | 4.90e+08 | 1.74e+09 | **1.90e+04** | 2.02e+09 | 2.06e+09 | **2.90e+05** | 2.65e+09 | 1.05e+09 | 7.54e+05 | 1.91e+09 | 0 | 0 | 0 |
| F30 | 7.11e+07 | 1.49e+06 | 2.71e+07 | 1.80e+08 | **3.94e+06** | 6.91e+07 | 2.07e+08 | **4.13e+06** | 1.13e+08 | 1.14e+08 | 2.21e+06 | 7.76e+07 | 0 | 0 | 0 |
| F3 | 2.75e+04 | 5.40e+03 | 1.55e+04 | 4.66e+04 | 1.71e+04 | 3.10e+04 | 4.44e+04 | 2.07e+04 | 3.20e+04 | 1.15e+04 | 1.08e+04 | 1.10e+04 | 0 | 0 | 0 |
| F4 | 2.20e+02 | 1.18e+02 | 2.14e+02 | 3.27e+02 | **1.56e+02** | 3.51e+02 | 3.48e+02 | **1.72e+02** | 3.82e+02 | 9.42e+01 | 3.98e+01 | 1.66e+02 | 0 | 0 | 0 |
| F5 | 2.12e+01 | 2.12e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.77e-02 | 3.13e-02 | 3.54e-02 | 0 | 0 | 0 |
| F6 | 2.56e+01 | 3.79e+01 | 1.95e+01 | 3.02e+01 | 4.50e+01 | 2.87e+01 | 3.05e+01 | 4.45e+01 | 2.73e+01 | 3.22e+00 | 4.05e+00 | 3.22e+00 | 0 | 0 | 0 |
| F7 | 1.28e+01 | 2.40e-02 | 5.14e+00 | 2.50e+01 | **1.59e-01** | 1.54e+01 | 2.51e+01 | **2.69e-01** | 1.94e+01 | 9.28e+00 | 2.63e-01 | 1.30e+01 | 0 | 0 | 0 |
| F8 | 1.26e+02 | 1.15e+02 | 1.04e+02 | 3.47e+02 | 1.82e+02 | 1.56e+02 | 3.04e+02 | 1.75e+02 | 1.69e+02 | 1.10e+02 | 3.02e+01 | 6.36e+01 | 0 | 0 | 0 |
| F9 | 2.10e+02 | 1.81e+02 | 1.17e+02 | 4.21e+02 | 2.29e+02 | 1.86e+02 | 3.89e+02 | 2.30e+02 | 2.07e+02 | 8.32e+01 | 3.54e+01 | 9.01e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.97e+04 | 8.97e+03 | 1.21e+04 | 3.01e+04 | 1.28e+04 | 1.37e+04 | 2.89e+04 | 1.69e+04 | 1.51e+04 | 3.06e+03 | 8.90e+03 | 4.21e+03 | 0 | 0 | 0 |
| F11 | 2.98e+04 | 1.59e+04 | 1.38e+04 | 3.12e+04 | 3.21e+04 | 1.85e+04 | 3.11e+04 | 3.06e+04 | 2.20e+04 | 6.66e+02 | 4.44e+03 | 7.08e+03 | 0 | 0 | 0 |
| F12 | 3.52e+00 | 3.92e+00 | 4.31e+00 | 4.57e+00 | 4.42e+00 | 4.73e+00 | 4.47e+00 | 4.55e+00 | 4.70e+00 | 3.96e-01 | 3.75e-01 | 2.15e-01 | 0 | 0 | 0 |
| F13 | 7.42e-01 | 5.79e-01 | 6.37e-01 | 8.94e-01 | **6.86e-01** | 8.06e-01 | 8.87e-01 | **6.89e-01** | 8.05e-01 | 8.62e-02 | 6.97e-02 | 1.04e-01 | 0 | 0 | 0 |
| F14 | 1.12e+01 | 3.15e-01 | 3.24e-01 | 3.98e+01 | **3.50e-01** | 2.85e+01 | 3.91e+01 | **2.80e+00** | 3.63e+01 | 1.34e+01 | 9.30e+00 | 2.19e+01 | 0 | 0 | 0 |
| F15 | 5.80e+02 | 2.51e+02 | 1.03e+03 | 1.74e+03 | **5.80e+02** | 4.18e+03 | 3.20e+03 | **6.57e+02** | 4.63e+03 | 3.13e+03 | 3.15e+02 | 3.27e+03 | 0 | 0 | 0 |
| F16 | 4.58e+01 | 4.40e+01 | 4.48e+01 | 4.69e+01 | 4.69e+01 | 4.65e+01 | 4.68e+01 | 4.67e+01 | 4.63e+01 | 4.90e-01 | 9.54e-01 | 8.31e-01 | 0 | 0 | 0 |
| F17 | 1.55e+07 | 1.88e+06 | 4.36e+06 | 3.67e+07 | **3.79e+06** | 1.95e+07 | 3.77e+07 | **4.42e+06** | 1.85e+07 | 1.26e+07 | 1.83e+06 | 6.61e+06 | 0 | 0 | 0 |
| F18 | 1.03e+07 | 2.06e+05 | 5.96e+05 | 3.99e+07 | **2.56e+05** | 1.28e+06 | 4.39e+07 | **2.55e+05** | 2.42e+06 | 1.87e+07 | 3.55e+04 | 4.25e+06 | 0 | 0 | 0 |
| F19 | 3.45e+04 | 9.77e+01 | 1.13e+03 | 1.66e+05 | **2.11e+02** | 9.96e+04 | 4.06e+05 | **9.37e+02** | 1.79e+05 | 5.00e+05 | 2.62e+03 | 2.64e+05 | 0 | 0 | 0 |
| F1 | 1.85e+08 | 7.41e+07 | 2.09e+08 | 3.79e+08 | **1.12e+08** | 2.83e+08 | 3.75e+08 | **1.20e+08** | 3.06e+08 | 1.31e+08 | 4.03e+07 | 6.56e+07 | 0 | 0 | 0 |
| F20 | 1.19e+06 | 2.30e+05 | 2.70e+05 | 4.38e+07 | **3.08e+05** | 4.09e+05 | 1.02e+09 | **3.21e+05** | 5.15e+05 | 1.99e+09 | 5.09e+04 | 3.17e+05 | 0 | 0 | 0 |
| F21 | 2.39e+07 | 4.05e+06 | 1.44e+07 | 4.29e+07 | **8.93e+06** | 3.10e+07 | 4.42e+07 | **8.46e+06** | 3.04e+07 | 1.44e+07 | 3.03e+06 | 9.36e+06 | 0 | 0 | 0 |
| F22 | 7.77e+03 | 3.99e+03 | 5.96e+03 | 1.06e+04 | **5.74e+03** | 8.35e+03 | 5.85e+05 | **6.03e+03** | 2.28e+04 | 2.19e+06 | 1.31e+03 | 5.70e+04 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.09e+02 | 2.00e+02 | **2.00e+02** | 2.18e+02 | 2.00e+02 | **2.00e+02** | 2.18e+02 | 2.00e+02 | 7.06e-06 | 5.84e+00 | 6.54e-05 | 0 | 0 | 0 |
| F24 | 2.01e+02 | 4.41e+02 | 2.02e+02 | 2.03e+02 | 4.83e+02 | 2.03e+02 | 2.06e+02 | 4.86e+02 | 2.03e+02 | 8.66e+00 | 2.51e+01 | 1.51e+00 | 0 | 0 | 0 |
| F25 | 2.02e+02 | 2.89e+02 | 2.02e+02 | 3.01e+02 | 3.27e+02 | 2.91e+02 | 2.97e+02 | 3.26e+02 | 2.79e+02 | 2.85e+01 | 2.03e+01 | 3.19e+01 | 0 | 0 | 0 |
| F26 | 2.04e+02 | 2.03e+02 | 2.01e+02 | 2.11e+02 | 2.05e+02 | 2.05e+02 | 2.10e+02 | 2.05e+02 | 2.04e+02 | 3.46e+00 | 2.17e+00 | 2.36e+00 | 0 | 0 | 0 |
| F27 | 2.10e+03 | 2.90e+03 | 1.96e+03 | 2.45e+03 | 3.22e+03 | **2.25e+03** | 2.44e+03 | 3.19e+03 | **2.21e+03** | 1.75e+02 | 1.67e+02 | 1.06e+02 | 0 | 0 | 0 |
| F28 | 4.49e+03 | 3.13e+03 | 4.15e+03 | 6.13e+03 | 5.10e+03 | 5.46e+03 | 6.13e+03 | 5.29e+03 | 5.65e+03 | 1.23e+03 | 1.33e+03 | 9.26e+02 | 0 | 0 | 0 |
| F29 | 1.31e+08 | 1.61e+07 | 5.77e+07 | 7.45e+08 | **7.45e+07** | 5.53e+08 | 7.58e+08 | **1.07e+08** | 7.20e+08 | 3.88e+08 | 1.13e+08 | 4.80e+08 | 0 | 0 | 0 |
| F2 | 9.57e+09 | 3.16e+08 | 6.42e+09 | 1.82e+10 | **3.70e+09** | 1.61e+10 | 1.86e+10 | **3.92e+09** | 1.52e+10 | 4.80e+09 | 2.37e+09 | 6.29e+09 | 0 | 0 | 0 |
| F30 | 3.76e+09 | 3.91e+07 | 1.37e+09 | 7.85e+09 | **1.24e+08** | 3.51e+09 | 8.33e+09 | **1.61e+08** | 4.05e+09 | 3.50e+09 | 1.21e+08 | 2.24e+09 | 0 | 0 | 0 |
| F3 | 1.18e+05 | 4.04e+04 | 8.71e+04 | 1.44e+05 | **5.28e+04** | 1.22e+05 | 1.45e+05 | **5.96e+04** | 1.21e+05 | 1.37e+04 | 1.93e+04 | 1.87e+04 | 0 | 0 | 0 |
| F4 | 1.12e+03 | 6.26e+02 | 7.26e+02 | 1.42e+03 | **8.16e+02** | 1.33e+03 | 1.58e+03 | **8.47e+02** | 1.45e+03 | 3.51e+02 | 1.76e+02 | 5.33e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.65e-02 | 2.13e-02 | 3.25e-02 | 0 | 0 | 0 |
| F6 | 7.76e+01 | 9.84e+01 | 6.62e+01 | 8.98e+01 | 1.15e+02 | **7.57e+01** | 9.00e+01 | 1.13e+02 | **7.72e+01** | 8.08e+00 | 7.41e+00 | 6.15e+00 | 0 | 0 | 0 |
| F7 | 7.67e+01 | 4.26e+00 | 6.59e+01 | 1.35e+02 | **2.33e+01** | 1.21e+02 | 1.60e+02 | **2.58e+01** | 1.26e+02 | 5.74e+01 | 1.62e+01 | 3.94e+01 | 0 | 0 | 0 |
| F8 | 4.73e+02 | 3.98e+02 | 3.03e+02 | 6.77e+02 | 4.98e+02 | 4.23e+02 | 7.49e+02 | 4.97e+02 | 4.27e+02 | 2.03e+02 | 6.28e+01 | 5.11e+01 | 0 | 0 | 0 |
| F9 | 6.03e+02 | 5.44e+02 | 4.04e+02 | 7.70e+02 | 7.05e+02 | **5.08e+02** | 8.44e+02 | 6.97e+02 | **4.85e+02** | 1.63e+02 | 7.62e+01 | 5.63e+01 | 0 | 0 | 0 |

**Table A17. CEC2014, profile 500 × 100.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 3.65e+01 | 6.41e+01 | 2.76e+01 | 2.58e+02 | 1.86e+02 | 1.59e+02 | 2.86e+02 | 2.62e+02 | 3.49e+02 | 2.60e+02 | 1.83e+02 | 3.59e+02 | 0 | 0 | 0 |
| F11 | 1.39e+02 | 3.54e+00 | 5.02e+01 | 9.44e+02 | 9.59e+02 | 3.86e+02 | 9.33e+02 | 8.84e+02 | 4.80e+02 | 3.83e+02 | 5.71e+02 | 3.56e+02 | 0 | 0 | 0 |
| F12 | 7.84e-01 | 3.81e-01 | 9.51e-01 | 1.26e+00 | 1.28e+00 | 1.28e+00 | 1.24e+00 | 1.27e+00 | 1.29e+00 | 2.70e-01 | 3.21e-01 | 1.68e-01 | 0 | 0 | 0 |
| F13 | 1.40e-01 | 5.88e-02 | 9.20e-02 | 1.98e-01 | 1.34e-01 | 1.61e-01 | 2.26e-01 | 1.88e-01 | 1.65e-01 | 8.45e-02 | 1.17e-01 | 5.15e-02 | 0 | 0 | 0 |
| F14 | 9.78e-02 | 1.59e-01 | 7.59e-02 | 2.41e-01 | 2.56e-01 | 1.39e-01 | 2.63e-01 | 2.55e-01 | 1.85e-01 | 1.27e-01 | 6.39e-02 | 1.29e-01 | 0 | 0 | 0 |
| F15 | 1.47e+00 | 3.74e-01 | 8.59e-01 | 2.73e+00 | 1.10e+00 | 1.64e+00 | 2.74e+00 | 1.11e+00 | 1.94e+00 | 6.99e-01 | 5.40e-01 | 9.15e-01 | 0 | 0 | 0 |
| F16 | 1.79e+00 | 1.26e+00 | 1.52e+00 | 2.33e+00 | 2.57e+00 | 2.16e+00 | 2.33e+00 | 2.45e+00 | 2.19e+00 | 2.73e-01 | 6.52e-01 | 3.83e-01 | 0 | 0 | 0 |
| F17 | 6.85e+03 | 2.61e+01 | 3.19e+03 | 1.11e+04 | **5.22e+02** | 6.81e+03 | 1.29e+04 | **6.45e+02** | 8.72e+03 | 5.65e+03 | 6.34e+02 | 4.18e+03 | 0 | 0 | 0 |
| F18 | 9.83e+03 | 2.38e+00 | 1.70e+04 | 2.90e+04 | **1.24e+02** | 2.92e+04 | 3.13e+04 | **2.45e+02** | 3.07e+04 | 1.26e+04 | 3.64e+02 | 1.06e+04 | 0 | 0 | 0 |
| F19 | 7.87e+00 | 2.15e+00 | 5.21e+00 | 1.49e+01 | 5.78e+00 | 1.30e+01 | 1.54e+01 | 7.62e+00 | 1.29e+01 | 4.11e+00 | 5.86e+00 | 5.15e+00 | 0 | 0 | 0 |
| F1 | 2.44e+05 | 1.49e+03 | 2.17e+05 | 5.63e+05 | **2.99e+03** | 1.38e+06 | 1.05e+06 | **1.24e+04** | 2.04e+06 | 8.51e+05 | 3.07e+04 | 1.50e+06 | 0 | 0 | 0 |
| F20 | 6.80e+03 | 1.16e+02 | 1.04e+04 | 3.18e+04 | **3.13e+03** | 1.96e+04 | 3.16e+04 | **3.20e+03** | 2.09e+04 | 1.61e+04 | 2.72e+03 | 7.34e+03 | 0 | 0 | 0 |
| F21 | 1.16e+03 | 5.85e+00 | 9.71e+02 | 4.73e+03 | **2.34e+02** | 6.46e+03 | 5.72e+03 | **2.95e+02** | 8.00e+03 | 3.52e+03 | 2.10e+02 | 6.37e+03 | 0 | 0 | 0 |
| F22 | 2.27e+01 | 2.04e+01 | 2.12e+01 | 2.96e+01 | 2.38e+02 | 2.39e+02 | 1.14e+02 | 1.64e+02 | 1.67e+02 | 1.11e+02 | 1.05e+02 | 1.06e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.02e+02 | 2.42e+02 | 2.03e+02 | 9.51e+00 | 0 | 1.09e+01 | 0 | 0 | 0 |
| F24 | 1.05e+02 | 1.08e+02 | 1.11e+02 | 1.32e+02 | 1.21e+02 | 1.18e+02 | 1.29e+02 | 1.23e+02 | 1.19e+02 | 9.48e+00 | 9.00e+00 | 6.06e+00 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 1.66e+02 | 1.55e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 1.99e+02 | 1.98e+02 | 2.02e-01 | 8.94e+00 | 1.19e+01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.45e-02 | 1.08e-01 | 6.74e-02 | 0 | 0 | 0 |
| F27 | 3.35e+02 | 3.81e+02 | 3.05e+02 | 4.01e+02 | 4.01e+02 | 4.01e+02 | 3.89e+02 | 4.05e+02 | 3.84e+02 | 2.51e+01 | 1.47e+01 | 3.53e+01 | 0 | 0 | 0 |
| F28 | 3.70e+02 | 3.69e+02 | 3.57e+02 | 3.81e+02 | 3.78e+02 | 3.70e+02 | 4.21e+02 | 4.04e+02 | 4.05e+02 | 5.99e+01 | 5.44e+01 | 5.74e+01 | 0 | 0 | 0 |
| F29 | 4.51e+06 | 4.50e+06 | 4.50e+06 | 5.32e+06 | 5.31e+06 | 5.80e+06 | 5.65e+06 | 5.50e+06 | 5.84e+06 | 9.70e+05 | 6.31e+05 | 7.73e+05 | 0 | 0 | 0 |
| F2 | 1.34e+05 | 1.73e+01 | 1.05e+03 | 2.96e+05 | **2.71e+02** | 3.97e+03 | 4.41e+05 | **4.85e+02** | 5.98e+03 | 3.46e+05 | 6.42e+02 | 4.97e+03 | 0 | 0 | 0 |
| F30 | 8.49e+03 | 2.75e+03 | 1.35e+04 | 7.31e+04 | 2.59e+04 | 4.91e+04 | 1.12e+05 | 2.18e+05 | 6.99e+04 | 1.40e+05 | 7.26e+05 | 5.82e+04 | 0 | 0 | 0 |
| F3 | 3.80e+01 | 9.98e-03 | 4.17e+00 | 7.80e+02 | 5.03e+01 | 7.83e+02 | 7.35e+02 | 2.63e+02 | 7.11e+02 | 3.55e+02 | 4.68e+02 | 3.95e+02 | 0 | 0 | 0 |
| F4 | 4.83e+00 | 1.59e-04 | 6.85e+00 | 3.51e+01 | 3.48e+01 | 3.52e+01 | 3.17e+01 | 2.58e+01 | 3.33e+01 | 9.54e+00 | 1.54e+01 | 7.31e+00 | 0 | 0 | 0 |
| F5 | 2.02e+01 | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 9.44e-02 | 8.86e-02 | 8.64e-02 | 0 | 0 | 0 |
| F6 | 7.22e-01 | 2.77e-01 | 3.11e-01 | 1.70e+00 | 2.15e+00 | 1.45e+00 | 2.11e+00 | 2.43e+00 | 1.58e+00 | 1.43e+00 | 1.35e+00 | 9.53e-01 | 0 | 0 | 0 |
| F7 | 8.64e-01 | 3.69e-02 | 6.29e-01 | 1.04e+00 | **7.64e-02** | 8.14e-01 | 1.25e+00 | **9.66e-02** | 9.01e-01 | 6.56e-01 | 4.41e-02 | 2.84e-01 | 0 | 0 | 0 |
| F8 | 1.43e+00 | 2.98e+00 | 2.99e+00 | 1.17e+01 | 7.96e+00 | 9.05e+00 | 1.42e+01 | 9.40e+00 | 1.16e+01 | 7.75e+00 | 5.71e+00 | 8.08e+00 | 0 | 0 | 0 |
| F9 | 9.10e+00 | 5.97e+00 | 5.47e+00 | 2.39e+01 | 1.19e+01 | 1.29e+01 | 2.29e+01 | 1.21e+01 | 1.53e+01 | 8.28e+00 | 4.76e+00 | 9.02e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 4.96e+02 | 2.64e+02 | 4.63e+01 | 2.94e+03 | 7.20e+02 | 9.52e+02 | 2.69e+03 | 8.73e+02 | 1.20e+03 | 1.20e+03 | 6.08e+02 | 8.06e+02 | 0 | 0 | 0 |
| F11 | 9.64e+02 | 7.58e+02 | 2.11e+02 | 3.29e+03 | 1.19e+03 | 1.33e+03 | 3.00e+03 | 1.56e+03 | 1.23e+03 | 9.85e+02 | 9.13e+02 | 6.16e+02 | 0 | 0 | 0 |
| F12 | 1.73e+00 | 1.50e+00 | 1.73e+00 | 2.30e+00 | 2.15e+00 | 2.20e+00 | 2.29e+00 | 2.21e+00 | 2.18e+00 | 3.52e-01 | 3.58e-01 | 2.24e-01 | 0 | 0 | 0 |
| F13 | 1.83e-01 | 1.88e-01 | 1.81e-01 | 3.80e-01 | 3.27e-01 | 2.87e-01 | 3.62e-01 | 3.58e-01 | 2.90e-01 | 1.02e-01 | 1.01e-01 | 7.02e-02 | 0 | 0 | 0 |
| F14 | 2.12e-01 | 2.86e-01 | 2.00e-01 | 7.55e-01 | 3.14e-01 | 5.86e-01 | 6.77e-01 | 4.52e-01 | 4.73e-01 | 2.42e-01 | 2.49e-01 | 2.15e-01 | 0 | 0 | 0 |
| F15 | 4.93e+00 | 2.25e+00 | 2.07e+00 | 9.64e+00 | 5.34e+00 | 8.11e+00 | 9.65e+00 | 6.09e+00 | 7.02e+00 | 1.95e+00 | 3.43e+00 | 2.96e+00 | 0 | 0 | 0 |
| F16 | 6.59e+00 | 5.07e+00 | 5.10e+00 | 6.98e+00 | 5.81e+00 | 6.64e+00 | 6.94e+00 | 5.99e+00 | 6.54e+00 | 2.04e-01 | 7.02e-01 | 5.66e-01 | 0 | 0 | 0 |
| F17 | 3.04e+04 | 1.67e+04 | 4.08e+04 | 9.37e+04 | 5.10e+04 | 1.06e+05 | 1.57e+05 | 5.60e+04 | 1.33e+05 | 2.14e+05 | 3.33e+04 | 9.93e+04 | 0 | 0 | 0 |
| F18 | 7.79e+04 | 1.86e+04 | 3.30e+04 | 9.43e+04 | **3.44e+04** | 7.64e+04 | 1.10e+05 | **3.50e+04** | 7.76e+04 | 4.03e+04 | 1.18e+04 | 2.14e+04 | 0 | 0 | 0 |
| F19 | 2.73e+01 | 9.56e+00 | 1.41e+01 | 6.71e+01 | **1.18e+01** | 1.78e+01 | 4.47e+02 | **1.20e+01** | 3.82e+01 | 1.17e+03 | 1.82e+00 | 6.96e+01 | 0 | 0 | 0 |
| F1 | 1.25e+06 | 1.18e+03 | 4.13e+05 | 4.11e+06 | **6.07e+04** | 3.38e+06 | 4.68e+06 | **5.45e+04** | 4.33e+06 | 3.28e+06 | 3.39e+04 | 3.09e+06 | 0 | 0 | 0 |
| F20 | 6.93e+04 | 8.00e+02 | 6.78e+04 | 1.03e+05 | **6.61e+03** | 1.03e+05 | 1.28e+05 | **8.24e+03** | 1.20e+05 | 4.84e+04 | 7.72e+03 | 4.27e+04 | 0 | 0 | 0 |
| F21 | 1.40e+05 | 1.12e+03 | 5.90e+04 | 3.45e+05 | **9.52e+03** | 1.39e+05 | 6.50e+05 | **1.18e+04** | 4.39e+05 | 8.70e+05 | 7.99e+03 | 4.81e+05 | 0 | 0 | 0 |
| F22 | 4.07e+02 | 2.46e+01 | 6.70e+01 | 1.19e+03 | **3.98e+01** | 6.45e+02 | 1.50e+03 | **8.69e+01** | 6.70e+02 | 1.07e+03 | 9.67e+01 | 4.67e+02 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 2.22e+02 | 1.93e+02 | 2.22e+02 | 2.09e+02 | 2.07e+02 | 2.11e+02 | 1.46e+01 | 1.49e+01 | 1.41e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.14e+02 | 2.00e+02 | 2.00e+02 | 2.16e+02 | 2.00e+02 | 2.00e+02 | 2.19e+02 | 2.00e+02 | 8.47e-03 | 5.84e+00 | 1.13e-02 | 0 | 0 | 0 |
| F25 | 2.02e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.06e+02 | 2.03e+02 | 2.04e+02 | 2.06e+02 | 2.04e+02 | 5.63e-01 | 2.77e+00 | 5.47e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 8.82e-02 | 9.23e-02 | 6.32e-02 | 0 | 0 | 0 |
| F27 | 3.72e+02 | 4.01e+02 | 3.22e+02 | 4.07e+02 | 4.83e+02 | **3.56e+02** | 4.17e+02 | 4.85e+02 | **3.69e+02** | 2.78e+01 | 4.86e+01 | 3.33e+01 | 0 | 0 | 0 |
| F28 | 7.03e+02 | 6.21e+02 | 6.58e+02 | 8.17e+02 | 8.13e+02 | 8.71e+02 | 8.72e+02 | 8.13e+02 | 8.74e+02 | 1.43e+02 | 8.89e+01 | 1.29e+02 | 0 | 0 | 0 |
| F29 | 3.32e+03 | 1.31e+03 | 2.21e+03 | 1.63e+04 | 6.39e+03 | 5.84e+03 | 3.62e+04 | 7.28e+03 | 3.60e+04 | 6.73e+04 | 3.94e+03 | 1.06e+05 | 0 | 0 | 0 |
| F2 | 3.47e+07 | 0 | 7.80e+05 | 7.20e+07 | **0** | 6.96e+07 | 9.43e+07 | **0** | 8.52e+07 | 4.95e+07 | 0 | 8.38e+07 | 0 | 100 | 0 |
| F30 | 6.76e+04 | 1.77e+04 | 2.99e+04 | 3.79e+05 | **4.97e+04** | 1.46e+05 | 2.10e+06 | **5.34e+04** | 4.84e+05 | 6.40e+06 | 3.34e+04 | 9.86e+05 | 0 | 0 | 0 |
| F3 | 1.94e+03 | 1.78e+01 | 1.02e+02 | 3.62e+03 | 8.04e+02 | 2.93e+03 | 4.24e+03 | 2.74e+03 | 3.56e+03 | 2.35e+03 | 3.73e+03 | 2.61e+03 | 0 | 0 | 0 |
| F4 | 2.61e+01 | 5.50e-01 | 2.19e+01 | 5.02e+01 | **1.49e+01** | 4.27e+01 | 5.70e+01 | **1.21e+01** | 4.80e+01 | 2.87e+01 | 7.32e+00 | 2.30e+01 | 0 | 0 | 0 |
| F5 | 2.07e+01 | 2.03e+01 | 2.07e+01 | 2.08e+01 | **2.06e+01** | 2.08e+01 | 2.08e+01 | **2.06e+01** | 2.08e+01 | 6.53e-02 | 1.22e-01 | 8.13e-02 | 0 | 0 | 0 |
| F6 | 2.83e+00 | 2.68e+00 | 1.74e+00 | 4.62e+00 | 6.57e+00 | **3.89e+00** | 4.96e+00 | 6.30e+00 | **3.56e+00** | 1.45e+00 | 2.28e+00 | 1.28e+00 | 0 | 0 | 0 |
| F7 | 1.36e+00 | 0 | 9.35e-01 | 2.11e+00 | **2.71e-02** | 1.40e+00 | 2.23e+00 | **3.02e-02** | 1.72e+00 | 8.86e-01 | 2.78e-02 | 7.59e-01 | 0 | 20 | 0 |
| F8 | 2.49e+01 | 1.92e+01 | 7.51e+00 | 7.00e+01 | 2.79e+01 | 2.55e+01 | 6.38e+01 | 3.05e+01 | 2.74e+01 | 2.97e+01 | 7.63e+00 | 1.28e+01 | 0 | 0 | 0 |
| F9 | 2.02e+01 | 1.89e+01 | 1.78e+01 | 8.50e+01 | 3.58e+01 | 3.21e+01 | 7.22e+01 | 4.11e+01 | 3.81e+01 | 3.37e+01 | 1.55e+01 | 2.40e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.58e+03 | 1.12e+03 | 8.94e+02 | 4.55e+03 | 2.08e+03 | 2.17e+03 | 3.90e+03 | 2.05e+03 | 2.51e+03 | 1.80e+03 | 5.82e+02 | 1.43e+03 | 0 | 0 | 0 |
| F11 | 4.17e+03 | 2.19e+03 | 1.76e+03 | 6.82e+03 | 7.16e+03 | 3.29e+03 | 6.55e+03 | 5.96e+03 | 4.60e+03 | 1.06e+03 | 2.16e+03 | 2.21e+03 | 0 | 0 | 0 |
| F12 | 1.93e+00 | 2.00e+00 | 2.37e+00 | 2.87e+00 | 2.88e+00 | 2.98e+00 | 2.89e+00 | 2.84e+00 | 2.95e+00 | 4.42e-01 | 3.77e-01 | 3.17e-01 | 0 | 0 | 0 |
| F13 | 3.71e-01 | 2.25e-01 | 3.08e-01 | 5.43e-01 | 4.18e-01 | 3.79e-01 | 5.36e-01 | 4.16e-01 | 4.12e-01 | 9.49e-02 | 1.28e-01 | 9.36e-02 | 0 | 0 | 0 |
| F14 | 3.41e-01 | 2.05e-01 | 2.62e-01 | 7.79e-01 | 2.99e-01 | 3.22e-01 | 7.67e-01 | 3.42e-01 | 5.67e-01 | 3.63e-01 | 1.56e-01 | 3.08e-01 | 0 | 0 | 0 |
| F15 | 1.85e+01 | 5.98e+00 | 7.16e+00 | 2.17e+01 | 1.40e+01 | 1.75e+01 | 2.25e+01 | 1.45e+01 | 1.51e+01 | 3.89e+00 | 4.41e+00 | 5.57e+00 | 0 | 0 | 0 |
| F16 | 1.12e+01 | 1.01e+01 | 1.08e+01 | 1.21e+01 | 1.18e+01 | 1.19e+01 | 1.21e+01 | 1.17e+01 | 1.18e+01 | 4.90e-01 | 6.56e-01 | 4.80e-01 | 0 | 0 | 0 |
| F17 | 1.48e+05 | 2.29e+04 | 7.96e+04 | 6.32e+05 | **7.47e+04** | 3.85e+05 | 8.28e+05 | **7.31e+04** | 6.29e+05 | 7.86e+05 | 3.66e+04 | 6.95e+05 | 0 | 0 | 0 |
| F18 | 1.19e+05 | 3.63e+04 | 6.37e+04 | 3.14e+05 | 6.56e+04 | 9.57e+04 | 4.61e+05 | 7.17e+04 | 1.01e+05 | 4.22e+05 | 2.51e+04 | 2.04e+04 | 0 | 0 | 0 |
| F19 | 3.68e+02 | 2.00e+01 | 2.28e+01 | 2.31e+03 | 3.44e+01 | 3.84e+02 | 1.21e+04 | 1.27e+02 | 4.59e+03 | 2.64e+04 | 1.51e+02 | 1.32e+04 | 0 | 0 | 0 |
| F1 | 1.21e+07 | 4.16e+05 | 1.57e+07 | 4.32e+07 | **1.56e+06** | 3.65e+07 | 4.64e+07 | **1.66e+06** | 4.07e+07 | 2.71e+07 | 9.91e+05 | 1.71e+07 | 0 | 0 | 0 |
| F20 | 6.67e+04 | 1.92e+04 | 8.70e+04 | 1.43e+05 | **5.28e+04** | 1.16e+05 | 1.52e+05 | **6.00e+04** | 1.37e+05 | 4.78e+04 | 3.35e+04 | 4.36e+04 | 0 | 0 | 0 |
| F21 | 8.43e+04 | 9.39e+03 | 9.91e+04 | 3.31e+05 | **2.75e+04** | 2.62e+05 | 8.65e+05 | **2.58e+04** | 3.42e+05 | 1.10e+06 | 9.34e+03 | 2.34e+05 | 0 | 0 | 0 |
| F22 | 2.24e+03 | 1.11e+02 | 1.39e+03 | 4.12e+03 | **7.84e+02** | 2.32e+03 | 4.42e+03 | **8.24e+02** | 2.38e+03 | 1.33e+03 | 4.01e+02 | 6.64e+02 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.24e+02 | **2.23e+02** | 2.24e+02 | 2.24e+02 | **2.23e+02** | 2.26e+02 | 1.20e+00 | 0 | 4.59e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.25e+02 | 2.00e+02 | 2.00e+02 | 2.44e+02 | 2.00e+02 | 2.00e+02 | 2.44e+02 | 2.00e+02 | 2.26e-02 | 7.54e+00 | 1.66e-02 | 0 | 0 | 0 |
| F25 | 2.09e+02 | 2.11e+02 | 2.09e+02 | 2.13e+02 | 2.27e+02 | 2.13e+02 | 2.13e+02 | 2.25e+02 | 2.13e+02 | 2.80e+00 | 6.50e+00 | 2.78e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.29e+02 | 1.34e+02 | 1.43e+02 | 6.48e+01 | 4.87e+01 | 7.93e+01 | 0 | 0 | 0 |
| F27 | 5.33e+02 | 6.89e+02 | 4.51e+02 | 6.53e+02 | 8.31e+02 | 5.60e+02 | 6.43e+02 | 8.38e+02 | 5.72e+02 | 7.56e+01 | 7.57e+01 | 8.30e+01 | 0 | 0 | 0 |
| F28 | 8.77e+02 | 8.86e+02 | 8.59e+02 | 9.78e+02 | 9.52e+02 | 9.72e+02 | 1.02e+03 | 1.06e+03 | 1.01e+03 | 1.14e+02 | 2.34e+02 | 1.63e+02 | 0 | 0 | 0 |
| F29 | 1.03e+05 | 1.81e+03 | 1.49e+04 | 1.79e+06 | **8.96e+03** | 3.58e+05 | 2.57e+06 | **8.35e+03** | 2.59e+06 | 2.80e+06 | 3.42e+03 | 5.34e+06 | 0 | 0 | 0 |
| F2 | 1.11e+08 | 2.90e-01 | 1.77e+07 | 4.14e+08 | **5.68e+01** | 2.22e+08 | 3.92e+08 | **1.05e+02** | 5.35e+08 | 2.07e+08 | 1.49e+02 | 7.24e+08 | 0 | 0 | 0 |
| F30 | 2.78e+06 | 1.53e+04 | 2.68e+06 | 2.28e+07 | **3.96e+04** | 2.00e+07 | 3.45e+07 | **5.87e+04** | 2.42e+07 | 3.96e+07 | 5.06e+04 | 1.91e+07 | 0 | 0 | 0 |
| F3 | 4.12e+03 | 5.51e+00 | 3.84e+03 | 1.20e+04 | **4.17e+02** | 9.37e+03 | 1.13e+04 | **8.13e+02** | 9.42e+03 | 3.73e+03 | 1.24e+03 | 2.92e+03 | 0 | 0 | 0 |
| F4 | 1.22e+02 | 5.79e-01 | 1.42e+02 | 1.70e+02 | **7.86e+01** | 1.74e+02 | 1.68e+02 | **8.32e+01** | 1.92e+02 | 2.76e+01 | 4.20e+01 | 5.00e+01 | 0 | 0 | 0 |
| F5 | 2.10e+01 | 2.09e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 4.18e-02 | 4.83e-02 | 6.27e-02 | 0 | 0 | 0 |
| F6 | 1.04e+01 | 1.61e+01 | 7.39e+00 | 1.40e+01 | 2.17e+01 | 1.19e+01 | 1.33e+01 | 2.18e+01 | 1.15e+01 | 1.95e+00 | 3.77e+00 | 1.84e+00 | 0 | 0 | 0 |
| F7 | 1.85e+00 | 0 | 1.68e+00 | 4.99e+00 | **1.97e-02** | 3.14e+00 | 5.39e+00 | **2.60e-02** | 4.39e+00 | 2.89e+00 | 2.65e-02 | 3.36e+00 | 0 | 27 | 0 |
| F8 | 3.98e+01 | 4.08e+01 | 3.33e+01 | 1.71e+02 | 6.77e+01 | 6.26e+01 | 1.39e+02 | 7.70e+01 | 7.65e+01 | 5.75e+01 | 2.89e+01 | 4.59e+01 | 0 | 0 | 0 |
| F9 | 7.97e+01 | 7.16e+01 | 5.85e+01 | 2.23e+02 | 1.09e+02 | 7.60e+01 | 1.90e+02 | 1.12e+02 | 9.33e+01 | 6.26e+01 | 3.73e+01 | 4.10e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 3.78e+03 | 2.61e+03 | 3.03e+03 | 1.20e+04 | 5.95e+03 | 5.15e+03 | 1.06e+04 | 6.13e+03 | 6.12e+03 | 3.17e+03 | 2.77e+03 | 3.44e+03 | 0 | 0 | 0 |
| F11 | 8.23e+03 | 7.41e+03 | 4.90e+03 | 1.36e+04 | 1.42e+04 | 1.30e+04 | 1.30e+04 | 1.35e+04 | 1.01e+04 | 1.50e+03 | 1.88e+03 | 3.86e+03 | 0 | 0 | 0 |
| F12 | 3.43e+00 | 2.16e+00 | 2.86e+00 | 3.97e+00 | 3.97e+00 | 3.77e+00 | 3.99e+00 | 3.88e+00 | 3.80e+00 | 3.63e-01 | 5.58e-01 | 4.37e-01 | 0 | 0 | 0 |
| F13 | 6.16e-01 | 4.34e-01 | 5.03e-01 | 7.22e-01 | 5.60e-01 | 6.94e-01 | 7.77e-01 | 5.70e-01 | 6.86e-01 | 1.37e-01 | 1.14e-01 | 1.11e-01 | 0 | 0 | 0 |
| F14 | 3.64e-01 | 2.55e-01 | 2.99e-01 | 5.60e-01 | 3.33e-01 | 1.09e+00 | 9.59e-01 | 4.06e-01 | 3.24e+00 | 9.19e-01 | 2.08e-01 | 4.94e+00 | 0 | 0 | 0 |
| F15 | 4.64e+01 | 2.93e+01 | 3.50e+01 | 9.76e+01 | 6.83e+01 | 5.74e+01 | 2.60e+02 | 7.87e+01 | 1.69e+02 | 5.71e+02 | 3.37e+01 | 3.77e+02 | 0 | 0 | 0 |
| F16 | 2.07e+01 | 2.08e+01 | 2.06e+01 | 2.18e+01 | 2.19e+01 | 2.15e+01 | 2.17e+01 | 2.19e+01 | 2.15e+01 | 3.91e-01 | 5.83e-01 | 6.26e-01 | 0 | 0 | 0 |
| F17 | 4.76e+05 | 1.48e+05 | 8.12e+05 | 2.92e+06 | **2.37e+05** | 2.50e+06 | 3.33e+06 | **3.26e+05** | 2.88e+06 | 1.64e+06 | 2.02e+05 | 1.66e+06 | 0 | 0 | 0 |
| F18 | 7.71e+05 | 8.23e+04 | 1.10e+05 | 2.04e+06 | **1.31e+05** | 1.99e+05 | 2.38e+06 | **1.29e+05** | 2.07e+05 | 1.58e+06 | 2.52e+04 | 6.14e+04 | 0 | 0 | 0 |
| F19 | 3.28e+03 | 3.51e+01 | 5.82e+01 | 3.32e+04 | **5.68e+01** | 2.70e+02 | 1.02e+05 | **7.31e+01** | 1.24e+04 | 1.37e+05 | 4.97e+01 | 3.70e+04 | 0 | 0 | 0 |
| F1 | 4.37e+07 | 1.90e+06 | 2.16e+07 | 8.54e+07 | **4.49e+06** | 3.88e+07 | 8.71e+07 | **4.80e+06** | 4.43e+07 | 3.05e+07 | 2.08e+06 | 2.66e+07 | 0 | 0 | 0 |
| F20 | 1.73e+05 | 4.36e+04 | 1.60e+05 | 3.96e+05 | **1.02e+05** | 2.75e+05 | 1.66e+08 | **1.05e+05** | 9.34e+07 | 4.18e+08 | 3.41e+04 | 3.33e+08 | 0 | 0 | 0 |
| F21 | 1.93e+06 | 5.77e+04 | 5.30e+05 | 4.54e+06 | **2.21e+05** | 2.49e+06 | 6.90e+06 | **4.33e+05** | 3.34e+06 | 5.84e+06 | 6.81e+05 | 2.22e+06 | 0 | 0 | 0 |
| F22 | 3.47e+03 | 9.42e+02 | 3.57e+03 | 5.27e+03 | **1.63e+03** | 4.18e+03 | 5.03e+03 | **1.87e+03** | 4.62e+03 | 1.04e+03 | 7.49e+02 | 9.76e+02 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 1.37e-01 | 1.78e-01 | 1.59e-01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.97e+02 | 2.00e+02 | 2.00e+02 | 3.12e+02 | 2.00e+02 | 2.00e+02 | 3.14e+02 | 2.00e+02 | 3.32e-02 | 1.37e+01 | 2.56e-02 | 0 | 0 | 0 |
| F25 | 2.22e+02 | 2.40e+02 | 2.17e+02 | 2.29e+02 | 2.53e+02 | 2.28e+02 | 2.30e+02 | 2.53e+02 | 2.29e+02 | 4.87e+00 | 9.00e+00 | 4.93e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 2.01e+02 | 2.00e+02 | 2.00e+02 | 1.93e+02 | 1.80e+02 | 1.88e+02 | 6.43e+01 | 4.14e+01 | 8.23e+01 | 0 | 0 | 0 |
| F27 | 8.07e+02 | 1.25e+03 | 7.63e+02 | 1.06e+03 | 1.53e+03 | 8.77e+02 | 1.04e+03 | 1.54e+03 | 9.06e+02 | 1.38e+02 | 1.49e+02 | 1.13e+02 | 0 | 0 | 0 |
| F28 | 1.59e+03 | 1.36e+03 | 1.47e+03 | 1.95e+03 | 1.59e+03 | 1.79e+03 | 1.95e+03 | 1.66e+03 | 1.87e+03 | 2.91e+02 | 2.85e+02 | 3.47e+02 | 0 | 0 | 0 |
| F29 | 5.86e+05 | 1.43e+04 | 1.20e+05 | 1.17e+07 | **5.28e+04** | 2.29e+07 | 2.89e+07 | **5.37e+04** | 3.53e+07 | 3.08e+07 | 2.48e+04 | 4.75e+07 | 0 | 0 | 0 |
| F2 | 1.04e+09 | 4.15e+01 | 5.41e+08 | 2.70e+09 | **2.89e+03** | 1.43e+09 | 2.58e+09 | **6.60e+03** | 1.95e+09 | 7.76e+08 | 8.87e+03 | 1.56e+09 | 0 | 0 | 0 |
| F30 | 4.77e+07 | 4.71e+05 | 1.38e+07 | 2.36e+08 | **1.39e+06** | 8.44e+07 | 2.41e+08 | **1.87e+06** | 1.07e+08 | 2.12e+08 | 1.32e+06 | 8.74e+07 | 0 | 0 | 0 |
| F3 | 2.12e+04 | 1.92e+03 | 1.50e+04 | 3.42e+04 | **1.41e+04** | 3.14e+04 | 3.70e+04 | **1.50e+04** | 3.07e+04 | 1.28e+04 | 8.28e+03 | 1.05e+04 | 0 | 0 | 0 |
| F4 | 2.22e+02 | 2.98e+01 | 1.95e+02 | 3.67e+02 | **1.59e+02** | 2.95e+02 | 4.11e+02 | **1.54e+02** | 3.45e+02 | 1.43e+02 | 5.21e+01 | 1.31e+02 | 0 | 0 | 0 |
| F5 | 2.12e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.20e-02 | 3.92e-02 | 3.19e-02 | 0 | 0 | 0 |
| F6 | 2.12e+01 | 3.83e+01 | 1.93e+01 | 3.00e+01 | 4.46e+01 | 2.45e+01 | 2.99e+01 | 4.54e+01 | 2.49e+01 | 4.42e+00 | 3.53e+00 | 3.12e+00 | 0 | 0 | 0 |
| F7 | 9.33e+00 | 4.06e-03 | 6.44e+00 | 2.40e+01 | **4.41e-02** | 2.33e+01 | 2.60e+01 | **7.17e-02** | 2.20e+01 | 1.09e+01 | 7.73e-02 | 9.96e+00 | 0 | 0 | 0 |
| F8 | 1.42e+02 | 1.12e+02 | 1.10e+02 | 2.13e+02 | 2.02e+02 | 1.65e+02 | 2.69e+02 | 1.92e+02 | 1.67e+02 | 1.08e+02 | 3.93e+01 | 5.93e+01 | 0 | 0 | 0 |
| F9 | 1.88e+02 | 1.41e+02 | 1.01e+02 | 3.56e+02 | 2.51e+02 | 1.84e+02 | 3.52e+02 | 2.40e+02 | 2.04e+02 | 9.45e+01 | 5.20e+01 | 9.27e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.47e+04 | 8.86e+03 | 1.06e+04 | 2.89e+04 | **1.14e+04** | 1.50e+04 | 2.48e+04 | **1.13e+04** | 1.71e+04 | 6.00e+03 | 1.31e+03 | 6.77e+03 | 0 | 0 | 0 |
| F11 | 1.89e+04 | 1.19e+04 | 1.13e+04 | 3.11e+04 | 3.19e+04 | 1.58e+04 | 3.05e+04 | 3.07e+04 | 2.06e+04 | 3.25e+03 | 5.19e+03 | 8.20e+03 | 0 | 0 | 0 |
| F12 | 4.18e+00 | 4.01e+00 | 4.06e+00 | 4.43e+00 | 4.74e+00 | 4.48e+00 | 4.47e+00 | 4.69e+00 | 4.49e+00 | 2.45e-01 | 3.26e-01 | 1.92e-01 | 0 | 0 | 0 |
| F13 | 7.51e-01 | 5.52e-01 | 7.53e-01 | 8.95e-01 | **6.63e-01** | 8.41e-01 | 1.01e+00 | **6.82e-01** | 8.41e-01 | 4.80e-01 | 9.68e-02 | 7.38e-02 | 0 | 0 | 0 |
| F14 | 2.97e+01 | 2.54e-01 | 2.57e+01 | 5.41e+01 | **3.45e-01** | 4.60e+01 | 5.36e+01 | **1.32e+00** | 5.11e+01 | 1.46e+01 | 3.83e+00 | 1.67e+01 | 0 | 0 | 0 |
| F15 | 4.67e+02 | 3.14e+02 | 4.63e+02 | 3.18e+03 | **8.03e+02** | 3.98e+03 | 5.90e+03 | **1.08e+03** | 6.82e+03 | 6.32e+03 | 9.10e+02 | 7.22e+03 | 0 | 0 | 0 |
| F16 | 4.58e+01 | 4.49e+01 | 4.24e+01 | 4.66e+01 | 4.66e+01 | 4.63e+01 | 4.65e+01 | 4.66e+01 | 4.61e+01 | 4.55e-01 | 6.55e-01 | 1.17e+00 | 0 | 0 | 0 |
| F17 | 1.56e+07 | 1.16e+06 | 6.62e+06 | 2.92e+07 | **3.01e+06** | 1.58e+07 | 2.80e+07 | **3.06e+06** | 1.60e+07 | 8.68e+06 | 1.15e+06 | 6.10e+06 | 0 | 0 | 0 |
| F18 | 1.11e+07 | 1.94e+05 | 4.38e+05 | 2.40e+07 | **2.73e+05** | 7.68e+05 | 3.70e+07 | **2.67e+05** | 2.72e+06 | 3.80e+07 | 3.85e+04 | 3.92e+06 | 0 | 0 | 0 |
| F19 | 3.70e+04 | 1.31e+02 | 4.03e+02 | 1.88e+05 | **2.13e+02** | 2.25e+04 | 4.97e+05 | **6.66e+02** | 1.43e+05 | 7.77e+05 | 1.22e+03 | 3.01e+05 | 0 | 0 | 0 |
| F1 | 2.06e+08 | 3.65e+07 | 1.40e+08 | 4.13e+08 | **6.44e+07** | 2.62e+08 | 4.37e+08 | **7.06e+07** | 2.79e+08 | 1.43e+08 | 2.51e+07 | 1.08e+08 | 0 | 0 | 0 |
| F20 | 4.77e+05 | 2.02e+05 | 2.95e+05 | 3.11e+08 | **3.01e+05** | 3.66e+05 | 9.59e+08 | **2.95e+05** | 6.39e+05 | 1.35e+09 | 5.37e+04 | 7.34e+05 | 0 | 0 | 0 |
| F21 | 2.26e+07 | 1.65e+06 | 1.34e+07 | 4.40e+07 | **5.87e+06** | 3.40e+07 | 4.70e+07 | **7.96e+06** | 3.24e+07 | 1.91e+07 | 4.54e+06 | 1.29e+07 | 0 | 0 | 0 |
| F22 | 6.27e+03 | 3.95e+03 | 6.41e+03 | 9.24e+03 | **5.73e+03** | 8.35e+03 | 5.89e+05 | **5.74e+03** | 8.49e+03 | 2.12e+06 | 1.15e+03 | 1.13e+03 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.06e+02 | 2.00e+02 | **2.00e+02** | 2.16e+02 | 2.00e+02 | **2.00e+02** | 2.15e+02 | 2.00e+02 | 0 | 5.53e+00 | 0 | 0 | 0 | 0 |
| F24 | 2.01e+02 | 4.36e+02 | 2.00e+02 | 2.01e+02 | 4.76e+02 | 2.01e+02 | 2.02e+02 | 4.72e+02 | 2.01e+02 | 3.55e+00 | 1.90e+01 | 3.46e-01 | 0 | 0 | 0 |
| F25 | 2.05e+02 | 2.85e+02 | 2.00e+02 | 2.89e+02 | 3.19e+02 | 2.84e+02 | 2.87e+02 | 3.21e+02 | 2.74e+02 | 2.67e+01 | 2.38e+01 | 3.05e+01 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 2.02e+02 | 1.01e+02 | 2.09e+02 | 2.03e+02 | 2.02e+02 | 2.02e+02 | 2.03e+02 | 1.96e+02 | 2.83e+01 | 1.35e+00 | 2.64e+01 | 0 | 0 | 0 |
| F27 | 2.16e+03 | 3.03e+03 | 2.02e+03 | 2.47e+03 | 3.25e+03 | **2.19e+03** | 2.48e+03 | 3.28e+03 | **2.20e+03** | 2.15e+02 | 1.85e+02 | 1.04e+02 | 0 | 0 | 0 |
| F28 | 4.52e+03 | 3.78e+03 | 4.50e+03 | 7.00e+03 | 5.53e+03 | 6.17e+03 | 6.51e+03 | 5.50e+03 | 6.32e+03 | 1.48e+03 | 1.05e+03 | 1.67e+03 | 0 | 0 | 0 |
| F29 | 2.83e+08 | 7.70e+06 | 4.22e+08 | 7.66e+08 | **1.71e+07** | 9.37e+08 | 8.85e+08 | **2.66e+07** | 1.07e+09 | 5.06e+08 | 2.18e+07 | 5.19e+08 | 0 | 0 | 0 |
| F2 | 8.30e+09 | 1.01e+08 | 1.48e+10 | 1.91e+10 | **6.21e+08** | 2.06e+10 | 1.89e+10 | **1.20e+09** | 2.14e+10 | 7.90e+09 | 1.25e+09 | 4.53e+09 | 0 | 0 | 0 |
| F30 | 2.17e+09 | 1.04e+07 | 1.82e+09 | 5.21e+09 | **4.60e+07** | 3.10e+09 | 6.94e+09 | **5.86e+07** | 3.67e+09 | 3.77e+09 | 3.33e+07 | 1.57e+09 | 0 | 0 | 0 |
| F3 | 1.07e+05 | 2.75e+04 | 8.74e+04 | 1.45e+05 | **5.07e+04** | 1.26e+05 | 1.45e+05 | **4.89e+04** | 1.24e+05 | 1.99e+04 | 1.29e+04 | 1.76e+04 | 0 | 0 | 0 |
| F4 | 1.10e+03 | 4.34e+02 | 9.53e+02 | 1.60e+03 | **5.98e+02** | 1.35e+03 | 1.58e+03 | **5.93e+02** | 1.50e+03 | 4.13e+02 | 7.10e+01 | 5.32e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.33e-02 | 3.47e-02 | 2.51e-02 | 0 | 0 | 0 |
| F6 | 7.54e+01 | 1.03e+02 | 6.92e+01 | 8.34e+01 | 1.19e+02 | **7.89e+01** | 8.50e+01 | 1.17e+02 | **7.70e+01** | 6.91e+00 | 6.28e+00 | 5.18e+00 | 0 | 0 | 0 |
| F7 | 9.73e+01 | 1.56e+00 | 9.89e+01 | 1.68e+02 | **7.14e+00** | 1.92e+02 | 1.82e+02 | **1.04e+01** | 1.82e+02 | 5.02e+01 | 8.56e+00 | 4.58e+01 | 0 | 0 | 0 |
| F8 | 4.92e+02 | 4.15e+02 | 3.93e+02 | 5.79e+02 | 5.13e+02 | 4.38e+02 | 6.66e+02 | 5.24e+02 | 4.56e+02 | 1.78e+02 | 5.62e+01 | 6.03e+01 | 0 | 0 | 0 |
| F9 | 7.02e+02 | 5.82e+02 | 4.38e+02 | 7.42e+02 | 7.23e+02 | **5.18e+02** | 8.34e+02 | 7.17e+02 | **5.21e+02** | 1.71e+02 | 6.97e+01 | 5.13e+01 | 0 | 0 | 0 |

**Table A18. CEC2014, profile 1000 × 50.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 4.09e+01 | 1.91e+01 | 1.45e+02 | 4.17e+02 | 2.11e+02 | 2.67e+02 | 4.04e+02 | 2.31e+02 | 2.74e+02 | 2.56e+02 | 1.72e+02 | 1.37e+02 | 0 | 0 | 0 |
| F11 | 1.61e+02 | 4.25e+02 | 1.26e+02 | 9.50e+02 | 5.97e+02 | 3.80e+02 | 8.73e+02 | 7.07e+02 | 4.81e+02 | 3.72e+02 | 3.21e+02 | 3.24e+02 | 0 | 0 | 0 |
| F12 | 8.40e-01 | 7.42e-01 | 8.01e-01 | 1.25e+00 | 1.30e+00 | 1.29e+00 | 1.23e+00 | 1.27e+00 | 1.23e+00 | 2.04e-01 | 3.15e-01 | 2.45e-01 | 0 | 0 | 0 |
| F13 | 1.34e-01 | 7.45e-02 | 9.59e-02 | 2.43e-01 | 1.63e-01 | 1.74e-01 | 2.56e-01 | 2.11e-01 | 1.68e-01 | 6.84e-02 | 1.11e-01 | 4.38e-02 | 0 | 0 | 0 |
| F14 | 1.18e-01 | 1.87e-01 | 1.03e-01 | 2.74e-01 | 3.37e-01 | 1.94e-01 | 3.18e-01 | 3.33e-01 | 1.97e-01 | 1.91e-01 | 7.59e-02 | 6.65e-02 | 0 | 0 | 0 |
| F15 | 1.13e+00 | 6.50e-01 | 6.59e-01 | 2.45e+00 | 1.27e+00 | 1.71e+00 | 2.58e+00 | 1.52e+00 | 1.87e+00 | 1.09e+00 | 7.13e-01 | 7.88e-01 | 0 | 0 | 0 |
| F16 | 1.68e+00 | 1.65e+00 | 1.32e+00 | 2.57e+00 | 2.60e+00 | 2.41e+00 | 2.46e+00 | 2.55e+00 | 2.43e+00 | 4.10e-01 | 4.83e-01 | 5.07e-01 | 0 | 0 | 0 |
| F17 | 4.22e+03 | 1.64e+02 | 2.96e+03 | 8.97e+03 | **8.89e+02** | 9.33e+03 | 1.20e+04 | **1.24e+03** | 1.16e+04 | 7.99e+03 | 1.37e+03 | 7.80e+03 | 0 | 0 | 0 |
| F18 | 1.25e+04 | 8.16e+00 | 1.58e+04 | 2.66e+04 | **2.64e+02** | 2.57e+04 | 2.56e+04 | **3.27e+02** | 2.56e+04 | 8.08e+03 | 3.34e+02 | 6.58e+03 | 0 | 0 | 0 |
| F19 | 9.00e+00 | 1.38e+00 | 4.91e+00 | 1.50e+01 | 8.78e+00 | 1.18e+01 | 2.09e+01 | 2.21e+01 | 1.86e+01 | 2.37e+01 | 3.44e+01 | 2.45e+01 | 0 | 0 | 0 |
| F1 | 3.02e+05 | 1.72e+02 | 2.07e+05 | 5.42e+05 | **4.53e+03** | 8.97e+05 | 1.05e+06 | **5.38e+03** | 2.48e+06 | 1.02e+06 | 3.24e+03 | 2.77e+06 | 0 | 0 | 0 |
| F20 | 7.57e+03 | 2.62e+01 | 1.01e+04 | 2.21e+04 | **4.27e+03** | 2.15e+04 | 2.36e+04 | **5.83e+03** | 2.41e+04 | 1.24e+04 | 6.07e+03 | 1.27e+04 | 0 | 0 | 0 |
| F21 | 7.94e+02 | 2.12e+01 | 2.21e+03 | 6.32e+03 | **1.62e+02** | 6.04e+03 | 6.95e+03 | **2.08e+02** | 7.02e+03 | 5.92e+03 | 1.73e+02 | 3.74e+03 | 0 | 0 | 0 |
| F22 | 2.36e+01 | 2.02e+01 | 2.04e+01 | 2.42e+02 | 2.37e+02 | 3.24e+01 | 1.90e+02 | 1.67e+02 | 1.25e+02 | 1.86e+02 | 1.07e+02 | 1.12e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.02e+02 | 2.42e+02 | 2.14e+02 | 9.56e+00 | 0 | 2.06e+01 | 0 | 0 | 0 |
| F24 | 1.14e+02 | 1.15e+02 | 1.00e+02 | 1.27e+02 | 1.26e+02 | 1.14e+02 | 1.27e+02 | 1.28e+02 | 1.14e+02 | 9.85e+00 | 1.18e+01 | 7.49e+00 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 1.35e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 1.97e+02 | 2.01e+02 | 2.04e-01 | 1.71e+01 | 4.00e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.90e-02 | 1.08e-01 | 6.15e-02 | 0 | 0 | 0 |
| F27 | 3.22e+02 | 3.03e+02 | 3.12e+02 | 3.57e+02 | 4.00e+02 | 3.95e+02 | 3.66e+02 | 3.81e+02 | 3.64e+02 | 3.59e+01 | 3.68e+01 | 4.14e+01 | 0 | 0 | 0 |
| F28 | 3.70e+02 | 3.69e+02 | 3.69e+02 | 3.82e+02 | 3.83e+02 | 3.74e+02 | 4.10e+02 | 4.14e+02 | 4.07e+02 | 5.28e+01 | 6.52e+01 | 6.14e+01 | 0 | 0 | 0 |
| F29 | 4.50e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.30e+06 | 5.32e+06 | 5.66e+06 | 6.29e+05 | 1.12e+06 | 1.42e+06 | 0 | 0 | 0 |
| F2 | 9.41e+04 | 1.38e+00 | 6.39e+02 | 2.27e+05 | 8.07e+02 | 2.96e+03 | 2.24e+05 | 1.43e+03 | 5.20e+03 | 8.36e+04 | 1.78e+03 | 4.27e+03 | 0 | 0 | 0 |
| F30 | 6.80e+03 | 2.93e+03 | 4.21e+03 | 7.55e+04 | 8.56e+03 | 6.36e+04 | 9.63e+04 | 4.04e+05 | 1.32e+06 | 9.60e+04 | 9.89e+05 | 3.76e+06 | 0 | 0 | 0 |
| F3 | 2.26e+02 | 3.17e-01 | 7.87e+01 | 8.13e+02 | 1.85e+02 | 9.26e+02 | 8.04e+02 | 5.83e+02 | 1.09e+03 | 4.19e+02 | 7.13e+02 | 1.27e+03 | 0 | 0 | 0 |
| F4 | 1.93e+00 | 6.34e-03 | 7.01e+00 | 3.53e+01 | 3.48e+01 | 3.53e+01 | 3.11e+01 | 2.64e+01 | 3.34e+01 | 1.12e+01 | 1.45e+01 | 7.30e+00 | 0 | 0 | 0 |
| F5 | 2.02e+01 | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 7.51e-02 | 9.50e-02 | 7.80e-02 | 0 | 0 | 0 |
| F6 | 8.08e-01 | 2.27e-01 | 2.29e-01 | 1.58e+00 | 2.63e+00 | 1.84e+00 | 1.72e+00 | 2.69e+00 | 1.62e+00 | 7.59e-01 | 1.66e+00 | 8.84e-01 | 0 | 0 | 0 |
| F7 | 4.90e-01 | 2.71e-02 | 1.91e-01 | 9.92e-01 | **7.62e-02** | 7.92e-01 | 1.06e+00 | **9.66e-02** | 8.12e-01 | 3.43e-01 | 7.25e-02 | 3.40e-01 | 0 | 0 | 0 |
| F8 | 6.07e+00 | 4.97e+00 | 3.02e+00 | 1.86e+01 | 1.09e+01 | 7.97e+00 | 1.84e+01 | 1.21e+01 | 8.90e+00 | 7.67e+00 | 5.50e+00 | 4.36e+00 | 0 | 0 | 0 |
| F9 | 6.60e+00 | 3.98e+00 | 4.98e+00 | 2.04e+01 | 1.29e+01 | 1.19e+01 | 2.04e+01 | 1.29e+01 | 1.26e+01 | 7.83e+00 | 4.82e+00 | 7.85e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 3.88e+02 | 1.82e+02 | 2.43e+02 | 2.62e+03 | 8.78e+02 | 1.11e+03 | 2.46e+03 | 8.72e+02 | 1.06e+03 | 1.19e+03 | 3.59e+02 | 3.71e+02 | 0 | 0 | 0 |
| F11 | 9.46e+02 | 8.23e+02 | 8.11e+02 | 2.43e+03 | 1.40e+03 | 1.30e+03 | 2.40e+03 | 1.54e+03 | 1.57e+03 | 9.38e+02 | 6.10e+02 | 8.78e+02 | 0 | 0 | 0 |
| F12 | 1.44e+00 | 1.76e+00 | 1.43e+00 | 2.29e+00 | 2.32e+00 | 2.29e+00 | 2.21e+00 | 2.30e+00 | 2.22e+00 | 4.37e-01 | 3.64e-01 | 3.81e-01 | 0 | 0 | 0 |
| F13 | 1.89e-01 | 2.44e-01 | 1.59e-01 | 3.48e-01 | 4.17e-01 | 2.69e-01 | 3.45e-01 | 4.14e-01 | 2.61e-01 | 7.99e-02 | 1.18e-01 | 6.67e-02 | 0 | 0 | 0 |
| F14 | 2.61e-01 | 2.52e-01 | 2.08e-01 | 4.40e-01 | 3.67e-01 | 6.39e-01 | 5.69e-01 | 4.87e-01 | 5.76e-01 | 2.54e-01 | 2.53e-01 | 1.87e-01 | 0 | 0 | 0 |
| F15 | 7.49e+00 | 3.04e+00 | 2.42e+00 | 1.13e+01 | 6.83e+00 | 7.93e+00 | 1.14e+01 | 6.62e+00 | 7.09e+00 | 1.61e+00 | 2.43e+00 | 3.14e+00 | 0 | 0 | 0 |
| F16 | 6.38e+00 | 4.20e+00 | 5.51e+00 | 7.13e+00 | 6.54e+00 | 6.95e+00 | 7.02e+00 | 6.56e+00 | 6.88e+00 | 4.01e-01 | 1.00e+00 | 5.16e-01 | 0 | 0 | 0 |
| F17 | 4.08e+04 | 1.72e+04 | 3.69e+04 | 1.36e+05 | 5.34e+04 | 9.44e+04 | 1.43e+05 | 6.20e+04 | 1.21e+05 | 8.03e+04 | 3.63e+04 | 7.13e+04 | 0 | 0 | 0 |
| F18 | 5.65e+04 | 1.73e+04 | 4.46e+04 | 9.34e+04 | **3.78e+04** | 6.97e+04 | 9.86e+04 | **3.97e+04** | 6.97e+04 | 4.13e+04 | 1.20e+04 | 1.77e+04 | 0 | 0 | 0 |
| F19 | 2.06e+01 | 7.35e+00 | 1.48e+01 | 6.22e+01 | 1.41e+01 | 1.86e+01 | 1.79e+02 | 1.46e+01 | 3.95e+02 | 2.31e+02 | 4.63e+00 | 1.44e+03 | 0 | 0 | 0 |
| F1 | 1.31e+06 | 1.51e+04 | 7.89e+05 | 4.67e+06 | 4.94e+04 | 5.81e+06 | 5.69e+06 | 1.47e+06 | 6.36e+06 | 4.97e+06 | 5.45e+06 | 6.02e+06 | 0 | 0 | 0 |
| F20 | 4.02e+04 | 9.51e+01 | 5.28e+04 | 1.18e+05 | **1.12e+03** | 1.04e+05 | 1.29e+05 | **2.61e+03** | 1.04e+05 | 5.50e+04 | 3.49e+03 | 3.23e+04 | 0 | 0 | 0 |
| F21 | 4.93e+04 | 9.33e+02 | 2.85e+04 | 7.33e+05 | **6.25e+03** | 4.01e+05 | 9.65e+05 | **7.05e+03** | 6.35e+05 | 1.06e+06 | 5.75e+03 | 9.25e+05 | 0 | 0 | 0 |
| F22 | 3.20e+02 | 2.40e+01 | 1.62e+02 | 1.63e+03 | **3.50e+01** | 6.26e+02 | 1.97e+03 | **1.44e+02** | 1.19e+03 | 1.64e+03 | 2.10e+02 | 1.14e+03 | 0 | 0 | 0 |
| F23 | 1.93e+02 | 1.93e+02 | 1.93e+02 | 2.22e+02 | **1.93e+02** | 2.22e+02 | 2.13e+02 | **2.01e+02** | 2.11e+02 | 1.38e+01 | 1.32e+01 | 1.41e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.13e+02 | 2.00e+02 | 2.00e+02 | 2.25e+02 | 2.00e+02 | 2.00e+02 | 2.22e+02 | 2.00e+02 | 5.18e-03 | 5.55e+00 | 8.04e-03 | 0 | 0 | 0 |
| F25 | 2.03e+02 | 2.03e+02 | 2.03e+02 | 2.04e+02 | 2.07e+02 | 2.04e+02 | 2.04e+02 | 2.07e+02 | 2.04e+02 | 3.89e-01 | 2.42e+00 | 6.34e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.31e-01 | 1.50e-01 | 6.27e-02 | 0 | 0 | 0 |
| F27 | 3.52e+02 | 3.43e+02 | 3.37e+02 | 3.88e+02 | 5.11e+02 | 3.88e+02 | 4.02e+02 | 5.04e+02 | 3.83e+02 | 3.60e+01 | 7.75e+01 | 3.88e+01 | 0 | 0 | 0 |
| F28 | 6.16e+02 | 6.73e+02 | 6.83e+02 | 7.82e+02 | 8.65e+02 | 8.17e+02 | 8.88e+02 | 8.49e+02 | 8.44e+02 | 2.11e+02 | 1.22e+02 | 1.45e+02 | 0 | 0 | 0 |
| F29 | 6.22e+03 | 2.47e+03 | 2.31e+03 | 1.74e+04 | 4.54e+03 | 6.93e+03 | 1.26e+05 | 7.20e+03 | 9.22e+03 | 2.55e+05 | 5.41e+03 | 6.24e+03 | 0 | 0 | 0 |
| F2 | 8.21e+06 | 0 | 1.36e+07 | 8.04e+07 | **0** | 4.89e+07 | 1.05e+08 | **0** | 5.96e+07 | 7.30e+07 | 0 | 3.47e+07 | 0 | 100 | 0 |
| F30 | 4.37e+04 | 1.30e+04 | 2.88e+04 | 2.37e+05 | **2.63e+04** | 2.11e+05 | 8.28e+05 | **3.05e+04** | 5.19e+05 | 1.47e+06 | 1.72e+04 | 9.92e+05 | 0 | 0 | 0 |
| F3 | 9.17e+02 | 4.10e+01 | 9.34e+02 | 4.27e+03 | 6.40e+02 | 5.72e+03 | 3.78e+03 | 1.86e+03 | 5.33e+03 | 1.80e+03 | 2.18e+03 | 3.15e+03 | 0 | 0 | 0 |
| F4 | 3.69e+01 | 7.57e-02 | 3.14e+01 | 5.20e+01 | **1.34e+01** | 5.35e+01 | 7.58e+01 | **1.17e+01** | 5.68e+01 | 7.99e+01 | 1.64e+01 | 2.29e+01 | 0 | 0 | 0 |
| F5 | 2.06e+01 | 2.03e+01 | 2.07e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 7.20e-02 | 1.27e-01 | 5.76e-02 | 0 | 0 | 0 |
| F6 | 3.00e+00 | 4.86e+00 | 1.61e+00 | 5.10e+00 | 7.46e+00 | 3.90e+00 | 5.00e+00 | 7.79e+00 | 3.87e+00 | 1.59e+00 | 2.19e+00 | 1.18e+00 | 0 | 0 | 0 |
| F7 | 1.43e+00 | 0 | 9.49e-01 | 2.48e+00 | **3.92e-02** | 1.53e+00 | 2.61e+00 | **4.42e-02** | 2.30e+00 | 9.03e-01 | 4.01e-02 | 1.65e+00 | 0 | 7 | 0 |
| F8 | 1.67e+01 | 2.19e+01 | 1.42e+01 | 4.62e+01 | 3.68e+01 | 3.13e+01 | 5.82e+01 | 4.10e+01 | 3.78e+01 | 3.02e+01 | 1.46e+01 | 1.82e+01 | 0 | 0 | 0 |
| F9 | 2.15e+01 | 2.59e+01 | 1.56e+01 | 9.85e+01 | 3.88e+01 | 2.85e+01 | 8.71e+01 | 4.12e+01 | 2.93e+01 | 3.21e+01 | 1.30e+01 | 9.92e+00 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.32e+03 | 1.02e+03 | 1.20e+03 | 5.24e+03 | 2.08e+03 | 2.02e+03 | 4.18e+03 | 2.15e+03 | 2.62e+03 | 2.06e+03 | 6.50e+02 | 1.45e+03 | 0 | 0 | 0 |
| F11 | 3.87e+03 | 3.52e+03 | 1.33e+03 | 7.07e+03 | 7.12e+03 | 3.88e+03 | 6.75e+03 | 6.79e+03 | 4.32e+03 | 1.12e+03 | 1.34e+03 | 1.91e+03 | 0 | 0 | 0 |
| F12 | 1.89e+00 | 2.04e+00 | 2.27e+00 | 2.88e+00 | 2.87e+00 | 3.17e+00 | 2.75e+00 | 2.86e+00 | 3.05e+00 | 3.99e-01 | 3.44e-01 | 3.91e-01 | 0 | 0 | 0 |
| F13 | 3.44e-01 | 2.44e-01 | 3.27e-01 | 6.87e-01 | 3.94e-01 | 4.52e-01 | 6.33e-01 | 4.16e-01 | 4.55e-01 | 1.43e-01 | 1.15e-01 | 8.60e-02 | 0 | 0 | 0 |
| F14 | 3.24e-01 | 2.06e-01 | 1.94e-01 | 1.02e+00 | 2.78e-01 | 3.22e-01 | 8.56e-01 | 3.46e-01 | 4.99e-01 | 3.81e-01 | 2.11e-01 | 3.96e-01 | 0 | 0 | 0 |
| F15 | 1.66e+01 | 9.99e+00 | 5.18e+00 | 2.13e+01 | 1.86e+01 | 2.04e+01 | 2.27e+01 | 2.39e+01 | 2.32e+01 | 7.81e+00 | 1.86e+01 | 1.40e+01 | 0 | 0 | 0 |
| F16 | 1.18e+01 | 1.04e+01 | 1.12e+01 | 1.24e+01 | 1.18e+01 | 1.19e+01 | 1.23e+01 | 1.18e+01 | 1.19e+01 | 3.01e-01 | 7.57e-01 | 4.70e-01 | 0 | 0 | 0 |
| F17 | 1.76e+05 | 2.15e+04 | 9.74e+04 | 6.35e+05 | **4.98e+04** | 2.47e+05 | 6.76e+05 | **6.73e+04** | 4.17e+05 | 4.02e+05 | 5.41e+04 | 3.06e+05 | 0 | 0 | 0 |
| F18 | 1.32e+05 | 4.17e+04 | 5.72e+04 | 1.93e+05 | 5.87e+04 | 9.24e+04 | 2.39e+05 | 6.72e+04 | 1.49e+05 | 1.15e+05 | 2.48e+04 | 2.36e+05 | 0 | 0 | 0 |
| F19 | 4.95e+02 | 2.29e+01 | 3.31e+01 | 1.83e+03 | **2.58e+01** | 8.31e+02 | 8.00e+03 | **9.94e+01** | 2.09e+03 | 1.21e+04 | 1.59e+02 | 3.25e+03 | 0 | 0 | 0 |
| F1 | 9.67e+06 | 2.04e+05 | 1.58e+06 | 3.26e+07 | **7.95e+05** | 3.34e+07 | 3.53e+07 | **1.06e+06** | 3.66e+07 | 1.52e+07 | 7.24e+05 | 2.21e+07 | 0 | 0 | 0 |
| F20 | 7.29e+04 | 1.30e+04 | 6.19e+04 | 1.30e+05 | **4.78e+04** | 1.25e+05 | 1.33e+05 | **5.67e+04** | 1.30e+05 | 4.50e+04 | 3.54e+04 | 5.79e+04 | 0 | 0 | 0 |
| F21 | 1.28e+05 | 4.82e+03 | 5.53e+04 | 3.91e+05 | **1.68e+04** | 2.25e+05 | 9.77e+05 | **1.72e+04** | 4.45e+05 | 1.30e+06 | 9.22e+03 | 5.20e+05 | 0 | 0 | 0 |
| F22 | 1.65e+03 | 9.44e+01 | 1.70e+03 | 3.74e+03 | **7.34e+02** | 2.58e+03 | 3.91e+03 | **6.37e+02** | 2.74e+03 | 1.35e+03 | 3.22e+02 | 7.84e+02 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.24e+02 | **2.23e+02** | 2.27e+02 | 2.25e+02 | **2.23e+02** | 2.30e+02 | 2.57e+00 | 0 | 6.64e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.28e+02 | 2.00e+02 | 2.00e+02 | 2.44e+02 | 2.00e+02 | 2.00e+02 | 2.45e+02 | 2.00e+02 | 1.80e-02 | 9.29e+00 | 1.42e-02 | 0 | 0 | 0 |
| F25 | 2.09e+02 | 2.09e+02 | 2.07e+02 | 2.12e+02 | 2.24e+02 | 2.13e+02 | 2.12e+02 | 2.23e+02 | 2.14e+02 | 2.29e+00 | 8.21e+00 | 4.27e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.01e+02 | 1.01e+02 | 1.34e+02 | 1.51e+02 | 1.42e+02 | 4.87e+01 | 7.53e+01 | 6.72e+01 | 0 | 0 | 0 |
| F27 | 5.76e+02 | 4.15e+02 | 4.95e+02 | 6.83e+02 | 9.02e+02 | 5.94e+02 | 6.80e+02 | 8.64e+02 | 5.93e+02 | 6.02e+01 | 1.47e+02 | 7.48e+01 | 0 | 0 | 0 |
| F28 | 8.63e+02 | 9.07e+02 | 8.66e+02 | 9.81e+02 | 1.02e+03 | 9.85e+02 | 1.03e+03 | 1.10e+03 | 1.00e+03 | 1.36e+02 | 2.59e+02 | 8.41e+01 | 0 | 0 | 0 |
| F29 | 8.62e+04 | 3.95e+03 | 4.87e+03 | 2.50e+06 | **6.35e+03** | 2.06e+05 | 5.26e+06 | **9.18e+03** | 1.73e+06 | 7.06e+06 | 4.92e+03 | 3.80e+06 | 0 | 0 | 0 |
| F2 | 8.50e+07 | 9.18e-02 | 9.84e+07 | 3.50e+08 | **4.25e+01** | 4.77e+08 | 8.73e+08 | **2.83e+02** | 7.03e+08 | 8.93e+08 | 4.48e+02 | 6.01e+08 | 0 | 0 | 0 |
| F30 | 2.62e+06 | 1.28e+04 | 1.25e+06 | 3.21e+07 | **3.49e+04** | 2.89e+07 | 3.27e+07 | **4.12e+04** | 3.56e+07 | 2.62e+07 | 3.07e+04 | 2.95e+07 | 0 | 0 | 0 |
| F3 | 5.93e+03 | 1.51e+01 | 6.60e+03 | 1.23e+04 | **2.56e+02** | 1.38e+04 | 1.30e+04 | **2.02e+03** | 1.45e+04 | 4.34e+03 | 6.06e+03 | 4.76e+03 | 0 | 0 | 0 |
| F4 | 1.23e+02 | 3.53e-01 | 1.49e+02 | 1.92e+02 | **7.76e+01** | 1.73e+02 | 1.95e+02 | **9.17e+01** | 1.87e+02 | 4.08e+01 | 5.19e+01 | 4.08e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.08e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 5.14e-02 | 6.33e-02 | 4.62e-02 | 0 | 0 | 0 |
| F6 | 1.08e+01 | 1.57e+01 | 6.60e+00 | 1.40e+01 | 2.52e+01 | 1.05e+01 | 1.40e+01 | 2.36e+01 | 1.05e+01 | 2.52e+00 | 3.73e+00 | 2.61e+00 | 0 | 0 | 0 |
| F7 | 1.92e+00 | 0 | 1.56e+00 | 3.78e+00 | **3.19e-02** | 4.75e+00 | 6.83e+00 | **5.72e-01** | 6.01e+00 | 6.64e+00 | 2.03e+00 | 3.36e+00 | 0 | 13 | 0 |
| F8 | 5.70e+01 | 4.88e+01 | 5.49e+01 | 1.54e+02 | 8.06e+01 | 6.88e+01 | 1.44e+02 | 8.21e+01 | 7.42e+01 | 4.92e+01 | 2.54e+01 | 2.92e+01 | 0 | 0 | 0 |
| F9 | 9.80e+01 | 7.26e+01 | 4.41e+01 | 2.10e+02 | 1.15e+02 | 7.44e+01 | 1.99e+02 | 1.19e+02 | 8.57e+01 | 4.29e+01 | 3.36e+01 | 3.98e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 4.69e+03 | 3.39e+03 | 3.95e+03 | 1.12e+04 | 4.79e+03 | 5.57e+03 | 9.90e+03 | 5.96e+03 | 5.81e+03 | 3.00e+03 | 3.35e+03 | 2.21e+03 | 0 | 0 | 0 |
| F11 | 1.28e+04 | 4.96e+03 | 5.24e+03 | 1.39e+04 | 1.30e+04 | 1.27e+04 | 1.38e+04 | 1.08e+04 | 1.03e+04 | 4.62e+02 | 3.92e+03 | 3.88e+03 | 0 | 0 | 0 |
| F12 | 3.56e+00 | 3.13e+00 | 3.32e+00 | 4.09e+00 | 3.81e+00 | 4.17e+00 | 4.04e+00 | 3.82e+00 | 4.06e+00 | 3.45e-01 | 3.25e-01 | 3.54e-01 | 0 | 0 | 0 |
| F13 | 7.40e-01 | 3.56e-01 | 5.19e-01 | 8.69e-01 | 6.18e-01 | 6.44e-01 | 8.96e-01 | 6.23e-01 | 6.88e-01 | 9.80e-02 | 1.28e-01 | 1.20e-01 | 0 | 0 | 0 |
| F14 | 3.64e-01 | 2.92e-01 | 3.53e-01 | 1.20e+00 | **3.38e-01** | 1.10e+00 | 2.70e+00 | **3.35e-01** | 2.15e+00 | 3.74e+00 | 3.56e-02 | 3.55e+00 | 0 | 0 | 0 |
| F15 | 5.92e+01 | 3.36e+01 | 3.42e+01 | 1.15e+02 | 1.28e+02 | 2.60e+02 | 3.10e+02 | 1.39e+02 | 3.32e+02 | 4.76e+02 | 1.07e+02 | 2.86e+02 | 0 | 0 | 0 |
| F16 | 2.16e+01 | 1.97e+01 | 1.97e+01 | 2.18e+01 | 2.19e+01 | 2.15e+01 | 2.19e+01 | 2.17e+01 | 2.14e+01 | 2.50e-01 | 7.43e-01 | 6.00e-01 | 0 | 0 | 0 |
| F17 | 2.25e+06 | 1.17e+05 | 9.00e+05 | 4.42e+06 | **2.15e+05** | 1.95e+06 | 4.55e+06 | **2.46e+05** | 2.70e+06 | 1.34e+06 | 1.08e+05 | 2.07e+06 | 0 | 0 | 0 |
| F18 | 5.86e+05 | 9.79e+04 | 1.22e+05 | 1.35e+06 | **1.40e+05** | 1.84e+05 | 2.96e+06 | **1.37e+05** | 1.97e+05 | 3.15e+06 | 2.63e+04 | 5.57e+04 | 0 | 0 | 0 |
| F19 | 3.45e+03 | 4.12e+01 | 5.47e+01 | 1.95e+04 | **6.41e+01** | 4.11e+02 | 5.43e+04 | **1.22e+02** | 1.51e+04 | 7.79e+04 | 1.28e+02 | 5.25e+04 | 0 | 0 | 0 |
| F1 | 3.18e+07 | 1.76e+06 | 2.67e+07 | 7.47e+07 | **3.90e+06** | 5.97e+07 | 8.34e+07 | **5.71e+06** | 6.43e+07 | 5.33e+07 | 5.41e+06 | 3.75e+07 | 0 | 0 | 0 |
| F20 | 1.60e+05 | 3.08e+04 | 1.81e+05 | 2.99e+05 | **7.55e+04** | 2.63e+05 | 4.32e+07 | **7.28e+04** | 9.43e+05 | 1.59e+08 | 2.76e+04 | 2.42e+06 | 0 | 0 | 0 |
| F21 | 1.07e+06 | 3.78e+04 | 9.13e+05 | 3.90e+06 | **2.14e+05** | 1.98e+06 | 6.16e+06 | **2.73e+05** | 3.50e+06 | 5.46e+06 | 2.45e+05 | 3.85e+06 | 0 | 0 | 0 |
| F22 | 3.47e+03 | 7.40e+02 | 3.27e+03 | 5.74e+03 | **2.65e+03** | 4.42e+03 | 5.45e+03 | **2.35e+03** | 3.02e+04 | 1.29e+03 | 9.92e+02 | 1.00e+05 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 1.44e-01 | 2.86e-04 | 1.81e-01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 3.04e+02 | 2.00e+02 | 2.00e+02 | 3.11e+02 | 2.00e+02 | 2.00e+02 | 3.12e+02 | 2.00e+02 | 3.51e-02 | 8.48e+00 | 2.51e-02 | 0 | 0 | 0 |
| F25 | 2.24e+02 | 2.20e+02 | 2.24e+02 | 2.30e+02 | 2.56e+02 | 2.34e+02 | 2.32e+02 | 2.56e+02 | 2.32e+02 | 5.48e+00 | 1.74e+01 | 4.82e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.01e+02 | 2.02e+02 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 1.87e+02 | 1.91e+02 | 5.83e+01 | 3.51e+01 | 6.25e+01 | 0 | 0 | 0 |
| F27 | 9.70e+02 | 4.31e+02 | 7.49e+02 | 1.08e+03 | 1.58e+03 | 9.91e+02 | 1.08e+03 | 1.49e+03 | 9.56e+02 | 7.36e+01 | 3.04e+02 | 1.11e+02 | 0 | 0 | 0 |
| F28 | 1.58e+03 | 1.46e+03 | 1.61e+03 | 1.83e+03 | 1.88e+03 | 1.89e+03 | 2.03e+03 | 2.18e+03 | 2.10e+03 | 4.66e+02 | 6.69e+02 | 5.93e+02 | 0 | 0 | 0 |
| F29 | 2.26e+06 | 2.12e+04 | 2.37e+05 | 2.15e+07 | **4.07e+04** | 1.29e+07 | 3.19e+07 | **5.65e+04** | 1.83e+07 | 3.77e+07 | 4.65e+04 | 1.98e+07 | 0 | 0 | 0 |
| F2 | 1.74e+09 | 1.16e+02 | 9.44e+08 | 2.88e+09 | **2.12e+03** | 3.16e+09 | 3.94e+09 | **6.68e+03** | 3.24e+09 | 2.50e+09 | 9.01e+03 | 1.46e+09 | 0 | 0 | 0 |
| F30 | 5.38e+07 | 2.34e+05 | 1.93e+07 | 1.64e+08 | **5.46e+05** | 1.44e+08 | 1.92e+08 | **7.14e+05** | 1.35e+08 | 1.12e+08 | 4.43e+05 | 8.11e+07 | 0 | 0 | 0 |
| F3 | 2.13e+04 | 3.01e+03 | 2.20e+04 | 4.22e+04 | **1.51e+04** | 3.64e+04 | 3.98e+04 | **1.71e+04** | 3.76e+04 | 1.23e+04 | 1.00e+04 | 1.03e+04 | 0 | 0 | 0 |
| F4 | 2.44e+02 | 7.18e+01 | 2.07e+02 | 4.17e+02 | **1.19e+02** | 4.95e+02 | 4.47e+02 | **1.28e+02** | 4.46e+02 | 1.34e+02 | 5.01e+01 | 1.82e+02 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.12e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 5.13e-02 | 2.92e-02 | 3.16e-02 | 0 | 0 | 0 |
| F6 | 2.40e+01 | 4.29e+01 | 2.33e+01 | 3.09e+01 | 4.86e+01 | 2.68e+01 | 3.08e+01 | 4.87e+01 | 2.70e+01 | 3.71e+00 | 3.17e+00 | 2.79e+00 | 0 | 0 | 0 |
| F7 | 1.30e+01 | 1.72e-05 | 1.06e+01 | 2.92e+01 | **1.06e-01** | 4.21e+01 | 3.24e+01 | **2.35e-01** | 4.70e+01 | 1.17e+01 | 3.37e-01 | 3.05e+01 | 0 | 0 | 0 |
| F8 | 1.48e+02 | 1.64e+02 | 1.16e+02 | 2.05e+02 | 2.16e+02 | 1.53e+02 | 2.84e+02 | 2.23e+02 | 1.54e+02 | 1.22e+02 | 3.94e+01 | 2.70e+01 | 0 | 0 | 0 |
| F9 | 2.14e+02 | 2.33e+02 | 1.55e+02 | 2.49e+02 | 2.86e+02 | 1.92e+02 | 3.20e+02 | 3.00e+02 | 2.41e+02 | 1.05e+02 | 5.16e+01 | 1.24e+02 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.61e+04 | 1.01e+04 | 1.26e+04 | 2.73e+04 | **1.22e+04** | 1.38e+04 | 2.48e+04 | **1.21e+04** | 1.41e+04 | 5.68e+03 | 1.40e+03 | 1.51e+03 | 0 | 0 | 0 |
| F11 | 1.93e+04 | 1.43e+04 | 1.11e+04 | 3.10e+04 | 3.22e+04 | **1.48e+04** | 2.92e+04 | 2.82e+04 | **1.92e+04** | 4.20e+03 | 6.74e+03 | 7.74e+03 | 0 | 0 | 0 |
| F12 | 4.06e+00 | 4.28e+00 | 3.76e+00 | 4.82e+00 | 4.51e+00 | 4.52e+00 | 4.66e+00 | 4.55e+00 | 4.54e+00 | 2.97e-01 | 2.08e-01 | 4.00e-01 | 0 | 0 | 0 |
| F13 | 8.24e-01 | 4.81e-01 | 7.60e-01 | 9.51e-01 | **5.90e-01** | 9.03e-01 | 9.49e-01 | **6.27e-01** | 1.22e+00 | 8.18e-02 | 9.51e-02 | 7.56e-01 | 0 | 0 | 0 |
| F14 | 3.54e+01 | 2.41e-01 | 4.37e+01 | 6.37e+01 | **3.15e-01** | 6.88e+01 | 6.40e+01 | **3.21e-01** | 7.03e+01 | 1.47e+01 | 4.84e-02 | 1.54e+01 | 0 | 0 | 0 |
| F15 | 1.59e+03 | 5.39e+02 | 1.77e+03 | 6.53e+03 | **1.05e+03** | 7.54e+03 | 8.42e+03 | **1.73e+03** | 7.64e+03 | 6.57e+03 | 1.20e+03 | 6.83e+03 | 0 | 0 | 0 |
| F16 | 4.58e+01 | 4.57e+01 | 4.53e+01 | 4.67e+01 | 4.66e+01 | 4.63e+01 | 4.66e+01 | 4.66e+01 | 4.64e+01 | 4.10e-01 | 4.61e-01 | 5.24e-01 | 0 | 0 | 0 |
| F17 | 9.81e+06 | 1.03e+06 | 7.19e+06 | 2.12e+07 | **1.64e+06** | 1.60e+07 | 2.64e+07 | **1.73e+06** | 1.49e+07 | 1.28e+07 | 5.65e+05 | 6.14e+06 | 0 | 0 | 0 |
| F18 | 1.28e+07 | 2.42e+05 | 4.01e+05 | 2.88e+07 | **2.94e+05** | 1.12e+06 | 3.20e+07 | **2.90e+05** | 4.39e+06 | 1.30e+07 | 3.24e+04 | 8.16e+06 | 0 | 0 | 0 |
| F19 | 2.65e+03 | 1.17e+02 | 1.37e+03 | 1.94e+05 | **2.05e+02** | 3.34e+04 | 5.81e+05 | **2.28e+02** | 1.14e+05 | 1.01e+06 | 8.21e+01 | 1.54e+05 | 0 | 0 | 0 |
| F1 | 2.45e+08 | 2.61e+07 | 1.34e+08 | 4.02e+08 | **6.12e+07** | 3.21e+08 | 3.85e+08 | **7.01e+07** | 3.01e+08 | 1.22e+08 | 5.46e+07 | 8.58e+07 | 0 | 0 | 0 |
| F20 | 1.79e+06 | 2.24e+05 | 3.11e+05 | 3.61e+08 | **2.96e+05** | 7.10e+05 | 5.67e+08 | **3.01e+05** | 1.24e+08 | 5.43e+08 | 4.69e+04 | 3.14e+08 | 0 | 0 | 0 |
| F21 | 3.05e+07 | 3.06e+06 | 1.31e+07 | 3.86e+07 | **5.47e+06** | 3.28e+07 | 4.45e+07 | **6.26e+06** | 3.36e+07 | 1.35e+07 | 2.46e+06 | 1.09e+07 | 0 | 0 | 0 |
| F22 | 4.42e+03 | 3.90e+03 | 5.92e+03 | 8.83e+03 | **6.85e+03** | 8.19e+03 | 4.24e+06 | **6.23e+03** | 8.34e+03 | 1.63e+07 | 1.21e+03 | 1.58e+03 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.01e+02 | 2.00e+02 | **2.00e+02** | 2.08e+02 | 2.00e+02 | **2.00e+02** | 2.10e+02 | 2.00e+02 | 0 | 7.72e+00 | 0 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 4.51e+02 | 2.00e+02 | 2.00e+02 | 4.77e+02 | 2.00e+02 | 2.00e+02 | 4.79e+02 | 2.00e+02 | 1.36e-01 | 1.76e+01 | 6.21e-02 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.74e+02 | 2.00e+02 | 2.95e+02 | 3.33e+02 | 2.85e+02 | 2.79e+02 | 3.29e+02 | 2.77e+02 | 4.01e+01 | 2.72e+01 | 3.19e+01 | 0 | 0 | 0 |
| F26 | 2.02e+02 | 2.01e+02 | 2.00e+02 | 2.06e+02 | 2.03e+02 | **2.01e+02** | 2.08e+02 | 2.03e+02 | **2.01e+02** | 3.58e+00 | 9.69e-01 | 8.94e-01 | 0 | 0 | 0 |
| F27 | 2.24e+03 | 3.19e+03 | 2.02e+03 | 2.48e+03 | 3.52e+03 | **2.31e+03** | 2.47e+03 | 3.48e+03 | **2.31e+03** | 1.35e+02 | 1.61e+02 | 1.12e+02 | 0 | 0 | 0 |
| F28 | 4.83e+03 | 3.37e+03 | 4.31e+03 | 7.09e+03 | 6.07e+03 | 6.07e+03 | 6.75e+03 | 5.78e+03 | 6.62e+03 | 1.30e+03 | 1.60e+03 | 1.74e+03 | 0 | 0 | 0 |
| F29 | 4.32e+08 | 2.12e+06 | 1.88e+08 | 1.03e+09 | **8.93e+06** | 5.71e+08 | 9.54e+08 | **1.89e+07** | 7.43e+08 | 3.69e+08 | 3.11e+07 | 4.49e+08 | 0 | 0 | 0 |
| F2 | 1.20e+10 | 1.69e+07 | 1.12e+10 | 2.23e+10 | **7.01e+08** | 2.57e+10 | 2.33e+10 | **1.27e+09** | 2.46e+10 | 7.90e+09 | 1.71e+09 | 8.60e+09 | 0 | 0 | 0 |
| F30 | 3.10e+09 | 5.09e+06 | 9.66e+08 | 5.25e+09 | **2.03e+07** | 2.51e+09 | 6.53e+09 | **2.12e+07** | 2.99e+09 | 3.15e+09 | 1.06e+07 | 1.56e+09 | 0 | 0 | 0 |
| F3 | 1.17e+05 | 2.73e+04 | 9.67e+04 | 1.41e+05 | **4.60e+04** | 1.29e+05 | 1.41e+05 | **4.99e+04** | 1.26e+05 | 1.58e+04 | 1.85e+04 | 1.57e+04 | 0 | 0 | 0 |
| F4 | 1.18e+03 | 4.45e+02 | 1.28e+03 | 2.12e+03 | **5.20e+02** | 2.12e+03 | 2.01e+03 | **5.58e+02** | 2.17e+03 | 4.47e+02 | 9.33e+01 | 7.27e+02 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.80e-02 | 2.23e-02 | 2.28e-02 | 0 | 0 | 0 |
| F6 | 7.56e+01 | 1.08e+02 | 7.06e+01 | 8.68e+01 | 1.25e+02 | **7.59e+01** | 8.66e+01 | 1.24e+02 | **7.73e+01** | 5.46e+00 | 7.89e+00 | 5.60e+00 | 0 | 0 | 0 |
| F7 | 1.24e+02 | 1.60e+00 | 9.52e+01 | 2.00e+02 | **4.39e+00** | 2.13e+02 | 2.22e+02 | **6.84e+00** | 2.05e+02 | 7.72e+01 | 6.25e+00 | 5.30e+01 | 0 | 0 | 0 |
| F8 | 4.71e+02 | 3.97e+02 | 4.04e+02 | 5.79e+02 | 5.74e+02 | 4.74e+02 | 6.48e+02 | 5.87e+02 | 4.98e+02 | 1.72e+02 | 8.46e+01 | 1.17e+02 | 0 | 0 | 0 |
| F9 | 6.51e+02 | 6.47e+02 | 4.41e+02 | 7.54e+02 | 7.72e+02 | **5.42e+02** | 8.53e+02 | 7.86e+02 | **5.64e+02** | 1.94e+02 | 8.80e+01 | 1.49e+02 | 0 | 0 | 0 |

**Table A19. CEC2014, profile 2000 × 25.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 7.28e+01 | 5.07e+01 | 5.57e+01 | 5.59e+02 | 2.84e+02 | 2.67e+02 | 5.18e+02 | 3.22e+02 | 2.83e+02 | 2.88e+02 | 2.42e+02 | 1.82e+02 | 0 | 0 | 0 |
| F11 | 8.54e+01 | 3.51e+01 | 4.39e+01 | 5.36e+02 | 5.68e+02 | 3.51e+02 | 6.51e+02 | 6.19e+02 | 5.08e+02 | 5.21e+02 | 4.01e+02 | 4.36e+02 | 0 | 0 | 0 |
| F12 | 8.12e-01 | 1.25e-01 | 4.09e-01 | 1.28e+00 | 1.06e+00 | 1.32e+00 | 1.23e+00 | 9.54e-01 | 1.24e+00 | 2.14e-01 | 4.10e-01 | 2.98e-01 | 0 | 0 | 0 |
| F13 | 1.32e-01 | 1.00e-01 | 7.78e-02 | 2.46e-01 | 1.75e-01 | 1.73e-01 | 2.40e-01 | 2.31e-01 | 1.64e-01 | 7.86e-02 | 1.39e-01 | 5.36e-02 | 0 | 0 | 0 |
| F14 | 1.75e-01 | 1.45e-01 | 1.02e-01 | 3.13e-01 | 3.80e-01 | 2.32e-01 | 4.05e-01 | 4.37e-01 | 2.91e-01 | 2.12e-01 | 2.22e-01 | 1.93e-01 | 0 | 0 | 0 |
| F15 | 1.90e+00 | 6.88e-01 | 5.50e-01 | 2.94e+00 | 1.08e+00 | 2.22e+00 | 2.98e+00 | 1.69e+00 | 2.17e+00 | 5.53e-01 | 2.02e+00 | 7.47e-01 | 0 | 0 | 0 |
| F16 | 1.53e+00 | 1.95e+00 | 1.69e+00 | 2.42e+00 | 2.93e+00 | 2.32e+00 | 2.42e+00 | 2.79e+00 | 2.35e+00 | 4.46e-01 | 5.57e-01 | 3.87e-01 | 0 | 0 | 0 |
| F17 | 1.68e+03 | 2.87e+02 | 5.60e+03 | 1.03e+04 | **8.71e+02** | 1.27e+04 | 1.40e+04 | **1.62e+03** | 1.64e+04 | 1.01e+04 | 1.80e+03 | 1.04e+04 | 0 | 0 | 0 |
| F18 | 1.99e+04 | 1.05e+01 | 1.27e+04 | 3.08e+04 | **2.61e+02** | 2.38e+04 | 3.02e+04 | **7.48e+02** | 2.57e+04 | 7.84e+03 | 8.78e+02 | 1.08e+04 | 0 | 0 | 0 |
| F19 | 5.12e+00 | 2.74e+00 | 5.29e+00 | 1.43e+01 | 9.68e+00 | 9.41e+00 | 1.98e+01 | 1.26e+01 | 1.07e+01 | 2.38e+01 | 9.46e+00 | 4.48e+00 | 0 | 0 | 0 |
| F1 | 2.35e+05 | 2.02e+03 | 2.21e+05 | 1.36e+06 | **6.03e+03** | 6.43e+05 | 1.70e+06 | **7.80e+03** | 1.48e+06 | 1.45e+06 | 8.92e+03 | 1.53e+06 | 0 | 0 | 0 |
| F20 | 8.39e+03 | 2.93e+02 | 1.13e+04 | 3.27e+04 | **2.67e+03** | 2.85e+04 | 3.25e+04 | **4.28e+03** | 2.78e+04 | 1.99e+04 | 4.31e+03 | 9.70e+03 | 0 | 0 | 0 |
| F21 | 3.88e+02 | 1.62e+01 | 4.35e+02 | 3.98e+03 | **9.76e+01** | 4.83e+03 | 4.51e+03 | **1.84e+02** | 5.52e+03 | 2.80e+03 | 1.88e+02 | 4.26e+03 | 0 | 0 | 0 |
| F22 | 1.99e+01 | 2.03e+01 | 2.32e+01 | 2.42e+02 | 2.37e+02 | 2.39e+02 | 1.72e+02 | 2.06e+02 | 1.99e+02 | 1.08e+02 | 2.05e+02 | 8.47e+01 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.37e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.02e+02 | 2.42e+02 | 2.08e+02 | 9.53e+00 | 1.39e+00 | 1.68e+01 | 0 | 0 | 0 |
| F24 | 1.06e+02 | 1.17e+02 | 1.08e+02 | 1.24e+02 | 1.28e+02 | 1.22e+02 | 1.25e+02 | 1.36e+02 | 1.27e+02 | 9.95e+00 | 2.32e+01 | 2.15e+01 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 1.81e+02 | 2.00e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 1.99e+02 | 2.01e+02 | 3.52e-01 | 6.41e+00 | 3.67e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.85e-02 | 1.23e-01 | 6.60e-02 | 0 | 0 | 0 |
| F27 | 3.20e+02 | 3.54e+02 | 3.26e+02 | 4.01e+02 | 4.13e+02 | 4.00e+02 | 3.81e+02 | 4.13e+02 | 3.82e+02 | 3.47e+01 | 2.66e+01 | 3.52e+01 | 0 | 0 | 0 |
| F28 | 1.26e+02 | 3.69e+02 | 3.69e+02 | 4.31e+02 | 4.14e+02 | 4.67e+02 | 4.05e+02 | 4.45e+02 | 4.47e+02 | 1.16e+02 | 7.68e+01 | 5.95e+01 | 0 | 0 | 0 |
| F29 | 4.55e+06 | 4.50e+06 | 4.50e+06 | 5.31e+06 | 5.31e+06 | 5.31e+06 | 5.37e+06 | 5.45e+06 | 6.17e+06 | 6.88e+05 | 1.10e+06 | 1.76e+06 | 0 | 0 | 0 |
| F2 | 1.52e+04 | 1.08e-01 | 3.96e+02 | 1.74e+05 | 3.30e+02 | 2.42e+03 | 2.51e+05 | 1.79e+03 | 1.64e+07 | 2.39e+05 | 2.42e+03 | 6.35e+07 | 0 | 0 | 0 |
| F30 | 6.77e+03 | 2.27e+03 | 4.95e+03 | 2.79e+04 | 4.70e+04 | 7.73e+04 | 7.21e+05 | 3.26e+05 | 7.44e+05 | 2.60e+06 | 1.13e+06 | 2.59e+06 | 0 | 0 | 0 |
| F3 | 8.71e+01 | 7.43e-01 | 3.40e+01 | 6.52e+02 | 4.27e+02 | 9.03e+02 | 8.42e+02 | 1.72e+03 | 1.35e+03 | 8.79e+02 | 2.28e+03 | 1.62e+03 | 0 | 0 | 0 |
| F4 | 3.49e+01 | 1.28e-02 | 6.21e+00 | 3.52e+01 | 3.48e+01 | 3.52e+01 | 3.53e+01 | 2.17e+01 | 3.16e+01 | 3.31e-01 | 1.66e+01 | 1.03e+01 | 0 | 0 | 0 |
| F5 | 2.47e+00 | 2.02e+01 | 2.63e+00 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 1.92e+01 | 2.03e+01 | 1.92e+01 | 4.63e+00 | 1.09e-01 | 4.59e+00 | 0 | 0 | 0 |
| F6 | 9.18e-01 | 1.95e+00 | 2.73e-01 | 2.16e+00 | 3.34e+00 | 1.48e+00 | 2.17e+00 | 3.81e+00 | 1.82e+00 | 8.51e-01 | 1.56e+00 | 1.24e+00 | 0 | 0 | 0 |
| F7 | 8.88e-01 | 1.97e-02 | 3.41e-01 | 9.56e-01 | **7.63e-02** | 8.05e-01 | 1.09e+00 | **8.59e-02** | 8.11e-01 | 2.87e-01 | 5.56e-02 | 1.84e-01 | 0 | 0 | 0 |
| F8 | 4.75e+00 | 5.97e+00 | 4.98e+00 | 1.74e+01 | 1.29e+01 | 1.19e+01 | 1.61e+01 | 1.41e+01 | 1.15e+01 | 6.17e+00 | 6.93e+00 | 5.30e+00 | 0 | 0 | 0 |
| F9 | 9.37e+00 | 7.96e+00 | 3.98e+00 | 2.17e+01 | 1.59e+01 | 1.08e+01 | 2.35e+01 | 1.57e+01 | 1.36e+01 | 8.88e+00 | 6.03e+00 | 7.99e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 8.26e+02 | 2.74e+02 | 1.97e+02 | 2.43e+03 | 1.10e+03 | 1.04e+03 | 2.24e+03 | 1.16e+03 | 1.18e+03 | 1.00e+03 | 5.48e+02 | 6.94e+02 | 0 | 0 | 0 |
| F11 | 5.19e+02 | 6.78e+02 | 4.06e+02 | 3.16e+03 | 1.36e+03 | 1.19e+03 | 2.55e+03 | 1.35e+03 | 1.46e+03 | 1.17e+03 | 3.75e+02 | 1.03e+03 | 0 | 0 | 0 |
| F12 | 1.69e+00 | 2.81e-02 | 2.50e-01 | 2.26e+00 | 2.10e+00 | 2.09e+00 | 2.23e+00 | 1.98e+00 | 2.05e+00 | 3.02e-01 | 9.01e-01 | 6.07e-01 | 0 | 0 | 0 |
| F13 | 2.93e-01 | 1.62e-01 | 2.01e-01 | 3.51e-01 | 5.18e-01 | 3.81e-01 | 3.94e-01 | 4.53e-01 | 3.45e-01 | 8.43e-02 | 1.50e-01 | 9.27e-02 | 0 | 0 | 0 |
| F14 | 2.81e-01 | 1.37e-01 | 2.10e-01 | 7.22e-01 | 3.55e-01 | 3.27e-01 | 6.12e-01 | 4.42e-01 | 4.75e-01 | 2.58e-01 | 2.13e-01 | 2.44e-01 | 0 | 0 | 0 |
| F15 | 6.96e+00 | 2.72e+00 | 2.75e+00 | 1.07e+01 | 1.12e+01 | 8.49e+00 | 1.16e+01 | 1.62e+01 | 1.25e+01 | 3.91e+00 | 2.07e+01 | 1.74e+01 | 0 | 0 | 0 |
| F16 | 6.32e+00 | 5.57e+00 | 5.31e+00 | 6.91e+00 | 6.63e+00 | 7.08e+00 | 6.88e+00 | 6.83e+00 | 6.87e+00 | 3.43e-01 | 7.09e-01 | 6.10e-01 | 0 | 0 | 0 |
| F17 | 4.32e+04 | 2.76e+04 | 5.35e+04 | 9.69e+04 | 5.98e+04 | 9.25e+04 | 1.80e+05 | 6.79e+04 | 1.11e+05 | 1.55e+05 | 3.95e+04 | 4.67e+04 | 0 | 0 | 0 |
| F18 | 4.42e+04 | 2.47e+04 | 4.35e+04 | 8.43e+04 | **3.81e+04** | 6.59e+04 | 8.40e+04 | **4.06e+04** | 6.49e+04 | 2.46e+04 | 1.07e+04 | 1.84e+04 | 0 | 0 | 0 |
| F19 | 1.89e+01 | 9.09e+00 | 1.16e+01 | 2.94e+01 | **1.20e+01** | 1.75e+01 | 3.27e+02 | **1.26e+01** | 2.28e+01 | 8.64e+02 | 2.54e+00 | 1.74e+01 | 0 | 0 | 0 |
| F1 | 1.08e+06 | 3.39e+04 | 6.10e+05 | 5.74e+06 | **1.03e+05** | 7.41e+06 | 6.36e+06 | **1.16e+05** | 1.22e+07 | 6.31e+06 | 7.31e+04 | 1.33e+07 | 0 | 0 | 0 |
| F20 | 4.94e+04 | 9.03e+01 | 4.31e+04 | 1.16e+05 | **6.96e+02** | 1.06e+05 | 1.28e+05 | **1.32e+03** | 1.11e+05 | 5.36e+04 | 1.36e+03 | 5.37e+04 | 0 | 0 | 0 |
| F21 | 1.53e+05 | 2.15e+03 | 4.59e+04 | 4.85e+05 | **9.77e+03** | 2.51e+05 | 7.11e+05 | **1.05e+04** | 6.24e+05 | 6.38e+05 | 6.39e+03 | 8.83e+05 | 0 | 0 | 0 |
| F22 | 1.95e+02 | 2.25e+01 | 1.96e+02 | 1.35e+03 | **4.19e+01** | 7.47e+02 | 1.50e+03 | **1.89e+02** | 1.06e+03 | 1.14e+03 | 2.99e+02 | 8.54e+02 | 0 | 0 | 0 |
| F23 | 1.94e+02 | 1.93e+02 | 1.93e+02 | 2.22e+02 | 2.22e+02 | 2.22e+02 | 2.09e+02 | 2.12e+02 | 2.17e+02 | 1.44e+01 | 1.41e+01 | 1.15e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.15e+02 | 2.00e+02 | 2.00e+02 | 2.24e+02 | 2.00e+02 | 2.00e+02 | 2.24e+02 | 2.00e+02 | 5.80e-03 | 4.29e+00 | 7.02e-03 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.04e+02 | 2.03e+02 | 2.04e+02 | 2.08e+02 | 2.04e+02 | 2.03e+02 | 2.08e+02 | 2.04e+02 | 1.55e+00 | 4.50e+00 | 4.09e-01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 1.20e+02 | 1.00e+02 | 1.07e+02 | 4.12e+01 | 1.73e-01 | 2.57e+01 | 0 | 0 | 0 |
| F27 | 3.50e+02 | 4.03e+02 | 3.40e+02 | 4.21e+02 | 5.62e+02 | 3.89e+02 | 4.21e+02 | 5.70e+02 | 3.99e+02 | 4.42e+01 | 8.36e+01 | 4.58e+01 | 0 | 0 | 0 |
| F28 | 7.25e+02 | 7.55e+02 | 6.06e+02 | 9.81e+02 | 9.12e+02 | 8.92e+02 | 9.61e+02 | 9.14e+02 | 9.57e+02 | 1.60e+02 | 1.01e+02 | 2.97e+02 | 0 | 0 | 0 |
| F29 | 3.31e+03 | 1.02e+03 | 2.54e+03 | 1.46e+04 | 6.21e+03 | 6.59e+03 | 3.99e+04 | 7.17e+03 | 6.20e+04 | 6.32e+04 | 4.69e+03 | 1.14e+05 | 0 | 0 | 0 |
| F2 | 1.74e+07 | 0 | 1.13e+07 | 1.10e+08 | **0** | 7.24e+07 | 1.54e+08 | **0** | 1.30e+08 | 1.82e+08 | 0 | 1.53e+08 | 0 | 100 | 0 |
| F30 | 4.60e+04 | 1.18e+04 | 5.99e+04 | 1.85e+05 | **2.77e+04** | 1.58e+05 | 7.19e+05 | **2.82e+04** | 6.82e+05 | 1.65e+06 | 1.60e+04 | 1.62e+06 | 0 | 0 | 0 |
| F3 | 2.47e+03 | 1.93e+01 | 1.02e+03 | 4.81e+03 | **3.99e+02** | 6.21e+03 | 4.85e+03 | **1.01e+03** | 6.11e+03 | 1.55e+03 | 1.21e+03 | 2.76e+03 | 0 | 0 | 0 |
| F4 | 3.98e+01 | 1.80e+00 | 2.41e+01 | 7.32e+01 | **1.57e+01** | 4.87e+01 | 8.39e+01 | **1.79e+01** | 6.23e+01 | 4.15e+01 | 1.45e+01 | 3.38e+01 | 0 | 0 | 0 |
| F5 | 2.06e+01 | 2.04e+01 | 2.06e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 7.08e-02 | 1.05e-01 | 9.43e-02 | 0 | 0 | 0 |
| F6 | 3.22e+00 | 6.73e+00 | 2.34e+00 | 5.44e+00 | 1.12e+01 | 4.33e+00 | 5.87e+00 | 1.08e+01 | 4.48e+00 | 2.01e+00 | 1.65e+00 | 1.33e+00 | 0 | 0 | 0 |
| F7 | 1.16e+00 | 0 | 9.41e-01 | 2.33e+00 | **3.94e-02** | 2.00e+00 | 2.42e+00 | **7.91e-02** | 2.35e+00 | 9.63e-01 | 1.40e-01 | 1.40e+00 | 0 | 20 | 0 |
| F8 | 2.04e+01 | 3.58e+01 | 1.10e+01 | 4.80e+01 | 5.87e+01 | 4.20e+01 | 5.81e+01 | 5.98e+01 | 4.86e+01 | 3.15e+01 | 1.30e+01 | 2.90e+01 | 0 | 0 | 0 |
| F9 | 2.25e+01 | 3.78e+01 | 2.13e+01 | 4.90e+01 | 6.37e+01 | 3.59e+01 | 6.07e+01 | 6.28e+01 | 4.53e+01 | 3.45e+01 | 1.71e+01 | 2.47e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.65e+03 | 9.44e+02 | 8.29e+02 | 4.97e+03 | 2.37e+03 | 2.01e+03 | 4.25e+03 | 2.37e+03 | 2.08e+03 | 1.81e+03 | 7.23e+02 | 8.58e+02 | 0 | 0 | 0 |
| F11 | 3.14e+03 | 2.68e+03 | 2.06e+03 | 6.63e+03 | 7.01e+03 | 3.21e+03 | 6.31e+03 | 6.31e+03 | 4.28e+03 | 1.29e+03 | 1.89e+03 | 2.15e+03 | 0 | 0 | 0 |
| F12 | 2.19e+00 | 2.13e+00 | 1.98e+00 | 2.86e+00 | 2.93e+00 | 2.69e+00 | 2.86e+00 | 2.98e+00 | 2.64e+00 | 3.80e-01 | 3.28e-01 | 4.03e-01 | 0 | 0 | 0 |
| F13 | 4.90e-01 | 2.89e-01 | 2.93e-01 | 5.57e-01 | 4.54e-01 | 4.41e-01 | 5.69e-01 | 4.45e-01 | 4.45e-01 | 5.87e-02 | 8.77e-02 | 9.65e-02 | 0 | 0 | 0 |
| F14 | 2.89e-01 | 2.13e-01 | 2.55e-01 | 9.79e-01 | 2.92e-01 | 3.58e-01 | 8.14e-01 | 3.25e-01 | 6.86e-01 | 3.96e-01 | 1.66e-01 | 1.03e+00 | 0 | 0 | 0 |
| F15 | 1.97e+01 | 1.10e+01 | 7.94e+00 | 2.47e+01 | 4.17e+01 | 2.19e+01 | 2.58e+01 | 5.19e+01 | 1.28e+02 | 5.04e+00 | 3.90e+01 | 3.26e+02 | 0 | 0 | 0 |
| F16 | 1.18e+01 | 1.08e+01 | 1.11e+01 | 1.24e+01 | 1.16e+01 | 1.20e+01 | 1.24e+01 | 1.17e+01 | 1.19e+01 | 3.79e-01 | 4.83e-01 | 3.88e-01 | 0 | 0 | 0 |
| F17 | 2.44e+05 | 1.98e+04 | 1.52e+05 | 1.08e+06 | **4.04e+04** | 5.44e+05 | 1.31e+06 | **4.09e+04** | 6.22e+05 | 1.09e+06 | 1.26e+04 | 3.73e+05 | 0 | 0 | 0 |
| F18 | 7.52e+04 | 5.20e+04 | 5.42e+04 | 1.63e+05 | 7.57e+04 | 1.04e+05 | 2.31e+05 | 7.85e+04 | 1.66e+05 | 2.10e+05 | 1.86e+04 | 2.29e+05 | 0 | 0 | 0 |
| F19 | 3.75e+01 | 2.16e+01 | 2.51e+01 | 3.15e+03 | 3.04e+01 | 8.00e+02 | 2.25e+04 | 2.30e+02 | 3.68e+03 | 4.81e+04 | 4.14e+02 | 9.66e+03 | 0 | 0 | 0 |
| F1 | 1.22e+07 | 2.84e+05 | 1.07e+07 | 3.09e+07 | **6.73e+05** | 3.32e+07 | 4.03e+07 | **7.51e+05** | 3.54e+07 | 2.58e+07 | 3.67e+05 | 1.45e+07 | 0 | 0 | 0 |
| F20 | 8.36e+04 | 1.11e+04 | 7.77e+04 | 1.50e+05 | **4.00e+04** | 1.16e+05 | 1.67e+05 | **4.97e+04** | 1.73e+06 | 6.66e+04 | 2.60e+04 | 6.23e+06 | 0 | 0 | 0 |
| F21 | 1.43e+05 | 2.75e+03 | 5.35e+04 | 7.43e+05 | **1.58e+04** | 4.14e+05 | 1.48e+06 | **2.08e+04** | 4.97e+05 | 1.63e+06 | 1.50e+04 | 3.37e+05 | 0 | 0 | 0 |
| F22 | 2.10e+03 | 2.65e+02 | 1.43e+03 | 4.00e+03 | **1.08e+03** | 2.38e+03 | 4.13e+03 | **1.04e+03** | 2.48e+03 | 1.15e+03 | 4.90e+02 | 6.87e+02 | 0 | 0 | 0 |
| F23 | 2.23e+02 | 2.23e+02 | 2.23e+02 | 2.27e+02 | **2.23e+02** | 2.29e+02 | 2.29e+02 | **2.23e+02** | 2.32e+02 | 4.90e+00 | 0 | 7.05e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.29e+02 | 2.00e+02 | 2.00e+02 | 2.49e+02 | 2.00e+02 | 2.00e+02 | 2.49e+02 | 2.00e+02 | 8.05e-03 | 1.29e+01 | 1.50e-02 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.06e+02 | 2.00e+02 | 2.13e+02 | 2.36e+02 | 2.15e+02 | 2.13e+02 | 2.31e+02 | 2.14e+02 | 4.61e+00 | 1.62e+01 | 4.89e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.00e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 1.63e+02 | 1.54e+02 | 1.68e+02 | 6.92e+01 | 5.14e+01 | 6.46e+01 | 0 | 0 | 0 |
| F27 | 4.54e+02 | 8.22e+02 | 4.28e+02 | 6.60e+02 | 9.97e+02 | 6.48e+02 | 6.62e+02 | 9.91e+02 | 6.30e+02 | 7.60e+01 | 7.90e+01 | 8.55e+01 | 0 | 0 | 0 |
| F28 | 9.59e+02 | 8.92e+02 | 9.02e+02 | 1.10e+03 | 1.15e+03 | 1.03e+03 | 1.12e+03 | 1.22e+03 | 1.10e+03 | 1.33e+02 | 2.62e+02 | 2.13e+02 | 0 | 0 | 0 |
| F29 | 3.26e+04 | 2.40e+03 | 3.19e+04 | 5.14e+05 | **9.59e+03** | 3.09e+05 | 2.25e+06 | **1.14e+04** | 3.54e+06 | 4.12e+06 | 8.75e+03 | 9.91e+06 | 0 | 0 | 0 |
| F2 | 1.86e+08 | 3.00e+01 | 9.34e+07 | 6.55e+08 | **2.54e+02** | 4.64e+08 | 1.12e+09 | **7.31e+02** | 1.33e+09 | 9.99e+08 | 1.18e+03 | 1.76e+09 | 0 | 0 | 0 |
| F30 | 9.31e+06 | 1.23e+04 | 4.56e+06 | 3.04e+07 | **5.85e+04** | 2.28e+07 | 3.29e+07 | **6.46e+04** | 3.07e+07 | 1.77e+07 | 5.70e+04 | 2.66e+07 | 0 | 0 | 0 |
| F3 | 7.55e+03 | 1.54e+01 | 3.62e+03 | 1.42e+04 | 1.72e+03 | 1.83e+04 | 1.50e+04 | 6.68e+03 | 1.76e+04 | 6.13e+03 | 1.92e+04 | 5.72e+03 | 0 | 0 | 0 |
| F4 | 1.25e+02 | 3.48e+00 | 9.14e+01 | 2.13e+02 | **7.50e+01** | 1.73e+02 | 2.10e+02 | **7.59e+01** | 1.77e+02 | 5.62e+01 | 4.43e+01 | 4.26e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.08e+01 | 2.09e+01 | 2.11e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 6.84e-02 | 9.50e-02 | 5.15e-02 | 0 | 0 | 0 |
| F6 | 1.16e+01 | 1.65e+01 | 7.99e+00 | 1.43e+01 | 2.45e+01 | 1.20e+01 | 1.44e+01 | 2.52e+01 | 1.22e+01 | 1.75e+00 | 4.19e+00 | 3.73e+00 | 0 | 0 | 0 |
| F7 | 4.35e+00 | 0 | 1.66e+00 | 7.63e+00 | **4.41e-02** | 5.10e+00 | 9.87e+00 | **1.24e-01** | 9.36e+00 | 7.47e+00 | 2.59e-01 | 1.24e+01 | 0 | 13 | 0 |
| F8 | 5.56e+01 | 5.17e+01 | 3.59e+01 | 1.39e+02 | 1.12e+02 | 7.08e+01 | 1.24e+02 | 1.09e+02 | 7.14e+01 | 5.60e+01 | 3.23e+01 | 2.09e+01 | 0 | 0 | 0 |
| F9 | 1.08e+02 | 8.66e+01 | 4.97e+01 | 2.12e+02 | 1.27e+02 | 1.03e+02 | 1.91e+02 | 1.33e+02 | 1.06e+02 | 4.95e+01 | 3.58e+01 | 4.90e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 4.92e+03 | 3.86e+03 | 4.23e+03 | 6.41e+03 | 5.31e+03 | 5.25e+03 | 8.06e+03 | 5.74e+03 | 5.83e+03 | 2.84e+03 | 1.46e+03 | 2.29e+03 | 0 | 0 | 0 |
| F11 | 7.82e+03 | 4.83e+03 | 4.86e+03 | 1.36e+04 | 1.36e+04 | 6.37e+03 | 1.28e+04 | 1.23e+04 | 7.96e+03 | 1.81e+03 | 3.33e+03 | 3.41e+03 | 0 | 0 | 0 |
| F12 | 2.72e+00 | 3.22e+00 | 3.56e+00 | 3.97e+00 | 3.97e+00 | 4.17e+00 | 3.85e+00 | 3.94e+00 | 4.08e+00 | 4.15e-01 | 3.23e-01 | 2.90e-01 | 0 | 0 | 0 |
| F13 | 6.74e-01 | 3.68e-01 | 6.00e-01 | 8.08e-01 | 6.43e-01 | 7.03e-01 | 9.86e-01 | 6.13e-01 | 7.30e-01 | 6.17e-01 | 1.33e-01 | 1.12e-01 | 0 | 0 | 0 |
| F14 | 4.60e-01 | 2.49e-01 | 3.26e-01 | 7.28e+00 | **3.46e-01** | 8.20e+00 | 8.44e+00 | **3.67e-01** | 8.28e+00 | 8.30e+00 | 1.22e-01 | 8.75e+00 | 0 | 0 | 0 |
| F15 | 1.03e+02 | 2.90e+01 | 4.81e+01 | 6.50e+02 | 2.04e+02 | 7.33e+02 | 2.00e+03 | 2.96e+02 | 1.14e+03 | 3.50e+03 | 3.44e+02 | 1.54e+03 | 0 | 0 | 0 |
| F16 | 2.09e+01 | 1.99e+01 | 1.98e+01 | 2.18e+01 | 2.15e+01 | 2.18e+01 | 2.18e+01 | 2.15e+01 | 2.15e+01 | 4.16e-01 | 7.32e-01 | 7.44e-01 | 0 | 0 | 0 |
| F17 | 2.57e+06 | 1.38e+05 | 7.57e+05 | 4.11e+06 | **2.37e+05** | 2.62e+06 | 4.78e+06 | **2.63e+05** | 3.13e+06 | 2.18e+06 | 1.09e+05 | 1.97e+06 | 0 | 0 | 0 |
| F18 | 4.36e+05 | 1.02e+05 | 1.17e+05 | 2.12e+06 | **1.58e+05** | 2.09e+05 | 2.62e+06 | **1.53e+05** | 2.23e+05 | 2.11e+06 | 2.94e+04 | 9.49e+04 | 0 | 0 | 0 |
| F19 | 3.82e+02 | 4.82e+01 | 5.98e+01 | 3.61e+03 | 1.15e+02 | 2.50e+03 | 4.42e+04 | 4.49e+02 | 7.19e+03 | 1.03e+05 | 1.17e+03 | 1.30e+04 | 0 | 0 | 0 |
| F1 | 3.32e+07 | 1.89e+06 | 2.93e+07 | 7.01e+07 | **4.13e+06** | 5.69e+07 | 7.74e+07 | **4.66e+06** | 6.31e+07 | 4.38e+07 | 2.46e+06 | 2.49e+07 | 0 | 0 | 0 |
| F20 | 1.89e+05 | 2.80e+04 | 1.92e+05 | 3.01e+05 | **6.01e+04** | 2.50e+05 | 3.95e+07 | **6.59e+04** | 7.83e+06 | 1.36e+08 | 2.34e+04 | 2.94e+07 | 0 | 0 | 0 |
| F21 | 1.49e+06 | 2.69e+04 | 3.92e+05 | 5.00e+06 | **2.03e+05** | 2.07e+06 | 6.27e+06 | **2.27e+05** | 2.81e+06 | 3.96e+06 | 1.37e+05 | 2.87e+06 | 0 | 0 | 0 |
| F22 | 3.10e+03 | 9.39e+02 | 3.26e+03 | 4.92e+03 | **2.19e+03** | 4.03e+03 | 3.71e+04 | **2.30e+03** | 8.21e+03 | 1.24e+05 | 1.04e+03 | 1.48e+04 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 2.36e+02 | **2.35e+02** | 2.36e+02 | 2.12e-01 | 2.55e-05 | 3.33e-01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 3.04e+02 | 2.00e+02 | 2.00e+02 | 3.17e+02 | 2.00e+02 | 2.00e+02 | 3.21e+02 | 2.00e+02 | 2.11e-02 | 1.21e+01 | 1.95e-02 | 0 | 0 | 0 |
| F25 | 2.24e+02 | 2.15e+02 | 2.22e+02 | 2.31e+02 | 2.43e+02 | 2.35e+02 | 2.32e+02 | 2.45e+02 | 2.32e+02 | 5.51e+00 | 1.95e+01 | 6.34e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 2.00e+02 | 1.01e+02 | 2.01e+02 | 2.00e+02 | 2.00e+02 | 2.05e+02 | 2.48e+02 | 1.99e+02 | 5.19e+01 | 9.89e+01 | 6.12e+01 | 0 | 0 | 0 |
| F27 | 1.01e+03 | 1.40e+03 | 8.63e+02 | 1.14e+03 | 1.64e+03 | 1.06e+03 | 1.12e+03 | 1.61e+03 | 1.05e+03 | 7.59e+01 | 1.22e+02 | 1.17e+02 | 0 | 0 | 0 |
| F28 | 1.54e+03 | 1.29e+03 | 1.49e+03 | 1.88e+03 | 2.64e+03 | 1.97e+03 | 2.31e+03 | 2.60e+03 | 2.00e+03 | 8.70e+02 | 1.00e+03 | 5.90e+02 | 0 | 0 | 0 |
| F29 | 1.07e+06 | 1.08e+04 | 1.82e+05 | 4.75e+07 | **3.88e+04** | 1.77e+07 | 4.90e+07 | **6.45e+04** | 4.61e+07 | 4.55e+07 | 6.57e+04 | 6.79e+07 | 0 | 0 | 0 |
| F2 | 1.60e+09 | 8.55e+01 | 1.82e+09 | 4.42e+09 | **3.17e+03** | 3.99e+09 | 5.14e+09 | **5.37e+03** | 5.10e+09 | 3.49e+09 | 5.97e+03 | 3.10e+09 | 0 | 0 | 0 |
| F30 | 1.15e+08 | 2.14e+05 | 6.25e+07 | 2.40e+08 | **4.74e+05** | 1.48e+08 | 2.39e+08 | **5.61e+05** | 1.81e+08 | 1.03e+08 | 2.78e+05 | 1.37e+08 | 0 | 0 | 0 |
| F3 | 2.34e+04 | 3.56e+03 | 2.92e+04 | 4.30e+04 | **2.21e+04** | 3.99e+04 | 4.13e+04 | **2.23e+04** | 3.97e+04 | 7.43e+03 | 1.56e+04 | 6.48e+03 | 0 | 0 | 0 |
| F4 | 2.88e+02 | 8.30e+01 | 2.86e+02 | 5.19e+02 | **1.43e+02** | 5.70e+02 | 5.60e+02 | **1.37e+02** | 7.28e+02 | 2.00e+02 | 3.84e+01 | 3.02e+02 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.12e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 4.30e-02 | 2.51e-02 | 3.40e-02 | 0 | 0 | 0 |
| F6 | 2.79e+01 | 4.74e+01 | 2.33e+01 | 3.14e+01 | 5.11e+01 | **2.67e+01** | 3.23e+01 | 5.13e+01 | **2.70e+01** | 2.95e+00 | 2.59e+00 | 2.30e+00 | 0 | 0 | 0 |
| F7 | 2.02e+01 | 1.34e-05 | 1.42e+01 | 3.91e+01 | **9.56e-02** | 3.64e+01 | 4.12e+01 | **2.20e-01** | 4.13e+01 | 2.25e+01 | 3.48e-01 | 2.33e+01 | 0 | 0 | 0 |
| F8 | 1.58e+02 | 1.90e+02 | 1.26e+02 | 2.18e+02 | 2.39e+02 | 1.65e+02 | 2.78e+02 | 2.40e+02 | 1.77e+02 | 1.00e+02 | 3.62e+01 | 6.29e+01 | 0 | 0 | 0 |
| F9 | 1.85e+02 | 2.39e+02 | 1.50e+02 | 2.60e+02 | 3.28e+02 | 1.83e+02 | 3.10e+02 | 3.27e+02 | 2.06e+02 | 1.03e+02 | 6.56e+01 | 7.78e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.58e+04 | 1.03e+04 | 1.14e+04 | 2.64e+04 | 1.29e+04 | 1.43e+04 | 2.36e+04 | 1.30e+04 | 1.50e+04 | 5.97e+03 | 1.21e+03 | 4.11e+03 | 0 | 0 | 0 |
| F11 | 1.97e+04 | 1.43e+04 | 1.32e+04 | 3.09e+04 | 3.17e+04 | 1.66e+04 | 3.02e+04 | 2.74e+04 | 2.25e+04 | 2.98e+03 | 7.66e+03 | 8.91e+03 | 0 | 0 | 0 |
| F12 | 3.98e+00 | 4.07e+00 | 4.16e+00 | 4.76e+00 | 4.68e+00 | 4.54e+00 | 4.69e+00 | 4.61e+00 | 4.55e+00 | 2.75e-01 | 2.69e-01 | 2.32e-01 | 0 | 0 | 0 |
| F13 | 7.88e-01 | 4.89e-01 | 7.69e-01 | 9.55e-01 | **6.19e-01** | 8.81e-01 | 1.37e+00 | **6.30e-01** | 1.42e+00 | 9.41e-01 | 8.11e-02 | 9.23e-01 | 0 | 0 | 0 |
| F14 | 4.98e+01 | 2.62e-01 | 6.17e+01 | 8.82e+01 | **3.13e-01** | 8.20e+01 | 8.54e+01 | **4.05e-01** | 8.67e+01 | 2.44e+01 | 2.33e-01 | 1.97e+01 | 0 | 0 | 0 |
| F15 | 3.95e+03 | 5.12e+02 | 2.91e+03 | 2.02e+04 | **1.49e+03** | 1.74e+04 | 2.81e+04 | **2.05e+03** | 1.76e+04 | 3.12e+04 | 1.49e+03 | 1.04e+04 | 0 | 0 | 0 |
| F16 | 4.51e+01 | 4.27e+01 | 4.55e+01 | 4.65e+01 | 4.64e+01 | 4.63e+01 | 4.65e+01 | 4.60e+01 | 4.63e+01 | 6.03e-01 | 1.18e+00 | 4.67e-01 | 0 | 0 | 0 |
| F17 | 1.10e+07 | 1.02e+06 | 7.36e+06 | 2.32e+07 | **1.72e+06** | 1.58e+07 | 2.48e+07 | **2.06e+06** | 1.77e+07 | 1.01e+07 | 9.19e+05 | 8.53e+06 | 0 | 0 | 0 |
| F18 | 1.37e+07 | 2.12e+05 | 3.53e+05 | 3.66e+07 | **2.89e+05** | 1.20e+06 | 4.70e+07 | **3.01e+05** | 3.19e+06 | 4.23e+07 | 5.04e+04 | 4.40e+06 | 0 | 0 | 0 |
| F19 | 1.53e+04 | 1.34e+02 | 5.51e+02 | 3.43e+05 | **2.33e+02** | 9.57e+03 | 4.68e+05 | **7.35e+02** | 6.08e+04 | 4.22e+05 | 1.95e+03 | 1.02e+05 | 0 | 0 | 0 |
| F1 | 2.59e+08 | 2.67e+07 | 1.70e+08 | 4.33e+08 | **4.81e+07** | 4.26e+08 | 4.48e+08 | **5.43e+07** | 3.94e+08 | 1.07e+08 | 2.34e+07 | 1.33e+08 | 0 | 0 | 0 |
| F20 | 8.19e+05 | 2.43e+05 | 3.12e+05 | 5.21e+08 | **2.99e+05** | 4.05e+05 | 1.18e+09 | **3.09e+05** | 2.30e+09 | 2.14e+09 | 3.96e+04 | 8.49e+09 | 0 | 0 | 0 |
| F21 | 1.69e+07 | 1.70e+06 | 1.50e+07 | 4.24e+07 | **6.77e+06** | 3.59e+07 | 4.67e+07 | **6.29e+06** | 3.91e+07 | 2.56e+07 | 2.68e+06 | 1.76e+07 | 0 | 0 | 0 |
| F22 | 6.94e+03 | 4.21e+03 | 5.74e+03 | 9.93e+03 | **6.26e+03** | 8.21e+03 | 5.43e+07 | **6.36e+03** | 8.27e+03 | 2.10e+08 | 1.13e+03 | 1.34e+03 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.02e+02 | 2.00e+02 | 2.00e+02 | 2.14e+02 | 2.00e+02 | 2.00e+02 | 2.12e+02 | 2.00e+02 | 0 | 6.88e+00 | 0 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 4.38e+02 | 2.00e+02 | 2.00e+02 | 4.74e+02 | 2.00e+02 | 2.00e+02 | 4.75e+02 | 2.00e+02 | 4.47e-02 | 3.01e+01 | 4.94e-02 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.74e+02 | 2.00e+02 | 2.92e+02 | 3.18e+02 | 2.81e+02 | 2.82e+02 | 3.17e+02 | 2.54e+02 | 3.43e+01 | 2.61e+01 | 4.59e+01 | 0 | 0 | 0 |
| F26 | 2.01e+02 | 2.02e+02 | 2.00e+02 | 2.06e+02 | 2.02e+02 | 2.01e+02 | 2.06e+02 | 2.03e+02 | 2.01e+02 | 3.74e+00 | 1.07e+00 | 1.19e+00 | 0 | 0 | 0 |
| F27 | 2.39e+03 | 3.35e+03 | 2.03e+03 | 2.59e+03 | 3.73e+03 | **2.34e+03** | 2.61e+03 | 3.72e+03 | **2.32e+03** | 1.33e+02 | 2.73e+02 | 1.51e+02 | 0 | 0 | 0 |
| F28 | 5.19e+03 | 4.47e+03 | 5.28e+03 | 7.12e+03 | 6.89e+03 | 6.45e+03 | 7.57e+03 | 6.39e+03 | 6.62e+03 | 1.70e+03 | 1.26e+03 | 1.12e+03 | 0 | 0 | 0 |
| F29 | 3.54e+08 | 2.47e+06 | 4.45e+08 | 1.06e+09 | **7.57e+06** | 9.22e+08 | 1.03e+09 | **2.79e+07** | 1.05e+09 | 4.30e+08 | 4.92e+07 | 3.98e+08 | 0 | 0 | 0 |
| F2 | 2.18e+10 | 1.43e+06 | 2.21e+10 | 3.22e+10 | **6.04e+08** | 3.25e+10 | 3.48e+10 | **1.29e+09** | 3.34e+10 | 9.93e+09 | 2.99e+09 | 8.99e+09 | 0 | 0 | 0 |
| F30 | 4.10e+09 | 4.67e+06 | 2.02e+09 | 6.39e+09 | **1.74e+07** | 3.28e+09 | 7.01e+09 | **1.96e+07** | 4.68e+09 | 2.81e+09 | 1.16e+07 | 3.57e+09 | 0 | 0 | 0 |
| F3 | 1.14e+05 | 3.45e+04 | 1.08e+05 | 1.41e+05 | **5.49e+04** | 1.38e+05 | 1.41e+05 | **6.01e+04** | 1.44e+05 | 1.76e+04 | 2.78e+04 | 2.39e+04 | 0 | 0 | 0 |
| F4 | 2.12e+03 | 3.14e+02 | 1.67e+03 | 2.73e+03 | **5.00e+02** | 3.00e+03 | 2.87e+03 | **4.99e+02** | 3.30e+03 | 6.14e+02 | 8.82e+01 | 1.14e+03 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.47e-02 | 3.30e-02 | 2.28e-02 | 0 | 0 | 0 |
| F6 | 7.63e+01 | 1.22e+02 | 7.08e+01 | 9.10e+01 | 1.29e+02 | **8.25e+01** | 9.03e+01 | 1.29e+02 | **8.13e+01** | 5.92e+00 | 6.04e+00 | 6.48e+00 | 0 | 0 | 0 |
| F7 | 1.76e+02 | 1.18e+00 | 1.57e+02 | 3.01e+02 | **1.20e+01** | 3.03e+02 | 3.14e+02 | **1.67e+01** | 3.09e+02 | 8.73e+01 | 2.07e+01 | 8.54e+01 | 0 | 0 | 0 |
| F8 | 4.83e+02 | 4.87e+02 | 4.08e+02 | 6.08e+02 | 5.96e+02 | **5.12e+02** | 6.78e+02 | 5.95e+02 | **5.21e+02** | 1.75e+02 | 5.77e+01 | 5.45e+01 | 0 | 0 | 0 |
| F9 | 5.62e+02 | 6.45e+02 | 4.41e+02 | 8.39e+02 | 8.01e+02 | 5.34e+02 | 8.76e+02 | 7.83e+02 | 5.79e+02 | 2.35e+02 | 8.79e+01 | 1.65e+02 | 0 | 0 | 0 |

**Table A20. CEC2014, profile 5000 × 10.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| F10 | 3.28e+01 | 1.85e+01 | 2.58e+01 | 4.34e+02 | 3.92e+02 | 1.85e+02 | 3.45e+02 | 4.37e+02 | 2.74e+02 | 2.01e+02 | 2.91e+02 | 2.28e+02 | 0 | 0 | 0 |
| F11 | 7.19e+01 | 2.92e+02 | 2.86e+01 | 8.22e+02 | 6.96e+02 | 4.73e+02 | 7.98e+02 | 7.95e+02 | 5.23e+02 | 4.15e+02 | 3.97e+02 | 3.35e+02 | 0 | 0 | 0 |
| F12 | 6.78e-01 | 2.72e-01 | 2.89e-01 | 1.27e+00 | 1.14e+00 | 1.46e+00 | 1.25e+00 | 9.87e-01 | 1.33e+00 | 2.95e-01 | 4.79e-01 | 3.98e-01 | 0 | 0 | 0 |
| F13 | 1.77e-01 | 1.00e-01 | 7.77e-02 | 2.96e-01 | 2.62e-01 | 1.87e-01 | 2.75e-01 | 2.60e-01 | 1.94e-01 | 4.95e-02 | 1.37e-01 | 5.55e-02 | 0 | 0 | 0 |
| F14 | 1.46e-01 | 2.15e-01 | 1.13e-01 | 2.77e-01 | 3.09e-01 | 1.92e-01 | 3.45e-01 | 3.79e-01 | 3.33e-01 | 1.78e-01 | 1.87e-01 | 2.46e-01 | 0 | 0 | 0 |
| F15 | 1.64e+00 | 5.28e-01 | 7.69e-01 | 3.58e+00 | 2.16e+00 | 1.70e+00 | 3.23e+00 | 8.82e+00 | 1.83e+00 | 6.61e-01 | 1.73e+01 | 9.65e-01 | 0 | 0 | 0 |
| F16 | 1.84e+00 | 1.75e+00 | 1.15e+00 | 2.61e+00 | 3.16e+00 | 2.50e+00 | 2.69e+00 | 3.12e+00 | 2.40e+00 | 4.41e-01 | 5.97e-01 | 6.99e-01 | 0 | 0 | 0 |
| F17 | 1.37e+03 | 5.06e+02 | 2.85e+03 | 1.16e+04 | 1.34e+03 | 1.14e+04 | 1.20e+04 | 3.54e+03 | 1.09e+04 | 7.06e+03 | 7.44e+03 | 5.46e+03 | 0 | 0 | 0 |
| F18 | 1.43e+04 | 1.77e+01 | 8.80e+03 | 2.29e+04 | **1.18e+03** | 2.64e+04 | 2.48e+04 | **2.75e+03** | 2.48e+04 | 8.96e+03 | 4.22e+03 | 8.93e+03 | 0 | 0 | 0 |
| F19 | 5.87e+00 | 2.80e+00 | 2.94e+00 | 1.39e+01 | 1.45e+01 | 8.36e+00 | 1.30e+01 | 1.54e+01 | 9.82e+00 | 3.46e+00 | 9.57e+00 | 4.19e+00 | 0 | 0 | 0 |
| F1 | 2.60e+05 | 2.45e+03 | 4.78e+05 | 2.68e+06 | **3.51e+04** | 3.88e+06 | 2.52e+06 | **4.29e+04** | 6.05e+06 | 1.45e+06 | 3.45e+04 | 5.33e+06 | 0 | 0 | 0 |
| F20 | 1.15e+04 | 1.78e+02 | 7.10e+03 | 3.06e+04 | 1.12e+04 | 2.26e+04 | 3.04e+04 | 1.39e+04 | 2.69e+04 | 1.40e+04 | 1.08e+04 | 1.39e+04 | 0 | 0 | 0 |
| F21 | 1.22e+03 | 2.24e+01 | 2.69e+03 | 6.33e+03 | **1.81e+02** | 7.60e+03 | 6.51e+03 | **2.51e+02** | 9.27e+03 | 4.38e+03 | 1.85e+02 | 7.37e+03 | 0 | 0 | 0 |
| F22 | 2.22e+01 | 2.03e+01 | 2.06e+01 | 2.40e+02 | 2.38e+02 | 2.39e+02 | 1.45e+02 | 2.23e+02 | 2.04e+02 | 1.11e+02 | 1.77e+02 | 1.82e+02 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.37e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 2.08e+02 | 2.42e+02 | 2.13e+02 | 1.70e+01 | 1.90e+00 | 1.91e+01 | 0 | 0 | 0 |
| F24 | 1.17e+02 | 1.17e+02 | 1.11e+02 | 1.32e+02 | 1.45e+02 | 1.27e+02 | 1.35e+02 | 1.55e+02 | 1.25e+02 | 1.99e+01 | 3.10e+01 | 8.60e+00 | 0 | 0 | 0 |
| F25 | 1.61e+02 | 1.80e+02 | 1.47e+02 | 2.00e+02 | 2.04e+02 | 2.01e+02 | 1.98e+02 | 2.02e+02 | 1.97e+02 | 1.02e+01 | 7.39e+00 | 1.41e+01 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.20e+02 | 1.14e+02 | 1.20e+02 | 4.13e+01 | 3.50e+01 | 4.13e+01 | 0 | 0 | 0 |
| F27 | 3.20e+02 | 4.00e+02 | 3.08e+02 | 3.65e+02 | 4.87e+02 | 3.57e+02 | 3.73e+02 | 4.78e+02 | 3.62e+02 | 4.08e+01 | 5.29e+01 | 4.58e+01 | 0 | 0 | 0 |
| F28 | 2.02e+02 | 3.69e+02 | 3.69e+02 | 3.94e+02 | 4.88e+02 | 4.29e+02 | 4.20e+02 | 4.81e+02 | 4.28e+02 | 1.03e+02 | 9.14e+01 | 4.80e+01 | 0 | 0 | 0 |
| F29 | 4.68e+06 | 4.50e+06 | 4.50e+06 | 6.50e+06 | 5.31e+06 | 6.86e+06 | 6.37e+06 | 5.90e+06 | 6.45e+06 | 1.09e+06 | 1.42e+06 | 1.09e+06 | 0 | 0 | 0 |
| F2 | 3.44e+04 | 1.27e-02 | 3.80e+02 | 1.51e+05 | 2.39e+03 | 1.83e+03 | 1.93e+05 | 3.33e+03 | 3.29e+03 | 1.48e+05 | 3.04e+03 | 3.44e+03 | 0 | 0 | 0 |
| F30 | 5.55e+03 | 4.47e+03 | 6.60e+03 | 7.46e+04 | 4.69e+04 | 3.52e+05 | 3.32e+05 | 2.62e+05 | 1.59e+06 | 8.85e+05 | 7.23e+05 | 4.19e+06 | 0 | 0 | 0 |
| F3 | 1.29e+02 | 5.21e+00 | 7.63e+02 | 1.01e+03 | 2.06e+03 | 1.71e+03 | 1.59e+03 | 3.08e+03 | 3.11e+03 | 1.64e+03 | 3.67e+03 | 2.32e+03 | 0 | 0 | 0 |
| F4 | 4.72e+00 | 7.54e-01 | 7.25e+00 | 3.55e+01 | 3.48e+01 | 3.53e+01 | 3.10e+01 | 2.85e+01 | 2.68e+01 | 1.07e+01 | 1.31e+01 | 1.32e+01 | 0 | 0 | 0 |
| F5 | 2.03e+01 | 2.02e+01 | 2.02e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 2.04e+01 | 2.03e+01 | 2.04e+01 | 7.09e-02 | 1.21e-01 | 9.13e-02 | 0 | 0 | 0 |
| F6 | 1.41e+00 | 4.53e+00 | 1.31e+00 | 2.77e+00 | 5.73e+00 | 2.22e+00 | 3.15e+00 | 6.19e+00 | 2.84e+00 | 1.48e+00 | 1.45e+00 | 1.34e+00 | 0 | 0 | 0 |
| F7 | 1.57e-01 | 3.45e-02 | 1.33e-01 | 9.49e-01 | 1.21e-01 | 8.58e-01 | 2.14e+00 | 1.44e+00 | 3.05e+00 | 2.89e+00 | 4.53e+00 | 7.94e+00 | 0 | 0 | 0 |
| F8 | 7.17e+00 | 4.97e+00 | 4.98e+00 | 1.84e+01 | 1.79e+01 | 1.29e+01 | 1.79e+01 | 1.92e+01 | 1.39e+01 | 7.02e+00 | 9.31e+00 | 8.09e+00 | 0 | 0 | 0 |
| F9 | 1.37e+01 | 6.96e+00 | 4.98e+00 | 2.64e+01 | 2.89e+01 | 1.59e+01 | 2.65e+01 | 2.79e+01 | 1.63e+01 | 6.26e+00 | 1.32e+01 | 6.34e+00 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| F10 | 8.79e+02 | 7.24e+02 | 5.08e+02 | 2.33e+03 | 1.37e+03 | 9.44e+02 | 2.06e+03 | 1.42e+03 | 1.05e+03 | 7.28e+02 | 4.51e+02 | 4.70e+02 | 0 | 0 | 0 |
| F11 | 1.04e+03 | 9.66e+02 | 7.46e+02 | 2.97e+03 | 1.64e+03 | 1.22e+03 | 2.37e+03 | 1.71e+03 | 1.57e+03 | 9.49e+02 | 4.67e+02 | 9.88e+02 | 0 | 0 | 0 |
| F12 | 1.40e+00 | 1.01e-01 | 5.08e-02 | 2.06e+00 | 2.02e+00 | 2.17e+00 | 2.13e+00 | 1.52e+00 | 1.99e+00 | 4.28e-01 | 1.02e+00 | 8.48e-01 | 0 | 0 | 0 |
| F13 | 2.62e-01 | 2.91e-01 | 1.57e-01 | 4.76e-01 | 4.17e-01 | 3.47e-01 | 4.39e-01 | 4.75e-01 | 3.58e-01 | 1.03e-01 | 1.79e-01 | 1.21e-01 | 0 | 0 | 0 |
| F14 | 3.07e-01 | 2.43e-01 | 2.18e-01 | 4.10e-01 | 4.22e-01 | 6.76e-01 | 6.27e-01 | 5.85e-01 | 2.11e+00 | 2.98e-01 | 2.96e-01 | 4.56e+00 | 0 | 0 | 0 |
| F15 | 4.95e+00 | 6.85e+00 | 5.67e+00 | 1.17e+01 | 2.41e+01 | 1.17e+01 | 1.24e+01 | 4.77e+01 | 1.78e+01 | 5.30e+00 | 6.75e+01 | 1.58e+01 | 0 | 0 | 0 |
| F16 | 6.29e+00 | 5.92e+00 | 5.72e+00 | 7.16e+00 | 6.92e+00 | 6.72e+00 | 7.03e+00 | 7.05e+00 | 6.68e+00 | 3.38e-01 | 7.94e-01 | 5.04e-01 | 0 | 0 | 0 |
| F17 | 5.79e+04 | 1.72e+04 | 3.13e+04 | 1.80e+05 | 5.53e+04 | 1.19e+05 | 1.77e+05 | 5.99e+04 | 1.60e+05 | 7.78e+04 | 3.42e+04 | 1.38e+05 | 0 | 0 | 0 |
| F18 | 3.97e+04 | 1.53e+04 | 3.47e+04 | 8.27e+04 | 5.16e+04 | 6.92e+04 | 7.96e+04 | 5.57e+04 | 6.99e+04 | 2.28e+04 | 2.42e+04 | 1.95e+04 | 0 | 0 | 0 |
| F19 | 1.48e+01 | 1.16e+01 | 1.26e+01 | 8.64e+01 | 1.50e+01 | 1.79e+01 | 8.94e+01 | 1.55e+01 | 9.66e+02 | 6.38e+01 | 3.62e+00 | 3.64e+03 | 0 | 0 | 0 |
| F1 | 1.51e+06 | 1.14e+04 | 2.46e+06 | 7.56e+06 | **1.42e+05** | 6.43e+06 | 1.18e+07 | **4.96e+05** | 8.28e+06 | 9.46e+06 | 8.18e+05 | 6.25e+06 | 0 | 0 | 0 |
| F20 | 4.99e+04 | 9.44e+02 | 4.22e+04 | 8.39e+04 | **6.66e+03** | 1.06e+05 | 9.93e+04 | **7.43e+03** | 9.93e+04 | 4.14e+04 | 5.30e+03 | 3.09e+04 | 0 | 0 | 0 |
| F21 | 1.16e+05 | 3.28e+03 | 4.24e+04 | 7.99e+05 | **8.97e+03** | 4.07e+05 | 9.59e+05 | **1.34e+04** | 6.33e+05 | 6.58e+05 | 1.35e+04 | 7.83e+05 | 0 | 0 | 0 |
| F22 | 2.43e+02 | 8.42e+01 | 4.80e+01 | 8.32e+02 | 3.73e+02 | 9.52e+02 | 1.51e+03 | 4.29e+02 | 1.15e+03 | 1.38e+03 | 2.65e+02 | 6.99e+02 | 0 | 0 | 0 |
| F23 | 1.95e+02 | 1.93e+02 | 1.93e+02 | 2.22e+02 | **1.93e+02** | 2.22e+02 | 2.17e+02 | **1.99e+02** | 2.17e+02 | 1.02e+01 | 1.19e+01 | 1.11e+01 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.14e+02 | 2.00e+02 | 2.00e+02 | 2.25e+02 | 2.00e+02 | 2.00e+02 | 2.24e+02 | 2.00e+02 | 5.38e-03 | 6.28e+00 | 7.87e-03 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.03e+02 | 2.00e+02 | 2.04e+02 | 2.10e+02 | 2.04e+02 | 2.03e+02 | 2.10e+02 | 2.03e+02 | 2.20e+00 | 5.22e+00 | 2.78e+00 | 0 | 0 | 0 |
| F26 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 1.03e+02 | 1.01e+02 | 1.01e+02 | 1.47e+02 | 1.01e+02 | 1.34e+02 | 5.11e+01 | 1.97e-01 | 4.85e+01 | 0 | 0 | 0 |
| F27 | 3.88e+02 | 4.01e+02 | 3.75e+02 | 4.34e+02 | 6.05e+02 | 4.45e+02 | 4.55e+02 | 6.11e+02 | 4.61e+02 | 5.68e+01 | 1.44e+02 | 7.75e+01 | 0 | 0 | 0 |
| F28 | 6.21e+02 | 7.59e+02 | 6.68e+02 | 9.34e+02 | 1.01e+03 | 1.06e+03 | 9.72e+02 | 1.04e+03 | 1.01e+03 | 1.53e+02 | 1.77e+02 | 2.05e+02 | 0 | 0 | 0 |
| F29 | 3.55e+03 | 1.33e+03 | 4.76e+03 | 2.10e+04 | 5.91e+03 | 1.14e+04 | 2.01e+05 | 1.94e+05 | 1.32e+04 | 5.51e+05 | 7.28e+05 | 7.82e+03 | 0 | 0 | 0 |
| F2 | 2.69e+07 | 0 | 4.16e+06 | 1.44e+08 | **0** | 1.16e+08 | 5.66e+08 | **1.58e+03** | 2.99e+08 | 8.49e+08 | 6.13e+03 | 5.36e+08 | 0 | 93 | 0 |
| F30 | 5.10e+04 | 9.78e+03 | 5.28e+04 | 2.99e+05 | **3.52e+04** | 8.19e+05 | 2.49e+06 | **4.45e+04** | 3.23e+06 | 6.71e+06 | 3.05e+04 | 5.83e+06 | 0 | 0 | 0 |
| F3 | 1.30e+03 | 5.54e+02 | 4.31e+03 | 6.80e+03 | 2.13e+03 | 1.13e+04 | 7.74e+03 | 5.78e+03 | 9.70e+03 | 3.21e+03 | 6.19e+03 | 3.39e+03 | 0 | 0 | 0 |
| F4 | 2.77e+01 | 1.03e+00 | 4.42e+01 | 1.07e+02 | **1.55e+01** | 1.48e+02 | 1.05e+02 | **1.81e+01** | 1.47e+02 | 5.09e+01 | 1.55e+01 | 7.08e+01 | 0 | 0 | 0 |
| F5 | 2.07e+01 | 2.02e+01 | 2.05e+01 | 2.07e+01 | **2.04e+01** | 2.07e+01 | 2.08e+01 | **2.05e+01** | 2.08e+01 | 7.94e-02 | 1.56e-01 | 8.58e-02 | 0 | 0 | 0 |
| F6 | 2.88e+00 | 1.07e+01 | 3.59e+00 | 7.40e+00 | 1.52e+01 | 6.10e+00 | 7.31e+00 | 1.48e+01 | 6.33e+00 | 2.20e+00 | 2.50e+00 | 1.76e+00 | 0 | 0 | 0 |
| F7 | 1.45e+00 | 0 | 5.30e-01 | 3.17e+00 | 1.96e-01 | 2.49e+00 | 5.58e+00 | 2.37e+00 | 4.51e+00 | 7.42e+00 | 5.65e+00 | 6.12e+00 | 0 | 7 | 0 |
| F8 | 2.88e+01 | 2.49e+01 | 2.61e+01 | 8.32e+01 | 5.29e+01 | 4.09e+01 | 7.76e+01 | 6.34e+01 | 4.05e+01 | 2.31e+01 | 2.62e+01 | 1.24e+01 | 0 | 0 | 0 |
| F9 | 2.28e+01 | 3.68e+01 | 1.73e+01 | 7.74e+01 | 6.47e+01 | 4.05e+01 | 7.09e+01 | 6.86e+01 | 4.20e+01 | 3.17e+01 | 2.45e+01 | 1.69e+01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| F10 | 1.48e+03 | 1.31e+03 | 1.12e+03 | 2.92e+03 | 3.21e+03 | 2.24e+03 | 3.37e+03 | 2.91e+03 | 2.28e+03 | 1.41e+03 | 8.56e+02 | 6.88e+02 | 0 | 0 | 0 |
| F11 | 3.15e+03 | 2.67e+03 | 1.92e+03 | 6.44e+03 | 4.26e+03 | 3.47e+03 | 6.10e+03 | 5.34e+03 | 3.50e+03 | 1.45e+03 | 2.13e+03 | 1.01e+03 | 0 | 0 | 0 |
| F12 | 2.38e+00 | 2.27e+00 | 1.86e+00 | 2.87e+00 | 2.82e+00 | 2.63e+00 | 2.88e+00 | 2.82e+00 | 2.67e+00 | 2.79e-01 | 3.35e-01 | 3.66e-01 | 0 | 0 | 0 |
| F13 | 4.83e-01 | 2.79e-01 | 2.54e-01 | 5.68e-01 | 4.92e-01 | 5.16e-01 | 8.97e-01 | 5.69e-01 | 6.24e-01 | 8.34e-01 | 2.15e-01 | 5.05e-01 | 0 | 0 | 0 |
| F14 | 3.55e-01 | 1.86e-01 | 2.10e-01 | 1.21e+00 | 3.01e-01 | 1.16e+00 | 8.72e+00 | 3.36e-01 | 9.83e+00 | 1.16e+01 | 1.31e-01 | 1.25e+01 | 0 | 0 | 0 |
| F15 | 1.83e+01 | 4.25e+01 | 6.23e+00 | 5.81e+01 | 2.15e+02 | 4.96e+01 | 4.99e+02 | 3.57e+02 | 7.70e+01 | 8.55e+02 | 3.46e+02 | 8.78e+01 | 0 | 0 | 0 |
| F16 | 1.09e+01 | 1.11e+01 | 1.15e+01 | 1.21e+01 | 1.22e+01 | 1.18e+01 | 1.20e+01 | 1.22e+01 | 1.20e+01 | 5.44e-01 | 6.77e-01 | 3.94e-01 | 0 | 0 | 0 |
| F17 | 3.22e+05 | 3.32e+04 | 1.94e+05 | 1.02e+06 | **7.00e+04** | 8.30e+05 | 1.16e+06 | **1.34e+05** | 1.41e+06 | 1.05e+06 | 1.36e+05 | 1.46e+06 | 0 | 0 | 0 |
| F18 | 7.93e+04 | 5.47e+04 | 5.83e+04 | 1.87e+05 | 8.38e+04 | 9.39e+04 | 3.05e+05 | 8.51e+04 | 1.12e+05 | 3.13e+05 | 1.74e+04 | 6.70e+04 | 0 | 0 | 0 |
| F19 | 4.35e+01 | 2.00e+01 | 2.02e+01 | 6.38e+02 | 3.22e+01 | 1.13e+02 | 4.40e+03 | 1.00e+03 | 1.57e+03 | 6.46e+03 | 3.44e+03 | 4.00e+03 | 0 | 0 | 0 |
| F1 | 1.16e+07 | 5.44e+05 | 1.26e+07 | 5.17e+07 | **1.25e+06** | 3.70e+07 | 4.90e+07 | **1.94e+06** | 5.58e+07 | 2.66e+07 | 1.76e+06 | 3.71e+07 | 0 | 0 | 0 |
| F20 | 8.71e+04 | 2.81e+04 | 9.65e+04 | 1.46e+05 | **8.36e+04** | 1.45e+05 | 8.31e+05 | **9.07e+04** | 1.25e+06 | 2.60e+06 | 4.37e+04 | 4.24e+06 | 0 | 0 | 0 |
| F21 | 1.72e+05 | 6.37e+03 | 4.97e+04 | 9.20e+05 | **1.79e+04** | 7.54e+05 | 2.56e+06 | **2.36e+04** | 1.14e+06 | 4.23e+06 | 1.68e+04 | 1.07e+06 | 0 | 0 | 0 |
| F22 | 1.98e+03 | 7.12e+02 | 1.65e+03 | 3.47e+03 | 1.50e+03 | 2.20e+03 | 3.98e+03 | 1.86e+03 | 2.18e+03 | 1.35e+03 | 1.45e+03 | 3.38e+02 | 0 | 0 | 0 |
| F23 | 2.25e+02 | 2.23e+02 | 2.24e+02 | 2.34e+02 | **2.23e+02** | 2.36e+02 | 2.34e+02 | **2.23e+02** | 2.34e+02 | 6.15e+00 | 2.68e-08 | 7.42e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 2.40e+02 | 2.00e+02 | 2.00e+02 | 2.54e+02 | 2.00e+02 | 2.00e+02 | 2.59e+02 | 2.00e+02 | 1.09e-02 | 1.89e+01 | 8.74e-03 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.09e+02 | 2.00e+02 | 2.00e+02 | 2.33e+02 | 2.00e+02 | 2.04e+02 | 2.31e+02 | 2.05e+02 | 6.65e+00 | 1.13e+01 | 7.66e+00 | 0 | 0 | 0 |
| F26 | 1.01e+02 | 1.01e+02 | 1.00e+02 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 1.89e+02 | 1.86e+02 | 1.80e+02 | 5.67e+01 | 6.88e+01 | 4.12e+01 | 0 | 0 | 0 |
| F27 | 6.55e+02 | 1.03e+03 | 5.97e+02 | 7.56e+02 | 1.16e+03 | 6.90e+02 | 7.53e+02 | 1.15e+03 | 6.96e+02 | 6.67e+01 | 6.92e+01 | 4.38e+01 | 0 | 0 | 0 |
| F28 | 8.75e+02 | 1.09e+03 | 9.37e+02 | 1.40e+03 | 1.42e+03 | 1.13e+03 | 1.42e+03 | 1.57e+03 | 1.31e+03 | 3.81e+02 | 3.30e+02 | 3.98e+02 | 0 | 0 | 0 |
| F29 | 9.09e+04 | 2.60e+03 | 6.08e+04 | 1.26e+06 | 9.86e+03 | 1.84e+06 | 9.46e+06 | 6.04e+05 | 5.90e+06 | 1.54e+07 | 2.30e+06 | 8.03e+06 | 0 | 0 | 0 |
| F2 | 4.08e+08 | 9.57e+01 | 7.40e+07 | 3.24e+09 | **7.05e+03** | 8.76e+08 | 3.57e+09 | **1.06e+04** | 2.28e+09 | 2.51e+09 | 1.08e+04 | 2.71e+09 | 0 | 0 | 0 |
| F30 | 5.43e+06 | 3.01e+04 | 2.16e+06 | 4.82e+07 | **1.96e+05** | 2.45e+07 | 5.02e+07 | **8.03e+05** | 4.70e+07 | 4.68e+07 | 1.20e+06 | 5.75e+07 | 0 | 0 | 0 |
| F3 | 1.11e+04 | 2.26e+03 | 1.47e+04 | 1.81e+04 | 1.57e+04 | 2.72e+04 | 1.90e+04 | 1.99e+04 | 2.78e+04 | 6.40e+03 | 2.28e+04 | 6.51e+03 | 0 | 0 | 0 |
| F4 | 1.49e+02 | 5.29e+00 | 2.18e+02 | 2.64e+02 | **7.62e+01** | 2.57e+02 | 2.88e+02 | **8.83e+01** | 2.82e+02 | 1.15e+02 | 3.78e+01 | 7.06e+01 | 0 | 0 | 0 |
| F5 | 2.09e+01 | 2.08e+01 | 2.09e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 2.10e+01 | 6.34e-02 | 5.81e-02 | 4.97e-02 | 0 | 0 | 0 |
| F6 | 9.41e+00 | 2.28e+01 | 7.85e+00 | 1.65e+01 | 3.06e+01 | 1.39e+01 | 1.58e+01 | 3.05e+01 | 1.41e+01 | 3.03e+00 | 3.68e+00 | 2.39e+00 | 0 | 0 | 0 |
| F7 | 5.42e+00 | 0 | 7.92e+00 | 1.50e+01 | **6.88e-02** | 3.51e+01 | 3.62e+01 | **1.35e+00** | 3.85e+01 | 3.56e+01 | 4.45e+00 | 3.10e+01 | 0 | 20 | 0 |
| F8 | 7.68e+01 | 5.87e+01 | 5.59e+01 | 1.33e+02 | 1.39e+02 | **7.69e+01** | 1.36e+02 | 1.39e+02 | **7.97e+01** | 4.76e+01 | 3.57e+01 | 1.80e+01 | 0 | 0 | 0 |
| F9 | 9.77e+01 | 1.17e+02 | 6.52e+01 | 2.18e+02 | 2.04e+02 | 1.02e+02 | 2.00e+02 | 2.02e+02 | 1.15e+02 | 6.25e+01 | 4.75e+01 | 4.67e+01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| F10 | 4.85e+03 | 4.24e+03 | 3.28e+03 | 6.77e+03 | 5.83e+03 | 5.13e+03 | 8.01e+03 | 5.63e+03 | 5.60e+03 | 2.95e+03 | 9.17e+02 | 2.16e+03 | 0 | 0 | 0 |
| F11 | 7.28e+03 | 5.88e+03 | 4.99e+03 | 1.36e+04 | 1.27e+04 | 6.39e+03 | 1.29e+04 | 1.07e+04 | 7.45e+03 | 2.33e+03 | 3.31e+03 | 3.38e+03 | 0 | 0 | 0 |
| F12 | 3.18e+00 | 3.22e+00 | 3.41e+00 | 4.03e+00 | 4.14e+00 | 3.90e+00 | 3.89e+00 | 4.03e+00 | 3.92e+00 | 3.98e-01 | 3.81e-01 | 3.00e-01 | 0 | 0 | 0 |
| F13 | 6.78e-01 | 3.97e-01 | 5.76e-01 | 9.36e-01 | 6.68e-01 | 7.86e-01 | 1.43e+00 | 6.52e-01 | 1.21e+00 | 8.51e-01 | 1.55e-01 | 8.93e-01 | 0 | 0 | 0 |
| F14 | 1.43e+00 | 2.41e-01 | 2.60e-01 | 2.66e+01 | **3.31e-01** | 2.56e+01 | 3.02e+01 | **1.19e+00** | 2.37e+01 | 1.66e+01 | 2.95e+00 | 1.57e+01 | 0 | 0 | 0 |
| F15 | 1.99e+02 | 1.78e+02 | 7.24e+01 | 1.80e+03 | 6.75e+02 | 2.62e+03 | 2.44e+03 | 1.03e+03 | 1.77e+04 | 1.88e+03 | 8.18e+02 | 3.20e+04 | 0 | 0 | 0 |
| F16 | 2.08e+01 | 2.05e+01 | 2.05e+01 | 2.20e+01 | 2.18e+01 | 2.17e+01 | 2.20e+01 | 2.16e+01 | 2.16e+01 | 4.64e-01 | 6.78e-01 | 4.42e-01 | 0 | 0 | 0 |
| F17 | 2.29e+06 | 2.73e+05 | 1.30e+06 | 4.52e+06 | **5.20e+05** | 3.39e+06 | 4.96e+06 | **5.37e+05** | 3.96e+06 | 2.07e+06 | 1.80e+05 | 2.30e+06 | 0 | 0 | 0 |
| F18 | 4.33e+05 | 1.32e+05 | 1.39e+05 | 1.73e+06 | 1.64e+05 | 1.76e+05 | 2.84e+06 | 1.77e+05 | 1.95e+05 | 2.76e+06 | 3.23e+04 | 6.14e+04 | 0 | 0 | 0 |
| F19 | 2.18e+02 | 5.20e+01 | 1.32e+02 | 9.10e+03 | 1.91e+02 | 3.70e+03 | 5.70e+04 | 1.85e+03 | 6.08e+03 | 1.62e+05 | 2.24e+03 | 1.17e+04 | 0 | 0 | 0 |
| F1 | 4.71e+07 | 3.43e+06 | 2.78e+07 | 1.09e+08 | **5.85e+06** | 1.02e+08 | 1.29e+08 | **7.79e+06** | 1.19e+08 | 6.00e+07 | 7.79e+06 | 6.33e+07 | 0 | 0 | 0 |
| F20 | 1.51e+05 | 4.89e+04 | 1.29e+05 | 8.58e+05 | **8.71e+04** | 2.70e+05 | 4.77e+08 | **1.04e+05** | 1.09e+07 | 9.44e+08 | 4.27e+04 | 3.05e+07 | 0 | 0 | 0 |
| F21 | 1.99e+06 | 7.77e+04 | 8.44e+05 | 4.70e+06 | **4.03e+05** | 3.00e+06 | 8.35e+06 | **5.32e+05** | 4.56e+06 | 8.27e+06 | 4.72e+05 | 5.08e+06 | 0 | 0 | 0 |
| F22 | 2.77e+03 | 2.35e+03 | 2.99e+03 | 4.99e+03 | 3.50e+03 | 4.21e+03 | 5.02e+03 | 3.87e+03 | 4.37e+03 | 1.48e+03 | 9.92e+02 | 7.50e+02 | 0 | 0 | 0 |
| F23 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.36e+02 | 2.35e+02 | 2.36e+02 | 2.37e+02 | 2.37e+02 | 2.37e+02 | 6.03e-01 | 3.50e+00 | 2.30e+00 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 3.08e+02 | 2.00e+02 | 2.00e+02 | 3.23e+02 | 2.00e+02 | 2.00e+02 | 3.27e+02 | 2.00e+02 | 1.46e-02 | 1.37e+01 | 1.68e-02 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.22e+02 | 2.00e+02 | 2.33e+02 | 2.58e+02 | 2.31e+02 | 2.27e+02 | 2.53e+02 | 2.24e+02 | 1.44e+01 | 2.11e+01 | 1.82e+01 | 0 | 0 | 0 |
| F26 | 2.00e+02 | 2.00e+02 | 2.00e+02 | 2.01e+02 | 2.01e+02 | 2.00e+02 | 2.01e+02 | 2.17e+02 | 2.00e+02 | 3.81e-01 | 6.32e+01 | 2.93e-01 | 0 | 0 | 0 |
| F27 | 1.07e+03 | 1.51e+03 | 9.86e+02 | 1.25e+03 | 1.87e+03 | **1.13e+03** | 1.26e+03 | 1.85e+03 | **1.14e+03** | 1.13e+02 | 1.48e+02 | 8.97e+01 | 0 | 0 | 0 |
| F28 | 1.98e+03 | 2.19e+03 | 1.98e+03 | 3.09e+03 | 3.42e+03 | 3.04e+03 | 3.06e+03 | 3.37e+03 | 2.93e+03 | 4.95e+02 | 8.94e+02 | 7.41e+02 | 0 | 0 | 0 |
| F29 | 1.69e+06 | 1.87e+04 | 5.33e+05 | 5.49e+07 | **5.45e+04** | 2.93e+07 | 6.15e+07 | **9.87e+04** | 4.13e+07 | 3.76e+07 | 1.64e+05 | 4.16e+07 | 0 | 0 | 0 |
| F2 | 4.44e+09 | 1.42e+03 | 4.97e+09 | 1.39e+10 | **1.59e+04** | 9.74e+09 | 1.39e+10 | **5.31e+07** | 1.18e+10 | 4.97e+09 | 2.06e+08 | 6.58e+09 | 0 | 0 | 0 |
| F30 | 6.06e+07 | 3.06e+05 | 1.53e+07 | 2.11e+08 | **8.85e+05** | 9.77e+07 | 3.11e+08 | **1.28e+06** | 1.95e+08 | 2.86e+08 | 1.38e+06 | 2.23e+08 | 0 | 0 | 0 |
| F3 | 3.10e+04 | 1.66e+04 | 3.67e+04 | 4.50e+04 | 2.51e+04 | 6.25e+04 | 4.60e+04 | 3.54e+04 | 6.16e+04 | 8.26e+03 | 2.19e+04 | 1.50e+04 | 0 | 0 | 0 |
| F4 | 5.91e+02 | 9.55e+01 | 5.99e+02 | 1.20e+03 | **1.56e+02** | 1.17e+03 | 1.22e+03 | **1.76e+02** | 1.27e+03 | 3.70e+02 | 9.26e+01 | 4.79e+02 | 0 | 0 | 0 |
| F5 | 2.11e+01 | 2.11e+01 | 2.11e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 2.12e+01 | 3.21e-02 | 3.73e-02 | 3.70e-02 | 0 | 0 | 0 |
| F6 | 3.05e+01 | 5.00e+01 | 2.91e+01 | 3.44e+01 | 6.05e+01 | 3.15e+01 | 3.49e+01 | 5.83e+01 | 3.23e+01 | 3.56e+00 | 5.92e+00 | 2.85e+00 | 0 | 0 | 0 |
| F7 | 2.62e+01 | 1.31e-03 | 1.71e+01 | 1.28e+02 | **1.80e-01** | 1.24e+02 | 1.34e+02 | **5.91e-01** | 1.23e+02 | 5.88e+01 | 9.46e-01 | 6.90e+01 | 0 | 0 | 0 |
| F8 | 1.50e+02 | 2.07e+02 | 1.46e+02 | 2.83e+02 | 2.94e+02 | 2.16e+02 | 2.84e+02 | 2.97e+02 | 2.11e+02 | 1.00e+02 | 5.06e+01 | 3.58e+01 | 0 | 0 | 0 |
| F9 | 2.39e+02 | 3.10e+02 | 1.54e+02 | 4.05e+02 | 3.76e+02 | **2.19e+02** | 3.88e+02 | 4.11e+02 | **2.37e+02** | 1.08e+02 | 9.66e+01 | 7.58e+01 | 0 | 0 | 0 |
| **D = 100** | | | | | | | | | | | | | | | |
| F10 | 1.47e+04 | 1.21e+04 | 1.18e+04 | 1.96e+04 | 1.36e+04 | 1.43e+04 | 2.24e+04 | 1.40e+04 | 1.41e+04 | 5.28e+03 | 1.29e+03 | 1.30e+03 | 0 | 0 | 0 |
| F11 | 3.00e+04 | 1.47e+04 | 1.19e+04 | 3.10e+04 | 1.73e+04 | 1.65e+04 | 3.12e+04 | 2.32e+04 | 1.86e+04 | 7.76e+02 | 8.13e+03 | 6.64e+03 | 0 | 0 | 0 |
| F12 | 4.32e+00 | 3.77e+00 | 4.23e+00 | 4.71e+00 | 4.73e+00 | 4.80e+00 | 4.74e+00 | 4.51e+00 | 4.73e+00 | 2.15e-01 | 4.11e-01 | 2.45e-01 | 0 | 0 | 0 |
| F13 | 1.06e+00 | 5.23e-01 | 2.44e+00 | 3.53e+00 | **6.82e-01** | 3.84e+00 | 3.34e+00 | **6.70e-01** | 3.76e+00 | 8.62e-01 | 9.04e-02 | 7.05e-01 | 0 | 0 | 0 |
| F14 | 9.05e+01 | 2.86e-01 | 1.16e+02 | 1.51e+02 | **3.91e-01** | 1.65e+02 | 1.51e+02 | **2.04e+01** | 1.59e+02 | 3.16e+01 | 3.02e+01 | 3.04e+01 | 0 | 0 | 0 |
| F15 | 5.39e+03 | 1.59e+03 | 1.18e+04 | 4.06e+04 | 4.90e+03 | 3.12e+04 | 6.72e+04 | 3.11e+04 | 4.31e+04 | 9.12e+04 | 8.24e+04 | 2.97e+04 | 0 | 0 | 0 |
| F16 | 4.57e+01 | 4.40e+01 | 4.31e+01 | 4.65e+01 | 4.64e+01 | 4.61e+01 | 4.63e+01 | 4.60e+01 | 4.58e+01 | 4.15e-01 | 8.78e-01 | 1.08e+00 | 0 | 0 | 0 |
| F17 | 1.86e+07 | 1.36e+06 | 1.09e+07 | 4.07e+07 | **3.56e+06** | 2.31e+07 | 4.23e+07 | **3.60e+06** | 2.17e+07 | 1.68e+07 | 1.46e+06 | 7.28e+06 | 0 | 0 | 0 |
| F18 | 8.46e+06 | 2.86e+05 | 3.69e+05 | 3.96e+07 | **3.33e+05** | 2.22e+06 | 7.17e+07 | **3.48e+05** | 2.04e+07 | 7.03e+07 | 4.95e+04 | 6.03e+07 | 0 | 0 | 0 |
| F19 | 4.81e+04 | 2.24e+02 | 6.41e+02 | 4.14e+05 | **3.44e+02** | 8.35e+03 | 2.23e+06 | **1.47e+03** | 7.36e+04 | 5.48e+06 | 2.17e+03 | 1.34e+05 | 0 | 0 | 0 |
| F1 | 2.45e+08 | 7.23e+07 | 1.92e+08 | 4.66e+08 | **1.19e+08** | 4.02e+08 | 4.53e+08 | **1.24e+08** | 4.08e+08 | 1.22e+08 | 3.62e+07 | 1.56e+08 | 0 | 0 | 0 |
| F20 | 1.06e+06 | 2.98e+05 | 5.37e+05 | 1.05e+09 | **3.85e+05** | 6.08e+07 | 9.73e+09 | **4.10e+05** | 3.14e+10 | 2.32e+10 | 6.97e+04 | 1.16e+11 | 0 | 0 | 0 |
| F21 | 2.70e+07 | 3.21e+06 | 1.52e+07 | 5.28e+07 | **8.61e+06** | 3.44e+07 | 5.56e+07 | **9.15e+06** | 3.85e+07 | 2.56e+07 | 5.11e+06 | 1.38e+07 | 0 | 0 | 0 |
| F22 | 7.38e+03 | 6.94e+03 | 6.15e+03 | 1.23e+04 | 1.03e+04 | 7.79e+03 | 3.02e+07 | 9.73e+03 | 1.01e+04 | 1.10e+08 | 2.14e+03 | 7.98e+03 | 0 | 0 | 0 |
| F23 | 2.00e+02 | 2.10e+02 | 2.00e+02 | 2.00e+02 | 2.23e+02 | 2.00e+02 | 2.00e+02 | 2.42e+02 | 2.00e+02 | 0 | 5.49e+01 | 0 | 0 | 0 | 0 |
| F24 | 2.00e+02 | 4.62e+02 | 2.00e+02 | 2.00e+02 | 5.16e+02 | 2.00e+02 | 2.00e+02 | 5.08e+02 | 2.00e+02 | 4.36e-02 | 2.64e+01 | 3.06e-02 | 0 | 0 | 0 |
| F25 | 2.00e+02 | 2.89e+02 | 2.00e+02 | 2.00e+02 | 3.30e+02 | 2.00e+02 | 2.48e+02 | 3.30e+02 | 2.18e+02 | 5.37e+01 | 2.85e+01 | 3.65e+01 | 0 | 0 | 0 |
| F26 | 2.00e+02 | 2.02e+02 | 2.00e+02 | 2.01e+02 | 2.04e+02 | 2.01e+02 | 2.03e+02 | 2.04e+02 | 2.01e+02 | 3.06e+00 | 1.70e+00 | 8.01e-01 | 0 | 0 | 0 |
| F27 | 2.35e+03 | 3.61e+03 | 2.22e+03 | 2.61e+03 | 3.90e+03 | 2.58e+03 | 2.68e+03 | 3.91e+03 | 2.59e+03 | 1.99e+02 | 2.26e+02 | 2.09e+02 | 0 | 0 | 0 |
| F28 | 7.24e+03 | 4.80e+03 | 6.06e+03 | 9.81e+03 | 9.62e+03 | 8.04e+03 | 1.03e+04 | 9.55e+03 | 8.00e+03 | 1.81e+03 | 2.50e+03 | 1.20e+03 | 0 | 0 | 0 |
| F29 | 6.13e+08 | 8.30e+06 | 9.47e+08 | 1.06e+09 | **4.54e+07** | 1.51e+09 | 1.15e+09 | **6.23e+07** | 1.64e+09 | 4.95e+08 | 7.13e+07 | 4.62e+08 | 0 | 0 | 0 |
| F2 | 3.59e+10 | 2.56e+09 | 2.88e+10 | 5.54e+10 | **6.33e+09** | 5.50e+10 | 5.64e+10 | **1.01e+10** | 5.45e+10 | 1.57e+10 | 8.15e+09 | 1.64e+10 | 0 | 0 | 0 |
| F30 | 1.93e+09 | 1.54e+07 | 4.79e+08 | 5.44e+09 | **3.15e+07** | 2.89e+09 | 5.90e+09 | **5.01e+07** | 3.45e+09 | 2.45e+09 | 5.29e+07 | 2.11e+09 | 0 | 0 | 0 |
| F3 | 1.07e+05 | 4.42e+04 | 9.87e+04 | 1.48e+05 | **8.57e+04** | 1.57e+05 | 1.44e+05 | **9.28e+04** | 1.49e+05 | 1.87e+04 | 3.81e+04 | 2.06e+04 | 0 | 0 | 0 |
| F4 | 2.60e+03 | 6.57e+02 | 3.11e+03 | 4.56e+03 | **8.39e+02** | 5.41e+03 | 4.70e+03 | **8.41e+02** | 5.55e+03 | 1.36e+03 | 1.48e+02 | 1.73e+03 | 0 | 0 | 0 |
| F5 | 2.13e+01 | 2.13e+01 | 2.13e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.14e+01 | 2.03e-02 | 1.85e-02 | 1.75e-02 | 0 | 0 | 0 |
| F6 | 8.97e+01 | 1.29e+02 | 7.70e+01 | 9.51e+01 | 1.40e+02 | **8.65e+01** | 9.52e+01 | 1.40e+02 | **8.57e+01** | 3.90e+00 | 5.09e+00 | 5.36e+00 | 0 | 0 | 0 |
| F7 | 4.11e+02 | 9.30e+00 | 3.11e+02 | 6.14e+02 | **6.85e+01** | 5.53e+02 | 6.01e+02 | **1.11e+02** | 5.54e+02 | 1.19e+02 | 1.01e+02 | 1.43e+02 | 0 | 0 | 0 |
| F8 | 5.75e+02 | 6.28e+02 | 5.02e+02 | 6.52e+02 | 6.94e+02 | 5.89e+02 | 6.84e+02 | 7.30e+02 | 5.92e+02 | 1.14e+02 | 1.03e+02 | 4.52e+01 | 0 | 0 | 0 |
| F9 | 6.53e+02 | 8.02e+02 | 5.02e+02 | 8.44e+02 | 9.75e+02 | **6.33e+02** | 9.14e+02 | 9.75e+02 | **6.39e+02** | 2.02e+02 | 1.14e+02 | 7.65e+01 | 0 | 0 | 0 |

```{=latex}
\endlandscape
```


```{=latex}
\landscape
```

### Unshifted mathematical functions

15 runs per algorithm, 50,000 evaluations, the same seeds for the three algorithms; profiles are epochs × population. **Bold** marks median and mean only for an algorithm significantly better than both others (exact paired Wilcoxon signed-rank test, Holm within suite, dimension, profile and pair, α = 0.05); otherwise nothing is bold. Values that print alike can differ beyond the three digits shown. Errors $f - f^*$; below $10^{-8}$ shown as 0. ° optimum at the origin; † noisy; ‡ declared optimum not confirmed: objective values (lower is better), no success rate; § Mishra07 at $D \ge 30$: $f^* = 0$ cannot be reached inside $[-10, 10]^D$ because $D! > 10^D$ for $D \ge 25$, so these rows are excluded from the counts in the text.

```{=latex}
\AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{2pt}}
```

**Table A21. Unshifted mathematical functions, profile 10 × 5000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 1.69e-07 | 0 | 0 | 2.10e-06 | 0 | 0 | 2.32e-06 | 0 | 1.80e-08 | 1.58e-06 | 0 | 2.89e-08 | 0 | 100 | 67 |
| Ackley01 ° | 1.02e-02 | 5.92e-02 | 2.31e-02 | **4.17e-02** | 1.51e-01 | 1.21e-01 | **4.59e-02** | 1.61e-01 | 1.58e-01 | 2.38e-02 | 8.52e-02 | 1.21e-01 | 0 | 0 | 0 |
| Alpine01 ° | 6.66e-03 | 7.51e-03 | 6.62e-03 | 1.61e-02 | 2.00e-02 | 1.33e-02 | 4.15e-02 | 5.67e-02 | 1.58e-01 | 5.02e-02 | 9.50e-02 | 3.13e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.14e+04 | -2.37e+04 | -2.31e+04 | -1.77e+04 | -2.36e+04 | -1.68e+04 | -1.61e+04 | -2.05e+04 | -1.68e+04 | 4.16e+03 | 4.56e+03 | 5.30e+03 | – | – | – |
| Brown ° | 1.09e-06 | 2.30e-06 | 1.26e-05 | **4.59e-06** | 5.07e-05 | 6.78e-05 | **8.97e-06** | 8.69e-05 | 8.84e-05 | 1.32e-05 | 8.60e-05 | 6.64e-05 | 0 | 0 | 0 |
| ChungReynolds ° | 1.60e-05 | 8.21e-05 | 5.92e-06 | 1.30e-04 | 1.83e-03 | 1.42e-03 | 3.94e-04 | 6.65e-03 | 2.95e-03 | 6.09e-04 | 1.06e-02 | 4.68e-03 | 0 | 0 | 0 |
| Cigar ° | 7.00e+02 | 4.13e+03 | 1.48e+03 | **3.50e+03** | 9.46e+03 | 9.79e+03 | **3.63e+03** | 1.69e+04 | 1.34e+04 | 1.79e+03 | 1.77e+04 | 1.39e+04 | 0 | 0 | 0 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 2.94e-01 | 0 | 3.76e-03 | 7.77e-01 | 0 | 1.46e-02 | 87 | 100 | 93 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.28e-01 | 2.40e-01 | 2.24e-01 | 4.28e-01 | 2.97e-01 | 3.17e-01 | 4.27e-01 | 2.95e-01 | 3.37e-01 | 6.73e-02 | 3.55e-02 | 8.34e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.62e-06 | 0 | 9.00e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.74e-01 | 6.76e-01 | **6.68e-01** | 7.20e-01 | 7.21e-01 | 2.19e-03 | 9.00e-02 | 8.09e-02 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 0 | 1.77e-08 | 3.97e-08 | 0 | 0 | 0 |
| EggHolder ‡ | -5.56e+03 | -7.22e+03 | -6.93e+03 | -4.14e+03 | -5.12e+03 | -4.61e+03 | -4.34e+03 | -5.39e+03 | -4.94e+03 | 8.26e+02 | 1.10e+03 | 1.21e+03 | – | – | – |
| Exponential ° | 2.00e-07 | 7.30e-07 | 1.22e-07 | 5.70e-07 | 1.62e-06 | 1.89e-06 | 7.81e-07 | 2.42e-06 | 2.14e-06 | 6.35e-07 | 1.98e-06 | 1.73e-06 | 0 | 0 | 0 |
| Griewank ° | 1.69e-02 | 8.93e-02 | 6.88e-02 | 2.85e-01 | 1.91e-01 | 2.70e-01 | 3.18e-01 | 2.36e-01 | 3.51e-01 | 2.53e-01 | 1.59e-01 | 2.55e-01 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 4.11e-05 | 0 | 0 | 1.59e-04 | 0 | 0 | 93 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -2.99e+00 | -3.00e+00 | -3.00e+00 | -2.99e+00 | -3.00e+00 | -2.99e+00 | 7.03e-03 | 4.80e-03 | 2.91e-02 | – | – | – |
| Levy03 | 1.72e-04 | 7.64e-06 | 3.13e-05 | 3.93e-04 | 3.48e-05 | 6.13e-05 | 4.66e-04 | 4.04e-05 | 7.72e-05 | 2.22e-04 | 2.38e-05 | 3.60e-05 | 0 | 0 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 4.99e+03 | 1.01e+02 | 9.55e+01 | 1.11e+06 | 1.15e+05 | 5.86e+05 | 1.36e+07 | 4.98e+05 | 6.31e+06 | 3.09e+07 | 7.81e+05 | 1.32e+07 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.50e-08 | 3.04e-08 | 2.24e-08 | 2.98e-07 | 1.09e-07 | 7.79e-08 | 9.41e-07 | 1.71e-07 | 1.38e-07 | 47 | 40 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 8.08e+02 | 9.05e+02 | 8.04e+02 | 9.12e+02 | 9.14e+02 | 9.09e+02 | 9.07e+02 | 9.14e+02 | 9.00e+02 | 2.91e+01 | 6.79e+00 | 4.01e+01 | 0 | 0 | 0 |
| OddSquare ‡ | -9.10e-01 | -7.39e-01 | -7.86e-01 | -7.36e-01 | -7.37e-01 | -7.37e-01 | -7.51e-01 | -7.10e-01 | -7.27e-01 | 4.58e-02 | 7.05e-02 | 5.40e-02 | – | – | – |
| Parsopoulos ‡ | 3.91e-09 | 9.87e-17 | 8.56e-09 | 4.13e-06 | 1.36e-09 | 3.76e-05 | 3.58e-05 | 2.03e-05 | 9.02e-05 | 6.93e-05 | 4.03e-05 | 9.22e-05 | – | – | – |
| Qing | 2.99e+00 | 1.88e+00 | 1.76e+00 | 1.88e+01 | 1.28e+01 | 3.00e+01 | 2.52e+01 | 1.59e+01 | 3.10e+01 | 1.98e+01 | 1.18e+01 | 1.90e+01 | 0 | 0 | 0 |
| Quartic † | 2.33e-04 | 3.30e-04 | 1.03e-04 | 5.41e-04 | 1.36e-03 | 4.87e-04 | 5.78e-04 | 1.57e-03 | 5.45e-04 | 3.17e-04 | 1.03e-03 | 2.66e-04 | 0 | 0 | 0 |
| Quintic | 6.42e-01 | 4.37e-01 | 2.57e-01 | 2.05e+00 | 1.43e+00 | 9.03e-01 | 2.80e+00 | 1.78e+00 | 1.38e+00 | 2.35e+00 | 1.14e+00 | 1.20e+00 | 0 | 0 | 0 |
| Rana ‡ | -3.52e+03 | -4.37e+03 | -3.50e+03 | -2.30e+03 | **-4.28e+03** | -2.67e+03 | -2.39e+03 | **-4.10e+03** | -2.79e+03 | 4.03e+02 | 4.10e+02 | 4.47e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.02e-01 | 1.03e-01 | 1.07e-01 | 1.30e-01 | 1.45e-01 | 2.58e-02 | 4.24e-02 | 4.97e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 1.56e-07 | 5.66e-06 | 7.77e-07 | **2.18e-06** | 3.20e-05 | 1.48e-05 | **4.45e-06** | 1.28e-04 | 5.31e-05 | 4.55e-06 | 3.46e-04 | 7.91e-05 | 0 | 0 | 0 |
| YaoLiu04 ° | 5.80e-03 | 9.28e-03 | 1.53e-02 | 1.06e-02 | 3.13e-02 | 2.81e-02 | 1.51e-02 | 4.14e-02 | 2.76e-02 | 1.23e-02 | 3.77e-02 | 8.34e-03 | 0 | 0 | 0 |
| Zacharov ° | 3.37e-04 | 1.76e-03 | 8.92e-04 | 1.70e-03 | 8.70e-03 | 8.36e-03 | 2.83e-03 | 1.20e-02 | 7.62e-03 | 3.34e-03 | 7.62e-03 | 5.22e-03 | 0 | 0 | 0 |
| ZeroSum ° | 1.30e+00 | 1.08e+00 | 1.20e+00 | 1.59e+00 | 1.51e+00 | 1.67e+00 | 1.66e+00 | 1.45e+00 | 1.68e+00 | 3.29e-01 | 3.10e-01 | 3.75e-01 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 1.86e-07 | 0 | 1.71e-08 | 2.06e-05 | **2.09e-08** | 1.32e-06 | 2.08e-05 | **6.85e-08** | 1.24e-06 | 1.12e-05 | 1.26e-07 | 1.01e-06 | 0 | 20 | 0 |
| Ackley01 ° | 1.13e+00 | 2.61e+00 | 2.69e+00 | **2.32e+00** | 3.29e+00 | 3.53e+00 | **2.20e+00** | 3.41e+00 | 3.51e+00 | 7.12e-01 | 6.16e-01 | 4.11e-01 | 0 | 0 | 0 |
| Alpine01 ° | 3.16e-01 | 2.29e-01 | 8.75e-01 | 1.45e+00 | 6.52e-01 | 1.85e+00 | 2.17e+00 | 7.37e-01 | 2.60e+00 | 2.66e+00 | 4.19e-01 | 1.80e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -5.58e+07 | -2.50e+08 | -2.70e+08 | -6.67e+06 | -8.94e+07 | -6.04e+07 | -1.05e+07 | -1.07e+08 | -8.20e+07 | 1.36e+07 | 7.61e+07 | 7.08e+07 | – | – | – |
| Brown ° | 7.00e-03 | 2.04e-02 | 5.77e-03 | **2.45e-02** | 5.72e-02 | 6.91e-02 | **2.59e-02** | 6.83e-02 | 7.27e-02 | 1.20e-02 | 5.71e-02 | 3.14e-02 | 0 | 0 | 0 |
| ChungReynolds ° | 4.11e+00 | 9.17e+01 | 7.48e+01 | **6.97e+01** | 5.59e+02 | 1.24e+03 | **1.01e+02** | 1.04e+03 | 1.45e+03 | 9.76e+01 | 1.17e+03 | 1.39e+03 | 0 | 0 | 0 |
| Cigar ° | 3.23e+06 | 3.64e+06 | 7.36e+06 | **4.56e+06** | 1.93e+07 | 1.66e+07 | **5.54e+06** | 1.73e+07 | 2.20e+07 | 2.96e+06 | 9.73e+06 | 1.39e+07 | 0 | 0 | 0 |
| CosineMixture | 2.26e-01 | 0 | 1.28e-01 | 6.33e+00 | **7.53e-02** | 2.84e-01 | 5.51e+00 | **9.29e-02** | 3.36e-01 | 2.18e+00 | 1.21e-01 | 1.88e-01 | 0 | 27 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 5.73e-08 | 1.37e-08 | 0 | 1.85e-07 | 6.50e-08 | 0 | 2.74e-07 | 1.50e-07 | 93 | 27 | 40 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.87e-01 | 3.44e-01 | 3.70e-01 | 6.01e-01 | 4.02e-01 | 4.43e-01 | 5.64e-01 | 4.12e-01 | 4.76e-01 | 7.85e-02 | 4.48e-02 | 9.21e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.66e-01 | 1.57e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | **1.57e-01** | 5.29e-01 | 5.95e-01 | **2.15e-01** | 1.74e-01 | 1.21e-01 | 1.42e-01 | 0 | 0 | 0 |
| DixonPrice | 9.28e-01 | 3.71e+00 | 4.31e+00 | **3.26e+00** | 6.76e+00 | 7.57e+00 | **3.35e+00** | 8.79e+00 | 1.08e+01 | 1.65e+00 | 6.05e+00 | 7.65e+00 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 1.88e-01 | 6.38e-02 | 2.14e-01 | 2.14e-01 | 2.14e-01 | 1.94e-01 | 2.40e-01 | 1.86e-01 | 5.30e-02 | 6.08e-02 | 5.83e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -7.95e+03 | -8.80e+03 | -9.16e+03 | -4.95e+03 | -6.81e+03 | -5.66e+03 | -5.30e+03 | -7.05e+03 | -5.87e+03 | 8.51e+02 | 1.11e+03 | 1.05e+03 | – | – | – |
| Exponential ° | 1.01e-04 | 2.98e-04 | 4.32e-04 | **4.17e-04** | 1.43e-03 | 1.76e-03 | **4.53e-04** | 1.57e-03 | 1.72e-03 | 2.23e-04 | 7.34e-04 | 8.44e-04 | 0 | 0 | 0 |
| Griewank ° | 1.19e-01 | 5.78e-01 | 5.22e-01 | **5.50e-01** | 7.96e-01 | 8.01e-01 | **5.39e-01** | 7.81e-01 | 7.96e-01 | 1.88e-01 | 1.11e-01 | 1.48e-01 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 5.73e-08 | 1.37e-08 | 0 | 1.85e-07 | 6.50e-08 | 0 | 2.74e-07 | 1.50e-07 | 93 | 27 | 40 |
| Katsuura ° | 6.29e+18 | 0 | 4.64e+11 | 1.03e+24 | **7.91e-01** | 1.08e+25 | 9.53e+33 | **9.34e+00** | 1.41e+29 | 3.69e+34 | 2.59e+01 | 4.22e+29 | 0 | 40 | 0 |
| LennardJones ‡ | -1.10e+01 | -1.16e+01 | -1.18e+01 | -8.75e+00 | -8.74e+00 | -9.11e+00 | -8.91e+00 | -8.95e+00 | -9.17e+00 | 1.57e+00 | 1.70e+00 | 1.97e+00 | – | – | – |
| Levy03 | 3.90e-03 | 7.08e-03 | 4.35e-03 | 2.76e-02 | 3.58e-02 | 4.20e-02 | 2.81e-02 | 5.73e-02 | 4.03e-02 | 1.85e-02 | 4.66e-02 | 3.24e-02 | 0 | 0 | 0 |
| Mishra01 | 1.40e-01 | 2.26e-04 | 8.32e-02 | 2.17e-01 | **1.55e-03** | 1.16e-01 | 2.52e-01 | **3.89e-03** | 1.30e-01 | 8.61e-02 | 3.72e-03 | 3.48e-02 | 0 | 0 | 0 |
| Mishra02 | 1.50e-01 | 1.61e-03 | 3.01e-02 | 3.23e-01 | **8.55e-03** | 1.76e-01 | 3.11e-01 | **1.29e-02** | 1.71e-01 | 1.15e-01 | 1.01e-02 | 7.23e-02 | 0 | 0 | 0 |
| Mishra07 ‡ | 2.14e+26 | 4.67e+28 | 3.90e+25 | 5.76e+36 | 1.12e+31 | 1.72e+27 | 4.96e+36 | 2.28e+31 | 6.71e+35 | 2.02e+36 | 3.81e+31 | 1.77e+36 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.93e-08 | 7.21e-08 | 1.88e-07 | 1.32e-06 | 1.51e-07 | 3.50e-07 | 4.81e-06 | 2.12e-07 | 3.76e-07 | 7 | 20 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.84e+03 | 1.91e+03 | 1.83e+03 | 1.94e+03 | 1.94e+03 | 1.95e+03 | 1.93e+03 | 1.94e+03 | 1.94e+03 | 2.90e+01 | 1.54e+01 | 3.44e+01 | 0 | 0 | 0 |
| OddSquare ‡ | -2.81e-01 | -3.27e-03 | -2.82e-01 | -7.76e-02 | -3.10e-05 | -2.19e-02 | -8.85e-02 | -3.32e-04 | -5.32e-02 | 8.06e-02 | 8.31e-04 | 7.98e-02 | – | – | – |
| Parsopoulos ‡ | 4.67e-09 | 3.88e-15 | 9.94e-11 | 1.06e-05 | 1.54e-10 | 1.89e-05 | 7.15e-05 | 1.57e-05 | 4.11e-05 | 1.39e-04 | 6.02e-05 | 5.47e-05 | – | – | – |
| Qing | 2.41e+03 | 1.41e+04 | 8.62e+03 | **1.01e+04** | 4.86e+05 | 2.70e+05 | **2.69e+04** | 4.37e+05 | 5.16e+05 | 3.81e+04 | 3.15e+05 | 5.96e+05 | 0 | 0 | 0 |
| Quartic † | 2.02e-03 | 7.05e-03 | 2.70e-03 | **3.80e-03** | 2.32e-02 | 5.78e-03 | **3.83e-03** | 2.23e-02 | 7.97e-03 | 1.21e-03 | 9.42e-03 | 5.33e-03 | 0 | 0 | 0 |
| Quintic | 1.65e+01 | 8.85e+00 | 2.14e+01 | 2.65e+01 | 1.57e+01 | 3.93e+01 | 2.80e+01 | 1.79e+01 | 3.87e+01 | 8.98e+00 | 7.13e+00 | 9.51e+00 | 0 | 0 | 0 |
| Rana ‡ | -4.26e+03 | -7.06e+03 | -4.60e+03 | -3.29e+03 | **-6.40e+03** | -3.55e+03 | -3.37e+03 | **-5.96e+03** | -3.59e+03 | 3.04e+02 | 9.85e+02 | 4.02e+02 | – | – | – |
| Salomon ° | 4.00e-01 | 4.40e-01 | 6.00e-01 | **5.10e-01** | 1.00e+00 | 9.00e-01 | **5.35e-01** | 9.87e-01 | 9.15e-01 | 1.06e-01 | 2.78e-01 | 1.43e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 3.36e-06 | 7.17e-05 | 1.27e-05 | 1.46e-04 | 1.84e-02 | 2.45e-03 | 1.06e-03 | 4.88e-02 | 6.41e-03 | 2.09e-03 | 8.27e-02 | 1.16e-02 | 0 | 0 | 0 |
| YaoLiu04 ° | 1.51e-01 | 6.19e-01 | 3.16e-01 | **4.01e-01** | 1.17e+00 | 5.86e-01 | **3.73e-01** | 1.12e+00 | 5.89e-01 | 1.16e-01 | 3.54e-01 | 1.65e-01 | 0 | 0 | 0 |
| Zacharov ° | 2.26e-01 | 1.09e+00 | 1.28e+00 | **7.89e-01** | 3.70e+00 | 2.16e+00 | **8.81e-01** | 4.65e+00 | 2.61e+00 | 5.01e-01 | 2.61e+00 | 1.10e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.51e+00 | 1.08e+00 | 1.16e+00 | 1.79e+00 | 1.44e+00 | 1.81e+00 | 2.01e+00 | 1.53e+00 | 1.93e+00 | 5.90e-01 | 3.72e-01 | 4.84e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 3.02e-05 | 3.04e-06 | 3.79e-06 | 7.18e-05 | 6.47e-06 | 7.28e-06 | 8.16e-05 | 7.79e-06 | 8.17e-06 | 4.65e-05 | 4.31e-06 | 3.23e-06 | 0 | 0 | 0 |
| Ackley01 ° | 3.78e+00 | 4.91e+00 | 4.94e+00 | **4.28e+00** | 6.48e+00 | 6.06e+00 | **4.36e+00** | 6.62e+00 | 6.14e+00 | 4.68e-01 | 9.57e-01 | 8.07e-01 | 0 | 0 | 0 |
| Alpine01 ° | 3.32e+00 | 1.87e+00 | 4.85e+00 | 6.30e+00 | 4.91e+00 | 8.52e+00 | 7.26e+00 | 5.33e+00 | 8.36e+00 | 3.14e+00 | 1.74e+00 | 2.09e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.04e+10 | -5.53e+11 | -1.67e+11 | -1.27e+09 | **-2.16e+11** | -8.63e+09 | -2.19e+09 | **-2.04e+11** | -3.71e+10 | 2.78e+09 | 1.53e+11 | 4.87e+10 | – | – | – |
| Brown ° | 1.97e-01 | 5.33e-01 | 4.69e-01 | 6.16e-01 | 1.61e+00 | 7.92e-01 | 5.61e-01 | 1.49e+00 | 9.11e-01 | 2.22e-01 | 6.26e-01 | 4.14e-01 | 0 | 0 | 0 |
| ChungReynolds ° | 2.04e+03 | 3.46e+04 | 1.24e+04 | **1.29e+04** | 1.42e+05 | 7.20e+04 | **1.56e+04** | 1.87e+05 | 1.07e+05 | 1.16e+04 | 1.59e+05 | 8.41e+04 | 0 | 0 | 0 |
| Cigar ° | 3.88e+07 | 2.18e+08 | 1.13e+08 | **8.68e+07** | 3.31e+08 | 2.21e+08 | **8.43e+07** | 3.45e+08 | 2.41e+08 | 2.40e+07 | 9.25e+07 | 7.21e+07 | 0 | 0 | 0 |
| CosineMixture | 5.99e-01 | 1.62e-02 | 1.08e+00 | 1.01e+01 | **8.97e-01** | 2.72e+00 | 7.77e+00 | **7.75e-01** | 2.90e+00 | 3.78e+00 | 3.71e-01 | 1.03e+00 | 0 | 0 | 0 |
| Csendes ° | 6.28e-08 | 6.71e-06 | 1.04e-06 | **2.81e-07** | 2.95e-05 | 5.79e-06 | **1.10e-06** | 2.94e-05 | 1.20e-05 | 2.46e-06 | 1.59e-05 | 1.47e-05 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.95e-01 | 4.36e-01 | 4.49e-01 | 6.54e-01 | **4.76e-01** | 6.12e-01 | 6.43e-01 | **4.87e-01** | 5.92e-01 | 4.39e-02 | 4.74e-02 | 6.68e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 6.27e-01 | 1.57e-01 | 6.29e-01 | 1.41e+00 | 6.27e-01 | 6.54e-01 | 1.30e+00 | 5.85e-01 | 5.58e-02 | 6.14e-01 | 1.22e-01 | 0 | 0 | 0 |
| DixonPrice | 1.47e+01 | 1.15e+02 | 5.04e+01 | **4.94e+01** | 1.74e+02 | 1.20e+02 | **4.51e+01** | 2.41e+02 | 1.34e+02 | 1.93e+01 | 1.46e+02 | 8.44e+01 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 3.81e-01 | 2.14e-01 | 3.81e-01 | 5.22e-01 | 3.81e-01 | 3.26e-01 | 4.89e-01 | 4.00e-01 | 7.99e-02 | 9.44e-02 | 1.06e-01 | 0 | 0 | 0 |
| EggHolder ‡ | -7.15e+03 | -1.22e+04 | -1.01e+04 | -6.42e+03 | -7.30e+03 | -6.54e+03 | -6.38e+03 | -7.63e+03 | -6.87e+03 | 5.45e+02 | 1.44e+03 | 9.67e+02 | – | – | – |
| Exponential ° | 2.25e-03 | 6.78e-03 | 5.54e-03 | **5.66e-03** | 1.76e-02 | 1.33e-02 | **5.79e-03** | 1.76e-02 | 1.51e-02 | 2.39e-03 | 6.08e-03 | 6.04e-03 | 0 | 0 | 0 |
| Griewank ° | 9.11e-01 | 1.06e+00 | 1.03e+00 | **1.03e+00** | 1.08e+00 | 1.07e+00 | **1.01e+00** | 1.08e+00 | 1.08e+00 | 4.11e-02 | 1.97e-02 | 3.06e-02 | 0 | 0 | 0 |
| Infinity ° | 6.28e-08 | 6.71e-06 | 1.04e-06 | **2.81e-07** | 2.95e-05 | 5.79e-06 | **1.10e-06** | 2.94e-05 | 1.20e-05 | 2.46e-06 | 1.59e-05 | 1.47e-05 | 0 | 0 | 0 |
| Katsuura ° | 1.06e+49 | 5.21e+11 | 1.82e+46 | 1.37e+66 | **1.16e+20** | 4.69e+61 | 4.44e+74 | **2.17e+25** | 1.78e+66 | 1.72e+75 | 7.91e+25 | 6.83e+66 | 0 | 0 | 0 |
| LennardJones ‡ | -1.58e+01 | -1.84e+01 | -1.75e+01 | -1.33e+01 | -1.45e+01 | -1.41e+01 | -1.27e+01 | -1.42e+01 | -1.40e+01 | 1.57e+00 | 2.15e+00 | 1.90e+00 | – | – | – |
| Levy03 | 1.18e-01 | 5.29e-01 | 1.41e-01 | **4.25e-01** | 2.78e+00 | 9.29e-01 | **4.22e-01** | 3.00e+00 | 9.22e-01 | 2.39e-01 | 1.82e+00 | 4.52e-01 | 0 | 0 | 0 |
| Mishra01 | 9.99e-01 | 1.03e-01 | 6.08e-01 | 2.02e+00 | **2.32e-01** | 1.05e+00 | 2.16e+00 | **2.52e-01** | 2.23e+00 | 7.14e-01 | 7.84e-02 | 3.25e+00 | 0 | 0 | 0 |
| Mishra02 | 1.72e+00 | 1.25e-01 | 9.67e-01 | 2.79e+00 | **3.52e-01** | 1.57e+00 | 3.47e+00 | **4.15e-01** | 3.23e+00 | 2.14e+00 | 2.29e-01 | 4.05e+00 | 0 | 0 | 0 |
| Mishra07 § | 7.04e+64 | 7.00e+64 | 7.03e+64 | 7.04e+64 | **7.02e+64** | 7.04e+64 | 7.04e+64 | **7.01e+64** | 7.03e+64 | 3.74e+56 | 8.50e+61 | 2.32e+61 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.70e-08 | 8.23e-08 | 1.44e-07 | 1.17e-07 | 4.01e-07 | 3.26e-07 | 1.61e-07 | 9.68e-07 | 5.52e-07 | 27 | 13 | 13 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.87e+03 | 2.94e+03 | 2.85e+03 | 2.96e+03 | 2.96e+03 | 2.96e+03 | 2.96e+03 | 2.96e+03 | 2.96e+03 | 2.59e+01 | 1.46e+01 | 3.27e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.43e-09 | 7.19e-16 | 2.45e-10 | 1.02e-05 | 1.56e-11 | 9.51e-06 | 3.01e-05 | 2.09e-05 | 3.14e-05 | 3.87e-05 | 5.77e-05 | 4.69e-05 | – | – | – |
| Qing | 3.04e+05 | 6.29e+06 | 6.73e+06 | **1.81e+06** | 2.42e+07 | 9.40e+06 | **2.33e+06** | 3.41e+07 | 1.17e+07 | 1.58e+06 | 2.43e+07 | 4.99e+06 | 0 | 0 | 0 |
| Quartic † | 7.63e-03 | 2.84e-02 | 9.16e-03 | **1.76e-02** | 1.04e-01 | 4.66e-02 | **1.76e-02** | 1.04e-01 | 4.41e-02 | 8.39e-03 | 4.53e-02 | 2.34e-02 | 0 | 0 | 0 |
| Quintic | 5.24e+01 | 4.80e+01 | 4.80e+01 | 7.74e+01 | 6.32e+01 | 8.23e+01 | 7.94e+01 | 6.90e+01 | 8.07e+01 | 1.52e+01 | 1.68e+01 | 2.10e+01 | 0 | 0 | 0 |
| Rana ‡ | -4.45e+03 | -8.27e+03 | -4.84e+03 | -4.10e+03 | **-6.34e+03** | -4.40e+03 | -4.14e+03 | **-6.49e+03** | -4.35e+03 | 2.39e+02 | 7.59e+02 | 2.68e+02 | – | – | – |
| Salomon ° | 1.10e+00 | 2.01e+00 | 1.72e+00 | **1.60e+00** | 2.73e+00 | 2.20e+00 | **1.59e+00** | 2.75e+00 | 2.31e+00 | 1.96e-01 | 3.94e-01 | 4.39e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 7.09e-04 | 6.17e-02 | 8.26e-03 | **1.17e-02** | 1.11e+00 | 9.01e-02 | **3.09e-02** | 5.75e+00 | 2.37e-01 | 5.05e-02 | 1.67e+01 | 2.79e-01 | 0 | 0 | 0 |
| YaoLiu04 ° | 6.52e-01 | 1.42e+00 | 7.01e-01 | **8.93e-01** | 1.92e+00 | 1.27e+00 | **9.14e-01** | 1.92e+00 | 1.21e+00 | 1.82e-01 | 3.22e-01 | 2.21e-01 | 0 | 0 | 0 |
| Zacharov ° | 4.92e+00 | 1.68e+01 | 6.21e+00 | **1.01e+01** | 3.19e+01 | 1.47e+01 | **9.83e+00** | 3.24e+01 | 1.66e+01 | 3.72e+00 | 1.10e+01 | 6.92e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.11e+00 | 1.24e+00 | 1.11e+00 | 2.10e+00 | 1.59e+00 | 1.99e+00 | 2.23e+00 | 1.65e+00 | 1.97e+00 | 6.46e-01 | 4.11e-01 | 5.75e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 1.40e-04 | 1.07e-04 | 6.89e-05 | 2.60e-04 | 2.78e-04 | **1.08e-04** | 2.71e-04 | 2.83e-04 | **1.21e-04** | 8.06e-05 | 1.48e-04 | 5.92e-05 | 0 | 0 | 0 |
| Ackley01 ° | 6.19e+00 | 9.85e+00 | 8.72e+00 | **7.82e+00** | 1.08e+01 | 9.97e+00 | **7.83e+00** | 1.11e+01 | 9.81e+00 | 8.38e-01 | 1.03e+00 | 5.63e-01 | 0 | 0 | 0 |
| Alpine01 ° | 1.42e+01 | 1.35e+01 | 1.67e+01 | 2.22e+01 | 1.86e+01 | 2.33e+01 | 2.45e+01 | 1.94e+01 | 2.45e+01 | 7.34e+00 | 3.76e+00 | 4.81e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -4.82e+13 | -4.41e+17 | -3.69e+16 | -1.86e+12 | **-2.00e+16** | -3.57e+13 | -6.94e+12 | **-1.01e+17** | -5.24e+15 | 1.29e+13 | 1.48e+17 | 1.27e+16 | – | – | – |
| Brown ° | 5.33e+00 | 8.59e+00 | 7.23e+00 | **6.57e+00** | 1.41e+01 | 9.20e+00 | **6.73e+00** | 1.61e+01 | 9.08e+00 | 1.10e+00 | 5.97e+00 | 1.65e+00 | 0 | 0 | 0 |
| ChungReynolds ° | 4.96e+05 | 4.57e+06 | 2.21e+06 | **1.56e+06** | 1.09e+07 | 5.95e+06 | **1.54e+06** | 1.32e+07 | 6.58e+06 | 7.60e+05 | 6.71e+06 | 2.97e+06 | 0 | 0 | 0 |
| Cigar ° | 6.23e+08 | 2.47e+09 | 1.32e+09 | **1.03e+09** | 2.95e+09 | 2.38e+09 | **9.88e+08** | 3.18e+09 | 2.19e+09 | 1.84e+08 | 5.93e+08 | 4.65e+08 | 0 | 0 | 0 |
| CosineMixture | 1.91e+01 | 2.32e+00 | 8.49e+00 | 2.06e+01 | **3.74e+00** | 1.05e+01 | 2.05e+01 | **3.45e+00** | 1.03e+01 | 6.20e-01 | 6.70e-01 | 1.30e+00 | 0 | 0 | 0 |
| Csendes ° | 2.06e-05 | 6.13e-04 | 1.99e-04 | **7.95e-05** | 1.30e-03 | 6.34e-04 | **8.18e-05** | 1.50e-03 | 7.32e-04 | 3.49e-05 | 7.44e-04 | 5.98e-04 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 6.82e-01 | 5.18e-01 | 5.97e-01 | 7.00e-01 | **5.46e-01** | 6.95e-01 | 7.00e-01 | **5.61e-01** | 6.81e-01 | 1.05e-02 | 3.51e-02 | 3.73e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.08e+00 | 1.41e+00 | 6.27e-01 | 2.01e+00 | 2.51e+00 | 1.41e+00 | 2.02e+00 | 3.02e+00 | 1.64e+00 | 4.66e-01 | 1.04e+00 | 6.79e-01 | 0 | 0 | 0 |
| DixonPrice | 4.50e+02 | 5.03e+03 | 3.24e+03 | **1.32e+03** | 8.47e+03 | 3.92e+03 | **1.36e+03** | 1.11e+04 | 4.74e+03 | 6.91e+02 | 6.94e+03 | 1.99e+03 | 0 | 0 | 0 |
| DropWave ° | 5.22e-01 | 7.93e-01 | 7.11e-01 | **7.11e-01** | 8.47e-01 | 8.14e-01 | **6.79e-01** | 8.41e-01 | 7.91e-01 | 6.51e-02 | 2.87e-02 | 3.41e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -9.36e+03 | -1.03e+04 | -9.36e+03 | -8.08e+03 | **-8.70e+03** | -8.10e+03 | -8.06e+03 | **-8.98e+03** | -8.23e+03 | 5.33e+02 | 6.79e+02 | 4.75e+02 | – | – | – |
| Exponential ° | 3.46e-02 | 1.06e-01 | 7.17e-02 | **6.05e-02** | 1.42e-01 | 1.15e-01 | **5.83e-02** | 1.50e-01 | 1.17e-01 | 1.48e-02 | 2.97e-02 | 2.49e-02 | 0 | 0 | 0 |
| Griewank ° | 1.18e+00 | 1.51e+00 | 1.37e+00 | **1.31e+00** | 1.85e+00 | 1.61e+00 | **1.30e+00** | 1.87e+00 | 1.63e+00 | 7.88e-02 | 2.36e-01 | 1.42e-01 | 0 | 0 | 0 |
| Infinity ° | 2.06e-05 | 6.13e-04 | 1.99e-04 | **7.95e-05** | 1.30e-03 | 6.34e-04 | **8.18e-05** | 1.50e-03 | 7.32e-04 | 3.49e-05 | 7.44e-04 | 5.98e-04 | 0 | 0 | 0 |
| Katsuura ° | 8.47e+134 | 5.74e+59 | 2.13e+136 | 7.80e+150 | **1.02e+77** | 1.36e+140 | 1.21e+160 | **7.71e+86** | 1.40e+147 | inf | 2.98e+87 | 5.42e+147 | 0 | 0 | 0 |
| LennardJones ‡ | -2.11e+01 | -2.27e+01 | -2.41e+01 | -1.70e+01 | -1.76e+01 | -1.70e+01 | -1.71e+01 | -1.69e+01 | -1.77e+01 | 2.31e+00 | 3.35e+00 | 2.94e+00 | – | – | – |
| Levy03 | 2.01e+00 | 6.44e+00 | 3.91e+00 | 5.62e+00 | 1.50e+01 | 7.35e+00 | 6.33e+00 | 1.51e+01 | 9.87e+00 | 3.69e+00 | 5.85e+00 | 5.44e+00 | 0 | 0 | 0 |
| Mishra01 | 7.73e+01 | 5.38e+00 | 7.16e+01 | 7.95e+02 | **1.43e+01** | 8.37e+02 | 2.54e+03 | **1.90e+01** | 3.26e+03 | 4.99e+03 | 1.27e+01 | 5.18e+03 | 0 | 0 | 0 |
| Mishra02 | 1.54e+02 | 5.67e+00 | 1.34e+02 | 1.24e+03 | **1.87e+01** | 8.75e+02 | 1.86e+03 | **1.85e+01** | 2.17e+03 | 2.75e+03 | 9.53e+00 | 4.22e+03 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.38e-07 | 5.22e-07 | 2.14e-07 | 1.53e-06 | 5.75e-06 | 3.40e-07 | 3.29e-06 | 1.39e-05 | 3.64e-07 | 13 | 7 | 7 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 4.89e+03 | 4.91e+03 | 4.92e+03 | 5.00e+03 | 5.00e+03 | 5.02e+03 | 4.98e+03 | 5.00e+03 | 5.01e+03 | 4.99e+01 | 3.53e+01 | 3.40e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.56e-09 | 6.03e-15 | 1.46e-10 | 7.28e-06 | 1.31e-05 | 1.85e-05 | 4.15e-05 | 2.06e-05 | 5.76e-05 | 6.05e-05 | 2.60e-05 | 6.79e-05 | – | – | – |
| Qing | 1.50e+07 | 2.94e+08 | 1.45e+08 | **7.86e+07** | 6.02e+08 | 3.49e+08 | **1.04e+08** | 9.53e+08 | 3.63e+08 | 6.17e+07 | 6.47e+08 | 1.38e+08 | 0 | 0 | 0 |
| Quartic † | 9.85e-02 | 4.25e-01 | 3.35e-01 | **1.72e-01** | 1.02e+00 | 4.37e-01 | **1.78e-01** | 1.12e+00 | 5.35e-01 | 5.25e-02 | 4.29e-01 | 2.20e-01 | 0 | 0 | 0 |
| Quintic | 1.62e+02 | 2.02e+02 | 1.28e+02 | 1.78e+02 | 2.83e+02 | 1.84e+02 | 1.79e+02 | 3.52e+02 | 1.88e+02 | 1.40e+01 | 2.04e+02 | 4.50e+01 | 0 | 0 | 0 |
| Rana ‡ | -6.72e+03 | -9.34e+03 | -6.39e+03 | -5.07e+03 | **-8.34e+03** | -5.55e+03 | -5.23e+03 | **-8.39e+03** | -5.51e+03 | 6.36e+02 | 6.60e+02 | 5.42e+02 | – | – | – |
| Salomon ° | 3.02e+00 | 6.31e+00 | 4.45e+00 | **4.28e+00** | 7.42e+00 | 5.30e+00 | **4.34e+00** | 7.36e+00 | 5.40e+00 | 6.80e-01 | 6.69e-01 | 5.47e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 1.14e-01 | 9.82e+00 | 2.04e+00 | **9.45e-01** | 2.52e+02 | 3.50e+01 | **5.43e+00** | 5.05e+03 | 3.11e+02 | 1.58e+01 | 9.31e+03 | 5.63e+02 | 0 | 0 | 0 |
| YaoLiu04 ° | 1.49e+00 | 2.68e+00 | 1.86e+00 | **1.94e+00** | 3.29e+00 | 2.50e+00 | **1.90e+00** | 3.30e+00 | 2.45e+00 | 2.10e-01 | 3.54e-01 | 3.36e-01 | 0 | 0 | 0 |
| Zacharov ° | 3.90e+01 | 9.29e+01 | 7.62e+01 | **6.23e+01** | 1.46e+02 | 9.31e+01 | **6.40e+01** | 1.51e+02 | 9.65e+01 | 1.62e+01 | 3.72e+01 | 1.73e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.23e+00 | 1.20e+00 | 1.14e+00 | 2.09e+00 | 1.58e+00 | 2.25e+00 | 2.13e+00 | 1.71e+00 | 2.29e+00 | 5.03e-01 | 3.62e-01 | 6.13e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 9.84e-04 | 1.07e-03 | 8.93e-04 | 1.58e-03 | 2.02e-03 | 1.76e-03 | 1.50e-03 | 2.22e-03 | 1.77e-03 | 3.19e-04 | 7.90e-04 | 6.84e-04 | 0 | 0 | 0 |
| Ackley01 ° | 9.64e+00 | 1.36e+01 | 1.21e+01 | **1.09e+01** | 1.48e+01 | 1.26e+01 | **1.09e+01** | 1.48e+01 | 1.29e+01 | 7.07e-01 | 6.46e-01 | 6.65e-01 | 0 | 0 | 0 |
| Alpine01 ° | 4.09e+01 | 3.83e+01 | 3.99e+01 | 5.02e+01 | 4.50e+01 | 5.23e+01 | 4.89e+01 | 4.65e+01 | 5.49e+01 | 4.82e+00 | 7.66e+00 | 9.20e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -4.08e+19 | -5.82e+24 | -7.85e+21 | -2.21e+17 | **-1.88e+23** | -2.09e+18 | -5.27e+18 | **-8.62e+23** | -7.35e+20 | 1.24e+19 | 1.65e+24 | 2.12e+21 | – | – | – |
| Brown ° | 2.25e+01 | 7.39e+01 | 3.05e+01 | **4.06e+01** | 1.37e+02 | 4.78e+01 | **3.87e+01** | 1.37e+02 | 4.81e+01 | 9.33e+00 | 5.76e+01 | 9.62e+00 | 0 | 0 | 0 |
| ChungReynolds ° | 2.04e+07 | 7.12e+07 | 6.39e+07 | **3.57e+07** | 2.12e+08 | 1.02e+08 | **4.00e+07** | 2.02e+08 | 1.27e+08 | 1.75e+07 | 7.46e+07 | 5.39e+07 | 0 | 0 | 0 |
| Cigar ° | 4.45e+09 | 1.02e+10 | 8.30e+09 | **5.80e+09** | 1.56e+10 | 9.52e+09 | **6.02e+09** | 1.47e+10 | 1.03e+10 | 1.10e+09 | 2.14e+09 | 1.69e+09 | 0 | 0 | 0 |
| CosineMixture | 3.20e+01 | 6.07e+00 | 2.22e+01 | 3.50e+01 | **7.78e+00** | 2.45e+01 | 3.49e+01 | **7.78e+00** | 2.72e+01 | 1.05e+00 | 8.40e-01 | 5.13e+00 | 0 | 0 | 0 |
| Csendes ° | 7.64e-04 | 9.04e-03 | 3.09e-03 | **2.09e-03** | 1.97e-02 | 7.84e-03 | **2.27e-03** | 2.12e-02 | 9.49e-03 | 1.23e-03 | 9.90e-03 | 6.33e-03 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 7.09e-01 | 5.96e-01 | 6.09e-01 | 7.29e-01 | **6.22e-01** | 7.29e-01 | 7.27e-01 | **6.30e-01** | 7.08e-01 | 8.20e-03 | 2.00e-02 | 4.04e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.88e+00 | 5.03e+00 | 2.53e+00 | 4.27e+00 | 7.68e+00 | 4.39e+00 | 4.32e+00 | 7.70e+00 | 4.82e+00 | 9.00e-01 | 1.51e+00 | 1.30e+00 | 0 | 0 | 0 |
| DixonPrice | 1.22e+04 | 6.49e+04 | 3.41e+04 | **2.78e+04** | 1.29e+05 | 6.79e+04 | **2.97e+04** | 1.35e+05 | 6.78e+04 | 1.09e+04 | 4.48e+04 | 2.37e+04 | 0 | 0 | 0 |
| DropWave ° | 8.48e-01 | 9.31e-01 | 9.08e-01 | **8.75e-01** | 9.46e-01 | 9.20e-01 | **8.84e-01** | 9.46e-01 | 9.22e-01 | 1.78e-02 | 8.40e-03 | 9.26e-03 | 0 | 0 | 0 |
| EggHolder ‡ | -1.15e+04 | -1.69e+04 | -1.15e+04 | -9.95e+03 | -1.12e+04 | -1.06e+04 | -1.02e+04 | -1.14e+04 | -1.05e+04 | 7.74e+02 | 1.76e+03 | 6.36e+02 | – | – | – |
| Exponential ° | 2.02e-01 | 4.06e-01 | 3.29e-01 | **2.58e-01** | 5.03e-01 | 3.96e-01 | **2.65e-01** | 5.11e-01 | 4.22e-01 | 4.60e-02 | 5.44e-02 | 6.23e-02 | 0 | 0 | 0 |
| Griewank ° | 2.13e+00 | 3.56e+00 | 3.00e+00 | **2.49e+00** | 4.43e+00 | 3.52e+00 | **2.55e+00** | 4.54e+00 | 3.77e+00 | 3.22e-01 | 7.39e-01 | 5.63e-01 | 0 | 0 | 0 |
| Infinity ° | 7.64e-04 | 9.04e-03 | 3.09e-03 | **2.09e-03** | 1.97e-02 | 7.84e-03 | **2.27e-03** | 2.12e-02 | 9.49e-03 | 1.23e-03 | 9.90e-03 | 6.33e-03 | 0 | 0 | 0 |
| Levy03 | 2.04e+01 | 3.96e+01 | 2.51e+01 | **3.45e+01** | 5.03e+01 | 4.57e+01 | **3.56e+01** | 5.03e+01 | 4.80e+01 | 1.22e+01 | 6.51e+00 | 1.58e+01 | 0 | 0 | 0 |
| Mishra01 | 5.12e+08 | 4.67e+05 | 8.09e+08 | 6.51e+11 | **3.77e+06** | 1.52e+12 | 5.72e+13 | **1.10e+07** | 4.85e+13 | 2.14e+14 | 1.45e+07 | 1.18e+14 | 0 | 0 | 0 |
| Mishra02 | 2.65e+09 | 5.97e+04 | 3.19e+10 | 2.01e+11 | **4.23e+06** | 2.11e+12 | 2.10e+13 | **1.32e+07** | 6.64e+14 | 5.25e+13 | 1.77e+07 | 1.72e+15 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.35e-07 | 3.33e-07 | 1.58e-07 | 6.93e-07 | 2.13e-06 | 5.56e-06 | 8.25e-07 | 3.95e-06 | 1.78e-05 | 7 | 20 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 8.05e+03 | 8.00e+03 | 8.06e+03 | 8.07e+03 | 8.08e+03 | 8.11e+03 | 8.07e+03 | 8.08e+03 | 8.10e+03 | 2.10e+01 | 3.10e+01 | 2.36e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 7.79e-10 | 2.96e-16 | 1.17e-09 | 2.29e-07 | 3.49e-11 | 3.07e-05 | 2.48e-05 | 4.45e-06 | 5.76e-05 | 4.50e-05 | 1.32e-05 | 1.03e-04 | – | – | – |
| Qing | 5.73e+08 | 2.57e+09 | 1.23e+09 | **1.10e+09** | 5.66e+09 | 3.07e+09 | **1.09e+09** | 6.07e+09 | 3.08e+09 | 3.67e+08 | 3.37e+09 | 1.14e+09 | 0 | 0 | 0 |
| Quartic † | 1.29e+00 | 5.22e+00 | 2.35e+00 | **2.20e+00** | 1.09e+01 | 4.11e+00 | **2.26e+00** | 1.05e+01 | 4.33e+00 | 5.77e-01 | 3.09e+00 | 1.42e+00 | 0 | 0 | 0 |
| Quintic | 3.27e+02 | 1.25e+03 | 5.24e+02 | **3.95e+02** | 2.41e+03 | 1.09e+03 | **4.86e+02** | 2.90e+03 | 1.18e+03 | 1.78e+02 | 1.46e+03 | 5.06e+02 | 0 | 0 | 0 |
| Rana ‡ | -7.81e+03 | -1.20e+04 | -8.17e+03 | -6.85e+03 | **-1.02e+04** | -6.81e+03 | -6.74e+03 | **-9.88e+03** | -6.85e+03 | 5.88e+02 | 1.36e+03 | 6.45e+02 | – | – | – |
| Salomon ° | 7.31e+00 | 1.26e+01 | 1.02e+01 | **9.06e+00** | 1.42e+01 | 1.12e+01 | **9.05e+00** | 1.42e+01 | 1.14e+01 | 7.63e-01 | 9.69e-01 | 9.66e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 2.28e+03 | 1.10e+08 | 1.05e+05 | **4.23e+04** | 3.27e+10 | 3.07e+07 | **8.67e+05** | 6.26e+12 | 1.03e+09 | 2.32e+06 | 1.41e+13 | 3.02e+09 | 0 | 0 | 0 |
| YaoLiu04 ° | 2.57e+00 | 3.95e+00 | 3.24e+00 | **3.31e+00** | 4.43e+00 | 3.86e+00 | **3.27e+00** | 4.44e+00 | 3.87e+00 | 3.61e-01 | 3.31e-01 | 3.20e-01 | 0 | 0 | 0 |
| Zacharov ° | 1.83e+02 | 3.82e+02 | 2.38e+02 | **2.47e+02** | 5.48e+02 | 3.21e+02 | **2.35e+02** | 5.40e+02 | 3.11e+02 | 3.50e+01 | 7.63e+01 | 4.40e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.40e+00 | 1.25e+00 | 1.33e+00 | 2.20e+00 | 1.63e+00 | 2.19e+00 | 2.23e+00 | 1.80e+00 | 2.28e+00 | 6.41e-01 | 5.50e-01 | 6.84e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 3.52e-03 | 3.88e-03 | 5.60e-03 | 5.19e-03 | 6.76e-03 | 9.53e-03 | 5.53e-03 | 6.62e-03 | 9.05e-03 | 1.56e-03 | 1.54e-03 | 2.12e-03 | 0 | 0 | 0 |
| Ackley01 ° | 1.24e+01 | 1.62e+01 | 1.49e+01 | **1.38e+01** | 1.73e+01 | 1.53e+01 | **1.38e+01** | 1.71e+01 | 1.53e+01 | 5.42e-01 | 4.91e-01 | 3.33e-01 | 0 | 0 | 0 |
| Alpine01 ° | 7.87e+01 | 7.44e+01 | 8.93e+01 | 9.98e+01 | **8.82e+01** | 1.06e+02 | 1.02e+02 | **8.84e+01** | 1.09e+02 | 1.20e+01 | 6.46e+00 | 1.25e+01 | 0 | 0 | 0 |
| Alpine02 ‡ | -3.98e+25 | -6.36e+32 | -2.64e+27 | -1.67e+20 | **-9.41e+29** | -1.33e+22 | -2.69e+24 | **-6.71e+31** | -1.82e+26 | 1.03e+25 | 1.75e+32 | 6.79e+26 | – | – | – |
| Brown ° | 1.18e+02 | 2.87e+02 | 1.56e+02 | **1.53e+02** | 6.13e+02 | 2.12e+02 | **1.58e+02** | 6.39e+02 | 2.13e+02 | 2.68e+01 | 2.68e+02 | 4.61e+01 | 0 | 0 | 0 |
| ChungReynolds ° | 2.04e+08 | 9.61e+08 | 5.03e+08 | **3.06e+08** | 1.52e+09 | 7.36e+08 | **3.24e+08** | 1.48e+09 | 8.05e+08 | 6.94e+07 | 2.60e+08 | 2.79e+08 | 0 | 0 | 0 |
| Cigar ° | 1.37e+10 | 2.83e+10 | 2.00e+10 | **1.74e+10** | 3.68e+10 | 2.99e+10 | **1.75e+10** | 3.76e+10 | 2.91e+10 | 3.22e+09 | 6.09e+09 | 4.25e+09 | 0 | 0 | 0 |
| CosineMixture | 5.30e+01 | 1.25e+01 | 4.13e+01 | 5.59e+01 | **1.39e+01** | 5.26e+01 | 5.55e+01 | **1.39e+01** | 5.07e+01 | 1.24e+00 | 8.55e-01 | 4.84e+00 | 0 | 0 | 0 |
| Csendes ° | 8.19e-03 | 4.83e-02 | 3.32e-02 | **1.75e-02** | 1.05e-01 | 6.18e-02 | **1.81e-02** | 1.02e-01 | 6.05e-02 | 6.45e-03 | 3.84e-02 | 1.53e-02 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 7.32e-01 | 6.37e-01 | 7.32e-01 | 7.44e-01 | **6.81e-01** | 7.44e-01 | 7.45e-01 | **6.82e-01** | 7.45e-01 | 7.01e-03 | 2.69e-02 | 7.01e-03 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 7.92e+00 | 1.13e+01 | 7.81e+00 | 1.08e+01 | 1.57e+01 | 1.28e+01 | 1.07e+01 | 1.42e+01 | 1.24e+01 | 1.60e+00 | 1.67e+00 | 2.27e+00 | 0 | 0 | 0 |
| DixonPrice | 1.10e+05 | 4.47e+05 | 2.85e+05 | **2.02e+05** | 7.60e+05 | 4.36e+05 | **1.89e+05** | 7.38e+05 | 4.61e+05 | 4.56e+04 | 1.72e+05 | 1.21e+05 | 0 | 0 | 0 |
| DropWave ° | 9.46e-01 | 9.68e-01 | 9.61e-01 | **9.52e-01** | 9.77e-01 | 9.69e-01 | **9.54e-01** | 9.75e-01 | 9.69e-01 | 5.00e-03 | 3.87e-03 | 3.30e-03 | 0 | 0 | 0 |
| EggHolder ‡ | -1.40e+04 | -1.53e+04 | -1.40e+04 | -1.25e+04 | -1.36e+04 | -1.28e+04 | -1.25e+04 | -1.34e+04 | -1.26e+04 | 8.85e+02 | 1.12e+03 | 8.96e+02 | – | – | – |
| Exponential ° | 5.11e-01 | 8.07e-01 | 6.74e-01 | **5.83e-01** | 8.58e-01 | 7.42e-01 | **5.90e-01** | 8.58e-01 | 7.49e-01 | 3.94e-02 | 2.66e-02 | 4.83e-02 | 0 | 0 | 0 |
| Griewank ° | 4.58e+00 | 8.53e+00 | 6.60e+00 | **5.38e+00** | 9.79e+00 | 7.78e+00 | **5.48e+00** | 1.03e+01 | 8.01e+00 | 4.82e-01 | 1.31e+00 | 1.11e+00 | 0 | 0 | 0 |
| Infinity ° | 8.19e-03 | 4.83e-02 | 3.32e-02 | **1.75e-02** | 1.05e-01 | 6.18e-02 | **1.81e-02** | 1.02e-01 | 6.05e-02 | 6.45e-03 | 3.84e-02 | 1.53e-02 | 0 | 0 | 0 |
| Levy03 | 6.15e+01 | 1.07e+02 | 9.23e+01 | **9.67e+01** | 1.33e+02 | 1.33e+02 | **9.68e+01** | 1.34e+02 | 1.29e+02 | 2.43e+01 | 1.34e+01 | 1.75e+01 | 0 | 0 | 0 |
| Mishra01 | 2.34e+28 | 1.90e+16 | 2.56e+30 | 4.29e+31 | **6.03e+18** | 1.75e+33 | 5.15e+34 | **4.81e+21** | 2.81e+35 | 1.82e+35 | 1.22e+22 | 6.71e+35 | 0 | 0 | 0 |
| Mishra02 | 6.27e+26 | 3.20e+17 | 3.72e+31 | 6.84e+31 | **4.23e+19** | 1.92e+33 | 5.60e+33 | **6.24e+21** | 7.83e+38 | 1.09e+34 | 1.90e+22 | 3.03e+39 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 4.87e-07 | 3.64e-07 | 1.26e-07 | 5.98e-07 | 3.38e-06 | 7.64e-06 | 7.30e-07 | 1.01e-05 | 2.46e-05 | 7 | 7 | 13 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.15e-08 | 0 | 0 | 4.37e-08 | 100 | 100 | 93 |
| NeedleEye ° | 1.20e+04 | 1.20e+04 | 1.21e+04 | 1.21e+04 | 1.22e+04 | 1.22e+04 | 1.21e+04 | 1.22e+04 | 1.22e+04 | 4.36e+01 | 5.25e+01 | 4.06e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 6.63e-09 | 2.53e-15 | 1.64e-09 | 2.15e-06 | 1.25e-10 | 2.31e-05 | 1.67e-05 | 1.50e-05 | 8.55e-05 | 3.97e-05 | 4.85e-05 | 1.41e-04 | – | – | – |
| Qing | 3.58e+09 | 1.54e+10 | 8.26e+09 | **5.97e+09** | 2.12e+10 | 1.37e+10 | **5.94e+09** | 2.32e+10 | 1.41e+10 | 1.69e+09 | 6.48e+09 | 3.43e+09 | 0 | 0 | 0 |
| Quartic † | 8.06e+00 | 3.36e+01 | 2.00e+01 | **1.25e+01** | 5.09e+01 | 3.00e+01 | **1.31e+01** | 5.25e+01 | 3.12e+01 | 3.63e+00 | 1.32e+01 | 7.90e+00 | 0 | 0 | 0 |
| Quintic | 1.19e+03 | 7.61e+03 | 5.24e+03 | **2.28e+03** | 1.40e+04 | 7.24e+03 | **2.36e+03** | 1.33e+04 | 7.82e+03 | 6.96e+02 | 4.75e+03 | 1.94e+03 | 0 | 0 | 0 |
| Rana ‡ | -1.01e+04 | -1.54e+04 | -1.01e+04 | -7.93e+03 | **-1.18e+04** | -8.25e+03 | -8.09e+03 | **-1.20e+04** | -8.54e+03 | 9.55e+02 | 1.79e+03 | 7.82e+02 | – | – | – |
| Salomon ° | 1.29e+01 | 1.84e+01 | 1.60e+01 | **1.45e+01** | 2.15e+01 | 1.77e+01 | **1.46e+01** | 2.13e+01 | 1.79e+01 | 1.09e+00 | 2.00e+00 | 1.04e+00 | 0 | 0 | 0 |
| XinSheYang01 † | 5.80e+12 | 2.28e+17 | 1.43e+14 | **4.05e+16** | 1.32e+23 | 1.14e+19 | **7.14e+16** | 5.79e+26 | 1.36e+22 | 1.02e+17 | 2.08e+27 | 5.05e+22 | 0 | 0 | 0 |
| YaoLiu04 ° | 3.54e+00 | 4.36e+00 | 4.31e+00 | 4.47e+00 | 5.02e+00 | 4.98e+00 | 4.51e+00 | 4.96e+00 | 5.04e+00 | 6.39e-01 | 3.49e-01 | 4.27e-01 | 0 | 0 | 0 |
| Zacharov ° | 4.65e+02 | 8.02e+02 | 5.67e+02 | **5.35e+02** | 1.01e+03 | 6.58e+02 | **5.48e+02** | 1.07e+03 | 6.75e+02 | 6.26e+01 | 1.74e+02 | 1.00e+02 | 0 | 0 | 0 |
| ZeroSum ° | 1.13e+00 | 1.19e+00 | 1.07e+00 | 1.96e+00 | 2.04e+00 | 2.28e+00 | 2.19e+00 | 1.96e+00 | 2.61e+00 | 8.46e-01 | 5.91e-01 | 1.20e+00 | 0 | 0 | 0 |

**Table A22. Unshifted mathematical functions, profile 25 × 2000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 1.63e-07 | 0 | 0 | 4.25e-07 | 0 | 0 | 80 | 100 | 100 |
| Ackley01 ° | 4.16e-06 | 2.67e-05 | 5.31e-05 | **1.67e-05** | 8.85e-05 | 2.99e-04 | **2.23e-05** | 1.10e-04 | 5.13e-04 | 1.70e-05 | 1.09e-04 | 3.81e-04 | 0 | 0 | 0 |
| Alpine01 ° | 3.78e-04 | 7.38e-06 | 3.36e-04 | 9.10e-04 | **4.69e-05** | 9.81e-04 | 1.22e-03 | **6.80e-05** | 2.71e-03 | 1.21e-03 | 6.47e-05 | 6.35e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.22e+04 | -2.37e+04 | -2.36e+04 | -1.77e+04 | -2.37e+04 | -2.35e+04 | -1.74e+04 | -2.24e+04 | -2.14e+04 | 4.33e+03 | 3.30e+03 | 3.89e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 4.17e-05 | 1.90e-02 | 1.11e-02 | **3.71e-04** | 1.17e-01 | 2.73e-01 | **1.28e-03** | 8.96e-01 | 4.61e-01 | 1.49e-03 | 1.81e+00 | 5.55e-01 | 0 | 0 | 0 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.48e-01 | 1.90e-01 | 2.40e-01 | 3.25e-01 | 2.61e-01 | 2.78e-01 | 3.27e-01 | 2.60e-01 | 3.00e-01 | 5.48e-02 | 2.50e-02 | 6.47e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | **1.57e-01** | 1.57e-01 | 1.57e-01 | **1.57e-01** | 1.57e-01 | 1.31e-06 | 0 | 2.36e-08 | 0 | 0 | 0 |
| DixonPrice | 2.98e-02 | 5.74e-03 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.24e-01 | 6.27e-01 | 6.67e-01 | 1.64e-01 | 1.73e-01 | 4.44e-05 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 0 | 0 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -6.23e+03 | -7.98e+03 | -7.15e+03 | -5.32e+03 | -6.74e+03 | -5.53e+03 | -5.23e+03 | -6.87e+03 | -5.32e+03 | 7.75e+02 | 6.12e+02 | 1.38e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 2.31e-06 | 3.35e-02 | 4.18e-02 | 1.15e-01 | 9.11e-02 | 8.37e-02 | 1.58e-01 | 9.09e-02 | 1.55e-01 | 1.65e-01 | 4.56e-02 | 1.83e-01 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 8.29e-03 | 2.85e-10 | 6.70e-03 | – | – | – |
| Levy03 | 1.34e-04 | 0 | 6.40e-06 | 2.43e-04 | **0** | 1.20e-05 | 2.88e-04 | **0** | 1.34e-05 | 1.21e-04 | 0 | 5.00e-06 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 4.93e-01 | 2.07e+01 | 2.00e+02 | 1.70e+05 | 1.34e+05 | 2.14e+04 | 3.91e+06 | 5.31e+05 | 1.28e+06 | 1.13e+07 | 9.23e+05 | 3.08e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.25e-08 | 5.18e-08 | 0 | 4.37e-08 | 1.62e-07 | 3.02e-08 | 7.23e-08 | 4.14e-07 | 7.83e-08 | 47 | 33 | 60 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 6.03e+02 | 6.03e+02 | 7.03e+02 | 8.02e+02 | 8.07e+02 | 8.02e+02 | 7.84e+02 | 8.13e+02 | 8.39e+02 | 1.16e+02 | 1.19e+02 | 6.66e+01 | 0 | 0 | 0 |
| OddSquare ‡ | -9.06e-01 | -7.43e-01 | -7.41e-01 | -7.37e-01 | -7.42e-01 | -7.40e-01 | -7.51e-01 | -7.01e-01 | -7.40e-01 | 4.42e-02 | 8.37e-02 | 1.17e-03 | – | – | – |
| Parsopoulos ‡ | 2.84e-09 | 4.05e-25 | 4.00e-13 | 7.09e-06 | 1.23e-17 | 1.34e-05 | 3.73e-05 | 7.47e-06 | 5.74e-05 | 6.69e-05 | 2.59e-05 | 9.28e-05 | – | – | – |
| Qing | 2.87e-01 | 2.16e-06 | 6.77e-02 | 1.47e+00 | **1.84e-04** | 9.68e-01 | 2.68e+00 | **1.16e-03** | 1.64e+00 | 3.14e+00 | 2.59e-03 | 1.71e+00 | 0 | 0 | 0 |
| Quartic † | 1.16e-04 | 2.01e-04 | 9.87e-05 | 3.68e-04 | 9.27e-04 | 3.61e-04 | 3.66e-04 | 9.79e-04 | 4.40e-04 | 1.64e-04 | 5.45e-04 | 2.91e-04 | 0 | 0 | 0 |
| Quintic | 3.68e-01 | 1.77e-04 | 8.79e-02 | 9.33e-01 | **2.13e-03** | 1.51e-01 | 1.34e+00 | **3.57e-03** | 3.22e-01 | 1.17e+00 | 4.86e-03 | 5.40e-01 | 0 | 0 | 0 |
| Rana ‡ | -4.15e+03 | -4.45e+03 | -4.09e+03 | -3.06e+03 | **-4.40e+03** | -3.41e+03 | -3.21e+03 | **-4.40e+03** | -3.26e+03 | 5.19e+02 | 4.02e+01 | 6.39e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.27e-01 | 9.99e-02 | 0 | 4.58e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 4.01e-07 | 0 | 3.42e-08 | 1.07e-06 | 2.07e-08 | 1.28e-07 | 2.00e-06 | 3.09e-08 | 87 | 7 | 60 |
| YaoLiu04 ° | 7.49e-06 | 8.42e-05 | 7.90e-05 | **2.30e-05** | 4.01e-04 | 3.72e-04 | **2.45e-05** | 3.84e-04 | 5.28e-04 | 1.24e-05 | 2.83e-04 | 4.63e-04 | 0 | 0 | 0 |
| Zacharov ° | 6.63e-08 | 2.13e-05 | 3.21e-07 | **1.73e-07** | 6.30e-05 | 7.68e-06 | **1.85e-07** | 7.29e-05 | 4.02e-05 | 1.03e-07 | 4.44e-05 | 9.29e-05 | 0 | 0 | 0 |
| ZeroSum ° | 1.13e+00 | 1.03e+00 | 1.09e+00 | 1.77e+00 | 1.42e+00 | 1.40e+00 | 1.79e+00 | 1.48e+00 | 1.45e+00 | 4.04e-01 | 3.35e-01 | 2.73e-01 | 0 | 0 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 1.26e-08 | 0 | 0 | 2.83e-07 | 0 | 0 | 5.25e-06 | 0 | 0 | 7.10e-06 | 0 | 0 | 0 | 100 | 87 |
| Ackley01 ° | 3.63e-03 | 1.92e-02 | 3.36e-02 | **5.39e-03** | 1.06e-01 | 6.50e-02 | **6.49e-03** | 4.91e-01 | 7.25e-02 | 2.45e-03 | 6.91e-01 | 3.05e-02 | 0 | 0 | 0 |
| Alpine01 ° | 2.77e-03 | 3.32e-03 | 4.88e-03 | 6.95e-03 | 8.32e-03 | 1.84e-02 | 6.42e-03 | 1.29e-02 | 1.37e-01 | 1.86e-03 | 1.33e-02 | 2.17e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -8.27e+07 | -2.64e+08 | -2.44e+08 | -7.21e+06 | -1.58e+08 | -1.08e+08 | -1.66e+07 | -1.44e+08 | -1.15e+08 | 2.21e+07 | 8.94e+07 | 7.49e+07 | – | – | – |
| Brown ° | 2.80e-07 | 1.04e-05 | 3.36e-05 | **7.22e-07** | 4.40e-05 | 9.45e-05 | **7.48e-07** | 7.40e-05 | 9.76e-05 | 3.88e-07 | 8.89e-05 | 5.28e-05 | 0 | 0 | 0 |
| ChungReynolds ° | 1.28e-08 | 2.22e-05 | 5.75e-04 | **5.47e-08** | 3.40e-04 | 1.51e-03 | **2.44e-07** | 6.19e-04 | 4.82e-03 | 3.45e-07 | 6.82e-04 | 9.01e-03 | 0 | 0 | 0 |
| Cigar ° | 4.06e+01 | 1.93e+03 | 4.45e+03 | **1.71e+02** | 6.80e+03 | 1.46e+04 | **2.37e+02** | 1.70e+04 | 2.39e+04 | 1.81e+02 | 3.11e+04 | 2.72e+04 | 0 | 0 | 0 |
| CosineMixture | 2.84e-02 | 0 | 5.23e-02 | 1.31e-01 | **0** | 6.72e-02 | 1.24e-01 | **0** | 8.27e-02 | 5.04e-02 | 0 | 3.44e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.40e-01 | 2.83e-01 | 3.15e-01 | 3.88e-01 | **3.12e-01** | 3.62e-01 | 3.80e-01 | **3.12e-01** | 3.73e-01 | 1.90e-02 | 1.41e-02 | 7.24e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.01e-01 | 6.27e-01 | 1.57e-01 | 2.89e-01 | 6.48e-01 | 2.19e-01 | 1.75e-01 | 2.43e-01 | 1.65e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.68e-01 | 6.75e-01 | **6.68e-01** | 9.04e-01 | 7.12e-01 | **6.68e-01** | 1.09e+00 | 7.35e-01 | 1.06e-03 | 6.11e-01 | 7.73e-02 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 2.14e-01 | 2.14e-01 | 8.38e-02 | 2.81e-01 | 1.63e-01 | 5.30e-02 | 8.43e-02 | 7.30e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.04e+04 | -1.40e+04 | -1.08e+04 | -6.05e+03 | -1.08e+04 | -8.60e+03 | -6.57e+03 | -1.03e+04 | -7.85e+03 | 1.59e+03 | 2.27e+03 | 2.35e+03 | – | – | – |
| Exponential ° | 0 | 1.12e-07 | 1.20e-06 | **1.17e-08** | 6.91e-07 | 1.94e-06 | **1.97e-08** | 1.08e-06 | 2.79e-06 | 1.54e-08 | 8.81e-07 | 2.14e-06 | 33 | 0 | 0 |
| Griewank ° | 2.57e-05 | 5.14e-04 | 5.83e-03 | 1.31e-02 | 1.05e-02 | 3.55e-02 | 2.60e-02 | 1.31e-02 | 3.70e-02 | 4.44e-02 | 1.36e-02 | 2.35e-02 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 1.61e-02 | 0 | 0 | 1.39e-01 | 0 | 0 | 2.67e-01 | 100 | 100 | 20 |
| LennardJones ‡ | -1.21e+01 | -1.23e+01 | -1.23e+01 | -1.11e+01 | -1.13e+01 | -1.13e+01 | -1.08e+01 | -1.03e+01 | -1.07e+01 | 9.37e-01 | 2.34e+00 | 1.65e+00 | – | – | – |
| Levy03 | 8.05e-04 | 6.30e-06 | 4.75e-05 | 1.32e-03 | 2.85e-05 | 8.64e-05 | 1.36e-03 | 1.44e-04 | 9.25e-05 | 3.85e-04 | 2.68e-04 | 2.84e-05 | 0 | 0 | 0 |
| Mishra01 | 1.00e-01 | 0 | 3.47e-02 | 1.82e-01 | **0** | 6.10e-02 | 1.87e-01 | **0** | 6.46e-02 | 5.76e-02 | 0 | 2.20e-02 | 0 | 100 | 0 |
| Mishra02 | 1.13e-01 | 4.53e-08 | 3.86e-02 | 2.46e-01 | **4.53e-08** | 8.97e-02 | 3.44e-01 | **4.53e-08** | 2.06e-01 | 4.25e-01 | 0 | 4.60e-01 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.57e+25 | 2.57e+27 | 4.85e+24 | 8.71e+27 | 3.04e+29 | 7.68e+26 | 8.88e+28 | 6.24e+29 | 5.23e+30 | 1.70e+29 | 9.09e+29 | 2.02e+31 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 0 | 2.68e-08 | 0 | 3.27e-07 | 1.36e-07 | 7.70e-08 | 1.03e-06 | 1.90e-07 | 1.74e-07 | 53 | 27 | 53 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.70e+03 | 1.71e+03 | 1.80e+03 | 1.81e+03 | 1.82e+03 | 1.91e+03 | 1.84e+03 | 1.85e+03 | 1.88e+03 | 8.92e+01 | 6.54e+01 | 5.92e+01 | 0 | 0 | 0 |
| OddSquare ‡ | -7.37e-01 | -1.50e-01 | -7.38e-01 | -7.33e-01 | -2.22e-02 | -3.91e-01 | -6.28e-01 | -5.54e-02 | -4.78e-01 | 1.49e-01 | 5.70e-02 | 1.32e-01 | – | – | – |
| Parsopoulos ‡ | 3.76e-10 | 2.64e-24 | 2.14e-11 | 1.89e-05 | 2.95e-15 | 1.17e-07 | 3.94e-05 | 2.68e-05 | 3.19e-05 | 4.99e-05 | 6.31e-05 | 7.40e-05 | – | – | – |
| Qing | 1.65e+01 | 8.11e+00 | 1.71e+00 | 6.06e+01 | 1.96e+01 | 5.23e+01 | 5.89e+01 | 2.71e+01 | 8.73e+01 | 3.23e+01 | 2.09e+01 | 7.73e+01 | 0 | 0 | 0 |
| Quartic † | 3.57e-04 | 3.08e-03 | 4.49e-04 | 7.46e-04 | 6.46e-03 | 1.18e-03 | 9.23e-04 | 6.81e-03 | 1.47e-03 | 5.68e-04 | 2.74e-03 | 9.18e-04 | 0 | 0 | 0 |
| Quintic | 2.87e+00 | 1.89e-01 | 6.80e-01 | 5.59e+00 | **4.54e-01** | 3.92e+00 | 5.28e+00 | **6.24e-01** | 5.30e+00 | 1.74e+00 | 4.47e-01 | 4.28e+00 | 0 | 0 | 0 |
| Rana ‡ | -4.93e+03 | -9.09e+03 | -4.73e+03 | -4.04e+03 | **-9.02e+03** | -3.73e+03 | -4.00e+03 | **-9.03e+03** | -3.85e+03 | 4.41e+02 | 3.65e+01 | 5.31e+02 | – | – | – |
| Salomon ° | 2.00e-01 | 2.00e-01 | 2.00e-01 | 2.00e-01 | 3.00e-01 | 3.00e-01 | 2.00e-01 | 3.04e-01 | 2.60e-01 | 2.22e-08 | 6.04e-02 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.88e-06 | 1.41e-07 | **0** | 2.56e-03 | 5.36e-07 | **1.20e-08** | 3.57e-02 | 1.40e-06 | 2.04e-08 | 7.43e-02 | 2.33e-06 | 73 | 0 | 0 |
| YaoLiu04 ° | 4.82e-03 | 1.71e-01 | 4.73e-02 | **1.01e-02** | 4.29e-01 | 8.95e-02 | **1.35e-02** | 4.75e-01 | 9.05e-02 | 8.47e-03 | 2.32e-01 | 3.10e-02 | 0 | 0 | 0 |
| Zacharov ° | 7.31e-03 | 1.67e-01 | 1.71e-02 | 2.09e-02 | 1.25e+00 | 5.74e-02 | 2.19e-02 | 1.18e+00 | 6.51e-02 | 1.22e-02 | 7.14e-01 | 3.61e-02 | 0 | 0 | 0 |
| ZeroSum ° | 1.20e+00 | 1.24e+00 | 1.13e+00 | 2.03e+00 | 1.64e+00 | 1.58e+00 | 2.14e+00 | 1.72e+00 | 1.62e+00 | 6.02e-01 | 3.88e-01 | 4.97e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 7.96e-07 | 0 | 0 | 2.48e-06 | **0** | 2.48e-08 | 8.85e-06 | **0** | 1.22e-07 | 1.14e-05 | 0 | 1.95e-07 | 0 | 93 | 27 |
| Ackley01 ° | 4.30e-02 | 1.60e+00 | 5.14e-01 | **6.10e-02** | 2.57e+00 | 1.14e+00 | **7.02e-02** | 2.66e+00 | 1.27e+00 | 2.42e-02 | 7.87e-01 | 5.87e-01 | 0 | 0 | 0 |
| Alpine01 ° | 1.32e-02 | 7.19e-02 | 3.60e-02 | 2.24e-02 | 2.06e-01 | 3.17e-01 | 7.74e-02 | 2.52e-01 | 5.23e-01 | 1.27e-01 | 1.48e-01 | 4.93e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -3.63e+11 | -2.37e+12 | -9.53e+11 | -6.79e+08 | -2.96e+11 | -1.14e+11 | -2.83e+10 | -4.51e+11 | -2.47e+11 | 9.32e+10 | 5.67e+11 | 3.16e+11 | – | – | – |
| Brown ° | 1.87e-05 | 6.84e-03 | 2.11e-03 | **7.56e-05** | 1.55e-02 | 5.82e-03 | **8.70e-05** | 1.82e-02 | 6.44e-03 | 4.55e-05 | 9.02e-03 | 3.23e-03 | 0 | 0 | 0 |
| ChungReynolds ° | 3.87e-04 | 4.27e-01 | 2.92e+00 | **3.16e-03** | 1.14e+01 | 5.50e+00 | **3.92e-03** | 2.32e+01 | 9.53e+00 | 3.34e-03 | 2.32e+01 | 8.74e+00 | 0 | 0 | 0 |
| Cigar ° | 1.34e+04 | 7.20e+05 | 7.78e+05 | **3.04e+04** | 2.87e+06 | 1.62e+06 | **3.11e+04** | 3.23e+06 | 1.75e+06 | 1.39e+04 | 1.95e+06 | 7.52e+05 | 0 | 0 | 0 |
| CosineMixture | 3.73e-01 | 0 | 2.45e-01 | 5.11e-01 | **0** | 3.81e-01 | 5.10e-01 | **6.75e-05** | 4.96e-01 | 7.97e-02 | 2.61e-04 | 3.12e-01 | 0 | 93 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.52e-08 | 0 | 0 | 1.13e-07 | 0 | 100 | 53 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.64e-01 | 3.20e-01 | 3.79e-01 | 4.30e-01 | **3.35e-01** | 4.18e-01 | 4.53e-01 | **3.34e-01** | 4.43e-01 | 6.48e-02 | 7.05e-03 | 7.61e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 3.99e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.12e-01 | 1.31e+00 | 5.86e-01 | 5.89e-02 | 2.76e-01 | 1.24e-01 | 0 | 0 | 0 |
| DixonPrice | 6.77e-01 | 4.06e+00 | 1.02e+00 | **7.33e-01** | 7.07e+00 | 2.77e+00 | **7.64e-01** | 8.44e+00 | 3.14e+00 | 9.77e-02 | 3.34e+00 | 1.71e+00 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 3.81e-01 | 2.14e-01 | 2.14e-01 | 3.81e-01 | 2.14e-01 | 2.14e-01 | 4.44e-01 | 2.70e-01 | 0 | 8.53e-02 | 8.11e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.39e+04 | -1.67e+04 | -1.45e+04 | -7.78e+03 | -9.99e+03 | -6.99e+03 | -8.27e+03 | -1.03e+04 | -7.73e+03 | 2.10e+03 | 2.48e+03 | 2.42e+03 | – | – | – |
| Exponential ° | 9.84e-07 | 9.72e-05 | 8.54e-05 | **2.81e-06** | 2.84e-04 | 1.17e-04 | **2.87e-06** | 2.87e-04 | 1.42e-04 | 1.28e-06 | 1.28e-04 | 6.23e-05 | 0 | 0 | 0 |
| Griewank ° | 1.24e-03 | 8.36e-02 | 8.52e-02 | **4.00e-03** | 2.20e-01 | 1.30e-01 | **1.74e-02** | 2.33e-01 | 1.38e-01 | 2.18e-02 | 1.04e-01 | 4.20e-02 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.52e-08 | 0 | 0 | 1.13e-07 | 0 | 100 | 53 | 100 |
| Katsuura ° | 3.53e-03 | 0 | 3.06e+08 | 5.97e-01 | **0** | 1.52e+25 | 3.58e+01 | **0** | 5.83e+51 | 1.30e+02 | 0 | 2.26e+52 | 0 | 100 | 0 |
| LennardJones ‡ | -1.99e+01 | -2.20e+01 | -2.12e+01 | -1.26e+01 | -1.77e+01 | -1.87e+01 | -1.31e+01 | -1.78e+01 | -1.72e+01 | 3.33e+00 | 2.26e+00 | 3.97e+00 | – | – | – |
| Levy03 | 2.47e-03 | 2.09e-03 | 2.39e-04 | 4.03e-03 | 6.94e-03 | 6.15e-02 | 1.43e-02 | 8.18e-02 | 7.46e-02 | 3.18e-02 | 2.60e-01 | 8.82e-02 | 0 | 0 | 0 |
| Mishra01 | 1.02e+00 | 0 | 2.49e-01 | 1.34e+00 | **5.05e-08** | 3.97e-01 | 1.61e+00 | **8.83e-07** | 1.31e+00 | 9.00e-01 | 1.36e-06 | 1.96e+00 | 0 | 47 | 0 |
| Mishra02 | 1.05e+00 | 0 | 3.09e-01 | 1.54e+00 | **8.07e-08** | 4.64e-01 | 1.56e+00 | **5.11e-06** | 5.34e-01 | 3.16e-01 | 1.39e-05 | 3.53e-01 | 0 | 7 | 0 |
| Mishra07 § | 7.00e+64 | 6.98e+64 | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 3.24e+61 | 8.62e+60 | 8.73e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.45e-08 | 9.65e-08 | 1.33e-08 | 4.32e-08 | 1.21e-07 | 2.28e-07 | 4.72e-08 | 1.55e-07 | 5.67e-07 | 40 | 20 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.72e+03 | 2.73e+03 | 2.81e+03 | 2.91e+03 | 2.95e+03 | 2.93e+03 | 2.88e+03 | 2.92e+03 | 2.91e+03 | 7.24e+01 | 7.32e+01 | 5.68e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 5.00e-09 | 3.02e-26 | 2.77e-12 | 3.35e-06 | 1.38e-20 | 4.08e-07 | 2.91e-05 | 2.80e-05 | 1.17e-05 | 6.54e-05 | 8.34e-05 | 2.34e-05 | – | – | – |
| Qing | 9.93e+01 | 1.53e+03 | 3.11e+02 | 7.15e+02 | 1.38e+04 | 1.35e+03 | 6.59e+02 | 3.30e+04 | 1.62e+03 | 3.65e+02 | 5.13e+04 | 1.23e+03 | 0 | 0 | 0 |
| Quartic † | 9.86e-04 | 9.59e-03 | 1.89e-03 | **2.48e-03** | 2.86e-02 | 4.74e-03 | **2.34e-03** | 3.18e-02 | 4.57e-03 | 1.01e-03 | 1.62e-02 | 1.63e-03 | 0 | 0 | 0 |
| Quintic | 8.84e+00 | 2.73e+00 | 9.22e+00 | 1.52e+01 | **7.65e+00** | 3.11e+01 | 1.60e+01 | **9.63e+00** | 2.92e+01 | 5.39e+00 | 5.91e+00 | 1.05e+01 | 0 | 0 | 0 |
| Rana ‡ | -5.44e+03 | -1.38e+04 | -4.94e+03 | -4.37e+03 | **-1.36e+04** | -4.39e+03 | -4.43e+03 | **-1.35e+04** | -4.29e+03 | 4.97e+02 | 3.62e+02 | 3.16e+02 | – | – | – |
| Salomon ° | 2.00e-01 | 4.22e-01 | 4.00e-01 | **3.00e-01** | 9.00e-01 | 5.00e-01 | **2.93e-01** | 7.99e-01 | 5.45e-01 | 2.58e-02 | 2.11e-01 | 7.32e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.32e-04 | 1.62e-07 | **5.71e-08** | 8.18e-02 | 1.85e-04 | **1.03e-07** | 2.98e-01 | 5.89e-04 | 1.18e-07 | 6.67e-01 | 1.39e-03 | 7 | 0 | 0 |
| YaoLiu04 ° | 3.03e-02 | 8.87e-01 | 1.87e-01 | **9.91e-02** | 1.22e+00 | 3.08e-01 | **1.01e-01** | 1.31e+00 | 3.20e-01 | 3.00e-02 | 3.78e-01 | 7.03e-02 | 0 | 0 | 0 |
| Zacharov ° | 4.03e-01 | 5.41e+00 | 5.44e-01 | 6.82e-01 | 1.47e+01 | 1.24e+00 | 7.80e-01 | 1.46e+01 | 1.25e+00 | 2.49e-01 | 5.96e+00 | 4.30e-01 | 0 | 0 | 0 |
| ZeroSum ° | 1.16e+00 | 1.19e+00 | 1.09e+00 | 1.99e+00 | 1.70e+00 | 1.54e+00 | 2.03e+00 | 1.78e+00 | 1.58e+00 | 4.60e-01 | 3.73e-01 | 3.12e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 2.28e-05 | 6.86e-07 | 8.00e-07 | 1.25e-04 | 2.90e-06 | 2.64e-06 | 1.21e-04 | 3.04e-06 | 2.59e-06 | 5.21e-05 | 1.78e-06 | 1.25e-06 | 0 | 0 | 0 |
| Ackley01 ° | 5.23e-01 | 4.57e+00 | 3.12e+00 | **7.44e-01** | 6.02e+00 | 3.42e+00 | **8.75e-01** | 6.29e+00 | 3.44e+00 | 3.16e-01 | 1.01e+00 | 2.53e-01 | 0 | 0 | 0 |
| Alpine01 ° | 1.20e-01 | 1.57e+00 | 3.39e+00 | **8.13e-01** | 3.78e+00 | 4.74e+00 | **1.68e+00** | 3.90e+00 | 5.33e+00 | 1.65e+00 | 9.69e-01 | 1.84e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -6.56e+14 | -1.41e+19 | -7.74e+18 | -1.47e+13 | -2.98e+18 | -1.80e+16 | -6.69e+13 | -4.07e+18 | -8.69e+17 | 1.67e+14 | 4.16e+18 | 2.02e+18 | – | – | – |
| Brown ° | 9.58e-03 | 3.94e-01 | 1.51e-01 | **1.77e-02** | 1.74e+00 | 2.46e-01 | **1.70e-02** | 1.83e+00 | 2.81e-01 | 6.64e-03 | 6.59e-01 | 1.29e-01 | 0 | 0 | 0 |
| ChungReynolds ° | 5.27e+00 | 2.26e+04 | 1.35e+03 | **2.40e+01** | 7.79e+04 | 3.83e+03 | **2.78e+01** | 1.12e+05 | 5.29e+03 | 2.05e+01 | 1.21e+05 | 3.96e+03 | 0 | 0 | 0 |
| Cigar ° | 1.25e+06 | 2.05e+08 | 3.91e+07 | **3.94e+06** | 3.31e+08 | 6.59e+07 | **3.96e+06** | 3.53e+08 | 6.41e+07 | 1.17e+06 | 1.50e+08 | 1.89e+07 | 0 | 0 | 0 |
| CosineMixture | 1.60e+00 | 7.73e-02 | 1.13e+00 | 2.32e+00 | **4.08e-01** | 2.63e+00 | 2.19e+00 | **5.91e-01** | 2.86e+00 | 4.05e-01 | 3.89e-01 | 1.12e+00 | 0 | 0 | 0 |
| Csendes ° | 0 | 2.20e-06 | 9.41e-08 | **0** | 3.20e-05 | 2.79e-07 | **0** | 5.10e-05 | 4.24e-07 | 0 | 5.05e-05 | 3.94e-07 | 100 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.83e-01 | 3.45e-01 | 4.10e-01 | 5.47e-01 | **3.66e-01** | 4.51e-01 | 5.87e-01 | **3.69e-01** | 5.13e-01 | 8.85e-02 | 1.51e-02 | 1.19e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 2.51e+00 | 6.27e-01 | 1.41e+00 | 3.92e+00 | **1.41e+00** | 1.41e+00 | 3.45e+00 | **1.31e+00** | 2.74e-03 | 6.88e-01 | 2.76e-01 | 0 | 0 | 0 |
| DixonPrice | 3.01e+00 | 2.39e+02 | 2.13e+01 | **6.89e+00** | 4.44e+02 | 4.35e+01 | **6.93e+00** | 5.36e+02 | 4.32e+01 | 2.62e+00 | 3.56e+02 | 1.34e+01 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 7.11e-01 | 5.22e-01 | **3.81e-01** | 7.70e-01 | 5.22e-01 | **3.69e-01** | 7.61e-01 | 5.51e-01 | 4.29e-02 | 4.72e-02 | 4.97e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.26e+04 | -1.94e+04 | -1.99e+04 | -8.59e+03 | -1.19e+04 | -8.50e+03 | -9.07e+03 | -1.25e+04 | -1.04e+04 | 1.24e+03 | 3.23e+03 | 4.10e+03 | – | – | – |
| Exponential ° | 1.15e-04 | 8.97e-03 | 1.83e-03 | **2.45e-04** | 1.67e-02 | 3.09e-03 | **2.46e-04** | 1.84e-02 | 3.42e-03 | 9.76e-05 | 7.79e-03 | 1.26e-03 | 0 | 0 | 0 |
| Griewank ° | 6.22e-02 | 1.03e+00 | 6.21e-01 | **1.51e-01** | 1.07e+00 | 8.89e-01 | **1.46e-01** | 1.08e+00 | 8.57e-01 | 5.68e-02 | 3.23e-02 | 1.21e-01 | 0 | 0 | 0 |
| Infinity ° | 0 | 2.20e-06 | 9.41e-08 | **0** | 3.20e-05 | 2.79e-07 | **0** | 5.10e-05 | 4.24e-07 | 0 | 5.05e-05 | 3.94e-07 | 100 | 0 | 0 |
| Katsuura ° | 2.60e+34 | 0 | 7.78e+84 | 7.91e+63 | **0** | 2.47e+105 | 3.34e+95 | **5.50e+25** | 1.88e+116 | 1.29e+96 | 2.13e+26 | 6.35e+116 | 0 | 53 | 0 |
| LennardJones ‡ | -2.72e+01 | -3.09e+01 | -3.05e+01 | -1.83e+01 | -2.12e+01 | -2.60e+01 | -1.81e+01 | -2.19e+01 | -2.48e+01 | 3.93e+00 | 4.63e+00 | 3.99e+00 | – | – | – |
| Levy03 | 6.09e-02 | 8.22e-01 | 3.16e-01 | **2.39e-01** | 5.46e+00 | 6.68e-01 | **2.33e-01** | 6.41e+00 | 8.03e-01 | 1.08e-01 | 4.92e+00 | 4.13e-01 | 0 | 0 | 0 |
| Mishra01 | 1.20e+01 | 1.08e-02 | 2.38e+00 | 2.60e+01 | **1.98e-02** | 4.40e+00 | 4.35e+01 | **2.12e-02** | 7.92e+00 | 6.83e+01 | 8.10e-03 | 8.64e+00 | 0 | 0 | 0 |
| Mishra02 | 1.65e+01 | 2.43e-03 | 3.20e+00 | 3.06e+01 | **2.29e-02** | 6.06e+00 | 4.08e+01 | **2.27e-02** | 1.12e+01 | 2.29e+01 | 1.18e-02 | 9.28e+00 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 9.66e-08 | 1.87e-07 | 2.62e-08 | 1.64e-07 | 1.27e-06 | 1.74e-07 | 2.10e-07 | 4.22e-06 | 3.85e-07 | 20 | 20 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 4.85e+03 | 4.78e+03 | 4.86e+03 | 4.89e+03 | 4.90e+03 | 4.96e+03 | 4.91e+03 | 4.91e+03 | 4.96e+03 | 5.69e+01 | 6.94e+01 | 5.72e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.22e-08 | 6.22e-25 | 1.45e-10 | 8.98e-06 | 4.05e-07 | 1.99e-08 | 3.24e-05 | 5.58e-05 | 1.29e-05 | 4.32e-05 | 8.45e-05 | 4.11e-05 | – | – | – |
| Qing | 7.53e+03 | 3.66e+06 | 1.24e+05 | **1.10e+04** | 1.27e+07 | 8.96e+05 | **1.12e+04** | 1.65e+07 | 1.14e+06 | 2.69e+03 | 1.08e+07 | 7.37e+05 | 0 | 0 | 0 |
| Quartic † | 3.60e-03 | 1.47e-01 | 1.06e-02 | **7.74e-03** | 2.30e-01 | 1.96e-02 | **7.67e-03** | 2.60e-01 | 2.07e-02 | 2.10e-03 | 9.24e-02 | 5.91e-03 | 0 | 0 | 0 |
| Quintic | 6.44e+01 | 4.99e+01 | 8.77e+01 | 7.68e+01 | 8.27e+01 | 1.16e+02 | 7.93e+01 | 8.05e+01 | 1.15e+02 | 1.36e+01 | 1.77e+01 | 1.56e+01 | 0 | 0 | 0 |
| Rana ‡ | -6.24e+03 | -1.89e+04 | -6.41e+03 | -5.95e+03 | **-1.61e+04** | -5.64e+03 | -5.88e+03 | **-1.58e+04** | -5.78e+03 | 3.08e+02 | 1.84e+03 | 4.98e+02 | – | – | – |
| Salomon ° | 5.00e-01 | 2.40e+00 | 1.20e+00 | **6.00e-01** | 3.40e+00 | 1.50e+00 | **5.93e-01** | 3.44e+00 | 1.54e+00 | 7.03e-02 | 6.03e-01 | 2.47e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 5.93e-08 | 1.46e+00 | 3.19e-03 | **7.77e-06** | 2.75e+01 | 2.14e-02 | **4.25e-05** | 7.00e+02 | 5.78e-02 | 1.27e-04 | 2.44e+03 | 6.04e-02 | 0 | 0 | 0 |
| YaoLiu04 ° | 4.90e-01 | 2.56e+00 | 1.13e+00 | **7.45e-01** | 2.76e+00 | 1.30e+00 | **7.69e-01** | 2.87e+00 | 1.38e+00 | 1.85e-01 | 2.54e-01 | 2.70e-01 | 0 | 0 | 0 |
| Zacharov ° | 7.49e+00 | 4.87e+01 | 1.50e+01 | 2.03e+01 | 1.20e+02 | 2.07e+01 | 1.84e+01 | 1.14e+02 | 2.13e+01 | 6.68e+00 | 2.92e+01 | 5.17e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.28e+00 | 1.36e+00 | 1.49e+00 | 2.07e+00 | 2.04e+00 | 1.72e+00 | 2.08e+00 | 2.11e+00 | 1.86e+00 | 6.42e-01 | 5.64e-01 | 3.71e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 3.72e-04 | 8.40e-05 | 5.33e-06 | 6.80e-04 | 2.01e-04 | **2.01e-05** | 6.75e-04 | 2.12e-04 | **2.15e-05** | 1.98e-04 | 7.79e-05 | 1.00e-05 | 0 | 0 | 0 |
| Ackley01 ° | 3.07e+00 | 9.57e+00 | 5.04e+00 | **3.41e+00** | 1.13e+01 | 5.82e+00 | **3.47e+00** | 1.13e+01 | 5.84e+00 | 2.24e-01 | 1.02e+00 | 4.17e-01 | 0 | 0 | 0 |
| Alpine01 ° | 4.50e+00 | 1.27e+01 | 1.58e+01 | **9.26e+00** | 1.99e+01 | 2.06e+01 | **9.47e+00** | 1.99e+01 | 2.15e+01 | 3.19e+00 | 2.95e+00 | 4.59e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.83e+19 | -1.41e+29 | -1.95e+26 | -1.89e+16 | **-1.64e+27** | -1.02e+24 | -1.68e+18 | **-1.75e+28** | -2.47e+25 | 4.71e+18 | 3.78e+28 | 6.09e+25 | – | – | – |
| Brown ° | 2.86e-01 | 1.85e+01 | 1.96e+00 | **5.67e-01** | 3.26e+01 | 3.15e+00 | **5.62e-01** | 3.41e+01 | 3.77e+00 | 1.67e-01 | 1.13e+01 | 1.51e+00 | 0 | 0 | 0 |
| ChungReynolds ° | 2.83e+03 | 7.72e+06 | 2.44e+05 | **6.92e+03** | 1.13e+07 | 5.35e+05 | **8.94e+03** | 1.36e+07 | 5.77e+05 | 5.64e+03 | 7.47e+06 | 2.82e+05 | 0 | 0 | 0 |
| Cigar ° | 6.75e+07 | 2.43e+09 | 3.88e+08 | **8.91e+07** | 3.77e+09 | 6.77e+08 | **9.76e+07** | 3.82e+09 | 7.14e+08 | 2.36e+07 | 8.69e+08 | 2.00e+08 | 0 | 0 | 0 |
| CosineMixture | 6.17e+00 | 1.51e+00 | 6.75e+00 | 8.86e+00 | **2.85e+00** | 1.11e+01 | 8.94e+00 | **2.73e+00** | 1.16e+01 | 1.64e+00 | 7.58e-01 | 4.34e+00 | 0 | 0 | 0 |
| Csendes ° | 1.20e-07 | 7.67e-04 | 1.27e-05 | **8.77e-07** | 1.71e-03 | 4.95e-05 | **8.63e-07** | 2.04e-03 | 5.44e-05 | 4.77e-07 | 1.02e-03 | 3.05e-05 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 5.46e-01 | 4.01e-01 | 4.68e-01 | 6.22e-01 | **4.34e-01** | 7.29e-01 | 6.42e-01 | **4.34e-01** | 6.59e-01 | 7.40e-02 | 2.20e-02 | 1.05e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.51e+00 | 5.64e+00 | 1.41e+00 | 3.92e+00 | 7.68e+00 | 2.51e+00 | 4.08e+00 | 8.03e+00 | 3.23e+00 | 9.94e-01 | 1.43e+00 | 1.36e+00 | 0 | 0 | 0 |
| DixonPrice | 9.70e+01 | 1.22e+04 | 6.22e+02 | **1.42e+02** | 2.00e+04 | 1.42e+03 | **1.42e+02** | 2.30e+04 | 1.44e+03 | 3.73e+01 | 9.59e+03 | 5.16e+02 | 0 | 0 | 0 |
| DropWave ° | 5.22e-01 | 8.73e-01 | 7.70e-01 | **6.31e-01** | 9.20e-01 | 7.70e-01 | **6.02e-01** | 9.17e-01 | 7.90e-01 | 4.97e-02 | 2.12e-02 | 2.63e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.95e+04 | -3.02e+04 | -2.52e+04 | -1.09e+04 | -1.45e+04 | -1.04e+04 | -1.19e+04 | -1.66e+04 | -1.27e+04 | 2.86e+03 | 5.79e+03 | 5.14e+03 | – | – | – |
| Exponential ° | 2.65e-03 | 1.62e-01 | 2.44e-02 | **4.15e-03** | 2.07e-01 | 3.59e-02 | **4.52e-03** | 2.13e-01 | 3.64e-02 | 1.39e-03 | 3.97e-02 | 8.02e-03 | 0 | 0 | 0 |
| Griewank ° | 6.66e-01 | 1.58e+00 | 1.12e+00 | **8.66e-01** | 2.01e+00 | 1.18e+00 | **8.49e-01** | 2.05e+00 | 1.19e+00 | 1.13e-01 | 3.05e-01 | 4.18e-02 | 0 | 0 | 0 |
| Infinity ° | 1.20e-07 | 7.67e-04 | 1.27e-05 | **8.77e-07** | 1.71e-03 | 4.95e-05 | **8.63e-07** | 2.04e-03 | 5.44e-05 | 4.77e-07 | 1.02e-03 | 3.05e-05 | 0 | 0 | 0 |
| Levy03 | 1.03e+00 | 1.16e+01 | 3.32e+00 | **1.77e+00** | 2.29e+01 | 7.73e+00 | **1.80e+00** | 2.53e+01 | 7.52e+00 | 6.14e-01 | 8.50e+00 | 2.34e+00 | 0 | 0 | 0 |
| Mishra01 | 1.61e+04 | 5.61e-01 | 9.58e+02 | 1.65e+05 | **9.57e-01** | 2.52e+04 | 4.14e+06 | **9.65e-01** | 7.85e+04 | 1.46e+07 | 3.04e-01 | 1.23e+05 | 0 | 0 | 0 |
| Mishra02 | 5.70e+04 | 4.31e-01 | 1.46e+03 | 8.55e+05 | **9.81e-01** | 4.14e+04 | 1.03e+06 | **1.61e+00** | 6.18e+06 | 1.06e+06 | 2.42e+00 | 1.64e+07 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 5.97e-08 | 2.57e-07 | 1.25e-08 | 2.36e-07 | 4.04e-07 | 1.15e-07 | 3.38e-07 | 4.63e-07 | 2.35e-07 | 27 | 13 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 7.87e+03 | 7.92e+03 | 7.90e+03 | 7.96e+03 | 7.96e+03 | 8.00e+03 | 7.96e+03 | 7.98e+03 | 8.00e+03 | 5.18e+01 | 5.26e+01 | 7.48e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.20e-09 | 7.49e-26 | 1.73e-11 | 5.82e-07 | 8.29e-20 | 1.21e-07 | 3.02e-05 | 9.63e-06 | 2.69e-05 | 6.38e-05 | 2.84e-05 | 6.39e-05 | – | – | – |
| Qing | 2.26e+05 | 3.78e+08 | 1.80e+07 | **1.04e+06** | 7.53e+08 | 2.84e+07 | **1.36e+06** | 7.61e+08 | 3.47e+07 | 1.38e+06 | 2.80e+08 | 1.55e+07 | 0 | 0 | 0 |
| Quartic † | 1.87e-02 | 1.49e+00 | 1.01e-01 | **3.85e-02** | 2.36e+00 | 1.64e-01 | **3.77e-02** | 2.66e+00 | 1.72e-01 | 9.39e-03 | 9.21e-01 | 3.75e-02 | 0 | 0 | 0 |
| Quintic | 1.69e+02 | 2.36e+02 | 2.17e+02 | 2.37e+02 | 3.25e+02 | 2.38e+02 | 2.32e+02 | 3.56e+02 | 2.42e+02 | 3.18e+01 | 8.09e+01 | 1.79e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.81e+03 | -2.08e+04 | -7.74e+03 | -6.88e+03 | **-1.61e+04** | -6.88e+03 | -6.93e+03 | **-1.70e+04** | -6.95e+03 | 5.66e+02 | 2.08e+03 | 5.17e+02 | – | – | – |
| Salomon ° | 1.40e+00 | 7.20e+00 | 3.10e+00 | **1.90e+00** | 9.20e+00 | 3.70e+00 | **1.83e+00** | 9.03e+00 | 3.67e+00 | 2.37e-01 | 1.03e+00 | 3.85e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 1.45e-03 | 4.60e+05 | 4.04e+00 | **6.51e-02** | 6.39e+07 | 1.23e+01 | **1.27e-01** | 1.61e+10 | 5.28e+01 | 1.60e-01 | 5.12e+10 | 7.67e+01 | 0 | 0 | 0 |
| YaoLiu04 ° | 2.15e+00 | 3.59e+00 | 2.19e+00 | 3.24e+00 | 4.15e+00 | 2.71e+00 | 3.20e+00 | 4.11e+00 | 2.77e+00 | 5.75e-01 | 4.09e-01 | 3.27e-01 | 0 | 0 | 0 |
| Zacharov ° | 1.03e+02 | 3.45e+02 | 8.33e+01 | 1.32e+02 | 4.30e+02 | 1.26e+02 | 1.32e+02 | 4.60e+02 | 1.25e+02 | 1.87e+01 | 9.54e+01 | 2.94e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.10e+00 | 1.23e+00 | 1.30e+00 | 1.95e+00 | 2.15e+00 | 2.05e+00 | 2.06e+00 | 2.33e+00 | 2.04e+00 | 5.86e-01 | 9.42e-01 | 4.37e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 2.37e-03 | 5.65e-04 | 1.40e-04 | 4.58e-03 | 1.49e-03 | **3.30e-04** | 4.39e-03 | 1.54e-03 | **3.62e-04** | 1.42e-03 | 6.73e-04 | 1.39e-04 | 0 | 0 | 0 |
| Ackley01 ° | 4.54e+00 | 1.39e+01 | 7.50e+00 | **5.07e+00** | 1.51e+01 | 8.48e+00 | **5.05e+00** | 1.52e+01 | 8.55e+00 | 3.36e-01 | 8.74e-01 | 6.95e-01 | 0 | 0 | 0 |
| Alpine01 ° | 1.89e+01 | 3.96e+01 | 3.02e+01 | **2.89e+01** | 4.72e+01 | 4.95e+01 | **2.90e+01** | 4.75e+01 | 5.03e+01 | 7.15e+00 | 5.85e+00 | 8.86e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.53e+26 | -6.02e+39 | -1.12e+35 | -5.76e+19 | **-7.31e+37** | -1.10e+31 | -1.03e+25 | **-6.39e+38** | -1.16e+34 | 3.95e+25 | 1.56e+39 | 2.89e+34 | – | – | – |
| Brown ° | 3.48e+00 | 1.13e+02 | 1.72e+01 | **5.06e+00** | 2.20e+02 | 1.98e+01 | **4.98e+00** | 2.24e+02 | 2.07e+01 | 1.11e+00 | 5.35e+01 | 3.19e+00 | 0 | 0 | 0 |
| ChungReynolds ° | 3.24e+05 | 1.31e+08 | 5.65e+06 | **5.37e+05** | 2.50e+08 | 1.47e+07 | **5.98e+05** | 2.74e+08 | 1.41e+07 | 2.28e+05 | 1.08e+08 | 4.79e+06 | 0 | 0 | 0 |
| Cigar ° | 4.31e+08 | 9.94e+09 | 2.84e+09 | **6.65e+08** | 1.63e+10 | 3.36e+09 | **6.95e+08** | 1.62e+10 | 3.57e+09 | 1.38e+08 | 4.22e+09 | 5.97e+08 | 0 | 0 | 0 |
| CosineMixture | 1.94e+01 | 5.67e+00 | 2.07e+01 | 2.46e+01 | **7.01e+00** | 2.42e+01 | 3.20e+01 | **6.85e+00** | 2.42e+01 | 1.57e+01 | 6.56e-01 | 2.61e+00 | 0 | 0 | 0 |
| Csendes ° | 2.79e-05 | 8.81e-03 | 2.52e-04 | **6.00e-05** | 2.35e-02 | 5.81e-04 | **6.89e-05** | 2.13e-02 | 7.18e-04 | 3.16e-05 | 8.75e-03 | 4.11e-04 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 6.30e-01 | 4.82e-01 | 5.65e-01 | 7.48e-01 | **5.24e-01** | 7.45e-01 | 7.33e-01 | **5.22e-01** | 7.25e-01 | 4.00e-02 | 2.26e-02 | 6.32e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.00e+01 | 1.00e+01 | 5.64e+00 | 1.27e+01 | 1.27e+01 | 7.68e+00 | 1.22e+01 | 1.37e+01 | 9.10e+00 | 1.85e+00 | 2.41e+00 | 3.14e+00 | 0 | 0 | 0 |
| DixonPrice | 1.20e+03 | 9.61e+04 | 8.71e+03 | **2.34e+03** | 1.91e+05 | 1.41e+04 | **2.45e+03** | 1.94e+05 | 1.50e+04 | 9.74e+02 | 6.81e+04 | 4.74e+03 | 0 | 0 | 0 |
| DropWave ° | 8.14e-01 | 9.46e-01 | 8.73e-01 | **8.14e-01** | 9.61e-01 | 9.08e-01 | **8.19e-01** | 9.61e-01 | 9.01e-01 | 1.16e-02 | 8.03e-03 | 1.28e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.09e+04 | -2.65e+04 | -3.27e+04 | -1.32e+04 | -1.42e+04 | -1.28e+04 | -1.45e+04 | -1.60e+04 | -1.41e+04 | 2.95e+03 | 4.02e+03 | 5.28e+03 | – | – | – |
| Exponential ° | 2.81e-02 | 4.04e-01 | 1.12e-01 | **3.60e-02** | 5.83e-01 | 1.74e-01 | **3.73e-02** | 5.77e-01 | 1.69e-01 | 6.79e-03 | 8.20e-02 | 2.76e-02 | 0 | 0 | 0 |
| Griewank ° | 1.14e+00 | 3.88e+00 | 1.59e+00 | **1.18e+00** | 5.29e+00 | 1.96e+00 | **1.19e+00** | 5.33e+00 | 1.93e+00 | 3.53e-02 | 1.03e+00 | 1.65e-01 | 0 | 0 | 0 |
| Infinity ° | 2.79e-05 | 8.81e-03 | 2.52e-04 | **6.00e-05** | 2.35e-02 | 5.81e-04 | **6.89e-05** | 2.13e-02 | 7.18e-04 | 3.16e-05 | 8.75e-03 | 4.11e-04 | 0 | 0 | 0 |
| Levy03 | 5.57e+00 | 4.74e+01 | 1.93e+01 | **9.09e+00** | 6.63e+01 | 3.18e+01 | **9.78e+00** | 6.47e+01 | 3.04e+01 | 2.84e+00 | 9.10e+00 | 5.99e+00 | 0 | 0 | 0 |
| Mishra01 | 3.31e+13 | 9.47e+00 | 7.96e+11 | 6.37e+16 | **3.68e+01** | 1.08e+17 | 1.13e+19 | **5.43e+01** | 1.16e+18 | 3.91e+19 | 5.80e+01 | 2.88e+18 | 0 | 0 | 0 |
| Mishra02 | 2.18e+13 | 1.40e+01 | 1.20e+11 | 3.10e+17 | **3.83e+01** | 2.66e+16 | 3.19e+21 | **5.60e+01** | 2.16e+18 | 1.23e+22 | 5.13e+01 | 5.91e+18 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 8.91e-08 | 1.52e-07 | 5.72e-08 | 3.16e-07 | 4.12e-07 | 2.43e-07 | 4.37e-07 | 8.79e-07 | 3.66e-07 | 27 | 7 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.18e+04 | 1.19e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.20e+04 | 1.21e+04 | 7.95e+01 | 9.00e+01 | 6.30e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.88e-11 | 2.55e-26 | 8.77e-11 | 3.45e-06 | 8.33e-17 | 6.23e-08 | 8.19e-06 | 1.02e-05 | 1.23e-05 | 1.17e-05 | 3.80e-05 | 2.34e-05 | – | – | – |
| Qing | 1.38e+07 | 3.40e+09 | 1.78e+08 | **3.24e+07** | 5.46e+09 | 4.01e+08 | **3.84e+07** | 5.81e+09 | 3.93e+08 | 1.74e+07 | 1.69e+09 | 1.11e+08 | 0 | 0 | 0 |
| Quartic † | 1.59e-01 | 7.88e+00 | 8.89e-01 | **2.21e-01** | 1.29e+01 | 1.33e+00 | **2.35e-01** | 1.36e+01 | 1.36e+00 | 6.00e-02 | 3.28e+00 | 2.98e-01 | 0 | 0 | 0 |
| Quintic | 3.77e+02 | 1.46e+03 | 3.67e+02 | 4.54e+02 | 2.75e+03 | 3.99e+02 | 4.45e+02 | 3.11e+03 | 4.09e+02 | 3.88e+01 | 1.39e+03 | 3.28e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.15e+04 | -2.79e+04 | -9.98e+03 | -8.53e+03 | **-2.05e+04** | -8.73e+03 | -8.78e+03 | **-2.07e+04** | -8.77e+03 | 9.61e+02 | 2.30e+03 | 5.47e+02 | – | – | – |
| Salomon ° | 3.41e+00 | 1.33e+01 | 6.50e+00 | **3.92e+00** | 1.61e+01 | 7.30e+00 | **3.93e+00** | 1.61e+01 | 7.45e+00 | 2.45e-01 | 1.68e+00 | 5.49e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 2.47e+00 | 7.03e+14 | 8.44e+04 | **4.68e+02** | 3.04e+19 | 3.79e+06 | **4.44e+05** | 2.74e+26 | 3.91e+07 | 1.59e+06 | 1.06e+27 | 8.13e+07 | 0 | 0 | 0 |
| YaoLiu04 ° | 3.92e+00 | 4.20e+00 | 3.41e+00 | 5.18e+00 | 4.77e+00 | **3.94e+00** | 5.02e+00 | 4.77e+00 | **4.00e+00** | 4.99e-01 | 3.17e-01 | 3.91e-01 | 0 | 0 | 0 |
| Zacharov ° | 3.32e+02 | 7.80e+02 | 3.05e+02 | 4.27e+02 | 1.07e+03 | 4.19e+02 | 4.32e+02 | 1.03e+03 | 4.17e+02 | 6.22e+01 | 1.41e+02 | 5.64e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.05e+00 | 1.30e+00 | 1.19e+00 | 2.30e+00 | 1.95e+00 | 1.97e+00 | 2.29e+00 | 2.20e+00 | 2.11e+00 | 5.58e-01 | 7.80e-01 | 7.33e-01 | 0 | 0 | 0 |

**Table A23. Unshifted mathematical functions, profile 50 × 1000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 4.00e-08 | 0 | 0 | 1.51e-07 | 0 | 1.62e-08 | 1.43e-07 | 0 | 1.72e-08 | 1.09e-07 | 100 | 60 | 0 |
| Alpine01 ° | 1.18e-05 | 0 | 1.38e-04 | 6.23e-04 | 1.05e-08 | 5.45e-04 | 6.17e-04 | 6.97e-03 | 4.60e-03 | 4.40e-04 | 2.70e-02 | 1.54e-02 | 0 | 47 | 0 |
| Alpine02 ‡ | -2.31e+04 | -2.37e+04 | -2.37e+04 | -2.18e+04 | -1.43e+04 | -2.37e+04 | -1.87e+04 | -1.85e+04 | -2.05e+04 | 5.48e+03 | 5.10e+03 | 5.30e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 5.77e-08 | 0 | 1.09e-08 | 1.46e-07 | 0 | 2.55e-08 | 1.89e-07 | 100 | 80 | 13 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.50e-01 | 2.26e-01 | 1.91e-01 | 3.14e-01 | 2.60e-01 | 3.01e-01 | 3.11e-01 | 2.74e-01 | 2.83e-01 | 2.64e-02 | 2.16e-02 | 4.47e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.40e-06 | 0 | 1.03e-07 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.86e-03 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **6.22e-01** | 6.67e-01 | 1.46e-04 | 1.71e-01 | 6.44e-05 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 7.38e-02 | 6.38e-02 | 0 | 3.89e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -6.42e+03 | -8.03e+03 | -7.59e+03 | -5.81e+03 | -6.91e+03 | -5.72e+03 | -5.67e+03 | -6.86e+03 | -5.89e+03 | 5.50e+02 | 7.01e+02 | 9.39e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 1.45e-02 | 9.86e-03 | 1.76e-02 | 6.88e-02 | 6.89e-02 | 7.67e-02 | 1.29e-01 | 7.18e-02 | 1.15e-01 | 1.39e-01 | 3.00e-02 | 1.31e-01 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -2.99e+00 | -3.00e+00 | -2.99e+00 | 1.62e-02 | 4.23e-03 | 8.58e-03 | – | – | – |
| Levy03 | 8.14e-05 | 0 | 1.47e-06 | 1.42e-04 | **0** | 3.38e-06 | 1.48e-04 | **0** | 4.36e-06 | 6.38e-05 | 0 | 2.21e-06 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.78e+02 | 1.77e+03 | 2.42e+02 | 1.64e+05 | 2.16e+05 | 1.04e+05 | 1.27e+06 | 3.87e+05 | 1.72e+06 | 3.05e+06 | 5.83e+05 | 3.87e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 4.01e-08 | 0 | 0 | 1.02e-07 | 4.29e-08 | 2.86e-08 | 1.97e-07 | 8.13e-08 | 7.93e-08 | 47 | 60 | 60 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 3.06e+02 | 0 | 2.07e+02 | 7.03e+02 | 5.04e+02 | 2.49e+02 | 6.91e+02 | 4.56e+02 | 2.98e+02 | 1.96e+02 | 3.53e+02 | 47 | 0 | 27 |
| OddSquare ‡ | -7.41e-01 | -7.43e-01 | -7.42e-01 | -7.38e-01 | -7.43e-01 | -7.40e-01 | -7.38e-01 | -7.02e-01 | -7.40e-01 | 1.24e-03 | 8.38e-02 | 1.57e-03 | – | – | – |
| Parsopoulos ‡ | 2.59e-09 | 3.75e-33 | 1.39e-11 | 1.96e-06 | 3.50e-23 | 5.07e-08 | 1.01e-05 | 1.34e-05 | 2.53e-05 | 1.62e-05 | 3.27e-05 | 5.52e-05 | – | – | – |
| Qing | 8.48e-02 | 0 | 3.92e-03 | 4.56e-01 | **0** | 8.01e-02 | 2.39e+00 | **0** | 2.91e-01 | 3.34e+00 | 0 | 3.66e-01 | 0 | 100 | 0 |
| Quartic † | 1.42e-04 | 2.82e-04 | 1.08e-04 | 2.55e-04 | 9.73e-04 | 4.25e-04 | 2.89e-04 | 1.17e-03 | 3.76e-04 | 1.24e-04 | 6.96e-04 | 2.29e-04 | 0 | 0 | 0 |
| Quintic | 2.03e-01 | 0 | 4.21e-02 | 4.67e-01 | **8.17e-08** | 7.29e-02 | 6.41e-01 | **4.54e-07** | 8.14e-02 | 6.93e-01 | 8.12e-07 | 3.56e-02 | 0 | 7 | 0 |
| Rana ‡ | -4.21e+03 | -4.43e+03 | -3.75e+03 | -3.52e+03 | **-4.35e+03** | -3.27e+03 | -3.36e+03 | **-4.35e+03** | -3.23e+03 | 5.79e+02 | 5.66e+01 | 4.04e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.13e-01 | 9.99e-02 | 0 | 3.52e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 3.24e-08 | 1.06e-06 | 0 | 1.26e-07 | 3.62e-06 | 0 | 93 | 60 | 100 |
| YaoLiu04 ° | 0 | 1.39e-07 | 4.18e-07 | **0** | 5.95e-07 | 2.63e-06 | **0** | 1.50e-06 | 3.52e-06 | 0 | 2.44e-06 | 3.76e-06 | 87 | 0 | 0 |
| Zacharov ° | 0 | 0 | 0 | 0 | 7.22e-08 | 0 | 0 | 4.42e-07 | 0 | 0 | 1.01e-06 | 0 | 100 | 20 | 100 |
| ZeroSum ° | 1.44e+00 | 0 | 1.12e+00 | 1.85e+00 | 1.35e+00 | 1.47e+00 | 1.91e+00 | 1.23e+00 | 1.51e+00 | 3.02e-01 | 6.84e-01 | 3.22e-01 | 0 | 20 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 1.05e-08 | 0 | 0 | 4.25e-08 | 0 | 0 | 2.21e-07 | 0 | 0 | 6.20e-07 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 2.52e-06 | 1.54e-04 | 1.61e-04 | **5.54e-06** | 6.22e-04 | 4.64e-04 | **6.53e-06** | 2.43e-03 | 5.69e-04 | 3.56e-06 | 4.36e-03 | 3.52e-04 | 0 | 0 | 0 |
| Alpine01 ° | 1.03e-03 | 3.00e-05 | 1.09e-03 | 2.57e-03 | **9.66e-05** | 3.52e-03 | 2.73e-03 | **1.93e-04** | 3.69e-03 | 7.55e-04 | 2.77e-04 | 1.22e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.07e+08 | -4.37e+08 | -5.61e+08 | -1.11e+07 | -9.63e+07 | -1.31e+08 | -3.78e+07 | -1.28e+08 | -1.64e+08 | 6.07e+07 | 1.11e+08 | 1.34e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.35e-08 | 0 | 0 | 1.96e-08 | 0 | 100 | 73 | 87 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 1.02e-04 | 6.66e-02 | 7.24e-02 | **1.86e-04** | 2.36e+00 | 2.59e+00 | **2.79e-04** | 9.85e+01 | 2.69e+00 | 2.46e-04 | 2.36e+02 | 2.09e+00 | 0 | 0 | 0 |
| CosineMixture | 4.41e-03 | 0 | 3.25e-02 | 1.25e-01 | **0** | 5.71e-02 | 1.14e-01 | **0** | 6.84e-02 | 5.67e-02 | 0 | 2.94e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.42e-01 | 2.95e-01 | 2.92e-01 | 4.02e-01 | 3.11e-01 | 3.38e-01 | 4.11e-01 | 3.16e-01 | 3.42e-01 | 4.12e-02 | 1.13e-02 | 5.02e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 4.81e-01 | 6.27e-01 | 6.27e-01 | 3.99e-01 | 6.48e-01 | 4.39e-01 | 2.33e-01 | 2.43e-01 | 2.38e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 8.68e-01 | 6.67e-01 | 6.67e-01 | 9.76e-01 | 6.68e-01 | 1.19e-03 | 4.78e-01 | 2.54e-03 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 2.14e-01 | 2.14e-01 | 9.39e-02 | 2.81e-01 | 1.54e-01 | 6.23e-02 | 8.43e-02 | 7.63e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.18e+04 | -1.37e+04 | -1.18e+04 | -8.15e+03 | -1.19e+04 | -1.04e+04 | -8.18e+03 | -1.13e+04 | -9.65e+03 | 2.05e+03 | 1.98e+03 | 2.05e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 1.86e-08 | 6.70e-08 | 2.88e-08 | 1.23e-02 | 9.39e-03 | 1.06e-02 | 2.25e-02 | 1.50e-02 | 1.27e-02 | 2.76e-02 | 2.31e-02 | 47 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.21e+01 | -1.23e+01 | -1.23e+01 | -1.14e+01 | -1.23e+01 | -1.13e+01 | -1.05e+01 | -1.09e+01 | -1.02e+01 | 1.96e+00 | 1.99e+00 | 2.17e+00 | – | – | – |
| Levy03 | 3.89e-04 | 0 | 1.32e-05 | 7.61e-04 | **0** | 3.43e-05 | 7.79e-04 | **0** | 3.43e-05 | 2.38e-04 | 1.06e-08 | 1.16e-05 | 0 | 73 | 0 |
| Mishra01 | 6.78e-02 | 0 | 2.48e-02 | 1.32e-01 | **0** | 4.33e-02 | 1.57e-01 | **0** | 4.17e-02 | 7.19e-02 | 0 | 1.32e-02 | 0 | 100 | 0 |
| Mishra02 | 7.12e-02 | 4.53e-08 | 3.62e-02 | 1.90e-01 | **4.53e-08** | 5.46e-02 | 1.83e-01 | **4.53e-08** | 5.52e-02 | 7.62e-02 | 0 | 1.42e-02 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.38e+25 | 1.09e+26 | 3.39e+25 | 1.22e+28 | 6.93e+28 | 2.71e+27 | 2.34e+28 | 2.08e+29 | 2.25e+29 | 2.57e+28 | 2.87e+29 | 8.58e+29 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.80e-08 | 1.84e-08 | 4.22e-08 | 7.90e-08 | 1.61e-07 | 2.22e-07 | 1.32e-07 | 3.66e-07 | 4.11e-07 | 27 | 20 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.50e+03 | 1.41e+03 | 1.50e+03 | 1.81e+03 | 1.81e+03 | 1.80e+03 | 1.76e+03 | 1.75e+03 | 1.77e+03 | 1.35e+02 | 1.60e+02 | 1.34e+02 | 0 | 0 | 0 |
| OddSquare ‡ | -7.36e-01 | -3.91e-01 | -7.39e-01 | -5.35e-01 | -7.98e-02 | -5.36e-01 | -6.02e-01 | -1.27e-01 | -5.48e-01 | 9.78e-02 | 1.14e-01 | 1.58e-01 | – | – | – |
| Parsopoulos ‡ | 1.78e-10 | 3.77e-33 | 3.65e-10 | 3.88e-07 | 1.63e-15 | 1.90e-07 | 1.26e-05 | 2.86e-06 | 1.75e-05 | 2.75e-05 | 9.64e-06 | 3.52e-05 | – | – | – |
| Qing | 4.24e+00 | 2.84e-04 | 3.32e+00 | 2.95e+01 | **3.90e-03** | 2.64e+01 | 3.85e+01 | **1.15e-02** | 3.34e+01 | 2.75e+01 | 1.27e-02 | 2.61e+01 | 0 | 0 | 0 |
| Quartic † | 3.33e-04 | 3.03e-03 | 3.52e-04 | 8.91e-04 | 6.54e-03 | 9.60e-04 | 9.64e-04 | 6.53e-03 | 1.07e-03 | 4.62e-04 | 2.68e-03 | 4.63e-04 | 0 | 0 | 0 |
| Quintic | 1.15e+00 | 1.65e-03 | 2.26e-01 | 2.07e+00 | **4.79e-03** | 1.87e+00 | 2.34e+00 | **7.80e-03** | 3.07e+00 | 1.29e+00 | 7.44e-03 | 2.77e+00 | 0 | 0 | 0 |
| Rana ‡ | -5.62e+03 | -9.16e+03 | -5.71e+03 | -4.22e+03 | **-9.04e+03** | -4.04e+03 | -4.20e+03 | **-9.03e+03** | -4.20e+03 | 5.22e+02 | 6.91e+01 | 6.59e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 2.00e-01 | 9.99e-02 | 2.00e-01 | 3.00e-01 | 2.00e-01 | 1.87e-01 | 2.80e-01 | 1.87e-01 | 3.52e-02 | 7.75e-02 | 3.52e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.15e-08 | 0 | 0 | 6.09e-05 | 0 | 0 | 9.09e-04 | 1.93e-06 | 0 | 2.09e-03 | 7.42e-06 | 100 | 0 | 80 |
| YaoLiu04 ° | 9.49e-05 | 7.28e-02 | 2.57e-03 | **1.46e-04** | 1.78e-01 | 5.45e-03 | **1.96e-04** | 2.05e-01 | 6.35e-03 | 9.30e-05 | 1.13e-01 | 3.23e-03 | 0 | 0 | 0 |
| Zacharov ° | 9.29e-05 | 2.94e-02 | 1.51e-04 | **3.45e-04** | 1.98e-01 | 1.16e-03 | **3.36e-04** | 2.05e-01 | 1.43e-03 | 1.48e-04 | 1.21e-01 | 1.08e-03 | 0 | 0 | 0 |
| ZeroSum ° | 1.31e+00 | 1.23e+00 | 1.07e+00 | 1.77e+00 | 1.64e+00 | 1.37e+00 | 1.89e+00 | 1.69e+00 | 1.50e+00 | 3.59e-01 | 2.89e-01 | 4.21e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 1.21e-07 | 0 | 0 | 1.21e-06 | 0 | 0 | 1.71e-06 | 0 | 0 | 1.87e-06 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 1.78e-04 | 4.55e-02 | 5.23e-03 | **2.34e-04** | 2.02e+00 | 8.31e-03 | **2.67e-04** | 1.98e+00 | 8.56e-03 | 8.98e-05 | 7.15e-01 | 3.22e-03 | 0 | 0 | 0 |
| Alpine01 ° | 3.91e-03 | 2.99e-03 | 7.35e-03 | 7.29e-03 | 7.07e-03 | 1.07e-02 | 7.07e-03 | 1.12e-02 | 5.67e-02 | 1.77e-03 | 9.31e-03 | 1.19e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.00e+11 | -2.94e+12 | -1.03e+12 | -9.46e+08 | -2.36e+11 | -3.49e+11 | -3.02e+10 | -7.22e+11 | -4.22e+11 | 6.07e+10 | 9.59e+11 | 3.49e+11 | – | – | – |
| Brown ° | 0 | 5.34e-06 | 8.77e-07 | **0** | 3.40e-05 | 2.87e-06 | **0** | 6.50e-05 | 3.13e-06 | 0 | 8.38e-05 | 1.99e-06 | 100 | 0 | 0 |
| ChungReynolds ° | 0 | 2.97e-06 | 4.38e-07 | **0** | 8.30e-05 | 4.87e-06 | **0** | 3.90e-04 | 4.97e-06 | 0 | 8.47e-04 | 4.15e-06 | 100 | 0 | 0 |
| Cigar ° | 2.53e-01 | 3.03e+03 | 3.73e+02 | **6.12e-01** | 9.69e+03 | 1.00e+03 | **7.28e-01** | 2.06e+04 | 1.07e+03 | 4.13e-01 | 2.62e+04 | 4.74e+02 | 0 | 0 | 0 |
| CosineMixture | 3.28e-01 | 0 | 1.47e-01 | 5.97e-01 | **0** | 2.41e-01 | 6.79e-01 | **0** | 2.61e-01 | 3.13e-01 | 0 | 7.63e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 87 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.01e-01 | 3.17e-01 | 3.38e-01 | 4.58e-01 | **3.28e-01** | 3.93e-01 | 4.59e-01 | **3.29e-01** | 4.15e-01 | 3.81e-02 | 9.48e-03 | 7.61e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.81e-01 | 6.27e-01 | 6.27e-01 | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.04e-01 | 1.47e+00 | 6.27e-01 | 8.92e-02 | 6.20e-01 | 1.18e-07 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.96e-01 | 6.67e-01 | 6.67e-01 | 2.49e+00 | 6.70e-01 | 6.68e-01 | 2.70e+00 | 6.72e-01 | 2.31e-03 | 1.67e+00 | 7.91e-03 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 3.81e-01 | 2.14e-01 | 2.14e-01 | 5.22e-01 | 2.14e-01 | 1.74e-01 | 4.89e-01 | 2.14e-01 | 6.89e-02 | 8.78e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -1.37e+04 | -1.82e+04 | -1.40e+04 | -7.57e+03 | **-1.56e+04** | -7.66e+03 | -9.02e+03 | **-1.45e+04** | -9.19e+03 | 2.50e+03 | 3.37e+03 | 3.20e+03 | – | – | – |
| Exponential ° | 0 | 3.75e-08 | 3.31e-08 | **0** | 3.01e-07 | 1.10e-07 | **0** | 5.39e-07 | 1.01e-07 | 0 | 5.35e-07 | 4.83e-08 | 100 | 0 | 0 |
| Griewank ° | 2.36e-08 | 6.77e-05 | 6.64e-05 | 1.84e-06 | 8.10e-04 | 3.54e-04 | 5.90e-03 | 1.31e-02 | 9.16e-03 | 8.92e-03 | 1.87e-02 | 1.04e-02 | 0 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 87 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 9.75e-03 | 0 | 0 | 2.23e-02 | 0 | 0 | 3.63e-02 | 100 | 100 | 7 |
| LennardJones ‡ | -2.40e+01 | -2.61e+01 | -2.47e+01 | -1.92e+01 | -1.81e+01 | -2.09e+01 | -1.71e+01 | -1.80e+01 | -2.04e+01 | 4.61e+00 | 3.11e+00 | 4.14e+00 | – | – | – |
| Levy03 | 1.59e-03 | 7.19e-06 | 3.86e-05 | 2.28e-03 | 4.34e-05 | 1.34e-04 | 7.13e-03 | 2.11e-04 | 1.17e-02 | 1.88e-02 | 4.48e-04 | 3.24e-02 | 0 | 0 | 0 |
| Mishra01 | 7.25e-01 | 0 | 1.77e-01 | 1.10e+00 | **0** | 2.46e-01 | 1.10e+00 | **0** | 2.47e-01 | 2.14e-01 | 0 | 4.61e-02 | 0 | 100 | 0 |
| Mishra02 | 7.36e-01 | 6.92e-08 | 2.29e-01 | 1.35e+00 | **6.92e-08** | 2.70e-01 | 1.26e+00 | **6.92e-08** | 4.21e-01 | 3.22e-01 | 0 | 3.62e-01 | 0 | 0 | 0 |
| Mishra07 § | 7.00e+64 | 6.98e+64 | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 7.48e+61 | 1.21e+49 | 9.35e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.13e-08 | 2.01e-08 | 2.98e-08 | 2.11e-07 | 7.69e-08 | 1.17e-07 | 3.15e-07 | 2.20e-07 | 1.87e-07 | 20 | 40 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.51e+03 | 2.62e+03 | 2.61e+03 | 2.81e+03 | 2.81e+03 | 2.81e+03 | 2.73e+03 | 2.76e+03 | 2.82e+03 | 1.38e+02 | 1.22e+02 | 1.13e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.12e-09 | 3.75e-33 | 2.20e-10 | 3.98e-06 | 2.33e-18 | 1.39e-06 | 1.22e-05 | 2.28e-05 | 6.18e-05 | 2.30e-05 | 5.58e-05 | 1.16e-04 | – | – | – |
| Qing | 8.97e+01 | 3.42e+00 | 1.80e+01 | 2.12e+02 | 3.78e+01 | 1.50e+02 | 2.27e+02 | 5.62e+01 | 2.19e+02 | 8.75e+01 | 6.15e+01 | 2.05e+02 | 0 | 0 | 0 |
| Quartic † | 8.71e-04 | 1.23e-02 | 6.67e-04 | 1.85e-03 | 1.82e-02 | 1.81e-03 | 2.00e-03 | 2.08e-02 | 1.84e-03 | 6.99e-04 | 6.85e-03 | 4.74e-04 | 0 | 0 | 0 |
| Quintic | 2.61e+00 | 2.58e-01 | 4.88e+00 | 6.58e+00 | **9.96e-01** | 1.89e+01 | 6.52e+00 | **1.53e+00** | 1.98e+01 | 1.96e+00 | 2.00e+00 | 1.19e+01 | 0 | 0 | 0 |
| Rana ‡ | -6.72e+03 | -1.37e+04 | -7.09e+03 | -5.10e+03 | **-1.36e+04** | -4.76e+03 | -5.21e+03 | **-1.36e+04** | -4.91e+03 | 5.89e+02 | 4.53e+01 | 7.93e+02 | – | – | – |
| Salomon ° | 2.00e-01 | 4.00e-01 | 2.00e-01 | 2.00e-01 | 5.00e-01 | 3.00e-01 | 2.07e-01 | 5.13e-01 | 2.73e-01 | 2.58e-02 | 9.90e-02 | 4.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.46e-04 | 0 | 0 | 7.81e-02 | 0 | 0 | 9.21e-01 | 0 | 0 | 1.92e+00 | 0 | 100 | 0 | 93 |
| YaoLiu04 ° | 2.33e-03 | 7.07e-01 | 2.67e-02 | **6.44e-03** | 1.08e+00 | 5.79e-02 | **6.48e-03** | 1.06e+00 | 5.85e-02 | 3.08e-03 | 2.88e-01 | 2.27e-02 | 0 | 0 | 0 |
| Zacharov ° | 5.74e-02 | 2.90e+00 | 6.97e-02 | 2.76e-01 | 8.42e+00 | **1.23e-01** | 2.55e-01 | 1.02e+01 | **1.26e-01** | 1.42e-01 | 6.18e+00 | 3.76e-02 | 0 | 0 | 0 |
| ZeroSum ° | 1.33e+00 | 1.15e+00 | 1.21e+00 | 1.96e+00 | 1.88e+00 | 1.54e+00 | 2.09e+00 | 2.01e+00 | 1.67e+00 | 6.08e-01 | 5.39e-01 | 4.07e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 6.02e-06 | 0 | 7.72e-08 | 1.53e-05 | 5.87e-08 | 2.16e-07 | 3.25e-05 | 2.22e-07 | 2.45e-07 | 3.26e-05 | 4.73e-07 | 1.05e-07 | 0 | 13 | 0 |
| Ackley01 ° | 6.69e-03 | 3.04e+00 | 1.20e-01 | **9.85e-03** | 5.08e+00 | 1.95e-01 | **9.92e-03** | 5.32e+00 | 2.00e-01 | 2.09e-03 | 1.44e+00 | 7.79e-02 | 0 | 0 | 0 |
| Alpine01 ° | 1.40e-02 | 3.11e-01 | 2.74e-02 | **2.22e-02** | 1.06e+00 | 7.34e-01 | **2.35e-02** | 9.99e-01 | 7.28e-01 | 5.08e-03 | 3.96e-01 | 6.66e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.77e+16 | -9.77e+19 | -4.22e+18 | -1.40e+12 | -1.32e+18 | -1.42e+18 | -1.31e+15 | -8.48e+18 | -1.75e+18 | 4.53e+15 | 2.48e+19 | 1.49e+18 | – | – | – |
| Brown ° | 3.33e-06 | 5.50e-02 | 4.85e-04 | **6.09e-06** | 1.22e-01 | 1.11e-03 | **7.30e-06** | 1.96e-01 | 1.23e-03 | 3.94e-06 | 1.79e-01 | 5.73e-04 | 0 | 0 | 0 |
| ChungReynolds ° | 1.31e-06 | 7.45e+01 | 2.19e-02 | **5.39e-06** | 3.38e+02 | 1.34e-01 | **8.08e-06** | 1.42e+03 | 1.55e-01 | 7.22e-06 | 2.74e+03 | 1.21e-01 | 0 | 0 | 0 |
| Cigar ° | 6.50e+02 | 5.31e+06 | 1.99e+05 | **2.23e+03** | 2.16e+07 | 3.32e+05 | **2.19e+03** | 3.62e+07 | 3.46e+05 | 1.04e+03 | 4.89e+07 | 1.17e+05 | 0 | 0 | 0 |
| CosineMixture | 1.58e+00 | 0 | 8.08e-01 | 1.81e+00 | **0** | 1.84e+00 | 1.99e+00 | **6.41e-02** | 1.79e+00 | 3.51e-01 | 9.99e-02 | 7.49e-01 | 0 | 53 | 0 |
| Csendes ° | 0 | 6.23e-08 | 0 | 0 | 1.04e-06 | 0 | 0 | 1.58e-06 | 0 | 0 | 2.03e-06 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.65e-01 | 3.30e-01 | 3.79e-01 | 5.28e-01 | **3.41e-01** | 4.29e-01 | 5.22e-01 | **3.39e-01** | 4.74e-01 | 3.23e-02 | 4.09e-03 | 1.25e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.41e-01 | 2.51e+00 | 6.27e-01 | 1.41e+00 | 3.92e+00 | 1.41e+00 | 1.18e+00 | 3.49e+00 | 1.25e+00 | 3.42e-01 | 1.11e+00 | 3.24e-01 | 0 | 0 | 0 |
| DixonPrice | 6.69e-01 | 2.34e+01 | 8.00e-01 | **6.76e-01** | 3.70e+01 | 1.23e+00 | **6.97e-01** | 4.78e+01 | 1.35e+00 | 6.47e-02 | 3.17e+01 | 4.93e-01 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 7.11e-01 | 3.81e-01 | 2.14e-01 | 7.70e-01 | 3.81e-01 | 2.92e-01 | 7.76e-01 | 3.90e-01 | 8.59e-02 | 4.85e-02 | 3.66e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.73e+04 | -2.56e+04 | -2.01e+04 | -1.03e+04 | -1.74e+04 | -9.26e+03 | -1.12e+04 | -1.74e+04 | -1.22e+04 | 2.37e+03 | 6.32e+03 | 4.95e+03 | – | – | – |
| Exponential ° | 5.73e-08 | 4.72e-04 | 7.40e-06 | **1.16e-07** | 1.22e-03 | 1.83e-05 | **1.31e-07** | 2.07e-03 | 1.82e-05 | 5.64e-08 | 2.43e-03 | 7.70e-06 | 0 | 0 | 0 |
| Griewank ° | 3.20e-05 | 1.54e-01 | 5.37e-03 | 7.75e-05 | 4.44e-01 | 1.01e-02 | 5.00e-03 | 4.51e-01 | 1.79e-02 | 1.04e-02 | 1.80e-01 | 1.67e-02 | 0 | 0 | 0 |
| Infinity ° | 0 | 6.23e-08 | 0 | 0 | 1.04e-06 | 0 | 0 | 1.58e-06 | 0 | 0 | 2.03e-06 | 0 | 100 | 0 | 100 |
| Katsuura ° | 3.57e-03 | 0 | 4.63e+20 | 4.89e-02 | **0** | 6.58e+40 | 7.10e-02 | **0** | 9.05e+98 | 8.66e-02 | 0 | 3.51e+99 | 0 | 100 | 0 |
| LennardJones ‡ | -2.67e+01 | -3.20e+01 | -3.71e+01 | -1.56e+01 | -2.35e+01 | -3.10e+01 | -1.77e+01 | -2.30e+01 | -2.85e+01 | 4.82e+00 | 5.33e+00 | 6.71e+00 | – | – | – |
| Levy03 | 1.10e-02 | 3.23e-02 | 7.01e-02 | **7.69e-02** | 1.42e+00 | 2.74e-01 | **8.66e-02** | 1.85e+00 | 2.74e-01 | 6.64e-02 | 1.69e+00 | 1.44e-01 | 0 | 0 | 0 |
| Mishra01 | 1.15e+01 | 4.98e-07 | 1.02e+00 | 1.92e+01 | **3.38e-06** | 1.67e+00 | 2.52e+01 | **1.79e-05** | 2.65e+00 | 2.70e+01 | 3.42e-05 | 2.92e+00 | 0 | 0 | 0 |
| Mishra02 | 1.10e+01 | 9.94e-07 | 1.19e+00 | 1.90e+01 | **1.18e-05** | 3.43e+00 | 2.28e+01 | **1.54e-05** | 7.87e+00 | 1.10e+01 | 2.30e-05 | 1.31e+01 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.66e-08 | 1.46e-07 | 1.40e-08 | 2.03e-07 | 6.28e-07 | 2.49e-07 | 3.31e-07 | 1.55e-06 | 6.03e-07 | 20 | 13 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 4.63e+03 | 4.65e+03 | 4.72e+03 | 4.73e+03 | 4.85e+03 | 4.82e+03 | 4.78e+03 | 4.87e+03 | 4.85e+03 | 1.24e+02 | 1.26e+02 | 6.42e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.50e-10 | 3.75e-33 | 4.56e-11 | 2.15e-07 | 2.24e-24 | 7.69e-07 | 1.95e-05 | 1.56e-05 | 5.24e-05 | 4.94e-05 | 3.23e-05 | 8.26e-05 | – | – | – |
| Qing | 1.24e+03 | 4.61e+04 | 1.06e+03 | 2.99e+03 | 1.32e+05 | 3.51e+03 | 3.20e+03 | 2.34e+05 | 3.61e+03 | 1.52e+03 | 2.78e+05 | 1.61e+03 | 0 | 0 | 0 |
| Quartic † | 2.00e-03 | 5.11e-02 | 3.16e-03 | 4.51e-03 | 1.15e-01 | 5.41e-03 | 4.50e-03 | 1.37e-01 | 5.15e-03 | 1.81e-03 | 7.57e-02 | 1.46e-03 | 0 | 0 | 0 |
| Quintic | 1.34e+01 | 1.18e+01 | 4.13e+01 | 2.58e+01 | 3.03e+01 | 8.13e+01 | 2.90e+01 | 3.03e+01 | 7.40e+01 | 1.10e+01 | 1.25e+01 | 1.77e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.54e+03 | -2.30e+04 | -8.69e+03 | -5.96e+03 | **-2.29e+04** | -5.89e+03 | -6.14e+03 | **-2.29e+04** | -5.93e+03 | 5.72e+02 | 7.09e+01 | 8.96e+02 | – | – | – |
| Salomon ° | 3.00e-01 | 1.30e+00 | 5.00e-01 | **4.00e-01** | 1.80e+00 | 6.00e-01 | **3.60e-01** | 2.03e+00 | 5.67e-01 | 5.07e-02 | 5.99e-01 | 4.88e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.92e-01 | 1.18e-08 | **0** | 1.43e+01 | 4.65e-07 | **7.60e-08** | 5.51e+02 | 1.53e-04 | 2.16e-07 | 9.94e+02 | 5.63e-04 | 73 | 0 | 0 |
| YaoLiu04 ° | 9.82e-02 | 2.31e+00 | 3.43e-01 | 3.95e-01 | 2.84e+00 | 5.33e-01 | 4.52e-01 | 2.81e+00 | 5.18e-01 | 3.16e-01 | 3.60e-01 | 1.08e-01 | 0 | 0 | 0 |
| Zacharov ° | 1.06e+01 | 5.51e+01 | 3.38e+00 | 1.43e+01 | 1.25e+02 | **7.17e+00** | 1.51e+01 | 1.23e+02 | **6.60e+00** | 3.66e+00 | 4.09e+01 | 2.19e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.34e+00 | 1.37e+00 | 1.05e+00 | 2.35e+00 | 1.95e+00 | 1.69e+00 | 2.31e+00 | 2.10e+00 | 1.67e+00 | 6.34e-01 | 5.11e-01 | 3.82e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 2.12e-04 | 7.73e-06 | 1.06e-06 | 3.26e-04 | 3.07e-05 | **1.61e-06** | 3.22e-04 | 3.06e-05 | **1.74e-06** | 8.63e-05 | 2.11e-05 | 6.26e-07 | 0 | 0 | 0 |
| Ackley01 ° | 8.09e-02 | 7.52e+00 | 1.17e+00 | **1.20e-01** | 1.07e+01 | 2.65e+00 | **1.20e-01** | 1.08e+01 | 2.51e+00 | 2.60e-02 | 1.71e+00 | 4.89e-01 | 0 | 0 | 0 |
| Alpine01 ° | 8.65e-02 | 7.44e+00 | 1.91e+00 | **1.18e-01** | 8.73e+00 | 4.67e+00 | **1.96e-01** | 1.01e+01 | 5.25e+00 | 2.17e-01 | 2.49e+00 | 2.33e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -5.93e+23 | -4.09e+29 | -8.17e+26 | -1.54e+19 | **-9.55e+27** | -1.37e+25 | -4.05e+22 | **-5.82e+28** | -1.50e+26 | 1.53e+23 | 1.06e+29 | 2.31e+26 | – | – | – |
| Brown ° | 9.72e-04 | 3.28e+00 | 2.57e-02 | **1.52e-03** | 9.59e+00 | 5.35e-02 | **1.53e-03** | 1.18e+01 | 5.73e-02 | 4.01e-04 | 7.22e+00 | 2.47e-02 | 0 | 0 | 0 |
| ChungReynolds ° | 4.52e-02 | 3.03e+05 | 4.48e+01 | **1.82e-01** | 2.17e+06 | 1.32e+02 | **2.20e-01** | 4.26e+06 | 1.90e+02 | 1.89e-01 | 5.07e+06 | 1.54e+02 | 0 | 0 | 0 |
| Cigar ° | 1.94e+05 | 6.26e+08 | 5.88e+06 | **3.23e+05** | 1.28e+09 | 1.16e+07 | **3.67e+05** | 1.36e+09 | 1.26e+07 | 1.22e+05 | 5.64e+08 | 3.90e+06 | 0 | 0 | 0 |
| CosineMixture | 5.22e+00 | 0 | 4.46e+00 | 6.64e+00 | **8.28e-01** | 7.63e+00 | 6.65e+00 | **9.09e-01** | 7.12e+00 | 8.44e-01 | 4.72e-01 | 1.32e+00 | 0 | 7 | 0 |
| Csendes ° | 0 | 6.08e-05 | 0 | **0** | 1.76e-04 | 1.51e-08 | **0** | 1.87e-04 | 1.55e-08 | 0 | 1.27e-04 | 0 | 100 | 0 | 20 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 5.02e-01 | 3.50e-01 | 4.24e-01 | 5.61e-01 | **3.58e-01** | 4.72e-01 | 5.65e-01 | **3.65e-01** | 5.25e-01 | 5.74e-02 | 1.53e-02 | 1.11e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.51e+00 | 5.64e+00 | 1.41e+00 | 3.92e+00 | 7.68e+00 | 3.92e+00 | 3.67e+00 | 8.17e+00 | 3.57e+00 | 1.01e+00 | 1.27e+00 | 1.53e+00 | 0 | 0 | 0 |
| DixonPrice | 1.36e+00 | 1.69e+03 | 1.54e+01 | **2.29e+00** | 3.45e+03 | 2.61e+01 | **2.62e+00** | 3.47e+03 | 2.67e+01 | 1.36e+00 | 1.55e+03 | 7.60e+00 | 0 | 0 | 0 |
| DropWave ° | 3.81e-01 | 8.73e-01 | 5.22e-01 | **5.22e-01** | 9.20e-01 | 6.31e-01 | **4.94e-01** | 9.10e-01 | 6.02e-01 | 5.87e-02 | 2.30e-02 | 4.97e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.34e+04 | -3.75e+04 | -2.77e+04 | -1.17e+04 | -2.03e+04 | -1.21e+04 | -1.35e+04 | -2.17e+04 | -1.55e+04 | 4.26e+03 | 9.75e+03 | 6.58e+03 | – | – | – |
| Exponential ° | 1.06e-05 | 3.46e-02 | 3.34e-04 | **2.13e-05** | 6.66e-02 | 5.75e-04 | **2.20e-05** | 6.63e-02 | 6.50e-04 | 8.36e-06 | 1.95e-02 | 2.38e-04 | 0 | 0 | 0 |
| Griewank ° | 5.37e-03 | 1.14e+00 | 1.25e-01 | **1.03e-02** | 1.27e+00 | 2.12e-01 | **3.55e-02** | 1.32e+00 | 2.25e-01 | 3.98e-02 | 1.81e-01 | 7.17e-02 | 0 | 0 | 0 |
| Infinity ° | 0 | 6.08e-05 | 0 | **0** | 1.76e-04 | 1.51e-08 | **0** | 1.87e-04 | 1.55e-08 | 0 | 1.27e-04 | 0 | 100 | 0 | 20 |
| Levy03 | 4.47e-01 | 4.91e+00 | 9.26e-01 | **6.60e-01** | 1.69e+01 | 1.53e+00 | **6.93e-01** | 1.59e+01 | 1.77e+00 | 1.34e-01 | 5.56e+00 | 7.49e-01 | 0 | 0 | 0 |
| Mishra01 | 7.59e+03 | 5.00e-03 | 1.32e+02 | 5.00e+05 | **1.44e-02** | 1.07e+03 | 5.18e+06 | **1.73e-02** | 7.57e+03 | 1.50e+07 | 1.10e-02 | 1.17e+04 | 0 | 0 | 0 |
| Mishra02 | 1.30e+04 | 4.24e-03 | 3.96e+01 | 3.53e+05 | **1.43e-02** | 3.19e+03 | 5.97e+07 | **1.64e-02** | 7.56e+03 | 1.92e+08 | 7.55e-03 | 8.70e+03 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 9.07e-08 | 4.84e-08 | 6.44e-08 | 1.46e-06 | 2.69e-07 | 5.67e-07 | 3.50e-06 | 5.46e-07 | 1.46e-06 | 27 | 33 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 7.65e+03 | 7.75e+03 | 7.74e+03 | 7.76e+03 | 7.84e+03 | 7.86e+03 | 7.80e+03 | 7.87e+03 | 7.87e+03 | 9.82e+01 | 9.48e+01 | 8.84e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 3.52e-12 | 3.75e-33 | 2.39e-10 | 4.17e-06 | 1.76e-27 | 4.08e-07 | 5.68e-05 | 2.54e-05 | 2.57e-05 | 9.76e-05 | 7.96e-05 | 4.26e-05 | – | – | – |
| Qing | 2.04e+04 | 2.09e+07 | 1.35e+04 | 3.18e+04 | 1.43e+08 | 2.46e+04 | 3.29e+04 | 1.60e+08 | 2.67e+04 | 9.43e+03 | 1.20e+08 | 9.62e+03 | 0 | 0 | 0 |
| Quartic † | 8.02e-03 | 4.29e-01 | 1.19e-02 | 1.06e-02 | 8.24e-01 | 1.85e-02 | 1.25e-02 | 8.48e-01 | 1.93e-02 | 4.65e-03 | 3.00e-01 | 5.90e-03 | 0 | 0 | 0 |
| Quintic | 8.76e+01 | 1.08e+02 | 1.74e+02 | 1.19e+02 | 1.47e+02 | 1.89e+02 | 1.20e+02 | 1.55e+02 | 1.95e+02 | 2.08e+01 | 3.92e+01 | 1.76e+01 | 0 | 0 | 0 |
| Rana ‡ | -9.19e+03 | -3.63e+04 | -1.21e+04 | -7.41e+03 | **-2.98e+04** | -7.20e+03 | -7.56e+03 | **-2.91e+04** | -7.51e+03 | 6.82e+02 | 3.77e+03 | 1.38e+03 | – | – | – |
| Salomon ° | 6.00e-01 | 5.50e+00 | 1.00e+00 | **6.00e-01** | 6.20e+00 | 1.10e+00 | **6.33e-01** | 6.30e+00 | 1.19e+00 | 4.88e-02 | 6.35e-01 | 1.33e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 6.55e-08 | 1.75e+04 | 2.36e-06 | **8.43e-06** | 5.55e+07 | 2.18e-02 | **2.65e-04** | 2.04e+12 | 3.74e-02 | 5.54e-04 | 7.85e+12 | 4.23e-02 | 0 | 0 | 0 |
| YaoLiu04 ° | 1.99e+00 | 2.99e+00 | 1.17e+00 | 2.96e+00 | 3.87e+00 | **1.85e+00** | 2.93e+00 | 3.80e+00 | **1.87e+00** | 5.65e-01 | 4.77e-01 | 3.25e-01 | 0 | 0 | 0 |
| Zacharov ° | 8.99e+01 | 3.11e+02 | 4.57e+01 | 1.36e+02 | 4.43e+02 | **6.69e+01** | 1.32e+02 | 4.44e+02 | **6.75e+01** | 2.24e+01 | 9.72e+01 | 1.38e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.36e+00 | 1.10e+00 | 1.15e+00 | 2.27e+00 | 1.98e+00 | 1.84e+00 | 2.34e+00 | 2.30e+00 | 1.85e+00 | 6.12e-01 | 9.70e-01 | 3.82e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 9.32e-04 | 2.14e-04 | 7.86e-06 | 2.31e-03 | 4.40e-04 | **1.21e-05** | 2.02e-03 | 4.97e-04 | **1.24e-05** | 7.63e-04 | 2.17e-04 | 3.51e-06 | 0 | 0 | 0 |
| Ackley01 ° | 6.33e-01 | 1.26e+01 | 3.44e+00 | **9.91e-01** | 1.50e+01 | 3.58e+00 | **1.00e+00** | 1.50e+01 | 3.58e+00 | 2.29e-01 | 1.25e+00 | 8.94e-02 | 0 | 0 | 0 |
| Alpine01 ° | 2.50e-01 | 2.57e+01 | 9.95e+00 | **2.24e+00** | 3.17e+01 | 1.80e+01 | **2.52e+00** | 3.47e+01 | 1.80e+01 | 2.09e+00 | 6.25e+00 | 3.45e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.43e+27 | -1.62e+42 | -2.12e+38 | -1.39e+23 | **-3.55e+40** | -7.07e+35 | -2.08e+26 | **-1.64e+41** | -2.06e+37 | 4.93e+26 | 4.09e+41 | 5.72e+37 | – | – | – |
| Brown ° | 3.03e-02 | 3.42e+01 | 5.06e-01 | **4.59e-02** | 8.75e+01 | 9.57e-01 | **4.81e-02** | 9.29e+01 | 9.20e-01 | 1.31e-02 | 3.75e+01 | 2.71e-01 | 0 | 0 | 0 |
| ChungReynolds ° | 6.23e+01 | 5.35e+07 | 7.95e+03 | **9.92e+01** | 9.33e+07 | 1.84e+04 | **1.13e+02** | 9.07e+07 | 1.89e+04 | 4.89e+01 | 2.60e+07 | 8.09e+03 | 0 | 0 | 0 |
| Cigar ° | 7.68e+06 | 4.63e+09 | 8.35e+07 | **9.73e+06** | 8.35e+09 | 1.55e+08 | **1.07e+07** | 8.37e+09 | 1.42e+08 | 2.74e+06 | 2.16e+09 | 2.75e+07 | 0 | 0 | 0 |
| CosineMixture | 1.52e+01 | 2.37e+00 | 1.12e+01 | 1.89e+01 | **3.77e+00** | 1.72e+01 | 1.87e+01 | **3.69e+00** | 1.71e+01 | 2.43e+00 | 7.86e-01 | 2.81e+00 | 0 | 0 | 0 |
| Csendes ° | 1.78e-08 | 1.95e-03 | 6.26e-07 | **1.10e-07** | 5.08e-03 | 1.61e-06 | **1.35e-07** | 5.15e-03 | 1.92e-06 | 9.46e-08 | 1.83e-03 | 1.41e-06 | 0 | 0 | 0 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 5.36e-01 | 3.89e-01 | 4.72e-01 | 6.43e-01 | **4.12e-01** | 7.53e-01 | 6.75e-01 | **4.13e-01** | 6.89e-01 | 8.10e-02 | 2.08e-02 | 1.17e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 7.68e+00 | 1.00e+01 | 3.92e+00 | 1.23e+01 | 1.57e+01 | **7.68e+00** | 1.16e+01 | 1.47e+01 | **8.18e+00** | 2.24e+00 | 2.15e+00 | 2.55e+00 | 0 | 0 | 0 |
| DixonPrice | 3.96e+01 | 3.61e+04 | 2.17e+02 | **5.98e+01** | 6.90e+04 | 3.22e+02 | **6.35e+01** | 6.82e+04 | 3.21e+02 | 2.02e+01 | 2.08e+04 | 4.77e+01 | 0 | 0 | 0 |
| DropWave ° | 6.31e-01 | 9.46e-01 | 7.70e-01 | **7.11e-01** | 9.68e-01 | 8.14e-01 | **6.92e-01** | 9.65e-01 | 7.99e-01 | 4.92e-02 | 8.07e-03 | 2.55e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.05e+04 | -4.66e+04 | -3.29e+04 | -1.42e+04 | -3.31e+04 | -1.29e+04 | -1.44e+04 | -3.03e+04 | -1.88e+04 | 2.03e+03 | 1.20e+04 | 9.32e+03 | – | – | – |
| Exponential ° | 3.95e-04 | 2.43e-01 | 4.45e-03 | **4.98e-04** | 3.52e-01 | 6.75e-03 | **5.22e-04** | 3.66e-01 | 6.70e-03 | 1.06e-04 | 7.69e-02 | 1.49e-03 | 0 | 0 | 0 |
| Griewank ° | 8.13e-02 | 2.18e+00 | 7.14e-01 | **1.32e-01** | 2.92e+00 | 8.96e-01 | **1.44e-01** | 3.05e+00 | 8.77e-01 | 4.97e-02 | 5.52e-01 | 9.63e-02 | 0 | 0 | 0 |
| Infinity ° | 1.78e-08 | 1.95e-03 | 6.26e-07 | **1.10e-07** | 5.08e-03 | 1.61e-06 | **1.35e-07** | 5.15e-03 | 1.92e-06 | 9.46e-08 | 1.83e-03 | 1.41e-06 | 0 | 0 | 0 |
| Levy03 | 2.14e+00 | 3.76e+01 | 3.51e+00 | **2.57e+00** | 4.77e+01 | 8.96e+00 | **2.76e+00** | 4.71e+01 | 8.48e+00 | 6.26e-01 | 7.87e+00 | 3.65e+00 | 0 | 0 | 0 |
| Mishra01 | 1.12e+15 | 1.78e-01 | 4.78e+07 | 7.90e+18 | **3.81e-01** | 4.55e+12 | 3.54e+20 | **4.15e-01** | 3.07e+16 | 9.50e+20 | 2.45e-01 | 1.18e+17 | 0 | 0 | 0 |
| Mishra02 | 1.89e+17 | 1.74e-01 | 3.99e+09 | 2.78e+20 | **3.57e-01** | 8.50e+12 | 1.78e+21 | **1.14e+00** | 9.10e+17 | 3.09e+21 | 3.00e+00 | 3.52e+18 | 0 | 0 | 0 |
| Mishra11 ° | 3.15e-08 | 0 | 0 | 1.70e-06 | 2.29e-07 | 6.98e-08 | 3.56e-06 | 1.63e-06 | 1.40e-06 | 6.17e-06 | 2.32e-06 | 2.64e-06 | 0 | 20 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.16e+04 | 1.18e+04 | 1.18e+04 | 1.19e+04 | 1.19e+04 | 1.19e+04 | 1.19e+04 | 1.19e+04 | 1.19e+04 | 1.46e+02 | 1.09e+02 | 8.35e+01 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.48e-09 | 3.75e-33 | 1.16e-10 | 9.82e-07 | 6.54e-23 | 2.36e-08 | 3.13e-05 | 4.44e-05 | 2.32e-05 | 8.78e-05 | 9.41e-05 | 5.93e-05 | – | – | – |
| Qing | 1.66e+05 | 9.44e+08 | 2.85e+05 | **1.86e+05** | 1.92e+09 | 1.31e+06 | **1.95e+05** | 2.04e+09 | 1.75e+06 | 2.38e+04 | 8.84e+08 | 1.46e+06 | 0 | 0 | 0 |
| Quartic † | 1.98e-02 | 3.54e+00 | 4.17e-02 | **2.72e-02** | 5.88e+00 | 7.91e-02 | **2.80e-02** | 6.39e+00 | 7.96e-02 | 7.06e-03 | 2.27e+00 | 2.21e-02 | 0 | 0 | 0 |
| Quintic | 2.49e+02 | 5.01e+02 | 3.16e+02 | **3.10e+02** | 1.03e+03 | 3.45e+02 | **3.06e+02** | 1.04e+03 | 3.47e+02 | 3.02e+01 | 3.30e+02 | 1.95e+01 | 0 | 0 | 0 |
| Rana ‡ | -9.68e+03 | -3.86e+04 | -1.92e+04 | -8.87e+03 | **-2.95e+04** | -8.45e+03 | -8.79e+03 | **-3.00e+04** | -9.16e+03 | 6.05e+02 | 4.86e+03 | 2.85e+03 | – | – | – |
| Salomon ° | 1.00e+00 | 1.12e+01 | 2.00e+00 | **1.20e+00** | 1.28e+01 | 2.30e+00 | **1.14e+00** | 1.29e+01 | 2.35e+00 | 8.28e-02 | 1.02e+00 | 1.92e-01 | 0 | 0 | 0 |
| XinSheYang01 † | 1.00e-02 | 2.07e+16 | 2.11e-01 | 6.19e-01 | 1.20e+21 | 3.62e+00 | 3.01e+00 | 2.79e+23 | 4.20e+00 | 5.29e+00 | 8.49e+23 | 3.86e+00 | 0 | 0 | 0 |
| YaoLiu04 ° | 3.49e+00 | 4.09e+00 | 2.53e+00 | 4.41e+00 | 4.50e+00 | **3.27e+00** | 4.51e+00 | 4.47e+00 | **3.34e+00** | 5.00e-01 | 2.41e-01 | 5.96e-01 | 0 | 0 | 0 |
| Zacharov ° | 3.07e+02 | 8.12e+02 | 1.80e+02 | 4.45e+02 | 9.56e+02 | **2.58e+02** | 4.42e+02 | 1.01e+03 | **2.82e+02** | 7.54e+01 | 1.58e+02 | 6.67e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.37e+00 | 1.37e+00 | 1.43e+00 | 2.45e+00 | 2.26e+00 | 2.00e+00 | 2.35e+00 | 2.36e+00 | 2.05e+00 | 4.92e-01 | 7.21e-01 | 4.68e-01 | 0 | 0 | 0 |

**Table A24. Unshifted mathematical functions, profile 100 × 500.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Alpine01 ° | 0 | 0 | 1.49e-05 | 5.68e-04 | **0** | 5.64e-04 | 5.43e-04 | **0** | 4.58e-04 | 5.69e-04 | 0 | 2.79e-04 | 13 | 100 | 0 |
| Alpine02 ‡ | -2.34e+04 | -2.37e+04 | -2.37e+04 | -2.11e+04 | -2.37e+04 | -2.37e+04 | -1.95e+04 | -2.08e+04 | -2.18e+04 | 4.47e+03 | 5.11e+03 | 3.88e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.70e-01 | 2.26e-01 | 2.25e-01 | 3.09e-01 | 2.94e-01 | 3.12e-01 | 3.08e-01 | 2.81e-01 | 2.99e-01 | 1.69e-02 | 2.80e-02 | 4.77e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.68e-06 | 0 | 2.68e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 7.36e-06 | 0 | 2.83e-04 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 7.38e-02 | 6.38e-02 | 0 | 3.89e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -7.17e+03 | -7.93e+03 | -7.25e+03 | -5.86e+03 | -6.89e+03 | -6.56e+03 | -5.79e+03 | -6.81e+03 | -6.42e+03 | 8.42e+02 | 7.03e+02 | 6.49e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 1.72e-02 | 1.03e-02 | 3.72e-02 | 8.61e-02 | 5.18e-02 | 1.14e-01 | 9.23e-02 | 6.35e-02 | 1.51e-01 | 6.32e-02 | 6.67e-02 | 27 | 0 | 0 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | -2.99e+00 | -3.00e+00 | -3.00e+00 | 2.06e-02 | 1.84e-03 | 9.19e-03 | – | – | – |
| Levy03 | 3.19e-05 | 0 | 5.68e-07 | 8.13e-05 | **0** | 1.61e-06 | 7.98e-05 | **0** | 1.55e-06 | 3.05e-05 | 0 | 6.73e-07 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.45e+03 | 2.18e+02 | 1.47e+00 | 5.70e+04 | 1.74e+05 | 2.77e+03 | 3.78e+05 | 1.07e+06 | 2.66e+06 | 8.06e+05 | 1.68e+06 | 8.95e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.81e-08 | 1.44e-08 | 0 | 4.17e-08 | 7.86e-08 | 1.90e-08 | 4.64e-08 | 1.31e-07 | 2.87e-08 | 33 | 47 | 53 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 6.03e+02 | 0 | 0 | 4.96e+02 | 2.01e+02 | 0 | 3.09e+02 | 3.51e+02 | 100 | 20 | 73 |
| OddSquare ‡ | -7.40e-01 | -7.43e-01 | -7.73e-01 | -7.38e-01 | -7.43e-01 | -7.40e-01 | -7.38e-01 | -6.52e-01 | -7.42e-01 | 1.42e-03 | 1.21e-01 | 8.66e-03 | – | – | – |
| Parsopoulos ‡ | 1.44e-09 | 3.75e-33 | 1.28e-10 | 2.31e-05 | 1.87e-32 | 1.30e-07 | 3.94e-05 | 3.91e-05 | 3.27e-05 | 5.78e-05 | 1.21e-04 | 5.71e-05 | – | – | – |
| Qing | 1.15e-01 | 0 | 9.21e-04 | 3.38e-01 | **0** | 9.50e-02 | 2.10e+00 | **0** | 8.32e-01 | 4.53e+00 | 0 | 1.51e+00 | 0 | 100 | 0 |
| Quartic † | 1.39e-04 | 2.63e-04 | 2.01e-04 | 2.58e-04 | 9.79e-04 | 3.01e-04 | 2.92e-04 | 1.15e-03 | 3.56e-04 | 1.39e-04 | 6.65e-04 | 1.76e-04 | 0 | 0 | 0 |
| Quintic | 1.71e-01 | 0 | 1.84e-02 | 3.07e-01 | **0** | 3.58e-02 | 4.72e-01 | **0** | 2.24e-01 | 6.06e-01 | 0 | 6.86e-01 | 0 | 100 | 0 |
| Rana ‡ | -3.90e+03 | -4.48e+03 | -4.08e+03 | -3.46e+03 | **-4.32e+03** | -3.33e+03 | -3.37e+03 | **-4.32e+03** | -3.36e+03 | 3.72e+02 | 6.20e+01 | 3.83e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.13e-01 | 9.99e-02 | 0 | 3.52e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.03e+00 | 0 | 1.08e+00 | 1.73e+00 | 1.43e+00 | 1.35e+00 | 1.81e+00 | 1.15e+00 | 1.37e+00 | 4.46e-01 | 7.49e-01 | 2.49e-01 | 0 | 27 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 3.06e-08 | 0 | 0 | 2.91e-08 | 0 | 0 | 1.70e-08 | 0 | 0 | 7 | 100 | 100 |
| Ackley01 ° | 0 | 6.20e-08 | 5.97e-08 | **0** | 8.25e-07 | 1.17e-07 | **0** | 5.03e-01 | 1.22e-07 | 0 | 7.71e-01 | 5.09e-08 | 100 | 0 | 0 |
| Alpine01 ° | 6.00e-05 | 0 | 7.70e-05 | 1.59e-03 | **6.87e-08** | 1.95e-03 | 1.27e-03 | **1.86e-06** | 1.96e-03 | 7.31e-04 | 6.12e-06 | 7.64e-04 | 0 | 20 | 0 |
| Alpine02 ‡ | -2.16e+08 | -2.64e+08 | -4.35e+08 | -7.46e+07 | -7.42e+07 | -1.25e+08 | -7.43e+07 | -8.81e+07 | -1.58e+08 | 6.27e+07 | 7.56e+07 | 1.45e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 3.17e-08 | 1.05e-08 | **0** | 1.58e-06 | 5.71e-08 | **0** | 6.72e-06 | 9.76e-08 | 0 | 1.33e-05 | 1.04e-07 | 100 | 0 | 0 |
| CosineMixture | 7.14e-02 | 0 | 2.54e-02 | 1.26e-01 | **0** | 3.14e-02 | 1.40e-01 | **0** | 3.99e-02 | 5.53e-02 | 0 | 2.32e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.23e-01 | 3.11e-01 | 2.66e-01 | 4.22e-01 | 3.28e-01 | 3.15e-01 | 4.10e-01 | 3.22e-01 | 3.25e-01 | 4.20e-02 | 8.05e-03 | 5.00e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 6.27e-01 | 5.51e-01 | 6.27e-01 | 4.07e-01 | 1.65e-01 | 0 | 2.43e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 7.69e-01 | 6.67e-01 | 2.96e-04 | 3.95e-01 | 1.24e-03 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 2.81e-01 | 8.38e-02 | 0 | 8.43e-02 | 5.30e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.12e+04 | -1.50e+04 | -1.27e+04 | -9.47e+03 | -1.28e+04 | -1.04e+04 | -9.02e+03 | -1.21e+04 | -9.26e+03 | 1.55e+03 | 2.31e+03 | 2.53e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.23e-02 | 1.11e-02 | 7.56e-03 | 1.95e-02 | 1.02e-02 | 1.23e-02 | 2.03e-02 | 8.68e-03 | 67 | 20 | 33 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.24e+01 | -1.23e+01 | -1.27e+01 | -1.07e+01 | -1.23e+01 | -1.17e+01 | -1.02e+01 | -1.20e+01 | -1.06e+01 | 1.68e+00 | 7.26e-01 | 2.12e+00 | – | – | – |
| Levy03 | 1.12e-04 | 0 | 6.06e-06 | 5.05e-04 | **0** | 9.84e-06 | 4.51e-04 | **0** | 1.11e-05 | 1.86e-04 | 0 | 4.44e-06 | 0 | 100 | 0 |
| Mishra01 | 5.30e-02 | 0 | 1.69e-02 | 1.46e-01 | **0** | 3.05e-02 | 1.42e-01 | **0** | 3.10e-02 | 5.29e-02 | 0 | 1.21e-02 | 0 | 100 | 0 |
| Mishra02 | 1.31e-01 | 4.53e-08 | 2.12e-02 | 2.11e-01 | **4.53e-08** | 3.66e-02 | 2.13e-01 | **4.53e-08** | 3.90e-02 | 7.65e-02 | 0 | 1.19e-02 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.93e+25 | 1.68e+27 | 4.49e+24 | 4.35e+27 | 1.53e+29 | 1.00e+27 | 8.99e+28 | 2.68e+29 | 1.86e+27 | 2.89e+29 | 2.97e+29 | 2.59e+27 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 4.70e-08 | 2.61e-08 | 2.72e-08 | 1.71e-07 | 9.42e-08 | 2.81e-07 | 3.42e-07 | 1.43e-07 | 8.64e-07 | 40 | 33 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 1.22e+03 | 8.11e+02 | 5.14e+02 | 1.81e+03 | 1.41e+03 | 8.36e+02 | 1.71e+03 | 1.31e+03 | 6.17e+02 | 1.94e+02 | 3.08e+02 | 13 | 0 | 0 |
| OddSquare ‡ | -7.36e-01 | -3.93e-01 | -7.39e-01 | -5.35e-01 | -7.99e-02 | -5.38e-01 | -5.73e-01 | -1.30e-01 | -5.67e-01 | 1.32e-01 | 1.32e-01 | 1.40e-01 | – | – | – |
| Parsopoulos ‡ | 3.08e-10 | 3.75e-33 | 1.63e-09 | 8.12e-08 | 1.87e-32 | 2.76e-07 | 2.38e-05 | 8.19e-07 | 3.87e-05 | 5.75e-05 | 2.76e-06 | 6.89e-05 | – | – | – |
| Qing | 1.58e+01 | 0 | 3.28e+00 | 3.71e+01 | **0** | 3.29e+01 | 5.46e+01 | **0** | 4.00e+01 | 4.08e+01 | 0 | 3.32e+01 | 0 | 93 | 0 |
| Quartic † | 3.67e-04 | 2.99e-03 | 4.10e-04 | 6.55e-04 | 5.51e-03 | 1.02e-03 | 7.52e-04 | 6.64e-03 | 9.57e-04 | 3.40e-04 | 3.07e-03 | 2.98e-04 | 0 | 0 | 0 |
| Quintic | 7.54e-01 | 6.59e-07 | 1.03e-01 | 1.33e+00 | **3.87e-06** | 3.77e-01 | 1.83e+00 | **1.44e-05** | 1.67e+00 | 2.04e+00 | 3.68e-05 | 2.00e+00 | 0 | 0 | 0 |
| Rana ‡ | -5.53e+03 | -9.01e+03 | -5.49e+03 | -4.83e+03 | **-8.90e+03** | -4.13e+03 | -4.74e+03 | **-8.92e+03** | -4.23e+03 | 5.16e+02 | 5.02e+01 | 6.05e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 2.00e-01 | 9.99e-02 | 2.00e-01 | 3.00e-01 | 2.00e-01 | 1.53e-01 | 2.87e-01 | 1.80e-01 | 5.16e-02 | 6.40e-02 | 4.14e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.83e-07 | 0 | 0 | 1.38e-05 | 0 | 0 | 1.53e-03 | 0 | 0 | 3.46e-03 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 2.24e-08 | 2.13e-02 | 1.65e-05 | **7.50e-08** | 1.01e-01 | 4.80e-05 | **1.32e-07** | 1.71e-01 | 5.89e-05 | 1.58e-07 | 1.64e-01 | 3.39e-05 | 0 | 0 | 0 |
| Zacharov ° | 3.05e-08 | 5.90e-04 | 1.07e-07 | 4.15e-07 | 8.69e-03 | 8.11e-07 | 1.48e-06 | 1.33e-02 | 1.33e-06 | 2.47e-06 | 1.21e-02 | 2.08e-06 | 0 | 0 | 0 |
| ZeroSum ° | 1.42e+00 | 1.21e+00 | 1.09e+00 | 1.99e+00 | 1.91e+00 | 1.46e+00 | 2.04e+00 | 1.90e+00 | 1.46e+00 | 4.69e-01 | 4.41e-01 | 3.06e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 1.59e-07 | 0 | 0 | 4.19e-07 | 0 | 0 | 4.40e-07 | 0 | 0 | 2.07e-07 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 1.02e-08 | 1.12e-03 | 6.81e-06 | **2.29e-08** | 2.01e+00 | 2.16e-05 | **2.21e-08** | 2.23e+00 | 2.04e-05 | 0 | 1.10e+00 | 8.75e-06 | 0 | 0 | 0 |
| Alpine01 ° | 7.42e-04 | 2.46e-05 | 3.03e-03 | 2.63e-03 | 1.59e-04 | 4.46e-03 | 3.13e-03 | 1.27e-03 | 4.56e-03 | 1.62e-03 | 2.03e-03 | 1.05e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -5.27e+11 | -6.48e+11 | -2.30e+12 | -4.44e+10 | -2.38e+11 | -3.81e+11 | -9.57e+10 | -2.92e+11 | -6.05e+11 | 1.51e+11 | 1.71e+11 | 6.07e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 73 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 1.29e-01 | 5.38e-04 | **0** | 1.64e+00 | 3.08e-03 | **0** | 1.74e+02 | 3.24e-03 | 0 | 3.70e+02 | 2.12e-03 | 87 | 0 | 0 |
| CosineMixture | 3.89e-01 | 0 | 1.11e-01 | 5.21e-01 | **0** | 2.22e-01 | 5.48e-01 | **0** | 2.45e-01 | 1.08e-01 | 0 | 1.13e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.85e-08 | 0 | 0 | 1.32e-07 | 0 | 100 | 87 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.99e-01 | 3.06e-01 | 3.20e-01 | 4.45e-01 | **3.28e-01** | 3.60e-01 | 4.50e-01 | **3.28e-01** | 3.63e-01 | 3.70e-02 | 9.68e-03 | 4.11e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 6.27e-01 | 6.27e-01 | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.79e-01 | 1.45e+00 | 6.79e-01 | 2.02e-01 | 5.08e-01 | 2.02e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 2.10e+00 | 6.67e-01 | 6.67e-01 | 2.17e+00 | 6.82e-01 | 1.28e-03 | 1.46e+00 | 4.22e-02 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 2.14e-01 | 5.22e-01 | 2.14e-01 | 1.64e-01 | 4.95e-01 | 1.94e-01 | 7.34e-02 | 1.13e-01 | 5.30e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.31e+04 | -1.93e+04 | -1.62e+04 | -9.42e+03 | **-1.79e+04** | -1.30e+04 | -9.65e+03 | **-1.59e+04** | -1.17e+04 | 2.29e+03 | 3.76e+03 | 3.13e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 2.99e-08 | 0 | 0 | 1.23e-02 | 0 | 2.61e-03 | 2.18e-02 | 6.72e-03 | 5.48e-03 | 2.46e-02 | 9.47e-03 | 80 | 0 | 60 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.85e-08 | 0 | 0 | 1.32e-07 | 0 | 100 | 87 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.77e-07 | 0 | 0 | 6.77e-07 | 100 | 100 | 80 |
| LennardJones ‡ | -2.39e+01 | -2.55e+01 | -2.67e+01 | -1.92e+01 | -1.98e+01 | -2.40e+01 | -1.80e+01 | -2.01e+01 | -2.23e+01 | 4.48e+00 | 3.70e+00 | 3.39e+00 | – | – | – |
| Levy03 | 5.54e-04 | 0 | 2.53e-05 | 1.62e-03 | 2.11e-08 | 4.40e-05 | 1.48e-03 | 2.41e-01 | 2.08e-02 | 4.47e-04 | 4.14e-01 | 3.96e-02 | 0 | 47 | 0 |
| Mishra01 | 5.09e-01 | 0 | 7.75e-02 | 1.03e+00 | **0** | 1.37e-01 | 1.01e+00 | **0** | 1.30e-01 | 2.68e-01 | 0 | 2.41e-02 | 0 | 100 | 0 |
| Mishra02 | 5.76e-01 | 6.92e-08 | 1.12e-01 | 1.18e+00 | **6.92e-08** | 1.59e-01 | 1.22e+00 | **6.92e-08** | 1.50e-01 | 3.80e-01 | 0 | 2.28e-02 | 0 | 0 | 0 |
| Mishra07 § | 7.00e+64 | 6.98e+64 | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 1.40e+61 | 1.21e+49 | 5.47e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.96e-08 | 3.02e-08 | 1.00e-08 | 1.63e-07 | 1.69e-07 | 7.97e-08 | 2.55e-07 | 3.24e-07 | 1.86e-07 | 33 | 33 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.11e+03 | 2.61e+03 | 2.41e+03 | 2.61e+03 | 2.73e+03 | 2.70e+03 | 2.54e+03 | 2.76e+03 | 2.65e+03 | 2.78e+02 | 1.23e+02 | 1.76e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 4.28e-11 | 3.75e-33 | 1.42e-11 | 1.04e-07 | 3.37e-32 | 2.82e-06 | 3.44e-06 | 3.55e-06 | 4.53e-05 | 6.27e-06 | 1.29e-05 | 6.93e-05 | – | – | – |
| Qing | 5.31e+01 | 2.46e-04 | 1.82e+01 | 2.37e+02 | **1.21e-03** | 1.11e+02 | 2.25e+02 | **2.29e-03** | 2.06e+02 | 1.08e+02 | 3.40e-03 | 2.10e+02 | 0 | 0 | 0 |
| Quartic † | 6.63e-04 | 5.71e-03 | 9.03e-04 | 1.60e-03 | 1.32e-02 | 1.51e-03 | 1.68e-03 | 1.66e-02 | 1.54e-03 | 7.42e-04 | 9.70e-03 | 5.14e-04 | 0 | 0 | 0 |
| Quintic | 2.38e+00 | 4.52e-03 | 2.64e-01 | 3.85e+00 | 1.28e-01 | 2.04e+00 | 3.95e+00 | 1.06e+00 | 5.60e+00 | 1.13e+00 | 2.63e+00 | 6.94e+00 | 0 | 0 | 0 |
| Rana ‡ | -5.84e+03 | -1.37e+04 | -8.45e+03 | -5.26e+03 | **-1.36e+04** | -5.74e+03 | -5.15e+03 | **-1.36e+04** | -5.82e+03 | 4.94e+02 | 5.52e+01 | 1.36e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 3.00e-01 | 2.00e-01 | 2.00e-01 | 5.00e-01 | 2.00e-01 | 2.00e-01 | 5.67e-01 | 2.07e-01 | 2.08e-08 | 1.72e-01 | 2.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.81e-06 | 0 | 0 | 1.04e-02 | 0 | 0 | 2.53e+00 | 0 | 0 | 9.51e+00 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 2.02e-05 | 5.96e-01 | 5.84e-04 | **8.10e-05** | 1.01e+00 | 2.84e-03 | **9.54e-05** | 1.04e+00 | 2.95e-03 | 6.00e-05 | 3.33e-01 | 1.40e-03 | 0 | 0 | 0 |
| Zacharov ° | 4.89e-03 | 2.65e-01 | 6.28e-04 | 3.28e-02 | 1.85e+00 | **2.49e-03** | 5.55e-02 | 2.02e+00 | **2.45e-03** | 5.26e-02 | 1.66e+00 | 1.29e-03 | 0 | 0 | 0 |
| ZeroSum ° | 1.44e+00 | 1.35e+00 | 1.03e+00 | 2.05e+00 | 2.04e+00 | **1.52e+00** | 2.10e+00 | 2.06e+00 | **1.49e+00** | 4.83e-01 | 5.63e-01 | 2.44e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 4.51e-06 | 0 | 0 | 1.14e-05 | **0** | 2.45e-08 | 1.48e-05 | **0** | 2.74e-08 | 1.22e-05 | 0 | 1.62e-08 | 0 | 100 | 20 |
| Ackley01 ° | 7.37e-06 | 3.12e+00 | 5.82e-04 | **1.56e-05** | 4.61e+00 | 8.42e-04 | **1.53e-05** | 5.00e+00 | 8.74e-04 | 5.52e-06 | 1.75e+00 | 1.71e-04 | 0 | 0 | 0 |
| Alpine01 ° | 1.71e-03 | 2.70e-02 | 9.52e-03 | **7.00e-03** | 7.66e-02 | 1.39e-02 | **6.86e-03** | 2.33e-01 | 1.85e-02 | 2.85e-03 | 5.10e-01 | 1.77e-02 | 0 | 0 | 0 |
| Alpine02 ‡ | -5.60e+17 | -1.73e+19 | -1.73e+19 | -1.20e+12 | -1.09e+18 | -2.66e+17 | -4.01e+16 | -2.98e+18 | -1.73e+18 | 1.44e+17 | 4.56e+18 | 4.38e+18 | – | – | – |
| Brown ° | 0 | 2.28e-04 | 2.04e-08 | **0** | 1.91e-03 | 6.82e-08 | **0** | 1.99e-02 | 7.51e-08 | 0 | 4.62e-02 | 4.22e-08 | 100 | 0 | 0 |
| ChungReynolds ° | 0 | 8.97e-03 | 0 | 0 | 1.07e+00 | 0 | 0 | 2.14e+01 | 0 | 0 | 5.09e+01 | 0 | 100 | 0 | 100 |
| Cigar ° | 2.62e-03 | 1.91e+05 | 5.24e+00 | **4.88e-03** | 5.54e+05 | 1.67e+01 | **5.76e-03** | 1.38e+06 | 1.95e+01 | 4.70e-03 | 1.43e+06 | 1.50e+01 | 0 | 0 | 0 |
| CosineMixture | 1.58e+00 | 0 | 6.57e-01 | 1.85e+00 | **0** | 1.63e+00 | 2.22e+00 | **7.42e-04** | 1.77e+00 | 9.15e-01 | 2.87e-03 | 7.44e-01 | 0 | 93 | 0 |
| Csendes ° | 0 | 1.16e-07 | 0 | 0 | 3.45e-07 | 0 | 0 | 4.52e-07 | 0 | 0 | 3.29e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.94e-01 | 3.28e-01 | 3.75e-01 | 4.79e-01 | **3.41e-01** | 4.10e-01 | 4.94e-01 | **3.42e-01** | 4.21e-01 | 5.78e-02 | 6.11e-03 | 6.24e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 2.51e+00 | 1.41e+00 | 1.41e+00 | 3.92e+00 | 1.41e+00 | 1.63e+00 | 4.39e+00 | 1.56e+00 | 4.54e-01 | 1.73e+00 | 3.86e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 4.37e+00 | 6.67e-01 | **6.67e-01** | 1.98e+01 | 6.67e-01 | **6.67e-01** | 1.98e+01 | 6.69e-01 | 4.37e-05 | 1.23e+01 | 4.73e-03 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 6.31e-01 | 2.14e-01 | 2.14e-01 | 7.70e-01 | 3.81e-01 | 2.36e-01 | 7.83e-01 | 3.25e-01 | 5.85e-02 | 6.46e-02 | 8.11e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.67e+04 | -2.81e+04 | -2.10e+04 | -9.81e+03 | -2.49e+04 | -1.72e+04 | -1.04e+04 | -2.20e+04 | -1.56e+04 | 2.30e+03 | 6.43e+03 | 5.10e+03 | – | – | – |
| Exponential ° | 0 | 1.60e-06 | 0 | 0 | 2.58e-05 | 0 | 0 | 2.92e-04 | 0 | 0 | 8.80e-04 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 3.44e-03 | 2.64e-07 | 0 | 4.36e-02 | 7.78e-07 | 2.55e-03 | 8.44e-02 | 1.29e-06 | 6.73e-03 | 9.85e-02 | 1.71e-06 | 87 | 0 | 0 |
| Infinity ° | 0 | 1.16e-07 | 0 | 0 | 3.45e-07 | 0 | 0 | 4.52e-07 | 0 | 0 | 3.29e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 1.52e-03 | 0 | 0 | 3.62e-02 | 0 | 2.13e+03 | 1.80e-01 | 0 | 5.08e+03 | 5.37e-01 | 100 | 80 | 0 |
| LennardJones ‡ | -2.95e+01 | -3.80e+01 | -4.13e+01 | -2.39e+01 | -2.75e+01 | -3.32e+01 | -2.18e+01 | -2.88e+01 | -3.22e+01 | 5.92e+00 | 5.37e+00 | 6.90e+00 | – | – | – |
| Levy03 | 5.00e-03 | 5.67e-04 | 1.65e-04 | 6.30e-02 | 3.34e-03 | 6.40e-02 | 6.23e-02 | 2.68e-01 | 9.07e-02 | 5.51e-02 | 6.48e-01 | 8.78e-02 | 0 | 0 | 0 |
| Mishra01 | 7.87e+00 | 0 | 6.00e-01 | 1.30e+01 | **0** | 8.33e-01 | 2.93e+01 | **0** | 1.80e+00 | 4.38e+01 | 0 | 3.80e+00 | 0 | 100 | 0 |
| Mishra02 | 1.07e+01 | 1.16e-07 | 6.82e-01 | 1.83e+01 | **1.17e-07** | 1.34e+00 | 2.39e+01 | **1.17e-07** | 5.36e+00 | 1.31e+01 | 0 | 1.33e+01 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.78e-07 | 5.87e-08 | 4.40e-08 | 1.29e-06 | 1.36e-07 | 2.41e-07 | 2.57e-06 | 1.88e-07 | 4.65e-07 | 27 | 20 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 4.31e+03 | 4.45e+03 | 4.51e+03 | 4.51e+03 | 4.75e+03 | 4.61e+03 | 4.59e+03 | 4.77e+03 | 4.67e+03 | 2.39e+02 | 1.31e+02 | 1.25e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.75e-09 | 3.75e-33 | 1.45e-11 | 6.63e-06 | 5.69e-08 | 9.47e-08 | 1.81e-05 | 3.09e-05 | 3.02e-05 | 2.33e-05 | 6.81e-05 | 6.73e-05 | – | – | – |
| Qing | 1.27e+03 | 4.01e+02 | 6.60e+02 | 2.56e+03 | 9.65e+02 | 2.68e+03 | 2.55e+03 | 1.94e+03 | 2.86e+03 | 7.72e+02 | 2.99e+03 | 1.61e+03 | 0 | 0 | 0 |
| Quartic † | 2.73e-03 | 3.38e-02 | 1.50e-03 | 3.51e-03 | 8.33e-02 | 3.08e-03 | 3.88e-03 | 8.83e-02 | 3.61e-03 | 1.09e-03 | 3.45e-02 | 1.45e-03 | 0 | 0 | 0 |
| Quintic | 9.46e+00 | 3.96e+00 | 2.20e+01 | 1.60e+01 | 1.39e+01 | 4.42e+01 | 1.79e+01 | 1.31e+01 | 4.65e+01 | 8.02e+00 | 7.01e+00 | 1.64e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.73e+03 | -2.30e+04 | -7.02e+03 | -6.50e+03 | **-2.28e+04** | -6.11e+03 | -6.58e+03 | **-2.28e+04** | -6.10e+03 | 5.30e+02 | 6.20e+01 | 5.72e+02 | – | – | – |
| Salomon ° | 2.00e-01 | 9.00e-01 | 3.00e-01 | 3.00e-01 | 1.70e+00 | 4.00e-01 | 2.93e-01 | 1.75e+00 | 3.60e-01 | 2.58e-02 | 5.66e-01 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.26e+00 | 0 | 0 | 1.23e+02 | 0 | 0 | 1.06e+03 | 0 | 0 | 2.31e+03 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 7.70e-03 | 1.64e+00 | 3.90e-02 | 4.77e-02 | 2.64e+00 | 1.08e-01 | 6.99e-02 | 2.67e+00 | 1.11e-01 | 7.94e-02 | 5.37e-01 | 3.90e-02 | 0 | 0 | 0 |
| Zacharov ° | 4.56e+00 | 6.69e+01 | 5.69e-01 | 9.50e+00 | 9.76e+01 | **1.13e+00** | 1.04e+01 | 1.08e+02 | **1.23e+00** | 5.70e+00 | 3.07e+01 | 5.13e-01 | 0 | 0 | 0 |
| ZeroSum ° | 1.54e+00 | 1.66e+00 | 1.15e+00 | 2.39e+00 | 2.42e+00 | 1.63e+00 | 2.40e+00 | 2.35e+00 | 1.70e+00 | 5.61e-01 | 5.07e-01 | 3.94e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 5.31e-05 | 2.47e-07 | 8.62e-08 | 1.63e-04 | 2.58e-06 | **1.75e-07** | 1.64e-04 | 7.12e-06 | **1.84e-07** | 4.78e-05 | 1.20e-05 | 8.56e-08 | 0 | 0 | 0 |
| Ackley01 ° | 6.44e-04 | 7.77e+00 | 9.26e-03 | **8.82e-04** | 1.13e+01 | 1.34e-02 | **8.93e-04** | 1.10e+01 | 1.33e-02 | 1.42e-04 | 1.49e+00 | 2.64e-03 | 0 | 0 | 0 |
| Alpine01 ° | 1.27e-02 | 1.36e+00 | 3.30e-02 | **1.92e-02** | 5.48e+00 | 5.80e-02 | **2.19e-02** | 5.30e+00 | 3.23e-01 | 6.48e-03 | 1.86e+00 | 4.25e-01 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.17e+23 | -3.05e+29 | -1.67e+29 | -2.30e+15 | **-1.08e+28** | -5.34e+26 | -1.66e+22 | **-4.27e+28** | -1.24e+28 | 5.59e+22 | 7.75e+28 | 4.27e+28 | – | – | – |
| Brown ° | 3.48e-08 | 1.15e+00 | 1.33e-05 | **9.79e-08** | 3.53e+00 | 3.16e-05 | **9.45e-08** | 4.07e+00 | 3.16e-05 | 4.52e-08 | 3.06e+00 | 9.96e-06 | 0 | 0 | 0 |
| ChungReynolds ° | 0 | 6.31e+03 | 2.79e-05 | **0** | 1.26e+05 | 8.75e-05 | **0** | 1.66e+05 | 1.33e-04 | 0 | 1.66e+05 | 1.29e-04 | 100 | 0 | 0 |
| Cigar ° | 1.08e+01 | 4.93e+07 | 3.56e+03 | **2.53e+01** | 2.21e+08 | 9.48e+03 | **2.63e+01** | 4.32e+08 | 8.65e+03 | 1.09e+01 | 5.35e+08 | 2.86e+03 | 0 | 0 | 0 |
| CosineMixture | 4.51e+00 | 0 | 3.94e+00 | 6.70e+00 | **8.12e-02** | 5.64e+00 | 6.64e+00 | **1.85e-01** | 6.09e+00 | 1.38e+00 | 2.42e-01 | 1.59e+00 | 0 | 27 | 0 |
| Csendes ° | 0 | 2.42e-06 | 0 | 0 | 8.37e-06 | 0 | 0 | 1.23e-05 | 0 | 0 | 1.07e-05 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.47e-01 | 3.40e-01 | 4.06e-01 | 4.98e-01 | **3.48e-01** | 4.38e-01 | 5.25e-01 | **3.49e-01** | 4.92e-01 | 6.91e-02 | 4.12e-03 | 1.18e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.51e+00 | 7.68e+00 | 2.51e+00 | 3.92e+00 | 7.68e+00 | 3.92e+00 | 4.66e+00 | 8.95e+00 | 3.85e+00 | 1.38e+00 | 1.56e+00 | 1.84e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.56e+02 | 6.79e-01 | **6.68e-01** | 3.41e+02 | 7.38e-01 | **6.72e-01** | 7.48e+02 | 7.79e-01 | 1.10e-02 | 1.26e+03 | 1.09e-01 | 0 | 0 | 0 |
| DropWave ° | 3.81e-01 | 8.73e-01 | 3.81e-01 | **3.81e-01** | 9.20e-01 | 5.22e-01 | **3.81e-01** | 9.23e-01 | 5.11e-01 | 0 | 2.29e-02 | 5.97e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.88e+04 | -4.17e+04 | -2.58e+04 | -1.18e+04 | **-3.66e+04** | -1.15e+04 | -1.25e+04 | **-3.36e+04** | -1.56e+04 | 2.49e+03 | 8.79e+03 | 6.62e+03 | – | – | – |
| Exponential ° | 0 | 2.62e-03 | 2.64e-07 | **0** | 1.38e-02 | 4.68e-07 | **0** | 2.48e-02 | 5.38e-07 | 0 | 2.08e-02 | 2.15e-07 | 100 | 0 | 0 |
| Griewank ° | 2.52e-07 | 8.75e-01 | 7.43e-05 | 9.71e-07 | 1.07e+00 | 1.46e-04 | 2.21e-03 | 1.10e+00 | 2.92e-03 | 8.56e-03 | 1.60e-01 | 7.35e-03 | 0 | 0 | 0 |
| Infinity ° | 0 | 2.42e-06 | 0 | 0 | 8.37e-06 | 0 | 0 | 1.23e-05 | 0 | 0 | 1.07e-05 | 0 | 100 | 0 | 100 |
| Levy03 | 3.60e-01 | 2.31e+00 | 3.38e-01 | 6.20e-01 | 7.55e+00 | 7.97e-01 | 6.59e-01 | 8.01e+00 | 7.89e-01 | 1.68e-01 | 3.83e+00 | 2.24e-01 | 0 | 0 | 0 |
| Mishra01 | 3.91e+03 | 1.39e-06 | 9.64e+00 | 2.86e+04 | **1.46e-05** | 1.64e+02 | 8.48e+06 | **1.59e-05** | 1.26e+04 | 2.82e+07 | 1.16e-05 | 4.29e+04 | 0 | 0 | 0 |
| Mishra02 | 9.94e+03 | 1.25e-06 | 3.27e+01 | 7.07e+05 | **2.16e-05** | 7.93e+02 | 1.12e+06 | **2.17e-05** | 1.18e+04 | 1.47e+06 | 1.52e-05 | 2.06e+04 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.78e-08 | 5.75e-08 | 8.76e-08 | 6.98e-07 | 1.94e-07 | 3.89e-07 | 1.24e-06 | 3.25e-07 | 6.03e-07 | 33 | 20 | 7 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 6.82e+03 | 7.50e+03 | 7.41e+03 | 7.63e+03 | 7.83e+03 | 7.61e+03 | 7.52e+03 | 7.80e+03 | 7.60e+03 | 3.00e+02 | 1.22e+02 | 1.15e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 4.34e-09 | 3.75e-33 | 2.05e-11 | 5.09e-07 | 1.58e-16 | 1.61e-08 | 5.00e-05 | 2.59e-05 | 1.39e-06 | 1.12e-04 | 6.69e-05 | 4.80e-06 | – | – | – |
| Qing | 1.43e+04 | 1.41e+06 | 4.51e+03 | 2.13e+04 | 1.49e+07 | 2.22e+04 | 2.15e+04 | 2.41e+07 | 2.11e+04 | 4.21e+03 | 2.35e+07 | 7.05e+03 | 0 | 0 | 0 |
| Quartic † | 3.64e-03 | 2.89e-01 | 4.52e-03 | 7.90e-03 | 5.66e-01 | 7.23e-03 | 8.15e-03 | 8.05e-01 | 7.36e-03 | 3.03e-03 | 7.96e-01 | 1.71e-03 | 0 | 0 | 0 |
| Quintic | 3.92e+01 | 6.11e+01 | 1.13e+02 | 7.39e+01 | 9.03e+01 | 1.37e+02 | 8.01e+01 | 1.08e+02 | 1.46e+02 | 2.45e+01 | 4.03e+01 | 2.45e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.00e+04 | -3.69e+04 | -8.66e+03 | -8.13e+03 | **-3.67e+04** | -7.33e+03 | -8.24e+03 | **-3.67e+04** | -7.38e+03 | 8.78e+02 | 2.83e+02 | 6.34e+02 | – | – | – |
| Salomon ° | 4.00e-01 | 3.50e+00 | 5.00e-01 | 4.00e-01 | 5.60e+00 | 6.00e-01 | 4.47e-01 | 5.69e+00 | 5.67e-01 | 5.16e-02 | 1.34e+00 | 6.17e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 4.25e+06 | 0 | 0 | 1.85e+09 | 0 | 8.60e-08 | 4.12e+11 | 2.31e-04 | 1.51e-07 | 9.57e+11 | 8.94e-04 | 67 | 0 | 60 |
| YaoLiu04 ° | 1.71e+00 | 3.23e+00 | 6.79e-01 | 2.48e+00 | 3.67e+00 | **9.02e-01** | 2.42e+00 | 3.80e+00 | **9.96e-01** | 3.44e-01 | 3.73e-01 | 2.86e-01 | 0 | 0 | 0 |
| Zacharov ° | 7.87e+01 | 2.43e+02 | 1.90e+01 | 1.36e+02 | 5.02e+02 | **3.50e+01** | 1.31e+02 | 4.89e+02 | **3.71e+01** | 2.17e+01 | 1.66e+02 | 1.28e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.34e+00 | 1.32e+00 | 1.15e+00 | 2.12e+00 | 2.41e+00 | 1.51e+00 | 2.45e+00 | 2.65e+00 | 1.65e+00 | 9.28e-01 | 8.99e-01 | 3.49e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 3.51e-04 | 4.34e-05 | 4.55e-07 | 6.70e-04 | 1.06e-04 | **7.59e-07** | 2.70e-03 | 1.32e-04 | **8.78e-07** | 7.81e-03 | 6.47e-05 | 3.61e-07 | 0 | 0 | 0 |
| Ackley01 ° | 1.02e-02 | 1.33e+01 | 6.75e-02 | **1.30e-02** | 1.48e+01 | 1.01e-01 | **1.31e-02** | 1.49e+01 | 9.83e-02 | 1.91e-03 | 9.78e-01 | 1.77e-02 | 0 | 0 | 0 |
| Alpine01 ° | 4.89e-02 | 1.80e+01 | 1.18e-01 | **6.68e-02** | 2.19e+01 | 1.26e+00 | **6.62e-02** | 2.19e+01 | 1.76e+00 | 8.22e-03 | 2.67e+00 | 1.41e+00 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.19e+28 | -8.35e+42 | -3.31e+38 | -7.14e+23 | **-6.13e+40** | -9.91e+36 | -8.23e+26 | **-9.03e+41** | -5.19e+37 | 3.08e+27 | 2.11e+42 | 1.01e+38 | – | – | – |
| Brown ° | 1.11e-05 | 2.18e+01 | 1.07e-03 | **3.09e-05** | 4.26e+01 | 2.19e-03 | **3.22e-05** | 4.64e+01 | 1.97e-03 | 1.28e-05 | 2.33e+01 | 7.67e-04 | 0 | 0 | 0 |
| ChungReynolds ° | 2.09e-05 | 4.13e+06 | 5.27e-02 | **1.68e-04** | 1.10e+07 | 1.32e-01 | **1.61e-04** | 1.87e+07 | 1.90e-01 | 9.19e-05 | 1.59e+07 | 1.36e-01 | 0 | 0 | 0 |
| Cigar ° | 7.74e+03 | 1.18e+09 | 2.40e+05 | **1.14e+04** | 3.99e+09 | 3.60e+05 | **1.24e+04** | 4.26e+09 | 4.15e+05 | 4.15e+03 | 1.85e+09 | 1.61e+05 | 0 | 0 | 0 |
| CosineMixture | 1.28e+01 | 1.18e-01 | 1.15e+01 | 1.69e+01 | **2.01e+00** | 1.62e+01 | 1.69e+01 | **1.98e+00** | 1.54e+01 | 1.94e+00 | 1.36e+00 | 1.85e+00 | 0 | 0 | 0 |
| Csendes ° | 0 | 9.52e-05 | 0 | 0 | 6.09e-04 | 0 | 0 | 8.22e-04 | 0 | 0 | 5.27e-04 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.84e-01 | 3.47e-01 | 4.53e-01 | 5.19e-01 | **3.55e-01** | 4.96e-01 | 5.59e-01 | **3.56e-01** | 6.12e-01 | 6.44e-02 | 7.21e-03 | 1.48e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.26e+01 | 1.27e+01 | 5.64e+00 | 1.27e+01 | 1.57e+01 | 1.00e+01 | 1.43e+01 | 1.68e+01 | 1.13e+01 | 2.30e+00 | 2.66e+00 | 3.82e+00 | 0 | 0 | 0 |
| DixonPrice | 7.59e-01 | 8.85e+03 | 1.88e+00 | **1.10e+00** | 1.93e+04 | 3.17e+00 | **1.13e+00** | 2.24e+04 | 3.16e+00 | 3.04e-01 | 1.24e+04 | 8.52e-01 | 0 | 0 | 0 |
| DropWave ° | 5.22e-01 | 9.57e-01 | 6.31e-01 | **5.22e-01** | 9.71e-01 | 6.31e-01 | **5.44e-01** | 9.72e-01 | 6.68e-01 | 4.50e-02 | 5.88e-03 | 4.15e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -3.15e+04 | -5.54e+04 | -4.09e+04 | -1.44e+04 | **-4.83e+04** | -1.35e+04 | -1.68e+04 | **-4.46e+04** | -2.20e+04 | 5.87e+03 | 1.01e+04 | 1.20e+04 | – | – | – |
| Exponential ° | 2.29e-07 | 7.81e-02 | 1.15e-05 | **6.48e-07** | 1.85e-01 | 1.82e-05 | **6.04e-07** | 1.89e-01 | 2.06e-05 | 2.02e-07 | 6.90e-02 | 7.38e-06 | 0 | 0 | 0 |
| Griewank ° | 9.71e-05 | 1.44e+00 | 1.92e-03 | 1.44e-04 | 1.88e+00 | 4.95e-03 | 5.67e-03 | 1.93e+00 | 5.09e-03 | 1.46e-02 | 3.14e-01 | 1.60e-03 | 0 | 0 | 0 |
| Infinity ° | 0 | 9.52e-05 | 0 | 0 | 6.09e-04 | 0 | 0 | 8.22e-04 | 0 | 0 | 5.27e-04 | 0 | 100 | 0 | 100 |
| Levy03 | 1.64e+00 | 2.00e+01 | 2.07e+00 | 2.11e+00 | 3.29e+01 | 2.78e+00 | 2.20e+00 | 3.37e+01 | 2.76e+00 | 4.24e-01 | 9.18e+00 | 5.78e-01 | 0 | 0 | 0 |
| Mishra01 | 9.60e+13 | 9.62e-04 | 7.78e+05 | 1.71e+19 | **3.82e-03** | 1.14e+13 | 6.56e+21 | **4.47e-03** | 5.47e+15 | 1.98e+22 | 2.66e-03 | 1.05e+16 | 0 | 0 | 0 |
| Mishra02 | 1.16e+13 | 7.50e-04 | 6.21e+08 | 1.01e+18 | **2.67e-03** | 4.00e+10 | 2.38e+23 | **4.71e-01** | 2.56e+14 | 9.17e+23 | 1.81e+00 | 6.30e+14 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.22e-07 | 3.23e-08 | 2.71e-08 | 1.20e-06 | 1.34e-07 | 6.22e-07 | 1.96e-06 | 2.35e-07 | 1.39e-06 | 13 | 13 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.12e+04 | 1.17e+04 | 1.13e+04 | 1.17e+04 | 1.19e+04 | 1.16e+04 | 1.17e+04 | 1.19e+04 | 1.16e+04 | 2.52e+02 | 1.18e+02 | 1.64e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 4.94e-10 | 3.75e-33 | 8.49e-11 | 1.49e-06 | 3.37e-32 | 7.24e-09 | 8.86e-06 | 1.21e-05 | 3.82e-06 | 1.86e-05 | 2.84e-05 | 1.33e-05 | – | – | – |
| Qing | 1.10e+05 | 1.28e+08 | 6.55e+04 | 1.31e+05 | 5.56e+08 | **9.20e+04** | 1.41e+05 | 5.81e+08 | **9.22e+04** | 2.09e+04 | 4.01e+08 | 2.07e+04 | 0 | 0 | 0 |
| Quartic † | 1.06e-02 | 1.92e+00 | 8.53e-03 | 1.67e-02 | 3.96e+00 | 1.47e-02 | 1.73e-02 | 4.32e+00 | 1.47e-02 | 5.14e-03 | 2.30e+00 | 3.20e-03 | 0 | 0 | 0 |
| Quintic | 1.44e+02 | 2.61e+02 | 2.52e+02 | **2.40e+02** | 4.92e+02 | 2.95e+02 | **2.37e+02** | 5.19e+02 | 3.00e+02 | 4.44e+01 | 1.87e+02 | 1.97e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.05e+04 | -5.55e+04 | -2.05e+04 | -9.20e+03 | **-5.45e+04** | -8.54e+03 | -9.25e+03 | **-5.41e+04** | -9.38e+03 | 8.06e+02 | 1.95e+03 | 3.17e+03 | – | – | – |
| Salomon ° | 6.00e-01 | 9.40e+00 | 8.00e-01 | **6.00e-01** | 1.16e+01 | 9.00e-01 | **6.53e-01** | 1.20e+01 | 8.93e-01 | 6.40e-02 | 1.60e+00 | 7.99e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 8.06e-07 | 4.34e+18 | 1.11e-05 | 1.63e-03 | 2.42e+22 | 3.09e-03 | 2.29e-02 | 3.11e+28 | 1.73e-02 | 4.10e-02 | 1.20e+29 | 4.93e-02 | 0 | 0 | 0 |
| YaoLiu04 ° | 3.00e+00 | 3.96e+00 | 1.49e+00 | 4.07e+00 | 4.70e+00 | **2.49e+00** | 4.10e+00 | 4.71e+00 | **2.45e+00** | 7.38e-01 | 3.55e-01 | 5.65e-01 | 0 | 0 | 0 |
| Zacharov ° | 3.75e+02 | 7.89e+02 | 1.63e+02 | 4.53e+02 | 1.12e+03 | **1.95e+02** | 4.90e+02 | 1.12e+03 | **2.03e+02** | 8.36e+01 | 1.82e+02 | 3.10e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.45e+00 | 1.04e+00 | 1.46e+00 | 2.48e+00 | 2.96e+00 | 1.81e+00 | 2.62e+00 | 2.87e+00 | 1.90e+00 | 9.61e-01 | 1.07e+00 | 4.29e-01 | 0 | 0 | 0 |

**Table A25. Unshifted mathematical functions, profile 200 × 250.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Alpine01 ° | 0 | 0 | 8.28e-06 | 3.25e-04 | **0** | 3.46e-04 | 2.94e-04 | **0** | 3.62e-04 | 2.24e-04 | 0 | 3.00e-04 | 13 | 100 | 0 |
| Alpine02 ‡ | -2.35e+04 | -2.37e+04 | -2.37e+04 | -1.42e+04 | -1.43e+04 | -1.87e+04 | -1.57e+04 | -1.66e+04 | -1.88e+04 | 6.85e+03 | 6.45e+03 | 5.19e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.58e-01 | 2.60e-01 | 1.29e-01 | 3.10e-01 | 2.94e-01 | 2.73e-01 | 3.09e-01 | 2.92e-01 | 2.73e-01 | 2.90e-02 | 1.54e-02 | 5.86e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.88e-01 | 1.57e-01 | 3.32e-07 | 1.21e-01 | 4.23e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.33e-01** | 6.67e-01 | 6.06e-05 | 2.76e-01 | 1.47e-05 | 0 | 20 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 1.04e-01 | 6.38e-02 | 0 | 6.89e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -7.02e+03 | -7.49e+03 | -6.75e+03 | -6.24e+03 | -6.99e+03 | -5.93e+03 | -6.12e+03 | -6.83e+03 | -5.76e+03 | 5.50e+02 | 5.46e+02 | 7.42e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 4.18e-02 | 0 | 4.80e-02 | 8.86e-02 | 5.08e-02 | 9.49e-02 | 1.03e-01 | 5.15e-02 | 1.08e-01 | 6.37e-02 | 2.91e-02 | 27 | 0 | 7 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.83e-02 | 0 | 7.34e-04 | – | – | – |
| Levy03 | 1.18e-05 | 0 | 1.34e-07 | 4.30e-05 | **0** | 2.76e-07 | 4.47e-05 | **0** | 3.54e-07 | 1.87e-05 | 0 | 2.30e-07 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 6.25e+01 | 1.96e+03 | 9.58e-01 | 1.17e+05 | 2.38e+05 | 1.08e+04 | 1.73e+05 | 7.76e+05 | 4.05e+05 | 2.39e+05 | 1.11e+06 | 1.18e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 3.03e-08 | 1.69e-08 | 1.46e-08 | 6.63e-08 | 4.93e-08 | 2.47e-08 | 1.20e-07 | 6.67e-08 | 3.18e-08 | 40 | 47 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.74e+01 | 0 | 0 | 1.56e+02 | 0 | 100 | 87 | 100 |
| OddSquare ‡ | -7.67e-01 | -7.43e-01 | -7.42e-01 | -7.38e-01 | -5.40e-01 | -7.41e-01 | -7.40e-01 | -5.70e-01 | -7.41e-01 | 7.66e-03 | 1.71e-01 | 1.35e-03 | – | – | – |
| Parsopoulos ‡ | 1.20e-08 | 3.75e-33 | 1.65e-10 | 9.94e-06 | 1.87e-32 | 3.01e-08 | 3.56e-05 | 9.90e-08 | 5.42e-06 | 4.70e-05 | 2.63e-07 | 1.68e-05 | – | – | – |
| Qing | 4.81e-02 | 0 | 1.04e-03 | 4.90e-01 | **0** | 8.66e-01 | 1.63e+00 | **0** | 1.16e+00 | 3.05e+00 | 0 | 1.49e+00 | 0 | 100 | 0 |
| Quartic † | 1.24e-04 | 2.33e-04 | 7.28e-05 | 2.39e-04 | 9.80e-04 | 2.94e-04 | 2.75e-04 | 1.24e-03 | 3.39e-04 | 1.02e-04 | 6.05e-04 | 1.89e-04 | 0 | 0 | 0 |
| Quintic | 9.32e-02 | 0 | 1.26e-02 | 2.39e-01 | **0** | 2.09e-02 | 2.35e-01 | **0** | 2.99e-02 | 7.69e-02 | 0 | 3.62e-02 | 0 | 100 | 0 |
| Rana ‡ | -4.12e+03 | -4.35e+03 | -3.85e+03 | -3.49e+03 | **-4.28e+03** | -3.36e+03 | -3.50e+03 | **-4.28e+03** | -3.36e+03 | 4.07e+02 | 4.15e+01 | 2.69e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.27e-01 | 9.99e-02 | 0 | 4.58e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.27e-08 | 0 | 100 | 93 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.12e+00 | 0 | 1.07e+00 | 1.72e+00 | **1.08e+00** | 1.30e+00 | 1.69e+00 | **6.86e-01** | 1.35e+00 | 4.20e-01 | 5.90e-01 | 2.32e-01 | 0 | 40 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 1.16e-08 | 0 | 0 | 1.34e-08 | 0 | 0 | 0 | 0 | 0 | 47 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 1.16e+00 | 0 | 0 | 8.08e-01 | 0 | 0 | 8.34e-01 | 0 | 100 | 47 | 100 |
| Alpine01 ° | 0 | 0 | 3.06e-05 | 5.42e-04 | **0** | 1.84e-03 | 6.58e-04 | **0** | 1.47e-03 | 5.53e-04 | 0 | 9.52e-04 | 13 | 100 | 0 |
| Alpine02 ‡ | -2.96e+08 | -9.68e+07 | -7.21e+08 | -6.30e+07 | -4.48e+07 | -9.42e+07 | -1.10e+08 | -4.71e+07 | -1.45e+08 | 1.15e+08 | 2.78e+07 | 1.80e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 1.89e-02 | 0 | 1.72e-02 | 1.56e-01 | **0** | 2.75e-02 | 1.55e-01 | **0** | 3.33e-02 | 6.13e-02 | 0 | 1.86e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.00e-08 | 0 | 100 | 93 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.20e-01 | 3.11e-01 | 2.62e-01 | 3.74e-01 | 3.28e-01 | 3.29e-01 | 3.76e-01 | 3.22e-01 | 3.26e-01 | 4.14e-02 | 1.02e-02 | 3.69e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 6.27e-01 | 6.27e-01 | 4.71e-01 | 7.83e-01 | 4.39e-01 | 2.16e-01 | 3.24e-01 | 2.38e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 9.31e-05 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.22e-01 | 6.67e-01 | 1.25e-06 | 1.72e-01 | 1.78e-05 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 3.81e-01 | 6.38e-02 | 6.38e-02 | 3.03e-01 | 1.14e-01 | 0 | 8.59e-02 | 7.34e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.03e+04 | -1.45e+04 | -1.34e+04 | -7.55e+03 | **-1.28e+04** | -1.06e+04 | -7.96e+03 | **-1.29e+04** | -9.56e+03 | 1.49e+03 | 9.96e+02 | 2.83e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 2.46e-02 | 0 | 1.09e-02 | 2.26e-02 | 1.00e-02 | 1.55e-02 | 1.70e-02 | 1.79e-02 | 60 | 20 | 53 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.00e-08 | 0 | 100 | 93 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.27e+01 | -1.23e+01 | -1.27e+01 | -1.16e+01 | -1.23e+01 | -1.23e+01 | -1.06e+01 | -1.23e+01 | -1.11e+01 | 1.94e+00 | 6.88e-05 | 2.53e+00 | – | – | – |
| Levy03 | 9.22e-05 | 0 | 1.99e-06 | 2.22e-04 | 0 | 5.01e-06 | 2.36e-04 | 6.04e-02 | 5.03e-06 | 8.19e-05 | 2.34e-01 | 1.87e-06 | 0 | 93 | 0 |
| Mishra01 | 0 | 0 | 1.44e-04 | 1.65e-01 | **0** | 2.36e-02 | 1.62e-01 | **0** | 2.26e-02 | 7.85e-02 | 0 | 8.64e-03 | 7 | 100 | 0 |
| Mishra02 | 2.83e-02 | 4.53e-08 | 2.29e-02 | 2.00e-01 | **4.53e-08** | 3.05e-02 | 3.52e-01 | **4.53e-08** | 1.61e-01 | 5.94e-01 | 0 | 5.02e-01 | 0 | 0 | 0 |
| Mishra07 ‡ | 8.96e+25 | 3.95e+26 | 9.23e+24 | 2.96e+27 | 4.90e+28 | 1.05e+27 | 1.10e+28 | 1.73e+29 | 1.27e+27 | 2.30e+28 | 2.97e+29 | 1.53e+27 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.14e-08 | 2.84e-08 | 0 | 1.62e-07 | 1.16e-07 | 7.15e-08 | 4.30e-07 | 1.89e-07 | 2.50e-07 | 33 | 27 | 73 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 8.11e+02 | 0 | 0 | 1.61e+03 | 0 | 4.17e+02 | 1.53e+03 | 1.20e+02 | 7.52e+02 | 2.95e+02 | 4.65e+02 | 73 | 0 | 93 |
| OddSquare ‡ | -7.36e-01 | -3.93e-01 | -7.39e-01 | -5.35e-01 | -4.23e-02 | -5.37e-01 | -5.32e-01 | -7.17e-02 | -5.34e-01 | 1.38e-01 | 9.71e-02 | 1.47e-01 | – | – | – |
| Parsopoulos ‡ | 6.35e-10 | 3.75e-33 | 3.46e-12 | 5.04e-07 | 4.87e-32 | 2.09e-08 | 1.63e-05 | 2.82e-06 | 2.54e-06 | 3.05e-05 | 1.05e-05 | 7.89e-06 | – | – | – |
| Qing | 1.30e+01 | 0 | 2.77e+00 | 2.65e+01 | **0** | 2.67e+01 | 3.92e+01 | **0** | 4.64e+01 | 3.16e+01 | 0 | 5.08e+01 | 0 | 100 | 0 |
| Quartic † | 2.23e-04 | 2.03e-03 | 4.16e-04 | 4.79e-04 | 5.41e-03 | 8.44e-04 | 5.51e-04 | 5.47e-03 | 8.31e-04 | 3.12e-04 | 2.25e-03 | 4.00e-04 | 0 | 0 | 0 |
| Quintic | 6.07e-01 | 0 | 7.12e-02 | 1.01e+00 | **0** | 1.37e-01 | 1.09e+00 | **0** | 7.97e-01 | 3.73e-01 | 1.07e-08 | 1.49e+00 | 0 | 80 | 0 |
| Rana ‡ | -6.09e+03 | -9.04e+03 | -6.96e+03 | -4.22e+03 | **-8.91e+03** | -4.06e+03 | -4.45e+03 | **-8.93e+03** | -4.27e+03 | 6.88e+02 | 6.12e+01 | 8.42e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.00e-01 | 2.00e-01 | 1.27e-01 | 3.07e-01 | 1.67e-01 | 4.58e-02 | 9.61e-02 | 4.88e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 8.74e-06 | 0 | 0 | 4.27e-03 | 0 | 0 | 8.92e-03 | 0 | 100 | 20 | 100 |
| YaoLiu04 ° | 0 | 2.20e-03 | 0 | **0** | 7.46e-02 | 2.63e-08 | **0** | 1.15e-01 | 4.10e-08 | 0 | 1.59e-01 | 4.86e-08 | 100 | 0 | 13 |
| Zacharov ° | 0 | 1.48e-06 | 0 | 0 | 1.04e-04 | 0 | 0 | 1.63e-03 | 0 | 0 | 3.16e-03 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.33e+00 | 1.00e+00 | 1.05e+00 | 1.73e+00 | 1.15e+00 | 1.44e+00 | 1.87e+00 | 1.30e+00 | 1.42e+00 | 5.02e-01 | 3.31e-01 | 2.32e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 8.05e-08 | 0 | 0 | 1.76e-07 | 0 | 0 | 2.26e-07 | 0 | 0 | 1.39e-07 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 0 | 1.34e+00 | 0 | 0 | 2.66e+00 | 0 | 0 | 2.87e+00 | 0 | 0 | 1.02e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 8.27e-08 | 1.88e-03 | 5.77e-04 | 1.12e-06 | 2.56e-03 | 9.91e-04 | 1.45e-05 | 2.71e-03 | 1.17e-03 | 3.39e-05 | 6.68e-04 | 33 | 0 | 0 |
| Alpine02 ‡ | -8.69e+11 | -1.37e+12 | -3.81e+12 | -3.58e+08 | -1.86e+11 | -2.91e+11 | -8.84e+10 | -3.10e+11 | -5.57e+11 | 2.21e+11 | 3.51e+11 | 9.40e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 2.52e-07 | 0 | 0 | 1.30e-05 | 0 | 0 | 4.46e-05 | 0 | 100 | 13 | 100 |
| CosineMixture | 2.74e-01 | 0 | 8.41e-02 | 6.04e-01 | **0** | 1.54e-01 | 5.97e-01 | **0** | 2.18e-01 | 1.49e-01 | 0 | 1.49e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9.80e-08 | 0 | 0 | 1.87e-07 | 0 | 100 | 53 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.86e-01 | 3.17e-01 | 3.32e-01 | 4.60e-01 | **3.38e-01** | 3.61e-01 | 4.50e-01 | **3.36e-01** | 3.83e-01 | 4.06e-02 | 1.02e-02 | 5.11e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 6.27e-01 | 6.27e-01 | 6.27e-01 | 1.41e+00 | 6.27e-01 | 7.83e-01 | 1.96e+00 | 6.79e-01 | 3.24e-01 | 8.24e-01 | 2.02e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 7.50e-01 | 6.67e-01 | 1.36e-05 | 2.40e-01 | 1.37e-03 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 3.81e-01 | 6.38e-02 | 2.14e-01 | 5.22e-01 | 2.14e-01 | 1.54e-01 | 5.59e-01 | 1.84e-01 | 7.63e-02 | 9.49e-02 | 6.23e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.58e+04 | -2.01e+04 | -1.61e+04 | -9.28e+03 | **-1.78e+04** | -1.31e+04 | -1.04e+04 | **-1.70e+04** | -1.21e+04 | 2.87e+03 | 2.84e+03 | 3.09e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.23e-02 | 0 | 7.46e-04 | 1.54e-02 | 4.86e-03 | 2.89e-03 | 1.53e-02 | 7.54e-03 | 93 | 27 | 67 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9.80e-08 | 0 | 0 | 1.87e-07 | 0 | 100 | 53 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -2.42e+01 | -2.76e+01 | -2.59e+01 | -1.76e+01 | -2.06e+01 | -2.21e+01 | -1.77e+01 | -2.13e+01 | -2.10e+01 | 4.24e+00 | 4.18e+00 | 4.12e+00 | – | – | – |
| Levy03 | 6.78e-04 | 0 | 9.26e-06 | 9.60e-04 | **0** | 1.31e-05 | 8.84e-03 | **0** | 1.13e-02 | 2.08e-02 | 0 | 2.35e-02 | 0 | 100 | 0 |
| Mishra01 | 6.42e-01 | 0 | 7.62e-02 | 8.56e-01 | **0** | 1.01e-01 | 9.23e-01 | **0** | 1.05e-01 | 2.20e-01 | 0 | 2.48e-02 | 0 | 100 | 0 |
| Mishra02 | 5.20e-01 | 6.92e-08 | 9.51e-02 | 1.27e+00 | **6.92e-08** | 1.10e-01 | 1.39e+00 | **6.92e-08** | 2.38e-01 | 7.90e-01 | 0 | 4.58e-01 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 7.00e+64 | **6.98e+64** | 6.99e+64 | 2.32e+61 | 1.21e+49 | 3.81e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 6.55e-08 | 1.42e-08 | 1.37e-08 | 1.31e-07 | 4.67e-08 | 6.92e-08 | 1.57e-07 | 6.23e-08 | 1.34e-07 | 20 | 27 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 2.11e+03 | 0 | 1.51e+03 | 2.51e+03 | 0 | 1.24e+03 | 2.54e+03 | 1.03e+03 | 9.44e+02 | 2.72e+02 | 1.21e+03 | 27 | 0 | 53 |
| Parsopoulos ‡ | 1.87e-10 | 3.75e-33 | 4.03e-11 | 2.72e-06 | 1.87e-32 | 3.25e-08 | 3.05e-05 | 5.98e-05 | 1.82e-05 | 4.26e-05 | 2.28e-04 | 3.59e-05 | – | – | – |
| Qing | 6.43e+01 | 0 | 4.75e+01 | 2.12e+02 | **0** | 1.98e+02 | 2.53e+02 | **1.65e-08** | 2.18e+02 | 1.60e+02 | 2.36e-08 | 1.36e+02 | 0 | 73 | 0 |
| Quartic † | 5.62e-04 | 9.99e-03 | 7.53e-04 | 1.63e-03 | 1.88e-02 | 1.16e-03 | 1.60e-03 | 2.02e-02 | 1.50e-03 | 8.09e-04 | 5.96e-03 | 8.06e-04 | 0 | 0 | 0 |
| Quintic | 1.28e+00 | 1.17e-06 | 2.04e-01 | 3.05e+00 | **7.56e-05** | 2.35e+00 | 3.74e+00 | **1.68e-03** | 4.09e+00 | 2.48e+00 | 4.40e-03 | 3.96e+00 | 0 | 0 | 0 |
| Rana ‡ | -6.08e+03 | -1.37e+04 | -6.87e+03 | -5.14e+03 | **-1.35e+04** | -5.05e+03 | -5.29e+03 | **-1.36e+04** | -5.00e+03 | 4.46e+02 | 6.84e+01 | 7.15e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 4.00e-01 | 9.99e-02 | 2.00e-01 | 6.00e-01 | 2.00e-01 | 1.79e-01 | 6.47e-01 | 2.00e-01 | 4.10e-02 | 2.00e-01 | 3.78e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 7.96e-08 | 0 | 0 | 8.02e-02 | 0 | 0 | 3.14e-01 | 0 | 0 | 5.37e-01 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 1.36e-08 | 4.96e-01 | 4.70e-06 | **4.98e-08** | 1.26e+00 | 1.55e-05 | **6.60e-08** | 1.21e+00 | 1.77e-05 | 4.70e-08 | 3.80e-01 | 1.25e-05 | 0 | 0 | 0 |
| Zacharov ° | 3.20e-05 | 2.52e-01 | 2.98e-07 | 2.87e-04 | 1.51e+00 | **4.77e-06** | 2.86e-04 | 1.82e+00 | **6.02e-06** | 2.06e-04 | 1.70e+00 | 5.26e-06 | 0 | 0 | 0 |
| ZeroSum ° | 1.27e+00 | 1.00e+00 | 1.17e+00 | 1.75e+00 | 1.35e+00 | 1.37e+00 | 1.97e+00 | 1.51e+00 | 1.52e+00 | 6.47e-01 | 4.58e-01 | 2.82e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 9.88e-07 | 0 | 0 | 4.13e-06 | 0 | 0 | 4.26e-06 | 1.04e-07 | 0 | 2.60e-06 | 2.76e-07 | 0 | 0 | 87 | 93 |
| Ackley01 ° | 0 | 3.38e+00 | 1.44e-07 | **0** | 4.93e+00 | 1.84e-07 | **0** | 5.65e+00 | 2.30e-07 | 0 | 1.98e+00 | 8.22e-08 | 100 | 0 | 0 |
| Alpine01 ° | 0 | 3.21e-03 | 3.31e-03 | **3.19e-04** | 1.80e-02 | 6.08e-03 | **1.13e-03** | 5.84e-02 | 6.31e-03 | 1.35e-03 | 9.67e-02 | 1.74e-03 | 7 | 0 | 0 |
| Alpine02 ‡ | -1.83e+17 | -3.82e+19 | -9.23e+18 | -3.21e+13 | -1.38e+18 | -1.07e+18 | -2.18e+16 | -4.35e+18 | -2.01e+18 | 5.13e+16 | 9.74e+18 | 2.87e+18 | – | – | – |
| Brown ° | 0 | 3.50e-07 | 0 | 0 | 3.46e-05 | 0 | 0 | 5.78e-05 | 0 | 0 | 9.27e-05 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 7.21e-07 | 0 | 0 | 1.22e-05 | 0 | 0 | 2.70e-05 | 0 | 100 | 13 | 100 |
| Cigar ° | 0 | 1.91e+02 | 2.19e-07 | **0** | 1.79e+03 | 1.02e-06 | **0** | 1.72e+03 | 1.05e-06 | 0 | 1.64e+03 | 6.10e-07 | 100 | 0 | 0 |
| CosineMixture | 1.25e+00 | 0 | 6.54e-01 | 1.89e+00 | **0** | 1.44e+00 | 2.07e+00 | **0** | 1.38e+00 | 5.72e-01 | 0 | 6.45e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.67e-07 | 0 | 0 | 6.55e-07 | 0 | 0 | 6.74e-07 | 0 | 0 | 4.56e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.40e-01 | 3.28e-01 | 3.31e-01 | 5.39e-01 | **3.47e-01** | 3.85e-01 | 5.25e-01 | **3.46e-01** | 3.89e-01 | 5.30e-02 | 7.69e-03 | 4.89e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.17e+00 | 2.51e+00 | 1.41e+00 | 1.84e+00 | 3.92e+00 | 1.41e+00 | 2.45e+00 | 4.53e+00 | 1.76e+00 | 1.49e+00 | 1.17e+00 | 1.11e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.34e+00 | 6.67e-01 | 6.67e-01 | 8.30e+00 | 6.67e-01 | 6.67e-01 | 9.49e+00 | 6.67e-01 | 3.64e-06 | 5.16e+00 | 4.73e-04 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 7.11e-01 | 2.14e-01 | 2.14e-01 | 8.47e-01 | 2.14e-01 | 2.14e-01 | 8.21e-01 | 2.70e-01 | 0 | 5.23e-02 | 8.11e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.91e+04 | -2.89e+04 | -2.38e+04 | -1.04e+04 | **-2.65e+04** | -1.88e+04 | -1.18e+04 | **-2.65e+04** | -1.70e+04 | 3.58e+03 | 1.66e+03 | 5.12e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 9.36e-08 | 0 | 0 | 1.48e-07 | 0 | 0 | 2.01e-07 | 0 | 100 | 7 | 100 |
| Griewank ° | 0 | 1.32e-05 | 0 | 0 | 5.40e-02 | 0 | 1.24e-03 | 4.62e-02 | 1.41e-03 | 4.81e-03 | 4.97e-02 | 3.73e-03 | 93 | 0 | 87 |
| Infinity ° | 0 | 1.67e-07 | 0 | 0 | 6.55e-07 | 0 | 0 | 6.74e-07 | 0 | 0 | 4.56e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.58e+04 | 2.72e-07 | 0 | 4.17e+04 | 8.97e-07 | 100 | 87 | 73 |
| LennardJones ‡ | -3.14e+01 | -4.17e+01 | -4.89e+01 | -2.29e+01 | -3.24e+01 | -3.49e+01 | -2.17e+01 | -3.22e+01 | -3.31e+01 | 6.65e+00 | 5.46e+00 | 1.12e+01 | – | – | – |
| Levy03 | 4.03e-03 | 9.52e-07 | 5.88e-02 | 9.39e-02 | 4.16e-05 | 1.28e-01 | 9.46e-02 | 2.01e-01 | 1.22e-01 | 5.76e-02 | 7.43e-01 | 5.49e-02 | 0 | 0 | 0 |
| Mishra01 | 6.53e+00 | 0 | 4.32e-01 | 1.03e+01 | **0** | 7.29e-01 | 1.32e+01 | **0** | 3.89e+00 | 8.03e+00 | 0 | 4.21e+00 | 0 | 100 | 0 |
| Mishra02 | 7.31e+00 | 1.17e-07 | 5.31e-01 | 1.38e+01 | **1.17e-07** | 1.32e+00 | 4.19e+01 | **1.17e-07** | 7.26e+00 | 6.40e+01 | 0 | 1.10e+01 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 6.99e-08 | 1.05e-07 | 2.86e-08 | 4.01e-07 | 1.82e-07 | 1.12e-07 | 7.53e-07 | 2.37e-07 | 2.00e-07 | 13 | 13 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.82e+03 | 4.04e+03 | 3.42e+03 | 4.01e+03 | 4.46e+03 | 4.11e+03 | 4.06e+03 | 4.47e+03 | 4.11e+03 | 4.72e+02 | 2.48e+02 | 3.94e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.15e-10 | 3.75e-33 | 2.84e-10 | 9.26e-08 | 3.37e-32 | 6.07e-08 | 1.32e-05 | 5.40e-06 | 3.82e-05 | 3.17e-05 | 2.08e-05 | 9.46e-05 | – | – | – |
| Qing | 1.37e+03 | 6.66e-01 | 1.36e+03 | 2.86e+03 | **5.04e+00** | 2.80e+03 | 2.70e+03 | **8.56e+01** | 2.95e+03 | 8.69e+02 | 1.71e+02 | 1.36e+03 | 0 | 0 | 0 |
| Quartic † | 1.76e-03 | 3.86e-02 | 1.29e-03 | 3.37e-03 | 7.18e-02 | 3.19e-03 | 3.56e-03 | 9.95e-02 | 3.17e-03 | 1.45e-03 | 9.39e-02 | 1.03e-03 | 0 | 0 | 0 |
| Quintic | 8.89e+00 | 5.00e-01 | 1.05e+01 | 1.44e+01 | **2.04e+00** | 2.07e+01 | 1.53e+01 | **4.81e+00** | 2.33e+01 | 4.76e+00 | 5.68e+00 | 1.25e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.97e+03 | -2.29e+04 | -1.07e+04 | -6.46e+03 | **-2.28e+04** | -6.04e+03 | -6.63e+03 | **-2.27e+04** | -6.29e+03 | 8.03e+02 | 2.12e+02 | 1.31e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 9.00e-01 | 2.00e-01 | 2.00e-01 | 1.60e+00 | 3.00e-01 | 2.47e-01 | 1.87e+00 | 2.97e-01 | 5.16e-02 | 7.18e-01 | 5.47e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 4.58e-01 | 0 | 0 | 3.63e+02 | 0 | 0 | 1.50e+05 | 0 | 0 | 4.77e+05 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 9.16e-04 | 1.75e+00 | 3.47e-03 | 5.20e-03 | 2.62e+00 | 1.01e-02 | 1.65e-02 | 2.70e+00 | 1.10e-02 | 3.92e-02 | 4.97e-01 | 5.64e-03 | 0 | 0 | 0 |
| Zacharov ° | 1.37e+00 | 3.10e+01 | 4.82e-02 | 4.68e+00 | 8.25e+01 | **1.19e-01** | 4.66e+00 | 9.96e+01 | **1.40e-01** | 2.24e+00 | 4.31e+01 | 1.00e-01 | 0 | 0 | 0 |
| ZeroSum ° | 1.44e+00 | 1.02e+00 | 1.18e+00 | 1.85e+00 | 1.21e+00 | 1.45e+00 | 2.05e+00 | 1.48e+00 | 1.43e+00 | 5.55e-01 | 5.07e-01 | 1.68e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 3.14e-05 | 0 | 0 | 5.90e-05 | 1.42e-07 | **1.83e-08** | 5.92e-05 | 1.85e-06 | **2.26e-08** | 2.56e-05 | 2.72e-06 | 1.21e-08 | 0 | 20 | 13 |
| Ackley01 ° | 1.55e-07 | 8.87e+00 | 1.46e-05 | **2.23e-07** | 1.16e+01 | 2.25e-05 | **2.69e-07** | 1.23e+01 | 2.28e-05 | 1.10e-07 | 1.97e+00 | 5.00e-06 | 0 | 0 | 0 |
| Alpine01 ° | 3.78e-04 | 6.58e-01 | 8.44e-03 | **6.20e-03** | 1.93e+00 | 1.45e-02 | **5.88e-03** | 2.39e+00 | 1.48e-02 | 3.05e-03 | 1.74e+00 | 3.52e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -2.85e+23 | -2.49e+29 | -6.38e+28 | -7.50e+19 | -7.23e+27 | -9.63e+24 | -1.98e+22 | -3.99e+28 | -5.08e+27 | 7.35e+22 | 6.79e+28 | 1.64e+28 | – | – | – |
| Brown ° | 0 | 3.91e-02 | 0 | 0 | 3.57e-01 | 0 | 0 | 1.32e+00 | 0 | 0 | 2.21e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 5.27e+01 | 0 | 0 | 9.69e+02 | 0 | 0 | 7.60e+03 | 0 | 0 | 1.84e+04 | 0 | 100 | 0 | 100 |
| Cigar ° | 7.61e-07 | 5.82e+06 | 4.68e-03 | **3.34e-06** | 4.53e+07 | 1.73e-02 | **3.22e-06** | 1.47e+08 | 1.73e-02 | 1.75e-06 | 1.95e+08 | 8.20e-03 | 0 | 0 | 0 |
| CosineMixture | 4.53e+00 | 0 | 3.55e+00 | 6.03e+00 | **0** | 5.75e+00 | 6.21e+00 | **4.28e-03** | 5.85e+00 | 1.16e+00 | 1.26e-02 | 1.19e+00 | 0 | 87 | 0 |
| Csendes ° | 0 | 2.92e-07 | 0 | 0 | 1.50e-06 | 0 | 0 | 1.45e-06 | 0 | 0 | 5.61e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.53e-01 | 3.44e-01 | 3.85e-01 | 5.28e-01 | **3.48e-01** | 4.15e-01 | 5.27e-01 | **3.50e-01** | 4.28e-01 | 5.88e-02 | 4.53e-03 | 5.35e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 3.62e+00 | 7.68e+00 | 2.51e+00 | 5.64e+00 | 1.00e+01 | 5.64e+00 | 5.41e+00 | 1.10e+01 | 5.48e+00 | 9.77e-01 | 2.75e+00 | 2.18e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 7.11e+01 | 6.67e-01 | 6.67e-01 | 1.60e+02 | 6.67e-01 | 6.67e-01 | 7.16e+02 | 6.67e-01 | 1.14e-04 | 1.93e+03 | 1.94e-04 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.08e-01 | 3.81e-01 | 3.81e-01 | 9.39e-01 | 3.81e-01 | 3.79e-01 | 9.40e-01 | 4.28e-01 | 5.84e-02 | 1.37e-02 | 6.91e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.44e+04 | -4.41e+04 | -3.13e+04 | -1.27e+04 | **-3.90e+04** | -2.72e+04 | -1.41e+04 | **-3.71e+04** | -2.31e+04 | 3.80e+03 | 7.33e+03 | 8.21e+03 | – | – | – |
| Exponential ° | 0 | 3.19e-04 | 0 | 0 | 6.00e-03 | 0 | 0 | 1.24e-02 | 0 | 0 | 1.82e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 3.12e-02 | 0 | 0 | 4.02e-01 | 0 | 1.61e-03 | 4.76e-01 | 2.24e-03 | 6.24e-03 | 3.12e-01 | 5.95e-03 | 93 | 0 | 87 |
| Infinity ° | 0 | 2.92e-07 | 0 | 0 | 1.50e-06 | 0 | 0 | 1.45e-06 | 0 | 0 | 5.61e-07 | 0 | 100 | 0 | 100 |
| Levy03 | 1.98e-01 | 1.08e-01 | 4.03e-01 | 5.89e-01 | 2.50e+00 | 7.35e-01 | 5.70e-01 | 3.40e+00 | 7.35e-01 | 1.69e-01 | 3.56e+00 | 2.76e-01 | 0 | 0 | 0 |
| Mishra01 | 3.83e+03 | 0 | 2.63e+00 | 3.64e+05 | **0** | 3.32e+02 | 8.62e+05 | **0** | 1.21e+04 | 1.54e+06 | 0 | 2.78e+04 | 0 | 100 | 0 |
| Mishra02 | 1.24e+04 | 1.88e-07 | 1.95e+01 | 3.03e+05 | **1.89e-07** | 2.49e+02 | 6.67e+07 | **1.89e-07** | 9.47e+02 | 2.25e+08 | 0 | 1.48e+03 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.22e-07 | 1.65e-08 | 9.45e-08 | 4.12e-07 | 8.14e-07 | 3.71e-07 | 6.55e-07 | 2.56e-06 | 8.17e-07 | 7 | 33 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 6.42e+03 | 7.48e+03 | 6.61e+03 | 7.42e+03 | 7.61e+03 | 7.21e+03 | 7.26e+03 | 7.73e+03 | 7.22e+03 | 4.82e+02 | 2.25e+02 | 2.86e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.49e-09 | 3.75e-33 | 2.26e-10 | 2.95e-08 | 3.37e-32 | 4.12e-08 | 8.24e-06 | 4.26e-06 | 3.95e-05 | 3.01e-05 | 1.44e-05 | 6.99e-05 | – | – | – |
| Qing | 1.36e+04 | 5.26e+03 | 1.39e+04 | 2.21e+04 | 1.47e+05 | 2.39e+04 | 2.42e+04 | 2.61e+06 | 2.35e+04 | 6.04e+03 | 4.22e+06 | 5.22e+03 | 0 | 0 | 0 |
| Quartic † | 3.11e-03 | 2.49e-01 | 2.11e-03 | 6.09e-03 | 6.01e-01 | 5.73e-03 | 5.77e-03 | 7.20e-01 | 5.77e-03 | 1.35e-03 | 4.01e-01 | 2.38e-03 | 0 | 0 | 0 |
| Quintic | 4.17e+01 | 1.99e+01 | 4.51e+01 | 7.00e+01 | 6.47e+01 | 9.21e+01 | 7.38e+01 | 6.70e+01 | 9.06e+01 | 2.16e+01 | 3.13e+01 | 2.93e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.05e+04 | -3.68e+04 | -1.79e+04 | -8.18e+03 | **-3.67e+04** | -7.45e+03 | -8.14e+03 | **-3.66e+04** | -8.18e+03 | 9.05e+02 | 3.15e+02 | 2.74e+03 | – | – | – |
| Salomon ° | 3.00e-01 | 3.50e+00 | 3.00e-01 | 4.00e-01 | 5.40e+00 | 4.00e-01 | 3.73e-01 | 5.45e+00 | 4.20e-01 | 5.94e-02 | 1.22e+00 | 5.61e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 5.42e+05 | 0 | 0 | 5.71e+09 | 0 | 2.07e-06 | 7.61e+13 | 0 | 8.03e-06 | 2.92e+14 | 0 | 93 | 0 | 100 |
| YaoLiu04 ° | 1.05e+00 | 3.39e+00 | 2.10e-01 | 1.35e+00 | 3.91e+00 | **3.74e-01** | 1.51e+00 | 4.00e+00 | **3.94e-01** | 4.40e-01 | 4.38e-01 | 1.38e-01 | 0 | 0 | 0 |
| Zacharov ° | 7.55e+01 | 3.00e+02 | 5.79e+00 | 1.13e+02 | 4.85e+02 | **1.23e+01** | 1.16e+02 | 4.63e+02 | **1.44e+01** | 2.48e+01 | 1.06e+02 | 6.83e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.61e+00 | 1.02e+00 | 1.17e+00 | 2.49e+00 | 1.73e+00 | 1.67e+00 | 2.72e+00 | 1.75e+00 | 1.75e+00 | 9.62e-01 | 6.61e-01 | 3.72e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 6.53e-05 | 1.67e-06 | 3.22e-08 | 2.09e-04 | 3.44e-05 | **8.42e-08** | 3.30e-04 | 4.41e-05 | **8.92e-08** | 4.71e-04 | 3.49e-05 | 3.94e-08 | 0 | 0 | 0 |
| Ackley01 ° | 1.54e-05 | 1.31e+01 | 2.81e-04 | **2.88e-05** | 1.53e+01 | 3.62e-04 | **3.16e-05** | 1.54e+01 | 3.88e-04 | 9.35e-06 | 1.15e+00 | 8.03e-05 | 0 | 0 | 0 |
| Alpine01 ° | 8.31e-03 | 8.81e+00 | 2.21e-02 | **1.30e-02** | 1.52e+01 | 2.69e-02 | **1.33e-02** | 1.51e+01 | 2.89e-02 | 4.31e-03 | 4.16e+00 | 5.03e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -1.08e+32 | -3.40e+42 | -3.53e+38 | -1.05e+26 | **-3.80e+40** | -4.36e+36 | -7.73e+30 | **-3.77e+41** | -4.29e+37 | 2.78e+31 | 8.98e+41 | 1.03e+38 | – | – | – |
| Brown ° | 0 | 1.24e+01 | 2.84e-08 | **0** | 2.91e+01 | 4.54e-08 | **0** | 2.95e+01 | 5.89e-08 | 0 | 1.21e+01 | 2.73e-08 | 100 | 0 | 0 |
| ChungReynolds ° | 0 | 6.35e+05 | 0 | 0 | 4.64e+06 | 0 | 0 | 1.39e+07 | 0 | 0 | 1.84e+07 | 0 | 100 | 0 | 100 |
| Cigar ° | 1.52e-02 | 7.31e+08 | 4.25e+00 | **5.09e-02** | 1.71e+09 | 8.84e+00 | **7.47e-02** | 2.28e+09 | 1.03e+01 | 6.85e-02 | 1.73e+09 | 3.65e+00 | 0 | 0 | 0 |
| CosineMixture | 1.13e+01 | 0 | 1.07e+01 | 1.69e+01 | **3.62e-01** | 1.42e+01 | 1.62e+01 | **6.80e-01** | 1.54e+01 | 2.68e+00 | 7.49e-01 | 3.61e+00 | 0 | 47 | 0 |
| Csendes ° | 0 | 8.21e-06 | 0 | 0 | 1.51e-04 | 0 | 0 | 7.26e-04 | 0 | 0 | 2.16e-03 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.67e-01 | 3.39e-01 | 3.94e-01 | 5.42e-01 | **3.55e-01** | 4.40e-01 | 5.66e-01 | **3.54e-01** | 5.02e-01 | 7.68e-02 | 8.54e-03 | 1.37e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 7.75e+00 | 1.57e+01 | 5.64e+00 | 1.50e+01 | 1.90e+01 | 1.27e+01 | 1.44e+01 | 1.91e+01 | 1.23e+01 | 3.52e+00 | 3.51e+00 | 3.20e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.79e+03 | 6.67e-01 | **6.67e-01** | 8.24e+03 | 6.69e-01 | **6.67e-01** | 8.63e+03 | 7.35e-01 | 4.87e-04 | 5.47e+03 | 1.37e-01 | 0 | 0 | 0 |
| DropWave ° | 3.81e-01 | 9.68e-01 | 5.22e-01 | 5.22e-01 | 9.79e-01 | 5.22e-01 | 4.92e-01 | 9.78e-01 | 5.73e-01 | 7.47e-02 | 4.71e-03 | 5.61e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -3.33e+04 | -6.06e+04 | -4.11e+04 | -1.54e+04 | **-5.19e+04** | -3.30e+04 | -1.94e+04 | **-5.12e+04** | -2.67e+04 | 7.85e+03 | 4.61e+03 | 1.18e+04 | – | – | – |
| Exponential ° | 0 | 3.82e-02 | 0 | 0 | 1.10e-01 | 0 | 0 | 1.34e-01 | 0 | 0 | 8.97e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 1.23e+00 | 1.00e-07 | 0 | 1.62e+00 | 1.62e-07 | 2.00e-03 | 1.69e+00 | 1.09e-03 | 7.75e-03 | 4.37e-01 | 4.24e-03 | 93 | 0 | 0 |
| Infinity ° | 0 | 8.21e-06 | 0 | 0 | 1.51e-04 | 0 | 0 | 7.26e-04 | 0 | 0 | 2.16e-03 | 0 | 100 | 0 | 100 |
| Levy03 | 1.68e+00 | 1.15e+01 | 1.31e+00 | 2.34e+00 | 2.11e+01 | 2.41e+00 | 2.34e+00 | 2.22e+01 | 2.44e+00 | 3.69e-01 | 6.69e+00 | 5.35e-01 | 0 | 0 | 0 |
| Mishra01 | 1.91e+12 | 6.79e-08 | 1.69e+07 | 7.23e+18 | **1.74e-07** | 3.08e+11 | 2.79e+23 | **2.59e-07** | 5.61e+13 | 1.07e+24 | 2.98e-07 | 1.53e+14 | 0 | 0 | 0 |
| Mishra02 | 6.84e+15 | 2.24e-08 | 3.42e+08 | 6.63e+19 | **1.51e-07** | 2.57e+11 | 1.67e+22 | **1.78e-07** | 5.24e+15 | 5.27e+22 | 1.24e-07 | 1.33e+16 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 8.48e-08 | 6.47e-08 | 3.73e-08 | 1.19e-06 | 2.51e-07 | 2.60e-07 | 3.89e-06 | 3.84e-07 | 3.84e-07 | 13 | 20 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.02e+04 | 1.16e+04 | 1.03e+04 | 1.13e+04 | 1.18e+04 | 1.12e+04 | 1.12e+04 | 1.18e+04 | 1.11e+04 | 6.34e+02 | 1.54e+02 | 4.33e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 8.98e-12 | 3.75e-33 | 2.27e-11 | 1.23e-08 | 4.87e-32 | 2.86e-08 | 1.53e-05 | 3.23e-05 | 2.66e-05 | 3.45e-05 | 8.50e-05 | 6.20e-05 | – | – | – |
| Qing | 1.14e+05 | 3.51e+07 | 8.13e+04 | 1.40e+05 | 1.38e+08 | 1.40e+05 | 1.40e+05 | 2.04e+08 | 1.40e+05 | 1.55e+04 | 1.61e+08 | 2.23e+04 | 0 | 0 | 0 |
| Quartic † | 8.77e-03 | 1.46e+00 | 6.66e-03 | 1.37e-02 | 3.31e+00 | **8.73e-03** | 1.37e-02 | 3.39e+00 | **8.68e-03** | 3.48e-03 | 1.50e+00 | 1.43e-03 | 0 | 0 | 0 |
| Quintic | 1.63e+02 | 1.86e+02 | 1.75e+02 | 2.08e+02 | 3.23e+02 | 2.35e+02 | 2.08e+02 | 4.54e+02 | 2.36e+02 | 2.73e+01 | 3.06e+02 | 3.00e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.03e+04 | -5.52e+04 | -2.22e+04 | -9.68e+03 | **-5.42e+04** | -9.31e+03 | -9.54e+03 | **-5.42e+04** | -1.02e+04 | 5.62e+02 | 6.94e+02 | 3.39e+03 | – | – | – |
| Salomon ° | 5.00e-01 | 7.40e+00 | 5.00e-01 | 5.00e-01 | 1.17e+01 | 6.00e-01 | 5.20e-01 | 1.15e+01 | 5.87e-01 | 4.14e-02 | 2.19e+00 | 5.16e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.94e+18 | 0 | 3.65e-07 | 1.01e+22 | 0 | 9.14e-04 | 1.92e+28 | 4.75e-04 | 2.55e-03 | 5.09e+28 | 1.84e-03 | 40 | 0 | 60 |
| YaoLiu04 ° | 2.37e+00 | 4.33e+00 | 1.24e+00 | 3.49e+00 | 4.95e+00 | **1.75e+00** | 3.36e+00 | 4.94e+00 | **1.79e+00** | 5.35e-01 | 4.26e-01 | 4.20e-01 | 0 | 0 | 0 |
| Zacharov ° | 3.56e+02 | 8.20e+02 | 1.09e+02 | 4.55e+02 | 1.14e+03 | **1.32e+02** | 4.57e+02 | 1.13e+03 | **1.40e+02** | 6.38e+01 | 1.50e+02 | 2.24e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.15e+00 | 1.01e+00 | 1.29e+00 | 1.99e+00 | 1.41e+00 | 1.60e+00 | 2.34e+00 | 1.66e+00 | 1.65e+00 | 9.69e-01 | 7.03e-01 | 2.62e-01 | 0 | 0 | 0 |

**Table A26. Unshifted mathematical functions, profile 250 × 200.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7.70e-02 | 0 | 0 | 2.98e-01 | 0 | 100 | 93 | 100 |
| Alpine01 ° | 0 | 0 | 7.23e-06 | 1.08e-04 | **0** | 2.85e-04 | 2.49e-04 | **0** | 3.94e-04 | 3.33e-04 | 0 | 3.17e-04 | 27 | 100 | 0 |
| Alpine02 ‡ | -2.36e+04 | -2.37e+04 | -2.37e+04 | -1.85e+04 | -1.43e+04 | -2.37e+04 | -1.74e+04 | -1.66e+04 | -2.00e+04 | 6.69e+03 | 6.00e+03 | 4.59e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.25e-01 | 2.26e-01 | 1.97e-01 | 3.09e-01 | 2.94e-01 | 2.90e-01 | 2.99e-01 | 2.94e-01 | 2.72e-01 | 3.52e-02 | 2.23e-02 | 5.68e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 2.82e-01 | 1.57e-01 | 2.99e-06 | 2.15e-01 | 6.34e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.78e-01** | 6.67e-01 | 1.16e-05 | 2.35e-01 | 2.98e-06 | 0 | 13 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 7.38e-02 | 6.38e-02 | 0 | 3.89e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -6.95e+03 | -7.74e+03 | -6.81e+03 | -6.18e+03 | -6.60e+03 | -6.09e+03 | -6.14e+03 | -6.68e+03 | -6.03e+03 | 4.90e+02 | 6.49e+02 | 5.86e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 2.96e-02 | 0 | 1.60e-02 | 6.64e-02 | 3.24e-02 | 5.40e-02 | 7.55e-02 | 5.34e-02 | 1.09e-01 | 3.95e-02 | 5.81e-02 | 40 | 0 | 7 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.32e-02 | 0 | 1.10e-02 | – | – | – |
| Levy03 | 1.34e-05 | 0 | 1.67e-07 | 2.32e-05 | **0** | 3.56e-07 | 2.87e-05 | **0** | 3.89e-07 | 1.57e-05 | 0 | 1.56e-07 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 5.11e+00 | 8.52e-02 | 4.88e+01 | 7.82e+03 | 2.00e+05 | 5.32e+04 | 3.68e+04 | 5.64e+05 | 1.17e+06 | 6.42e+04 | 7.19e+05 | 4.14e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.18e-08 | 6.90e-08 | 0 | 5.12e-08 | 7.81e-08 | 4.59e-07 | 8.68e-08 | 8.38e-08 | 1.73e-06 | 47 | 27 | 60 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.01e+02 | 6.00e+01 | 0 | 2.08e+02 | 2.32e+02 | 100 | 73 | 93 |
| OddSquare ‡ | -7.42e-01 | -7.43e-01 | -7.42e-01 | -7.37e-01 | -5.40e-01 | -7.41e-01 | -7.25e-01 | -5.10e-01 | -7.40e-01 | 5.15e-02 | 1.93e-01 | 1.64e-03 | – | – | – |
| Parsopoulos ‡ | 3.85e-09 | 3.75e-33 | 1.64e-11 | 1.36e-07 | 3.37e-32 | 1.27e-08 | 3.51e-05 | 5.77e-06 | 4.98e-06 | 7.09e-05 | 2.12e-05 | 1.11e-05 | – | – | – |
| Qing | 7.16e-02 | 0 | 1.81e-03 | 9.92e-01 | **0** | 1.21e-01 | 1.08e+00 | **0** | 4.54e-01 | 1.08e+00 | 0 | 5.12e-01 | 0 | 100 | 0 |
| Quartic † | 9.83e-05 | 2.07e-04 | 1.12e-04 | 2.54e-04 | 9.37e-04 | 2.60e-04 | 2.95e-04 | 1.33e-03 | 3.07e-04 | 1.52e-04 | 1.09e-03 | 1.35e-04 | 0 | 0 | 0 |
| Quintic | 1.08e-01 | 0 | 1.27e-02 | 1.71e-01 | **0** | 2.22e-02 | 2.09e-01 | **0** | 2.23e-02 | 9.75e-02 | 0 | 5.77e-03 | 0 | 100 | 0 |
| Rana ‡ | -4.10e+03 | -4.39e+03 | -4.06e+03 | -3.59e+03 | **-4.22e+03** | -3.67e+03 | -3.57e+03 | **-4.25e+03** | -3.61e+03 | 3.74e+02 | 6.12e+01 | 4.10e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.33e-01 | 9.99e-02 | 0 | 4.88e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.25e+00 | 0 | 1.07e+00 | 1.75e+00 | **1.04e+00** | 1.36e+00 | 1.87e+00 | **8.62e-01** | 1.34e+00 | 4.72e-01 | 4.50e-01 | 1.63e-01 | 0 | 20 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 1.19e-08 | 0 | 0 | 1.24e-08 | 0 | 0 | 0 | 0 | 0 | 47 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 1.42e+00 | 0 | 0 | 1.40e+00 | 0 | 0 | 1.23e+00 | 0 | 100 | 33 | 100 |
| Alpine01 ° | 0 | 0 | 3.85e-04 | 6.05e-05 | **0** | 1.13e-03 | 6.22e-04 | **0** | 1.24e-03 | 8.91e-04 | 0 | 6.34e-04 | 20 | 100 | 0 |
| Alpine02 ‡ | -3.06e+08 | -2.64e+08 | -2.63e+08 | -7.77e+07 | -5.82e+07 | -1.25e+08 | -9.35e+07 | -8.47e+07 | -1.32e+08 | 9.06e+07 | 7.88e+07 | 8.33e+07 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 8.50e-02 | 0 | 6.75e-03 | 1.41e-01 | **0** | 2.42e-02 | 1.40e-01 | **0** | 3.50e-02 | 3.47e-02 | 0 | 2.85e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.24e-08 | 0 | 0 | 1.25e-07 | 0 | 100 | 93 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.39e-01 | 2.94e-01 | 2.63e-01 | 3.78e-01 | 3.28e-01 | 3.42e-01 | 3.91e-01 | 3.20e-01 | 3.50e-01 | 4.06e-02 | 1.06e-02 | 4.62e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 1.41e+00 | 1.57e-01 | 4.69e-01 | 1.04e+00 | 3.76e-01 | 2.29e-01 | 4.04e-01 | 2.43e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.29e-08 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **6.22e-01** | 6.67e-01 | 5.58e-06 | 1.72e-01 | 1.05e-04 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 3.81e-01 | 6.38e-02 | 6.38e-02 | 3.03e-01 | 7.38e-02 | 0 | 8.59e-02 | 3.89e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.28e+04 | -1.49e+04 | -1.25e+04 | -9.03e+03 | **-1.40e+04** | -1.07e+04 | -8.72e+03 | **-1.33e+04** | -1.00e+04 | 1.91e+03 | 1.31e+03 | 2.09e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 2.95e-02 | 1.05e-02 | 9.35e-04 | 3.21e-02 | 1.13e-02 | 3.62e-03 | 2.27e-02 | 1.35e-02 | 93 | 20 | 33 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.24e-08 | 0 | 0 | 1.25e-07 | 0 | 100 | 93 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.26e+01 | -1.23e+01 | -1.23e+01 | -1.19e+01 | -1.23e+01 | -1.22e+01 | -1.13e+01 | -1.19e+01 | -1.08e+01 | 1.46e+00 | 1.37e+00 | 2.16e+00 | – | – | – |
| Levy03 | 5.79e-05 | 0 | 9.60e-07 | 2.28e-04 | **0** | 2.87e-06 | 2.21e-04 | **0** | 4.17e-03 | 7.99e-05 | 0 | 1.61e-02 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 1.17e-02 | 1.91e-01 | **0** | 1.98e-02 | 1.82e-01 | **0** | 2.11e-02 | 7.54e-02 | 0 | 7.37e-03 | 7 | 100 | 0 |
| Mishra02 | 1.20e-01 | 4.53e-08 | 4.53e-08 | 2.44e-01 | **4.53e-08** | 2.59e-02 | 2.40e-01 | **4.53e-08** | 2.52e-02 | 9.55e-02 | 0 | 1.05e-02 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.19e+26 | 3.26e+26 | 2.62e+24 | 8.51e+27 | 5.80e+28 | 6.72e+26 | 1.97e+28 | 2.49e+29 | 5.11e+27 | 2.49e+28 | 5.02e+29 | 1.17e+28 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.80e-08 | 1.11e-07 | 3.23e-08 | 3.74e-08 | 1.88e-07 | 1.06e-07 | 4.69e-08 | 2.43e-07 | 2.06e-07 | 47 | 13 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 5.14e+02 | 0 | 0 | 1.11e+03 | 0 | 2.81e+02 | 1.13e+03 | 8.05e+01 | 6.15e+02 | 4.16e+02 | 3.12e+02 | 80 | 0 | 93 |
| OddSquare ‡ | -7.37e-01 | -7.99e-02 | -7.40e-01 | -5.36e-01 | -4.55e-03 | -5.37e-01 | -6.08e-01 | -1.05e-02 | -5.48e-01 | 1.32e-01 | 2.03e-02 | 1.15e-01 | – | – | – |
| Parsopoulos ‡ | 8.91e-11 | 3.75e-33 | 1.68e-11 | 5.58e-07 | 1.87e-32 | 1.27e-08 | 1.12e-05 | 1.60e-05 | 1.21e-05 | 2.61e-05 | 5.28e-05 | 2.85e-05 | – | – | – |
| Qing | 1.10e+01 | 0 | 3.22e+00 | 2.20e+01 | **0** | 9.96e+00 | 2.56e+01 | **0** | 1.80e+01 | 1.34e+01 | 0 | 1.88e+01 | 0 | 100 | 0 |
| Quartic † | 2.98e-04 | 1.94e-03 | 3.91e-04 | 7.33e-04 | 5.15e-03 | 5.67e-04 | 7.79e-04 | 7.22e-03 | 6.96e-04 | 3.74e-04 | 8.14e-03 | 3.51e-04 | 0 | 0 | 0 |
| Quintic | 7.14e-01 | 0 | 6.21e-02 | 1.18e+00 | **0** | 8.66e-02 | 1.25e+00 | **0** | 1.89e-01 | 3.87e-01 | 0 | 2.73e-01 | 0 | 100 | 0 |
| Rana ‡ | -5.89e+03 | -9.03e+03 | -6.77e+03 | -4.92e+03 | **-8.87e+03** | -4.00e+03 | -4.87e+03 | **-8.89e+03** | -4.63e+03 | 5.99e+02 | 6.02e+01 | 1.03e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.00e-01 | 2.00e-01 | 1.20e-01 | 3.60e-01 | 1.60e-01 | 4.14e-02 | 1.40e-01 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 3.04e-05 | 0 | 0 | 2.41e-02 | 0 | 0 | 4.66e-02 | 0 | 100 | 33 | 100 |
| YaoLiu04 ° | 0 | 3.48e-03 | 0 | 0 | 1.48e-01 | 0 | 0 | 1.22e-01 | 0 | 0 | 8.91e-02 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 1.06e-07 | 0 | 0 | 3.77e-05 | 0 | 0 | 7.21e-04 | 0 | 0 | 2.57e-03 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.13e+00 | 1.00e+00 | 1.14e+00 | 1.61e+00 | **1.05e+00** | 1.39e+00 | 1.78e+00 | **1.08e+00** | 1.46e+00 | 5.24e-01 | 9.14e-02 | 2.90e-01 | 0 | 0 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 3.65e-08 | 0 | 0 | 1.09e-07 | 0 | 0 | 1.25e-07 | 0 | 0 | 6.11e-08 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 0 | 1.50e+00 | 0 | 0 | 2.74e+00 | 0 | 0 | 3.08e+00 | 0 | 0 | 1.28e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 7.78e-04 | 8.23e-04 | 2.42e-07 | 2.79e-03 | 1.09e-03 | 3.69e-04 | 2.63e-03 | 9.98e-04 | 1.07e-03 | 8.03e-04 | 20 | 7 | 0 |
| Alpine02 ‡ | -5.51e+11 | -5.13e+11 | -1.07e+12 | -1.88e+09 | -2.32e+11 | -3.83e+11 | -8.90e+10 | -2.11e+11 | -3.45e+11 | 1.54e+11 | 1.71e+11 | 3.09e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.44e-07 | 0 | 0 | 1.33e-06 | 0 | 100 | 53 | 100 |
| CosineMixture | 4.17e-01 | 0 | 6.92e-02 | 5.68e-01 | **0** | 1.44e-01 | 5.86e-01 | **0** | 1.39e-01 | 9.39e-02 | 0 | 4.52e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 1.27e-07 | 0 | 0 | 2.81e-07 | 0 | 0 | 3.41e-07 | 0 | 100 | 27 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.99e-01 | 3.28e-01 | 3.06e-01 | 4.70e-01 | 3.38e-01 | 3.61e-01 | 4.64e-01 | 3.37e-01 | 3.76e-01 | 3.71e-02 | 6.95e-03 | 5.76e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.27e-01 | 2.51e+00 | **6.27e-01** | 7.83e-01 | 2.23e+00 | **6.79e-01** | 3.24e-01 | 7.02e-01 | 2.02e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 9.84e-01 | 6.67e-01 | 2.01e-05 | 7.42e-01 | 1.35e-03 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 3.81e-01 | 6.38e-02 | 2.14e-01 | 5.22e-01 | 2.14e-01 | 1.44e-01 | 5.62e-01 | 1.84e-01 | 7.77e-02 | 1.24e-01 | 6.23e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.49e+04 | -2.05e+04 | -1.48e+04 | -1.06e+04 | **-1.77e+04** | -1.35e+04 | -1.07e+04 | **-1.74e+04** | -1.22e+04 | 2.95e+03 | 2.91e+03 | 2.81e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.97e-02 | 0 | 0 | 2.86e-02 | 5.65e-03 | 0 | 2.49e-02 | 9.29e-03 | 100 | 27 | 67 |
| Infinity ° | 0 | 0 | 0 | 0 | 1.27e-07 | 0 | 0 | 2.81e-07 | 0 | 0 | 3.41e-07 | 0 | 100 | 27 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -2.34e+01 | -2.76e+01 | -2.64e+01 | -1.88e+01 | -2.62e+01 | -2.35e+01 | -1.71e+01 | -2.35e+01 | -2.21e+01 | 4.04e+00 | 4.99e+00 | 4.73e+00 | – | – | – |
| Levy03 | 5.15e-04 | 0 | 5.02e-06 | 7.43e-04 | 0 | 1.31e-05 | 2.94e-03 | 6.04e-02 | 1.29e-02 | 8.30e-03 | 2.34e-01 | 2.66e-02 | 0 | 93 | 0 |
| Mishra01 | 4.22e-01 | 0 | 6.05e-02 | 7.97e-01 | **0** | 8.61e-02 | 1.23e+00 | **0** | 8.74e-02 | 1.76e+00 | 0 | 1.41e-02 | 0 | 100 | 0 |
| Mishra02 | 4.76e-01 | 6.92e-08 | 6.84e-02 | 9.10e-01 | **6.92e-08** | 1.11e-01 | 9.98e-01 | **6.92e-08** | 2.77e-01 | 3.86e-01 | 0 | 4.44e-01 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 7.00e+64 | **6.98e+64** | 6.98e+64 | 7.00e+64 | **6.98e+64** | 6.98e+64 | 1.62e+61 | 1.21e+49 | 3.80e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.95e-08 | 0 | 5.38e-08 | 8.20e-08 | 1.85e-07 | 5.46e-08 | 1.10e-07 | 3.33e-07 | 5.56e-08 | 40 | 53 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 1.22e+03 | 0 | 9.20e+02 | 2.42e+03 | 0 | 1.16e+03 | 2.29e+03 | 3.74e+02 | 1.16e+03 | 5.28e+02 | 9.87e+02 | 40 | 0 | 87 |
| Parsopoulos ‡ | 6.55e-10 | 3.75e-33 | 1.15e-11 | 3.01e-08 | 4.87e-32 | 1.19e-08 | 7.88e-06 | 2.68e-05 | 2.26e-06 | 2.41e-05 | 7.07e-05 | 6.09e-06 | – | – | – |
| Qing | 6.85e+01 | 0 | 3.46e+01 | 2.34e+02 | **0** | 1.96e+02 | 2.52e+02 | **0** | 2.14e+02 | 1.59e+02 | 0 | 1.25e+02 | 0 | 100 | 0 |
| Quartic † | 6.69e-04 | 1.55e-02 | 5.62e-04 | 1.24e-03 | 2.85e-02 | 1.16e-03 | 1.36e-03 | 2.95e-02 | 1.27e-03 | 4.74e-04 | 9.51e-03 | 4.51e-04 | 0 | 0 | 0 |
| Quintic | 1.63e+00 | 5.72e-07 | 2.17e-01 | 3.21e+00 | **4.23e-05** | 1.14e+00 | 3.35e+00 | **5.30e-02** | 2.36e+00 | 1.27e+00 | 2.02e-01 | 2.31e+00 | 0 | 0 | 0 |
| Rana ‡ | -6.09e+03 | -1.36e+04 | -9.55e+03 | -5.23e+03 | **-1.35e+04** | -5.23e+03 | -5.23e+03 | **-1.35e+04** | -5.69e+03 | 5.19e+02 | 7.01e+01 | 1.63e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 5.00e-01 | 2.00e-01 | 2.00e-01 | 8.00e-01 | 2.00e-01 | 1.80e-01 | 8.53e-01 | 2.00e-01 | 4.14e-02 | 3.14e-01 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.40e-04 | 0 | 0 | 6.27e-02 | 0 | 0 | 2.22e+00 | 0 | 0 | 5.91e+00 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 6.96e-01 | 6.81e-07 | **0** | 1.31e+00 | 1.54e-06 | **0** | 1.32e+00 | 2.09e-06 | 0 | 4.20e-01 | 1.20e-06 | 100 | 0 | 0 |
| Zacharov ° | 7.74e-07 | 5.55e-02 | 0 | 9.76e-06 | 8.81e-01 | **1.81e-07** | 3.11e-05 | 1.34e+00 | **3.91e-07** | 7.04e-05 | 1.31e+00 | 5.22e-07 | 0 | 0 | 7 |
| ZeroSum ° | 1.36e+00 | 1.00e+00 | 1.07e+00 | 2.00e+00 | **1.05e+00** | 1.41e+00 | 2.08e+00 | **1.09e+00** | 1.52e+00 | 5.17e-01 | 9.55e-02 | 3.15e-01 | 0 | 0 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 1.37e-06 | 0 | 0 | 2.92e-06 | 0 | 0 | 3.85e-06 | 0 | 0 | 2.02e-06 | 3.13e-08 | 0 | 0 | 93 | 100 |
| Ackley01 ° | 0 | 4.55e+00 | 0 | 0 | 6.86e+00 | 0 | 0 | 7.70e+00 | 0 | 0 | 2.84e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 1.71e-03 | 2.58e-03 | 2.17e-04 | 9.18e-03 | 4.49e-03 | 1.38e-03 | 4.91e-02 | 4.88e-03 | 2.31e-03 | 8.11e-02 | 1.89e-03 | 27 | 0 | 0 |
| Alpine02 ‡ | -3.93e+17 | -1.34e+19 | -3.77e+18 | -2.69e+11 | -8.56e+17 | -4.60e+17 | -2.98e+16 | -2.25e+18 | -8.29e+17 | 1.01e+17 | 3.41e+18 | 1.15e+18 | – | – | – |
| Brown ° | 0 | 8.39e-08 | 0 | 0 | 1.77e-06 | 0 | 0 | 1.75e-05 | 0 | 0 | 4.60e-05 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 4.94e-08 | 0 | 0 | 2.26e-07 | 0 | 0 | 4.13e-07 | 0 | 100 | 40 | 100 |
| Cigar ° | 0 | 5.66e+00 | 0 | 0 | 9.99e+01 | 0 | 0 | 8.86e+03 | 0 | 0 | 3.20e+04 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.37e+00 | 0 | 4.67e-01 | 1.96e+00 | **0** | 7.49e-01 | 2.16e+00 | **0** | 1.14e+00 | 5.67e-01 | 0 | 7.29e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.28e-08 | 0 | 0 | 6.00e-07 | 0 | 0 | 6.33e-07 | 0 | 0 | 4.84e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.73e-01 | 3.41e-01 | 3.46e-01 | 5.11e-01 | **3.47e-01** | 3.98e-01 | 5.21e-01 | **3.48e-01** | 4.13e-01 | 3.02e-02 | 5.92e-03 | 6.09e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 3.92e+00 | 9.70e-01 | 1.41e+00 | 5.64e+00 | 1.41e+00 | 1.80e+00 | 5.88e+00 | 1.53e+00 | 7.39e-01 | 1.75e+00 | 4.13e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.48e+00 | 6.67e-01 | 6.67e-01 | 7.75e+00 | 6.67e-01 | 6.67e-01 | 1.43e+01 | 6.67e-01 | 1.61e-05 | 2.66e+01 | 1.59e-05 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 7.11e-01 | 2.14e-01 | 2.14e-01 | 8.47e-01 | 2.14e-01 | 2.25e-01 | 8.48e-01 | 2.36e-01 | 4.29e-02 | 5.35e-02 | 5.85e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.05e+04 | -3.01e+04 | -2.17e+04 | -1.02e+04 | **-2.83e+04** | -1.79e+04 | -1.26e+04 | **-2.79e+04** | -1.66e+04 | 4.40e+03 | 2.03e+03 | 4.27e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.46e-08 | 0 | 0 | 5.04e-08 | 0 | 100 | 73 | 100 |
| Griewank ° | 0 | 2.25e-08 | 0 | 0 | 4.16e-02 | 0 | 3.18e-03 | 5.62e-02 | 1.42e-03 | 6.69e-03 | 6.95e-02 | 3.76e-03 | 80 | 0 | 87 |
| Infinity ° | 0 | 1.28e-08 | 0 | 0 | 6.00e-07 | 0 | 0 | 6.33e-07 | 0 | 0 | 4.84e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.05e+04 | 0 | 0 | 4.15e+04 | 0 | 100 | 73 | 100 |
| LennardJones ‡ | -3.55e+01 | -4.19e+01 | -4.53e+01 | -2.64e+01 | -3.51e+01 | -3.38e+01 | -2.37e+01 | -3.44e+01 | -3.30e+01 | 8.96e+00 | 4.88e+00 | 7.71e+00 | – | – | – |
| Levy03 | 2.46e-03 | 8.73e-08 | 7.66e-05 | 6.67e-02 | 5.70e-06 | 1.09e-01 | 7.35e-02 | 6.04e-02 | 1.27e-01 | 4.74e-02 | 2.34e-01 | 9.84e-02 | 0 | 0 | 0 |
| Mishra01 | 5.79e+00 | 0 | 3.72e-01 | 1.15e+01 | **0** | 5.24e-01 | 2.93e+01 | **0** | 2.95e+00 | 4.53e+01 | 0 | 5.29e+00 | 0 | 100 | 0 |
| Mishra02 | 8.64e+00 | 1.17e-07 | 3.73e-01 | 3.11e+01 | **1.17e-07** | 1.78e+00 | 4.71e+01 | **1.17e-07** | 4.54e+00 | 5.75e+01 | 0 | 9.23e+00 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.16e-08 | 3.25e-08 | 8.75e-08 | 1.83e-07 | 1.95e-07 | 4.67e-07 | 2.95e-07 | 3.38e-07 | 8.01e-07 | 40 | 40 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 2.23e+03 | 3.86e+03 | 0 | 4.01e+03 | 4.56e+03 | 4.11e+03 | 4.00e+03 | 4.58e+03 | 3.33e+03 | 8.13e+02 | 2.95e+02 | 1.83e+03 | 0 | 0 | 20 |
| Parsopoulos ‡ | 1.45e-09 | 3.75e-33 | 1.27e-10 | 4.31e-07 | 4.87e-32 | 4.99e-08 | 4.74e-06 | 5.18e-06 | 1.79e-05 | 1.07e-05 | 1.39e-05 | 2.96e-05 | – | – | – |
| Qing | 1.25e+03 | 2.17e-01 | 9.16e+02 | 2.37e+03 | **1.44e+00** | 2.98e+03 | 2.66e+03 | **1.54e+01** | 3.47e+03 | 1.02e+03 | 2.76e+01 | 1.93e+03 | 0 | 0 | 0 |
| Quartic † | 1.85e-03 | 5.46e-02 | 1.54e-03 | 3.38e-03 | 8.22e-02 | 2.44e-03 | 3.37e-03 | 1.14e-01 | 2.56e-03 | 9.55e-04 | 1.24e-01 | 6.80e-04 | 0 | 0 | 0 |
| Quintic | 6.60e+00 | 5.39e-02 | 1.61e+00 | 1.15e+01 | **3.20e+00** | 1.78e+01 | 1.21e+01 | **4.63e+00** | 2.24e+01 | 3.91e+00 | 5.26e+00 | 1.33e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.32e+03 | -2.29e+04 | -1.21e+04 | -6.43e+03 | **-2.28e+04** | -6.02e+03 | -6.37e+03 | **-2.28e+04** | -6.54e+03 | 5.56e+02 | 8.10e+01 | 1.68e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 1.00e+00 | 2.00e-01 | 2.00e-01 | 2.90e+00 | 3.00e-01 | 2.33e-01 | 2.92e+00 | 2.87e-01 | 4.88e-02 | 1.24e+00 | 3.52e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 6.67e+00 | 0 | 0 | 1.53e+03 | 0 | 0 | 1.95e+05 | 0 | 0 | 7.18e+05 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 2.48e-04 | 1.95e+00 | 9.13e-04 | 1.92e-03 | 2.73e+00 | 3.26e-03 | 5.07e-03 | 2.78e+00 | 3.66e-03 | 7.50e-03 | 4.46e-01 | 2.26e-03 | 0 | 0 | 0 |
| Zacharov ° | 8.37e-01 | 1.76e+01 | 7.62e-03 | 3.00e+00 | 9.79e+01 | **3.27e-02** | 2.89e+00 | 9.87e+01 | **3.22e-02** | 1.38e+00 | 5.24e+01 | 1.72e-02 | 0 | 0 | 0 |
| ZeroSum ° | 1.20e+00 | 1.00e+00 | 1.34e+00 | 1.94e+00 | **1.11e+00** | 1.71e+00 | 2.14e+00 | **1.12e+00** | 1.78e+00 | 6.24e-01 | 8.93e-02 | 3.20e-01 | 0 | 0 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 1.59e-05 | 0 | 0 | 3.65e-05 | 0 | 0 | 3.93e-05 | 1.42e-07 | 1.35e-08 | 1.71e-05 | 2.43e-07 | 0 | 0 | 67 | 53 |
| Ackley01 ° | 0 | 8.17e+00 | 8.76e-07 | **0** | 1.24e+01 | 1.05e-06 | **0** | 1.21e+01 | 1.15e-06 | 0 | 2.69e+00 | 2.83e-07 | 87 | 0 | 0 |
| Alpine01 ° | 1.25e-08 | 2.05e-01 | 6.90e-03 | **2.85e-03** | 2.50e+00 | 1.13e-02 | **3.27e-03** | 2.61e+00 | 1.12e-02 | 3.80e-03 | 1.42e+00 | 3.16e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -4.28e+24 | -1.10e+29 | -1.12e+28 | -3.64e+19 | **-4.46e+27** | -2.22e+26 | -3.28e+23 | **-2.48e+28** | -1.05e+27 | 1.10e+24 | 3.71e+28 | 2.84e+27 | – | – | – |
| Brown ° | 0 | 1.62e-02 | 0 | 0 | 2.65e-01 | 0 | 0 | 4.15e-01 | 0 | 0 | 5.52e-01 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 9.05e-01 | 0 | 0 | 2.56e+03 | 0 | 0 | 5.19e+04 | 0 | 0 | 9.08e+04 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 1.32e+06 | 2.26e-05 | **0** | 1.62e+07 | 3.77e-05 | **0** | 5.61e+07 | 4.23e-05 | 0 | 6.42e+07 | 1.92e-05 | 100 | 0 | 0 |
| CosineMixture | 3.98e+00 | 0 | 3.75e+00 | 5.66e+00 | **0** | 6.04e+00 | 6.14e+00 | **2.42e-02** | 5.99e+00 | 2.25e+00 | 9.19e-02 | 1.05e+00 | 0 | 87 | 0 |
| Csendes ° | 0 | 1.49e-07 | 0 | 0 | 1.31e-06 | 0 | 0 | 1.26e-06 | 0 | 0 | 6.62e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.13e-01 | 3.44e-01 | 3.75e-01 | 5.43e-01 | **3.48e-01** | 4.07e-01 | 5.25e-01 | **3.53e-01** | 4.10e-01 | 6.80e-02 | 8.19e-03 | 2.18e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 3.92e+00 | 7.68e+00 | 2.51e+00 | 5.64e+00 | 1.00e+01 | 5.64e+00 | 5.07e+00 | 1.12e+01 | 5.18e+00 | 1.11e+00 | 2.18e+00 | 2.40e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 4.58e+01 | 6.67e-01 | 6.67e-01 | 7.93e+01 | 6.67e-01 | 6.67e-01 | 1.48e+02 | 6.67e-01 | 7.09e-04 | 1.62e+02 | 7.27e-04 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.08e-01 | 3.81e-01 | 3.81e-01 | 9.52e-01 | 3.81e-01 | 3.58e-01 | 9.45e-01 | 4.18e-01 | 5.85e-02 | 1.85e-02 | 6.49e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.72e+04 | -4.45e+04 | -3.19e+04 | -1.28e+04 | **-3.75e+04** | -2.64e+04 | -1.41e+04 | **-3.71e+04** | -2.31e+04 | 5.15e+03 | 7.50e+03 | 7.88e+03 | – | – | – |
| Exponential ° | 0 | 1.04e-04 | 0 | 0 | 1.56e-03 | 0 | 0 | 4.51e-03 | 0 | 0 | 7.23e-03 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 1.01e-01 | 0 | 0 | 4.84e-01 | 0 | 2.80e-03 | 5.76e-01 | 0 | 7.39e-03 | 3.10e-01 | 0 | 87 | 0 | 100 |
| Infinity ° | 0 | 1.49e-07 | 0 | 0 | 1.31e-06 | 0 | 0 | 1.26e-06 | 0 | 0 | 6.62e-07 | 0 | 100 | 0 | 100 |
| Levy03 | 3.74e-01 | 6.73e-03 | 1.66e-01 | 7.81e-01 | 1.88e+00 | 8.55e-01 | 7.90e-01 | 3.22e+00 | 7.89e-01 | 2.20e-01 | 3.78e+00 | 3.08e-01 | 0 | 0 | 0 |
| Mishra01 | 3.98e+03 | 0 | 5.07e+00 | 6.90e+05 | **0** | 4.89e+02 | 2.96e+06 | **0** | 8.09e+04 | 5.28e+06 | 0 | 3.10e+05 | 0 | 100 | 0 |
| Mishra02 | 5.03e+03 | 1.89e-07 | 3.88e+00 | 1.20e+06 | **1.89e-07** | 1.65e+03 | 2.93e+08 | **1.89e-07** | 8.41e+03 | 1.05e+09 | 0 | 1.94e+04 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 1.18e-08 | 0 | 0 | 2.52e-07 | 3.01e-08 | 4.34e-08 | 7.42e-07 | 1.13e-07 | 6.76e-07 | 1.31e-06 | 1.94e-07 | 1.59e-06 | 0 | 40 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 6.02e+03 | 7.18e+03 | 5.62e+03 | 7.21e+03 | 7.59e+03 | 7.21e+03 | 7.14e+03 | 7.58e+03 | 7.13e+03 | 5.38e+02 | 2.37e+02 | 5.87e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 4.44e-10 | 3.75e-33 | 5.64e-11 | 2.80e-05 | 3.37e-32 | 1.45e-08 | 3.50e-05 | 3.62e-05 | 2.48e-05 | 3.89e-05 | 1.02e-04 | 6.54e-05 | – | – | – |
| Qing | 1.31e+04 | 6.31e+03 | 1.27e+04 | 2.27e+04 | 5.70e+04 | 2.48e+04 | 2.25e+04 | 7.26e+04 | 2.54e+04 | 5.21e+03 | 7.46e+04 | 8.23e+03 | 0 | 0 | 0 |
| Quartic † | 3.95e-03 | 3.25e-01 | 2.43e-03 | 6.96e-03 | 5.62e-01 | 5.32e-03 | 7.09e-03 | 6.82e-01 | 5.25e-03 | 1.98e-03 | 3.59e-01 | 1.51e-03 | 0 | 0 | 0 |
| Quintic | 3.58e+01 | 5.11e+00 | 5.22e+01 | 6.70e+01 | 5.23e+01 | 9.92e+01 | 6.31e+01 | 4.82e+01 | 1.03e+02 | 1.69e+01 | 2.42e+01 | 2.47e+01 | 0 | 0 | 0 |
| Rana ‡ | -8.87e+03 | -3.69e+04 | -1.62e+04 | -7.69e+03 | **-3.67e+04** | -8.11e+03 | -7.88e+03 | **-3.65e+04** | -9.27e+03 | 4.49e+02 | 5.32e+02 | 3.23e+03 | – | – | – |
| Salomon ° | 3.00e-01 | 3.90e+00 | 3.00e-01 | 3.00e-01 | 6.00e+00 | 4.00e-01 | 3.47e-01 | 6.23e+00 | 4.07e-01 | 5.16e-02 | 1.54e+00 | 4.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.84e+09 | 0 | 0 | 2.17e+11 | 0 | 0 | 4.26e+16 | 0 | 0 | 1.64e+17 | 0 | 100 | 0 | 93 |
| YaoLiu04 ° | 5.88e-01 | 3.23e+00 | 7.14e-02 | 1.49e+00 | 3.85e+00 | **2.89e-01** | 1.39e+00 | 3.92e+00 | **2.97e-01** | 5.63e-01 | 4.50e-01 | 2.12e-01 | 0 | 0 | 0 |
| Zacharov ° | 6.32e+01 | 3.13e+02 | 4.63e+00 | 1.02e+02 | 4.77e+02 | **8.56e+00** | 1.17e+02 | 4.89e+02 | **9.73e+00** | 4.50e+01 | 1.05e+02 | 4.44e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.65e+00 | 1.01e+00 | 1.04e+00 | 2.43e+00 | **1.05e+00** | 1.63e+00 | 2.52e+00 | **1.11e+00** | 1.61e+00 | 6.04e-01 | 1.27e-01 | 3.12e-01 | 0 | 0 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 7.47e-05 | 3.82e-07 | 1.36e-08 | 1.44e-04 | 2.73e-05 | **3.20e-08** | 1.58e-04 | 5.20e-05 | **4.50e-08** | 6.21e-05 | 6.81e-05 | 2.77e-08 | 0 | 0 | 0 |
| Ackley01 ° | 1.26e-06 | 1.38e+01 | 2.37e-05 | **1.87e-06** | 1.59e+01 | 3.36e-05 | **1.98e-06** | 1.56e+01 | 3.43e-05 | 4.61e-07 | 1.16e+00 | 8.05e-06 | 0 | 0 | 0 |
| Alpine01 ° | 3.16e-03 | 9.03e+00 | 1.27e-02 | **1.16e-02** | 1.33e+01 | 1.97e-02 | **1.16e-02** | 1.38e+01 | 2.11e-02 | 4.10e-03 | 3.40e+00 | 5.36e-03 | 0 | 0 | 0 |
| Alpine02 ‡ | -3.05e+31 | -5.27e+42 | -1.13e+39 | -1.43e+25 | **-4.16e+40** | -3.48e+36 | -2.18e+30 | **-6.35e+41** | -1.70e+38 | 7.86e+30 | 1.41e+42 | 3.21e+38 | – | – | – |
| Brown ° | 0 | 5.87e+00 | 0 | 0 | 1.59e+01 | 0 | 0 | 2.11e+01 | 0 | 0 | 1.37e+01 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 2.03e+05 | 0 | 0 | 2.76e+06 | 0 | 0 | 3.73e+06 | 0 | 0 | 3.95e+06 | 0 | 100 | 0 | 100 |
| Cigar ° | 1.01e-04 | 5.10e+08 | 3.38e-02 | **3.58e-04** | 2.36e+09 | 9.59e-02 | **3.95e-04** | 2.38e+09 | 9.65e-02 | 2.75e-04 | 1.44e+09 | 4.36e-02 | 0 | 0 | 0 |
| CosineMixture | 1.39e+01 | 0 | 1.09e+01 | 1.71e+01 | **3.21e-01** | 1.51e+01 | 1.65e+01 | **5.48e-01** | 1.57e+01 | 1.86e+00 | 7.53e-01 | 5.35e+00 | 0 | 47 | 0 |
| Csendes ° | 0 | 9.75e-06 | 0 | 0 | 6.24e-05 | 0 | 0 | 1.69e-04 | 0 | 0 | 2.41e-04 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.37e-01 | 3.34e-01 | 3.88e-01 | 5.15e-01 | **3.52e-01** | 4.44e-01 | 5.14e-01 | **3.53e-01** | 5.03e-01 | 4.36e-02 | 8.97e-03 | 1.35e-01 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.27e+01 | 1.27e+01 | 1.00e+01 | 1.70e+01 | 1.90e+01 | 1.57e+01 | 1.69e+01 | 1.89e+01 | 1.50e+01 | 2.28e+00 | 3.32e+00 | 3.40e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.40e+03 | 6.67e-01 | 6.67e-01 | 5.06e+03 | 6.67e-01 | 6.67e-01 | 9.04e+03 | 6.67e-01 | 3.95e-05 | 7.90e+03 | 5.41e-04 | 0 | 0 | 0 |
| DropWave ° | 3.81e-01 | 9.68e-01 | 3.81e-01 | 5.22e-01 | 9.77e-01 | 5.22e-01 | 4.82e-01 | 9.77e-01 | 5.34e-01 | 7.94e-02 | 4.06e-03 | 6.17e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -3.05e+04 | -5.61e+04 | -4.10e+04 | -1.52e+04 | **-5.32e+04** | -3.54e+04 | -1.83e+04 | **-5.14e+04** | -3.10e+04 | 6.51e+03 | 4.45e+03 | 1.10e+04 | – | – | – |
| Exponential ° | 0 | 3.56e-02 | 0 | 0 | 9.44e-02 | 0 | 0 | 1.00e-01 | 0 | 0 | 4.24e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 1.18e+00 | 0 | 0 | 1.32e+00 | 0 | 0 | 1.38e+00 | 2.34e-03 | 0 | 2.04e-01 | 6.27e-03 | 100 | 0 | 87 |
| Infinity ° | 0 | 9.75e-06 | 0 | 0 | 6.24e-05 | 0 | 0 | 1.69e-04 | 0 | 0 | 2.41e-04 | 0 | 100 | 0 | 100 |
| Levy03 | 1.78e+00 | 9.14e+00 | 1.62e+00 | 2.41e+00 | 2.07e+01 | 2.43e+00 | 2.40e+00 | 2.09e+01 | 2.32e+00 | 3.90e-01 | 8.70e+00 | 4.17e-01 | 0 | 0 | 0 |
| Mishra01 | 1.51e+16 | 0 | 1.21e+06 | 2.02e+19 | **0** | 9.79e+11 | 7.49e+21 | **0** | 6.73e+15 | 1.90e+22 | 0 | 1.90e+16 | 0 | 87 | 0 |
| Mishra02 | 1.27e+16 | 2.75e-07 | 2.62e+05 | 2.16e+21 | **2.81e-07** | 3.63e+13 | 3.55e+27 | **2.80e-07** | 5.68e+19 | 1.37e+28 | 0 | 2.20e+20 | 0 | 0 | 0 |
| Mishra11 ° | 4.89e-08 | 0 | 0 | 5.10e-07 | 3.74e-08 | 2.91e-07 | 1.82e-06 | 1.19e-07 | 6.94e-07 | 3.29e-06 | 2.17e-07 | 1.12e-06 | 0 | 33 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.00e+04 | 1.12e+04 | 1.04e+04 | 1.11e+04 | 1.16e+04 | 1.09e+04 | 1.12e+04 | 1.17e+04 | 1.10e+04 | 6.40e+02 | 2.73e+02 | 4.19e+02 | 0 | 0 | 0 |
| Parsopoulos ‡ | 1.07e-10 | 3.75e-33 | 9.58e-12 | 4.62e-06 | 3.37e-32 | 6.35e-09 | 4.51e-05 | 2.34e-09 | 1.42e-05 | 7.05e-05 | 9.06e-09 | 3.11e-05 | – | – | – |
| Qing | 1.06e+05 | 7.19e+06 | 1.01e+05 | 1.34e+05 | 4.34e+07 | 1.37e+05 | 1.39e+05 | 1.51e+08 | 1.42e+05 | 2.00e+04 | 2.30e+08 | 2.89e+04 | 0 | 0 | 0 |
| Quartic † | 6.35e-03 | 1.90e+00 | 4.12e-03 | 1.01e-02 | 3.24e+00 | 7.09e-03 | 1.08e-02 | 4.25e+00 | 7.51e-03 | 2.77e-03 | 2.06e+00 | 2.41e-03 | 0 | 0 | 0 |
| Quintic | 1.54e+02 | 1.96e+02 | 1.55e+02 | 1.84e+02 | 3.89e+02 | 2.15e+02 | 2.02e+02 | 6.08e+02 | 2.29e+02 | 3.83e+01 | 9.04e+02 | 4.53e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.00e+04 | -5.52e+04 | -2.37e+04 | -8.99e+03 | **-5.44e+04** | -9.05e+03 | -9.15e+03 | **-5.44e+04** | -1.14e+04 | 4.23e+02 | 5.32e+02 | 5.54e+03 | – | – | – |
| Salomon ° | 4.00e-01 | 7.80e+00 | 4.00e-01 | 5.00e-01 | 1.28e+01 | 5.00e-01 | 5.00e-01 | 1.27e+01 | 5.20e-01 | 7.56e-02 | 2.62e+00 | 5.61e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 5.18e+17 | 0 | 1.05e-06 | 2.07e+24 | 0 | 3.55e-05 | 3.64e+28 | 8.78e-06 | 8.27e-05 | 9.29e+28 | 2.34e-05 | 27 | 0 | 80 |
| YaoLiu04 ° | 2.32e+00 | 4.01e+00 | 9.23e-01 | 3.49e+00 | 4.98e+00 | **1.52e+00** | 3.44e+00 | 4.99e+00 | **1.71e+00** | 6.55e-01 | 4.88e-01 | 5.81e-01 | 0 | 0 | 0 |
| Zacharov ° | 2.74e+02 | 1.03e+03 | 8.04e+01 | 4.35e+02 | 1.33e+03 | **1.41e+02** | 4.16e+02 | 1.31e+03 | **1.35e+02** | 9.09e+01 | 1.98e+02 | 3.23e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.42e+00 | 1.00e+00 | 1.01e+00 | 2.11e+00 | 1.15e+00 | 1.56e+00 | 2.29e+00 | 1.33e+00 | 1.55e+00 | 7.20e-01 | 5.81e-01 | 3.06e-01 | 0 | 0 | 0 |

**Table A27. Unshifted mathematical functions, profile 500 × 100.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.36e-01 | 0 | 0 | 8.10e-01 | 0 | 100 | 73 | 100 |
| Alpine01 ° | 0 | 0 | 1.11e-05 | 1.19e-05 | 0 | 2.27e-04 | 1.65e-04 | 0 | 2.23e-04 | 3.53e-04 | 0 | 2.01e-04 | 40 | 100 | 0 |
| Alpine02 ‡ | -2.36e+04 | -2.37e+04 | -2.37e+04 | -2.35e+04 | -1.43e+04 | -2.37e+04 | -1.89e+04 | -1.64e+04 | -2.09e+04 | 6.13e+03 | 6.49e+03 | 4.81e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.48e-01 | 2.94e-01 | 1.97e-01 | 3.09e-01 | 2.94e-01 | 2.99e-01 | 3.05e-01 | 3.10e-01 | 2.88e-01 | 2.70e-02 | 1.71e-02 | 3.50e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 3.45e-01 | 1.57e-01 | 1.01e-06 | 2.38e-01 | 3.24e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.33e-01** | 6.67e-01 | 1.86e-05 | 2.76e-01 | 1.41e-04 | 0 | 20 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 1.14e-01 | 6.38e-02 | 0 | 7.34e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -7.57e+03 | -7.69e+03 | -7.28e+03 | -5.66e+03 | -6.83e+03 | -6.12e+03 | -5.50e+03 | -6.57e+03 | -5.94e+03 | 9.84e+02 | 6.95e+02 | 1.00e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 9.86e-03 | 0 | 8.91e-03 | 6.89e-02 | 3.61e-02 | 4.00e-02 | 7.66e-02 | 4.78e-02 | 7.84e-02 | 5.22e-02 | 4.42e-02 | 40 | 0 | 13 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.20e-02 | 0 | 6.55e-03 | – | – | – |
| Levy03 | 3.71e-06 | 0 | 5.55e-08 | 1.47e-05 | **0** | 1.53e-07 | 1.54e-05 | **0** | 1.63e-07 | 8.38e-06 | 0 | 7.91e-08 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 2.19e+02 | 1.70e+00 | 1.62e+00 | 1.10e+05 | 8.97e+04 | 3.42e+03 | 4.21e+05 | 4.01e+05 | 6.70e+05 | 9.25e+05 | 5.75e+05 | 1.98e+06 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 0 | 0 | 0 | 3.10e-08 | 3.16e-08 | 2.90e-08 | 3.74e-08 | 5.23e-08 | 5.82e-08 | 53 | 53 | 60 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5.41e+01 | 0 | 0 | 1.82e+02 | 0 | 100 | 87 | 100 |
| OddSquare ‡ | -7.41e-01 | -7.43e-01 | -7.42e-01 | -7.38e-01 | -5.40e-01 | -7.41e-01 | -7.15e-01 | -5.57e-01 | -7.27e-01 | 8.95e-02 | 1.68e-01 | 5.21e-02 | – | – | – |
| Parsopoulos ‡ | 4.39e-11 | 3.75e-33 | 1.05e-10 | 1.53e-08 | 1.87e-32 | 1.46e-08 | 1.27e-05 | 3.15e-06 | 1.26e-05 | 2.84e-05 | 1.21e-05 | 3.34e-05 | – | – | – |
| Qing | 3.21e-02 | 0 | 1.03e-03 | 6.09e-01 | **0** | 9.47e-02 | 5.79e-01 | **0** | 7.98e-01 | 4.22e-01 | 0 | 2.17e+00 | 0 | 100 | 0 |
| Quartic † | 1.18e-04 | 3.89e-04 | 1.47e-04 | 2.23e-04 | 9.71e-04 | 2.97e-04 | 2.57e-04 | 1.07e-03 | 3.05e-04 | 1.23e-04 | 6.42e-04 | 1.31e-04 | 0 | 0 | 0 |
| Quintic | 1.05e-01 | 0 | 7.09e-03 | 1.43e-01 | **0** | 1.26e-02 | 4.52e-01 | **0** | 1.51e-02 | 1.15e+00 | 0 | 7.52e-03 | 0 | 100 | 0 |
| Rana ‡ | -4.07e+03 | -4.28e+03 | -3.96e+03 | -3.35e+03 | **-4.23e+03** | -3.39e+03 | -3.39e+03 | **-4.23e+03** | -3.49e+03 | 2.98e+02 | 2.56e+01 | 2.53e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 1.53e-01 | 9.99e-02 | 0 | 6.40e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.68e-04 | 0 | 0 | 1.42e-03 | 0 | 100 | 93 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.19e+00 | 0 | 1.03e+00 | 1.90e+00 | **0** | 1.25e+00 | 1.81e+00 | **2.67e-01** | 1.33e+00 | 4.57e-01 | 4.58e-01 | 2.46e-01 | 0 | 73 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 87 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 1.16e+00 | 0 | 0 | 1.22e+00 | 0 | 0 | 9.97e-01 | 0 | 100 | 33 | 100 |
| Alpine01 ° | 0 | 0 | 2.34e-05 | 3.01e-05 | 0 | 8.06e-04 | 2.99e-04 | 0 | 8.97e-04 | 6.42e-04 | 0 | 6.91e-04 | 40 | 100 | 0 |
| Alpine02 ‡ | -3.23e+08 | -2.64e+08 | -4.36e+08 | -3.83e+07 | -2.09e+07 | -9.63e+07 | -8.85e+07 | -5.59e+07 | -1.61e+08 | 1.06e+08 | 7.06e+07 | 1.60e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 8.68e-02 | 0 | 9.59e-03 | 1.58e-01 | **0** | 1.68e-02 | 1.53e-01 | **0** | 2.72e-02 | 3.15e-02 | 0 | 2.75e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.21e-08 | 0 | 0 | 1.23e-07 | 0 | 100 | 60 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.49e-01 | 3.11e-01 | 2.43e-01 | 3.77e-01 | 3.28e-01 | 3.30e-01 | 3.82e-01 | 3.31e-01 | 3.43e-01 | 2.13e-02 | 1.11e-02 | 5.82e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 1.41e+00 | 1.57e-01 | 5.01e-01 | 1.04e+00 | 3.76e-01 | 2.15e-01 | 4.04e-01 | 2.43e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 3.82e-05 | 2.88e-07 | 2.05e-06 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 3.81e-01 | 6.38e-02 | 6.38e-02 | 4.07e-01 | 8.38e-02 | 0 | 8.34e-02 | 5.30e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.11e+04 | -1.42e+04 | -1.24e+04 | -7.05e+03 | **-1.24e+04** | -9.56e+03 | -8.06e+03 | **-1.23e+04** | -9.40e+03 | 1.68e+03 | 1.69e+03 | 1.92e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.48e-02 | 1.08e-02 | 4.60e-03 | 2.83e-02 | 9.40e-03 | 1.36e-02 | 4.07e-02 | 9.14e-03 | 87 | 20 | 40 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.21e-08 | 0 | 0 | 1.23e-07 | 0 | 100 | 60 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.23e+01 | -1.23e+01 | -1.27e+01 | -1.15e+01 | -1.23e+01 | -1.22e+01 | -1.00e+01 | -1.23e+01 | -1.11e+01 | 2.40e+00 | 1.85e-08 | 2.05e+00 | – | – | – |
| Levy03 | 7.00e-05 | 0 | 5.40e-07 | 1.17e-04 | **0** | 1.17e-06 | 1.25e-04 | **0** | 1.30e-06 | 4.40e-05 | 0 | 6.55e-07 | 0 | 100 | 0 |
| Mishra01 | 6.94e-02 | 0 | 5.25e-03 | 1.17e-01 | **0** | 1.51e-02 | 1.28e-01 | **0** | 1.42e-02 | 3.80e-02 | 0 | 4.40e-03 | 0 | 100 | 0 |
| Mishra02 | 4.40e-03 | 4.53e-08 | 8.82e-03 | 1.70e-01 | **4.53e-08** | 1.59e-02 | 1.74e-01 | **4.53e-08** | 2.61e-02 | 8.00e-02 | 0 | 3.02e-02 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.32e+25 | 5.85e+25 | 1.30e+24 | 2.85e+28 | 3.55e+29 | **1.26e+26** | 3.67e+28 | 4.22e+29 | **1.93e+27** | 3.46e+28 | 5.01e+29 | 5.97e+27 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.98e-08 | 1.02e-08 | 1.03e-08 | 1.45e-07 | 7.91e-08 | 4.26e-08 | 2.07e-07 | 1.74e-07 | 7.70e-08 | 13 | 47 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 1.20e+02 | 2.23e+02 | 1.00e+02 | 4.66e+02 | 4.72e+02 | 3.88e+02 | 93 | 73 | 93 |
| OddSquare ‡ | -7.37e-01 | -5.82e-02 | -7.39e-01 | -5.35e-01 | -6.26e-03 | -3.92e-01 | -5.09e-01 | -1.45e-02 | -4.69e-01 | 1.31e-01 | 1.88e-02 | 1.33e-01 | – | – | – |
| Parsopoulos ‡ | 1.20e-10 | 3.75e-33 | 1.10e-10 | 1.07e-08 | 1.87e-32 | 1.00e-08 | 1.17e-06 | 3.16e-07 | 4.98e-07 | 3.17e-06 | 1.17e-06 | 1.76e-06 | – | – | – |
| Qing | 6.81e+00 | 0 | 4.49e-01 | 3.13e+01 | **0** | 1.62e+01 | 3.78e+01 | **0** | 2.81e+01 | 3.71e+01 | 0 | 3.09e+01 | 0 | 100 | 0 |
| Quartic † | 2.50e-04 | 2.29e-03 | 3.66e-04 | 5.58e-04 | 8.11e-03 | 6.08e-04 | 6.36e-04 | 9.09e-03 | 7.26e-04 | 3.95e-04 | 4.91e-03 | 3.22e-04 | 0 | 0 | 0 |
| Quintic | 4.62e-01 | 0 | 3.73e-02 | 9.75e-01 | **0** | 6.18e-02 | 8.87e-01 | **0** | 4.16e-01 | 3.35e-01 | 0 | 1.23e+00 | 0 | 100 | 0 |
| Rana ‡ | -6.23e+03 | -8.97e+03 | -6.07e+03 | -4.80e+03 | **-8.85e+03** | -4.39e+03 | -4.83e+03 | **-8.86e+03** | -4.52e+03 | 5.76e+02 | 4.00e+01 | 6.93e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 3.00e-01 | 9.99e-02 | 9.99e-02 | 6.00e-01 | 2.00e-01 | 1.07e-01 | 5.53e-01 | 1.60e-01 | 2.58e-02 | 1.96e-01 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 2.84e-05 | 0 | 0 | 1.69e-01 | 0 | 0 | 6.07e-01 | 0 | 100 | 20 | 100 |
| YaoLiu04 ° | 0 | 7.46e-03 | 0 | 0 | 9.94e-02 | 0 | 0 | 1.92e-01 | 0 | 0 | 2.38e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 1.13e-08 | 0 | 0 | 2.37e-06 | 0 | 0 | 9.30e-05 | 0 | 0 | 3.52e-04 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.40e+00 | 0 | 1.15e+00 | 2.39e+00 | **0** | 1.38e+00 | 2.27e+00 | **4.00e-01** | 1.42e+00 | 4.85e-01 | 5.07e-01 | 1.83e-01 | 0 | 60 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 5.48e-08 | 0 | 0 | 6.81e-08 | 0 | 0 | 6.44e-08 | 0 | 0 | 7 | 100 | 100 |
| Ackley01 ° | 0 | 2.01e+00 | 0 | 0 | 4.42e+00 | 0 | 0 | 4.90e+00 | 0 | 0 | 1.80e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 5.51e-05 | **0** | 1.13e-03 | 5.58e-04 | **0** | 1.22e-03 | 6.87e-04 | 1.01e-08 | 1.11e-03 | 33 | 93 | 13 |
| Alpine02 ‡ | -1.62e+12 | -1.07e+12 | -2.92e+12 | -3.23e+10 | -5.42e+10 | -2.31e+11 | -2.33e+11 | -1.69e+11 | -5.72e+11 | 4.48e+11 | 2.96e+11 | 8.52e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 3.51e-01 | 0 | 3.97e-02 | 5.86e-01 | **0** | 9.66e-02 | 5.81e-01 | **0** | 2.20e-01 | 1.10e-01 | 0 | 3.43e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 2.29e-07 | 0 | 0 | 3.05e-07 | 0 | 0 | 3.53e-07 | 0 | 100 | 13 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.83e-01 | 3.28e-01 | 3.15e-01 | 4.51e-01 | 3.38e-01 | 3.60e-01 | 4.51e-01 | 3.41e-01 | 3.70e-01 | 3.76e-02 | 7.62e-03 | 3.74e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.27e-01 | 2.51e+00 | 6.27e-01 | 7.31e-01 | 2.76e+00 | 6.79e-01 | 2.76e-01 | 9.49e-01 | 2.02e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 3.30e-06 | 4.53e-04 | 1.36e-04 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 5.22e-01 | 6.38e-02 | 6.38e-02 | 6.31e-01 | 2.14e-01 | 1.24e-01 | 6.64e-01 | 1.84e-01 | 7.63e-02 | 9.89e-02 | 6.23e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.51e+04 | -2.09e+04 | -1.46e+04 | -1.07e+04 | **-1.68e+04** | -1.25e+04 | -1.06e+04 | **-1.72e+04** | -1.15e+04 | 3.03e+03 | 1.82e+03 | 3.02e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 2.70e-02 | 0 | 1.64e-03 | 5.15e-02 | 4.49e-03 | 4.32e-03 | 6.74e-02 | 8.61e-03 | 87 | 27 | 73 |
| Infinity ° | 0 | 0 | 0 | 0 | 2.29e-07 | 0 | 0 | 3.05e-07 | 0 | 0 | 3.53e-07 | 0 | 100 | 13 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -2.25e+01 | -2.76e+01 | -2.66e+01 | -1.62e+01 | -2.64e+01 | -2.34e+01 | -1.69e+01 | -2.40e+01 | -2.23e+01 | 4.35e+00 | 3.99e+00 | 4.18e+00 | – | – | – |
| Levy03 | 2.59e-04 | 0 | 3.51e-06 | 4.65e-04 | 0 | 6.03e-06 | 7.74e-03 | 1.81e-01 | 2.08e-02 | 1.94e-02 | 3.75e-01 | 5.12e-02 | 0 | 80 | 0 |
| Mishra01 | 5.16e-01 | 0 | 5.38e-02 | 7.57e-01 | **0** | 6.67e-02 | 8.78e-01 | **0** | 4.97e-01 | 5.37e-01 | 0 | 1.65e+00 | 0 | 100 | 0 |
| Mishra02 | 5.25e-01 | 6.92e-08 | 5.95e-02 | 7.75e-01 | **6.92e-08** | 7.66e-02 | 9.04e-01 | **6.92e-08** | 3.97e-01 | 3.43e-01 | 0 | 8.62e-01 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 1.86e+61 | 1.21e+49 | 2.17e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 5.13e-08 | 3.19e-08 | 2.50e-08 | 4.38e-07 | 3.77e-07 | 6.53e-08 | 7.57e-07 | 8.40e-07 | 1.27e-07 | 27 | 20 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 2.01e+03 | 0 | 4.29e+02 | 1.89e+03 | 0 | 9.74e+02 | 8.67e+02 | 0 | 80 | 7 | 100 |
| Parsopoulos ‡ | 2.86e-11 | 3.75e-33 | 8.24e-12 | 4.33e-09 | 1.87e-32 | 6.10e-09 | 1.96e-06 | 1.97e-32 | 8.58e-06 | 5.24e-06 | 1.44e-32 | 3.27e-05 | – | – | – |
| Qing | 7.50e+01 | 0 | 1.87e+01 | 2.43e+02 | **0** | 2.52e+02 | 2.99e+02 | **0** | 3.33e+02 | 1.63e+02 | 0 | 3.00e+02 | 0 | 100 | 0 |
| Quartic † | 7.11e-04 | 6.76e-03 | 5.46e-04 | 1.24e-03 | 4.01e-02 | 1.33e-03 | 1.37e-03 | 4.44e-02 | 1.35e-03 | 5.32e-04 | 3.62e-02 | 5.51e-04 | 0 | 0 | 0 |
| Quintic | 1.62e+00 | 0 | 1.39e-01 | 2.72e+00 | **0** | 2.11e-01 | 3.51e+00 | **6.60e-08** | 3.24e+00 | 1.94e+00 | 2.20e-07 | 6.62e+00 | 0 | 80 | 0 |
| Rana ‡ | -6.82e+03 | -1.36e+04 | -6.23e+03 | -5.50e+03 | **-1.35e+04** | -4.94e+03 | -5.58e+03 | **-1.35e+04** | -4.98e+03 | 5.97e+02 | 5.27e+01 | 6.61e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 5.00e-01 | 9.99e-02 | 2.00e-01 | 8.00e-01 | 2.00e-01 | 1.64e-01 | 1.09e+00 | 2.00e-01 | 4.79e-02 | 5.79e-01 | 3.78e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 4.20e-02 | 0 | 0 | 1.31e+00 | 0 | 0 | 4.44e+00 | 0 | 0 | 8.82e+00 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 5.05e-01 | 0 | 0 | 1.40e+00 | 0 | 0 | 1.56e+00 | 0 | 0 | 6.27e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 2.65e-01 | 0 | 0 | 3.76e+00 | 0 | 0 | 9.59e+00 | 0 | 0 | 1.20e+01 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.43e+00 | 0 | 1.04e+00 | 2.13e+00 | **0** | 1.42e+00 | 2.09e+00 | **4.67e-01** | 1.41e+00 | 3.83e-01 | 5.16e-01 | 2.93e-01 | 0 | 53 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 8.34e-07 | 0 | 0 | 1.37e-06 | 0 | 0 | 1.62e-06 | 0 | 0 | 8.39e-07 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 0 | 3.67e+00 | 0 | 0 | 8.28e+00 | 0 | 0 | 8.82e+00 | 0 | 0 | 2.53e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 8.54e-06 | 1.01e-04 | 0 | 1.71e-04 | 2.99e-03 | 2.02e-04 | 8.32e-03 | 3.24e-03 | 3.80e-04 | 2.35e-02 | 1.75e-03 | 67 | 0 | 0 |
| Alpine02 ‡ | -9.92e+17 | -3.95e+18 | -2.71e+19 | -5.48e+11 | -3.00e+17 | -1.80e+17 | -7.48e+16 | -8.25e+17 | -2.89e+18 | 2.55e+17 | 1.13e+18 | 6.96e+18 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.92e-08 | 0 | 0 | 6.52e-08 | 0 | 100 | 73 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 3.37e-04 | 0 | 0 | 7.29e-02 | 0 | 0 | 9.87e-01 | 0 | 0 | 1.89e+00 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.56e+00 | 0 | 2.66e-01 | 1.79e+00 | **0** | 1.30e+00 | 1.93e+00 | **0** | 1.34e+00 | 3.80e-01 | 0 | 6.21e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.50e-07 | 0 | 0 | 7.61e-07 | 0 | 0 | 8.88e-07 | 0 | 0 | 4.50e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.84e-01 | 3.41e-01 | 3.59e-01 | 4.41e-01 | **3.47e-01** | 3.99e-01 | 4.72e-01 | **3.48e-01** | 4.38e-01 | 7.13e-02 | 5.01e-03 | 8.36e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 2.51e+00 | 1.41e+00 | 2.51e+00 | 5.64e+00 | 1.41e+00 | 2.40e+00 | 6.17e+00 | 2.12e+00 | 7.85e-01 | 1.92e+00 | 1.48e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.69e-01 | 6.67e-01 | 6.67e-01 | 6.01e+00 | 6.67e-01 | 6.67e-01 | 5.67e+00 | 6.67e-01 | 2.41e-06 | 3.78e+00 | 2.05e-04 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 8.73e-01 | 2.14e-01 | 2.14e-01 | 9.20e-01 | 2.14e-01 | 2.04e-01 | 9.12e-01 | 2.36e-01 | 3.89e-02 | 2.31e-02 | 5.85e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.91e+04 | -2.97e+04 | -2.39e+04 | -1.08e+04 | **-2.58e+04** | -1.94e+04 | -1.32e+04 | **-2.63e+04** | -1.81e+04 | 4.02e+03 | 1.56e+03 | 4.48e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 5.41e-02 | 0 | 1.41e-03 | 9.41e-02 | 3.46e-03 | 5.45e-03 | 1.05e-01 | 6.56e-03 | 93 | 20 | 73 |
| Infinity ° | 0 | 1.50e-07 | 0 | 0 | 7.61e-07 | 0 | 0 | 8.88e-07 | 0 | 0 | 4.50e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.20e+03 | 0 | 0 | 1.08e+04 | 0 | 100 | 87 | 100 |
| LennardJones ‡ | -3.75e+01 | -4.87e+01 | -4.78e+01 | -3.05e+01 | -3.92e+01 | -4.22e+01 | -2.75e+01 | -3.80e+01 | -4.06e+01 | 8.59e+00 | 6.43e+00 | 7.58e+00 | – | – | – |
| Levy03 | 1.87e-03 | 0 | 1.20e-01 | 1.38e-01 | 1.96e-08 | 1.88e-01 | 1.31e-01 | 3.13e-01 | 2.04e-01 | 7.77e-02 | 7.78e-01 | 7.56e-02 | 0 | 40 | 0 |
| Mishra01 | 4.19e+00 | 0 | 2.88e-01 | 9.22e+00 | **0** | 3.92e-01 | 6.52e+01 | **0** | 5.07e+00 | 2.05e+02 | 0 | 1.36e+01 | 0 | 100 | 0 |
| Mishra02 | 3.13e+00 | 1.17e-07 | 2.73e-01 | 1.25e+01 | **1.17e-07** | 2.48e+00 | 3.30e+01 | **1.17e-07** | 6.37e+00 | 8.30e+01 | 0 | 7.02e+00 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.08e-08 | 4.28e-08 | 3.62e-08 | 4.00e-08 | 2.17e-07 | 4.42e-07 | 7.34e-08 | 4.33e-07 | 9.17e-07 | 40 | 20 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 2.44e+03 | 0 | 9.40e+02 | 4.03e+03 | 0 | 1.52e+03 | 3.85e+03 | 0 | 1.92e+03 | 7.16e+02 | 0 | 47 | 0 | 100 |
| Parsopoulos ‡ | 5.10e-11 | 3.75e-33 | 3.61e-11 | 4.62e-07 | 1.87e-32 | 7.32e-09 | 8.08e-06 | 1.57e-06 | 2.24e-05 | 1.68e-05 | 4.37e-06 | 8.69e-05 | – | – | – |
| Qing | 1.02e+03 | 2.51e-06 | 1.07e+03 | 2.19e+03 | **1.40e-04** | 3.56e+03 | 2.35e+03 | **5.89e-02** | 4.06e+03 | 9.99e+02 | 2.17e-01 | 2.28e+03 | 0 | 0 | 0 |
| Quartic † | 1.25e-03 | 7.95e-02 | 1.04e-03 | 2.06e-03 | 1.35e-01 | 2.44e-03 | 2.36e-03 | 1.80e-01 | 2.24e-03 | 8.61e-04 | 1.02e-01 | 8.36e-04 | 0 | 0 | 0 |
| Quintic | 4.58e+00 | 3.98e-03 | 4.77e+00 | 1.28e+01 | **2.57e-02** | 1.74e+01 | 1.45e+01 | **1.20e+00** | 2.08e+01 | 7.07e+00 | 2.79e+00 | 1.21e+01 | 0 | 0 | 0 |
| Rana ‡ | -7.65e+03 | -2.28e+04 | -1.33e+04 | -6.81e+03 | **-2.28e+04** | -6.31e+03 | -6.75e+03 | **-2.26e+04** | -7.38e+03 | 6.37e+02 | 3.36e+02 | 2.59e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 1.60e+00 | 2.00e-01 | 2.00e-01 | 3.70e+00 | 3.00e-01 | 2.40e-01 | 3.74e+00 | 2.60e-01 | 5.07e-02 | 1.12e+00 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.65e+02 | 0 | 0 | 1.02e+06 | 0 | 0 | 7.94e+06 | 0 | 0 | 1.93e+07 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 1.26e-06 | 2.73e+00 | 4.46e-06 | 1.53e-05 | 3.15e+00 | 1.50e-05 | 2.27e-04 | 3.33e+00 | 2.34e-05 | 6.65e-04 | 5.30e-01 | 1.92e-05 | 0 | 0 | 0 |
| Zacharov ° | 3.76e-02 | 5.74e+01 | 3.75e-05 | 1.73e-01 | 1.23e+02 | **1.64e-04** | 3.15e-01 | 1.29e+02 | **3.13e-04** | 4.24e-01 | 5.63e+01 | 3.15e-04 | 0 | 0 | 0 |
| ZeroSum ° | 1.39e+00 | 0 | 1.17e+00 | 1.99e+00 | **0** | 1.51e+00 | 2.06e+00 | **4.67e-01** | 1.60e+00 | 5.40e-01 | 5.16e-01 | 3.31e-01 | 0 | 53 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 1.01e-05 | 0 | 0 | 2.39e-05 | 0 | 0 | 2.43e-05 | 1.55e-06 | 0 | 1.07e-05 | 4.75e-06 | 0 | 0 | 60 | 100 |
| Ackley01 ° | 0 | 8.69e+00 | 0 | 0 | 1.35e+01 | 0 | 0 | 1.38e+01 | 0 | 0 | 2.40e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 9.64e-02 | 1.20e-03 | **0** | 8.14e-01 | 4.52e-03 | **1.58e-04** | 1.35e+00 | 4.44e-03 | 4.20e-04 | 1.49e+00 | 2.19e-03 | 73 | 0 | 0 |
| Alpine02 ‡ | -3.90e+24 | -5.47e+28 | -6.17e+28 | -5.25e+17 | -3.37e+27 | -1.36e+26 | -3.45e+23 | -9.24e+27 | -4.69e+27 | 1.01e+24 | 1.53e+28 | 1.58e+28 | – | – | – |
| Brown ° | 0 | 1.67e-03 | 0 | 0 | 2.04e-02 | 0 | 0 | 5.52e-01 | 0 | 0 | 1.33e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 8.40e-04 | 0 | 0 | 3.65e-01 | 0 | 0 | 2.20e+01 | 0 | 0 | 7.80e+01 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 2.80e+04 | 0 | 0 | 1.26e+06 | 0 | 0 | 2.40e+06 | 0 | 0 | 3.88e+06 | 0 | 100 | 0 | 100 |
| CosineMixture | 4.54e+00 | 0 | 2.68e+00 | 6.54e+00 | **0** | 6.26e+00 | 6.89e+00 | **0** | 6.14e+00 | 1.22e+00 | 0 | 1.58e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.98e-07 | 0 | 0 | 1.28e-06 | 0 | 0 | 1.59e-06 | 0 | 0 | 1.20e-06 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.29e-01 | 3.28e-01 | 3.46e-01 | 5.10e-01 | **3.52e-01** | 4.13e-01 | 5.14e-01 | **3.49e-01** | 4.42e-01 | 6.30e-02 | 7.60e-03 | 8.03e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 2.51e+00 | 7.68e+00 | 2.51e+00 | 5.64e+00 | 1.27e+01 | 3.92e+00 | 6.38e+00 | 1.24e+01 | 5.45e+00 | 2.67e+00 | 2.51e+00 | 2.80e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.94e+01 | 6.67e-01 | 6.67e-01 | 6.10e+01 | 6.67e-01 | 6.67e-01 | 7.33e+01 | 6.67e-01 | 5.89e-06 | 5.11e+01 | 1.24e-05 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.39e-01 | 2.14e-01 | 3.81e-01 | 9.65e-01 | 3.81e-01 | 3.14e-01 | 9.64e-01 | 3.35e-01 | 8.43e-02 | 1.05e-02 | 9.51e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.85e+04 | -4.47e+04 | -3.09e+04 | -1.25e+04 | **-3.88e+04** | -2.77e+04 | -1.50e+04 | **-3.76e+04** | -2.45e+04 | 6.15e+03 | 7.12e+03 | 7.16e+03 | – | – | – |
| Exponential ° | 0 | 3.38e-06 | 0 | 0 | 4.03e-05 | 0 | 0 | 8.47e-04 | 0 | 0 | 1.89e-03 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 3.55e-02 | 0 | 0 | 3.20e-01 | 0 | 0 | 3.53e-01 | 0 | 0 | 2.28e-01 | 0 | 100 | 0 | 100 |
| Infinity ° | 0 | 1.98e-07 | 0 | 0 | 1.28e-06 | 0 | 0 | 1.59e-06 | 0 | 0 | 1.20e-06 | 0 | 100 | 0 | 100 |
| Levy03 | 4.79e-01 | 6.67e-04 | 5.91e-01 | 8.50e-01 | 1.85e-02 | 8.30e-01 | 9.10e-01 | 5.83e-01 | 9.20e-01 | 2.74e-01 | 1.04e+00 | 3.09e-01 | 0 | 0 | 0 |
| Mishra01 | 4.58e+03 | 0 | 1.05e+01 | 1.10e+06 | **0** | 1.88e+03 | 1.03e+07 | **0** | 1.87e+05 | 2.70e+07 | 0 | 5.17e+05 | 0 | 100 | 0 |
| Mishra02 | 4.17e+03 | 1.89e-07 | 2.24e+02 | 9.25e+06 | **1.89e-07** | 1.17e+04 | 5.65e+07 | **1.89e-07** | 2.58e+05 | 1.07e+08 | 0 | 7.03e+05 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 0 | 1.26e-08 | 7.28e-08 | 3.68e-07 | 1.31e-07 | 4.25e-07 | 7.21e-07 | 3.15e-07 | 9.59e-07 | 53 | 47 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 1.76e+03 | 5.60e+03 | 0 | 6.42e+03 | 7.11e+03 | **0** | 5.80e+03 | 7.00e+03 | **1.08e+03** | 1.91e+03 | 7.01e+02 | 2.63e+03 | 0 | 0 | 80 |
| Parsopoulos ‡ | 8.68e-10 | 3.75e-33 | 1.30e-10 | 1.46e-08 | 1.87e-32 | 6.96e-09 | 2.99e-05 | 1.58e-05 | 2.27e-05 | 5.66e-05 | 6.11e-05 | 5.07e-05 | – | – | – |
| Qing | 1.80e+04 | 1.88e+02 | 1.63e+04 | 2.54e+04 | 9.99e+03 | 2.54e+04 | 2.50e+04 | 5.85e+05 | 2.68e+04 | 5.61e+03 | 2.16e+06 | 7.36e+03 | 0 | 0 | 0 |
| Quartic † | 3.58e-03 | 3.74e-01 | 2.61e-03 | 5.66e-03 | 9.28e-01 | **2.95e-03** | 6.35e-03 | 1.15e+00 | **3.27e-03** | 1.95e-03 | 7.91e-01 | 7.14e-04 | 0 | 0 | 0 |
| Quintic | 4.60e+01 | 3.77e+00 | 3.58e+01 | 5.78e+01 | 2.17e+01 | 7.72e+01 | 6.67e+01 | 3.71e+01 | 8.60e+01 | 2.12e+01 | 3.43e+01 | 3.15e+01 | 0 | 0 | 0 |
| Rana ‡ | -9.03e+03 | -3.68e+04 | -1.62e+04 | -8.25e+03 | **-3.64e+04** | -7.61e+03 | -8.20e+03 | **-3.62e+04** | -8.77e+03 | 5.07e+02 | 4.80e+02 | 3.04e+03 | – | – | – |
| Salomon ° | 3.00e-01 | 5.20e+00 | 3.00e-01 | 3.00e-01 | 8.00e+00 | 3.00e-01 | 3.13e-01 | 7.61e+00 | 3.40e-01 | 3.52e-02 | 1.52e+00 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 4.05e+11 | 0 | 0 | 3.62e+14 | 0 | 0 | 3.36e+16 | 0 | 0 | 1.09e+17 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 4.60e-01 | 3.77e+00 | 1.67e-02 | 7.47e-01 | 4.39e+00 | **4.48e-02** | 9.01e-01 | 4.46e+00 | **6.77e-02** | 3.64e-01 | 4.56e-01 | 5.07e-02 | 0 | 0 | 0 |
| Zacharov ° | 2.80e+01 | 3.55e+02 | 5.42e-01 | 5.65e+01 | 5.37e+02 | **1.23e+00** | 6.48e+01 | 5.66e+02 | **1.63e+00** | 3.09e+01 | 1.52e+02 | 9.43e-01 | 0 | 0 | 0 |
| ZeroSum ° | 1.11e+00 | 0 | 1.05e+00 | 1.52e+00 | **0** | 1.68e+00 | 1.77e+00 | **4.00e-01** | 1.56e+00 | 6.01e-01 | 5.07e-01 | 3.72e-01 | 0 | 60 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 2.36e-05 | 7.39e-08 | 0 | 5.88e-05 | 8.71e-06 | **0** | 7.24e-05 | 1.61e-05 | **0** | 5.69e-05 | 2.49e-05 | 0 | 0 | 0 | 87 |
| Ackley01 ° | 0 | 1.54e+01 | 0 | 0 | 1.64e+01 | 0 | 0 | 1.64e+01 | 0 | 0 | 6.82e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 2.85e+00 | 3.72e-03 | **0** | 9.48e+00 | 6.99e-03 | **4.95e-04** | 9.54e+00 | 7.01e-03 | 8.35e-04 | 3.95e+00 | 3.41e-03 | 60 | 0 | 0 |
| Alpine02 ‡ | -1.10e+33 | -1.83e+43 | -1.68e+38 | -7.95e+28 | **-2.87e+40** | -6.67e+35 | -1.37e+32 | **-1.47e+42** | -1.48e+37 | 3.03e+32 | 4.70e+42 | 4.28e+37 | – | – | – |
| Brown ° | 0 | 6.19e-01 | 0 | 0 | 7.85e+00 | 0 | 0 | 9.29e+00 | 0 | 0 | 7.70e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 2.41e+04 | 0 | 0 | 1.42e+06 | 0 | 0 | 2.26e+06 | 0 | 0 | 2.70e+06 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 2.64e+08 | 0 | 0 | 1.06e+09 | 0 | 0 | 1.37e+09 | 0 | 0 | 1.16e+09 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.37e+01 | 0 | 1.17e+01 | 1.70e+01 | **0** | 1.49e+01 | 1.74e+01 | **9.64e-02** | 1.53e+01 | 2.25e+00 | 3.35e-01 | 2.64e+00 | 0 | 87 | 0 |
| Csendes ° | 0 | 1.64e-06 | 0 | 0 | 1.23e-05 | 0 | 0 | 1.70e-04 | 0 | 0 | 5.33e-04 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.13e-01 | 3.41e-01 | 4.02e-01 | 4.72e-01 | **3.55e-01** | 4.21e-01 | 4.81e-01 | **3.56e-01** | 4.53e-01 | 5.25e-02 | 6.37e-03 | 9.43e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.00e+01 | 1.90e+01 | 7.68e+00 | 1.90e+01 | 2.26e+01 | 1.27e+01 | 1.81e+01 | 2.19e+01 | 1.38e+01 | 4.43e+00 | 2.89e+00 | 4.22e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 3.23e+02 | 6.67e-01 | 6.67e-01 | 3.05e+03 | 6.67e-01 | 6.67e-01 | 5.16e+03 | 6.67e-01 | 6.56e-06 | 4.42e+03 | 1.48e-04 | 0 | 0 | 0 |
| DropWave ° | 3.81e-01 | 9.77e-01 | 3.81e-01 | 3.81e-01 | 9.84e-01 | 5.22e-01 | 4.18e-01 | 9.83e-01 | 4.66e-01 | 6.49e-02 | 2.09e-03 | 7.19e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -3.33e+04 | -5.69e+04 | -4.32e+04 | -1.44e+04 | **-5.18e+04** | -3.56e+04 | -1.89e+04 | **-5.21e+04** | -3.34e+04 | 8.35e+03 | 3.42e+03 | 9.00e+03 | – | – | – |
| Exponential ° | 0 | 5.20e-03 | 0 | 0 | 3.20e-02 | 0 | 0 | 4.71e-02 | 0 | 0 | 5.59e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 8.37e-01 | 0 | 0 | 1.19e+00 | 0 | 0 | 1.22e+00 | 1.08e-03 | 0 | 2.12e-01 | 4.18e-03 | 100 | 0 | 93 |
| Infinity ° | 0 | 1.64e-06 | 0 | 0 | 1.23e-05 | 0 | 0 | 1.70e-04 | 0 | 0 | 5.33e-04 | 0 | 100 | 0 | 100 |
| Levy03 | 1.94e+00 | 3.61e+00 | 1.72e+00 | 2.57e+00 | 1.12e+01 | 2.91e+00 | 2.70e+00 | 1.24e+01 | 2.88e+00 | 5.24e-01 | 6.15e+00 | 7.50e-01 | 0 | 0 | 0 |
| Mishra01 | 1.32e+16 | 0 | 3.75e+03 | 1.89e+21 | **0** | 7.48e+12 | 6.79e+23 | **0** | 2.51e+15 | 1.78e+24 | 0 | 6.49e+15 | 0 | 100 | 0 |
| Mishra02 | 2.22e+20 | 2.84e-07 | 3.27e+09 | 5.33e+22 | **2.84e-07** | 8.66e+13 | 2.03e+25 | **2.84e-07** | 2.29e+16 | 7.85e+25 | 0 | 8.30e+16 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.13e-07 | 9.37e-08 | 4.90e-08 | 4.49e-07 | 1.87e-07 | 3.53e-07 | 6.28e-07 | 2.78e-07 | 6.83e-07 | 7 | 40 | 27 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 6.46e+03 | 1.06e+04 | 0 | 1.16e+04 | 1.13e+04 | **5.37e+03** | 1.03e+04 | 1.13e+04 | **5.02e+03** | 1.99e+03 | 4.73e+02 | 3.94e+03 | 0 | 0 | 20 |
| Parsopoulos ‡ | 6.39e-11 | 3.75e-33 | 1.91e-12 | 2.45e-08 | **1.87e-32** | 1.06e-08 | 5.96e-06 | **3.75e-28** | 1.80e-05 | 1.75e-05 | 1.45e-27 | 4.25e-05 | – | – | – |
| Qing | 1.18e+05 | 2.45e+06 | 1.13e+05 | 1.45e+05 | 1.91e+07 | 1.43e+05 | 1.44e+05 | 4.31e+07 | 1.44e+05 | 1.70e+04 | 5.26e+07 | 1.85e+04 | 0 | 0 | 0 |
| Quartic † | 5.26e-03 | 1.66e+00 | 3.44e-03 | 1.03e-02 | 3.97e+00 | **5.48e-03** | 1.02e-02 | 3.98e+00 | **6.00e-03** | 2.90e-03 | 1.57e+00 | 2.17e-03 | 0 | 0 | 0 |
| Quintic | 1.12e+02 | 8.11e+01 | 1.36e+02 | 1.65e+02 | 3.00e+02 | 1.94e+02 | 1.59e+02 | 5.17e+02 | 1.95e+02 | 2.69e+01 | 5.37e+02 | 3.51e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.18e+04 | -5.52e+04 | -1.13e+04 | -9.47e+03 | **-5.35e+04** | -9.13e+03 | -9.67e+03 | **-5.31e+04** | -9.20e+03 | 9.71e+02 | 1.40e+03 | 8.46e+02 | – | – | – |
| Salomon ° | 3.00e-01 | 1.07e+01 | 4.00e-01 | 4.00e-01 | 1.52e+01 | 4.00e-01 | 4.20e-01 | 1.52e+01 | 4.40e-01 | 5.61e-02 | 3.20e+00 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.26e+19 | 0 | 0 | 1.96e+27 | 0 | 3.61e-08 | 4.43e+33 | 1.78e-05 | 1.37e-07 | 1.45e+34 | 6.90e-05 | 93 | 0 | 93 |
| YaoLiu04 ° | 1.91e+00 | 4.71e+00 | 4.76e-01 | 3.16e+00 | 5.23e+00 | **8.76e-01** | 3.28e+00 | 5.29e+00 | **1.02e+00** | 7.96e-01 | 4.07e-01 | 3.86e-01 | 0 | 0 | 0 |
| Zacharov ° | 2.46e+02 | 9.47e+02 | 4.13e+01 | 4.03e+02 | 1.24e+03 | **6.53e+01** | 3.95e+02 | 1.26e+03 | **7.16e+01** | 8.24e+01 | 2.08e+02 | 2.30e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.83e+00 | 0 | 1.13e+00 | 2.63e+00 | **0** | 1.47e+00 | 2.81e+00 | **4.06e-01** | 1.54e+00 | 7.79e-01 | 5.15e-01 | 2.93e-01 | 0 | 60 | 0 |

**Table A28. Unshifted mathematical functions, profile 1000 × 50.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 1.16e+00 | 0 | 0 | 8.58e-01 | 0 | 0 | 9.16e-01 | 0 | 100 | 47 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 6.49e-05 | 0 | 1.84e-04 | 2.59e-04 | 0 | 1.88e-04 | 4.74e-04 | 0 | 1.78e-04 | 47 | 100 | 7 |
| Alpine02 ‡ | -2.37e+04 | -2.37e+04 | -2.37e+04 | -1.41e+04 | -1.10e+04 | -2.37e+04 | -1.52e+04 | -1.36e+04 | -1.95e+04 | 7.81e+03 | 6.93e+03 | 5.35e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.50e-01 | 2.33e-01 | 2.05e-01 | 3.03e-01 | 3.28e-01 | 2.90e-01 | 3.06e-01 | 3.10e-01 | 2.85e-01 | 2.50e-02 | 3.65e-02 | 4.06e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 6.27e-01 | **1.57e-01** | 1.57e-01 | 5.64e-01 | **1.57e-01** | 2.56e-06 | 1.65e-01 | 0 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **4.44e-01** | 6.67e-01 | 1.35e-04 | 3.25e-01 | 2.36e-05 | 0 | 33 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 1.44e-01 | 6.38e-02 | 0 | 7.77e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -7.28e+03 | -7.49e+03 | -7.11e+03 | -5.76e+03 | -6.36e+03 | -6.23e+03 | -5.64e+03 | -6.47e+03 | -6.02e+03 | 8.62e+02 | 6.86e+02 | 8.23e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 4.92e-02 | 0 | 0 | 9.35e-02 | 1.53e-02 | 3.23e-02 | 9.84e-02 | 2.87e-02 | 5.75e-02 | 4.52e-02 | 3.42e-02 | 53 | 0 | 27 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.14e-02 | 0 | 4.50e-03 | – | – | – |
| Levy03 | 4.99e-06 | 0 | 4.61e-08 | 1.04e-05 | **0** | 8.21e-08 | 1.07e-05 | **0** | 8.33e-08 | 4.66e-06 | 0 | 3.05e-08 | 0 | 100 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.63e+02 | 0 | 5.98e+00 | 1.31e+04 | 4.05e+04 | 4.24e+02 | 1.03e+05 | 5.49e+05 | 2.29e+04 | 1.29e+05 | 9.65e+05 | 5.83e+04 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.85e-08 | 0 | 0 | 2.54e-08 | 5.40e-08 | 2.59e-08 | 3.32e-08 | 1.04e-07 | 6.40e-08 | 47 | 67 | 87 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| OddSquare ‡ | -7.41e-01 | -7.43e-01 | -7.42e-01 | -7.39e-01 | -2.86e-01 | -7.41e-01 | -7.38e-01 | -2.91e-01 | -7.27e-01 | 1.44e-03 | 2.03e-01 | 5.18e-02 | – | – | – |
| Parsopoulos ‡ | 1.35e-09 | 3.75e-33 | 9.05e-13 | 6.54e-07 | 3.37e-32 | 2.76e-09 | 1.91e-05 | 2.15e-05 | 2.79e-06 | 4.00e-05 | 8.32e-05 | 1.05e-05 | – | – | – |
| Qing | 1.04e-02 | 0 | 9.70e-05 | 7.42e-01 | **0** | 5.73e-01 | 1.04e+00 | **0** | 9.56e-01 | 1.32e+00 | 0 | 1.48e+00 | 0 | 100 | 0 |
| Quartic † | 1.06e-04 | 2.67e-04 | 4.22e-05 | 2.71e-04 | 1.23e-03 | 2.92e-04 | 2.80e-04 | 1.82e-03 | 3.13e-04 | 1.10e-04 | 2.63e-03 | 1.85e-04 | 0 | 0 | 0 |
| Quintic | 6.83e-02 | 0 | 4.23e-03 | 9.79e-02 | **0** | 8.25e-03 | 3.14e-01 | **0** | 1.15e-02 | 7.47e-01 | 0 | 9.05e-03 | 0 | 100 | 0 |
| Rana ‡ | -4.15e+03 | -4.29e+03 | -4.13e+03 | -3.66e+03 | **-4.21e+03** | -3.61e+03 | -3.56e+03 | **-4.22e+03** | -3.47e+03 | 3.92e+02 | 3.84e+01 | 4.71e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 2.00e-01 | 9.99e-02 | 9.99e-02 | 2.00e-01 | 9.99e-02 | 0 | 7.56e-02 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.99e-08 | 0 | 100 | 93 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.24e+00 | 0 | 1.03e+00 | 1.67e+00 | **0** | 1.31e+00 | 1.73e+00 | **6.67e-02** | 1.33e+00 | 4.07e-01 | 2.58e-01 | 2.13e-01 | 0 | 93 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.09e-08 | 0 | 0 | 87 | 100 | 100 |
| Ackley01 ° | 0 | 1.42e+00 | 0 | 0 | 2.32e+00 | 0 | 0 | 3.12e+00 | 0 | 0 | 1.58e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 0 | 3.59e-04 | 2.36e-04 | 0 | 6.06e-04 | 5.65e-04 | 0 | 6.71e-04 | 67 | 100 | 13 |
| Alpine02 ‡ | -4.24e+08 | -2.08e+08 | -4.37e+08 | -1.57e+08 | -2.77e+07 | -1.23e+08 | -1.68e+08 | -4.13e+07 | -1.51e+08 | 1.28e+08 | 5.07e+07 | 1.02e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 5.07e-02 | 0 | 8.62e-03 | 1.23e-01 | **0** | 1.22e-02 | 1.46e-01 | **0** | 2.35e-02 | 6.49e-02 | 0 | 2.71e-02 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 1.14e-07 | 0 | 0 | 1.77e-07 | 0 | 0 | 2.50e-07 | 0 | 100 | 27 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.31e-01 | 3.28e-01 | 2.83e-01 | 3.85e-01 | 3.44e-01 | 3.34e-01 | 3.81e-01 | 3.42e-01 | 3.44e-01 | 2.70e-02 | 5.74e-03 | 3.95e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 1.41e+00 | **1.57e-01** | 5.95e-01 | 1.64e+00 | **3.13e-01** | 1.21e-01 | 7.96e-01 | 2.29e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.78e-01** | 6.67e-01 | 1.49e-04 | 2.35e-01 | 1.17e-04 | 0 | 13 | 0 |
| DropWave ° | 6.38e-02 | 3.81e-01 | 6.38e-02 | 6.38e-02 | 5.22e-01 | 6.38e-02 | 6.38e-02 | 5.69e-01 | 8.38e-02 | 0 | 1.53e-01 | 5.30e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.09e+04 | -1.33e+04 | -1.22e+04 | -6.74e+03 | **-1.23e+04** | -9.87e+03 | -7.67e+03 | **-1.20e+04** | -9.51e+03 | 1.85e+03 | 8.93e+02 | 1.94e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 2.70e-02 | 0 | 2.03e-03 | 4.05e-02 | 7.82e-03 | 4.34e-03 | 5.05e-02 | 1.04e-02 | 80 | 27 | 53 |
| Infinity ° | 0 | 0 | 0 | 0 | 1.14e-07 | 0 | 0 | 1.77e-07 | 0 | 0 | 2.50e-07 | 0 | 100 | 27 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.27e+01 | -1.23e+01 | -1.23e+01 | -1.11e+01 | **-1.23e+01** | -1.23e+01 | -1.04e+01 | **-1.23e+01** | -1.16e+01 | 2.01e+00 | 2.73e-15 | 1.29e+00 | – | – | – |
| Levy03 | 3.12e-05 | 0 | 3.60e-07 | 6.60e-05 | 0 | 6.32e-07 | 7.28e-05 | 6.04e-02 | 4.17e-03 | 2.73e-05 | 2.34e-01 | 1.62e-02 | 0 | 93 | 0 |
| Mishra01 | 0 | 0 | 7.59e-03 | 1.13e-01 | **0** | 1.29e-02 | 1.19e-01 | **0** | 1.30e-02 | 6.25e-02 | 0 | 5.16e-03 | 7 | 100 | 0 |
| Mishra02 | 4.53e-08 | 4.53e-08 | 5.31e-03 | 1.48e-01 | **4.53e-08** | 1.62e-02 | 2.48e-01 | **4.53e-08** | 1.01e-01 | 4.26e-01 | 0 | 3.24e-01 | 0 | 0 | 0 |
| Mishra07 ‡ | 1.23e+26 | 2.39e+26 | 3.50e+23 | 3.26e+27 | 9.68e+28 | 1.41e+26 | 1.40e+28 | 6.34e+29 | 1.40e+27 | 2.01e+28 | 9.02e+29 | 2.45e+27 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 3.12e-08 | 0 | 0 | 1.40e-07 | 5.87e-08 | 4.35e-08 | 2.62e-07 | 1.14e-07 | 7.99e-08 | 20 | 53 | 53 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.95e+02 | 0 | 0 | 6.30e+02 | 0 | 100 | 80 | 100 |
| OddSquare ‡ | -7.34e-01 | -2.41e-03 | -5.38e-01 | -3.90e-01 | -5.59e-10 | -3.90e-01 | -4.26e-01 | -1.61e-04 | -3.25e-01 | 1.25e-01 | 6.23e-04 | 1.11e-01 | – | – | – |
| Parsopoulos ‡ | 4.67e-10 | 3.75e-33 | 1.48e-11 | 1.84e-06 | 1.87e-32 | 4.99e-09 | 2.68e-05 | 1.18e-06 | 1.61e-05 | 5.21e-05 | 4.27e-06 | 4.27e-05 | – | – | – |
| Qing | 7.05e+00 | 0 | 3.84e+00 | 3.87e+01 | **0** | 2.59e+01 | 4.24e+01 | **0** | 3.23e+01 | 2.56e+01 | 0 | 2.09e+01 | 0 | 100 | 0 |
| Quartic † | 1.71e-04 | 6.25e-03 | 2.66e-04 | 6.33e-04 | 9.85e-03 | 6.10e-04 | 5.95e-04 | 1.28e-02 | 5.64e-04 | 2.10e-04 | 6.33e-03 | 1.83e-04 | 0 | 0 | 0 |
| Quintic | 2.75e-01 | 0 | 2.85e-02 | 5.96e-01 | **0** | 4.16e-02 | 7.52e-01 | **0** | 4.51e-02 | 4.23e-01 | 0 | 1.44e-02 | 0 | 100 | 0 |
| Rana ‡ | -6.11e+03 | -8.98e+03 | -6.45e+03 | -4.43e+03 | **-8.83e+03** | -4.85e+03 | -4.63e+03 | **-8.84e+03** | -4.86e+03 | 5.98e+02 | 5.52e+01 | 8.13e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 3.00e-01 | 9.99e-02 | 9.99e-02 | 6.00e-01 | 9.99e-02 | 1.07e-01 | 7.60e-01 | 1.47e-01 | 2.58e-02 | 3.94e-01 | 5.16e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.42e-05 | 0 | 0 | 2.90e-02 | 0 | 0 | 3.16e-01 | 0 | 0 | 8.03e-01 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 7.39e-03 | 0 | 0 | 8.68e-02 | 0 | 0 | 1.13e-01 | 0 | 0 | 1.15e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 1.83e-07 | 0 | 0 | 1.88e+00 | 0 | 0 | 7.28e+00 | 0 | 100 | 20 | 100 |
| ZeroSum ° | 1.24e+00 | 0 | 1.05e+00 | 1.75e+00 | **0** | 1.32e+00 | 1.82e+00 | **1.33e-01** | 1.36e+00 | 4.25e-01 | 3.52e-01 | 2.46e-01 | 0 | 87 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 1.68e-08 | 0 | 0 | 3.80e-08 | 0 | 0 | 3.84e-08 | 0 | 0 | 1.74e-08 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 0 | 3.09e+00 | 0 | 0 | 5.84e+00 | 0 | 0 | 6.48e+00 | 0 | 0 | 2.35e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 6.24e-05 | 0 | 4.81e-05 | 5.79e-04 | 0 | 7.50e-04 | 1.34e-03 | 0 | 1.16e-03 | 40 | 100 | 27 |
| Alpine02 ‡ | -3.10e+12 | -6.37e+11 | -1.37e+12 | -7.94e+10 | -6.54e+10 | -2.97e+11 | -3.83e+11 | -1.23e+11 | -4.22e+11 | 8.03e+11 | 1.72e+11 | 4.38e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 4.02e-01 | 0 | 2.78e-02 | 5.85e-01 | **0** | 1.06e-01 | 6.05e-01 | **0** | 2.13e-01 | 2.24e-01 | 0 | 2.47e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 4.32e-08 | 0 | 0 | 2.50e-07 | 0 | 0 | 4.20e-07 | 0 | 0 | 3.66e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.72e-01 | 3.38e-01 | 3.24e-01 | 4.19e-01 | 3.49e-01 | 3.71e-01 | 4.25e-01 | 3.46e-01 | 3.90e-01 | 4.42e-02 | 5.27e-03 | 6.35e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 1.41e+00 | 6.27e-01 | 6.27e-01 | 3.92e+00 | **6.27e-01** | 9.22e-01 | 3.42e+00 | **6.27e-01** | 3.80e-01 | 1.13e+00 | 1.95e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 2.82e-06 | 1.81e-06 | 2.66e-06 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 6.31e-01 | 6.38e-02 | 2.14e-01 | 8.14e-01 | 2.14e-01 | 1.44e-01 | 7.92e-01 | 1.54e-01 | 7.77e-02 | 9.09e-02 | 7.63e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.47e+04 | -1.93e+04 | -1.68e+04 | -9.96e+03 | **-1.69e+04** | -1.34e+04 | -1.04e+04 | **-1.68e+04** | -1.32e+04 | 2.65e+03 | 1.82e+03 | 2.34e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 4.65e-02 | 0 | 2.70e-03 | 6.01e-02 | 1.70e-03 | 6.26e-03 | 7.63e-02 | 3.53e-03 | 80 | 13 | 80 |
| Infinity ° | 0 | 4.32e-08 | 0 | 0 | 2.50e-07 | 0 | 0 | 4.20e-07 | 0 | 0 | 3.66e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.43e+08 | 0 | 0 | 4.27e+08 | 0 | 100 | 80 | 100 |
| LennardJones ‡ | -2.61e+01 | -2.84e+01 | -2.71e+01 | -1.96e+01 | -2.64e+01 | -2.43e+01 | -1.93e+01 | -2.61e+01 | -2.31e+01 | 4.73e+00 | 2.53e+00 | 3.88e+00 | – | – | – |
| Levy03 | 1.66e-04 | 0 | 1.93e-06 | 5.11e-04 | 0 | 4.79e-06 | 2.52e-02 | 6.04e-02 | 3.90e-02 | 3.07e-02 | 2.34e-01 | 5.51e-02 | 0 | 93 | 0 |
| Mishra01 | 3.02e-01 | 0 | 3.58e-02 | 6.32e-01 | **0** | 5.49e-02 | 1.26e+00 | **0** | 5.65e-01 | 2.47e+00 | 0 | 1.88e+00 | 0 | 100 | 0 |
| Mishra02 | 5.35e-01 | 6.92e-08 | 3.92e-02 | 7.17e-01 | **6.92e-08** | 9.80e-02 | 1.86e+00 | **6.92e-08** | 2.49e+00 | 2.67e+00 | 0 | 4.96e+00 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 2.24e+61 | 1.21e+49 | 2.82e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 6.40e-08 | 1.57e-08 | 0 | 2.00e-07 | 1.42e-07 | 3.46e-07 | 3.27e-07 | 2.52e-07 | 6.99e-07 | 27 | 47 | 60 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 1.87e+02 | 1.65e+02 | 0 | 7.25e+02 | 3.95e+02 | 0 | 93 | 80 | 100 |
| Parsopoulos ‡ | 1.25e-09 | 3.75e-33 | 2.95e-11 | 8.59e-08 | 1.87e-32 | 2.80e-09 | 1.26e-05 | 5.54e-09 | 5.97e-08 | 3.23e-05 | 2.15e-08 | 1.97e-07 | – | – | – |
| Qing | 5.00e+01 | 0 | 1.66e+01 | 2.17e+02 | **0** | 2.46e+02 | 2.72e+02 | **0** | 2.18e+02 | 1.24e+02 | 0 | 1.08e+02 | 0 | 100 | 0 |
| Quartic † | 4.30e-04 | 1.05e-02 | 4.44e-04 | 6.93e-04 | 4.55e-02 | 9.87e-04 | 9.63e-04 | 6.13e-02 | 1.11e-03 | 6.00e-04 | 5.99e-02 | 5.06e-04 | 0 | 0 | 0 |
| Quintic | 1.03e+00 | 0 | 1.10e-01 | 2.26e+00 | **0** | 4.23e+00 | 3.55e+00 | **0** | 4.28e+00 | 2.90e+00 | 0 | 3.68e+00 | 0 | 100 | 0 |
| Rana ‡ | -6.01e+03 | -1.36e+04 | -8.72e+03 | -5.40e+03 | **-1.35e+04** | -5.95e+03 | -5.33e+03 | **-1.35e+04** | -6.29e+03 | 4.17e+02 | 2.86e+01 | 1.40e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 1.00e+00 | 9.99e-02 | 2.00e-01 | 1.90e+00 | 2.00e-01 | 1.80e-01 | 1.88e+00 | 1.87e-01 | 4.14e-02 | 7.15e-01 | 3.52e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 9.96e-02 | 0 | 0 | 3.08e+00 | 0 | 0 | 6.01e+01 | 0 | 0 | 1.80e+02 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 8.71e-01 | 0 | 0 | 1.40e+00 | 0 | 0 | 1.50e+00 | 0 | 0 | 4.75e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 3.82e-01 | 0 | 0 | 5.61e+00 | 0 | 0 | 1.40e+01 | 0 | 0 | 1.59e+01 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.19e+00 | 0 | 1.12e+00 | 1.92e+00 | **0** | 1.40e+00 | 1.93e+00 | **6.67e-02** | 1.46e+00 | 5.22e-01 | 2.58e-01 | 2.27e-01 | 0 | 93 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 4.69e-07 | 0 | 0 | 9.59e-07 | 0 | 0 | 1.15e-06 | 0 | 0 | 6.54e-07 | 1.08e-08 | 0 | 0 | 93 | 100 |
| Ackley01 ° | 0 | 4.06e+00 | 0 | 0 | 1.21e+01 | 0 | 0 | 1.16e+01 | 0 | 0 | 3.13e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 1.07e-06 | 0 | 0 | 1.86e-05 | 1.75e-03 | 3.64e-04 | 4.01e-05 | 1.72e-03 | 5.43e-04 | 6.15e-05 | 1.59e-03 | 53 | 0 | 13 |
| Alpine02 ‡ | -2.27e+18 | -1.80e+18 | -7.69e+18 | -2.14e+12 | -1.40e+17 | -2.10e+17 | -1.58e+17 | -3.39e+17 | -1.53e+18 | 5.85e+17 | 4.77e+17 | 2.36e+18 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 2.79e-07 | 0 | 0 | 3.82e-05 | 0 | 0 | 1.19e-02 | 0 | 0 | 3.07e-02 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.38e+00 | 0 | 2.96e-01 | 2.19e+00 | **0** | 1.05e+00 | 2.29e+00 | **0** | 1.28e+00 | 6.56e-01 | 0 | 8.71e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.69e-07 | 0 | 0 | 8.94e-07 | 0 | 0 | 9.87e-07 | 0 | 0 | 6.84e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.91e-01 | 3.41e-01 | 3.42e-01 | 4.89e-01 | **3.54e-01** | 3.81e-01 | 4.88e-01 | **3.54e-01** | 3.95e-01 | 7.53e-02 | 5.44e-03 | 4.75e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 5.64e+00 | 1.41e+00 | 2.51e+00 | 7.68e+00 | 1.41e+00 | 2.69e+00 | 7.45e+00 | 2.17e+00 | 1.73e+00 | 1.38e+00 | 1.31e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.38e-01 | 6.67e-01 | 6.67e-01 | 8.81e-01 | 6.67e-01 | 6.67e-01 | 2.90e+00 | 6.67e-01 | 7.17e-06 | 3.05e+00 | 4.85e-06 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 8.92e-01 | 2.14e-01 | 2.14e-01 | 9.39e-01 | 2.14e-01 | 2.04e-01 | 9.35e-01 | 2.25e-01 | 3.89e-02 | 2.13e-02 | 4.29e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.07e+04 | -2.83e+04 | -2.37e+04 | -9.89e+03 | **-2.49e+04** | -1.96e+04 | -1.17e+04 | **-2.45e+04** | -1.84e+04 | 4.17e+03 | 2.95e+03 | 4.75e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 5.65e-02 | 0 | 0 | 9.08e-02 | 2.28e-03 | 0 | 1.28e-01 | 6.12e-03 | 100 | 20 | 87 |
| Infinity ° | 0 | 1.69e-07 | 0 | 0 | 8.94e-07 | 0 | 0 | 9.87e-07 | 0 | 0 | 6.84e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.33e+04 | 0 | 0 | 5.11e+04 | 0 | 100 | 53 | 100 |
| LennardJones ‡ | -3.91e+01 | -4.64e+01 | -4.47e+01 | -2.46e+01 | -3.81e+01 | -3.86e+01 | -2.48e+01 | -3.85e+01 | -3.92e+01 | 9.73e+00 | 4.41e+00 | 3.59e+00 | – | – | – |
| Levy03 | 2.23e-02 | 0 | 5.95e-02 | 1.93e-01 | **0** | 2.84e-01 | 1.99e-01 | **0** | 2.99e-01 | 1.25e-01 | 0 | 1.69e-01 | 0 | 93 | 0 |
| Mishra01 | 5.66e+00 | 0 | 2.24e-01 | 1.14e+01 | **0** | 8.93e-01 | 3.68e+01 | **0** | 2.84e+01 | 6.49e+01 | 0 | 9.87e+01 | 0 | 100 | 0 |
| Mishra02 | 4.19e+00 | 1.17e-07 | 2.32e-01 | 1.45e+01 | **1.17e-07** | 8.62e+00 | 2.07e+02 | **1.17e-07** | 8.43e+00 | 4.25e+02 | 0 | 8.56e+00 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 2.50e-07 | 9.68e-08 | 7.15e-08 | 7.72e-07 | 3.70e-07 | 7.03e-07 | 1.99e-06 | 8.96e-07 | 1.65e-06 | 7 | 13 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 5.45e+02 | 0 | 0 | 1.45e+03 | 0 | 1.47e+03 | 2.16e+03 | 6.35e+02 | 2.16e+03 | 1.50e+03 | 1.67e+03 | 67 | 0 | 87 |
| Parsopoulos ‡ | 7.85e-10 | 3.75e-33 | 2.28e-11 | 3.50e-06 | 1.87e-32 | 7.58e-09 | 3.56e-05 | 1.12e-05 | 2.48e-05 | 4.65e-05 | 3.06e-05 | 5.26e-05 | – | – | – |
| Qing | 1.54e+03 | 2.37e-08 | 9.31e+02 | 2.74e+03 | **4.37e-06** | 4.14e+03 | 2.95e+03 | **3.56e-03** | 4.03e+03 | 9.22e+02 | 1.19e-02 | 1.81e+03 | 0 | 0 | 0 |
| Quartic † | 1.13e-03 | 8.87e-02 | 4.80e-04 | 1.82e-03 | 2.34e-01 | 1.62e-03 | 2.17e-03 | 2.93e-01 | 1.70e-03 | 1.01e-03 | 2.12e-01 | 5.43e-04 | 0 | 0 | 0 |
| Quintic | 7.88e+00 | 6.00e-07 | 1.15e+01 | 1.71e+01 | **2.79e-04** | 1.55e+01 | 1.85e+01 | **6.70e-01** | 1.73e+01 | 7.68e+00 | 2.59e+00 | 5.39e+00 | 0 | 0 | 0 |
| Rana ‡ | -7.29e+03 | -2.28e+04 | -1.12e+04 | -6.43e+03 | **-2.27e+04** | -6.22e+03 | -6.36e+03 | **-2.25e+04** | -6.61e+03 | 5.03e+02 | 3.85e+02 | 1.48e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 2.90e+00 | 2.00e-01 | 2.00e-01 | 5.70e+00 | 3.00e-01 | 2.07e-01 | 5.83e+00 | 2.53e-01 | 2.58e-02 | 1.73e+00 | 5.16e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.01e+02 | 0 | 0 | 2.67e+05 | 0 | 0 | 9.41e+06 | 0 | 0 | 1.87e+07 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 2.70e+00 | 0 | 0 | 3.57e+00 | 4.19e-08 | 3.90e-07 | 3.51e+00 | 9.62e-08 | 1.41e-06 | 3.90e-01 | 1.47e-07 | 60 | 0 | 20 |
| Zacharov ° | 3.46e-05 | 1.42e+02 | 1.65e-08 | 1.28e-03 | 2.48e+02 | **1.34e-07** | 7.15e-03 | 2.35e+02 | **1.96e-07** | 1.44e-02 | 5.88e+01 | 1.75e-07 | 0 | 0 | 0 |
| ZeroSum ° | 1.18e+00 | 0 | 1.05e+00 | 1.98e+00 | **0** | 1.59e+00 | 2.10e+00 | **0** | 1.58e+00 | 5.92e-01 | 0 | 2.99e-01 | 0 | 100 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 1.30e-06 | 0 | 0 | 7.98e-06 | 0 | 0 | 8.85e-06 | 2.02e-06 | 0 | 6.49e-06 | 7.24e-06 | 0 | 0 | 87 | 100 |
| Ackley01 ° | 0 | 1.34e+01 | 0 | 0 | 1.55e+01 | 0 | 0 | 1.55e+01 | 0 | 0 | 1.09e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 8.34e-03 | 0 | **0** | 4.44e-01 | 9.96e-04 | **9.47e-05** | 1.20e+00 | 1.52e-03 | 3.28e-04 | 1.85e+00 | 1.93e-03 | 87 | 0 | 27 |
| Alpine02 ‡ | -2.08e+25 | -1.19e+30 | -2.26e+28 | -5.55e+19 | -1.26e+27 | -1.66e+26 | -2.39e+24 | -8.81e+28 | -2.46e+27 | 6.24e+24 | 3.06e+29 | 5.93e+27 | – | – | – |
| Brown ° | 0 | 1.62e-05 | 0 | 0 | 3.76e-04 | 0 | 0 | 1.24e-03 | 0 | 0 | 2.18e-03 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 2.87e-07 | 0 | 0 | 1.55e-02 | 0 | 0 | 3.78e+03 | 0 | 0 | 1.04e+04 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 3.40e+04 | 0 | 0 | 6.34e+05 | 0 | 0 | 6.24e+07 | 0 | 0 | 1.61e+08 | 0 | 100 | 0 | 100 |
| CosineMixture | 4.22e+00 | 0 | 2.58e+00 | 6.64e+00 | **0** | 5.94e+00 | 6.84e+00 | **0** | 5.92e+00 | 1.48e+00 | 0 | 1.85e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.15e-07 | 0 | 0 | 1.71e-06 | 0 | 0 | 1.48e-06 | 0 | 0 | 7.90e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.15e-01 | 3.36e-01 | 3.73e-01 | 4.66e-01 | **3.52e-01** | 4.04e-01 | 4.73e-01 | **3.49e-01** | 4.13e-01 | 3.83e-02 | 8.57e-03 | 4.60e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 3.92e+00 | 1.00e+01 | 5.64e+00 | 7.68e+00 | 1.57e+01 | 7.68e+00 | 8.80e+00 | 1.45e+01 | 7.92e+00 | 2.76e+00 | 2.19e+00 | 1.76e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.10e+01 | 6.67e-01 | 6.67e-01 | 3.64e+01 | 6.67e-01 | 6.67e-01 | 6.84e+01 | 6.67e-01 | 1.24e-05 | 7.21e+01 | 2.35e-05 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.65e-01 | 2.14e-01 | 2.14e-01 | 9.75e-01 | 3.81e-01 | 2.70e-01 | 9.75e-01 | 3.36e-01 | 8.11e-02 | 5.63e-03 | 7.61e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.53e+04 | -4.26e+04 | -3.19e+04 | -1.21e+04 | **-3.77e+04** | -2.53e+04 | -1.36e+04 | **-3.72e+04** | -2.22e+04 | 4.16e+03 | 3.26e+03 | 8.22e+03 | – | – | – |
| Exponential ° | 0 | 5.78e-08 | 0 | 0 | 1.47e-06 | 0 | 0 | 4.94e-05 | 0 | 0 | 1.33e-04 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 2.47e-05 | 0 | 0 | 2.58e-01 | 0 | 1.24e-03 | 2.90e-01 | 2.21e-03 | 4.82e-03 | 2.67e-01 | 4.58e-03 | 93 | 0 | 80 |
| Infinity ° | 0 | 1.15e-07 | 0 | 0 | 1.71e-06 | 0 | 0 | 1.48e-06 | 0 | 0 | 7.90e-07 | 0 | 100 | 0 | 100 |
| Levy03 | 6.82e-01 | 4.51e-06 | 6.84e-01 | 9.88e-01 | 2.30e-03 | 1.01e+00 | 1.14e+00 | 6.75e-01 | 1.09e+00 | 4.26e-01 | 1.52e+00 | 2.88e-01 | 0 | 0 | 0 |
| Mishra01 | 8.07e+05 | 0 | 2.96e+02 | 3.45e+07 | **0** | 7.34e+03 | 9.97e+08 | **0** | 1.74e+06 | 2.25e+09 | 0 | 4.56e+06 | 0 | 100 | 0 |
| Mishra02 | 7.10e+03 | 1.89e-07 | 2.10e+01 | 5.81e+07 | **1.89e-07** | 1.27e+04 | 1.83e+10 | **1.89e-07** | 8.47e+06 | 4.76e+10 | 0 | 3.24e+07 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 6.88e-08 | 0 | 4.12e-08 | 5.35e-07 | 9.76e-08 | 2.36e-07 | 1.26e-06 | 1.49e-07 | 4.69e-07 | 20 | 53 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 3.39e+03 | 0 | 0 | 6.20e+03 | 0 | 1.62e+03 | 5.83e+03 | 1.03e+03 | 2.91e+03 | 1.38e+03 | 2.71e+03 | 73 | 0 | 87 |
| Parsopoulos ‡ | 1.61e-09 | 3.75e-33 | 6.86e-12 | 8.34e-07 | 1.87e-32 | 6.72e-09 | 3.06e-05 | 2.69e-06 | 2.41e-06 | 5.51e-05 | 1.04e-05 | 9.28e-06 | – | – | – |
| Qing | 1.82e+04 | 1.25e+01 | 1.56e+04 | 2.73e+04 | 6.77e+02 | 2.95e+04 | 2.71e+04 | 5.60e+04 | 3.00e+04 | 5.84e+03 | 1.96e+05 | 8.69e+03 | 0 | 0 | 0 |
| Quartic † | 1.99e-03 | 6.21e-01 | 2.21e-03 | 3.64e-03 | 1.78e+00 | 3.33e-03 | 4.47e-03 | 2.88e+00 | 3.27e-03 | 1.85e-03 | 2.64e+00 | 8.56e-04 | 0 | 0 | 0 |
| Quintic | 3.51e+01 | 6.52e-01 | 6.46e+01 | 6.15e+01 | **7.34e+00** | 7.89e+01 | 6.15e+01 | **1.81e+01** | 8.50e+01 | 1.67e+01 | 2.58e+01 | 1.80e+01 | 0 | 0 | 0 |
| Rana ‡ | -8.69e+03 | -3.67e+04 | -1.86e+04 | -8.12e+03 | **-3.64e+04** | -7.16e+03 | -7.95e+03 | **-3.62e+04** | -8.01e+03 | 4.52e+02 | 5.52e+02 | 2.96e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 7.90e+00 | 3.00e-01 | 3.00e-01 | 1.15e+01 | 3.00e-01 | 2.67e-01 | 1.15e+01 | 3.33e-01 | 4.88e-02 | 2.27e+00 | 4.88e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.48e+12 | 0 | 0 | 1.30e+16 | 0 | 0 | 1.59e+24 | 0 | 0 | 6.14e+24 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 5.47e-02 | 3.94e+00 | 2.78e-04 | 2.83e-01 | 4.79e+00 | **4.74e-03** | 3.37e-01 | 4.73e+00 | **8.33e-03** | 2.30e-01 | 4.02e-01 | 8.82e-03 | 0 | 0 | 0 |
| Zacharov ° | 9.70e+00 | 4.24e+02 | 3.95e-02 | 2.83e+01 | 7.26e+02 | **1.30e-01** | 2.80e+01 | 7.53e+02 | **2.02e-01** | 1.07e+01 | 1.59e+02 | 1.87e-01 | 0 | 0 | 0 |
| ZeroSum ° | 1.50e+00 | 0 | 1.17e+00 | 2.13e+00 | **0** | 1.59e+00 | 2.38e+00 | **6.67e-02** | 1.67e+00 | 7.15e-01 | 2.58e-01 | 3.47e-01 | 0 | 93 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 1.38e-05 | 1.07e-07 | 0 | 2.74e-05 | 1.01e-05 | **0** | 3.60e-05 | 1.59e-05 | **0** | 2.55e-05 | 1.78e-05 | 0 | 0 | 0 | 100 |
| Ackley01 ° | 0 | 1.56e+01 | 0 | 0 | 1.73e+01 | 0 | 0 | 1.73e+01 | 0 | 0 | 6.25e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 2.18e+00 | 1.40e-04 | **0** | 5.07e+00 | 1.53e-03 | **1.15e-04** | 5.43e+00 | 1.80e-03 | 3.77e-04 | 2.35e+00 | 1.38e-03 | 87 | 0 | 0 |
| Alpine02 ‡ | -6.18e+34 | -5.84e+41 | -2.54e+39 | -2.80e+28 | **-3.83e+39** | -1.99e+35 | -4.16e+33 | **-7.39e+40** | -1.90e+38 | 1.59e+34 | 1.55e+41 | 6.50e+38 | – | – | – |
| Brown ° | 0 | 3.68e-01 | 0 | 0 | 3.67e+00 | 0 | 0 | 6.25e+00 | 0 | 0 | 6.57e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 5.23e+03 | 0 | 0 | 5.16e+05 | 0 | 0 | 6.15e+06 | 0 | 0 | 2.20e+07 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 6.66e+07 | 0 | 0 | 1.00e+09 | 0 | 0 | 1.60e+09 | 0 | 0 | 1.66e+09 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.40e+01 | 0 | 1.29e+01 | 1.80e+01 | **0** | 1.60e+01 | 1.89e+01 | **0** | 1.58e+01 | 3.37e+00 | 0 | 1.94e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.70e-06 | 0 | 0 | 5.26e-06 | 0 | 0 | 2.32e-05 | 0 | 0 | 4.39e-05 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.37e-01 | 3.38e-01 | 3.83e-01 | 4.82e-01 | **3.55e-01** | 4.32e-01 | 4.86e-01 | **3.58e-01** | 4.24e-01 | 2.93e-02 | 1.25e-02 | 2.52e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e+01 | 1.90e+01 | 1.00e+01 | 1.90e+01 | 2.26e+01 | 1.57e+01 | 2.03e+01 | 2.21e+01 | 1.69e+01 | 3.50e+00 | 2.38e+00 | 3.54e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.96e+02 | 6.67e-01 | 6.67e-01 | 1.54e+03 | 6.67e-01 | 6.67e-01 | 3.25e+03 | 6.67e-01 | 8.51e-06 | 6.03e+03 | 1.27e-05 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.84e-01 | 3.81e-01 | 3.81e-01 | 9.87e-01 | 3.81e-01 | 3.57e-01 | 9.87e-01 | 4.09e-01 | 8.22e-02 | 1.46e-03 | 5.87e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -3.23e+04 | -5.79e+04 | -4.43e+04 | -1.58e+04 | **-5.19e+04** | -3.52e+04 | -2.04e+04 | **-5.14e+04** | -3.41e+04 | 7.71e+03 | 4.64e+03 | 9.05e+03 | – | – | – |
| Exponential ° | 0 | 9.30e-04 | 0 | 0 | 2.68e-02 | 0 | 0 | 3.82e-02 | 0 | 0 | 3.88e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 6.66e-01 | 0 | 0 | 1.13e+00 | 0 | 1.67e-03 | 1.19e+00 | 1.58e-03 | 6.48e-03 | 3.52e-01 | 6.14e-03 | 93 | 0 | 93 |
| Infinity ° | 0 | 1.70e-06 | 0 | 0 | 5.26e-06 | 0 | 0 | 2.32e-05 | 0 | 0 | 4.39e-05 | 0 | 100 | 0 | 100 |
| Levy03 | 2.24e+00 | 3.00e+00 | 2.67e+00 | 3.39e+00 | 7.44e+00 | 3.41e+00 | 3.38e+00 | 8.48e+00 | 3.60e+00 | 7.82e-01 | 4.35e+00 | 8.07e-01 | 0 | 0 | 0 |
| Mishra01 | 1.91e+20 | 0 | 9.44e+08 | 1.64e+24 | **0** | 5.19e+14 | 2.14e+30 | **0** | 5.69e+20 | 8.27e+30 | 0 | 2.20e+21 | 0 | 100 | 0 |
| Mishra02 | 2.99e+20 | 2.84e-07 | 1.11e+09 | 6.63e+24 | **2.84e-07** | 2.76e+15 | 1.18e+30 | **4.67e-01** | 2.30e+22 | 4.57e+30 | 1.81e+00 | 8.90e+22 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.82e-07 | 0 | 6.94e-08 | 1.04e-06 | 1.36e-07 | 2.33e-07 | 1.64e-06 | 2.17e-07 | 3.71e-07 | 13 | 60 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 7.95e+03 | 0 | 4.38e+03 | 1.02e+04 | 0 | 4.20e+03 | 9.93e+03 | 7.71e+02 | 4.18e+03 | 1.01e+03 | 2.99e+03 | 33 | 0 | 93 |
| Parsopoulos ‡ | 8.48e-10 | 3.75e-33 | 4.63e-12 | 1.47e-07 | 1.87e-32 | 2.10e-09 | 9.18e-06 | 1.87e-32 | 3.84e-05 | 1.95e-05 | 1.70e-32 | 1.20e-04 | – | – | – |
| Qing | 1.05e+05 | 3.23e+05 | 1.14e+05 | 1.64e+05 | 2.25e+07 | 1.66e+05 | 1.57e+05 | 7.38e+07 | 1.68e+05 | 2.74e+04 | 8.63e+07 | 2.84e+04 | 0 | 0 | 0 |
| Quartic † | 3.98e-03 | 2.41e+00 | 3.40e-03 | 1.00e-02 | 6.30e+00 | **5.01e-03** | 9.86e-03 | 8.00e+00 | **5.28e-03** | 2.77e-03 | 4.48e+00 | 1.43e-03 | 0 | 0 | 0 |
| Quintic | 1.33e+02 | 3.67e+01 | 1.18e+02 | 1.64e+02 | 1.04e+02 | 1.88e+02 | 1.64e+02 | 2.55e+02 | 2.05e+02 | 1.81e+01 | 3.14e+02 | 4.99e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.02e+04 | -5.38e+04 | -2.45e+04 | -9.46e+03 | **-5.19e+04** | -1.01e+04 | -9.33e+03 | **-5.18e+04** | -1.30e+04 | 5.93e+02 | 1.50e+03 | 6.09e+03 | – | – | – |
| Salomon ° | 3.00e-01 | 1.47e+01 | 3.00e-01 | 3.00e-01 | 1.77e+01 | 4.00e-01 | 3.33e-01 | 1.85e+01 | 3.80e-01 | 4.88e-02 | 2.73e+00 | 5.61e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.30e+27 | 0 | 0 | 2.34e+30 | 0 | 0 | 3.96e+37 | 0 | 0 | 1.53e+38 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 9.34e-01 | 4.89e+00 | 2.59e-01 | 2.73e+00 | 5.67e+00 | **5.89e-01** | 2.76e+00 | 5.63e+00 | **6.71e-01** | 9.19e-01 | 4.09e-01 | 3.37e-01 | 0 | 0 | 0 |
| Zacharov ° | 1.79e+02 | 1.28e+03 | 1.43e+01 | 2.66e+02 | 1.55e+03 | **2.63e+01** | 2.82e+02 | 1.61e+03 | **2.89e+01** | 8.48e+01 | 2.44e+02 | 1.37e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.31e+00 | 0 | 1.15e+00 | 2.24e+00 | **0** | 1.50e+00 | 2.40e+00 | **0** | 1.69e+00 | 8.35e-01 | 0 | 4.31e-01 | 0 | 100 | 0 |

**Table A29. Unshifted mathematical functions, profile 2000 × 25.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 0 | 0 | 0 | 1.16e+00 | 0 | 0 | 1.82e+00 | 0 | 0 | 1.82e+00 | 0 | 100 | 33 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 9.02e-06 | 0 | 1.29e-05 | 5.76e-05 | 0 | 1.49e-04 | 1.07e-04 | 0 | 2.56e-04 | 33 | 100 | 27 |
| Alpine02 ‡ | -2.37e+04 | -1.43e+04 | -2.37e+04 | -1.86e+04 | -8.65e+03 | -1.87e+04 | -1.70e+04 | -8.43e+03 | -1.63e+04 | 6.29e+03 | 4.23e+03 | 7.86e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 87 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.28e-01 | 2.26e-01 | 2.01e-01 | 3.07e-01 | 3.28e-01 | 2.74e-01 | 3.00e-01 | 3.10e-01 | 2.77e-01 | 3.16e-02 | 3.08e-02 | 3.88e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 1.57e-01 | 6.58e-01 | 1.57e-01 | 6.09e-06 | 4.40e-01 | 0 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.33e-01** | 6.67e-01 | 3.48e-07 | 2.76e-01 | 6.14e-05 | 0 | 20 | 0 |
| DropWave ° | 6.38e-02 | 6.38e-02 | 6.38e-02 | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 2.81e-01 | 6.38e-02 | 0 | 2.16e-01 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -6.84e+03 | -7.24e+03 | -7.13e+03 | -6.01e+03 | -6.26e+03 | -5.79e+03 | -5.82e+03 | -6.34e+03 | -5.87e+03 | 8.67e+02 | 5.43e+02 | 8.40e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 7.40e-03 | 0 | 0 | 7.38e-02 | 2.50e-02 | 2.53e-02 | 8.56e-02 | 2.71e-02 | 4.99e-02 | 5.68e-02 | 2.78e-02 | 60 | 0 | 27 |
| Infinity ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 87 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.40e-02 | 0 | 2.40e-03 | – | – | – |
| Levy03 | 6.68e-07 | 0 | 1.49e-08 | 7.21e-06 | 0 | 4.40e-08 | 7.42e-06 | 6.04e-02 | 4.39e-08 | 4.23e-06 | 2.34e-01 | 2.65e-08 | 0 | 93 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 2.85e+00 | 0 | 9.68e-03 | 8.12e+03 | 7.10e+04 | 2.94e+02 | 3.55e+04 | 1.43e+06 | 6.50e+03 | 4.76e+04 | 3.13e+06 | 1.46e+04 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 0 | 0 | 0 | 3.31e-08 | 1.75e-08 | 1.67e-08 | 6.98e-08 | 4.53e-08 | 3.06e-08 | 53 | 73 | 67 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| OddSquare ‡ | -7.50e-01 | -5.40e-01 | -7.43e-01 | -7.39e-01 | -1.51e-01 | -7.41e-01 | -7.39e-01 | -1.55e-01 | -7.41e-01 | 3.62e-03 | 1.37e-01 | 1.34e-03 | – | – | – |
| Parsopoulos ‡ | 1.71e-10 | 3.75e-33 | 1.73e-12 | 2.67e-08 | 1.87e-32 | 3.24e-09 | 7.55e-06 | 5.16e-32 | 8.94e-06 | 1.60e-05 | 1.24e-31 | 2.25e-05 | – | – | – |
| Qing | 1.90e-02 | 0 | 1.84e-04 | 9.83e-01 | **0** | 9.30e-01 | 1.25e+00 | **0** | 2.31e+00 | 1.50e+00 | 0 | 3.75e+00 | 0 | 100 | 0 |
| Quartic † | 9.07e-05 | 4.42e-04 | 1.17e-04 | 1.97e-04 | 1.21e-03 | 3.32e-04 | 2.16e-04 | 1.87e-03 | 3.97e-04 | 9.17e-05 | 1.41e-03 | 1.91e-04 | 0 | 0 | 0 |
| Quintic | 4.30e-02 | 0 | 3.23e-03 | 7.49e-02 | **0** | 7.54e-03 | 8.61e-02 | **0** | 2.85e-01 | 4.29e-02 | 0 | 1.04e+00 | 0 | 100 | 0 |
| Rana ‡ | -4.03e+03 | -4.28e+03 | -3.73e+03 | -3.23e+03 | **-4.20e+03** | -3.39e+03 | -3.40e+03 | **-4.21e+03** | -3.36e+03 | 3.98e+02 | 2.62e+01 | 3.33e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 9.99e-02 | 9.99e-02 | 9.99e-02 | 2.00e-01 | 9.99e-02 | 9.99e-02 | 3.13e-01 | 9.99e-02 | 0 | 1.55e-01 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.01e-02 | 0 | 0 | 3.28e-02 | 0 | 100 | 53 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ZeroSum ° | 1.30e+00 | 0 | 1.03e+00 | 1.80e+00 | **0** | 1.32e+00 | 1.87e+00 | **6.67e-02** | 1.33e+00 | 4.27e-01 | 2.58e-01 | 1.88e-01 | 0 | 93 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 1.84e+00 | 0 | 0 | 3.40e+00 | 0 | 0 | 4.19e+00 | 0 | 0 | 2.42e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 0 | 3.73e-04 | 2.12e-04 | 0 | 3.13e-04 | 4.20e-04 | 0 | 2.99e-04 | 53 | 100 | 33 |
| Alpine02 ‡ | -2.56e+08 | -7.59e+07 | -3.44e+08 | -6.19e+06 | -2.09e+07 | -4.48e+07 | -6.42e+07 | -2.84e+07 | -8.91e+07 | 8.80e+07 | 2.49e+07 | 1.02e+08 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 7.87e-02 | 0 | 6.78e-03 | 1.31e-01 | **0** | 1.44e-02 | 2.86e-01 | **0** | 2.48e-01 | 3.23e-01 | 0 | 3.87e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 0 | 0 | 0 | 2.21e-07 | 0 | 0 | 2.63e-07 | 0 | 0 | 2.35e-07 | 0 | 100 | 13 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.45e-01 | 2.78e-01 | 3.02e-01 | 3.80e-01 | 3.44e-01 | 3.43e-01 | 3.85e-01 | 3.36e-01 | 3.47e-01 | 2.36e-02 | 1.76e-02 | 3.28e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 6.27e-01 | 1.57e-01 | 6.27e-01 | 1.41e+00 | 6.27e-01 | 5.64e-01 | 1.91e+00 | 4.07e-01 | 1.65e-01 | 9.64e-01 | 2.43e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.33e-01** | 6.67e-01 | 6.19e-05 | 2.76e-01 | 7.29e-06 | 0 | 20 | 0 |
| DropWave ° | 6.38e-02 | 5.22e-01 | 6.38e-02 | 6.38e-02 | 7.11e-01 | 6.38e-02 | 6.38e-02 | 6.93e-01 | 1.04e-01 | 0 | 9.44e-02 | 6.89e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.10e+04 | -1.35e+04 | -1.29e+04 | -8.75e+03 | -1.19e+04 | -9.56e+03 | -8.74e+03 | -1.16e+04 | -9.63e+03 | 1.45e+03 | 1.01e+03 | 1.78e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 4.66e-02 | 0 | 7.56e-04 | 4.99e-02 | 2.97e-03 | 2.93e-03 | 3.93e-02 | 6.74e-03 | 93 | 7 | 80 |
| Infinity ° | 0 | 0 | 0 | 0 | 2.21e-07 | 0 | 0 | 2.63e-07 | 0 | 0 | 2.35e-07 | 0 | 100 | 13 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -1.23e+01 | -1.23e+01 | -1.27e+01 | -1.13e+01 | -1.23e+01 | -1.23e+01 | -1.03e+01 | -1.10e+01 | -1.13e+01 | 2.34e+00 | 2.38e+00 | 1.83e+00 | – | – | – |
| Levy03 | 2.45e-05 | 0 | 1.96e-07 | 9.05e-05 | 0 | 4.01e-07 | 8.45e-03 | 3.73e-01 | 2.51e-02 | 3.24e-02 | 6.93e-01 | 4.63e-02 | 0 | 73 | 0 |
| Mishra01 | 1.97e-02 | 0 | 6.33e-03 | 1.04e-01 | **0** | 1.17e-02 | 1.24e-01 | **0** | 4.11e-01 | 6.82e-02 | 0 | 1.55e+00 | 0 | 100 | 0 |
| Mishra02 | 3.15e-02 | 4.53e-08 | 4.82e-03 | 1.31e-01 | **4.53e-08** | 1.43e-02 | 1.39e-01 | **4.53e-08** | 6.18e-01 | 5.60e-02 | 0 | 1.86e+00 | 0 | 0 | 0 |
| Mishra07 ‡ | 4.31e+25 | 7.28e+25 | 2.59e+24 | 6.02e+27 | 5.91e+28 | **1.84e+26** | 3.95e+28 | 1.02e+29 | **5.00e+26** | 6.76e+28 | 1.25e+29 | 7.63e+26 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 2.62e-08 | 1.93e-08 | 0 | 8.45e-08 | 9.78e-08 | 0 | 1.07e-07 | 1.72e-07 | 1.93e-08 | 33 | 40 | 73 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8.53e+00 | 0 | 0 | 3.30e+01 | 0 | 100 | 93 | 100 |
| OddSquare ‡ | -5.36e-01 | -6.14e-07 | -3.92e-01 | -2.84e-01 | -1.18e-19 | -2.84e-01 | -3.60e-01 | -4.19e-08 | -2.62e-01 | 1.28e-01 | 1.58e-07 | 1.29e-01 | – | – | – |
| Parsopoulos ‡ | 5.91e-11 | 3.75e-33 | 2.01e-12 | 3.19e-07 | 1.87e-32 | 8.31e-09 | 1.63e-05 | 1.14e-31 | 6.86e-06 | 3.59e-05 | 3.48e-31 | 2.02e-05 | – | – | – |
| Qing | 1.16e+01 | 0 | 7.58e-02 | 3.14e+01 | **0** | 5.66e+01 | 4.19e+01 | **0** | 7.74e+01 | 3.46e+01 | 0 | 8.86e+01 | 0 | 100 | 0 |
| Quartic † | 2.01e-04 | 6.59e-03 | 1.70e-04 | 4.03e-04 | 4.83e-02 | 7.08e-04 | 4.74e-04 | 5.89e-02 | 6.91e-04 | 2.29e-04 | 6.01e-02 | 3.05e-04 | 0 | 0 | 0 |
| Quintic | 2.33e-01 | 0 | 2.20e-02 | 5.23e-01 | **0** | 9.32e-02 | 1.43e+00 | **0** | 1.10e+00 | 1.67e+00 | 0 | 1.77e+00 | 0 | 100 | 0 |
| Rana ‡ | -5.26e+03 | -8.86e+03 | -5.95e+03 | -4.49e+03 | **-8.83e+03** | -4.33e+03 | -4.41e+03 | **-8.80e+03** | -4.37e+03 | 3.99e+02 | 1.32e+02 | 4.95e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 5.00e-01 | 9.99e-02 | 9.99e-02 | 1.80e+00 | 9.99e-02 | 9.99e-02 | 2.15e+00 | 1.40e-01 | 0 | 1.22e+00 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 3.39e-04 | 0 | 0 | 1.32e+00 | 0 | 0 | 3.96e+00 | 0 | 0 | 8.11e+00 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 1.95e-02 | 0 | 0 | 9.39e-02 | 0 | 0 | 1.19e-01 | 0 | 0 | 9.01e-02 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 8.27e-05 | 0 | 0 | 1.91e+00 | 0 | 0 | 7.27e+00 | 0 | 100 | 7 | 100 |
| ZeroSum ° | 1.12e+00 | 0 | 1.08e+00 | 1.83e+00 | **0** | 1.22e+00 | 1.93e+00 | **0** | 1.34e+00 | 5.59e-01 | 0 | 2.75e-01 | 0 | 100 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 2.35e-08 | 0 | 0 | 3.28e-08 | 0 | 0 | 2.96e-08 | 0 | 0 | 33 | 100 | 100 |
| Ackley01 ° | 0 | 3.52e+00 | 0 | 0 | 7.72e+00 | 0 | 0 | 9.12e+00 | 0 | 0 | 4.42e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 0 | 4.93e-05 | 1.91e-04 | 0 | 3.71e-04 | 7.19e-04 | 0 | 5.24e-04 | 80 | 100 | 13 |
| Alpine02 ‡ | -3.15e+11 | -5.13e+11 | -1.39e+12 | -1.74e+08 | -6.72e+10 | -1.37e+11 | -4.05e+10 | -1.30e+11 | -2.85e+11 | 1.06e+11 | 1.63e+11 | 4.14e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 4.08e-01 | 0 | 5.06e-02 | 6.15e-01 | **0** | 3.24e-01 | 6.84e-01 | **0** | 4.90e-01 | 2.64e-01 | 0 | 3.92e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 2.59e-08 | 0 | 0 | 5.56e-07 | 0 | 0 | 6.14e-07 | 0 | 0 | 4.95e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.41e-01 | 2.72e-01 | 3.07e-01 | 4.24e-01 | 3.49e-01 | 3.53e-01 | 4.20e-01 | 3.42e-01 | 3.66e-01 | 4.52e-02 | 2.11e-02 | 5.56e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 2.51e+00 | 6.27e-01 | 6.27e-01 | 3.92e+00 | 6.27e-01 | 9.40e-01 | 4.65e+00 | 8.46e-01 | 3.97e-01 | 1.28e+00 | 8.49e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 7.11e-01 | 6.67e-01 | 7.29e-06 | 1.71e-01 | 4.30e-04 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 7.11e-01 | 6.38e-02 | 6.38e-02 | 9.08e-01 | 2.14e-01 | 1.04e-01 | 8.80e-01 | 1.74e-01 | 6.89e-02 | 7.60e-02 | 6.89e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.33e+04 | -1.97e+04 | -1.61e+04 | -8.62e+03 | -1.62e+04 | -1.39e+04 | -9.39e+03 | -1.59e+04 | -1.38e+04 | 2.32e+03 | 2.25e+03 | 1.62e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 7.84e-02 | 0 | 0 | 1.45e-01 | 4.87e-03 | 0 | 1.96e-01 | 1.24e-02 | 100 | 7 | 80 |
| Infinity ° | 0 | 2.59e-08 | 0 | 0 | 5.56e-07 | 0 | 0 | 6.14e-07 | 0 | 0 | 4.95e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7.47e+03 | 0 | 0 | 1.98e+04 | 0 | 100 | 80 | 100 |
| LennardJones ‡ | -2.59e+01 | -2.76e+01 | -2.74e+01 | -2.09e+01 | -2.64e+01 | -2.40e+01 | -2.03e+01 | -2.39e+01 | -2.32e+01 | 3.84e+00 | 5.11e+00 | 3.05e+00 | – | – | – |
| Levy03 | 1.94e-04 | 0 | 9.52e-07 | 3.32e-04 | 0 | 6.31e-02 | 3.79e-02 | 3.13e-01 | 6.64e-02 | 5.32e-02 | 7.78e-01 | 7.25e-02 | 0 | 80 | 0 |
| Mishra01 | 4.22e-01 | 0 | 2.70e-02 | 6.90e-01 | **0** | 4.29e-02 | 3.03e+00 | **0** | 1.45e+00 | 4.16e+00 | 0 | 2.91e+00 | 0 | 100 | 0 |
| Mishra02 | 4.38e-01 | 6.92e-08 | 3.45e-02 | 7.93e-01 | **6.92e-08** | 8.78e-01 | 1.54e+00 | **6.92e-08** | 2.11e+00 | 1.52e+00 | 0 | 3.25e+00 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 2.34e+61 | 1.21e+49 | 2.19e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.53e-08 | 0 | 0 | 8.70e-08 | 4.99e-08 | 9.61e-08 | 1.80e-07 | 7.36e-08 | 1.52e-07 | 27 | 53 | 53 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 1.90e+02 | 2.79e+02 | 0 | 7.37e+02 | 7.35e+02 | 0 | 93 | 80 | 100 |
| Parsopoulos ‡ | 2.65e-11 | 3.75e-33 | 3.35e-12 | 3.12e-07 | 1.87e-32 | 6.02e-10 | 8.78e-06 | 5.26e-32 | 4.82e-07 | 2.98e-05 | 1.24e-31 | 1.82e-06 | – | – | – |
| Qing | 6.03e+01 | 0 | 1.27e+02 | 2.66e+02 | **0** | 3.87e+02 | 4.03e+02 | **0** | 5.91e+02 | 3.55e+02 | 0 | 4.26e+02 | 0 | 100 | 0 |
| Quartic † | 5.28e-04 | 2.01e-02 | 3.41e-04 | 8.47e-04 | 1.14e-01 | 9.30e-04 | 9.45e-04 | 1.81e-01 | 9.99e-04 | 4.88e-04 | 1.70e-01 | 4.84e-04 | 0 | 0 | 0 |
| Quintic | 1.61e+00 | 0 | 1.08e-01 | 5.35e+00 | **0** | 8.06e+00 | 6.59e+00 | **1.68e-07** | 8.35e+00 | 4.04e+00 | 6.13e-07 | 5.80e+00 | 0 | 87 | 0 |
| Rana ‡ | -6.54e+03 | -1.35e+04 | -7.91e+03 | -5.33e+03 | **-1.35e+04** | -5.62e+03 | -5.41e+03 | **-1.34e+04** | -5.81e+03 | 5.27e+02 | 7.31e+01 | 1.17e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 1.90e+00 | 9.99e-02 | 9.99e-02 | 3.50e+00 | 2.00e-01 | 1.33e-01 | 3.89e+00 | 1.93e-01 | 4.88e-02 | 1.56e+00 | 2.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.82e-01 | 0 | 0 | 1.01e+02 | 0 | 0 | 2.41e+02 | 0 | 0 | 3.41e+02 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 6.08e-01 | 0 | 0 | 1.90e+00 | 0 | 0 | 1.83e+00 | 0 | 0 | 6.68e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 2.32e+00 | 0 | 0 | 3.02e+01 | 0 | 0 | 3.15e+01 | 0 | 0 | 2.51e+01 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.36e+00 | 0 | 1.12e+00 | 1.81e+00 | **0** | 1.33e+00 | 2.09e+00 | **0** | 1.34e+00 | 5.70e-01 | 0 | 1.64e-01 | 0 | 100 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 2.00e-07 | 0 | 0 | 6.98e-07 | 0 | 0 | 8.04e-07 | 0 | 0 | 4.30e-07 | 0 | 0 | 0 | 100 | 100 |
| Ackley01 ° | 0 | 4.42e+00 | 0 | 0 | 1.39e+01 | 0 | 0 | 1.33e+01 | 0 | 0 | 3.18e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 9.26e-07 | 5.66e-05 | 2.81e-04 | 3.70e-05 | 5.75e-04 | 6.78e-04 | 8.06e-05 | 1.04e-03 | 67 | 13 | 33 |
| Alpine02 ‡ | -3.54e+17 | -3.77e+18 | -1.33e+18 | -8.21e+11 | -1.12e+17 | -2.26e+17 | -2.74e+16 | -4.33e+17 | -3.44e+17 | 9.05e+16 | 9.52e+17 | 3.98e+17 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.33e-01 | 0 | 0 | 5.16e-01 | 0 | 100 | 87 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 3.27e-08 | 0 | 0 | 7.56e-06 | 0 | 0 | 7.63e-04 | 0 | 0 | 2.54e-03 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.48e+00 | 0 | 3.47e-01 | 2.58e+00 | **0** | 2.03e+00 | 2.77e+00 | **0** | 2.12e+00 | 8.83e-01 | 0 | 9.95e-01 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.90e-07 | 0 | 0 | 7.38e-07 | 0 | 0 | 8.00e-07 | 0 | 0 | 4.05e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.99e-01 | 3.01e-01 | 3.31e-01 | 4.93e-01 | **3.54e-01** | 3.87e-01 | 4.85e-01 | **3.50e-01** | 4.22e-01 | 5.34e-02 | 1.72e-02 | 8.14e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 3.92e+00 | 1.41e+00 | 2.51e+00 | 7.68e+00 | 2.51e+00 | 3.04e+00 | 8.78e+00 | 2.69e+00 | 1.21e+00 | 2.81e+00 | 1.55e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.24e+00 | 6.67e-01 | 6.67e-01 | 6.44e+00 | 6.67e-01 | 7.53e-07 | 3.77e+00 | 1.58e-06 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 9.39e-01 | 6.38e-02 | 2.14e-01 | 9.61e-01 | 2.14e-01 | 2.04e-01 | 9.61e-01 | 2.04e-01 | 3.89e-02 | 8.87e-03 | 3.89e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.86e+04 | -2.77e+04 | -2.21e+04 | -1.12e+04 | **-2.40e+04** | -1.92e+04 | -1.34e+04 | **-2.40e+04** | -1.90e+04 | 3.90e+03 | 2.22e+03 | 3.26e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.40e-05 | 0 | 0 | 1.32e-04 | 0 | 100 | 87 | 100 |
| Griewank ° | 0 | 2.21e-02 | 0 | 0 | 2.47e-01 | 0 | 2.52e-03 | 2.31e-01 | 2.58e-03 | 6.72e-03 | 1.28e-01 | 7.36e-03 | 87 | 0 | 87 |
| Infinity ° | 0 | 1.90e-07 | 0 | 0 | 7.38e-07 | 0 | 0 | 8.00e-07 | 0 | 0 | 4.05e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 1.41e+05 | 0 | 0 | 8.61e+17 | 0 | 0 | 3.34e+18 | 0 | 100 | 20 | 100 |
| LennardJones ‡ | -3.82e+01 | -4.80e+01 | -4.49e+01 | -3.14e+01 | -3.87e+01 | -4.14e+01 | -2.58e+01 | -3.76e+01 | -3.87e+01 | 1.04e+01 | 7.71e+00 | 7.25e+00 | – | – | – |
| Levy03 | 6.28e-02 | 0 | 1.26e-01 | 3.61e-01 | 0 | 3.62e-01 | 3.25e-01 | 1.81e-01 | 3.70e-01 | 1.56e-01 | 3.75e-01 | 1.81e-01 | 0 | 80 | 0 |
| Mishra01 | 2.93e+00 | 0 | 1.60e-01 | 1.89e+02 | **0** | 7.63e+00 | 4.88e+02 | **0** | 1.10e+02 | 7.25e+02 | 0 | 2.18e+02 | 0 | 100 | 0 |
| Mishra02 | 6.69e+00 | 1.17e-07 | 2.05e-01 | 2.81e+02 | **1.17e-07** | 2.29e+01 | 4.13e+02 | **1.17e-07** | 1.90e+02 | 3.95e+02 | 0 | 4.62e+02 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.52e-08 | 2.18e-08 | 4.22e-08 | 2.61e-07 | 9.19e-08 | 2.16e-07 | 7.02e-07 | 2.55e-07 | 4.59e-07 | 40 | 47 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.25e+02 | 0 | 0 | 3.60e+02 | 0 | 100 | 67 | 100 |
| Parsopoulos ‡ | 4.00e-10 | 3.75e-33 | 1.72e-11 | 3.67e-08 | 1.87e-32 | 5.39e-09 | 1.83e-05 | 8.74e-32 | 1.14e-05 | 4.27e-05 | 1.70e-31 | 4.42e-05 | – | – | – |
| Qing | 1.33e+03 | 0 | 1.75e+03 | 5.79e+03 | **8.28e-07** | 5.21e+03 | 5.62e+03 | **1.02e-03** | 4.98e+03 | 1.86e+03 | 2.91e-03 | 2.04e+03 | 0 | 33 | 0 |
| Quartic † | 4.77e-04 | 1.13e-01 | 9.48e-04 | 1.87e-03 | 6.86e-01 | 1.62e-03 | 1.82e-03 | 8.15e-01 | 1.56e-03 | 8.29e-04 | 5.40e-01 | 4.00e-04 | 0 | 0 | 0 |
| Quintic | 1.19e+01 | 1.14e-06 | 1.37e+01 | 2.49e+01 | **5.24e-05** | 2.67e+01 | 2.38e+01 | **1.10e-03** | 2.58e+01 | 7.25e+00 | 2.50e-03 | 7.33e+00 | 0 | 0 | 0 |
| Rana ‡ | -7.63e+03 | -2.29e+04 | -1.24e+04 | -6.12e+03 | **-2.25e+04** | -6.24e+03 | -6.26e+03 | **-2.21e+04** | -7.18e+03 | 5.66e+02 | 8.81e+02 | 2.37e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 5.50e+00 | 2.00e-01 | 2.00e-01 | 1.00e+01 | 2.00e-01 | 1.93e-01 | 1.03e+01 | 2.20e-01 | 2.58e-02 | 2.63e+00 | 4.14e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.35e+04 | 0 | 0 | 4.61e+08 | 0 | 0 | 1.24e+11 | 0 | 0 | 3.81e+11 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 2.95e+00 | 0 | 0 | 4.42e+00 | 0 | 0 | 4.24e+00 | 0 | 0 | 6.39e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 1.25e+02 | 0 | 3.68e-07 | 1.95e+02 | **0** | 8.28e-07 | 2.14e+02 | **0** | 9.50e-07 | 7.31e+01 | 0 | 7 | 0 | 100 |
| ZeroSum ° | 1.21e+00 | 0 | 1.05e+00 | 2.33e+00 | **0** | 1.34e+00 | 2.34e+00 | **6.67e-02** | 1.45e+00 | 6.40e-01 | 2.58e-01 | 2.94e-01 | 0 | 93 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 1.35e-06 | 0 | 0 | 3.44e-06 | 0 | 0 | 4.29e-06 | 1.41e-08 | 0 | 2.03e-06 | 3.77e-08 | 0 | 0 | 87 | 100 |
| Ackley01 ° | 0 | 1.47e+01 | 0 | 0 | 1.68e+01 | 0 | 0 | 1.67e+01 | 0 | 0 | 8.42e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 8.64e-04 | 0 | **0** | 1.28e-02 | 8.31e-05 | **9.37e-06** | 2.50e-01 | 3.89e-04 | 3.63e-05 | 5.72e-01 | 6.08e-04 | 93 | 0 | 20 |
| Alpine02 ‡ | -1.75e+25 | -3.41e+28 | -4.25e+27 | -6.86e+18 | **-9.31e+26** | -8.52e+25 | -1.20e+24 | **-4.85e+27** | -3.96e+26 | 4.51e+24 | 9.06e+27 | 1.07e+27 | – | – | – |
| Brown ° | 0 | 4.78e-06 | 0 | 0 | 4.45e-04 | 0 | 0 | 7.48e-01 | 0 | 0 | 1.59e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 5.48e-06 | 0 | 0 | 4.61e-02 | 0 | 0 | 1.19e+04 | 0 | 0 | 4.62e+04 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 5.78e+01 | 0 | 0 | 3.53e+04 | 0 | 0 | 5.80e+05 | 0 | 0 | 2.00e+06 | 0 | 100 | 0 | 100 |
| CosineMixture | 5.86e+00 | 0 | 4.82e+00 | 8.74e+00 | **0** | 7.54e+00 | 8.46e+00 | **0** | 7.75e+00 | 1.52e+00 | 0 | 1.66e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 7.01e-07 | 0 | 0 | 1.35e-06 | 0 | 0 | 1.42e-05 | 0 | 0 | 4.72e-05 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.04e-01 | 3.44e-01 | 3.74e-01 | 4.47e-01 | **3.60e-01** | 4.02e-01 | 4.67e-01 | **3.63e-01** | 4.11e-01 | 6.19e-02 | 1.43e-02 | 4.79e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 3.92e+00 | 1.57e+01 | 3.92e+00 | 1.00e+01 | 1.57e+01 | 7.68e+00 | 1.03e+01 | 1.70e+01 | 9.23e+00 | 3.50e+00 | 1.67e+00 | 2.60e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 2.58e+01 | 6.67e-01 | 6.67e-01 | 5.12e+01 | **6.67e-01** | 6.67e-01 | 1.23e+02 | **6.67e-01** | 9.93e-06 | 1.81e+02 | 1.03e-06 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.77e-01 | 2.14e-01 | 2.14e-01 | 9.82e-01 | 2.14e-01 | 2.59e-01 | 9.82e-01 | 2.92e-01 | 7.61e-02 | 3.03e-03 | 8.59e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.45e+04 | -4.06e+04 | -3.15e+04 | -1.21e+04 | **-3.51e+04** | -2.76e+04 | -1.48e+04 | **-3.59e+04** | -2.69e+04 | 5.24e+03 | 2.91e+03 | 3.95e+03 | – | – | – |
| Exponential ° | 0 | 2.34e-08 | 0 | 0 | 6.96e-06 | 0 | 0 | 6.24e-05 | 0 | 0 | 1.28e-04 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 9.96e-03 | 0 | 0 | 3.28e-01 | 0 | 0 | 4.27e-01 | 0 | 0 | 3.43e-01 | 0 | 100 | 0 | 100 |
| Infinity ° | 0 | 7.01e-07 | 0 | 0 | 1.35e-06 | 0 | 0 | 1.42e-05 | 0 | 0 | 4.72e-05 | 0 | 100 | 0 | 100 |
| Levy03 | 7.74e-01 | 1.43e-04 | 7.50e-01 | 1.34e+00 | 9.25e-01 | 1.55e+00 | 1.58e+00 | 1.94e+00 | 1.48e+00 | 6.14e-01 | 2.51e+00 | 3.84e-01 | 0 | 0 | 0 |
| Mishra01 | 2.36e+05 | 0 | 3.86e+02 | 2.82e+09 | **0** | 1.67e+06 | 2.38e+14 | **9.33e-01** | 1.86e+10 | 9.16e+14 | 2.46e+00 | 6.80e+10 | 0 | 87 | 0 |
| Mishra02 | 5.65e+04 | 1.89e-07 | 1.32e+02 | 7.94e+08 | **1.89e-07** | 1.01e+07 | 5.91e+12 | **1.89e-07** | 1.20e+10 | 2.25e+13 | 0 | 4.62e+10 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 2.17e-08 | 0 | 0 | 1.73e-07 | **0** | 1.22e-07 | 3.03e-07 | **2.43e-08** | 4.03e-07 | 3.13e-07 | 4.23e-08 | 7.10e-07 | 0 | 53 | 20 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 1.78e+03 | 0 | 0 | 2.89e+03 | 0 | 1.58e+03 | 3.42e+03 | 4.94e+02 | 3.27e+03 | 1.65e+03 | 1.91e+03 | 80 | 0 | 93 |
| Parsopoulos ‡ | 3.89e-10 | 3.75e-33 | 7.38e-11 | 3.37e-07 | 3.37e-32 | 4.06e-09 | 1.15e-05 | 2.71e-06 | 6.08e-09 | 2.88e-05 | 1.05e-05 | 6.77e-09 | – | – | – |
| Qing | 2.71e+04 | 3.99e+00 | 2.03e+04 | 3.61e+04 | 1.12e+03 | 3.53e+04 | 3.71e+04 | 3.56e+05 | 3.50e+04 | 7.10e+03 | 1.14e+06 | 9.38e+03 | 0 | 0 | 0 |
| Quartic † | 1.86e-03 | 1.08e+00 | 1.57e-03 | 2.92e-03 | 3.29e+00 | 3.47e-03 | 3.67e-03 | 4.93e+00 | 3.29e-03 | 1.87e-03 | 3.56e+00 | 8.95e-04 | 0 | 0 | 0 |
| Quintic | 5.18e+01 | 3.02e-01 | 5.84e+01 | 6.75e+01 | **8.10e+00** | 9.19e+01 | 6.97e+01 | **1.80e+01** | 9.19e+01 | 1.22e+01 | 2.65e+01 | 2.15e+01 | 0 | 0 | 0 |
| Rana ‡ | -8.97e+03 | -3.67e+04 | -1.76e+04 | -7.76e+03 | **-3.46e+04** | -7.78e+03 | -7.57e+03 | **-3.48e+04** | -9.49e+03 | 7.06e+02 | 1.25e+03 | 3.87e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 1.17e+01 | 2.00e-01 | 2.00e-01 | 1.73e+01 | 3.00e-01 | 2.40e-01 | 1.76e+01 | 3.07e-01 | 5.07e-02 | 3.06e+00 | 4.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 4.68e+15 | 0 | 0 | 5.12e+19 | 0 | 0 | 1.55e+24 | 0 | 0 | 5.91e+24 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 3.85e-04 | 4.79e+00 | 2.26e-05 | 5.93e-02 | 5.86e+00 | **2.59e-04** | 1.37e-01 | 5.59e+00 | **1.16e-03** | 1.86e-01 | 5.15e-01 | 2.04e-03 | 0 | 0 | 0 |
| Zacharov ° | 6.13e-02 | 5.40e+02 | 3.31e-04 | 2.89e+00 | 7.76e+02 | **1.89e-03** | 2.95e+00 | 8.21e+02 | **3.47e-03** | 2.11e+00 | 1.79e+02 | 3.34e-03 | 0 | 0 | 0 |
| ZeroSum ° | 1.47e+00 | 0 | 1.20e+00 | 2.33e+00 | **0** | 1.59e+00 | 2.27e+00 | **1.33e-01** | 1.59e+00 | 6.35e-01 | 3.52e-01 | 1.97e-01 | 0 | 87 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 2.15e-06 | 1.98e-08 | 0 | 1.21e-05 | 1.24e-05 | **0** | 1.30e-05 | 3.73e-05 | **0** | 5.68e-06 | 5.15e-05 | 0 | 0 | 0 | 100 |
| Ackley01 ° | 0 | 1.63e+01 | 0 | 0 | 1.75e+01 | 0 | 0 | 1.74e+01 | 0 | 0 | 5.92e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 1.50e+00 | 0 | **0** | 5.33e+00 | 9.28e-04 | **8.59e-06** | 6.12e+00 | 1.54e-03 | 3.33e-05 | 3.00e+00 | 1.95e-03 | 93 | 0 | 7 |
| Alpine02 ‡ | -1.89e+32 | -3.69e+42 | -4.90e+36 | -3.99e+28 | **-2.29e+40** | -1.77e+34 | -1.41e+31 | **-2.92e+41** | -7.18e+35 | 4.86e+31 | 9.44e+41 | 1.45e+36 | – | – | – |
| Brown ° | 0 | 1.54e-01 | 0 | 0 | 1.21e+01 | 0 | 0 | 1.37e+01 | 0 | 0 | 9.31e+00 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 2.01e+02 | 0 | 0 | 4.99e+05 | 0 | 0 | 1.89e+07 | 0 | 0 | 5.77e+07 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 5.85e+07 | 0 | 0 | 7.05e+08 | 0 | 0 | 9.17e+08 | 0 | 0 | 8.51e+08 | 0 | 100 | 0 | 100 |
| CosineMixture | 1.55e+01 | 0 | 1.30e+01 | 2.07e+01 | **0** | 1.81e+01 | 2.07e+01 | **0** | 1.87e+01 | 3.69e+00 | 0 | 2.83e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 2.12e-06 | 0 | 0 | 2.09e-05 | 0 | 0 | 2.14e-04 | 0 | 0 | 5.61e-04 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.14e-01 | 3.28e-01 | 3.80e-01 | 4.68e-01 | **3.52e-01** | 4.10e-01 | 4.82e-01 | **3.60e-01** | 4.12e-01 | 5.49e-02 | 2.26e-02 | 1.86e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e+01 | 2.26e+01 | 1.27e+01 | 2.65e+01 | 2.65e+01 | 1.90e+01 | 2.48e+01 | 2.69e+01 | 1.98e+01 | 5.10e+00 | 3.99e+00 | 5.34e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 7.60e+02 | 6.67e-01 | 6.67e-01 | 3.45e+03 | **6.67e-01** | 6.67e-01 | 3.44e+04 | **6.67e-01** | 3.01e-06 | 7.84e+04 | 1.04e-06 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.87e-01 | 3.81e-01 | 3.81e-01 | 9.89e-01 | 3.81e-01 | 3.25e-01 | 9.89e-01 | 3.99e-01 | 8.11e-02 | 1.98e-03 | 4.99e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.96e+04 | -5.86e+04 | -4.03e+04 | -1.40e+04 | **-5.09e+04** | -3.50e+04 | -1.48e+04 | **-5.03e+04** | -3.38e+04 | 4.18e+03 | 3.70e+03 | 6.43e+03 | – | – | – |
| Exponential ° | 0 | 1.20e-04 | 0 | 0 | 2.32e-02 | 0 | 0 | 4.47e-02 | 0 | 0 | 5.07e-02 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 3.34e-01 | 0 | 0 | 1.10e+00 | 0 | 2.78e-03 | 1.34e+00 | 0 | 7.60e-03 | 7.63e-01 | 0 | 87 | 0 | 100 |
| Infinity ° | 0 | 2.12e-06 | 0 | 0 | 2.09e-05 | 0 | 0 | 2.14e-04 | 0 | 0 | 5.61e-04 | 0 | 100 | 0 | 100 |
| Levy03 | 2.78e+00 | 1.95e+00 | 2.39e+00 | 4.27e+00 | 8.38e+00 | 4.91e+00 | 4.19e+00 | 1.08e+01 | 4.48e+00 | 8.24e-01 | 7.09e+00 | 1.19e+00 | 0 | 0 | 0 |
| Mishra01 | 1.20e+20 | 0 | 4.67e+11 | 2.00e+29 | **0** | 2.32e+18 | 5.14e+35 | **1.87e+00** | 1.02e+25 | 1.83e+36 | 3.20e+00 | 3.72e+25 | 0 | 73 | 0 |
| Mishra02 | 2.03e+23 | 2.84e-07 | 1.99e+14 | 2.32e+29 | **2.84e-07** | 1.87e+21 | 3.01e+37 | **6.93e+00** | 4.74e+25 | 1.11e+38 | 1.56e+01 | 1.81e+26 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.78e-08 | 4.55e-08 | 3.26e-07 | 3.31e-07 | 7.44e-08 | 6.28e-07 | 5.65e-07 | 1.04e-07 | 1.05e-06 | 33 | 40 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 5.56e+03 | 0 | 0 | 7.28e+03 | 0 | 2.13e+03 | 7.38e+03 | 7.74e+02 | 4.49e+03 | 1.13e+03 | 3.00e+03 | 80 | 0 | 93 |
| Parsopoulos ‡ | 5.48e-10 | 3.75e-33 | 2.06e-12 | 2.89e-08 | 1.87e-32 | 5.11e-09 | 1.47e-06 | 2.17e-32 | 9.07e-06 | 3.74e-06 | 1.52e-32 | 2.50e-05 | – | – | – |
| Qing | 1.17e+05 | 2.09e+05 | 1.55e+05 | 1.74e+05 | 7.34e+07 | 1.93e+05 | 1.72e+05 | 8.84e+08 | 1.95e+05 | 2.67e+04 | 2.17e+09 | 2.32e+04 | 0 | 0 | 0 |
| Quartic † | 2.44e-03 | 8.16e+00 | 2.67e-03 | 4.96e-03 | 2.51e+01 | 4.05e-03 | 5.61e-03 | 2.54e+01 | 4.45e-03 | 3.05e-03 | 1.17e+01 | 1.28e-03 | 0 | 0 | 0 |
| Quintic | 1.46e+02 | 2.24e+01 | 1.53e+02 | 1.76e+02 | 2.11e+02 | 1.83e+02 | 1.77e+02 | 1.08e+03 | 1.85e+02 | 1.51e+01 | 1.85e+03 | 2.20e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.04e+04 | -5.20e+04 | -2.43e+04 | -9.21e+03 | **-4.92e+04** | -9.14e+03 | -9.25e+03 | **-4.94e+04** | -1.09e+04 | 7.52e+02 | 1.50e+03 | 5.11e+03 | – | – | – |
| Salomon ° | 3.00e-01 | 1.59e+01 | 3.00e-01 | 3.00e-01 | 2.53e+01 | 3.00e-01 | 3.13e-01 | 2.47e+01 | 3.47e-01 | 3.52e-02 | 3.29e+00 | 5.16e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.69e+29 | 0 | 0 | 4.85e+39 | 0 | 0 | 1.79e+44 | 0 | 0 | 6.83e+44 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 1.44e+00 | 5.22e+00 | 3.29e-02 | 2.54e+00 | 6.05e+00 | **1.57e-01** | 2.61e+00 | 6.10e+00 | **2.59e-01** | 8.35e-01 | 4.62e-01 | 2.65e-01 | 0 | 0 | 0 |
| Zacharov ° | 6.51e+01 | 1.17e+03 | 4.75e+00 | 1.69e+02 | 1.84e+03 | **1.17e+01** | 1.59e+02 | 1.80e+03 | **1.53e+01** | 5.32e+01 | 3.39e+02 | 1.11e+01 | 0 | 0 | 0 |
| ZeroSum ° | 1.19e+00 | 0 | 1.12e+00 | 2.43e+00 | **0** | 1.51e+00 | 2.61e+00 | **6.67e-02** | 1.53e+00 | 1.16e+00 | 2.58e-01 | 2.76e-01 | 0 | 93 | 0 |

**Table A30. Unshifted mathematical functions, profile 5000 × 10.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | SR LN | SR ILS | SR GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| **D = 10** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 1.65e+00 | 0 | 0 | 3.03e+00 | 0 | 0 | 4.34e+00 | 0 | 0 | 3.00e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 7.54e-06 | 0 | 0 | 1.77e-04 | 0 | 4.30e-05 | 3.49e-04 | 0 | 1.29e-04 | 40 | 100 | 53 |
| Alpine02 ‡ | -2.37e+04 | -8.65e+03 | -2.37e+04 | -2.36e+04 | -3.18e+03 | -1.43e+04 | -1.82e+04 | -4.02e+03 | -1.56e+04 | 6.89e+03 | 2.33e+03 | 7.67e+03 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6.67e+02 | 0 | 0 | 2.58e+03 | 0 | 100 | 93 | 100 |
| CosineMixture | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Csendes ° | 0 | 0 | 0 | 0 | 5.64e-08 | 0 | 0 | 1.71e-07 | 0 | 0 | 2.09e-07 | 0 | 100 | 20 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 2.83e-01 | 2.60e-01 | 1.65e-01 | 3.11e-01 | 3.28e-01 | 2.94e-01 | 3.11e-01 | 3.34e-01 | 2.82e-01 | 2.23e-02 | 3.10e-02 | 4.91e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.57e-01 | 1.57e-01 | 1.57e-01 | 6.27e-01 | 1.57e-01 | 1.57e-01 | 9.82e-01 | 1.57e-01 | 4.88e-06 | 5.93e-01 | 4.13e-08 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **4.44e-01** | 6.67e-01 | 3.09e-07 | 3.25e-01 | 6.75e-06 | 0 | 33 | 0 |
| DropWave ° | 6.38e-02 | 2.14e-01 | 6.38e-02 | 6.38e-02 | 5.22e-01 | **6.38e-02** | 6.38e-02 | 5.52e-01 | **6.38e-02** | 0 | 1.75e-01 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -6.37e+03 | -7.09e+03 | -7.05e+03 | -5.44e+03 | -5.66e+03 | -5.64e+03 | -5.47e+03 | -5.64e+03 | -5.67e+03 | 5.47e+02 | 7.03e+02 | 6.97e+02 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 9.86e-03 | 0 | 0 | 1.16e-01 | 7.69e-03 | 5.09e-03 | 1.44e-01 | 1.46e-02 | 5.75e-03 | 1.13e-01 | 1.68e-02 | 53 | 0 | 47 |
| Infinity ° | 0 | 0 | 0 | 0 | 5.64e-08 | 0 | 0 | 1.71e-07 | 0 | 0 | 2.09e-07 | 0 | 100 | 20 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| LennardJones ‡ | -3.00e+00 | -3.00e+00 | -3.00e+00 | -3.00e+00 | **-3.00e+00** | -3.00e+00 | -2.99e+00 | **-3.00e+00** | -3.00e+00 | 1.37e-02 | 0 | 9.34e-04 | – | – | – |
| Levy03 | 2.11e-06 | 0 | 1.07e-08 | 3.85e-06 | 0 | 3.28e-08 | 8.34e-03 | 1.87e-01 | 8.36e-03 | 2.20e-02 | 5.27e-01 | 2.21e-02 | 0 | 87 | 0 |
| Mishra01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Mishra02 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 2.15e-08 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra07 ‡ | 2.48e+01 | 0 | 5.07e+00 | 8.40e+03 | 1.88e+04 | 4.57e+02 | 1.37e+05 | 6.08e+05 | 7.59e+03 | 2.74e+05 | 1.39e+06 | 1.73e+04 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 0 | 0 | 0 | 4.33e-08 | 2.96e-08 | 5.31e-08 | 6.96e-08 | 9.42e-08 | 1.59e-07 | 53 | 67 | 87 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| OddSquare ‡ | -7.39e-01 | -8.62e-03 | -7.42e-01 | -5.38e-01 | -1.14e-10 | -5.40e-01 | -5.00e-01 | -7.25e-04 | -5.33e-01 | 2.70e-01 | 2.22e-03 | 2.29e-01 | – | – | – |
| Parsopoulos ‡ | 1.78e-10 | 3.75e-33 | 1.56e-12 | 5.04e-09 | 3.75e-33 | 1.68e-09 | 6.21e-08 | 1.47e-32 | 1.22e-06 | 1.17e-07 | 1.65e-32 | 4.68e-06 | – | – | – |
| Qing | 2.89e-02 | 0 | 1.71e-04 | 9.81e-01 | **0** | 9.49e-01 | 5.41e+00 | **0** | 2.61e+00 | 8.73e+00 | 0 | 4.51e+00 | 0 | 100 | 0 |
| Quartic † | 6.61e-05 | 9.99e-04 | 1.12e-04 | 1.97e-04 | 3.29e-03 | 2.41e-04 | 2.42e-04 | 1.35e-02 | 2.79e-04 | 1.66e-04 | 2.19e-02 | 1.46e-04 | 0 | 0 | 0 |
| Quintic | 3.68e-02 | 0 | 1.39e-03 | 5.20e-02 | **0** | 8.06e-03 | 4.37e-01 | **0** | 8.30e-01 | 1.09e+00 | 0 | 1.69e+00 | 0 | 100 | 0 |
| Rana ‡ | -3.76e+03 | -4.21e+03 | -3.92e+03 | -3.10e+03 | **-4.15e+03** | -3.58e+03 | -3.17e+03 | **-4.08e+03** | -3.43e+03 | 2.95e+02 | 2.36e+02 | 3.72e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 3.00e-01 | 9.99e-02 | 9.99e-02 | 1.30e+00 | 9.99e-02 | 9.99e-02 | 1.73e+00 | 9.99e-02 | 0 | 1.31e+00 | 0 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.55e-06 | 0 | 0 | 3.91e-03 | 0 | 0 | 5.83e-02 | 0 | 0 | 1.85e-01 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.00e+00 | 0 | 0 | 7.73e+00 | 0 | 100 | 93 | 100 |
| ZeroSum ° | 1.15e+00 | 0 | 1.11e+00 | 1.69e+00 | **0** | 1.27e+00 | 1.70e+00 | **0** | 1.29e+00 | 2.92e-01 | 0 | 1.33e-01 | 0 | 100 | 0 |
| **D = 20** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Ackley01 ° | 0 | 9.02e+00 | 0 | 0 | 1.46e+01 | 0 | 0 | 1.40e+01 | 0 | 0 | 3.37e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 0 | 2.74e-05 | 4.62e-05 | 1.62e-08 | 3.55e-04 | 1.16e-04 | 5.58e-08 | 4.83e-04 | 80 | 87 | 33 |
| Alpine02 ‡ | -2.03e+08 | -3.46e+07 | -2.03e+08 | -3.92e+06 | -7.49e+06 | -3.46e+07 | -3.52e+07 | -8.43e+06 | -5.71e+07 | 5.97e+07 | 8.24e+06 | 5.55e+07 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.13e+00 | 0 | 0 | 8.26e+00 | 0 | 100 | 93 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| CosineMixture | 9.53e-02 | 0 | 0 | 9.04e-01 | **0** | 2.15e-02 | 7.58e-01 | **0** | 3.36e-01 | 4.41e-01 | 0 | 5.08e-01 | 0 | 100 | 7 |
| Csendes ° | 0 | 1.44e-08 | 0 | 0 | 3.78e-07 | 0 | 0 | 4.45e-07 | 0 | 0 | 4.00e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.54e-01 | 2.26e-01 | 2.99e-01 | 3.76e-01 | 3.44e-01 | 3.35e-01 | 3.76e-01 | 3.37e-01 | 3.41e-01 | 1.29e-02 | 3.89e-02 | 3.42e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.57e-01 | 1.41e+00 | 1.57e-01 | 6.27e-01 | 2.51e+00 | 6.27e-01 | 5.95e-01 | 3.23e+00 | 5.01e-01 | 1.21e-01 | 1.22e+00 | 2.15e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | **6.67e-01** | 6.67e-01 | 6.67e-01 | **5.33e-01** | 6.67e-01 | 1.55e-05 | 2.76e-01 | 5.64e-05 | 0 | 20 | 0 |
| DropWave ° | 6.38e-02 | 7.11e-01 | 6.38e-02 | 6.38e-02 | 8.47e-01 | 6.38e-02 | 6.38e-02 | 8.54e-01 | 6.38e-02 | 0 | 7.07e-02 | 0 | 0 | 0 | 0 |
| EggHolder ‡ | -1.17e+04 | -1.25e+04 | -1.16e+04 | -7.90e+03 | -1.06e+04 | -9.62e+03 | -8.22e+03 | -1.08e+04 | -9.63e+03 | 1.59e+03 | 9.00e+02 | 1.06e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.06e-01 | 0 | 2.10e-03 | 1.39e-01 | 2.94e-03 | 6.22e-03 | 1.12e-01 | 6.69e-03 | 87 | 7 | 80 |
| Infinity ° | 0 | 1.44e-08 | 0 | 0 | 3.78e-07 | 0 | 0 | 4.45e-07 | 0 | 0 | 4.00e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.30e+12 | 0 | 0 | 1.28e+13 | 0 | 100 | 73 | 100 |
| LennardJones ‡ | -1.27e+01 | -1.23e+01 | -1.23e+01 | -1.16e+01 | -1.23e+01 | -1.18e+01 | -1.11e+01 | -9.89e+00 | -1.06e+01 | 1.38e+00 | 3.21e+00 | 2.53e+00 | – | – | – |
| Levy03 | 2.73e-05 | 0 | 1.13e-07 | 5.16e-02 | 0 | 3.39e-07 | 5.99e-02 | 2.41e-01 | 1.62e-02 | 5.87e-02 | 4.14e-01 | 2.78e-02 | 0 | 73 | 0 |
| Mishra01 | 7.27e-02 | 0 | 5.40e-03 | 1.32e-01 | **0** | 7.52e-03 | 4.12e+00 | **0** | 7.99e+00 | 1.19e+01 | 0 | 1.99e+01 | 0 | 100 | 0 |
| Mishra02 | 9.32e-02 | 4.53e-08 | 6.00e-03 | 2.17e-01 | **4.53e-08** | 1.98e-02 | 3.03e+00 | **4.53e-08** | 2.98e+00 | 5.93e+00 | 0 | 5.17e+00 | 0 | 0 | 0 |
| Mishra07 ‡ | 6.93e+24 | 0 | 1.64e+23 | 4.11e+28 | 5.16e+28 | 2.15e+26 | 1.33e+29 | 2.54e+29 | 2.52e+29 | 2.51e+29 | 4.55e+29 | 9.73e+29 | – | – | – |
| Mishra11 ° | 0 | 0 | 0 | 1.12e-08 | 0 | 0 | 9.70e-08 | 4.15e-08 | 0 | 1.58e-07 | 9.57e-08 | 0 | 40 | 60 | 80 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| OddSquare ‡ | -3.90e-01 | -2.87e-31 | -1.51e-01 | -4.22e-02 | -2.79e-52 | -1.09e-01 | -1.20e-01 | -2.09e-32 | -7.60e-02 | 1.46e-01 | 7.39e-32 | 5.77e-02 | – | – | – |
| Parsopoulos ‡ | 3.86e-10 | 3.75e-33 | 3.55e-11 | 3.23e-09 | 1.87e-32 | 2.38e-09 | 4.77e-06 | 7.47e-07 | 5.27e-09 | 1.82e-05 | 2.89e-06 | 8.13e-09 | – | – | – |
| Qing | 1.71e+01 | 0 | 2.54e+01 | 1.06e+02 | **0** | 1.08e+02 | 1.58e+02 | **0** | 1.20e+02 | 1.29e+02 | 0 | 8.24e+01 | 0 | 100 | 0 |
| Quartic † | 2.25e-04 | 5.42e-03 | 2.19e-04 | 4.04e-04 | 9.26e-02 | 5.00e-04 | 4.41e-04 | 1.73e-01 | 5.44e-04 | 2.44e-04 | 2.25e-01 | 1.95e-04 | 0 | 0 | 0 |
| Quintic | 4.67e-01 | 0 | 1.72e-02 | 4.37e+00 | **0** | 4.04e+00 | 7.02e+00 | **4.58e-05** | 4.07e+00 | 7.21e+00 | 1.54e-04 | 3.64e+00 | 0 | 73 | 0 |
| Rana ‡ | -5.26e+03 | -8.93e+03 | -6.19e+03 | -4.27e+03 | **-8.78e+03** | -5.36e+03 | -4.39e+03 | **-8.64e+03** | -5.25e+03 | 5.03e+02 | 4.10e+02 | 6.03e+02 | – | – | – |
| Salomon ° | 9.99e-02 | 1.60e+00 | 9.99e-02 | 9.99e-02 | 5.90e+00 | 9.99e-02 | 9.99e-02 | 5.94e+00 | 1.40e-01 | 0 | 2.49e+00 | 5.07e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 9.16e-02 | 0 | 0 | 1.08e+01 | 0 | 0 | 1.69e+03 | 0 | 0 | 6.06e+03 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 6.90e-02 | 0 | 0 | 4.27e-01 | 0 | 0 | 6.03e-01 | 0 | 0 | 4.95e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 0 | 0 | 0 | 7.43e-04 | 0 | 0 | 1.37e+01 | 0 | 0 | 3.27e+01 | 0 | 100 | 7 | 100 |
| ZeroSum ° | 1.09e+00 | 0 | 1.09e+00 | 1.68e+00 | **0** | 1.33e+00 | 1.74e+00 | **0** | 1.39e+00 | 4.57e-01 | 0 | 2.53e-01 | 0 | 100 | 0 |
| **D = 30** | | | | | | | | | | | | | | | |
| AMGM ° | 0 | 0 | 0 | 3.79e-08 | 0 | 0 | 5.82e-08 | 0 | 0 | 5.10e-08 | 0 | 0 | 13 | 100 | 100 |
| Ackley01 ° | 0 | 1.07e+01 | 0 | 0 | 1.59e+01 | 0 | 0 | 1.54e+01 | 0 | 0 | 2.51e+00 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 0 | 0 | 0 | 4.41e-07 | 3.07e-05 | 1.02e-04 | 7.25e-03 | 1.37e-04 | 2.16e-04 | 2.81e-02 | 1.76e-04 | 67 | 27 | 27 |
| Alpine02 ‡ | -7.55e+11 | -1.83e+11 | -1.74e+12 | -6.74e+08 | -3.05e+10 | -3.86e+10 | -8.51e+10 | -3.93e+10 | -1.84e+11 | 2.16e+11 | 4.88e+10 | 4.48e+11 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.67e-01 | 0 | 0 | 7.04e-01 | 0 | 100 | 87 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| Cigar ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.33e+03 | 0 | 0 | 3.52e+03 | 0 | 100 | 87 | 100 |
| CosineMixture | 5.61e-01 | 0 | 1.86e-02 | 1.46e+00 | **0** | 1.17e+00 | 1.81e+00 | **0** | 1.51e+00 | 8.94e-01 | 0 | 1.14e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 4.51e-08 | 0 | 0 | 7.48e-07 | 0 | 0 | 7.95e-07 | 0 | 0 | 3.63e-07 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.58e-01 | 2.37e-01 | 2.75e-01 | 4.16e-01 | 3.60e-01 | 3.43e-01 | 4.10e-01 | 3.59e-01 | 3.55e-01 | 3.16e-02 | 4.22e-02 | 4.97e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 6.27e-01 | 3.92e+00 | 6.27e-01 | 1.41e+00 | 5.64e+00 | **6.27e-01** | 1.34e+00 | 6.49e+00 | **6.79e-01** | 8.90e-01 | 2.49e+00 | 2.02e-01 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 0 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.67e-01 | 6.10e+00 | 6.67e-01 | 4.78e-07 | 2.11e+01 | 2.17e-06 | 0 | 7 | 0 |
| DropWave ° | 6.38e-02 | 9.08e-01 | 6.38e-02 | 6.38e-02 | 9.52e-01 | 6.38e-02 | 8.38e-02 | 9.45e-01 | 1.24e-01 | 5.30e-02 | 1.73e-02 | 7.63e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -1.54e+04 | -1.70e+04 | -1.46e+04 | -1.00e+04 | **-1.56e+04** | -1.30e+04 | -1.02e+04 | **-1.53e+04** | -1.26e+04 | 3.00e+03 | 1.29e+03 | 1.89e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.93e-04 | 0 | 0 | 1.52e-03 | 0 | 100 | 93 | 100 |
| Griewank ° | 0 | 0 | 0 | 0 | 1.20e-01 | 0 | 3.05e-03 | 1.52e-01 | 3.64e-03 | 6.79e-03 | 1.90e-01 | 1.00e-02 | 80 | 20 | 80 |
| Infinity ° | 0 | 4.51e-08 | 0 | 0 | 7.48e-07 | 0 | 0 | 7.95e-07 | 0 | 0 | 3.63e-07 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3.09e+21 | 0 | 0 | 1.20e+22 | 0 | 100 | 53 | 100 |
| LennardJones ‡ | -2.43e+01 | -2.64e+01 | -2.71e+01 | -2.21e+01 | -1.97e+01 | -2.35e+01 | -2.13e+01 | -1.88e+01 | -2.40e+01 | 3.33e+00 | 4.96e+00 | 1.63e+00 | – | – | – |
| Levy03 | 6.29e-02 | 0 | 8.48e-07 | 1.92e-01 | 0 | 1.88e-01 | 2.37e-01 | 3.79e-01 | 1.70e-01 | 1.57e-01 | 1.02e+00 | 1.17e-01 | 0 | 67 | 0 |
| Mishra01 | 3.01e-01 | 0 | 2.45e-02 | 7.79e+00 | **0** | 6.60e+00 | 1.66e+01 | **0** | 1.45e+01 | 2.77e+01 | 0 | 2.27e+01 | 0 | 100 | 0 |
| Mishra02 | 4.67e-01 | 6.92e-08 | 2.06e-02 | 1.92e+00 | 6.92e-08 | 1.92e+00 | 1.00e+01 | 5.97e-01 | 2.66e+01 | 2.05e+01 | 1.84e+00 | 5.39e+01 | 0 | 0 | 0 |
| Mishra07 § | 6.99e+64 | 6.98e+64 | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 6.99e+64 | **6.98e+64** | 6.98e+64 | 2.62e+61 | 1.21e+49 | 1.76e+60 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.78e-08 | 0 | 1.34e-08 | 2.52e-07 | 8.82e-08 | 7.68e-08 | 3.72e-07 | 1.91e-07 | 1.12e-07 | 33 | 60 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 8.87e+00 | 0 | 0 | 3.44e+01 | 0 | 100 | 93 | 100 |
| Parsopoulos ‡ | 2.32e-10 | 3.75e-33 | 1.00e-12 | 2.64e-08 | 3.37e-32 | 2.79e-09 | 4.23e-06 | 4.21e-31 | 6.98e-06 | 1.09e-05 | 9.21e-31 | 2.15e-05 | – | – | – |
| Qing | 2.68e+02 | 0 | 2.20e+02 | 1.33e+03 | **0** | 9.64e+02 | 1.21e+03 | **0** | 1.04e+03 | 6.05e+02 | 0 | 5.96e+02 | 0 | 100 | 0 |
| Quartic † | 2.52e-04 | 8.41e-02 | 1.21e-04 | 6.72e-04 | 5.75e-01 | 7.09e-04 | 6.85e-04 | 7.13e-01 | 7.17e-04 | 2.40e-04 | 5.98e-01 | 3.42e-04 | 0 | 0 | 0 |
| Quintic | 1.68e+00 | 0 | 4.03e+00 | 1.53e+01 | **4.07e-06** | 1.20e+01 | 1.45e+01 | **1.97e-02** | 1.12e+01 | 4.94e+00 | 7.61e-02 | 6.20e+00 | 0 | 7 | 0 |
| Rana ‡ | -7.89e+03 | -1.35e+04 | -7.65e+03 | -5.30e+03 | **-1.27e+04** | -5.14e+03 | -5.46e+03 | **-1.28e+04** | -5.65e+03 | 8.61e+02 | 6.05e+02 | 1.14e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 4.80e+00 | 9.99e-02 | 9.99e-02 | 1.00e+01 | 2.00e-01 | 1.40e-01 | 1.00e+01 | 1.67e-01 | 5.07e-02 | 3.37e+00 | 4.88e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 2.42e+01 | 0 | 0 | 5.13e+03 | 0 | 0 | 1.02e+07 | 0 | 0 | 3.90e+07 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 1.48e+00 | 0 | 0 | 2.90e+00 | 0 | 0 | 2.85e+00 | 0 | 0 | 9.97e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 6.49e-01 | 0 | 0 | 2.16e+01 | 0 | 0 | 2.02e+01 | 0 | 0 | 1.90e+01 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.07e+00 | 0 | 1.01e+00 | 1.84e+00 | **0** | 1.36e+00 | 1.98e+00 | **1.33e-01** | 1.37e+00 | 6.93e-01 | 3.52e-01 | 1.97e-01 | 0 | 87 | 0 |
| **D = 50** | | | | | | | | | | | | | | | |
| AMGM ° | 7.81e-08 | 0 | 0 | 1.11e-06 | 0 | 0 | 9.99e-07 | 0 | 0 | 6.30e-07 | 0 | 0 | 0 | 87 | 100 |
| Ackley01 ° | 0 | 1.53e+01 | 0 | 0 | 1.74e+01 | 0 | 0 | 1.72e+01 | 0 | 0 | 9.45e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 3.14e-05 | 0 | 0 | 4.83e-03 | 0 | 4.40e-05 | 5.01e-01 | 4.04e-04 | 1.58e-04 | 1.04e+00 | 7.85e-04 | 87 | 0 | 53 |
| Alpine02 ‡ | -1.45e+17 | -1.08e+18 | -5.84e+17 | -1.86e+12 | -2.31e+17 | -9.16e+16 | -1.33e+16 | -3.52e+17 | -1.44e+17 | 3.72e+16 | 3.81e+17 | 1.95e+17 | – | – | – |
| Brown ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4.48e-01 | 0 | 0 | 8.97e-01 | 0 | 100 | 53 | 100 |
| ChungReynolds ° | 0 | 0 | 0 | 0 | 6.38e-05 | 0 | 0 | 5.95e+04 | 0 | 0 | 2.19e+05 | 0 | 100 | 40 | 100 |
| Cigar ° | 0 | 3.26e-03 | 0 | 0 | 1.00e+04 | 0 | 0 | 8.64e+06 | 0 | 0 | 1.85e+07 | 0 | 100 | 0 | 100 |
| CosineMixture | 2.26e+00 | 0 | 1.24e+00 | 3.98e+00 | **0** | 4.05e+00 | 3.95e+00 | **0** | 3.86e+00 | 1.31e+00 | 0 | 1.46e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.77e-07 | 0 | 0 | 1.35e-06 | 0 | 0 | 2.67e-05 | 0 | 0 | 9.87e-05 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 3.74e-01 | 3.01e-01 | 3.43e-01 | 4.48e-01 | 3.54e-01 | 3.73e-01 | 4.54e-01 | 3.51e-01 | 3.80e-01 | 4.72e-02 | 3.12e-02 | 3.81e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.41e+00 | 1.00e+01 | 1.16e+00 | 2.51e+00 | 1.00e+01 | 1.41e+00 | 3.75e+00 | 1.11e+01 | 2.93e+00 | 2.09e+00 | 1.35e+00 | 1.90e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 1.19e+00 | 6.67e-01 | 6.67e-01 | 8.76e+00 | 6.67e-01 | 6.67e-01 | 4.34e+01 | 6.67e-01 | 3.40e-07 | 8.81e+01 | 4.20e-06 | 0 | 0 | 0 |
| DropWave ° | 6.38e-02 | 9.52e-01 | 2.14e-01 | 2.14e-01 | 9.73e-01 | 2.14e-01 | 1.74e-01 | 9.72e-01 | 2.25e-01 | 6.89e-02 | 7.76e-03 | 4.29e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.11e+04 | -2.70e+04 | -2.28e+04 | -1.03e+04 | **-2.23e+04** | -1.91e+04 | -1.20e+04 | **-2.27e+04** | -1.84e+04 | 4.16e+03 | 2.35e+03 | 3.39e+03 | – | – | – |
| Exponential ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2.98e-03 | 0 | 0 | 1.15e-02 | 0 | 100 | 80 | 100 |
| Griewank ° | 0 | 3.94e-02 | 0 | 0 | 4.94e-01 | 0 | 3.30e-03 | 6.01e-01 | 9.66e-04 | 5.74e-03 | 6.12e-01 | 3.74e-03 | 73 | 0 | 93 |
| Infinity ° | 0 | 1.77e-07 | 0 | 0 | 1.35e-06 | 0 | 0 | 2.67e-05 | 0 | 0 | 9.87e-05 | 0 | 100 | 0 | 100 |
| Katsuura ° | 0 | 0 | 0 | 0 | 4.82e+12 | 0 | 0 | 6.73e+23 | 0 | 0 | 2.03e+24 | 0 | 100 | 7 | 100 |
| LennardJones ‡ | -4.07e+01 | -4.58e+01 | -4.90e+01 | -3.22e+01 | -2.81e+01 | **-4.38e+01** | -2.96e+01 | -2.99e+01 | **-4.38e+01** | 8.98e+00 | 6.15e+00 | 3.58e+00 | – | – | – |
| Levy03 | 4.39e-01 | 0 | 3.58e-01 | 7.70e-01 | 2.42e-08 | 6.80e-01 | 8.84e-01 | 7.27e-01 | 8.25e-01 | 3.80e-01 | 1.63e+00 | 3.71e-01 | 0 | 33 | 0 |
| Mishra01 | 3.92e+00 | 0 | 1.84e+00 | 2.32e+03 | **0** | 7.19e+01 | 2.41e+04 | **1.40e+00** | 6.02e+03 | 5.63e+04 | 2.90e+00 | 1.55e+04 | 0 | 80 | 0 |
| Mishra02 | 3.13e+01 | 1.17e-07 | 1.54e-01 | 1.60e+02 | **1.17e-07** | 1.35e+02 | 1.35e+04 | **1.53e+00** | 8.99e+03 | 3.67e+04 | 2.87e+00 | 1.89e+04 | 0 | 0 | 0 |
| Mishra07 § | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 9.25e+128 | 1.59e+113 | 1.59e+113 | 1.59e+113 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.21e-07 | 1.32e-08 | 2.49e-08 | 4.65e-07 | 1.14e-07 | 9.56e-08 | 6.35e-07 | 2.15e-07 | 1.93e-07 | 20 | 47 | 33 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 0 | 0 | 0 | 2.47e+02 | 0 | 0 | 3.08e+02 | 0 | 0 | 2.45e+02 | 0 | 100 | 7 | 100 |
| Parsopoulos ‡ | 6.74e-11 | 3.75e-33 | 6.23e-11 | 2.28e-07 | 1.87e-32 | 6.22e-09 | 2.82e-05 | 5.66e-32 | 2.10e-08 | 5.78e-05 | 1.23e-31 | 5.30e-08 | – | – | – |
| Qing | 3.85e+03 | 2.37e-04 | 3.83e+03 | 8.88e+03 | 1.68e-01 | 7.31e+03 | 8.97e+03 | 1.03e+04 | 7.62e+03 | 3.24e+03 | 3.97e+04 | 2.92e+03 | 0 | 0 | 0 |
| Quartic † | 5.43e-04 | 6.45e-01 | 6.74e-04 | 9.39e-04 | 3.78e+00 | 1.42e-03 | 1.04e-03 | 7.87e+00 | 1.49e-03 | 4.53e-04 | 1.01e+01 | 5.54e-04 | 0 | 0 | 0 |
| Quintic | 2.71e+01 | 1.87e-05 | 1.87e+01 | 3.57e+01 | 1.03e-01 | 3.98e+01 | 3.95e+01 | 1.61e+02 | 4.21e+01 | 1.04e+01 | 4.94e+02 | 1.51e+01 | 0 | 0 | 0 |
| Rana ‡ | -9.51e+03 | -2.23e+04 | -1.18e+04 | -6.32e+03 | **-2.12e+04** | -6.16e+03 | -6.55e+03 | **-2.08e+04** | -7.41e+03 | 1.04e+03 | 1.06e+03 | 2.36e+03 | – | – | – |
| Salomon ° | 9.99e-02 | 1.13e+01 | 2.00e-01 | 2.00e-01 | 1.64e+01 | 2.00e-01 | 1.87e-01 | 1.67e+01 | 2.13e-01 | 3.52e-02 | 3.29e+00 | 3.52e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 1.25e+09 | 0 | 0 | 4.61e+11 | 0 | 0 | 2.06e+17 | 0 | 0 | 6.62e+17 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 3.64e+00 | 0 | 0 | 5.24e+00 | 0 | 0 | 5.20e+00 | 0 | 0 | 7.85e-01 | 0 | 100 | 0 | 100 |
| Zacharov ° | 0 | 6.67e+01 | 0 | 0 | 2.14e+02 | 0 | 0 | 2.32e+02 | 0 | 0 | 9.49e+01 | 0 | 100 | 0 | 100 |
| ZeroSum ° | 1.17e+00 | 0 | 1.04e+00 | 1.86e+00 | **0** | 1.34e+00 | 2.14e+00 | **1.33e-01** | 1.35e+00 | 6.34e-01 | 3.52e-01 | 2.49e-01 | 0 | 87 | 0 |
| **D = 80** | | | | | | | | | | | | | | | |
| AMGM ° | 1.42e-06 | 0 | 0 | 2.70e-06 | 4.53e-07 | **0** | 4.47e-06 | 1.96e-04 | **0** | 4.16e-06 | 7.49e-04 | 0 | 0 | 20 | 100 |
| Ackley01 ° | 0 | 1.68e+01 | 0 | 0 | 1.80e+01 | 0 | 0 | 1.78e+01 | 0 | 0 | 4.75e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 3.48e-02 | 0 | 0 | 4.76e+00 | 0 | 4.59e-05 | 4.90e+00 | 1.80e-04 | 1.47e-04 | 2.75e+00 | 3.62e-04 | 80 | 0 | 73 |
| Alpine02 ‡ | -1.30e+22 | -4.33e+27 | -7.32e+26 | -1.92e+14 | -5.42e+25 | -4.06e+24 | -1.77e+21 | -5.24e+26 | -8.80e+25 | 3.72e+21 | 1.11e+27 | 1.98e+26 | – | – | – |
| Brown ° | 0 | 1.79e-01 | 0 | 0 | 7.35e+00 | 0 | 0 | 9.76e+00 | 0 | 0 | 1.03e+01 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 6.38e-01 | 0 | 0 | 5.11e+05 | 0 | 0 | 1.05e+07 | 0 | 0 | 2.73e+07 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 7.59e+04 | 0 | 0 | 1.02e+08 | 0 | 0 | 6.84e+08 | 0 | 0 | 1.07e+09 | 0 | 100 | 0 | 100 |
| CosineMixture | 8.86e+00 | 0 | 7.58e+00 | 1.22e+01 | **0** | 1.08e+01 | 1.15e+01 | **0** | 1.04e+01 | 1.60e+00 | 0 | 1.82e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 2.67e-06 | 0 | 0 | 7.46e-05 | 0 | 0 | 1.89e-03 | 0 | 0 | 4.25e-03 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.01e-01 | 3.28e-01 | 3.65e-01 | 4.31e-01 | **3.64e-01** | 3.96e-01 | 4.47e-01 | **3.70e-01** | 3.99e-01 | 4.57e-02 | 2.54e-02 | 3.39e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.00e+01 | 1.90e+01 | 3.92e+00 | 1.27e+01 | 2.26e+01 | 1.27e+01 | 1.32e+01 | 2.27e+01 | 1.11e+01 | 2.44e+00 | 3.89e+00 | 4.16e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 7.25e+01 | 6.67e-01 | 6.67e-01 | 8.30e+02 | 6.67e-01 | 6.67e-01 | 1.18e+04 | 6.67e-01 | 2.64e-06 | 2.97e+04 | 3.16e-07 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.80e-01 | 2.14e-01 | 2.14e-01 | 9.86e-01 | 2.14e-01 | 2.25e-01 | 9.86e-01 | 2.36e-01 | 4.29e-02 | 2.78e-03 | 5.85e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.81e+04 | -3.74e+04 | -2.99e+04 | -1.18e+04 | **-3.20e+04** | -2.47e+04 | -1.65e+04 | **-3.23e+04** | -2.14e+04 | 6.51e+03 | 2.39e+03 | 6.78e+03 | – | – | – |
| Exponential ° | 0 | 9.73e-05 | 0 | 0 | 1.38e-02 | 0 | 0 | 7.65e-02 | 0 | 0 | 1.14e-01 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 5.57e-02 | 0 | 0 | 7.96e-01 | 0 | 0 | 1.11e+00 | 3.04e-03 | 0 | 8.63e-01 | 5.43e-03 | 100 | 0 | 73 |
| Infinity ° | 0 | 2.67e-06 | 0 | 0 | 7.46e-05 | 0 | 0 | 1.89e-03 | 0 | 0 | 4.25e-03 | 0 | 100 | 0 | 100 |
| Levy03 | 1.28e+00 | 5.88e-03 | 1.37e+00 | 2.85e+00 | 4.01e+00 | 2.31e+00 | 2.75e+00 | 6.22e+00 | 2.43e+00 | 9.45e-01 | 7.16e+00 | 6.91e-01 | 0 | 0 | 0 |
| Mishra01 | 7.36e+09 | 0 | 6.57e+05 | 1.26e+13 | **0** | 1.95e+09 | 1.30e+16 | **9.67e+00** | 5.43e+10 | 4.52e+16 | 2.14e+01 | 1.05e+11 | 0 | 67 | 0 |
| Mishra02 | 3.97e+07 | 1.89e-07 | 6.89e+05 | 3.47e+12 | **1.89e-07** | 9.38e+08 | 7.22e+14 | **1.48e+02** | 9.75e+13 | 2.58e+15 | 5.52e+02 | 3.78e+14 | 0 | 0 | 0 |
| Mishra07 § | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 5.12e+237 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 1.40e-07 | 0 | 2.74e-08 | 5.57e-07 | 1.68e-08 | 2.29e-07 | 1.26e-06 | 2.41e-08 | 5.92e-07 | 13 | 60 | 40 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 1.09e+03 | 0 | 0 | 1.50e+03 | 0 | 0 | 1.90e+03 | 0 | 0 | 1.19e+03 | 0 | 100 | 0 | 100 |
| Parsopoulos ‡ | 3.58e-11 | 3.75e-33 | 5.52e-12 | 1.45e-07 | 1.87e-32 | 3.26e-09 | 4.02e-06 | 9.61e-32 | 4.46e-06 | 1.45e-05 | 2.96e-31 | 1.24e-05 | – | – | – |
| Qing | 3.34e+04 | 9.20e+02 | 3.70e+04 | 5.39e+04 | 1.57e+08 | 5.27e+04 | 5.17e+04 | 1.89e+09 | 5.29e+04 | 1.02e+04 | 3.33e+09 | 6.56e+03 | 0 | 0 | 0 |
| Quartic † | 8.30e-04 | 8.69e+00 | 9.20e-04 | 1.89e-03 | 2.02e+01 | 1.90e-03 | 1.95e-03 | 3.61e+01 | 2.09e-03 | 7.88e-04 | 3.60e+01 | 8.99e-04 | 0 | 0 | 0 |
| Quintic | 7.73e+01 | 2.94e+00 | 8.16e+01 | 9.90e+01 | 1.71e+02 | 9.86e+01 | 9.80e+01 | 2.10e+03 | 1.06e+02 | 1.22e+01 | 4.60e+03 | 1.99e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.27e+04 | -3.33e+04 | -1.78e+04 | -7.82e+03 | **-3.00e+04** | -7.70e+03 | -8.12e+03 | **-3.06e+04** | -9.73e+03 | 1.54e+03 | 1.29e+03 | 3.97e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 1.90e+01 | 2.00e-01 | 2.00e-01 | 2.46e+01 | 3.00e-01 | 2.20e-01 | 2.52e+01 | 2.73e-01 | 4.14e-02 | 3.58e+00 | 4.58e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 8.13e+15 | 0 | 0 | 1.07e+23 | 0 | 0 | 5.34e+32 | 0 | 0 | 1.84e+33 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 0 | 5.03e+00 | 0 | 4.03e-05 | 6.13e+00 | 1.67e-07 | 2.13e-02 | 6.24e+00 | 3.85e-06 | 4.67e-02 | 6.40e-01 | 9.65e-06 | 27 | 0 | 13 |
| Zacharov ° | 1.00e-04 | 5.22e+02 | 1.12e-06 | 3.58e-03 | 7.57e+02 | **6.06e-05** | 1.11e-02 | 7.76e+02 | **8.45e-05** | 1.68e-02 | 1.51e+02 | 1.03e-04 | 0 | 0 | 0 |
| ZeroSum ° | 1.36e+00 | 0 | 1.26e+00 | 2.36e+00 | **0** | 1.42e+00 | 2.38e+00 | **0** | 1.53e+00 | 6.94e-01 | 0 | 2.49e-01 | 0 | 100 | 0 |
| **D = 120** | | | | | | | | | | | | | | | |
| AMGM ° | 2.82e-06 | 3.12e-05 | 0 | 6.54e-06 | 2.42e-04 | **0** | 6.67e-06 | 2.16e-04 | **0** | 2.30e-06 | 2.05e-04 | 0 | 0 | 0 | 100 |
| Ackley01 ° | 0 | 1.75e+01 | 0 | 0 | 1.84e+01 | 0 | 0 | 1.85e+01 | 0 | 0 | 8.49e-01 | 0 | 100 | 0 | 100 |
| Alpine01 ° | 0 | 8.25e+00 | 0 | 0 | 1.51e+01 | 0 | 0 | 1.54e+01 | 2.02e-04 | 0 | 5.75e+00 | 6.52e-04 | 100 | 0 | 60 |
| Alpine02 ‡ | -1.15e+31 | -1.47e+41 | -4.61e+37 | -6.05e+27 | **-1.30e+38** | -5.40e+34 | -7.85e+29 | **-2.21e+40** | -3.52e+36 | 2.96e+30 | 4.67e+40 | 1.18e+37 | – | – | – |
| Brown ° | 0 | 9.70e+00 | 0 | 0 | 3.69e+01 | 0 | 0 | 3.67e+01 | 0 | 0 | 2.08e+01 | 0 | 100 | 0 | 100 |
| ChungReynolds ° | 0 | 4.15e+05 | 0 | 0 | 4.04e+07 | 0 | 0 | 8.12e+07 | 0 | 0 | 1.08e+08 | 0 | 100 | 0 | 100 |
| Cigar ° | 0 | 2.84e+08 | 0 | 0 | 5.70e+09 | 0 | 0 | 6.16e+09 | 0 | 0 | 4.88e+09 | 0 | 100 | 0 | 100 |
| CosineMixture | 2.01e+01 | 0 | 1.63e+01 | 2.49e+01 | **0** | 2.25e+01 | 2.43e+01 | **0** | 2.23e+01 | 2.29e+00 | 0 | 2.95e+00 | 0 | 100 | 0 |
| Csendes ° | 0 | 1.80e-05 | 0 | 0 | 1.11e-02 | 0 | 0 | 8.20e-02 | 0 | 0 | 1.74e-01 | 0 | 100 | 0 | 100 |
| Deb01 ‡ | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | -5.27e-92 | 1.41e-107 | 1.41e-107 | 1.41e-107 | – | – | – |
| Deceptive | 4.25e-01 | 3.17e-01 | 3.78e-01 | 4.54e-01 | **3.71e-01** | 4.06e-01 | 4.79e-01 | **3.72e-01** | 4.19e-01 | 5.37e-02 | 3.56e-02 | 5.20e-02 | 0 | 0 | 0 |
| DeflectedCorrugatedSpring | 1.90e+01 | 2.65e+01 | 1.27e+01 | 2.65e+01 | 3.52e+01 | **2.26e+01** | 2.77e+01 | 3.48e+01 | **2.08e+01** | 4.54e+00 | 5.17e+00 | 4.65e+00 | 0 | 0 | 0 |
| DixonPrice | 6.67e-01 | 5.82e+03 | 6.67e-01 | 6.67e-01 | 1.14e+05 | **6.67e-01** | 6.67e-01 | 1.89e+05 | **6.67e-01** | 9.45e-07 | 2.16e+05 | 6.67e-07 | 0 | 0 | 0 |
| DropWave ° | 2.14e-01 | 9.89e-01 | 2.14e-01 | 2.14e-01 | 9.92e-01 | 3.81e-01 | 2.36e-01 | 9.92e-01 | 3.36e-01 | 5.85e-02 | 1.44e-03 | 7.61e-02 | 0 | 0 | 0 |
| EggHolder ‡ | -2.86e+04 | -5.30e+04 | -3.89e+04 | -1.62e+04 | **-4.83e+04** | -3.41e+04 | -1.90e+04 | **-4.73e+04** | -3.34e+04 | 6.53e+03 | 4.75e+03 | 5.10e+03 | – | – | – |
| Exponential ° | 0 | 7.60e-02 | 0 | 0 | 1.99e-01 | 0 | 0 | 2.43e-01 | 0 | 0 | 1.17e-01 | 0 | 100 | 0 | 100 |
| Griewank ° | 0 | 1.68e+00 | 0 | 0 | 2.29e+00 | 0 | 0 | 3.05e+00 | 2.24e-03 | 0 | 1.44e+00 | 5.93e-03 | 100 | 0 | 87 |
| Infinity ° | 0 | 1.80e-05 | 0 | 0 | 1.11e-02 | 0 | 0 | 8.20e-02 | 0 | 0 | 1.74e-01 | 0 | 100 | 0 | 100 |
| Levy03 | 5.53e+00 | 1.32e+01 | 5.52e+00 | 6.65e+00 | 3.13e+01 | 7.12e+00 | 6.93e+00 | 3.31e+01 | 7.45e+00 | 9.72e-01 | 1.47e+01 | 1.16e+00 | 0 | 0 | 0 |
| Mishra01 | 4.56e+23 | 0 | 6.03e+13 | 3.10e+35 | **7.00e+00** | 4.83e+22 | 2.20e+45 | **7.91e+03** | 1.53e+33 | 8.52e+45 | 3.04e+04 | 5.91e+33 | 0 | 27 | 0 |
| Mishra02 | 7.84e+25 | 2.84e-07 | 1.65e+17 | 2.65e+33 | **6.20e+01** | 4.41e+23 | 1.16e+41 | **2.87e+06** | 3.15e+32 | 4.21e+41 | 1.11e+07 | 1.22e+33 | 0 | 0 | 0 |
| Mishra11 ° | 0 | 0 | 0 | 3.55e-07 | 0 | 1.57e-08 | 4.46e-07 | 1.07e-07 | 6.19e-07 | 5.21e-07 | 3.22e-07 | 2.22e-06 | 13 | 73 | 47 |
| MultiModal ° | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 100 | 100 |
| NeedleEye ° | 0 | 3.74e+03 | 0 | 0 | 5.18e+03 | 0 | 0 | 5.13e+03 | 0 | 0 | 7.76e+02 | 0 | 100 | 0 | 100 |
| Parsopoulos ‡ | 5.53e-12 | 3.75e-33 | 1.18e-11 | 3.40e-09 | 1.87e-32 | 2.53e-09 | 8.49e-06 | 5.36e-03 | 7.67e-09 | 2.32e-05 | 2.08e-02 | 1.26e-08 | – | – | – |
| Qing | 1.83e+05 | 7.37e+07 | 1.88e+05 | 2.37e+05 | 4.41e+09 | 2.33e+05 | 2.37e+05 | 8.14e+09 | 2.35e+05 | 2.54e+04 | 1.13e+10 | 3.22e+04 | 0 | 0 | 0 |
| Quartic † | 1.19e-03 | 7.74e+01 | 1.75e-03 | 3.55e-03 | 1.28e+02 | 3.44e-03 | 3.68e-03 | 1.33e+02 | 3.60e-03 | 1.35e-03 | 4.31e+01 | 1.09e-03 | 0 | 0 | 0 |
| Quintic | 1.83e+02 | 7.52e+02 | 1.85e+02 | 2.16e+02 | 9.61e+03 | 2.31e+02 | 2.14e+02 | 1.28e+04 | 2.26e+02 | 1.50e+01 | 1.11e+04 | 1.92e+01 | 0 | 0 | 0 |
| Rana ‡ | -1.10e+04 | -4.99e+04 | -2.47e+04 | -9.40e+03 | **-4.34e+04** | -1.10e+04 | -9.36e+03 | **-4.29e+04** | -1.47e+04 | 8.95e+02 | 3.70e+03 | 7.04e+03 | – | – | – |
| Salomon ° | 2.00e-01 | 2.72e+01 | 2.00e-01 | 3.00e-01 | 3.49e+01 | 3.00e-01 | 2.60e-01 | 3.42e+01 | 2.87e-01 | 5.07e-02 | 3.17e+00 | 3.52e-02 | 0 | 0 | 0 |
| XinSheYang01 † | 0 | 7.03e+33 | 0 | 0 | 1.04e+46 | 0 | 0 | 7.74e+53 | 0 | 0 | 3.00e+54 | 0 | 100 | 0 | 100 |
| YaoLiu04 ° | 6.89e-01 | 6.21e+00 | 5.10e-03 | 1.52e+00 | 7.18e+00 | **1.40e-01** | 1.65e+00 | 7.13e+00 | **1.36e-01** | 5.89e-01 | 6.59e-01 | 8.20e-02 | 0 | 0 | 0 |
| Zacharov ° | 2.25e+00 | 1.36e+03 | 1.86e-01 | 3.16e+01 | 1.73e+03 | **1.27e+00** | 2.96e+01 | 1.83e+03 | **1.47e+00** | 1.48e+01 | 3.53e+02 | 1.21e+00 | 0 | 0 | 0 |
| ZeroSum ° | 1.24e+00 | 0 | 1.09e+00 | 2.29e+00 | **0** | 1.58e+00 | 2.37e+00 | **1.33e-01** | 1.63e+00 | 7.17e-01 | 3.52e-01 | 3.55e-01 | 0 | 87 | 0 |

```{=latex}
\endlandscape
```


```{=latex}
\landscape
```

### Engineering problems

15 runs per algorithm, 50,000 evaluations, the same seeds for the three algorithms; profiles are epochs × population. **Bold** marks median and mean only for an algorithm significantly better than both others (exact paired Wilcoxon signed-rank test, Holm within suite, dimension, profile and pair, α = 0.05); otherwise nothing is bold. Values that print alike can differ beyond the three digits shown. Best, Med., Mean and Std are statistics of the penalized value $f + 10^8 \sum \max(0, g)$ over all 15 runs, feasible or not. Feas: runs with total violation CV $\le 10^{-6}$ (%); CV: mean total violation. When both algorithms of a pair are feasible in every run the pair uses the Wilcoxon test on the objective; otherwise it uses an exact sign test on per-seed lexicographic comparisons (a feasible run beats an infeasible one; two feasible runs are compared by objective, two infeasible runs by violation). A bold result must also have the row's highest feasibility rate, above zero. * no algorithm found a feasible point in any run or profile; for these problems the comparison is by violation only and the values are not objective values.

```{=latex}
\AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{2pt}}
```

**Table A31. Engineering problems, profile 10 × 5000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 1.09e-05 | 6.25e-10 | 5.45e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 1.46e-02 | 7.02e-04 | 5.11e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.28e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.27e-02 | 1.28e-02 | 1.29e-02 | 1.29e-02 | 1.28e-02 | 1.16e-04 | 2.84e-04 | 6.16e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.58e+00 | 2.62e+00 | 2.61e+00 | 2.60e+00 | 2.63e+00 | 2.63e+00 | 5.04e-02 | 6.84e-02 | 5.65e-02 | 0 | 0 | 0 | 4.79e-05 | 6.36e-05 | 5.26e-05 |
| PVDP_4D | 6.10e+03 | 6.09e+03 | 6.07e+03 | 6.17e+03 | 6.37e+03 | **6.08e+03** | 6.26e+03 | 6.36e+03 | **6.11e+03** | 1.62e+02 | 2.41e+02 | 9.37e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.70e+00 | 1.67e+00 | 1.68e+00 | 1.72e+00 | **1.68e+00** | 1.69e+00 | 1.72e+00 | **1.68e+00** | 1.69e+00 | 1.28e-02 | 3.38e-03 | 5.84e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 5.04e-05 | 1.37e-09 | 7.66e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 5.75e+04 | 1.65e+01 | 1.29e+04 | 1.53e+05 | 1.71e+01 | 4.16e+04 | 1.71e+05 | 1.70e+01 | 5.02e+04 | 8.35e+04 | 2.50e-01 | 2.66e+04 | 0 | 0 | 0 | 1.99e-03 | 1.28e-04 | 7.56e-04 |
| RNDP_6D | -1.22e-04 | -3.56e-01 | -1.98e-04 | 5.74e+04 | -2.95e-01 | -1.42e-04 | 3.47e+05 | -1.90e-01 | 1.60e+05 | 4.94e+05 | 1.63e-01 | 2.43e+05 | 13 | 0 | 0 | 3.70e-03 | 2.47e-04 | 1.85e-03 |
| OOAUP_7D | -4.37e+03 | -4.48e+03 | -3.66e+03 | 9.18e+08 | 7.15e+02 | 2.82e+06 | 2.22e+09 | 1.52e+08 | 3.57e+08 | 3.52e+09 | 3.23e+08 | 6.82e+08 | 7 | 53 | 47 | 2.22e+01 | 1.52e+00 | 3.57e+00 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.57e+00 | 3.58e+00 | 3.56e+00 | 3.66e+00 | 3.66e+00 | 3.64e+00 | 2.20e-01 | 2.87e-01 | 1.83e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.03e+03 | 2.99e+03 | 3.01e+03 | 3.06e+03 | **3.00e+03** | 3.04e+03 | 3.06e+03 | **3.00e+03** | 3.04e+03 | 1.12e+01 | 1.98e+00 | 1.20e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 1.27e+12 | 4.61e+09 | 7.49e+11 | 3.07e+12 | 2.16e+10 | 2.65e+12 | 3.50e+12 | 3.71e+10 | 3.39e+12 | 1.69e+12 | 4.54e+10 | 2.49e+12 | 0 | 0 | 0 | 3.50e+04 | 3.71e+02 | 3.39e+04 |
| HPP_9D | 4.20e+07 | -3.11e-04 | 3.25e+01 | 1.99e+08 | 1.78e+08 | 5.71e+07 | 2.54e+08 | 6.48e+08 | 1.03e+08 | 2.22e+08 | 9.11e+08 | 1.54e+08 | 0 | 7 | 0 | 2.54e+00 | 6.48e+00 | 1.03e+00 |
| PGTDOP_9D | 5.26e-01 | 5.27e-01 | 5.27e-01 | 5.40e-01 | 5.39e-01 | 5.31e-01 | 5.44e-01 | 5.38e-01 | 5.33e-01 | 1.23e-02 | 8.03e-03 | 5.04e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 4.04e+04 | 3.90e+04 | 3.89e+04 | 4.46e+04 | 4.53e+04 | **3.94e+04** | 4.34e+04 | 4.47e+04 | **3.94e+04** | 2.70e+03 | 2.75e+03 | 2.04e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 7.07e+12 | 1.10e+11 | 5.52e+12 | 1.25e+13 | 8.70e+11 | 6.45e+12 | 1.25e+13 | 7.22e+11 | 6.83e+12 | 3.04e+12 | 3.95e+11 | 9.32e+11 | 0 | 0 | 0 | 1.25e+05 | 7.22e+03 | 6.83e+04 |
| ODIRSP_14D | 1.64e-01 | 1.03e-01 | 4.36e-01 | 1.19e+00 | 4.91e-01 | 2.69e+00 | 6.48e+06 | 6.46e+06 | 3.66e+00 | 2.51e+07 | 2.50e+07 | 3.12e+00 | 93 | 93 | 100 | 6.48e-02 | 6.46e-02 | 0 |
| BPSP_38D * | 4.11e+09 | 3.04e+09 | 2.62e+09 | 4.67e+09 | 4.02e+09 | 4.13e+09 | 4.90e+09 | 4.38e+09 | 4.11e+09 | 6.87e+08 | 1.00e+09 | 6.23e+08 | 0 | 0 | 0 | 4.90e+01 | 4.38e+01 | 4.11e+01 |
| PINBNSP_48D * | 6.42e+09 | 7.57e+09 | 6.27e+09 | 8.37e+09 | 9.54e+09 | 7.32e+09 | 8.40e+09 | 9.88e+09 | 7.54e+09 | 8.84e+08 | 2.30e+09 | 9.37e+08 | 0 | 0 | 0 | 8.40e+01 | 9.88e+01 | 7.54e+01 |

**Table A32. Engineering problems, profile 25 × 2000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 1.30e-05 | 1.02e-13 | 6.83e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 1.24e-02 | 3.48e-04 | 2.18e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.28e-02 | 1.27e-02 | 7.08e-05 | 2.18e-04 | 2.18e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.61e+00 | 2.56e+00 | 2.58e+00 | 2.62e+00 | 2.58e+00 | 2.61e+00 | 4.92e-02 | 3.99e-02 | 5.73e-02 | 0 | 7 | 7 | 5.22e-05 | 6.38e-05 | 4.37e-05 |
| PVDP_4D | 6.08e+03 | 6.07e+03 | 6.06e+03 | 6.13e+03 | 6.37e+03 | 6.07e+03 | 6.20e+03 | 6.33e+03 | 6.12e+03 | 1.47e+02 | 2.64e+02 | 1.14e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.69e+00 | 1.67e+00 | 1.67e+00 | 1.71e+00 | **1.67e+00** | 1.68e+00 | 1.71e+00 | **1.67e+00** | 1.68e+00 | 1.17e-02 | 1.75e-03 | 3.57e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 7.20e-05 | 2.53e-13 | 2.72e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 3.14e+04 | 1.61e+01 | 1.75e+01 | 1.84e+05 | 1.69e+01 | 1.08e+04 | 1.74e+05 | 1.68e+01 | 1.17e+04 | 6.96e+04 | 3.10e-01 | 1.20e+04 | 0 | 0 | 0 | 2.03e-03 | 2.74e-04 | 3.18e-04 |
| RNDP_6D | -2.00e-04 | -3.51e-01 | -2.18e-04 | 6.45e+05 | -3.24e-01 | -2.00e-04 | 5.99e+05 | -2.42e-01 | 8.52e+04 | 4.99e+05 | 1.50e-01 | 1.34e+05 | 0 | 0 | 0 | 6.32e-03 | 3.04e-04 | 1.13e-03 |
| OOAUP_7D | -4.28e+03 | -4.46e+03 | -4.44e+03 | 2.89e+08 | 3.54e+02 | -3.23e+03 | 7.59e+08 | 1.86e+07 | 2.79e+08 | 1.55e+09 | 6.14e+07 | 5.98e+08 | 27 | 87 | 60 | 7.59e+00 | 1.86e-01 | 2.79e+00 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.57e+00 | 3.56e+00 | 3.56e+00 | 3.63e+00 | 3.57e+00 | 3.66e+00 | 1.20e-01 | 2.70e-02 | 1.55e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.04e+03 | 2.99e+03 | 3.01e+03 | 3.06e+03 | **2.99e+03** | 3.02e+03 | 3.06e+03 | **2.99e+03** | 3.02e+03 | 1.19e+01 | 2.74e-02 | 4.36e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 4.55e+11 | 2.29e+07 | 3.26e+11 | 2.48e+12 | 3.70e+09 | 1.33e+12 | 2.55e+12 | 5.61e+09 | 1.81e+12 | 1.34e+12 | 5.00e+09 | 1.45e+12 | 0 | 0 | 0 | 2.55e+04 | 5.61e+01 | 1.81e+04 |
| HPP_9D | -3.92e-03 | -1.80e-03 | -2.53e-03 | 6.96e+07 | 4.58e+05 | 1.68e+07 | 7.58e+07 | 1.90e+08 | 2.41e+07 | 8.08e+07 | 3.70e+08 | 2.43e+07 | 7 | 0 | 0 | 7.59e-01 | 1.90e+00 | 2.41e-01 |
| PGTDOP_9D | 5.27e-01 | 5.28e-01 | 5.27e-01 | 5.31e-01 | 5.34e-01 | 5.37e-01 | 5.34e-01 | 5.37e-01 | 5.37e-01 | 6.08e-03 | 8.31e-03 | 4.29e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.97e+04 | 3.85e+04 | 3.88e+04 | 4.06e+04 | 4.26e+04 | 3.89e+04 | 4.06e+04 | 4.13e+04 | 3.89e+04 | 5.10e+02 | 2.22e+03 | 9.77e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 7.05e+12 | 9.12e+08 | 2.51e+12 | 1.12e+13 | 1.78e+10 | 4.37e+12 | 1.16e+13 | 2.01e+10 | 4.17e+12 | 2.92e+12 | 1.72e+10 | 1.09e+12 | 0 | 0 | 0 | 1.16e+05 | 2.01e+02 | 4.17e+04 |
| ODIRSP_14D | 4.08e-02 | 3.26e-02 | 3.40e-02 | 5.70e-02 | 3.49e-02 | 3.59e-02 | 6.34e-02 | 5.32e-02 | 4.10e-02 | 2.20e-02 | 3.77e-02 | 8.62e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| BPSP_38D * | 2.77e+09 | 2.08e+09 | 2.22e+09 | 3.91e+09 | 3.40e+09 | 3.60e+09 | 3.97e+09 | 3.30e+09 | 3.49e+09 | 6.73e+08 | 7.15e+08 | 6.68e+08 | 0 | 0 | 0 | 3.97e+01 | 3.31e+01 | 3.49e+01 |
| PINBNSP_48D * | 4.77e+09 | 3.75e+09 | 3.92e+09 | 5.93e+09 | 6.53e+09 | 5.08e+09 | 6.04e+09 | 6.01e+09 | 5.06e+09 | 1.02e+09 | 1.24e+09 | 5.96e+08 | 0 | 0 | 0 | 6.04e+01 | 6.01e+01 | 5.07e+01 |

**Table A33. Engineering problems, profile 50 × 1000.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 8.77e-06 | 0 | 5.27e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 1.28e-02 | 1.11e-04 | 2.82e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.28e-02 | 1.27e-02 | 8.22e-05 | 2.07e-04 | 2.14e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.58e+00 | 2.56e+00 | 2.58e+00 | 2.60e+00 | 2.56e+00 | 2.60e+00 | 3.98e-02 | 1.65e-02 | 5.65e-02 | 7 | 0 | 7 | 3.89e-05 | 8.77e-05 | 5.70e-05 |
| PVDP_4D | 6.07e+03 | 6.06e+03 | 6.06e+03 | 6.12e+03 | 6.37e+03 | 6.06e+03 | 6.12e+03 | 6.36e+03 | 6.09e+03 | 3.77e+01 | 2.20e+02 | 9.05e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.69e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | **1.67e+00** | 1.67e+00 | 1.70e+00 | **1.67e+00** | 1.68e+00 | 6.19e-03 | 1.25e-03 | 3.12e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 3.34e-05 | 8.62e-17 | 2.35e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 5.35e+04 | 1.66e+01 | 1.66e+01 | 1.18e+05 | 1.69e+01 | 1.49e+03 | 1.51e+05 | 1.69e+01 | 3.36e+03 | 9.14e+04 | 1.68e-01 | 3.88e+03 | 0 | 0 | 0 | 1.78e-03 | 2.88e-04 | 2.15e-04 |
| RNDP_6D | -2.25e-04 | -3.61e-01 | -3.43e-01 | -2.00e-04 | -3.08e-01 | -2.00e-04 | 2.07e+05 | -2.57e-01 | 5.81e+04 | 3.15e+05 | 1.13e-01 | 8.75e+04 | 0 | 0 | 0 | 2.33e-03 | 2.90e-04 | 8.54e-04 |
| OOAUP_7D | -4.46e+03 | -4.48e+03 | -4.53e+03 | -3.17e+03 | 3.49e+02 | -4.39e+03 | 5.75e+06 | 1.85e+05 | 6.16e+07 | 9.49e+06 | 7.23e+05 | 2.33e+08 | 67 | 93 | 87 | 5.75e-02 | 1.86e-03 | 6.16e-01 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.57e+00 | 3.58e+00 | 3.58e+00 | 3.70e+00 | 3.58e+00 | 3.72e+00 | 1.69e-01 | 2.63e-02 | 1.73e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.01e+03 | 2.99e+03 | 3.00e+03 | 3.06e+03 | **2.99e+03** | 3.01e+03 | 3.05e+03 | **2.99e+03** | 3.01e+03 | 1.36e+01 | 2.84e-03 | 4.96e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 9.49e+11 | 3.34e+02 | 2.11e+11 | 2.23e+12 | 1.11e+08 | 1.21e+12 | 2.57e+12 | 9.72e+08 | 1.73e+12 | 1.47e+12 | 1.83e+09 | 1.91e+12 | 0 | 0 | 0 | 2.57e+04 | 9.72e+00 | 1.73e+04 |
| HPP_9D | -3.00e-03 | -9.00e-04 | -3.29e-03 | 1.00e+02 | 1.41e+02 | 4.36e+06 | 1.79e+07 | 5.65e+07 | 6.81e+06 | 2.89e+07 | 1.34e+08 | 6.56e+06 | 0 | 7 | 0 | 1.79e-01 | 5.66e-01 | 6.85e-02 |
| PGTDOP_9D | 5.28e-01 | 5.27e-01 | 5.26e-01 | 5.42e-01 | 5.30e-01 | 5.37e-01 | 5.43e-01 | 5.31e-01 | 5.33e-01 | 9.60e-03 | 4.41e-03 | 5.33e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.96e+04 | 3.86e+04 | 3.86e+04 | 4.01e+04 | 4.26e+04 | 3.88e+04 | 4.01e+04 | 4.20e+04 | 3.91e+04 | 2.65e+02 | 1.79e+03 | 1.11e+03 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 7.81e+12 | 1.86e+07 | 1.36e+12 | 9.44e+12 | 6.90e+07 | 2.61e+12 | 1.10e+13 | 2.63e+08 | 2.55e+12 | 3.56e+12 | 2.97e+08 | 8.11e+11 | 0 | 0 | 0 | 1.10e+05 | 2.62e+00 | 2.55e+04 |
| ODIRSP_14D | 3.74e-02 | 3.23e-02 | 3.38e-02 | 4.56e-02 | 5.41e-02 | 3.59e-02 | 1.94e+07 | 8.31e-02 | 1.29e+07 | 4.02e+07 | 5.95e-02 | 3.41e+07 | 80 | 100 | 87 | 1.94e-01 | 0 | 1.29e-01 |
| BPSP_38D * | 2.26e+09 | 1.01e+09 | 2.15e+09 | 4.07e+09 | 2.90e+09 | 3.17e+09 | 3.84e+09 | 2.84e+09 | 3.33e+09 | 7.95e+08 | 9.81e+08 | 8.47e+08 | 0 | 0 | 0 | 3.84e+01 | 2.84e+01 | 3.33e+01 |
| PINBNSP_48D * | 4.62e+09 | 2.23e+09 | 3.95e+09 | 5.45e+09 | 5.40e+09 | 5.23e+09 | 5.45e+09 | 5.25e+09 | 5.09e+09 | 4.68e+08 | 1.65e+09 | 5.28e+08 | 0 | 0 | 0 | 5.45e+01 | 5.25e+01 | 5.09e+01 |

**Table A34. Engineering problems, profile 100 × 500.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 1.27e-05 | 0 | 4.69e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 8.08e-03 | 1.56e-04 | 1.88e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.31e-02 | **1.27e-02** | 1.28e-02 | 1.32e-02 | **1.27e-02** | 3.56e-05 | 4.14e-04 | 2.31e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.59e+00 | 2.56e+00 | 2.56e+00 | 2.63e+00 | 2.56e+00 | 2.60e+00 | 8.24e-02 | 3.29e-03 | 7.11e-02 | 0 | 0 | 7 | 6.20e-05 | 8.30e-05 | 4.24e-05 |
| PVDP_4D | 6.06e+03 | 6.09e+03 | 6.06e+03 | 6.09e+03 | 6.41e+03 | 6.06e+03 | 6.11e+03 | 6.44e+03 | 6.15e+03 | 4.40e+01 | 2.53e+02 | 3.28e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.68e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.67e+00 | 1.67e+00 | 7.49e-03 | 8.61e-03 | 1.95e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 5.49e-05 | 8.62e-17 | 1.87e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 2.06e+03 | 1.64e+01 | 1.71e+01 | 6.41e+04 | 1.68e+01 | 1.80e+01 | 9.62e+04 | 1.68e+01 | 8.72e+02 | 5.85e+04 | 2.40e-01 | 2.49e+03 | 0 | 0 | 0 | 1.24e-03 | 2.90e-04 | 1.45e-04 |
| RNDP_6D | -2.59e-04 | -3.67e-01 | -2.37e-04 | -2.00e-04 | -3.36e-01 | -2.02e-04 | 3.10e+04 | -3.18e-01 | 3.81e+04 | 8.22e+04 | 5.15e-02 | 9.01e+04 | 0 | 0 | 0 | 5.19e-04 | 3.88e-04 | 6.09e-04 |
| OOAUP_7D | -4.51e+03 | -4.43e+03 | -4.53e+03 | 2.44e+05 | 4.81e+02 | -3.74e+03 | 1.19e+09 | 6.21e+06 | 3.98e+07 | 4.43e+09 | 2.41e+07 | 1.44e+08 | 40 | 93 | 80 | 1.19e+01 | 6.21e-02 | 3.98e-01 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.57e+00 | 3.64e+00 | 3.90e+00 | 3.81e+00 | 3.66e+00 | 3.78e+00 | 3.59e-01 | 1.26e-01 | 2.09e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.02e+03 | 2.99e+03 | 3.00e+03 | 3.05e+03 | **2.99e+03** | 3.01e+03 | 3.05e+03 | **2.99e+03** | 3.01e+03 | 1.21e+01 | 9.70e-05 | 6.10e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 4.43e+11 | 2.29e+02 | 5.94e+10 | 1.26e+12 | 4.27e+05 | 6.26e+11 | 1.55e+12 | 5.41e+08 | 1.17e+12 | 1.13e+12 | 1.63e+09 | 1.43e+12 | 0 | 0 | 0 | 1.55e+04 | 5.41e+00 | 1.17e+04 |
| HPP_9D | -3.88e-03 | -2.38e+02 | -3.02e-03 | 1.00e+02 | -3.00e-03 | 5.08e+06 | 3.32e+07 | 3.08e+07 | 5.18e+06 | 5.32e+07 | 1.19e+08 | 5.28e+06 | 7 | 0 | 7 | 3.32e-01 | 3.09e-01 | 5.21e-02 |
| PGTDOP_9D | 5.27e-01 | 5.26e-01 | 5.27e-01 | 5.37e-01 | 5.33e-01 | 5.34e-01 | 5.39e-01 | 5.36e-01 | 5.33e-01 | 8.06e-03 | 8.11e-03 | 4.20e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.92e+04 | 3.85e+04 | 3.86e+04 | 3.99e+04 | 4.21e+04 | **3.87e+04** | 3.98e+04 | 4.21e+04 | **3.87e+04** | 3.05e+02 | 2.26e+03 | 8.60e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 6.61e+12 | 6.09e+05 | 7.06e+11 | 8.46e+12 | 1.56e+06 | 1.57e+12 | 8.49e+12 | 2.50e+06 | 1.74e+12 | 1.71e+12 | 2.36e+06 | 7.54e+11 | 0 | 0 | 0 | 8.49e+04 | 1.56e-02 | 1.74e+04 |
| ODIRSP_14D | 3.82e-02 | 3.22e-02 | 3.42e-02 | 6.44e-02 | 3.95e-02 | 3.71e-02 | 2.59e+07 | 1.29e+07 | 1.94e+07 | 4.45e+07 | 3.41e+07 | 4.01e+07 | 73 | 87 | 80 | 2.59e-01 | 1.29e-01 | 1.94e-01 |
| BPSP_38D * | 1.75e+09 | 1.30e+09 | 1.33e+09 | 3.19e+09 | 2.57e+09 | 2.71e+09 | 3.43e+09 | 2.61e+09 | 2.80e+09 | 1.17e+09 | 6.26e+08 | 1.14e+09 | 0 | 0 | 0 | 3.43e+01 | 2.61e+01 | 2.80e+01 |
| PINBNSP_48D * | 3.89e+09 | 1.73e+09 | 3.11e+09 | 4.77e+09 | 4.60e+09 | 4.93e+09 | 4.72e+09 | 4.78e+09 | 5.28e+09 | 6.16e+08 | 1.46e+09 | 1.74e+09 | 0 | 0 | 0 | 4.72e+01 | 4.78e+01 | 5.28e+01 |

**Table A35. Engineering problems, profile 200 × 250.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 9.73e-06 | 0 | 2.63e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.63e-02 | 5.41e-05 | 3.01e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.33e-02 | 1.27e-02 | 3.54e-05 | 1.33e-03 | 3.79e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.63e+00 | 2.56e+00 | 2.57e+00 | 2.64e+00 | 2.56e+00 | 2.59e+00 | 8.30e-02 | 2.62e-03 | 5.00e-02 | 7 | 0 | 0 | 4.60e-05 | 8.67e-05 | 6.00e-05 |
| PVDP_4D | 6.06e+03 | 6.06e+03 | 6.06e+03 | 6.09e+03 | 6.41e+03 | **6.06e+03** | 6.09e+03 | 6.52e+03 | **6.06e+03** | 1.93e+01 | 3.66e+02 | 7.95e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.68e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.69e+00 | 1.67e+00 | 6.20e-03 | 4.01e-02 | 1.16e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 4.81e-05 | 8.62e-17 | 1.35e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 1.20e+04 | 1.64e+01 | 1.70e+01 | 4.14e+04 | 1.70e+01 | 1.78e+01 | 5.91e+04 | 1.69e+01 | 1.77e+01 | 4.17e+04 | 2.56e-01 | 3.92e-01 | 0 | 0 | 0 | 8.60e-04 | 2.88e-04 | 1.25e-04 |
| RNDP_6D | -2.11e-04 | -3.51e-01 | -2.25e-04 | 5.57e+04 | -3.11e-01 | 1.54e+04 | 2.21e+05 | -2.54e-01 | 5.18e+04 | 2.84e+05 | 1.33e-01 | 1.21e+05 | 0 | 0 | 0 | 2.52e-03 | 3.46e-04 | 7.66e-04 |
| OOAUP_7D | -4.47e+03 | -4.52e+03 | -4.52e+03 | -3.34e+03 | 2.12e+02 | -3.89e+03 | 4.17e+06 | -1.81e+03 | 2.81e+07 | 8.85e+06 | 2.39e+03 | 8.59e+07 | 73 | 100 | 67 | 4.17e-02 | 0 | 2.81e-01 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.90e+00 | 3.58e+00 | 3.56e+00 | 3.76e+00 | 3.70e+00 | 3.74e+00 | 1.69e-01 | 1.91e-01 | 2.86e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.02e+03 | 2.99e+03 | 3.00e+03 | 3.04e+03 | **2.99e+03** | 3.01e+03 | 3.04e+03 | **2.99e+03** | 3.01e+03 | 1.21e+01 | 2.03e-08 | 3.03e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 6.08e+11 | 2.95e+02 | 5.59e+10 | 2.28e+12 | 1.40e+06 | 4.52e+11 | 2.39e+12 | 9.37e+08 | 7.43e+11 | 1.44e+12 | 2.40e+09 | 7.00e+11 | 0 | 0 | 0 | 2.39e+04 | 9.37e+00 | 7.43e+03 |
| HPP_9D | -3.89e-03 | -1.60e+02 | -7.38e-03 | 1.00e+02 | 0 | 4.56e+05 | 2.09e+07 | 3.93e+07 | 2.84e+06 | 4.49e+07 | 1.52e+08 | 3.68e+06 | 13 | 40 | 7 | 2.09e-01 | 3.94e-01 | 2.88e-02 |
| PGTDOP_9D | 5.37e-01 | 5.27e-01 | 5.26e-01 | 5.38e-01 | 5.38e-01 | 5.33e-01 | 5.40e-01 | 5.38e-01 | 5.33e-01 | 3.87e-03 | 9.46e-03 | 4.36e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.92e+04 | 3.85e+04 | 3.86e+04 | 3.97e+04 | 4.26e+04 | **3.86e+04** | 3.99e+04 | 4.25e+04 | **3.86e+04** | 4.71e+02 | 2.51e+03 | 4.25e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 4.40e+12 | 6.09e+05 | 4.58e+11 | 7.46e+12 | 6.09e+05 | 9.83e+11 | 7.38e+12 | 3.33e+11 | 1.07e+12 | 1.83e+12 | 1.29e+12 | 4.34e+11 | 0 | 0 | 0 | 7.38e+04 | 3.33e+03 | 1.07e+04 |
| ODIRSP_14D | 3.67e-02 | 3.22e-02 | 3.39e-02 | 4.68e-02 | 5.35e-02 | 4.70e-02 | 1.29e+07 | 1.94e+07 | 1.29e+07 | 3.41e+07 | 4.01e+07 | 3.41e+07 | 87 | 80 | 87 | 1.29e-01 | 1.94e-01 | 1.29e-01 |
| BPSP_38D * | 1.53e+09 | 1.54e+09 | 1.87e+09 | 3.86e+09 | 1.97e+09 | 3.21e+09 | 3.64e+09 | 2.19e+09 | 3.47e+09 | 9.65e+08 | 6.11e+08 | 1.06e+09 | 0 | 0 | 0 | 3.64e+01 | 2.20e+01 | 3.47e+01 |
| PINBNSP_48D * | 4.03e+09 | 2.47e+09 | 4.29e+09 | 4.63e+09 | 4.12e+09 | 4.94e+09 | 4.67e+09 | 4.76e+09 | 4.95e+09 | 5.85e+08 | 1.86e+09 | 3.98e+08 | 0 | 0 | 0 | 4.67e+01 | 4.76e+01 | 4.95e+01 |

**Table A36. Engineering problems, profile 250 × 200.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 5.07e-06 | 0 | 4.76e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 1.41e-02 | 2.38e-04 | 1.60e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.33e-02 | 1.27e-02 | 1.28e-02 | 1.33e-02 | 1.27e-02 | 2.57e-05 | 4.80e-04 | 7.05e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.65e+00 | 2.56e+00 | 2.56e+00 | 2.67e+00 | 2.56e+00 | 2.60e+00 | 1.09e-01 | 5.71e-06 | 7.24e-02 | 0 | 0 | 0 | 4.59e-05 | 9.89e-05 | 5.33e-05 |
| PVDP_4D | 6.06e+03 | 6.06e+03 | 6.06e+03 | 6.08e+03 | 6.37e+03 | 6.06e+03 | 6.11e+03 | 6.46e+03 | 6.15e+03 | 8.67e+01 | 4.65e+02 | 3.28e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.68e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.67e+00 | 1.67e+00 | 1.69e+00 | 1.67e+00 | 1.67e+00 | 4.82e-03 | 3.57e-03 | 3.03e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 6.58e-05 | 8.62e-17 | 2.46e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 9.21e+03 | 1.61e+01 | 1.70e+01 | 5.79e+04 | 1.68e+01 | 1.76e+01 | 6.79e+04 | 1.67e+01 | 1.76e+01 | 5.21e+04 | 3.04e-01 | 3.74e-01 | 0 | 0 | 0 | 9.47e-04 | 2.75e-04 | 1.29e-04 |
| RNDP_6D | -2.75e-04 | -3.61e-01 | -2.12e-04 | -1.99e-04 | -3.18e-01 | -2.01e-04 | 9.77e+04 | -3.02e-01 | 9.07e+03 | 1.96e+05 | 8.29e-02 | 2.01e+04 | 7 | 0 | 0 | 1.22e-03 | 3.61e-04 | 3.27e-04 |
| OOAUP_7D | -4.41e+03 | -4.49e+03 | -4.53e+03 | -3.01e+03 | -3.72e+03 | -4.47e+03 | 5.31e+06 | -2.30e+03 | 9.28e+08 | 9.87e+06 | 2.34e+03 | 3.59e+09 | 67 | 100 | 87 | 5.31e-02 | 0 | 9.28e+00 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.90e+00 | 3.58e+00 | 3.90e+00 | 4.01e+00 | 3.68e+00 | 3.88e+00 | 3.38e-01 | 1.65e-01 | 2.77e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.02e+03 | 2.99e+03 | 3.00e+03 | 3.04e+03 | **2.99e+03** | 3.01e+03 | 3.04e+03 | **2.99e+03** | 3.01e+03 | 1.00e+01 | 2.32e-09 | 4.07e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 2.55e+11 | 2.88e+02 | 1.21e+11 | 1.79e+12 | 1.19e+06 | 6.34e+11 | 1.76e+12 | 1.14e+06 | 9.81e+11 | 1.08e+12 | 6.17e+05 | 7.35e+11 | 0 | 0 | 0 | 1.76e+04 | 1.19e-02 | 9.81e+03 |
| HPP_9D | -3.29e-03 | -2.12e+02 | -5.91e-03 | -2.40e-03 | 1.00e+02 | 1.00e+02 | 1.06e+07 | 1.01e+08 | 6.25e+05 | 2.01e+07 | 2.89e+08 | 1.91e+06 | 7 | 13 | 13 | 1.06e-01 | 1.01e+00 | 6.44e-03 |
| PGTDOP_9D | 5.30e-01 | 5.26e-01 | 5.26e-01 | 5.37e-01 | 5.44e-01 | 5.37e-01 | 5.38e-01 | 5.41e-01 | 5.33e-01 | 5.63e-03 | 1.30e-02 | 4.48e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.90e+04 | 3.85e+04 | 3.86e+04 | 3.95e+04 | 4.20e+04 | **3.86e+04** | 3.96e+04 | 4.32e+04 | **3.86e+04** | 3.12e+02 | 3.78e+03 | 8.79e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 3.35e+12 | 6.09e+05 | 3.92e+11 | 5.88e+12 | 6.09e+05 | 8.80e+11 | 6.37e+12 | 6.09e+05 | 9.59e+11 | 2.49e+12 | 7.34e+00 | 4.42e+11 | 0 | 0 | 0 | 6.37e+04 | 4.47e-04 | 9.59e+03 |
| ODIRSP_14D | 3.58e-02 | 3.22e-02 | 3.46e-02 | 6.04e-02 | 7.05e-02 | 4.45e-02 | 1.94e+07 | 1.94e+07 | 2.58e+07 | 4.02e+07 | 4.01e+07 | 4.44e+07 | 80 | 80 | 73 | 1.94e-01 | 1.94e-01 | 2.58e-01 |
| BPSP_38D * | 1.28e+09 | 3.22e+08 | 1.59e+09 | 3.90e+09 | 2.60e+09 | 3.21e+09 | 3.93e+09 | 2.41e+09 | 3.37e+09 | 1.06e+09 | 7.74e+08 | 9.12e+08 | 0 | 0 | 0 | 3.93e+01 | 2.41e+01 | 3.37e+01 |
| PINBNSP_48D * | 3.67e+09 | 2.60e+09 | 3.42e+09 | 4.32e+09 | 3.67e+09 | 4.75e+09 | 4.83e+09 | 4.16e+09 | 4.82e+09 | 1.61e+09 | 1.38e+09 | 5.57e+08 | 0 | 0 | 0 | 4.83e+01 | 4.16e+01 | 4.82e+01 |

**Table A37. Engineering problems, profile 500 × 100.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 1.11e-05 | 0 | 2.29e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 1.89e-02 | 8.28e-04 | 1.59e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.32e-02 | **1.27e-02** | 1.28e-02 | 1.34e-02 | **1.27e-02** | 2.96e-05 | 5.79e-04 | 1.54e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.65e+00 | 2.56e+00 | 2.57e+00 | 2.65e+00 | 2.56e+00 | 2.62e+00 | 7.34e-02 | 6.12e-14 | 8.02e-02 | 0 | 0 | 0 | 5.67e-05 | 9.90e-05 | 4.21e-05 |
| PVDP_4D | 6.06e+03 | 6.06e+03 | 6.06e+03 | 6.08e+03 | 6.37e+03 | 6.06e+03 | 6.08e+03 | 6.47e+03 | 6.07e+03 | 1.09e+01 | 3.80e+02 | 1.97e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.68e+00 | 1.67e+00 | 1.67e+00 | 1.68e+00 | 1.71e+00 | 1.67e+00 | 1.68e+00 | 1.72e+00 | 1.67e+00 | 4.60e-03 | 6.77e-02 | 1.36e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 1.05e-04 | 8.62e-17 | 1.52e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 1.95e+03 | 1.61e+01 | 1.68e+01 | 2.14e+04 | 1.70e+01 | 1.76e+01 | 3.53e+04 | 1.68e+01 | 1.76e+01 | 2.88e+04 | 3.85e-01 | 3.98e-01 | 0 | 0 | 0 | 6.12e-04 | 2.97e-04 | 1.42e-04 |
| RNDP_6D | -2.13e-04 | -3.59e-01 | -3.67e-01 | 0 | -3.43e-01 | -2.21e-04 | 8.25e+04 | -3.12e-01 | 8.15e+03 | 1.32e+05 | 9.05e-02 | 3.05e+04 | 27 | 0 | 0 | 1.03e-03 | 3.83e-04 | 3.03e-04 |
| OOAUP_7D | -4.49e+03 | -4.53e+03 | -4.53e+03 | -3.40e+03 | -4.40e+03 | -4.00e+03 | 2.63e+07 | 5.33e+06 | 2.65e+07 | 8.04e+07 | 2.07e+07 | 7.08e+07 | 67 | 93 | 73 | 2.63e-01 | 5.34e-02 | 2.65e-01 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.90e+00 | 3.90e+00 | 3.90e+00 | 3.99e+00 | 4.03e+00 | 4.07e+00 | 4.53e-01 | 6.53e-01 | 6.84e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.01e+03 | 2.99e+03 | 3.00e+03 | 3.03e+03 | **2.99e+03** | 3.00e+03 | 3.03e+03 | **2.99e+03** | 3.00e+03 | 9.80e+00 | 2.07e-12 | 3.47e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 3.11e+11 | 2.59e+02 | 3.89e+10 | 1.22e+12 | 6.79e+04 | 9.00e+11 | 1.79e+12 | 9.82e+08 | 1.45e+13 | 1.94e+12 | 2.19e+09 | 5.13e+13 | 0 | 0 | 0 | 1.79e+04 | 9.82e+00 | 1.45e+05 |
| HPP_9D | -3.29e-03 | -2.40e+02 | -3.30e-03 | 0 | 0 | 1.00e+02 | 8.60e+06 | 5.24e+07 | 1.19e+07 | 1.86e+07 | 2.03e+08 | 4.40e+07 | 20 | 27 | 7 | 8.62e-02 | 5.24e-01 | 1.20e-01 |
| PGTDOP_9D | 5.28e-01 | 5.26e-01 | 5.26e-01 | 5.37e-01 | 5.33e-01 | 5.35e-01 | 5.39e-01 | 5.38e-01 | 5.34e-01 | 7.47e-03 | 1.06e-02 | 5.74e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.88e+04 | 3.85e+04 | 3.85e+04 | 3.93e+04 | 4.36e+04 | 3.86e+04 | 3.94e+04 | 4.41e+04 | 3.88e+04 | 2.71e+02 | 5.70e+03 | 8.56e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 3.52e+12 | 6.09e+05 | 3.56e+11 | 5.85e+12 | 6.09e+05 | 6.01e+11 | 1.10e+13 | 3.33e+11 | 5.96e+12 | 1.94e+13 | 1.29e+12 | 2.06e+13 | 0 | 0 | 0 | 1.10e+05 | 3.33e+03 | 5.96e+04 |
| ODIRSP_14D | 3.74e-02 | 3.25e-02 | 3.45e-02 | 4.99e-02 | 7.21e-02 | 4.53e-02 | 5.07e-02 | 6.46e+06 | 6.46e+06 | 8.94e-03 | 2.50e+07 | 2.50e+07 | 100 | 93 | 93 | 0 | 6.46e-02 | 6.46e-02 |
| BPSP_38D * | 1.62e+09 | 5.14e+08 | 1.62e+09 | 3.50e+09 | 2.17e+09 | 3.20e+09 | 3.70e+09 | 2.00e+09 | 3.45e+09 | 1.09e+09 | 7.51e+08 | 9.97e+08 | 0 | 0 | 0 | 3.70e+01 | 2.00e+01 | 3.45e+01 |
| PINBNSP_48D * | 4.00e+09 | 2.34e+09 | 4.36e+09 | 4.21e+09 | 4.97e+09 | 4.67e+09 | 4.51e+09 | 4.44e+09 | 4.83e+09 | 6.16e+08 | 1.28e+09 | 4.00e+08 | 0 | 0 | 0 | 4.51e+01 | 4.44e+01 | 4.83e+01 |

**Table A38. Engineering problems, profile 1000 × 50.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.00e+00 | **2.00e+00** | 2.00e+00 | 2.16e-05 | 0 | 2.52e-06 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 7.16e-03 | 8.83e-03 | 1.64e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.32e-02 | 1.27e-02 | 1.28e-02 | 1.39e-02 | 1.27e-02 | 2.56e-05 | 1.47e-03 | 6.68e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.64e+00 | 2.56e+00 | 2.56e+00 | 2.65e+00 | 2.56e+00 | 2.60e+00 | 9.02e-02 | 4.96e-05 | 6.31e-02 | 0 | 0 | 0 | 6.26e-05 | 9.90e-05 | 5.12e-05 |
| PVDP_4D | 6.07e+03 | 6.09e+03 | 6.06e+03 | 6.09e+03 | 6.41e+03 | **6.06e+03** | 6.10e+03 | 6.63e+03 | **6.06e+03** | 3.66e+01 | 3.99e+02 | 5.72e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.67e+00 | 1.67e+00 | 1.67e+00 | 1.68e+00 | 1.72e+00 | 1.67e+00 | 1.68e+00 | 1.77e+00 | 1.67e+00 | 4.67e-03 | 1.79e-01 | 2.07e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 8.85e-05 | 8.62e-17 | 1.96e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 5.29e+03 | 1.61e+01 | 1.64e+01 | 2.82e+04 | 1.67e+01 | 1.78e+01 | 2.53e+04 | 1.67e+01 | 1.76e+01 | 1.33e+04 | 3.74e-01 | 4.83e-01 | 0 | 0 | 0 | 4.97e-04 | 2.97e-04 | 1.36e-04 |
| RNDP_6D | -2.27e-04 | -3.75e-01 | -3.55e-01 | -1.33e-04 | -3.50e-01 | -2.09e-04 | 9.91e+04 | -3.21e-01 | 4.03e+04 | 1.57e+05 | 9.14e-02 | 1.06e+05 | 7 | 0 | 13 | 1.23e-03 | 3.82e-04 | 6.09e-04 |
| OOAUP_7D | -4.50e+03 | -4.52e+03 | -4.52e+03 | -2.87e+03 | -3.72e+03 | -4.42e+03 | 1.07e+07 | 8.50e+06 | 3.31e+07 | 1.33e+07 | 2.31e+07 | 1.22e+08 | 53 | 87 | 80 | 1.07e-01 | 8.50e-02 | 3.31e-01 |
| PS02P_7D | 3.56e+00 | 3.56e+00 | 3.56e+00 | 3.57e+00 | 3.64e+00 | 3.90e+00 | 4.04e+00 | 3.92e+00 | 4.14e+00 | 9.40e-01 | 6.51e-01 | 7.66e-01 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.00e+03 | 2.99e+03 | 3.00e+03 | 3.03e+03 | 2.99e+03 | 3.00e+03 | 3.03e+03 | 3.00e+03 | 3.00e+03 | 1.28e+01 | 1.01e+01 | 3.86e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 2.80e+11 | 3.67e+02 | 7.28e+10 | 1.55e+12 | 1.43e+06 | 9.11e+11 | 1.58e+12 | 4.65e+08 | 1.16e+12 | 8.28e+11 | 1.32e+09 | 8.93e+11 | 0 | 0 | 0 | 1.58e+04 | 4.65e+00 | 1.16e+04 |
| HPP_9D | -2.40e-03 | -2.49e+02 | -5.34e-03 | 1.00e+02 | 1.00e+02 | 1.00e+02 | 6.99e+06 | 4.10e+07 | 7.40e+05 | 1.29e+07 | 1.19e+08 | 1.27e+06 | 13 | 0 | 13 | 7.01e-02 | 4.10e-01 | 7.64e-03 |
| PGTDOP_9D | 5.26e-01 | 5.27e-01 | 5.27e-01 | 5.37e-01 | 5.48e-01 | 5.33e-01 | 5.39e-01 | 6.05e-01 | 5.33e-01 | 7.82e-03 | 1.09e-01 | 4.29e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.89e+04 | 4.10e+04 | 3.85e+04 | 3.93e+04 | 4.21e+04 | **3.86e+04** | 3.93e+04 | 4.20e+04 | **3.86e+04** | 2.21e+02 | 9.83e+02 | 8.18e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 1.86e+12 | 6.09e+05 | 2.18e+11 | 4.48e+12 | 6.09e+05 | 4.67e+11 | 4.48e+12 | 6.67e+11 | 5.70e+11 | 1.27e+12 | 1.76e+12 | 4.33e+11 | 0 | 0 | 0 | 4.48e+04 | 6.67e+03 | 5.70e+03 |
| ODIRSP_14D | 3.69e-02 | 3.24e-02 | 3.42e-02 | 5.73e-02 | 7.38e-02 | 4.52e-02 | 1.30e+07 | 1.94e+07 | 2.58e+07 | 3.44e+07 | 4.01e+07 | 4.44e+07 | 87 | 80 | 73 | 1.30e-01 | 1.94e-01 | 2.58e-01 |
| BPSP_38D * | 1.76e+09 | 4.86e+08 | 2.76e+09 | 3.95e+09 | 1.81e+09 | 3.70e+09 | 3.76e+09 | 1.64e+09 | 3.82e+09 | 1.14e+09 | 6.91e+08 | 9.35e+08 | 0 | 0 | 0 | 3.76e+01 | 1.64e+01 | 3.82e+01 |
| PINBNSP_48D * | 4.00e+09 | 1.83e+09 | 4.01e+09 | 4.25e+09 | 3.71e+09 | 4.51e+09 | 4.27e+09 | 4.18e+09 | 4.52e+09 | 2.39e+08 | 1.68e+09 | 4.13e+08 | 0 | 0 | 0 | 4.27e+01 | 4.18e+01 | 4.52e+01 |

**Table A39. Engineering problems, profile 2000 × 25.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.02e+00 | 2.05e+00 | 2.03e+00 | 6.10e-02 | 9.77e-02 | 8.31e-02 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.64e+02 | **2.64e+02** | 8.98e-03 | 6.09e-02 | 1.02e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.34e-02 | 1.27e-02 | 1.28e-02 | 1.39e-02 | 1.27e-02 | 2.61e-05 | 1.68e-03 | 2.03e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.59e+00 | 2.56e+00 | 2.56e+00 | 2.61e+00 | 2.56e+00 | 2.60e+00 | 4.70e-02 | 6.12e-07 | 7.83e-02 | 0 | 0 | 0 | 4.80e-05 | 9.90e-05 | 6.00e-05 |
| PVDP_4D | 6.07e+03 | 6.06e+03 | 6.06e+03 | 6.08e+03 | 6.77e+03 | 6.06e+03 | 6.17e+03 | 6.76e+03 | 6.15e+03 | 3.35e+02 | 5.32e+02 | 3.28e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.67e+00 | 1.67e+00 | 1.67e+00 | 1.68e+00 | 1.84e+00 | 1.67e+00 | 1.68e+00 | 2.04e+00 | 1.67e+00 | 4.67e-03 | 4.23e-01 | 9.97e-04 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 2.35e-01 | **2.35e-01** | 2.35e-01 | 7.48e-05 | 8.62e-17 | 1.49e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 1.74e+01 | 1.61e+01 | 1.70e+01 | 5.83e+03 | 1.67e+01 | 1.77e+01 | 1.30e+04 | 1.67e+01 | 1.76e+01 | 1.39e+04 | 4.22e-01 | 3.61e-01 | 0 | 0 | 0 | 3.56e-04 | 2.97e-04 | 1.42e-04 |
| RNDP_6D | -2.00e-04 | -3.87e-01 | -3.74e-01 | 0 | -3.55e-01 | -2.02e-04 | 5.09e+04 | -3.48e-01 | 9.72e+03 | 9.50e+04 | 2.66e-02 | 3.71e+04 | 27 | 0 | 27 | 6.56e-04 | 3.81e-04 | 2.64e-04 |
| OOAUP_7D | -4.49e+03 | -4.42e+03 | -4.53e+03 | 1.73e+07 | 2.68e+02 | -4.44e+03 | 5.95e+07 | 1.32e+08 | 1.69e+08 | 1.78e+08 | 3.28e+08 | 3.62e+08 | 33 | 80 | 60 | 5.95e-01 | 1.32e+00 | 1.69e+00 |
| PS02P_7D | 3.56e+00 | 3.57e+00 | 3.56e+00 | 3.57e+00 | 4.00e+00 | 3.90e+00 | 4.38e+00 | 4.24e+00 | 4.64e+00 | 1.85e+00 | 6.93e-01 | 2.02e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.02e+03 | 2.99e+03 | 3.00e+03 | 3.02e+03 | 2.99e+03 | 3.01e+03 | 3.03e+03 | 3.00e+03 | 3.00e+03 | 7.82e+00 | 1.38e+01 | 5.96e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 2.09e+11 | 2.55e+02 | 2.01e+10 | 1.16e+12 | 1.74e+05 | 2.06e+11 | 1.47e+13 | 1.33e+13 | 2.69e+13 | 5.13e+13 | 5.16e+13 | 7.03e+13 | 0 | 0 | 0 | 1.47e+05 | 1.33e+05 | 2.69e+05 |
| HPP_9D | -7.07e-03 | 0 | -5.93e-03 | 1.00e+02 | 1.27e+02 | 1.53e+06 | 6.65e+06 | 3.56e+08 | 8.65e+06 | 1.12e+07 | 5.55e+08 | 1.91e+07 | 13 | 13 | 27 | 6.68e-02 | 3.56e+00 | 8.67e-02 |
| PGTDOP_9D | 5.30e-01 | 5.30e-01 | 5.30e-01 | 5.37e-01 | 5.53e-01 | 5.37e-01 | 5.37e-01 | 6.42e-01 | 5.35e-01 | 5.67e-03 | 2.96e-01 | 4.84e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.89e+04 | 3.97e+04 | 3.85e+04 | 3.92e+04 | 4.12e+04 | **3.86e+04** | 3.93e+04 | 4.38e+04 | **3.86e+04** | 3.96e+02 | 7.88e+03 | 4.09e+01 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 2.37e+12 | 6.09e+05 | 2.72e+11 | 4.56e+12 | 6.09e+05 | 5.62e+11 | 1.43e+13 | 6.09e+05 | 2.60e+13 | 2.70e+13 | 3.64e-05 | 3.74e+13 | 0 | 0 | 0 | 1.43e+05 | 4.43e-04 | 2.60e+05 |
| ODIRSP_14D | 4.58e-02 | 3.68e-02 | 3.48e-02 | 5.61e-02 | 8.94e-02 | 5.05e-02 | 1.31e+07 | 1.94e+07 | 1.94e+07 | 3.45e+07 | 4.01e+07 | 4.01e+07 | 87 | 80 | 80 | 1.31e-01 | 1.94e-01 | 1.94e-01 |
| BPSP_38D * | 2.43e+09 | 7.82e+08 | 1.09e+09 | 4.13e+09 | 1.80e+09 | 3.64e+09 | 4.11e+09 | 1.85e+09 | 3.49e+09 | 8.37e+08 | 6.56e+08 | 1.41e+09 | 0 | 0 | 0 | 4.11e+01 | 1.85e+01 | 3.49e+01 |
| PINBNSP_48D * | 4.00e+09 | 4.07e+08 | 4.21e+09 | 4.23e+09 | 4.63e+09 | 4.75e+09 | 4.44e+09 | 4.50e+09 | 5.09e+09 | 4.29e+08 | 1.79e+09 | 1.17e+09 | 0 | 0 | 0 | 4.44e+01 | 4.50e+01 | 5.09e+01 |

**Table A40. Engineering problems, profile 5000 × 10.**

| Problem | Best LN | Best ILS | Best GWO | Med. LN | Med. ILS | Med. GWO | Mean LN | Mean ILS | Mean GWO | Std LN | Std ILS | Std GWO | Feas LN | Feas ILS | Feas GWO | CV LN | CV ILS | CV GWO |
|:----------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| PS01P_2D | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.00e+00 | 2.24e+00 | 2.00e+00 | 2.06e+00 | 2.17e+00 | 2.05e+00 | 1.08e-01 | 1.08e-01 | 9.77e-02 | 100 | 100 | 100 | 0 | 0 | 0 |
| TBTDP_2D | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | 2.64e+02 | **2.64e+02** | 2.64e+02 | 2.65e+02 | **2.64e+02** | 1.00e-02 | 6.02e-01 | 1.81e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| CCSDP_3D | 1.27e-02 | 1.27e-02 | 1.27e-02 | 1.28e-02 | 1.31e-02 | **1.27e-02** | 1.28e-02 | 1.40e-02 | **1.27e-02** | 2.63e-05 | 1.74e-03 | 2.04e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| PSADP_3D | 2.56e+00 | 2.56e+00 | 2.56e+00 | 2.60e+00 | 2.64e+00 | 2.56e+00 | 2.66e+00 | 2.66e+00 | 2.58e+00 | 1.15e-01 | 9.43e-02 | 5.43e-02 | 0 | 0 | 0 | 4.51e-05 | 9.90e-05 | 7.60e-05 |
| PVDP_4D | 6.07e+03 | 6.29e+03 | 6.06e+03 | 6.10e+03 | 6.91e+03 | 6.06e+03 | 6.25e+03 | 6.99e+03 | 6.20e+03 | 3.41e+02 | 4.90e+02 | 3.68e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| WBDP_4D | 1.67e+00 | 1.67e+00 | 1.67e+00 | 1.68e+00 | 2.02e+00 | **1.67e+00** | 1.68e+00 | 2.50e+00 | **1.67e+00** | 8.18e-03 | 8.45e-01 | 5.25e-04 | 100 | 100 | 100 | 0 | 0 | 0 |
| MDCBDP_5D | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.35e-01 | 2.37e-01 | 2.35e-01 | 2.35e-01 | 2.46e-01 | 2.35e-01 | 3.96e-05 | 1.42e-02 | 1.09e-05 | 100 | 100 | 100 | 0 | 0 | 0 |
| SCPP_5D * | 1.66e+01 | 1.61e+01 | 1.68e+01 | 4.01e+03 | 1.68e+01 | 1.77e+01 | 7.37e+03 | 1.67e+01 | 1.77e+01 | 7.99e+03 | 4.58e-01 | 4.05e-01 | 0 | 0 | 0 | 2.61e-04 | 2.97e-04 | 1.03e-04 |
| RNDP_6D | -2.17e-04 | -3.71e-01 | -3.59e-01 | 0 | -3.54e-01 | -2.07e-04 | 8.81e+04 | 1.04e+06 | 2.58e+04 | 1.13e+05 | 4.02e+06 | 5.53e+04 | 7 | 0 | 0 | 1.13e-03 | 1.08e-02 | 4.67e-04 |
| OOAUP_7D | -4.07e+03 | -4.36e+03 | -4.53e+03 | 2.66e+07 | 8.24e+02 | 2.54e+07 | 4.37e+09 | 2.75e+09 | 4.48e+09 | 1.64e+10 | 1.00e+10 | 1.64e+10 | 20 | 53 | 47 | 4.37e+01 | 2.75e+01 | 4.48e+01 |
| PS02P_7D | 3.56e+00 | 3.58e+00 | 3.56e+00 | 4.56e+00 | 4.25e+00 | 4.56e+00 | 5.66e+00 | 5.12e+00 | 5.09e+00 | 2.79e+00 | 2.45e+00 | 2.08e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| WMSRP_7D | 3.01e+03 | 2.99e+03 | 3.00e+03 | 3.03e+03 | 2.99e+03 | 3.00e+03 | 3.03e+03 | 3.01e+03 | 3.00e+03 | 1.19e+01 | 1.77e+01 | 4.75e+00 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC1P_9D * | 4.62e+11 | 5.88e+02 | 1.53e+10 | 1.05e+12 | 1.35e+13 | 1.74e+11 | 2.76e+13 | 3.60e+13 | 4.04e+13 | 7.00e+13 | 4.49e+13 | 8.25e+13 | 0 | 0 | 0 | 2.76e+05 | 3.60e+05 | 4.04e+05 |
| HPP_9D | -3.29e-03 | 8.73e+00 | -7.98e-03 | 1.00e+02 | 1.43e+09 | 3.64e+04 | 8.13e+06 | 1.91e+09 | 1.17e+06 | 2.13e+07 | 1.69e+09 | 2.17e+06 | 7 | 0 | 0 | 8.15e-02 | 1.91e+01 | 1.20e-02 |
| PGTDOP_9D | 5.30e-01 | 5.27e-01 | 5.27e-01 | 5.38e-01 | 8.90e-01 | 5.37e-01 | 5.41e-01 | 8.82e-01 | 5.34e-01 | 8.06e-03 | 3.36e-01 | 4.30e-03 | 100 | 100 | 100 | 0 | 0 | 0 |
| MPBP_10D | 3.90e+04 | 3.91e+04 | 3.85e+04 | 3.94e+04 | 4.21e+04 | 3.86e+04 | 3.95e+04 | 4.30e+04 | 3.88e+04 | 3.00e+02 | 3.46e+03 | 8.78e+02 | 100 | 100 | 100 | 0 | 0 | 0 |
| HENDC2P_11D * | 1.87e+12 | 6.09e+05 | 1.22e+11 | 3.74e+12 | 6.09e+05 | 6.52e+11 | 8.70e+12 | 6.67e+11 | 5.98e+12 | 1.95e+13 | 1.76e+12 | 1.95e+13 | 0 | 0 | 0 | 8.70e+04 | 6.67e+03 | 5.98e+04 |
| ODIRSP_14D | 4.46e-02 | 4.50e-02 | 3.41e-02 | 5.09e-02 | 1.74e-01 | 4.65e-02 | 6.48e+06 | 1.94e+07 | 1.94e+07 | 2.51e+07 | 4.01e+07 | 4.01e+07 | 93 | 80 | 80 | 6.48e-02 | 1.94e-01 | 1.94e-01 |
| BPSP_38D * | 2.78e+09 | 1.14e+09 | 2.92e+09 | 4.80e+09 | 2.37e+09 | 4.78e+09 | 4.83e+09 | 2.51e+09 | 4.45e+09 | 1.36e+09 | 1.12e+09 | 1.01e+09 | 0 | 0 | 0 | 4.83e+01 | 2.51e+01 | 4.45e+01 |
| PINBNSP_48D * | 4.10e+09 | 4.05e+09 | 4.00e+09 | 4.32e+09 | 5.16e+09 | 4.74e+09 | 5.08e+09 | 6.09e+09 | 5.41e+09 | 2.39e+09 | 2.02e+09 | 2.95e+09 | 0 | 0 | 0 | 5.08e+01 | 6.09e+01 | 5.41e+01 |

```{=latex}
\endlandscape
```


## Appendix B. Friedman tests and per-pair test file {-}

Supplementary Data D1 (`D1_tests.csv`) lists every pairwise test: suite, D, profile, problem, pair, test (exact Wilcoxon or exact sign test), p, Holm-adjusted p, direction, $\hat A_{12}$ and outcome (W/T/L). The tables below give mean Friedman ranks (lower is better) and the Iman-Davenport statistic $F_{ID}$ with its p-value, per set, dimension and profile. Noisy, unverified and degenerate cells are left out. Engineering ranks order runs by feasibility rate, then mean penalized value; exact ties get average ranks.

Table B1. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, Unshifted, optimum at origin.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10D | 1.63 / 2.18 / 2.18; p = 0.14 | 1.89 / 2.13 / 1.97; p = 0.77 | 1.87 / 2.16 / 1.97; p = 0.68 | 2.11 / 2.11 / 1.79; p = 0.54 | 2.08 / 2.11 / 1.82; p = 0.63 | 1.87 / 2.16 / 1.97; p = 0.68 | 1.95 / 2.21 / 1.84; p = 0.52 | 2.08 / 2.16 / 1.76; p = 0.45 | 1.97 / 2.21 / 1.82; p = 0.48 | 1.92 / 2.26 / 1.82; p = 0.36 |
| 20D | 1.58 / 2.11 / 2.32; p = 0.061 | 1.55 / 2.13 / 2.32; p = 0.045 | 1.68 / 2.29 / 2.03; p = 0.18 | 1.74 / 2.29 / 1.97; p = 0.24 | 1.89 / 2.34 / 1.76; p = 0.18 | 1.76 / 2.39 / 1.84; p = 0.1 | 1.87 / 2.34 / 1.79; p = 0.19 | 1.84 / 2.34 / 1.82; p = 0.19 | 1.74 / 2.42 / 1.84; p = 0.072 | 1.82 / 2.42 / 1.76; p = 0.076 |
| 30D | 1.42 / 2.53 / 2.05; p = 0.0013 | 1.37 / 2.58 / 2.05; p = 0.00026 | 1.50 / 2.53 / 1.97; p = 0.004 | 1.63 / 2.53 / 1.84; p = 0.012 | 1.84 / 2.34 / 1.82; p = 0.19 | 1.79 / 2.45 / 1.76; p = 0.053 | 1.87 / 2.34 / 1.79; p = 0.19 | 1.89 / 2.29 / 1.82; p = 0.3 | 1.79 / 2.34 / 1.87; p = 0.19 | 1.68 / 2.66 / 1.66; p = 0.00085 |
| 50D | 1.42 / 2.58 / 2.00; p = 0.00064 | 1.26 / 2.68 / 2.05; p = 3e-06 | 1.42 / 2.68 / 1.89; p = 8.2e-05 | 1.58 / 2.68 / 1.74; p = 0.00035 | 1.61 / 2.79 / 1.61; p = 1.2e-05 | 1.68 / 2.74 / 1.58; p = 7.5e-05 | 1.68 / 2.61 / 1.71; p = 0.0031 | 1.87 / 2.42 / 1.71; p = 0.067 | 1.82 / 2.50 / 1.68; p = 0.022 | 1.71 / 2.74 / 1.55; p = 6.8e-05 |
| 80D | 1.17 / 2.61 / 2.22; p = 9.2e-07 | 1.39 / 2.78 / 1.83; p = 6.9e-06 | 1.50 / 2.67 / 1.83; p = 0.00049 | 1.50 / 2.78 / 1.72; p = 2.3e-05 | 1.64 / 2.83 / 1.53; p = 3.3e-06 | 1.75 / 2.67 / 1.58; p = 0.00085 | 1.72 / 2.67 / 1.61; p = 0.00094 | 1.75 / 2.67 / 1.58; p = 0.00085 | 1.72 / 2.67 / 1.61; p = 0.00094 | 1.67 / 2.72 / 1.61; p = 0.00021 |
| 120D | 1.14 / 2.47 / 2.39; p = 9.4e-07 | 1.50 / 2.67 / 1.83; p = 0.00049 | 1.50 / 2.78 / 1.72; p = 2.3e-05 | 1.61 / 2.78 / 1.61; p = 3.4e-05 | 1.72 / 2.72 / 1.56; p = 0.00018 | 1.69 / 2.67 / 1.64; p = 0.001 | 1.75 / 2.67 / 1.58; p = 0.00085 | 1.81 / 2.67 / 1.53; p = 0.00062 | 1.69 / 2.72 / 1.58; p = 0.0002 | 1.61 / 2.72 / 1.67; p = 0.00021 |

Table B2. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, Unshifted, optimum off origin.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10D | 2.44 / 1.44 / 2.11; p = 0.091 | 2.44 / 1.44 / 2.11; p = 0.091 | 2.67 / 1.33 / 2.00; p = 0.0091 | 2.56 / 1.33 / 2.11; p = 0.021 | 2.56 / 1.67 / 1.78; p = 0.12 | 2.56 / 1.67 / 1.78; p = 0.12 | 2.22 / 1.78 / 2.00; p = 0.67 | 2.44 / 1.78 / 1.78; p = 0.28 | 2.00 / 2.00 / 2.00; p = 1 | 2.00 / 2.00 / 2.00; p = 1 |
| 20D | 2.11 / 1.67 / 2.22; p = 0.49 | 2.44 / 1.56 / 2.00; p = 0.17 | 2.44 / 1.44 / 2.11; p = 0.091 | 2.67 / 1.44 / 1.89; p = 0.021 | 2.56 / 1.44 / 2.00; p = 0.052 | 2.67 / 1.22 / 2.11; p = 0.0023 | 2.89 / 1.22 / 1.89; p = 5.9e-05 | 2.56 / 1.44 / 2.00; p = 0.052 | 2.33 / 1.44 / 2.22; p = 0.12 | 2.56 / 1.44 / 2.00; p = 0.052 |
| 30D | 2.00 / 1.89 / 2.11; p = 0.91 | 2.11 / 1.89 / 2.00; p = 0.91 | 2.33 / 1.44 / 2.22; p = 0.12 | 2.33 / 1.67 / 2.00; p = 0.39 | 2.44 / 1.44 / 2.11; p = 0.091 | 2.44 / 1.67 / 1.89; p = 0.25 | 2.33 / 1.67 / 2.00; p = 0.39 | 2.44 / 1.44 / 2.11; p = 0.091 | 2.11 / 1.67 / 2.22; p = 0.49 | 2.44 / 1.78 / 1.78; p = 0.28 |
| 50D | 1.78 / 2.11 / 2.11; p = 0.74 | 1.89 / 2.00 / 2.11; p = 0.91 | 1.89 / 2.00 / 2.11; p = 0.91 | 2.22 / 1.67 / 2.11; p = 0.49 | 2.22 / 1.67 / 2.11; p = 0.49 | 2.44 / 1.44 / 2.11; p = 0.091 | 2.22 / 1.67 / 2.11; p = 0.49 | 2.56 / 1.44 / 2.00; p = 0.052 | 2.56 / 1.44 / 2.00; p = 0.052 | 2.33 / 1.89 / 1.78; p = 0.49 |
| 80D | 1.78 / 2.11 / 2.11; p = 0.74 | 1.67 / 2.11 / 2.22; p = 0.49 | 2.00 / 2.00 / 2.00; p = 1 | 2.11 / 2.00 / 1.89; p = 0.91 | 2.11 / 1.89 / 2.00; p = 0.91 | 2.11 / 1.89 / 2.00; p = 0.91 | 2.33 / 1.67 / 2.00; p = 0.39 | 2.44 / 1.67 / 1.89; p = 0.25 | 2.44 / 1.89 / 1.67; p = 0.25 | 2.22 / 2.11 / 1.67; p = 0.49 |
| 120D | 1.61 / 2.11 / 2.28; p = 0.36 | 2.11 / 2.11 / 1.78; p = 0.74 | 1.89 / 2.11 / 2.00; p = 0.91 | 2.00 / 2.11 / 1.89; p = 0.91 | 2.00 / 2.11 / 1.89; p = 0.91 | 2.11 / 2.11 / 1.78; p = 0.74 | 2.11 / 2.11 / 1.78; p = 0.74 | 2.11 / 2.11 / 1.78; p = 0.74 | 2.11 / 2.11 / 1.78; p = 0.74 | 2.22 / 2.11 / 1.67; p = 0.49 |

Table B3. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, Shifted.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10D | 2.91 / 1.09 / 2.00; p = 2.5e-08 | 2.91 / 1.09 / 2.00; p = 2.5e-08 | 2.82 / 1.00 / 2.18; p = 5.3e-09 | 2.82 / 1.09 / 2.09; p = 8.8e-07 | 3.00 / 1.09 / 1.91; p = 1.5e-11 | 2.73 / 1.18 / 2.09; p = 9.7e-05 | 2.73 / 1.00 / 2.27; p = 9.4e-08 | 2.73 / 1.09 / 2.18; p = 7.1e-06 | 2.55 / 1.55 / 1.91; p = 0.052 | 2.09 / 1.91 / 2.00; p = 0.92 |
| 20D | 2.55 / 1.36 / 2.09; p = 0.012 | 3.00 / 1.09 / 1.91; p = 1.5e-11 | 2.91 / 1.00 / 2.09; p = 1.5e-11 | 2.82 / 1.05 / 2.14; p = 1e-07 | 2.73 / 1.00 / 2.27; p = 9.4e-08 | 2.73 / 1.09 / 2.18; p = 7.1e-06 | 2.91 / 1.00 / 2.09; p = 1.5e-11 | 2.64 / 1.09 / 2.27; p = 2.5e-05 | 2.36 / 1.45 / 2.18; p = 0.072 | 2.36 / 1.82 / 1.82; p = 0.35 |
| 30D | 1.73 / 2.45 / 1.82; p = 0.18 | 2.91 / 1.18 / 1.91; p = 8.8e-07 | 2.82 / 1.18 / 2.00; p = 1.6e-05 | 2.82 / 1.18 / 2.00; p = 1.6e-05 | 2.82 / 1.00 / 2.18; p = 5.3e-09 | 2.73 / 1.00 / 2.27; p = 9.4e-08 | 2.73 / 1.27 / 2.00; p = 0.00054 | 2.45 / 1.64 / 1.91; p = 0.15 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.27 / 1.73 / 2.00; p = 0.46 |
| 50D | 1.64 / 2.64 / 1.73; p = 0.026 | 2.36 / 1.45 / 2.18; p = 0.072 | 2.82 / 1.18 / 2.00; p = 1.6e-05 | 2.91 / 1.36 / 1.73; p = 2.5e-05 | 2.64 / 1.45 / 1.91; p = 0.012 | 2.64 / 1.45 / 1.91; p = 0.012 | 2.64 / 1.45 / 1.91; p = 0.012 | 2.36 / 1.64 / 2.00; p = 0.24 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.27 / 1.73 / 2.00; p = 0.46 |
| 80D | 1.82 / 2.64 / 1.55; p = 0.02 | 1.45 / 2.64 / 1.91; p = 0.012 | 2.27 / 1.45 / 2.27; p = 0.08 | 2.82 / 1.55 / 1.64; p = 0.0009 | 2.82 / 1.55 / 1.64; p = 0.0009 | 2.45 / 1.45 / 2.09; p = 0.052 | 2.55 / 1.64 / 1.82; p = 0.072 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.36 / 1.73 / 1.91; p = 0.32 | 2.00 / 1.73 / 2.27; p = 0.46 |
| 120D | 1.64 / 2.64 / 1.73; p = 0.026 | 1.36 / 2.64 / 2.00; p = 0.0056 | 1.55 / 2.64 / 1.82; p = 0.02 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.36 / 1.64 / 2.00; p = 0.24 | 2.45 / 1.64 / 1.91; p = 0.15 | 2.27 / 1.64 / 2.09; p = 0.32 | 2.45 / 1.64 / 1.91; p = 0.15 | 2.18 / 1.73 / 2.09; p = 0.55 |

Table B4. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, CEC2014.

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| 10D | 2.60 / 1.40 / 2.00; p = 2.4e-06 | 2.43 / 1.57 / 2.00; p = 0.0024 | 2.43 / 1.40 / 2.17; p = 5.3e-05 | 2.33 / 1.63 / 2.03; p = 0.022 | 2.37 / 1.53 / 2.10; p = 0.003 | 2.53 / 1.43 / 2.03; p = 2.8e-05 | 2.47 / 1.60 / 1.93; p = 0.0021 | 2.27 / 1.87 / 1.87; p = 0.2 | 2.17 / 1.90 / 1.93; p = 0.54 | 2.17 / 2.10 / 1.73; p = 0.2 |
| 20D | 2.43 / 1.67 / 1.90; p = 0.0077 | 2.63 / 1.47 / 1.90; p = 4.1e-06 | 2.50 / 1.60 / 1.90; p = 0.0011 | 2.57 / 1.53 / 1.90; p = 9.1e-05 | 2.57 / 1.53 / 1.90; p = 9.1e-05 | 2.57 / 1.47 / 1.97; p = 2.8e-05 | 2.70 / 1.47 / 1.83; p = 3.5e-07 | 2.53 / 1.57 / 1.90; p = 0.00034 | 2.43 / 1.57 / 2.00; p = 0.0024 | 2.37 / 1.70 / 1.93; p = 0.029 |
| 30D | 2.13 / 1.97 / 1.90; p = 0.66 | 2.30 / 1.73 / 1.97; p = 0.086 | 2.43 / 1.60 / 1.97; p = 0.0039 | 2.50 / 1.57 / 1.93; p = 0.00071 | 2.57 / 1.63 / 1.80; p = 0.00026 | 2.57 / 1.57 / 1.87; p = 0.00014 | 2.57 / 1.50 / 1.93; p = 5.3e-05 | 2.40 / 1.63 / 1.97; p = 0.0097 | 2.47 / 1.57 / 1.97; p = 0.0014 | 2.37 / 1.73 / 1.90; p = 0.037 |
| 50D | 1.83 / 2.10 / 2.07; p = 0.54 | 2.20 / 1.77 / 2.03; p = 0.24 | 2.37 / 1.73 / 1.90; p = 0.037 | 2.53 / 1.67 / 1.80; p = 0.00081 | 2.60 / 1.60 / 1.80; p = 7.3e-05 | 2.57 / 1.57 / 1.87; p = 0.00014 | 2.67 / 1.60 / 1.73; p = 6.4e-06 | 2.53 / 1.57 / 1.90; p = 0.00034 | 2.53 / 1.63 / 1.83; p = 0.00066 | 2.47 / 1.70 / 1.83; p = 0.0049 |
| 100D | 1.60 / 2.67 / 1.73; p = 6.4e-06 | 2.03 / 2.30 / 1.67; p = 0.045 | 2.23 / 1.93 / 1.83; p = 0.28 | 2.53 / 1.73 / 1.73; p = 0.00095 | 2.67 / 1.63 / 1.70; p = 7.5e-06 | 2.67 / 1.63 / 1.70; p = 7.5e-06 | 2.50 / 1.67 / 1.83; p = 0.0019 | 2.60 / 1.60 / 1.80; p = 7.3e-05 | 2.57 / 1.50 / 1.93; p = 5.3e-05 | 2.40 / 1.67 / 1.93; p = 0.014 |

Table B5. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, Engineering (all 20).

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| own D | 2.55 / 1.75 / 1.70; p = 0.0074 | 2.60 / 1.60 / 1.80; p = 0.0019 | 2.70 / 1.45 / 1.85; p = 4.8e-05 | 2.60 / 1.55 / 1.85; p = 0.0014 | 2.50 / 1.60 / 1.90; p = 0.011 | 2.60 / 1.50 / 1.90; p = 0.00087 | 2.35 / 1.60 / 2.05; p = 0.054 | 2.40 / 1.85 / 1.75; p = 0.084 | 2.15 / 2.00 / 1.85; p = 0.65 | 2.10 / 2.35 / 1.55; p = 0.031 |

Table B6. Friedman ranks (LN / ILS / GWO) and Iman-Davenport p, Engineering (15 solvable).

| D | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| own D | 2.47 / 1.80 / 1.73; p = 0.081 | 2.47 / 1.73 / 1.80; p = 0.081 | 2.60 / 1.53 / 1.87; p = 0.0071 | 2.60 / 1.67 / 1.73; p = 0.012 | 2.47 / 1.73 / 1.80; p = 0.081 | 2.47 / 1.67 / 1.87; p = 0.07 | 2.27 / 1.80 / 1.93; p = 0.43 | 2.33 / 2.07 / 1.60; p = 0.13 | 2.13 / 2.27 / 1.60; p = 0.16 | 2.07 / 2.60 / 1.33; p = 0.00071 |


## Supplementary Tables {-}

These tables belong to Section 5. They are generated from the claims ledger by script. Tables S3 to S5 are summaries: each cell sums the W/T/L of one group over dimensions, adds problems of different dimensions, and is not a test.

**Table S1.** Friedman ranks (LN / ILS / GWO), Iman–Davenport $F_{ID}$ and p at 5000 × 10 (confirmatory), per set and dimension. A lower rank is better. Tied ranks are averaged. The p-values are not corrected across tests.

| Set | $D$ | Ranks LN / ILS / GWO; $F_{ID}$; p |
|---|---|---|
| origin | $10$ | 1.92 / 2.26 / 1.82; F_ID = 1.04; p = 0.363 |
| origin | $20$ | 1.82 / 2.42 / 1.76; F_ID = 2.78; p = 0.0756 |
| origin | $30$ | 1.68 / 2.66 / 1.66; F_ID = 8.66; p = 0.000851 |
| origin | $50$ | 1.71 / 2.74 / 1.55; F_ID = 12.69; p = 6.76e-05 |
| origin | $80$ | 1.67 / 2.72 / 1.61; F_ID = 10.96; p = 0.000212 |
| origin | $120$ | 1.61 / 2.72 / 1.67; F_ID = 10.96; p = 0.000212 |
| off-origin | $10$ | 2.00 / 2.00 / 2.00; F_ID = 0.00; p = 1 |
| off-origin | $20$ | 2.56 / 1.44 / 2.00; F_ID = 3.57; p = 0.0522 |
| off-origin | $30$ | 2.44 / 1.78 / 1.78; F_ID = 1.39; p = 0.277 |
| off-origin | $50$ | 2.33 / 1.89 / 1.78; F_ID = 0.76; p = 0.485 |
| off-origin | $80$ | 2.22 / 2.11 / 1.67; F_ID = 0.76; p = 0.485 |
| off-origin | $120$ | 2.22 / 2.11 / 1.67; F_ID = 0.76; p = 0.485 |
| shifted | $10$ | 2.09 / 1.91 / 2.00; F_ID = 0.08; p = 0.92 |
| shifted | $20$ | 2.36 / 1.82 / 1.82; F_ID = 1.10; p = 0.352 |
| shifted | $30$ | 2.27 / 1.73 / 2.00; F_ID = 0.80; p = 0.462 |
| shifted | $50$ | 2.27 / 1.73 / 2.00; F_ID = 0.80; p = 0.462 |
| shifted | $80$ | 2.00 / 1.73 / 2.27; F_ID = 0.80; p = 0.462 |
| shifted | $120$ | 2.18 / 1.73 / 2.09; F_ID = 0.61; p = 0.551 |
| CEC2014 | $10$ | 2.17 / 2.10 / 1.73; F_ID = 1.67; p = 0.197 |
| CEC2014 | $20$ | 2.37 / 1.70 / 1.93; F_ID = 3.75; p = 0.0295 |
| CEC2014 | $30$ | 2.37 / 1.73 / 1.90; F_ID = 3.50; p = 0.0366 |
| CEC2014 | $50$ | 2.47 / 1.70 / 1.83; F_ID = 5.85; p = 0.00486 |
| CEC2014 | $100$ | 2.40 / 1.67 / 1.93; F_ID = 4.63; p = 0.0136 |
| engineering (20) | own | 2.10 / 2.35 / 1.55; F_ID = 3.82; p = 0.0307 |
| engineering-solvable (15) | own | 2.07 / 2.60 / 1.33; F_ID = 9.51; p = 0.000706 |

**Table S2.** Friedman ranks (LN / ILS / GWO), Iman–Davenport $F_{ID}$ and p at 10 × 5000, per set and dimension. A lower rank is better.

| Set | $D$ | Ranks LN / ILS / GWO; $F_{ID}$; p |
|---|---|---|
| origin | $10$ | 1.63 / 2.18 / 2.18; F_ID = 2.04; p = 0.145 |
| origin | $20$ | 1.58 / 2.11 / 2.32; F_ID = 3.03; p = 0.0608 |
| origin | $30$ | 1.42 / 2.53 / 2.05; F_ID = 7.99; p = 0.00134 |
| origin | $50$ | 1.42 / 2.58 / 2.00; F_ID = 9.08; p = 0.000644 |
| origin | $80$ | 1.17 / 2.61 / 2.22; F_ID = 21.52; p = 9.15e-07 |
| origin | $120$ | 1.14 / 2.47 / 2.39; F_ID = 21.45; p = 9.43e-07 |
| off-origin | $10$ | 2.44 / 1.44 / 2.11; F_ID = 2.80; p = 0.0906 |
| off-origin | $20$ | 2.11 / 1.67 / 2.22; F_ID = 0.76; p = 0.485 |
| off-origin | $30$ | 2.00 / 1.89 / 2.11; F_ID = 0.10; p = 0.905 |
| off-origin | $50$ | 1.78 / 2.11 / 2.11; F_ID = 0.31; p = 0.739 |
| off-origin | $80$ | 1.78 / 2.11 / 2.11; F_ID = 0.31; p = 0.739 |
| off-origin | $120$ | 1.61 / 2.11 / 2.28; F_ID = 1.09; p = 0.358 |
| shifted | $10$ | 2.91 / 1.09 / 2.00; F_ID = 47.62; p = 2.48e-08 |
| shifted | $20$ | 2.55 / 1.36 / 2.09; F_ID = 5.51; p = 0.0124 |
| shifted | $30$ | 1.73 / 2.45 / 1.82; F_ID = 1.86; p = 0.181 |
| shifted | $50$ | 1.64 / 2.64 / 1.73; F_ID = 4.40; p = 0.026 |
| shifted | $80$ | 1.82 / 2.64 / 1.55; F_ID = 4.76; p = 0.0204 |
| shifted | $120$ | 1.64 / 2.64 / 1.73; F_ID = 4.40; p = 0.026 |
| CEC2014 | $10$ | 2.60 / 1.40 / 2.00; F_ID = 16.31; p = 2.39e-06 |
| CEC2014 | $20$ | 2.43 / 1.67 / 1.90; F_ID = 5.30; p = 0.00771 |
| CEC2014 | $30$ | 2.13 / 1.97 / 1.90; F_ID = 0.43; p = 0.656 |
| CEC2014 | $50$ | 1.83 / 2.10 / 2.07; F_ID = 0.63; p = 0.539 |
| CEC2014 | $100$ | 1.60 / 2.67 / 1.73; F_ID = 14.79; p = 6.44e-06 |
| engineering (20) | own | 2.55 / 1.75 / 1.70; F_ID = 5.60; p = 0.00741 |
| engineering-solvable (15) | own | 2.47 / 1.80 / 1.73; F_ID = 2.76; p = 0.0808 |

**Table S3.** LN vs GWO: W/T/L summed over dimensions (summary). The columns run from the profile with the fewest epochs to the confirmatory profile. The degenerate group is shown separately.

| Group | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| origin | 59/48/5 | 57/49/6 | 45/55/12 | 26/70/16 | 13/87/12 | 7/93/12 | 3/93/16 | 2/99/11 | 2/96/14 | 0/102/10 |
| off-origin | 16/28/10 | 13/31/10 | 11/28/15 | 6/32/16 | 1/36/17 | 1/32/21 | 0/41/13 | 1/38/15 | 0/45/9 | 0/46/8 |
| unverified | 0/36/2 | 0/33/5 | 0/33/5 | 0/34/4 | 0/35/3 | 0/33/5 | 0/33/5 | 0/32/6 | 0/28/10 | 0/31/7 |
| noisy | 10/2/0 | 9/3/0 | 3/9/0 | 0/12/0 | 0/11/1 | 0/12/0 | 0/10/2 | 0/11/1 | 0/12/0 | 0/12/0 |
| shifted | 1/58/7 | 6/42/18 | 1/46/19 | 0/40/26 | 0/53/13 | 0/50/16 | 0/56/10 | 0/56/10 | 0/60/6 | 0/60/6 |
| cec | 5/133/12 | 9/120/21 | 5/119/26 | 4/113/33 | 3/119/28 | 1/126/23 | 1/128/21 | 1/130/19 | 0/133/17 | 2/129/19 |
| eng-solvable | 0/9/6 | 0/9/6 | 0/10/5 | 0/10/5 | 0/7/8 | 0/9/6 | 0/10/5 | 0/8/7 | 0/9/6 | 0/9/6 |
| eng-never | 0/3/2 | 0/3/2 | 0/3/2 | 0/3/2 | 0/2/3 | 0/3/2 | 0/3/2 | 0/3/2 | 0/4/1 | 0/4/1 |
| degenerate | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 | 0/2/1 |

**Table S4.** ILS vs GWO: W/T/L summed over dimensions (summary).

| Group | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| origin | 10/68/34 | 8/55/49 | 5/55/52 | 4/50/58 | 4/53/55 | 8/51/53 | 9/51/52 | 10/47/55 | 11/44/57 | 7/41/64 |
| off-origin | 21/18/15 | 27/10/17 | 28/12/14 | 30/11/13 | 31/12/11 | 31/12/11 | 31/13/10 | 31/12/11 | 29/15/10 | 24/17/13 |
| unverified | 12/25/1 | 9/28/1 | 9/28/1 | 13/23/2 | 14/22/2 | 14/22/2 | 14/22/2 | 14/20/4 | 12/23/3 | 12/21/5 |
| noisy | 0/3/9 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/0/12 |
| shifted | 13/32/21 | 32/22/12 | 39/19/8 | 45/13/8 | 47/11/8 | 48/8/10 | 43/15/8 | 40/14/12 | 41/10/15 | 38/8/20 |
| cec | 19/119/12 | 38/96/16 | 47/83/20 | 56/71/23 | 64/68/18 | 66/61/23 | 62/68/20 | 62/64/24 | 59/72/19 | 46/74/30 |
| eng-solvable | 5/8/2 | 5/9/1 | 5/8/2 | 4/7/4 | 4/9/2 | 4/7/4 | 4/7/4 | 2/8/5 | 1/9/5 | 0/7/8 |
| eng-never | 3/1/1 | 2/3/0 | 2/3/0 | 2/2/1 | 3/1/1 | 2/2/1 | 2/2/1 | 2/2/1 | 2/2/1 | 1/3/1 |
| degenerate | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 |

**Table S5.** ILS vs LN: W/T/L summed over dimensions (summary). W means that ILS wins.

| Group | 10 × 5000 | 25 × 2000 | 50 × 1000 | 100 × 500 | 200 × 250 | 250 × 200 | 500 × 100 | 1000 × 50 | 2000 × 25 | 5000 × 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| origin | 7/40/65 | 8/43/61 | 8/48/56 | 7/53/52 | 9/49/54 | 13/46/53 | 11/52/49 | 9/49/54 | 10/48/54 | 9/39/64 |
| off-origin | 23/11/20 | 28/8/18 | 32/6/16 | 29/13/12 | 31/13/10 | 32/12/10 | 32/14/8 | 33/11/10 | 31/14/9 | 27/15/12 |
| unverified | 17/20/1 | 17/20/1 | 15/22/1 | 15/22/1 | 18/18/2 | 17/19/2 | 19/18/1 | 20/14/4 | 19/17/2 | 17/18/3 |
| noisy | 0/0/12 | 0/0/12 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/1/11 | 0/0/12 |
| shifted | 23/19/24 | 40/7/19 | 49/8/9 | 56/4/6 | 56/5/5 | 55/6/5 | 53/6/7 | 46/11/9 | 41/15/10 | 41/10/15 |
| cec | 36/92/22 | 59/70/21 | 76/54/20 | 81/52/17 | 88/47/15 | 81/52/17 | 78/55/17 | 79/54/17 | 73/59/18 | 56/74/20 |
| eng-solvable | 5/10/0 | 5/10/0 | 6/6/3 | 5/7/3 | 4/8/3 | 5/7/3 | 4/7/4 | 3/9/3 | 2/11/2 | 1/8/6 |
| eng-never | 3/2/0 | 3/2/0 | 3/2/0 | 3/2/0 | 3/2/0 | 4/1/0 | 4/1/0 | 4/1/0 | 3/2/0 | 1/4/0 |
| degenerate | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 | 1/2/0 |


## References {-}

Arcuri, A., & Briand, L. (2011). A practical guide for using statistical tests to assess randomized algorithms in software engineering. In *Proceedings of the 33rd International Conference on Software Engineering (ICSE)*, 1–10. doi:[10.1145/1985793.1985795](https://doi.org/10.1145/1985793.1985795)

Auger, A., & Hansen, N. (2005). A restart CMA evolution strategy with increasing population size. In *2005 IEEE Congress on Evolutionary Computation*, 1769–1776. doi:[10.1109/CEC.2005.1554902](https://doi.org/10.1109/CEC.2005.1554902) *(IPOP-CMA-ES)*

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

Derrac, J., García, S., Molina, D., & Herrera, F. (2011). A practical tutorial on the use of nonparametric statistical tests as a methodology for comparing evolutionary and swarm intelligence algorithms. *Swarm and Evolutionary Computation*, 1(1), 3–18. doi:[10.1016/j.swevo.2011.02.002](https://doi.org/10.1016/j.swevo.2011.02.002)

Dhiman, R., Sood, M., & Thakur, J. (2026). A decade survey on exploration-exploitation trade-off in Metaheuristics: A proposal for conceptual framework-based validation model. *Computer Science Review*, 61, 100944. doi:[10.1016/j.cosrev.2026.100944](https://doi.org/10.1016/j.cosrev.2026.100944)

Doerr, C., Wang, H., Ye, F., van Rijn, S., & Bäck, T. (2018). IOHprofiler: A benchmarking and profiling tool for iterative optimization heuristics. *arXiv preprint*. arXiv: `1810.05281`

Dolan, E. D., & Moré, J. J. (2002). Benchmarking optimization software with performance profiles. *Mathematical Programming*, 91(2), 201–213. doi:[10.1007/s101070100263](https://doi.org/10.1007/s101070100263)

Eftimov, T., Korošec, P., & Koroušić Seljak, B. (2017). A Novel Approach to statistical comparison of meta-heuristic stochastic optimization algorithms using deep statistics. *Information Sciences*, 417, 186–215. doi:[10.1016/j.ins.2017.07.015](https://doi.org/10.1016/j.ins.2017.07.015)

Eiben, A., & Smit, S. (2011). Parameter tuning for configuring and analyzing evolutionary algorithms. *Swarm and Evolutionary Computation*, 1(1), 19–31. doi:[10.1016/j.swevo.2011.02.001](https://doi.org/10.1016/j.swevo.2011.02.001)

Faris, H., Aljarah, I., Al-Betar, M. A., & Mirjalili, S. (2018). Grey wolf optimizer: a review of recent variants and applications. *Neural Computing and Applications*, 30(2), 413–435. doi:[10.1007/s00521-017-3272-5](https://doi.org/10.1007/s00521-017-3272-5) *(GWO Review)*

Friedman, M. (1937). The use of ranks to avoid the assumption of normality implicit in the analysis of variance. *Journal of the American Statistical Association*, 32(200), 675–701. doi:[10.1080/01621459.1937.10503522](https://doi.org/10.1080/01621459.1937.10503522)

García, S., Molina, D., Lozano, M., & Herrera, F. (2009). A study on the use of non-parametric tests for analyzing the evolutionary algorithms' behaviour: a case study on the CEC'2005 Special Session on Real Parameter Optimization. *Journal of Heuristics*, 15(6), 617–644. doi:[10.1007/s10732-008-9080-4](https://doi.org/10.1007/s10732-008-9080-4)

Gould, N., & Scott, J. (2016). A Note on Performance Profiles for Benchmarking Software. *ACM Transactions on Mathematical Software*, 43(2), 1–5. doi:[10.1145/2950048](https://doi.org/10.1145/2950048)

Hansen, N., & Ostermeier, A. (2001). Completely derandomized self-adaptation in evolution strategies. *Evolutionary Computation*, 9(2), 159–195. doi:[10.1162/106365601750190398](https://doi.org/10.1162/106365601750190398) *(CMA-ES)*

Hansen, N. (2009). Benchmarking a BI-population CMA-ES on the BBOB-2009 function testbed. In *Proceedings of the 11th Annual Conference Companion on Genetic and Evolutionary Computation (GECCO '09)*, 2389–2396. doi:[10.1145/1570256.1570333](https://doi.org/10.1145/1570256.1570333) *(BIPOP-CMA-ES)*

Hansen, N., Auger, A., Ros, R., Mersmann, O., Tušar, T., & Brockhoff, D. (2020). COCO: a platform for comparing continuous optimizers in a black-box setting. *Optimization Methods and Software*, 36(1), 114–144. doi:[10.1080/10556788.2020.1808977](https://doi.org/10.1080/10556788.2020.1808977)

Hansen, N., Auger, A., Brockhoff, D., & Tusar, T. (2022). Anytime Performance Assessment in Blackbox Optimization Benchmarking. *IEEE Transactions on Evolutionary Computation*, 26(6), 1293–1305. doi:[10.1109/tevc.2022.3210897](https://doi.org/10.1109/tevc.2022.3210897)

Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70. JSTOR: <https://www.jstor.org/stable/4615733>

Hooker, J. N. (1995). Testing heuristics: We have it all wrong. *Journal of Heuristics*, 1(1), 33–42. doi:[10.1007/bf02430364](https://doi.org/10.1007/bf02430364)

Hutter, F., Hoos, H. H., Leyton-Brown, K., & Stuetzle, T. (2009). ParamILS: An Automatic Algorithm Configuration Framework. *Journal of Artificial Intelligence Research*, 36, 267–306. doi:[10.1613/jair.2861](https://doi.org/10.1613/jair.2861)

Iman, R. L., & Davenport, J. M. (1980). Approximations of the critical region of the Friedman statistic. *Communications in Statistics – Theory and Methods*, 9(6), 571–595. doi:[10.1080/03610928008827904](https://doi.org/10.1080/03610928008827904)

Kononova, A. V., Corne, D. W., De Wilde, P., Shneer, V., & Caraffini, F. (2015). Structural bias in population-based algorithms. *Information Sciences*, 298, 468–490. doi:[10.1016/j.ins.2014.11.035](https://doi.org/10.1016/j.ins.2014.11.035)

Kůdela, J. (2022). A critical problem in benchmarking and analysis of evolutionary computation methods. *Nature Machine Intelligence*, 4(12), 1238–1245. doi:[10.1038/s42256-022-00579-0](https://doi.org/10.1038/s42256-022-00579-0)

Kumar, A., Price, K. V., Mohamed, A. W., Hadi, A. A., & Suganthan, P. N. (2021). *Problem Definitions and Evaluation Criteria for the CEC 2022 Special Session and Competition on Single Objective Bound Constrained Numerical Optimization.* Technical Report, Nanyang Technological University, Singapore. *(IEEE CEC 2022)*

Liang, J. J., Qu, B. Y., & Suganthan, P. N. (2013). *Problem Definitions and Evaluation Criteria for the CEC 2014 Special Session and Competition on Single Objective Real-Parameter Numerical Optimization.* Technical Report 201311, Computational Intelligence Laboratory, Zhengzhou University, Zhengzhou, China, and Nanyang Technological University, Singapore, December 2013. *(IEEE CEC 2014)*

Long, W., Jiao, J., Liang, X.-M., & Tang, M.-Z. (2018). Inspired grey wolf optimizer for solving large-scale function optimization problems. *Applied Mathematical Modelling*, 60, 112–126. doi:[10.1016/j.apm.2018.03.005](https://doi.org/10.1016/j.apm.2018.03.005) *(IGWO — Nonlinear Convergence)*

López-Ibáñez, M., Dubois-Lacoste, J., Pérez Cáceres, L., Birattari, M., & Stützle, T. (2016). The irace package: Iterated racing for automatic algorithm configuration. *Operations Research Perspectives*, 3, 43–58. doi:[10.1016/j.orp.2016.09.002](https://doi.org/10.1016/j.orp.2016.09.002)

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
