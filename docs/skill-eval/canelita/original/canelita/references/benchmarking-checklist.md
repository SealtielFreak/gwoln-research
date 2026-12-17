# Benchmarking checklist

Use at Gate 2, before any result is inspected. Every item ends as "done", "not applicable, because ..." or "PENDING".

## Contents

- Goals and hypotheses
- Suites and protocols
- Budget, stopping and bounds
- Center bias
- Parameter tuning
- Competitors
- Ablation and behavior analysis
- Cost and scalability
- Reproducibility manifest
- Key sources

## Goals and hypotheses

- [ ] One hypothesis per contribution, stated before running the final experiments.
- [ ] The goal of the benchmark is explicit: compare final quality, anytime performance, robustness, cost, or understand a mechanism.

## Suites and protocols

- [ ] Use standard suites with their official protocol, and cite the official technical report of each suite. Read the report before fixing dimensions, budgets and runs.
- [ ] Prefer shifted and rotated instances, so that results do not depend on the location of the optimum.
- [ ] Commonly used protocols, as reported in competitor papers that cite the official rules. Verify each against the official report before use:

| Suite | Functions | Dimensions | Budget (MaxFEs) | Runs |
| --- | --- | --- | --- | --- |
| CEC 2017 bound-constrained | 30 (often 29, F2 excluded) | 10, 30, 50, 100 | 10000 x D | 51 |
| CEC 2020 bound-constrained | 10 | 5, 10, 15, 20 | 50 000, 1 000 000, 3 000 000, 10 000 000 | 30 |
| CEC 2022 bound-constrained | 12 | 10, 20 | 200 000, 1 000 000 | 30 |
| BBOB (COCO) | 24 noiseless functions, several instances each | 2 to 40 and larger | defined by the experimenter, reported in evaluations per dimension | instances per COCO protocol |

- [ ] For recent CEC editions (2024 onward), read the official report: protocols and ranking rules have changed, and some recent rankings reward both final accuracy and speed to target.
- [ ] For the SHADE and LSHADE family, a common choice is CEC 2017 plus CEC 2022 for tradition and comparability, and BBOB for anytime analysis.

## Budget, stopping and bounds

- [ ] Budget expressed in objective-function evaluations and identical for every algorithm.
- [ ] Every evaluation is counted, including those spent in restarts, local search, archives or repairs.
- [ ] Same stopping criterion for every algorithm. If an error threshold stops a run early, it applies to all.
- [ ] Bound handling rule declared and identical where the competitors allow it. Bound handling has a large effect on DE variants.
- [ ] Failed runs and outliers: rule declared in advance; no run is discarded after seeing results.

## Center bias

- [ ] No operator is attracted to the center of the domain, to the origin, or to any point derived from the bounds.
- [ ] Check: run the proposal on the same functions with the optimum shifted away from the center. A large drop in performance signals a bias that makes the comparison meaningless.
- [ ] State the check and its outcome in Section 3.6.

## Parameter tuning

- [ ] Every parameter has a declared origin: inherited from the base algorithm, tuned, or fixed by a sensitivity analysis.
- [ ] If the proposal is tuned, every tunable competitor gets the same tuning procedure and budget. Comparing a tuned proposal against untuned competitors is not a fair comparison.
- [ ] Tuning instances are separate from evaluation instances (different functions, dimensions or instance IDs).
- [ ] The tuning process is reproducible: tool (for example irace), configuration, budget, seeds and the resulting configurations are published.
- [ ] If competitors are not tuned, use the parameters published by their authors and say so.

## Competitors

- [ ] The unmodified base algorithm.
- [ ] For hybrids, each component on its own where possible.
- [ ] The closest variants of the same family.
- [ ] Recent state of the art of the family, for example top entries of recent CEC competitions. Check the most recent competition results rather than relying on memory.
- [ ] Classical baselines only as additional context, never as the only competitors.
- [ ] Implementations: original code from the authors or a well-known library, with versions. Declare any reimplementation and how it was validated.

## Ablation and behavior analysis

- [ ] One variant per new mechanism switched off, plus the full proposal.
- [ ] Same budget, runs and statistics as the main comparison.
- [ ] A mechanism claim ("M_i reduces stagnation") is demonstrated only with ablation or behavior evidence (diversity, parameter trajectories, success rates).
- [ ] For adaptive mechanisms, record the dynamics of F, CR, population size or migration across the run.

## Cost and scalability

- [ ] Wall-clock time per evaluation and total, under declared hardware and load conditions.
- [ ] Complexity per iteration compared with the base algorithm.
- [ ] Behavior as dimension grows.

## Reproducibility manifest

- [ ] Repository with code, configurations and seeds.
- [ ] Software versions, operating system and hardware.
- [ ] Raw results in an open format (CSV or JSON), one row per run and, for anytime analysis, one row per logged evaluation.
- [ ] One command that regenerates every table and figure.

## Key sources

Verify each before citing, following citation-verification-protocol.md.

- Bartz-Beielstein et al., "Benchmarking in Optimization: Best Practice and Open Issues", arXiv:2007.03488, 2020.
- López-Ibáñez, Branke and Paquete, "Reproducibility in Evolutionary Computation", ACM TELO, 2021.
- López-Ibáñez et al., "The irace package: Iterated racing for automatic algorithm configuration", Operations Research Perspectives 3:43-58, 2016.
- Hansen et al., "COCO: a platform for comparing continuous optimizers in a black-box setting", Optimization Methods and Software 36:114-144, 2021.
- Kudela, "A critical problem in benchmarking and analysis of evolutionary computation methods", Nature Machine Intelligence 4:1238-1245, 2022.
- Aranha et al., "Metaphor-based metaheuristics, a call for action: the elephant in the room", Swarm Intelligence 16:1-6, 2022.
