"""Two-arm analysis for the ILSMGWO article: ILSMGWO vs GWO (v4) and the v5 ablation contrasts.

    .venv/bin/python analyze.py V4_DIR V5_DIR > results.md        (also writes tests.csv next to this script)

Data:
- v4 (cmenlab commit 2145c99): ILSMGWO and GWO, 30 runs, seeds 1000-1029.
- v5 (commit d69111f): the ILSMGWO variants on the same seeds. ILSM-full reproduces v4 ILSMGWO exactly.

Rules:
- Every test uses only the two arms being compared, so no result depends on other algorithms.
- Values within 1e-8 of f_global count as f_global.
- Two-sided Wilcoxon signed-rank, paired by seed, zero differences dropped (scipy default). If every
  difference is zero: tie, p = 1.
- Holm within (contrast, suite, D, profile). There is no correction across contrasts: each ablation
  contrast is its own family.
- W/T/L is counted from the first arm's side.
- Engineering is feasibility first (Deb): the 60 runs of the two arms are ranked by (infeasible,
  violation if infeasible, fitness if feasible), with average ranks for ties. The test runs on the paired ranks.
- A12 (Vargha-Delaney) = P(first better) + 0.5 P(tie), unpaired, on the same values the test uses.
- Math cells carry the optimum-location group from 2026-12-07-sweep/optima.csv.
- RobotGripperProblem is a line-for-line copy of SCPP in enoppy: it is excluded from the tests
  (20 distinct engineering problems); Appendix A lists it, marked as a duplicate.
- full_check duplicates main (a reproducibility check), not a contrast.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).parent
V4, V5 = Path(sys.argv[1]), Path(sys.argv[2])
TOL, ALPHA = 1e-8, 0.05
SUITES = "shifted", "cec", "math", "eng"  # shifted first (project rule)
DIMS = {"eng": ["fixed"], "cec": ["10D", "20D", "30D", "50D", "100D"],
        "shifted": ["10D", "20D", "30D", "50D", "80D", "120D"], "math": ["10D", "20D", "30D", "50D", "80D", "120D"]}
# (contrast, first arm, second arm, source of the first arm, source of the second arm)
CONTRASTS = [
    ("main", "ILSMGWO", "GWO", "v4", "v4"),
    ("adaptation", "ILSM-full", "ILSM-noUpd", "v5", "v5"),
    ("cauchy", "ILSM-noUpd", "ILSM-noMem", "v5", "v5"),
    ("schedule_mem", "ILSM-full", "ILSM-lin", "v5", "v5"),
    ("schedule_nomem", "ILSM-noMem", "ILSM-lin-noMem", "v5", "v5"),
    ("memory_total", "ILSM-full", "ILSM-noMem", "v5", "v5"),
    ("invariant", "ILSM-lin-noMem", "GWO", "v5", "v4"),
    ("schedule_only", "ILSM-noMem", "GWO", "v5", "v4"),
    ("full_check", "ILSM-full", "GWO", "v5", "v4"),
]
GROUP = pd.read_csv(HERE.parent / "2026-12-07-sweep" / "optima.csv").set_index("problem").group


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adj = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adj, 1.0)
    return out


def a12(x: np.ndarray, y: np.ndarray) -> float:
    """P(x better than y) + 0.5 P(tie), minimisation."""
    d = x[:, None] - y[None, :]
    return float(((d < 0).sum() + 0.5 * (d == 0).sum()) / d.size)


def deb_scores(runs: pd.DataFrame) -> pd.Series:
    inf = 1 - runs.Feasible.astype(int)
    key = np.where(inf == 1, runs.Constraint_Violation, runs.Fitness)
    frame = pd.DataFrame({"inf": inf, "key": key}, index=runs.index)
    order = frame.sort_values(["inf", "key"]).index
    pos = pd.Series(np.arange(len(order), dtype=float), index=order)
    return pos.groupby([frame.inf, frame.key]).transform("mean").reindex(runs.index)


rows = []
for suite in SUITES:
    for dim in DIMS[suite]:
        for block in sorted((V4 / suite / dim).glob("E*xP*")):
            epoch, pop = (int(v) for v in block.name[1:].split("xP"))
            src = {"v4": pd.read_csv(block / "trial_results.csv"),
                   "v5": pd.read_csv(V5 / suite / dim / block.name / "trial_results.csv")}
            fg = pd.read_csv(block / "all_metrics.csv").drop_duplicates("problem").set_index("problem").f_global
            for name, first, second, s1, s2 in CONTRASTS:
                both = pd.concat([src[s1][src[s1].Algorithm == first], src[s2][src[s2].Algorithm == second]],
                                 ignore_index=True)
                for problem, runs in both.groupby("Problem"):
                    if "RobotGripper" in problem:
                        continue
                    if suite == "eng":
                        runs = runs.assign(value=deb_scores(runs))
                    else:
                        target = fg.get(problem, np.nan)
                        v = runs.Fitness.to_numpy(float)
                        if pd.notna(target):
                            v = np.where(np.abs(v - target) <= TOL, target, v)
                        runs = runs.assign(value=v)
                    wide = runs.pivot(index="Seed", columns="Algorithm", values="value")
                    x, y = wide[first].to_numpy(float), wide[second].to_numpy(float)
                    d = y - x  # > 0: first is better
                    p = 1.0 if not np.any(d) else float(wilcoxon(d).pvalue)
                    nz = d[d != 0]
                    direction = float(np.sum(pd.Series(np.abs(nz)).rank().to_numpy() * np.sign(nz)))
                    group = GROUP.get(problem, "math?") if suite == "math" else suite
                    rows.append((name, first, second, suite, dim, epoch, pop, problem, group, p, direction,
                                 a12(x, y), float(np.median(x)), float(np.median(y))))

cols = ["contrast", "first", "second", "suite", "dimension", "epoch", "pop", "problem", "group", "p", "direction",
        "A12", "median_first", "median_second"]
tests = pd.DataFrame(rows, columns=cols)
tests["p_holm"] = tests.groupby(["contrast", "suite", "dimension", "epoch"]).p.transform(lambda s: holm(s.to_numpy()))
tests["outcome"] = np.where(tests.p_holm >= ALPHA, "T", np.where(tests.direction > 0, "W", "L"))
tests.to_csv(HERE / "tests.csv", index=False)


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


def table(frame: pd.DataFrame, title: str) -> None:
    f = frame.reset_index()
    print(f"\n### {title}\n\n| " + " | ".join(map(str, f.columns)) + " |\n|" + "---|" * len(f.columns))
    for row in f.itertuples(index=False):
        print("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in row) + " |")


prof = lambda e: f"{e}x{50000 // e}"  # noqa: E731
print("# ILSMGWO article: computed tables\n")
print(f"Tests: {len(tests)}. W/T/L from the first arm's side; Holm per contrast x suite x D x profile; alpha 0.05.")
check = tests[tests.contrast.isin(["main", "full_check"])].pivot_table(
    index=["suite", "dimension", "epoch", "problem"], columns="contrast", values="outcome", aggfunc="first")
print(f"\nCheck: ILSM-full vs GWO (v5) equals ILSMGWO vs GWO (v4) in {int((check['main'] == check['full_check']).sum())}"
      f" of {len(check)} cells.")
for name, first, second, *_ in CONTRASTS:
    sub = tests[tests.contrast == name]
    tot = sub.groupby("suite").agg(WTL=("outcome", wtl), A12_mean=("A12", "mean")).reindex(SUITES)
    table(tot, f"{name}: {first} vs {second}, totals per suite")
    piv = sub.pivot_table(index="suite", columns="epoch", values="outcome", aggfunc=wtl).reindex(SUITES)
    piv.columns = [prof(e) for e in piv.columns]
    table(piv, f"{name}: W/T/L per suite and profile (sums over D; summaries, not tests)")
    if name in ("main", "invariant", "schedule_only", "memory_total"):
        table(sub[sub.suite == "math"].groupby("group").agg(WTL=("outcome", wtl), A12_mean=("A12", "mean")),
              f"{name}: math by optimum location")
    for suite in SUITES:
        piv = sub[sub.suite == suite].pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
        piv = piv.reindex(DIMS[suite])
        piv.columns = [prof(e) for e in piv.columns]
        table(piv, f"{name}, {suite}: W/T/L by D and profile")


# exact f* hits (all 30 runs pooled) on unshifted math by optimum group, main arms (v4)
hits = []
for dim in DIMS["math"]:
    for block in sorted((V4 / "math" / dim).glob("E*xP*")):
        m = pd.read_csv(block / "all_metrics.csv")
        m = m[m.algorithm.isin(["ILSMGWO", "GWO"])]
        m = m.assign(group=m.problem.map(GROUP), epoch=int(block.name[1:].split("xP")[0]))
        hits.append(m[["algorithm", "group", "epoch", "success_rate_pct"]])
hits = pd.concat(hits)
table(hits.groupby(["group", "algorithm"]).success_rate_pct.mean().unstack(),
      "Unshifted math: mean success rate (% runs within tolerance of f*), all D and profiles")
