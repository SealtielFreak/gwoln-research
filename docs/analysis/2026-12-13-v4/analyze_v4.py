"""v4 analysis (LNGWO, GWO, ILSMGWO; 30 trials; 50,000 NFE; 10 profiles; eng, cec, shifted, math).

    .venv/bin/python analyze_v4.py V4_DIR > results_v4.md      (also writes tests_v4.csv next to this script)

Rules (same as the 2026-12-07 sweep):
- Values within 1e-8 of f_global count as f_global.
- Two-sided Wilcoxon signed-rank, paired by seed.
- Holm within (suite, D, profile, pair).
- W/T/L is counted from the first algorithm's side. Results are per dimension, never pooled over D.

Engineering is feasibility first (Deb's rules). The 90 trials of a problem are ranked by (infeasible, CV if
infeasible, fitness if feasible). The Wilcoxon test runs on the paired ranks.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).parent
V4 = Path(sys.argv[1])
TOL, ALPHA = 1e-8, 0.05
PAIRS = ("LNGWO", "GWO"), ("ILSMGWO", "GWO"), ("ILSMGWO", "LNGWO")
SUITES = "eng", "cec", "shifted", "math"
DIMS = {"eng": ["fixed"], "cec": ["10D", "20D", "30D", "50D", "100D"],
        "shifted": ["10D", "20D", "30D", "50D", "80D", "120D"], "math": ["10D", "20D", "30D", "50D", "80D", "120D"]}


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adj = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adj, 1.0)
    return out


def table(frame: pd.DataFrame, title: str) -> None:
    f = frame.reset_index()
    cols = [str(c) for c in f.columns]
    print(f"\n### {title}\n\n| " + " | ".join(cols) + " |\n|" + "---|" * len(cols))
    for row in f.itertuples(index=False):
        print("| " + " | ".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in row) + " |")


rows = []
for suite in SUITES:
    for dim in DIMS[suite]:
        for block in sorted((V4 / suite / dim).glob("E*xP*")):
            epoch = int(block.name[1:].split("xP")[0])
            t = pd.read_csv(block / "trial_results.csv")
            fg = pd.read_csv(block / "all_metrics.csv").drop_duplicates("problem").set_index("problem").f_global
            for problem, runs in t.groupby("Problem"):
                if suite == "eng":
                    r = runs.copy()
                    r["inf"] = 1 - r.Feasible.astype(int)
                    r["key"] = np.where(r.inf == 1, r.Constraint_Violation, r.Fitness)
                    r = r.sort_values(["inf", "key"])
                    r["score"] = pd.Series(np.arange(len(r)), index=r.index).groupby([r.inf, r.key]).transform("mean")
                    wide = r.pivot(index="Seed", columns="Algorithm", values="score")
                else:
                    wide = runs.pivot(index="Seed", columns="Algorithm", values="Fitness")
                    target = fg.get(problem, np.nan)
                    if pd.notna(target):
                        wide = wide.where((wide - target).abs() > TOL, target)
                for a, b in PAIRS:
                    d = (wide[b] - wide[a]).to_numpy(float)  # > 0: a is better (minimisation)
                    d = d[~np.isnan(d)]
                    p = 1.0 if not np.any(d) else float(wilcoxon(d).pvalue)
                    nz = d[d != 0]
                    direction = float(np.sum(pd.Series(np.abs(nz)).rank().to_numpy() * np.sign(nz)))
                    med = float(np.median(wide[b] - wide[a]))
                    rows.append((suite, dim, epoch, problem, f"{a} vs {b}", p, direction, med))

tests = pd.DataFrame(rows, columns=["suite", "dimension", "epoch", "problem", "pair", "p", "direction", "median_diff"])
tests["p_holm"] = tests.groupby(["suite", "dimension", "epoch", "pair"]).p.transform(lambda s: holm(s.to_numpy()))
tests["outcome"] = np.where(tests.p_holm >= ALPHA, "T", np.where(tests.direction > 0, "W", "L"))
tests.to_csv(HERE / "tests_v4.csv", index=False)


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


prof = lambda e: f"{e}x{50000 // e}"  # noqa: E731
print("# v4 analysis: computed tables\n")
print(f"Tests: {len(tests)}; trials per arm: 30; W/T/L from the first algorithm's side; Holm per (suite, D, profile, pair).")
for pair in [f"{a} vs {b}" for a, b in PAIRS]:
    sub = tests[tests.pair == pair]
    tot = sub.groupby("suite").outcome.agg(wtl).reindex(SUITES).to_frame("W/T/L (all D x profiles)")
    table(tot, f"{pair}: totals per suite")
    for suite in SUITES:
        piv = sub[sub.suite == suite].pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
        piv = piv.reindex(DIMS[suite])
        piv.columns = [prof(e) for e in piv.columns]
        table(piv, f"{pair}, {suite}: W/T/L by D and profile")
