"""v5 ablation of ILSMGWO: paired contrasts between variants (v5) and GWO (v4), same seeds.

    .venv/bin/python analyze_v5.py V5_DIR V4_DIR > results_v5.md     (also writes tests_v5.csv)

Same rules as analyze_v4.py. Engineering: Deb ranks over all trials of the block (5 variants + GWO).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).parent
V5 = Path(sys.argv[1])
TOL, ALPHA = 1e-8, 0.05
PAIRS = (("ILSM-full", "ILSM-noUpd"), ("ILSM-noUpd", "ILSM-noMem"), ("ILSM-full", "ILSM-lin"), ("ILSM-noMem", "ILSM-lin-noMem"), ("ILSM-lin-noMem", "GWO"), ("ILSM-full", "GWO"))
LABEL = {"ILSM-full vs ILSM-noUpd": "adaptation", "ILSM-noUpd vs ILSM-noMem": "Cauchy noise", "ILSM-full vs ILSM-lin": "log schedule (with memory)", "ILSM-noMem vs ILSM-lin-noMem": "log schedule (no memory)", "ILSM-lin-noMem vs GWO": "invariant move", "ILSM-full vs GWO": "whole ILSMGWO"}
V4 = Path(sys.argv[2])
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
        for block in sorted((V5 / suite / dim).glob("E*xP*")):
            epoch = int(block.name[1:].split("xP")[0])
            t = pd.read_csv(block / "trial_results.csv")
            g = pd.read_csv(V4 / block.relative_to(V5) / "trial_results.csv")
            t = pd.concat([t, g[g.Algorithm == "GWO"]], ignore_index=True)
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
tests.to_csv(HERE / "tests_v5.csv", index=False)


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


prof = lambda e: f"{e}x{50000 // e}"  # noqa: E731
print("# v5 ablation analysis: computed tables\n")
print(f"Tests: {len(tests)}; trials per arm: 30; W/T/L from the first algorithm's side; Holm per (suite, D, profile, pair).")
for pair in [f"{a} vs {b}" for a, b in PAIRS]:
    sub = tests[tests.pair == pair]
    tot = sub.groupby("suite").outcome.agg(wtl).reindex(SUITES).to_frame("W/T/L (all D x profiles)")
    table(tot, f"{pair} ({LABEL[pair]}): totals per suite")
    for suite in SUITES:
        piv = sub[sub.suite == suite].pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
        piv = piv.reindex(DIMS[suite])
        piv.columns = [prof(e) for e in piv.columns]
        table(piv, f"{pair}, {suite}: W/T/L by D and profile")
