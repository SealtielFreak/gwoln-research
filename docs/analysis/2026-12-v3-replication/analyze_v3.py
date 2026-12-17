"""Pre-registered analysis of v3 Part A (docs/experiments/prereg_v3.md + amendment 1). Written before the data exist.

    .venv/bin/python -W ignore docs/analysis/2026-12-v3-replication/analyze_v3.py \
        /home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v3/replication > results_v3.md

Writes cells.csv (one row per version x D x profile x function x pair) and hypotheses.csv next to this script.

P1  (primary, one-sided): at 10x5000, delta = A12(LN vs GWO, unshifted) - A12(LN vs GWO, shifted) per (function, D);
    exact one-sided sign test over the cells, zeros dropped; H1: delta > 0. alpha = 0.05.
S1  P1 at 100x500 and 5000x10, Holm over the two.
S2  (two-sided): delta' = A12(unshifted) - A12(moved) at 10x5000, exact two-sided sign test. Reading declared in
    the pre-registration: delta' ~ 0 -> gain follows the coordinate origin; delta' > 0 -> follows the box centre.
S3  per cell: exact paired Wilcoxon signed-rank (exact null by dynamic programming on doubled midranks, so n = 30 is
    exact), Holm within version x D x profile x pair over the same 8 functions; A12 with a bootstrap 95% CI
    (10,000 resamples of runs within each algorithm, seed 2026).
Ties: ceiling (both reach f* within 1e-8 in every run); floor (neither median final error is below the median
    best error of the initial population, Init_Best); otherwise unresolved.
A12 > 0.5 means the first algorithm of the pair is better (minimisation). Runs within 1e-8 of f* are snapped to f*.
"""
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1])
TOL, ALPHA, B = 1e-8, 0.05, 10_000
PRIMARY, SECONDARY = 10, (100, 5000)
FUNCS = "Ackley01", "Alpine01", "ChungReynolds", "Csendes", "DixonPrice", "Griewank", "Salomon", "Zacharov"
PAIRS = [("LNGWO", "GWO"), ("ILSMGWO", "GWO"), ("ILSMGWO", "LNGWO"), ("I-GWO", "GWO"),
         ("LNGWO", "I-GWO")]  # mGWO removed (prereg amendment 2)
rng = np.random.default_rng(2026)


def md(frame: pd.DataFrame, index: bool = True) -> str:
    """Markdown table without the optional tabulate dependency (display only)."""
    f = frame.reset_index() if index else frame
    fmt = lambda v: f"{v:.4g}" if isinstance(v, float) else str(v)  # noqa: E731
    lines = ["| " + " | ".join(map(str, f.columns)) + " |", "|" + "---|" * len(f.columns)]
    return "\n".join(lines + ["| " + " | ".join(fmt(v) for v in r) + " |" for r in f.itertuples(index=False)])


def base_name(problem: str) -> str:
    """The function name inside e.g. Opfunu_Ackley01_30D, Shifted_Opfunu_Ackley01_30D or a moved-bounds wrapper."""
    hits = [f for f in FUNCS if f in problem.split("_")]
    assert len(hits) == 1, problem
    return hits[0]


def signed_rank_exact(diff: np.ndarray) -> float:
    """Two-sided exact p of the Wilcoxon signed-rank test, zeros dropped, midranks; exact null by DP."""
    diff = diff[diff != 0]
    n = len(diff)
    if n == 0:
        return 1.0
    r2 = np.rint(2 * rankdata(np.abs(diff))).astype(int)  # doubled midranks are integers
    total = int(r2.sum())
    dist = np.zeros(total + 1)
    dist[0] = 1.0
    for r in r2:  # distribution of the sum of positive doubled ranks under random signs
        dist[r:] = dist[r:] + dist[:-r].copy() if r else dist
    dist /= 2.0 ** n
    w_plus = int(r2[diff > 0].sum())
    mean = total / 2
    dev = abs(w_plus - mean)
    sums = np.arange(total + 1)
    return float(min(1.0, dist[np.abs(sums - mean) >= dev - 1e-9].sum()))


def sign_test(wins: int, losses: int, one_sided: bool) -> float:
    n = wins + losses
    if n == 0:
        return 1.0
    upper = sum(comb(n, i) for i in range(wins, n + 1)) / 2 ** n  # P(X >= wins)
    if one_sided:
        return float(upper)
    k = min(wins, losses)
    return float(min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n))


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adjusted = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def a12(x: np.ndarray, y: np.ndarray) -> float:
    return float((x[:, None] < y[None, :]).mean() + 0.5 * (x[:, None] == y[None, :]).mean())


def a12_ci(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    ix = rng.integers(0, len(x), (B, len(x)))
    iy = rng.integers(0, len(y), (B, len(y)))
    xs, ys = np.sort(x[ix], axis=1), y[iy]
    # A12 per resample via ranks: P(x < y) + P(x == y)/2 = (count of y > x + ties/2) / (n m)
    less = np.array([np.searchsorted(xs[b], ys[b], side="left").sum() for b in range(B)])
    leq = np.array([np.searchsorted(xs[b], ys[b], side="right").sum() for b in range(B)])
    vals = (less + 0.5 * (leq - less)) / (len(x) * len(y))
    return float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))


rows = []
for path in sorted(ROOT.glob("*/*/E*xP*/trial_results.csv")):
    version, dim, prof = path.parts[-4], path.parts[-3], path.parts[-2]
    epoch = int(prof[1:].split("xP")[0])
    trials = pd.read_csv(path)
    meta = pd.read_csv(path.with_name("all_metrics.csv"))
    runs = pd.read_csv(path.with_name("runs.csv")) if path.with_name("runs.csv").exists() else None
    for problem, t in trials.groupby("Problem"):
        fstar = float(meta.loc[meta.problem == problem, "f_global"].iloc[0])
        wide = t.pivot(index="Seed", columns="Algorithm", values="Fitness")
        err = {a: np.where(np.abs(wide[a].to_numpy(float) - fstar) <= TOL, 0.0, wide[a].to_numpy(float) - fstar)
               for a in wide}
        init = None
        if runs is not None:
            r = runs[runs.Problem == problem].pivot(index="Seed", columns="Algorithm", values="Init_Best")
            init = {a: r[a].to_numpy(float) - fstar for a in r}
        for first, second in PAIRS:
            if first not in err or second not in err:
                continue
            x, y = err[first], err[second]
            lo, hi = a12_ci(x, y)
            ceiling = bool((x == 0).all() and (y == 0).all())
            floor = bool(init is not None and np.median(x) >= np.median(init[first]) and np.median(y) >= np.median(init[second]))
            rows.append((version, dim, epoch, base_name(problem), problem, f"{first} vs {second}", len(x),
                         signed_rank_exact(y - x), float(np.median(y - x)), a12(x, y), lo, hi,
                         float(np.median(x)), float(np.median(y)), ceiling, floor))

cells = pd.DataFrame(rows, columns=["version", "dimension", "epoch", "function", "problem", "pair", "n", "p",
                                    "median_diff", "a12", "a12_lo", "a12_hi", "median_err_first",
                                    "median_err_second", "ceiling", "floor"])
cells["p_holm"] = cells.groupby(["version", "dimension", "epoch", "pair"]).p.transform(lambda s: holm(s.to_numpy()))
sig = cells.p_holm < ALPHA
cells["outcome"] = np.where(sig & (cells.median_diff > 0), "W", np.where(sig & (cells.median_diff < 0), "L", "T"))
# direction by A12 when the median difference is 0 but the test is significant
cells.loc[sig & (cells.median_diff == 0), "outcome"] = np.where(cells.a12[sig & (cells.median_diff == 0)] > 0.5, "W", "L")
cells["tie_class"] = np.where(cells.outcome != "T", "", np.where(cells.ceiling, "ceiling",
                              np.where(cells.floor, "floor", "unresolved")))
cells.to_csv(HERE / "cells.csv", index=False)

# --- hypotheses -------------------------------------------------------------------------------------
ln = cells[cells.pair == "LNGWO vs GWO"].pivot_table(index=["epoch", "function", "dimension"], columns="version",
                                                      values="a12")
hyp = []


def delta_test(epoch: int, other: str, one_sided: bool) -> tuple:
    d = (ln.loc[epoch, "unshifted"] - ln.loc[epoch, other]).dropna()
    wins, losses = int((d > 1e-12).sum()), int((d < -1e-12).sum())
    return len(d), wins, losses, int(len(d) - wins - losses), float(d.median()), sign_test(wins, losses, one_sided)


n, w, l, z, med, p = delta_test(PRIMARY, "shifted", True)
hyp.append(("P1", f"{PRIMARY}x{50000 // PRIMARY}", "unshifted - shifted", n, w, l, z, med, p, p, p < ALPHA))
sec = [delta_test(e, "shifted", True) for e in SECONDARY]
adj = holm(np.array([s[-1] for s in sec]))
for e, s, a in zip(SECONDARY, sec, adj):
    hyp.append(("S1", f"{e}x{50000 // e}", "unshifted - shifted", *s, a, a < ALPHA))
n, w, l, z, med, p = delta_test(PRIMARY, "moved", False)
hyp.append(("S2", f"{PRIMARY}x{50000 // PRIMARY}", "unshifted - moved", n, w, l, z, med, p, p, p < ALPHA))
hyp = pd.DataFrame(hyp, columns=["hypothesis", "profile", "contrast", "cells", "delta>0", "delta<0", "zero",
                                 "median_delta", "p", "p_adj", "reject_H0"])
hyp.to_csv(HERE / "hypotheses.csv", index=False)

print("# v3 Part A: pre-registered analysis\n")
print(md(hyp, index=False))
print("\n## S3: W/T/L per version x D x profile (Holm over the 8 functions), per pair\n")
wtl = lambda s: f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"  # noqa: E731
for pair, sub in cells.groupby("pair", sort=False):
    piv = sub.pivot_table(index=["version", "dimension"], columns="epoch", values="outcome", aggfunc=wtl)
    print(f"\n### {pair}\n\n" + md(piv))
print("\n## Tie classes (ceiling / floor / unresolved) per version x profile, LNGWO vs GWO\n")
t = cells[(cells.pair == "LNGWO vs GWO") & (cells.outcome == "T")]
print(md(t.pivot_table(index="version", columns="epoch", values="tie_class",
                    aggfunc=lambda s: f"{(s == 'ceiling').sum()}/{(s == 'floor').sum()}/{(s == 'unresolved').sum()}")))
