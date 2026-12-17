"""Appendix A for manuscript v2: complete per-test tables from the cmenlab sweep analysis.

    .venv/bin/python docs/manuscript/make_appendix_v2.py [ANALYSIS_DIR] [OUT]

ANALYSIS_DIR (default docs/analysis/2026-12-cmenlab-sweep) holds metrics.csv and tests.csv written by analyze.py.
OUT defaults to docs/manuscript/sections/08_appendix_results.md. Generated: never edit the output by hand.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / ".agents/skills/research-article-team/scripts"))
sys.dont_write_bytecode = True
from results_tables import write_tables  # noqa: E402

SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs/analysis/2026-12-cmenlab-sweep"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "sections/08_appendix_results.md"
TOL = 1e-8
ALGS = {"LNGWO": "LN", "GWO": "GWO"}
data = pd.read_csv(SRC / "metrics.csv")
data = data[data.algorithm.isin(ALGS)].reset_index(drop=True)
tests = pd.read_csv(SRC / "tests.csv")
tests = tests[tests.pair == "LNGWO vs GWO"]

# winner: significantly better in the LN-vs-GWO test (Holm within suite, D, profile and pair)
beaten: dict[tuple, set] = {}
for t in tests.itertuples():
    first, second = t.pair.split(" vs ")
    if t.outcome != "T":
        win, lose = (first, second) if t.outcome == "W" else (second, first)
        beaten.setdefault((t.suite, t.dimension, t.epoch, t.problem, win), set()).add(lose)
keys = zip(data.suite, data.dimension, data.epoch, data.problem, data.algorithm)
data["winner"] = [len(beaten.get(k, ())) == 1 for k in keys]

MARK = {"unverified": " ‡", "noisy": " †", "origin": " °", "degenerate": " §"}
ERR = {"err_best": ("Best", "sci", None), "err_median": ("Med.", "sci", "min"), "err_mean": ("Mean", "sci", "min"),
       "err_std": ("Std", "sci", None), "success_rate_pct": ("SR", "pct", None)}
ENG = {"best": ("Best", "sci", None), "median": ("Med.", "sci", "min"), "mean": ("Mean", "sci", "min"),
       "std": ("Std", "sci", None), "feas_rate_pct": ("Feas", "pct", None), "mean_cv": ("CV", "sci", None)}


def frame_for(suite: str) -> pd.DataFrame:
    f = data[data.suite == suite].copy().sort_values(["epoch", "ndim", "problem"], kind="stable")
    if suite == "eng":
        f["problem"] = f.problem.str.removeprefix("Enoppy_") + f.group.map({"eng-never": " *"}).fillna("")
        f["block"] = ""
    else:
        for column in ("err_best", "err_median", "err_mean", "err_std"):
            values = pd.to_numeric(f[column], errors="coerce")
            f[column] = values.mask(values.abs() < TOL, 0.0)
        g = f.group.copy()
        below = pd.to_numeric(f["mean"], errors="coerce") < f.f_global - 1e-6  # declared f* not a lower bound
        g = g.mask(f.problem.isin(f.problem[below]), "unverified")
        for column in ("best", "median", "mean", "std"):
            f.loc[g == "unverified", f"err_{column}"] = pd.to_numeric(f.loc[g == "unverified", column])
        f.loc[g == "unverified", "success_rate_pct"] = float("nan")
        name = f.problem.str.replace(r"_\d+D$", "", regex=True).str.replace(r"^(Opfunu_|Shifted_Opfunu_)", "", regex=True)
        f["problem"] = name.str.replace(r"^CEC14_(F\d+):.*$", r"\1", regex=True) + g.map(MARK).fillna("")
        f["block"] = "D = " + f.dimension.str.removesuffix("D")
    f["table"] = f.epoch.astype(str) + "x" + f.pop_size.astype(str)
    return f


NOTE = ("15 runs per algorithm, 50,000 evaluations, the same seeds for both algorithms; profiles are epochs × "
        "population. **Bold** marks median and mean only for an algorithm significantly better than the other (exact "
        "paired Wilcoxon signed-rank test, Holm within suite, dimension and profile, α = 0.05); otherwise nothing is "
        "bold. Values that print alike can differ beyond the three digits shown. ")
SUITES = (
    ("shifted", "Shifted functions", NOTE + "Errors $f - f^*$; below $10^{-8}$ shown as 0. SR: runs reaching $10^{-8}$ (%).", ERR),
    ("cec", "CEC2014", NOTE + "Errors $f - f^*$ with $f^* = 100k$ for function F$k$. SR: runs reaching $10^{-8}$ (%).", ERR),
    ("math", "Unshifted mathematical functions", NOTE + "Errors $f - f^*$; below $10^{-8}$ shown as 0. ° optimum at the "
     "origin; † noisy; ‡ declared optimum not confirmed: objective values (lower is better), no success rate; "
     "§ Mishra07 at $D \\ge 30$: $f^* = 0$ cannot be reached inside $[-10, 10]^D$ because $D! > 10^D$ for $D \\ge 25$, so "
     "these rows are excluded from the counts in the text.", ERR),
    ("eng", "Engineering problems", NOTE + "Best, Med., Mean and Std are statistics of the penalized value "
     "$f + 10^8 \\sum \\max(0, g)$ over all 15 runs, feasible or not. Feas: runs with total violation CV $\\le 10^{-6}$ (%); "
     "CV: mean total violation. When both algorithms of a pair are feasible in every run the pair uses the Wilcoxon test on "
     "the objective; otherwise it uses an exact sign test on per-seed lexicographic comparisons (a feasible run beats an "
     "infeasible one; two feasible runs are compared by objective, two infeasible runs by violation). Bold marks the "
     "Holm-significant winner of this feasibility-first test; there is no separate feasibility-rate condition. * no algorithm found a feasible point in any run or "
     "profile; for these problems the comparison is by violation only and the values are not objective values.", ENG),
)

parts, total, letter = [], 0, 0
for suite, title, intro, metrics in SUITES:
    f = frame_for(suite)
    if f.empty:
        continue
    for column in metrics:
        f[column] = pd.to_numeric(f[column], errors="coerce")
    tmp = OUT.with_suffix(f".{suite}.tmp")
    captions = {}
    for t in f.table.unique():
        letter += 1
        captions[t] = f"Table A{letter}. {title}, profile {t.replace('x', ' × ')}."
    n = write_tables(f, tmp, ALGS, metrics, captions, f"### {title}\n\n{intro}")
    parts.append(tmp.read_text())
    tmp.unlink()
    total += n
    print(f"{suite}: {len(f) // 2} tests, {n} rows with a winner in bold")

OUT.write_text("## Appendix A. Complete results {-}\n\n<!-- generated by make_appendix_v2.py: do not edit -->\n\n"
               + "\n\n".join(parts) + "\n")
print(f"total winners in bold: {total}; tables: {letter}; written {OUT}")
