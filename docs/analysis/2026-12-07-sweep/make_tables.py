"""Complete per-test tables for math_cec_metrics.xlsx -> tablas/sections/00_tables.md.

Needs tests.csv (written by analyze_sweep.py) and optima.csv. Run with .venv/bin/python.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / ".agents/skills/research-article-team/scripts"))
sys.dont_write_bytecode = True
from results_tables import write_tables  # noqa: E402

TOL = 1e-8
ALGS = {"LNGWO": "LN", "ILSMGWO": "ILS", "GWO": "GWO"}
data = pd.read_excel(ROOT / "math_cec_metrics.xlsx")
tests = pd.read_csv(HERE / "tests.csv")
group = dict(pd.read_csv(HERE / "optima.csv")[["problem", "group"]].values)

# winner: significantly better than BOTH others (Holm within suite, D, profile and pair)
beaten = {}
for t in tests.itertuples():
    first, second = t.pair.split(" vs ")
    if t.outcome != "T":
        win, lose = (first, second) if t.outcome == "W" else (second, first)
        beaten.setdefault((t.suite, t.dimension, t.epoch, t.problem, win), set()).add(lose)
keys = zip(data.suite, data.dimension, data.epoch, data.problem, data.algorithm)
data["winner"] = [len(beaten.get(k, ())) == 2 for k in keys]
# engineering: a winner must also be feasible at least as often as the others
feas_max = data.groupby(["suite", "epoch", "problem"]).feas_rate_pct.transform("max")
data.loc[data.suite == "eng", "winner"] &= (data.feas_rate_pct == feas_max) & (data.feas_rate_pct > 0)


def numeric(column):
    return pd.to_numeric(data[column], errors="coerce")


def frame_for(suite):
    f = data[data.suite == suite].copy()
    f = f.sort_values(["epoch", "ndim", "problem"], kind="stable")
    if suite == "math":
        for column in ("err_best", "err_median", "err_mean", "err_std"):
            values = numeric(column).loc[f.index]
            f[column] = values.mask(values < TOL, 0.0)
        g = f.problem.map(group)
        # The stored error is |f - f_global|. Where runs go below the declared f_global it ranks them backwards,
        # so those problems show raw objective values instead.
        below = f["mean"].astype(float) < f.f_global - 1e-6  # Mishra02 dips ~1e-7 below: rounding, not a wrong optimum
        g = g.mask(f.problem.isin(f.problem[below]), "unverified")
        for column in ("best", "median", "mean", "std"):
            f.loc[g == "unverified", f"err_{column}"] = f.loc[g == "unverified", column].astype(float)
        f.loc[g == "unverified", "success_rate_pct"] = float("nan")
        f["problem"] = f.problem.str.split("_").str[1] + g.map({"unverified": " ‡", "noisy": " †", "origin": " °"}).fillna("")
        f["block"] = f.dimension.str.replace("D", "", regex=False).radd("D = ")
    else:
        f["problem"] = f.problem.str.removeprefix("Enoppy_")
        f["block"] = ""
    f["table"] = f.epoch.astype(str) + "x" + f.pop_size.astype(str)
    return f


NOTE = (
    "**Bold** marks median and mean only for an algorithm significantly better than both others "
    "(Wilcoxon signed-rank, Holm within suite, dimension, profile and pair); otherwise nothing is bold. Values that print alike can differ beyond the three digits shown. "
)
for suite, name, intro, metrics in (
    ("math", "00_math", "## Mathematical functions {-}\n\n**Preliminary data.** The LNGWO that produced them differs "
     "from the manuscript's GWO_LN at the first iteration (see verdict.md). 15 runs, 50,000 evaluations; "
     "profiles are epochs × population. " + NOTE + "Error below $10^{-8}$ is shown as 0. ° optimum at the origin; "
     "† noisy; ‡ declared optimum wrong or not confirmed: these rows show objective values (lower is better), not errors, and no success rate.",
     {"err_best": ("Best", "sci", None), "err_median": ("Med.", "sci", "min"), "err_mean": ("Mean", "sci", "min"),
      "err_std": ("Std", "sci", None), "success_rate_pct": ("SR", "pct", None)}),
    ("eng", "01_eng", "## Engineering problems {-}\n\n" + NOTE + "A bold result must also have the highest "
     "feasibility rate of the row (Feas, %), above zero. Values are penalized objective values, not errors. "
     "MPBP, PS01P, PS02P, PSADP and PVDP were not evaluated the same way for GWO as for the others.",
     {"best": ("Best", "sci", None), "median": ("Med.", "sci", "min"), "mean": ("Mean", "sci", "min"),
      "std": ("Std", "sci", None), "feas_rate_pct": ("Feas", "pct", None)}),
):
    f = frame_for(suite)
    for column in metrics:
        f[column] = pd.to_numeric(f[column], errors="coerce")
    captions = {t: f"{suite.title()}: profile {t.replace('x', ' × ')}" for t in f.table.unique()}
    out = HERE / "tablas/sections" / f"{name}.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    if suite == "math":
        intro = '---\ntitle: "Complete result tables: LNGWO, ILSMGWO and GWO (preliminary sweep)"\n---\n\n' + intro
    n = write_tables(f, out, ALGS, metrics, captions, intro)
    print(f"{suite}: {len(f) // 3} tests, {n} rows with a winner in bold")
