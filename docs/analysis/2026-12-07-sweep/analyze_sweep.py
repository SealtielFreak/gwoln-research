"""Analysis of math_cec_metrics.xlsx (LNGWO, ILSMGWO, GWO; 50,000 NFE; 15 trials).

    .venv/bin/python analyze_sweep.py SWEEP_DIR > results.md

SWEEP_DIR is the read-only output folder of the sweep (per-block trial_results.csv).
Reads optima.csv (from classify_optima.py) next to this script. Writes stdout and tests.csv.

Rules: values within 1e-8 of f_global count as f_global; two-sided Wilcoxon signed-rank paired by seed;
Holm within (suite, D, profile, comparison); W/T/L is always from the first algorithm's side.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).parent
ROOT = HERE.parents[2]
SWEEP = Path(sys.argv[1])
TOL, ALPHA = 1e-8, 0.05
PAIRS = ("LNGWO", "GWO"), ("ILSMGWO", "GWO"), ("ILSMGWO", "LNGWO")
GROUPS = "origin", "off-origin", "unverified", "noisy", "eng"
KEY = ["suite", "dimension", "epoch", "problem"]


def table(frame: pd.DataFrame, title: str) -> None:
    cols = [str(c) for c in frame.reset_index().columns]
    print(f"\n### {title}\n\n| " + " | ".join(cols) + " |\n|" + "---|" * len(cols))
    for row in frame.reset_index().itertuples(index=False):
        print("| " + " | ".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in row) + " |")


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adjusted = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1.0)
    return out


metrics = pd.read_excel(ROOT / "math_cec_metrics.xlsx")
optima = pd.read_csv(HERE / "optima.csv")
group_of = dict(zip(optima.problem, optima.group))
metrics["group"] = metrics.problem.map(group_of).where(metrics.suite == "math", "eng")
profiles = sorted(metrics.epoch.unique())
f_global = metrics.drop_duplicates("problem").set_index("problem").f_global


def snap(values: np.ndarray, target: float) -> np.ndarray:
    return values if np.isnan(target) else np.where(np.abs(values - target) <= TOL, target, values)


# --- per-trial paired tests -------------------------------------------------------------------------
tests = []
for (suite, dim, epoch), block in metrics.groupby(["suite", "dimension", "epoch"]):
    pop = int(block.pop_size.iloc[0])
    trials = pd.read_csv(SWEEP / suite / dim / f"E{epoch}xP{pop}" / "trial_results.csv")
    for problem, runs in trials.groupby("Problem"):
        wide = runs.pivot(index="Seed", columns="Algorithm", values="Fitness")
        # guard: the raw trials must be the ones summarised in the workbook
        summary = block[block.problem == problem].set_index("algorithm")["mean"]
        for alg in summary.index:
            assert np.isclose(wide[alg].mean(), float(summary[alg]), rtol=1e-6, equal_nan=True), (problem, alg)
        target = f_global[problem]
        values = {alg: snap(wide[alg].to_numpy(float), target) for alg in wide}
        for first, second in PAIRS:
            diff = values[second] - values[first]  # positive: first is better (minimisation)
            diff = diff[~np.isnan(diff)]
            p = 1.0 if not np.any(diff) else float(wilcoxon(diff).pvalue)
            ranks = pd.Series(np.abs(diff[diff != 0])).rank()
            sign = float(np.sum(ranks.to_numpy() * np.sign(diff[diff != 0])))
            tests.append((suite, dim, epoch, problem, f"{first} vs {second}", p, sign))
tests = pd.DataFrame(tests, columns=[*KEY, "pair", "p", "direction"])
tests["p_holm"] = tests.groupby(["suite", "dimension", "epoch", "pair"]).p.transform(lambda s: holm(s.to_numpy()))
tests["outcome"] = np.where(tests.p_holm >= ALPHA, "T", np.where(tests.direction > 0, "W", "L"))
tests["group"] = tests.problem.map(group_of).where(tests.suite == "math", "eng")
tests.to_csv(HERE / "tests.csv", index=False)


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


print("# Sweep analysis: computed tables\n\nProfiles are labelled epochs x population.")
table(metrics.drop_duplicates("problem").groupby("group").size().rename("function-D cells").to_frame(), "Inventory")
for pair, rows in tests.groupby("pair", sort=False):
    piv = rows.pivot_table(index="group", columns="epoch", values="outcome", aggfunc=wtl).reindex(GROUPS)
    piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
    table(piv, f"{pair}: W/T/L, Holm")
for pair in ("LNGWO vs GWO",):
    rows = tests[(tests.pair == pair) & (tests.suite == "math")]
    for group in ("origin", "off-origin"):
        piv = rows[rows.group == group].pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
        piv = piv.reindex(["10D", "20D", "30D", "50D", "80D", "120D"])
        piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
        table(piv, f"{pair} by D, {group}: W/T/L")

# --- ranks ------------------------------------------------------------------------------------------
metrics["value"] = [float(snap(np.array([m]), f)[0]) for m, f in zip(metrics["mean"].astype(float), metrics.f_global)]
metrics["rank"] = metrics.groupby(KEY).value.rank(na_option="bottom")
for group in GROUPS:
    piv = metrics[metrics.group == group].pivot_table(index="algorithm", columns="epoch", values="rank")
    piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
    table(piv, f"Mean rank of the mean, {group} (1 = best)")

# --- engineering: feasibility first -----------------------------------------------------------------
eng = metrics[metrics.suite == "eng"].copy()
eng["score"] = list(zip(-eng.feas_rate_pct, eng["mean"].astype(float)))
order = eng.sort_values(["epoch", "problem", "feas_rate_pct", "mean"], ascending=[True, True, False, True])
eng.loc[order.index, "feas_rank"] = order.groupby(["epoch", "problem"]).cumcount() + 1
piv = eng.pivot_table(index="algorithm", columns="epoch", values="feas_rank")
piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
table(piv, "Engineering: mean rank, feasibility rate first, then mean")
piv = eng.pivot_table(index="algorithm", columns="epoch", values="feas_rate_pct")
piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
table(piv, "Engineering: mean feasibility rate (%)")
never = eng.groupby("problem").feas_rate_pct.max()
print(f"\nEngineering problems with no feasible run by any algorithm: {sorted(never[never == 0].index)}")

# --- behaviour --------------------------------------------------------------------------------------
for col in ("mean_exploration_pct", "success_rate_pct"):
    piv = metrics[metrics.suite == "math"].pivot_table(index="algorithm", columns="epoch", values=col)
    piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
    table(piv, f"Math: mean {col}")
print(f"\nmean_nfe values: {sorted(metrics.mean_nfe.unique())}; trials: {sorted(metrics.n_trials.unique())}")

# --- same cells in the November workbooks -----------------------------------------------------------
cross = []
for epoch in profiles:
    old_file = ROOT / "tables" / f"cec_50k_dims_{epoch}-{50000 // epoch}.xlsx"
    if not old_file.exists():
        continue
    old = pd.read_excel(old_file, sheet_name="Wilcoxon Analysis")
    new = tests[(tests.pair == "LNGWO vs GWO") & (tests.epoch == epoch) & (tests.suite == "math")]
    both = new.merge(old, left_on="problem", right_on="Problem")
    both = both[both.group != "noisy"]
    old_out = both.Outcome_Holm.map({"+": "W", "-": "L"}).fillna("T")
    cross.append(
        (f"{epoch}x{50000 // epoch}", len(both), wtl(old_out), wtl(both.outcome),
         int(((old_out == "W") & (both.outcome == "L")).sum()), int(((old_out == "L") & (both.outcome == "W")).sum()))
    )
table(
    pd.DataFrame(cross, columns=["profile", "shared cells", "November W/T/L", "new W/T/L", "W→L", "L→W"]).set_index("profile"),
    "LNGWO vs GWO on the cells both datasets have (not like-for-like: code, evaluations spent, trials and Holm families differ)",
)

# integer variables rounded in place: GWO and the other two were not evaluated the same way on these
TRUNCATING = "MPBP", "PS01P", "PS02P", "PSADP", "PVDP"
clean = tests[(tests.suite == "eng") & ~tests.problem.str.split("_").str[1].isin(TRUNCATING)]
piv = clean.pivot_table(index="pair", columns="epoch", values="outcome", aggfunc=wtl)
piv.columns = [f"{e}x{50000 // e}" for e in piv.columns]
table(piv, f"Engineering without the {len(TRUNCATING)} integer-rounding problems: W/T/L")
