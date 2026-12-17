"""Run: uv run python audit/recalc/ilsmgwo_vs_gwo_v4.py

ILSMGWO vs GWO from the stored v4 runs (no rerun): Wilcoxon rank-sum per problem, Holm per block, Excel.

Uses cmenlab's compute_wilcoxon_test / apply_holm_bonferroni on runs.csv (Final = trials_fitness), the
same functions the sweep used. Checks first that this recomputes v4's stored LNGWO tests exactly.
"""

import json
import math
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from cmenlab.measures.inference import WilcoxonComparison, apply_holm_bonferroni, compute_wilcoxon_test

ROOT = Path(__file__).resolve().parents[2]  # repository root
V4 = ROOT / "examples_output/gwo_budget_sweep_v4"
OUT = ROOT / "examples_output/ilsmgwo_vs_gwo_v4"
TARGET, BASE = "ILSMGWO", "GWO"
SUITES = ["eng", "cec", "shifted", "math"]
DROP = ["friedman_rank", "wilcoxon_p", "wilcoxon_sign"]  # v4's, computed against LNGWO among 3 algorithms


def tests(runs: pd.DataFrame, maximize: dict[str, bool], ndim: dict[str, int], target: str, bases: list[str]) -> dict:
    fits = {k: g.sort_values("Trial_Index").Final.tolist() for k, g in runs.groupby(["Problem", "Algorithm"])}
    res: dict[str, dict[str, WilcoxonComparison]] = {}
    for prob in runs.Problem.unique():
        res[prob] = {
            b: compute_wilcoxon_test(
                fits[(prob, target)], fits[(prob, b)], problem_name=prob, target_name=target,
                baseline_name=b, maximize=maximize[prob],
            )
            for b in bases
        }
    # one Holm family per problem dimension within the block, as in the sweep (only eng mixes dimensions)
    apply_holm_bonferroni(res, stats={p: {"_": SimpleNamespace(ndim=ndim[p])} for p in res})  # type: ignore[misc]
    return res


def same(a: float, b: float) -> bool:
    return (math.isnan(a) and math.isnan(b)) or a == b or math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-300)


def friedman2(metrics: pd.DataFrame) -> pd.Series:
    """Rank 1/2 per problem by oriented mean; ties within 1e-12 share 1.5; NaN ranks last."""
    ranks = {}
    for prob, g in metrics.groupby("problem"):
        m = {r.algorithm: (-r.mean if r.maximize else r.mean) for r in g.itertuples()}
        t, b = m[TARGET], m[BASE]
        if (math.isnan(t) and math.isnan(b)) or (not math.isnan(t) and not math.isnan(b) and (
                (math.isinf(t) and math.isinf(b) and (t > 0) == (b > 0)) or (np.isclose(t, b, rtol=0, atol=1e-12)))):
            rt = rb = 1.5
        elif math.isnan(b) or (not math.isnan(t) and t < b):
            rt, rb = 1.0, 2.0
        else:
            rt, rb = 2.0, 1.0
        ranks[(prob, TARGET)], ranks[(prob, BASE)] = rt, rb
    return metrics.apply(lambda r: ranks[(r.problem, r.algorithm)], axis=1)


def main() -> None:
    wil_rows, met_rows, check = [], [], {"pairs": 0, "mismatch": 0}
    for suite in SUITES:
        for block in sorted((V4 / suite).glob("*/E*xP*")):
            dim, prof = block.parent.name, block.name
            e, p = (int(v) for v in prof[1:].split("xP"))
            runs = pd.read_csv(block / "runs.csv")
            met = pd.read_csv(block / "all_metrics.csv")
            maximize = dict(zip(met.problem, met.maximize.astype(bool), strict=False))
            ndim = dict(zip(met.problem, met["ndim"].astype(int), strict=False))

            # method check: recompute v4's stored LNGWO tests (Holm over both baselines, as stored)
            stored = pd.read_csv(block / "wilcoxon_analysis.csv")
            ref = tests(runs, maximize, ndim, "LNGWO", ["GWO", "ILSMGWO"])
            for r in stored.itertuples():
                c = ref[r.Problem][r.Baseline_Algorithm]
                check["pairs"] += 1
                ok = (same(c.p_value, r.p_Value) and same(c.p_value_holm, r.p_Value_Holm) and c.sign == r.Outcome
                      and c.sign_holm == r.Outcome_Holm and same(c.statistic, r.U_Statistic))
                check["mismatch"] += not ok

            res = tests(runs[runs.Algorithm.isin([TARGET, BASE])], maximize, ndim, TARGET, [BASE])
            for prob, d in res.items():
                c = d[BASE]
                wil_rows.append({
                    "Suite": suite, "Dimension": dim, "Epoch": e, "Pop_Size": p, "Problem": prob,
                    "Target_Algorithm": TARGET, "Baseline_Algorithm": BASE,
                    "Target_Mean": c.target_mean, "Baseline_Mean": c.baseline_mean, "Mean_Diff": c.mean_diff,
                    "Improvement_pct": c.improvement_pct, "U_Statistic": c.statistic, "Z_Score": c.z_score,
                    "p_Value": c.p_value, "Effect_Size_r": c.effect_size_r, "Outcome": c.sign,
                    "p_Value_Holm": c.p_value_holm, "Outcome_Holm": c.sign_holm,
                })
            two = met[met.algorithm.isin([TARGET, BASE])].drop(columns=DROP).copy()
            two["friedman_rank"] = friedman2(two)
            two.insert(0, "pop_size", p)
            two.insert(0, "epoch", e)
            two.insert(0, "dimension", dim)
            two.insert(0, "suite", suite)
            met_rows.append(two)

    assert check["mismatch"] == 0, check
    wil = pd.DataFrame(wil_rows)
    met = pd.concat(met_rows, ignore_index=True)

    def counts(by: list[str]) -> pd.DataFrame:
        g = wil.groupby(by, sort=False)
        out = pd.DataFrame({
            "Problems": g.size(),
            "Wins_ILSMGWO(+)": g.Outcome.apply(lambda s: (s == "+").sum()),
            "Ties(=)": g.Outcome.apply(lambda s: (s == "=").sum()),
            "Losses(-)": g.Outcome.apply(lambda s: (s == "-").sum()),
            "Wins_Holm(+)": g.Outcome_Holm.apply(lambda s: (s == "+").sum()),
            "Ties_Holm(=)": g.Outcome_Holm.apply(lambda s: (s == "=").sum()),
            "Losses_Holm(-)": g.Outcome_Holm.apply(lambda s: (s == "-").sum()),
        })
        rk = met.groupby([*by, "algorithm"], sort=False).friedman_rank.mean().unstack("algorithm")
        out["Friedman_rank_ILSMGWO"] = rk[TARGET]
        out["Friedman_rank_GWO"] = rk[BASE]
        return out.reset_index()

    wil = wil.rename(columns={"Suite": "suite", "Dimension": "dimension", "Epoch": "epoch", "Pop_Size": "pop_size"})
    by_suite = counts(["suite"])
    by_profile = counts(["suite", "epoch", "pop_size"])
    by_dim = counts(["suite", "dimension"])
    allrow = pd.DataFrame([{
        "suite": "ALL", "Problems": len(wil),
        "Wins_ILSMGWO(+)": int((wil.Outcome == "+").sum()), "Ties(=)": int((wil.Outcome == "=").sum()),
        "Losses(-)": int((wil.Outcome == "-").sum()), "Wins_Holm(+)": int((wil.Outcome_Holm == "+").sum()),
        "Ties_Holm(=)": int((wil.Outcome_Holm == "=").sum()), "Losses_Holm(-)": int((wil.Outcome_Holm == "-").sum()),
        "Friedman_rank_ILSMGWO": met[met.algorithm == TARGET].friedman_rank.mean(),
        "Friedman_rank_GWO": met[met.algorithm == BASE].friedman_rank.mean(),
    }])
    by_suite = pd.concat([by_suite, allrow], ignore_index=True)

    side = met.pivot_table(
        index=["suite", "dimension", "epoch", "pop_size", "problem"], columns="algorithm",
        values=["mean", "std", "median", "best", "err_mean", "success_rate_pct", "auc_norm", "ert", "feas_rate_pct"],
        aggfunc="first",
    )
    side.columns = [f"{m}_{a}" for m, a in side.columns]
    side = side.reset_index()

    versions = json.loads((V4 / "versions.json").read_text())
    info = pd.DataFrame({"Field": [
        "Source", "Source commit", "Uncommitted changes at run", "Comparison", "Test",
        "Holm family", "Outcome", "Friedman rank", "Metrics", "Method check", "Rerun",
    ], "Value": [
        str(V4), versions["commit"], str(versions["uncommitted_changes"]),
        f"{TARGET} (target) vs {BASE} (baseline) only; LNGWO excluded",
        "Wilcoxon rank-sum (Mann-Whitney U, two-sided), 30 runs each, seeds 1000-1029, alpha 0.05, "
        "cmenlab.measures.inference.compute_wilcoxon_test on runs.csv Final",
        "per block (suite, dimension, profile) and problem dimension, as in the sweep: m = problems of that dimension in the block",
        "+ ILSMGWO better, - GWO better, = no significant difference",
        "recomputed for 2 algorithms (1 best, 2 worst, 1.5 tie); v4's 3-algorithm ranks and LNGWO tests dropped",
        "all_metrics.csv rows of the two algorithms, unchanged",
        f"the same code recomputes v4's stored LNGWO tests: {check['pairs']} pairs, {check['mismatch']} mismatches",
        "none: computed from stored results",
    ]})

    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "ILSMGWO_vs_GWO.xlsx"
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        sheets = {
            "Summary_suite": by_suite, "Summary_profile": by_profile, "Summary_dimension": by_dim,
            "Wilcoxon": wil, "Side_by_side": side, "Metrics": met, "Info": info,
        }
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes = "B2"
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col[:200])
                ws.column_dimensions[col[0].column_letter].width = min(max(10, width + 2), 40)
    shutil.copy(__file__, OUT / "ilsm_vs_gwo.py")
    print(path, "wilcoxon rows", len(wil), "metric rows", len(met), "check", check)
    print(by_suite.to_string(index=False))


if __name__ == "__main__":
    main()
