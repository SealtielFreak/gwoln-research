#!/usr/bin/env python
"""Deterministic claims ledger for the GWOLN manuscript rewrite.

Reads the six E-N regime workbooks (tables/cec_50k_dims_<E>-<N>.xlsx) and writes
claims_ledger.json and ledger_summary.md next to this script.

Rules applied (see .agents/skills/metaheuristics-cec):
  * one dimension at a time (Holm within D, m = 14; Friedman per D);
  * errors below tol = 1e-8 are treated as 0 (rule 5);
  * outcome side is always GWO_LN (the target): '+' GWO_LN better, '-' worse;
  * function groups: shifted (ShiftedAckley), off-centre (Rosenbrock, DixonPrice),
    origin-centred (the remaining 11).

Run:  .venv/bin/python docs/manuscript/ledger/compute_ledger.py
No timestamps are written, so re-running gives byte-identical outputs.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm, wilcoxon

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]  # F56-GWOLN
TABLES = ROOT / "tables"
REGIMES = [(5000, 10), (1000, 50), (500, 100), (100, 500), (50, 1000), (10, 5000)]
DIMS = [10, 30, 50, 80, 120, 300, 500]
TARGET, BASE = "GWO_LN", "GWO"
ALGS = [TARGET, BASE]
TOL = 1e-8
ALPHA = 0.05
N_RUNS = 30
SHIFTED = {"ShiftedAckley"}
OFFCENTRE = {"Rosenbrock", "DixonPrice"}
DIVERGE_MEAN = 1e6  # divergent: Err_Mean > 1e6 with mean/median > 10, or Err_Mean > 1e20, or std = inf
DIVERGE_RATIO = 10.0
DIVERGE_ABS = 1e20
FUNC_ORDER = None  # filled from the first workbook (workbook order)
# Benchmark Info keys emitted (whitelist; nothing else from that sheet is used)
BI_KEYS = {
    "Suite": "suite",
    "Epochs": "epochs",
    "Population Size": "pop",
    "Number of Trials": "trials",
    "Seed Base": "seed-base",
    "Error Tolerance (tol)": "tol",
    "Feasibility Tolerance (feas_tol)": "feas-tol",
    "Evaluated Algorithms": "algorithms",
    "Number of Problems": "n-problems",
    "Target Algorithm": "target",
    "Baseline Algorithms": "baseline",
    "suitelab Version": "suitelab-version",
    "Benchmark Suites": "benchmark-suites",
}

# Forensic bounds for the paired Wilcoxon signed-rank test with N = 30
P_MIN_EXACT = 2.0 ** -(N_RUNS - 1)
W_MEAN = N_RUNS * (N_RUNS + 1) / 4.0
SIGMA_W = math.sqrt(N_RUNS * (N_RUNS + 1) * (2 * N_RUNS + 1) / 24.0)
Z_MAX = (W_MEAN - 0.5) / SIGMA_W  # continuity-corrected
P_MIN_ASYMP = 2 * (1 - norm.cdf(Z_MAX))
Z_MAX_NOCC = W_MEAN / SIGMA_W

records: list[dict] = []
_ids: set[str] = set()


def clean(v):
    """JSON-safe scalar: inf -> 'inf'/'-inf', NaN -> None, numpy -> python."""
    if v is None:
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        v = float(v)
        if math.isnan(v):
            return None
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return v
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    return v


def add(rid, regime, dim, function, group, metric, value, source, note=""):
    assert rid not in _ids, f"duplicate id {rid}"
    _ids.add(rid)
    records.append(
        {
            "id": rid,
            "regime": regime,
            "dim": dim,
            "function": function,
            "group": group,
            "metric": metric,
            "value": clean(value),
            "source": source,
            "note": note,
        }
    )


def to_float(x):
    if isinstance(x, str):
        s = x.strip().replace("∞", "inf")
        try:
            return float(s)
        except ValueError:
            return float("nan")
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def sig_digits(s: str) -> int:
    s = s.strip().lower()
    if "e" in s:
        s = s.split("e")[0]
    digits = re.sub(r"[^0-9]", "", s).lstrip("0")
    return len(digits)


def snap(x):
    return 0.0 if (not math.isnan(x) and x < TOL) else x


def group_of(func):
    if func in SHIFTED:
        return "shifted"
    if func in OFFCENTRE:
        return "off-centre"
    return "origin-centred"


def holm(pvals):
    p = np.asarray(pvals, dtype=float)
    m = len(p)
    order = np.argsort(p, kind="mergesort")
    adj = np.empty(m)
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, min(1.0, (m - i) * p[j]))
        adj[j] = running
    return adj


def parse_problem(name):
    m = re.match(r"Opfunu_(\w+)_(\d+)D$", name)
    return m.group(1), int(m.group(2))


def fmt(v, nd=3):
    if v is None:
        return "NaN"
    if isinstance(v, str):
        return v
    if isinstance(v, float) and math.isinf(v):
        return "inf"
    if v == 0:
        return "0"
    if abs(v) >= 1e4 or abs(v) < 1e-3:
        return f"{v:.{nd}e}"
    return f"{v:.{nd + 1}g}"


# ---------------------------------------------------------------- per regime
summary_rows = []  # per regime x D, for the digest
anomalies = []  # dicts for the digest
regime_info = {}
fun_tables = {}  # (regime, D) -> list of per-function dicts

for E, N in REGIMES:
    rg = f"{E}x{N}"
    R = f"R{rg}"
    fname = f"cec_50k_dims_{E}-{N}.xlsx"
    path = TABLES / fname
    bi = pd.read_excel(path, "Benchmark Info")
    wx = pd.read_excel(path, "Wilcoxon Analysis")
    dm = pd.read_excel(path, "Detailed Metrics")
    sc = pd.read_excel(path, "Summary Comparison", header=3)
    rk = pd.read_excel(path, "Statistical Rankings", header=None)

    # ---- Benchmark Info (whitelisted keys only)
    info = {}
    for i, row in bi.iterrows():
        key = str(row["Setting"])
        if key in BI_KEYS:
            info[BI_KEYS[key]] = row["Value"]
            add(f"{R}-info-{BI_KEYS[key]}", rg, None, None, "all", f"benchmark-info:{BI_KEYS[key]}",
                row["Value"] if not isinstance(row["Value"], (np.integer, np.floating)) else row["Value"],
                f"{fname}/Benchmark Info/Value/row {i + 2}")
    expected_nfe = (E + 1) * N
    add(f"{R}-nfe-expected", rg, None, None, "all", "nfe-budget-expected", expected_nfe,
        "computation: (epochs + 1) x pop", "initial population (pop NFE) + epochs x pop (rule 4)")
    for alg in ALGS:
        nfe = dm.loc[dm.Algorithm == alg, "Mean_NFE"].astype(float)
        ok = bool((nfe == expected_nfe).all())
        add(f"{R}-{alg}-mean-nfe", rg, None, None, "all", "mean-nfe", float(nfe.iloc[0]) if ok else [float(nfe.min()), float(nfe.max())],
            f"{fname}/Detailed Metrics/Mean_NFE/all {alg} rows",
            f"all 98 rows equal (E+1)*N = {expected_nfe}: {ok}")
        if not ok:
            anomalies.append(dict(id=f"{R}-{alg}-mean-nfe", regime=rg, kind="nfe-mismatch",
                                  text=f"{alg} Mean_NFE not equal to {expected_nfe}"))
    trials_ok = bool((dm.Trials == N_RUNS).all())
    add(f"{R}-trials-check", rg, None, None, "all", "trials-all-30", trials_ok,
        f"{fname}/Detailed Metrics/Trials", "every (problem, algorithm) row has Trials = 30")
    regime_info[rg] = dict(E=E, N=N, nfe=expected_nfe, info=info, file=fname)

    # ---- feasibility / CV NaN
    feas_nan = bool(dm["Feas_Rate_%"].isna().all())
    cv_nan = bool(dm["Mean_CV"].isna().all())
    add(f"{R}-anom-feas-nan", rg, None, None, "all", "feas-rate-and-cv-all-nan", feas_nan and cv_nan,
        f"{fname}/Detailed Metrics/Feas_Rate_%, Mean_CV",
        "Not applicable: all 14 functions are unconstrained, so feasibility is undefined; do not report it")
    if feas_nan:
        anomalies.append(dict(id=f"{R}-anom-feas-nan", regime=rg, kind="nan-feasibility",
                              text="Feas_Rate_% and Mean_CV are NaN in every row (unconstrained problems: not applicable)"))

    # ---- parse frames
    wx["func"], wx["D"] = zip(*wx.Problem.map(parse_problem))
    dm["func"], dm["D"] = zip(*dm.Problem.map(parse_problem))
    sc = sc[sc.Problem.astype(str).str.startswith("Opfunu_")].copy()
    sc["func"], sc["D"] = zip(*sc.Problem.map(parse_problem))
    if FUNC_ORDER is None:
        FUNC_ORDER = list(dict.fromkeys(wx.func))

    # suites named but absent
    funcs_present = sorted(set(wx.func))
    suites = str(info.get("benchmark-suites", ""))
    add(f"{R}-anom-suites-absent", rg, None, None, "all", "suites-named-but-absent",
        {"named": suites, "present": "14 Opfunu analytical functions only (no CEC function, no Enoppy problem)",
         "functions": funcs_present},
        f"{fname}/Benchmark Info/Benchmark Suites vs Wilcoxon Analysis/Problem",
        "Benchmark Info names CEC and Enoppy suites; the data hold only 14 analytical Opfunu functions x 7 D")
    anomalies.append(dict(id=f"{R}-anom-suites-absent", regime=rg, kind="suite-absent",
                          text=f"Benchmark Info says '{suites}', but only 14 analytical Opfunu functions are present"))

    # ---- pooled Holm reproduction (workbook m = 98)
    pooled = holm(wx.p_Value.values)
    dev = float(np.max(np.abs(pooled - wx.p_Value_Holm.values)))
    add(f"{R}-pooled-holm-reproduces", rg, None, None, "all", "pooled-holm-m98-max-abs-dev", dev,
        f"computation: Holm over all {len(wx)} p_Value vs {fname}/Wilcoxon Analysis/p_Value_Holm",
        "The workbook's Holm is pooled over all 98 problems (m = 98), violating rule 1; reproduced exactly")

    # ---- forensic p / Z / r checks (pair level)
    n_floor = int(np.isclose(wx.p_Value, P_MIN_EXACT, rtol=1e-9, atol=0).sum())
    n_below = int((wx.p_Value < P_MIN_EXACT * (1 - 1e-9)).sum())
    add(f"{R}-p-floor-count", rg, None, None, "all", "n-pairs-at-exact-p-floor", n_floor,
        f"{fname}/Wilcoxon Analysis/p_Value",
        f"p = 2^-29 = {P_MIN_EXACT:.4e} is the exact two-sided minimum for N = 30 (all 30 differences same sign); "
        "repeats are expected, not an anomaly")
    add(f"{R}-p-below-floor-count", rg, None, None, "all", "n-pairs-below-exact-p-floor", n_below,
        f"{fname}/Wilcoxon Analysis/p_Value", "p below 2^-29 would be impossible; 0 means the check passed")

    # ---- workbook pooled Friedman vs recomputation
    wb_rank = {}
    for i in range(len(rk)):
        if rk.iloc[i, 1] in ALGS and str(rk.iloc[i, 0]).strip().isdigit() and rk.iloc[i, 1] not in wb_rank:
            wb_rank[rk.iloc[i, 1]] = float(rk.iloc[i, 2])
    piv = dm.pivot(index="Problem", columns="Algorithm", values="Err_Mean").astype(float)

    def mean_rank(a, b, tie):
        r = np.where(tie, 1.5, np.where(a < b, 1.0, 2.0))
        return float(r.mean())

    a_s, b_s = piv[TARGET].map(snap).values, piv[BASE].map(snap).values
    spec_rank = mean_rank(a_s, b_s, a_s == b_s)
    a_r, b_r = piv[TARGET].values, piv[BASE].values
    code_rank = mean_rank(a_r, b_r, np.isclose(a_r, b_r, rtol=0.0, atol=1e-12) | (a_r == b_r))
    reproduces = abs(spec_rank - wb_rank[TARGET]) < 1e-6
    add(f"{R}-friedman-pooled-workbook", rg, None, None, "all", "friedman-mean-rank-pooled-workbook",
        {TARGET: wb_rank[TARGET], BASE: wb_rank[BASE]}, f"{fname}/Statistical Rankings/Friedman Mean Rank/rows 5-6",
        "Pooled over all 98 problems and 7 D (violates rule 1). Do not quote in the paper.")
    add(f"{R}-friedman-pooled-recomputed", rg, None, None, "all", "friedman-mean-rank-pooled-recomputed",
        {"spec_snap1e-8_avg_ties": {TARGET: spec_rank, BASE: 3 - spec_rank},
         "exporter_rule_atol1e-12_nosnap": {TARGET: code_rank, BASE: 3 - code_rank},
         "reproduces_workbook": bool(reproduces)},
        f"computation from {fname}/Detailed Metrics/Err_Mean",
        "No tie rule tried reproduces the workbook in all regimes; the workbook ranks are not reproducible "
        "from the stored aggregates (the workbooks also predate the current exporter, which groups Holm by D "
        "and bounds r, whereas these files pool Holm at m = 98 and contain |r| > 1)")
    if not reproduces:
        anomalies.append(dict(id=f"{R}-friedman-pooled-recomputed", regime=rg, kind="friedman-not-reproducible",
                              text=f"Workbook pooled Friedman rank GWO_LN = {wb_rank[TARGET]:.6f}; recomputed "
                                   f"(snap 1e-8, avg ties) = {spec_rank:.6f}; exporter rule = {code_rank:.6f}"))

    # ---- cross-sheet means: Summary vs Detailed
    sc_parsed = {}
    for i, row in sc.iterrows():
        for alg in ALGS:
            txt = str(row[alg])
            mm = re.match(r"\s*([-+0-9.eE]+|inf|nan|∞)\s*±\s*([-+0-9.eE]+|inf|nan|∞)", txt)
            mean_s, std_s = (to_float(mm.group(1)), to_float(mm.group(2))) if mm else (np.nan, np.nan)
            mark = re.search(r"\(([+\-=])\)", txt)
            sc_parsed[(row.func, row.D, alg)] = dict(mean=mean_s, std=std_s, mark=mark.group(1) if mark else None,
                                                     row=i + 5)

    # ---- per D
    for D in DIMS:
        w_d = wx[wx.D == D].copy()
        assert len(w_d) == 14, (rg, D, len(w_d))
        w_d["p_holm_D"] = holm(w_d.p_Value.values)
        w_d["out_holm_D"] = np.where(w_d.p_holm_D < ALPHA, w_d.Outcome, "=")
        RD = f"{R}-D{D}"
        ftab = []
        for i, row in w_d.iterrows():
            fn = row.func
            grp = group_of(fn)
            FD = f"{RD}-{fn}"
            wrow = i + 2
            src_w = f"{fname}/Wilcoxon Analysis/row {wrow}"
            per = {}
            for alg in ALGS:
                dr = dm[(dm.Problem == row.Problem) & (dm.Algorithm == alg)]
                assert len(dr) == 1
                j = dr.index[0]
                dr = dr.iloc[0]
                drow = j + 2
                src_d = f"{fname}/Detailed Metrics/row {drow}"
                em, emed, eb = float(dr.Err_Mean), float(dr.Err_Median), float(dr.Err_Best)
                sr = float(dr["Success_Rate_%"])
                raw_std = dr.Err_Std
                sp = sc_parsed[(fn, D, alg)]
                # std selection
                if isinstance(raw_std, str):
                    sv = to_float(raw_std)
                    if em == 0.0:
                        std, std_src, std_note = 0.0, f"{src_d}/Err_Std", "Err_Mean is 0 (all runs below tol)"
                    elif math.isinf(sv) or sig_digits(raw_std) >= 4:
                        std, std_src, std_note = sv, f"{src_d}/Err_Std", f"parsed from text '{raw_std[:40]}'"
                    else:
                        std = sp["std"]
                        std_src = f"{fname}/Summary Comparison/row {sp['row']}/{alg} (mean ± std, 4 s.f.)"
                        std_note = (f"Detailed Metrics Err_Std is rounded text '{raw_std}' "
                                    f"({sig_digits(raw_std)} s.f.); Summary std used")
                else:
                    std, std_src, std_note = float(raw_std), f"{src_d}/Err_Std", ""
                per[alg] = dict(mean=em, median=emed, best=eb, std=std, sr=sr, row=drow,
                                xerr=float(dr.X_Err_Mean))
                if fn == "Quartic":
                    add(f"{FD}-{alg}-x-err-mean", rg, D, fn, grp, f"x-err-mean:{alg}", float(dr.X_Err_Mean),
                        f"{src_d}/X_Err_Mean",
                        "mean over the 30 runs of ||x_best - x*||_2 / sqrt(D) (root-mean-square per-coordinate distance "
                        "to x* = 0), per suitelab benchmarking/metrics.py in commits 5856e8e and 0514e05, which "
                        "bracket the workbook timestamps; normalised by sqrt(D), so values are comparable across D. "
                        "A noise-free surrogate for Quartic, whose f values carry additive noise")
                add(f"{FD}-{alg}-mean-err", rg, D, fn, grp, f"err-mean:{alg}", em, f"{src_d}/Err_Mean",
                    "error relative to f* (f* = 0), as stored, NOT snapped; quote the -cec version in the paper")
                add(f"{FD}-{alg}-mean-err-cec", rg, D, fn, grp, f"err-mean-snapped:{alg}", snap(em),
                    f"{src_d}/Err_Mean, values < 1e-8 set to 0 (rule 5)")
                add(f"{FD}-{alg}-median-err", rg, D, fn, grp, f"err-median:{alg}", emed, f"{src_d}/Err_Median",
                    "as stored, NOT snapped")
                add(f"{FD}-{alg}-median-err-cec", rg, D, fn, grp, f"err-median-snapped:{alg}", snap(emed),
                    f"{src_d}/Err_Median, values < 1e-8 set to 0 (rule 5)")
                add(f"{FD}-{alg}-best-err", rg, D, fn, grp, f"err-best:{alg}", eb, f"{src_d}/Err_Best")
                add(f"{FD}-{alg}-std-err", rg, D, fn, grp, f"err-std:{alg}", std, std_src, std_note)
                add(f"{FD}-{alg}-success-rate", rg, D, fn, grp, f"success-rate-%:{alg}", sr,
                    f"{src_d}/Success_Rate_%", "share of 30 runs with error < tol = 1e-8")
                # cross-sheet mean check
                smean = sp["mean"]
                if not (math.isinf(em) and math.isinf(smean)):
                    agree = (np.isclose(smean, em, rtol=1e-3, atol=0) or (em == 0.0 and smean < TOL))
                    if not np.isclose(smean, em, rtol=1e-3, atol=0):
                        anomalies.append(dict(id=f"{FD}-{alg}-mean-err", regime=rg, kind="cross-sheet-mean",
                                              text=f"{fn} D{D} {alg}: Summary mean {smean:.4g} vs Detailed Err_Mean "
                                                   f"{em:.4g}" + (" (both < tol: equal after rule 5)" if agree else
                                                                  " (DISAGREE above tol)")))
                # summary marks: check they match Outcome
                if alg == BASE and sp["mark"] is not None and sp["mark"] != row.Outcome:
                    anomalies.append(dict(id=f"{FD}-outcome-raw", regime=rg, kind="mark-mismatch",
                                          text=f"Summary mark ({sp['mark']}) != Wilcoxon Outcome {row.Outcome}"))
            # divergence
            def _div(q):
                ratio = q["mean"] / q["median"] if q["median"] > 0 else float("inf")
                return ((q["mean"] > DIVERGE_MEAN and ratio > DIVERGE_RATIO) or q["mean"] > DIVERGE_ABS
                        or (isinstance(q["std"], float) and math.isinf(q["std"])))
            div = any(_div(per[a]) for a in ALGS)
            # pair-level stats
            r = float(row.Effect_Size_r)
            z = float(row.Z_Score)
            add(f"{FD}-p", rg, D, fn, grp, "wilcoxon-p-raw", float(row.p_Value), f"{src_w}/p_Value",
                "two-sided paired Wilcoxon signed-rank, N = 30 (computed by suitelab from per-run data)")
            add(f"{FD}-p-holm-pooled", rg, D, fn, grp, "wilcoxon-p-holm-pooled-m98", float(row.p_Value_Holm),
                f"{src_w}/p_Value_Holm", "workbook Holm over all 98 problems (not the project rule)")
            add(f"{FD}-p-holm-D", rg, D, fn, grp, "wilcoxon-p-holm-perD-m14", float(row.p_holm_D),
                f"computation: Holm over the 14 p_Value of D = {D}", "project rule 1")
            add(f"{FD}-outcome-raw", rg, D, fn, grp, "outcome-raw-alpha0.05", row.Outcome, f"{src_w}/Outcome",
                "GWO_LN side: + better, - worse, = n.s.")
            add(f"{FD}-outcome-holm-pooled", rg, D, fn, grp, "outcome-holm-pooled", row.Outcome_Holm,
                f"{src_w}/Outcome_Holm")
            add(f"{FD}-outcome", rg, D, fn, grp, "outcome-holm-perD", row.out_holm_D,
                "computation: Outcome if p_holm_D < 0.05 else '='",
                "headline outcome (GWO_LN side)" + ("; DIVERGENT cell: a +/- here means 'diverges less', "
                                                     "not convergence evidence" if div else ""))
            r_note = "unsigned in workbook; one value per pair (not per algorithm); appears to be |Z|/sqrt(n_nonzero)"
            if abs(r) > 1 or abs(z) > Z_MAX_NOCC:
                r_note += "; INVALID: |r| > 1 or |Z| above the N = 30 bound"
            add(f"{FD}-effect-r", rg, D, fn, grp, "effect-size-r", r, f"{src_w}/Effect_Size_r", r_note)
            add(f"{FD}-z", rg, D, fn, grp, "wilcoxon-z", z, f"{src_w}/Z_Score")
            add(f"{FD}-w", rg, D, fn, grp, "wilcoxon-w", float(row.W_Statistic), f"{src_w}/W_Statistic")
            add(f"{FD}-divergent", rg, D, fn, grp, "divergent-cell", bool(div),
                f"computation: for either algorithm, (Err_Mean > {DIVERGE_MEAN:g} and Err_Mean/Err_Median > {DIVERGE_RATIO:g}) "
                f"or Err_Mean > {DIVERGE_ABS:g} or std = inf",
                "a few runs blow up and dominate the mean; large but stable errors (mean ~ median) are not flagged")
            if abs(r) > 1 or abs(z) > Z_MAX_NOCC or z > 0:
                anomalies.append(dict(id=f"{FD}-effect-r", regime=rg, kind="impossible-effect-or-z",
                                      text=f"{fn} D{D}: Z = {z:.4g}, W = {row.W_Statistic:g}, r = {r:.4g}, "
                                           f"p = {row.p_Value:.3g}, per-D Holm outcome '{row.out_holm_D}'"
                                           + (" (divergent cell)" if div else "")))
            if div:
                anomalies.append(dict(id=f"{FD}-divergent", regime=rg, kind="divergent",
                                      text=f"{fn} D{D}: Err_Mean GWO_LN = {per[TARGET]['mean']:.3g}, "
                                           f"GWO = {per[BASE]['mean']:.3g}; per-D Holm outcome '{row.out_holm_D}'"))
            # rule-5 consistency: after snapping errors < 1e-8 to 0, only pairs where at least one run
            # failed can differ, so k <= f_LN + f_GWO and the exact two-sided p >= 2^-(k-1).
            f_ln = int(round(N_RUNS * (100 - per[TARGET]["sr"]) / 100))
            f_gwo = int(round(N_RUNS * (100 - per[BASE]["sr"]) / 100))
            k_max = min(N_RUNS, f_ln + f_gwo)
            p_floor = 1.0 if k_max <= 1 else 2.0 ** -(k_max - 1)
            pv = float(row.p_Value)
            both100 = f_ln == 0 and f_gwo == 0
            floor_ok = pv >= p_floor * (1 - 1e-9)
            add(f"{FD}-rule5-p-floor", rg, D, fn, grp, "rule5-min-attainable-p",
                {"failed_runs_GWO_LN": f_ln, "failed_runs_GWO": f_gwo, "max_nonzero_pairs": k_max,
                 "p_floor": p_floor, "reported_p": pv, "consistent": bool(floor_ok)},
                "computation from Success_Rate_% of both algorithms and Wilcoxon Analysis/p_Value",
                "if inconsistent, the reported p was driven by differences below tol = 1e-8 (or computed on "
                "different data); under rule 5 the test could not reach that p")
            suspect_stat = abs(r) > 1 or abs(z) > Z_MAX_NOCC or z > 0
            if not floor_ok:
                anomalies.append(dict(id=f"{FD}-rule5-p-floor", regime=rg, kind="rule5-floor",
                                      text=f"{fn} D{D}: SR {per[TARGET]['sr']:.1f}/{per[BASE]['sr']:.1f}% "
                                           f"(failed runs {f_ln}+{f_gwo}), attainable p >= {p_floor:.3g} but "
                                           f"reported p = {pv:.3g}; per-D Holm outcome '{row.out_holm_D}'"
                                           + ("; also on the impossible-Z list" if suspect_stat else "")))
            ftab.append(dict(func=fn, grp=grp, per=per, p=pv, p_floor=p_floor, ph=float(row.p_holm_D), both100=both100,
                             floor_ok=floor_ok, suspect=suspect_stat or not floor_ok,
                             out=row.out_holm_D, out_pooled=row.Outcome_Holm, out_raw=row.Outcome, r=r, z=z, div=div))
        fun_tables[(rg, D)] = ftab

        # ---- per-D Holm counts
        def wtl(col, rows=None):
            s = (w_d if rows is None else w_d[rows])[col]
            return {"+": int((s == "+").sum()), "=": int((s == "=").sum()), "-": int((s == "-").sum())}

        c_D = wtl("out_holm_D")
        c_pool = wtl("Outcome_Holm")
        c_raw = wtl("Outcome")
        diff = sorted(w_d.loc[w_d.out_holm_D != w_d.Outcome_Holm, "func"].tolist(),
                      key=FUNC_ORDER.index)
        diff_detail = {f: {"perD": a, "pooled": b} for f, a, b in
                       zip(w_d.func, w_d.out_holm_D, w_d.Outcome_Holm) if a != b}
        add(f"{RD}-holm-wtl", rg, D, None, "all", "wtl-holm-perD-m14", c_D,
            "computation: Holm within D (m = 14) on Wilcoxon Analysis/p_Value; sign from Outcome",
            "headline +/=/- for GWO_LN vs GWO at this D")
        add(f"{RD}-holm-pooled-wtl", rg, D, None, "all", "wtl-holm-pooled-m98", c_pool,
            f"{fname}/Wilcoxon Analysis/Outcome_Holm", "workbook's pooled Holm (m = 98); not the project rule")
        add(f"{RD}-raw-wtl", rg, D, None, "all", "wtl-raw-alpha0.05", c_raw, f"{fname}/Wilcoxon Analysis/Outcome",
            "uncorrected; do not use as a headline")
        add(f"{RD}-holm-diff-labels", rg, D, None, "all", "functions-perD-vs-pooled-holm-differ", diff_detail,
            "computation", "functions whose outcome changes between pooled (m = 98) and per-D (m = 14) Holm")
        nodiv = ~w_d.Problem.isin([f"Opfunu_{t['func']}_{D}D" for t in ftab if t["div"]])
        c_nodiv = wtl("out_holm_D", nodiv)
        add(f"{RD}-holm-wtl-nodiv", rg, D, None, "all", "wtl-holm-perD-excluding-divergent", c_nodiv,
            "computation: per-D Holm counts, divergent cells removed from the tally (Holm m still 14)",
            f"excluded: {[t['func'] for t in ftab if t['div']]}")

        # ---- rule-5 bound: p5 = max(reported p, rule-5 floor). p5 is a lower bound on the p a test on
        # snapped errors could give, so '=' under p5 is certain and the +/- counts are upper bounds.
        p5 = np.array([max(t["p"], t["p_floor"]) for t in ftab])
        h5 = holm(p5)
        out5 = np.where(h5 < ALPHA, w_d.Outcome.values, "=")
        c_r5 = {k_: int((out5 == k_).sum()) for k_ in "+=-"}
        ch5 = {t["func"]: {"main": t["out"], "rule5": o} for t, o in zip(ftab, out5) if o != t["out"]}
        add(f"{RD}-holm-wtl-rule5", rg, D, None, "all", "wtl-holm-perD-rule5", c_r5,
            "computation: as -holm-wtl, but p replaced by max(p, rule-5 floor from success rates), Holm m = 14",
            f"changed vs main count: {ch5}" if ch5 else "identical to -holm-wtl")
        clean_sel = ~w_d.Problem.isin([f"Opfunu_{t['func']}_{D}D" for t in ftab if t["suspect"]])
        c_clean = wtl("out_holm_D", clean_sel)
        add(f"{RD}-holm-wtl-nosuspect", rg, D, None, "all", "wtl-holm-perD-excluding-suspect-rows", c_clean,
            "computation: per-D Holm counts with rows having impossible Z/r or a rule-5 p-floor violation removed",
            f"excluded: {[t['func'] for t in ftab if t['suspect']]}")

        # ---- follow-up variants (benchmark-advisor review)
        def counts(outs):
            outs = list(outs)
            return {k_: int(sum(o == k_ for o in outs)) for k_ in "+=-"}

        nq = [t["func"] != "Quartic" for t in ftab]
        # (1) Quartic excluded: Holm recomputed with m = 13
        pq = np.array([t["p"] for t, k_ in zip(ftab, nq) if k_])
        oq_raw = [o for o, k_ in zip(w_d.Outcome.values, nq) if k_]
        hq = holm(pq)
        out_nq = [o if h_ < ALPHA else "=" for o, h_ in zip(oq_raw, hq)]
        c_nq = counts(out_nq)
        ch_nq = {t["func"]: {"m14": t["out"], "m13": o} for t, o in zip([t for t, k_ in zip(ftab, nq) if k_], out_nq)
                 if o != t["out"]}
        add(f"{RD}-holm-wtl-noquartic", rg, D, None, "all", "wtl-holm-perD-m13-no-quartic", c_nq,
            "computation: Holm within D over the 13 functions other than Quartic (m = 13), sign from Outcome",
            "Quartic excluded: additive non-vanishing noise, so its stored error is the minimum noisy "
            "observation, not f - f*" + (f"; outcomes changed by m = 13: {ch_nq}" if ch_nq else ""))

        def fr_rank(sel):
            a_ = np.array([snap(t["per"][TARGET]["mean"]) for t, k_ in zip(ftab, sel) if k_])
            b_ = np.array([snap(t["per"][BASE]["mean"]) for t, k_ in zip(ftab, sel) if k_])
            r_ = np.where(a_ == b_, 1.5, np.where(a_ < b_, 1.0, 2.0))
            return float(r_.mean()), float((3 - r_).mean()), a_, b_

        frq_t, frq_b, aq, bq = fr_rank(nq)
        _fl_a, _fl_b = np.maximum(aq, TOL), np.maximum(bq, TOL)
        _nb, _nw = int((_fl_a < _fl_b).sum()), int((_fl_a > _fl_b).sum())
        fsg_p = float(binomtest(_nb, _nb + _nw, 0.5).pvalue) if _nb + _nw > 0 else 1.0
        fsg = {"p": fsg_p, "GWO_LN_lower_mean": _nb, "GWO_lower_mean": _nw, "ties_dropped": int(len(aq) - _nb - _nw)}
        add(f"{RD}-friedman-signtest-noquartic", rg, D, None, "all", "friedman-k2-sign-test-means-noquartic", fsg,
            "computation: exact two-sided binomial sign test on the 13 per-function mean-error comparisons "
            "(Detailed Metrics/Err_Mean floored at 1e-8, Quartic excluded, ties dropped)",
            "k = 2 Friedman reduction on means; distinct from -sign-test-noquartic, which uses the Holm labels")
        add(f"{RD}-friedman-noquartic", rg, D, None, "all", "friedman-mean-rank-perD-no-quartic",
            {TARGET: frq_t, BASE: frq_b}, "computation: as -friedman over the 13 functions other than Quartic",
            "errors < 1e-8 set to 0; ties averaged")
        # (2) rule A
        out_a_mean, out_a_med = [], []
        for t, ph_ in zip(ftab, w_d.p_holm_D.values):
            if t["both100"] or ph_ >= ALPHA:
                out_a_mean.append("=")
                out_a_med.append("=")
                continue
            for key, lst in (("mean", out_a_mean), ("median", out_a_med)):
                x_, y_ = snap(t["per"][TARGET][key]), snap(t["per"][BASE][key])
                lst.append("=" if x_ == y_ else ("+" if x_ < y_ else "-"))
        c_a, c_am = counts(out_a_mean), counts(out_a_med)
        dis = {t["func"]: {"mean": a_, "median": m_} for t, a_, m_ in zip(ftab, out_a_mean, out_a_med) if a_ != m_}
        ch_a = {t["func"]: {"main": t["out"], "rule_a": a_} for t, a_ in zip(ftab, out_a_mean) if a_ != t["out"]}
        add(f"{RD}-holm-wtl-rule-a", rg, D, None, "all", "wtl-holm-perD-rule-a-mean-direction", c_a,
            "computation: '=' if both success rates are 100% at 1e-8; otherwise per-D Holm (m = 14) on raw "
            "p_Value, '=' if p_holm >= 0.05, else direction from the snapped MEAN error (lower mean = better)",
            f"changed vs main count: {ch_a}" if ch_a else "identical to -holm-wtl")
        add(f"{RD}-holm-wtl-rule-a-median", rg, D, None, "all", "wtl-holm-perD-rule-a-median-direction", c_am,
            "computation: as -holm-wtl-rule-a, direction from the snapped MEDIAN error (Detailed Metrics/Err_Median)")
        add(f"{RD}-rule-a-mean-vs-median-disagree", rg, D, None, "all", "n-cells-rule-a-mean-vs-median-disagree",
            {"n": len(dis), "cells": dis}, "computation: compare -holm-wtl-rule-a and -holm-wtl-rule-a-median")
        _fa = np.array([max(t["per"][TARGET]["mean"], TOL) for t in ftab])
        _fb = np.array([max(t["per"][BASE]["mean"], TOL) for t in ftab])
        _fr = np.where(_fa == _fb, 1.5, np.where(_fa < _fb, 1.0, 2.0))
        add(f"{RD}-friedman-floor1e-8", rg, D, None, "all", "friedman-mean-rank-perD-means-floored-1e-8",
            {TARGET: float(_fr.mean()), BASE: float((3 - _fr).mean())}, "computation: per-function means floored at 1e-8 (max(mean, 1e-8)), ties averaged",
            "flooring at 1e-8 and snapping to 0 produce the same ties and ranks, so this equals -friedman")
        # PRIMARY (section 04): rule A with Quartic excluded, Holm m = 13
        ftq = [t for t, k_ in zip(ftab, nq) if k_]
        out_aq = []
        for t, h_ in zip(ftq, hq):
            if t["both100"] or h_ >= ALPHA:
                out_aq.append("=")
                continue
            x_, y_ = snap(t["per"][TARGET]["mean"]), snap(t["per"][BASE]["mean"])
            out_aq.append("=" if x_ == y_ else ("+" if x_ < y_ else "-"))
        c_aq = counts(out_aq)
        # M4 robustness variants of the primary count
        out_p5 = [("=" if not t["floor_ok"] else o) for t, o in zip(ftq, out_aq)]
        c_p5 = counts(out_p5)
        floor_lab = [[t["func"], o] for t, o in zip(ftq, out_aq) if o != "=" and not t["floor_ok"]]
        c_pns = counts(o for t, o in zip(ftq, out_aq) if not t["suspect"])
        out_pmed = []
        for t, h_ in zip(ftq, hq):
            if t["both100"] or h_ >= ALPHA:
                out_pmed.append("=")
                continue
            x_, y_ = snap(t["per"][TARGET]["median"]), snap(t["per"][BASE]["median"])
            out_pmed.append("=" if x_ == y_ else ("+" if x_ < y_ else "-"))
        c_pmed = counts(out_pmed)
        add(f"{RD}-primary-rule5", rg, D, None, "all", "wtl-primary-rule5", c_p5,
            "computation: primary outcomes, with any cell whose raw p is below the rule-5 attainable floor "
            "(from the success rates; see -rule5-p-floor) set to '='; no re-run of Holm",
            f"labels set to '=': {floor_lab}" if floor_lab else "identical to primary")
        add(f"{RD}-primary-floor-violations", rg, D, None, "all", "primary-labels-below-rule5-floor", floor_lab,
            "computation: primary +/- labels whose raw p is below the rule-5 attainable floor")
        add(f"{RD}-primary-nosuspect", rg, D, None, "all", "wtl-primary-excluding-suspect-rows", c_pns,
            "computation: primary outcomes tallied without rows that have impossible Z/r or a rule-5 floor violation",
            f"excluded (of 13): {[t['func'] for t in ftq if t['suspect']]}")
        add(f"{RD}-primary-median", rg, D, None, "all", "wtl-primary-median-direction", c_pmed,
            "computation: as primary (rule A, no Quartic, Holm m = 13) but direction from the snapped MEDIAN error",
            "-holm-wtl-rule-a-median includes Quartic (m = 14); this is the no-Quartic version")
        for t, o in zip(ftq, out_aq):
            add(f"{RD}-{t['func']}-outcome-primary", rg, D, t["func"], t["grp"], "outcome-primary-rule-a-noquartic",
                o, "computation: rule A on the 13 non-Quartic functions, Holm m = 13, direction from snapped mean",
                "primary per-function outcome (GWO_LN side)")
        sh_aq = [o for t, o in zip(ftq, out_aq) if t["func"] == "ShiftedAckley"][0]
        add(f"{RD}-shifted-outcome-primary", rg, D, "ShiftedAckley", "shifted", "outcome-primary-shifted", sh_aq,
            "computation: ShiftedAckley under rule A, no Quartic, Holm m = 13")
        grp_aq = {}
        for g in ["shifted", "off-centre", "origin-centred"]:
            grp_aq[g] = counts(o for t, o in zip(ftq, out_aq) if t["grp"] == g)
            add(f"{RD}-{g}-wtl-primary", rg, D, None, g, "wtl-primary-group", grp_aq[g],
                "computation: primary outcomes tallied within the group; no re-correction",
                "origin-centred here has 10 functions (Quartic excluded)" if g == "origin-centred" else "")
        add(f"{RD}-holm-wtl-rule-a-noquartic", rg, D, None, "all", "wtl-primary-rule-a-noquartic-m13", c_aq,
            "computation: 13 functions (Quartic excluded); Holm within D, m = 13, on raw p_Value; '=' if both "
            "success rates are 100% at 1e-8 or p_holm >= 0.05; else direction from the snapped MEAN error",
            "PRIMARY count (section 04). -holm-wtl (m = 14, Outcome direction) is the sensitivity check")
        _np, _nm = c_aq["+"], c_aq["-"]
        sgn_p = float(binomtest(_np, _np + _nm, 0.5).pvalue) if _np + _nm > 0 else 1.0
        add(f"{RD}-sign-test-noquartic", rg, D, None, "all", "sign-test-primary-noquartic-p",
            {"p": sgn_p, "plus": _np, "minus": _nm, "ties_dropped": c_aq["="]},
            "computation: exact two-sided binomial sign test on the primary +/− counts of the 13 functions "
            "(ties dropped)", "p = 1 when there are no +/− outcomes")
        add(f"{RD}-friedman-floored-noquartic", rg, D, None, "all", "friedman-primary-floored-noquartic-n13",
            {TARGET: frq_t, BASE: frq_b},
            "computation: per-function means floored at 1e-8 (max(mean, 1e-8)), 13 functions, ties averaged",
            "PRIMARY Friedman ranks; flooring at 1e-8 gives the same ties as snapping to 0")

        # (3) Derrac-style Wilcoxon over per-function means
        def derrac(a_, b_):
            d_ = a_ - b_
            nz = int((d_ != 0).sum())
            if nz == 0:
                return {"p": 1.0, "n_nonzero": 0, "R_plus_GWO_LN_better": 0.0, "R_minus": 0.0}
            dd = d_[d_ != 0]
            rr = pd.Series(np.abs(dd)).rank().values
            rp, rm = float(rr[dd < 0].sum()), float(rr[dd > 0].sum())
            res = wilcoxon(a_, b_, zero_method="wilcox", alternative="two-sided")
            return {"p": float(res.pvalue), "n_nonzero": nz, "R_plus_GWO_LN_better": rp, "R_minus": rm}

        a14 = np.array([snap(t["per"][TARGET]["mean"]) for t in ftab])
        b14 = np.array([snap(t["per"][BASE]["mean"]) for t in ftab])
        dz14, dz13 = derrac(a14, b14), derrac(aq, bq)
        dnote = ("two-sided Wilcoxon signed-rank over per-function snapped mean errors (Derrac et al. 2011 style), "
                 "zero differences dropped; R+ = rank sum where GWO_LN has the lower mean. Caveat: differences mix "
                 "error scales across functions (XinSheYang01 up to 1e+210), so ranks of |d| follow the scale")
        add(f"{RD}-derrac-wilcoxon", rg, D, None, "all", "derrac-wilcoxon-over-14-means", dz14,
            "computation from Detailed Metrics/Err_Mean", dnote)
        add(f"{RD}-derrac-wilcoxon-noquartic", rg, D, None, "all", "derrac-wilcoxon-over-13-means-no-quartic", dz13,
            "computation from Detailed Metrics/Err_Mean", "PRIMARY across-function test (13 means). " + dnote)

        # ---- per group
        grp_counts = {}
        for g in ["shifted", "off-centre", "origin-centred"]:
            sel = w_d.func.map(group_of) == g
            cg = wtl("out_holm_D", sel)
            grp_counts[g] = cg
            if g == "shifted":
                o = w_d.loc[sel, "out_holm_D"].iloc[0]
                add(f"{RD}-shifted-outcome", rg, D, "ShiftedAckley", g, "outcome-holm-perD-shifted", o,
                    "computation: per-D Holm outcome of ShiftedAckley",
                    "single shifted function: an outcome, not a count")
            add(f"{RD}-{g}-wtl", rg, D, None, g, "wtl-holm-perD-group", cg,
                "computation: per-D Holm outcomes (m = 14) tallied within the group; no re-correction",
                {"shifted": "1 function", "off-centre": "Rosenbrock, DixonPrice",
                 "origin-centred": "11 functions centred at 0; wins are weak evidence (rule 2)"}[g])

        # ---- per-D Friedman from per-function mean error (snap < 1e-8 to 0, ties averaged)
        a = np.array([snap(t["per"][TARGET]["mean"]) for t in ftab])
        b = np.array([snap(t["per"][BASE]["mean"]) for t in ftab])
        tie = a == b
        rk_t = np.where(tie, 1.5, np.where(a < b, 1.0, 2.0))
        fr_t, fr_b = float(rk_t.mean()), float((3 - rk_t).mean())
        nb, nw, nt = int((~tie & (a < b)).sum()), int((~tie & (a > b)).sum()), int(tie.sum())
        add(f"{RD}-friedman", rg, D, None, "all", "friedman-mean-rank-perD", {TARGET: fr_t, BASE: fr_b},
            f"computation: ranks of {fname}/Detailed Metrics/Err_Mean per function, D = {D}",
            "errors < 1e-8 set to 0; ties averaged (rank 1.5); 14 functions; k = 2 algorithms")
        add(f"{RD}-mean-better-worse-tied", rg, D, None, "all", "n-functions-lower-mean-error",
            {"GWO_LN_lower": nb, "GWO_lower": nw, "tied": nt}, "computation (same snapped means)",
            "descriptive count of mean-error comparisons, not a significance test")
        n_nt = nb + nw
        sp_ = binomtest(nb, n_nt, 0.5).pvalue if n_nt > 0 else 1.0
        add(f"{RD}-friedman-signtest-p", rg, D, None, "all", "friedman-k2-exact-sign-test-p", float(sp_),
            "computation: exact two-sided binomial test on untied functions",
            "with k = 2 the Friedman test reduces to a sign test over functions; low power at n <= 14")
        summary_rows.append(dict(rg=rg, D=D, holm=c_D, pooled=c_pool, raw=c_raw, diff=diff, nodiv=c_nodiv,
                                 grp=grp_counts, shifted=w_d.loc[w_d.func == "ShiftedAckley", "out_holm_D"].iloc[0],
                                 fr=(fr_t, fr_b), mb=(nb, nw, nt), signp=float(sp_),
                                 ndiv=sum(t["div"] for t in ftab), r5=c_r5, ch5=ch5, clean=c_clean,
                                 nsus=[t["func"] for t in ftab if t["suspect"]], nq=c_nq, frq=(frq_t, frq_b),
                                 ra=c_a, ram=c_am, ndis=len(dis), dz14=dz14, dz13=dz13,
                                 aq=c_aq, sh_aq=sh_aq, grp_aq=grp_aq, sgn=sgn_p,
                                 p5=c_p5, pns=c_pns, pmed=c_pmed, floor_lab=floor_lab,
                                 fsg=fsg))

# ---------------------------------------------------------------- cross-regime
def verdict(c):
    if c["+"] > c["-"]:
        return "favours GWO_LN"
    if c["-"] > c["+"]:
        return "favours GWO"
    return "balanced"


cells = {}
for s in summary_rows:
    v = verdict(s["holm"])
    cells[f"{s['rg']}/D{s['D']}"] = {"wtl": s["holm"], "verdict": v, "shifted": s["shifted"],
                                    "friedman_GWO_LN": s["fr"][0]}
add("X-cell-verdicts", None, None, None, "all", "cross-regime-cell-verdicts", cells,
    "computation from R*-D*-holm-wtl and R*-D*-shifted-outcome",
    "verdict = sign of (#+ minus #-) under per-D Holm; 'balanced' when equal")
add("X-shifted-matrix", None, None, "ShiftedAckley", "shifted", "shifted-outcome-matrix",
    {f"{s['rg']}/D{s['D']}": s["shifted"] for s in summary_rows}, "computation from R*-D*-shifted-outcome")
for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    tally = {k: sum(s["holm"][k] for s in rows) for k in "+=-"}
    add(f"R{rg}-tally-over-D", rg, None, None, "all", "wtl-holm-perD-summed-over-D", tally,
        "computation: sum of the 7 per-D Holm tallies",
        "a tally of per-D results (each D corrected separately), not a pooled test")
    vs = {k: sum(1 for s in rows if verdict(s["holm"]) == k) for k in ["favours GWO_LN", "favours GWO", "balanced"]}
    add(f"R{rg}-dims-verdict-count", rg, None, None, "all", "n-dims-by-verdict", vs, "computation")
    sh = {k: sum(1 for s in rows if s["shifted"] == k) for k in "+=-"}
    add(f"R{rg}-shifted-over-D", rg, None, "ShiftedAckley", "shifted", "shifted-outcomes-over-7-D", sh,
        "computation from R*-D*-shifted-outcome")
    add(f"R{rg}-nfe", rg, None, None, "all", "nfe-budget", regime_info[rg]["nfe"], "computation: (E+1) x N",
        "budgets differ across regimes: 50,010 to 55,000 NFE")
add("X-nfe-budgets", None, None, None, "all", "nfe-budget-by-regime",
    {rg: regime_info[rg]["nfe"] for rg in regime_info}, "computation: (E+1) x N",
    "the regimes are not iso-budget: 10x5000 gets 55,000 NFE, 9.98% more than 5000x10 (50,010)")
anomalies.append(dict(id="X-nfe-budgets", regime=None, kind="budget-mismatch",
                      text="Regimes are not iso-budget: (E+1)*N = 50,010 / 50,050 / 50,100 / 50,500 / 51,000 / 55,000 NFE"))
for D in DIMS:
    rows = [s for s in summary_rows if s["D"] == D]
    add(f"X-D{D}-verdicts", None, D, None, "all", "verdict-by-regime-at-D",
        {s["rg"]: verdict(s["holm"]) for s in rows}, "computation")

# forensic constants
add("X-wilcoxon-pmin-exact", None, None, None, "all", "wilcoxon-pmin-exact-N30", P_MIN_EXACT,
    "computation: 2^-(N-1), N = 30")
add("X-wilcoxon-pmin-asymptotic", None, None, None, "all", "wilcoxon-pmin-normal-cc-N30", P_MIN_ASYMP,
    "computation: 2(1 - Phi(z_max)), z_max = (N(N+1)/4 - 0.5)/sigma_W",
    f"sigma_W = {SIGMA_W:.4f}, z_max = {Z_MAX:.4f}; p below this but >= 2^-29 means the exact test was used")
add("X-wilcoxon-zmax", None, None, None, "all", "wilcoxon-abs-z-max-N30", Z_MAX_NOCC,
    "computation: (N(N+1)/4)/sigma_W, no continuity correction", "any |Z| above this is impossible for N = 30")
add("X-fwer-m14", None, None, None, "all", "fwer-uncorrected-m14", 1 - (1 - ALPHA) ** 14,
    "computation: 1 - 0.95^14", "family-wise error per D without correction")
add("X-fwer-m98", None, None, None, "all", "fwer-uncorrected-m98", 1 - (1 - ALPHA) ** 98,
    "computation: 1 - 0.95^98")
add("X-not-computable", None, None, None, "all", "not-computable",
    ["Vargha-Delaney A12 (needs per-run errors)", "re-running Wilcoxon or any run-level test",
     "run-level Friedman / Nemenyi / CD diagrams (CD also degenerate with k = 2)",
     "confirmation that runs were seed-paired (the signed-rank test assumes pairing)",
     "boxplots of final error (need per-run data)", "valid effect sizes for rows with |r| > 1"],
    "workbooks hold aggregates only", "rule 6: per-run raw errors were not logged")

_w = lambda c: f"{c['+']}/{c['=']}/{c['-']}"
sym_ = {"favours GWO_LN": "GWO_LN", "favours GWO": "GWO", "balanced": "tie"}
_sh = {k: sum(1 for s in summary_rows if s["sh_aq"] == k) for k in "+=-"}
_split = {}
for lab, cond in (("N<=500", lambda n: n <= 500), ("N>=1000", lambda n: n >= 1000)):
    for D_ in (300, 500):
        sel = [s for s in summary_rows if s["D"] == D_ and cond(regime_info[s["rg"]]["N"])]
        _split[f"{lab}/D{D_}"] = {"cells": [s["rg"] for s in sel],
                                  **{k: sum(1 for s in sel if s["sh_aq"] == k) for k in "+=-"}}
add("X-shifted-summary", None, None, "ShiftedAckley", "shifted", "shifted-outcome-counts-primary",
    {"all_42_cells": _sh, "split_D300_D500_by_pop": _split,
     "matrix": {f"{s['rg']}/D{s['D']}": s["sh_aq"] for s in summary_rows}},
    "computation from R*-D*-shifted-outcome-primary (rule A, Quartic excluded, Holm m = 13)",
    "counts of regime x D cells, GWO_LN side; ShiftedAckley never reaches 100% success, so rule A "
    "and the m = 13 Holm can differ from X-shifted-matrix (m = 14) only through Holm")
for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    for key, nm in (("p5", "primary-rule5"), ("pns", "primary-nosuspect"), ("pmed", "primary-median")):
        add(f"R{rg}-tally-over-D-{nm}", rg, None, None, "all", f"wtl-summed-over-D-{nm}",
            {k: sum(s[key][k] for s in rows) for k in "+=-"}, "computation: sum of the 7 per-D tallies",
            "a tally of per-D results, not a pooled test")
    add(f"R{rg}-tally-over-D-primary", rg, None, None, "all", "wtl-summed-over-D-primary",
        {k: sum(s["aq"][k] for s in rows) for k in "+=-"}, "computation: sum of the 7 per-D primary tallies",
        "a tally of per-D results, not a pooled test")
for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    for key, nm in (("nq", "noquartic"), ("ra", "rule-a")):
        add(f"R{rg}-tally-over-D-{nm}", rg, None, None, "all", f"wtl-summed-over-D-{nm}",
            {k: sum(s[key][k] for s in rows) for k in "+=-"}, "computation: sum of the 7 per-D tallies",
            "a tally of per-D results, not a pooled test")

# ---------------------------------------------------------------- schedule exposure
SCHED = {}
for E_ in (5000, 1000, 500, 100, 50, 10):
    e_ = np.arange(1, E_ + 1, dtype=float)
    a_ln = 2.0 * (1.0 - (e_ / E_) ** np.log(np.maximum(e_, 2.0)))
    a_lin = 2.0 * (1.0 - e_ / E_)
    SCHED[E_] = {}
    for nm, arr in (("gwoln", a_ln), ("gwo", a_lin)):
        for thr, tag in ((1.0, "lt1"), (0.5, "lt0.5"), (0.1, "lt0.1")):
            n_ = int((arr < thr).sum())
            SCHED[E_][(nm, tag)] = (n_, n_ / E_)
            add(f"X-schedule-E{E_}-{nm}-a-{tag}", None, None, None, "all", f"schedule-{nm}-iterations-a<{thr:g}",
                {"count": n_, "fraction": n_ / E_, "E": E_},
                "computation: " + ("a(e) = 2(1 - (e/E)^ln(max(e,2)))" if nm == "gwoln" else "a(e) = 2(1 - e/E)")
                + ", e = 1..E (1-based, as in suitelab gwoln.py), strict inequality, float64",
                "GWO_LN schedule per src/suitelab/algorithms/gwoln.py" if nm == "gwoln" else "canonical linear GWO")

# ---------------------------------------------------------------- referee Tier A analyses (2026-12-07)
def _label(t, adj):
    if t["both100"] or adj >= ALPHA:
        return "="
    x_, y_ = snap(t["per"][TARGET]["mean"]), snap(t["per"][BASE]["mean"])
    return "=" if x_ == y_ else ("+" if x_ < y_ else "-")


def _wtl(labels):
    labels = list(labels)
    return {k: labels.count(k) for k in "+=-"}


def _bh(pvals):
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p, kind="mergesort")
    q = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    adj = np.empty(len(p))
    adj[order] = np.minimum(q, 1.0)
    return adj


def _xstar_rms(fn, D):
    if fn == "ShiftedAckley":
        return 10.0
    if fn == "Rosenbrock":
        return 1.0
    i = np.arange(1, D + 1, dtype=float)  # DixonPrice: x_i* = 2^-((2^i - 2) / 2^i)
    x = 2.0 ** (-(1.0 - 2.0 ** (1.0 - i)))
    return float(np.sqrt(np.mean(x ** 2)))


# (a) distance of the end points to x*, next to the distance from the origin to x*
for (rg, D), ft in fun_tables.items():
    for t in ft:
        fn = t["func"]
        if fn not in ("ShiftedAckley", "Rosenbrock", "DixonPrice"):
            continue
        for alg in ALGS:
            add(f"R{rg}-D{D}-{fn}-{alg}-x-err-mean", rg, D, fn, t["grp"], f"x-err-mean:{alg}", t["per"][alg]["xerr"],
                "Detailed Metrics/X_Err_Mean", "mean over 30 runs of ||x_best - x*||_2 / sqrt(D)")
        add(f"X-xstar-rms-{fn}-D{D}", None, D, fn, t["grp"], "rms-distance-origin-to-xstar", _xstar_rms(fn, D),
            "computation: ||x*||_2 / sqrt(D)", "the x-err-mean a point at the origin would have") \
            if rg == "5000x10" else None

# (b) 12-function count: primary rule without Quartic and XinSheYang01, Holm m = 12 within D
tally12 = {}
for (rg, D), ft in fun_tables.items():
    f12 = [t for t in ft if t["func"] not in ("Quartic", "XinSheYang01")]
    c = _wtl(_label(t, a) for t, a in zip(f12, holm([t["p"] for t in f12])))
    add(f"R{rg}-D{D}-primary-noxsy", rg, D, None, "all", "wtl-primary-12-functions", c,
        "computation: primary rule without Quartic and XinSheYang01, Holm within D, m = 12")
    for k in "+=-":
        tally12.setdefault(rg, {"+": 0, "=": 0, "-": 0})[k] += c[k]
for rg, c in tally12.items():
    add(f"R{rg}-tally-over-D-primary-noxsy", rg, None, None, "all", "wtl-summed-over-D-12-functions", c,
        "computation: sum of the 7 per-D tallies", "a tally of per-D results, not a pooled test")

# (c) global correction: one family over every primary test that the tie rule does not already settle
fam = [(rg, t) for (rg, D), ft in fun_tables.items() for t in ft if t["func"] != "Quartic" and not t["both100"]]
add("X-global-family-size", None, None, None, "all", "global-family-size", len(fam),
    "computation: 13 functions x 7 D x 6 regimes, minus cells with 100% success for both algorithms")
for nm, adj in (("holm", holm([t["p"] for _, t in fam])), ("bh", _bh([t["p"] for _, t in fam]))):
    labels = [(rg, t["func"], _label(t, a)) for (rg, t), a in zip(fam, adj)]
    for rg in regime_info:
        c = _wtl(o for r_, _, o in labels if r_ == rg)
        c["="] += 13 * 7 - sum(c.values())
        add(f"R{rg}-tally-over-D-primary-global-{nm}", rg, None, None, "all", f"wtl-summed-over-D-global-{nm}", c,
            f"computation: primary rule with {nm.upper()} over the single global family (X-global-family-size)",
            "sensitivity analysis")
    sh = _wtl(o for _, fn, o in labels if fn == "ShiftedAckley")
    add(f"X-shifted-global-{nm}", None, None, "ShiftedAckley", "shifted", f"wtl-shifted-global-{nm}", sh,
        "computation: ShiftedAckley labels under the global correction; '=' includes any cell not in the family")

# ---------------------------------------------------------------- write JSON
out_json = HERE / "claims_ledger.json"
with open(out_json, "w", encoding="utf-8") as fh:
    json.dump(records, fh, indent=1, ensure_ascii=False, allow_nan=False)
    fh.write("\n")

# ---------------------------------------------------------------- write digest
L = []
P = L.append
P("# Claims ledger: summary digest")
P("")
P("Generated by `compute_ledger.py` from the six `tables/cec_50k_dims_<E>-<N>.xlsx` workbooks. "
  "Every number here has a record in `claims_ledger.json`; cite the id shown in brackets. "
  "Outcomes are from GWO_LN's side (+ better, − worse, = no significant difference), Wilcoxon signed-rank, "
  "N = 30, α = 0.05. The primary count uses Holm within each dimension over 13 functions (m = 13); "
  "`-holm-wtl` (m = 14) is a sensitivity check. Errors below 1e-8 count as 0.")
P("")
P("Function groups: shifted = ShiftedAckley (1); off-centre = Rosenbrock, DixonPrice (2); "
  "origin-centred = the other 11 (wins there are weak evidence, rule 2).")
P("")
P("## Budgets and settings")
P("")
P("| Regime (E×N) | NFE = (E+1)·N | Trials | Seed base | tol | Mean_NFE matches |")
P("|---|---|---|---|---|---|")
for rg, ri in regime_info.items():
    P(f"| {rg} | {ri['nfe']:,} | {ri['info'].get('trials')} | {ri['info'].get('seed-base')} | "
      f"{ri['info'].get('tol')} | yes [R{rg}-GWO_LN-mean-nfe] |")
P("")
P("The regimes are not iso-budget: 10×5000 spends 55,000 NFE, about 10% more than 5000×10 [X-nfe-budgets].")
P("")

for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    tally = {k: sum(s["holm"][k] for s in rows) for k in "+=-"}
    tally_p = {k: sum(s["aq"][k] for s in rows) for k in "+=-"}
    P(f"## Regime {rg} ({regime_info[rg]['nfe']:,} NFE)")
    P("")
    P("Primary values first; the `-holm-wtl` (m = 14) value is in parentheses.")
    P("")
    P("| D | primary +/=/− (`-holm-wtl`) | sign-test p (13) | ShiftedAckley | off-centre +/=/− | "
      "origin-centred (10) +/=/− | Friedman GWO_LN / GWO, n=13 (n=14) | pooled-Holm +/=/− (workbook) | "
      "labels per-D vs pooled differ (m=14) | divergent cells | rule-5 Holm +/=/− | excl. suspect rows +/=/− |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in rows:
        h, pl = s["holm"], s["pooled"]
        g, g0 = s["grp_aq"], s["grp"]
        P(f"| {s['D']} | {_w(s['aq'])} ({_w(h)}) | {fmt(s['sgn'])} | {s['sh_aq']} ({s['shifted']}) | "
          f"{_w(g['off-centre'])} ({_w(g0['off-centre'])}) | {_w(g['origin-centred'])} ({_w(g0['origin-centred'])}) | "
          f"{s['frq'][0]:.3f} / {s['frq'][1]:.3f} ({s['fr'][0]:.3f} / {s['fr'][1]:.3f}) | "
          f"{pl['+']}/{pl['=']}/{pl['-']} | {', '.join(s['diff']) or '—'} | {s['ndiv']} | "
          f"{s['r5']['+']}/{s['r5']['=']}/{s['r5']['-']}{' *' if s['ch5'] else ''} | "
          f"{s['clean']['+']}/{s['clean']['=']}/{s['clean']['-']} |")
    P("")
    P(f"Ids: primary `R{rg}-D<D>-holm-wtl-rule-a-noquartic`, `-sign-test-noquartic`, `-shifted-outcome-primary`, "
      f"`-<group>-wtl-primary`, `-friedman-floored-noquartic`; sensitivity `-holm-wtl`, `-shifted-outcome`, "
      f"`-<group>-wtl`, `-friedman`, `-holm-pooled-wtl`, `-holm-diff-labels`. Tally over the 7 D (each D "
      f"corrected separately): primary +{tally_p['+']} / ={tally_p['=']} / −{tally_p['-']} "
      f"[R{rg}-tally-over-D-primary]; `-holm-wtl` +{tally['+']} / ={tally['=']} / −{tally['-']} [R{rg}-tally-over-D].")
    P("")

P("Rule-5 column: each p replaced by max(p, smallest p attainable once errors < 1e-8 are set to 0, from the "
  "success rates), then Holm (m = 14). Its '=' entries are certain under rule 5 and its +/− counts are upper "
  "bounds. `*` marks a change from the main count [R<rg>-D<D>-holm-wtl-rule5]. The last column drops rows with impossible "
  "Z/r or a rule-5 p-floor violation [R<rg>-D<D>-holm-wtl-nosuspect]. The main count follows the task spec "
  "(raw p_Value).")
P("")
P("## Which count is primary")
P("")
P("Following section 04, the PRIMARY count is `-holm-wtl-rule-a-noquartic`: 13 functions per D (Quartic excluded), "
  "Holm within D with m = 13 on the stored two-sided paired Wilcoxon p_Value, '=' when both algorithms solve all "
  "30 runs at 1e-8 or the Holm p is ≥ 0.05, otherwise the direction of the snapped mean error. Primary Friedman "
  "ranks are `-friedman-floored-noquartic` (means floored at 1e-8, n = 13, ties averaged) and the primary "
  "across-function test is `-derrac-wilcoxon-noquartic`. `-holm-wtl` (m = 14, direction from the workbook Outcome) "
  "is now the sensitivity check, alongside the other variants below; the regime sections above and the "
  "cross-regime table show it in parentheses.")
P("")
P("### Primary results")
P("")
P("| Regime | D | primary +/=/− (m=13) | ShiftedAckley | off-centre | origin-centred (10) | Friedman LN/GWO (n=13) | "
  "Friedman sign test on means p (LN lower/GWO lower) | Derrac p (13) | sensitivity `-holm-wtl` (m=14) |")
P("|---|---|---|---|---|---|---|---|---|---|")
for s in summary_rows:
    g = s["grp_aq"]
    P(f"| {s['rg']} | {s['D']} | {_w(s['aq'])} | {s['sh_aq']} | {_w(g['off-centre'])} | {_w(g['origin-centred'])} | "
      f"{s['frq'][0]:.3f} / {s['frq'][1]:.3f} | {fmt(s['fsg']['p'])} ({s['fsg']['GWO_LN_lower_mean']}/"
      f"{s['fsg']['GWO_lower_mean']}) | {fmt(s['dz13']['p'])} (n={s['dz13']['n_nonzero']}) | {_w(s['holm'])} |")
P("")
for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    P(f"- {rg}: primary tally over 7 D +{sum(s['aq']['+'] for s in rows)} / ={sum(s['aq']['='] for s in rows)} / "
      f"−{sum(s['aq']['-'] for s in rows)} [R{rg}-tally-over-D-primary]")
P("")
P(f"ShiftedAckley over all 42 cells (primary): +{_sh['+']} / ={_sh['=']} / −{_sh['-']} [X-shifted-summary]. "
  "At D300/D500: " + "; ".join(f"{k}: +{v['+']}/={v['=']}/−{v['-']}" for k, v in _split.items()) + ".")
P("")
P("`-friedman-signtest-noquartic` is the exact two-sided sign test on the 13 per-function mean comparisons "
  "(means floored at 1e-8, ties dropped), the k = 2 reduction of the Friedman test; `-sign-test-noquartic` "
  "(per-regime tables) is the sign test on the primary Holm labels.")
P("")
P("The workbooks hold no greedy-acceptance or replacement-rate column, per iteration or aggregate. The nearest "
  "fields are Detailed Metrics `Stagnation_Epochs` (epochs without improvement of the best) and "
  "Exploration_%/Exploitation_% (diversity-based), neither of which measures acceptance.")
P("")
P("X_Err_Mean (Quartic surrogate, `-x-err-mean`) is the mean over runs of ||x_best − x*||₂ / √D, i.e. normalised "
  "by √D (suitelab benchmarking/metrics.py, commits 5856e8e and 0514e05 bracketing the workbook timestamps).")
P("")
P("### Robustness of the primary count (stats review M4)")
P("")
P("`-primary-rule5`: primary labels whose raw p is below the rule-5 attainable floor become '=' (no re-run of Holm). "
  "`-primary-nosuspect`: primary count without rows having impossible Z/r or a floor violation (fewer than 13 "
  "functions in some cells). `-primary-median`: primary rule with the direction from the snapped median "
  "(no Quartic; `-holm-wtl-rule-a-median` keeps Quartic).")
P("")
P("| Regime | D | primary | primary-rule5 | primary-nosuspect | primary-median | primary labels below floor |")
P("|---|---|---|---|---|---|---|")
for s in summary_rows:
    P(f"| {s['rg']} | {s['D']} | {_w(s['aq'])} | {_w(s['p5'])} | {_w(s['pns'])} | {_w(s['pmed'])} | "
      f"{', '.join(f + ' (' + o + ')' for f, o in s['floor_lab']) if s['floor_lab'] else '—'} |")
P("")
for rg in regime_info:
    rows = [s for s in summary_rows if s["rg"] == rg]
    P(f"- {rg} tallies over 7 D: primary {_w({k: sum(s['aq'][k] for s in rows) for k in '+=-'})}; "
      + "; ".join(f"{nm} {_w({k: sum(s[key][k] for s in rows) for k in '+=-'})}"
                  for key, nm in (("p5", "rule5"), ("pns", "nosuspect"), ("pmed", "median")))
      + f" [R{rg}-tally-over-D-primary-*]")
P("")
_nfl = sum(len(s["floor_lab"]) for s in summary_rows)
P(f"Primary +/− labels below the attainable floor: {_nfl} [R<rg>-D<D>-primary-floor-violations].")
P("")
P("Cells whose verdict differs from the primary count:")
P("")
_anyp = False
for s in summary_rows:
    v0 = verdict(s["aq"])
    for nm, key in (("rule5", "p5"), ("nosuspect", "pns"), ("median", "pmed")):
        if verdict(s[key]) != v0:
            _anyp = True
            P(f"- {s['rg']} D{s['D']}: primary {sym_[v0]} ({_w(s['aq'])}); {nm}: {sym_[verdict(s[key])]} ({_w(s[key])})")
if not _anyp:
    P("- none")
P("")
P("### Other variants")
P("")
P("`-holm-wtl-noquartic` drops Quartic (additive "
  "noise: its stored error is the minimum noisy observation, not f − f*) and re-runs Holm with m = 13. "
  "`-holm-wtl-rule-a` is the tie rule fixed after inspecting the workbooks (post hoc, not pre-registered): '=' when both algorithms solve all 30 runs at 1e-8, "
  "otherwise the per-D Holm result with the direction taken from the snapped mean error. `-derrac-wilcoxon` is a "
  "Wilcoxon signed-rank test across the per-function means of one D (k = 2), Derrac-style.")
P("")
P("## Sensitivity: primary vs no-Quartic vs rule A, and the across-function Wilcoxon")
P("")
P("| Regime | D | primary (m=14) | no Quartic (m=13) | rule A (mean) | rule A (median) | mean≠median cells | "
  "Friedman LN/GWO | Friedman LN/GWO no Quartic | Derrac p (14) | Derrac p (13) |")
P("|---|---|---|---|---|---|---|---|---|---|---|")
for s in summary_rows:
    P(f"| {s['rg']} | {s['D']} | {_w(s['holm'])} | {_w(s['nq'])} | {_w(s['ra'])} | {_w(s['ram'])} | {s['ndis']} | "
      f"{s['fr'][0]:.3f} / {s['fr'][1]:.3f} | {s['frq'][0]:.3f} / {s['frq'][1]:.3f} | "
      f"{fmt(s['dz14']['p'])} (n={s['dz14']['n_nonzero']}) | {fmt(s['dz13']['p'])} (n={s['dz13']['n_nonzero']}) |")
P("")
P("Ids: `R<rg>-D<D>-holm-wtl-noquartic`, `-friedman-noquartic`, `-holm-wtl-rule-a`, `-holm-wtl-rule-a-median`, "
  "`-rule-a-mean-vs-median-disagree`, `-friedman-floor1e-8` (identical to `-friedman`: flooring at 1e-8 and "
  "snapping to 0 give the same ties), `-derrac-wilcoxon`, `-derrac-wilcoxon-noquartic`. Quartic's noise-free "
  "surrogate is `R<rg>-D<D>-Quartic-<alg>-x-err-mean` (X_Err_Mean). The Derrac test mixes error scales across "
  "functions, and n ≤ 14 gives it low power.")
P("")
P("Cells whose verdict (sign of #+ − #−) differs from `-holm-wtl` (m = 14):")
P("")
_any = False
for s in summary_rows:
    v0 = verdict(s["holm"])
    for name, c in (("PRIMARY rule A no Quartic", s["aq"]), ("no Quartic", s["nq"]), ("rule A", s["ra"]), ("rule A median", s["ram"]), ("rule-5 bound", s["r5"])):
        if verdict(c) != v0:
            _any = True
            P(f"- {s['rg']} D{s['D']}: -holm-wtl {sym_[v0]} ({_w(s['holm'])}); {name}: {sym_[verdict(c)]} ({_w(c)})")
if not _any:
    P("- none")
P("")
P("## Cross-regime view (primary verdict, `-holm-wtl` verdict in parentheses when different; GWO_LN = more wins than losses)")
P("")
P("| Regime | " + " | ".join(f"D{D}" for D in DIMS) + " |")
P("|---|" + "---|" * len(DIMS))
sym = {"favours GWO_LN": "GWO_LN", "favours GWO": "GWO", "balanced": "tie"}


def _cell(s_):
    c, c0 = s_["aq"], s_["holm"]
    txt = f"{sym[verdict(c)]} {_w(c)}"
    txt += f" ({_w(c0)})" if verdict(c0) == verdict(c) else f" ({sym[verdict(c0)]} {_w(c0)})"
    return txt


for rg in regime_info:
    rows = {s["D"]: s for s in summary_rows if s["rg"] == rg}
    P(f"| {rg} | " + " | ".join(_cell(rows[D]) for D in DIMS) + " |")
P("")
P("ShiftedAckley outcome, primary (`-holm-wtl` in parentheses when different) [X-shifted-summary, X-shifted-matrix]:")
P("")
P("| Regime | " + " | ".join(f"D{D}" for D in DIMS) + " |")
P("|---|" + "---|" * len(DIMS))
for rg in regime_info:
    rows = {s["D"]: s for s in summary_rows if s["rg"] == rg}
    P(f"| {rg} | " + " | ".join(rows[D]["sh_aq"] + ("" if rows[D]["sh_aq"] == rows[D]["shifted"]
                                                       else f" ({rows[D]['shifted']})") for D in DIMS) + " |")
P("")

P("## ShiftedAckley detail (mean / median error, success rate)")
P("")
P("Ids: `R<rg>-D<D>-ShiftedAckley-<GWO_LN|GWO>-mean-err-cec`, `-median-err-cec`, `-success-rate`, `-p`, "
  "`-p-holm-D`, `-outcome`.")
P("")
P("| Regime | D | GWO_LN mean | GWO mean | GWO_LN median | GWO median | SR% LN / GWO | p | Holm-D p | outcome |")
P("|---|---|---|---|---|---|---|---|---|---|")
for rg in regime_info:
    for D in DIMS:
        t = [x for x in fun_tables[(rg, D)] if x["func"] == "ShiftedAckley"][0]
        a, b = t["per"][TARGET], t["per"][BASE]
        P(f"| {rg} | {D} | {fmt(a['mean'])} | {fmt(b['mean'])} | {fmt(a['median'])} | {fmt(b['median'])} | "
          f"{a['sr']:.1f} / {b['sr']:.1f} | {fmt(t['p'])} | {fmt(t['ph'])} | {t['out']} |")
P("")

P("## Anomalies")
P("")
kinds = [
    ("impossible-effect-or-z", "Impossible or inconsistent Wilcoxon Z / effect size (|r| > 1, |Z| > "
     f"{Z_MAX_NOCC:.2f}, or a positive Z, which in these files is inconsistent with the reported p). The p-values "
     "of these rows are suspect too where the row also fails the rule-5 p-floor check below; never quote Z or r."),
    ("rule5-floor", "Rule-5 p-floor violations: the reported p is below the smallest p attainable once errors "
     "< 1e-8 are set to 0 (from the success rates). These outcomes rest on sub-tolerance differences or on "
     "inconsistent statistics; do not use them as evidence."),
    ("divergent", f"Divergent cells (either algorithm: Err_Mean > {DIVERGE_MEAN:g} with mean/median > "
     f"{DIVERGE_RATIO:g}, or Err_Mean > {DIVERGE_ABS:g}, or infinite std). A +/− here only says which algorithm "
     "diverges less. Large but stable errors (Rosenbrock, DixonPrice, ChungReynolds at high D in the short-epoch "
     "regimes, mean ≈ median) are non-convergence within budget, not divergence, and are not listed."),
    ("friedman-not-reproducible", "Workbook pooled Friedman ranks that do not reproduce from stored "
     "aggregates (they are pooled over D anyway and must not be quoted)."),
    ("cross-sheet-mean", "Summary Comparison mean vs Detailed Metrics Err_Mean (Summary is not snapped at 1e-8)."),
    ("mark-mismatch", "Summary Comparison (+)/(−) marks disagreeing with Wilcoxon Outcome."),
    ("nfe-mismatch", "Mean_NFE not equal to (E+1)·N."),
    ("nan-feasibility", "NaN feasibility."),
    ("suite-absent", "Suites named in Benchmark Info but absent from the data."),
    ("budget-mismatch", "Budget mismatch across regimes."),
]
for k, title in kinds:
    items = [a for a in anomalies if a["kind"] == k]
    P(f"### {title}")
    P("")
    if not items:
        P("None found." + (" Summary means agree with Detailed Err_Mean within 0.1% in all 1,176 rows; "
                           "neither sheet is snapped at 1e-8, so apply rule 5 via the `-cec` records."
                           if k == "cross-sheet-mean" else ""))
    elif k in ("nan-feasibility", "suite-absent"):
        P(f"All 6 regimes: {items[0]['text']}. [R<regime>-anom-{'feas-nan' if k == 'nan-feasibility' else 'suites-absent'}]")
    elif k == "cross-sheet-mean":
        dis = [a for a in items if "DISAGREE" in a["text"]]  # noqa
        P(f"{len(items)} (problem, algorithm) rows differ by more than 0.1%; "
          f"{len(items) - len(dis)} of them are below tol in both sheets (equal after rule 5); "
          f"{len(dis)} disagree above tol.")
        for a in dis:
            P(f"- {a['regime']}: {a['text']} [{a['id']}]")
    else:
        for a in items:
            P(f"- {a['regime'] or 'all'}: {a['text']} [{a['id']}]")
    P("")
P("### Other reading caveats")
P("")
P("- Detailed Metrics `Err_Std` is numeric except for 8 cells stored as the text `∞` (overflow; all "
  "XinSheYang01 at D = 500, in 5 of the 6 regimes). The ledger stores them as "
  "\"inf\". ERT is `∞` wherever no run reached the target; it is not used. pandas may display tiny stds as "
  "0.0; the stored values are full precision.")
P("- The workbook's own Holm is pooled over 98 tests (m = 98); it reproduces exactly "
  "[R<regime>-pooled-holm-reproduces] but violates rule 1. Use the per-D (m = 14) records.")
P("- `p = 2^-29 ≈ 1.863e-9` repeats many times. It is the exact-test floor for N = 30 (all 30 paired "
  "differences of one sign), so this is a passed check, not an anomaly. No p is below the floor "
  "[R<regime>-p-below-floor-count].")
P("- The Summary Comparison marks `(+)`/`(−)` on the GWO column equal the GWO_LN-side Outcome in every row "
  "(they are not from GWO's side).")
P("- XinSheYang01 in the installed opfunu is f(x) = Σ ε_i |x_i|^i with ε_i ~ U[0, 1] redrawn at every "
  "evaluation (a noisy objective; default bounds [−5, 5], bounds used by suitelab not verified here). Its error "
  "scale grows steeply with D, so its means at D ≥ 300 "
  "(D ≥ 80 in 10×5000) reach 1e+14 to 1e+210 and are dominated by a few runs.")
P("")
P("## Schedule exposure: iterations with a below a threshold")
P("")
P("a(e) for e = 1..E (1-based). GWO_LN: a = 2(1 − (e/E)^ln(max(e,2))); GWO: a = 2(1 − e/E). Count (fraction of E). "
  "Ids `X-schedule-E<E>-<gwoln|gwo>-a-<lt1|lt0.5|lt0.1>`.")
P("")
P("| E | GWO_LN a<1 | GWO a<1 | GWO_LN a<0.5 | GWO a<0.5 | GWO_LN a<0.1 | GWO a<0.1 |")
P("|---|---|---|---|---|---|---|")
for E_, d_ in SCHED.items():
    P(f"| {E_} | " + " | ".join(f"{d_[(nm, tag)][0]} ({d_[(nm, tag)][1]:.4f})"
                              for tag in ("lt1", "lt0.5", "lt0.1") for nm in ("gwoln", "gwo")) + " |")
P("")
P("## What the data cannot support")
P("")
P("- Vargha–Delaney A12: needs the 30 per-run errors, which were not stored (rule 6).")
P("- Re-running Wilcoxon, run-level Friedman, Nemenyi post-hoc and CD diagrams (CD is also degenerate with "
  "k = 2). The per-D Friedman ranks in this ledger are computed from per-function mean errors only.")
P("- Boxplots of final error, and any check that runs were seed-paired (the signed-rank test assumes it).")
P("- Valid effect sizes for the rows flagged above (|r| > 1 or impossible Z).")
P("- Any claim about CEC 2017/2022, Enoppy, or SOTA comparators: none was run.")
P("- Any claim of uniform superiority: the verdict changes with regime and D (cross-regime table).")
P("")
P("## Referee Tier A analyses (2026-12-07)")
P("")
P("- `R<rg>-D<D>-primary-noxsy`, `R<rg>-tally-over-D-primary-noxsy`: 12 functions (no Quartic, no XinSheYang01).")
P("- `R<rg>-tally-over-D-primary-global-{holm,bh}`, `X-shifted-global-{holm,bh}`, `X-global-family-size`: one correction over all unsettled tests.")
P("- `R<rg>-D<D>-<func>-<alg>-x-err-mean` for ShiftedAckley, Rosenbrock, DixonPrice, Quartic; `X-xstar-rms-<func>-D<D>`: origin-to-optimum distance.")
P("")
(HERE / "ledger_summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print(f"wrote {len(records)} records to {out_json}")
print(f"anomalies: {len(anomalies)}")
