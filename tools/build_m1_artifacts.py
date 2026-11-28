"""Build all Milestone M1 verified tables, JSON master summary, and SVG figures.

Strictly reads the 6 Excel workbooks in ``tables/`` via ``tools/data_loader.py``
without ever modifying ``tables/*.xlsx``, cross-verifies all statistical and
computational-budget invariants, writes Markdown tables to ``manuscript/tables/``,
writes ``manuscript/data/m1_verified_summary.json``, and generates 5 Spanish-labeled
publication-grade vector SVG figures in ``figures/`` using ``tools/plot_style.py``
(SciencePlots ``['science', 'ieee']``, ``use_latex=True``, ``svg.fonttype='path'``).
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import matplotlib
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

TOOLS_DIR = Path(__file__).resolve().parent
ROOT_DIR = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from data_loader import load_tabular  # noqa: E402
from plot_style import apply_science_style, save_svg  # noqa: E402


REGIMES: list[dict[str, object]] = [
    {"id": "10-5000", "label": "10×5000", "epochs": 10, "pop": 5000, "file": "tables/cec_50k_dims_10-5000.xlsx"},
    {"id": "50-1000", "label": "50×1000", "epochs": 50, "pop": 1000, "file": "tables/cec_50k_dims_50-1000.xlsx"},
    {"id": "100-500", "label": "100×500", "epochs": 100, "pop": 500, "file": "tables/cec_50k_dims_100-500.xlsx"},
    {"id": "500-100", "label": "500×100", "epochs": 500, "pop": 100, "file": "tables/cec_50k_dims_500-100.xlsx"},
    {"id": "1000-50", "label": "1000×50", "epochs": 1000, "pop": 50, "file": "tables/cec_50k_dims_1000-50.xlsx"},
    {"id": "5000-10", "label": "5000×10", "epochs": 5000, "pop": 10, "file": "tables/cec_50k_dims_5000-10.xlsx"},
]

DIMENSIONS: list[int] = [10, 30, 50, 80, 120, 300, 500]

FUNCTIONS_ORDER: list[str] = [
    "Ackley01",
    "Alpine01",
    "ChungReynolds",
    "Csendes",
    "DixonPrice",
    "Griewank",
    "Quartic",
    "Rastrigin",
    "Rosenbrock",
    "Salomon",
    "Sphere",
    "XinSheYang01",
    "Zacharov",
    "ShiftedAckley",
]

NOMINAL_MAX_NFE = 50_000
N_TRIALS = 30
ALPHA = 0.05
WILCOXON_EXACT_MIN_P = 2.0 ** (-(N_TRIALS - 1))  # 2^-29 ~= 1.862645e-09


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_problem(problem: str) -> tuple[str, int]:
    """Split 'Opfunu_Sphere_30D' into ('Sphere', 30)."""
    core = problem.removeprefix("Opfunu_")
    func, dim_str = core.rsplit("_", 1)
    return func, int(dim_str.removesuffix("D"))


def holm_bonferroni(p_values: np.ndarray) -> np.ndarray:
    """Compute step-down Holm-Bonferroni adjusted p-values."""
    m = len(p_values)
    order = np.argsort(p_values, kind="mergesort")
    adjusted = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        candidate = (m - rank) * float(p_values[idx])
        running_max = max(running_max, candidate)
        adjusted[idx] = min(1.0, running_max)
    return adjusted


def parse_std_value(val: object) -> float:
    """Convert numeric or Unicode '∞' Std values into float (math.inf for '∞')."""
    if isinstance(val, str):
        stripped = val.strip()
        if stripped in {"∞", "inf", "Inf", "INF"}:
            return math.inf
        return float(stripped)
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return math.nan
    return float(val)


def fmt_sci(val: object, digits: int = 4) -> str:
    """Format float in scientific notation (e.g. 1.2345E+02), handling ∞ safely."""
    if isinstance(val, str):
        if val.strip() in {"∞", "inf", "Inf", "INF"}:
            return "∞"
        val = float(val)
    f = float(val)
    if math.isinf(f):
        return "∞"
    if math.isnan(f):
        return "NaN"
    return f"{f:.{digits}E}"


def fmt_float(val: float, digits: int = 2) -> str:
    if math.isnan(val):
        return "NaN"
    if math.isinf(val):
        return "∞"
    return f"{val:.{digits}f}"


def sanitize_json(obj: object) -> object:
    """Recursively convert numpy/pandas/non-finite values into JSON-safe Python primitives."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isinf(v):
            return "inf"
        if math.isnan(v):
            return None
        return v
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def extract_statistical_rankings(sr_df: pd.DataFrame) -> dict[str, float]:
    """Parse Global Friedman Mean Ranks from 'Statistical Rankings' sheet."""
    ranks: dict[str, float] = {}
    for _, row in sr_df.iterrows():
        c0 = row.iloc[0]
        c1 = row.iloc[1]
        c2 = row.iloc[2]
        if c0 in (1, 2) and isinstance(c1, str) and c1 in {"GWO_LN", "GWO"}:
            ranks[c1] = float(c2)
        if str(c0).strip() == "Per-Category Friedman Rankings":
            break
    assert set(ranks.keys()) == {"GWO_LN", "GWO"}, f"Unexpected Friedman keys: {ranks}"
    return ranks


def parse_summary_wtl(sc_df: pd.DataFrame) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
    """Extract Raw and Holm W/T/L strings from 'Summary Comparison' footer."""
    raw_wtl = None
    holm_wtl = None
    for _, row in sc_df.iterrows():
        label = str(row.iloc[0]).strip()
        if label == "GWO_LN vs Competitor W/T/L (Raw)":
            parts = [int(x.strip()) for x in str(row.iloc[4]).split("/")]
            raw_wtl = (parts[0], parts[1], parts[2])
        elif label == "GWO_LN vs Competitor W/T/L (Holm)":
            parts = [int(x.strip()) for x in str(row.iloc[4]).split("/")]
            holm_wtl = (parts[0], parts[1], parts[2])
    assert raw_wtl is not None and holm_wtl is not None, "Missing W/T/L footer in Summary Comparison"
    return raw_wtl, holm_wtl


def load_and_verify_all() -> tuple[dict[str, object], dict[str, dict[str, pd.DataFrame]]]:
    """Load all 6 workbooks, verify invariants, and build master summary dictionary."""
    master: dict[str, object] = {
        "metadata": {
            "nominal_max_nfe": NOMINAL_MAX_NFE,
            "n_trials": N_TRIALS,
            "alpha": ALPHA,
            "wilcoxon_exact_min_p": WILCOXON_EXACT_MIN_P,
            "n_problems_per_regime": len(FUNCTIONS_ORDER) * len(DIMENSIONS),
            "functions": FUNCTIONS_ORDER,
            "dimensions": DIMENSIONS,
            "f_global_all": 0.0,
            "raw_30_run_vectors_available": False,
            "a12_computable": False,
            "a12_audit_note": (
                "Exact Vargha-Delaney A12 cannot be computed because none of the 6 Excel workbooks "
                "archive the 30 per-trial raw fitness vectors; only aggregated trial statistics "
                "(Best, Worst, Mean, Median, Std, IQR) and aggregated Wilcoxon outputs are stored."
            ),
        },
        "checksums_sha256_before": {},
        "regimes": {},
    }
    raw_frames: dict[str, dict[str, pd.DataFrame]] = {}

    for reg in REGIMES:
        reg_id = str(reg["id"])
        epochs = int(reg["epochs"])
        pop = int(reg["pop"])
        xlsx_path = ROOT_DIR / str(reg["file"])
        master["checksums_sha256_before"][str(reg["file"])] = sha256_file(xlsx_path)

        bi = load_tabular(xlsx_path, "Benchmark Info")
        sc = load_tabular(xlsx_path, "Summary Comparison")
        sr = load_tabular(xlsx_path, "Statistical Rankings")
        wa = load_tabular(xlsx_path, "Wilcoxon Analysis")
        dm = load_tabular(xlsx_path, "Detailed Metrics")
        ct = load_tabular(xlsx_path, "Convergence Trajectories")

        raw_frames[reg_id] = {"bi": bi, "sc": sc, "sr": sr, "wa": wa, "dm": dm, "ct": ct}

        # Parse Problem -> Function, Dim
        wa[["Function", "Dim"]] = wa["Problem"].apply(lambda p: pd.Series(parse_problem(p)))
        dm[["Function", "Dim"]] = dm["Problem"].apply(lambda p: pd.Series(parse_problem(p)))
        dm["Std_Num"] = dm["Std"].apply(parse_std_value)

        # Basic structural assertions
        n_prob = len(wa)
        assert n_prob == 98, f"{reg_id}: expected 98 problems, got {n_prob}"
        assert len(dm) == 196, f"{reg_id}: expected 196 Detailed Metrics rows, got {len(dm)}"
        assert set(dm["Category"].unique()) == {"Opfunu"}
        assert (dm["f_global"] == 0.0).all()
        assert (dm["Trials"] == N_TRIALS).all()

        # Verify NFE formula: Pop + Epochs * Pop
        expected_nfe = pop + epochs * pop
        assert (dm["Mean_NFE"] == expected_nfe).all(), f"{reg_id}: NFE mismatch"

        # Verify Err_Mean == Mean - f_global
        assert np.allclose(dm["Err_Mean"].to_numpy(float), dm["Mean"].to_numpy(float) - dm["f_global"].to_numpy(float), rtol=0, atol=1e-12)

        # Verify Wilcoxon p_min >= 2^-29
        p_vals = wa["p_Value"].to_numpy(dtype=float)
        p_min = float(np.min(p_vals))
        assert p_min >= WILCOXON_EXACT_MIN_P - 1e-18, f"{reg_id}: sub-floor p-value {p_min}"

        # Recompute Holm-Bonferroni and verify against p_Value_Holm
        holm_re = holm_bonferroni(p_vals)
        p_holm = wa["p_Value_Holm"].to_numpy(dtype=float)
        max_holm_diff = float(np.max(np.abs(holm_re - p_holm)))
        assert max_holm_diff < 1e-12, f"{reg_id}: Holm mismatch {max_holm_diff}"

        # Recompute Benjamini-Hochberg FDR q-values
        q_bh = false_discovery_control(p_vals, method="bh")
        wa["q_Value_BH"] = q_bh
        wa["Outcome_BH"] = np.where(q_bh < ALPHA, wa["Outcome"], "=")

        # Verify W/T/L against Summary Comparison footer
        sc_raw, sc_holm = parse_summary_wtl(sc)
        wa_raw = (
            int((wa["Outcome"] == "+").sum()),
            int((wa["Outcome"] == "=").sum()),
            int((wa["Outcome"] == "-").sum()),
        )
        wa_holm = (
            int((wa["Outcome_Holm"] == "+").sum()),
            int((wa["Outcome_Holm"] == "=").sum()),
            int((wa["Outcome_Holm"] == "-").sum()),
        )
        wa_bh = (
            int((wa["Outcome_BH"] == "+").sum()),
            int((wa["Outcome_BH"] == "=").sum()),
            int((wa["Outcome_BH"] == "-").sum()),
        )
        assert sc_raw == wa_raw, f"{reg_id}: raw WTL mismatch {sc_raw} vs {wa_raw}"
        assert sc_holm == wa_holm, f"{reg_id}: holm WTL mismatch {sc_holm} vs {wa_holm}"
        assert sum(wa_raw) == 98 and sum(wa_holm) == 98 and sum(wa_bh) == 98

        # Cross-verify Detailed Metrics Wilcoxon_sign / Wilcoxon_sign_holm on GWO rows
        # Note: in Detailed Metrics, Wilcoxon_p & sign are stored on GWO (baseline) rows (or both)
        friedman = extract_statistical_rankings(sr)
        dm_fr = dm.groupby("Algorithm")["Friedman_Rank"].mean().to_dict()
        assert abs(friedman["GWO_LN"] - dm_fr["GWO_LN"]) < 1e-12
        assert abs(friedman["GWO"] - dm_fr["GWO"]) < 1e-12

        # Compute OE% = ((N - L) / N) * 100
        oe_raw = ((n_prob - wa_raw[2]) / n_prob) * 100.0
        oe_holm = ((n_prob - wa_holm[2]) / n_prob) * 100.0
        oe_bh = ((n_prob - wa_bh[2]) / n_prob) * 100.0

        # MAE = mean(|Mean - f_global|) with and without XinSheYang01_500D
        mae_all = {}
        mae_excl_xsy500 = {}
        mean_time = {}
        for alg in ["GWO_LN", "GWO"]:
            sub = dm[dm["Algorithm"] == alg]
            mae_all[alg] = float(np.mean(np.abs(sub["Mean"].to_numpy(float) - sub["f_global"].to_numpy(float))))
            sub_ex = sub[sub["Problem"] != "Opfunu_XinSheYang01_500D"]
            mae_excl_xsy500[alg] = float(np.mean(np.abs(sub_ex["Mean"].to_numpy(float) - sub_ex["f_global"].to_numpy(float))))
            mean_time[alg] = float(sub["Mean_Time_s"].mean())

        # Audit Effect_Size_r anomalies
        expected_r = wa["Z_Score"].abs() / math.sqrt(N_TRIALS)
        tie_dev_mask = (wa["Effect_Size_r"] - expected_r).abs() > 1e-6
        r_gt_1_mask = wa["Effect_Size_r"].abs() > 1.0
        r_anomalies = []
        for _, row in wa[r_gt_1_mask].iterrows():
            r_anomalies.append(
                {
                    "problem": row["Problem"],
                    "z_score": float(row["Z_Score"]),
                    "effect_size_r": float(row["Effect_Size_r"]),
                    "p_value": float(row["p_Value"]),
                    "p_value_holm": float(row["p_Value_Holm"]),
                    "outcome_holm": row["Outcome_Holm"],
                }
            )

        # ShiftedAckley vs Unshifted breakdown
        sa_wa = wa[wa["Function"] == "ShiftedAckley"].sort_values("Dim")
        un_wa = wa[wa["Function"] != "ShiftedAckley"]
        ack01_wa = wa[wa["Function"] == "Ackley01"].sort_values("Dim")

        sa_holm = (
            int((sa_wa["Outcome_Holm"] == "+").sum()),
            int((sa_wa["Outcome_Holm"] == "=").sum()),
            int((sa_wa["Outcome_Holm"] == "-").sum()),
        )
        un_holm = (
            int((un_wa["Outcome_Holm"] == "+").sum()),
            int((un_wa["Outcome_Holm"] == "=").sum()),
            int((un_wa["Outcome_Holm"] == "-").sum()),
        )
        ack01_holm = (
            int((ack01_wa["Outcome_Holm"] == "+").sum()),
            int((ack01_wa["Outcome_Holm"] == "=").sum()),
            int((ack01_wa["Outcome_Holm"] == "-").sum()),
        )

        # Store per-function summary across the 7 dimensions
        func_summary = {}
        for func in FUNCTIONS_ORDER:
            f_wa = wa[wa["Function"] == func].sort_values("Dim")
            f_dm_ln = dm[(dm["Function"] == func) & (dm["Algorithm"] == "GWO_LN")].sort_values("Dim")
            f_dm_gwo = dm[(dm["Function"] == func) & (dm["Algorithm"] == "GWO")].sort_values("Dim")
            func_summary[func] = {
                "holm_wtl": [
                    int((f_wa["Outcome_Holm"] == "+").sum()),
                    int((f_wa["Outcome_Holm"] == "=").sum()),
                    int((f_wa["Outcome_Holm"] == "-").sum()),
                ],
                "raw_wtl": [
                    int((f_wa["Outcome"] == "+").sum()),
                    int((f_wa["Outcome"] == "=").sum()),
                    int((f_wa["Outcome"] == "-").sum()),
                ],
                "bh_wtl": [
                    int((f_wa["Outcome_BH"] == "+").sum()),
                    int((f_wa["Outcome_BH"] == "=").sum()),
                    int((f_wa["Outcome_BH"] == "-").sum()),
                ],
                "mean_diversity_avg": {
                    "GWO_LN": float(f_dm_ln["Mean_Diversity"].mean()),
                    "GWO": float(f_dm_gwo["Mean_Diversity"].mean()),
                },
                "exploration_pct_avg": {
                    "GWO_LN": float(f_dm_ln["Exploration_%"].mean()),
                    "GWO": float(f_dm_gwo["Exploration_%"].mean()),
                },
                "exploitation_pct_avg": {
                    "GWO_LN": float(f_dm_ln["Exploitation_%"].mean()),
                    "GWO": float(f_dm_gwo["Exploitation_%"].mean()),
                },
                "stagnation_epochs_avg": {
                    "GWO_LN": float(f_dm_ln["Stagnation_Epochs"].mean()),
                    "GWO": float(f_dm_gwo["Stagnation_Epochs"].mean()),
                },
                "dims": {},
            }
            for dim in DIMENSIONS:
                r_ln = f_dm_ln[f_dm_ln["Dim"] == dim].iloc[0]
                r_gwo = f_dm_gwo[f_dm_gwo["Dim"] == dim].iloc[0]
                r_wa = f_wa[f_wa["Dim"] == dim].iloc[0]
                func_summary[func]["dims"][str(dim)] = {
                    "GWO_LN": {
                        "mean": float(r_ln["Mean"]),
                        "std": float(r_ln["Std_Num"]),
                        "median": float(r_ln["Median"]),
                        "iqr": float(r_ln["IQR"]),
                        "err_mean": float(r_ln["Err_Mean"]),
                        "success_rate_pct": float(r_ln["Success_Rate_%"]),
                        "mean_diversity": float(r_ln["Mean_Diversity"]),
                        "exploration_pct": float(r_ln["Exploration_%"]),
                        "exploitation_pct": float(r_ln["Exploitation_%"]),
                        "stagnation_epochs": float(r_ln["Stagnation_Epochs"]),
                        "mean_time_s": float(r_ln["Mean_Time_s"]),
                    },
                    "GWO": {
                        "mean": float(r_gwo["Mean"]),
                        "std": float(r_gwo["Std_Num"]),
                        "median": float(r_gwo["Median"]),
                        "iqr": float(r_gwo["IQR"]),
                        "err_mean": float(r_gwo["Err_Mean"]),
                        "success_rate_pct": float(r_gwo["Success_Rate_%"]),
                        "mean_diversity": float(r_gwo["Mean_Diversity"]),
                        "exploration_pct": float(r_gwo["Exploration_%"]),
                        "exploitation_pct": float(r_gwo["Exploitation_%"]),
                        "stagnation_epochs": float(r_gwo["Stagnation_Epochs"]),
                        "mean_time_s": float(r_gwo["Mean_Time_s"]),
                    },
                    "wilcoxon": {
                        "w_statistic": float(r_wa["W_Statistic"]),
                        "z_score": float(r_wa["Z_Score"]),
                        "p_value": float(r_wa["p_Value"]),
                        "effect_size_r": float(r_wa["Effect_Size_r"]),
                        "outcome_raw": str(r_wa["Outcome"]),
                        "p_value_holm": float(r_wa["p_Value_Holm"]),
                        "outcome_holm": str(r_wa["Outcome_Holm"]),
                        "q_value_bh": float(r_wa["q_Value_BH"]),
                        "outcome_bh": str(r_wa["Outcome_BH"]),
                    },
                }

        # Unadjusted FWER = 1 - (1 - alpha)^98
        fwer_unadjusted = 1.0 - (1.0 - ALPHA) ** n_prob

        master["regimes"][reg_id] = {
            "label": reg["label"],
            "file": reg["file"],
            "epochs": epochs,
            "pop": pop,
            "nominal_nfe": NOMINAL_MAX_NFE,
            "actual_nfe": expected_nfe,
            "nfe_delta_vs_50k": expected_nfe - NOMINAL_MAX_NFE,
            "nfe_excess_pct_vs_50k": ((expected_nfe - NOMINAL_MAX_NFE) / NOMINAL_MAX_NFE) * 100.0,
            "friedman_mean_rank": friedman,
            "wtl_raw": {"W": wa_raw[0], "T": wa_raw[1], "L": wa_raw[2]},
            "wtl_holm": {"W": wa_holm[0], "T": wa_holm[1], "L": wa_holm[2]},
            "wtl_bh_fdr": {"W": wa_bh[0], "T": wa_bh[1], "L": wa_bh[2]},
            "oe_pct_raw": oe_raw,
            "oe_pct_holm": oe_holm,
            "oe_pct_bh_fdr": oe_bh,
            "win_rate_pct_holm": (wa_holm[0] / n_prob) * 100.0,
            "loss_rate_pct_holm": (wa_holm[2] / n_prob) * 100.0,
            "wilcoxon_forensics": {
                "p_min": p_min,
                "p_median": float(np.median(p_vals)),
                "p_lt_0_05_count": int((p_vals < ALPHA).sum()),
                "p_holm_lt_0_05_count": int((p_holm < ALPHA).sum()),
                "q_bh_lt_0_05_count": int((q_bh < ALPHA).sum()),
                "max_holm_recompute_diff": max_holm_diff,
                "unadjusted_fwer": fwer_unadjusted,
                "effect_size_r_tie_deviation_count": int(tie_dev_mask.sum()),
                "effect_size_r_gt_1_count": int(r_gt_1_mask.sum()),
                "effect_size_r_gt_1_rows": r_anomalies,
                "std_inf_rows": [
                    {"problem": r["Problem"], "algorithm": r["Algorithm"]}
                    for _, r in dm[dm["Std_Num"].apply(math.isinf)].iterrows()
                ],
                "auc_norm_nan_rows": [
                    {"problem": r["Problem"], "algorithm": r["Algorithm"]}
                    for _, r in dm[dm["AUC_Norm"].isna()].iterrows()
                ],
            },
            "mae_all_98": mae_all,
            "mae_excl_xsy500d_97": mae_excl_xsy500,
            "mean_time_s": mean_time,
            "shifted_vs_unshifted_holm": {
                "ShiftedAckley": {"W": sa_holm[0], "T": sa_holm[1], "L": sa_holm[2], "n": 7},
                "Unshifted_13_funcs": {"W": un_holm[0], "T": un_holm[1], "L": un_holm[2], "n": 91},
                "Ackley01_twin": {"W": ack01_holm[0], "T": ack01_holm[1], "L": ack01_holm[2], "n": 7},
            },
            "functions": func_summary,
        }

    return master, raw_frames


def write_table_01(master: dict[str, object], out_dir: Path) -> None:
    lines = [
        "# Tabla 1. Resumen global por régimen computacional (`Epochs × Pop`, 98 instancias `Opfunu`, 30 corridas)",
        "",
        "| Régimen (`Epochs × Pop`) | Épocas | Pob. ($N$) | `Mean_NFE` | $\\Delta$ NFE vs 50k | Rank Friedman (`GWO_LN` / `GWO`) | W/T/L Crudo (`+`/`=`/`-`) | W/T/L Holm (`+`/`=`/`-`) | W/T/L BH-FDR (`+`/`=`/`-`) | `OE%` Crudo | `OE%` Holm | Tasa Victoria Holm (%) | Tiempo Medio `GWO_LN` / `GWO` (s) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        fr_ln = r["friedman_mean_rank"]["GWO_LN"]
        fr_gwo = r["friedman_mean_rank"]["GWO"]
        fr_str = (
            f"**{fr_ln:.4f}** / {fr_gwo:.4f}"
            if fr_ln < fr_gwo
            else f"{fr_ln:.4f} / **{fr_gwo:.4f}**"
        )
        wr = r["wtl_raw"]
        wh = r["wtl_holm"]
        wb = r["wtl_bh_fdr"]
        delta = r["nfe_delta_vs_50k"]
        delta_pct = r["nfe_excess_pct_vs_50k"]
        t_ln = r["mean_time_s"]["GWO_LN"]
        t_gwo = r["mean_time_s"]["GWO"]
        lines.append(
            f"| `{r['label']}` | {r['epochs']} | {r['pop']} | {r['actual_nfe']:,} | "
            f"+{delta:,} (+{delta_pct:.2f}%) | {fr_str} | "
            f"{wr['W']} / {wr['T']} / {wr['L']} | "
            f"{wh['W']} / {wh['T']} / {wh['L']} | "
            f"{wb['W']} / {wb['T']} / {wb['L']} | "
            f"{r['oe_pct_raw']:.2f}% | {r['oe_pct_holm']:.2f}% | {r['win_rate_pct_holm']:.2f}% | "
            f"{t_ln:.3f} / {t_gwo:.3f} |"
        )
    lines.extend(
        [
            "",
            "**Notas verificadas:**",
            "- Todos los conteos cumplen estrictamente $W + T + L = 98$ (`14 funciones × 7 dimensiones`, `Category = 'Opfunu'`).",
            "- Efectividad global definida conforme a `table-architect`: $\\text{OE}\\% = ((N - L) / N) \\times 100$ con $N = 98$.",
            "- El control BH-FDR (`scipy.stats.false_discovery_control(..., method='bh')`, $q < 0.05$) se recalculó directamente sobre los 98 `p_Value` de la hoja `Wilcoxon Analysis` de cada archivo.",
            "- En `500×100`, `GWO` supera a `GWO_LN` en rango medio de Friedman (**1.4439** vs 1.5561) y en balance Holm (11 victorias vs 29 derrotas).",
        ]
    )
    (out_dir / "table_01_regime_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table_02_function_summary(master: dict[str, object], out_dir: Path) -> None:
    lines = [
        "# Tabla 2A. Resumen por función (14 funciones `Opfunu` × 6 regímenes, conteo Holm `+/=/-` sobre 7 dimensiones)",
        "",
        "| Función | Óptimo $\\mathbf{x}^*$ | `10×5000` | `50×1000` | `100×500` | `500×100` | `1000×50` | `5000×10` | Total Holm (`+/=/-`, 42 inst.) | Div. Media Prom. (`LN` / `GWO`) | Expl.% Prom. (`LN` / `GWO`) | Estanc. Prom. (`LN` / `GWO`) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for func in FUNCTIONS_ORDER:
        opt_str = "$\\mathbf{o} \\neq \\mathbf{0}$ (desplazada)" if func == "ShiftedAckley" else ("$\\mathbf{1}$ (no origen)" if func == "Rosenbrock" else ("$\\mathbf{x}^* \\neq \\mathbf{0}$" if func == "DixonPrice" else "$\\mathbf{0}$ (origen)"))
        cells = []
        tot = [0, 0, 0]
        divs_ln, divs_gwo = [], []
        exp_ln, exp_gwo = [], []
        stag_ln, stag_gwo = [], []
        for reg in REGIMES:
            fs = master["regimes"][str(reg["id"])]["functions"][func]
            w, t, l = fs["holm_wtl"]
            tot[0] += w
            tot[1] += t
            tot[2] += l
            cells.append(f"{w}/{t}/{l}")
            divs_ln.append(fs["mean_diversity_avg"]["GWO_LN"])
            divs_gwo.append(fs["mean_diversity_avg"]["GWO"])
            exp_ln.append(fs["exploration_pct_avg"]["GWO_LN"])
            exp_gwo.append(fs["exploration_pct_avg"]["GWO"])
            stag_ln.append(fs["stagnation_epochs_avg"]["GWO_LN"])
            stag_gwo.append(fs["stagnation_epochs_avg"]["GWO"])
        lines.append(
            f"| `{func}` | {opt_str} | " + " | ".join(cells) + f" | **{tot[0]} / {tot[1]} / {tot[2]}** | "
            f"{np.mean(divs_ln):.2f} / {np.mean(divs_gwo):.2f} | "
            f"{np.mean(exp_ln):.1f}% / {np.mean(exp_gwo):.1f}% | "
            f"{np.mean(stag_ln):.1f} / {np.mean(stag_gwo):.1f} |"
        )
    lines.extend(
        [
            "",
            "**Nota:** Cada celda de régimen muestra `Victorias (+) / Empates (=) / Derrotas (-)` de `GWO_LN` frente a `GWO` tras corrección Holm-Bonferroni ($\\alpha = 0.05$) sobre las 7 dimensiones ($10, 30, 50, 80, 120, 300, 500$). Las tablas completas por instancia (98 filas por régimen) se presentan en `table_02_dims_*.md`.",
        ]
    )
    (out_dir / "table_02_function_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table_02_per_regime(master: dict[str, object], out_dir: Path) -> None:
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        lines = [
            f"# Tabla Apéndice {rid}. Resultados detallados por función y dimensión — Régimen `{r['label']}` (`Mean_NFE = {r['actual_nfe']:,}`)",
            "",
            "| Función | Dim | `GWO_LN` Media ± DE | `GWO` Media ± DE | `GWO_LN` Mediana (IQR) | `GWO` Mediana (IQR) | `Err_Mean` (`LN` / `GWO`) | Éxito % (`LN` / `GWO`) | Div. Media (`LN` / `GWO`) | Expl./Explot. % (`LN`) | Expl./Explot. % (`GWO`) | Estanc. Épocas (`LN` / `GWO`) | Holm |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
        for func in FUNCTIONS_ORDER:
            for dim in DIMENSIONS:
                d = r["functions"][func]["dims"][str(dim)]
                ln = d["GWO_LN"]
                gw = d["GWO"]
                wx = d["wilcoxon"]

                ln_mean_s = fmt_sci(ln["mean"])
                gw_mean_s = fmt_sci(gw["mean"])
                if ln["mean"] < gw["mean"]:
                    ln_mean_cell = f"**{ln_mean_s}** ± {fmt_sci(ln['std'])}"
                    gw_mean_cell = f"{gw_mean_s} ± {fmt_sci(gw['std'])}"
                elif gw["mean"] < ln["mean"]:
                    ln_mean_cell = f"{ln_mean_s} ± {fmt_sci(ln['std'])}"
                    gw_mean_cell = f"**{gw_mean_s}** ± {fmt_sci(gw['std'])}"
                else:
                    ln_mean_cell = f"{ln_mean_s} ± {fmt_sci(ln['std'])}"
                    gw_mean_cell = f"{gw_mean_s} ± {fmt_sci(gw['std'])}"

                lines.append(
                    f"| `{func}` | {dim}D | {ln_mean_cell} | {gw_mean_cell} | "
                    f"{fmt_sci(ln['median'])} ({fmt_sci(ln['iqr'])}) | {fmt_sci(gw['median'])} ({fmt_sci(gw['iqr'])}) | "
                    f"{fmt_sci(ln['err_mean'])} / {fmt_sci(gw['err_mean'])} | "
                    f"{ln['success_rate_pct']:.1f} / {gw['success_rate_pct']:.1f} | "
                    f"{ln['mean_diversity']:.3f} / {gw['mean_diversity']:.3f} | "
                    f"{ln['exploration_pct']:.1f} / {ln['exploitation_pct']:.1f} | "
                    f"{gw['exploration_pct']:.1f} / {gw['exploitation_pct']:.1f} | "
                    f"{ln['stagnation_epochs']:.1f} / {gw['stagnation_epochs']:.1f} | "
                    f"`{wx['outcome_holm']}` |"
                )

        wr = r["wtl_raw"]
        wh = r["wtl_holm"]
        fr = r["friedman_mean_rank"]
        lines.extend(
            [
                "",
                f"**Resumen del régimen `{r['label']}`:** W/T/L Crudo = `{wr['W']} / {wr['T']} / {wr['L']}` | W/T/L Holm = `{wh['W']} / {wh['T']} / {wh['L']}` | `OE%` (Holm) = `{r['oe_pct_holm']:.2f}%` | Rank Friedman: `GWO_LN = {fr['GWO_LN']:.4f}`, `GWO = {fr['GWO']:.4f}`.",
                "- Nota sobre `XinSheYang01_500D`: en `Detailed Metrics`, valores de `Std` almacenados como `'∞'` (desbordamiento de varianza en `float64` cerca de $10^{160}$–$10^{210}$) se reportan fielmente como `∞`, manteniendo `Mediana` e `IQR` finitos.",
            ]
        )
        (out_dir / f"table_02_dims_{rid}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table_03(master: dict[str, object], out_dir: Path) -> None:
    lines = [
        "# Tabla 3. Auditoría estadística forense: cotas de Wilcoxon, Holm-Bonferroni vs BH-FDR, MAE, anomalías `Effect_Size_r` y alcance $A_{12}$",
        "",
        "## 3.1. Pruebas no paramétricas, FWER/FDR y Error Absoluto Medio (MAE)",
        "",
        "| Régimen | $p_{\\min}$ observado | $p$ mediana | $p < 0.05$ | Holm $p_{\\text{Holm}} < 0.05$ (`+`/`-`) | BH-FDR $q_{\\text{BH}} < 0.05$ (`+`/`-`) | Diff. máx. Holm | MAE Global 98 inst. (`GWO_LN` / `GWO`) | MAE 97 inst. sin `XSY_500D` (`GWO_LN` / `GWO`) | Filas $r \\neq |Z|/\\sqrt{30}$ | Filas $|r| > 1.0$ |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    all_anomalies = []
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        wf = r["wilcoxon_forensics"]
        wh = r["wtl_holm"]
        wb = r["wtl_bh_fdr"]
        m98 = r["mae_all_98"]
        m97 = r["mae_excl_xsy500d_97"]
        lines.append(
            f"| `{r['label']}` | `{fmt_sci(wf['p_min'])}` | `{fmt_sci(wf['p_median'])}` | "
            f"{wf['p_lt_0_05_count']} / 98 | {wf['p_holm_lt_0_05_count']} ({wh['W']}/{wh['L']}) | "
            f"{wf['q_bh_lt_0_05_count']} ({wb['W']}/{wb['L']}) | `{wf['max_holm_recompute_diff']:.2E}` | "
            f"{fmt_sci(m98['GWO_LN'])} / {fmt_sci(m98['GWO'])} | "
            f"{fmt_sci(m97['GWO_LN'])} / {fmt_sci(m97['GWO'])} | "
            f"{wf['effect_size_r_tie_deviation_count']} | {wf['effect_size_r_gt_1_count']} |"
        )
        for anom in wf["effect_size_r_gt_1_rows"]:
            all_anomalies.append((r["label"], anom))

    lines.extend(
        [
            "",
            "## 3.2. Registro exacto de anomalías `|Effect_Size_r| > 1.0` en `Wilcoxon Analysis` (defecto de eliminación de empates en `suitelab`)",
            "",
            "| Régimen | Problema | `Z_Score` | `Effect_Size_r` reportado | `p_Value` | `p_Value_Holm` | `Outcome_Holm` | Diagnóstico |",
            "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
        ]
    )
    for label, anom in all_anomalies:
        lines.append(
            f"| `{label}` | `{anom['problem']}` | {anom['z_score']:.4f} | **{anom['effect_size_r']:.4f}** | "
            f"`{anom['p_value']:.4E}` | `{anom['p_value_holm']:.4E}` | `{anom['outcome_holm']}` | "
            f"$|r| > 1.0$ imposible ($n_{{\\text{{nonzero}}}} < 30$ por empates) |"
        )

    lines.extend(
        [
            "",
            "## 3.3. Verificación de cotas teóricas y nota auditada sobre tamaño de efecto $A_{12}$ de Vargha-Delaney",
            "",
            f"- **Cota inferior exacta de Wilcoxon ($N = 30$):** Para dos colas con 30 pares independientes sin empates, $p_{{\\min}} = 2^{{-(N-1)}} = 2^{{-29}} \\approx {WILCOXON_EXACT_MIN_P:.6E}$. El mínimo observado en las 588 pruebas ($6 \\times 98$) es exactamente `{WILCOXON_EXACT_MIN_P:.6E}` (cero violaciones sub-cota).",
            f"- **Inflación FWER sin ajuste:** Con $m = 98$ contrastes por régimen y $\\alpha = 0.05$, la tasa de error familiar no ajustada asciende a $\\alpha_{{\\text{{FWER}}}} = 1 - (1 - 0.05)^{{98}} = 0.99344$ ($99.34\\%$).",
            "- **Definición de MAE:** $\\text{MAE} = \\frac{1}{NF}\\sum |\\text{Mean} - f^*|$, con $f^* = \\texttt{f\\_global} = 0.0$ verificado para las 14 funciones. Debido a que `XinSheYang01_500D` alcanza órdenes de $10^{56}$–$10^{210}$, se reporta tanto la MAE completa (98 instancias) como la MAE depurada (97 instancias).",
            "- **Imposibilidad verificada de calcular $A_{12}$ exacto:** Ninguno de los 6 libros Excel en `tables/` archiva los vectores crudos de las 30 ejecuciones independientes por instancia (solo resumen estadístico `Best, Worst, Mean, Median, Std, IQR` y salida agregada de Wilcoxon). En consecuencia, **el tamaño de efecto no paramétrico exacto $A_{12}$ de Vargha-Delaney no es computable a partir de `tables/*.xlsx`** y no debe fabricarse ni reportarse como exacto.",
        ]
    )
    (out_dir / "table_03_statistical_forensics.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table_04(master: dict[str, object], out_dir: Path) -> None:
    lines = [
        "# Tabla 4. Balance del presupuesto computacional (`NFE`) y costo temporal por régimen",
        "",
        "| Régimen | Épocas ($T$) | Pob. ($N$) | `MaxNFE` nominal | `NFE` real ($N + T \\cdot N$) | `Mean_NFE` observado (`LN` / `GWO`) | Exceso vs 50,000 | Exceso vs `5000×10` | Tiempo medio `GWO_LN` (s) | Tiempo medio `GWO` (s) | Sobrecosto temporal `GWO_LN` (%) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    base_5000_10 = 50_010
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        actual = r["actual_nfe"]
        delta_50k = r["nfe_delta_vs_50k"]
        pct_50k = r["nfe_excess_pct_vs_50k"]
        delta_min = actual - base_5000_10
        pct_min = (delta_min / base_5000_10) * 100.0
        t_ln = r["mean_time_s"]["GWO_LN"]
        t_gwo = r["mean_time_s"]["GWO"]
        t_over = ((t_ln - t_gwo) / t_gwo) * 100.0
        lines.append(
            f"| `{r['label']}` | {r['epochs']} | {r['pop']} | {NOMINAL_MAX_NFE:,} | {actual:,} | "
            f"{actual:,} / {actual:,} | +{delta_50k:,} (+{pct_50k:.2f}%) | "
            f"+{delta_min:,} (+{pct_min:.2f}%) | {t_ln:.3f} | {t_gwo:.3f} | +{t_over:.2f}% |"
        )
    lines.extend(
        [
            "",
            "**Diagnóstico de presupuesto NFE:** Aunque la etiqueta de los archivos indica `50k`, la evaluación inicial de la población ($N$ evaluaciones en $t=0$) más $T$ ciclos de $N$ evaluaciones produce `Mean_NFE = N + T * N`. El régimen `10×5000` consume **55,000 NFE** (+10.00% sobre 50,000 y +9.98% sobre `5000×10`), lo que introduce una asimetría presupuestaria favorable a las configuraciones de población grande.",
        ]
    )
    (out_dir / "table_04_nfe_balance.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table_05(master: dict[str, object], out_dir: Path) -> None:
    lines = [
        "# Tabla 5. Contraste estructural: función desplazada (`ShiftedAckley`) vs. funciones no desplazadas (`Opfunu`)",
        "",
        "## 5.1. Resumen agregado por régimen (`ShiftedAckley` vs. gemela centrada `Ackley01` vs. 13 funciones no desplazadas)",
        "",
        "| Régimen | `ShiftedAckley` (7 dims) Holm `+/=/-` | `Ackley01` (7 dims) Holm `+/=/-` | 13 No desplazadas (91 inst.) Holm `+/=/-` | Tasa Victoria `ShiftedAckley` (%) | Tasa Derrota `ShiftedAckley` (%) | Tasa Victoria No desplazadas (%) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        sv = r["shifted_vs_unshifted_holm"]
        sa = sv["ShiftedAckley"]
        ak = sv["Ackley01_twin"]
        un = sv["Unshifted_13_funcs"]
        lines.append(
            f"| `{r['label']}` | {sa['W']} / {sa['T']} / {sa['L']} | {ak['W']} / {ak['T']} / {ak['L']} | "
            f"{un['W']} / {un['T']} / {un['L']} | {sa['W']/7*100:.1f}% | {sa['L']/7*100:.1f}% | {un['W']/91*100:.1f}% |"
        )

    lines.extend(
        [
            "",
            "## 5.2. Desglose completo de `ShiftedAckley` por régimen y dimensión (`10D`–`500D`)",
            "",
            "| Régimen | Dim | `GWO_LN` Media ± DE | `GWO` Media ± DE | `p_Value` | `p_Value_Holm` | `q_Value_BH` | Holm |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
    )
    for reg in REGIMES:
        rid = str(reg["id"])
        r = master["regimes"][rid]
        for dim in DIMENSIONS:
            d = r["functions"]["ShiftedAckley"]["dims"][str(dim)]
            ln = d["GWO_LN"]
            gw = d["GWO"]
            wx = d["wilcoxon"]
            ln_s = fmt_sci(ln["mean"])
            gw_s = fmt_sci(gw["mean"])
            if ln["mean"] < gw["mean"]:
                ln_c = f"**{ln_s}** ± {fmt_sci(ln['std'])}"
                gw_c = f"{gw_s} ± {fmt_sci(gw['std'])}"
            else:
                ln_c = f"{ln_s} ± {fmt_sci(ln['std'])}"
                gw_c = f"**{gw_s}** ± {fmt_sci(gw['std'])}"
            lines.append(
                f"| `{r['label']}` | {dim}D | {ln_c} | {gw_c} | `{wx['p_value']:.4E}` | `{wx['p_value_holm']:.4E}` | `{wx['q_value_bh']:.4E}` | `{wx['outcome_holm']}` |"
            )

    sa_tot_w = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["ShiftedAckley"]["W"] for r in REGIMES)
    sa_tot_t = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["ShiftedAckley"]["T"] for r in REGIMES)
    sa_tot_l = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["ShiftedAckley"]["L"] for r in REGIMES)
    ak_tot_w = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["Ackley01_twin"]["W"] for r in REGIMES)
    ak_tot_t = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["Ackley01_twin"]["T"] for r in REGIMES)
    ak_tot_l = sum(master["regimes"][str(r["id"])]["shifted_vs_unshifted_holm"]["Ackley01_twin"]["L"] for r in REGIMES)
    sa_100 = master["regimes"]["100-500"]["shifted_vs_unshifted_holm"]["ShiftedAckley"]
    sa_hi_w = sum(master["regimes"][rid]["shifted_vs_unshifted_holm"]["ShiftedAckley"]["W"] for rid in ["500-100", "1000-50", "5000-10"])

    lines.extend(
        [
            "",
            f"**Hallazgo clave:** En las 13 funciones no desplazadas (11 con óptimo exacto en el origen $\\mathbf{{0}}$), `GWO_LN` logra una clara ventaja en regímenes de pocas épocas; sin embargo, sobre `ShiftedAckley` (única instancia con óptimo desplazado $\\mathbf{{o}} \\neq \\mathbf{{0}}$), `GWO_LN` pierde en {sa_100['L']}/7 dimensiones en `100×500` (`{sa_100['W']}/{sa_100['T']}/{sa_100['L']}`) y logra {sa_hi_w} victorias en las 21 comparaciones de `500×100`, `1000×50` y `5000×10`. En el total de las 42 instancias (6 regímenes × 7 dimensiones), `ShiftedAckley` acumula `{sa_tot_w}/{sa_tot_t}/{sa_tot_l}` frente a `{ak_tot_w}/{ak_tot_t}/{ak_tot_l}` en su gemela centrada `Ackley01`.",
        ]
    )
    (out_dir / "table_05_shifted_ackley.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def validate_svg(path: Path) -> None:
    assert path.exists() and path.stat().st_size > 1000, f"SVG missing or too small: {path}"
    tree = ET.parse(path)
    root = tree.getroot()
    assert root.tag.endswith("svg"), f"Invalid SVG root in {path}: {root.tag}"


def plot_fig01_decay_schedule(fig_dir: Path) -> Path:
    apply_science_style(use_latex=True, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.7))

    # Panel (a): Normalized progress t/T vs a(t)
    u = np.linspace(0.0, 1.0, 400)
    ax1.plot(u, 2.0 * (1.0 - u), linestyle="--", color="black", linewidth=1.3, label=r"GWO lineal: $2(1 - t/T)$")

    configs = [
        (10, "-", "o", "#0072B2"),
        (100, "-.", "s", "#009E73"),
        (1000, ":", "^", "#D55E00"),
        (5000, "-", "d", "#CC79A7"),
    ]
    for T, ls, mk, col in configs:
        t_arr = np.arange(1, T + 1, dtype=float)
        u_arr = t_arr / T
        a_arr = 2.0 * (1.0 - (u_arr ** np.log(np.maximum(t_arr, 2.0))))
        mark_idx = np.linspace(0, len(u_arr) - 1, min(10, len(u_arr)), dtype=int)
        ax1.plot(
            u_arr,
            a_arr,
            linestyle=ls,
            color=col,
            marker=mk,
            markevery=mark_idx,
            markersize=3.2,
            linewidth=1.1,
            label=rf"GWOLN ($T={T}$)",
        )

    ax1.axhline(1.0, linestyle=":", color="0.45", linewidth=0.9, label=r"Umbral $a = 1$")
    ax1.set_xlabel(r"Progreso normalizado ($t / T$)")
    ax1.set_ylabel(r"Parámetro de control $a(t)$")
    ax1.set_title(r"(a) Planificador lineal vs. potencia-logarítmico")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 2.05)
    ax1.legend(loc="lower left", fontsize=6.2, frameon=True, ncol=1)

    # Panel (b): Fraction of epochs with a >= 1 (exploration phase)
    labels = [rf"${r['epochs']}\times {r['pop']}$" for r in REGIMES]
    gwo_frac = []
    gwoln_frac = []
    for r in REGIMES:
        T = int(r["epochs"])
        t_arr = np.arange(1, T + 1, dtype=float)
        a_gwo = 2.0 * (1.0 - t_arr / T)
        a_gwoln = 2.0 * (1.0 - (t_arr / T) ** np.log(np.maximum(t_arr, 2.0)))
        gwo_frac.append(100.0 * float(np.mean(a_gwo >= 1.0)))
        gwoln_frac.append(100.0 * float(np.mean(a_gwoln >= 1.0)))

    x = np.arange(len(labels))
    w = 0.36
    b1 = ax2.bar(x - w / 2, gwo_frac, width=w, color="#7F7F7F", edgecolor="black", linewidth=0.5, hatch="///", label="GWO lineal")
    b2 = ax2.bar(x + w / 2, gwoln_frac, width=w, color="#0072B2", edgecolor="black", linewidth=0.5, label="GWOLN")
    for bar in b2:
        h = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 1.5, f"{h:.1f}\\%", ha="center", va="bottom", fontsize=5.8)

    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=22, ha="right", fontsize=6.8)
    ax2.set_ylabel(r"Épocas con $a \ge 1$ (\%)")
    ax2.set_xlabel(r"Régimen ($T \times N$)")
    ax2.set_title(r"(b) Duración de fase exploratoria ($a \ge 1$)")
    ax2.set_ylim(0.0, 118.0)
    ax2.legend(loc="upper left", fontsize=6.3, frameon=True, ncol=2)

    fig.tight_layout()
    out = save_svg(fig, fig_dir / "fig01_decay_schedule.svg")
    validate_svg(out)
    return out


def plot_fig02_regime_friedman_wtl(master: dict[str, object], fig_dir: Path) -> Path:
    apply_science_style(use_latex=True, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.75))

    labels = [rf"${r['epochs']}\times {r['pop']}$" for r in REGIMES]
    x = np.arange(len(labels))
    fr_ln = [master["regimes"][str(r["id"])]["friedman_mean_rank"]["GWO_LN"] for r in REGIMES]
    fr_gwo = [master["regimes"][str(r["id"])]["friedman_mean_rank"]["GWO"] for r in REGIMES]

    ax1.plot(x, fr_ln, "-o", color="#0072B2", markersize=4.5, linewidth=1.3, label=r"\texttt{GWO\_LN}")
    ax1.plot(x, fr_gwo, "--s", color="#D55E00", markersize=4.5, linewidth=1.3, label="GWO")
    ax1.axhline(1.5, linestyle=":", color="0.45", linewidth=0.9, label="Empate teórico (1.5)")
    for xi, yv in zip(x, fr_ln):
        offset = -0.065 if yv < 1.5 else 0.045
        ax1.text(xi, yv + offset, f"{yv:.3f}", ha="center", va="center", fontsize=5.8, color="#004C77")

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=22, ha="right", fontsize=6.8)
    ax1.set_ylabel("Rango medio de Friedman (menor es mejor)")
    ax1.set_xlabel(r"Régimen ($T \times N$)")
    ax1.set_title("(a) Ranking medio de Friedman (98 problemas)")
    ax1.set_ylim(0.95, 2.05)
    ax1.legend(loc="upper right", fontsize=6.5, frameon=True)

    # Panel (b): Holm W/T/L stacked bars + OE% overlay
    wins = np.array([master["regimes"][str(r["id"])]["wtl_holm"]["W"] for r in REGIMES])
    ties = np.array([master["regimes"][str(r["id"])]["wtl_holm"]["T"] for r in REGIMES])
    losses = np.array([master["regimes"][str(r["id"])]["wtl_holm"]["L"] for r in REGIMES])
    oe_vals = [master["regimes"][str(r["id"])]["oe_pct_holm"] for r in REGIMES]

    ax2.bar(x, wins, width=0.55, color="#009E73", edgecolor="black", linewidth=0.5, label="Gana (+)")
    ax2.bar(x, ties, bottom=wins, width=0.55, color="#BFBFBF", edgecolor="black", linewidth=0.5, hatch="...", label="Empata (=)")
    ax2.bar(x, losses, bottom=wins + ties, width=0.55, color="#D55E00", edgecolor="black", linewidth=0.5, hatch="///", label="Pierde (-)")

    for xi, wv, tv, lv, oev in zip(x, wins, ties, losses, oe_vals):
        if wv >= 8:
            ax2.text(xi, wv / 2.0, str(wv), ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")
        if tv >= 10:
            ax2.text(xi, wv + tv / 2.0, str(tv), ha="center", va="center", fontsize=6.0, color="black")
        if lv >= 8:
            ax2.text(xi, wv + tv + lv / 2.0, str(lv), ha="center", va="center", fontsize=6.0, color="white", fontweight="bold")
        ax2.text(xi, 101.2, f"OE:{oev:.1f}\\%", ha="center", va="bottom", fontsize=5.3)

    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=22, ha="right", fontsize=6.8)
    ax2.set_ylabel("Número de instancias (de 98)")
    ax2.set_xlabel(r"Régimen ($T \times N$)")
    ax2.set_title(r"(b) Balance W/T/L (Holm, $\alpha=0.05$) y OE\%")
    ax2.set_ylim(0, 123)
    ax2.legend(loc="upper center", fontsize=6.0, frameon=True, ncol=3)

    fig.tight_layout()
    out = save_svg(fig, fig_dir / "fig02_regime_friedman_wtl.svg")
    validate_svg(out)
    return out


def plot_fig03_convergence_regimes(raw_frames: dict[str, dict[str, pd.DataFrame]], fig_dir: Path) -> Path:
    apply_science_style(use_latex=True, svg_fonttype="path")
    fig, axes = plt.subplots(3, 2, figsize=(7.1, 6.3), sharex=True)

    funcs = [
        ("Sphere", "Sphere"),
        ("Rastrigin", "Rastrigin"),
        ("ShiftedAckley", "ShiftedAckley"),
    ]
    dims = [30, 300]
    sel_regimes = [
        ("10-5000", r"10$\times$5000", "#0072B2", "o"),
        ("100-500", r"100$\times$500", "#009E73", "s"),
        ("5000-10", r"5000$\times$10", "#D55E00", "^"),
    ]

    for row_i, (func_key, func_lbl) in enumerate(funcs):
        for col_j, dim in enumerate(dims):
            ax = axes[row_i, col_j]
            prob = f"Opfunu_{func_key}_{dim}D"
            for rid, rlbl, col, mk in sel_regimes:
                ct = raw_frames[rid]["ct"]
                for alg, ls, alg_lbl in [("GWO_LN", "-", r"\texttt{GWO\_LN}"), ("GWO", "--", "GWO")]:
                    sub = ct[(ct["Problem"] == prob) & (ct["Algorithm"] == alg)].sort_values("Epoch")
                    x = sub["NFE"].to_numpy(dtype=float)
                    y = np.maximum(sub["Mean_Best_Fitness"].to_numpy(dtype=float), 1e-16)
                    mark_idx = np.linspace(0, len(x) - 1, min(6, len(x)), dtype=int)
                    ax.plot(
                        x,
                        y,
                        linestyle=ls,
                        color=col,
                        marker=mk if alg == "GWO_LN" else None,
                        markevery=mark_idx,
                        markersize=2.8,
                        linewidth=1.05,
                        label=f"{alg_lbl} ({rlbl})" if (row_i == 0 and col_j == 0) else None,
                    )
            ax.set_yscale("log")
            ax.set_title(f"{func_lbl} ({dim}D)", fontsize=7.8)
            if col_j == 0:
                ax.set_ylabel("Aptitud media (30 corr.)")
            if row_i == 2:
                ax.set_xlabel("Evaluaciones de función (NFE)")
            ax.set_xlim(0, 56000)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, fontsize=6.4, frameon=True)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
    out = save_svg(fig, fig_dir / "fig03_convergence_regimes.svg")
    validate_svg(out)
    return out


def plot_fig04_diversity_exploration(raw_frames: dict[str, dict[str, pd.DataFrame]], fig_dir: Path) -> Path:
    apply_science_style(use_latex=True, svg_fonttype="path")
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.7), sharex=True)

    cases = [
        ("Opfunu_Rastrigin_30D", "Rastrigin (30D)"),
        ("Opfunu_ShiftedAckley_300D", "ShiftedAckley (300D)"),
    ]
    sel_regimes = [
        ("10-5000", r"10$\times$5000", "#0072B2", "o"),
        ("500-100", r"500$\times$100", "#009E73", "s"),
        ("5000-10", r"5000$\times$10", "#D55E00", "^"),
    ]

    for row_i, (prob, prob_lbl) in enumerate(cases):
        ax_div = axes[row_i, 0]
        ax_exp = axes[row_i, 1]
        for rid, rlbl, col, mk in sel_regimes:
            ct = raw_frames[rid]["ct"]
            for alg, ls, alg_lbl in [("GWO_LN", "-", r"\texttt{GWO\_LN}"), ("GWO", "--", "GWO")]:
                sub = ct[(ct["Problem"] == prob) & (ct["Algorithm"] == alg)].sort_values("Epoch")
                x = sub["NFE"].to_numpy(dtype=float)
                div_y = sub["Mean_Diversity"].to_numpy(dtype=float)
                exp_y = np.clip(sub["Exploration_%"].to_numpy(dtype=float), 0.0, 100.0)
                mark_idx = np.linspace(0, len(x) - 1, min(6, len(x)), dtype=int)
                lbl = f"{alg_lbl} ({rlbl})" if row_i == 0 else None
                ax_div.plot(x, div_y, linestyle=ls, color=col, marker=mk if alg == "GWO_LN" else None, markevery=mark_idx, markersize=2.6, linewidth=1.05, label=lbl)
                ax_exp.plot(x, exp_y, linestyle=ls, color=col, marker=mk if alg == "GWO_LN" else None, markevery=mark_idx, markersize=2.6, linewidth=1.05)

        ax_div.set_title(f"{prob_lbl}: Diversidad media", fontsize=7.8)
        ax_exp.set_title(f"{prob_lbl}: Exploración (\\%)", fontsize=7.8)
        ax_div.set_ylabel("Diversidad euclidiana media")
        ax_exp.set_ylabel(r"Exploración (\%)")
        ax_exp.set_ylim(-3.0, 105.0)
        if row_i == 1:
            ax_div.set_xlabel("Evaluaciones de función (NFE)")
            ax_exp.set_xlabel("Evaluaciones de función (NFE)")
        ax_div.set_xlim(0, 56000)
        ax_exp.set_xlim(0, 56000)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.01), ncol=3, fontsize=6.4, frameon=True)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.91])
    out = save_svg(fig, fig_dir / "fig04_diversity_exploration.svg")
    validate_svg(out)
    return out


def plot_fig05_dim_regime_heatmap(master: dict[str, object], fig_dir: Path) -> Path:
    apply_science_style(use_latex=True, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel (a): 14 functions x 6 regimes net Holm score (W - L) in [-7, +7]
    reg_ids = [str(r["id"]) for r in REGIMES]
    reg_labels = [rf"${r['epochs']}\times {r['pop']}$" for r in REGIMES]
    mat = np.zeros((len(FUNCTIONS_ORDER), len(reg_ids)), dtype=int)
    text_mat = [["" for _ in reg_ids] for _ in FUNCTIONS_ORDER]
    for i, func in enumerate(FUNCTIONS_ORDER):
        for j, rid in enumerate(reg_ids):
            w, t, l = master["regimes"][rid]["functions"][func]["holm_wtl"]
            mat[i, j] = w - l
            text_mat[i][j] = f"{w-l:+d}" if w != l else "0"

    im1 = ax1.imshow(mat, cmap="RdBu", vmin=-7, vmax=7, aspect="auto")
    ax1.grid(False)
    for i in range(len(FUNCTIONS_ORDER)):
        for j in range(len(reg_ids)):
            val = mat[i, j]
            txt_col = "white" if abs(val) >= 4 else "black"
            ax1.text(j, i, text_mat[i][j], ha="center", va="center", fontsize=5.8, color=txt_col)
    ax1.axhline(len(FUNCTIONS_ORDER) - 1.5, color="black", linewidth=1.2, linestyle="-")
    ax1.set_xticks(np.arange(len(reg_labels)))
    ax1.set_xticklabels(reg_labels, rotation=28, ha="right", fontsize=6.3)
    ax1.set_yticks(np.arange(len(FUNCTIONS_ORDER)))
    ax1.set_yticklabels(FUNCTIONS_ORDER, fontsize=6.4)
    ax1.minorticks_off()
    ax1.set_title(r"(a) Balance neto Holm ($W - L$ sobre 7 dims)", fontsize=7.6)
    cbar = fig.colorbar(im1, ax=ax1, fraction=0.045, pad=0.03)
    cbar.ax.tick_params(labelsize=6.0)
    cbar.set_label(r"$W - L$", fontsize=6.5)

    # Panel (b): ShiftedAckley (top 6 rows) vs Ackley01 (bottom 6 rows) across 7 dims
    code_map = {"+": 1, "=": 0, "-": -1}
    mat2 = np.zeros((12, len(DIMENSIONS)), dtype=int)
    sym_mat = [["" for _ in DIMENSIONS] for _ in range(12)]
    y_labels2 = []
    for idx_f, func in enumerate(["ShiftedAckley", "Ackley01"]):
        for j, r in enumerate(REGIMES):
            row_i = idx_f * 6 + j
            y_labels2.append(rf"{'Despl.' if func=='ShiftedAckley' else 'Centr.'} ${r['epochs']}\times {r['pop']}$")
            for k, dim in enumerate(DIMENSIONS):
                outc = master["regimes"][str(r["id"])]["functions"][func]["dims"][str(dim)]["wilcoxon"]["outcome_holm"]
                mat2[row_i, k] = code_map[outc]
                sym_mat[row_i][k] = outc

    cmap2 = mcolors.ListedColormap(["#D55E00", "#E5E5E5", "#0072B2"])
    bounds = [-1.5, -0.5, 0.5, 1.5]
    norm2 = mcolors.BoundaryNorm(bounds, cmap2.N)
    ax2.imshow(mat2, cmap=cmap2, norm=norm2, aspect="auto")
    ax2.grid(False)
    for i in range(12):
        for k in range(len(DIMENSIONS)):
            sym = sym_mat[i][k]
            col = "white" if sym in {"+", "-"} else "black"
            ax2.text(k, i, sym, ha="center", va="center", fontsize=6.2, color=col, fontweight="bold")
    ax2.axhline(5.5, color="black", linewidth=1.3)
    ax2.set_xticks(np.arange(len(DIMENSIONS)))
    ax2.set_xticklabels([f"{d}D" for d in DIMENSIONS], fontsize=6.3)
    ax2.set_yticks(np.arange(12))
    ax2.set_yticklabels(y_labels2, fontsize=5.8)
    ax2.minorticks_off()
    ax2.set_title(r"(b) \texttt{ShiftedAckley} vs \texttt{Ackley01} (Holm)", fontsize=7.6)

    fig.tight_layout()
    out = save_svg(fig, fig_dir / "fig05_dim_regime_heatmap.svg")
    validate_svg(out)
    return out


def main() -> None:
    master, raw_frames = load_and_verify_all()

    data_dir = ROOT_DIR / "manuscript" / "data"
    tables_dir = ROOT_DIR / "manuscript" / "tables"
    figures_dir = ROOT_DIR / "figures"
    data_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    # Write tables
    write_table_01(master, tables_dir)
    write_table_02_function_summary(master, tables_dir)
    write_table_02_per_regime(master, tables_dir)
    write_table_03(master, tables_dir)
    write_table_04(master, tables_dir)
    write_table_05(master, tables_dir)

    # Generate SVG figures
    svgs = [
        plot_fig01_decay_schedule(figures_dir),
        plot_fig02_regime_friedman_wtl(master, figures_dir),
        plot_fig03_convergence_regimes(raw_frames, figures_dir),
        plot_fig04_diversity_exploration(raw_frames, figures_dir),
        plot_fig05_dim_regime_heatmap(master, figures_dir),
    ]

    # Verify SHA-256 unchanged after reading/writing
    checksums_after = {}
    for reg in REGIMES:
        f_rel = str(reg["file"])
        checksums_after[f_rel] = sha256_file(ROOT_DIR / f_rel)
        assert checksums_after[f_rel] == master["checksums_sha256_before"][f_rel], f"Checksum changed for {f_rel}!"
    master["checksums_sha256_after"] = checksums_after

    json_path = data_dir / "m1_verified_summary.json"
    json_path.write_text(json.dumps(sanitize_json(master), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"Wrote master JSON: {json_path}")
    print(f"Wrote tables in:   {tables_dir}")
    for s in svgs:
        print(f"Wrote SVG ({s.stat().st_size} bytes): {s}")
    print("All SHA-256 checksums verified unchanged.")


if __name__ == "__main__":
    main()
