"""Compute dimension-by-dimension Friedman ranks and Wilcoxon W/T/L across the 14 functions.

Reads strictly from the verified summary JSON (derived from read-only tables/*.xlsx)
and writes manuscript/data/dimensional_analysis.json plus markdown tables in manuscript/tables/.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent.parent
SUMMARY_PATH = ROOT / "manuscript" / "data" / "m1_verified_summary.json"
OUT_JSON = ROOT / "manuscript" / "data" / "dimensional_analysis.json"
TABLES_DIR = ROOT / "manuscript" / "tables"

REGIMES = ["10-5000", "50-1000", "100-500", "500-100", "1000-50", "5000-10"]
DIMS = ["10", "30", "50", "80", "120", "300", "500"]


def holm_bonferroni(p_values: list[float]) -> list[float]:
    """Return Holm-Bonferroni adjusted p-values preserving input order."""
    m = len(p_values)
    indexed = sorted(enumerate(p_values), key=lambda x: x[1])
    adjusted = [0.0] * m
    running_max = 0.0
    for rank_idx, (orig_idx, p_val) in enumerate(indexed):
        cand = min(1.0, p_val * (m - rank_idx))
        running_max = max(running_max, cand)
        adjusted[orig_idx] = running_max
    return adjusted


def friedman_k2_from_ranks(r_ln: float, r_gwo: float, n_funcs: int) -> tuple[float, float]:
    """Compute Friedman chi2_F and p-value for k=2 algorithms over N=n_funcs blocks."""
    # For k=2: chi2_F = (12*N / (k*(k+1))) * ((R1 - 1.5)^2 + (R2 - 1.5)^2) = 4*N*(R1 - 1.5)^2
    chi2_f = 4.0 * n_funcs * ((r_ln - 1.5) ** 2)
    p_val = float(chi2.sf(chi2_f, df=1))
    return chi2_f, p_val


def main() -> None:
    data = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))
    funcs = data["metadata"]["functions"]
    out = {
        "metadata": {
            "source": str(SUMMARY_PATH.relative_to(ROOT)),
            "functions": funcs,
            "dimensions": [int(d) for d in DIMS],
            "n_functions_per_dim": len(funcs),
            "alpha": 0.05,
        },
        "regimes": {},
    }

    for reg_key in REGIMES:
        reg_data = data["regimes"][reg_key]
        reg_out = {"label": reg_data["label"], "dimensions": {}}
        for dim in DIMS:
            p_raw_list = []
            raw_signs = []
            strict_ranks_ln = []
            tie_ranks_ln = []
            div_ln, div_gwo = [], []
            expl_ln, expl_gwo = [], []
            stag_ln, stag_gwo = [], []
            per_func = {}

            for fn in funcs:
                entry = reg_data["functions"][fn]["dims"][dim]
                ln_m = entry["GWO_LN"]["mean"]
                gwo_m = entry["GWO"]["mean"]
                w = entry["wilcoxon"]
                p_raw = float(w["p_value"])
                sign_raw = w["outcome_raw"]
                p_raw_list.append(p_raw)
                raw_signs.append(sign_raw)

                # Strict rank by Mean
                if ln_m < gwo_m:
                    strict_ranks_ln.append(1.0)
                elif gwo_m < ln_m:
                    strict_ranks_ln.append(2.0)
                else:
                    strict_ranks_ln.append(1.5)

                # Tie-tolerant rank (matching suitelab Mean_Diff == 0 / exact tie tolerance 1e-12)
                if math.isclose(ln_m, gwo_m, rel_tol=1e-12, abs_tol=1e-12) or (
                    p_raw == 1.0 and w["w_statistic"] == 0.0
                ):
                    tie_ranks_ln.append(1.5)
                elif ln_m < gwo_m:
                    tie_ranks_ln.append(1.0)
                else:
                    tie_ranks_ln.append(2.0)

                div_ln.append(entry["GWO_LN"]["mean_diversity"])
                div_gwo.append(entry["GWO"]["mean_diversity"])
                expl_ln.append(entry["GWO_LN"]["exploration_pct"])
                expl_gwo.append(entry["GWO"]["exploration_pct"])
                stag_ln.append(entry["GWO_LN"]["stagnation_epochs"])
                stag_gwo.append(entry["GWO"]["stagnation_epochs"])

                per_func[fn] = {
                    "GWO_LN_mean": ln_m,
                    "GWO_LN_std": entry["GWO_LN"]["std"],
                    "GWO_mean": gwo_m,
                    "GWO_std": entry["GWO"]["std"],
                    "GWO_LN_success": entry["GWO_LN"]["success_rate_pct"],
                    "GWO_success": entry["GWO"]["success_rate_pct"],
                    "p_raw": p_raw,
                    "outcome_raw": sign_raw,
                    "p_holm_global98": float(w["p_value_holm"]),
                    "outcome_holm_global98": w["outcome_holm"],
                }

            p_holm_dim14 = holm_bonferroni(p_raw_list)
            wtl_raw = {"W": 0, "T": 0, "L": 0}
            wtl_holm14 = {"W": 0, "T": 0, "L": 0}
            wtl_holm98 = {"W": 0, "T": 0, "L": 0}

            for idx, fn in enumerate(funcs):
                s_raw = raw_signs[idx]
                if s_raw == "+":
                    wtl_raw["W"] += 1
                elif s_raw == "-":
                    wtl_raw["L"] += 1
                else:
                    wtl_raw["T"] += 1

                p_h14 = p_holm_dim14[idx]
                per_func[fn]["p_holm_dim14"] = p_h14
                if p_h14 < 0.05 and s_raw in ("+", "-"):
                    s_h14 = s_raw
                else:
                    s_h14 = "="
                per_func[fn]["outcome_holm_dim14"] = s_h14
                if s_h14 == "+":
                    wtl_holm14["W"] += 1
                elif s_h14 == "-":
                    wtl_holm14["L"] += 1
                else:
                    wtl_holm14["T"] += 1

                s_h98 = per_func[fn]["outcome_holm_global98"]
                if s_h98 == "+":
                    wtl_holm98["W"] += 1
                elif s_h98 == "-":
                    wtl_holm98["L"] += 1
                else:
                    wtl_holm98["T"] += 1

            r_strict_ln = sum(strict_ranks_ln) / len(funcs)
            r_strict_gwo = 3.0 - r_strict_ln
            r_tie_ln = sum(tie_ranks_ln) / len(funcs)
            r_tie_gwo = 3.0 - r_tie_ln
            chi2_strict, p_f_strict = friedman_k2_from_ranks(r_strict_ln, r_strict_gwo, len(funcs))
            chi2_tie, p_f_tie = friedman_k2_from_ranks(r_tie_ln, r_tie_gwo, len(funcs))

            reg_out["dimensions"][dim] = {
                "friedman_strict": {
                    "GWO_LN": r_strict_ln,
                    "GWO": r_strict_gwo,
                    "chi2": chi2_strict,
                    "p_value": p_f_strict,
                },
                "friedman_tie_aware": {
                    "GWO_LN": r_tie_ln,
                    "GWO": r_tie_gwo,
                    "chi2": chi2_tie,
                    "p_value": p_f_tie,
                },
                "wtl_raw": wtl_raw,
                "wtl_holm_dim14": wtl_holm14,
                "wtl_holm_global98": wtl_holm98,
                "oe_pct_holm_dim14": ((len(funcs) - wtl_holm14["L"]) / len(funcs)) * 100.0,
                "avg_diversity": {
                    "GWO_LN": sum(div_ln) / len(funcs),
                    "GWO": sum(div_gwo) / len(funcs),
                },
                "avg_exploration_pct": {
                    "GWO_LN": sum(expl_ln) / len(funcs),
                    "GWO": sum(expl_gwo) / len(funcs),
                },
                "avg_stagnation_epochs": {
                    "GWO_LN": sum(stag_ln) / len(funcs),
                    "GWO": sum(stag_gwo) / len(funcs),
                },
                "functions": per_func,
            }
        out["regimes"][reg_key] = reg_out

    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_JSON}")

    # Print summary for 5000-10 and cross-regime dimensional Friedman ranks
    print("\n=== 5000x10 DIMENSION-BY-DIMENSION (14 functions per dim) ===")
    for dim in DIMS:
        d_info = out["regimes"]["5000-10"]["dimensions"][dim]
        fr_t = d_info["friedman_tie_aware"]
        fr_s = d_info["friedman_strict"]
        w14 = d_info["wtl_holm_dim14"]
        wraw = d_info["wtl_raw"]
        print(
            f"{dim:>3}D | Friedman(tie): LN={fr_t['GWO_LN']:.4f} vs GWO={fr_t['GWO']:.4f} (p={fr_t['p_value']:.4f}) | "
            f"Strict: LN={fr_s['GWO_LN']:.4f} vs GWO={fr_s['GWO']:.4f} | "
            f"Raw={wraw['W']}/{wraw['T']}/{wraw['L']} | Holm14={w14['W']}/{w14['T']}/{w14['L']} | OE14={d_info['oe_pct_holm_dim14']:.1f}%"
        )

    print("\n=== CROSS-REGIME FRIEDMAN (tie-aware) & HOLM-14 W/T/L BY DIMENSION ===")
    for reg_key in REGIMES:
        row_str = [f"{reg_key:>8}:"]
        for dim in DIMS:
            d_info = out["regimes"][reg_key]["dimensions"][dim]
            r_ln = d_info["friedman_tie_aware"]["GWO_LN"]
            w14 = d_info["wtl_holm_dim14"]
            row_str.append(f"{dim}D={r_ln:.2f}({w14['W']}/{w14['T']}/{w14['L']})")
        print(" | ".join(row_str))


if __name__ == "__main__":
    main()
