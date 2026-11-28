"""Generate 7 extended Block A (MEALPY) + Block B (Q1 Benchmarking) SVG figures
using garrettj403/SciencePlots (['science', 'ieee']) without modifying any Excel files.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import openpyxl

from plot_style import apply_science_style, save_svg

ROOT = Path(__file__).resolve().parent.parent
DIM_JSON = ROOT / "manuscript" / "data" / "dimensional_analysis.json"
SUM_JSON = ROOT / "manuscript" / "data" / "m1_verified_summary.json"
XLSX_5000_10 = ROOT / "tables" / "cec_50k_dims_5000-10.xlsx"
FIG_DIR = ROOT / "figures"

DIMS = ["10", "30", "50", "80", "120", "300", "500"]
DIM_VALS = [10, 30, 50, 80, 120, 300, 500]
REGIMES = ["10-5000", "50-1000", "100-500", "500-100", "1000-50", "5000-10"]
REGIME_LABELS = ["10×5000", "50×1000", "100×500", "500×100", "1000×50", "5000×10"]


def load_trajectories_5000_10(problems: set[str]) -> dict[tuple[str, str], dict[str, list[float]]]:
    data: dict[tuple[str, str], dict[str, list[float]]] = {}
    wb = openpyxl.load_workbook(XLSX_5000_10, read_only=True, data_only=True)
    ws = wb["Convergence Trajectories"]
    for idx, row in enumerate(ws.iter_rows(values_only=True)):
        if idx == 0:
            continue
        prob, alg, _ep, nfe, fit, div, expl, expt = row[:8]
        if prob in problems:
            k = (prob, alg)
            if k not in data:
                data[k] = {"nfe": [], "fit": [], "div": [], "expl": [], "expt": []}
            try:
                f_val = max(float(fit), 1e-18)
            except (TypeError, ValueError):
                f_val = np.nan
            data[k]["nfe"].append(float(nfe))
            data[k]["fit"].append(f_val)
            data[k]["div"].append(float(div))
            data[k]["expl"].append(float(expl))
            data[k]["expt"].append(float(expt))
    return data


def load_detailed_metrics_5000_10() -> dict[tuple[str, str], dict[str, float]]:
    out: dict[tuple[str, str], dict[str, float]] = {}
    wb = openpyxl.load_workbook(XLSX_5000_10, read_only=True, data_only=True)
    ws = wb["Detailed Metrics"]
    headers = []
    for idx, row in enumerate(ws.iter_rows(values_only=True)):
        if idx == 0:
            headers = list(row)
            continue
        rec = dict(zip(headers, row))
        out[(rec["Problem"], rec["Algorithm"])] = rec
    return out


def make_fig11_dual_axis(traj: dict) -> None:
    """Dual-axis causal plot: Fitness (log) + Exploration (%) in 5000x10 (300D)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 4.7), sharex=True)
    funcs = ["Alpine01", "Rastrigin", "Zacharov", "ShiftedAckley"]

    for ax, fn in zip(axes.flat, funcs):
        p = f"Opfunu_{fn}_300D"
        ax2 = ax.twinx()

        l1, = ax.semilogy(traj[(p, "GWO_LN")]["nfe"], traj[(p, "GWO_LN")]["fit"], "-", color="#1f77b4", lw=1.4, label="Fitness GWOLN")
        l2, = ax.semilogy(traj[(p, "GWO")]["nfe"], traj[(p, "GWO")]["fit"], "--", color="#d95f02", lw=1.2, label="Fitness GWO")
        l3, = ax2.plot(traj[(p, "GWO_LN")]["nfe"], traj[(p, "GWO_LN")]["expl"], ":", color="#1b9e77", lw=1.2, label="Expl.% GWOLN")
        l4, = ax2.plot(traj[(p, "GWO")]["nfe"], traj[(p, "GWO")]["expl"], "-.", color="#7570b3", lw=1.1, alpha=0.85, label="Expl.% GWO")

        ax.set_title(f"{fn} (300D, 5000×10)", fontsize=7.2)
        ax.set_ylabel("Aptitud media", fontsize=6.2)
        ax2.set_ylabel("Exploración (%)", fontsize=6.2)
        ax2.set_ylim(-2, 105)
        ax2.grid(False)

        if fn == "Alpine01":
            lines = [l1, l2, l3, l4]
            labels = [l.get_label() for l in lines]
            ax.legend(lines, labels, fontsize=5.2, loc="upper right", frameon=True)

    axes[1, 0].set_xlabel("Evaluaciones de función (NFE)")
    axes[1, 1].set_xlabel("Evaluaciones de función (NFE)")
    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig11_dual_axis_convergence_exploration.svg")


def make_fig12_mealpy_xpl_xpt(traj: dict) -> None:
    """MEALPY-style Exploration% vs Exploitation% complementary curves in 5000x10."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 4.4), sharex=True, sharey=True)
    cases = [
        ("Rastrigin", "50D", "(a) Rastrigin (50D): GWOLN gana"),
        ("Rastrigin", "500D", "(b) Rastrigin (500D): meseta sostenida"),
        ("Zacharov", "50D", "(c) Zacharov (50D): valle no separable"),
        ("Zacharov", "500D", "(d) Zacharov (500D): alta exploración aparente"),
    ]
    for ax, (fn, dim, title) in zip(axes.flat, cases):
        p = f"Opfunu_{fn}_{dim}"
        ax.plot(traj[(p, "GWO_LN")]["nfe"], traj[(p, "GWO_LN")]["expl"], "-", color="#1f77b4", lw=1.35, label="GWOLN Expl.%")
        ax.plot(traj[(p, "GWO_LN")]["nfe"], traj[(p, "GWO_LN")]["expt"], "--", color="#1f77b4", lw=1.1, alpha=0.8, label="GWOLN Expt.%")
        ax.plot(traj[(p, "GWO")]["nfe"], traj[(p, "GWO")]["expl"], "-", color="#d95f02", lw=1.2, label="GWO Expl.%")
        ax.plot(traj[(p, "GWO")]["nfe"], traj[(p, "GWO")]["expt"], "--", color="#d95f02", lw=1.0, alpha=0.75, label="GWO Expt.%")
        ax.set_title(title, fontsize=7.0)
        ax.set_ylim(-3, 105)
        if fn == "Rastrigin" and dim == "50D":
            ax.legend(fontsize=5.2, ncol=2, loc="center right", frameon=True)

    axes[0, 0].set_ylabel("Porcentaje (%)")
    axes[1, 0].set_ylabel("Porcentaje (%)")
    axes[1, 0].set_xlabel("Evaluaciones de función (NFE)")
    axes[1, 1].set_xlabel("Evaluaciones de función (NFE)")
    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig12_exploration_vs_exploitation_mealpy.svg")


def make_fig13_extended_convergence(traj: dict) -> None:
    """3x2 convergence gallery for remaining families in 5000x10 (50D vs 500D)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    funcs = [
        ("Sphere", "(a) Sphere (unimodal separable)"),
        ("Salomon", "(b) Salomon (GWOLN gana en 500D)"),
        ("DixonPrice", "(c) DixonPrice (estable en 500D)"),
        ("Rosenbrock", "(d) Rosenbrock (valle estrecho)"),
        ("Ackley01", "(e) Ackley01 (óptimo en el origen)"),
        ("ShiftedAckley", "(f) ShiftedAckley (óptimo desplazado)"),
    ]
    fig, axes = plt.subplots(3, 2, figsize=(7.3, 6.1), sharex=True)
    for ax, (fn, title) in zip(axes.flat, funcs):
        for dim, col in [("50D", "#1f77b4"), ("500D", "#d95f02")]:
            p = f"Opfunu_{fn}_{dim}"
            ax.semilogy(traj[(p, "GWO_LN")]["nfe"], traj[(p, "GWO_LN")]["fit"], "-", color=col, lw=1.3, label=f"GWOLN {dim}")
            ax.semilogy(traj[(p, "GWO")]["nfe"], traj[(p, "GWO")]["fit"], "--", color=col, lw=1.05, alpha=0.75, label=f"GWO {dim}")
        ax.set_title(title, fontsize=7.0)
        ax.set_ylabel("Aptitud media", fontsize=6.0)
        if fn == "Sphere":
            ax.legend(fontsize=5.3, ncol=2, loc="best", frameon=True)
    axes[2, 0].set_xlabel("Evaluaciones de función (NFE)")
    axes[2, 1].set_xlabel("Evaluaciones de función (NFE)")
    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig13_convergence_extended_families.svg")


def dolan_more_curves(ratios_ln: list[float], ratios_gwo: list[float], taus: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r_ln = np.array(ratios_ln)
    r_gwo = np.array(ratios_gwo)
    rho_ln = np.array([np.mean(r_ln <= t) for t in taus])
    rho_gwo = np.array([np.mean(r_gwo <= t) for t in taus])
    return rho_ln, rho_gwo


def make_fig14_dolan_more(da: dict, det: dict) -> None:
    """Dolan-More performance profiles in 5000x10: (a) Mean fitness (98 inst), (b) AUC_Norm (97 inst)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    funcs = da["metadata"]["functions"]
    r5 = da["regimes"]["5000-10"]["dimensions"]

    # Mean fitness ratios (with floor 1e-12 to avoid 0/0)
    rat_mean_ln, rat_mean_gwo = [], []
    rat_auc_ln, rat_auc_gwo = [], []
    for d in DIMS:
        for fn in funcs:
            m_ln = max(r5[d]["functions"][fn]["GWO_LN_mean"], 1e-12)
            m_gwo = max(r5[d]["functions"][fn]["GWO_mean"], 1e-12)
            best_m = min(m_ln, m_gwo)
            rat_mean_ln.append(m_ln / best_m)
            rat_mean_gwo.append(m_gwo / best_m)

            p = f"Opfunu_{fn}_{d}D"
            a_ln = det[(p, "GWO_LN")]["AUC_Norm"]
            a_gwo = det[(p, "GWO")]["AUC_Norm"]
            if a_ln is not None and a_gwo is not None and not (np.isnan(float(a_ln)) or np.isnan(float(a_gwo))):
                v1, v2 = max(float(a_ln), 1e-12), max(float(a_gwo), 1e-12)
                bm = min(v1, v2)
                rat_auc_ln.append(v1 / bm)
                rat_auc_gwo.append(v2 / bm)

    taus = np.logspace(0, 2, 200)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.75), sharey=True)

    rho1_ln, rho1_gwo = dolan_more_curves(rat_mean_ln, rat_mean_gwo, taus)
    ax1.semilogx(taus, rho1_ln, "-", color="#1f77b4", lw=1.5, drawstyle="steps-post", label=f"GWOLN ($\\rho(1)={rho1_ln[0]:.2f}$)")
    ax1.semilogx(taus, rho1_gwo, "--", color="#d95f02", lw=1.4, drawstyle="steps-post", label=f"GWO ($\\rho(1)={rho1_gwo[0]:.2f}$)")
    ax1.set_title("(a) Perfil Dolan–Moré sobre aptitud media (98 inst.)")
    ax1.set_xlabel("Factor de desempeño $\\tau$")
    ax1.set_ylabel("Proporción de problemas $\\rho(\\tau)$")
    ax1.set_ylim(0, 1.05)
    ax1.legend(fontsize=6.2, loc="lower right", frameon=True)

    rho2_ln, rho2_gwo = dolan_more_curves(rat_auc_ln, rat_auc_gwo, taus)
    ax2.semilogx(taus, rho2_ln, "-", color="#1f77b4", lw=1.5, drawstyle="steps-post", label=f"GWOLN ($\\rho(1)={rho2_ln[0]:.2f}$)")
    ax2.semilogx(taus, rho2_gwo, "--", color="#d95f02", lw=1.4, drawstyle="steps-post", label=f"GWO ($\\rho(1)={rho2_gwo[0]:.2f}$)")
    ax2.set_title("(b) Perfil Dolan–Moré sobre AUC_Norm (97 inst.)")
    ax2.set_xlabel("Factor de desempeño $\\tau$")
    ax2.legend(fontsize=6.2, loc="lower right", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig14_dolan_more_performance_profiles.svg")


def make_fig15_ert_and_auc(det: dict) -> None:
    """Two-panel: (a) NFE_to_Target / ERT scaling vs d; (b) AUC_Norm comparison at 300D."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.85))

    # Panel (a): NFE_to_Target for functions reaching 1e-8 across dimensions
    for fn, col in [("Alpine01", "#1f77b4"), ("Rastrigin", "#1b9e77"), ("Ackley01", "#7570b3"), ("Sphere", "#e7298a")]:
        x_ln, y_ln, x_gwo, y_gwo = [], [], [], []
        for dv in DIM_VALS:
            p = f"Opfunu_{fn}_{dv}D"
            v1 = det[(p, "GWO_LN")]["NFE_to_Target"]
            v2 = det[(p, "GWO")]["NFE_to_Target"]
            if isinstance(v1, (int, float)) and np.isfinite(v1):
                x_ln.append(dv)
                y_ln.append(float(v1))
            if isinstance(v2, (int, float)) and np.isfinite(v2):
                x_gwo.append(dv)
                y_gwo.append(float(v2))
        ax1.loglog(x_ln, y_ln, "o-", color=col, lw=1.35, ms=3.5, label=f"{fn} (GWOLN)")
        ax1.loglog(x_gwo, y_gwo, "s--", color=col, lw=1.0, ms=3.0, alpha=0.65, label=f"{fn} (GWO)")

    ax1.set_title("(a) Escalamiento NFE hasta $10^{-8}$ en 5000×10")
    ax1.set_xlabel("Dimensión ($d$)")
    ax1.set_ylabel("NFE promedio al objetivo")
    ax1.set_xticks(DIM_VALS)
    ax1.set_xticklabels([str(d) for d in DIM_VALS], fontsize=6)
    ax1.legend(fontsize=4.9, ncol=2, loc="lower right", frameon=True)

    # Panel (b): AUC_Norm at 300D across functions
    fns_b = ["Ackley01", "Alpine01", "Griewank", "Quartic", "Rastrigin", "Salomon", "Sphere", "Zacharov", "ShiftedAckley"]
    auc_ln = [float(det[(f"Opfunu_{fn}_300D", "GWO_LN")]["AUC_Norm"]) for fn in fns_b]
    auc_gwo = [float(det[(f"Opfunu_{fn}_300D", "GWO")]["AUC_Norm"]) for fn in fns_b]
    xb = np.arange(len(fns_b))
    w = 0.36
    ax2.bar(xb - w / 2, auc_ln, width=w, color="#1f77b4", edgecolor="black", lw=0.4, label="GWOLN")
    ax2.bar(xb + w / 2, auc_gwo, width=w, color="#d95f02", edgecolor="black", lw=0.4, label="GWO")
    ax2.set_title("(b) AUC_Norm en 300D (menor = convergencia más rápida)")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(fns_b, rotation=32, ha="right", fontsize=5.8)
    ax2.set_ylabel("AUC_Norm")
    ax2.legend(fontsize=6.2, loc="upper left", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig15_ert_and_auc_scaling.svg")


def make_fig16_radar_and_xerr(det: dict, da: dict) -> None:
    """Two-panel: (a) Multi-family normalized radar at 5000x10; (b) X_Err_Mean vs d."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig = plt.figure(figsize=(7.4, 2.95))
    ax1 = fig.add_subplot(1, 2, 1, polar=True)
    ax2 = fig.add_subplot(1, 2, 2)

    # Radar: 5 axes in 5000x10 (Success rate % by family + overall 1-AUC_Norm)
    cats = ["Multimodal\ncentrada", "Unimodal\ncentrada", "Valle no\nseparable", "Desplazada\n(Shifted)", "Estabilidad\n(1 - AUC)"]
    fams = {
        "Multimodal\ncentrada": ["Alpine01", "Rastrigin", "Salomon", "Griewank", "Ackley01"],
        "Unimodal\ncentrada": ["Sphere", "ChungReynolds", "Csendes"],
        "Valle no\nseparable": ["Zacharov", "Rosenbrock", "DixonPrice"],
        "Desplazada\n(Shifted)": ["ShiftedAckley"],
    }
    vals_ln, vals_gwo = [], []
    for c in cats[:4]:
        # Average (1 - normalized rank or success + closeness) -> use win/tie score in 5000x10
        s_ln, s_gwo = [], []
        for fn in fams[c]:
            for d in DIMS:
                p = f"Opfunu_{fn}_{d}D"
                m1 = det[(p, "GWO_LN")]["Mean"]
                m2 = det[(p, "GWO")]["Mean"]
                # Normalized score in [0,1]: min/val
                if m1 == 0 and m2 == 0:
                    s_ln.append(1.0); s_gwo.append(1.0)
                else:
                    bm = min(max(m1, 1e-18), max(m2, 1e-18))
                    s_ln.append(bm / max(m1, 1e-18))
                    s_gwo.append(bm / max(m2, 1e-18))
        vals_ln.append(float(np.mean(s_ln)))
        vals_gwo.append(float(np.mean(s_gwo)))

    # 5th axis: 1 - mean AUC_Norm across 97 valid instances
    aucs_ln = [1.0 - float(det[(f"Opfunu_{fn}_{d}D", "GWO_LN")]["AUC_Norm"]) for fn in da["metadata"]["functions"] for d in DIMS if det[(f"Opfunu_{fn}_{d}D", "GWO_LN")]["AUC_Norm"] is not None and not np.isnan(float(det[(f"Opfunu_{fn}_{d}D", "GWO_LN")]["AUC_Norm"]))]
    aucs_gwo = [1.0 - float(det[(f"Opfunu_{fn}_{d}D", "GWO")]["AUC_Norm"]) for fn in da["metadata"]["functions"] for d in DIMS if det[(f"Opfunu_{fn}_{d}D", "GWO")]["AUC_Norm"] is not None and not np.isnan(float(det[(f"Opfunu_{fn}_{d}D", "GWO")]["AUC_Norm"]))]
    vals_ln.append(float(np.mean(aucs_ln)))
    vals_gwo.append(float(np.mean(aucs_gwo)))

    angles = np.linspace(0, 2 * np.pi, len(cats), endpoint=False).tolist()
    vals_ln += vals_ln[:1]
    vals_gwo += vals_gwo[:1]
    angles += angles[:1]

    ax1.plot(angles, vals_ln, "o-", color="#1f77b4", lw=1.4, ms=3.5, label="GWOLN")
    ax1.fill(angles, vals_ln, color="#1f77b4", alpha=0.10)
    ax1.plot(angles, vals_gwo, "s--", color="#d95f02", lw=1.3, ms=3.2, label="GWO")
    ax1.fill(angles, vals_gwo, color="#d95f02", alpha=0.08)
    ax1.set_xticks(angles[:-1])
    ax1.set_xticklabels(cats, fontsize=6.0)
    ax1.set_ylim(0, 1.05)
    ax1.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax1.set_yticklabels(["0.25", "0.50", "0.75", "1.0"], fontsize=5.2)
    ax1.set_title("(a) Perfil por familia (5000×10)", fontsize=7.2, pad=10)
    ax1.legend(fontsize=5.8, loc="upper right", bbox_to_anchor=(1.22, 1.12), frameon=True)

    # Panel (b): X_Err_Mean vs dimension
    x = np.arange(len(DIMS))
    for fn, col in [("Ackley01", "#1b9e77"), ("ShiftedAckley", "#d95f02"), ("Rastrigin", "#1f77b4"), ("Zacharov", "#7570b3")]:
        xe_ln = [max(float(det[(f"Opfunu_{fn}_{d}D", "GWO_LN")]["X_Err_Mean"]), 1e-16) for d in DIMS]
        xe_gwo = [max(float(det[(f"Opfunu_{fn}_{d}D", "GWO")]["X_Err_Mean"]), 1e-16) for d in DIMS]
        ax2.semilogy(x, xe_ln, "o-", color=col, lw=1.3, ms=3.5, label=f"{fn} (GWOLN)")
        ax2.semilogy(x, xe_gwo, "s--", color=col, lw=1.0, ms=3.0, alpha=0.65, label=f"{fn} (GWO)")
    ax2.set_title("(b) Error espacial $X_{\\mathrm{Err}}$ en $\\mathbb{R}^d$ (5000×10)")
    ax2.set_xlabel("Dimensión ($d$)")
    ax2.set_ylabel("Distancia media a $\\mathbf{x}^*$ (log)")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.2)
    ax2.set_ylim(1e-17, 1e2)
    ax2.legend(fontsize=5.0, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 0.16), frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig16_radar_and_xerr.svg")


def make_fig17_runtime_and_iqr(det: dict, summary: dict) -> None:
    """Two-panel: (a) Mean_Time_s across regimes; (b) Best-Median(IQR)-Worst spread at 300D."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.8))

    # Panel (a): Mean_Time_s across the 6 regimes
    x = np.arange(len(REGIMES))
    t_ln = [summary["regimes"][rk]["mean_time_s"]["GWO_LN"] for rk in REGIMES]
    t_gwo = [summary["regimes"][rk]["mean_time_s"]["GWO"] for rk in REGIMES]
    w = 0.36
    ax1.bar(x - w / 2, t_ln, width=w, color="#1f77b4", edgecolor="black", lw=0.4, label="GWOLN")
    ax1.bar(x + w / 2, t_gwo, width=w, color="#d95f02", edgecolor="black", lw=0.4, label="GWO")
    ax1.set_title("(a) Tiempo medio de ejecución por régimen")
    ax1.set_xticks(x)
    ax1.set_xticklabels(REGIME_LABELS, rotation=22, ha="right", fontsize=6.0)
    ax1.set_ylabel("Tiempo medio por corrida (s)")
    ax1.set_ylim(0, 4.9)
    ax1.legend(fontsize=6.0, loc="upper left", frameon=True)

    # Panel (b): Best / Median / Worst error intervals at 300D (5000x10)
    fns_b = ["Alpine01", "Rastrigin", "Zacharov", "ShiftedAckley"]
    xb = np.arange(len(fns_b))
    for offset, alg, col, marker in [(-0.14, "GWO_LN", "#1f77b4", "o"), (0.14, "GWO", "#d95f02", "s")]:
        meds, lows, highs = [], [], []
        for fn in fns_b:
            rec = det[(f"Opfunu_{fn}_300D", alg)]
            b = max(float(rec["Best"]), 1e-16)
            m = max(float(rec["Median"]), 1e-16)
            wo = max(float(rec["Worst"]), 1e-16)
            meds.append(m)
            lows.append(max(m - b, 0.0))
            highs.append(max(wo - m, 0.0))
        ax2.errorbar(xb + offset, meds, yerr=[lows, highs], fmt=marker, color=col, elinewidth=1.3, capsize=3.5, ms=4.2, label=alg.replace("_", ""))

    ax2.set_yscale("log")
    ax2.set_title("(b) Rango [Mejor, Mediana, Peor] en 300D (5000×10)")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(fns_b, fontsize=6.2)
    ax2.set_ylabel("Aptitud (escala log)")
    ax2.legend(fontsize=6.0, loc="lower right", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig17_runtime_and_iqr_spread.svg")


def main() -> None:
    da = json.loads(DIM_JSON.read_text(encoding="utf-8"))
    summary = json.loads(SUM_JSON.read_text(encoding="utf-8"))
    probs_needed = {
        f"Opfunu_{fn}_{d}D"
        for fn in ["Alpine01", "Rastrigin", "Zacharov", "ShiftedAckley", "Sphere", "Salomon", "DixonPrice", "Rosenbrock", "Ackley01"]
        for d in ["50", "300", "500"]
    }
    traj = load_trajectories_5000_10(probs_needed)
    det = load_detailed_metrics_5000_10()

    make_fig11_dual_axis(traj)
    make_fig12_mealpy_xpl_xpt(traj)
    make_fig13_extended_convergence(traj)
    make_fig14_dolan_more(da, det)
    make_fig15_ert_and_auc(det)
    make_fig16_radar_and_xerr(det, da)
    make_fig17_runtime_and_iqr(det, summary)
    print("Generated 7 new Block A+B SVG figures (fig11..fig17).")


if __name__ == "__main__":
    main()
