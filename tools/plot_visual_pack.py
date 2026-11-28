"""Generate the full 10-figure SciencePlots (.svg) visual suite for GWOLN vs. GWO.

Reads strictly from:
- manuscript/data/dimensional_analysis.json
- manuscript/data/m1_verified_summary.json
- tables/cec_50k_dims_5000-10.xlsx (read-only)
"""

from __future__ import annotations

import json
import shutil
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


def make_fig04_function_dim_matrix(da: dict) -> None:
    """Heatmap of 14 functions x 7 dimensions in 5000x10 (Holm14 outcomes + success %)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    funcs = da["metadata"]["functions"]
    r5 = da["regimes"]["5000-10"]["dimensions"]

    mat = np.zeros((len(funcs), len(DIMS)))
    labels = [["" for _ in DIMS] for _ in funcs]
    for i, fn in enumerate(funcs):
        for j, d in enumerate(DIMS):
            finfo = r5[d]["functions"][fn]
            s = finfo["outcome_holm_dim14"]
            succ = finfo["GWO_LN_success"]
            if s == "+":
                mat[i, j] = 1.0
            elif s == "-":
                mat[i, j] = -1.0
            else:
                mat[i, j] = 0.0
            labels[i][j] = f"{s} ({succ:.0f}%)"

    fig, ax = plt.subplots(figsize=(7.2, 4.1))
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#d95f02", "#e6ecf2", "#1f77b4"])
    ax.imshow(mat, cmap=cmap, vmin=-1, vmax=1, aspect="auto")

    ax.set_xticks(np.arange(len(DIMS)))
    ax.set_xticklabels([f"{d}D" for d in DIMS], fontsize=7)
    ax.set_yticks(np.arange(len(funcs)))
    ax.set_yticklabels(funcs, fontsize=7)
    ax.set_xlabel("Dimensión ($d$)")
    ax.set_title("Matriz de desempeño por función y dimensión en 5000×10: signo Holm (+/=/-) y éxito GWOLN (%)")

    for i in range(len(funcs)):
        for j in range(len(DIMS)):
            val = mat[i, j]
            c = "white" if val != 0 else "#222222"
            ax.text(j, i, labels[i][j], ha="center", va="center", fontsize=5.8, color=c, fontweight="bold" if val != 0 else "normal")

    # Grid lines between cells
    ax.set_xticks(np.arange(-0.5, len(DIMS), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(funcs), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.8)
    ax.grid(which="major", visible=False)
    ax.tick_params(which="minor", bottom=False, left=False)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig04_5000_10_function_dim_matrix.svg")


def make_fig05_success_and_error_profiles(da: dict) -> None:
    """Two-panel figure: (a) Success rate (%) in 5000x10; (b) Mean error scaling (10D->500D)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    r5 = da["regimes"]["5000-10"]["dimensions"]
    x = np.arange(len(DIMS))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.95))

    # Panel (a): Success Rate % for Alpine01, Rastrigin, XinSheYang01, Zacharov
    for fn, col, label in [
        ("Alpine01", "#1f77b4", "Alpine01"),
        ("Rastrigin", "#1b9e77", "Rastrigin"),
        ("XinSheYang01", "#7570b3", "XinSheYang01"),
        ("Zacharov", "#d95f02", "Zacharov"),
    ]:
        s_ln = [r5[d]["functions"][fn]["GWO_LN_success"] for d in DIMS]
        s_gwo = [r5[d]["functions"][fn]["GWO_success"] for d in DIMS]
        ax1.plot(x, s_ln, "o-", color=col, lw=1.4, ms=3.8, label=f"{label} (GWOLN)")
        ax1.plot(x, s_gwo, "s--", color=col, lw=1.0, ms=3.0, alpha=0.65, label=f"{label} (GWO)")

    ax1.set_title("(a) Tasa de éxito ($f < 10^{-8}$) en 5000×10")
    ax1.set_xlabel("Dimensión ($d$)")
    ax1.set_ylabel("Tasa de éxito (%)")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.5)
    ax1.set_ylim(-5, 108)
    ax1.legend(fontsize=5.2, ncol=2, loc="lower left", frameon=True)

    # Panel (b): Mean error log10 scaling on key contrasting functions
    for fn, col in [
        ("Alpine01", "#1f77b4"),
        ("Rastrigin", "#1b9e77"),
        ("Zacharov", "#d95f02"),
        ("Quartic", "#e7298a"),
    ]:
        m_ln = [max(r5[d]["functions"][fn]["GWO_LN_mean"], 1e-18) for d in DIMS]
        m_gwo = [max(r5[d]["functions"][fn]["GWO_mean"], 1e-18) for d in DIMS]
        ax2.semilogy(x, m_ln, "o-", color=col, lw=1.4, ms=3.8, label=f"{fn} (GWOLN)")
        ax2.semilogy(x, m_gwo, "s--", color=col, lw=1.0, ms=3.0, alpha=0.65, label=f"{fn} (GWO)")

    ax2.set_title("(b) Error medio por dimensión en 5000×10")
    ax2.set_xlabel("Dimensión ($d$)")
    ax2.set_ylabel("Aptitud media (escala log)")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.5)
    ax2.legend(fontsize=5.2, ncol=2, loc="lower right", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig05_success_rate_profiles.svg")


def make_fig06_shifted_vs_centered_ackley(da: dict) -> None:
    """Controlled comparison: Ackley01 (x*=0) vs ShiftedAckley (x*=o != 0)."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    r5 = da["regimes"]["5000-10"]["dimensions"]
    x = np.arange(len(DIMS))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.85))

    for fn, col, marker in [("Ackley01", "#1b9e77", "o"), ("ShiftedAckley", "#d95f02", "^")]:
        m_ln = [max(r5[d]["functions"][fn]["GWO_LN_mean"], 1e-16) for d in DIMS]
        m_gwo = [max(r5[d]["functions"][fn]["GWO_mean"], 1e-16) for d in DIMS]
        ax1.semilogy(x, m_ln, f"{marker}-", color=col, lw=1.4, ms=4.2, label=f"{fn} — GWOLN")
        ax1.semilogy(x, m_gwo, f"{marker}--", color=col, lw=1.1, ms=3.6, alpha=0.65, label=f"{fn} — GWO")

    ax1.set_title("(a) Error medio en 5000×10: centrada vs. desplazada")
    ax1.set_xlabel("Dimensión ($d$)")
    ax1.set_ylabel("Aptitud media (escala log)")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.5)
    ax1.legend(fontsize=5.8, loc="center right", frameon=True)

    # Panel (b): Net Holm outcome across all 6 regimes x 7 dims for ShiftedAckley vs Ackley01
    mat = np.zeros((2 * len(REGIMES), len(DIMS)))
    ylabels = []
    for i, (rk, rl) in enumerate(zip(REGIMES, REGIME_LABELS)):
        ylabels.append(f"Ackley01 {rl}")
        for j, d in enumerate(DIMS):
            s = da["regimes"][rk]["dimensions"][d]["functions"]["Ackley01"]["outcome_holm_dim14"]
            mat[i, j] = 1 if s == "+" else (-1 if s == "-" else 0)
    for i, (rk, rl) in enumerate(zip(REGIMES, REGIME_LABELS)):
        ylabels.append(f"Shifted {rl}")
        for j, d in enumerate(DIMS):
            s = da["regimes"][rk]["dimensions"][d]["functions"]["ShiftedAckley"]["outcome_holm_dim14"]
            mat[len(REGIMES) + i, j] = 1 if s == "+" else (-1 if s == "-" else 0)

    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#d95f02", "#e6ecf2", "#1f77b4"])
    ax2.imshow(mat, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    ax2.axhline(len(REGIMES) - 0.5, color="black", lw=1.2)
    ax2.set_xticks(np.arange(len(DIMS)))
    ax2.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.2)
    ax2.set_yticks(np.arange(len(ylabels)))
    ax2.set_yticklabels(ylabels, fontsize=5.3)
    ax2.set_xlabel("Dimensión ($d$)")
    ax2.set_title("(b) Signo Holm (+ azul, = gris, - naranja)")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            ch = "+" if v > 0 else ("-" if v < 0 else "=")
            ax2.text(j, i, ch, ha="center", va="center", fontsize=5.5, color="white" if v != 0 else "#333333")
    ax2.grid(False)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig06_shifted_vs_centered_ackley.svg")


def make_fig08_convergence_5000_10_gallery() -> None:
    """2x2 convergence gallery in 5000x10 (50D vs 500D) read directly from Excel."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    targets = {
        "Opfunu_Alpine01_50D", "Opfunu_Alpine01_500D",
        "Opfunu_Rastrigin_50D", "Opfunu_Rastrigin_500D",
        "Opfunu_Zacharov_50D", "Opfunu_Zacharov_500D",
        "Opfunu_Quartic_50D", "Opfunu_Quartic_500D",
    }
    series: dict[tuple[str, str], tuple[list[float], list[float]]] = {}

    wb = openpyxl.load_workbook(XLSX_5000_10, read_only=True, data_only=True)
    ws = wb["Convergence Trajectories"]
    for idx, row in enumerate(ws.iter_rows(values_only=True)):
        if idx == 0:
            continue
        prob, alg, _ep, nfe, fit = row[0], row[1], row[2], row[3], row[4]
        if prob in targets:
            key = (prob, alg)
            if key not in series:
                series[key] = ([], [])
            series[key][0].append(float(nfe))
            series[key][1].append(max(float(fit), 1e-18))

    panels = [
        ("Alpine01", "(a) Alpine01 (GWOLN domina en 50D y 500D)"),
        ("Rastrigin", "(b) Rastrigin (salto tardío en meseta)"),
        ("Zacharov", "(c) Zacharov (GWO gana en valle no separable)"),
        ("Quartic", "(d) Quartic (ruido aditivo en 50D vs. 500D)"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True)
    for ax, (fn, title) in zip(axes.flat, panels):
        for dim, col in [("50D", "#1f77b4"), ("500D", "#d95f02")]:
            p = f"Opfunu_{fn}_{dim}"
            if (p, "GWO_LN") in series:
                ax.semilogy(series[(p, "GWO_LN")][0], series[(p, "GWO_LN")][1], "-", color=col, lw=1.35, label=f"GWOLN {dim}")
            if (p, "GWO") in series:
                ax.semilogy(series[(p, "GWO")][0], series[(p, "GWO")][1], "--", color=col, lw=1.1, alpha=0.75, label=f"GWO {dim}")
        ax.set_title(title, fontsize=7.2)
        ax.set_ylabel("Aptitud media", fontsize=6.5)
        ax.legend(fontsize=5.6, ncol=2, loc="best", frameon=True)

    axes[1, 0].set_xlabel("Evaluaciones de función (NFE)")
    axes[1, 1].set_xlabel("Evaluaciones de función (NFE)")
    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig08_convergence_5000_10_gallery.svg")


def make_fig10_exploration_diversity_dim(da: dict) -> None:
    """3-panel dimensional evolution in 5000x10: Diversity, Exploration %, and Stagnation."""
    apply_science_style(use_latex=False, svg_fonttype="path")
    r5 = da["regimes"]["5000-10"]["dimensions"]
    x = np.arange(len(DIMS))

    div_ln = [r5[d]["avg_diversity"]["GWO_LN"] for d in DIMS]
    div_gwo = [r5[d]["avg_diversity"]["GWO"] for d in DIMS]
    exp_ln = [r5[d]["avg_exploration_pct"]["GWO_LN"] for d in DIMS]
    exp_gwo = [r5[d]["avg_exploration_pct"]["GWO"] for d in DIMS]
    stg_ln = [r5[d]["avg_stagnation_epochs"]["GWO_LN"] for d in DIMS]
    stg_gwo = [r5[d]["avg_stagnation_epochs"]["GWO"] for d in DIMS]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(7.5, 2.45))

    for ax, y1, y2, title, ylabel in [
        (ax1, div_ln, div_gwo, "(a) Diversidad media", "Diversidad euclidiana"),
        (ax2, exp_ln, exp_gwo, "(b) Exploración promedio", "Exploración (%)"),
        (ax3, stg_ln, stg_gwo, "(c) Épocas sin mejora", "Épocas de estancamiento"),
    ]:
        ax.plot(x, y1, "o-", color="#1f77b4", lw=1.4, ms=3.8, label="GWOLN")
        ax.plot(x, y2, "s--", color="#d95f02", lw=1.3, ms=3.6, label="GWO")
        ax.set_title(title, fontsize=7.2)
        ax.set_xlabel("Dimensión ($d$)", fontsize=6.5)
        ax.set_ylabel(ylabel, fontsize=6.5)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{d}D" for d in DIMS], rotation=30, fontsize=5.8)
        ax.legend(fontsize=5.8, loc="best", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig10_exploration_exploitation_dim.svg")


def main() -> None:
    da = json.loads(DIM_JSON.read_text(encoding="utf-8"))
    make_fig04_function_dim_matrix(da)
    make_fig05_success_and_error_profiles(da)
    make_fig06_shifted_vs_centered_ackley(da)
    make_fig08_convergence_5000_10_gallery()
    make_fig10_exploration_diversity_dim(da)

    # Ensure sequential copies fig07 and fig09 exist from existing SciencePlots SVGs
    shutil.copyfile(FIG_DIR / "fig03_convergence_regimes.svg", FIG_DIR / "fig07_convergence_regimes.svg")
    shutil.copyfile(FIG_DIR / "fig04_diversity_exploration.svg", FIG_DIR / "fig09_diversity_exploration.svg")
    print("All 10 SVG figures ready in figures/.")


if __name__ == "__main__":
    main()
