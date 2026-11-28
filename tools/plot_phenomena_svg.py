"""Generate SciencePlots (.svg) figures and dimension-by-dimension Markdown tables
for the phenomenon-driven GWOLN vs. GWO manuscript.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from plot_style import apply_science_style, save_svg

ROOT = Path(__file__).resolve().parent.parent
DIM_JSON = ROOT / "manuscript" / "data" / "dimensional_analysis.json"
FIG_DIR = ROOT / "figures"
TAB_DIR = ROOT / "manuscript" / "tables"

REGIMES = ["10-5000", "50-1000", "100-500", "500-100", "1000-50", "5000-10"]
REGIME_LABELS = ["10×5000", "50×1000", "100×500", "500×100", "1000×50", "5000×10"]
DIMS = ["10", "30", "50", "80", "120", "300", "500"]


def a_gwoln(e: np.ndarray, e_max: int) -> np.ndarray:
    t = (e / float(e_max)) ** np.log(np.maximum(e, 2.0))
    return 2.0 * (1.0 - t)


def make_fig01_decay_schedule() -> None:
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.75))

    tau = np.linspace(0.01, 1.0, 400)
    ax1.plot(tau, 2.0 * (1.0 - tau), "k--", lw=1.4, label="GWO lineal: $2(1 - e/E_{\\max})$")

    horizons = [(10, "tab:blue", "-"), (100, "tab:green", "-."), (1000, "tab:orange", ":"), (5000, "tab:red", "-")]
    for emax, color, ls in horizons:
        e = np.linspace(1.0, float(emax), 500)
        ax1.plot(e / emax, a_gwoln(e, emax), color=color, ls=ls, lw=1.3, label=f"GWOLN ($E_{{\\max}}={emax}$)")

    ax1.axhline(1.0, color="gray", ls=":", lw=0.9, label="Umbral $a = 1$")
    ax1.set_title("(a) Planificador lineal vs. potencia-logarítmico")
    ax1.set_xlabel("Progreso normalizado ($e / E_{\\max}$)")
    ax1.set_ylabel("Parámetro de control $a(e)$")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(0.0, 2.08)
    ax1.legend(fontsize=6.2, loc="lower left", frameon=True)

    # Panel (b): % of epochs with a >= 1
    pct_gwoln = []
    pct_gwo = []
    for emax in [10, 50, 100, 500, 1000, 5000]:
        e = np.arange(1, emax + 1, dtype=float)
        pct_gwoln.append(100.0 * np.mean(a_gwoln(e, emax) >= 1.0))
        pct_gwo.append(100.0 * np.mean(2.0 * (1.0 - e / emax) >= 1.0))

    x = np.arange(len(REGIME_LABELS))
    w = 0.36
    ax2.bar(x - w / 2, pct_gwo, width=w, color="#9aa5b1", edgecolor="black", lw=0.5, label="GWO lineal")
    bars = ax2.bar(x + w / 2, pct_gwoln, width=w, color="#1f77b4", edgecolor="black", lw=0.5, label="GWOLN")
    for b, val in zip(bars, pct_gwoln):
        ax2.text(b.get_x() + b.get_width() / 2, val + 1.8, f"{val:.1f}%", ha="center", va="bottom", fontsize=5.8)

    ax2.set_title("(b) Duración de la fase exploratoria ($a \\geq 1$)")
    ax2.set_xlabel("Régimen ($E_{\\max} \\times N$)")
    ax2.set_ylabel("Épocas con $a \\geq 1$ (%)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(REGIME_LABELS, rotation=22, ha="right", fontsize=6.5)
    ax2.set_ylim(0, 108)
    ax2.legend(fontsize=6.5, loc="upper left", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig01_decay_schedule.svg")


def make_fig02_dimensional_5000_10(da: dict) -> None:
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.75))

    r_data = da["regimes"]["5000-10"]["dimensions"]
    x = np.arange(len(DIMS))
    r_ln = [r_data[d]["friedman_tie_aware"]["GWO_LN"] for d in DIMS]
    r_gwo = [r_data[d]["friedman_tie_aware"]["GWO"] for d in DIMS]
    wins = [r_data[d]["wtl_holm_dim14"]["W"] for d in DIMS]
    ties = [r_data[d]["wtl_holm_dim14"]["T"] for d in DIMS]
    losses = [r_data[d]["wtl_holm_dim14"]["L"] for d in DIMS]

    ax1.plot(x, r_ln, "o-", color="#1f77b4", lw=1.5, ms=4.5, label="GWOLN")
    ax1.plot(x, r_gwo, "s--", color="#d95f02", lw=1.5, ms=4.5, label="GWO")
    ax1.axhline(1.5, color="gray", ls=":", lw=1.0, label="Empate teórico (1.5)")
    for xi, val in zip(x, r_ln):
        offset = -0.055 if val <= 1.5 else 0.04
        ax1.text(xi, val + offset, f"{val:.2f}", ha="center", va="center", fontsize=6.0, color="#1f77b4")

    ax1.set_title("(a) Rango medio de Friedman por dimensión (5000×10)")
    ax1.set_xlabel("Dimensión ($d$)")
    ax1.set_ylabel("Rango medio de Friedman (menor es mejor)")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{d}D" for d in DIMS])
    ax1.set_ylim(1.15, 1.85)
    ax1.legend(fontsize=6.5, loc="upper right", frameon=True)

    # Panel (b): W/T/L stacked bars (14 functions per dimension)
    ax2.bar(x, wins, color="#1b9e77", edgecolor="black", lw=0.4, label="Gana GWOLN (+)")
    ax2.bar(x, ties, bottom=wins, color="#b3cde3", edgecolor="black", lw=0.4, label="Empate (=)")
    bottom_l = [w + t for w, t in zip(wins, ties)]
    ax2.bar(x, losses, bottom=bottom_l, color="#d95f02", edgecolor="black", lw=0.4, label="Gana GWO (-)")

    for xi, w, t, l in zip(x, wins, ties, losses):
        if w > 0:
            ax2.text(xi, w / 2, str(w), ha="center", va="center", fontsize=6.2, color="white", fontweight="bold")
        if t > 0:
            ax2.text(xi, w + t / 2, str(t), ha="center", va="center", fontsize=6.2, color="black")
        if l > 0:
            ax2.text(xi, w + t + l / 2, str(l), ha="center", va="center", fontsize=6.2, color="white", fontweight="bold")

    ax2.set_title("(b) Balance Wilcoxon-Holm por dimensión (14 funciones)")
    ax2.set_xlabel("Dimensión ($d$)")
    ax2.set_ylabel("Número de funciones (de 14)")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{d}D" for d in DIMS])
    ax2.set_ylim(0, 16.2)
    ax2.legend(fontsize=6.2, ncol=3, loc="upper center", frameon=True)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig02_dimensional_5000_10.svg")


def make_fig03_cross_regime_dim_heatmap(da: dict) -> None:
    apply_science_style(use_latex=False, svg_fonttype="path")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 2.95))

    mat_rank = np.zeros((len(REGIMES), len(DIMS)))
    mat_net = np.zeros((len(REGIMES), len(DIMS)), dtype=int)
    for i, rk in enumerate(REGIMES):
        for j, d in enumerate(DIMS):
            info = da["regimes"][rk]["dimensions"][d]
            mat_rank[i, j] = info["friedman_tie_aware"]["GWO_LN"]
            w14 = info["wtl_holm_dim14"]
            mat_net[i, j] = w14["W"] - w14["L"]

    im1 = ax1.imshow(mat_rank, cmap="RdBu_r", vmin=1.0, vmax=2.0, aspect="auto")
    ax1.set_title("(a) Rango de Friedman de GWOLN (empate = 1.50)")
    ax1.set_xticks(np.arange(len(DIMS)))
    ax1.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.5)
    ax1.set_yticks(np.arange(len(REGIME_LABELS)))
    ax1.set_yticklabels(REGIME_LABELS, fontsize=6.5)
    ax1.set_xlabel("Dimensión ($d$)")
    ax1.set_ylabel("Régimen ($E_{\\max} \\times N$)")
    for i in range(len(REGIMES)):
        for j in range(len(DIMS)):
            val = mat_rank[i, j]
            txt_c = "white" if (val < 1.22 or val > 1.78) else "black"
            ax1.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5.8, color=txt_c)
    cbar1 = fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04)
    cbar1.ax.tick_params(labelsize=6)

    im2 = ax2.imshow(mat_net, cmap="RdBu", vmin=-12, vmax=12, aspect="auto")
    ax2.set_title("(b) Balance neto Holm $W - L$ (sobre 14 funciones)")
    ax2.set_xticks(np.arange(len(DIMS)))
    ax2.set_xticklabels([f"{d}D" for d in DIMS], fontsize=6.5)
    ax2.set_yticks(np.arange(len(REGIME_LABELS)))
    ax2.set_yticklabels(REGIME_LABELS, fontsize=6.5)
    ax2.set_xlabel("Dimensión ($d$)")
    for i in range(len(REGIMES)):
        for j in range(len(DIMS)):
            val = mat_net[i, j]
            txt_c = "white" if abs(val) >= 7 else "black"
            sign_str = f"+{val}" if val > 0 else str(val)
            ax2.text(j, i, sign_str, ha="center", va="center", fontsize=6.0, color=txt_c)
    cbar2 = fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04)
    cbar2.ax.tick_params(labelsize=6)

    fig.tight_layout()
    save_svg(fig, FIG_DIR / "fig03_cross_regime_dim_heatmap.svg")


def write_dimensional_tables(da: dict) -> None:
    # 1. Table for 5000x10 dimension-by-dimension
    lines = [
        "| Dimensión | Friedman (tie-aware) GWOLN / GWO | $p_{\\text{Friedman}}$ | Friedman estricto GWOLN / GWO | Wilcoxon crudo (+/=/-) | Holm por dimensión (+/=/-) | OE% (Holm dim.) | Div. media (GWOLN / GWO) | Expl.% (GWOLN / GWO) |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    r5000 = da["regimes"]["5000-10"]["dimensions"]
    for d in DIMS:
        info = r5000[d]
        ft = info["friedman_tie_aware"]
        fs = info["friedman_strict"]
        wr = info["wtl_raw"]
        wh = info["wtl_holm_dim14"]
        dv = info["avg_diversity"]
        ex = info["avg_exploration_pct"]
        lines.append(
            f"| {d}D | {ft['GWO_LN']:.4f} / {ft['GWO']:.4f} | {ft['p_value']:.4f} | "
            f"{fs['GWO_LN']:.4f} / {fs['GWO']:.4f} | "
            f"{wr['W']} / {wr['T']} / {wr['L']} | {wh['W']} / {wh['T']} / {wh['L']} | "
            f"{info['oe_pct_holm_dim14']:.1f}% | {dv['GWO_LN']:.3f} / {dv['GWO']:.3f} | "
            f"{ex['GWO_LN']:.2f}% / {ex['GWO']:.2f}% |"
        )
    (TAB_DIR / "table_dim_5000_10.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 2. Cross-regime dimensional summary
    lines2 = [
        "| Régimen ($E_{\\max} \\times N$) | 10D | 30D | 50D | 80D | 120D | 300D | 500D |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for rk, rl in zip(REGIMES, REGIME_LABELS):
        cells = []
        for d in DIMS:
            info = da["regimes"][rk]["dimensions"][d]
            r_ln = info["friedman_tie_aware"]["GWO_LN"]
            wh = info["wtl_holm_dim14"]
            cells.append(f"{r_ln:.2f} ({wh['W']}/{wh['T']}/{wh['L']})")
        lines2.append(f"| {rl} | " + " | ".join(cells) + " |")
    (TAB_DIR / "table_dim_cross_regime.md").write_text("\n".join(lines2) + "\n", encoding="utf-8")

    # 3. 5000x10 function x dimension matrix
    funcs = da["metadata"]["functions"]
    lines3 = [
        "| Función | Óptimo $\\mathbf{x}^*$ | 10D | 30D | 50D | 80D | 120D | 300D | 500D | Balance (+/=/-) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    opt_map = {
        "Rosenbrock": "$\\mathbf{1}$",
        "DixonPrice": "$x_j^* \\neq 0$",
        "ShiftedAckley": "$\\mathbf{o} \\neq \\mathbf{0}$",
    }
    for fn in funcs:
        opt = opt_map.get(fn, "$\\mathbf{0}$")
        cells = []
        w_cnt = t_cnt = l_cnt = 0
        for d in DIMS:
            finfo = r5000[d]["functions"][fn]
            s = finfo["outcome_holm_dim14"]
            sr = finfo["outcome_raw"]
            if s == "+":
                w_cnt += 1
            elif s == "-":
                l_cnt += 1
            else:
                t_cnt += 1
            cells.append(s if s == sr else f"{s} ({sr})")
        lines3.append(f"| {fn} | {opt} | " + " | ".join(cells) + f" | {w_cnt}/{t_cnt}/{l_cnt} |")
    (TAB_DIR / "table_dim_5000_10_functions.md").write_text("\n".join(lines3) + "\n", encoding="utf-8")
    print("Generated dimensional tables and SVG figures.")


def main() -> None:
    da = json.loads(DIM_JSON.read_text(encoding="utf-8"))
    make_fig01_decay_schedule()
    make_fig02_dimensional_5000_10(da)
    make_fig03_cross_regime_dim_heatmap(da)
    write_dimensional_tables(da)


if __name__ == "__main__":
    main()
