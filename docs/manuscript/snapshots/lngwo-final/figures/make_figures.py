"""Figures for the manuscript, drawn from the six workbooks and the claims ledger.

Run with the project interpreter: .venv/bin/python docs/manuscript/figures/make_figures.py
"""
import json
from pathlib import Path

import sys

HERE_ = Path(__file__).resolve()
sys.path.insert(0, str(HERE_.parents[3] / ".agents/skills/metaheuristic-paper-style/scripts"))
from figure_style import BLUE, GREY, RAMP, RED, STYLE, legend, plt, save as _save  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LED = {r["id"]: r["value"] for r in json.loads((HERE.parent / "ledger" / "claims_ledger.json").read_text())}
REGIMES = [(5000, 10), (1000, 50), (500, 100), (100, 500), (50, 1000), (10, 5000)]
DIMS = [10, 30, 50, 80, 120, 300, 500]
FUNCS = ["Ackley01", "Alpine01", "ChungReynolds", "Csendes", "Griewank", "Rastrigin", "Salomon", "Sphere",
         "XinSheYang01", "Zacharov", "Rosenbrock", "DixonPrice", "ShiftedAckley"]
TOL = 1e-8


def label(rg):
    return f"{rg[0]} × {rg[1]}"


def sheet(rg, name):
    return pd.read_excel(ROOT / "tables" / f"cec_50k_dims_{rg[0]}-{rg[1]}.xlsx", name)


def save(fig, name):
    _save(fig, HERE, name)


def schedule():
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    for E, color in zip([10, 50, 100, 500, 1000, 5000], RAMP):
        e = np.arange(1, E + 1, dtype=float)
        ax.plot(e / E, 2 * (1 - (e / E) ** np.log(np.maximum(e, 2))), color=color, ls="-", marker="", label=f"E = {E}")
    ax.plot([0, 1], [2, 0], color="#222", ls="--", marker="", label="linear")
    ax.axhline(1, color="#999", lw=0.6)
    ax.set_xlabel("e / E")
    ax.set_ylabel("a")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(fig, "fig_schedule")


def counts_heatmap():
    net = np.zeros((6, 7))
    text = []
    for i, (E, N) in enumerate(REGIMES):
        row = []
        for j, D in enumerate(DIMS):
            c = LED[f"R{E}x{N}-D{D}-holm-wtl-rule-a-noquartic"]
            net[i, j] = c["+"] - c["-"]
            row.append(f"{c['+']}/{c['=']}/{c['-']}")
        text.append(row)
    cmap = LinearSegmentedColormap.from_list("div", [RED, GREY, BLUE])
    fig, ax = plt.subplots(figsize=(6.3, 2.7))
    im = ax.imshow(net, cmap=cmap, vmin=-13, vmax=13, aspect="auto")
    for i in range(6):
        for j in range(7):
            ax.text(j, i, text[i][j], ha="center", va="center", color="white" if abs(net[i, j]) > 7 else "#222")
    ax.set_xticks(range(7), [f"D = {d}" for d in DIMS])
    ax.set_yticks(range(6), [label(r) for r in REGIMES])
    ax.set_ylabel("E × N")
    cb = fig.colorbar(im, ax=ax, pad=0.02)
    cb.set_label("wins − losses (GWO_LN side)")
    save(fig, "fig_counts")


def outcome_matrices():
    code = {"-": 0, "=": 1, "+": 2}
    sym = {"-": "−", "=": "=", "+": "+"}
    fig, axes = plt.subplots(3, 2, figsize=(6.3, 7.6), sharex=True, sharey=True)
    for ax, (E, N) in zip(axes.flat, REGIMES):
        m = [[LED[f"R{E}x{N}-D{D}-{f}-outcome-primary"] for D in DIMS] for f in FUNCS]
        ax.imshow([[code[o] for o in row] for row in m], cmap=ListedColormap([RED, GREY, BLUE]),
                  norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3), aspect="auto")
        for i, row in enumerate(m):
            for j, o in enumerate(row):
                ax.text(j, i, sym[o], ha="center", va="center", color="#222" if o == "=" else "white", fontsize=7)
        for y in (9.5, 11.5):
            ax.axhline(y, color="#222", lw=0.8)
        ax.set_title(label((E, N)))
        ax.set_xticks(range(7), DIMS)
        ax.set_yticks(range(13), FUNCS, fontsize=6.5)
    for ax in axes[-1]:
        ax.set_xlabel("D")
    fig.tight_layout()
    save(fig, "fig_outcomes")


def ackley_pair():
    fig, axes = plt.subplots(2, 6, figsize=(7.0, 3.1), sharex=True, sharey=True)
    for j, rg in enumerate(REGIMES):
        dm = sheet(rg, "Detailed Metrics")
        for i, fn in enumerate(["Ackley01", "ShiftedAckley"]):
            ax = axes[i, j]
            t = dm[dm.Problem.str.startswith(f"Opfunu_{fn}_")]
            for alg, st in STYLE.items():
                g = t[t.Algorithm == alg].sort_values("Dimension")
                ax.plot(g.Dimension, np.maximum(g.Err_Mean.astype(float), TOL), **st)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(TOL / 3, 60)
            ax.set_xticks([10, 50, 500], ["10", "50", "500"])
            ax.minorticks_off()
            ax.grid(True)
            if i == 0:
                ax.set_title(label(rg))
            if j == 0:
                ax.set_ylabel(f"{fn}\nmean error")
    for ax in axes[1]:
        ax.set_xlabel("D")
    legend(fig)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    save(fig, "fig_ackley")


def convergence():
    cases = [("Ackley01", 10), ("ShiftedAckley", 10), ("Ackley01", 500), ("ShiftedAckley", 500)]
    fig, axes = plt.subplots(6, 4, figsize=(6.5, 8.2), sharex=True, sharey=True)
    for i, rg in enumerate(REGIMES):
        tr = sheet(rg, "Convergence Trajectories")
        for j, (fn, D) in enumerate(cases):
            ax = axes[i, j]
            t = tr[tr.Problem == f"Opfunu_{fn}_{D}D"]
            assert len(t), (rg, fn, D)
            for alg, st in STYLE.items():
                g = t[t.Algorithm == alg].sort_values("NFE")
                ax.plot(g.NFE, np.maximum(g.Mean_Best_Fitness.astype(float), TOL), color=st["color"], ls=st["ls"])
            ax.set_yscale("log")
            ax.set_ylim(TOL / 3, 60)
            ax.grid(True)
            if i == 0:
                ax.set_title(f"{fn}, D = {D}")
            if j == 0:
                ax.set_ylabel(label(rg))
    for ax in axes[-1]:
        ax.set_xlabel("NFE")
        ax.set_xticks([0, 25000, 50000], ["0", "25k", "50k"])
    legend(fig)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    save(fig, "fig_convergence")


def success_rates():
    fig, axes = plt.subplots(1, 6, figsize=(7.0, 1.9), sharey=True)
    for ax, rg in zip(axes, REGIMES):
        dm = sheet(rg, "Detailed Metrics")
        t = dm[~dm.Problem.str.startswith("Opfunu_Quartic_")]
        col = "Success_Rate_%" if "Success_Rate_%" in t else [c for c in t if c.lower().startswith("success")][0]
        for alg, st in STYLE.items():
            g = t[t.Algorithm == alg].groupby("Dimension")[col].mean()
            ax.plot(g.index, g.values, **st)
        ax.set_xscale("log")
        ax.set_xticks([10, 50, 500], ["10", "50", "500"])
        ax.minorticks_off()
        ax.set_title(label(rg))
        ax.set_xlabel("D")
        ax.set_ylim(-3, 103)
        ax.grid(True)
    axes[0].set_ylabel("success rate (%),\nmean of 13 functions")
    legend(fig)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, "fig_success")


if __name__ == "__main__":
    for f in (schedule, counts_heatmap, outcome_matrices, ackley_pair, convergence, success_rates):
        f()
        print("ok", f.__name__)
