"""Spanish-label copy of docs/manuscript/figures/make_figures_v3.py for the canelita article (same data, same plots).

    .venv/bin/python docs/manuscript-canelita/tools/make_figures_es.py

Writes fig_schedule, fig_convergence_ilsm and fig_wtl_heatmap as .pdf, .png (dpi 200) and .svg. Only ILSMGWO and GWO
(v4 run); no ablation variants. Data: results/generated/rs_tests.csv (original rank-sum outcomes, Holm per block),
v4 run (trajectories.csv.gz, all_metrics.csv); the schedule figure is analytic.
The convergence curves are medians over the 30 runs of the per-run best-so-far values in trajectories.csv.gz.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = ROOT / "docs/manuscript-canelita/figures"
HERE.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / ".agents/skills/metaheuristic-paper-style/scripts"))
sys.dont_write_bytecode = True
from figure_style import plt  # noqa: E402  (registers the style)
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

BLUE, ORANGE, GREYDK, GREYMID, NEUTRAL = "#0072B2", "#D55E00", "#444444", "#999999", "#eeeeee"
EPOCHS = [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]
PROFILES = [f"{e}x{50000 // e}" for e in EPOCHS]
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
tests = pd.read_csv(ROOT / "docs/manuscript-canelita/results/generated/rs_tests.csv")
SUITE_NAME = {"shifted": "Desplazadas", "cec": "CEC2014", "math": "Matemáticas sin desplazar", "eng": "Ingeniería"}


def save(fig, name):
    for ax in fig.axes:
        if ax.images:
            ax.minorticks_off()
            ax.tick_params(top=False, right=False)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(HERE / f"{name}.{ext}", bbox_inches="tight", dpi=200)
    plt.close(fig)


def dkey(d):
    return (not d[:-1].isdigit(), int(d[:-1]) if d[:-1].isdigit() else 0)


def schedule():
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    colors = [plt.cm.Blues(v) for v in (0.4, 0.58, 0.76, 0.95)]
    for T, c in zip((9, 99, 999, 4999), colors):
        t = np.arange(1, T + 1, dtype=float)
        ax.plot(t / T, 2 * (1 - (t / T) ** np.log(t + 1)), color=BLUE if T == 4999 else c, alpha=1, ls="-", marker="",
                lw=1.2, label=f"LCGWO, T = {T}")
    ax.plot([0, 1], [2, 0], color=ORANGE, ls="--", marker="", label="GWO (lineal)")
    ax.axhline(1, color=GREYMID, lw=0.6)
    ax.set_xlabel("iteración normalizada t / T (adimensional)")
    ax.set_ylabel("parámetro de control a (adimensional)")
    ax.set_xlim(0, 1)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(fig, "fig_schedule")


CONV = [("shifted", "30D", "Shifted_Opfunu_Ackley01_30D", "Shifted Ackley01, D = 30"),
        ("shifted", "30D", "Shifted_Opfunu_Rastrigin_30D", "Shifted Rastrigin, D = 30"),
        ("cec", "30D", "CEC14_F1_", "CEC2014 F1, D = 30"), ("cec", "30D", "CEC14_F10_", "CEC2014 F10, D = 30")]


def convergence():
    fig, axes = plt.subplots(2, 4, figsize=(7.4, 3.6), sharex="row")
    for i, prof in enumerate(("100x500", "1000x50")):
        e, p = prof.split("x")
        for j, (suite, d, prefix, label) in enumerate(CONV):
            ax = axes[i, j]
            bdir = V4 / suite / d / f"E{e}xP{p}"
            fgs = pd.read_csv(bdir / "all_metrics.csv").drop_duplicates("problem").set_index("problem").f_global
            hits = [q for q in fgs.index if q == prefix or q.startswith(prefix.rstrip("_") + ":")]
            assert len(hits) == 1, (prefix, hits)
            problem, fg = hits[0], fgs[hits[0]]
            assert (bdir / "convergence").exists()
            tr = pd.read_csv(bdir / "trajectories.csv.gz")
            tr = tr[(tr.Problem == problem) & tr.Algorithm.isin(["ILSMGWO", "GWO"])]
            for alg, col, ls in (("ILSMGWO", BLUE, "-"), ("GWO", ORANGE, "--")):
                med = tr[tr.Algorithm == alg].groupby("NFE").Best.median() - fg
                assert (med > -1e-9).all()
                ax.plot(med.index, med.clip(lower=1e-16), color=col, ls=ls, marker="", label=alg)
            ax.set_yscale("log")
            ax.tick_params(labelsize=6)
            if i == 1:
                ax.set_xlabel("evaluaciones (NFE)", fontsize=7)
            if j == 0:
                ax.set_ylabel(f"error mediano $f - f^*$\n{e} × {p}", fontsize=7)
            if i == 0:
                ax.annotate(label, (0.5, 1.04), xycoords="axes fraction", ha="center", fontsize=7)
    h = [plt.Line2D([], [], color=BLUE, ls="-", label="LCGWO"), plt.Line2D([], [], color=ORANGE, ls="--", label="GWO")]
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False)
    save(fig, "fig_convergence_ilsm")


def heatmap():
    cmap = LinearSegmentedColormap.from_list("div", [ORANGE, NEUTRAL, BLUE])
    main = tests
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.4), gridspec_kw={"height_ratios": [6, 6], "hspace": 0.5})
    for ax, suite in zip(axes.flat, ["shifted", "cec", "math", "eng"]):
        sub = main[main.suite == suite]
        dims = sorted(sub.dimension.unique(), key=dkey)
        score = np.full((len(dims), 10), np.nan)
        for i, d in enumerate(dims):
            for j, prof in enumerate(PROFILES):
                s = sub[(sub.dimension == d) & (sub.profile == prof)].outcome
                score[i, j] = ((s == "W").sum() - (s == "L").sum()) / len(s)
                ax.text(j, i, f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}", ha="center", va="center", fontsize=4.2)
        im = ax.imshow(score, cmap=cmap, norm=TwoSlopeNorm(0, -1, 1), aspect="auto")
        ax.set_xticks(range(10), [p.replace("x", "×") for p in PROFILES], rotation=60, fontsize=5.5)
        ax.set_yticks(range(len(dims)), ["fija" if d == "fixed" else d[:-1] for d in dims], fontsize=6)
        ax.tick_params(length=0)
        ax.set_xlabel("perfil (épocas × población)", fontsize=6.5)
        ax.set_ylabel("dimensión D" if suite != "eng" else "D (propia)", fontsize=6.5)
        ax.annotate(SUITE_NAME[suite], (0.5, 1.03), xycoords="axes fraction", ha="center", fontsize=7)
    fig.subplots_adjust(right=0.88)
    cax = fig.add_axes((0.9, 0.3, 0.015, 0.4))
    bar = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1])
    bar.set_label("(W − L) / (W + T + L)\nazul: mejor LCGWO, naranja: mejor GWO", fontsize=5.5)
    bar.ax.tick_params(labelsize=5.5, length=0)
    save(fig, "fig_wtl_heatmap")


if __name__ == "__main__":
    schedule()
    convergence()
    heatmap()
