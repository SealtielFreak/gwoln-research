"""Version-2 figures that do not depend on sweep data.

Run with the project interpreter: .venv/bin/python docs/manuscript/figures/make_figures_v2.py

fig_schedule: the control parameter a for GWO_LN and GWO with the horizon used in the runs. The initial population
costs one epoch, so a profile with E epochs executes updates t = 1, ..., T with T = E - 1, and a reaches 0 at t = T.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / ".agents/skills/metaheuristic-paper-style/scripts"))
from figure_style import BLUE, RAMP, RED, legend, plt, save  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap  # noqa: E402

EPOCHS = 10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000
ANALYSIS = HERE.parents[2] / "docs/analysis/2026-12-cmenlab-sweep"
SWEEP = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep")
ALG_STYLE = {"GWO_LN": dict(color="#2a78d6", ls="-", marker=""), "GWO": dict(color="#eb6834", ls="--", marker="")}
NAMES = {"LNGWO": "GWO_LN", "GWO": "GWO"}
PROFILES = [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]


def schedule() -> None:
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    colors = plt.cm.Blues(np.linspace(0.35, 1.0, len(EPOCHS)))
    for E, color in zip(EPOCHS, colors):
        T = E - 1
        t = np.arange(1, T + 1, dtype=float)
        ax.plot(t / T, 2 * (1 - (t / T) ** np.log(np.maximum(t, 2))), color=color, ls="-", marker="", label=f"T = {T}")
    ax.plot([0, 1], [2, 0], color="#222", ls="--", marker="", label="GWO (linear)")
    ax.axhline(1, color="#999", lw=0.6)
    ax.set_xlabel("t / T")
    ax.set_ylabel("a")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(fig, HERE, "fig_schedule")


def outcomes_heatmap() -> None:
    """Wins minus losses of GWO_LN against GWO (Holm), per dimension and profile, one panel per group."""
    tests = pd.read_csv(ANALYSIS / "tests.csv")
    tests = tests[tests.pair == "LNGWO vs GWO"]
    groups = [("origin", "Unshifted, optimum at origin"), ("off-origin", "Unshifted, optimum off origin"),
              ("shifted", "Shifted"), ("cec", "CEC2014"), ("eng-solvable", "Engineering (15 solvable)")]
    cmap = LinearSegmentedColormap.from_list("div", [RED, "#f0efec", BLUE])
    fig, axes = plt.subplots(1, 5, figsize=(7.4, 2.8), gridspec_kw={"width_ratios": [1, 1, 1, 1, 1]})
    for k, (ax, (g, title)) in enumerate(zip(axes, groups)):
        sub = tests[tests.group == g].assign(score=lambda d: (d.outcome == "W").astype(int) - (d.outcome == "L").astype(int))
        piv = sub.pivot_table(index="dimension", columns="epoch", values="score", aggfunc="sum")
        piv = piv.reindex(sorted(piv.index, key=lambda d: int(d[:-1]) if d[:-1].isdigit() else 0))[PROFILES]
        n = sub.groupby("dimension").problem.nunique().reindex(piv.index)
        frac = piv.div(n, axis=0)
        im = ax.imshow(frac.to_numpy(float), cmap=cmap, norm=TwoSlopeNorm(0, -1, 1), aspect="auto")
        ties = sub.assign(t=sub.outcome == "T").pivot_table(index="dimension", columns="epoch", values="t", aggfunc="all")
        ties = ties.reindex(piv.index)[PROFILES]
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                if bool(ties.iat[i, j]):  # every problem tied: hatched, label "="
                    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", lw=0, color="#9a9a9a"))
                    ax.text(j, i, "=", ha="center", va="center", fontsize=4.6)
                else:
                    ax.text(j, i, f"{int(piv.iat[i, j])}", ha="center", va="center", fontsize=4.6)
        j5 = PROFILES.index(5000)  # confirmatory profile outlined
        ax.add_patch(plt.Rectangle((j5 - 0.5, -0.5), 1, piv.shape[0], fill=False, lw=1.0, color="#222"))
        ax.set_xticks(range(len(PROFILES)), [f"{e}×{50000 // e}" for e in PROFILES], rotation=90, fontsize=5)
        ax.tick_params(axis="both", length=0)  # no tick marks: they print over the cell numbers
        labels = ["own D" if d == "fixed" else d for d in piv.index]  # engineering problems keep their own D
        ax.set_yticks(range(len(piv.index)), labels, fontsize=6)
        ax.set_xlabel("profile E × N", fontsize=6)
        ax.set_title(title, fontsize=7)
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cax = fig.add_axes((0.945, 0.3, 0.012, 0.5))
    bar = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1])
    bar.set_label("(wins - losses) / problems", fontsize=5.5)
    bar.ax.tick_params(labelsize=5.5, length=0)
    save(fig, HERE, "fig_outcomes")


CONVERGENCE = [("math", "30D", "Opfunu_Ackley01_30D", "Ackley01 (unshifted), D = 30", 0.0),
               ("shifted", "30D", "Shifted_Opfunu_Ackley01_30D", "Shifted Ackley01, D = 30", 0.0),
               ("shifted", "30D", "Shifted_Opfunu_Rastrigin_30D", "Shifted Rastrigin, D = 30", 0.0),
               ("cec", "30D", "CEC14_F10_", "CEC2014 F10 (Schwefel), D = 30", 1000.0)]


def convergence(profile: str = "E5000xP10") -> None:
    """Mean (not median: the sweep stores only per-epoch means) best-so-far error over the 15 runs, 5000x10."""
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.0))
    for ax, (suite, dim, prefix, title, fstar) in zip(axes, CONVERGENCE):
        files = sorted((SWEEP / suite / dim / profile / "convergence").glob(prefix + "*.csv"))
        assert len(files) == 1, (prefix, files)
        data = pd.read_csv(files[0])
        for alg, rows in data.groupby("Algorithm"):
            if alg not in NAMES:  # the paper compares GWO_LN with GWO only
                continue
            ax.plot(rows.NFE, (rows.Mean_Best_Fitness - fstar).clip(lower=1e-300), **ALG_STYLE[NAMES[alg]])
        ax.set_yscale("log")
        ax.set_xlabel("evaluations")
        ax.set_title(title, fontsize=7)
    axes[0].set_ylabel("mean best error (15 runs)")
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    legend(fig, ALG_STYLE)
    save(fig, HERE, "fig_convergence")


if __name__ == "__main__":
    schedule()
    outcomes_heatmap()
    convergence()
