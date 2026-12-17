"""Display name LCGWO (2026-12-16 rename); data keep ILSMGWO / ILSM-*.

Version-3 figures for the ILSMGWO article (ILSMGWO vs GWO plus ablation).

    .venv/bin/python docs/manuscript/figures/make_figures_v3.py

Writes fig_schedule, fig_convergence_ilsm, fig_wtl_heatmap, fig_ablation, fig_memory, fig_success_phase as .pdf, .png
(dpi 200) and .svg next to this script. No titles inside the images. Data: docs/analysis/2026-12-15-ilsmgwo/tests.csv,
docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv, v4 run (trajectories.csv.gz, all_metrics.csv).
The convergence curves are medians over the 30 runs of the per-run best-so-far values in trajectories.csv.gz.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / ".agents/skills/metaheuristic-paper-style/scripts"))
sys.dont_write_bytecode = True
from figure_style import plt  # noqa: E402  (registers the style)
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

BLUE, ORANGE, GREYDK, GREYMID, NEUTRAL = "#0072B2", "#D55E00", "#444444", "#999999", "#eeeeee"
EPOCHS = [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]
PROFILES = [f"{e}x{50000 // e}" for e in EPOCHS]
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
tests = pd.read_csv(ROOT / "docs/analysis/2026-12-15-ilsmgwo/tests.csv")
tests["profile"] = tests.epoch.astype(str) + "x" + tests["pop"].astype(str)
SUITE_NAME = {"shifted": "Shifted", "cec": "CEC2014", "math": "Unshifted math", "eng": "Engineering"}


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
    ax.plot([0, 1], [2, 0], color=ORANGE, ls="--", marker="", label="GWO (linear)")
    ax.axhline(1, color=GREYMID, lw=0.6)
    ax.set_xlabel("normalised iteration t / T (dimensionless)")
    ax.set_ylabel("control parameter a (dimensionless)")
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
                ax.set_xlabel("evaluations (NFE)", fontsize=7)
            if j == 0:
                ax.set_ylabel(f"median error $f - f^*$\n{e} × {p}", fontsize=7)
            if i == 0:
                ax.annotate(label, (0.5, 1.04), xycoords="axes fraction", ha="center", fontsize=7)
    h = [plt.Line2D([], [], color=BLUE, ls="-", label="LCGWO"), plt.Line2D([], [], color=ORANGE, ls="--", label="GWO")]
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False)
    save(fig, "fig_convergence_ilsm")


def heatmap():
    cmap = LinearSegmentedColormap.from_list("div", [ORANGE, NEUTRAL, BLUE])
    main = tests[tests.contrast == "main"]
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
        ax.set_yticks(range(len(dims)), ["fixed" if d == "fixed" else d[:-1] for d in dims], fontsize=6)
        ax.tick_params(length=0)
        ax.set_xlabel("profile (epochs × population)", fontsize=6.5)
        ax.set_ylabel("dimension D" if suite != "eng" else "D (own)", fontsize=6.5)
        ax.annotate(SUITE_NAME[suite], (0.5, 1.03), xycoords="axes fraction", ha="center", fontsize=7)
    fig.subplots_adjust(right=0.88)
    cax = fig.add_axes((0.9, 0.3, 0.015, 0.4))
    bar = fig.colorbar(im, cax=cax, ticks=[-1, 0, 1])
    bar.set_label("(W − L) / (W + T + L)\nblue: LCGWO better, orange: GWO better", fontsize=5.5)
    bar.ax.tick_params(labelsize=5.5, length=0)
    save(fig, "fig_wtl_heatmap")


def ablation():
    order = [("main", "LCGWO vs GWO"), ("schedule_only", "noMem vs GWO"), ("memory_total", "full vs noMem"),
             ("adaptation", "full vs noUpd"), ("cauchy", "noUpd vs noMem"), ("schedule_mem", "full vs lin"),
             ("schedule_nomem", "noMem vs lin-noMem"), ("invariant", "lin-noMem vs GWO")]
    fig, axes = plt.subplots(1, 4, figsize=(7.4, 3.0), sharey=True)
    for ax, suite in zip(axes, ["shifted", "cec", "math", "eng"]):
        for k, (c, label) in enumerate(order):
            s = tests[(tests.contrast == c) & (tests.suite == suite)].outcome
            w, l = (s == "W").mean(), (s == "L").mean()
            ax.barh(k, w, color=BLUE, height=0.65)
            ax.barh(k, -l, color=ORANGE, height=0.65)
            ax.text(w + 0.02, k, f"{w:.2f}", va="center", fontsize=5)
            ax.text(-l - 0.02, k, f"{l:.2f}", va="center", ha="right", fontsize=5)
        ax.axvline(0, color=GREYDK, lw=0.6)
        ax.set_xlim(-1.05, 1.05)
        ax.set_xticks([-1, -0.5, 0, 0.5, 1], ["1", "0.5", "0", "0.5", "1"], fontsize=6)
        ax.set_xlabel("fraction of tests (L | W)", fontsize=6.5)
        ax.annotate(SUITE_NAME[suite], (0.5, 1.03), xycoords="axes fraction", ha="center", fontsize=7)
    axes[0].set_yticks(range(len(order)), [o[1] for o in order], fontsize=6)
    axes[0].invert_yaxis()
    h = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(h, ["W: first arm significantly better", "L: second arm significantly better"], loc="lower center",
               ncol=2, frameon=False, fontsize=6.5)
    save(fig, "fig_ablation")


def traces(variants, metric, ylabel, name, titles):
    tr = pd.read_csv(ROOT / "docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv")
    tr = tr.groupby(["Algorithm", "epoch", "phase"])[metric].mean().reset_index()
    cols = plt.cm.viridis(np.linspace(0.0, 0.9, 10))
    fig, axes = plt.subplots(1, len(variants), figsize=(2.6 * len(variants) + 0.8, 2.5), sharey=True)
    for ax, v, ttl in zip(axes, variants, titles):
        for e, c in zip(EPOCHS, cols):
            s = tr[(tr.Algorithm == v) & (tr.epoch == e)].sort_values("phase")
            ax.plot(s.phase, s[metric], color=c, marker="o", ms=2.2, lw=1.0, label=f"{e} × {50000 // e}")
        ax.set_xticks(range(5), ["0–20", "20–40", "40–60", "60–80", "80–100"], fontsize=5.5)
        ax.set_xlabel("share of the run (%)", fontsize=6.5)
        ax.annotate(ttl, (0.5, 1.03), xycoords="axes fraction", ha="center", fontsize=7)
        ax.tick_params(labelsize=6)
    axes[0].set_ylabel(ylabel, fontsize=6.5)
    axes[-1].legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=5.5, title="profile", title_fontsize=6)
    save(fig, name)


if __name__ == "__main__":
    schedule()
    convergence()
    heatmap()
    ablation()
    traces(["ILSM-full", "ILSM-lin"], "Mf_mean", "mean memory factor $M_f$ (dimensionless)", "fig_memory", ["LC-full", "LC-lin"])
    traces(["ILSM-full", "ILSM-lin", "ILSM-noUpd"], "success_rate", "success rate of trial moves (fraction)",
           "fig_success_phase", ["LC-full", "LC-lin", "LC-noUpd"])
