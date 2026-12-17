"""ECDF figures (P1, decisions/analisis_posthoc_congelados.md): one figure per suite, rows = D, columns = the three
profiles fixed before computing (10x5000, 200x250, 5000x10). Data: results/generated/anytime/<suite>/<D>/<profile>/ecdf.csv.

    .venv/bin/python docs/manuscript-canelita/tools/make_ecdf_figs.py
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / ".agents/skills/metaheuristic-paper-style/scripts"))
sys.dont_write_bytecode = True
from figure_style import plt  # noqa: E402

ANY = ROOT / "docs/manuscript-canelita/results/generated/anytime"
FIG = ROOT / "docs/manuscript-canelita/figures"
PROFILES = ["E10xP5000", "E200xP250", "E5000xP10"]
# fixed order; identity also by line style, so colour is never the only cue
STYLE = {
    "ILSMGWO": dict(color="#0072B2", ls="-", lw=1.4),
    "GWO": dict(color="#D55E00", ls="--", lw=1.4),
}
NAME = {"cec": "CEC2014", "shifted": "desplazadas", "math": "matemáticas sin desplazar"}


def dkey(d: str) -> int:
    return int(d[:-1])


def main() -> None:
    for suite in ["shifted", "cec", "math"]:
        dims = sorted({p.name for p in (ANY / suite).glob("*D")}, key=dkey)
        fig, axes = plt.subplots(len(dims), 3, figsize=(7.0, 1.25 * len(dims) + 0.6), sharex=True, sharey=True)
        for i, d in enumerate(dims):
            for j, prof in enumerate(PROFILES):
                ax = axes[i, j]
                f = ANY / suite / d / prof / "ecdf.csv"
                if not f.exists():
                    ax.text(0.5, 0.5, "pendiente", ha="center", va="center", transform=ax.transAxes, fontsize=6)
                    continue
                e = pd.read_csv(f)
                for alg, st in STYLE.items():
                    s = e[e.algorithm == alg]
                    ax.plot(s.budget, s.ecdf, marker="", label={"ILSMGWO": "LCGWO"}.get(alg, alg), **st)
                ax.set_xscale("log")
                ax.set_ylim(0, 1)
                ax.tick_params(labelsize=5.5)
                if i == 0:
                    e_, p_ = prof[1:].split("xP")
                    ax.set_title(f"{e_} × {p_}", fontsize=6.5)
                if j == 0:
                    ax.set_ylabel(f"D = {d[:-1]}\nfracción resuelta", fontsize=6)
                if i == len(dims) - 1:
                    ax.set_xlabel("evaluaciones (NFE, log)", fontsize=6)
        h, lab = axes[0, 0].get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center", ncol=2, frameon=False, fontsize=5.5, bbox_to_anchor=(0.5, -0.01))
        fig.subplots_adjust(bottom=0.09 if len(dims) > 5 else 0.12)
        for ext in ("png", "svg", "pdf"):
            fig.savefig(FIG / f"fig_ecdf_{suite}.{ext}", bbox_inches="tight", dpi=200)
        plt.close(fig)
        print("fig_ecdf_" + suite, NAME[suite])


if __name__ == "__main__":
    main()
