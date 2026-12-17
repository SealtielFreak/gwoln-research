"""Spanish copy of docs/manuscript/make_appendix_v3.py for the canelita article (same data, same bold rule).

    .venv/bin/python docs/manuscript-canelita/tools/make_apendices_es.py [OUT]

Writes docs/manuscript-canelita/secciones/A_apendices.md. Generated: never edit the output by hand.
Appendix A: one table per suite x dimension x profile, from the v4 run (all_metrics.csv, trial_results.csv) and the
original ILSMGWO vs GWO tests (Wilcoxon rank-sum, Holm per block and problem dimension) in
results/generated/rs_tests.csv (from results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx). Bold marks the cells of the
arm that is significantly better (outcome W: ILSMGWO, L: GWO); ties have no bold. Only ILSMGWO and GWO appear.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = ROOT / "docs/manuscript-canelita"
sys.path.insert(0, str(ROOT / ".agents/skills/research-article-team/scripts"))
sys.dont_write_bytecode = True
from results_tables import number  # noqa: E402

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "secciones/A_apendices.md"
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
TOL = 1e-8
SUITES = ["shifted", "cec", "math", "eng"]
TITLES = {"shifted": "Funciones desplazadas", "cec": "CEC2014", "math": "Funciones matemáticas sin desplazar",
          "eng": "Problemas de ingeniería"}
main = pd.read_csv(HERE / "results/generated/rs_tests.csv").rename(columns={"Problem": "problem", "p_Value_Holm": "p_holm"})
main = main.set_index(["suite", "dimension", "epoch", "problem"])
assert main.index.is_unique


def dkey(d: str):
    return (not d[:-1].isdigit(), int(d[:-1]) if d[:-1].isdigit() else 0)


def short(problem: str, group: str) -> str:
    n = re.sub(r"_\d+D$", "", problem)
    n = re.sub(r"^(Opfunu_|Shifted_Opfunu_|Enoppy_)", "", n)
    n = re.sub(r"^CEC14_(F\d+)_.*$", r"\1", n)
    return n + (" ‡" if group == "unverified" else "") + (" °" if group == "origin" else "")


def sci(v, kind="sci"):
    return number(float(v), kind) if pd.notna(v) else "–"


def pfmt(p: float) -> str:
    return "<0.001" if p < 1e-3 else f"{p:.3f}"


NOTE = ("30 corridas por algoritmo, 50,000 evaluaciones, las mismas semillas (1000-1029) para ambos algoritmos; los perfiles son "
        "épocas × población. ILSMGWO es el algoritmo estudiado y GWO la base. $p_\\mathrm{Holm}$: prueba de suma de rangos "
        "de Wilcoxon (Mann-Whitney U), bilateral, sobre el valor final de las 30 corridas de cada algoritmo, ajustada por Holm dentro de "
        "suite, dimensión y perfil (en ingeniería, dentro de cada dimensión del problema); resultado W, T, L desde el "
        "lado de ILSMGWO con α = 0.05. La **negrita** marca todas las celdas de un brazo solo cuando ese brazo es significativamente mejor "
        "(resultado W: ILSMGWO; L: GWO); los empates no llevan negrita. Valores que se imprimen iguales pueden diferir más allá de las tres cifras mostradas. ")
INTRO = {
    "shifted": NOTE + "Mejor, Med., Media, DE: error $f - f^*$ sobre las 30 corridas; por debajo de $10^{-8}$ se muestra 0.",
    "cec": NOTE + "Mejor, Med., Media, DE: error $f - f^*$ con $f^* = 100k$ para la función F$k$; por debajo de $10^{-8}$ se muestra 0.",
    "math": NOTE + "Mejor, Med., Media, DE: error $f - f^*$; por debajo de $10^{-8}$ se muestra 0. ° óptimo en el origen; "
            "‡ óptimo declarado no confirmado: se muestran valores de la función objetivo en lugar de errores (menor es mejor).",
    "eng": NOTE + "Fact.: corridas con violación total CV $\\le 10^{-6}$ (%). CV: violación total media sobre las 30 corridas. "
           "Media: media del valor final que compara la prueba (objetivo penalizado por violación). Med. fact.: objetivo mediano "
           "sobre las corridas factibles ('–' si ninguna es factible).",
}
MET_ERR = [("Mejor", "err_best", "best"), ("Med.", "err_median", "median"), ("Media", "err_mean", "mean"),
           ("DE", "err_std", "std")]

lines = ["<!-- generado por docs/manuscript-canelita/tools/make_apendices_es.py: no editar a mano -->", "",
         "## Apéndice A. Resultados completos por prueba", "",
         "Resultados completos por problema de la comparación principal, ILSMGWO frente a GWO. Una tabla por suite, dimensión "
         "y perfil.", ""]
n_tables = n_bold_rows = n_rows = n_dup = 0
for suite in SUITES:
    lines += [f"### {TITLES[suite]}", "", INTRO[suite], ""]
    sdir = V4 / suite
    for ddir in sorted((p for p in sdir.iterdir() if p.is_dir()), key=lambda p: dkey(p.name)):
        for e in [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]:
            bdir = ddir / f"E{e}xP{50000 // e}"
            am = pd.read_csv(bdir / "all_metrics.csv")
            am = am[am.algorithm.isin(["ILSMGWO", "GWO"])].set_index(["problem", "algorithm"])
            tr = pd.read_csv(bdir / "trial_results.csv")
            problems = sorted({p for (s, d, ee, p) in main.index if s == suite and d == ddir.name and ee == e})
            dup = []
            n_tables += 1
            dd = "dimensión propia" if ddir.name == "fixed" else f"D = {ddir.name[:-1]}"
            cap = f"**Tabla A{n_tables}. {TITLES[suite]}, {dd}, perfil {e} × {50000 // e}.**"
            if suite == "eng":
                head = ["Problema", "Fact. ILSMGWO", "Fact. GWO", "CV ILSMGWO", "CV GWO", "Media ILSMGWO", "Media GWO",
                        "Med. fact. ILSMGWO", "Med. fact. GWO", "p_Holm", "Resultado"]
            else:
                head = ["Problema"] + [f"{m} {a}" for m, _, _ in MET_ERR for a in ("ILSMGWO", "GWO")] + ["p_Holm", "Resultado"]
            lines += [cap, "", "| " + " | ".join(head) + " |",
                      "|:--|" + "--:|" * (len(head) - 3) + "--:|:-:|"]
            for pr in problems + dup:
                t = main.loc[(suite, ddir.name, e, pr)] if pr in problems else None
                cells = {}
                for a in ("ILSMGWO", "GWO"):
                    r = am.loc[(pr, a)]
                    if suite == "eng":
                        runs = tr[(tr.Problem == pr) & (tr.Algorithm == a)]
                        feas = runs[runs.Feasible == 1].Fitness
                        cells[a] = [sci(r.feas_rate_pct, "pct"), sci(r.mean_cv),
                                    sci(t.Target_Mean if a == "ILSMGWO" else t.Baseline_Mean),
                                    sci(feas.median()) if len(feas) else "–"]
                    else:
                        c = []
                        for _, ecol, rcol in MET_ERR:
                            v = r[ecol] if pd.notna(r.f_global) else r[rcol]
                            if pd.notna(r.f_global) and t.group != "unverified" and abs(v) < TOL:
                                v = 0.0
                            if t.group == "unverified":  # declared f* not confirmed: raw objective values
                                v = r[rcol]
                            c.append(sci(v))
                        cells[a] = c
                bold = {"W": "ILSMGWO", "L": "GWO"}.get(t.outcome) if t is not None else None
                if bold:
                    cells[bold] = [f"**{x}**" for x in cells[bold]]
                    n_bold_rows += 1
                n_rows += t is not None
                n_dup += t is None
                row = [cells["ILSMGWO"][k // 2] if k % 2 == 0 else cells["GWO"][k // 2]
                       for k in range(2 * len(cells["GWO"]))]
                if suite == "eng":
                    row = [x for k in range(4) for x in (cells["ILSMGWO"][k], cells["GWO"][k])]
                if t is None:
                    lines.append("| " + " | ".join([short(pr, "") + " (duplica SCPP; sin prueba)"] + row + ["–", "–"]) + " |")
                else:
                    lines.append("| " + " | ".join([short(pr, t.group)] + row + [pfmt(t.p_holm), t.outcome]) + " |")
            lines.append("")
n_nonT = int((main.outcome != "T").sum())
assert n_bold_rows == n_nonT, (n_bold_rows, n_nonT)
assert n_rows == len(main) == 4440

nb = 0
OUT.write_text("\n".join(lines) + "\n")
print(f"tables A: {n_tables}; rows: {n_rows} (+{n_dup} untested duplicate rows); bold rows: {n_bold_rows} == non-T main outcomes: {n_nonT}; "
      f"written {OUT}")
