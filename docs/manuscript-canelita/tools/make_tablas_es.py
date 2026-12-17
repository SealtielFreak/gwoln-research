"""Main-text tables (Spanish Markdown), generated from data; never typed. Output: results/generated/tablas/*.md

    .venv/bin/python docs/manuscript-canelita/tools/make_tablas_es.py

T_wtl_<suite>.md     W/T/L of ILSMGWO vs GWO (original rank-sum, Holm per block) by D x profile, from rs_tests.csv
T_wtl_grupos.md      math W/T/L by optimum group and D
T_suite_nivel.md     suite-level signed rank (unit = problem): k/m/e and p_Holm by D x profile
T_auc_<suite>.md     AUC of the ECDF, ILSMGWO and GWO, by D x the 3 frozen profiles
T_e2.md              E2 cross-table unshifted x shifted outcome (rank-sum outcomes)
Only ILSMGWO and GWO (v4 run). No ablation variants.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
G = ROOT / "docs/manuscript-canelita/results/generated"
OUT = G / "tablas"
OUT.mkdir(exist_ok=True)
EPOCHS = [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]
FROZEN = ["E10xP5000", "E200xP250", "E5000xP10"]
SUITE = {"shifted": "funciones desplazadas", "cec": "CEC2014", "math": "funciones matemáticas sin desplazar",
         "eng": "problemas de ingeniería"}


def dkey(d):
    return (not d[:-1].isdigit(), int(d[:-1]) if d[:-1].isdigit() else 0)


def md(df: pd.DataFrame) -> str:
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join([df.index.name or ""] + cols) + " |", "|:--|" + "--:|" * len(cols)]
    for i, r in df.iterrows():
        lines.append("| " + " | ".join([str(i)] + [str(v) for v in r.values]) + " |")
    return "\n".join(lines) + "\n"


def wtl(s):
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


for old in OUT.glob("T_*.md"):
    old.unlink()
main = pd.read_csv(G / "rs_tests.csv")
for suite in SUITE:
    sub = main[main.suite == suite]
    p = sub.pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
    p = p.reindex(sorted(p.index, key=dkey))[EPOCHS]
    p.columns = [f"{e}×{50000 // e}" for e in EPOCHS]
    p.index = ["propia" if d == "fixed" else d[:-1] for d in p.index]
    p.index.name = "D"
    (OUT / f"T_wtl_{suite}.md").write_text(md(p))
GLAB = {"origin": "óptimo en el origen", "off-origin": "óptimo fuera del origen", "unverified": "óptimo no verificado"}
m = main[main.suite == "math"]
p = m.pivot_table(index="dimension", columns="group", values="outcome", aggfunc=wtl)
p = p.reindex(sorted(p.index, key=dkey))[list(GLAB)]
p.columns = list(GLAB.values())
p.index = [d[:-1] for d in p.index]
p.index.name = "D"
(OUT / "T_wtl_grupos.md").write_text(md(p))

sl = pd.read_csv(G / "suite_level_signed_rank.csv")
for suite in ["shifted", "cec", "math"]:
    s = sl[sl.suite == suite].copy()
    s["cell"] = s.ilsm_lower.astype(str) + "/" + s.gwo_lower.astype(str) + "/" + s.equal.astype(str) + \
        " (" + s.p_holm.map(lambda x: f"{x:.2g}") + ")"
    p = s.pivot_table(index="dim", columns="profile", values="cell", aggfunc="first")
    p = p.reindex(sorted(p.index, key=dkey))[[f"E{e}xP{50000 // e}" for e in EPOCHS]]
    p.columns = [f"{e}×{50000 // e}" for e in EPOCHS]
    p.index = [d[:-1] for d in p.index]
    p.index.name = "D"
    (OUT / f"T_suite_nivel_{suite}.md").write_text(md(p))

auc = pd.read_csv(G / "anytime/auc_all.csv")
for suite in ["shifted", "cec", "math"]:
    s = auc[(auc.suite == suite) & auc.profile.isin(FROZEN) & auc.algorithm.isin(["ILSMGWO", "GWO"])]
    s = s.assign(col=s.profile.str[1:].str.replace("xP", "×") + " " + s.algorithm)
    p = s.pivot_table(index="dim", columns="col", values="auc").map(lambda x: f"{x:.3f}")
    p = p.reindex(sorted(p.index, key=dkey))
    order = [f"{pr[1:].replace('xP', '×')} {a}" for pr in FROZEN for a in ["ILSMGWO", "GWO"]]
    p = p[order]
    p.index = [d[:-1] for d in p.index]
    p.index.name = "D"
    (OUT / f"T_auc_{suite}.md").write_text(md(p))

e2 = pd.read_csv(G / "e2_shift_same_function_rs.csv")
rows = []
for d in sorted(e2.dimension.unique(), key=dkey):
    g = e2[e2.dimension == d]
    rows.append({"D": d[:-1], "celdas": len(g),
                 "W/T/L sin desplazar": wtl(g.math), "W/T/L desplazada": wtl(g.shifted),
                 "mejora": int((g.change == "mejora").sum()), "igual": int((g.change == "igual").sum()),
                 "empeora": int((g.change == "empeora").sum())})
(OUT / "T_e2.md").write_text(md(pd.DataFrame(rows).set_index("D")))
print(sorted(p.name for p in OUT.glob("*.md")))
