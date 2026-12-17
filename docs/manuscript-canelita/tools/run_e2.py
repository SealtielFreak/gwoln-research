"""E2 (decisions/analisis_posthoc_congelados.md): same function unshifted vs shifted, main contrast outcomes."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
FUN = ["Ackley01", "Alpine01", "ChungReynolds", "Csendes", "DixonPrice", "Griewank", "Salomon", "Zacharov"]
t = pd.read_csv(ROOT / "docs/analysis/2026-12-15-ilsmgwo/tests.csv")
t = t[(t.contrast == "main") & t.suite.isin(["math", "shifted"])]
t["fun"] = t.problem.str.replace("Shifted_", "").str.replace("Opfunu_", "").str.replace(r"_\d+D$", "", regex=True)
t = t[t.fun.isin(FUN)]
w = t.pivot_table(index=["fun", "dimension", "epoch"], columns="suite", values=["outcome", "A12"], aggfunc="first").dropna()
rank = {"L": 0, "T": 1, "W": 2}
d = w["outcome"].math.map(rank) - w["outcome"].shifted.map(rank)  # >0: shifted worse for ILSMGWO
out = ROOT / "docs/manuscript-canelita/results/generated/e2_shift_same_function.csv"
w.columns = [f"{a}_{b}" for a, b in w.columns]
w.assign(change=d.map(lambda x: "mejora" if x < 0 else ("empeora" if x > 0 else "igual"))).to_csv(out)
print(pd.crosstab(w.outcome_math, w.outcome_shifted, margins=True))
print(d.map(lambda x: "mejora" if x < 0 else ("empeora" if x > 0 else "igual")).value_counts())
print("A12 medio math", round(w.A12_math.mean(), 3), "shifted", round(w.A12_shifted.mean(), 3), "celdas", len(w))
