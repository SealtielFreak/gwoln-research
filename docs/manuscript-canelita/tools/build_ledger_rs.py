"""Ledger of the original ILSMGWO vs GWO comparison (v4 run, Wilcoxon rank-sum, Holm per block and problem dimension).

    .venv/bin/python docs/manuscript-canelita/tools/build_ledger_rs.py

Source: results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx (cmenlab audit/recalc/ilsmgwo_vs_gwo_v4.py, commit 05b89de;
xlsx sha256 649aed7e...). Only ILSMGWO and GWO; no ablation variants. Outcomes are the stored Outcome_Holm signs
(+ ILSMGWO better, - GWO better, = no significant difference) and are not recomputed here.

Writes:
  ledger/claims_ledger_rs.json                  citable ids (prefix rs:)
  results/generated/rs_tests.csv                one row per problem x block, with math optimum group
  results/generated/e2_shift_same_function_rs.csv  E2 on the rank-sum outcomes
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
PKG = ROOT / "docs/manuscript-canelita"
XLSX = PKG / "results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx"
SRC = "results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx"
GROUP = pd.read_csv(ROOT / "docs/analysis/2026-12-07-sweep/optima.csv").set_index("problem").group
W = pd.read_excel(XLSX, sheet_name="Wilcoxon")
W["profile"] = W.epoch.astype(str) + "x" + W.pop_size.astype(str)
W["outcome"] = W.Outcome_Holm.map({"+": "W", "=": "T", "-": "L"})
assert W.outcome.notna().all()
W["group"] = [GROUP.get(p, "math?") if s == "math" else s for s, p in zip(W.suite, W.Problem, strict=True)]
assert (W.group != "math?").all()
(PKG / "results/generated").mkdir(parents=True, exist_ok=True)
W.to_csv(PKG / "results/generated/rs_tests.csv", index=False)

L = []


def add(i, v, src=SRC):
    L.append({"id": i, "value": v, "source": src})


def wtl(s):
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


def frames():
    for s in ["shifted", "cec", "math", "eng"]:
        yield s, W[W.suite == s]
    for g in ["origin", "off-origin", "unverified", "noisy"]:
        yield g, W[W.group == g]


add("rs:method", "Wilcoxon rank-sum (Mann-Whitney U) two-sided, alpha 0.05, Holm per block (suite, D, profile) and problem dimension")
add("rs:tests", len(W))
add("rs:xlsx-sha256", "649aed7e4caedd52be896b5b9f96abcf0d12d71c74e71bdbeafaa307b27b03c8")
add("rs:recalc-commit", "05b89de", "cmenlab-development handoff (branch refactoring/cmenpy-2026b2)")
add("rs:lngwo-check", 8880, "MANIFEST.json metodo.verificacion (stored LNGWO tests reproduced without differences)")
add("rs:all", wtl(W.outcome))
for name, f in frames():
    add(f"rs:sum:{name}", wtl(f.outcome))
    add(f"rs:problems:{name}", f.Problem.nunique())
    for d, g in f.groupby("dimension"):
        add(f"rs:d:{name}:{d}", wtl(g.outcome))
        add(f"rs:problems:{name}:{d}", g.Problem.nunique())
        for pr, h in g.groupby("profile"):
            add(f"rs:{name}:{d}:{pr}", wtl(h.outcome))
    for pr, h in f.groupby("profile"):
        add(f"rs:p:{name}:{pr}", wtl(h.outcome))
# unadjusted counts (Outcome) per suite, to report the effect of Holm
for s in ["shifted", "cec", "math", "eng"]:
    f = W[W.suite == s]
    add(f"rs:sum-raw:{s}", wtl(f.Outcome.map({"+": "W", "=": "T", "-": "L"})))
# effect size r (rank-biserial-like, as stored): median |r| of significant outcomes per suite
for s in ["shifted", "cec", "math", "eng"]:
    f = W[(W.suite == s) & (W.outcome != "T")]
    add(f"rs:r-med-sig:{s}", round(float(f.Effect_Size_r.abs().median()), 3))
# Friedman rank with 2 algorithms (descriptive, from the xlsx summary)
S = pd.read_excel(XLSX, sheet_name="Summary_suite").set_index("suite")
for s in ["eng", "cec", "shifted", "math"]:
    add(f"rs:frank:{s}:ILSMGWO", round(float(S.loc[s, "Friedman_rank_ILSMGWO"]), 3))
    add(f"rs:frank:{s}:GWO", round(float(S.loc[s, "Friedman_rank_GWO"]), 3))
# E2: same function unshifted (math) vs shifted, 8 functions
FUN = ["Ackley01", "Alpine01", "ChungReynolds", "Csendes", "DixonPrice", "Griewank", "Salomon", "Zacharov"]
t = W[W.suite.isin(["math", "shifted"])].copy()
t["fun"] = t.Problem.str.replace("Shifted_", "").str.replace("Opfunu_", "").str.replace(r"_\d+D$", "", regex=True)
t = t[t.fun.isin(FUN)]
e2 = t.pivot_table(index=["fun", "dimension", "profile"], columns="suite", values="outcome", aggfunc="first").dropna()
rank = {"L": 0, "T": 1, "W": 2}
diff = e2.shifted.map(rank) - e2.math.map(rank)
e2["change"] = diff.map(lambda x: "mejora" if x > 0 else ("empeora" if x < 0 else "igual"))
e2.to_csv(PKG / "results/generated/e2_shift_same_function_rs.csv")
add("rs:e2:cells", len(e2), "results/generated/e2_shift_same_function_rs.csv")
add("rs:e2:functions", len(FUN), "results/generated/e2_shift_same_function_rs.csv")
for k in ["mejora", "igual", "empeora"]:
    add(f"rs:e2:{k}", int((e2.change == k).sum()), "results/generated/e2_shift_same_function_rs.csv")
add("rs:e2:math", wtl(e2.math), "results/generated/e2_shift_same_function_rs.csv")
add("rs:e2:shifted", wtl(e2.shifted), "results/generated/e2_shift_same_function_rs.csv")
# shifted functions GWO wins at E = 5000, per D
sh = W[(W.suite == "shifted") & (W.epoch == 5000) & (W.outcome == "L")].copy()
sh["fun"] = sh.Problem.str.replace("Shifted_Opfunu_", "").str.replace(r"_\d+D$", "", regex=True)
for d, g in sh.groupby("dimension"):
    add(f"rs:L5000:shifted:{d}", ", ".join(sorted(g.fun)))
# fig_convergence_ilsm panels (D = 30; Ackley01, Rastrigin shifted; CEC F1, F10; profiles 100x500 and 1000x50)
cv = W[(W.dimension == "30D") & W.profile.isin(["100x500", "1000x50"]) & (
    W.Problem.isin(["Shifted_Opfunu_Ackley01_30D", "Shifted_Opfunu_Rastrigin_30D"])
    | W.Problem.str.match(r"CEC14_F1:|CEC14_F10:"))]
assert len(cv) == 8
add("rs:conv-panels", wtl(cv.outcome))
# analytic mean of a over the last 20 % of the T = E - 1 updates (t = 1..T), proposal/gwo_budget_sweep_2145c99.py
import numpy as np  # noqa: E402
for E in [10, 5000]:
    T = E - 1
    t = np.arange(1, T + 1, dtype=float)
    last = t > 0.8 * T
    a_ilsm = 2 * (1 - (t / T) ** np.log(t + 1))
    a_lin = 2 - 2 * t / T
    src = "computed from proposal/gwo_budget_sweep_2145c99.py (ILSMGWO and GWO schedules, t = 1..E-1, t > 0.8 T)"
    add(f"sched-last20:ILSMGWO:{E}", f"{a_ilsm[last].mean():.3f}", src)
    add(f"sched-last20:GWO:{E}", f"{a_lin[last].mean():.3f}", src)
out = PKG / "ledger/claims_ledger_rs.json"
out.write_text(json.dumps(L, indent=1, ensure_ascii=False))
print(out, len(L), "ids")
for i in L:
    if i["id"].startswith(("rs:sum", "rs:all", "rs:e2", "rs:r-med", "rs:frank", "rs:tests", "rs:d:")):
        print(i["id"], "=", i["value"])
