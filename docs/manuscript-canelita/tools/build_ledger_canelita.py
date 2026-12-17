"""Scope 2026-12-16 (decisions/alcance_ilsmgwo_vs_gwo.md): only ILSMGWO vs GWO from v4; Friedman/post hoc over
ablation variants, unpaired counts and paired-test ids were removed (old builder: decisions/build_ledger_canelita_before_alcance.py.txt).
Citable ids for the post-hoc analyses (P1-P3). Values are strings, as in claims_ledger_v3.json.

    .venv/bin/python docs/manuscript-canelita/tools/build_ledger_canelita.py

auc:<suite>:<D>:<profile>:<algo>            AUC of the ECDF (3 decimals)
auc-diff:<suite>:<D>:<profile>              AUC(ILSMGWO) - AUC(GWO) (3 decimals)
auc-count:<suite>:<profile>:<ilsm|gwo|tie>  number of D with diff > 0.02 / < -0.02 / within (threshold frozen in P1)
auc-count:<suite>:all:<ilsm|gwo|tie>        same over all D x profile blocks of the suite
auc-best:<suite>:<D>:<profile>              algorithm with the highest AUC
sl:<suite>:<D>:<profile>                    "k/m/e" problems with lower median for ILSMGWO / GWO / equal
sl-p:<suite>:<D>:<profile>                  Holm-adjusted p (3 significant decimals)
sl-sig:<suite>                              cells with p_holm < 0.05, sl-cells:<suite> number of cells
sl-sig-ilsm:<suite> / sl-sig-gwo:<suite>    of those, cells where ILSMGWO / GWO has more lower medians
fr-p:<suite>:<D>:<profile>                  Friedman p ; fr-id-p: Iman-Davenport p
fr-rank:<suite>:<D>:<profile>:<algo>        average rank (2 decimals)
fr-first:<suite>:<algo>                     cells where <algo> has the best (lowest) average rank
ph-sig:<suite>:<algo>                       cells where the Holm post-hoc says ILSMGWO better than <algo>
ph-sig-worse:<suite>:<algo>                 cells where the post-hoc difference is significant with ILSMGWO worse
ph-cells:<suite>                            cells
unp-wtl:<suite>:<D>:<profile>               unpaired rank-sum W/T/L ILSMGWO vs GWO (skill script; evaluation only)
unp-wtl-sum:<suite>                         summed over the suite (evaluation only)
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
G = ROOT / "docs/manuscript-canelita/results/generated"
OUT = ROOT / "docs/manuscript-canelita/ledger/claims_ledger_canelita.json"
TIE = 0.02
led = []


def add(id_, value, source):
    led.append({"id": id_, "value": str(value), "source": source})


def prof(p):
    return p[1:].replace("xP", "x")


auc_f = G / "anytime/auc_all.csv"
if auc_f.exists():
    rows = [pd.read_csv(f).assign(suite=f.parts[-4], dim=f.parts[-3], profile=f.parts[-2])
            for f in sorted((G / "anytime").glob("*/*/*/auc.csv"))]
    auc = pd.concat(rows)
    src = "results/generated/anytime/<suite>/<D>/<profile>/auc.csv"
    for r in auc.itertuples():
        add(f"auc:{r.suite}:{r.dim}:{prof(r.profile)}:{r.algorithm}", f"{r.auc:.3f}", src)
    piv = auc.pivot_table(index=["suite", "dim", "profile"], columns="algorithm", values="auc")
    for (s, d, p), r in piv.iterrows():
        add(f"auc-diff:{s}:{d}:{prof(p)}", f"{r.ILSMGWO - r.GWO:.3f}", src)
    piv["diff"] = piv.ILSMGWO - piv.GWO
    piv["cls"] = piv["diff"].map(lambda x: "ilsm" if x > TIE else ("gwo" if x < -TIE else "tie"))
    for (s, p), g in piv.groupby(level=["suite", "profile"]):
        for c in ("ilsm", "gwo", "tie"):
            add(f"auc-count:{s}:{prof(p)}:{c}", int((g.cls == c).sum()), src)
    for s, g in piv.groupby(level="suite"):
        for c in ("ilsm", "gwo", "tie"):
            add(f"auc-count:{s}:all:{c}", int((g.cls == c).sum()), src)
        add(f"auc-blocks:{s}", len(g), src)

sl = pd.read_csv(G / "suite_level_signed_rank.csv")
src = "results/generated/suite_level_signed_rank.csv"
for r in sl.itertuples():
    k = f"{r.suite}:{r.dim}:{prof(r.profile)}"
    add(f"sl:{k}", f"{r.ilsm_lower}/{r.gwo_lower}/{r.equal}", src)
    add(f"sl-p:{k}", f"{r.p_holm:.3g}", src)
for s, g in sl.groupby("suite"):
    sig = g[g.p_holm < 0.05]
    add(f"sl-sig:{s}", len(sig), src)
    add(f"sl-cells:{s}", len(g), src)
    add(f"sl-sig-ilsm:{s}", int((sig.ilsm_lower > sig.gwo_lower).sum()), src)
    add(f"sl-sig-gwo:{s}", int((sig.ilsm_lower < sig.gwo_lower).sum()), src)
    # power floor: smallest exact two-sided signed-rank p with n problems, times the Holm family size
    n = int(g.n_problems.min())
    add(f"sl-nmin:{s}", n, src)
    add(f"sl-floor:{s}", f"{min(1.0, 2 / 2 ** n * len(g)):.3g}", src + " (2/2^n x cells)")

# schedule shape (proposal/gwo_budget_sweep_2145c99.py, ILSMGWO.evolve: t = 1..T, T = E - 1)
import numpy as np  # noqa: E402
src = "proposal/gwo_budget_sweep_2145c99.py (ILSMGWO schedule, computed)"
for E in [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]:
    T = E - 1
    t = np.arange(1, T + 1, dtype=float)
    a = 2 * (1 - (t / T) ** np.log(t + 1))
    add(f"sched-a-gt1-pct:{E}", f"{100 * (a > 1).mean():.0f}", src)
    add(f"sched-a-first:{E}", f"{a[0]:.3f}", src)
    add(f"sched-a-mid:{E}", f"{a[(T - 1) // 2]:.3f}", src)

# design facts (versions_v4.json / versions_v5.json, raw data layout)
v4full = json.loads((ROOT / "docs/manuscript-canelita/results/raw/versions_v4.json").read_text())
v4 = dict(v4full["design"], _packages=v4full["packages"], _python=v4full["python"])
src = "results/raw/versions_v4.json (design)"
add("design:shift-seed", v4["shift_seed"], src)
add("design:trials", v4["trials"], src)
add("design:seeds", v4["seeds"], src)
add("design:profiles", len(v4["profiles"]), src)
add("design:nfe", "50,000", "runs.csv NFE column (all runs end at 50000)")
add("design:tol-fstar", "1e-8", "docs/manuscript/make_appendix_v3.py TOL (error below shown as 0)")
add("design:shifted-base-functions", 11, "v4 shifted/<D>/*/runs.csv (11 base functions)")
add("design:memory-H", 6, "proposal/gwo_budget_sweep_2145c99.py memory_size default")
add("design:cauchy-scale", "0.1", "proposal/gwo_budget_sweep_2145c99.py randc")
code = "proposal/gwo_budget_sweep_2145c99.py (ILSMGWO)"
add("design:memory-init", "0.5", code + " np.full(..., 0.5)")
add("design:f-cap", "1", code + " randc np.minimum(f, 1.0)")
add("design:leaders", 3, code + " ranked(): 3 best")
add("design:A-factor", 2, code + " A = 2 * fA * a * (2r - 1)")
add("design:C-factor", 4, code + " C = 4 * fC * r")
add("design:commit-v4", "2145c99", "results/raw/versions_v4.json")
for name, ver in v4.get("_packages", {}).items():
    add(f"design:pkg:{name}", ver, "results/raw/versions_v4.json packages")
add("design:python", v4["_python"], "results/raw/versions_v4.json python")
add("design:alpha", "0.05", "docs/analysis/2026-12-15-ilsmgwo/analyze.py ALPHA; decisions/analisis_posthoc_congelados.md")
for k, v in {"negligible": "0.06", "small": "0.14", "medium": "0.21"}.items():
    add(f"design:a12-{k}", v, ".claude/skills/canelita/references/statistics-checklist.md (|A12-0.5| thresholds)")
add("design:p1-targets", 51, "decisions/analisis_posthoc_congelados.md P1 (anytime_ecdf.py defaults)")
add("design:p1-target-high", "1e2", "decisions/analisis_posthoc_congelados.md P1")
add("design:p1-target-low", "1e-8", "decisions/analisis_posthoc_congelados.md P1")
add("design:auc-tie", f"{TIE}", "decisions/analisis_posthoc_congelados.md P1")
add("design:os", (ROOT / "docs/manuscript-canelita/results/raw/os.txt").read_text().splitlines()[1].split("=")[1].strip('"'),
    "results/raw/os.txt")
add("design:profile-list", ", ".join(f"{e}×{p}" for e, p in sorted(v4["profiles"])), "results/raw/versions_v4.json profiles")

# E2: same function unshifted vs shifted (results/generated/e2_shift_same_function.csv)
e2f = G / "e2_shift_same_function.csv"
if e2f.exists():
    e2 = pd.read_csv(e2f)
    src = "results/generated/e2_shift_same_function.csv"
    add("e2:cells", len(e2), src)
    add("e2:functions", e2.fun.nunique(), src)
    for c in ("mejora", "igual", "empeora"):
        add(f"e2:{c}", int((e2.change == c).sum()), src)
    for suite in ("math", "shifted"):
        v = e2[f"outcome_{suite}"]
        add(f"e2:wtl:{suite}", f"{(v == 'W').sum()}/{(v == 'T').sum()}/{(v == 'L').sum()}", src)
        add(f"e2:a12:{suite}", f"{e2[f'A12_{suite}'].mean():.3f}", src)
    add("e2:L-to-W", int(((e2.outcome_math == "L") & (e2.outcome_shifted == "W")).sum()), src)

if e2f.exists():
    src = "results/generated/e2_shift_same_function.csv"
    for a in "WTL":
        for b in "WTL":
            add(f"e2:cross:{a}:{b}", int(((e2.outcome_math == a) & (e2.outcome_shifted == b)).sum()), src)
    for d, g in e2.groupby("dimension"):
        add(f"e2:mejora:{d}", int((g.change == "mejora").sum()), src)
        add(f"e2:empeora:{d}", int((g.change == "empeora").sum()), src)
        add(f"e2:cells:{d}", len(g), src)
        add(f"e2:a12:math:{d}", f"{g.A12_math.mean():.3f}", src)
        add(f"e2:a12:shifted:{d}", f"{g.A12_shifted.mean():.3f}", src)
if auc_f.exists():
    src = "results/generated/anytime/<suite>/<D>/<profile>/auc.csv"
    for (su, d), g in piv.groupby(level=["suite", "dim"]):
        for cl in ("ilsm", "gwo", "tie"):
            add(f"auc-count:{su}:{d}:{cl}", int((g.cls == cl).sum()), src)
# M-9 corrected: fraction of CEC runs with final error <= 1e2 (results/generated/cec_below_1e2.csv)
cb = G / "cec_below_1e2.csv"
if cb.exists():
    cbd = pd.read_csv(cb)
    for r in cbd.itertuples():
        add(f"cec-below-1e2:{r.dim}:{prof(r.profile)}:{r.algorithm}", f"{r.frac:.2f}", str(cb.relative_to(ROOT)))
    for alg, g in cbd.groupby("algorithm"):
        add(f"cec-below-1e2:min:{alg}", f"{g.frac.min():.2f}", str(cb.relative_to(ROOT)))
        add(f"cec-below-1e2:max:{alg}", f"{g.frac.max():.2f}", str(cb.relative_to(ROOT)))
# hitting depth in CEC: share of the 51 targets reached at the end (mean ECDF final value), per block
for f in sorted((G / "anytime/cec").glob("*/*/ecdf.csv")):
    e = pd.read_csv(f)
    last = e.loc[e.groupby("algorithm").budget.idxmax()].set_index("algorithm").ecdf
    for alg in ("ILSMGWO", "GWO"):
        add(f"ecdf-final:cec:{f.parts[-3]}:{prof(f.parts[-2])}:{alg}", f"{last[alg]:.3f}", str(f.relative_to(ROOT)))
# literature protocol values (citations/citation-log.csv, liang2013cec2014, verified)
add("lit:cec2014-runs", 51, "citations/citation-log.csv liang2013cec2014")
add("lit:cec2014-maxfes", "10000·D", "citations/citation-log.csv liang2013cec2014")
# M-7
T = 4999
add("sched-a-90:5000", f"{2 * (1 - (round(0.9 * T) / T) ** np.log(round(0.9 * T) + 1)):.2f}", "computed, T = 4999, t = round(0.9 T)")
# M-11: matched-pairs rank-biserial of per-problem medians (suite level)
src = "results/generated/suite_level_effect.csv"
sle = G / "suite_level_effect.csv"
if sle.exists():
    for r in pd.read_csv(sle).itertuples():
        add(f"sl-effect:{r.suite}:{r.dim}:{prof(r.profile)}", f"{r.rbc:.2f}", src)

OUT.parent.mkdir(exist_ok=True)
OUT.write_text(json.dumps(led, indent=0, ensure_ascii=False))
print(len(led), "entries ->", OUT)
