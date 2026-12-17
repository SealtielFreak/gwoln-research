"""Claims ledger for manuscript v2, built only from the cmenlab sweep analysis.

    .venv/bin/python docs/manuscript/ledger/build_ledger_v2.py

Reads docs/analysis/2026-12-cmenlab-sweep/{tests,metrics,friedman}.csv; writes claims_ledger_v2.json and
ledger_v2_summary.md next to this script. Writers cite ids as <!-- L:<id> -->.

Id scheme (profiles as E x N, e.g. 5000x10; pairs LN-GWO, ILS-GWO, ILS-LN; groups origin, off-origin,
unverified, noisy, degenerate, shifted, cec, eng-solvable, eng-never):
  wtl:<pair>:<group>:<D>:<profile>        "W/T/L" per dimension and profile (Holm)
  wtl-sum:<pair>:<group>:<profile>        "W/T/L" summed over D (summary only; never presented as one test)
  wtl-sum:<pair>:<group>:all               summed over D and profiles
  a12:<pair>:<group>:<D>:<profile>        median Vargha-Delaney A12
  friedman:<suite>:<D>:<profile>          "rank LN / rank ILS / rank GWO; F_ID; p"
  feas:<algorithm>:<profile>               mean feasibility rate over the 15 solvable engineering problems (%)
  matched:LN-GWO:<unshifted|shifted>:<D|all>:<profile>   W/T/L on the 8 functions present in both suites
  outcome:<pair>:<problem>:<profile>       W, T or L for one problem (problem name as in metrics.csv)
  err:<algorithm>:<problem>:<profile>      median error to f* (math/shifted/cec) or median penalized value (eng)
  succ:<algorithm>:<problem>:<profile>     success rate (% runs within 1e-8 of f*; eng: feasibility rate)
  ceiling:<pair>:<group>:<profile|all>     "k of n ties": ties where both algorithms reached f* in all 15 runs
  count:<...>                              inventory counts
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / "docs/analysis/2026-12-cmenlab-sweep"
NFE = 50_000
SHORT = {"LNGWO vs GWO": "LN-GWO", "ILSMGWO vs GWO": "ILS-GWO", "ILSMGWO vs LNGWO": "ILS-LN"}
tests = pd.read_csv(SRC / "tests.csv")
metrics = pd.read_csv(SRC / "metrics.csv")
friedman = pd.read_csv(SRC / "friedman.csv")
tests["profile"] = tests.epoch.astype(str) + "x" + (NFE // tests.epoch).astype(str)
metrics["profile"] = metrics.epoch.astype(str) + "x" + (NFE // metrics.epoch).astype(str)
entries = []


def add(id_, value, source):
    entries.append({"id": id_, "value": value, "source": source})


def wtl(s):
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


src_t = "docs/analysis/2026-12-cmenlab-sweep/tests.csv"
for (pair, group, dim, prof), s in tests.groupby(["pair", "group", "dimension", "profile"]):
    add(f"wtl:{SHORT[pair]}:{group}:{dim}:{prof}", wtl(s.outcome), src_t)
    add(f"a12:{SHORT[pair]}:{group}:{dim}:{prof}", round(float(s.a12.median()), 2), src_t)
for (pair, group, prof), s in tests.groupby(["pair", "group", "profile"]):
    add(f"wtl-sum:{SHORT[pair]}:{group}:{prof}", wtl(s.outcome), src_t + " (summed over D)")
for (pair, group), s in tests.groupby(["pair", "group"]):
    add(f"wtl-sum:{SHORT[pair]}:{group}:all", wtl(s.outcome), src_t + " (summed over D and profiles)")
matched = pd.read_csv(SRC / "matched.csv")
matched["profile"] = matched.epoch.astype(str) + "x" + (NFE // matched.epoch).astype(str)
for (ver, dim, prof), s in matched.groupby(["version", "dimension", "profile"]):
    add(f"matched:LN-GWO:{ver}:{dim}:{prof}", wtl(s.outcome), "docs/analysis/2026-12-cmenlab-sweep/matched.csv")
for (ver, prof), s in matched.groupby(["version", "profile"]):
    add(f"matched:LN-GWO:{ver}:all:{prof}", wtl(s.outcome), "matched.csv (summed over D)")
for r in tests.itertuples():
    add(f"outcome:{SHORT[r.pair]}:{r.problem}:{r.profile}", r.outcome, src_t)
for r in metrics.itertuples():
    eng_row = r.suite == "eng"
    add(f"err:{r.algorithm}:{r.problem}:{r.profile}", float(f"{(r.median if eng_row else r.err_median):.4g}"),
        "metrics.csv " + ("median (penalized)" if eng_row else "err_median"))
    add(f"succ:{r.algorithm}:{r.problem}:{r.profile}", round(float(r.feas_rate_pct if eng_row else r.success_rate_pct), 1),
        "metrics.csv " + ("feas_rate_pct" if eng_row else "success_rate_pct"))
for r in friedman.itertuples():
    add(f"friedman:{r.suite}:{r.D}:{r.profile}",
        f"{r._5:.2f} / {r._6:.2f} / {r._7:.2f}; F_ID = {r.F_ID:.2f}; p = {r.p:.3g}", "docs/analysis/2026-12-cmenlab-sweep/friedman.csv")
eng = metrics[metrics.suite == "eng"]
for (alg, prof), s in eng[eng.group == "eng-solvable"].groupby(["algorithm", "profile"]):
    add(f"feas:{alg}:{prof}", round(float(s.feas_rate_pct.mean()), 1), "metrics.csv (eng-solvable, mean over 15 problems)")
never = sorted(p.removeprefix("Enoppy_") for p, v in eng.groupby("problem").feas_rate_pct.max().items() if v == 0)
add("eng:never-feasible", ", ".join(never), "metrics.csv (feas_rate_pct = 0 for every algorithm and profile)")
# ceiling ties: T outcomes where both algorithms reached f* (within 1e-8) in all 15 runs (not defined for eng)
sr = metrics.set_index(["suite", "dimension", "epoch", "problem", "algorithm"]).success_rate_pct
ALG_OF = {"LNGWO": "LNGWO", "GWO": "GWO", "ILSMGWO": "ILSMGWO"}
tie = tests[(tests.outcome == "T") & (tests.suite != "eng")].copy()
both = [sr.get((r.suite, r.dimension, r.epoch, r.problem, a), 0) == 100 and sr.get((r.suite, r.dimension, r.epoch, r.problem, b_), 0) == 100
        for r in tie.itertuples() for a, b_ in [r.pair.split(" vs ")]]
tie["ceiling"] = both
for (pair, group, prof), s_ in tie.groupby(["pair", "group", "profile"]):
    add(f"ceiling:{SHORT[pair]}:{group}:{prof}", f"{int(s_.ceiling.sum())} of {len(s_)} ties", src_t + " + metrics.csv success_rate_pct")
for pair, s_ in tie.groupby("pair"):
    add(f"ceiling:{SHORT[pair]}:all", f"{int(s_.ceiling.sum())} of {len(s_)} ties", src_t + " + metrics.csv (non-eng, all D and profiles)")
# robustness of the confirmatory headline: one Holm (and one BH) over all LN-vs-GWO tests at 5000x10
import numpy as np
def holm_p(p):
    order = np.argsort(p); m = len(p); adj = np.empty(m); run = 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (m - k) * p[i])); adj[i] = run
    return adj
def bh_p(p):
    order = np.argsort(p)[::-1]; m = len(p); adj = np.empty(m); run = 1.0
    for k, i in enumerate(order):
        run = min(run, p[i] * m / (m - k)); adj[i] = run
    return adj
EVID = ["origin", "off-origin", "shifted", "cec", "eng-solvable"]
conf = tests[(tests.pair == "LNGWO vs GWO") & (tests.profile == "5000x10")]
for name, sub in [("evidence", conf[conf.group.isin(EVID)]), ("all", conf)]:
    sign = np.sign(sub.direction.to_numpy())
    for method, adj in [("holm", holm_p(sub.p.to_numpy())), ("bh", bh_p(sub.p.to_numpy()))]:
        sig = adj < 0.05
        out = np.where(sig & (sign > 0), "W", np.where(sig & (sign < 0), "L", "T"))
        add(f"global-{method}:LN-GWO:{name}:5000x10", f"{(out == 'W').sum()}/{(out == 'T').sum()}/{(out == 'L').sum()} of {len(sub)}",
            src_t + f" (one {method} over the pooled tests; groups {name})")
        if method == "holm" and name == "evidence":
            for g in EVID:
                o = out[(sub.group == g).to_numpy()]
                add(f"global-holm:LN-GWO:{g}:5000x10", f"{(o == 'W').sum()}/{(o == 'T').sum()}/{(o == 'L').sum()}", src_t)
    add(f"directions:LN-GWO:{name}:5000x10", f"{(sign > 0).sum()} favor LN / {(sign < 0).sum()} favor GWO / {(sign == 0).sum()} zero",
        src_t + " (uncorrected sign of the paired difference)")
# tie classes: ceiling (both 100% success), floor-like (both 0% success and |A12 - 0.5| < 0.1), unresolved
tie2 = tie.copy()
tie2["floorlike"] = [sr.get((r.suite, r.dimension, r.epoch, r.problem, a), 1) == 0 and sr.get((r.suite, r.dimension, r.epoch, r.problem, b_), 1) == 0
                     and abs(r.a12 - 0.5) < 0.1 for r in tie2.itertuples() for a, b_ in [r.pair.split(" vs ")]]
for (pair, group, prof), s_ in tie2[tie2.group.isin(EVID[:4])].groupby(["pair", "group", "profile"]):
    c, f_ = int(s_.ceiling.sum()), int((s_.floorlike & ~s_.ceiling).sum())
    add(f"tieclass:{SHORT[pair]}:{group}:{prof}", f"{c} ceiling / {f_} floor-like / {len(s_) - c - f_} unresolved of {len(s_)} ties",
        src_t + " + metrics.csv success_rate_pct")
for pair, s_ in tie2[tie2.group.isin(EVID[:4])].groupby("pair"):
    add(f"ceiling:{SHORT[pair]}:evidence:all", f"{int(s_.ceiling.sum())} of {len(s_)} ties", "origin, off-origin, shifted, cec; all D and profiles")
# sensitivity of engineering to the feasibility tolerance (search uses 1e-4 for equalities; analysis 1e-6)
SENS = SRC / "sensitivity_cv1e-4"
if SENS.exists():
    t1 = pd.read_csv(SENS / "tests.csv"); m1 = pd.read_csv(SENS / "metrics.csv")
    e0, e1 = tests[tests.suite == "eng"], t1[t1.suite == "eng"]
    mm = e0.merge(e1, on=["dimension", "epoch", "problem", "pair"])
    add("tol:eng-outcomes-changed", f"{int((mm.outcome_x != mm.outcome_y).sum())} of {len(mm)}", "sensitivity_cv1e-4/tests.csv vs tests.csv")
    ml = e0[e0.pair == "LNGWO vs GWO"].merge(e1[e1.pair == "LNGWO vs GWO"], on=["dimension", "epoch", "problem", "pair"])
    add("tol:changed:LN-GWO", f"{int((ml.outcome_x != ml.outcome_y).sum())} of {len(ml)}", "sensitivity_cv1e-4/tests.csv vs tests.csv (engineering rows, LNGWO vs GWO)")
    for pair in SHORT:
        add(f"tol:{SHORT[pair]}:eng:cv1e-4", wtl(e1[e1.pair == pair].outcome), "sensitivity_cv1e-4/tests.csv (all profiles)")
    nv = sorted(p.removeprefix("Enoppy_") for p, v in m1[m1.suite == "eng"].groupby("problem").feas_rate_pct.max().items() if v == 0)
    add("tol:never-feasible:cv1e-4", ", ".join(nv), "sensitivity_cv1e-4/metrics.csv")
    m2 = m1[(m1.suite == "eng") & m1.algorithm.isin(["LNGWO", "GWO"])]
    nv2 = sorted(p.removeprefix("Enoppy_") for p, v in m2.groupby("problem").feas_rate_pct.max().items() if v == 0)
    add("tol:never-feasible:cv1e-4:LN-GWO", ", ".join(nv2), "sensitivity_cv1e-4/metrics.csv (LNGWO and GWO only)")
# --- v3 Part A (pre-registered replication), if analysed ---
V3 = HERE.parents[2] / "docs/analysis/2026-12-v3-replication"
if (V3 / "hypotheses.csv").exists():
    src3 = "docs/analysis/2026-12-v3-replication/"
    hyp = pd.read_csv(V3 / "hypotheses.csv")
    for r in hyp.itertuples():
        add(f"v3:{r.hypothesis}:{r.profile}", f"{r.cells} cells; delta>0 {r._5}, delta<0 {r._6}, zero {r.zero}; median delta "
            f"{r.median_delta:.3f}; p = {r.p:.3g}; adjusted p = {r.p_adj:.3g}; reject H0: {r.reject_H0}", src3 + "hypotheses.csv")
    c3 = pd.read_csv(V3 / "cells.csv")
    c3["profile"] = c3.epoch.astype(str) + "x" + (NFE // c3.epoch).astype(str)
    S3 = {"LNGWO vs GWO": "LN-GWO", "ILSMGWO vs GWO": "ILS-GWO", "ILSMGWO vs LNGWO": "ILS-LN", "I-GWO vs GWO": "IGWO-GWO",
          "LNGWO vs I-GWO": "LN-IGWO"}
    for (pair, ver, dim, prof), g in c3.groupby(["pair", "version", "dimension", "profile"]):
        add(f"v3:wtl:{S3[pair]}:{ver}:{dim}:{prof}", wtl(g.outcome), src3 + "cells.csv (Holm over the 8 functions)")
    for (pair, ver, prof), g in c3.groupby(["pair", "version", "profile"]):
        add(f"v3:wtl-sum:{S3[pair]}:{ver}:{prof}", wtl(g.outcome), src3 + "cells.csv (summed over D)")
        add(f"v3:a12:{S3[pair]}:{ver}:{prof}", round(float(g.a12.median()), 2), src3 + "cells.csv (median over 48 cells)")
        add(f"v3:ci-excludes-half:{S3[pair]}:{ver}:{prof}", f"{int(((g.a12_lo > 0.5) | (g.a12_hi < 0.5)).sum())} of {len(g)}",
            src3 + "cells.csv (bootstrap 95% CI of A12 excludes 0.5)")
        t = g[g.outcome == "T"]
        add(f"v3:tieclass:{S3[pair]}:{ver}:{prof}", f"{int((t.tie_class == 'ceiling').sum())} ceiling / "
            f"{int((t.tie_class == 'floor').sum())} floor / {int((t.tie_class == 'unresolved').sum())} unresolved of {len(t)} ties",
            src3 + "cells.csv (registered floor rule; uninformative, see prereg_v3_results_notes.md)")
    add("v3:dist-centre:moved", 0.318, "post hoc; moved_bounds.csv; mean |x*_d - centre_d| / w")
    add("v3:dist-centre:shifted", 0.199, "post hoc; shift_vectors.csv; mean |x*_d - centre_d| / w")
    add("v3:runs-per-cell", 30, "prereg_v3.md; cmenlab report")
cells = metrics.drop_duplicates(["suite", "dimension", "problem"])
for suite, s in cells.groupby("suite"):
    add(f"count:cells:{suite}", int(len(s)), "metrics.csv")
for (group, dim), s in cells.groupby(["group", "dimension"]):
    add(f"count:cells:{group}:{dim}", int(len(s)), "metrics.csv")
add("count:tests", int(len(tests)), src_t)
add("count:tests:sign", int((tests.test == "sign").sum()), src_t)
# scope narrowed to GWO_LN vs GWO: counts for that pair only
lg = tests[tests.pair == "LNGWO vs GWO"]
add("count:tests:LN-GWO", int(len(lg)), src_t + " (pair LNGWO vs GWO)")
add("count:signtests:LN-GWO", int((lg.test != "wilcoxon").sum()), src_t + " (pair LNGWO vs GWO, engineering pairs with at least one infeasible run: exact sign test)")
add("count:trials-per-cell", 15, "metrics.csv n_trials")
add("count:nfe", int(metrics.mean_nfe.max()), "metrics.csv mean_nfe (all equal)")
assert metrics.mean_nfe.nunique() == 1 and metrics.n_trials.nunique() == 1


# --- v3 Part B (I-GWO through the v2 sweep), if analysed ---
VB = HERE.parents[2] / "docs/analysis/2026-12-v3-variants"
if (VB / "tests_partB.csv").exists():
    srcb = "docs/analysis/2026-12-v3-variants/"
    tb = pd.read_csv(VB / "tests_partB.csv")
    tb["profile"] = tb.epoch.map(lambda e: f"{int(e)}x{50000 // int(e)}")
    SB = {"I-GWO vs GWO": "IGWO-GWO", "I-GWO vs LNGWO": "IGWO-LN", "I-GWO vs ILSMGWO": "IGWO-ILS"}
    tb = tb[tb.pair.isin(SB)]
    for (pair, grp, dim, prof), g in tb.groupby(["pair", "group", "dimension", "profile"]):
        add(f"v3b:wtl:{SB[pair]}:{grp}:{str(dim).rstrip('D')}:{prof}", wtl(g.outcome), srcb + "tests_partB.csv (Holm per suite x D x profile x pair)")
    for (pair, grp, prof), g in tb.groupby(["pair", "group", "profile"]):
        add(f"v3b:wtl-sum:{SB[pair]}:{grp}:{prof}", wtl(g.outcome), srcb + "tests_partB.csv (summed over D)")
        add(f"v3b:a12:{SB[pair]}:{grp}:{prof}", round(float(g.a12.median()), 2), srcb + "tests_partB.csv (median over problems and D)")
    for r in pd.read_csv(VB / "questions_partB.csv").itertuples():
        add(f"v3b:{r.question}:{r.algorithm}", f"{r.evidence} -> holds: {r.holds}", srcb + "questions_partB.csv (registered)")
    fr = pd.read_csv(VB / "friedman4_partB.csv")
    for r in fr.itertuples():
        add(f"v3b:friedman4:{r.set}:{str(r.D).rstrip('D')}:{r.profile}",
            f"{r._5:.2f} / {r._6:.2f} / {r._7:.2f} / {r._8:.2f}; F_ID = {r.F_ID:.2f}; p = {r.p:.3g}",
            srcb + "friedman4_partB.csv (ranks LN / ILS / GWO / I-GWO)")
    add("v3b:tests", len(pd.read_csv(VB / "tests_partB.csv")), srcb + "tests_partB.csv")

(HERE / "claims_ledger_v2.json").write_text(json.dumps(entries, indent=1, ensure_ascii=False))
lines = ["# Ledger v2 summary (generated by build_ledger_v2.py; do not edit)", "", f"{len(entries)} entries.", ""]
for pair in SHORT.values():
    lines += [f"## {pair}: W/T/L summed over D (summary only)", "", "| group | " + " | ".join(sorted(
        tests.profile.unique(), key=lambda p: int(p.split('x')[0]))) + " | all |", "|---" * (tests.profile.nunique() + 2) + "|"]
    for group in ("origin", "off-origin", "unverified", "noisy", "degenerate", "shifted", "cec", "eng-solvable", "eng-never"):
        ids = {e["id"]: e["value"] for e in entries}
        row = [ids.get(f"wtl-sum:{pair}:{group}:{p}", "") for p in sorted(tests.profile.unique(), key=lambda p: int(p.split('x')[0]))]
        lines.append(f"| {group} | " + " | ".join(row) + f" | {ids.get(f'wtl-sum:{pair}:{group}:all', '')} |")
    lines.append("")
lines += ["Engineering problems never feasible: " + ", ".join(never)]
(HERE / "ledger_v2_summary.md").write_text("\n".join(lines) + "\n")
print(len(entries), "entries")
