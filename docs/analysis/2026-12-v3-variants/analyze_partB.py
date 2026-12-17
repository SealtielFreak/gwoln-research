"""Pre-registered analysis of v3 Part B (prereg_v3.md section 3 + amendments 1-2): I-GWO through the v2 sweep.

Written before any Part B result was opened. It reuses the v2 test functions, imported verbatim from
../2026-12-cmenlab-sweep/analyze.py by executing its header, so the tests are identical to v2.

    .venv/bin/python -W ignore docs/analysis/2026-12-v3-variants/analyze_partB.py \
        /home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep \
        /home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v3/variants > results_partB.md

- I-GWO runs are paired by seed (42-56) and problem with the v2 runs of GWO, LNGWO and ILSMGWO in the same block.
- New pairs: I-GWO vs GWO (registered: Q1-Q3), plus I-GWO vs LNGWO and I-GWO vs ILSMGWO (descriptive). Each new pair
  is its own Holm family within suite x D x profile, so no v2 result changes.
- Same tests as v2: exact Wilcoxon signed-rank (2^15 sign flips); engineering pairs with an infeasible run use the
  exact sign test on per-seed lexicographic comparisons; groups as in v2 metrics.csv.
- Q1: on the origin group, net wins (W - L) of I-GWO vs GWO are larger at 10x5000 than at 5000x10 for >= 4 of 6 D.
- Q2: on shifted and on CEC2014, net wins <= 0 in every profile at every D (violating cells counted).
- Q3: Q1 and Q2 both hold, in the same direction as for LN (LN: Q1 and Q2 evaluated the same way from v2 tests.csv).
- Noisy functions (Quartic, XinSheYang01) are not reproducible and are reported descriptively only (amendment 1).
- 4-algorithm Friedman with Iman-Davenport per set x D x profile, next to the published 3-algorithm one.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V2DIR = HERE.parent / "2026-12-cmenlab-sweep"
V2_SWEEP, VARIANTS = Path(sys.argv[1]), Path(sys.argv[2])
_src = (V2DIR / "analyze.py").read_text()
_header = _src[: _src.index("# --- read every finished block")]
_argv = sys.argv
sys.argv = ["analyze.py", str(V2_SWEEP)]
_ns = {"__file__": str(V2DIR / "analyze.py"), "__name__": "v2header"}
exec(compile(_header, str(V2DIR / "analyze.py"), "exec"), _ns)  # noqa: S102 - our own v2 code, verbatim
sys.argv = _argv
np, pd = _ns["np"], _ns["pd"]
signed_rank_exact, sign_test_exact, a12, a12_lex = (_ns[k] for k in ("signed_rank_exact", "sign_test_exact", "a12", "a12_lex"))
holm, snap, iman_davenport, ALPHA = _ns["holm"], _ns["snap"], _ns["iman_davenport"], _ns["ALPHA"]
NEW = "I-GWO"
PAIRS = [(NEW, "GWO"), (NEW, "LNGWO"), (NEW, "ILSMGWO")]
FSETS = {"origin": ["origin"], "off-origin": ["off-origin"], "shifted": ["shifted"], "cec": ["cec"],
         "eng": ["eng-solvable", "eng-never"], "eng-solvable": ["eng-solvable"]}

v2_metrics = pd.read_csv(V2DIR / "metrics.csv")
group_of = {(r.suite, r.dimension, r.problem): r.group for r in v2_metrics.drop_duplicates(["suite", "dimension", "problem"]).itertuples()}
v2_tests = pd.read_csv(V2DIR / "tests.csv")

tests, means = [], []
for path in sorted(VARIANTS.glob("*/*/E*xP*/trial_results.csv")):
    suite, dim, prof = path.parts[-4], path.parts[-3], path.parts[-2]
    epoch = int(prof[1:].split("xP")[0])
    new = pd.read_csv(path)
    old = pd.read_csv(V2_SWEEP / suite / dim / prof / "trial_results.csv")
    trials = pd.concat([old[old.Algorithm.isin(["GWO", "LNGWO", "ILSMGWO"])], new[new.Algorithm == NEW]])
    trials = trials[~trials.Problem.isin(_ns["DUPLICATES"])]
    meta = pd.read_csv(V2_SWEEP / suite / dim / prof / "all_metrics.csv")
    eng = suite == "eng"
    for problem, runs in trials.groupby("Problem"):
        if (suite, dim, problem) not in group_of:
            continue  # not analysed in v2 (excluded cell)
        target = float(meta.loc[meta.problem == problem, "f_global"].iloc[0])
        wide = runs.pivot(index="Seed", columns="Algorithm", values="Fitness")
        assert set(wide) == {"GWO", "LNGWO", "ILSMGWO", NEW} and len(wide) == 15, (path, problem, list(wide))
        values = {a: snap(wide[a].to_numpy(float), target) for a in wide}
        for a in values:
            means.append((suite, dim, epoch, problem, a, float(np.nanmean(values[a])),
                          float(100 * (runs[runs.Algorithm == a].Feasible.astype(bool)).mean()) if eng else np.nan))
        if eng:
            feas = runs.pivot(index="Seed", columns="Algorithm", values="Feasible").astype(bool)
            cv = runs.pivot(index="Seed", columns="Algorithm", values="Constraint_Violation")
        for first, second in PAIRS:
            if eng and not (feas[first].all() and feas[second].all()):
                f1, f2 = feas[first].to_numpy(), feas[second].to_numpy()
                c1, c2 = cv[first].to_numpy(float), cv[second].to_numpy(float)
                v1, v2 = values[first], values[second]
                better = (f1 & ~f2) | (f1 & f2 & (v1 < v2)) | (~f1 & ~f2 & (c1 < c2))
                worse = (~f1 & f2) | (f1 & f2 & (v1 > v2)) | (~f1 & ~f2 & (c1 > c2))
                p, direction, test = sign_test_exact(int(better.sum()), int(worse.sum())), float(better.sum() - worse.sum()), "sign"
                F1, F2, V1, V2, C1, C2 = f1[:, None], f2[None, :], v1[:, None], v2[None, :], c1[:, None], c2[None, :]
                b = (F1 & ~F2) | (F1 & F2 & (V1 < V2)) | (~F1 & ~F2 & (C1 < C2))
                w = (~F1 & F2) | (F1 & F2 & (V1 > V2)) | (~F1 & ~F2 & (C1 > C2))
                effect = a12_lex(b, w)
            else:
                diff = values[second] - values[first]
                p, direction = signed_rank_exact(diff[~np.isnan(diff)])
                test, effect = "wilcoxon", a12(values[first], values[second])
            tests.append((suite, dim, epoch, problem, group_of[(suite, dim, problem)], f"{first} vs {second}", test, p,
                          direction, effect))

tests = pd.DataFrame(tests, columns=["suite", "dimension", "epoch", "problem", "group", "pair", "test", "p", "direction", "a12"])
tests["p_holm"] = tests.groupby(["suite", "dimension", "epoch", "pair"]).p.transform(lambda s: holm(s.to_numpy()))
sig = tests.p_holm < ALPHA
tests["outcome"] = np.where(sig & (tests.direction > 0), "W", np.where(sig & (tests.direction < 0), "L", "T"))
tests.to_csv(HERE / "tests_partB.csv", index=False)
means = pd.DataFrame(means, columns=["suite", "dimension", "epoch", "problem", "algorithm", "value", "feas_rate_pct"])
means.to_csv(HERE / "means_partB.csv", index=False)


def net_table(t: pd.DataFrame, pair: str) -> pd.DataFrame:
    s = t[t.pair == pair].assign(net=lambda d: (d.outcome == "W").astype(int) - (d.outcome == "L").astype(int))
    return s.groupby(["group", "dimension", "epoch"]).net.sum().unstack("epoch")


def questions(t: pd.DataFrame, pair: str, label: str) -> list:
    net = net_table(t, pair)
    origin = net.loc["origin"]
    q1_count = int((origin[10] > origin[5000]).sum())
    viol = {g: int((net.loc[g] > 0).to_numpy().sum()) for g in ("shifted", "cec") if g in net.index.get_level_values(0)}
    q1, q2 = q1_count >= 4, all(v == 0 for v in viol.values())
    return [(label, "Q1", f"origin net wins larger at 10x5000 than at 5000x10 in {q1_count} of {len(origin)} D", q1),
            (label, "Q2", f"cells with net wins > 0: shifted {viol.get('shifted')}, cec {viol.get('cec')}", q2)]


ln_tests = v2_tests
rows = questions(tests, "I-GWO vs GWO", "I-GWO") + questions(ln_tests, "LNGWO vs GWO", "LNGWO (v2)")
q = pd.DataFrame(rows, columns=["algorithm", "question", "evidence", "holds"])
ig = q[q.algorithm == "I-GWO"].set_index("question").holds
lnq = q[q.algorithm == "LNGWO (v2)"].set_index("question").holds
q.loc[len(q)] = ("I-GWO", "Q3", f"I-GWO Q1={ig.Q1}, Q2={ig.Q2}; LNGWO Q1={lnq.Q1}, Q2={lnq.Q2}",
                 bool(ig.Q1 and ig.Q2 and lnq.Q1 and lnq.Q2))
q.to_csv(HERE / "questions_partB.csv", index=False)

# 4-algorithm Friedman (ranks of the mean value; engineering: feasibility rate first, then mean, average ranks)
m = means.merge(pd.DataFrame([(k[0], k[1], k[2], g) for k, g in group_of.items()],
                             columns=["suite", "dimension", "problem", "group"]), on=["suite", "dimension", "problem"])
m["rank"] = m.groupby(["suite", "dimension", "epoch", "problem"]).value.rank(na_option="bottom")
for _, g in m[m.suite == "eng"].groupby(["suite", "dimension", "epoch", "problem"]):
    keys = list(zip(-g.feas_rate_pct.round(9), g.value.round(12)))
    pos = {k: i for i, k in enumerate(sorted(set(keys)))}
    m.loc[g.index, "rank"] = pd.Series([pos[k] for k in keys], index=g.index, dtype=float).rank(method="average")
fr = []
for name, members in FSETS.items():
    for (dim, epoch), rows_ in m[m.group.isin(members)].groupby(["dimension", "epoch"]):
        wide = rows_.pivot_table(index="problem", columns="algorithm", values="rank")
        stat, p = iman_davenport(wide)
        fr.append((name, dim, f"{epoch}x{50000 // epoch}", len(wide), *[round(wide[a].mean(), 2) for a in ("LNGWO", "ILSMGWO", "GWO", NEW)], stat, p))
fr = pd.DataFrame(fr, columns=["set", "D", "profile", "problems", "rank LN", "rank ILS", "rank GWO", "rank I-GWO", "F_ID", "p"])
fr.to_csv(HERE / "friedman4_partB.csv", index=False)

wtl = lambda s: f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"  # noqa: E731
print("# v3 Part B: I-GWO through the v2 sweep (pre-registered questions)\n")
for r in q.itertuples():
    print(f"- {r.algorithm} {r.question}: {r.evidence} -> holds: {r.holds}")
for pair in tests.pair.unique():
    print(f"\n## {pair}: W/T/L summed over D (summary) by group and profile\n")
    piv = tests[tests.pair == pair].pivot_table(index="group", columns="epoch", values="outcome", aggfunc=wtl)
    print("| group | " + " | ".join(map(str, piv.columns)) + " |\n|" + "---|" * (len(piv.columns) + 1))
    for g, r in piv.iterrows():
        print(f"| {g} | " + " | ".join(map(str, r.values)) + " |")
print(f"\nTests: {len(tests)}; blocks: {tests.groupby(['suite', 'dimension', 'epoch']).ngroups}")
