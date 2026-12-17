"""Claims ledger for manuscript v3 (ILSMGWO vs GWO plus ablation), built only from the 2026-12-15 analysis and the runs.

    .venv/bin/python docs/manuscript/ledger/build_ledger_v3.py

Reads docs/analysis/2026-12-15-ilsmgwo/tests.csv, the v4 run (ILSMGWO, GWO; LNGWO rows are ignored), and
docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv. Writes claims_ledger_v3.json (list of {id, value, source})
and ledger_v3_summary.md next to this script. Writers cite ids as <!-- L:<id> -->.

Notation: <contrast> in main, schedule_only, memory_total, adaptation, cauchy, schedule_mem, schedule_nomem, invariant (full_check is not given ids);
<sg> (suite-or-group) in shifted, cec, eng, math-all, origin, off-origin, unverified; <D> as in the data (10D ... 120D,
eng: fixed); <profile> = EPOCHxPOP, e.g. 100x500 (EPOCH*POP = 50000); <algorithm> in ILSMGWO, GWO.
W/T/L is always counted from the first arm's side of the contrast.

  wtl:<contrast>:<sg>:<D>:<profile>        "W/T/L" of one (suite or group, D, profile) cell (Holm in tests.csv)
  wtl-sum:<contrast>:<sg>:<profile>        "W/T/L" summed over D (summary, not one test)
  wtl-sum:<contrast>:<sg>:all              "W/T/L" summed over D and profiles
  wtl-d:<contrast>:<sg>:<D>                "W/T/L" summed over profiles for one D (summary)
  a12:<contrast>:<sg>:<D>:<profile>        median Vargha-Delaney A12 over the problems of the cell (3 decimals)
  a12-mean:<contrast>:<sg>:all             mean A12 over all tests of the suite or group (3 decimals)
  outcome:main:<problem>:<profile>         W, T or L of one problem (problem name as in the data)
  err:<algorithm>:<problem>:<profile>      median error to f* (math, shifted, cec; all_metrics err_median; when f* is
                                           not declared the median objective value is given); eng: median of the
                                           objective over feasible runs, or "none feasible"
  succ:<algorithm>:<problem>:<profile>     success rate (% runs within 1e-8 of f*; "n/a" when f* is not declared)
  feas:<algorithm>:<problem>:<profile>     feasibility rate (%), engineering problems
  feas-mean:<algorithm>:<profile>          mean feasibility rate over the 20 tested engineering problems (%)
  eng-never:<profile>                      engineering problems where neither algorithm had a feasible run
  eng-duplicate                            RobotGripperProblem: duplicate of SCPP, excluded from all tests
  hit:<algorithm>:<group>:all|<profile>    mean success_rate_pct over unshifted math cells (group origin or off-origin;
                                           all D, and all profiles or one profile), v4 all_metrics.csv
  runtime:<algorithm>:<suite>:<profile>    mean Runtime_s per run, v4 trial_results.csv (descriptive)
  eng-never:all                            engineering problems never feasible for either algorithm at any profile (RobotGripperProblem listed with the flag "(duplicate of SCPP)")
  ceiling:main:<sg>:<profile|all>          "k of n": of the n tied cells, k have both arms at f* (1e-8) in all 30 runs
  trace:<variant>:<profile>:<phase>:<metric>   trace_summary.csv averaged over the four suites; phase 0..4 = 0-20% ...
                                           80-100% of the run; metric in Mf_mean, success_rate, a, mean_fA, mean_fC
  trace-suite:<variant>:<suite>:<phase>:Mf_mean   same for one suite, mean over the ten profiles (3 decimals)
  trace-suite-p:<variant>:<suite>:<profile>:<phase>:Mf_mean   one suite and profile
  count:*                                  inventory (tests per contrast, cells and problems per suite, trials, nfe,
                                           seeds, commits); check:full-vs-main  "4440 of 4440"
"""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AN = ROOT / "docs/analysis/2026-12-15-ilsmgwo"
TRACE = ROOT / "docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv"
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
SRC_TESTS = "docs/analysis/2026-12-15-ilsmgwo/tests.csv"
TOL = 1e-8
ALGS = ["ILSMGWO", "GWO"]
CONTRASTS = ["main", "schedule_only", "memory_total", "adaptation", "cauchy", "schedule_mem", "schedule_nomem", "invariant"]
SUITES = ["shifted", "cec", "math", "eng"]
EPOCHS = [10, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000]
PROFILES = [f"{e}x{50000 // e}" for e in EPOCHS]

tests = pd.read_csv(AN / "tests.csv")
tests["profile"] = tests.epoch.astype(str) + "x" + tests["pop"].astype(str)
DIMS = sorted(tests.dimension.unique(), key=lambda d: (not d[:-1].isdigit(), int(d[:-1]) if d[:-1].isdigit() else 0))
entries: list[dict] = []


def add(id_: str, value, source: str) -> None:
    entries.append({"id": id_, "value": value if isinstance(value, str) else str(value), "source": source})


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


def counts(s: pd.Series) -> np.ndarray:
    return np.array([(s == "W").sum(), (s == "T").sum(), (s == "L").sum()])


def fmt(c) -> str:
    return "/".join(str(int(v)) for v in c)


# ---------------------------------------------------------------- wtl, a12
def sg_frames(sub: pd.DataFrame):
    yield "shifted", sub[sub.suite == "shifted"]
    yield "cec", sub[sub.suite == "cec"]
    yield "eng", sub[sub.suite == "eng"]
    m = sub[sub.suite == "math"]
    yield "math-all", m
    for g in ("origin", "off-origin", "unverified"):
        yield g, m[m.group == g]


for contrast in CONTRASTS:
    sub = tests[tests.contrast == contrast]
    src = f"{SRC_TESTS} (contrast={contrast})"
    for sg, f in sg_frames(sub):
        per_dp = {}
        for (d, prof), cell in f.groupby(["dimension", "profile"]):
            per_dp[(d, prof)] = counts(cell.outcome)
            add(f"wtl:{contrast}:{sg}:{d}:{prof}", fmt(per_dp[(d, prof)]), src)
            add(f"a12:{contrast}:{sg}:{d}:{prof}", f"{cell.A12.median():.3f}", src)
        for prof in PROFILES:
            tot = sum((v for (d, p), v in per_dp.items() if p == prof), np.zeros(3, int))
            if tot.sum():
                add(f"wtl-sum:{contrast}:{sg}:{prof}", fmt(tot), src)
        for d in DIMS:
            tot = sum((v for (dd, p), v in per_dp.items() if dd == d), np.zeros(3, int))
            if tot.sum():
                add(f"wtl-d:{contrast}:{sg}:{d}", fmt(tot), src)
        add(f"wtl-sum:{contrast}:{sg}:all", wtl(f.outcome), src)
        add(f"a12-mean:{contrast}:{sg}:all", f"{f.A12.mean():.3f}", src)

# assertions against results.md totals (main contrast)
main = tests[tests.contrast == "main"]
EXPECT = {"shifted": "431/90/139", "cec": "676/532/292", "math-all": "574/726/770", "eng": "70/67/63",
          "off-origin": "304/97/139", "origin": "87/443/590", "unverified": "183/186/41"}
got = {e["id"]: e["value"] for e in entries}
for sg, want in EXPECT.items():
    have = got[f"wtl-sum:main:{sg}:all"]
    assert have == want, (sg, have, want)
print("assertions: main wtl-sum:all match results.md for", ", ".join(EXPECT))

# full_check
chk = tests[tests.contrast.isin(["main", "full_check"])].pivot_table(
    index=["suite", "dimension", "epoch", "problem"], columns="contrast", values="outcome", aggfunc="first")
agree = int((chk["main"] == chk["full_check"]).sum())
assert agree == len(chk) == 4430, (agree, len(chk))
add("check:full-vs-main", f"{agree} of {len(chk)}", f"{SRC_TESTS} (contrast main vs full_check, cell by cell)")

# outcomes per problem
for r in main.itertuples():
    add(f"outcome:main:{r.problem}:{r.profile}", r.outcome, f"{SRC_TESTS} (contrast=main)")

# ---------------------------------------------------------------- run data (v4)
key_cols = ["suite", "dimension", "epoch", "problem"]
metrics_rows, ceil_rows, eng_rows = [], [], []
seeds_seen, nfe_seen, trial_counts = set(), set(), set()
rt_rows = []
for suite in SUITES:
    sdir = V4 / suite
    for ddir in sorted(sdir.iterdir()):
        if not ddir.is_dir():
            continue
        for bdir in sorted(ddir.glob("E*xP*")):
            e, p = (int(v) for v in bdir.name[1:].split("xP"))
            prof = f"{e}x{p}"
            am = pd.read_csv(bdir / "all_metrics.csv")
            am = am[am.algorithm.isin(ALGS)]
            tr = pd.read_csv(bdir / "trial_results.csv")
            tr = tr[tr.Algorithm.isin(ALGS)]
            seeds_seen |= set(tr.Seed)
            rt_rows.append(tr.groupby("Algorithm").Runtime_s.agg(["sum", "count"]).assign(suite=suite, prof=prof).reset_index())
            nfe_seen |= set(tr.NFE)
            trial_counts |= set(tr.groupby(["Problem", "Algorithm"]).size())
            fg = am.drop_duplicates("problem").set_index("problem").f_global
            for r in am.itertuples():
                if suite == "eng":
                    runs = tr[(tr.Problem == r.problem) & (tr.Algorithm == r.algorithm)]
                    feas = runs[runs.Feasible == 1].Fitness
                    metrics_rows.append(dict(suite=suite, dim=ddir.name, prof=prof, problem=r.problem,
                                             alg=r.algorithm, err=float(feas.median()) if len(feas) else None,
                                             succ=None, feas=float(r.feas_rate_pct)))
                else:
                    err = r.err_median if pd.notna(r.f_global) else r.median
                    err = 0.0 if abs(err) < TOL and pd.notna(r.f_global) else float(err)
                    metrics_rows.append(dict(suite=suite, dim=ddir.name, prof=prof, problem=r.problem, alg=r.algorithm,
                                             err=err, succ=None if pd.isna(r.success_rate_pct) else float(r.success_rate_pct),
                                             feas=None))
            if suite != "eng":
                for problem, runs in tr.groupby("Problem"):
                    target = fg.get(problem, np.nan)
                    if pd.isna(target):
                        reached = False
                    else:
                        reached = all((np.abs(g.Fitness.to_numpy(float) - target) <= TOL).all()
                                      for _, g in runs.groupby("Algorithm"))
                    ceil_rows.append((suite, ddir.name, prof, problem, bool(reached)))
met = pd.DataFrame(metrics_rows)
SRC_RUN = "v4 run all_metrics.csv / trial_results.csv (commit 2145c99)"
for r in met.itertuples():
    if r.suite == "eng":
        v = "none feasible" if r.err is None or pd.isna(r.err) else f"{r.err:.6e}"
        add(f"err:{r.alg}:{r.problem}:{r.prof}", v, SRC_RUN)
        add(f"feas:{r.alg}:{r.problem}:{r.prof}", f"{r.feas:.1f}", SRC_RUN)
    else:
        add(f"err:{r.alg}:{r.problem}:{r.prof}", f"{r.err:.6e}", SRC_RUN)
        add(f"succ:{r.alg}:{r.problem}:{r.prof}", "n/a" if r.succ is None or pd.isna(r.succ) else f"{r.succ:.1f}", SRC_RUN)
DUP = "Enoppy_RobotGripperProblem_5D"
assert DUP not in set(main.problem)
eng_all = met[met.suite == "eng"]
eng = eng_all[eng_all.problem != DUP]
add("eng-duplicate", "RobotGripperProblem is a duplicate of SCPP and is excluded from all tests", "analyze.py docstring")
for alg in ALGS:
    for prof in PROFILES:
        add(f"feas-mean:{alg}:{prof}", f"{eng[(eng.alg == alg) & (eng.prof == prof)].feas.mean():.1f}", SRC_RUN)
ever = eng_all.groupby(["prof", "problem"]).feas.max().reset_index()
for prof in PROFILES:
    names = [n + " (duplicate of SCPP)" if n == DUP else n for n in sorted(ever[(ever.prof == prof) & (ever.feas <= 0)].problem)]
    add(f"eng-never:{prof}", ", ".join(names) if names else "none", SRC_RUN)
allever = ever.groupby("problem").feas.max()
add("eng-never:all", ", ".join(n + " (duplicate of SCPP)" if n == DUP else n for n in sorted(allever[allever <= 0].index)) or "none", SRC_RUN)
NEVER_ALL_SET = {n for n in allever[allever <= 0].index if n != DUP}
add("eng-never:tested", ", ".join(sorted(NEVER_ALL_SET)) or "none", SRC_RUN + " (duplicate excluded)")

# hit rate (unshifted math, success_rate_pct) and runtime
grp = main[main.suite == "math"].drop_duplicates("problem").set_index("problem").group
mm = met[met.suite == "math"].assign(group=lambda d: d.problem.map(grp))
assert mm.group.notna().all()
HIT = {("GWO", "origin"): 51.547, ("ILSMGWO", "origin"): 34.431, ("GWO", "off-origin"): 3.790, ("ILSMGWO", "off-origin"): 28.062}
for alg in ALGS:
    for g in ("origin", "off-origin"):
        x = mm[(mm.alg == alg) & (mm.group == g)]
        add(f"hit:{alg}:{g}:all", f"{x.succ.mean():.3f}", SRC_RUN)
        assert abs(round(x.succ.mean(), 3) - HIT[(alg, g)]) < 1e-9, (alg, g, x.succ.mean())
        for prof in PROFILES:
            add(f"hit:{alg}:{g}:{prof}", f"{x[x.prof == prof].succ.mean():.3f}", SRC_RUN)
print("assertions: hit values match", HIT)
rt = pd.concat(rt_rows).groupby(["Algorithm", "suite", "prof"])[["sum", "count"]].sum()
for (alg, suite, prof), r in rt.iterrows():
    add(f"runtime:{alg}:{suite}:{prof}", f"{r['sum'] / r['count']:.4f}", SRC_RUN + " (mean Runtime_s per run, descriptive)")

# ceiling
ce = pd.DataFrame(ceil_rows, columns=["suite", "dimension", "profile", "problem", "reached"])
ties = main.merge(ce, on=["suite", "dimension", "profile", "problem"], how="left")
assert ties.reached.notna().sum() == len(main[main.suite != "eng"])
ties = ties[(ties.outcome == "T") & (ties.suite != "eng")]
for sg, f in sg_frames(ties):
    for prof in PROFILES:
        s = f[f.profile == prof]
        add(f"ceiling:main:{sg}:{prof}", f"{int(s.reached.sum())} of {len(s)}", SRC_RUN + " and tests.csv")
    add(f"ceiling:main:{sg}:all", f"{int(f.reached.sum())} of {len(f)}", SRC_RUN + " and tests.csv")

# ---------------------------------------------------------------- traces
tr = pd.read_csv(TRACE)
tr["profile"] = tr.epoch.astype(str) + "x" + (50000 // tr.epoch).astype(str)
SRC_TR = "docs/analysis/2026-12-14-ilsm-ablation/trace_summary.csv"
for (alg, prof, ph), g in tr.groupby(["Algorithm", "profile", "phase"]):
    for m in ["Mf_mean", "success_rate", "a", "mean_fA", "mean_fC"]:
        add(f"trace:{alg}:{prof}:{ph}:{m}", f"{g[m].mean():.3f}", SRC_TR)
for (alg, suite, ph), g in tr.groupby(["Algorithm", "suite", "phase"]):
    add(f"trace-suite:{alg}:{suite}:{ph}:Mf_mean", f"{g.Mf_mean.mean():.3f}", SRC_TR)
for r in tr.itertuples():
    add(f"trace-suite-p:{r.Algorithm}:{r.suite}:{r.profile}:{r.phase}:Mf_mean", f"{r.Mf_mean:.3f}", SRC_TR)

# ---------------------------------------------------------------- counts
for c in CONTRASTS + ["full_check"]:
    add(f"count:tests:{c}", int((tests.contrast == c).sum()), SRC_TESTS)
add("count:tests:all", len(tests), SRC_TESTS)
for s in SUITES:
    ms = main[main.suite == s]
    add(f"count:cells:{s}", len(ms), SRC_TESTS + " (contrast=main)")
    add(f"count:problems:{s}", ms.problem.nunique(), SRC_TESTS)
    for d, g in ms.groupby("dimension"):
        add(f"count:problems:{s}:{d}", g.problem.nunique(), SRC_TESTS)
add("count:cells:all", len(main), SRC_TESTS)
mm = main[main.suite == "math"]
for g, gg in mm.groupby("group"):
    # function-D cells (one profile, since every profile has the same cells)
    add(f"count:fdcells:math:{g}", gg[gg.epoch == gg.epoch.iloc[0]].problem.nunique(), SRC_TESTS + " (main, one profile)")
# engineering main outcomes split by whether the problem is never feasible for either arm (at any profile)
never_all = set(main[(main.suite == "eng")].problem) & NEVER_ALL_SET
assert len(never_all) == len(NEVER_ALL_SET), (never_all, NEVER_ALL_SET)
eng_main = main[main.suite == "eng"].copy()
eng_main["never"] = eng_main.problem.isin(never_all)
for (never, ep), g in eng_main.groupby(["never", "epoch"]):
    add(f"wtl-sum:main:eng-{'never' if never else 'feasible'}:{ep}x{50000 // ep}", wtl(g.outcome), SRC_TESTS)
for never, g in eng_main.groupby("never"):
    add(f"wtl-sum:main:eng-{'never' if never else 'feasible'}:all", wtl(g.outcome), SRC_TESTS)
add("count:eng-never-tested", len(never_all), SRC_TESTS + " (tested problems never feasible for either arm)")
add("count:hardware", "Intel Core i5-12600KF, 16 logical CPUs, 31 GB RAM; 16 parallel workers (n_jobs=-1)",
    "lscpu/free on the run machine; cmenlab run report (n_jobs=-1)")
add("count:profiles", len(PROFILES), "design")
add("count:trials", 30, "versions.json design; asserted from trial_results.csv")
add("count:nfe", 50000, "versions.json design; asserted from trial_results.csv")
add("count:seeds", "1000-1029", "asserted from trial_results.csv")
add("count:commit:v4", "2145c998fcd0efb26353ae9b485854f5f8696181", "v4 versions.json")
add("count:commit:v5", "d69111f8994b60ecef995916fe4848150edcd7dd", "v5 versions.json")
assert seeds_seen == set(range(1000, 1030)), seeds_seen
assert nfe_seen == {50000} and trial_counts == {30}, (nfe_seen, trial_counts)
v4c = json.loads((V4 / "versions.json").read_text())["commit"]
v5c = json.loads((V4.parent / "gwo_budget_sweep_v5_ilsm/versions.json").read_text())["commit"]
assert v4c == "2145c998fcd0efb26353ae9b485854f5f8696181" and v5c == "d69111f8994b60ecef995916fe4848150edcd7dd"

ids = [e["id"] for e in entries]
assert len(ids) == len(set(ids)), "duplicate ids"
(HERE / "claims_ledger_v3.json").write_text(json.dumps(entries, indent=1, ensure_ascii=False))

# ---------------------------------------------------------------- summary
fam = {}
for e in entries:
    fam.setdefault(re.split(r":", e["id"])[0], []).append(e)
lines = ["# Claims ledger v3: index", "", f"Total entries: {len(entries)}. Source: see `build_ledger_v3.py` docstring "
         "for the id scheme. Cite as `<!-- L:<id> -->`.", "", "| family | entries | examples |", "|---|---:|---|"]
for f, es in fam.items():
    ex = "; ".join(f"`{e['id']}` = {e['value'][:40]}" for e in es[:2])
    lines.append(f"| {f} | {len(es)} | {ex} |")
lines += ["", "## Selected values", ""]
for i in ["wtl-sum:main:shifted:all", "wtl-sum:main:cec:all", "wtl-sum:main:math-all:all", "wtl-sum:main:eng:all",
          "wtl-sum:main:origin:all", "wtl-sum:main:off-origin:all", "wtl-sum:main:unverified:all",
          "check:full-vs-main", "count:tests:all", "eng-never:all"]:
    lines.append(f"- `{i}` = {got.get(i) or next(e['value'] for e in entries if e['id'] == i)}")
(HERE / "ledger_v3_summary.md").write_text("\n".join(lines) + "\n")
print(f"entries: {len(entries)}; families: " + ", ".join(f"{k}={len(v)}" for k, v in fam.items()))
