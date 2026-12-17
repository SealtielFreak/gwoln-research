"""Analysis of the cmenlab budget sweep (LNGWO, ILSMGWO, GWO; 50,000 NFE; 15 trials; fixes applied).

    .venv/bin/python analyze.py SWEEP_DIR > results.md

SWEEP_DIR is the read-only sweep output: <suite>/<dim>/E<e>xP<p>/{trial_results,all_metrics}.csv.
Writes stdout, metrics.csv (one row per problem x algorithm x profile), tests.csv and friedman.csv next to this
script. Math groups come from ../2026-12-07-sweep/optima.csv (XinSheYang01 moved to the noisy group).

Rules (gate 2, 2026-12-10):
- Each run's value within 1e-8 of f_global is set to f_global before anything else (means use snapped runs).
- Paired comparison by seed. Wilcoxon signed-rank statistic with zero differences dropped and midranks for ties;
  its p-value is exact, by enumerating all 2^n sign flips (n <= 15), never the normal approximation.
  All differences zero: tie, p = 1.
- Engineering: a run is feasible when trial_results says Feasible (CV <= 1e-6; the only definition used).
  Pairs of runs are ordered lexicographically: feasible beats infeasible, two feasible runs compare by objective,
  two infeasible ones by violation. When every run of both algorithms is feasible the Wilcoxon test above is used
  on the objective; otherwise an exact two-sided sign test on the lexicographic wins and losses.
- Holm within (suite, D, profile, pair), alpha = 0.05. W/T/L from the first algorithm's side.
- Nothing is pooled over dimensions: every table is per dimension, or per dimension and profile.
- Mishra07 at D >= 30 is 'degenerate' (f* unreachable within the bounds; a priori rule); engineering problems no
  algorithm ever made feasible form 'eng-never', compared by violation only; the rest 'eng-solvable'.
- Friedman per optimum group for math (noisy, unverified, degenerate left out). Matched unshifted/shifted table
  for the eight functions present in both suites (matched.csv).
- Enoppy RobotGripperProblem is a line-for-line copy of StepConePulleyProblem (enoppy rwco_2020.py) and is
  excluded as a duplicate.
"""
import re
import sys
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f as f_dist, rankdata

HERE = Path(__file__).parent
SWEEP = Path(sys.argv[1])
TOL, ALPHA, NFE, CV_TOL = 1e-8, 0.05, 50_000, 1e-6
# optional sensitivity run: python analyze.py SWEEP 1e-4  -> feasibility = CV <= 1e-4, outputs in sensitivity_cv1e-4/
FEAS_TOL = float(sys.argv[2]) if len(sys.argv) > 2 else None
OUT = HERE / f"sensitivity_cv{sys.argv[2]}" if FEAS_TOL else HERE
OUT.mkdir(exist_ok=True)
ALGS = "LNGWO", "ILSMGWO", "GWO"
PAIRS = ("LNGWO", "GWO"), ("ILSMGWO", "GWO"), ("ILSMGWO", "LNGWO")
KEY = ["suite", "dimension", "epoch", "problem"]
DUPLICATES = {"Enoppy_RobotGripperProblem_5D"}
OPTIMA = HERE.parent / "2026-12-07-sweep" / "optima.csv"
group_of = dict(pd.read_csv(OPTIMA)[["problem", "group"]].values) if OPTIMA.exists() else {}
group_of.update({p: "noisy" for p in group_of if "XinSheYang01" in p})
GROUPS = ("origin", "off-origin", "unverified", "noisy", "degenerate", "unclassified", "shifted", "cec",
          "eng-solvable", "eng-never")
# Mishra07 = (prod x - D!)^2 on [-10, 10]^D: |prod x| <= 10^D < D! for D >= 25, so the stated f* = 0 is unreachable
# (a priori rule, independent of the outcomes); at D >= 30 it is reported in the appendix only, as "degenerate".
DEGENERATE_FROM = {"Mishra07": 30}
# the eight shifted functions that also appear unshifted in the math suite (matched comparison)
MATCHED = "Ackley01", "Alpine01", "ChungReynolds", "Csendes", "DixonPrice", "Griewank", "Salomon", "Zacharov"
_SIGNS: dict[int, np.ndarray] = {}


def table(frame: pd.DataFrame, title: str) -> None:
    frame = frame.reset_index()
    cols = [str(c) for c in frame.columns]
    print(f"\n### {title}\n\n| " + " | ".join(cols) + " |\n|" + "---|" * len(cols))
    for row in frame.itertuples(index=False):
        print("| " + " | ".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in row) + " |")


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adjusted = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def snap(values: np.ndarray, target: float) -> np.ndarray:
    return values if np.isnan(target) else np.where(np.abs(values - target) <= TOL, target, values)


def group(suite: str, problem: str) -> str:
    if suite != "math":
        return suite
    base, dim = problem.split("_")[1], int(problem.rsplit("_", 1)[1].rstrip("D"))
    if base in DEGENERATE_FROM and dim >= DEGENERATE_FROM[base]:
        return "degenerate"
    return group_of.get(problem, "unclassified")


def a12_lex(better: np.ndarray, worse: np.ndarray) -> float:
    """A12 from all-pairs comparison matrices (first's run i vs second's run j): P(better) + P(tie) / 2."""
    return float(better.mean() + 0.5 * (~better & ~worse).mean())


def signed_rank_exact(diff: np.ndarray) -> tuple[float, float]:
    """Two-sided exact p of the Wilcoxon signed-rank statistic (zeros dropped, midranks), and its signed sum."""
    diff = diff[diff != 0]
    n = len(diff)
    if n == 0:
        return 1.0, 0.0
    ranks = rankdata(np.abs(diff))
    observed = float(np.sum(ranks * np.sign(diff)))
    if n not in _SIGNS:
        _SIGNS[n] = np.array(list(product((-1.0, 1.0), repeat=n)))
    null = _SIGNS[n] @ ranks
    return float(np.mean(np.abs(null) >= abs(observed) - 1e-9)), observed


def sign_test_exact(wins: int, losses: int) -> float:
    n = wins + losses
    if n == 0:
        return 1.0
    k = min(wins, losses)
    return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2**n)


def a12(first: np.ndarray, second: np.ndarray) -> float:
    """Vargha-Delaney A12 for minimisation: P(first < second) + P(first == second) / 2, over all pairs."""
    first, second = first[~np.isnan(first)], second[~np.isnan(second)]
    less = (first[:, None] < second[None, :]).mean()
    return float(less + 0.5 * (first[:, None] == second[None, :]).mean())


def iman_davenport(ranks: pd.DataFrame) -> tuple[float, float]:
    """Friedman chi2 corrected by Iman-Davenport; one row per problem, one column per algorithm."""
    n, k = ranks.shape
    chi2 = 12 * n / (k * (k + 1)) * (np.sum(ranks.mean() ** 2) - k * (k + 1) ** 2 / 4)
    if n < 2 or n * (k - 1) - chi2 <= 0:
        return float("nan"), float("nan")
    stat = (n - 1) * chi2 / (n * (k - 1) - chi2)
    return float(stat), float(f_dist.sf(stat, k - 1, (k - 1) * (n - 1)))


def wtl(s: pd.Series) -> str:
    return f"{(s == 'W').sum()}/{(s == 'T').sum()}/{(s == 'L').sum()}"


def profile_cols(piv: pd.DataFrame) -> pd.DataFrame:
    piv.columns = [f"{e}x{NFE // e}" for e in piv.columns]
    return piv


def dim_order(index: pd.Index) -> list:
    return sorted(index, key=lambda d: (int(d.rstrip("D")) if d[:-1].isdigit() else 10**6))


# --- read every finished block ----------------------------------------------------------------------
blocks, tests, run_means = [], [], []
for path in sorted(SWEEP.glob("*/*/E*xP*/all_metrics.csv")):
    suite, dim = path.parts[-4], path.parts[-3]
    epoch, pop = map(int, re.fullmatch(r"E(\d+)xP(\d+)", path.parts[-2]).groups())
    block = pd.read_csv(path).assign(suite=suite, dimension=dim, epoch=epoch, pop_size=pop)
    block = block[~block.problem.isin(DUPLICATES)]
    blocks.append(block)
    trials = pd.read_csv(path.with_name("trial_results.csv"))
    trials = trials[~trials.Problem.isin(DUPLICATES)]
    assert (trials.NFE <= NFE).all(), path
    has_feas = suite == "eng" and "Feasible" in trials
    for problem, runs in trials.groupby("Problem"):
        wide = runs.pivot(index="Seed", columns="Algorithm", values="Fitness")
        summary = block[block.problem == problem].set_index("algorithm")["mean"]
        for alg in summary.index:  # the raw trials must be the ones summarised in all_metrics
            assert np.isclose(wide[alg].mean(), float(summary[alg]), rtol=1e-6, equal_nan=True), (path, problem, alg)
        target = float(block.loc[block.problem == problem, "f_global"].iloc[0])
        values = {alg: snap(wide[alg].to_numpy(float), target) for alg in wide}
        for alg in values:
            run_means.append((suite, dim, epoch, problem, alg, float(np.nanmean(values[alg]))))
        if has_feas:
            feas = runs.pivot(index="Seed", columns="Algorithm", values="Feasible").astype(bool)
            if FEAS_TOL:
                feas = runs.pivot(index="Seed", columns="Algorithm", values="Constraint_Violation") <= FEAS_TOL
                for alg in feas:  # replace the block's feasibility rate with the one at FEAS_TOL
                    block.loc[(block.problem == problem) & (block.algorithm == alg), "feas_rate_pct"] = 100 * feas[alg].mean()
            feas_of = {a: feas[a].to_numpy() for a in feas}
            cv_of = {a: runs.pivot(index="Seed", columns="Algorithm", values="Constraint_Violation")[a].to_numpy(float)
                     for a in feas}
        for first, second in PAIRS:
            if has_feas and not (feas_of[first].all() and feas_of[second].all()):
                f1, f2 = feas_of[first], feas_of[second]
                both = f1 & f2
                none = ~f1 & ~f2
                better = (f1 & ~f2) | (both & (values[first] < values[second])) | (none & (cv_of[first] < cv_of[second]))
                worse = (~f1 & f2) | (both & (values[first] > values[second])) | (none & (cv_of[first] > cv_of[second]))
                p, direction, test = sign_test_exact(int(better.sum()), int(worse.sum())), float(better.sum() - worse.sum()), "sign"
                # all 15 x 15 pairs ordered lexicographically: feasibility, then objective or violation
                F1, F2 = f1[:, None], f2[None, :]
                v1, v2 = values[first][:, None], values[second][None, :]
                c1, c2 = cv_of[first][:, None], cv_of[second][None, :]
                b = (F1 & ~F2) | (F1 & F2 & (v1 < v2)) | (~F1 & ~F2 & (c1 < c2))
                w = (~F1 & F2) | (F1 & F2 & (v1 > v2)) | (~F1 & ~F2 & (c1 > c2))
                effect = a12_lex(b, w)
            else:
                diff = values[second] - values[first]  # positive: first is better (minimisation)
                p, direction = signed_rank_exact(diff[~np.isnan(diff)])
                test, effect = "wilcoxon", a12(values[first], values[second])
            tests.append((suite, dim, epoch, problem, f"{first} vs {second}", test, p, direction, effect))

metrics = pd.concat(blocks, ignore_index=True)
metrics["group"] = [group(s, p) for s, p in zip(metrics.suite, metrics.problem)]
# engineering problems with no feasible run by any algorithm in any profile are reported apart (compared by violation only)
never_feasible = set(metrics[metrics.suite == "eng"].groupby("problem").feas_rate_pct.max().loc[lambda s: s == 0].index)
metrics.loc[metrics.suite == "eng", "group"] = np.where(metrics.problem[metrics.suite == "eng"].isin(never_feasible),
                                                         "eng-never", "eng-solvable")
means = pd.DataFrame(run_means, columns=[*KEY, "algorithm", "value"])
metrics = metrics.merge(means, on=[*KEY, "algorithm"], how="left")
metrics.to_csv(OUT / "metrics.csv", index=False)
tests = pd.DataFrame(tests, columns=[*KEY, "pair", "test", "p", "direction", "a12"])
tests["p_holm"] = tests.groupby(["suite", "dimension", "epoch", "pair"]).p.transform(lambda s: holm(s.to_numpy()))
tests["outcome"] = np.where(tests.p_holm >= ALPHA, "T", np.where(tests.direction > 0, "W", "L"))
tests["group"] = [group(s, p) for s, p in zip(tests.suite, tests.problem)]
tests.loc[tests.suite == "eng", "group"] = np.where(tests.problem[tests.suite == "eng"].isin(never_feasible),
                                                     "eng-never", "eng-solvable")
tests.to_csv(OUT / "tests.csv", index=False)

# --- tables (all per dimension) ---------------------------------------------------------------------
groups = [g for g in GROUPS if g in set(metrics.group)]
print("# cmenlab sweep: computed tables\n\nProfiles are labelled epochs x population. Nothing is pooled over D.")
inv = metrics.drop_duplicates(["suite", "dimension", "problem"]).pivot_table(
    index="group", columns="dimension", values="problem", aggfunc="count").reindex(groups)
table(inv[dim_order(inv.columns)], "Inventory: problems per group and D")
done = metrics.drop_duplicates(["suite", "dimension", "epoch"]).groupby(["suite", "dimension"]).size()
done = done.reindex(sorted(done.index, key=lambda k: (k[0], int(k[1][:-1]) if k[1][:-1].isdigit() else 0)))
table(done.rename("profiles done").to_frame(), "Blocks finished")
print(f"\nTests by method: {tests.test.value_counts().to_dict()}")
for pair, rows in tests.groupby("pair", sort=False):
    for g in groups:
        sub = rows[rows.group == g]
        if len(sub):
            piv = sub.pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
            table(profile_cols(piv.reindex(dim_order(piv.index))), f"{pair}, {g}: W/T/L by D, Holm")

metrics["rank"] = metrics.groupby(KEY).value.rank(na_option="bottom")
eng = metrics.suite == "eng"
if eng.any():  # engineering ranks: feasibility rate first, then mean objective
    # lexicographic key (higher feasibility rate first, then lower mean value); exact ties get average ranks
    sub = metrics[eng]
    for _, g in sub.groupby(KEY):
        keys = list(zip(-g.feas_rate_pct.round(9), g.value.round(12)))
        order = sorted(set(keys))
        position = {k: i for i, k in enumerate(order)}
        dense = pd.Series([position[k] for k in keys], index=g.index, dtype=float)
        metrics.loc[g.index, "rank"] = dense.rank(method="average")
friedman = []
FRIEDMAN_SETS = {"origin": ["origin"], "off-origin": ["off-origin"], "shifted": ["shifted"], "cec": ["cec"],
                 "eng": ["eng-solvable", "eng-never"], "eng-solvable": ["eng-solvable"]}
rows_by_set = [(name, metrics[metrics.group.isin(members)]) for name, members in FRIEDMAN_SETS.items()]
for (suite, dim, epoch), rows in ((k, r) for name, sub in rows_by_set for k, r in
                                  sub.assign(suite=name).groupby(["suite", "dimension", "epoch"])):
    wide = rows.pivot_table(index="problem", columns="algorithm", values="rank")
    stat, p = iman_davenport(wide)
    friedman.append((suite, dim, f"{epoch}x{NFE // epoch}", len(wide), *[round(wide[a].mean(), 2) for a in ALGS], stat, p))
friedman = pd.DataFrame(friedman, columns=["suite", "D", "profile", "problems", "rank LN", "rank ILS", "rank GWO", "F_ID", "p"])
friedman = friedman.iloc[sorted(range(len(friedman)), key=lambda i: (friedman.suite[i], int(friedman.D[i][:-1]) if friedman.D[i][:-1].isdigit() else 0, int(friedman.profile[i].split("x")[0])))]
friedman = friedman.reset_index(drop=True)
friedman.to_csv(OUT / "friedman.csv", index=False)
table(friedman.set_index(["suite", "D", "profile"]), "Friedman ranks with Iman-Davenport, per set x D x profile "
      "(math by optimum group; noisy, unverified and degenerate left out)")

# matched comparison: the same eight functions unshifted (math) and shifted, LNGWO vs GWO
base = tests.problem.str.replace(r"^(Shifted_)?Opfunu_", "", regex=True).str.replace(r"_\d+D$", "", regex=True)
matched = tests[(tests.pair == "LNGWO vs GWO") & base.isin(MATCHED) & tests.suite.isin(["math", "shifted"])].copy()
matched["version"] = np.where(matched.suite == "shifted", "shifted", "unshifted")
matched.to_csv(OUT / "matched.csv", index=False)
for version, rows in matched.groupby("version"):
    piv = rows.pivot_table(index="dimension", columns="epoch", values="outcome", aggfunc=wtl)
    table(profile_cols(piv.reindex(dim_order(piv.index))), f"Matched 8 functions, LNGWO vs GWO, {version}: W/T/L by D")
    table(profile_cols(rows.pivot_table(index="version", columns="epoch", values="outcome", aggfunc=wtl)),
          f"Matched 8 functions, LNGWO vs GWO, {version}: W/T/L summed over D (summary)")
for g in groups:
    sub = tests[(tests.group == g) & (tests.pair == "LNGWO vs GWO")]
    piv = sub.pivot_table(index="dimension", columns="epoch", values="a12", aggfunc="median")
    table(profile_cols(piv.reindex(dim_order(piv.index))), f"LNGWO vs GWO, {g}: median A12 by D (> 0.5: LNGWO better)")

eng_m = metrics[eng]
if len(eng_m):
    table(profile_cols(eng_m.pivot_table(index="algorithm", columns="epoch", values="feas_rate_pct")),
          "Engineering: mean feasibility rate (%)")
    print(f"\nEngineering problems with no feasible run by any algorithm (group eng-never): {sorted(never_feasible)}")
print(f"\nExcluded duplicates: {sorted(DUPLICATES)}")
print(f"mean_nfe values: {sorted(metrics.mean_nfe.unique())}; trials: {sorted(metrics.n_trials.unique())}")
