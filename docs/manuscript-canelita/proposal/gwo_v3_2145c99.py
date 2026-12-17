"""v3 runs for the GWO_LN article (pre-registration prereg_v3.md and its amendment 1).

* Part A, ``replication/``: 8 functions, D = 10..120, unshifted / shifted with fresh seeds (2027, D, index) /
  moved bounds [l + 0.3 w, u + 0.3 w]; profiles 10x5000, 100x500, 5000x10; 30 runs (seeds 1000-1029);
  LNGWO, GWO, ILSMGWO and I-GWO (mGWO removed by amendment 2; blocks run before it also hold mGWO).
* Part B, ``variants/``: I-GWO on the v2 sweep design (suites, 10 profiles, 15 runs, seeds 42-56,
  shift seeds 2014).

Every block writes the v2 files (trial_results.csv, all_metrics.csv, convergence/, metrics.xlsx last as the
done marker) plus runs.csv (Init_Best, final value, CV per run) and trajectories.csv.gz (NFE and best-so-far
at every epoch boundary, per run). Rerunning resumes from the first unfinished block:

    uv run python examples/gwo_v3.py                # Part A then Part B
    uv run python examples/gwo_v3.py --part A
    uv run python examples/gwo_v3.py --quick        # tiny slice to check the script
"""

import argparse
import dataclasses
import importlib.metadata
import json
import platform
import subprocess
import time
from collections.abc import Sequence
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import cmenlab as cml
from cmenlab.reporting.excel_exporter import _write_convergence_csvs
from gwo_budget_sweep import (
    MAX_NFE,
    PROFILES,
    SHIFT_VECTORS,
    SHIFTED_NAMES,
    SUITES,
    blocks,
    consolidate,
    shifted_problem,
)
from gwo_variants import IGWO, MGWO

ROOT = Path("examples_output/gwo_budget_sweep_v3")

cml.ALGORITHM_REGISTRY["mGWO"] = MGWO
cml.ALGORITHM_REGISTRY["I-GWO"] = IGWO

# Part A
A_NAMES = "Ackley01", "Alpine01", "ChungReynolds", "Csendes", "DixonPrice", "Griewank", "Salomon", "Zacharov"
A_DIMS = 10, 20, 30, 50, 80, 120
A_PROFILES = (10, 5000), (100, 500), (5000, 10)  # 10x5000 is primary
A_ALGORITHMS = "LNGWO", "GWO", "ILSMGWO", "I-GWO"  # mGWO removed (amendment 2)
A_TRIALS, A_SEED_BASE = 30, 1000
A_SHIFT_SEED = 2027  # fresh; v2 used 2014
MOVE = 0.3  # the box moves by 0.3 of its width

# Part B
B_ALGORITHMS = ("I-GWO",)  # mGWO removed (amendment 2)
B_TRIALS, B_SEED_BASE = 15, 42
B_SUITES = "shifted", "cec", "eng", "math"

# --quick: one dimension, two problems per block, two runs, a 500-NFE budget
QUICK = False
QUICK_PROFILES = ((10, 50),)
QUICK_NFE = 500


def moved_problem(p: cml.Problem) -> cml.Problem | None:
    """``p`` on [l + 0.3 w, u + 0.3 w]; None when it is not finite there or x* leaves the box."""
    width = p.up - p.low
    low, up = p.low + MOVE * width, p.up + MOVE * width
    probe = np.vstack([np.random.default_rng(0).uniform(low, up, (2000, p.n_dims)), low, up])
    inside = p.x_global is None or bool(np.all((low <= p.x_global) & (p.x_global <= up)))
    if not (inside and np.all(np.isfinite(p.evaluate(probe)))):
        return None
    return dataclasses.replace(p, name=f"Moved_{p.name}", low=low.tolist(), up=up.tolist())


def replication_versions() -> tuple[dict[str, list[cml.Problem]], list[str]]:
    """The three Part A versions and the functions dropped from the moved one."""
    math = cml.search_problems("all", filter="math", ndim=A_DIMS)
    unshifted = [p for d in A_DIMS for n in A_NAMES for p in math if p.name == f"Opfunu_{n}_{d}D"]
    if len(unshifted) != len(A_NAMES) * len(A_DIMS):
        raise ValueError("a Part A function is missing from opfunu at some dimension")
    shifted = [
        shifted_problem(n, d, SHIFTED_NAMES.index(n), seed=A_SHIFT_SEED) for d in A_DIMS for n in A_NAMES
    ]
    moved, dropped = [], []
    for p in unshifted:
        m = moved_problem(p)
        if m is None:
            dropped.append(p.name)
        else:
            moved.append(m)
    return {"unshifted": unshifted, "shifted": shifted, "moved": moved}, dropped


def write_shift_vectors(problems: Sequence[cml.Problem], path: Path) -> None:
    rows = [
        (p.name, p.n_dims, d + 1, SHIFT_VECTORS[p][d], np.asarray(p.x_global)[d])
        for p in problems
        for d in range(p.n_dims)
    ]
    frame = pd.DataFrame(rows, columns=["problem", "dim", "coordinate", "shift", "x_global"])
    frame.to_csv(path, index=False)


def write_moved_bounds(problems: Sequence[cml.Problem], dropped: Sequence[str], path: Path) -> None:
    rows = [
        (p.name, p.n_dims, d + 1, p.low[d], p.up[d], np.asarray(p.x_global)[d])
        for p in problems
        for d in range(p.n_dims)
    ]
    frame = pd.DataFrame(rows, columns=["problem", "dim", "coordinate", "low", "up", "x_global"])
    frame.to_csv(path, index=False)
    (path.parent / "moved_dropped.txt").write_text("".join(f"{n}\n" for n in dropped))


def write_versions(root: Path) -> None:
    def git(*args: str) -> str:
        command = ["git", *args]  # fixed arguments, run from the repository
        repo = Path(__file__).resolve().parent
        return subprocess.run(command, cwd=repo, capture_output=True, text=True, check=True).stdout.strip()  # noqa: S603

    packages = "cmenpy", "cmenlab", "opfunu-core", "enoppy-core", "numpy", "numba", "pandas"
    info = {
        "commit": git("rev-parse", "HEAD"),
        "uncommitted_changes": bool(git("status", "--porcelain", "--untracked-files=no")),
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "preregistration": {
            "prereg_v3.md": "256122c6...932c",
            "prereg_v3_amendment_1.md": "ebf13212...2d54",
            "prereg_v3_amendment_2.md": "b8b28707...f9cd4",
        },
        "notes": [
            "mGWO removed (amendment 2)",
            "mGWO: a = 2(1 - t^2/T^2), T = E - 1, greedy and clipping as GWO. Formula NEEDS-CHECK.",
            (
                "I-GWO: bounds repaired to the midpoint between the parent and the violated bound "
                "(authors' code), unlike the clipping of GWO, LNGWO, ILSMGWO and mGWO."
            ),
            (
                "I-GWO: leaders are the 3 best of the current population; a = 2 - 2t/T, t = 1..T, "
                "T = ceil((E - 1)/2); the last iteration may be cut at the exact budget, its evaluations "
                "count toward the best-so-far but do not enter the population."
            ),
            "Init_Best: best of the initial population of each run.",
            "Trajectories: NFE and best-so-far at every epoch boundary of each run.",
        ],
    }
    (root / "versions.json").write_text(json.dumps(info, indent=2) + "\n")


def run_block(  # noqa: PLR0913
    out: Path,
    problems: Sequence[cml.Problem],
    algorithms: Sequence[str],
    profile: tuple[int, int],
    n_trials: int,
    seed_base: int,
) -> None:
    workbook = out / "metrics.xlsx"
    if workbook.exists():
        print(f"skip  {out} (already done)", flush=True)
        return
    print(f"run   {out}: {len(problems)} problems x {len(algorithms)} x {n_trials}", flush=True)
    start = time.perf_counter()
    epoch, pop_size = profile
    block = SimpleNamespace(name=out.name, algorithms=tuple(algorithms), problems=list(problems))
    result = cml.run(
        cml.benchmark(block),
        epoch=epoch,
        pop_size=pop_size,
        n_trials=n_trials,
        n_jobs=-1,
        stop=cml.Stop(max_fe=QUICK_NFE if QUICK else MAX_NFE),
        seed_base=seed_base,
    )
    out.mkdir(parents=True, exist_ok=True)
    cml.export_benchmark_to_csv(result, out)
    result.to_dataframe().to_csv(out / "all_metrics.csv")
    _write_convergence_csvs(result, out / "convergence")

    runs, steps = [], []
    for problem, by_algo in result.stats.items():
        for algo, st in by_algo.items():
            for i, final in enumerate(st.trials_fitness):
                runs.append((problem, algo, i, seed_base + i, st.trials_init_best[i], final, st.trials_cv[i]))
                for nfe, best in zip(st.trials_nfe_trajectory[i], st.trials_convergence[i], strict=True):
                    steps.append((problem, algo, i, seed_base + i, int(nfe), best))
    run_cols = ["Problem", "Algorithm", "Trial_Index", "Seed", "Init_Best", "Final", "CV"]
    pd.DataFrame(runs, columns=run_cols).to_csv(out / "runs.csv", index=False)
    step_cols = ["Problem", "Algorithm", "Trial_Index", "Seed", "NFE", "Best"]
    pd.DataFrame(steps, columns=step_cols).to_csv(out / "trajectories.csv.gz", index=False)

    partial = cml.export_benchmark_to_excel(result, out / "metrics.tmp.xlsx", charts=("ranking",))
    partial.replace(workbook)
    print(f"done  {out} in {time.perf_counter() - start:.0f} s", flush=True)


def part_a(root: Path) -> None:
    root.mkdir(parents=True, exist_ok=True)
    versions, dropped = replication_versions()
    write_shift_vectors(versions["shifted"], root / "shift_vectors.csv")
    write_moved_bounds(versions["moved"], dropped, root / "moved_bounds.csv")
    if dropped:
        print(f"moved bounds: dropped {dropped}", flush=True)
    for profile in QUICK_PROFILES if QUICK else A_PROFILES:  # primary profile first
        for version, problems in versions.items():
            for dim in A_DIMS[:1] if QUICK else A_DIMS:
                selected = [p for p in problems if p.n_dims == dim][: 2 if QUICK else None]
                out = root / version / f"{dim}D" / f"E{profile[0]}xP{profile[1]}"
                run_block(out, selected, A_ALGORITHMS, profile, 2 if QUICK else A_TRIALS, A_SEED_BASE)
    consolidate(root)
    print("part A finished", flush=True)


def part_b(root: Path) -> None:
    root.mkdir(parents=True, exist_ok=True)
    benches = dict(SUITES)
    shifted = benches["shifted"].problems  # type: ignore[attr-defined]
    write_shift_vectors(shifted, root / "shift_vectors.csv")
    for suite in B_SUITES:
        for dimension, problems in blocks(suite, benches[suite], quick=QUICK):
            for profile in QUICK_PROFILES if QUICK else PROFILES:
                out = root / suite / dimension / f"E{profile[0]}xP{profile[1]}"
                run_block(out, problems, B_ALGORITHMS, profile, 2 if QUICK else B_TRIALS, B_SEED_BASE)
        consolidate(root)
        print(f"suite {suite} finished", flush=True)
    print("part B finished", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    parser.add_argument("--part", choices=("A", "B", "AB"), default="AB")
    parser.add_argument("--quick", action="store_true", help="tiny slice to check the script")
    args = parser.parse_args()
    global QUICK  # noqa: PLW0603  # one switch read by the part functions
    QUICK = args.quick
    root = ROOT.with_name(f"{ROOT.name}_quick") if QUICK else ROOT
    root.mkdir(parents=True, exist_ok=True)
    write_versions(root)
    if "A" in args.part:
        part_a(root / "replication")
    if "B" in args.part:
        part_b(root / "variants")


if __name__ == "__main__":
    main()
