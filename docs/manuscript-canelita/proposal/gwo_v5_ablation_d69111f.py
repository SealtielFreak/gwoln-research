"""v5: ablation of ILSMGWO's components with a per-epoch trace of its dynamics (internal study).

Variants (ILSMGWO in gwo_budget_sweep.py is untouched; ILSM-full repeats its steps and random draws exactly):

* ILSM-full       ILSMGWO as is.
* ILSM-noUpd      fA, fC drawn with randc around M_f, but M_f is never updated (stays 0.5).
* ILSM-noMem      fA = fC = 0.5, no Cauchy draws, no memory: the invariant move with the log schedule.
* ILSM-lin        full memory, a = 2 - 2 t / T_eff (the sweep GWO's linear schedule).
* ILSM-lin-noMem  linear a and fA = fC = 0.5: the invariant move only.

Design as v4: suites eng, cec, shifted (shift seed 2027), math; the 10 profiles at 50,000 NFE; 30 runs
(seeds 1000-1029). Each block writes the v4 files plus traces.csv.gz for ILSM-full, ILSM-noUpd and ILSM-lin:
Problem, Algorithm, Trial_Index, Seed, epoch (t = 1..T_eff), NFE, a, success_rate, mean_fA, mean_fC, Mf_mean,
Mf_std, Mf_slot (M_f after the epoch's update); every epoch up to 100, else ~100 evenly spaced epochs with
the first and the last. Reruns resume.

    uv run python examples/gwo_v5_ablation.py
    uv run python examples/gwo_v5_ablation.py --quick
"""

import argparse
import importlib.metadata
import json
import math
import platform
import subprocess
import time
from collections.abc import Sequence
from pathlib import Path
from types import SimpleNamespace

import cmenpy as cm
import numpy as np
import pandas as pd
from cmenpy.context import Context

import cmenlab as cml
import gwo_v3
import gwo_v4
from cmenlab.collections import greedy, uniform_init
from cmenlab.reporting.excel_exporter import _write_convergence_csvs
from gwo_budget_sweep import MAX_NFE, PROFILES, Kernels, blocks, consolidate, horizon, randc, ranked

ROOT = Path("examples_output/gwo_budget_sweep_v5_ilsm")
ALGORITHMS = "ILSM-full", "ILSM-noUpd", "ILSM-noMem", "ILSM-lin", "ILSM-lin-noMem"
TRACED = "ILSM-full", "ILSM-noUpd", "ILSM-lin"
TRACE_KEYS = "a", "success_rate", "mean_fA", "mean_fC", "Mf_mean", "Mf_std", "Mf_slot"
TRACE_POINTS = 100

# The variant's state after its last evolve, read by the epoch metrics in the same process.
_STATE: dict[str, float] = dict.fromkeys(TRACE_KEYS, math.nan)


def _initialize(self: object, ctx: Context) -> None:
    uniform_init(ctx)
    self.m_f = np.full(self.memory_size or cm.PopulationSwarm(ctx.buff).size, 0.5)  # type: ignore[attr-defined]
    self.slot = 0  # type: ignore[attr-defined]
    _STATE.update(dict.fromkeys(TRACE_KEYS, math.nan))


def _evolve(self: object, e: int, ctx: Context, *, noise: bool, update: bool, linear: bool) -> None:  # noqa: PLR0913
    """ILSMGWO.evolve with switches; with all switches on it makes the same calls in the same order."""
    t = e + 1  # cmenpy counts epochs from 0
    a = 2.0 - 2.0 * t / horizon(ctx) if linear else 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(t + 1.0))
    x, leaders = ranked(ctx)
    n, ndim = x.shape
    if noise:
        loc = self.m_f[ctx.rng.integers(0, len(self.m_f), n)]  # type: ignore[attr-defined]
        f_a, f_c = randc(ctx.rng, loc), randc(ctx.rng, loc)
    else:
        f_a = f_c = np.full(n, 0.5)
    shape = (n, len(leaders), ndim)
    hunt = self.invariant_hunt  # type: ignore[attr-defined]
    children = hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), f_a, f_c, a)
    good, gain = greedy(ctx, ctx.bounds.clip(children))

    if update and good.any():
        diff = np.abs(gain[good])
        total = diff.sum()
        usable = np.isfinite(total) and total > 0
        w = diff / total if usable else np.full(len(diff), 1.0 / len(diff))
        f = np.concatenate([f_a[good], f_c[good]])
        weights = np.concatenate([w, w]) / 2.0
        den = np.sum(weights * f)
        if den > 0:
            self.m_f[self.slot] = np.sum(weights * f**2) / den  # type: ignore[attr-defined]
            self.slot = (self.slot + 1) % len(self.m_f)  # type: ignore[attr-defined]

    m_f = self.m_f  # type: ignore[attr-defined]
    _STATE.update(
        a=float(a),
        success_rate=float(np.mean(good)),
        mean_fA=float(np.mean(f_a)),
        mean_fC=float(np.mean(f_c)),
        Mf_mean=float(np.mean(m_f)),
        Mf_std=float(np.std(m_f)),
        Mf_slot=float(self.slot),  # type: ignore[attr-defined]
    )


@cm.template
class ILSMFull(Kernels):
    CATEGORY = "swarm"
    memory_size: cm.Argument[int, (0, 10000), 6]

    def initialize(self, ctx: Context) -> None:
        _initialize(self, ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        _evolve(self, e, ctx, noise=True, update=True, linear=False)


@cm.template
class ILSMNoUpd(Kernels):
    CATEGORY = "swarm"
    memory_size: cm.Argument[int, (0, 10000), 6]

    def initialize(self, ctx: Context) -> None:
        _initialize(self, ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        _evolve(self, e, ctx, noise=True, update=False, linear=False)


@cm.template
class ILSMNoMem(Kernels):
    CATEGORY = "swarm"
    memory_size: cm.Argument[int, (0, 10000), 6]

    def initialize(self, ctx: Context) -> None:
        _initialize(self, ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        _evolve(self, e, ctx, noise=False, update=False, linear=False)


@cm.template
class ILSMLin(Kernels):
    CATEGORY = "swarm"
    memory_size: cm.Argument[int, (0, 10000), 6]

    def initialize(self, ctx: Context) -> None:
        _initialize(self, ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        _evolve(self, e, ctx, noise=True, update=True, linear=True)


@cm.template
class ILSMLinNoMem(Kernels):
    CATEGORY = "swarm"
    memory_size: cm.Argument[int, (0, 10000), 6]

    def initialize(self, ctx: Context) -> None:
        _initialize(self, ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        _evolve(self, e, ctx, noise=False, update=False, linear=True)


for _name, _cls in zip(ALGORITHMS, (ILSMFull, ILSMNoUpd, ILSMNoMem, ILSMLin, ILSMLinNoMem), strict=True):
    cml.ALGORITHM_REGISTRY[_name] = _cls


# Epoch metrics: module-level functions so worker processes can unpickle them.
def _a(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["a"]


def _success_rate(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["success_rate"]


def _mean_fa(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["mean_fA"]


def _mean_fc(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["mean_fC"]


def _mf_mean(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["Mf_mean"]


def _mf_std(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["Mf_std"]


def _mf_slot(_x: np.ndarray, _f: np.ndarray) -> float:
    return _STATE["Mf_slot"]


EPOCH_METRICS = dict(
    zip(TRACE_KEYS, (_a, _success_rate, _mean_fa, _mean_fc, _mf_mean, _mf_std, _mf_slot), strict=True)
)


def trace_indices(n: int) -> list[int]:
    """Every epoch up to TRACE_POINTS, else ~TRACE_POINTS evenly spaced ones with the first and the last."""
    if n <= TRACE_POINTS:
        return list(range(n))
    return sorted({round(v) for v in np.linspace(0, n - 1, TRACE_POINTS)})


def run_block(
    out: Path, problems: Sequence[cml.Problem], profile: tuple[int, int], n_trials: int, *, quick: bool
) -> None:
    workbook = out / "metrics.xlsx"
    if workbook.exists():
        print(f"skip  {out} (already done)", flush=True)
        return
    print(f"run   {out}: {len(problems)} problems x {len(ALGORITHMS)} x {n_trials}", flush=True)
    start = time.perf_counter()
    epoch, pop_size = profile
    block = SimpleNamespace(name=out.name, algorithms=ALGORITHMS, problems=list(problems))
    result = cml.run(
        cml.benchmark(block),
        epoch=epoch,
        pop_size=pop_size,
        n_trials=n_trials,
        n_jobs=-1,
        stop=cml.Stop(max_fe=gwo_v3.QUICK_NFE if quick else MAX_NFE),
        seed_base=gwo_v4.SEED_BASE,
        epoch_metrics=EPOCH_METRICS,
    )

    traces: list[tuple[object, ...]] = []
    runs: list[tuple[object, ...]] = []
    steps: list[tuple[object, ...]] = []
    for problem, by_algo in result.stats.items():
        for algo, st in by_algo.items():
            for key in TRACE_KEYS:  # the trace has them; keep v4's metric columns
                st.values.pop(f"{key}_mean", None)  # noqa: PD011  # a dict, not a DataFrame
                st.values.pop(f"{key}_final", None)  # noqa: PD011
            for i, final in enumerate(st.trials_fitness):
                seed = gwo_v4.SEED_BASE + i
                runs.append((problem, algo, i, seed, st.trials_init_best[i], final, st.trials_cv[i]))
                nfe = st.trials_nfe_trajectory[i]
                for k, best in zip(nfe, st.trials_convergence[i], strict=True):
                    steps.append((problem, algo, i, seed, int(k), best))
                if algo in TRACED:
                    series = st.trials_epoch_series[i]
                    traces.extend(
                        (problem, algo, i, seed, j + 1, int(nfe[j]), *(series[k][j] for k in TRACE_KEYS))
                        for j in trace_indices(len(nfe))
                    )

    out.mkdir(parents=True, exist_ok=True)
    cml.export_benchmark_to_csv(result, out)
    result.to_dataframe().to_csv(out / "all_metrics.csv")
    _write_convergence_csvs(result, out / "convergence")
    head = ["Problem", "Algorithm", "Trial_Index", "Seed"]
    pd.DataFrame(runs, columns=[*head, "Init_Best", "Final", "CV"]).to_csv(out / "runs.csv", index=False)
    pd.DataFrame(steps, columns=[*head, "NFE", "Best"]).to_csv(out / "trajectories.csv.gz", index=False)
    trace_cols = [*head, "epoch", "NFE", *TRACE_KEYS]
    pd.DataFrame(traces, columns=trace_cols).to_csv(out / "traces.csv.gz", index=False)
    partial = cml.export_benchmark_to_excel(result, out / "metrics.tmp.xlsx", charts=("ranking",))
    partial.replace(workbook)
    print(f"done  {out} in {time.perf_counter() - start:.0f} s", flush=True)


def write_versions(root: Path) -> None:
    def git(*args: str) -> str:
        repo = Path(__file__).resolve().parent
        command = ["git", *args]  # fixed arguments, run from the repository
        return subprocess.run(command, cwd=repo, capture_output=True, text=True, check=True).stdout.strip()  # noqa: S603

    packages = "cmenpy", "cmenlab", "opfunu-core", "enoppy-core", "numpy", "numba", "pandas"
    info = {
        "commit": git("rev-parse", "HEAD"),
        "uncommitted_changes": bool(git("status", "--porcelain", "--untracked-files=no")),
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "design": {
            "algorithms": ALGORITHMS,
            "traced": TRACED,
            "trials": gwo_v4.TRIALS,
            "seeds": f"{gwo_v4.SEED_BASE}-{gwo_v4.SEED_BASE + gwo_v4.TRIALS - 1}",
            "shift_seed": gwo_v4.SHIFT_SEED,
            "profiles": PROFILES,
            "trace": "epoch t = 1..T_eff; M_f after the update; <= 100 epochs, else ~100 evenly spaced",
        },
    }
    (root / "versions.json").write_text(json.dumps(info, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    parser.add_argument("--quick", action="store_true", help="tiny slice to check the script")
    args = parser.parse_args()
    root = ROOT.with_name(f"{ROOT.name}_quick") if args.quick else ROOT
    root.mkdir(parents=True, exist_ok=True)
    write_versions(root)
    benches = gwo_v4.suite_problems()
    gwo_v3.write_shift_vectors(benches["shifted"].problems, root / "shift_vectors.csv")  # type: ignore[attr-defined]
    profiles = gwo_v3.QUICK_PROFILES if args.quick else PROFILES
    for suite in gwo_v4.SUITE_ORDER:
        start = time.perf_counter()
        for dimension, problems in blocks(suite, benches[suite], quick=args.quick):
            for profile in profiles:
                out = root / suite / dimension / f"E{profile[0]}xP{profile[1]}"
                run_block(out, problems, profile, 2 if args.quick else gwo_v4.TRIALS, quick=args.quick)
        consolidate(root)
        gwo_v4.write_manifest(root / suite)
        print(f"suite {suite} finished in {time.perf_counter() - start:.0f} s", flush=True)
    print("v5 finished", flush=True)


if __name__ == "__main__":
    main()
