"""Budget sweep of LNGWO, ILSMGWO and GWO on engineering, CEC2014, shifted and math problems at 50,000 NFE.

The full sweep takes days of compute. Every finished block is saved, so rerunning the command resumes it:

    uv run python examples/gwo_budget_sweep.py
    uv run python examples/gwo_budget_sweep.py --quick  # check the script

Each (suite, dimension, profile) block writes trial_results.csv (every trial, with constraint violation
and feasibility), all_metrics.csv, convergence/<problem>.csv (mean over trials, every epoch) and
metrics.xlsx; ``sweep_metrics.xlsx`` gathers all blocks and ``shift_vectors.csv`` holds the shifted
suite's vectors. Populations are not stored.
"""

import argparse
import time
from collections.abc import Iterator, Sequence
from pathlib import Path
from types import SimpleNamespace

import cmenpy as cm
import numpy as np
import pandas as pd
from cmenpy.context import Context

import cmenlab as cml
from cmenlab.collections import greedy, uniform_init
from cmenlab.collections.gwo import _Kernels as GWOKernels
from cmenlab.problems.opfunu_suite import OPFUNU_STANDARD_FUNCS, get_shifted_opfunu_problem
from cmenlab.reporting.excel_exporter import _write_convergence_csvs

OUT = Path("examples_output/gwo_budget_sweep")


@cm.module
class Kernels:
    @cm.precompile
    def invariant_hunt(  # noqa: PLR0913
        x: np.ndarray,
        leaders: np.ndarray,
        r1: np.ndarray,
        r2: np.ndarray,
        f_a: np.ndarray,
        f_c: np.ndarray,
        a: float,
    ) -> np.ndarray:
        """Mean over the leaders of ``X - A * C * |X - x|``; ``A`` and ``C`` are drawn per dimension."""
        out = np.empty_like(x)
        for i in range(x.shape[0]):
            for d in range(x.shape[1]):
                total = 0.0
                for j in range(leaders.shape[0]):
                    big_a = 2.0 * f_a[i] * a * (2.0 * r1[i, j, d] - 1.0)  # f_a = 0.5 -> GWO's A
                    big_c = 4.0 * f_c[i] * r2[i, j, d]  # f_c = 0.5 -> GWO's C = 2 rand
                    total += leaders[j, d] - big_a * big_c * abs(leaders[j, d] - x[i, d])
                out[i, d] = total / leaders.shape[0]
        return out

    @cm.precompile
    def log_hunt(x: np.ndarray, leaders: np.ndarray, r1: np.ndarray, r2: np.ndarray, a: float) -> np.ndarray:
        """GWO's move with ``C = a * rand``."""
        out = np.empty_like(x)
        for i in range(x.shape[0]):
            for d in range(x.shape[1]):
                total = 0.0
                for j in range(leaders.shape[0]):
                    distance = abs(a * r2[i, j, d] * leaders[j, d] - x[i, d])
                    total += leaders[j, d] - a * (2.0 * r1[i, j, d] - 1.0) * distance
                out[i, d] = total / leaders.shape[0]
        return out


def horizon(ctx: Context) -> int:
    """T_eff = epochs - 1: the initial population spends one epoch of the exact budget (epoch * pop_size
    evaluations), so evolve runs t = 1 .. epochs - 1 and the schedules reach a = 0 at the last update."""
    return max(int(ctx.epochs) - 1, 1)


def ranked(ctx: Context) -> tuple[np.ndarray, np.ndarray]:
    """Positions and the three best of them (the lab always minimises)."""
    pop = cm.PopulationSwarm(ctx.buff)
    x = np.array(cm.cast(pop.X), dtype=float)
    return x, x[np.argsort(np.array(cm.cast(pop.F), dtype=float), kind="stable")[:3]]


def randc(rng: np.random.Generator, loc: np.ndarray) -> np.ndarray:
    """Truncated Cauchy: f ~ Cauchy(loc, 0.1), redrawn while f < 0, capped at 1."""
    f = loc + 0.1 * rng.standard_cauchy(len(loc))
    negative = f < 0
    while negative.any():
        f[negative] = loc[negative] + 0.1 * rng.standard_cauchy(int(negative.sum()))
        negative = f < 0
    return np.asarray(np.minimum(f, 1.0))


@cm.template
class ILSMGWO(Kernels):
    """
    ILSMGWO: Invariant Log-nonlinear Shared-Memory Grey Wolf Optimizer.

    LSMGWO without its bias toward the origin. The move uses the distance C·|X_j - x| instead of
    |C·X_j - x|, and A and C are drawn per dimension, so the search is invariant to translating the
    problem (f(x) and f(x - o) on shifted bounds give the same trajectory for the same seed). The adaptive
    memory is L-SHADE's (H = 6 slots at 0.5, a random slot per wolf, truncated Cauchy, weighted Lehmer mean
    over successes) and it scales A and C.

    Per epoch t of T (1-based):
        * a = 2 * (1 - (t / T) ** ln(t + 1))                              (ln(t + 1): a > 0 at t = 1)
        * leaders X_1..X_3 = the 3 best wolves
        * for wolf i: fA_i, fC_i = randc(M_f[random slot])
          for each leader j and dimension d:
              A = 2 * fA_i * a * (2 * rand - 1),   C = 4 * fC_i * rand
              Y_j = X_j - A * C * |X_j - x_i|
          x_i' = mean(Y_1, Y_2, Y_3), clipped to the bounds
        * greedy parent/child selection
        * S = wolves whose child improved; if S is not empty:
          w_i = |f_child - f_parent| / sum over S;
          M_f[k] = weighted Lehmer mean of {fA_i, fC_i : i in S};  k = (k + 1) mod H
    """

    CATEGORY = "swarm"

    memory_size: cm.Argument[int, (0, 10000), 6]  # slots H (L-SHADE uses 6); 0 means H = pop_size

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)
        self.m_f = np.full(self.memory_size or cm.PopulationSwarm(ctx.buff).size, 0.5)
        self.slot = 0

    def evolve(self, e: int, ctx: Context) -> None:
        t = e + 1  # cmenpy counts epochs from 0
        a = 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(t + 1.0))
        x, leaders = ranked(ctx)
        n, ndim = x.shape
        loc = self.m_f[ctx.rng.integers(0, len(self.m_f), n)]
        f_a, f_c = randc(ctx.rng, loc), randc(ctx.rng, loc)
        shape = (n, len(leaders), ndim)
        children = self.invariant_hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), f_a, f_c, a)
        good, gain = greedy(ctx, ctx.bounds.clip(children))

        if good.any():
            diff = np.abs(gain[good])
            total = diff.sum()
            usable = np.isfinite(total) and total > 0
            w = diff / total if usable else np.full(len(diff), 1.0 / len(diff))
            f = np.concatenate([f_a[good], f_c[good]])
            weights = np.concatenate([w, w]) / 2.0
            den = np.sum(weights * f)
            if den > 0:
                self.m_f[self.slot] = np.sum(weights * f**2) / den
                self.slot = (self.slot + 1) % len(self.m_f)


@cm.template
class LNGWO(Kernels):
    """
    LNGWO: Log-Nonlinear Grey Wolf Optimizer.

    Differences from the collection's GWO:
        * a = 2 * (1 - (t / T) ** ln(max(t, 2))) instead of the linear 2 -> 0 schedule
          (ln(max(t, 2)) avoids ln(1) = 0, which would give a = 0 at t = 1)
        * C = a * rand instead of C = 2 * rand
    """

    CATEGORY = "swarm"

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        t = e + 1  # cmenpy counts epochs from 0
        a = 2.0 * (1.0 - (t / horizon(ctx)) ** np.log(max(t, 2)))  # ln(1) = 0 would make a = 0
        x, leaders = ranked(ctx)
        shape = (len(x), len(leaders), x.shape[1])
        children = self.log_hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), a)
        greedy(ctx, ctx.bounds.clip(children))


@cm.template
class GWO(GWOKernels):
    """The collection's GWO with the sweep's horizon: a = 2 - 2 t / T_eff, so a = 0 at the last update."""

    CATEGORY = "swarm"

    def initialize(self, ctx: Context) -> None:
        uniform_init(ctx)

    def evolve(self, e: int, ctx: Context) -> None:
        x, leaders = ranked(ctx)
        a = 2.0 - 2.0 * (e + 1) / horizon(ctx)
        shape = (len(x), len(leaders), x.shape[1])
        greedy(ctx, ctx.bounds.clip(self.hunt(x, leaders, ctx.rng.random(shape), ctx.rng.random(shape), a)))


# `algorithms` takes registry names, so register the classes before declaring the benchmarks.
cml.ALGORITHM_REGISTRY["LNGWO"] = LNGWO
cml.ALGORITHM_REGISTRY["GWO"] = GWO  # this script only: the collection GWO with T_eff
cml.ALGORITHM_REGISTRY["ILSMGWO"] = ILSMGWO

ALGORITHMS = "LNGWO", "ILSMGWO", "GWO"
MAX_NFE = 50_000
N_TRIALS = 15
MATH_DIMS = 10, 20, 30, 50, 80, 120
CEC_DIMS = 10, 20, 30, 50, 100  # the only dimensions CEC2014 provides up to 100

# (epoch, pop_size): every pair with epoch * pop_size = MAX_NFE is followed later by its mirror.
# The initial population counts towards the budget, so a profile evolves epoch - 1 generations.
PROFILES = (
    (10, 5000),
    (100, 500),
    (500, 100),
    (5000, 10),
    (25, 2000),
    (2000, 25),
    (50, 1000),
    (1000, 50),
    (200, 250),
    (250, 200),
)

SEED_BASE = 42  # trial i uses seed SEED_BASE + i for every algorithm
# Math functions unusable from this dimension on (see the factory56 known issues): Deb03 is NaN almost
# everywhere, OddSquare raises from 30D, Katsuura overflows at 80D and 120D, Mishra07 at 120D.
UNUSABLE_FROM = {"Deb03": 0, "OddSquare": 30, "Katsuura": 80, "Mishra07": 120}
# Engineering problems with no feasible point.
NO_FEASIBLE_POINT = {"Enoppy_PDP_5D", "Enoppy_PFSP_3D", "Enoppy_TRP_8D"}


def _usable(p: cml.Problem) -> bool:
    return p.n_dims in MATH_DIMS and p.n_dims < UNUSABLE_FROM.get(p.name.split("_")[1], np.inf)


# LennardJones has no 80D/120D version: opfunu hands back a 6D one (twice), so the n_dims test drops it.
math_problems = [p for p in cml.search_problems("all", filter="math", ndim=MATH_DIMS) if _usable(p)]
SHIFT_SEED = 2014
SHIFT_VECTORS: dict[cml.Problem, np.ndarray] = {}  # filled by shifted_problem


def shifted_problem(name: str, ndim: int, index: int, seed: int = SHIFT_SEED) -> cml.Problem:
    """f(x - o) with o_d ~ U(0.8 lb_d, 0.8 ub_d), CEC style; coordinates are redrawn until x* + o is inside
    the bounds. The generator depends only on (seed, ndim, index), so every algorithm sees one o."""
    rng = np.random.default_rng([seed, ndim, index])
    base = get_shifted_opfunu_problem(name, ndim, shift_vector=np.zeros(ndim))  # x_global = base optimum
    low, up, x_base = base.low, base.up, base.x_global
    o = rng.uniform(0.8 * low, 0.8 * up)
    for _ in range(1000):
        outside = (x_base + o < low) | (x_base + o > up)
        if not outside.any():
            problem = get_shifted_opfunu_problem(name, ndim, shift_vector=o)
            SHIFT_VECTORS[problem] = o
            return problem
        o[outside] = rng.uniform(0.8 * low[outside], 0.8 * up[outside])
    raise ValueError(f"{name} {ndim}D: no shift keeps the optimum inside the bounds")


SHIFTED_NAMES = [k for k in OPFUNU_STANDARD_FUNCS if k != "ShiftedAckley"]
shifted_problems = [shifted_problem(n, d, i) for d in MATH_DIMS for i, n in enumerate(SHIFTED_NAMES)]


def write_shift_vectors(root: Path) -> None:
    """``shift_vectors.csv``: one row per (problem, coordinate) with the shift o_d and the optimum x*_d."""
    root.mkdir(parents=True, exist_ok=True)
    rows = [
        (p.name, p.n_dims, d + 1, o[d], np.asarray(p.x_global)[d])
        for p, o in SHIFT_VECTORS.items()
        for d in range(p.n_dims)
    ]
    pd.DataFrame(rows, columns=["problem", "dim", "coordinate", "shift", "x_global"]).to_csv(
        root / "shift_vectors.csv", index=False
    )


cec_problems = cml.search_problems("all", filter="cec", ndim=CEC_DIMS)
eng_problems = [p for p in cml.search_problems("all", filter="eng") if p.name not in NO_FEASIBLE_POINT]


@cml.benchmark
class MathBenchmark:
    algorithms = ALGORITHMS
    problems = math_problems


@cml.benchmark
class CecBenchmark:
    algorithms = ALGORITHMS
    problems = cec_problems


@cml.benchmark
class ShiftedBenchmark:
    algorithms = ALGORITHMS
    problems = shifted_problems


@cml.benchmark
class EngineeringBenchmark:
    algorithms = ALGORITHMS
    problems = eng_problems


SUITES = (
    ("eng", EngineeringBenchmark),
    ("cec", CecBenchmark),
    ("shifted", ShiftedBenchmark),
    ("math", MathBenchmark),
)  # priority order: each suite finishes, every profile included, before the next one starts


def blocks(suite: str, bench: object, *, quick: bool) -> Iterator[tuple[str, Sequence[cml.Problem]]]:
    """Yield (dimension label, problems) of one suite. One block at a time keeps memory bounded."""
    problems: Sequence[cml.Problem] = bench.problems  # type: ignore[attr-defined]
    if suite == "eng":
        yield "fixed", problems[:2] if quick else problems
        return
    dims = sorted({p.n_dims for p in problems})
    for dim in dims[:1] if quick else dims:
        selected = [p for p in problems if p.n_dims == dim]
        yield f"{dim}D", selected[:2] if quick else selected


def consolidate(root: Path) -> None:
    """Rebuild ``sweep_metrics.xlsx`` from every finished block."""
    frames = []
    for table in sorted(root.glob("*/*/E*xP*/all_metrics.csv")):
        if not (table.parent / "metrics.xlsx").exists():
            continue  # unfinished block
        suite, dimension, profile = table.parent.relative_to(root).parts
        epoch, pop_size = (int(v) for v in profile.removeprefix("E").split("xP"))
        frame = pd.read_csv(table)
        frame.insert(0, "pop_size", pop_size)
        frame.insert(0, "epoch", epoch)
        frame.insert(0, "dimension", dimension)
        frame.insert(0, "suite", suite)
        frames.append(frame)
    metrics = pd.concat(frames, ignore_index=True)

    # rank of each algorithm on each problem (1 = best), then averaged per suite and profile
    oriented = metrics["mean"].where(~metrics["maximize"], -metrics["mean"])
    cells = ["suite", "dimension", "epoch", "pop_size", "problem"]
    metrics["problem_rank"] = oriented.groupby([metrics[c] for c in cells]).rank(na_option="bottom")
    ranks = metrics.pivot_table(
        index=["suite", "epoch", "pop_size"], columns="algorithm", values="problem_rank", aggfunc="mean"
    )

    partial = root / "sweep_metrics.tmp.xlsx"
    with pd.ExcelWriter(partial, engine="openpyxl") as writer:
        metrics.to_excel(writer, sheet_name="Metrics", index=False, freeze_panes=(1, 0))
        flat = ranks.reset_index()  # plain rows, so the sheet can be filtered
        flat.to_excel(writer, sheet_name="Mean Rank by Profile", index=False)
    partial.replace(root / "sweep_metrics.xlsx")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    parser.add_argument("--quick", action="store_true", help="tiny slice to check the script")
    quick = parser.parse_args().quick

    root = OUT.with_name(f"{OUT.name}_quick") if quick else OUT
    profiles = ((10, 50), (50, 10)) if quick else PROFILES
    n_trials = 2 if quick else N_TRIALS
    max_nfe = 500 if quick else MAX_NFE

    write_shift_vectors(root)
    for suite, bench in SUITES:
        for (epoch, pop_size), (dimension, problems) in (
            (profile, block) for block in blocks(suite, bench, quick=quick) for profile in profiles
        ):
            out = root / suite / dimension / f"E{epoch}xP{pop_size}"
            workbook = out / "metrics.xlsx"
            if workbook.exists():
                print(f"skip  {out} (already done)", flush=True)
                continue
            print(f"run   {out}: {len(problems)} problems x {len(ALGORITHMS)} x {n_trials}", flush=True)
            start = time.perf_counter()
            block = SimpleNamespace(name=f"{suite}_{dimension}", algorithms=ALGORITHMS, problems=problems)
            result = cml.run(
                cml.benchmark(block),
                epoch=epoch,
                pop_size=pop_size,
                n_trials=n_trials,
                n_jobs=-1,  # every trial is its own task on a pool of all cores
                stop=cml.Stop(max_fe=max_nfe),
                seed_base=SEED_BASE,
            )
            out.mkdir(parents=True, exist_ok=True)
            cml.export_benchmark_to_csv(result, out)  # includes every single trial
            result.to_dataframe().to_csv(out / "all_metrics.csv")
            _write_convergence_csvs(result, out / "convergence")  # mean over trials, every epoch
            # written last and renamed: its presence marks the block as finished
            partial = cml.export_benchmark_to_excel(result, out / "metrics.tmp.xlsx", charts=("ranking",))
            partial.replace(workbook)
            consolidate(root)
            print(f"done  {out} in {time.perf_counter() - start:.0f} s", flush=True)
        print(f"suite {suite} finished", flush=True)
    consolidate(root)
    print(f"metrics: {root / 'sweep_metrics.xlsx'}")


if __name__ == "__main__":
    main()
