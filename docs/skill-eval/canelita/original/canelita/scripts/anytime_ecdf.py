"""Anytime performance analysis: ECDF, area under the ECDF, ERT and fixed budget.

Reads a long-format CSV of logged search progress with one row per logged
evaluation and writes:

- ``hitting_times.csv``: evaluations needed by each run to reach each target.
- ``ecdf.csv``: aggregated ECDF per algorithm on a log-spaced budget grid, i.e.
  the fraction of (problem, run, target) triples solved within each budget.
- ``auc.csv``: normalized area under each ECDF over the log10 budget axis.
- ``ert.csv``: expected running time and success rate per problem, algorithm
  and selected target.
- ``fixed_budget.csv``: median and quartiles of the best-so-far value at
  fractions of each problem's maximum budget.

The value column must be minimized and comparable with the targets, typically
the error f(x) - f* (best-so-far or current; the script takes the running
minimum per run).

Example:
    python anytime_ecdf.py traces.csv --out-dir anytime --n-targets 51
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def make_targets(low: float, high: float, count: int) -> np.ndarray:
    """Return ``count`` log-spaced targets from ``high`` down to ``low``."""
    return np.logspace(np.log10(high), np.log10(low), count)


def run_hitting_times(
    evaluations: np.ndarray, values: np.ndarray, targets: np.ndarray
) -> np.ndarray:
    """Return the first evaluation at which a run reaches each target.

    Args:
        evaluations: Evaluation counts of the logged points, any order.
        values: Logged values at those evaluations (minimized).
        targets: Target values.

    Returns:
        Array with one hitting time per target, ``inf`` when never reached.
    """
    order = np.argsort(evaluations, kind="stable")
    evals = evaluations[order]
    best = np.minimum.accumulate(values[order])
    reached = best[None, :] <= targets[:, None]
    hit_any = reached.any(axis=1)
    first = reached.argmax(axis=1)
    return np.where(hit_any, evals[first].astype(float), np.inf)


def hitting_table(df: pd.DataFrame, targets: np.ndarray) -> pd.DataFrame:
    """Compute hitting times for every run and target.

    Args:
        df: Frame with columns algorithm, problem, run, evaluations and value.
        targets: Target values.

    Returns:
        Long frame with algorithm, problem, run, run_budget, target and hit.
    """
    frames = []
    for (algorithm, problem, run), block in df.groupby(["algorithm", "problem", "run"]):
        evals = block["evaluations"].to_numpy(dtype=float)
        hits = run_hitting_times(evals, block["value"].to_numpy(dtype=float), targets)
        frames.append(
            pd.DataFrame(
                {
                    "algorithm": algorithm,
                    "problem": problem,
                    "run": run,
                    "run_budget": evals.max(),
                    "target": targets,
                    "hit": hits,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def ecdf_curves(hits: pd.DataFrame, budgets: np.ndarray) -> pd.DataFrame:
    """Return the aggregated ECDF per algorithm on the budget grid."""
    rows = []
    for algorithm, block in hits.groupby("algorithm"):
        times = np.sort(block["hit"].to_numpy())
        solved = np.searchsorted(times, budgets, side="right") / times.size
        rows.append(pd.DataFrame({"algorithm": algorithm, "budget": budgets, "ecdf": solved}))
    return pd.concat(rows, ignore_index=True)


def ecdf_auc(curves: pd.DataFrame) -> pd.DataFrame:
    """Return the area under each ECDF, normalized to [0, 1] over log10 budget."""
    rows = []
    for algorithm, block in curves.groupby("algorithm"):
        x = np.log10(block["budget"].to_numpy())
        y = block["ecdf"].to_numpy()
        width = x[-1] - x[0]
        integrate = getattr(np, "trapezoid", None) or np.trapz
        area = float(integrate(y, x) / width) if width > 0 else float(y[-1])
        rows.append({"algorithm": algorithm, "auc": area})
    return pd.DataFrame(rows).sort_values("auc", ascending=False)


def expected_running_time(hits: pd.DataFrame, targets: np.ndarray) -> pd.DataFrame:
    """Compute ERT and success rate for the selected targets.

    ERT is the sum, over runs, of the evaluations used until the target was hit
    (or the whole run budget when it was not) divided by the number of
    successful runs. It is ``inf`` when no run succeeds.
    """
    rows = []
    selected = hits[np.isin(hits["target"], targets)]
    for (problem, algorithm, target), block in selected.groupby(
        ["problem", "algorithm", "target"]
    ):
        success = np.isfinite(block["hit"].to_numpy())
        spent = np.where(success, block["hit"], block["run_budget"]).sum()
        n_success = int(success.sum())
        rows.append(
            {
                "problem": problem,
                "algorithm": algorithm,
                "target": target,
                "runs": int(success.size),
                "successes": n_success,
                "success_rate": n_success / success.size,
                "ert": spent / n_success if n_success else np.inf,
            }
        )
    return pd.DataFrame(rows)


def fixed_budget(df: pd.DataFrame, fractions: np.ndarray) -> pd.DataFrame:
    """Summarize the best-so-far value at fractions of each problem's budget.

    The budget of a problem is the largest evaluation count logged for it by any
    algorithm, so every algorithm is read at the same checkpoints.
    """
    rows = []
    for problem, block in df.groupby("problem"):
        checkpoints = fractions * block["evaluations"].max()
        for algorithm, sub in block.groupby("algorithm"):
            values_at = {checkpoint: [] for checkpoint in checkpoints}
            for _, run in sub.groupby("run"):
                order = np.argsort(run["evaluations"].to_numpy(), kind="stable")
                evals = run["evaluations"].to_numpy(dtype=float)[order]
                best = np.minimum.accumulate(run["value"].to_numpy(dtype=float)[order])
                for checkpoint in checkpoints:
                    index = np.searchsorted(evals, checkpoint, side="right") - 1
                    if index >= 0:
                        values_at[checkpoint].append(best[index])
            for fraction, checkpoint in zip(fractions, checkpoints):
                sample = np.asarray(values_at[checkpoint])
                if sample.size == 0:
                    continue
                rows.append(
                    {
                        "problem": problem,
                        "algorithm": algorithm,
                        "budget_fraction": fraction,
                        "evaluations": checkpoint,
                        "runs": int(sample.size),
                        "median": float(np.median(sample)),
                        "q1": float(np.quantile(sample, 0.25)),
                        "q3": float(np.quantile(sample, 0.75)),
                    }
                )
    return pd.DataFrame(rows)


def parse_float_list(text: str) -> np.ndarray:
    """Parse a comma-separated list of floats."""
    return np.array([float(item) for item in text.split(",") if item.strip()])


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", type=Path, help="Long-format CSV, one row per logged evaluation.")
    parser.add_argument("--out-dir", type=Path, default=Path("anytime"))
    parser.add_argument("--target-low", type=float, default=1e-8)
    parser.add_argument("--target-high", type=float, default=1e2)
    parser.add_argument("--n-targets", type=int, default=51)
    parser.add_argument("--n-budgets", type=int, default=100)
    parser.add_argument("--ert-targets", default="1e1,1e-1,1e-8", help="Comma-separated targets for ERT; each is snapped to the nearest generated target.")
    parser.add_argument("--fractions", default="0.01,0.1,0.25,0.5,1.0")
    parser.add_argument("--algorithm-col", default="algorithm")
    parser.add_argument("--problem-col", default="problem")
    parser.add_argument("--run-col", default="run")
    parser.add_argument("--evaluations-col", default="evaluations")
    parser.add_argument("--value-col", default="value")
    return parser.parse_args()


def main() -> None:
    """Run the anytime analysis and write every output file."""
    args = parse_args()
    columns = {
        "algorithm": args.algorithm_col,
        "problem": args.problem_col,
        "run": args.run_col,
        "evaluations": args.evaluations_col,
        "value": args.value_col,
    }
    df = pd.read_csv(args.csv)
    missing = [source for source in columns.values() if source not in df.columns]
    if missing:
        raise SystemExit(f"Missing columns in {args.csv}: {missing}")
    df = df.rename(columns={source: target for target, source in columns.items()})[list(columns)]
    df["algorithm"] = df["algorithm"].astype(str)
    df["problem"] = df["problem"].astype(str)
    if (df["evaluations"] <= 0).any():
        raise SystemExit("Evaluation counts must be positive.")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    targets = make_targets(args.target_low, args.target_high, args.n_targets)
    hits = hitting_table(df, targets)
    budgets = np.logspace(
        np.log10(df["evaluations"].min()), np.log10(df["evaluations"].max()), args.n_budgets
    )
    curves = ecdf_curves(hits, budgets)
    auc = ecdf_auc(curves)
    requested = parse_float_list(args.ert_targets)
    snapped = np.unique(
        [targets[np.argmin(np.abs(np.log10(targets) - np.log10(t)))] for t in requested]
    )
    ert = expected_running_time(hits, snapped)
    budget_table = fixed_budget(df, parse_float_list(args.fractions))

    hits.to_csv(args.out_dir / "hitting_times.csv", index=False)
    curves.to_csv(args.out_dir / "ecdf.csv", index=False)
    auc.to_csv(args.out_dir / "auc.csv", index=False)
    ert.to_csv(args.out_dir / "ert.csv", index=False)
    budget_table.to_csv(args.out_dir / "fixed_budget.csv", index=False)
    print(f"Targets: {args.n_targets} from {args.target_high:g} to {args.target_low:g}")
    print(auc.to_string(index=False))
    print(f"Wrote outputs to {args.out_dir.resolve()}")


if __name__ == "__main__":
    main()
