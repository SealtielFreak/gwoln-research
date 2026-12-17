"""Compare the final solution quality of stochastic optimizers against a control.

Reads a long-format CSV with one row per independent run and writes:

- ``descriptive.csv``: best, worst, mean, median, standard deviation, quartiles,
  IQR and number of runs per problem and algorithm.
- ``pairwise.csv``: per-problem two-sided Wilcoxon rank-sum (Mann-Whitney U)
  tests of the control against every competitor, Holm-adjusted over the whole
  family of problem-by-competitor tests, with the Vargha-Delaney A12 effect size
  and an outcome marker from the control's point of view.
- ``win_tie_loss.csv``: counts of significant wins, ties and losses.
- ``friedman.csv`` and ``posthoc.csv``: Friedman and Iman-Davenport tests on
  per-problem summaries, average ranks, and a Holm-adjusted all-versus-control
  post-hoc based on rank differences.
- ``paper_table.csv`` and ``summary.md``: paper-ready tables.

The value column is minimized by default (for example the error f(x) - f*).
Pass ``--maximize`` for maximization.

Example:
    python compare_final.py results.csv --control ML-LSHADE --out-dir stats
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def holm(p_values: np.ndarray) -> np.ndarray:
    """Return Holm-adjusted p-values in the original order.

    Args:
        p_values: Raw p-values.

    Returns:
        Adjusted p-values, monotone in the sorted order and capped at 1.
    """
    p = np.asarray(p_values, dtype=float)
    m = p.size
    if m == 0:
        return p
    order = np.argsort(p)
    scaled = (m - np.arange(m)) * p[order]
    adjusted_sorted = np.minimum(np.maximum.accumulate(scaled), 1.0)
    adjusted = np.empty(m)
    adjusted[order] = adjusted_sorted
    return adjusted


def a12(control: np.ndarray, competitor: np.ndarray) -> float:
    """Return the Vargha-Delaney A12 for a minimized loss.

    A12 is the probability that a random run of the control yields a smaller
    loss than a random run of the competitor, counting ties as one half.
    Values above 0.5 favor the control.
    """
    x = np.asarray(control, dtype=float)[:, None]
    y = np.asarray(competitor, dtype=float)[None, :]
    return float(np.mean((x < y) + 0.5 * (x == y)))


def a12_magnitude(value: float) -> str:
    """Label an A12 value with the conventional Vargha-Delaney thresholds."""
    distance = abs(value - 0.5)
    if distance < 0.06:
        return "negligible"
    if distance < 0.14:
        return "small"
    if distance < 0.21:
        return "medium"
    return "large"


def rank_sum_p(control: np.ndarray, competitor: np.ndarray) -> float:
    """Return the two-sided Mann-Whitney U p-value, or 1.0 when undefined."""
    if np.unique(np.concatenate([control, competitor])).size == 1:
        return 1.0
    result = stats.mannwhitneyu(control, competitor, alternative="two-sided")
    p = float(result.pvalue)
    return 1.0 if np.isnan(p) else p


def descriptive(df: pd.DataFrame, maximize: bool) -> pd.DataFrame:
    """Compute per-problem, per-algorithm descriptive statistics.

    Args:
        df: Frame with columns problem, algorithm and value.
        maximize: Whether larger values are better.

    Returns:
        Frame with one row per problem and algorithm.
    """
    grouped = df.groupby(["problem", "algorithm"])["value"]
    out = grouped.agg(
        best="max" if maximize else "min",
        worst="min" if maximize else "max",
        mean="mean",
        median="median",
        std="std",
        q1=lambda s: s.quantile(0.25),
        q3=lambda s: s.quantile(0.75),
        n="count",
    ).reset_index()
    out["iqr"] = out["q3"] - out["q1"]
    return out


def pairwise(
    df: pd.DataFrame, control: str, alpha: float
) -> pd.DataFrame:
    """Run per-problem rank-sum tests of the control against each competitor.

    Args:
        df: Frame with columns problem, algorithm and loss (minimized).
        control: Name of the control algorithm.
        alpha: Significance level applied to Holm-adjusted p-values.

    Returns:
        Frame with raw and adjusted p-values, A12, magnitude and outcome.
    """
    rows = []
    for problem, block in df.groupby("problem"):
        reference = block.loc[block["algorithm"] == control, "loss"].to_numpy()
        if reference.size == 0:
            continue
        for competitor, sub in block.groupby("algorithm"):
            if competitor == control:
                continue
            other = sub["loss"].to_numpy()
            effect = a12(reference, other)
            rows.append(
                {
                    "problem": problem,
                    "competitor": competitor,
                    "p_raw": rank_sum_p(reference, other),
                    "a12": effect,
                    "a12_magnitude": a12_magnitude(effect),
                }
            )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["p_holm"] = holm(out["p_raw"].to_numpy())
    significant = out["p_holm"] < alpha
    out["outcome"] = np.where(
        significant & (out["a12"] > 0.5),
        "+",
        np.where(significant & (out["a12"] < 0.5), "-", "="),
    )
    return out[
        ["problem", "competitor", "p_raw", "p_holm", "a12", "a12_magnitude", "outcome"]
    ]


def win_tie_loss(pairs: pd.DataFrame) -> pd.DataFrame:
    """Count wins (+), ties (=) and losses (-) of the control per competitor."""
    counts = pairs.groupby(["competitor", "outcome"]).size().unstack(fill_value=0)
    for marker in ("+", "=", "-"):
        if marker not in counts.columns:
            counts[marker] = 0
    counts = counts[["+", "=", "-"]].rename(
        columns={"+": "wins", "=": "ties", "-": "losses"}
    )
    return counts.reset_index()


def friedman(
    df: pd.DataFrame, control: str, aggregate: str, alpha: float
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, float]]:
    """Run Friedman, Iman-Davenport and a Holm all-versus-control post-hoc.

    Problems where any algorithm is missing are dropped. Ranks are computed per
    problem on the aggregated loss, with average ranks for ties (rank 1 is best).

    Args:
        df: Frame with columns problem, algorithm and loss.
        control: Name of the control algorithm.
        aggregate: ``median`` or ``mean`` per problem and algorithm.
        alpha: Significance level applied to Holm-adjusted p-values.

    Returns:
        Average ranks, post-hoc table and a dictionary of global statistics.
    """
    table = df.groupby(["problem", "algorithm"])["loss"].agg(aggregate).unstack()
    table = table.dropna(axis=0, how="any")
    n_problems, k = table.shape
    ranks = table.rank(axis=1, method="average")
    mean_ranks = ranks.mean(axis=0).sort_values()
    ranking = mean_ranks.rename("average_rank").reset_index()
    ranking.columns = ["algorithm", "average_rank"]
    summary: dict[str, float] = {"problems": float(n_problems), "algorithms": float(k)}
    if k < 3 or n_problems < 2:
        return ranking, pd.DataFrame(), summary
    chi2, p_value = stats.friedmanchisquare(*[table[c].to_numpy() for c in table.columns])
    denominator = n_problems * (k - 1) - chi2
    if denominator > 0:
        f_stat = (n_problems - 1) * chi2 / denominator
        p_iman = float(stats.f.sf(f_stat, k - 1, (k - 1) * (n_problems - 1)))
    else:
        f_stat, p_iman = float("inf"), 0.0
    summary.update(
        {
            "friedman_chi2": float(chi2),
            "friedman_p": float(p_value),
            "iman_davenport_f": float(f_stat),
            "iman_davenport_p": p_iman,
        }
    )
    if control not in mean_ranks.index:
        return ranking, pd.DataFrame(), summary
    standard_error = np.sqrt(k * (k + 1) / (6.0 * n_problems))
    rows = []
    for competitor, rank in mean_ranks.items():
        if competitor == control:
            continue
        z = (rank - mean_ranks[control]) / standard_error
        rows.append(
            {
                "competitor": competitor,
                "rank_difference": rank - mean_ranks[control],
                "z": z,
                "p_raw": float(2.0 * stats.norm.sf(abs(z))),
            }
        )
    posthoc = pd.DataFrame(rows)
    posthoc["p_holm"] = holm(posthoc["p_raw"].to_numpy())
    posthoc["control_better"] = (posthoc["p_holm"] < alpha) & (posthoc["z"] > 0)
    return ranking, posthoc, summary


def paper_table(
    desc: pd.DataFrame, pairs: pd.DataFrame, control: str, center: str, digits: int
) -> pd.DataFrame:
    """Build a problems-by-algorithms table with center, spread and markers.

    Args:
        desc: Output of :func:`descriptive`.
        pairs: Output of :func:`pairwise`.
        control: Name of the control algorithm.
        center: ``median`` (with IQR) or ``mean`` (with standard deviation).
        digits: Significant digits in scientific notation.

    Returns:
        Frame indexed by problem with one formatted column per algorithm.
    """
    spread = "iqr" if center == "median" else "std"
    markers = {
        (row.problem, row.competitor): row.outcome for row in pairs.itertuples()
    }

    def cell(row: pd.Series) -> str:
        text = f"{row[center]:.{digits}e} ({row[spread]:.{digits}e})"
        marker = markers.get((row["problem"], row["algorithm"]))
        return f"{text} {marker}" if marker else text

    formatted = desc.assign(cell=desc.apply(cell, axis=1))
    table = formatted.pivot(index="problem", columns="algorithm", values="cell")
    ordered = [control] + [c for c in table.columns if c != control]
    return table[[c for c in ordered if c in table.columns]]


def to_markdown(frame: pd.DataFrame, float_format: str = "{:.4g}") -> str:
    """Render a frame as a Markdown table without extra dependencies."""
    header = "| " + " | ".join(str(c) for c in frame.columns) + " |"
    divider = "| " + " | ".join("---" for _ in frame.columns) + " |"
    lines = [header, divider]
    for values in frame.itertuples(index=False):
        cells = [
            float_format.format(v) if isinstance(v, (float, np.floating)) else str(v)
            for v in values
        ]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def load(path: Path, columns: dict[str, str]) -> pd.DataFrame:
    """Load the CSV and rename the configured columns to the standard names."""
    df = pd.read_csv(path)
    missing = [source for source in columns.values() if source not in df.columns]
    if missing:
        raise SystemExit(f"Missing columns in {path}: {missing}")
    df = df.rename(columns={source: target for target, source in columns.items()})
    df = df[list(columns)].copy()
    df["algorithm"] = df["algorithm"].astype(str)
    df["problem"] = df["problem"].astype(str)
    return df


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", type=Path, help="Long-format CSV, one row per run.")
    parser.add_argument("--control", required=True, help="Name of the proposed algorithm.")
    parser.add_argument("--out-dir", type=Path, default=Path("stats"))
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--maximize", action="store_true")
    parser.add_argument("--aggregate", choices=["median", "mean"], default="median")
    parser.add_argument("--center", choices=["median", "mean"], default="median")
    parser.add_argument("--digits", type=int, default=2)
    parser.add_argument("--algorithm-col", default="algorithm")
    parser.add_argument("--problem-col", default="problem")
    parser.add_argument("--run-col", default="run")
    parser.add_argument("--value-col", default="value")
    return parser.parse_args()


def main() -> None:
    """Run the full comparison and write every output file."""
    args = parse_args()
    columns = {
        "algorithm": args.algorithm_col,
        "problem": args.problem_col,
        "run": args.run_col,
        "value": args.value_col,
    }
    df = load(args.csv, columns)
    if args.control not in set(df["algorithm"]):
        raise SystemExit(f"Control '{args.control}' not found in the algorithm column.")
    df["loss"] = -df["value"] if args.maximize else df["value"]
    args.out_dir.mkdir(parents=True, exist_ok=True)

    desc = descriptive(df, args.maximize)
    pairs = pairwise(df, args.control, args.alpha)
    wtl = win_tie_loss(pairs) if not pairs.empty else pd.DataFrame()
    ranking, posthoc, summary = friedman(df, args.control, args.aggregate, args.alpha)
    table = paper_table(desc, pairs, args.control, args.center, args.digits)

    desc.to_csv(args.out_dir / "descriptive.csv", index=False)
    pairs.to_csv(args.out_dir / "pairwise.csv", index=False)
    wtl.to_csv(args.out_dir / "win_tie_loss.csv", index=False)
    ranking.to_csv(args.out_dir / "friedman.csv", index=False)
    posthoc.to_csv(args.out_dir / "posthoc.csv", index=False)
    table.to_csv(args.out_dir / "paper_table.csv")

    spread = "IQR" if args.center == "median" else "standard deviation"
    sections = [
        "# Final-quality comparison",
        "",
        f"Control: {args.control}. Direction: {'maximize' if args.maximize else 'minimize'}. "
        f"Alpha: {args.alpha}. Runs per cell: {int(desc['n'].min())} to {int(desc['n'].max())}.",
        "",
        "## Per-problem table",
        "",
        f"Cells: {args.center} ({spread}). Markers compare the control with each competitor: "
        "+ control significantly better, = no significant difference, - control significantly worse "
        "(two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).",
        "",
        to_markdown(table.reset_index()),
        "",
        "## Wins, ties and losses of the control",
        "",
        to_markdown(wtl) if not wtl.empty else "Not available.",
        "",
        "## Friedman average ranks",
        "",
        f"Per-problem {args.aggregate} of the loss; rank 1 is best.",
        "",
        to_markdown(ranking),
        "",
    ]
    if "friedman_p" in summary:
        sections += [
            f"Friedman chi2 = {summary['friedman_chi2']:.4g}, p = {summary['friedman_p']:.4g}; "
            f"Iman-Davenport F = {summary['iman_davenport_f']:.4g}, p = {summary['iman_davenport_p']:.4g}; "
            f"{int(summary['problems'])} problems, {int(summary['algorithms'])} algorithms.",
            "",
            "## Post-hoc against the control (Holm)",
            "",
            to_markdown(posthoc) if not posthoc.empty else "Not available.",
            "",
        ]
    else:
        sections += ["Friedman test needs at least three algorithms and two problems.", ""]
    (args.out_dir / "summary.md").write_text("\n".join(sections), encoding="utf-8")
    print(f"Wrote outputs to {args.out_dir.resolve()}")


if __name__ == "__main__":
    main()
