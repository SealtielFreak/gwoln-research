"""Plot log-scale convergence curves (Mean +/- 95% CI) from Excel or CSV to SVG."""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from data_loader import load_tabular
from plot_style import apply_science_style, save_svg


def plot_convergence(
    df: pd.DataFrame,
    out_path: str,
    title: str | None = None,
    use_latex: bool = True,
) -> None:
    """Plot convergence curves from a DataFrame with columns: nfe, algorithm, mean[, std, n_runs]."""
    apply_science_style(use_latex=use_latex)
    fig, ax = plt.subplots()

    linestyles = ["-", "--", "-.", ":", "-", "--"]
    for idx, (alg, group) in enumerate(df.groupby("algorithm", sort=False)):
        group = group.sort_values("nfe")
        x = group["nfe"].to_numpy(dtype=float)
        mean = np.maximum(group["mean"].to_numpy(dtype=float), 1e-16)
        ax.plot(x, mean, linestyle=linestyles[idx % len(linestyles)], label=str(alg))

        if "std" in group.columns and "n_runs" in group.columns:
            ci95 = 1.96 * group["std"].to_numpy(dtype=float) / np.sqrt(group["n_runs"].to_numpy(dtype=float))
            lower = np.maximum(mean - ci95, 1e-16)
            upper = mean + ci95
            ax.fill_between(x, lower, upper, alpha=0.15)

    ax.set_yscale("log")
    ax.set_xlabel("Function Evaluations (NFE)")
    ax.set_ylabel(r"Error $|f(\mathbf{x}) - f(\mathbf{x}^*)|$")
    if title:
        ax.set_title(title)
    ax.legend(loc="upper right", frameon=True)

    saved = save_svg(fig, out_path)
    print(f"Saved: {saved}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot log-scale convergence curves (SVG).")
    parser.add_argument("--input", required=True, help="Excel (.xlsx/.xls) or CSV file.")
    parser.add_argument("--sheet", default="0", help="Excel sheet name or 0-based index (default: 0).")
    parser.add_argument("--out", default="figures/convergence.svg", help="Output SVG path.")
    parser.add_argument("--title", default=None, help="Optional plot title.")
    parser.add_argument("--no-latex", action="store_true", help="Disable TeX text rendering.")
    args = parser.parse_args()

    sheet = int(args.sheet) if args.sheet.isdigit() else args.sheet
    df = load_tabular(args.input, sheet=sheet)
    plot_convergence(df, args.out, title=args.title, use_latex=not args.no_latex)


if __name__ == "__main__":
    main()
