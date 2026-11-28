"""Plot Friedman + Nemenyi Critical Difference (CD) diagram from Excel or CSV to SVG."""

import argparse
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import studentized_range

from data_loader import load_tabular
from plot_style import apply_science_style, save_svg


def compute_nemenyi_cd(k: int, n_datasets: int, alpha: float = 0.05) -> float:
    """Compute Nemenyi critical difference for k algorithms and n_datasets."""
    q_alpha = studentized_range.ppf(1.0 - alpha, k, np.inf) / np.sqrt(2.0)
    return float(q_alpha * np.sqrt(k * (k + 1) / (6.0 * n_datasets)))


def plot_cd(avg_ranks: dict[str, float], cd: float, out_path: str, use_latex: bool = True) -> None:
    """Render a Critical Difference diagram and save as SVG."""
    apply_science_style(use_latex=use_latex)
    sorted_items = sorted(avg_ranks.items(), key=lambda x: x[1])
    names = [item[0] for item in sorted_items]
    ranks = [item[1] for item in sorted_items]
    k = len(names)

    fig, ax = plt.subplots(figsize=(5.5, 2.2))
    ax.set_xlim(0.5, k + 0.5)
    ax.set_ylim(0, 1.2)
    ax.invert_xaxis()
    ax.hlines(0.85, 1, k, color="black", linewidth=1.0)

    for tick in range(1, k + 1):
        ax.vlines(tick, 0.82, 0.88, color="black", linewidth=1.0)
        ax.text(tick, 0.92, str(tick), ha="center", va="bottom", fontsize=7)

    ax.hlines(1.08, k, k - cd, color="black", linewidth=1.5)
    ax.vlines([k, k - cd], 1.05, 1.11, color="black", linewidth=1.0)
    ax.text(k - cd / 2.0, 1.13, f"CD = {cd:.2f}", ha="center", va="bottom", fontsize=7)

    for idx, (name, rank) in enumerate(zip(names, ranks)):
        y_text = 0.65 - (idx % 3) * 0.18
        ax.plot(rank, 0.85, "o", markersize=3.5, color="black")
        ax.vlines(rank, y_text + 0.04, 0.85, color="gray", linestyle=":", linewidth=0.8)
        ax.text(rank, y_text, f"{name} ({rank:.2f})", ha="center", va="top", fontsize=7)

    ax.axis("off")
    saved = save_svg(fig, out_path)
    print(f"Saved: {saved}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Friedman-Nemenyi CD diagram (SVG).")
    parser.add_argument("--input", required=True, help="Excel (.xlsx/.xls) or CSV with columns: algorithm,avg_rank.")
    parser.add_argument("--sheet", default="0", help="Excel sheet name or 0-based index (default: 0).")
    parser.add_argument("--n-datasets", type=int, required=True, help="Number of benchmark functions.")
    parser.add_argument("--alpha", type=float, default=0.05, help="Significance level (default: 0.05).")
    parser.add_argument("--out", default="figures/cd_diagram.svg", help="Output SVG path.")
    parser.add_argument("--no-latex", action="store_true", help="Disable TeX text rendering.")
    args = parser.parse_args()

    sheet = int(args.sheet) if args.sheet.isdigit() else args.sheet
    df = load_tabular(args.input, sheet=sheet)
    avg_ranks = dict(zip(df["algorithm"], df["avg_rank"]))
    cd = compute_nemenyi_cd(len(avg_ranks), args.n_datasets, args.alpha)
    plot_cd(avg_ranks, cd, args.out, use_latex=not args.no_latex)


if __name__ == "__main__":
    main()
