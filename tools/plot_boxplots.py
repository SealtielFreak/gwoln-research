"""Plot multi-algorithm final error distribution boxplots from Excel or CSV to SVG."""

import argparse
import matplotlib.pyplot as plt

from data_loader import load_tabular
from plot_style import apply_science_style, save_svg


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot algorithm distribution boxplots (SVG).")
    parser.add_argument("--input", required=True, help="Excel (.xlsx/.xls) or CSV with one column per algorithm.")
    parser.add_argument("--sheet", default="0", help="Excel sheet name or 0-based index (default: 0).")
    parser.add_argument("--out", default="figures/boxplot.svg", help="Output SVG path.")
    parser.add_argument("--log", action="store_true", help="Use log scale on y-axis.")
    parser.add_argument("--no-latex", action="store_true", help="Disable TeX text rendering.")
    args = parser.parse_args()

    apply_science_style(use_latex=not args.no_latex)
    sheet = int(args.sheet) if args.sheet.isdigit() else args.sheet
    df = load_tabular(args.input, sheet=sheet)

    fig, ax = plt.subplots()
    ax.boxplot(
        [df[col].dropna().to_numpy() for col in df.columns],
        tick_labels=list(df.columns),
        showfliers=True,
        patch_artist=False,
    )
    if args.log:
        ax.set_yscale("log")
    ax.set_ylabel(r"Final Error $|f(\mathbf{x}) - f(\mathbf{x}^*)|$")
    ax.tick_params(axis="x", rotation=25)

    saved = save_svg(fig, args.out)
    print(f"Saved: {saved}")


if __name__ == "__main__":
    main()
