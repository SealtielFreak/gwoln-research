"""Utilities to read Excel/CSV workbooks and generate Markdown scientific tables."""

import argparse
import pandas as pd

from data_loader import list_excel_sheets, load_tabular


def dataframe_to_markdown_results(df: pd.DataFrame) -> str:
    """Format a benchmark results DataFrame (Function, Dim, Index, Alg1, ...) to Markdown.

    Bolds the minimum numeric value in each Mean row.
    """
    meta_cols = {"Function", "Dim", "Index"}
    alg_cols = [c for c in df.columns if c not in meta_cols]
    lines = [
        "| " + " | ".join(str(c) for c in df.columns) + " |",
        "| " + " | ".join([":---"] * min(3, len(df.columns)) + [":---:"] * len(alg_cols)) + " |",
    ]

    for _, row in df.iterrows():
        is_mean = str(row.get("Index", "")).strip().lower() == "mean"
        numeric_vals = [float(row[c]) for c in alg_cols if pd.notna(row[c])]
        best_val = min(numeric_vals) if (is_mean and numeric_vals) else None
        cells = [str(row[c]) for c in df.columns if c in meta_cols]
        for col in alg_cols:
            if pd.isna(row[col]):
                cells.append("-")
                continue
            val = float(row[col])
            formatted = f"{val:.4E}"
            if is_mean and best_val is not None and val == best_val:
                formatted = f"**{formatted}**"
            cells.append(formatted)
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect Excel sheets or convert Excel/CSV to Markdown table.")
    parser.add_argument("--input", required=True, help="Excel (.xlsx/.xls) or CSV file.")
    parser.add_argument("--sheet", default="0", help="Excel sheet name or 0-based index (default: 0).")
    parser.add_argument("--list-sheets", action="store_true", help="List sheet names in an Excel workbook and exit.")
    parser.add_argument("--out", default=None, help="Optional output .md file path.")
    args = parser.parse_args()

    if args.list_sheets:
        for name in list_excel_sheets(args.input):
            print(name)
        return

    sheet = int(args.sheet) if args.sheet.isdigit() else args.sheet
    df = load_tabular(args.input, sheet=sheet)
    md = dataframe_to_markdown_results(df)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(md + "\n")
        print(f"Saved: {args.out}")
    else:
        print(md)


if __name__ == "__main__":
    main()
