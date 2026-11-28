"""Shared Excel (.xlsx/.xls) and CSV data loader for GWOLN Research tools."""

from pathlib import Path
import pandas as pd


def load_tabular(path: str | Path, sheet: str | int | None = 0) -> pd.DataFrame:
    """Load a DataFrame from an Excel (.xlsx, .xls, .xlsm) or CSV file.

    Parameters
    ----------
    path : str or Path
        Input file path.
    sheet : str, int, or None, default=0
        Sheet name or 0-based index when reading Excel files.
    """
    file_path = Path(path)
    suffix = file_path.suffix.lower()
    if suffix in {".xlsx", ".xls", ".xlsm"}:
        return pd.read_excel(file_path, sheet_name=0 if sheet is None else sheet)
    if suffix == ".csv":
        return pd.read_csv(file_path)
    raise ValueError(f"Unsupported tabular format: {suffix} (expected .xlsx, .xls, or .csv)")


def list_excel_sheets(path: str | Path) -> list[str]:
    """Return all sheet names in an Excel workbook."""
    excel = pd.ExcelFile(path)
    return [str(name) for name in excel.sheet_names]
