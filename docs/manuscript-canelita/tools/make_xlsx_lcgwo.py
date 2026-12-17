"""Display copy of the original test table with the 2026-12-16 name LCGWO (decisions/renombre_lcgwo.md).

Reads results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx (left untouched) and writes a copy where every text cell,
column header and sheet name says LCGWO instead of ILSMGWO. Numbers are not touched. An Info row records the rename
and the sha256 of the original file.

    python make_xlsx_lcgwo.py OUT.xlsx
"""

import hashlib
import sys
from pathlib import Path

import openpyxl

SRC = Path(__file__).resolve().parents[1] / "results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx"


def main() -> None:
    out = Path(sys.argv[1])
    sha = hashlib.sha256(SRC.read_bytes()).hexdigest()
    wb = openpyxl.load_workbook(SRC)
    n = 0
    for ws in wb.worksheets:
        ws.title = ws.title.replace("ILSMGWO", "LCGWO")
        for row in ws.iter_rows():
            for c in row:
                if isinstance(c.value, str) and "ILSMGWO" in c.value:
                    c.value = c.value.replace("ILSMGWO", "LCGWO")
                    n += 1
    info = wb["Info"]
    info.append(["Rename", "LCGWO (Log-Cauchy GWO) = ILSMGWO, the internal name in the code and the run data "
                 "(2026-12-16). Only text was renamed; all numbers are identical to the original table."])
    info.append(["Original file", f"results/raw/ilsmgwo_vs_gwo_v4/ILSMGWO_vs_GWO.xlsx, sha256 {sha}"])
    wb.save(out)
    print(f"{n} text cells renamed -> {out}")


if __name__ == "__main__":
    main()
