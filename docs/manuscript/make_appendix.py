#!/usr/bin/env python3
"""Build sections/08_appendix_results.md from the claims ledger. Run with .venv/bin/python."""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / ".agents/skills/research-article-team/scripts"))
sys.dont_write_bytecode = True
from results_tables import number, write_tables  # noqa: E402

TOL = 1e-8
REGIMES = ["5000x10", "1000x50", "500x100", "100x500", "50x1000", "10x5000"]
DIMS = [10, 30, 50, 80, 120, 300, 500]
SHIFTED, OFF_CENTRE, NOISY = ["ShiftedAckley"], ["Rosenbrock", "DixonPrice"], "Quartic"
ALGS = {"GWO_LN": "LN", "GWO": "GWO"}

ledger = {r["id"]: r["value"] for r in json.loads((HERE / "ledger/claims_ledger.json").read_text())}
functions = {i.split("-")[2] for i in ledger if i.startswith("R5000x10-D10-") and i.endswith("-outcome-raw")}
order = SHIFTED + OFF_CENTRE + sorted(functions - set(SHIFTED + OFF_CENTRE + [NOISY])) + [NOISY]
assert len(order) == 14, order


def value(key):
    v = ledger[key]
    return float(v) if v is not None else float("nan")


rows = []
for regime in REGIMES:
    for dim in DIMS:
        for func in order:
            cell = f"R{regime}-D{dim}-{func}"
            sign = ledger.get(f"{cell}-outcome-primary")  # absent for Quartic
            p = value(f"{cell}-p")
            for alg in ALGS:
                mean = value(f"{cell}-{alg}-mean-err-cec")
                best = value(f"{cell}-{alg}-best-err")
                rows.append({
                    "table": regime, "block": f"D = {dim}", "algorithm": alg,
                    "problem": f"{func} †" if func == NOISY else func,
                    "best": 0.0 if best < TOL else best,
                    "median": value(f"{cell}-{alg}-median-err-cec"),
                    "mean": mean,
                    "std": 0.0 if mean == 0 else value(f"{cell}-{alg}-std-err"),
                    "sr": value(f"{cell}-{alg}-success-rate"),
                    "winner": sign == ("+" if alg == "GWO_LN" else "-"),
                    "p": number(p), "sign": {"+": "+", "-": "−", "=": "=", None: "†"}[sign],
                })
frame = pd.DataFrame(rows)

captions = {
    r: f"Table A{i}. Error statistics over 30 runs, regime E × N = {r.replace('x', ' × ')}."
    for i, r in enumerate(REGIMES, 1)
}
intro = (
    "## Appendix A. Complete results per test {-}\n\n"
    "<!-- L:R<rg>-D<d>-<func>-{GWO_LN,GWO}-mean-err-cec; R<rg>-D<d>-<func>-outcome-primary -->\n\n"
    "Tables A1–A6 list every function, dimension and regime. Columns give the best, median, mean and standard "
    "deviation of the error and the success rate (SR, %), for GWO_LN (LN) and the GWO baseline. Errors below "
    "$10^{-8}$ are shown as 0, and the standard deviation is shown as 0 when the mean is 0. "
    "**Bold** marks the median and mean of an algorithm only where it is significantly better under the primary "
    "test (Section 4: Holm within each dimension); where the two are tied, nothing is bold. "
    "Values that print alike can differ beyond the three digits shown. "
    "p is the unadjusted Wilcoxon p-value. The sign is from the GWO_LN side (+ better, − worse, = tie). "
    "† Quartic is noisy and is not part of the primary count."
)
winners = write_tables(
    frame, HERE / "sections/08_appendix_results.md", ALGS,
    {"best": ("Best", "sci", None), "median": ("Med.", "sci", "min"), "mean": ("Mean", "sci", "min"),
     "std": ("Std", "sci", None), "sr": ("SR", "pct", None)},
    captions, intro, extra={"p": "p", "sign": "Sign"},
)

# cross-check: bold rows must reproduce the primary tallies of the results section
EXPECTED = {"5000x10": (12, 11), "1000x50": (10, 15), "500x100": (8, 23),
            "100x500": (41, 25), "50x1000": (57, 17), "10x5000": (69, 2)}
for regime, expected in EXPECTED.items():
    won = frame[(frame.table == regime) & frame.winner].algorithm.value_counts()
    got = (int(won.get("GWO_LN", 0)), int(won.get("GWO", 0)))
    assert got == expected, (regime, got, expected)
print(f"{len(frame) // 2} tests, {winners} significant winners; tallies match the results section")
