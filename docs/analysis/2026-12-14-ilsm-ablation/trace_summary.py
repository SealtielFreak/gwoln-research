"""Summarise v5 traces: mean a, success_rate, mean_fA, mean_fC, Mf_mean by variant x suite x profile x phase.

    .venv/bin/python trace_summary.py V5_DIR > trace_summary.md   (also writes trace_summary.csv)
Phase = epoch / T_eff binned into 5 equal parts (0-20 % ... 80-100 %).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def md(df: pd.DataFrame) -> str:
    df = df.reset_index()
    rows = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * len(df.columns)]
    rows += ["| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)

V5 = Path(sys.argv[1])
COLS = ["Algorithm", "epoch", "a", "success_rate", "mean_fA", "mean_fC", "Mf_mean"]
parts = []
for f in sorted(V5.glob("*/*/E*xP*/traces.csv.gz")):
    suite, epoch = f.parts[-4], int(f.parts[-2][1:].split("xP")[0])
    t = pd.read_csv(f, usecols=COLS)
    t["phase"] = np.minimum((t.epoch / max(epoch - 1, 1) * 5).astype(int), 4)
    g = t.groupby(["Algorithm", "phase"])[COLS[2:]].agg(["sum", "count"])
    g.columns = [f"{c}_{k}" for c, k in g.columns]
    g = g.reset_index()
    g["suite"], g["epoch"] = suite, epoch
    parts.append(g)
raw = pd.concat(parts).groupby(["Algorithm", "suite", "epoch", "phase"]).sum()
out = pd.DataFrame({c: raw[f"{c}_sum"] / raw[f"{c}_count"] for c in COLS[2:]}).reset_index()
out.to_csv(Path(__file__).parent / "trace_summary.csv", index=False)

print("# v5 trace summary (means over problems, trials and epochs in each phase)\n")
for var in ("ILSM-full", "ILSM-lin", "ILSM-noUpd"):
    for col in ("Mf_mean", "success_rate", "a"):
        piv = out[out.Algorithm == var].groupby(["epoch", "phase"])[col].mean().unstack()
        piv.index = [f"{e}x{50000 // e}" for e in piv.index]
        piv.columns = ["0-20%", "20-40%", "40-60%", "60-80%", "80-100%"]
        print(f"\n### {var}: {col} by profile and phase (all suites)\n")
        print(md(piv))
piv = out[out.Algorithm == "ILSM-full"].groupby(["suite", "phase"]).Mf_mean.mean().unstack().round(3)
print("\n### ILSM-full: Mf_mean by suite and phase (all profiles)\n")
print(md(piv))
