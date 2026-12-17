"""Gate 3 extras (decisions/gate3_lecturas.md): M-11 suite-level rank-biserial, M-9 CEC fraction below 1e2.

M-11: matched-pairs rank-biserial r = (R+ - R-) / (R+ + R-) of the per-problem median differences GWO - ILSMGWO
      (positive: ILSMGWO lower), per suite x D x profile. Descriptive.
M-9:  per CEC block, fraction of (problem, run) pairs of ILSMGWO and GWO whose final error f - 100k is <= 1e2.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[3]
G = ROOT / "docs/manuscript-canelita/results/generated"
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
rows, cec = [], []
for suite in ["cec", "shifted", "math"]:
    for ddir in sorted((V4 / suite).glob("*D")):
        for b in sorted(ddir.glob("E*xP*")):
            r = pd.read_csv(b / "runs.csv")
            r = r[r.Algorithm.isin(["ILSMGWO", "GWO"])]
            med = r.groupby(["Problem", "Algorithm"]).Final.median().unstack()
            d = (med.GWO - med.ILSMGWO).values
            d = d[d != 0]
            rk = rankdata(np.abs(d))
            rp, rn = rk[d > 0].sum(), rk[d < 0].sum()
            rows.append(dict(suite=suite, dim=ddir.name, profile=b.name, rbc=(rp - rn) / (rp + rn) if len(d) else 0.0))
            if suite == "cec":
                k = r.Problem.str.extract(r"CEC14_F(\d+):")[0].astype(int)
                err = r.Final - 100 * k
                for alg in ["ILSMGWO", "GWO"]:
                    m = r.Algorithm == alg
                    cec.append(dict(dim=ddir.name, profile=b.name, algorithm=alg, frac=(err[m] <= 1e2).mean()))
pd.DataFrame(rows).to_csv(G / "suite_level_effect.csv", index=False)
pd.DataFrame(cec).to_csv(G / "cec_below_1e2.csv", index=False)
c = pd.DataFrame(cec)
print(c.groupby("algorithm").frac.describe())
