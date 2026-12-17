"""P3 (decisions/analisis_posthoc_congelados.md): suite-level Wilcoxon signed-rank ILSMGWO vs GWO over per-problem
medians of the final value, Holm per suite over the D x profile cells. Only the original v4 run (ILSMGWO and GWO).

    .venv/bin/python docs/manuscript-canelita/tools/run_suite_level.py

Replaces the P3 part of run_final_stats.py, which also ran Friedman over ablation variants (out of scope since
2026-12-16, decisions/alcance_ilsmgwo_vs_gwo.md). Same computation, same output file.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs/manuscript-canelita/results/generated"
V4 = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v4")
SUITES = ["cec", "shifted", "math"]


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for i, k in enumerate(o):
        run = max(run, (len(p) - i) * p[k])
        adj[k] = min(1.0, run)
    return adj


def main() -> None:
    lvl = []
    for suite in SUITES:
        for dim_dir in sorted((V4 / suite).glob("*D")):
            for prof in sorted(dim_dir.glob("E*xP*")):
                r = pd.read_csv(prof / "runs.csv")
                r = r[r.Algorithm.isin(["ILSMGWO", "GWO"])]
                med = r.groupby(["Problem", "Algorithm"]).Final.median().unstack()
                diff = med.ILSMGWO - med.GWO
                p = wilcoxon(med.ILSMGWO, med.GWO).pvalue if (diff != 0).any() else 1.0
                lvl.append(dict(suite=suite, dim=dim_dir.name, profile=prof.name, n_problems=len(med),
                                ilsm_lower=int((diff < 0).sum()), gwo_lower=int((diff > 0).sum()),
                                equal=int((diff == 0).sum()), p_raw=p))
    lvl = pd.DataFrame(lvl)
    lvl["p_holm"] = lvl.groupby("suite").p_raw.transform(holm)
    lvl.to_csv(OUT / "suite_level_signed_rank.csv", index=False)
    print(lvl.groupby("suite").apply(lambda g: int((g.p_holm < 0.05).sum()), include_groups=False))


if __name__ == "__main__":
    main()
