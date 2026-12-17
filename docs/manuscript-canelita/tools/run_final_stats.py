"""P2 + P3 (decisions/analisis_posthoc_congelados.md).

P2: the skill's unmodified scripts/compare_final.py per suite x D x profile on GWO + 5 ablation variants
    (control ILSMGWO = ILSM-full), per-problem medians -> Friedman, Iman-Davenport, Holm post-hoc.
    Its unpaired rank-sum W/T/L are kept only for the skill evaluation (not manuscript evidence).
P3: suite-level Wilcoxon signed-rank ILSMGWO vs GWO over per-problem medians, Holm per suite over D x profile.

    .venv/bin/python docs/manuscript-canelita/tools/run_final_stats.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs/manuscript-canelita/results/generated"
SCRIPT = ROOT / ".claude/skills/canelita/scripts/compare_final.py"
RAW = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output")
V4, V5 = RAW / "gwo_budget_sweep_v4", RAW / "gwo_budget_sweep_v5_ilsm"
SUITES = ["cec", "shifted", "math"]
EXCLUDE = {"RobotGripperProblem"}  # duplicate of SCPP (eng only; kept for safety)


def final(block: Path, algos) -> pd.DataFrame:
    r = pd.read_csv(block / "runs.csv")
    r = r[r.Algorithm.isin(algos) & ~r.Problem.isin(EXCLUDE)]
    return r.rename(columns={"Problem": "problem", "Algorithm": "algorithm", "Trial_Index": "run", "Final": "value"})[
        ["problem", "algorithm", "run", "value"]]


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
    fried, post, wtl, lvl = [], [], [], []
    for suite in SUITES:
        for dim_dir in sorted((V4 / suite).glob("*D")):
            for prof in sorted(dim_dir.glob("E*xP*")):
                b4, b5 = prof, V5 / suite / dim_dir.name / prof.name
                d = pd.concat([final(b4, ["ILSMGWO", "GWO"]),
                               final(b5, ["ILSM-noUpd", "ILSM-noMem", "ILSM-lin", "ILSM-lin-noMem"])])
                tag = dict(suite=suite, dim=dim_dir.name, profile=prof.name)
                out = OUT / "final_stats" / suite / dim_dir.name / prof.name
                out.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory() as tmp:
                    csv = Path(tmp) / "final.csv"
                    d.to_csv(csv, index=False)
                    subprocess.run([sys.executable, "-I", str(SCRIPT), str(csv), "--control", "ILSMGWO",
                                    "--aggregate", "median", "--out-dir", str(out)],
                                   check=True, cwd=tmp, stdout=subprocess.DEVNULL)
                fried.append(pd.read_csv(out / "friedman.csv").assign(**tag))
                post.append(pd.read_csv(out / "posthoc.csv").assign(**tag))
                wtl.append(pd.read_csv(out / "win_tie_loss.csv").assign(**tag))
                med = d[d.algorithm.isin(["ILSMGWO", "GWO"])].groupby(["problem", "algorithm"]).value.median().unstack()
                diff = med.ILSMGWO - med.GWO
                p = wilcoxon(med.ILSMGWO, med.GWO).pvalue if (diff != 0).any() else 1.0
                lvl.append(dict(**tag, n_problems=len(med), ilsm_lower=int((diff < 0).sum()),
                                gwo_lower=int((diff > 0).sum()), equal=int((diff == 0).sum()), p_raw=p))
                print(suite, dim_dir.name, prof.name, flush=True)
    lvl = pd.DataFrame(lvl)
    lvl["p_holm"] = lvl.groupby("suite").p_raw.transform(holm)
    lvl.to_csv(OUT / "suite_level_signed_rank.csv", index=False)
    pd.concat(fried).to_csv(OUT / "friedman_all.csv", index=False)
    pd.concat(post).to_csv(OUT / "posthoc_all.csv", index=False)
    pd.concat(wtl).to_csv(OUT / "unpaired_wtl_all.csv", index=False)


if __name__ == "__main__":
    main()
