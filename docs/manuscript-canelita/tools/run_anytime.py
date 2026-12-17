"""P1 (decisions/analisis_posthoc_congelados.md): anytime ECDF/AUC/ERT per suite x D x profile block.

Builds a long CSV of error f - f* per block (one point per epoch plus the initial population at NFE = P)
and runs the skill's unmodified scripts/anytime_ecdf.py on it. Raw v4 data is read-only. Only ILSMGWO and GWO (2026-12-16 scope decision).

    .venv/bin/python docs/manuscript-canelita/tools/run_anytime.py [--only cec/10D/E10xP5000]
"""
import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
PKG = ROOT / "docs/manuscript-canelita"
OUT = PKG / "results/generated/anytime"
SCRIPT = ROOT / ".claude/skills/canelita/scripts/anytime_ecdf.py"
RAW = Path("/home/deal/Development/LTSIM/cmenpylab/examples_output")
V4 = RAW / "gwo_budget_sweep_v4"
OPT = pd.read_csv(ROOT / "docs/analysis/2026-12-07-sweep/optima.csv").set_index("problem")
V4_ALGOS = ["ILSMGWO", "GWO"]
SUITES = ["cec", "shifted", "math"]
# cmenlab's own canonical classes (src/cmenlab/problems/opfunu_suite.py: Sphere, Rastrigin, Rosenbrock, f_global = 0.0),
# not opfunu functions, so they are absent from optima.csv.
CANONICAL = {"Sphere": 0.0, "Rastrigin": 0.0, "Rosenbrock": 0.0}


def fstar(problem: str, suite: str):
    if suite == "cec":
        k = int(re.match(r"CEC14_F(\d+):", problem).group(1))
        return 100.0 * k
    base = problem.replace("Shifted_", "", 1) if suite == "shifted" else problem
    name = re.sub(r"^Opfunu_|_\d+D$", "", base)
    if name in CANONICAL:
        return CANONICAL[name]
    if base not in OPT.index or OPT.loc[base, "group"] in ("unverified", "noisy"):
        return None
    return float(OPT.loc[base, "f_global"])


def load(block_dir: Path, algos: list[str]) -> pd.DataFrame:
    tr = pd.read_csv(block_dir / "trajectories.csv.gz")
    tr = tr[tr.Algorithm.isin(algos)]
    runs = pd.read_csv(block_dir / "runs.csv")
    runs = runs[runs.Algorithm.isin(algos)]
    pop = int(block_dir.name.split("xP")[1])
    init = runs.assign(NFE=pop, Best=runs.Init_Best)[["Problem", "Algorithm", "Trial_Index", "NFE", "Best"]]
    return pd.concat([init, tr[["Problem", "Algorithm", "Trial_Index", "NFE", "Best"]]])


def block(suite: str, dim: str, prof: str, excluded: list) -> None:
    out = OUT / suite / dim / prof
    if (out / "auc.csv").exists():
        return
    d = load(V4 / suite / dim / prof, V4_ALGOS)  # only ILSMGWO and GWO from the original v4 run
    fs = {p: fstar(p, suite) for p in d.Problem.unique()}
    excluded += [(suite, dim, p) for p, v in fs.items() if v is None]
    d = d[d.Problem.map(fs).notna()]
    d = d.assign(error=(d.Best - d.Problem.map(fs)).clip(lower=0.0))
    d = d.rename(columns={"Problem": "problem", "Algorithm": "algorithm", "Trial_Index": "run", "NFE": "evaluations"})
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        csv = Path(tmp) / "traces.csv"
        d[["problem", "algorithm", "run", "evaluations", "error"]].to_csv(csv, index=False)
        subprocess.run([sys.executable, "-I", str(SCRIPT), str(csv), "--out-dir", str(out),
                        "--value-col", "error"], check=True, cwd=tmp, stdout=subprocess.DEVNULL)
    (out / "hitting_times.csv").unlink(missing_ok=True)  # large; regenerable


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only")
    ap.add_argument("--suite", choices=SUITES)
    a = ap.parse_args()
    excluded: list = []
    for suite in ([a.suite] if a.suite else SUITES):
        for dim_dir in sorted((V4 / suite).glob("*D")):
            for prof_dir in sorted(dim_dir.glob("E*xP*")):
                key = f"{suite}/{dim_dir.name}/{prof_dir.name}"
                if a.only and key != a.only:
                    continue
                block(suite, dim_dir.name, prof_dir.name, excluded)
                print(key, flush=True)
    if excluded:
        pd.DataFrame(excluded, columns=["suite", "dim", "problem"]).drop_duplicates().to_csv(
            OUT / f"excluded_{a.only.replace('/', '_') if a.only else (a.suite or 'all')}.csv", index=False)
    rows = [pd.read_csv(f).assign(suite=f.parts[-4], dim=f.parts[-3], profile=f.parts[-2])
            for f in sorted(OUT.glob("*/*/*/auc.csv"))]
    if rows:
        pd.concat(rows).to_csv(OUT / "auc_all.csv", index=False)


if __name__ == "__main__":
    main()
