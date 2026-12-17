"""Read-only integrity check for one v4 suite produced by cmenlab (examples/gwo_v4.py).

    python check_suite.py <suite_dir> [--trials 30] [--nfe 50000] [--profiles 10]

Checks: MANIFEST.sha256, block count, rows = problems x 3 algorithms x trials, NFE, identical seeds across
algorithms, metrics.xlsx present (done marker), all_metrics mean == mean of trial_results Fitness.
Exit code 0 only if every check passes.
"""

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ALGOS = {"LNGWO", "GWO", "ILSMGWO"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("suite", type=Path)
    ap.add_argument("--trials", type=int, default=30)
    ap.add_argument("--nfe", type=int, default=50_000)
    ap.add_argument("--profiles", type=int, default=10)
    ap.add_argument("--algos", default=",".join(sorted(ALGOS)))
    a = ap.parse_args()
    algos = set(a.algos.split(","))
    bad: list[str] = []

    man = a.suite / "MANIFEST.sha256"
    if not man.exists():
        bad.append("MANIFEST.sha256 missing")
    else:
        n = 0
        for line in man.read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            p = a.suite / name.lstrip("*")
            n += 1
            if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
                bad.append(f"manifest mismatch: {name}")
        print(f"manifest: {n} files checked")

    blocks = sorted(p.parent for p in a.suite.glob("*/E*xP*/trial_results.csv"))
    dims = sorted({b.parent.name for b in blocks})
    print(f"blocks: {len(blocks)} over dims {dims}")
    for d in dims:
        nb = sum(b.parent.name == d for b in blocks)
        if nb != a.profiles:
            bad.append(f"{d}: {nb} profiles, expected {a.profiles}")

    total = 0
    for b in blocks:
        tag = b.relative_to(a.suite)
        if not (b / "metrics.xlsx").exists():
            bad.append(f"{tag}: metrics.xlsx missing (block unfinished)")
        t = pd.read_csv(b / "trial_results.csv")
        total += len(t)
        if set(t.Algorithm) != algos:
            bad.append(f"{tag}: algorithms {sorted(set(t.Algorithm))}")
        n_prob = t.Problem.nunique()
        if len(t) != n_prob * len(algos) * a.trials:
            bad.append(f"{tag}: {len(t)} rows != {n_prob}x{len(algos)}x{a.trials}")
        if not (t.NFE == a.nfe).all():
            bad.append(f"{tag}: NFE values {sorted(t.NFE.unique())[:5]}")
        seeds = t.groupby(["Problem", "Algorithm"]).Seed.apply(lambda s: tuple(sorted(s)))
        if seeds.groupby(level=0).nunique().max() != 1:
            bad.append(f"{tag}: seeds differ across algorithms")
        m = pd.read_csv(b / "all_metrics.csv")
        mine = t.groupby(["Problem", "Algorithm"]).Fitness.mean()
        theirs = m.set_index(["problem", "algorithm"])["mean"]
        j = pd.concat([mine, theirs], axis=1, join="inner")
        if len(j) != len(mine) or not np.allclose(j.iloc[:, 0], j.iloc[:, 1], rtol=1e-9, atol=0):
            bad.append(f"{tag}: all_metrics mean != trial_results mean")

    print(f"trial rows: {total}")
    for msg in bad:
        print("FAIL", msg)
    print("PASS" if not bad else f"{len(bad)} failures")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
