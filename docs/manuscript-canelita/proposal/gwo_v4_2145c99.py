"""v4 runs for the GWO_LN article: LNGWO, GWO and ILSMGWO on the v2 sweep design.

Suites eng, cec, shifted (fresh shift seed 2027), math; the 10 profiles of gwo_budget_sweep at 50,000 NFE;
30 runs per cell (seeds 1000-1029, the same for every algorithm). Each block writes the v3 files
(trial_results.csv, all_metrics.csv, runs.csv, trajectories.csv.gz, convergence/, metrics.xlsx last as the
done marker). After each suite: <suite>/MANIFEST.sha256 and <suite>/ROWCOUNTS.csv. Reruns resume.

    uv run python examples/gwo_v4.py
    uv run python examples/gwo_v4.py --quick        # tiny slice to check the script
"""

import argparse
import gzip
import hashlib
import importlib.metadata
import json
import platform
import subprocess
import time
from pathlib import Path

import pandas as pd

import gwo_v3
from gwo_budget_sweep import (
    MATH_DIMS,
    PROFILES,
    SHIFTED_NAMES,
    SUITES,
    blocks,
    consolidate,
    shifted_problem,
)

ROOT = Path("examples_output/gwo_budget_sweep_v4")
ALGORITHMS = "LNGWO", "GWO", "ILSMGWO"
TRIALS, SEED_BASE = 30, 1000
SHIFT_SEED = 2027
SUITE_ORDER = "eng", "cec", "shifted", "math"


def suite_problems() -> dict[str, object]:
    benches: dict[str, object] = dict(SUITES)
    shifted = [
        shifted_problem(n, d, i, seed=SHIFT_SEED) for d in MATH_DIMS for i, n in enumerate(SHIFTED_NAMES)
    ]
    benches["shifted"] = type("ShiftedV4", (), {"problems": shifted})
    return benches


def write_versions(root: Path) -> None:
    def git(*args: str) -> str:
        repo = Path(__file__).resolve().parent
        command = ["git", *args]  # fixed arguments, run from the repository
        return subprocess.run(command, cwd=repo, capture_output=True, text=True, check=True).stdout.strip()  # noqa: S603

    packages = "cmenpy", "cmenlab", "opfunu-core", "enoppy-core", "numpy", "numba", "pandas"
    info = {
        "commit": git("rev-parse", "HEAD"),
        "uncommitted_changes": bool(git("status", "--porcelain", "--untracked-files=no")),
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "design": {
            "algorithms": ALGORITHMS,
            "trials": TRIALS,
            "seeds": f"{SEED_BASE}-{SEED_BASE + TRIALS - 1}",
            "shift_seed": SHIFT_SEED,
            "profiles": PROFILES,
        },
    }
    (root / "versions.json").write_text(json.dumps(info, indent=2) + "\n")


def rows(path: Path) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return sum(1 for _ in f) - 1  # minus the header


def write_manifest(suite_dir: Path) -> None:
    files = sorted(
        p for p in suite_dir.rglob("*") if p.is_file() and p.name not in {"MANIFEST.sha256", "ROWCOUNTS.csv"}
    )
    lines = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(suite_dir)}\n" for p in files]
    (suite_dir / "MANIFEST.sha256").write_text("".join(lines))
    counts = [(str(p.relative_to(suite_dir)), rows(p)) for p in files if p.name.endswith((".csv", ".csv.gz"))]
    pd.DataFrame(counts, columns=["file", "rows"]).to_csv(suite_dir / "ROWCOUNTS.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else None)
    parser.add_argument("--quick", action="store_true", help="tiny slice to check the script")
    args = parser.parse_args()
    gwo_v3.QUICK = args.quick  # run_block reads it for the budget
    root = ROOT.with_name(f"{ROOT.name}_quick") if args.quick else ROOT
    root.mkdir(parents=True, exist_ok=True)
    write_versions(root)
    benches = suite_problems()
    gwo_v3.write_shift_vectors(benches["shifted"].problems, root / "shift_vectors.csv")  # type: ignore[attr-defined]
    profiles = gwo_v3.QUICK_PROFILES if args.quick else PROFILES
    for suite in SUITE_ORDER:
        start = time.perf_counter()
        for dimension, problems in blocks(suite, benches[suite], quick=args.quick):
            for profile in profiles:
                out = root / suite / dimension / f"E{profile[0]}xP{profile[1]}"
                gwo_v3.run_block(out, problems, ALGORITHMS, profile, 2 if args.quick else TRIALS, SEED_BASE)
        consolidate(root)
        write_manifest(root / suite)
        print(f"suite {suite} finished in {time.perf_counter() - start:.0f} s", flush=True)
    print("v4 finished", flush=True)


if __name__ == "__main__":
    main()
