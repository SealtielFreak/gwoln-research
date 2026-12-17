"""Label each math (function, D) cell by where its optimum lies.

Needs the benchmark library of the environment that produced the data. Run read-only:
    <that env>/bin/python -I -B classify_optima.py math_cec_metrics.xlsx optima.csv
"""
import sys
import warnings

import numpy as np
import opfunu
import pandas as pd

warnings.filterwarnings("ignore")
data = pd.read_excel(sys.argv[1])
math = data[data.suite == "math"]
rows = []
for problem, ndim, f_global in math[["problem", "ndim", "f_global"]].drop_duplicates().itertuples(index=False):
    name = problem.split("_")[1]
    func = getattr(opfunu.name_based, name)(ndim=int(ndim))
    tol = 1e-6 * max(1.0, abs(f_global))
    f_zero = float(func.evaluate(np.zeros(int(ndim))))
    x_star = np.asarray(func.x_global, dtype=float)
    f_star = float(func.evaluate(x_star.copy())) if x_star.size == ndim else np.nan
    if name == "Quartic":
        group = "noisy"
    elif abs(f_zero - f_global) <= tol:
        group = "origin"
    elif abs(f_star - f_global) <= max(tol, 1e-3):
        group = "off-origin"
    else:
        group = "unverified"
    rows.append((problem, name, int(ndim), group, f_zero, f_global, f_star))
pd.DataFrame(rows, columns=["problem", "function", "ndim", "group", "f_at_zero", "f_global", "f_at_x_global"]).to_csv(
    sys.argv[2], index=False
)
