"""Landscape grids for figure 2 of manuscript v2, from the functions as run (read-only use of cmenlab).

    /home/deal/Development/LTSIM/cmenpylab/.venv/bin/python -I -B landscape_v2_grid.py SWEEP_DIR OUT.npz

Panels: Ackley01 and Griewank in 2-D; the run's shifted Ackley01 and CEC2014 F10 (shifted Schwefel) as 2-D slices of
the D = 10 problems through x* (coordinates 3..10 fixed at x*). Shift vectors come from SWEEP_DIR/shift_vectors.csv (v4: gwo_budget_sweep_v4, shift seed 2027 -> landscape_v4_grids.npz).
Output format is the one landscape_plots.py reads.
"""
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import cmenlab as cml  # noqa: E402
import opfunu.name_based as library  # noqa: E402

SWEEP, OUT, N = sys.argv[1], sys.argv[2], 201
arrays, names = {}, []


def add(name, f, lo, hi, xstar, fstar, base):
    axes = [np.linspace(lo[i], hi[i], N) for i in range(2)]
    xx, yy = np.meshgrid(*axes)
    z = np.empty(xx.size)
    for k, (x, y) in enumerate(zip(xx.ravel(), yy.ravel())):
        point = base.copy()
        point[:2] = x, y
        z[k] = f(point)
    names.append(name)
    arrays[f"{name}__x"], arrays[f"{name}__y"] = axes
    arrays[f"{name}__z"] = z.reshape(xx.shape)
    arrays[f"{name}__xstar"] = np.asarray(xstar[:2], dtype=float)
    arrays[f"{name}__fstar"] = np.asarray(float(fstar))


for fname in ("Ackley01", "Griewank"):
    fn = getattr(library, fname)(ndim=2)
    add(fname, fn.evaluate, fn.lb, fn.ub, np.zeros(2), fn.f_global, np.zeros(2))

shifts = pd.read_csv(f"{SWEEP}/shift_vectors.csv")
o = shifts[shifts.problem == "Shifted_Opfunu_Ackley01_10D"].sort_values("coordinate")["shift"].to_numpy()
fn = library.Ackley01(ndim=10)
add("Shifted Ackley01", lambda x: fn.evaluate(x - o), fn.lb, fn.ub, o, 0.0, o.copy())

cec = [p for p in cml.search_problems("all", filter="cec", ndim=(10,)) if p.name.startswith("CEC14_F10:")]
assert len(cec) == 1, [p.name for p in cec]
p = cec[0]
xstar = np.asarray(p.x_global, dtype=float)
add("CEC2014 F10 (Schwefel)", lambda x: float(p.evaluate(x[None, :])[0]), p.low, p.up, xstar,
    p.f_global, xstar.copy())

np.savez(OUT, names=np.array(names), **arrays)
print("saved", OUT, names, "F10 f* =", p.f_global, "f(x*) =", float(p.evaluate(xstar[None, :])[0]))
