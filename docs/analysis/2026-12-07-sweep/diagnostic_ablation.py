"""Diagnostic only (not manuscript data): independent NumPy GWO with greedy replacement.

    .venv/bin/python diagnostic_ablation.py > diagnostic.md

Table 1: 2x2 ablation (schedule x C rule) with the optimum at the origin and shifted away from it.
Table 2: which implementation detail changes LNGWO vs GWO at 10 x 5000.
D = 30, 15 seeds, median final error.
"""
import numpy as np

D, SEEDS = 30, 15


def sphere(x):
    return np.sum(x * x, axis=1)


def rastrigin(x):
    return np.sum(x * x - 10 * np.cos(2 * np.pi * x) + 10, axis=1)


def ackley(x):
    return (-20 * np.exp(-0.2 * np.sqrt(np.mean(x * x, axis=1))) - np.exp(np.mean(np.cos(2 * np.pi * x), axis=1))
            + 20 + np.e)


FUNCS = {"Sphere": (sphere, 100.0), "Rastrigin": (rastrigin, 5.12), "Ackley": (ackley, 32.0)}


def run(func, bound, shift, epochs, pop, seed, log_schedule, coupled, last_gen, clamp):
    """last_gen: index of the final generation (epochs or epochs - 1). clamp: ln(max(e, 2)) instead of ln e."""
    rng = np.random.default_rng(seed)
    x = rng.uniform(-bound, bound, (pop, D))
    f = func(x - shift)
    for e in range(1, last_gen + 1):
        if log_schedule:
            a = 2 * (1 - (e / epochs) ** np.log(max(e, 2) if clamp else e))
        else:
            a = 2 - 2 * e / epochs
        leaders = x[np.argsort(f, kind="stable")[:3]]
        child = 0
        for leader in leaders:
            A = a * (2 * rng.random((pop, D)) - 1)
            C = (a if coupled else 2.0) * rng.random((pop, D))
            child = child + leader - A * np.abs(C * leader - x)
        child = np.clip(child / 3, -bound, bound)
        f_child = func(child - shift)
        better = f_child < f
        x[better], f[better] = child[better], f_child[better]
    return f.min()


def median(name, frac, epochs, pop, **kw):
    func, bound = FUNCS[name]
    return np.median([run(func, bound, frac * bound, epochs, pop, 42 + s, **kw) for s in range(SEEDS)])


VARIANTS = {
    "GWO (linear a, C=2r)": (False, False),
    "log schedule only": (True, False),
    "coupled C=a·r only": (False, True),
    "LNGWO (both)": (True, True),
}
print("# Diagnostic ablation (NumPy, D=30, 15 seeds, median error)\n")
print("## 1. Schedule x C rule, 500 x 100\n")
print("| function | optimum at | " + " | ".join(VARIANTS) + " |\n|" + "---|" * (len(VARIANTS) + 2))
for name in FUNCS:
    for frac in (0.0, 0.1, 0.5):
        cells = [f"{median(name, frac, 500, 100, log_schedule=s, coupled=c, last_gen=499, clamp=False):.2e}"
                 for s, c in VARIANTS.values()]
        print(f"| {name} | {frac:g} × bound | " + " | ".join(cells) + " |")

print("\n## 2. 10 x 5000: last generation and first-iteration rule (optimum at origin)\n")
print("| function | generations | exponent | NFE | GWO | LNGWO |\n|---|---|---|---|---|---|")
for name in FUNCS:
    for last_gen, clamp in ((9, False), (9, True), (10, False), (10, True)):
        gwo = median(name, 0.0, 10, 5000, log_schedule=False, coupled=False, last_gen=last_gen, clamp=False)
        ln = median(name, 0.0, 10, 5000, log_schedule=True, coupled=True, last_gen=last_gen, clamp=clamp)
        label = "ln max(e,2)" if clamp else "ln e"
        print(f"| {name} | {last_gen} | {label} | {5000 * (last_gen + 1)} | {gwo:.3g} | {ln:.3g} |")
