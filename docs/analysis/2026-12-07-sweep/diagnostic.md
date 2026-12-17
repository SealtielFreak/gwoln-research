# Diagnostic ablation (NumPy, D=30, 15 seeds, median error)

## 1. Schedule x C rule, 500 x 100

| function | optimum at | GWO (linear a, C=2r) | log schedule only | coupled C=a·r only | LNGWO (both) |
|---|---|---|---|---|---|
| Sphere | 0 × bound | 2.74e-44 | 5.86e-65 | 3.03e-45 | 1.44e-65 |
| Sphere | 0.1 × bound | 7.09e-03 | 2.29e-01 | 1.81e-02 | 7.26e-01 |
| Sphere | 0.5 × bound | 1.48e-01 | 2.43e+03 | 4.20e-01 | 2.51e+03 |
| Rastrigin | 0 × bound | 1.02e+01 | 5.41e+00 | 1.93e+01 | 0.00e+00 |
| Rastrigin | 0.1 × bound | 2.09e+01 | 3.66e+01 | 1.70e+01 | 3.34e+01 |
| Rastrigin | 0.5 × bound | 7.82e+01 | 1.35e+02 | 8.54e+01 | 1.57e+02 |
| Ackley | 0 × bound | 7.55e-15 | 4.00e-15 | 1.47e-14 | 4.00e-15 |
| Ackley | 0.1 × bound | 2.29e-02 | 2.74e+00 | 3.33e-02 | 2.49e+00 |
| Ackley | 0.5 × bound | 1.04e-01 | 1.84e+00 | 2.61e-01 | 1.02e+01 |

## 2. 10 x 5000: last generation and first-iteration rule (optimum at origin)

| function | generations | exponent | NFE | GWO | LNGWO |
|---|---|---|---|---|---|
| Sphere | 9 | ln e | 50000 | 240 | 275 |
| Sphere | 9 | ln max(e,2) | 50000 | 240 | 51.9 |
| Sphere | 10 | ln e | 55000 | 240 | 275 |
| Sphere | 10 | ln max(e,2) | 55000 | 240 | 51.1 |
| Rastrigin | 9 | ln e | 50000 | 132 | 87.6 |
| Rastrigin | 9 | ln max(e,2) | 50000 | 132 | 114 |
| Rastrigin | 10 | ln e | 55000 | 127 | 83.2 |
| Rastrigin | 10 | ln max(e,2) | 55000 | 127 | 114 |
| Ackley | 9 | ln e | 50000 | 4.98 | 5.74 |
| Ackley | 9 | ln max(e,2) | 50000 | 4.98 | 3.46 |
| Ackley | 10 | ln e | 55000 | 4.98 | 5.65 |
| Ackley | 10 | ln max(e,2) | 55000 | 4.98 | 3.46 |
