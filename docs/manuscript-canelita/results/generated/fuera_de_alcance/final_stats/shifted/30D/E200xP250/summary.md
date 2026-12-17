# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 2.54e+00 (1.57e+00) | 2.64e+00 (1.90e+00) = | 2.66e+00 (1.53e+00) = | 1.83e+00 (9.63e-01) - | 8.17e-07 (1.16e+00) - | 4.70e+00 (2.78e+00) + |
| Shifted_Opfunu_Alpine01_30D | 1.79e-06 (1.14e-05) | 9.15e-01 (6.97e-01) + | 1.34e-03 (8.46e-03) + | 3.56e-01 (1.10e+00) + | 3.26e-01 (6.59e-01) = | 4.91e-03 (9.91e-02) + |
| Shifted_Opfunu_ChungReynolds_30D | 6.63e-25 (1.44e-23) | 4.17e+04 (1.47e+05) + | 1.19e-16 (1.64e-15) + | 4.99e-02 (5.99e-01) + | 6.89e-27 (3.17e-25) - | 5.11e-15 (4.83e-13) + |
| Shifted_Opfunu_Csendes_30D | 1.34e-08 (1.03e-07) | 2.70e-06 (3.84e-06) + | 5.88e-09 (3.53e-08) = | 2.46e-08 (1.23e-07) = | 3.99e-30 (6.15e-28) - | 1.32e-07 (4.37e-07) + |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (5.96e-03) | 1.13e+02 (1.72e+02) + | 1.06e+00 (1.74e+00) + | 7.53e+00 (4.59e+00) + | 6.67e-01 (2.47e-01) = | 2.34e+00 (3.24e+00) + |
| Shifted_Opfunu_Griewank_30D | 9.86e-03 (2.40e-02) | 9.05e-01 (2.56e-01) + | 1.11e-02 (3.92e-02) = | 3.26e-02 (4.00e-02) + | 6.58e-14 (9.25e-03) = | 1.60e-02 (3.25e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 6.96e+01 (2.65e+01) | 5.97e+01 (1.97e+01) = | 6.54e+01 (2.56e+01) = | 4.92e+01 (1.29e+01) - | 3.93e+01 (1.83e+01) - | 8.26e+01 (3.76e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 2.81e+01 (5.33e+01) | 4.27e+03 (2.85e+04) + | 7.89e+01 (5.36e+01) = | 2.44e+02 (1.69e+02) + | 2.74e+01 (4.86e+01) = | 7.53e+01 (5.68e+01) = |
| Shifted_Opfunu_Salomon_30D | 6.00e-01 (3.00e-01) | 1.90e+00 (7.75e-01) + | 6.00e-01 (4.00e-01) = | 6.00e-01 (2.75e-01) = | 3.00e-01 (1.00e-01) - | 1.20e+00 (8.00e-01) + |
| Shifted_Opfunu_Sphere_30D | 4.52e-13 (1.73e-12) | 2.22e+02 (3.99e+02) + | 1.15e-08 (3.01e-08) + | 4.28e-01 (8.81e-01) + | 5.60e-14 (2.18e-13) - | 3.21e-08 (1.83e-07) + |
| Shifted_Opfunu_Zacharov_30D | 2.11e+00 (1.91e+00) | 8.12e+00 (6.89e+00) + | 3.71e+00 (4.29e+00) + | 2.09e+00 (1.51e+00) = | 6.39e-01 (7.23e-01) - | 1.15e+00 (1.60e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 2 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 6 | 3 | 2 |
| ILSM-noMem | 0 | 4 | 7 |
| ILSM-noUpd | 7 | 4 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.273 |
| ILSMGWO | 2.727 |
| ILSM-lin | 3.364 |
| ILSM-lin-noMem | 3.909 |
| ILSM-noUpd | 4.182 |
| GWO | 5.545 |

Friedman chi2 = 32.66, p = 4.391e-06; Iman-Davenport F = 14.62, p = 7.933e-09; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.455 | -1.823 | 0.06825 | 0.273 | False |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.425 | False |
| ILSM-lin-noMem | 1.182 | 1.481 | 0.1385 | 0.277 | False |
| ILSM-noUpd | 1.455 | 1.823 | 0.06825 | 0.273 | False |
| GWO | 2.818 | 3.533 | 0.0004112 | 0.002056 | True |
