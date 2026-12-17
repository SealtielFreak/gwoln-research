# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 2.78e+00 (1.74e+00) | 2.26e+00 (2.28e+00) = | 3.34e+00 (2.02e+00) = | 1.97e+00 (8.93e-01) - | 1.34e+00 (1.46e+00) - | 4.32e+00 (2.72e+00) + |
| Shifted_Opfunu_Alpine01_30D | 2.20e-07 (1.77e-06) | 7.49e-01 (6.87e-01) + | 6.30e-05 (4.45e-04) + | 3.12e-01 (1.46e+00) + | 4.76e-01 (1.52e+00) = | 2.04e-03 (3.61e-03) + |
| Shifted_Opfunu_ChungReynolds_30D | 2.00e-30 (1.13e-28) | 6.75e+04 (1.51e+05) + | 3.75e-19 (1.19e-17) + | 7.19e-02 (7.97e-01) + | 2.05e-31 (7.70e-30) = | 8.74e-18 (4.45e-16) + |
| Shifted_Opfunu_Csendes_30D | 3.67e-08 (2.15e-07) | 2.63e-06 (3.32e-06) + | 4.34e-08 (1.16e-07) = | 7.61e-09 (6.86e-08) = | 5.14e-32 (1.70e-28) - | 1.59e-07 (5.95e-07) = |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (1.94e-01) | 1.42e+02 (2.66e+02) + | 8.78e-01 (2.71e+00) + | 4.47e+00 (4.02e+00) + | 6.67e-01 (8.79e-04) = | 1.67e+00 (2.59e+00) + |
| Shifted_Opfunu_Griewank_30D | 1.48e-02 (2.51e-02) | 9.70e-01 (1.53e-01) + | 8.63e-03 (3.13e-02) = | 1.53e-02 (2.11e-02) = | 7.40e-03 (1.42e-02) = | 2.95e-02 (4.83e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 7.13e+01 (2.96e+01) | 6.21e+01 (5.70e+01) = | 7.18e+01 (1.97e+01) = | 4.84e+01 (1.58e+01) - | 4.18e+01 (1.66e+01) - | 6.42e+01 (3.56e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 2.20e+01 (2.81e+01) | 3.42e+03 (3.16e+04) + | 4.87e+01 (5.58e+01) = | 1.96e+02 (1.42e+02) + | 2.77e+01 (5.38e+01) = | 7.90e+01 (4.57e+01) + |
| Shifted_Opfunu_Salomon_30D | 6.00e-01 (2.00e-01) | 2.10e+00 (4.75e-01) + | 7.00e-01 (3.75e-01) = | 6.00e-01 (2.75e-01) = | 4.00e-01 (1.00e-01) - | 1.10e+00 (7.25e-01) + |
| Shifted_Opfunu_Sphere_30D | 2.08e-15 (4.16e-15) | 2.34e+02 (2.76e+02) + | 2.71e-10 (1.39e-09) + | 2.61e-01 (3.86e-01) + | 3.68e-16 (2.33e-15) = | 3.47e-09 (9.16e-08) + |
| Shifted_Opfunu_Zacharov_30D | 1.49e+00 (3.01e+00) | 8.38e+00 (8.09e+00) + | 5.97e+00 (1.01e+01) + | 2.61e+00 (3.51e+00) = | 6.07e-01 (8.97e-01) = | 1.11e+00 (2.46e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 2 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 5 | 4 | 2 |
| ILSM-noMem | 0 | 7 | 4 |
| ILSM-noUpd | 7 | 4 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSMGWO | 2.636 |
| ILSM-lin-noMem | 3.636 |
| ILSM-lin | 3.636 |
| ILSM-noUpd | 4.182 |
| GWO | 5.455 |

Friedman chi2 = 29.08, p = 2.239e-05; Iman-Davenport F = 11.22, p = 2.784e-07; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.182 | -1.481 | 0.1385 | 0.4154 | False |
| ILSM-lin-noMem | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-lin | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 1.545 | 1.937 | 0.05271 | 0.2108 | False |
| GWO | 2.818 | 3.533 | 0.0004112 | 0.002056 | True |
