# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.89e+01 (1.80e+00) | 1.75e+01 (9.22e-01) - | 1.93e+01 (1.01e+00) = | 1.79e+01 (1.30e+00) - | 1.73e+01 (1.02e+00) - | 1.94e+01 (1.00e+00) = |
| Shifted_Opfunu_Alpine01_80D | 6.91e+01 (1.01e+01) | 7.71e+01 (1.83e+01) = | 7.74e+01 (1.18e+01) = | 8.47e+01 (2.07e+01) + | 7.50e+01 (1.62e+01) = | 7.04e+01 (8.42e+00) = |
| Shifted_Opfunu_ChungReynolds_80D | 8.05e+08 (3.00e+08) | 4.27e+08 (2.09e+08) - | 1.35e+09 (4.63e+08) + | 9.24e+08 (3.79e+08) = | 3.83e+08 (2.26e+08) - | 8.46e+08 (2.94e+08) = |
| Shifted_Opfunu_Csendes_80D | 2.47e-01 (1.45e-01) | 2.11e-01 (1.12e-01) = | 4.14e-01 (1.61e-01) + | 2.94e-01 (1.30e-01) = | 1.35e-01 (1.02e-01) - | 2.90e-01 (1.55e-01) = |
| Shifted_Opfunu_DixonPrice_80D | 7.17e+05 (2.85e+05) | 5.81e+05 (2.45e+05) = | 9.82e+05 (4.19e+05) + | 7.09e+05 (3.11e+05) = | 4.96e+05 (2.64e+05) - | 7.06e+05 (3.88e+05) = |
| Shifted_Opfunu_Griewank_80D | 7.79e+00 (1.37e+00) | 6.64e+00 (1.55e+00) - | 9.85e+00 (1.19e+00) + | 7.88e+00 (1.89e+00) = | 6.09e+00 (1.45e+00) - | 8.29e+00 (2.03e+00) = |
| Shifted_Opfunu_Rastrigin_80D | 5.91e+02 (6.59e+01) | 6.69e+02 (9.24e+01) + | 6.44e+02 (7.86e+01) + | 7.04e+02 (8.38e+01) + | 6.64e+02 (8.63e+01) + | 6.15e+02 (7.00e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 4.34e+07 (2.28e+07) | 3.27e+07 (2.09e+07) = | 6.02e+07 (2.42e+07) + | 4.81e+07 (1.97e+07) = | 2.65e+07 (1.06e+07) - | 4.94e+07 (1.45e+07) = |
| Shifted_Opfunu_Salomon_80D | 1.92e+01 (1.98e+00) | 1.68e+01 (2.30e+00) - | 2.14e+01 (1.83e+00) + | 1.89e+01 (1.75e+00) = | 1.58e+01 (1.95e+00) - | 2.00e+01 (2.37e+00) = |
| Shifted_Opfunu_Sphere_80D | 2.93e+04 (5.94e+03) | 2.20e+04 (5.96e+03) - | 3.70e+04 (5.93e+03) + | 3.24e+04 (3.87e+03) = | 2.25e+04 (3.01e+03) - | 3.11e+04 (8.66e+03) = |
| Shifted_Opfunu_Zacharov_80D | 7.82e+02 (1.69e+02) | 6.27e+02 (1.26e+02) - | 8.00e+02 (1.51e+02) = | 7.02e+02 (1.45e+02) = | 6.31e+02 (1.51e+02) - | 7.73e+02 (1.81e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 1 | 4 | 6 |
| ILSM-lin | 8 | 3 | 0 |
| ILSM-lin-noMem | 2 | 8 | 1 |
| ILSM-noMem | 1 | 1 | 9 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.636 |
| GWO | 2.273 |
| ILSMGWO | 3.182 |
| ILSM-noUpd | 4 |
| ILSM-lin-noMem | 4.364 |
| ILSM-lin | 5.545 |

Friedman chi2 = 32.25, p = 5.309e-06; Iman-Davenport F = 14.17, p = 1.235e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.545 | -1.937 | 0.05271 | 0.2108 | False |
| GWO | -0.9091 | -1.14 | 0.2545 | 0.5089 | False |
| ILSM-noUpd | 0.8182 | 1.026 | 0.3051 | 0.5089 | False |
| ILSM-lin-noMem | 1.182 | 1.481 | 0.1385 | 0.4154 | False |
| ILSM-lin | 2.364 | 2.963 | 0.003047 | 0.01523 | True |
