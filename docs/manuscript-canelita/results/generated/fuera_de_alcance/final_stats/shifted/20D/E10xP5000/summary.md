# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 3.96e+00 (7.09e-01) | 4.10e+00 (1.33e+00) = | 4.90e+00 (8.73e-01) + | 4.69e+00 (1.23e+00) = | 3.26e+00 (9.41e-01) - | 4.07e+00 (5.22e-01) = |
| Shifted_Opfunu_Alpine01_20D | 2.19e+00 (2.23e+00) | 3.02e+00 (2.02e+00) = | 2.88e+00 (1.60e+00) = | 3.69e+00 (2.94e+00) = | 2.06e+00 (2.16e+00) = | 2.30e+00 (2.36e+00) = |
| Shifted_Opfunu_ChungReynolds_20D | 1.20e+03 (2.19e+03) | 9.89e+03 (1.40e+04) + | 5.57e+03 (1.32e+04) + | 3.77e+03 (8.78e+03) + | 3.59e+02 (6.45e+02) = | 1.37e+03 (2.97e+03) = |
| Shifted_Opfunu_Csendes_20D | 2.84e-07 (3.90e-07) | 1.43e-07 (7.32e-07) = | 1.61e-06 (6.05e-06) + | 9.65e-07 (2.82e-06) = | 4.27e-08 (1.14e-07) - | 4.18e-07 (1.21e-06) = |
| Shifted_Opfunu_DixonPrice_20D | 2.24e+01 (2.47e+01) | 4.16e+01 (4.49e+01) = | 2.39e+01 (2.96e+01) = | 4.21e+01 (6.50e+01) = | 9.48e+00 (1.57e+01) = | 2.14e+01 (4.12e+01) = |
| Shifted_Opfunu_Griewank_20D | 9.02e-01 (1.51e-01) | 9.30e-01 (1.43e-01) = | 9.77e-01 (1.80e-01) = | 9.85e-01 (1.21e-01) = | 7.34e-01 (2.91e-01) - | 9.28e-01 (1.72e-01) = |
| Shifted_Opfunu_Rastrigin_20D | 5.04e+01 (2.45e+01) | 8.21e+01 (3.96e+01) + | 4.63e+01 (2.83e+01) = | 7.44e+01 (4.90e+01) = | 6.17e+01 (3.34e+01) = | 5.13e+01 (2.00e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 9.59e+02 (1.24e+03) | 2.57e+03 (2.45e+03) = | 1.72e+03 (1.70e+03) = | 2.89e+03 (3.23e+03) + | 7.68e+02 (7.07e+02) = | 1.18e+03 (9.18e+02) = |
| Shifted_Opfunu_Salomon_20D | 1.11e+00 (3.15e-01) | 1.20e+00 (4.71e-01) = | 1.59e+00 (6.77e-01) + | 1.40e+00 (5.00e-01) = | 8.55e-01 (3.89e-01) - | 1.20e+00 (3.82e-01) = |
| Shifted_Opfunu_Sphere_20D | 3.76e+01 (2.24e+01) | 6.51e+01 (3.90e+01) = | 6.63e+01 (3.42e+01) + | 6.22e+01 (4.79e+01) = | 2.57e+01 (2.20e+01) = | 5.17e+01 (2.99e+01) = |
| Shifted_Opfunu_Zacharov_20D | 4.74e+00 (3.14e+00) | 3.37e+00 (3.42e+00) = | 5.98e+00 (3.42e+00) = | 4.19e+00 (2.51e+00) = | 2.77e+00 (1.83e+00) - | 6.44e+00 (5.05e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 2 | 9 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 2 | 9 | 0 |
| ILSM-noMem | 0 | 6 | 5 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.273 |
| ILSMGWO | 2.364 |
| ILSM-noUpd | 3.364 |
| GWO | 4.273 |
| ILSM-lin | 4.727 |
| ILSM-lin-noMem | 5 |

Friedman chi2 = 33.39, p = 3.149e-06; Iman-Davenport F = 15.45, p = 3.577e-09; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.091 | -1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1 | 1.254 | 0.21 | 0.3429 | False |
| GWO | 1.909 | 2.393 | 0.0167 | 0.05011 | False |
| ILSM-lin | 2.364 | 2.963 | 0.003047 | 0.01219 | True |
| ILSM-lin-noMem | 2.636 | 3.305 | 0.0009502 | 0.004751 | True |
