# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 1.75e+01 (1.90e+00) | 8.46e+00 (3.16e+00) - | 1.76e+01 (2.07e+00) = | 1.81e+01 (2.61e+00) = | 1.81e+01 (2.29e+00) = | 1.81e+01 (1.20e+00) = |
| Shifted_Opfunu_Alpine01_30D | 1.41e-05 (2.86e-01) | 2.09e+00 (2.30e+00) + | 1.72e-04 (1.22e+00) = | 1.34e+01 (5.11e+00) + | 1.28e+01 (5.55e+00) + | 5.69e+00 (4.74e+00) + |
| Shifted_Opfunu_ChungReynolds_30D | 5.64e-26 (1.34e-23) | 3.09e+06 (9.28e+06) + | 1.03e-22 (1.36e-19) = | 2.47e+08 (5.40e+08) + | 2.50e+08 (4.94e+08) + | 5.55e+06 (1.51e+07) + |
| Shifted_Opfunu_Csendes_30D | 6.27e-07 (8.07e-07) | 5.02e-04 (2.17e-03) + | 6.78e-07 (1.18e-06) = | 6.33e-01 (1.00e+00) + | 4.54e-01 (7.79e-01) + | 4.73e-03 (6.23e-02) + |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (7.02e-01) | 1.73e+03 (6.79e+03) + | 1.96e+00 (2.90e+00) + | 2.21e+05 (3.98e+05) + | 2.57e+05 (3.62e+05) + | 1.65e+04 (4.80e+04) + |
| Shifted_Opfunu_Griewank_30D | 1.25e-01 (2.28e-01) | 1.31e+00 (6.64e-01) + | 1.49e-01 (2.95e-01) = | 4.58e+00 (2.20e+00) + | 4.28e+00 (2.26e+00) + | 1.32e+00 (5.00e-01) + |
| Shifted_Opfunu_Rastrigin_30D | 1.64e+02 (4.70e+01) | 8.85e+01 (3.42e+01) - | 1.57e+02 (3.36e+01) = | 1.91e+02 (4.51e+01) = | 1.70e+02 (4.75e+01) = | 1.82e+02 (5.58e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 6.87e+01 (6.76e+01) | 9.47e+04 (7.63e+05) + | 8.06e+01 (8.63e+01) = | 3.25e+07 (3.30e+07) + | 3.12e+07 (2.98e+07) + | 8.82e+05 (3.46e+06) + |
| Shifted_Opfunu_Salomon_30D | 1.15e+01 (5.10e+00) | 3.90e+00 (2.27e+00) - | 1.14e+01 (4.32e+00) = | 1.28e+01 (3.78e+00) = | 1.21e+01 (3.02e+00) = | 1.49e+01 (2.70e+00) + |
| Shifted_Opfunu_Sphere_30D | 4.26e-14 (2.05e-10) | 1.03e+03 (2.32e+03) + | 6.85e-11 (4.54e-09) = | 1.51e+04 (9.81e+03) + | 1.43e+04 (1.11e+04) + | 2.19e+03 (4.54e+03) + |
| Shifted_Opfunu_Zacharov_30D | 1.51e+01 (3.27e+01) | 6.75e+01 (4.06e+01) + | 4.00e+01 (4.46e+01) = | 3.14e+02 (1.93e+02) + | 3.06e+02 (2.11e+02) + | 2.59e+02 (1.68e+02) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 0 | 3 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 8 | 3 | 0 |
| ILSM-noMem | 8 | 3 | 0 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.455 |
| ILSM-lin | 2.091 |
| GWO | 2.455 |
| ILSM-noUpd | 4.455 |
| ILSM-noMem | 5 |
| ILSM-lin-noMem | 5.545 |

Friedman chi2 = 45.91, p = 9.477e-09; Iman-Davenport F = 50.5, p = 2.23e-18; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.425 | False |
| GWO | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 3 | 3.761 | 0.0001694 | 0.0005083 | True |
| ILSM-noMem | 3.545 | 4.444 | 8.811e-06 | 3.524e-05 | True |
| ILSM-lin-noMem | 4.091 | 5.128 | 2.925e-07 | 1.462e-06 | True |
