# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 5.34e+00 (2.40e+00) | 6.64e+00 (1.76e+00) = | 9.79e+00 (2.54e+00) + | 8.10e+00 (2.19e+00) + | 2.73e+00 (8.51e-01) - | 8.42e+00 (4.15e+00) + |
| Shifted_Opfunu_Alpine01_50D | 1.77e+00 (1.87e+00) | 5.16e+00 (2.55e+00) + | 4.42e+00 (2.51e+00) + | 8.62e+00 (3.11e+00) + | 1.57e+00 (1.53e+00) = | 4.15e+00 (2.33e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 9.08e+02 (3.62e+03) | 5.92e+05 (7.38e+05) + | 6.39e+04 (8.33e+04) + | 1.07e+06 (1.47e+06) + | 1.37e+02 (3.94e+02) - | 3.29e+04 (4.45e+04) + |
| Shifted_Opfunu_Csendes_50D | 3.82e-06 (6.71e-06) | 7.61e-05 (1.15e-04) + | 6.33e-05 (1.28e-04) + | 3.61e-04 (3.97e-04) + | 2.59e-07 (7.32e-07) - | 1.92e-05 (2.16e-05) + |
| Shifted_Opfunu_DixonPrice_50D | 6.32e+01 (5.82e+01) | 2.03e+03 (2.78e+03) + | 4.97e+02 (5.51e+02) + | 3.41e+03 (2.10e+03) + | 3.58e+01 (2.33e+01) - | 1.62e+02 (2.13e+02) + |
| Shifted_Opfunu_Griewank_50D | 6.95e-01 (2.99e-01) | 1.19e+00 (1.72e-01) + | 1.07e+00 (7.49e-02) + | 1.23e+00 (1.30e-01) + | 2.88e-01 (1.97e-01) - | 9.60e-01 (1.22e-01) + |
| Shifted_Opfunu_Rastrigin_50D | 1.35e+02 (3.40e+01) | 1.45e+02 (5.00e+01) = | 1.52e+02 (3.90e+01) = | 1.41e+02 (3.18e+01) = | 1.10e+02 (3.71e+01) - | 1.44e+02 (2.90e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 3.99e+03 (3.44e+03) | 2.75e+05 (3.95e+05) + | 2.89e+04 (2.98e+04) + | 2.46e+05 (3.31e+05) + | 1.69e+03 (2.03e+03) - | 1.19e+04 (8.52e+03) + |
| Shifted_Opfunu_Salomon_50D | 2.37e+00 (8.19e-01) | 3.15e+00 (9.50e-01) + | 3.40e+00 (7.75e-01) + | 3.70e+00 (1.17e+00) + | 1.00e+00 (3.75e-01) - | 3.50e+00 (1.00e+00) + |
| Shifted_Opfunu_Sphere_50D | 3.81e+01 (4.29e+01) | 8.47e+02 (4.75e+02) + | 3.05e+02 (2.37e+02) + | 9.11e+02 (6.59e+02) + | 1.09e+01 (1.04e+01) - | 1.60e+02 (1.64e+02) + |
| Shifted_Opfunu_Zacharov_50D | 1.84e+02 (7.37e+01) | 6.14e+01 (2.33e+01) - | 1.35e+02 (5.44e+01) - | 8.31e+01 (3.15e+01) - | 1.08e+02 (4.33e+01) - | 1.09e+02 (4.26e+01) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 2 | 1 |
| ILSM-lin | 9 | 1 | 1 |
| ILSM-lin-noMem | 9 | 1 | 1 |
| ILSM-noMem | 0 | 1 | 10 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.182 |
| ILSMGWO | 2.364 |
| ILSM-noUpd | 3.545 |
| GWO | 4.364 |
| ILSM-lin | 4.455 |
| ILSM-lin-noMem | 5.091 |

Friedman chi2 = 34.12, p = 2.257e-06; Iman-Davenport F = 16.34, p = 1.567e-09; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.182 | -1.481 | 0.1385 | 0.277 | False |
| ILSM-noUpd | 1.182 | 1.481 | 0.1385 | 0.277 | False |
| GWO | 2 | 2.507 | 0.01217 | 0.03651 | True |
| ILSM-lin | 2.091 | 2.621 | 0.008765 | 0.03506 | True |
| ILSM-lin-noMem | 2.727 | 3.419 | 0.0006289 | 0.003145 | True |
