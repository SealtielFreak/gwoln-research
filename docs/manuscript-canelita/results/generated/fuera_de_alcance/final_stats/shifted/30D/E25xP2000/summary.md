# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 2.61e+00 (7.05e-01) | 3.14e+00 (1.35e+00) + | 3.78e+00 (8.36e-01) + | 4.32e+00 (1.30e+00) + | 1.42e+00 (5.55e-01) - | 2.91e+00 (1.07e+00) = |
| Shifted_Opfunu_Alpine01_30D | 3.81e-01 (4.67e-01) | 1.91e+00 (1.39e+00) + | 1.19e+00 (9.68e-01) + | 2.33e+00 (2.07e+00) + | 9.79e-01 (1.28e+00) + | 7.05e-01 (8.25e-01) = |
| Shifted_Opfunu_ChungReynolds_30D | 3.46e+01 (2.95e+01) | 2.91e+04 (7.75e+04) + | 1.40e+03 (2.49e+03) + | 1.34e+04 (1.96e+04) + | 1.58e+01 (2.15e+01) - | 2.70e+02 (4.21e+02) + |
| Shifted_Opfunu_Csendes_30D | 3.50e-08 (1.60e-07) | 2.78e-06 (4.52e-06) + | 1.57e-06 (4.43e-06) + | 1.98e-06 (9.98e-06) + | 2.58e-09 (1.41e-08) - | 2.79e-07 (1.78e-06) + |
| Shifted_Opfunu_DixonPrice_30D | 1.30e+01 (5.80e+00) | 1.49e+02 (1.82e+02) + | 3.72e+01 (3.77e+01) + | 8.22e+01 (5.54e+01) + | 6.73e+00 (5.82e+00) - | 1.87e+01 (2.63e+01) = |
| Shifted_Opfunu_Griewank_30D | 2.32e-01 (1.31e-01) | 9.91e-01 (1.05e-01) + | 7.15e-01 (2.68e-01) + | 1.02e+00 (6.42e-02) + | 1.47e-01 (1.23e-01) = | 3.40e-01 (1.96e-01) + |
| Shifted_Opfunu_Rastrigin_30D | 5.75e+01 (2.20e+01) | 8.80e+01 (6.04e+01) + | 6.44e+01 (2.12e+01) = | 6.05e+01 (1.75e+01) = | 4.78e+01 (1.93e+01) = | 6.21e+01 (2.16e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 4.67e+02 (4.11e+02) | 2.28e+04 (3.14e+04) + | 3.25e+03 (3.96e+03) + | 8.33e+03 (9.47e+03) + | 2.54e+02 (1.11e+02) - | 9.91e+02 (6.74e+02) + |
| Shifted_Opfunu_Salomon_30D | 9.96e-01 (3.00e-01) | 1.80e+00 (6.78e-01) + | 1.50e+00 (4.75e-01) + | 1.60e+00 (4.00e-01) + | 5.00e-01 (1.00e-01) - | 1.30e+00 (3.50e-01) + |
| Shifted_Opfunu_Sphere_30D | 5.52e+00 (4.20e+00) | 2.15e+02 (2.05e+02) + | 3.73e+01 (4.25e+01) + | 1.10e+02 (5.55e+01) + | 3.52e+00 (4.64e+00) = | 1.54e+01 (1.25e+01) + |
| Shifted_Opfunu_Zacharov_30D | 2.01e+01 (8.32e+00) | 8.00e+00 (4.60e+00) - | 1.25e+01 (8.12e+00) - | 7.07e+00 (4.71e+00) - | 7.43e+00 (3.05e+00) - | 1.23e+01 (8.66e+00) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 0 | 1 |
| ILSM-lin | 9 | 1 | 1 |
| ILSM-lin-noMem | 9 | 1 | 1 |
| ILSM-noMem | 1 | 3 | 7 |
| ILSM-noUpd | 6 | 4 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.273 |
| ILSMGWO | 2.273 |
| ILSM-noUpd | 3.091 |
| ILSM-lin | 4.273 |
| ILSM-lin-noMem | 4.727 |
| GWO | 5.364 |

Friedman chi2 = 38.38, p = 3.17e-07; Iman-Davenport F = 23.09, p = 6.17e-12; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 0.8182 | 1.026 | 0.3051 | 0.42 | False |
| ILSM-lin | 2 | 2.507 | 0.01217 | 0.03651 | True |
| ILSM-lin-noMem | 2.455 | 3.077 | 0.002091 | 0.008366 | True |
| GWO | 3.091 | 3.875 | 0.0001068 | 0.0005339 | True |
