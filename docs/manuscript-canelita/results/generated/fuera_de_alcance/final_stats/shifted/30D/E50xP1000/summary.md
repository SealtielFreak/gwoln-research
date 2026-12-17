# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 1.92e+00 (6.52e-01) | 2.30e+00 (2.13e+00) = | 3.06e+00 (7.37e-01) + | 2.34e+00 (8.43e-01) = | 2.62e-02 (2.95e-02) - | 2.88e+00 (1.25e+00) + |
| Shifted_Opfunu_Alpine01_30D | 1.70e-02 (3.43e-02) | 8.95e-01 (6.93e-01) + | 1.18e-01 (2.17e-01) + | 1.15e+00 (1.03e+00) + | 3.45e-01 (1.18e+00) = | 9.70e-02 (3.25e-01) + |
| Shifted_Opfunu_ChungReynolds_30D | 3.78e-04 (9.08e-04) | 1.29e+04 (3.61e+04) + | 1.26e-01 (4.22e-01) + | 1.86e+02 (5.30e+02) + | 4.16e-05 (1.10e-04) - | 2.35e-02 (3.45e-02) + |
| Shifted_Opfunu_Csendes_30D | 5.09e-11 (1.80e-10) | 1.74e-06 (3.72e-06) + | 5.58e-09 (2.06e-08) + | 6.39e-07 (1.49e-06) + | 1.02e-13 (4.96e-13) - | 2.15e-09 (1.40e-08) + |
| Shifted_Opfunu_DixonPrice_30D | 4.22e+00 (3.13e+00) | 1.08e+02 (2.01e+02) + | 6.77e+00 (4.68e+00) + | 1.58e+01 (3.37e+01) + | 1.97e+00 (2.58e+00) - | 4.49e+00 (3.87e+00) = |
| Shifted_Opfunu_Griewank_30D | 1.18e-02 (3.62e-02) | 9.83e-01 (1.71e-01) + | 4.48e-02 (4.28e-02) + | 4.05e-01 (2.59e-01) + | 7.40e-04 (1.03e-02) - | 1.54e-02 (3.05e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 5.73e+01 (1.49e+01) | 6.38e+01 (3.04e+01) = | 5.80e+01 (1.41e+01) = | 4.86e+01 (1.59e+01) = | 3.77e+01 (1.11e+01) - | 6.17e+01 (1.94e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 8.95e+01 (6.52e+01) | 4.83e+03 (6.93e+03) + | 2.13e+02 (7.78e+01) + | 9.99e+02 (9.76e+02) + | 9.03e+01 (3.73e+01) = | 1.33e+02 (7.56e+01) = |
| Shifted_Opfunu_Salomon_30D | 6.00e-01 (1.00e-01) | 1.90e+00 (6.75e-01) + | 7.00e-01 (2.00e-01) = | 9.00e-01 (4.00e-01) + | 3.00e-01 (1.00e-01) - | 7.00e-01 (3.00e-01) = |
| Shifted_Opfunu_Sphere_30D | 1.29e-02 (1.25e-02) | 1.91e+02 (1.91e+02) + | 6.21e-01 (5.32e-01) + | 1.67e+01 (3.14e+01) + | 5.16e-03 (6.54e-03) - | 1.10e-01 (2.92e-01) + |
| Shifted_Opfunu_Zacharov_30D | 1.62e+01 (1.43e+01) | 4.77e+00 (3.48e+00) - | 7.44e+00 (4.72e+00) - | 3.28e+00 (2.80e+00) - | 4.71e+00 (3.37e+00) - | 5.20e+00 (2.56e+00) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 2 | 1 |
| ILSM-lin | 8 | 2 | 1 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 5 | 5 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSMGWO | 2.273 |
| ILSM-noUpd | 3.455 |
| ILSM-lin | 4.091 |
| ILSM-lin-noMem | 4.364 |
| GWO | 5.364 |

Friedman chi2 = 32.25, p = 5.309e-06; Iman-Davenport F = 14.17, p = 1.235e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8182 | -1.026 | 0.3051 | 0.3051 | False |
| ILSM-noUpd | 1.182 | 1.481 | 0.1385 | 0.277 | False |
| ILSM-lin | 1.818 | 2.279 | 0.02265 | 0.06796 | False |
| ILSM-lin-noMem | 2.091 | 2.621 | 0.008765 | 0.03506 | True |
| GWO | 3.091 | 3.875 | 0.0001068 | 0.0005339 | True |
