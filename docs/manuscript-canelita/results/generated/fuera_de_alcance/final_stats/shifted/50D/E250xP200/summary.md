# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 8.97e+00 (4.61e+00) | 6.73e+00 (2.50e+00) - | 9.54e+00 (5.98e+00) = | 7.07e+00 (4.76e+00) = | 2.26e+00 (1.37e+00) - | 1.49e+01 (6.13e+00) + |
| Shifted_Opfunu_Alpine01_50D | 7.46e-02 (6.14e-01) | 4.50e+00 (1.90e+00) + | 3.42e-01 (8.96e-01) = | 2.75e+00 (3.59e+00) + | 1.34e+00 (2.07e+00) + | 2.00e+00 (1.88e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 6.66e-08 (2.62e-06) | 6.70e+05 (1.80e+06) + | 4.92e-04 (7.64e-03) + | 4.62e+04 (1.84e+05) + | 7.68e-09 (6.31e-07) = | 1.91e-01 (9.33e+00) + |
| Shifted_Opfunu_Csendes_50D | 6.06e-07 (5.82e-07) | 8.64e-05 (1.13e-04) + | 1.05e-06 (9.01e-07) = | 4.04e-05 (6.44e-05) + | 2.68e-07 (4.54e-07) = | 7.25e-07 (1.13e-06) = |
| Shifted_Opfunu_DixonPrice_50D | 7.51e+00 (6.25e+00) | 2.02e+03 (1.97e+03) + | 1.39e+01 (6.85e+00) + | 6.40e+02 (6.10e+02) + | 7.94e+00 (6.17e+00) = | 2.30e+01 (2.16e+01) + |
| Shifted_Opfunu_Griewank_50D | 3.07e-02 (1.07e-01) | 1.21e+00 (1.18e-01) + | 1.28e-01 (1.40e-01) + | 1.04e+00 (9.54e-02) + | 9.87e-03 (4.11e-02) = | 1.04e-01 (1.89e-01) + |
| Shifted_Opfunu_Rastrigin_50D | 1.83e+02 (4.65e+01) | 1.20e+02 (3.78e+01) - | 1.79e+02 (5.42e+01) = | 1.29e+02 (2.39e+01) - | 1.10e+02 (3.56e+01) - | 1.81e+02 (4.44e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 2.02e+02 (1.04e+02) | 2.88e+05 (3.25e+05) + | 2.89e+02 (1.79e+02) + | 2.19e+04 (2.55e+04) + | 1.92e+02 (9.03e+01) = | 4.85e+02 (1.02e+03) + |
| Shifted_Opfunu_Salomon_50D | 2.30e+00 (1.02e+00) | 4.05e+00 (1.38e+00) + | 2.60e+00 (1.40e+00) = | 2.40e+00 (1.68e+00) = | 7.00e-01 (1.00e-01) - | 4.35e+00 (1.57e+00) + |
| Shifted_Opfunu_Sphere_50D | 2.22e-04 (3.58e-04) | 8.64e+02 (9.40e+02) + | 4.69e-02 (1.88e-01) + | 2.13e+02 (1.33e+02) + | 2.30e-05 (9.47e-05) - | 3.17e-01 (1.89e+00) + |
| Shifted_Opfunu_Zacharov_50D | 1.10e+02 (5.28e+01) | 7.19e+01 (3.44e+01) - | 1.40e+02 (4.58e+01) + | 9.83e+01 (5.08e+01) = | 9.29e+01 (4.81e+01) = | 1.01e+02 (5.24e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 0 | 3 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 1 | 6 | 4 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.364 |
| ILSMGWO | 2.636 |
| ILSM-lin | 3.727 |
| ILSM-lin-noMem | 4.273 |
| ILSM-noUpd | 4.273 |
| GWO | 4.727 |

Friedman chi2 = 25.34, p = 0.0001199; Iman-Davenport F = 8.542, p = 6.686e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.2212 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.2212 | False |
| ILSM-lin-noMem | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| ILSM-noUpd | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| GWO | 2.091 | 2.621 | 0.008765 | 0.04382 | True |
