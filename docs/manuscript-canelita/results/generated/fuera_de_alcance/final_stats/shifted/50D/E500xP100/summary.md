# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 1.31e+01 (5.41e+00) | 7.18e+00 (2.05e+00) - | 1.35e+01 (4.27e+00) = | 8.83e+00 (5.40e+00) = | 4.71e+00 (4.50e+00) - | 1.69e+01 (2.92e+00) + |
| Shifted_Opfunu_Alpine01_50D | 4.68e-03 (2.72e-02) | 6.11e+00 (2.95e+00) + | 2.20e-02 (2.87e-01) = | 3.93e+00 (2.79e+00) + | 9.01e-01 (2.88e+00) + | 1.81e+00 (1.52e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 6.05e-15 (4.03e-13) | 1.32e+06 (2.13e+06) + | 9.59e-08 (6.29e-06) + | 3.41e+04 (1.85e+05) + | 9.27e-10 (3.96e-08) + | 1.15e-02 (1.84e+00) + |
| Shifted_Opfunu_Csendes_50D | 8.05e-07 (8.31e-07) | 1.13e-04 (7.48e-04) + | 7.34e-07 (5.72e-07) = | 6.94e-05 (2.06e-04) + | 6.83e-07 (6.74e-07) = | 1.18e-06 (1.07e-06) = |
| Shifted_Opfunu_DixonPrice_50D | 4.66e+00 (3.89e+00) | 3.26e+03 (5.19e+03) + | 9.43e+00 (4.52e+00) + | 6.05e+02 (1.29e+03) + | 8.24e+00 (7.06e+00) + | 1.71e+01 (1.42e+01) + |
| Shifted_Opfunu_Griewank_50D | 9.09e-02 (1.00e-01) | 1.26e+00 (2.10e-01) + | 1.07e-01 (1.06e-01) = | 1.00e+00 (2.20e-01) + | 3.93e-02 (9.22e-02) = | 1.21e-01 (1.79e-01) = |
| Shifted_Opfunu_Rastrigin_50D | 1.91e+02 (4.35e+01) | 1.44e+02 (4.02e+01) - | 1.89e+02 (6.07e+01) = | 1.37e+02 (3.79e+01) - | 1.20e+02 (3.51e+01) - | 1.93e+02 (5.25e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 1.38e+02 (6.79e+01) | 3.77e+05 (4.44e+05) + | 2.42e+02 (1.66e+02) + | 4.31e+04 (8.42e+04) + | 1.91e+02 (8.92e+01) + | 3.52e+02 (7.69e+02) + |
| Shifted_Opfunu_Salomon_50D | 3.15e+00 (2.85e+00) | 4.40e+00 (1.23e+00) = | 3.50e+00 (1.70e+00) = | 3.10e+00 (1.48e+00) = | 1.05e+00 (1.00e+00) - | 8.25e+00 (3.25e+00) + |
| Shifted_Opfunu_Sphere_50D | 3.22e-07 (1.10e-06) | 1.15e+03 (9.54e+02) + | 3.27e-04 (2.63e-03) + | 2.02e+02 (2.35e+02) + | 1.31e-05 (3.01e-04) + | 2.68e-01 (1.50e+00) + |
| Shifted_Opfunu_Zacharov_50D | 2.05e+02 (1.63e+02) | 7.80e+01 (5.05e+01) - | 1.95e+02 (1.06e+02) = | 1.17e+02 (8.59e+01) - | 7.79e+01 (5.86e+01) - | 1.25e+02 (6.27e+01) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 4 | 7 | 0 |
| ILSM-lin-noMem | 7 | 2 | 2 |
| ILSM-noMem | 5 | 2 | 4 |
| ILSM-noUpd | 7 | 3 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.545 |
| ILSMGWO | 2.545 |
| ILSM-lin | 3.364 |
| ILSM-lin-noMem | 4.091 |
| ILSM-noUpd | 4.545 |
| GWO | 4.909 |

Friedman chi2 = 25.7, p = 0.000102; Iman-Davenport F = 8.772, p = 5.009e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.42 | False |
| ILSM-lin | 0.8182 | 1.026 | 0.3051 | 0.42 | False |
| ILSM-lin-noMem | 1.545 | 1.937 | 0.05271 | 0.1581 | False |
| ILSM-noUpd | 2 | 2.507 | 0.01217 | 0.04869 | True |
| GWO | 2.364 | 2.963 | 0.003047 | 0.01523 | True |
