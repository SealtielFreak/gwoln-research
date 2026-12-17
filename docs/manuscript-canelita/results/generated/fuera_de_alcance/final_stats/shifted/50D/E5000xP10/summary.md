# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 1.95e+01 (4.68e-01) | 1.47e+01 (2.66e+00) - | 1.96e+01 (5.20e-01) = | 1.99e+01 (7.83e-01) = | 1.99e+01 (7.08e-01) = | 1.97e+01 (1.96e-01) = |
| Shifted_Opfunu_Alpine01_50D | 6.66e-01 (1.50e+00) | 9.26e+00 (3.82e+00) + | 7.22e-01 (1.56e+00) = | 3.77e+01 (7.05e+00) + | 3.84e+01 (1.44e+01) + | 2.00e+01 (8.58e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 3.06e-06 (1.27e+01) | 8.64e+07 (1.16e+08) + | 5.67e-01 (1.38e+04) = | 2.08e+09 (1.63e+09) + | 2.24e+09 (1.00e+09) + | 2.69e+08 (4.51e+08) + |
| Shifted_Opfunu_Csendes_50D | 2.10e-06 (3.52e-04) | 9.85e-03 (2.18e-02) + | 2.66e-06 (8.05e-04) = | 2.38e+00 (2.37e+00) + | 2.03e+00 (1.79e+00) + | 2.36e-01 (2.74e-01) + |
| Shifted_Opfunu_DixonPrice_50D | 9.92e+00 (1.10e+01) | 5.16e+04 (5.58e+04) + | 2.75e+01 (7.52e+01) + | 1.68e+06 (1.24e+06) + | 1.63e+06 (1.26e+06) + | 3.60e+05 (6.44e+05) + |
| Shifted_Opfunu_Griewank_50D | 1.92e-01 (6.25e-01) | 2.37e+00 (1.26e+00) + | 2.22e-01 (5.03e-01) = | 1.11e+01 (6.29e+00) + | 1.16e+01 (4.19e+00) + | 4.08e+00 (2.28e+00) + |
| Shifted_Opfunu_Rastrigin_50D | 2.78e+02 (8.14e+01) | 1.95e+02 (3.09e+01) - | 2.93e+02 (7.26e+01) = | 3.84e+02 (5.59e+01) + | 3.90e+02 (5.66e+01) + | 3.60e+02 (6.52e+01) + |
| Shifted_Opfunu_Rosenbrock_50D | 3.01e+02 (8.05e+03) | 7.14e+06 (8.73e+06) + | 2.93e+03 (9.22e+04) = | 1.64e+08 (6.00e+07) + | 1.60e+08 (1.07e+08) + | 2.74e+07 (2.53e+07) + |
| Shifted_Opfunu_Salomon_50D | 2.18e+01 (4.30e+00) | 1.18e+01 (2.90e+00) - | 2.30e+01 (4.27e+00) = | 2.46e+01 (2.72e+00) = | 2.32e+01 (4.30e+00) = | 2.53e+01 (4.93e+00) + |
| Shifted_Opfunu_Sphere_50D | 1.34e-03 (8.29e-01) | 8.89e+03 (5.86e+03) + | 2.47e-01 (2.39e+02) + | 5.24e+04 (1.82e+04) + | 4.78e+04 (1.79e+04) + | 1.50e+04 (8.85e+03) + |
| Shifted_Opfunu_Zacharov_50D | 2.40e+02 (1.48e+02) | 1.90e+02 (8.57e+01) = | 3.42e+02 (1.42e+02) = | 7.41e+02 (1.93e+02) + | 6.77e+02 (2.88e+02) + | 7.21e+02 (2.77e+02) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 2 | 9 | 0 |
| ILSM-lin-noMem | 9 | 2 | 0 |
| ILSM-noMem | 9 | 2 | 0 |
| ILSM-noUpd | 10 | 1 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.364 |
| GWO | 2.273 |
| ILSM-lin | 2.364 |
| ILSM-noUpd | 4.273 |
| ILSM-noMem | 5.273 |
| ILSM-lin-noMem | 5.455 |

Friedman chi2 = 46.9, p = 5.965e-09; Iman-Davenport F = 57.87, p = 1.299e-19; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.9091 | 1.14 | 0.2545 | 0.42 | False |
| ILSM-lin | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 2.909 | 3.647 | 0.0002656 | 0.0007968 | True |
| ILSM-noMem | 3.909 | 4.9 | 9.569e-07 | 3.828e-06 | True |
| ILSM-lin-noMem | 4.091 | 5.128 | 2.925e-07 | 1.462e-06 | True |
