# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 1.57e-08 (1.58e-08) | 2.09e-01 (6.77e-02) + | 1.58e-08 (2.24e-08) = | 5.46e-06 (1.09e-05) + | 9.31e-09 (7.39e-09) = | 6.58e-09 (1.09e-08) - |
| Shifted_Opfunu_Alpine01_10D | 4.91e-09 (1.20e-08) | 1.40e-02 (1.63e-02) + | 3.51e-09 (8.68e-09) = | 3.19e-06 (2.41e-05) + | 5.02e-09 (2.41e-08) = | 3.99e-10 (7.18e-10) - |
| Shifted_Opfunu_ChungReynolds_10D | 1.12e-28 (6.57e-28) | 1.63e+00 (4.25e+00) + | 1.45e-28 (3.00e-28) = | 1.76e-19 (9.45e-18) + | 2.40e-32 (1.82e-30) - | 4.26e-33 (3.68e-32) - |
| Shifted_Opfunu_Csendes_10D | 7.21e-46 (2.71e-43) | 1.13e-10 (2.25e-09) + | 3.99e-42 (5.37e-39) + | 4.36e-33 (6.95e-32) + | 8.75e-51 (1.09e-48) - | 4.54e-50 (9.15e-48) - |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (9.44e-15) | 7.23e-01 (1.60e-01) + | 6.67e-01 (6.89e-14) = | 6.67e-01 (5.51e-11) + | 6.67e-01 (1.11e-16) - | 6.67e-01 (3.33e-16) = |
| Shifted_Opfunu_Griewank_10D | 8.31e-02 (4.48e-02) | 4.07e-01 (4.28e-01) + | 6.89e-02 (6.08e-02) = | 7.75e-02 (5.11e-02) = | 5.81e-02 (4.42e-02) = | 8.00e-02 (5.11e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 3.98e+00 (2.74e+00) | 8.84e+00 (8.48e+00) + | 4.49e+00 (2.37e+00) = | 4.97e+00 (2.74e+00) = | 4.47e+00 (3.07e+00) = | 4.97e+00 (1.99e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 5.86e+00 (2.46e+00) | 1.29e+02 (1.87e+02) + | 6.23e+00 (2.27e+00) = | 9.54e+00 (5.40e+01) + | 5.60e+00 (4.18e+00) = | 6.18e+00 (3.40e+00) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (2.29e-08) | 2.00e-01 (1.00e-01) + | 9.99e-02 (2.09e-10) - | 9.99e-02 (6.14e-13) - | 9.99e-02 (9.69e-10) - | 9.99e-02 (1.00e-08) = |
| Shifted_Opfunu_Sphere_10D | 6.25e-15 (2.23e-14) | 1.05e-01 (7.86e-02) + | 3.61e-15 (8.37e-14) = | 2.76e-10 (6.28e-10) + | 2.71e-16 (1.35e-15) - | 1.18e-16 (2.84e-16) - |
| Shifted_Opfunu_Zacharov_10D | 7.68e-08 (1.04e-06) | 5.27e-02 (1.08e-01) + | 4.13e-08 (1.56e-07) = | 1.82e-06 (5.59e-06) + | 9.36e-10 (2.06e-09) - | 1.77e-10 (4.16e-10) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 0 | 0 |
| ILSM-lin | 1 | 9 | 1 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 0 | 5 | 6 |
| ILSM-noUpd | 0 | 5 | 6 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2 |
| ILSM-noUpd | 2.091 |
| ILSM-lin | 3.182 |
| ILSMGWO | 3.273 |
| ILSM-lin-noMem | 4.455 |
| GWO | 6 |

Friedman chi2 = 36.3, p = 8.277e-07; Iman-Davenport F = 19.41, p = 1.084e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.4424 | False |
| ILSM-noUpd | -1.182 | -1.481 | 0.1385 | 0.4424 | False |
| ILSM-lin | -0.09091 | -0.114 | 0.9093 | 0.9093 | False |
| ILSM-lin-noMem | 1.182 | 1.481 | 0.1385 | 0.4424 | False |
| GWO | 2.727 | 3.419 | 0.0006289 | 0.003145 | True |
