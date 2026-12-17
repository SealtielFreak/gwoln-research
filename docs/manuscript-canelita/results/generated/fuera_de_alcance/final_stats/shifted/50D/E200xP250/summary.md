# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 6.12e+00 (2.69e+00) | 6.17e+00 (2.80e+00) = | 8.43e+00 (4.35e+00) + | 6.40e+00 (3.07e+00) = | 2.04e+00 (1.19e+00) - | 1.32e+01 (5.05e+00) + |
| Shifted_Opfunu_Alpine01_50D | 1.38e-01 (5.10e-01) | 6.11e+00 (2.71e+00) + | 2.36e-01 (1.24e+00) = | 4.54e+00 (3.48e+00) + | 1.30e+00 (1.86e+00) + | 7.48e-01 (1.58e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 4.00e-06 (3.24e-05) | 4.74e+05 (1.72e+06) + | 1.29e-01 (9.99e-01) + | 3.55e+04 (1.36e+05) + | 4.65e-08 (2.17e-06) - | 5.74e+00 (4.83e+01) + |
| Shifted_Opfunu_Csendes_50D | 5.76e-07 (5.42e-07) | 1.02e-04 (1.61e-04) + | 8.35e-07 (8.50e-07) = | 3.58e-05 (1.09e-04) + | 5.56e-08 (4.23e-07) - | 8.42e-07 (6.34e-07) = |
| Shifted_Opfunu_DixonPrice_50D | 8.40e+00 (4.46e+00) | 2.59e+03 (3.29e+03) + | 1.74e+01 (7.64e+00) + | 4.61e+02 (7.06e+02) + | 6.74e+00 (6.19e+00) = | 2.09e+01 (1.91e+01) + |
| Shifted_Opfunu_Griewank_50D | 5.39e-02 (9.58e-02) | 1.20e+00 (1.88e-01) + | 6.92e-02 (1.69e-01) = | 1.05e+00 (5.19e-02) + | 7.40e-03 (5.76e-02) = | 1.52e-01 (2.22e-01) + |
| Shifted_Opfunu_Rastrigin_50D | 1.68e+02 (3.64e+01) | 1.34e+02 (3.61e+01) - | 1.60e+02 (3.93e+01) = | 1.20e+02 (2.93e+01) - | 1.01e+02 (2.98e+01) - | 1.63e+02 (3.75e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 2.26e+02 (7.48e+01) | 3.64e+05 (3.40e+05) + | 4.10e+02 (3.35e+02) + | 3.48e+04 (4.16e+04) + | 1.69e+02 (8.25e+01) - | 8.55e+02 (1.24e+03) + |
| Shifted_Opfunu_Salomon_50D | 2.35e+00 (1.25e+00) | 3.70e+00 (1.98e+00) + | 2.75e+00 (1.55e+00) = | 2.40e+00 (8.75e-01) = | 6.00e-01 (2.75e-01) - | 3.95e+00 (1.78e+00) + |
| Shifted_Opfunu_Sphere_50D | 2.71e-03 (6.40e-03) | 1.19e+03 (8.80e+02) + | 1.47e-01 (4.75e-01) + | 1.96e+02 (1.55e+02) + | 2.91e-04 (2.56e-03) = | 1.17e+00 (5.39e+00) + |
| Shifted_Opfunu_Zacharov_50D | 9.56e+01 (4.64e+01) | 6.25e+01 (3.65e+01) - | 1.24e+02 (7.17e+01) = | 8.96e+01 (4.73e+01) = | 9.77e+01 (3.04e+01) = | 8.89e+01 (3.66e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 1 | 2 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 1 | 4 | 6 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.636 |
| ILSMGWO | 2.455 |
| ILSM-lin | 3.545 |
| ILSM-noUpd | 4.182 |
| ILSM-lin-noMem | 4.273 |
| GWO | 4.909 |

Friedman chi2 = 23.94, p = 0.0002234; Iman-Davenport F = 7.705, p = 1.962e-05; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8182 | -1.026 | 0.3051 | 0.3429 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1.727 | 2.165 | 0.03037 | 0.09111 | False |
| ILSM-lin-noMem | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| GWO | 2.455 | 3.077 | 0.002091 | 0.01046 | True |
