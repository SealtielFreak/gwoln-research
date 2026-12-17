# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 1.43e+01 (7.60e+00) | 7.31e+00 (7.03e+00) - | 1.56e+01 (4.41e+00) = | 1.64e+01 (3.31e+00) = | 1.73e+01 (2.94e+00) = | 1.80e+01 (2.39e+00) = |
| Shifted_Opfunu_Alpine01_20D | 1.03e-10 (6.57e-09) | 7.10e-01 (9.95e-01) + | 1.99e-09 (4.48e-01) = | 5.53e+00 (3.94e+00) + | 5.84e+00 (3.85e+00) + | 1.13e+00 (1.57e+00) + |
| Shifted_Opfunu_ChungReynolds_20D | 1.22e-37 (2.39e-30) | 7.53e+04 (1.58e+06) + | 2.53e-40 (1.49e-36) = | 6.16e+07 (1.05e+08) + | 4.13e+07 (1.03e+08) + | 2.40e+01 (8.61e+04) + |
| Shifted_Opfunu_Csendes_20D | 5.17e-07 (8.24e-07) | 2.58e-06 (5.07e-05) = | 2.59e-07 (5.73e-07) = | 5.70e-02 (1.59e-01) + | 3.94e-02 (9.76e-02) + | 7.46e-06 (1.00e-03) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (3.11e-15) | 4.84e+01 (5.98e+01) + | 6.67e-01 (6.59e-12) = | 2.38e+04 (3.18e+04) + | 1.80e+04 (2.09e+04) + | 2.38e+02 (1.22e+03) + |
| Shifted_Opfunu_Griewank_20D | 9.24e-02 (1.36e-01) | 5.36e-01 (6.83e-01) + | 7.49e-02 (1.11e-01) = | 2.24e+00 (1.12e+00) + | 2.54e+00 (1.08e+00) + | 8.82e-01 (7.91e-01) + |
| Shifted_Opfunu_Rastrigin_20D | 7.35e+01 (1.96e+01) | 5.71e+01 (2.92e+01) = | 6.98e+01 (2.54e+01) = | 8.63e+01 (2.86e+01) = | 7.99e+01 (3.23e+01) = | 8.00e+01 (3.92e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 7.27e+00 (6.74e+01) | 5.55e+03 (1.08e+04) + | 6.90e+01 (9.39e+01) = | 3.68e+06 (8.79e+06) + | 3.83e+06 (7.36e+06) + | 4.69e+03 (9.19e+04) + |
| Shifted_Opfunu_Salomon_20D | 6.80e+00 (3.75e+00) | 2.50e+00 (1.80e+00) - | 6.50e+00 (4.22e+00) = | 9.30e+00 (4.55e+00) = | 8.25e+00 (3.07e+00) = | 9.25e+00 (3.62e+00) + |
| Shifted_Opfunu_Sphere_20D | 1.18e-20 (7.56e-19) | 9.69e+01 (6.53e+02) + | 1.09e-20 (7.98e-18) = | 3.87e+03 (4.06e+03) + | 4.17e+03 (4.03e+03) + | 1.77e+02 (7.36e+02) + |
| Shifted_Opfunu_Zacharov_20D | 4.85e-05 (2.49e-03) | 1.20e+01 (2.43e+01) + | 2.40e-02 (2.02e-01) + | 1.64e+02 (1.18e+02) + | 1.33e+02 (8.13e+01) + | 7.73e+01 (7.60e+01) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 2 | 2 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 8 | 3 | 0 |
| ILSM-noMem | 8 | 3 | 0 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-lin | 1.727 |
| ILSMGWO | 1.818 |
| GWO | 2.636 |
| ILSM-noUpd | 4.182 |
| ILSM-noMem | 5.182 |
| ILSM-lin-noMem | 5.455 |

Friedman chi2 = 43.47, p = 2.97e-08; Iman-Davenport F = 37.69, p = 7.895e-16; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | -0.09091 | -0.114 | 0.9093 | 0.9093 | False |
| GWO | 0.8182 | 1.026 | 0.3051 | 0.6101 | False |
| ILSM-noUpd | 2.364 | 2.963 | 0.003047 | 0.00914 | True |
| ILSM-noMem | 3.364 | 4.217 | 2.481e-05 | 9.923e-05 | True |
| ILSM-lin-noMem | 3.636 | 4.558 | 5.154e-06 | 2.577e-05 | True |
