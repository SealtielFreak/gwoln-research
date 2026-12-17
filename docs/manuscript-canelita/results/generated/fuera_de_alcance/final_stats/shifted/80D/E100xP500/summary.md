# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.58e+01 (3.61e+00) | 9.38e+00 (2.48e+00) - | 1.59e+01 (2.86e+00) = | 1.34e+01 (2.29e+00) - | 4.97e+00 (3.48e+00) - | 1.68e+01 (2.33e+00) = |
| Shifted_Opfunu_Alpine01_80D | 9.27e+00 (3.88e+00) | 1.54e+01 (5.13e+00) + | 1.39e+01 (5.35e+00) + | 2.60e+01 (8.42e+00) + | 7.34e+00 (4.69e+00) = | 1.76e+01 (3.33e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 7.24e+05 (1.38e+06) | 1.05e+07 (1.32e+07) + | 2.40e+06 (4.18e+06) + | 3.21e+07 (2.76e+07) + | 1.47e+04 (3.60e+04) - | 4.60e+06 (1.02e+07) + |
| Shifted_Opfunu_Csendes_80D | 9.31e-05 (1.09e-04) | 1.58e-03 (1.68e-03) + | 6.65e-04 (1.46e-03) + | 2.11e-02 (1.72e-02) + | 8.61e-06 (1.09e-05) - | 8.21e-04 (9.02e-04) + |
| Shifted_Opfunu_DixonPrice_80D | 1.48e+03 (1.29e+03) | 3.52e+04 (3.45e+04) + | 1.27e+04 (1.09e+04) + | 7.45e+04 (4.73e+04) + | 4.21e+02 (4.07e+02) - | 8.88e+03 (9.33e+03) + |
| Shifted_Opfunu_Griewank_80D | 1.09e+00 (1.22e-01) | 1.82e+00 (6.46e-01) + | 1.50e+00 (4.57e-01) + | 2.35e+00 (5.21e-01) + | 7.48e-01 (4.01e-01) - | 1.36e+00 (3.61e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.20e+02 (6.36e+01) | 2.77e+02 (4.65e+01) - | 3.36e+02 (5.70e+01) = | 3.09e+02 (5.23e+01) = | 2.28e+02 (4.33e+01) - | 3.38e+02 (6.68e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 5.71e+04 (7.12e+04) | 1.42e+06 (1.24e+06) + | 3.94e+05 (3.55e+05) + | 4.16e+06 (2.94e+06) + | 1.06e+04 (1.18e+04) - | 3.99e+05 (4.85e+05) + |
| Shifted_Opfunu_Salomon_80D | 6.65e+00 (1.20e+00) | 7.55e+00 (1.97e+00) = | 8.30e+00 (2.55e+00) + | 9.20e+00 (1.70e+00) + | 2.40e+00 (1.10e+00) - | 1.01e+01 (2.70e+00) + |
| Shifted_Opfunu_Sphere_80D | 2.99e+02 (7.81e+02) | 3.81e+03 (1.37e+03) + | 1.48e+03 (9.90e+02) + | 5.62e+03 (2.29e+03) + | 1.23e+02 (1.25e+02) - | 1.73e+03 (1.44e+03) + |
| Shifted_Opfunu_Zacharov_80D | 6.86e+02 (1.95e+02) | 3.59e+02 (9.06e+01) - | 6.44e+02 (1.86e+02) = | 5.67e+02 (1.83e+02) - | 5.61e+02 (1.64e+02) = | 5.80e+02 (1.10e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 8 | 3 | 0 |
| ILSM-lin-noMem | 8 | 1 | 2 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 8 | 2 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.091 |
| ILSMGWO | 2.727 |
| ILSM-lin | 3.818 |
| GWO | 3.818 |
| ILSM-noUpd | 4.455 |
| ILSM-lin-noMem | 5.091 |

Friedman chi2 = 31.57, p = 7.223e-06; Iman-Davenport F = 13.48, p = 2.491e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.636 | -2.051 | 0.04024 | 0.1215 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| GWO | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1.727 | 2.165 | 0.03037 | 0.1215 | False |
| ILSM-lin-noMem | 2.364 | 2.963 | 0.003047 | 0.01523 | True |
