# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 5.53e+00 (2.00e+00) | 6.12e+00 (2.20e+00) = | 8.04e+00 (3.08e+00) + | 7.00e+00 (1.56e+00) + | 1.66e+00 (1.23e+00) - | 8.97e+00 (2.89e+00) + |
| Shifted_Opfunu_Alpine01_50D | 3.83e-01 (1.41e+00) | 5.54e+00 (3.61e+00) + | 1.48e+00 (1.57e+00) + | 5.64e+00 (3.00e+00) + | 8.88e-01 (1.41e+00) = | 1.65e+00 (1.61e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 4.15e-01 (1.07e+00) | 7.14e+05 (1.13e+06) + | 3.01e+02 (8.96e+02) + | 1.39e+05 (5.73e+05) + | 1.09e-02 (3.60e-02) - | 1.62e+02 (9.97e+02) + |
| Shifted_Opfunu_Csendes_50D | 5.91e-07 (6.77e-07) | 7.43e-05 (6.61e-05) + | 1.69e-06 (1.16e-06) + | 8.47e-05 (2.20e-04) + | 7.19e-10 (5.38e-09) - | 8.66e-07 (8.04e-07) + |
| Shifted_Opfunu_DixonPrice_50D | 1.77e+01 (7.24e+00) | 1.86e+03 (2.06e+03) + | 4.80e+01 (3.28e+01) + | 8.95e+02 (8.91e+02) + | 1.07e+01 (6.79e+00) - | 5.28e+01 (6.48e+01) + |
| Shifted_Opfunu_Griewank_50D | 7.55e-02 (8.88e-02) | 1.16e+00 (1.10e-01) + | 4.14e-01 (4.36e-01) + | 1.10e+00 (7.91e-02) + | 1.42e-02 (1.82e-02) - | 3.71e-01 (3.82e-01) + |
| Shifted_Opfunu_Rastrigin_50D | 1.48e+02 (3.65e+01) | 1.27e+02 (2.97e+01) = | 1.75e+02 (6.48e+01) = | 1.24e+02 (2.83e+01) - | 9.01e+01 (3.22e+01) - | 1.64e+02 (4.23e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 6.23e+02 (6.08e+02) | 2.72e+05 (3.65e+05) + | 2.88e+03 (2.36e+03) + | 6.42e+04 (1.02e+05) + | 2.69e+02 (1.12e+02) - | 2.29e+03 (1.94e+03) + |
| Shifted_Opfunu_Salomon_50D | 1.57e+00 (7.75e-01) | 3.43e+00 (1.48e+00) + | 2.70e+00 (8.75e-01) + | 2.55e+00 (9.50e-01) + | 7.00e-01 (2.00e-01) - | 3.35e+00 (1.77e+00) + |
| Shifted_Opfunu_Sphere_50D | 6.76e-01 (1.81e+00) | 9.27e+02 (8.13e+02) + | 1.35e+01 (1.37e+01) + | 3.06e+02 (3.57e+02) + | 1.31e-01 (2.47e-01) - | 1.43e+01 (4.51e+01) + |
| Shifted_Opfunu_Zacharov_50D | 1.35e+02 (7.09e+01) | 5.36e+01 (2.99e+01) - | 1.13e+02 (3.96e+01) = | 8.13e+01 (3.03e+01) - | 1.08e+02 (5.95e+01) = | 1.01e+02 (6.98e+01) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 2 | 1 |
| ILSM-lin | 9 | 2 | 0 |
| ILSM-lin-noMem | 9 | 0 | 2 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.364 |
| ILSMGWO | 2.455 |
| ILSM-noUpd | 3.909 |
| ILSM-lin | 4.091 |
| ILSM-lin-noMem | 4.364 |
| GWO | 4.818 |

Friedman chi2 = 27.21, p = 5.197e-05; Iman-Davenport F = 9.79, p = 1.448e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.091 | -1.368 | 0.1715 | 0.1715 | False |
| ILSM-noUpd | 1.455 | 1.823 | 0.06825 | 0.1365 | False |
| ILSM-lin | 1.636 | 2.051 | 0.04024 | 0.1207 | False |
| ILSM-lin-noMem | 1.909 | 2.393 | 0.0167 | 0.06681 | False |
| GWO | 2.364 | 2.963 | 0.003047 | 0.01523 | True |
