# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.95e+01 (2.44e-01) | 1.66e+01 (1.40e+00) - | 1.96e+01 (2.23e-01) = | 2.03e+01 (4.87e-01) + | 2.03e+01 (3.24e-01) + | 1.99e+01 (2.75e-01) + |
| Shifted_Opfunu_Alpine01_80D | 4.91e+00 (5.26e+00) | 3.11e+01 (9.52e+00) + | 9.99e+00 (4.49e+00) + | 8.90e+01 (1.45e+01) + | 8.60e+01 (2.47e+01) + | 5.79e+01 (1.77e+01) + |
| Shifted_Opfunu_ChungReynolds_80D | 5.49e+05 (4.05e+06) | 5.04e+08 (3.62e+08) + | 3.83e+06 (2.27e+07) = | 1.23e+10 (5.93e+09) + | 1.15e+10 (5.45e+09) + | 2.66e+09 (2.20e+09) + |
| Shifted_Opfunu_Csendes_80D | 5.03e-03 (2.86e-02) | 1.72e-01 (1.23e-01) + | 4.01e-03 (7.64e-02) = | 1.12e+01 (6.99e+00) + | 1.11e+01 (1.12e+01) + | 1.86e+00 (2.11e+00) + |
| Shifted_Opfunu_DixonPrice_80D | 6.84e+03 (2.69e+04) | 6.07e+05 (5.46e+05) + | 4.90e+04 (2.77e+05) + | 9.56e+06 (5.10e+06) + | 8.51e+06 (2.85e+06) + | 2.78e+06 (1.89e+06) + |
| Shifted_Opfunu_Griewank_80D | 1.40e+00 (1.27e+00) | 6.26e+00 (1.46e+00) + | 1.45e+00 (8.33e-01) = | 2.77e+01 (7.00e+00) + | 2.66e+01 (7.07e+00) + | 1.38e+01 (4.48e+00) + |
| Shifted_Opfunu_Rastrigin_80D | 5.09e+02 (7.74e+01) | 3.59e+02 (5.28e+01) - | 5.09e+02 (8.98e+01) = | 7.96e+02 (1.16e+02) + | 7.72e+02 (1.06e+02) + | 6.46e+02 (8.03e+01) + |
| Shifted_Opfunu_Rosenbrock_80D | 3.39e+05 (7.45e+06) | 3.26e+07 (2.75e+07) + | 6.31e+05 (3.24e+06) = | 5.38e+08 (2.09e+08) + | 5.37e+08 (1.55e+08) + | 1.63e+08 (1.01e+08) + |
| Shifted_Opfunu_Salomon_80D | 3.59e+01 (6.65e+00) | 1.73e+01 (2.72e+00) - | 3.62e+01 (5.53e+00) = | 3.57e+01 (3.52e+00) = | 3.55e+01 (6.58e+00) = | 3.75e+01 (2.85e+00) = |
| Shifted_Opfunu_Sphere_80D | 4.65e+02 (4.15e+03) | 2.24e+04 (1.15e+04) + | 2.14e+03 (5.54e+03) = | 1.13e+05 (4.22e+04) + | 1.07e+05 (4.04e+04) + | 5.18e+04 (1.80e+04) + |
| Shifted_Opfunu_Zacharov_80D | 8.93e+02 (3.31e+02) | 5.71e+02 (1.38e+02) - | 1.18e+03 (2.91e+02) + | 1.76e+03 (3.67e+02) + | 1.53e+03 (3.07e+02) + | 1.65e+03 (4.13e+02) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 3 | 8 | 0 |
| ILSM-lin-noMem | 10 | 1 | 0 |
| ILSM-noMem | 10 | 1 | 0 |
| ILSM-noUpd | 10 | 1 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.727 |
| GWO | 2.273 |
| ILSM-lin | 2.364 |
| ILSM-noUpd | 4.273 |
| ILSM-noMem | 4.636 |
| ILSM-lin-noMem | 5.727 |

Friedman chi2 = 40.19, p = 1.364e-07; Iman-Davenport F = 27.15, p = 3.641e-13; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.5455 | 0.6838 | 0.4941 | 0.8501 | False |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.8501 | False |
| ILSM-noUpd | 2.545 | 3.191 | 0.001418 | 0.004255 | True |
| ILSM-noMem | 2.909 | 3.647 | 0.0002656 | 0.001062 | True |
| ILSM-lin-noMem | 4 | 5.014 | 5.324e-07 | 2.662e-06 | True |
