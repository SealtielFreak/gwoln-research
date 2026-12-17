# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.53e+01 (2.56e+00) | 1.27e+01 (2.03e+00) - | 1.80e+01 (1.88e+00) + | 1.55e+01 (9.46e-01) = | 1.14e+01 (1.59e+00) - | 1.66e+01 (2.67e+00) = |
| Shifted_Opfunu_Alpine01_80D | 2.88e+01 (7.21e+00) | 3.18e+01 (6.93e+00) = | 3.86e+01 (1.13e+01) + | 4.74e+01 (6.68e+00) + | 3.37e+01 (1.05e+01) = | 3.38e+01 (5.83e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 5.88e+07 (3.12e+07) | 3.11e+07 (3.65e+07) - | 1.59e+08 (1.38e+08) + | 2.15e+08 (1.05e+08) + | 1.87e+07 (1.64e+07) - | 8.11e+07 (6.50e+07) + |
| Shifted_Opfunu_Csendes_80D | 2.21e-02 (1.08e-02) | 1.77e-02 (1.77e-02) = | 6.97e-02 (3.73e-02) + | 6.56e-02 (3.55e-02) + | 6.64e-03 (4.65e-03) - | 4.36e-02 (3.15e-02) + |
| Shifted_Opfunu_DixonPrice_80D | 8.72e+04 (5.19e+04) | 9.07e+04 (6.40e+04) = | 2.58e+05 (1.70e+05) + | 2.73e+05 (1.25e+05) + | 5.44e+04 (4.60e+04) - | 1.53e+05 (5.21e+04) + |
| Shifted_Opfunu_Griewank_80D | 2.76e+00 (6.32e-01) | 2.66e+00 (9.55e-01) = | 4.47e+00 (1.03e+00) + | 4.38e+00 (1.24e+00) + | 2.10e+00 (4.94e-01) - | 3.55e+00 (9.07e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.66e+02 (6.17e+01) | 3.83e+02 (6.37e+01) = | 4.15e+02 (3.28e+01) + | 4.47e+02 (5.93e+01) + | 3.94e+02 (7.41e+01) = | 3.94e+02 (5.00e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 5.64e+06 (3.71e+06) | 3.46e+06 (3.16e+06) - | 1.50e+07 (6.79e+06) + | 1.44e+07 (1.05e+07) + | 2.21e+06 (1.34e+06) - | 8.27e+06 (3.90e+06) + |
| Shifted_Opfunu_Salomon_80D | 1.18e+01 (1.40e+00) | 8.70e+00 (2.06e+00) - | 1.49e+01 (2.10e+00) + | 1.34e+01 (1.83e+00) + | 8.00e+00 (1.90e+00) - | 1.30e+01 (1.40e+00) + |
| Shifted_Opfunu_Sphere_80D | 7.85e+03 (2.48e+03) | 6.26e+03 (3.49e+03) = | 1.59e+04 (4.49e+03) + | 1.44e+04 (4.45e+03) + | 4.35e+03 (1.99e+03) - | 1.12e+04 (3.22e+03) + |
| Shifted_Opfunu_Zacharov_80D | 7.64e+02 (1.91e+02) | 4.77e+02 (1.38e+02) - | 6.62e+02 (1.46e+02) = | 6.35e+02 (1.62e+02) - | 5.93e+02 (1.75e+02) - | 6.68e+02 (1.63e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 0 | 6 | 5 |
| ILSM-lin | 10 | 1 | 0 |
| ILSM-lin-noMem | 9 | 1 | 1 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.545 |
| GWO | 2 |
| ILSMGWO | 2.818 |
| ILSM-noUpd | 4.091 |
| ILSM-lin-noMem | 5.091 |
| ILSM-lin | 5.455 |

Friedman chi2 = 41.6, p = 7.105e-08; Iman-Davenport F = 31.04, p = 3.175e-14; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.3318 | False |
| GWO | -0.8182 | -1.026 | 0.3051 | 0.3318 | False |
| ILSM-noUpd | 1.273 | 1.595 | 0.1106 | 0.3318 | False |
| ILSM-lin-noMem | 2.273 | 2.849 | 0.004385 | 0.01754 | True |
| ILSM-lin | 2.636 | 3.305 | 0.0009502 | 0.004751 | True |
