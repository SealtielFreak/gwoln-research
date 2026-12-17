# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 2.03e+01 (6.87e-01) | 1.90e+01 (1.04e+00) - | 2.03e+01 (5.62e-01) = | 1.93e+01 (7.79e-01) - | 1.90e+01 (8.03e-01) - | 2.03e+01 (6.11e-01) = |
| Shifted_Opfunu_Alpine01_120D | 1.25e+02 (1.78e+01) | 1.38e+02 (1.80e+01) + | 1.42e+02 (1.75e+01) + | 1.57e+02 (2.65e+01) + | 1.45e+02 (1.82e+01) + | 1.30e+02 (1.54e+01) = |
| Shifted_Opfunu_ChungReynolds_120D | 6.60e+09 (1.34e+09) | 4.35e+09 (1.01e+09) - | 8.74e+09 (2.34e+09) + | 6.36e+09 (2.04e+09) = | 4.29e+09 (1.01e+09) - | 7.25e+09 (2.47e+09) = |
| Shifted_Opfunu_Csendes_120D | 1.06e+00 (4.62e-01) | 8.35e-01 (4.67e-01) = | 1.63e+00 (5.13e-01) + | 1.28e+00 (8.32e-01) = | 7.49e-01 (3.88e-01) - | 1.27e+00 (5.43e-01) = |
| Shifted_Opfunu_DixonPrice_120D | 3.25e+06 (9.87e+05) | 2.33e+06 (1.06e+06) - | 4.33e+06 (1.39e+06) + | 3.49e+06 (1.54e+06) = | 2.34e+06 (8.46e+05) - | 3.42e+06 (1.23e+06) = |
| Shifted_Opfunu_Griewank_120D | 2.01e+01 (3.09e+00) | 1.67e+01 (3.50e+00) - | 2.36e+01 (4.71e+00) + | 2.01e+01 (2.59e+00) = | 1.59e+01 (2.55e+00) - | 2.05e+01 (4.01e+00) = |
| Shifted_Opfunu_Rastrigin_120D | 1.19e+03 (1.30e+02) | 1.21e+03 (1.51e+02) = | 1.20e+03 (7.67e+01) = | 1.25e+03 (1.58e+02) = | 1.23e+03 (1.35e+02) = | 1.18e+03 (8.42e+01) = |
| Shifted_Opfunu_Rosenbrock_120D | 1.68e+08 (3.29e+07) | 1.34e+08 (4.69e+07) - | 2.09e+08 (6.53e+07) = | 1.72e+08 (4.82e+07) = | 1.16e+08 (3.15e+07) - | 1.73e+08 (5.58e+07) = |
| Shifted_Opfunu_Salomon_120D | 3.11e+01 (2.08e+00) | 2.75e+01 (2.04e+00) - | 3.34e+01 (1.71e+00) + | 2.91e+01 (1.93e+00) - | 2.66e+01 (1.70e+00) - | 3.14e+01 (2.46e+00) = |
| Shifted_Opfunu_Sphere_120D | 8.45e+04 (1.00e+04) | 7.03e+04 (1.40e+04) - | 9.99e+04 (1.25e+04) + | 8.55e+04 (1.48e+04) = | 6.60e+04 (1.42e+04) - | 8.71e+04 (1.77e+04) = |
| Shifted_Opfunu_Zacharov_120D | 1.63e+03 (1.70e+02) | 1.49e+03 (2.55e+02) = | 1.68e+03 (2.25e+02) = | 1.60e+03 (2.39e+02) = | 1.55e+03 (1.96e+02) = | 1.59e+03 (2.29e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 1 | 3 | 7 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 1 | 8 | 2 |
| ILSM-noMem | 1 | 2 | 8 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.909 |
| GWO | 2.091 |
| ILSMGWO | 3.182 |
| ILSM-noUpd | 4.091 |
| ILSM-lin-noMem | 4.273 |
| ILSM-lin | 5.455 |

Friedman chi2 = 29.49, p = 1.855e-05; Iman-Davenport F = 11.56, p = 1.896e-07; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.4424 | False |
| GWO | -1.091 | -1.368 | 0.1715 | 0.5144 | False |
| ILSM-noUpd | 0.9091 | 1.14 | 0.2545 | 0.5144 | False |
| ILSM-lin-noMem | 1.091 | 1.368 | 0.1715 | 0.5144 | False |
| ILSM-lin | 2.273 | 2.849 | 0.004385 | 0.02193 | True |
