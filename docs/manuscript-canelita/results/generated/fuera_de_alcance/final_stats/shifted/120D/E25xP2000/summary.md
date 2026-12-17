# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.94e+01 (9.10e-01) | 1.59e+01 (1.32e+00) - | 1.97e+01 (6.57e-01) = | 1.81e+01 (6.84e-01) - | 1.54e+01 (1.52e+00) - | 1.94e+01 (6.81e-01) = |
| Shifted_Opfunu_Alpine01_120D | 7.06e+01 (1.08e+01) | 7.14e+01 (1.38e+01) = | 8.67e+01 (1.34e+01) + | 1.07e+02 (1.83e+01) + | 6.99e+01 (1.31e+01) = | 7.78e+01 (1.03e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 1.08e+09 (6.79e+08) | 5.57e+08 (3.57e+08) - | 2.39e+09 (1.36e+09) + | 2.28e+09 (8.95e+08) + | 5.38e+08 (2.23e+08) - | 1.51e+09 (5.42e+08) + |
| Shifted_Opfunu_Csendes_120D | 2.29e-01 (1.08e-01) | 1.79e-01 (1.19e-01) = | 5.35e-01 (2.65e-01) + | 6.33e-01 (3.14e-01) + | 1.40e-01 (6.29e-02) - | 2.94e-01 (1.60e-01) = |
| Shifted_Opfunu_DixonPrice_120D | 9.12e+05 (3.36e+05) | 6.06e+05 (3.36e+05) - | 1.62e+06 (5.21e+05) + | 1.89e+06 (1.06e+06) + | 5.77e+05 (2.83e+05) - | 1.11e+06 (3.92e+05) = |
| Shifted_Opfunu_Griewank_120D | 9.22e+00 (1.20e+00) | 6.87e+00 (1.73e+00) - | 1.38e+01 (3.25e+00) + | 1.31e+01 (2.20e+00) + | 6.30e+00 (1.31e+00) - | 1.08e+01 (3.02e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 8.07e+02 (5.78e+01) | 7.67e+02 (1.05e+02) = | 8.93e+02 (9.15e+01) + | 9.17e+02 (1.07e+02) + | 7.58e+02 (7.28e+01) = | 8.22e+02 (7.32e+01) = |
| Shifted_Opfunu_Rosenbrock_120D | 4.65e+07 (1.68e+07) | 2.84e+07 (2.66e+07) - | 8.70e+07 (2.29e+07) + | 8.44e+07 (3.57e+07) + | 2.70e+07 (9.76e+06) - | 5.78e+07 (1.95e+07) = |
| Shifted_Opfunu_Salomon_120D | 2.20e+01 (2.40e+00) | 1.70e+01 (2.30e+00) - | 2.60e+01 (2.92e+00) + | 2.29e+01 (2.18e+00) = | 1.63e+01 (1.77e+00) - | 2.33e+01 (1.75e+00) = |
| Shifted_Opfunu_Sphere_120D | 3.22e+04 (6.72e+03) | 2.51e+04 (6.07e+03) - | 5.42e+04 (9.95e+03) + | 4.84e+04 (1.11e+04) + | 2.14e+04 (6.79e+03) - | 4.21e+04 (8.81e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.53e+03 (2.11e+02) | 1.21e+03 (2.74e+02) - | 1.45e+03 (2.31e+02) = | 1.57e+03 (1.88e+02) = | 1.58e+03 (2.71e+02) = | 1.42e+03 (1.89e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 0 | 3 | 8 |
| ILSM-lin | 9 | 2 | 0 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 0 | 3 | 8 |
| ILSM-noUpd | 4 | 7 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| GWO | 2 |
| ILSMGWO | 3.091 |
| ILSM-noUpd | 4 |
| ILSM-lin-noMem | 5.091 |
| ILSM-lin | 5.364 |

Friedman chi2 = 40.4, p = 1.239e-07; Iman-Davenport F = 27.68, p = 2.576e-13; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.636 | -2.051 | 0.04024 | 0.1207 | False |
| GWO | -1.091 | -1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 0.9091 | 1.14 | 0.2545 | 0.3429 | False |
| ILSM-lin-noMem | 2 | 2.507 | 0.01217 | 0.04869 | True |
| ILSM-lin | 2.273 | 2.849 | 0.004385 | 0.02193 | True |
