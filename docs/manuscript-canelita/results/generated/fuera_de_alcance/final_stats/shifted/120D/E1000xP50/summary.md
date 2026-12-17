# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.93e+01 (3.81e-01) | 1.46e+01 (2.08e+00) - | 1.93e+01 (2.40e-01) = | 1.97e+01 (1.99e+00) = | 1.85e+01 (1.57e+00) - | 1.95e+01 (3.09e-01) + |
| Shifted_Opfunu_Alpine01_120D | 1.12e+01 (9.17e+00) | 4.66e+01 (1.52e+01) + | 1.71e+01 (7.81e+00) + | 5.99e+01 (1.11e+01) + | 3.04e+01 (1.33e+01) + | 3.64e+01 (1.39e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 1.63e+06 (1.07e+07) | 4.86e+08 (2.98e+08) + | 4.32e+06 (2.59e+07) = | 1.22e+09 (1.08e+09) + | 2.78e+07 (9.58e+07) + | 1.30e+08 (1.18e+08) + |
| Shifted_Opfunu_Csendes_120D | 5.99e-05 (3.99e-04) | 1.13e-01 (1.01e-01) + | 6.57e-04 (1.44e-03) + | 6.80e-01 (4.02e-01) + | 1.04e-02 (3.87e-02) + | 1.20e-02 (1.83e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 4.94e+03 (1.64e+04) | 4.02e+05 (2.10e+05) + | 2.33e+04 (3.55e+04) + | 1.85e+06 (1.50e+06) + | 1.15e+05 (2.47e+05) + | 1.42e+05 (2.56e+05) + |
| Shifted_Opfunu_Griewank_120D | 1.23e+00 (1.01e+00) | 6.59e+00 (2.16e+00) + | 1.89e+00 (6.93e-01) = | 1.07e+01 (3.32e+00) + | 2.85e+00 (1.73e+00) + | 3.75e+00 (2.10e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 7.29e+02 (8.84e+01) | 6.52e+02 (9.13e+01) - | 7.45e+02 (1.27e+02) = | 7.87e+02 (1.22e+02) = | 6.42e+02 (1.07e+02) - | 8.08e+02 (1.03e+02) + |
| Shifted_Opfunu_Rosenbrock_120D | 1.24e+05 (3.93e+05) | 2.32e+07 (1.50e+07) + | 1.33e+06 (2.15e+06) + | 6.92e+07 (3.93e+07) + | 4.64e+06 (7.98e+06) + | 1.39e+07 (1.78e+07) + |
| Shifted_Opfunu_Salomon_120D | 2.48e+01 (4.70e+00) | 1.79e+01 (2.25e+00) - | 2.50e+01 (4.13e+00) = | 2.29e+01 (2.80e+00) = | 1.49e+01 (3.70e+00) - | 3.16e+01 (3.10e+00) + |
| Shifted_Opfunu_Sphere_120D | 1.15e+03 (2.19e+03) | 2.32e+04 (1.17e+04) + | 3.26e+03 (4.86e+03) + | 3.66e+04 (1.42e+04) + | 8.01e+03 (5.72e+03) + | 1.41e+04 (1.02e+04) + |
| Shifted_Opfunu_Zacharov_120D | 2.08e+03 (4.79e+02) | 9.10e+02 (2.11e+02) - | 2.19e+03 (5.31e+02) = | 2.11e+03 (3.06e+02) = | 1.98e+03 (3.79e+02) = | 1.71e+03 (6.16e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 7 | 4 | 0 |
| ILSM-noMem | 7 | 1 | 3 |
| ILSM-noUpd | 10 | 0 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.909 |
| ILSM-noMem | 2.545 |
| ILSM-lin | 3 |
| GWO | 3.727 |
| ILSM-noUpd | 4.273 |
| ILSM-lin-noMem | 5.545 |

Friedman chi2 = 26.79, p = 6.261e-05; Iman-Davenport F = 9.498, p = 2.055e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.6364 | 0.7977 | 0.425 | 0.425 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| GWO | 1.818 | 2.279 | 0.02265 | 0.06796 | False |
| ILSM-noUpd | 2.364 | 2.963 | 0.003047 | 0.01219 | True |
| ILSM-lin-noMem | 3.636 | 4.558 | 5.154e-06 | 2.577e-05 | True |
