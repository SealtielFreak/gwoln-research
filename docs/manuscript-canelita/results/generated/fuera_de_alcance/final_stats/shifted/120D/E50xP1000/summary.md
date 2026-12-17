# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.90e+01 (1.71e+00) | 1.36e+01 (1.82e+00) - | 1.92e+01 (9.04e-01) = | 1.75e+01 (1.21e+00) - | 1.26e+01 (1.50e+00) - | 1.92e+01 (8.02e-01) = |
| Shifted_Opfunu_Alpine01_120D | 4.86e+01 (6.37e+00) | 4.69e+01 (1.38e+01) = | 6.25e+01 (1.11e+01) + | 7.98e+01 (1.23e+01) + | 3.77e+01 (8.96e+00) - | 5.95e+01 (1.15e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 2.72e+08 (1.30e+08) | 2.04e+08 (1.69e+08) = | 6.71e+08 (5.82e+08) + | 1.27e+09 (6.25e+08) + | 7.40e+07 (6.94e+07) - | 5.37e+08 (2.49e+08) + |
| Shifted_Opfunu_Csendes_120D | 5.52e-02 (3.20e-02) | 4.81e-02 (3.00e-02) = | 1.64e-01 (8.31e-02) + | 3.39e-01 (2.41e-01) + | 2.99e-02 (1.99e-02) - | 8.61e-02 (5.76e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 2.72e+05 (1.20e+05) | 2.41e+05 (1.20e+05) = | 5.82e+05 (3.14e+05) + | 1.34e+06 (6.82e+05) + | 1.46e+05 (1.43e+05) - | 4.61e+05 (2.15e+05) + |
| Shifted_Opfunu_Griewank_120D | 4.94e+00 (1.22e+00) | 4.61e+00 (9.84e-01) = | 8.39e+00 (2.43e+00) + | 9.36e+00 (1.89e+00) + | 3.01e+00 (6.95e-01) - | 6.51e+00 (2.21e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 7.06e+02 (8.62e+01) | 6.24e+02 (8.46e+01) - | 7.81e+02 (8.22e+01) + | 7.75e+02 (1.17e+02) + | 5.56e+02 (6.13e+01) - | 7.55e+02 (5.81e+01) + |
| Shifted_Opfunu_Rosenbrock_120D | 1.36e+07 (9.94e+06) | 1.01e+07 (5.71e+06) - | 3.37e+07 (1.51e+07) + | 5.30e+07 (2.57e+07) + | 5.09e+06 (3.54e+06) - | 1.91e+07 (1.07e+07) + |
| Shifted_Opfunu_Salomon_120D | 1.78e+01 (2.60e+00) | 1.39e+01 (2.77e+00) - | 2.07e+01 (2.35e+00) + | 2.01e+01 (1.73e+00) + | 1.10e+01 (1.45e+00) - | 2.03e+01 (2.36e+00) + |
| Shifted_Opfunu_Sphere_120D | 1.63e+04 (4.02e+03) | 1.32e+04 (6.50e+03) = | 2.75e+04 (7.10e+03) + | 3.32e+04 (7.06e+03) + | 9.09e+03 (3.26e+03) - | 2.34e+04 (5.71e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.59e+03 (2.31e+02) | 1.14e+03 (1.41e+02) - | 1.44e+03 (2.31e+02) - | 1.56e+03 (2.62e+02) = | 1.60e+03 (3.48e+02) = | 1.42e+03 (1.29e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 0 | 6 | 5 |
| ILSM-lin | 9 | 1 | 1 |
| ILSM-lin-noMem | 9 | 1 | 1 |
| ILSM-noMem | 0 | 1 | 10 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| GWO | 1.909 |
| ILSMGWO | 3.273 |
| ILSM-noUpd | 4.091 |
| ILSM-lin | 5 |
| ILSM-lin-noMem | 5.273 |

Friedman chi2 = 39.31, p = 2.055e-07; Iman-Davenport F = 25.06, p = 1.502e-12; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.818 | -2.279 | 0.02265 | 0.09062 | False |
| GWO | -1.364 | -1.709 | 0.08738 | 0.1748 | False |
| ILSM-noUpd | 0.8182 | 1.026 | 0.3051 | 0.3051 | False |
| ILSM-lin | 1.727 | 2.165 | 0.03037 | 0.09111 | False |
| ILSM-lin-noMem | 2 | 2.507 | 0.01217 | 0.06086 | False |
