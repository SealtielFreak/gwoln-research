# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.93e+01 (2.52e-01) | 1.55e+01 (1.00e+00) - | 1.94e+01 (1.93e-01) = | 2.01e+01 (7.12e-01) + | 1.97e+01 (4.64e-01) + | 1.95e+01 (2.29e-01) + |
| Shifted_Opfunu_Alpine01_120D | 6.75e+00 (5.81e+00) | 5.12e+01 (1.58e+01) + | 1.90e+01 (1.12e+01) + | 8.43e+01 (2.15e+01) + | 6.34e+01 (1.60e+01) + | 4.94e+01 (1.71e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 1.48e+06 (6.03e+06) | 1.17e+09 (6.74e+08) + | 4.26e+07 (6.44e+07) + | 5.24e+09 (4.09e+09) + | 1.39e+09 (9.83e+08) + | 5.79e+08 (7.19e+08) + |
| Shifted_Opfunu_Csendes_120D | 1.27e-04 (8.49e-03) | 1.97e-01 (1.82e-01) + | 2.76e-03 (1.91e-02) = | 2.13e+00 (1.27e+00) + | 5.14e-01 (6.13e-01) + | 6.10e-02 (2.44e-01) + |
| Shifted_Opfunu_DixonPrice_120D | 1.65e+04 (7.16e+04) | 6.99e+05 (5.57e+05) + | 6.09e+04 (1.92e+05) = | 5.62e+06 (2.64e+06) + | 2.14e+06 (1.40e+06) + | 7.52e+05 (6.83e+05) + |
| Shifted_Opfunu_Griewank_120D | 1.32e+00 (7.92e-01) | 8.06e+00 (2.50e+00) + | 2.62e+00 (1.73e+00) + | 1.98e+01 (5.30e+00) + | 1.00e+01 (4.19e+00) + | 6.11e+00 (1.72e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 8.26e+02 (1.26e+02) | 6.63e+02 (7.43e+01) - | 8.42e+02 (1.29e+02) = | 9.77e+02 (1.11e+02) + | 8.51e+02 (1.25e+02) = | 8.75e+02 (8.75e+01) + |
| Shifted_Opfunu_Rosenbrock_120D | 6.41e+05 (4.26e+06) | 3.54e+07 (2.67e+07) + | 4.64e+06 (1.67e+07) = | 2.30e+08 (1.04e+08) + | 9.70e+07 (6.08e+07) + | 4.25e+07 (5.35e+07) + |
| Shifted_Opfunu_Salomon_120D | 3.37e+01 (4.53e+00) | 2.07e+01 (3.00e+00) - | 3.33e+01 (3.15e+00) = | 3.21e+01 (2.88e+00) = | 2.70e+01 (5.57e+00) - | 3.83e+01 (4.38e+00) + |
| Shifted_Opfunu_Sphere_120D | 2.18e+03 (3.71e+03) | 3.59e+04 (1.52e+04) + | 3.86e+03 (6.65e+03) = | 7.93e+04 (3.10e+04) + | 3.92e+04 (2.12e+04) + | 2.36e+04 (1.42e+04) + |
| Shifted_Opfunu_Zacharov_120D | 2.38e+03 (5.56e+02) | 9.62e+02 (1.33e+02) - | 2.52e+03 (6.23e+02) = | 2.33e+03 (3.40e+02) = | 1.98e+03 (3.90e+02) - | 2.17e+03 (5.69e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 3 | 8 | 0 |
| ILSM-lin-noMem | 9 | 2 | 0 |
| ILSM-noMem | 8 | 1 | 2 |
| ILSM-noUpd | 10 | 1 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.909 |
| GWO | 2.727 |
| ILSM-lin | 2.727 |
| ILSM-noUpd | 3.727 |
| ILSM-noMem | 4.364 |
| ILSM-lin-noMem | 5.545 |

Friedman chi2 = 27.36, p = 4.845e-05; Iman-Davenport F = 9.901, p = 1.268e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.8182 | 1.026 | 0.3051 | 0.6101 | False |
| ILSM-lin | 0.8182 | 1.026 | 0.3051 | 0.6101 | False |
| ILSM-noUpd | 1.818 | 2.279 | 0.02265 | 0.06796 | False |
| ILSM-noMem | 2.455 | 3.077 | 0.002091 | 0.008366 | True |
| ILSM-lin-noMem | 3.636 | 4.558 | 5.154e-06 | 2.577e-05 | True |
