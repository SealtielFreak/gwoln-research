# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.82e+01 (1.44e+00) | 1.06e+01 (2.35e+00) - | 1.80e+01 (1.40e+00) = | 1.39e+01 (5.54e+00) - | 1.11e+01 (5.62e+00) - | 1.89e+01 (8.08e-01) + |
| Shifted_Opfunu_Alpine01_80D | 2.12e+00 (2.11e+00) | 1.78e+01 (7.29e+00) + | 5.06e+00 (3.63e+00) + | 1.88e+01 (7.95e+00) + | 4.99e+00 (3.62e+00) + | 1.09e+01 (4.42e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 3.92e+00 (1.09e+03) | 1.09e+07 (1.52e+07) + | 4.06e+03 (4.52e+04) + | 2.59e+07 (3.80e+07) + | 4.69e+01 (6.93e+02) = | 6.26e+04 (1.28e+06) + |
| Shifted_Opfunu_Csendes_80D | 1.58e-06 (7.56e-07) | 2.22e-03 (5.15e-03) + | 2.39e-06 (1.56e-06) + | 1.59e-02 (2.72e-02) + | 1.84e-06 (1.37e-06) = | 5.41e-06 (5.92e-05) + |
| Shifted_Opfunu_DixonPrice_80D | 5.84e+01 (1.27e+02) | 5.39e+04 (8.84e+04) + | 2.27e+02 (4.28e+02) + | 6.23e+04 (4.93e+04) + | 1.50e+02 (4.98e+02) + | 1.70e+03 (9.27e+03) + |
| Shifted_Opfunu_Griewank_80D | 2.36e-01 (2.56e-01) | 2.24e+00 (6.13e-01) + | 8.24e-01 (7.28e-01) + | 2.11e+00 (7.89e-01) + | 3.40e-01 (6.37e-01) = | 1.10e+00 (4.03e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.45e+02 (4.33e+01) | 2.96e+02 (3.75e+01) - | 3.61e+02 (6.65e+01) = | 3.31e+02 (4.45e+01) = | 2.54e+02 (4.57e+01) - | 3.82e+02 (6.34e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 8.09e+02 (9.10e+02) | 2.09e+06 (3.80e+06) + | 6.12e+03 (8.99e+03) + | 3.77e+06 (3.31e+06) + | 1.80e+03 (3.21e+03) + | 6.49e+04 (1.15e+05) + |
| Shifted_Opfunu_Salomon_80D | 9.80e+00 (3.90e+00) | 8.90e+00 (2.80e+00) = | 9.55e+00 (2.97e+00) = | 8.85e+00 (1.88e+00) = | 3.55e+00 (2.23e+00) - | 1.51e+01 (3.32e+00) + |
| Shifted_Opfunu_Sphere_80D | 1.32e+00 (8.21e+00) | 5.58e+03 (2.22e+03) + | 7.11e+01 (1.82e+02) + | 4.73e+03 (2.54e+03) + | 6.04e+00 (1.19e+02) = | 5.96e+02 (9.72e+02) + |
| Shifted_Opfunu_Zacharov_80D | 8.54e+02 (2.35e+02) | 3.49e+02 (9.55e+01) - | 1.03e+03 (2.85e+02) = | 7.19e+02 (1.92e+02) = | 6.74e+02 (1.35e+02) - | 6.74e+02 (1.76e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 3 | 4 | 4 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.818 |
| ILSMGWO | 2.364 |
| ILSM-lin | 3.636 |
| GWO | 4 |
| ILSM-noUpd | 4.455 |
| ILSM-lin-noMem | 4.727 |

Friedman chi2 = 21.39, p = 0.0006836; Iman-Davenport F = 6.364, p = 0.0001206; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5455 | -0.6838 | 0.4941 | 0.4941 | False |
| ILSM-lin | 1.273 | 1.595 | 0.1106 | 0.2212 | False |
| GWO | 1.636 | 2.051 | 0.04024 | 0.1207 | False |
| ILSM-noUpd | 2.091 | 2.621 | 0.008765 | 0.03506 | True |
| ILSM-lin-noMem | 2.364 | 2.963 | 0.003047 | 0.01523 | True |
