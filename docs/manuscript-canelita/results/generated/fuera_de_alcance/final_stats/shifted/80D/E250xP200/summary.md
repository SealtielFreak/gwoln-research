# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.72e+01 (3.21e+00) | 1.07e+01 (3.06e+00) - | 1.82e+01 (1.93e+00) = | 1.33e+01 (3.79e+00) - | 6.48e+00 (4.33e+00) - | 1.88e+01 (6.73e-01) + |
| Shifted_Opfunu_Alpine01_80D | 3.41e+00 (3.17e+00) | 1.54e+01 (7.61e+00) + | 7.74e+00 (6.40e+00) + | 1.90e+01 (5.68e+00) + | 4.65e+00 (5.39e+00) = | 1.21e+01 (4.89e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 8.20e+02 (1.41e+04) | 1.23e+07 (1.30e+07) + | 1.18e+05 (7.87e+05) + | 2.03e+07 (1.80e+07) + | 7.17e+01 (2.29e+03) = | 2.61e+06 (3.76e+06) + |
| Shifted_Opfunu_Csendes_80D | 1.38e-06 (1.13e-06) | 3.24e-03 (5.49e-03) + | 9.64e-06 (1.57e-05) + | 9.99e-03 (1.26e-02) + | 1.54e-06 (1.15e-06) = | 1.86e-05 (1.04e-04) + |
| Shifted_Opfunu_DixonPrice_80D | 1.21e+02 (2.14e+02) | 2.89e+04 (3.54e+04) + | 8.80e+02 (1.16e+03) + | 5.42e+04 (4.27e+04) + | 9.35e+01 (7.23e+01) = | 2.62e+03 (5.35e+03) + |
| Shifted_Opfunu_Griewank_80D | 4.43e-01 (3.80e-01) | 2.23e+00 (8.79e-01) + | 1.05e+00 (3.04e-01) + | 1.97e+00 (9.47e-01) + | 1.68e-01 (2.49e-01) = | 1.36e+00 (3.17e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.25e+02 (6.40e+01) | 2.84e+02 (5.90e+01) = | 3.35e+02 (5.31e+01) = | 3.14e+02 (5.49e+01) = | 2.16e+02 (4.40e+01) - | 3.35e+02 (3.18e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 3.51e+03 (6.70e+03) | 1.36e+06 (1.49e+06) + | 2.78e+04 (5.77e+04) + | 2.53e+06 (1.75e+06) + | 1.11e+03 (1.60e+03) - | 5.85e+04 (1.64e+05) + |
| Shifted_Opfunu_Salomon_80D | 6.65e+00 (2.23e+00) | 8.20e+00 (1.92e+00) = | 8.60e+00 (3.05e+00) = | 8.05e+00 (2.13e+00) = | 1.95e+00 (1.45e+00) - | 1.16e+01 (4.00e+00) + |
| Shifted_Opfunu_Sphere_80D | 7.19e+01 (2.06e+02) | 4.70e+03 (2.39e+03) + | 3.16e+02 (6.25e+02) + | 4.00e+03 (1.51e+03) + | 5.70e+00 (8.47e+00) - | 9.15e+02 (1.88e+03) + |
| Shifted_Opfunu_Zacharov_80D | 6.35e+02 (1.98e+02) | 3.53e+02 (1.41e+02) - | 7.61e+02 (1.89e+02) = | 5.40e+02 (2.27e+02) = | 5.78e+02 (1.49e+02) = | 5.53e+02 (1.58e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 2 | 2 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 6 | 5 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSMGWO | 2.455 |
| ILSM-lin | 3.909 |
| GWO | 4.182 |
| ILSM-noUpd | 4.364 |
| ILSM-lin-noMem | 4.636 |

Friedman chi2 = 24.97, p = 0.000141; Iman-Davenport F = 8.317, p = 8.888e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.21 | False |
| ILSM-lin | 1.455 | 1.823 | 0.06825 | 0.1365 | False |
| GWO | 1.727 | 2.165 | 0.03037 | 0.09111 | False |
| ILSM-noUpd | 1.909 | 2.393 | 0.0167 | 0.06681 | False |
| ILSM-lin-noMem | 2.182 | 2.735 | 0.006237 | 0.03119 | True |
