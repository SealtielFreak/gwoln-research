# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 1.87e+01 (2.10e+00) | 1.06e+01 (3.89e+00) - | 1.90e+01 (1.48e+00) = | 1.68e+01 (4.14e+00) = | 1.58e+01 (3.25e+00) - | 1.93e+01 (7.55e-01) = |
| Shifted_Opfunu_Alpine01_50D | 6.87e-06 (2.63e-02) | 7.53e+00 (3.74e+00) + | 2.79e-03 (3.16e-01) + | 1.08e+01 (5.21e+00) + | 6.00e+00 (3.40e+00) + | 1.77e+00 (2.72e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 1.33e-22 (1.56e-19) | 9.93e+06 (2.87e+07) + | 7.17e-12 (1.49e-09) + | 2.08e+07 (3.65e+07) + | 8.76e+05 (1.98e+06) + | 7.24e+01 (6.75e+04) + |
| Shifted_Opfunu_Csendes_50D | 1.01e-06 (8.77e-07) | 8.99e-04 (1.85e-03) + | 1.06e-06 (8.72e-07) = | 1.85e-02 (3.58e-02) + | 3.10e-04 (2.58e-03) + | 1.80e-06 (2.37e-06) + |
| Shifted_Opfunu_DixonPrice_50D | 2.51e+00 (5.44e+00) | 1.21e+04 (2.68e+04) + | 9.68e+00 (4.38e+00) + | 3.90e+04 (5.11e+04) + | 7.73e+03 (1.19e+04) + | 1.69e+02 (2.19e+02) + |
| Shifted_Opfunu_Griewank_50D | 2.76e-01 (5.21e-01) | 1.57e+00 (4.89e-01) + | 1.92e-01 (4.79e-01) = | 2.15e+00 (8.78e-01) + | 1.21e+00 (2.93e-01) + | 7.27e-01 (6.17e-01) = |
| Shifted_Opfunu_Rastrigin_50D | 2.34e+02 (5.97e+01) | 1.60e+02 (3.33e+01) - | 2.31e+02 (8.98e+01) = | 2.14e+02 (4.84e+01) = | 1.71e+02 (3.52e+01) - | 2.47e+02 (5.46e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 1.37e+02 (7.94e+01) | 1.02e+06 (1.80e+06) + | 1.53e+02 (1.78e+02) = | 2.81e+06 (3.37e+06) + | 3.54e+05 (1.84e+06) + | 7.28e+03 (2.00e+04) + |
| Shifted_Opfunu_Salomon_50D | 1.24e+01 (5.35e+00) | 7.90e+00 (2.03e+00) - | 1.14e+01 (3.77e+00) = | 9.85e+00 (2.28e+00) = | 8.30e+00 (2.35e+00) - | 1.61e+01 (3.73e+00) + |
| Shifted_Opfunu_Sphere_50D | 1.51e-10 (5.95e-09) | 2.23e+03 (2.18e+03) + | 8.02e-06 (5.04e-05) + | 4.06e+03 (3.24e+03) + | 7.83e+02 (1.38e+03) + | 1.94e+00 (3.64e+02) + |
| Shifted_Opfunu_Zacharov_50D | 2.98e+02 (1.23e+02) | 1.33e+02 (5.92e+01) - | 3.87e+02 (2.03e+02) = | 3.50e+02 (1.89e+02) = | 1.05e+02 (1.03e+02) - | 3.86e+02 (1.32e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 4 | 7 | 0 |
| ILSM-lin-noMem | 7 | 4 | 0 |
| ILSM-noMem | 7 | 0 | 4 |
| ILSM-noUpd | 7 | 4 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.273 |
| ILSM-lin | 2.909 |
| ILSM-noMem | 3.182 |
| GWO | 3.636 |
| ILSM-noUpd | 4 |
| ILSM-lin-noMem | 5 |

Friedman chi2 = 14.06, p = 0.0152; Iman-Davenport F = 3.436, p = 0.009563; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.5089 | False |
| ILSM-noMem | 0.9091 | 1.14 | 0.2545 | 0.5089 | False |
| GWO | 1.364 | 1.709 | 0.08738 | 0.2621 | False |
| ILSM-noUpd | 1.727 | 2.165 | 0.03037 | 0.1215 | False |
| ILSM-lin-noMem | 2.727 | 3.419 | 0.0006289 | 0.003145 | True |
