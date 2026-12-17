# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.63e+01 (2.67e+00) | 1.06e+01 (1.94e+00) - | 1.72e+01 (2.90e+00) = | 1.32e+01 (3.65e+00) - | 5.69e+00 (3.73e+00) - | 1.82e+01 (1.75e+00) + |
| Shifted_Opfunu_Alpine01_80D | 4.48e+00 (2.63e+00) | 1.74e+01 (7.85e+00) + | 8.32e+00 (3.81e+00) + | 1.76e+01 (5.14e+00) + | 3.38e+00 (3.84e+00) = | 1.25e+01 (5.42e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 1.07e+04 (8.43e+04) | 1.01e+07 (1.22e+07) + | 3.86e+05 (8.99e+05) + | 2.85e+07 (1.97e+07) + | 2.40e+02 (4.16e+03) - | 1.27e+06 (3.10e+06) + |
| Shifted_Opfunu_Csendes_80D | 2.27e-06 (1.82e-06) | 4.32e-03 (5.35e-03) + | 2.49e-05 (4.18e-05) + | 1.18e-02 (9.46e-03) + | 1.47e-06 (1.32e-06) = | 8.05e-05 (1.80e-04) + |
| Shifted_Opfunu_DixonPrice_80D | 2.24e+02 (4.85e+02) | 3.86e+04 (4.39e+04) + | 1.59e+03 (2.13e+03) + | 5.40e+04 (4.39e+04) + | 9.07e+01 (1.08e+02) - | 4.04e+03 (4.71e+03) + |
| Shifted_Opfunu_Griewank_80D | 5.76e-01 (3.67e-01) | 1.92e+00 (6.35e-01) + | 1.13e+00 (1.50e-01) + | 2.16e+00 (4.88e-01) + | 1.65e-01 (3.04e-01) - | 1.20e+00 (1.96e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.29e+02 (7.26e+01) | 2.79e+02 (4.75e+01) - | 3.32e+02 (4.14e+01) = | 2.98e+02 (4.88e+01) = | 2.10e+02 (5.81e+01) - | 3.38e+02 (5.65e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 8.85e+03 (1.87e+04) | 1.70e+06 (1.48e+06) + | 5.54e+04 (2.16e+05) + | 2.67e+06 (2.04e+06) + | 1.79e+03 (3.64e+03) - | 2.03e+05 (2.16e+05) + |
| Shifted_Opfunu_Salomon_80D | 7.85e+00 (2.25e+00) | 7.05e+00 (1.48e+00) = | 8.55e+00 (2.45e+00) = | 7.80e+00 (1.50e+00) = | 1.85e+00 (1.55e+00) - | 1.11e+01 (3.03e+00) + |
| Shifted_Opfunu_Sphere_80D | 1.42e+02 (2.31e+02) | 4.39e+03 (2.23e+03) + | 8.05e+02 (1.17e+03) + | 4.66e+03 (3.20e+03) + | 1.73e+01 (3.88e+01) - | 1.26e+03 (1.16e+03) + |
| Shifted_Opfunu_Zacharov_80D | 6.27e+02 (1.68e+02) | 3.18e+02 (5.76e+01) - | 7.45e+02 (1.74e+02) = | 5.48e+02 (2.13e+02) = | 6.37e+02 (1.60e+02) = | 5.80e+02 (1.59e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 3 | 8 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.364 |
| ILSMGWO | 2.727 |
| ILSM-lin | 3.818 |
| GWO | 3.818 |
| ILSM-noUpd | 4.455 |
| ILSM-lin-noMem | 4.818 |

Friedman chi2 = 25.18, p = 0.0001285; Iman-Davenport F = 8.445, p = 7.557e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.364 | -1.709 | 0.08738 | 0.2621 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| GWO | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1.727 | 2.165 | 0.03037 | 0.1215 | False |
| ILSM-lin-noMem | 2.091 | 2.621 | 0.008765 | 0.04382 | True |
