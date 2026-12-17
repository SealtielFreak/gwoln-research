# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.90e+01 (8.58e-01) | 1.25e+01 (2.56e+00) - | 1.89e+01 (7.34e-01) = | 1.79e+01 (4.82e+00) = | 1.64e+01 (3.69e+00) - | 1.92e+01 (5.52e-01) = |
| Shifted_Opfunu_Alpine01_80D | 1.78e+00 (3.45e+00) | 1.70e+01 (7.19e+00) + | 3.78e+00 (3.70e+00) + | 2.47e+01 (6.83e+00) + | 9.49e+00 (8.53e+00) + | 1.25e+01 (7.16e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 2.18e+00 (3.96e+02) | 4.87e+07 (4.33e+07) + | 3.42e+02 (3.31e+04) + | 5.44e+07 (1.12e+08) + | 2.10e+05 (1.69e+06) + | 2.01e+06 (7.95e+06) + |
| Shifted_Opfunu_Csendes_80D | 1.44e-06 (1.17e-06) | 9.08e-03 (1.97e-02) + | 2.48e-06 (1.43e-06) + | 4.89e-02 (5.29e-02) + | 7.17e-06 (4.86e-05) + | 2.16e-05 (8.44e-05) + |
| Shifted_Opfunu_DixonPrice_80D | 4.53e+01 (6.19e+01) | 8.39e+04 (9.24e+04) + | 1.05e+02 (1.74e+02) + | 1.50e+05 (1.15e+05) + | 5.63e+03 (8.93e+03) + | 3.98e+03 (1.38e+04) + |
| Shifted_Opfunu_Griewank_80D | 2.95e-01 (3.31e-01) | 3.10e+00 (1.30e+00) + | 7.53e-01 (9.83e-01) + | 3.07e+00 (1.42e+00) + | 1.08e+00 (3.37e-01) + | 1.28e+00 (5.91e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 4.02e+02 (7.94e+01) | 2.92e+02 (7.36e+01) - | 3.82e+02 (7.97e+01) = | 3.64e+02 (7.48e+01) = | 3.09e+02 (5.52e+01) - | 3.92e+02 (6.50e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 6.21e+02 (9.48e+02) | 4.19e+06 (6.68e+06) + | 3.14e+03 (2.17e+04) + | 8.18e+06 (6.12e+06) + | 8.71e+04 (1.74e+05) + | 1.88e+05 (1.64e+06) + |
| Shifted_Opfunu_Salomon_80D | 1.34e+01 (5.10e+00) | 1.01e+01 (3.50e+00) - | 1.61e+01 (3.22e+00) = | 1.18e+01 (3.42e+00) - | 6.40e+00 (3.52e+00) - | 1.98e+01 (4.65e+00) + |
| Shifted_Opfunu_Sphere_80D | 2.12e-01 (1.25e+00) | 7.96e+03 (4.90e+03) + | 7.50e+00 (3.24e+01) + | 8.52e+03 (6.30e+03) + | 2.47e+02 (9.29e+02) + | 8.86e+02 (2.55e+03) + |
| Shifted_Opfunu_Zacharov_80D | 1.08e+03 (3.54e+02) | 3.47e+02 (9.71e+01) - | 1.19e+03 (2.26e+02) = | 8.57e+02 (2.45e+02) - | 6.68e+02 (2.18e+02) - | 8.13e+02 (2.34e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 7 | 2 | 2 |
| ILSM-noMem | 7 | 0 | 4 |
| ILSM-noUpd | 8 | 2 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.455 |
| ILSM-noMem | 2.636 |
| ILSM-lin | 3 |
| GWO | 3.727 |
| ILSM-noUpd | 4.273 |
| ILSM-lin-noMem | 4.909 |

Friedman chi2 = 14.84, p = 0.01105; Iman-Davenport F = 3.697, p = 0.006342; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.1818 | 0.2279 | 0.8197 | 0.9882 | False |
| ILSM-lin | 0.5455 | 0.6838 | 0.4941 | 0.9882 | False |
| GWO | 1.273 | 1.595 | 0.1106 | 0.3318 | False |
| ILSM-noUpd | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| ILSM-lin-noMem | 2.455 | 3.077 | 0.002091 | 0.01046 | True |
