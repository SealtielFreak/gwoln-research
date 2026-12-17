# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.92e+01 (6.56e-01) | 1.40e+01 (1.89e+00) - | 1.94e+01 (4.54e-01) = | 1.97e+01 (1.55e+00) = | 1.89e+01 (1.09e+00) = | 1.95e+01 (4.09e-01) = |
| Shifted_Opfunu_Alpine01_80D | 1.71e+00 (3.21e+00) | 2.02e+01 (6.01e+00) + | 3.50e+00 (5.18e+00) + | 3.99e+01 (8.02e+00) + | 2.40e+01 (7.83e+00) + | 1.51e+01 (8.04e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 2.18e-01 (3.73e+00) | 8.39e+07 (1.10e+08) + | 2.10e+02 (8.95e+03) + | 7.00e+08 (6.12e+08) + | 1.56e+08 (1.58e+08) + | 2.92e+07 (1.11e+08) + |
| Shifted_Opfunu_Csendes_80D | 1.99e-06 (1.03e-06) | 2.25e-02 (3.27e-02) + | 2.34e-06 (1.08e-05) = | 4.08e-01 (3.33e-01) + | 6.12e-02 (9.50e-02) + | 5.09e-04 (1.41e-02) + |
| Shifted_Opfunu_DixonPrice_80D | 5.54e+01 (9.25e+01) | 1.86e+05 (2.64e+05) + | 3.40e+02 (8.02e+02) + | 6.68e+05 (7.35e+05) + | 2.99e+05 (2.67e+05) + | 4.70e+04 (1.10e+05) + |
| Shifted_Opfunu_Griewank_80D | 2.99e-01 (5.55e-01) | 4.10e+00 (1.27e+00) + | 9.45e-01 (6.76e-01) + | 7.88e+00 (3.50e+00) + | 3.89e+00 (1.72e+00) + | 2.01e+00 (1.40e+00) + |
| Shifted_Opfunu_Rastrigin_80D | 4.10e+02 (4.86e+01) | 3.11e+02 (5.39e+01) - | 4.08e+02 (5.95e+01) = | 4.88e+02 (9.82e+01) + | 4.19e+02 (4.41e+01) = | 4.47e+02 (5.91e+01) + |
| Shifted_Opfunu_Rosenbrock_80D | 9.07e+02 (1.53e+03) | 1.14e+07 (1.26e+07) + | 6.03e+03 (7.51e+04) + | 5.21e+07 (4.29e+07) + | 1.14e+07 (1.28e+07) + | 1.83e+06 (2.87e+06) + |
| Shifted_Opfunu_Salomon_80D | 2.28e+01 (4.12e+00) | 1.23e+01 (2.08e+00) - | 2.16e+01 (6.03e+00) = | 1.81e+01 (3.82e+00) - | 1.58e+01 (5.45e+00) - | 2.73e+01 (4.82e+00) + |
| Shifted_Opfunu_Sphere_80D | 4.85e-01 (5.39e+00) | 1.24e+04 (4.82e+03) + | 1.33e+01 (1.05e+02) + | 2.57e+04 (1.24e+04) + | 9.41e+03 (5.93e+03) + | 2.82e+03 (4.45e+03) + |
| Shifted_Opfunu_Zacharov_80D | 1.20e+03 (2.23e+02) | 4.14e+02 (1.74e+02) - | 1.30e+03 (3.23e+02) = | 1.13e+03 (3.78e+02) = | 6.93e+02 (2.82e+02) - | 1.05e+03 (2.35e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 7 | 2 | 2 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.091 |
| ILSM-lin | 2.727 |
| GWO | 3.091 |
| ILSM-noUpd | 3.636 |
| ILSM-noMem | 3.909 |
| ILSM-lin-noMem | 5.545 |

Friedman chi2 = 22.38, p = 0.0004439; Iman-Davenport F = 6.859, p = 6.085e-05; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.425 | False |
| GWO | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 1.545 | 1.937 | 0.05271 | 0.1581 | False |
| ILSM-noMem | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| ILSM-lin-noMem | 3.455 | 4.331 | 1.488e-05 | 7.438e-05 | True |
