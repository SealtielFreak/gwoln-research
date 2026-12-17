# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.90e+01 (6.39e-01) | 1.30e+01 (1.57e+00) - | 1.90e+01 (7.21e-01) = | 1.66e+01 (1.11e+00) - | 1.05e+01 (1.64e+00) - | 1.93e+01 (5.43e-01) = |
| Shifted_Opfunu_Alpine01_120D | 3.15e+01 (6.36e+00) | 4.24e+01 (9.88e+00) + | 5.00e+01 (1.07e+01) + | 6.30e+01 (1.26e+01) + | 2.22e+01 (5.14e+00) - | 4.74e+01 (7.06e+00) + |
| Shifted_Opfunu_ChungReynolds_120D | 6.83e+07 (6.46e+07) | 1.51e+08 (9.17e+07) + | 2.13e+08 (2.03e+08) + | 9.64e+08 (3.38e+08) + | 9.21e+06 (1.12e+07) - | 2.71e+08 (1.75e+08) + |
| Shifted_Opfunu_Csendes_120D | 8.50e-03 (1.08e-02) | 2.96e-02 (2.71e-02) + | 4.04e-02 (4.72e-02) + | 2.24e-01 (1.94e-01) + | 1.92e-03 (2.77e-03) - | 4.17e-02 (3.45e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 7.32e+04 (5.25e+04) | 1.80e+05 (1.41e+05) + | 2.23e+05 (1.95e+05) + | 9.42e+05 (4.87e+05) + | 2.92e+04 (2.48e+04) - | 1.86e+05 (1.60e+05) + |
| Shifted_Opfunu_Griewank_120D | 3.05e+00 (8.47e-01) | 3.97e+00 (1.04e+00) + | 5.04e+00 (1.17e+00) + | 7.57e+00 (1.44e+00) + | 1.85e+00 (5.41e-01) - | 4.97e+00 (1.37e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 6.77e+02 (7.98e+01) | 5.99e+02 (7.30e+01) - | 7.32e+02 (7.96e+01) + | 6.75e+02 (7.80e+01) = | 4.79e+02 (6.74e+01) - | 7.48e+02 (9.44e+01) + |
| Shifted_Opfunu_Rosenbrock_120D | 3.93e+06 (2.28e+06) | 5.19e+06 (6.92e+06) = | 1.19e+07 (6.60e+06) + | 4.10e+07 (1.58e+07) + | 1.24e+06 (1.12e+06) - | 1.20e+07 (7.81e+06) + |
| Shifted_Opfunu_Salomon_120D | 1.53e+01 (2.87e+00) | 1.30e+01 (2.60e+00) - | 1.78e+01 (2.00e+00) + | 1.78e+01 (1.75e+00) + | 6.90e+00 (1.37e+00) - | 1.97e+01 (2.80e+00) + |
| Shifted_Opfunu_Sphere_120D | 8.65e+03 (4.45e+03) | 1.08e+04 (4.97e+03) = | 1.66e+04 (5.20e+03) + | 2.53e+04 (8.00e+03) + | 2.99e+03 (1.96e+03) - | 1.51e+04 (5.38e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.60e+03 (2.04e+02) | 1.02e+03 (2.35e+02) - | 1.56e+03 (3.31e+02) = | 1.54e+03 (3.47e+02) = | 1.66e+03 (2.93e+02) = | 1.38e+03 (2.44e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 5 | 2 | 4 |
| ILSM-lin | 9 | 2 | 0 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 0 | 1 | 10 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| GWO | 2.545 |
| ILSMGWO | 2.727 |
| ILSM-lin | 4.636 |
| ILSM-noUpd | 4.636 |
| ILSM-lin-noMem | 5 |

Friedman chi2 = 33.08, p = 3.632e-06; Iman-Davenport F = 15.09, p = 5.049e-09; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.2212 | False |
| GWO | -0.1818 | -0.2279 | 0.8197 | 0.8197 | False |
| ILSM-lin | 1.909 | 2.393 | 0.0167 | 0.06681 | False |
| ILSM-noUpd | 1.909 | 2.393 | 0.0167 | 0.06681 | False |
| ILSM-lin-noMem | 2.273 | 2.849 | 0.004385 | 0.02193 | True |
