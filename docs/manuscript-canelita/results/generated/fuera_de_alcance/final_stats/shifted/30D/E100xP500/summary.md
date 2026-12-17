# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 2.01e+00 (7.95e-01) | 2.04e+00 (1.37e+00) = | 2.74e+00 (9.53e-01) + | 1.96e+00 (7.93e-01) = | 2.64e-04 (4.43e-04) - | 2.78e+00 (1.80e+00) + |
| Shifted_Opfunu_Alpine01_30D | 2.00e-03 (1.07e-02) | 1.07e+00 (7.66e-01) + | 2.18e-02 (3.23e-01) + | 3.97e-01 (7.15e-01) + | 3.26e-01 (4.76e-01) = | 1.67e-02 (2.08e-01) + |
| Shifted_Opfunu_ChungReynolds_30D | 1.98e-12 (7.01e-12) | 1.54e+04 (8.67e+04) + | 2.54e-07 (1.43e-06) + | 4.15e+00 (2.11e+01) + | 6.15e-14 (2.11e-13) - | 2.16e-08 (3.79e-07) + |
| Shifted_Opfunu_Csendes_30D | 3.45e-14 (2.30e-10) | 7.06e-07 (2.77e-06) + | 2.62e-09 (3.16e-08) + | 5.33e-08 (1.60e-07) + | 3.74e-20 (3.78e-19) - | 1.68e-09 (4.01e-08) + |
| Shifted_Opfunu_DixonPrice_30D | 9.76e-01 (2.41e+00) | 1.18e+02 (1.39e+02) + | 3.90e+00 (2.91e+00) + | 1.13e+01 (7.77e+00) + | 8.08e-01 (3.86e-01) = | 2.65e+00 (3.25e+00) = |
| Shifted_Opfunu_Griewank_30D | 7.40e-03 (1.72e-02) | 9.48e-01 (2.98e-01) + | 9.88e-03 (1.72e-02) = | 1.19e-01 (1.33e-01) + | 1.35e-07 (9.86e-03) = | 1.12e-02 (1.93e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 5.97e+01 (2.69e+01) | 6.30e+01 (2.29e+01) = | 6.22e+01 (2.69e+01) = | 4.24e+01 (1.47e+01) - | 3.48e+01 (1.61e+01) - | 5.97e+01 (2.59e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 5.56e+01 (5.46e+01) | 5.92e+03 (2.64e+04) + | 8.32e+01 (2.28e+01) = | 3.64e+02 (2.31e+02) + | 5.98e+01 (5.56e+01) = | 8.53e+01 (4.45e+01) = |
| Shifted_Opfunu_Salomon_30D | 5.00e-01 (1.75e-01) | 1.90e+00 (5.75e-01) + | 6.00e-01 (1.00e-01) = | 6.00e-01 (1.00e-01) = | 3.00e-01 (7.50e-02) - | 7.00e-01 (4.00e-01) + |
| Shifted_Opfunu_Sphere_30D | 9.27e-07 (1.36e-06) | 2.33e+02 (1.73e+02) + | 3.34e-04 (8.63e-04) + | 1.34e+00 (2.33e+00) + | 3.65e-07 (3.46e-07) - | 3.67e-04 (1.64e-03) + |
| Shifted_Opfunu_Zacharov_30D | 6.47e+00 (6.92e+00) | 6.82e+00 (5.95e+00) = | 4.22e+00 (3.65e+00) = | 2.30e+00 (1.58e+00) - | 2.66e+00 (2.44e+00) - | 2.22e+00 (2.19e+00) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 3 | 0 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 7 | 2 | 2 |
| ILSM-noMem | 0 | 4 | 7 |
| ILSM-noUpd | 6 | 4 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.545 |
| ILSMGWO | 2.364 |
| ILSM-noUpd | 3.455 |
| ILSM-lin | 3.818 |
| ILSM-lin-noMem | 4 |
| GWO | 5.818 |

Friedman chi2 = 34.06, p = 2.311e-06; Iman-Davenport F = 16.27, p = 1.663e-09; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8182 | -1.026 | 0.3051 | 0.3429 | False |
| ILSM-noUpd | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-lin | 1.455 | 1.823 | 0.06825 | 0.2047 | False |
| ILSM-lin-noMem | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| GWO | 3.455 | 4.331 | 1.488e-05 | 7.438e-05 | True |
