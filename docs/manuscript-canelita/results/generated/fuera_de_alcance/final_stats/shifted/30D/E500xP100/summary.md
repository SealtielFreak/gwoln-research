# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 3.49e+00 (2.02e+00) | 2.21e+00 (2.23e+00) = | 3.65e+00 (1.69e+00) = | 2.64e+00 (1.43e+00) = | 1.57e+00 (9.64e-01) - | 5.94e+00 (3.12e+00) + |
| Shifted_Opfunu_Alpine01_30D | 6.69e-11 (4.95e-10) | 1.58e+00 (1.29e+00) + | 9.64e-07 (1.17e-05) + | 5.97e-01 (1.04e+00) + | 1.78e-08 (9.65e-01) + | 1.43e-03 (3.21e-02) + |
| Shifted_Opfunu_ChungReynolds_30D | 5.15e-47 (7.81e-46) | 5.24e+04 (1.89e+05) + | 1.56e-32 (3.60e-31) + | 3.55e-02 (4.53e-01) + | 2.65e-45 (2.17e-43) = | 2.83e-26 (1.86e-23) + |
| Shifted_Opfunu_Csendes_30D | 2.15e-07 (5.44e-07) | 2.33e-06 (3.64e-06) + | 1.61e-07 (4.76e-07) = | 1.26e-07 (5.21e-07) = | 7.38e-10 (1.14e-07) - | 3.02e-07 (5.97e-07) = |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (7.84e-08) | 1.08e+02 (1.41e+02) + | 6.67e-01 (7.72e-01) + | 6.63e+00 (2.86e+00) + | 6.67e-01 (1.30e+00) = | 7.57e-01 (2.28e+00) + |
| Shifted_Opfunu_Griewank_30D | 2.46e-02 (3.87e-02) | 9.38e-01 (1.61e-01) + | 1.35e-02 (6.53e-02) = | 2.27e-02 (2.99e-02) = | 7.40e-03 (1.72e-02) = | 4.04e-02 (4.99e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 8.61e+01 (3.66e+01) | 6.68e+01 (2.16e+01) = | 8.58e+01 (2.91e+01) = | 5.63e+01 (1.82e+01) - | 4.84e+01 (2.07e+01) - | 8.71e+01 (2.16e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 2.49e+01 (5.23e+01) | 5.03e+03 (2.80e+04) + | 2.66e+01 (5.76e+01) = | 2.13e+02 (1.47e+02) + | 2.75e+01 (4.99e+01) = | 7.74e+01 (5.92e+01) + |
| Shifted_Opfunu_Salomon_30D | 9.50e-01 (5.00e-01) | 2.25e+00 (8.25e-01) + | 1.20e+00 (1.08e+00) = | 7.00e-01 (2.00e-01) - | 5.00e-01 (1.00e-01) - | 2.00e+00 (1.32e+00) + |
| Shifted_Opfunu_Sphere_30D | 6.80e-25 (1.79e-23) | 1.39e+02 (1.99e+02) + | 1.00e-15 (7.00e-15) + | 3.35e-01 (6.22e-01) + | 4.42e-23 (3.82e-22) + | 1.08e-12 (2.57e-11) + |
| Shifted_Opfunu_Zacharov_30D | 2.83e+00 (1.02e+01) | 1.22e+01 (9.32e+00) + | 1.75e+01 (2.31e+01) + | 5.62e+00 (4.34e+00) = | 2.46e-02 (3.60e-02) - | 3.55e+00 (4.39e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 2 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 5 | 4 | 2 |
| ILSM-noMem | 2 | 4 | 5 |
| ILSM-noUpd | 7 | 4 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.636 |
| ILSMGWO | 2.455 |
| ILSM-lin | 3.364 |
| ILSM-lin-noMem | 3.727 |
| ILSM-noUpd | 4.545 |
| GWO | 5.273 |

Friedman chi2 = 27.88, p = 3.836e-05; Iman-Davenport F = 10.28, p = 8.101e-07; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8182 | -1.026 | 0.3051 | 0.5089 | False |
| ILSM-lin | 0.9091 | 1.14 | 0.2545 | 0.5089 | False |
| ILSM-lin-noMem | 1.273 | 1.595 | 0.1106 | 0.3318 | False |
| ILSM-noUpd | 2.091 | 2.621 | 0.008765 | 0.03506 | True |
| GWO | 2.818 | 3.533 | 0.0004112 | 0.002056 | True |
