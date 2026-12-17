# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 6.80e+00 (1.62e+00) | 6.75e+00 (1.50e+00) = | 8.55e+00 (1.64e+00) + | 7.93e+00 (1.59e+00) + | 6.20e+00 (1.23e+00) = | 7.15e+00 (1.46e+00) = |
| Shifted_Opfunu_Alpine01_30D | 7.13e+00 (4.18e+00) | 8.32e+00 (3.96e+00) = | 9.28e+00 (4.43e+00) = | 1.10e+01 (4.31e+00) = | 9.06e+00 (3.18e+00) = | 7.94e+00 (4.61e+00) = |
| Shifted_Opfunu_ChungReynolds_30D | 2.74e+05 (2.23e+05) | 2.76e+05 (3.12e+05) = | 8.77e+05 (7.84e+05) + | 7.80e+05 (1.18e+06) + | 1.42e+05 (1.76e+05) = | 3.95e+05 (7.74e+05) = |
| Shifted_Opfunu_Csendes_30D | 1.68e-04 (2.57e-04) | 4.76e-05 (6.93e-05) - | 3.53e-04 (3.54e-04) = | 2.30e-04 (2.94e-04) = | 2.21e-05 (7.04e-05) - | 2.50e-04 (3.95e-04) = |
| Shifted_Opfunu_DixonPrice_30D | 5.51e+02 (3.11e+02) | 4.16e+02 (3.95e+02) = | 1.20e+03 (8.36e+02) + | 8.76e+02 (6.76e+02) = | 2.85e+02 (2.80e+02) - | 5.84e+02 (6.70e+02) = |
| Shifted_Opfunu_Griewank_30D | 1.11e+00 (5.37e-02) | 1.09e+00 (5.38e-02) = | 1.19e+00 (9.29e-02) + | 1.20e+00 (8.12e-02) + | 1.08e+00 (4.09e-02) = | 1.12e+00 (3.71e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 1.15e+02 (4.24e+01) | 1.44e+02 (4.25e+01) + | 1.22e+02 (4.34e+01) = | 1.51e+02 (5.33e+01) + | 1.39e+02 (5.39e+01) = | 1.16e+02 (3.39e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 7.45e+04 (6.80e+04) | 8.77e+04 (6.60e+04) = | 1.70e+05 (1.69e+05) + | 1.48e+05 (1.27e+05) + | 3.63e+04 (2.34e+04) - | 1.18e+05 (9.83e+04) = |
| Shifted_Opfunu_Salomon_30D | 3.40e+00 (9.51e-01) | 3.13e+00 (6.40e-01) = | 4.25e+00 (5.42e-01) + | 3.48e+00 (9.33e-01) = | 2.60e+00 (7.49e-01) - | 3.16e+00 (7.19e-01) = |
| Shifted_Opfunu_Sphere_30D | 5.46e+02 (2.45e+02) | 5.18e+02 (3.38e+02) = | 8.79e+02 (3.33e+02) + | 9.45e+02 (5.28e+02) + | 3.59e+02 (1.24e+02) - | 6.69e+02 (2.49e+02) = |
| Shifted_Opfunu_Zacharov_30D | 4.19e+01 (2.29e+01) | 2.83e+01 (2.00e+01) - | 5.00e+01 (2.25e+01) = | 2.84e+01 (1.38e+01) - | 2.62e+01 (1.19e+01) - | 4.45e+01 (2.15e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 1 | 8 | 2 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 6 | 4 | 1 |
| ILSM-noMem | 0 | 5 | 6 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.545 |
| GWO | 2.545 |
| ILSMGWO | 2.636 |
| ILSM-noUpd | 3.727 |
| ILSM-lin-noMem | 5.091 |
| ILSM-lin | 5.455 |

Friedman chi2 = 37.34, p = 5.125e-07; Iman-Davenport F = 21.14, p = 2.702e-11; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.091 | -1.368 | 0.1715 | 0.5144 | False |
| GWO | -0.09091 | -0.114 | 0.9093 | 0.9093 | False |
| ILSM-noUpd | 1.091 | 1.368 | 0.1715 | 0.5144 | False |
| ILSM-lin-noMem | 2.455 | 3.077 | 0.002091 | 0.008366 | True |
| ILSM-lin | 2.818 | 3.533 | 0.0004112 | 0.002056 | True |
