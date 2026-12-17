# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 5.75e+00 (4.02e+00) | 4.51e+00 (3.35e+00) = | 5.47e+00 (5.41e+00) = | 4.07e+00 (3.13e+00) = | 3.68e+00 (1.74e+00) - | 1.06e+01 (3.66e+00) + |
| Shifted_Opfunu_Alpine01_30D | 9.38e-13 (2.45e-01) | 1.55e+00 (1.50e+00) + | 5.28e-09 (2.45e-01) + | 3.35e-01 (1.17e+00) + | 4.01e-01 (1.23e+00) + | 8.02e-05 (5.17e-03) + |
| Shifted_Opfunu_ChungReynolds_30D | 2.30e-50 (1.62e-48) | 1.58e+05 (4.12e+05) + | 3.30e-43 (1.36e-40) + | 1.95e+00 (6.43e+00) + | 1.76e-26 (1.74e-23) + | 1.76e-28 (1.58e-23) + |
| Shifted_Opfunu_Csendes_30D | 1.66e-07 (4.96e-07) | 2.79e-06 (4.55e-05) + | 1.96e-07 (5.27e-07) = | 8.37e-07 (5.96e-07) + | 2.67e-07 (8.39e-07) = | 6.79e-07 (8.83e-07) + |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (2.03e-14) | 1.74e+02 (2.42e+02) + | 6.67e-01 (2.28e-06) + | 1.59e+01 (1.61e+01) + | 1.55e+00 (3.31e+00) + | 1.08e+00 (2.08e+00) + |
| Shifted_Opfunu_Griewank_30D | 3.07e-02 (8.21e-02) | 9.42e-01 (1.30e-01) + | 3.80e-02 (6.38e-02) = | 7.57e-02 (1.32e-01) = | 2.34e-02 (5.41e-02) = | 6.37e-02 (7.25e-02) = |
| Shifted_Opfunu_Rastrigin_30D | 9.70e+01 (3.11e+01) | 6.96e+01 (3.26e+01) = | 9.25e+01 (3.06e+01) = | 6.27e+01 (2.73e+01) - | 6.04e+01 (1.49e+01) - | 1.08e+02 (3.26e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 2.23e+01 (6.13e+01) | 1.27e+04 (4.21e+04) + | 4.98e+01 (5.41e+01) = | 8.96e+02 (1.21e+03) + | 7.89e+01 (8.27e+01) + | 7.29e+01 (5.70e+01) + |
| Shifted_Opfunu_Salomon_30D | 2.05e+00 (1.22e+00) | 2.40e+00 (1.20e+00) = | 2.30e+00 (1.55e+00) = | 1.35e+00 (9.50e-01) - | 8.00e-01 (7.75e-01) - | 3.90e+00 (2.65e+00) + |
| Shifted_Opfunu_Sphere_30D | 1.65e-25 (1.00e-24) | 2.43e+02 (2.05e+02) + | 2.62e-22 (3.50e-21) + | 2.29e+00 (4.43e+00) + | 1.12e-14 (2.11e-12) + | 5.99e-15 (6.31e-12) + |
| Shifted_Opfunu_Zacharov_30D | 1.04e+01 (2.21e+01) | 1.47e+01 (1.15e+01) = | 3.16e+01 (5.15e+01) + | 1.58e+01 (2.15e+01) = | 1.79e-03 (7.63e-03) - | 2.19e+01 (2.64e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 4 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 6 | 3 | 2 |
| ILSM-noMem | 5 | 2 | 4 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.091 |
| ILSM-noMem | 2.636 |
| ILSM-lin | 3 |
| ILSM-lin-noMem | 4 |
| ILSM-noUpd | 4.182 |
| GWO | 5.091 |

Friedman chi2 = 19.57, p = 0.001504; Iman-Davenport F = 5.524, p = 0.0003992; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.5455 | 0.6838 | 0.4941 | 0.5089 | False |
| ILSM-lin | 0.9091 | 1.14 | 0.2545 | 0.5089 | False |
| ILSM-lin-noMem | 1.909 | 2.393 | 0.0167 | 0.05011 | False |
| ILSM-noUpd | 2.091 | 2.621 | 0.008765 | 0.03506 | True |
| GWO | 3 | 3.761 | 0.0001694 | 0.0008472 | True |
