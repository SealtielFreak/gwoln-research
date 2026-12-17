# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 5.81e+00 (5.81e+00) | 2.60e+00 (2.80e+00) - | 6.00e+00 (3.61e+00) = | 6.00e+00 (5.27e+00) = | 5.92e+00 (6.34e+00) = | 1.34e+01 (6.65e+00) + |
| Shifted_Opfunu_Alpine01_20D | 1.41e-13 (1.44e-12) | 6.67e-01 (8.99e-01) + | 1.90e-12 (5.98e-01) = | 1.84e-01 (6.63e-01) + | 2.16e-03 (3.56e-01) + | 1.28e-05 (2.11e-03) + |
| Shifted_Opfunu_ChungReynolds_20D | 2.62e-51 (1.18e-49) | 1.57e+04 (4.80e+04) + | 1.20e-49 (1.91e-47) = | 1.98e+00 (1.07e+02) + | 7.93e-12 (1.55e-07) + | 2.53e-40 (7.37e-32) + |
| Shifted_Opfunu_Csendes_20D | 1.26e-07 (4.65e-07) | 1.15e-07 (2.57e-06) = | 8.77e-08 (1.84e-07) = | 6.63e-07 (1.36e-06) + | 6.81e-07 (7.82e-07) + | 5.55e-07 (7.48e-07) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (7.77e-16) | 4.65e+01 (3.86e+01) + | 6.67e-01 (5.00e-01) = | 7.80e+00 (1.24e+01) + | 2.67e+00 (2.40e+00) + | 6.67e-01 (3.55e-07) + |
| Shifted_Opfunu_Griewank_20D | 5.77e-02 (7.33e-02) | 4.90e-01 (3.46e-01) + | 4.43e-02 (5.98e-02) = | 8.33e-02 (1.34e-01) = | 2.46e-02 (4.52e-02) = | 9.44e-02 (1.36e-01) = |
| Shifted_Opfunu_Rastrigin_20D | 6.02e+01 (2.14e+01) | 3.63e+01 (1.78e+01) = | 5.49e+01 (2.73e+01) = | 4.12e+01 (2.08e+01) - | 3.53e+01 (1.44e+01) - | 5.78e+01 (2.36e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 6.26e+00 (7.93e+00) | 3.10e+03 (1.76e+03) + | 1.36e+01 (6.68e+01) = | 6.12e+02 (2.64e+03) + | 1.12e+02 (2.05e+02) + | 1.62e+01 (6.00e+01) + |
| Shifted_Opfunu_Salomon_20D | 1.65e+00 (1.78e+00) | 8.50e-01 (9.96e-01) - | 1.55e+00 (7.50e-01) = | 2.25e+00 (1.82e+00) = | 1.45e+00 (1.00e+00) = | 3.10e+00 (2.32e+00) + |
| Shifted_Opfunu_Sphere_20D | 1.64e-26 (4.77e-26) | 6.53e+01 (7.62e+01) + | 8.54e-26 (4.19e-25) = | 4.12e-01 (1.78e+00) + | 5.92e-07 (6.55e-05) + | 5.02e-21 (1.07e-17) + |
| Shifted_Opfunu_Zacharov_20D | 1.55e-04 (2.84e-03) | 4.36e+00 (7.43e+00) + | 9.11e-03 (9.50e-02) + | 1.18e+01 (2.32e+01) + | 3.09e-03 (3.36e-02) = | 4.36e+00 (1.48e+01) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 2 | 2 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 6 | 4 | 1 |
| ILSM-noUpd | 9 | 2 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.227 |
| ILSM-lin | 2.409 |
| ILSM-noMem | 3.182 |
| GWO | 4.182 |
| ILSM-noUpd | 4.182 |
| ILSM-lin-noMem | 4.818 |

Friedman chi2 = 17.58, p = 0.003524; Iman-Davenport F = 4.697, p = 0.001359; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.1818 | 0.2279 | 0.8197 | 0.8197 | False |
| ILSM-noMem | 0.9545 | 1.197 | 0.2315 | 0.4629 | False |
| GWO | 1.955 | 2.45 | 0.01428 | 0.05712 | False |
| ILSM-noUpd | 1.955 | 2.45 | 0.01428 | 0.05712 | False |
| ILSM-lin-noMem | 2.591 | 3.248 | 0.001163 | 0.005813 | True |
