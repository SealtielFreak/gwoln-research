# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 6.88e-05 (7.97e-05) | 4.60e-01 (2.59e-01) + | 1.60e-04 (3.15e-04) + | 1.27e-03 (1.88e-03) + | 9.30e-05 (6.91e-05) = | 8.38e-05 (8.33e-05) = |
| Shifted_Opfunu_Alpine01_10D | 2.91e-05 (6.28e-05) | 2.24e-02 (2.89e-02) + | 3.39e-05 (1.50e-04) = | 6.48e-04 (1.96e-03) + | 1.02e-04 (4.79e-04) = | 1.75e-05 (5.90e-05) = |
| Shifted_Opfunu_ChungReynolds_10D | 8.30e-15 (6.42e-14) | 3.73e+00 (7.79e+00) + | 3.90e-15 (6.36e-14) = | 1.54e-11 (7.20e-11) + | 5.87e-16 (4.71e-15) - | 2.38e-16 (1.25e-15) - |
| Shifted_Opfunu_Csendes_10D | 4.94e-29 (5.55e-28) | 4.13e-11 (4.44e-10) + | 1.17e-28 (6.03e-27) = | 2.19e-24 (5.39e-22) + | 6.40e-32 (1.19e-30) - | 9.10e-31 (7.15e-29) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (7.18e-08) | 7.82e-01 (1.70e-01) + | 6.67e-01 (3.12e-07) = | 6.67e-01 (1.18e-03) + | 6.67e-01 (1.97e-08) = | 6.67e-01 (2.20e-08) = |
| Shifted_Opfunu_Griewank_10D | 8.24e-02 (5.99e-02) | 4.98e-01 (3.14e-01) + | 8.26e-02 (6.21e-02) = | 8.25e-02 (4.93e-02) = | 1.11e-01 (1.44e-01) = | 9.22e-02 (4.61e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 4.05e+00 (4.46e+00) | 1.17e+01 (1.26e+01) + | 4.98e+00 (3.98e+00) = | 6.97e+00 (5.73e+00) + | 5.01e+00 (3.04e+00) = | 4.98e+00 (3.74e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 8.05e+00 (6.69e+00) | 1.21e+02 (8.83e+01) + | 8.61e+00 (2.20e+01) = | 8.91e+00 (8.51e+01) = | 8.39e+00 (6.02e+01) = | 7.65e+00 (4.85e+00) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (2.05e-08) | 2.01e-01 (1.86e-01) + | 9.99e-02 (4.29e-08) = | 9.99e-02 (1.42e-09) - | 9.99e-02 (2.22e-08) = | 9.99e-02 (1.25e-07) = |
| Shifted_Opfunu_Sphere_10D | 7.10e-08 (9.29e-08) | 3.09e-01 (1.25e-01) + | 7.44e-08 (2.78e-07) = | 5.27e-06 (1.47e-05) + | 4.91e-08 (6.50e-08) = | 1.22e-08 (5.20e-08) = |
| Shifted_Opfunu_Zacharov_10D | 6.54e-05 (8.59e-05) | 6.45e-02 (9.71e-02) + | 9.12e-06 (1.65e-05) - | 1.43e-04 (1.80e-04) = | 1.32e-05 (1.96e-05) - | 5.49e-06 (7.46e-06) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 0 | 0 |
| ILSM-lin | 1 | 9 | 1 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 8 | 3 |
| ILSM-noUpd | 0 | 9 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noUpd | 1.727 |
| ILSMGWO | 2.727 |
| ILSM-noMem | 3 |
| ILSM-lin | 3.182 |
| ILSM-lin-noMem | 4.364 |
| GWO | 6 |

Friedman chi2 = 34.84, p = 1.616e-06; Iman-Davenport F = 17.29, p = 6.653e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noUpd | -1 | -1.254 | 0.21 | 0.63 | False |
| ILSM-noMem | 0.2727 | 0.3419 | 0.7324 | 1 | False |
| ILSM-lin | 0.4545 | 0.5698 | 0.5688 | 1 | False |
| ILSM-lin-noMem | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| GWO | 3.273 | 4.103 | 4.086e-05 | 0.0002043 | True |
