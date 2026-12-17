# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 4.00e-15 (0.00e+00) | 5.10e-02 (2.71e-02) + | 4.00e-15 (0.00e+00) = | 2.84e-14 (1.29e-13) + | 4.00e-15 (0.00e+00) = | 4.00e-15 (2.22e-15) = |
| Shifted_Opfunu_Alpine01_10D | 6.46e-16 (1.45e-15) | 2.85e-02 (3.63e-02) + | 7.49e-16 (1.38e-15) = | 5.73e-13 (3.13e-12) + | 2.25e-16 (5.07e-16) = | 7.43e-16 (1.40e-15) = |
| Shifted_Opfunu_ChungReynolds_10D | 2.55e-57 (0.00e+00) | 3.29e-01 (1.39e+01) + | 2.55e-57 (0.00e+00) = | 1.68e-49 (4.14e-47) + | 2.55e-57 (0.00e+00) = | 2.55e-57 (0.00e+00) = |
| Shifted_Opfunu_Csendes_10D | 3.99e-96 (1.30e-96) | 2.96e-10 (2.66e-09) + | 5.17e-96 (7.99e-96) = | 6.93e-59 (1.57e-55) + | 3.91e-96 (7.61e-98) = | 3.99e-96 (1.22e-96) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (0.00e+00) | 7.27e-01 (6.65e-01) + | 6.67e-01 (0.00e+00) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (2.22e-16) = |
| Shifted_Opfunu_Griewank_10D | 6.15e-02 (2.16e-02) | 5.10e-01 (2.66e-01) + | 7.13e-02 (3.89e-02) = | 5.90e-02 (3.64e-02) = | 6.03e-02 (3.38e-02) = | 7.25e-02 (4.68e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 4.97e+00 (2.74e+00) | 9.37e+00 (1.26e+01) + | 6.47e+00 (2.98e+00) = | 8.11e+00 (5.48e+00) = | 3.98e+00 (3.98e+00) = | 7.96e+00 (4.73e+00) + |
| Shifted_Opfunu_Rosenbrock_10D | 3.10e+00 (2.93e+00) | 1.06e+02 (1.53e+02) + | 4.42e+00 (3.19e+00) = | 5.99e+00 (3.29e+00) + | 4.23e+00 (3.14e+00) = | 3.48e+00 (1.38e+00) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (1.00e-01) | 2.00e-01 (2.75e-01) + | 9.99e-02 (3.12e-09) = | 9.99e-02 (4.26e-10) = | 9.99e-02 (5.02e-10) = | 2.00e-01 (1.00e-01) = |
| Shifted_Opfunu_Sphere_10D | 1.01e-28 (0.00e+00) | 8.35e-03 (9.48e-03) + | 1.01e-28 (0.00e+00) = | 3.28e-26 (2.41e-25) + | 1.01e-28 (0.00e+00) = | 1.01e-28 (0.00e+00) = |
| Shifted_Opfunu_Zacharov_10D | 4.34e-29 (5.16e-28) | 6.54e-02 (1.33e-01) + | 3.84e-22 (3.59e-21) + | 2.39e-11 (5.92e-10) + | 3.75e-30 (3.38e-30) - | 2.55e-29 (1.55e-28) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 0 | 0 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 7 | 4 | 0 |
| ILSM-noMem | 0 | 10 | 1 |
| ILSM-noUpd | 1 | 10 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.136 |
| ILSMGWO | 2.455 |
| ILSM-noUpd | 3.091 |
| ILSM-lin | 3.227 |
| ILSM-lin-noMem | 4.091 |
| GWO | 6 |

Friedman chi2 = 35.48, p = 1.207e-06; Iman-Davenport F = 18.17, p = 3.066e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.3182 | -0.3989 | 0.69 | 0.9981 | False |
| ILSM-noUpd | 0.6364 | 0.7977 | 0.425 | 0.9981 | False |
| ILSM-lin | 0.7727 | 0.9687 | 0.3327 | 0.9981 | False |
| ILSM-lin-noMem | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| GWO | 3.545 | 4.444 | 8.811e-06 | 4.406e-05 | True |
