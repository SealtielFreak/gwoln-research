# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 4.00e-15 (2.22e-15) | 3.65e-02 (1.77e-02) + | 4.00e-15 (2.22e-15) = | 8.44e-15 (2.78e-14) = | 4.00e-15 (0.00e+00) = | 5.78e-01 (1.52e+00) + |
| Shifted_Opfunu_Alpine01_10D | 1.35e-15 (3.26e-15) | 1.40e-02 (5.62e-02) + | 1.16e-15 (3.08e-15) = | 3.60e-15 (1.60e-10) = | 2.25e-16 (7.40e-16) = | 1.21e-15 (3.27e-15) = |
| Shifted_Opfunu_ChungReynolds_10D | 2.55e-57 (0.00e+00) | 1.84e+00 (1.52e+01) + | 2.55e-57 (0.00e+00) = | 2.55e-57 (1.68e-55) + | 2.55e-57 (0.00e+00) = | 2.55e-57 (0.00e+00) = |
| Shifted_Opfunu_Csendes_10D | 6.51e-96 (5.05e-96) | 3.94e-10 (2.75e-09) + | 5.17e-96 (4.86e-96) = | 2.96e-66 (5.45e-60) + | 3.99e-96 (3.97e-96) = | 7.82e-96 (5.05e-96) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (6.47e-14) | 6.78e-01 (7.42e-02) + | 6.67e-01 (2.02e-10) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (6.67e-01) = |
| Shifted_Opfunu_Griewank_10D | 8.11e-02 (5.29e-02) | 4.74e-01 (3.87e-01) + | 7.63e-02 (3.44e-02) = | 5.78e-02 (3.32e-02) = | 5.79e-02 (3.13e-02) = | 8.12e-02 (4.79e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 8.46e+00 (5.72e+00) | 1.09e+01 (1.07e+01) = | 7.46e+00 (6.22e+00) = | 5.97e+00 (4.97e+00) = | 5.47e+00 (4.97e+00) = | 1.15e+01 (6.75e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 1.28e+00 (4.08e+00) | 9.96e+01 (9.89e+01) + | 4.19e+00 (4.14e+00) = | 7.03e+00 (7.57e+00) + | 4.10e+00 (3.54e+00) = | 3.11e+00 (2.22e+00) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (1.00e-01) | 3.00e-01 (2.00e-01) + | 9.99e-02 (1.00e-01) = | 9.99e-02 (1.00e-01) = | 9.99e-02 (4.13e-10) = | 2.00e-01 (1.00e-01) = |
| Shifted_Opfunu_Sphere_10D | 1.01e-28 (0.00e+00) | 3.73e-03 (4.31e-03) + | 1.01e-28 (0.00e+00) = | 1.01e-28 (1.26e-28) = | 1.01e-28 (0.00e+00) = | 1.01e-28 (0.00e+00) = |
| Shifted_Opfunu_Zacharov_10D | 5.73e-30 (8.83e-30) | 3.54e-02 (3.79e-02) + | 3.52e-29 (1.06e-28) + | 6.38e-12 (5.01e-11) + | 3.00e-30 (1.11e-30) - | 1.53e-29 (3.97e-29) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 4 | 7 | 0 |
| ILSM-noMem | 0 | 10 | 1 |
| ILSM-noUpd | 1 | 10 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2 |
| ILSM-lin | 2.909 |
| ILSMGWO | 3 |
| ILSM-lin-noMem | 3.364 |
| ILSM-noUpd | 3.909 |
| GWO | 5.818 |

Friedman chi2 = 31.7, p = 6.819e-06; Iman-Davenport F = 13.6, p = 2.188e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.84 | False |
| ILSM-lin | -0.09091 | -0.114 | 0.9093 | 1 | False |
| ILSM-lin-noMem | 0.3636 | 0.4558 | 0.6485 | 1 | False |
| ILSM-noUpd | 0.9091 | 1.14 | 0.2545 | 0.84 | False |
| GWO | 2.818 | 3.533 | 0.0004112 | 0.002056 | True |
