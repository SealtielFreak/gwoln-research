# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 1.07e-14 (1.33e-14) | 1.09e-01 (4.82e-02) + | 2.62e-14 (5.00e-14) + | 7.57e-09 (2.05e-08) + | 4.00e-15 (2.22e-15) - | 4.00e-15 (2.22e-15) - |
| Shifted_Opfunu_Alpine01_10D | 6.60e-15 (1.83e-12) | 2.45e-02 (3.59e-02) + | 2.32e-14 (7.43e-13) = | 1.03e-08 (1.68e-07) + | 4.95e-16 (5.47e-15) = | 8.41e-16 (2.19e-15) = |
| Shifted_Opfunu_ChungReynolds_10D | 5.78e-55 (4.91e-53) | 4.82e-01 (9.00e+00) + | 7.22e-51 (1.04e-47) + | 2.01e-33 (4.23e-32) + | 2.55e-57 (0.00e+00) - | 2.55e-57 (0.00e+00) - |
| Shifted_Opfunu_Csendes_10D | 1.83e-77 (2.06e-74) | 2.20e-10 (2.33e-09) + | 4.50e-66 (1.06e-59) + | 1.80e-44 (2.27e-38) + | 5.77e-84 (3.66e-82) - | 1.17e-79 (2.10e-76) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (5.00e-01) | 7.38e-01 (2.58e-01) + | 6.67e-01 (1.64e-11) = | 6.67e-01 (5.55e-16) + | 6.67e-01 (0.00e+00) = | 6.67e-01 (5.00e-01) = |
| Shifted_Opfunu_Griewank_10D | 7.78e-02 (4.43e-02) | 4.35e-01 (4.63e-01) + | 7.30e-02 (2.52e-02) = | 6.52e-02 (4.61e-02) = | 5.17e-02 (4.14e-02) = | 7.01e-02 (4.43e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 5.97e+00 (2.98e+00) | 7.99e+00 (1.16e+01) + | 3.98e+00 (2.74e+00) = | 4.97e+00 (3.73e+00) = | 3.98e+00 (2.49e+00) = | 4.97e+00 (4.73e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 4.74e+00 (2.69e+00) | 1.17e+02 (1.61e+02) + | 5.52e+00 (3.24e+00) = | 6.82e+00 (4.05e+00) + | 4.68e+00 (2.67e+00) = | 6.01e+00 (3.37e+00) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (1.16e-09) | 2.00e-01 (1.00e-01) + | 9.99e-02 (1.00e-01) = | 9.99e-02 (1.03e-15) - | 9.99e-02 (3.43e-10) = | 9.99e-02 (1.00e-01) = |
| Shifted_Opfunu_Sphere_10D | 5.43e-28 (2.59e-26) | 3.32e-02 (2.22e-02) + | 2.04e-27 (4.48e-26) = | 1.43e-16 (9.76e-16) + | 1.01e-28 (0.00e+00) - | 1.01e-28 (0.00e+00) - |
| Shifted_Opfunu_Zacharov_10D | 2.33e-13 (2.85e-12) | 6.37e-02 (1.67e-01) + | 6.92e-11 (9.16e-10) + | 7.06e-09 (2.62e-08) + | 9.03e-17 (2.72e-16) - | 8.01e-17 (2.08e-16) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 0 | 0 |
| ILSM-lin | 4 | 7 | 0 |
| ILSM-lin-noMem | 8 | 2 | 1 |
| ILSM-noMem | 0 | 6 | 5 |
| ILSM-noUpd | 0 | 7 | 4 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSM-noUpd | 2.273 |
| ILSMGWO | 3.318 |
| ILSM-lin | 3.682 |
| ILSM-lin-noMem | 4.273 |
| GWO | 6 |

Friedman chi2 = 40.99, p = 9.406e-08; Iman-Davenport F = 29.27, p = 9.341e-14; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.864 | -2.336 | 0.01948 | 0.07792 | False |
| ILSM-noUpd | -1.045 | -1.311 | 0.19 | 0.57 | False |
| ILSM-lin | 0.3636 | 0.4558 | 0.6485 | 0.6485 | False |
| ILSM-lin-noMem | 0.9545 | 1.197 | 0.2315 | 0.57 | False |
| GWO | 2.682 | 3.362 | 0.0007743 | 0.003871 | True |
