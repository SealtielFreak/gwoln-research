# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 1.57e-01 (1.29e+00) | 2.57e+00 (1.58e+00) + | 1.82e+00 (8.51e-01) + | 1.16e+00 (9.36e-01) = | 5.62e-02 (5.66e-02) - | 1.20e+00 (1.31e+00) = |
| Shifted_Opfunu_Alpine01_20D | 1.44e-02 (2.03e-02) | 3.00e-01 (4.00e-01) + | 1.06e-01 (1.77e-01) + | 1.36e-01 (4.14e-01) + | 1.09e-02 (8.82e-03) = | 3.47e-02 (3.35e-02) = |
| Shifted_Opfunu_ChungReynolds_20D | 9.38e-04 (2.84e-03) | 3.04e+03 (4.38e+03) + | 7.57e-02 (1.98e-01) + | 3.84e+00 (1.37e+01) + | 4.46e-04 (9.38e-04) = | 2.70e-03 (6.87e-03) = |
| Shifted_Opfunu_Csendes_20D | 1.86e-13 (9.77e-13) | 6.97e-08 (1.42e-07) + | 2.14e-11 (5.36e-11) + | 1.06e-09 (2.76e-09) + | 1.29e-14 (1.58e-13) - | 1.54e-11 (2.38e-11) + |
| Shifted_Opfunu_DixonPrice_20D | 1.07e+00 (6.80e-01) | 1.15e+01 (2.99e+01) + | 2.08e+00 (1.88e+00) + | 2.38e+00 (2.86e+00) + | 7.47e-01 (3.86e-01) - | 1.69e+00 (1.86e+00) = |
| Shifted_Opfunu_Griewank_20D | 2.06e-02 (2.30e-02) | 5.22e-01 (3.92e-01) + | 3.48e-02 (2.98e-02) = | 1.27e-01 (8.31e-02) + | 1.57e-02 (1.96e-02) = | 1.66e-02 (2.53e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 2.58e+01 (7.55e+00) | 4.27e+01 (6.07e+01) + | 3.11e+01 (1.30e+01) = | 2.45e+01 (6.27e+00) = | 2.29e+01 (9.80e+00) = | 2.43e+01 (1.18e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 9.48e+01 (7.79e+01) | 1.10e+03 (1.71e+03) + | 1.74e+02 (1.74e+02) = | 3.32e+02 (4.48e+02) + | 6.77e+01 (6.59e+01) = | 1.04e+02 (5.33e+01) = |
| Shifted_Opfunu_Salomon_20D | 3.00e-01 (7.50e-02) | 8.55e-01 (4.51e-01) + | 4.00e-01 (2.00e-01) = | 4.00e-01 (1.00e-01) = | 2.00e-01 (6.82e-07) - | 3.00e-01 (2.00e-01) = |
| Shifted_Opfunu_Sphere_20D | 1.76e-02 (3.14e-02) | 4.52e+01 (4.06e+01) + | 2.52e-01 (2.88e-01) + | 1.38e+00 (1.87e+00) + | 1.42e-02 (2.22e-02) = | 4.82e-02 (7.59e-02) + |
| Shifted_Opfunu_Zacharov_20D | 8.21e-01 (7.09e-01) | 5.80e-01 (6.15e-01) = | 5.90e-01 (5.73e-01) = | 3.27e-01 (3.69e-01) - | 2.98e-01 (1.99e-01) - | 4.85e-01 (3.85e-01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 6 | 5 |
| ILSM-noUpd | 2 | 9 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1 |
| ILSMGWO | 2.727 |
| ILSM-noUpd | 2.818 |
| ILSM-lin-noMem | 4.273 |
| ILSM-lin | 4.364 |
| GWO | 5.818 |

Friedman chi2 = 44.09, p = 2.22e-08; Iman-Davenport F = 40.42, p = 2.008e-16; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.727 | -2.165 | 0.03037 | 0.1215 | False |
| ILSM-noUpd | 0.09091 | 0.114 | 0.9093 | 0.9093 | False |
| ILSM-lin-noMem | 1.545 | 1.937 | 0.05271 | 0.1215 | False |
| ILSM-lin | 1.636 | 2.051 | 0.04024 | 0.1215 | False |
| GWO | 3.091 | 3.875 | 0.0001068 | 0.0005339 | True |
