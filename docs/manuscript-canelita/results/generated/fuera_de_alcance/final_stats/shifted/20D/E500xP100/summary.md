# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 2.17e+00 (1.19e+00) | 2.48e+00 (2.34e+00) = | 2.24e+00 (1.19e+00) = | 1.16e+00 (1.97e+00) = | 8.44e-15 (1.16e+00) - | 2.87e+00 (1.06e+00) + |
| Shifted_Opfunu_Alpine01_20D | 1.15e-14 (2.24e-14) | 3.07e-01 (5.42e-01) + | 2.31e-14 (8.13e-14) = | 5.87e-04 (4.38e-03) + | 6.08e-15 (1.72e-13) = | 1.98e-10 (4.30e-06) + |
| Shifted_Opfunu_ChungReynolds_20D | 3.19e-55 (2.58e-54) | 5.82e+03 (2.59e+04) + | 3.69e-54 (3.21e-53) + | 5.25e-13 (3.44e-11) + | 4.08e-56 (8.22e-56) - | 3.17e-53 (1.84e-51) + |
| Shifted_Opfunu_Csendes_20D | 3.57e-10 (1.32e-08) | 7.80e-08 (2.61e-06) + | 1.62e-10 (1.55e-09) = | 4.56e-15 (2.73e-12) = | 4.11e-83 (1.06e-79) - | 3.69e-08 (1.20e-07) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (1.11e-16) | 3.66e+01 (4.00e+01) + | 6.67e-01 (1.11e-16) = | 9.47e-01 (5.09e-01) + | 6.67e-01 (1.11e-16) = | 6.67e-01 (3.66e-15) + |
| Shifted_Opfunu_Griewank_20D | 2.09e-02 (2.39e-02) | 3.51e-01 (5.15e-01) + | 2.71e-02 (3.55e-02) = | 1.11e-02 (1.72e-02) = | 9.86e-03 (1.66e-02) = | 3.08e-02 (3.85e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 3.78e+01 (1.74e+01) | 3.31e+01 (6.07e+01) = | 3.38e+01 (1.64e+01) = | 2.84e+01 (1.10e+01) - | 2.64e+01 (1.00e+01) - | 3.86e+01 (2.54e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.23e+01 (1.12e+01) | 2.16e+03 (2.80e+03) + | 1.69e+01 (5.74e+01) = | 7.16e+01 (6.26e+01) + | 1.40e+01 (4.54e+01) = | 1.40e+01 (2.90e+01) = |
| Shifted_Opfunu_Salomon_20D | 4.00e-01 (1.00e-01) | 9.50e-01 (6.59e-01) + | 4.50e-01 (2.00e-01) = | 4.00e-01 (1.00e-01) = | 3.00e-01 (1.00e-01) = | 7.50e-01 (5.75e-01) + |
| Shifted_Opfunu_Sphere_20D | 5.93e-28 (6.97e-28) | 3.88e+01 (4.42e+01) + | 1.12e-27 (3.22e-27) = | 1.02e-06 (1.28e-05) + | 3.47e-28 (3.38e-28) - | 5.74e-27 (9.60e-26) + |
| Shifted_Opfunu_Zacharov_20D | 6.64e-07 (4.92e-06) | 2.09e+00 (3.06e+00) + | 1.06e-02 (8.48e-02) + | 3.77e-02 (1.22e-01) + | 8.28e-11 (4.64e-10) - | 4.67e-04 (3.81e-03) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 2 | 0 |
| ILSM-lin | 2 | 9 | 0 |
| ILSM-lin-noMem | 6 | 4 | 1 |
| ILSM-noMem | 0 | 5 | 6 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.182 |
| ILSMGWO | 2.636 |
| ILSM-lin | 3.5 |
| ILSM-lin-noMem | 3.682 |
| ILSM-noUpd | 4.364 |
| GWO | 5.636 |

Friedman chi2 = 36.21, p = 8.606e-07; Iman-Davenport F = 19.28, p = 1.209e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.455 | -1.823 | 0.06825 | 0.2047 | False |
| ILSM-lin | 0.8636 | 1.083 | 0.279 | 0.38 | False |
| ILSM-lin-noMem | 1.045 | 1.311 | 0.19 | 0.38 | False |
| ILSM-noUpd | 1.727 | 2.165 | 0.03037 | 0.1215 | False |
| GWO | 3 | 3.761 | 0.0001694 | 0.0008472 | True |
