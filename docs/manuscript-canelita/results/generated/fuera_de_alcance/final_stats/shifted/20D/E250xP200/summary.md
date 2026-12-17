# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 1.53e+00 (1.84e+00) | 2.87e+00 (2.24e+00) + | 1.65e+00 (1.99e+00) = | 2.57e-03 (1.15e+00) = | 1.07e-14 (8.33e-15) - | 2.45e+00 (1.53e+00) + |
| Shifted_Opfunu_Alpine01_20D | 1.82e-14 (1.64e-13) | 3.88e-01 (4.17e-01) + | 2.35e-10 (3.15e-08) + | 3.68e-04 (1.36e-03) + | 4.75e-15 (8.45e-15) - | 7.44e-08 (2.99e-07) + |
| Shifted_Opfunu_ChungReynolds_20D | 2.06e-55 (2.59e-54) | 3.90e+03 (1.28e+04) + | 6.61e-43 (1.12e-40) + | 1.96e-12 (4.46e-11) + | 6.37e-56 (3.46e-55) = | 1.22e-44 (4.23e-42) + |
| Shifted_Opfunu_Csendes_20D | 9.06e-51 (2.78e-48) | 5.27e-08 (2.55e-06) + | 3.74e-33 (1.42e-12) + | 2.01e-16 (9.62e-15) + | 2.19e-64 (2.82e-63) - | 1.12e-24 (2.05e-09) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (7.77e-16) | 3.45e+01 (4.13e+01) + | 6.67e-01 (9.49e-11) + | 8.72e-01 (9.21e-01) + | 6.67e-01 (1.11e-16) - | 6.67e-01 (6.46e-12) = |
| Shifted_Opfunu_Griewank_20D | 8.63e-03 (2.09e-02) | 2.93e-01 (4.42e-01) + | 1.97e-02 (2.82e-02) = | 1.01e-02 (1.72e-02) = | 1.72e-02 (1.91e-02) = | 8.63e-03 (2.09e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 3.18e+01 (1.76e+01) | 3.24e+01 (3.15e+01) = | 3.43e+01 (1.54e+01) = | 2.62e+01 (7.65e+00) = | 2.52e+01 (9.38e+00) = | 3.28e+01 (1.19e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.31e+01 (9.56e+00) | 1.63e+03 (2.17e+03) + | 1.77e+01 (6.17e+01) = | 5.62e+01 (6.39e+01) + | 1.45e+01 (5.28e+00) = | 1.39e+01 (7.09e+00) = |
| Shifted_Opfunu_Salomon_20D | 3.00e-01 (1.00e-01) | 8.00e-01 (7.50e-01) + | 3.50e-01 (1.00e-01) = | 3.00e-01 (1.00e-01) - | 2.00e-01 (2.17e-08) - | 4.50e-01 (2.50e-01) = |
| Shifted_Opfunu_Sphere_20D | 6.94e-28 (1.56e-27) | 2.77e+01 (5.93e+01) + | 4.27e-22 (1.17e-20) + | 2.42e-06 (2.11e-05) + | 3.66e-28 (1.51e-28) - | 1.88e-23 (6.34e-22) + |
| Shifted_Opfunu_Zacharov_20D | 5.93e-05 (3.50e-04) | 2.24e+00 (1.98e+00) + | 1.57e-02 (7.07e-02) + | 2.33e-02 (3.74e-02) + | 7.77e-07 (2.22e-06) - | 1.88e-04 (1.19e-03) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 4 | 7 |
| ILSM-noUpd | 5 | 6 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSMGWO | 2.091 |
| ILSM-noUpd | 3.545 |
| ILSM-lin-noMem | 4 |
| ILSM-lin | 4.091 |
| GWO | 5.818 |

Friedman chi2 = 38.17, p = 3.49e-07; Iman-Davenport F = 22.68, p = 8.352e-12; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.6364 | -0.7977 | 0.425 | 0.425 | False |
| ILSM-noUpd | 1.455 | 1.823 | 0.06825 | 0.1365 | False |
| ILSM-lin-noMem | 1.909 | 2.393 | 0.0167 | 0.05011 | False |
| ILSM-lin | 2 | 2.507 | 0.01217 | 0.04869 | True |
| GWO | 3.727 | 4.672 | 2.977e-06 | 1.489e-05 | True |
