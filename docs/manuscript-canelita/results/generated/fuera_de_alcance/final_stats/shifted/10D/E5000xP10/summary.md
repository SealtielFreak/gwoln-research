# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 4.27e+00 (5.66e+00) | 1.81e-02 (9.42e-03) - | 5.56e+00 (6.48e+00) = | 1.11e+01 (7.06e+00) + | 1.04e+01 (5.83e+00) + | 1.19e+01 (5.73e+00) + |
| Shifted_Opfunu_Alpine01_10D | 2.02e-14 (1.09e-13) | 3.05e-02 (1.02e-01) + | 2.35e-14 (1.25e-13) = | 3.46e-01 (5.32e-01) + | 3.44e-01 (5.42e-01) + | 7.81e-05 (1.28e-02) + |
| Shifted_Opfunu_ChungReynolds_10D | 2.46e-52 (8.08e-51) | 1.62e+00 (2.42e+01) + | 1.88e-52 (7.38e-51) = | 5.06e+04 (1.07e+06) + | 2.82e+04 (1.44e+06) + | 1.31e-14 (6.94e-08) + |
| Shifted_Opfunu_Csendes_10D | 1.14e-07 (1.43e-07) | 3.83e-10 (2.69e-09) - | 3.82e-08 (4.30e-07) = | 2.01e-04 (7.07e-04) + | 9.46e-05 (4.52e-04) + | 6.19e-07 (8.14e-07) + |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (6.67e-01) | 1.48e+00 (3.03e+00) + | 6.67e-01 (6.67e-01) = | 1.24e+02 (4.37e+02) + | 1.55e+02 (3.66e+02) + | 6.94e-01 (1.07e+00) + |
| Shifted_Opfunu_Griewank_10D | 1.19e-01 (1.32e-01) | 2.79e-01 (3.93e-01) + | 8.98e-02 (1.42e-01) = | 7.06e-01 (6.56e-01) + | 6.98e-01 (5.52e-01) + | 3.31e-01 (2.82e-01) + |
| Shifted_Opfunu_Rastrigin_10D | 1.64e+01 (1.22e+01) | 1.31e+01 (1.01e+01) = | 1.74e+01 (1.29e+01) = | 1.66e+01 (7.98e+00) = | 2.09e+01 (1.17e+01) = | 2.24e+01 (1.73e+01) = |
| Shifted_Opfunu_Rosenbrock_10D | 3.92e+00 (4.56e+00) | 1.05e+02 (1.00e+02) + | 2.73e+00 (3.08e+00) = | 1.14e+05 (4.84e+05) + | 3.87e+04 (3.54e+05) + | 3.38e+02 (1.74e+03) + |
| Shifted_Opfunu_Salomon_10D | 1.45e+00 (1.67e+00) | 3.00e-01 (4.75e-01) - | 1.65e+00 (1.20e+00) = | 2.10e+00 (3.25e+00) = | 2.00e+00 (1.75e+00) = | 2.85e+00 (2.02e+00) + |
| Shifted_Opfunu_Sphere_10D | 6.31e-26 (2.07e-24) | 9.14e-04 (8.39e-04) + | 3.29e-26 (4.10e-25) = | 1.80e+02 (5.22e+02) + | 1.77e+02 (6.29e+02) + | 8.69e-09 (6.50e-06) + |
| Shifted_Opfunu_Zacharov_10D | 2.04e-24 (5.91e-23) | 4.49e-02 (1.05e-01) + | 4.35e-23 (2.01e-21) = | 3.22e+01 (4.00e+01) + | 3.18e+01 (4.28e+01) + | 6.37e-01 (2.14e+00) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 0 | 11 | 0 |
| ILSM-lin-noMem | 9 | 2 | 0 |
| ILSM-noMem | 9 | 2 | 0 |
| ILSM-noUpd | 10 | 1 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-lin | 1.909 |
| ILSMGWO | 1.909 |
| GWO | 2.636 |
| ILSM-noUpd | 4.182 |
| ILSM-noMem | 4.909 |
| ILSM-lin-noMem | 5.455 |

Friedman chi2 = 37.96, p = 3.842e-07; Iman-Davenport F = 22.28, p = 1.126e-11; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0 | 0 | 1 | 1 | False |
| GWO | 0.7273 | 0.9117 | 0.3619 | 0.7239 | False |
| ILSM-noUpd | 2.273 | 2.849 | 0.004385 | 0.01316 | True |
| ILSM-noMem | 3 | 3.761 | 0.0001694 | 0.0006778 | True |
| ILSM-lin-noMem | 3.545 | 4.444 | 8.811e-06 | 4.406e-05 | True |
