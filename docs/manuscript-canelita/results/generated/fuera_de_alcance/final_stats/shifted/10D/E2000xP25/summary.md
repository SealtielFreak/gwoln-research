# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 1.40e+00 (2.01e+00) | 1.78e-02 (9.19e-03) = | 1.65e+00 (2.75e+00) = | 1.65e+00 (8.58e-01) = | 1.65e+00 (8.58e-01) = | 3.65e+00 (2.95e+00) + |
| Shifted_Opfunu_Alpine01_10D | 3.35e-15 (1.02e-14) | 2.38e-02 (4.84e-02) + | 2.99e-15 (8.45e-15) = | 2.53e-07 (1.83e-05) + | 5.52e-15 (7.43e-13) = | 7.05e-14 (6.98e-13) = |
| Shifted_Opfunu_ChungReynolds_10D | 5.49e-56 (9.55e-56) | 1.86e+00 (3.34e+01) + | 8.10e-56 (7.09e-55) = | 5.51e-29 (1.11e-23) + | 5.81e-56 (3.08e-54) = | 9.11e-54 (8.63e-53) + |
| Shifted_Opfunu_Csendes_10D | 4.61e-15 (7.44e-11) | 6.10e-10 (2.73e-09) + | 1.52e-83 (1.41e-11) = | 1.39e-11 (2.98e-08) = | 2.71e-16 (1.71e-10) = | 1.73e-09 (3.56e-08) + |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (6.67e-01) | 1.04e+00 (1.34e+00) + | 6.67e-01 (6.67e-01) = | 6.67e-01 (1.27e-01) + | 6.67e-01 (2.22e-16) + | 3.33e-01 (6.67e-01) = |
| Shifted_Opfunu_Griewank_10D | 8.61e-02 (1.09e-01) | 2.48e-01 (4.26e-01) + | 9.22e-02 (5.66e-02) = | 6.40e-02 (4.86e-02) = | 5.41e-02 (3.20e-02) = | 1.03e-01 (9.65e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 1.09e+01 (5.96e+00) | 1.12e+01 (9.91e+00) = | 1.29e+01 (8.47e+00) = | 1.29e+01 (7.96e+00) = | 1.35e+01 (8.71e+00) = | 1.55e+01 (1.09e+01) = |
| Shifted_Opfunu_Rosenbrock_10D | 1.90e-01 (4.19e+00) | 9.92e+01 (1.70e+02) + | 2.97e+00 (8.59e+00) = | 6.05e+01 (1.30e+02) + | 7.95e+00 (7.01e+01) + | 4.29e+00 (5.78e+00) = |
| Shifted_Opfunu_Salomon_10D | 4.00e-01 (4.00e-01) | 3.00e-01 (4.00e-01) = | 3.50e-01 (3.75e-01) = | 3.00e-01 (2.00e-01) = | 2.00e-01 (1.75e-01) = | 6.00e-01 (5.75e-01) = |
| Shifted_Opfunu_Sphere_10D | 2.52e-28 (3.63e-28) | 1.13e-03 (1.41e-03) + | 2.59e-28 (5.81e-28) = | 3.84e-14 (5.24e-10) + | 2.52e-28 (6.69e-28) = | 1.44e-27 (5.39e-27) + |
| Shifted_Opfunu_Zacharov_10D | 2.79e-28 (9.16e-28) | 5.40e-02 (8.13e-02) + | 1.00e-27 (2.20e-27) = | 1.17e-02 (1.34e-01) + | 2.12e-08 (4.12e-06) + | 6.83e-18 (2.99e-12) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 3 | 0 |
| ILSM-lin | 0 | 11 | 0 |
| ILSM-lin-noMem | 6 | 5 | 0 |
| ILSM-noMem | 3 | 8 | 0 |
| ILSM-noUpd | 5 | 6 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.045 |
| ILSM-lin | 2.773 |
| ILSM-noMem | 2.818 |
| ILSM-lin-noMem | 4.182 |
| ILSM-noUpd | 4.364 |
| GWO | 4.818 |

Friedman chi2 = 19.14, p = 0.001811; Iman-Davenport F = 5.337, p = 0.0005248; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.7273 | 0.9117 | 0.3619 | 0.6654 | False |
| ILSM-noMem | 0.7727 | 0.9687 | 0.3327 | 0.6654 | False |
| ILSM-lin-noMem | 2.136 | 2.678 | 0.007405 | 0.02221 | True |
| ILSM-noUpd | 2.318 | 2.906 | 0.003661 | 0.01464 | True |
| GWO | 2.773 | 3.476 | 0.0005093 | 0.002547 | True |
