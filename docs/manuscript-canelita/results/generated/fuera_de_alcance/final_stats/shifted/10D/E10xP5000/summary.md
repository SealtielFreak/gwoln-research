# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 1.09e-01 (7.18e-02) | 1.58e+00 (5.91e-01) + | 1.13e-01 (8.64e-02) = | 1.74e-01 (2.35e-01) = | 8.76e-02 (5.36e-02) = | 1.13e-01 (9.06e-02) = |
| Shifted_Opfunu_Alpine01_10D | 1.33e-02 (2.69e-02) | 4.49e-02 (7.38e-02) = | 1.89e-02 (7.08e-02) = | 4.52e-02 (2.02e-01) = | 8.59e-03 (3.69e-03) = | 9.56e-03 (1.63e-02) = |
| Shifted_Opfunu_ChungReynolds_10D | 1.09e-03 (4.09e-03) | 2.75e+00 (8.62e+00) + | 1.36e-03 (5.49e-03) = | 4.45e-03 (2.55e-02) = | 3.66e-04 (6.66e-04) = | 1.38e-03 (2.59e-03) = |
| Shifted_Opfunu_Csendes_10D | 5.75e-16 (2.95e-15) | 1.72e-10 (5.01e-10) + | 8.85e-16 (1.09e-14) = | 1.38e-15 (9.53e-15) = | 4.84e-17 (1.25e-16) = | 1.55e-15 (5.57e-15) = |
| Shifted_Opfunu_DixonPrice_10D | 6.72e-01 (4.31e-02) | 8.71e-01 (3.17e-01) + | 6.82e-01 (1.20e-01) = | 6.82e-01 (1.14e-01) = | 6.77e-01 (2.92e-02) = | 6.71e-01 (2.14e-02) = |
| Shifted_Opfunu_Griewank_10D | 2.65e-01 (2.34e-01) | 5.35e-01 (2.52e-01) + | 1.85e-01 (1.83e-01) = | 4.80e-01 (4.57e-01) = | 4.25e-01 (2.61e-01) = | 1.60e-01 (1.71e-01) = |
| Shifted_Opfunu_Rastrigin_10D | 1.10e+01 (8.68e+00) | 1.95e+01 (1.25e+01) = | 1.29e+01 (1.48e+01) = | 9.82e+00 (1.57e+01) = | 1.01e+01 (7.89e+00) = | 9.32e+00 (1.05e+01) = |
| Shifted_Opfunu_Rosenbrock_10D | 2.49e+01 (1.41e+02) | 2.15e+02 (1.72e+02) + | 7.48e+01 (1.34e+02) = | 7.83e+01 (1.91e+02) = | 3.86e+01 (9.88e+01) = | 1.06e+02 (1.63e+02) = |
| Shifted_Opfunu_Salomon_10D | 1.88e-01 (9.97e-02) | 3.10e-01 (1.00e-01) + | 2.00e-01 (9.14e-02) = | 2.00e-01 (9.99e-02) = | 9.99e-02 (3.07e-02) - | 1.81e-01 (9.93e-02) = |
| Shifted_Opfunu_Sphere_10D | 3.16e-02 (3.79e-02) | 1.50e+00 (1.12e+00) + | 4.31e-02 (4.92e-02) = | 4.98e-02 (5.90e-02) = | 1.36e-02 (1.88e-02) = | 3.17e-02 (3.94e-02) = |
| Shifted_Opfunu_Zacharov_10D | 1.28e-02 (1.96e-02) | 8.35e-02 (9.47e-02) + | 1.40e-02 (1.80e-02) = | 1.25e-02 (1.22e-02) = | 6.93e-03 (1.10e-02) = | 1.33e-02 (1.15e-02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 2 | 0 |
| ILSM-lin | 0 | 11 | 0 |
| ILSM-lin-noMem | 0 | 11 | 0 |
| ILSM-noMem | 0 | 10 | 1 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.727 |
| ILSMGWO | 2.455 |
| ILSM-noUpd | 2.818 |
| ILSM-lin | 3.818 |
| ILSM-lin-noMem | 4.273 |
| GWO | 5.909 |

Friedman chi2 = 35.21, p = 1.368e-06; Iman-Davenport F = 17.79, p = 4.283e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.7273 | -0.9117 | 0.3619 | 0.7239 | False |
| ILSM-noUpd | 0.3636 | 0.4558 | 0.6485 | 0.7239 | False |
| ILSM-lin | 1.364 | 1.709 | 0.08738 | 0.2621 | False |
| ILSM-lin-noMem | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| GWO | 3.455 | 4.331 | 1.488e-05 | 7.438e-05 | True |
