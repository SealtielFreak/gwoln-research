# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 6.22e-15 (1.16e+00) | 2.26e-02 (1.12e-02) = | 9.55e-15 (1.16e+00) = | 2.51e-14 (8.66e-01) = | 6.22e-15 (1.16e+00) = | 1.83e+00 (1.30e+00) + |
| Shifted_Opfunu_Alpine01_10D | 2.12e-15 (3.55e-15) | 3.51e-02 (3.85e-02) + | 1.54e-15 (3.35e-15) = | 7.60e-15 (1.36e-10) = | 3.74e-16 (1.04e-15) = | 1.80e-15 (4.57e-15) = |
| Shifted_Opfunu_ChungReynolds_10D | 2.55e-57 (3.82e-56) | 3.34e+00 (4.15e+01) + | 3.27e-57 (3.82e-56) = | 2.55e-56 (1.68e-55) = | 2.55e-57 (0.00e+00) - | 1.15e-56 (2.12e-55) = |
| Shifted_Opfunu_Csendes_10D | 1.30e-95 (1.21e-93) | 5.06e-11 (4.18e-10) + | 9.20e-96 (1.35e-94) = | 1.67e-47 (9.60e-44) + | 7.82e-96 (4.77e-96) - | 5.98e-90 (7.57e-16) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (1.17e-11) | 7.94e-01 (9.12e-01) + | 6.67e-01 (3.68e-10) = | 6.67e-01 (8.78e-14) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (5.00e-01) = |
| Shifted_Opfunu_Griewank_10D | 7.13e-02 (5.22e-02) | 4.13e-01 (4.12e-01) + | 6.89e-02 (6.04e-02) = | 7.13e-02 (6.15e-02) = | 4.06e-02 (5.05e-02) = | 7.50e-02 (7.18e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 9.95e+00 (5.72e+00) | 1.10e+01 (8.54e+00) = | 1.09e+01 (8.21e+00) = | 8.46e+00 (6.58e+00) = | 8.52e+00 (3.47e+00) = | 1.04e+01 (8.46e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 3.79e-01 (3.82e+00) | 1.12e+02 (1.27e+02) + | 1.75e+00 (1.52e+00) = | 7.06e+00 (3.29e+00) + | 4.56e+00 (3.28e+00) + | 2.27e+00 (1.17e+00) = |
| Shifted_Opfunu_Salomon_10D | 2.00e-01 (1.75e-01) | 2.60e-01 (1.00e-01) = | 2.00e-01 (4.64e-10) = | 2.00e-01 (1.00e-01) = | 9.99e-02 (1.00e-01) = | 2.00e-01 (1.75e-01) = |
| Shifted_Opfunu_Sphere_10D | 1.01e-28 (3.79e-29) | 2.36e-03 (1.36e-03) + | 1.01e-28 (0.00e+00) = | 5.81e-28 (3.59e-26) + | 1.01e-28 (0.00e+00) = | 3.03e-28 (4.04e-28) + |
| Shifted_Opfunu_Zacharov_10D | 1.77e-29 (3.09e-29) | 6.25e-02 (1.07e-01) + | 6.18e-29 (3.45e-28) = | 5.78e-10 (4.37e-08) + | 5.15e-30 (5.23e-30) - | 2.66e-28 (3.17e-27) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 3 | 0 |
| ILSM-lin | 0 | 11 | 0 |
| ILSM-lin-noMem | 4 | 7 | 0 |
| ILSM-noMem | 1 | 7 | 3 |
| ILSM-noUpd | 3 | 8 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.727 |
| ILSM-lin | 2.682 |
| ILSMGWO | 2.727 |
| ILSM-lin-noMem | 3.955 |
| ILSM-noUpd | 4 |
| GWO | 5.909 |

Friedman chi2 = 36.06, p = 9.233e-07; Iman-Davenport F = 19.04, p = 1.471e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.4424 | False |
| ILSM-lin | -0.04545 | -0.05698 | 0.9546 | 0.9546 | False |
| ILSM-lin-noMem | 1.227 | 1.538 | 0.1239 | 0.4424 | False |
| ILSM-noUpd | 1.273 | 1.595 | 0.1106 | 0.4424 | False |
| GWO | 3.182 | 3.989 | 6.646e-05 | 0.0003323 | True |
