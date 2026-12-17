# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 1.29e+00 (1.97e+00) | 1.98e+00 (2.38e+00) + | 1.16e+00 (2.13e+00) = | 7.17e-03 (8.70e-01) = | 2.56e-13 (4.95e-13) - | 2.09e+00 (1.02e+00) + |
| Shifted_Opfunu_Alpine01_20D | 7.57e-13 (9.17e-12) | 3.40e-01 (4.05e-01) + | 8.90e-09 (3.18e-08) + | 5.47e-04 (2.09e-03) + | 2.26e-13 (1.23e-12) = | 2.11e-08 (1.50e-06) + |
| Shifted_Opfunu_ChungReynolds_20D | 3.09e-48 (3.09e-47) | 4.59e+03 (9.67e+03) + | 3.59e-36 (1.06e-34) + | 6.08e-10 (7.08e-09) + | 4.97e-50 (1.05e-48) = | 1.09e-39 (5.09e-38) + |
| Shifted_Opfunu_Csendes_20D | 9.74e-45 (5.26e-41) | 1.15e-07 (2.58e-06) + | 5.57e-30 (2.98e-14) + | 2.53e-16 (3.87e-15) + | 1.37e-55 (7.06e-54) - | 1.85e-28 (5.29e-15) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (8.22e-15) | 3.10e+01 (2.45e+01) + | 6.67e-01 (2.37e-09) = | 7.77e-01 (3.33e-01) + | 6.67e-01 (4.44e-16) = | 6.67e-01 (1.82e-09) + |
| Shifted_Opfunu_Griewank_20D | 1.60e-02 (3.01e-02) | 3.09e-01 (5.32e-01) + | 1.23e-02 (2.21e-02) = | 1.13e-02 (1.41e-02) = | 1.23e-02 (1.48e-02) = | 1.11e-02 (2.40e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 2.79e+01 (1.14e+01) | 3.84e+01 (7.28e+01) = | 3.28e+01 (1.27e+01) = | 2.64e+01 (1.30e+01) = | 2.31e+01 (9.46e+00) = | 3.78e+01 (2.41e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.64e+01 (5.75e+01) | 1.40e+03 (1.80e+03) + | 1.60e+01 (5.40e+01) = | 7.16e+01 (7.08e+01) + | 1.49e+01 (5.87e+01) = | 1.66e+01 (5.75e+01) = |
| Shifted_Opfunu_Salomon_20D | 3.00e-01 (1.50e-01) | 8.00e-01 (7.00e-01) + | 4.00e-01 (1.75e-01) = | 3.00e-01 (1.07e-01) = | 2.00e-01 (1.00e-01) - | 4.00e-01 (1.75e-01) + |
| Shifted_Opfunu_Sphere_20D | 5.67e-25 (1.52e-24) | 2.10e+01 (4.50e+01) + | 1.64e-18 (7.18e-18) + | 5.79e-06 (2.87e-05) + | 3.16e-25 (1.72e-24) = | 2.28e-20 (1.30e-19) + |
| Shifted_Opfunu_Zacharov_20D | 2.26e-04 (6.09e-04) | 1.80e+00 (2.89e+00) + | 2.03e-02 (5.76e-02) + | 2.24e-02 (1.27e-02) + | 1.11e-05 (2.06e-05) - | 9.25e-05 (6.76e-04) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 7 | 4 | 0 |
| ILSM-noMem | 0 | 7 | 4 |
| ILSM-noUpd | 7 | 4 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.182 |
| ILSMGWO | 2.818 |
| ILSM-lin | 3.455 |
| ILSM-noUpd | 3.727 |
| ILSM-lin-noMem | 3.909 |
| GWO | 5.909 |

Friedman chi2 = 37.29, p = 5.249e-07; Iman-Davenport F = 21.05, p = 2.902e-11; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.636 | -2.051 | 0.04024 | 0.161 | False |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.5144 | False |
| ILSM-noUpd | 0.9091 | 1.14 | 0.2545 | 0.5144 | False |
| ILSM-lin-noMem | 1.091 | 1.368 | 0.1715 | 0.5144 | False |
| GWO | 3.091 | 3.875 | 0.0001068 | 0.0005339 | True |
