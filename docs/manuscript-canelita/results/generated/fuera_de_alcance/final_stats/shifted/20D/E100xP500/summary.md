# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 4.61e-06 (1.36e+00) | 2.12e+00 (1.53e+00) + | 1.29e+00 (2.01e+00) + | 2.34e-02 (1.14e+00) = | 1.41e-07 (1.85e-07) - | 1.42e+00 (1.79e+00) + |
| Shifted_Opfunu_Alpine01_20D | 2.79e-07 (9.12e-07) | 2.64e-01 (4.46e-01) + | 2.27e-05 (1.48e-04) + | 2.90e-03 (5.00e-03) + | 2.47e-07 (4.48e-01) = | 1.03e-05 (1.85e-04) + |
| Shifted_Opfunu_ChungReynolds_20D | 5.33e-26 (2.60e-25) | 2.25e+03 (3.32e+03) + | 2.46e-20 (2.67e-19) + | 5.40e-07 (1.45e-06) + | 1.97e-27 (1.23e-26) - | 1.79e-22 (3.60e-21) + |
| Shifted_Opfunu_Csendes_20D | 2.01e-29 (4.79e-28) | 2.98e-08 (1.58e-07) + | 3.27e-21 (1.87e-19) + | 2.39e-14 (1.53e-13) + | 5.55e-36 (3.44e-34) - | 4.36e-24 (1.25e-22) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (1.60e-04) | 4.20e+01 (4.34e+01) + | 6.67e-01 (1.60e-01) = | 9.48e-01 (4.72e-01) + | 6.67e-01 (5.25e-09) = | 6.67e-01 (3.83e-03) = |
| Shifted_Opfunu_Griewank_20D | 9.86e-03 (2.34e-02) | 2.97e-01 (3.51e-01) + | 1.11e-02 (1.91e-02) = | 9.89e-03 (1.47e-02) = | 1.23e-02 (1.90e-02) = | 1.11e-02 (1.72e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 2.42e+01 (8.29e+00) | 2.74e+01 (2.01e+01) = | 2.34e+01 (1.04e+01) = | 2.40e+01 (9.53e+00) = | 1.99e+01 (6.00e+00) = | 2.64e+01 (9.52e+00) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.63e+01 (5.61e+01) | 1.82e+03 (1.92e+03) + | 1.66e+01 (5.43e+01) = | 8.73e+01 (8.64e+01) + | 1.60e+01 (4.91e+00) = | 1.61e+01 (4.48e+01) = |
| Shifted_Opfunu_Salomon_20D | 3.00e-01 (9.42e-02) | 7.50e-01 (5.00e-01) + | 3.00e-01 (7.50e-02) = | 2.50e-01 (1.00e-01) - | 2.00e-01 (1.78e-09) - | 3.00e-01 (1.00e-01) = |
| Shifted_Opfunu_Sphere_20D | 1.32e-13 (2.21e-13) | 2.75e+01 (6.02e+01) + | 5.79e-10 (1.84e-09) + | 4.57e-04 (1.16e-03) + | 6.18e-14 (9.46e-14) = | 1.45e-11 (4.29e-11) + |
| Shifted_Opfunu_Zacharov_20D | 1.71e-02 (2.32e-02) | 8.37e-01 (1.77e+00) + | 3.60e-02 (3.58e-02) = | 3.58e-02 (4.54e-02) = | 2.05e-03 (3.16e-03) - | 1.58e-03 (2.73e-03) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 6 | 4 | 1 |
| ILSM-noMem | 0 | 6 | 5 |
| ILSM-noUpd | 5 | 5 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.455 |
| ILSMGWO | 2.455 |
| ILSM-noUpd | 3.273 |
| ILSM-lin | 3.818 |
| ILSM-lin-noMem | 4 |
| GWO | 6 |

Friedman chi2 = 37.49, p = 4.769e-07; Iman-Davenport F = 21.42, p = 2.177e-11; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 0.8182 | 1.026 | 0.3051 | 0.42 | False |
| ILSM-lin | 1.364 | 1.709 | 0.08738 | 0.2621 | False |
| ILSM-lin-noMem | 1.545 | 1.937 | 0.05271 | 0.2108 | False |
| GWO | 3.545 | 4.444 | 8.811e-06 | 4.406e-05 | True |
