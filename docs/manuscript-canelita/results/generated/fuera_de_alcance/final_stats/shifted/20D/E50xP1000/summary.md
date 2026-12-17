# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 1.61e-03 (1.15e+00) | 2.31e+00 (1.09e+00) + | 1.16e+00 (1.32e+00) + | 1.72e-01 (1.09e+00) + | 4.22e-04 (3.85e-04) - | 1.42e+00 (1.54e+00) + |
| Shifted_Opfunu_Alpine01_20D | 2.19e-04 (5.45e-04) | 3.74e-01 (5.54e-01) + | 2.69e-03 (5.95e-03) + | 1.78e-02 (2.19e-02) + | 4.25e-04 (5.68e-04) = | 1.06e-03 (1.99e-03) + |
| Shifted_Opfunu_ChungReynolds_20D | 5.23e-12 (1.39e-11) | 2.54e+03 (5.77e+03) + | 4.35e-09 (2.90e-08) + | 2.68e-03 (1.64e-02) + | 1.22e-12 (4.95e-12) = | 1.81e-10 (1.49e-09) + |
| Shifted_Opfunu_Csendes_20D | 2.95e-19 (2.31e-18) | 3.73e-08 (1.47e-07) + | 1.00e-15 (2.26e-14) + | 2.02e-12 (1.34e-11) + | 1.24e-22 (5.32e-22) - | 2.76e-18 (1.27e-17) = |
| Shifted_Opfunu_DixonPrice_20D | 6.70e-01 (2.23e-01) | 2.84e+01 (2.51e+01) + | 8.84e-01 (5.11e-01) = | 1.69e+00 (1.55e+00) + | 6.67e-01 (9.88e-02) = | 8.44e-01 (4.10e-01) = |
| Shifted_Opfunu_Griewank_20D | 9.86e-03 (1.97e-02) | 4.38e-01 (3.01e-01) + | 1.23e-02 (1.23e-02) = | 1.47e-02 (1.70e-02) = | 1.10e-02 (1.41e-02) = | 1.11e-02 (1.91e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 2.39e+01 (7.99e+00) | 3.42e+01 (6.21e+01) + | 2.39e+01 (1.19e+01) = | 2.33e+01 (7.89e+00) = | 2.00e+01 (9.30e+00) = | 2.49e+01 (1.24e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.95e+01 (5.74e+01) | 1.15e+03 (1.18e+03) + | 7.06e+01 (7.78e+01) = | 1.09e+02 (8.03e+01) + | 1.91e+01 (5.95e+01) = | 7.23e+01 (1.00e+02) = |
| Shifted_Opfunu_Salomon_20D | 3.00e-01 (1.00e-01) | 7.00e-01 (3.00e-01) + | 3.00e-01 (4.18e-10) = | 3.00e-01 (7.50e-02) = | 2.00e-01 (2.65e-08) - | 3.00e-01 (1.00e-01) = |
| Shifted_Opfunu_Sphere_20D | 1.16e-06 (1.12e-06) | 4.66e+01 (4.53e+01) + | 1.02e-04 (1.81e-04) + | 4.96e-02 (1.28e-01) + | 6.08e-07 (1.06e-06) = | 1.34e-05 (2.37e-05) + |
| Shifted_Opfunu_Zacharov_20D | 5.21e-01 (6.58e-01) | 6.47e-01 (4.72e-01) = | 1.04e-01 (1.31e-01) - | 1.08e-01 (6.07e-02) - | 6.30e-02 (3.87e-02) - | 3.49e-02 (3.99e-02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 1 | 0 |
| ILSM-lin | 5 | 5 | 1 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 7 | 4 |
| ILSM-noUpd | 4 | 6 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.273 |
| ILSMGWO | 2.455 |
| ILSM-noUpd | 3.364 |
| ILSM-lin | 3.727 |
| ILSM-lin-noMem | 4.182 |
| GWO | 6 |

Friedman chi2 = 40.35, p = 1.269e-07; Iman-Davenport F = 27.54, p = 2.81e-13; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.182 | -1.481 | 0.1385 | 0.3318 | False |
| ILSM-noUpd | 0.9091 | 1.14 | 0.2545 | 0.3318 | False |
| ILSM-lin | 1.273 | 1.595 | 0.1106 | 0.3318 | False |
| ILSM-lin-noMem | 1.727 | 2.165 | 0.03037 | 0.1215 | False |
| GWO | 3.545 | 4.444 | 8.811e-06 | 4.406e-05 | True |
