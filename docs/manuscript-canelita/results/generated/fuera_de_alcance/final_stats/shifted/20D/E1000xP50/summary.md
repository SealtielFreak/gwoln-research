# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_20D | 2.52e+00 (1.90e+00) | 3.65e+00 (2.15e+00) = | 3.08e+00 (3.29e+00) = | 2.45e+00 (1.60e+00) = | 1.65e+00 (2.16e+00) = | 4.94e+00 (4.10e+00) + |
| Shifted_Opfunu_Alpine01_20D | 2.26e-14 (3.50e-14) | 2.13e-01 (3.99e-01) + | 8.43e-14 (9.91e-13) = | 4.22e-03 (4.53e-01) + | 1.85e-09 (5.98e-01) + | 1.74e-10 (1.71e-08) + |
| Shifted_Opfunu_ChungReynolds_20D | 5.43e-54 (3.56e-53) | 5.98e+03 (3.13e+04) + | 3.89e-54 (1.06e-52) = | 4.18e-08 (6.71e-07) + | 3.78e-54 (1.52e-52) = | 8.32e-51 (7.12e-47) + |
| Shifted_Opfunu_Csendes_20D | 1.20e-08 (1.14e-07) | 7.68e-08 (5.69e-07) = | 4.01e-08 (1.35e-07) = | 2.02e-08 (1.19e-07) = | 8.48e-09 (7.34e-08) = | 4.63e-07 (4.77e-07) + |
| Shifted_Opfunu_DixonPrice_20D | 6.67e-01 (2.22e-16) | 3.07e+01 (3.36e+01) + | 6.67e-01 (3.33e-16) = | 2.25e+00 (2.08e+00) + | 6.67e-01 (9.22e-10) = | 6.67e-01 (2.71e-14) + |
| Shifted_Opfunu_Griewank_20D | 1.48e-02 (2.82e-02) | 3.70e-01 (5.35e-01) + | 2.09e-02 (3.63e-02) = | 1.85e-02 (2.85e-02) = | 1.72e-02 (3.44e-02) = | 3.93e-02 (5.88e-02) = |
| Shifted_Opfunu_Rastrigin_20D | 4.28e+01 (1.60e+01) | 3.86e+01 (3.84e+01) = | 4.43e+01 (1.86e+01) = | 3.81e+01 (1.62e+01) = | 3.09e+01 (1.12e+01) = | 4.43e+01 (1.67e+01) = |
| Shifted_Opfunu_Rosenbrock_20D | 1.06e+01 (1.01e+01) | 2.10e+03 (2.50e+03) + | 1.45e+01 (5.89e+01) = | 8.59e+01 (9.87e+01) + | 1.56e+01 (5.71e+01) = | 1.55e+01 (6.45e+01) = |
| Shifted_Opfunu_Salomon_20D | 6.00e-01 (5.75e-01) | 9.00e-01 (5.75e-01) = | 7.00e-01 (5.50e-01) = | 6.00e-01 (3.00e-01) = | 4.00e-01 (2.75e-01) = | 1.50e+00 (1.15e+00) + |
| Shifted_Opfunu_Sphere_20D | 3.45e-27 (7.63e-27) | 2.86e+01 (7.05e+01) + | 2.32e-27 (6.35e-27) = | 9.59e-05 (1.26e-03) + | 1.02e-27 (1.39e-27) = | 2.76e-25 (2.56e-24) + |
| Shifted_Opfunu_Zacharov_20D | 6.66e-07 (2.44e-04) | 2.38e+00 (4.33e+00) + | 2.23e-02 (1.17e-01) + | 9.14e-02 (2.24e-01) + | 7.44e-15 (1.76e-13) - | 7.27e-02 (1.62e-01) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 4 | 0 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 6 | 5 | 0 |
| ILSM-noMem | 1 | 9 | 1 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.727 |
| ILSMGWO | 2.227 |
| ILSM-lin | 3.091 |
| ILSM-lin-noMem | 3.864 |
| ILSM-noUpd | 4.636 |
| GWO | 5.455 |

Friedman chi2 = 32.39, p = 4.962e-06; Iman-Davenport F = 14.33, p = 1.056e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5 | -0.6268 | 0.5308 | 0.5579 | False |
| ILSM-lin | 0.8636 | 1.083 | 0.279 | 0.5579 | False |
| ILSM-lin-noMem | 1.636 | 2.051 | 0.04024 | 0.1207 | False |
| ILSM-noUpd | 2.409 | 3.02 | 0.002528 | 0.01011 | True |
| GWO | 3.227 | 4.046 | 5.219e-05 | 0.0002609 | True |
