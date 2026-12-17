# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 1.56e+01 (2.59e+00) | 1.38e+01 (2.21e+00) - | 1.64e+01 (2.10e+00) = | 1.50e+01 (1.81e+00) = | 1.33e+01 (2.33e+00) - | 1.55e+01 (2.48e+00) = |
| Shifted_Opfunu_Alpine01_50D | 2.79e+01 (8.54e+00) | 2.97e+01 (6.94e+00) = | 2.84e+01 (5.34e+00) = | 3.31e+01 (8.90e+00) + | 3.06e+01 (5.48e+00) = | 3.07e+01 (1.32e+01) = |
| Shifted_Opfunu_ChungReynolds_50D | 3.80e+07 (2.04e+07) | 2.58e+07 (2.70e+07) = | 7.19e+07 (3.84e+07) + | 4.65e+07 (4.08e+07) = | 1.87e+07 (1.38e+07) - | 4.63e+07 (2.57e+07) = |
| Shifted_Opfunu_Csendes_50D | 1.80e-02 (1.36e-02) | 9.19e-03 (1.13e-02) - | 2.87e-02 (2.38e-02) + | 1.13e-02 (1.31e-02) = | 3.86e-03 (5.04e-03) - | 2.29e-02 (1.58e-02) = |
| Shifted_Opfunu_DixonPrice_50D | 3.49e+04 (2.34e+04) | 2.27e+04 (1.88e+04) - | 5.58e+04 (3.55e+04) + | 4.36e+04 (2.18e+04) = | 1.88e+04 (1.22e+04) - | 4.21e+04 (2.58e+04) = |
| Shifted_Opfunu_Griewank_50D | 2.43e+00 (2.82e-01) | 2.29e+00 (4.83e-01) = | 3.10e+00 (7.13e-01) + | 2.75e+00 (5.23e-01) = | 2.07e+00 (4.05e-01) - | 2.53e+00 (5.98e-01) = |
| Shifted_Opfunu_Rastrigin_50D | 2.93e+02 (6.05e+01) | 3.29e+02 (7.56e+01) = | 3.19e+02 (8.39e+01) = | 3.53e+02 (4.09e+01) + | 3.34e+02 (9.38e+01) = | 3.15e+02 (7.14e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 4.14e+06 (2.47e+06) | 2.50e+06 (1.93e+06) - | 6.38e+06 (3.78e+06) + | 3.61e+06 (3.81e+06) = | 1.87e+06 (2.04e+06) - | 4.81e+06 (2.64e+06) = |
| Shifted_Opfunu_Salomon_50D | 9.54e+00 (1.49e+00) | 8.50e+00 (1.84e+00) - | 1.08e+01 (2.20e+00) = | 9.26e+00 (1.36e+00) = | 7.55e+00 (1.70e+00) - | 1.02e+01 (1.65e+00) = |
| Shifted_Opfunu_Sphere_50D | 6.47e+03 (1.77e+03) | 4.05e+03 (1.94e+03) - | 8.32e+03 (2.74e+03) + | 6.75e+03 (2.39e+03) = | 3.92e+03 (1.44e+03) - | 7.08e+03 (1.74e+03) = |
| Shifted_Opfunu_Zacharov_50D | 2.14e+02 (5.49e+01) | 1.50e+02 (3.36e+01) - | 2.39e+02 (6.75e+01) = | 1.84e+02 (5.24e+01) = | 1.79e+02 (5.99e+01) - | 2.25e+02 (4.60e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 0 | 4 | 7 |
| ILSM-lin | 6 | 5 | 0 |
| ILSM-lin-noMem | 2 | 9 | 0 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 0 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.727 |
| GWO | 2.182 |
| ILSMGWO | 3.182 |
| ILSM-lin-noMem | 4.182 |
| ILSM-noUpd | 4.364 |
| ILSM-lin | 5.364 |

Friedman chi2 = 30.38, p = 1.243e-05; Iman-Davenport F = 12.34, p = 8.185e-08; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.455 | -1.823 | 0.06825 | 0.273 | False |
| GWO | -1 | -1.254 | 0.21 | 0.42 | False |
| ILSM-lin-noMem | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-noUpd | 1.182 | 1.481 | 0.1385 | 0.4154 | False |
| ILSM-lin | 2.182 | 2.735 | 0.006237 | 0.03119 | True |
