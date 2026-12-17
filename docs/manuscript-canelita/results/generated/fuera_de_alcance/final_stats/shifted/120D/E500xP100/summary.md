# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.91e+01 (3.18e-01) | 1.37e+01 (1.44e+00) - | 1.92e+01 (5.05e-01) = | 1.73e+01 (2.22e+00) - | 1.48e+01 (4.84e+00) - | 1.93e+01 (3.39e-01) + |
| Shifted_Opfunu_Alpine01_120D | 1.20e+01 (7.12e+00) | 4.43e+01 (1.37e+01) + | 2.40e+01 (6.79e+00) + | 4.88e+01 (1.16e+01) + | 1.39e+01 (4.54e+00) = | 3.75e+01 (1.53e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 4.83e+06 (2.39e+07) | 3.79e+08 (2.87e+08) + | 2.19e+07 (7.07e+07) + | 5.61e+08 (3.69e+08) + | 3.52e+06 (8.60e+06) = | 1.23e+08 (1.62e+08) + |
| Shifted_Opfunu_Csendes_120D | 7.69e-05 (2.24e-04) | 5.49e-02 (5.07e-02) + | 2.38e-03 (5.58e-03) + | 2.63e-01 (1.34e-01) + | 4.04e-05 (3.99e-04) = | 1.06e-02 (1.53e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 9.99e+03 (1.96e+04) | 3.25e+05 (1.58e+05) + | 3.48e+04 (5.83e+04) + | 9.07e+05 (7.80e+05) + | 1.10e+04 (1.48e+04) = | 1.01e+05 (1.80e+05) + |
| Shifted_Opfunu_Griewank_120D | 1.52e+00 (8.85e-01) | 5.24e+00 (1.46e+00) + | 2.12e+00 (8.84e-01) = | 7.33e+00 (2.08e+00) + | 1.25e+00 (5.65e-01) = | 3.83e+00 (2.55e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 6.86e+02 (9.06e+01) | 5.86e+02 (7.64e+01) - | 6.98e+02 (7.84e+01) = | 6.83e+02 (7.94e+01) = | 4.99e+02 (6.09e+01) - | 7.36e+02 (1.18e+02) = |
| Shifted_Opfunu_Rosenbrock_120D | 3.08e+05 (1.05e+06) | 1.41e+07 (6.39e+06) + | 1.17e+06 (1.80e+06) + | 3.09e+07 (1.65e+07) + | 1.41e+05 (3.38e+05) = | 7.75e+06 (8.97e+06) + |
| Shifted_Opfunu_Salomon_120D | 1.81e+01 (6.47e+00) | 1.59e+01 (1.98e+00) = | 1.75e+01 (4.38e+00) = | 1.75e+01 (2.90e+00) = | 8.40e+00 (3.65e+00) - | 2.41e+01 (4.35e+00) + |
| Shifted_Opfunu_Sphere_120D | 2.27e+03 (2.41e+03) | 1.67e+04 (5.87e+03) + | 4.41e+03 (6.20e+03) = | 2.66e+04 (8.91e+03) + | 1.37e+03 (2.22e+03) = | 1.16e+04 (8.87e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.89e+03 (5.27e+02) | 9.48e+02 (1.47e+02) - | 1.95e+03 (4.15e+02) = | 2.06e+03 (4.19e+02) = | 1.93e+03 (3.26e+02) = | 1.53e+03 (2.76e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 8 | 3 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.545 |
| ILSMGWO | 2.545 |
| ILSM-lin | 3.636 |
| GWO | 3.727 |
| ILSM-noUpd | 4.364 |
| ILSM-lin-noMem | 5.182 |

Friedman chi2 = 26.32, p = 7.718e-05; Iman-Davenport F = 9.18, p = 3.024e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1 | -1.254 | 0.21 | 0.4154 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.4154 | False |
| GWO | 1.182 | 1.481 | 0.1385 | 0.4154 | False |
| ILSM-noUpd | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| ILSM-lin-noMem | 2.636 | 3.305 | 0.0009502 | 0.004751 | True |
