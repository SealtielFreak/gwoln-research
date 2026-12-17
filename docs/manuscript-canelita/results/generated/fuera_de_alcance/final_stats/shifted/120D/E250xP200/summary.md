# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.90e+01 (5.15e-01) | 1.33e+01 (1.49e+00) - | 1.91e+01 (3.45e-01) = | 1.74e+01 (1.70e+00) - | 1.10e+01 (3.89e+00) - | 1.92e+01 (4.41e-01) = |
| Shifted_Opfunu_Alpine01_120D | 2.05e+01 (7.31e+00) | 3.99e+01 (1.36e+01) + | 3.11e+01 (1.10e+01) + | 5.13e+01 (1.11e+01) + | 1.33e+01 (5.73e+00) - | 3.84e+01 (1.13e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 7.43e+06 (1.61e+07) | 1.82e+08 (9.14e+07) + | 3.92e+07 (6.96e+07) + | 4.75e+08 (3.32e+08) + | 7.59e+05 (2.95e+06) - | 8.65e+07 (1.01e+08) + |
| Shifted_Opfunu_Csendes_120D | 3.74e-04 (3.97e-04) | 3.44e-02 (2.22e-02) + | 4.79e-03 (1.02e-02) + | 1.74e-01 (1.62e-01) + | 1.51e-04 (5.37e-04) = | 9.88e-03 (1.83e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 2.16e+04 (7.18e+04) | 2.27e+05 (1.16e+05) + | 6.53e+04 (5.66e+04) = | 7.47e+05 (6.19e+05) + | 5.60e+03 (5.85e+03) - | 6.92e+04 (8.37e+04) + |
| Shifted_Opfunu_Griewank_120D | 1.76e+00 (5.38e-01) | 4.69e+00 (1.19e+00) + | 2.51e+00 (1.33e+00) + | 6.57e+00 (1.65e+00) + | 1.31e+00 (3.35e-01) - | 3.44e+00 (1.80e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 6.65e+02 (8.17e+01) | 5.88e+02 (6.99e+01) - | 7.01e+02 (7.93e+01) = | 6.09e+02 (9.49e+01) - | 4.64e+02 (7.87e+01) - | 7.17e+02 (7.46e+01) = |
| Shifted_Opfunu_Rosenbrock_120D | 1.24e+06 (1.92e+06) | 9.38e+06 (1.11e+07) + | 2.33e+06 (3.64e+06) = | 2.82e+07 (2.18e+07) + | 1.83e+05 (2.75e+05) - | 5.94e+06 (6.22e+06) + |
| Shifted_Opfunu_Salomon_120D | 1.61e+01 (3.02e+00) | 1.49e+01 (2.00e+00) = | 1.75e+01 (4.12e+00) = | 1.57e+01 (3.13e+00) = | 6.50e+00 (2.10e+00) - | 2.11e+01 (2.15e+00) + |
| Shifted_Opfunu_Sphere_120D | 2.88e+03 (2.03e+03) | 1.29e+04 (5.06e+03) + | 7.83e+03 (6.57e+03) + | 2.37e+04 (6.00e+03) + | 7.38e+02 (9.01e+02) - | 1.06e+04 (5.73e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.75e+03 (4.33e+02) | 9.75e+02 (2.26e+02) - | 1.78e+03 (3.92e+02) = | 1.58e+03 (3.93e+02) = | 1.76e+03 (2.68e+02) = | 1.37e+03 (3.35e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 5 | 6 | 0 |
| ILSM-lin-noMem | 7 | 2 | 2 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.364 |
| ILSMGWO | 2.727 |
| ILSM-lin | 3.818 |
| GWO | 3.818 |
| ILSM-noUpd | 4.364 |
| ILSM-lin-noMem | 4.909 |

Friedman chi2 = 25.44, p = 0.0001145; Iman-Davenport F = 8.607, p = 6.159e-06; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.364 | -1.709 | 0.08738 | 0.2621 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| GWO | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1.636 | 2.051 | 0.04024 | 0.161 | False |
| ILSM-lin-noMem | 2.182 | 2.735 | 0.006237 | 0.03119 | True |
