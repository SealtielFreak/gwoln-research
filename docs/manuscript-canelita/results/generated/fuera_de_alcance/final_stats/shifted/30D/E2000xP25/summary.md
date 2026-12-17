# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_30D | 1.08e+01 (5.13e+00) | 4.99e+00 (4.39e+00) - | 1.04e+01 (4.05e+00) = | 1.06e+01 (4.54e+00) = | 8.73e+00 (3.98e+00) = | 1.34e+01 (3.78e+00) = |
| Shifted_Opfunu_Alpine01_30D | 3.15e-11 (2.50e-07) | 1.50e+00 (1.48e+00) + | 1.13e-09 (2.45e-01) = | 2.26e+00 (2.62e+00) + | 1.53e+00 (3.23e+00) + | 6.96e-02 (1.14e+00) + |
| Shifted_Opfunu_ChungReynolds_30D | 1.72e-47 (1.00e-45) | 3.37e+05 (7.90e+05) + | 9.64e-41 (2.39e-36) + | 3.19e+04 (1.68e+05) + | 4.39e-01 (4.63e+01) + | 4.16e-21 (7.26e-18) + |
| Shifted_Opfunu_Csendes_30D | 5.89e-07 (6.02e-07) | 3.31e-06 (4.97e-06) + | 5.17e-07 (6.44e-07) = | 1.15e-04 (6.61e-04) + | 1.52e-06 (1.78e-06) + | 6.60e-07 (7.78e-07) = |
| Shifted_Opfunu_DixonPrice_30D | 6.67e-01 (6.06e-14) | 2.72e+02 (9.06e+02) + | 6.67e-01 (2.88e-01) + | 3.25e+02 (5.69e+02) + | 2.75e+01 (1.18e+02) + | 2.66e+00 (3.70e+00) + |
| Shifted_Opfunu_Griewank_30D | 3.43e-02 (1.12e-01) | 9.88e-01 (2.15e-01) + | 9.19e-02 (1.19e-01) = | 9.61e-01 (3.46e-01) + | 1.67e-01 (2.96e-01) + | 1.93e-01 (3.20e-01) + |
| Shifted_Opfunu_Rastrigin_30D | 1.07e+02 (3.75e+01) | 7.83e+01 (2.63e+01) - | 1.04e+02 (2.95e+01) = | 9.72e+01 (3.62e+01) = | 8.24e+01 (3.40e+01) - | 1.15e+02 (3.28e+01) = |
| Shifted_Opfunu_Rosenbrock_30D | 2.11e+01 (6.09e+01) | 3.42e+04 (6.10e+04) + | 4.69e+01 (6.15e+01) = | 6.65e+04 (1.21e+05) + | 1.84e+03 (3.96e+03) + | 9.09e+01 (1.13e+02) + |
| Shifted_Opfunu_Salomon_30D | 5.00e+00 (3.18e+00) | 2.70e+00 (7.75e-01) - | 5.15e+00 (2.27e+00) = | 3.60e+00 (2.20e+00) = | 2.70e+00 (1.83e+00) - | 7.45e+00 (3.07e+00) + |
| Shifted_Opfunu_Sphere_30D | 4.47e-23 (1.13e-20) | 3.85e+02 (6.27e+02) + | 7.08e-21 (3.23e-19) = | 2.75e+02 (5.14e+02) + | 2.61e+00 (1.83e+01) + | 8.21e-10 (4.02e-08) + |
| Shifted_Opfunu_Zacharov_30D | 2.21e+01 (3.52e+01) | 3.01e+01 (1.89e+01) = | 6.11e+01 (5.89e+01) + | 4.71e+01 (8.48e+01) + | 1.87e-01 (9.10e+00) - | 4.97e+01 (4.44e+01) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 3 | 8 | 0 |
| ILSM-lin-noMem | 8 | 3 | 0 |
| ILSM-noMem | 7 | 1 | 3 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.182 |
| ILSM-lin | 2.818 |
| ILSM-noMem | 3.091 |
| GWO | 4 |
| ILSM-noUpd | 4.091 |
| ILSM-lin-noMem | 4.818 |

Friedman chi2 = 14.79, p = 0.01129; Iman-Davenport F = 3.679, p = 0.006521; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.6364 | 0.7977 | 0.425 | 0.5089 | False |
| ILSM-noMem | 0.9091 | 1.14 | 0.2545 | 0.5089 | False |
| GWO | 1.818 | 2.279 | 0.02265 | 0.06796 | False |
| ILSM-noUpd | 1.909 | 2.393 | 0.0167 | 0.06681 | False |
| ILSM-lin-noMem | 2.636 | 3.305 | 0.0009502 | 0.004751 | True |
