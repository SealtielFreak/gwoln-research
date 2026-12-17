# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.96e+01 (2.33e-01) | 1.75e+01 (7.54e-01) - | 1.97e+01 (1.52e-01) = | 2.06e+01 (2.71e-01) + | 2.04e+01 (1.76e-01) + | 2.01e+01 (1.86e-01) + |
| Shifted_Opfunu_Alpine01_120D | 1.93e+01 (1.46e+01) | 6.43e+01 (1.17e+01) + | 3.09e+01 (1.28e+01) + | 1.69e+02 (2.26e+01) + | 1.60e+02 (2.37e+01) + | 1.20e+02 (1.98e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 1.51e+08 (2.85e+08) | 2.73e+09 (1.57e+09) + | 3.35e+08 (6.41e+08) = | 4.21e+10 (1.48e+10) + | 4.23e+10 (1.24e+10) + | 1.57e+10 (1.18e+10) + |
| Shifted_Opfunu_Csendes_120D | 1.33e-01 (2.19e-01) | 4.47e-01 (2.78e-01) + | 1.67e-01 (6.16e-01) = | 2.08e+01 (1.56e+01) + | 2.04e+01 (1.45e+01) + | 4.63e+00 (5.61e+00) + |
| Shifted_Opfunu_DixonPrice_120D | 6.28e+05 (1.05e+06) | 2.25e+06 (1.27e+06) + | 7.72e+05 (1.29e+06) = | 2.59e+07 (1.01e+07) + | 2.75e+07 (1.09e+07) + | 1.07e+07 (6.70e+06) + |
| Shifted_Opfunu_Griewank_120D | 3.68e+00 (3.60e+00) | 1.41e+01 (3.04e+00) + | 5.36e+00 (3.16e+00) = | 5.56e+01 (1.15e+01) + | 5.66e+01 (1.13e+01) + | 3.03e+01 (6.75e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 9.10e+02 (8.92e+01) | 7.23e+02 (7.65e+01) - | 9.40e+02 (1.42e+02) = | 1.40e+03 (1.42e+02) + | 1.40e+03 (1.19e+02) + | 1.24e+03 (1.29e+02) + |
| Shifted_Opfunu_Rosenbrock_120D | 3.16e+07 (5.19e+07) | 1.05e+08 (3.25e+07) + | 3.69e+07 (7.08e+07) = | 1.17e+09 (5.60e+08) + | 1.12e+09 (4.95e+08) + | 5.27e+08 (2.53e+08) + |
| Shifted_Opfunu_Salomon_120D | 4.82e+01 (3.02e+00) | 2.47e+01 (4.05e+00) - | 4.62e+01 (6.12e+00) = | 4.78e+01 (4.33e+00) = | 4.91e+01 (3.20e+00) = | 5.00e+01 (2.98e+00) = |
| Shifted_Opfunu_Sphere_120D | 1.05e+04 (1.35e+04) | 5.74e+04 (1.29e+04) + | 1.95e+04 (1.66e+04) = | 2.28e+05 (3.75e+04) + | 2.25e+05 (4.82e+04) + | 1.24e+05 (4.56e+04) + |
| Shifted_Opfunu_Zacharov_120D | 2.14e+03 (7.19e+02) | 1.16e+03 (2.14e+02) - | 2.34e+03 (5.40e+02) = | 3.05e+03 (4.48e+02) + | 2.62e+03 (5.12e+02) + | 2.75e+03 (8.51e+02) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 0 | 4 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 10 | 1 | 0 |
| ILSM-noMem | 10 | 1 | 0 |
| ILSM-noUpd | 10 | 1 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.545 |
| GWO | 2.273 |
| ILSM-lin | 2.273 |
| ILSM-noUpd | 4.273 |
| ILSM-noMem | 5.182 |
| ILSM-lin-noMem | 5.455 |

Friedman chi2 = 44.25, p = 2.064e-08; Iman-Davenport F = 41.15, p = 1.409e-16; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.7273 | 0.9117 | 0.3619 | 0.7239 | False |
| ILSM-lin | 0.7273 | 0.9117 | 0.3619 | 0.7239 | False |
| ILSM-noUpd | 2.727 | 3.419 | 0.0006289 | 0.001887 | True |
| ILSM-noMem | 3.636 | 4.558 | 5.154e-06 | 2.062e-05 | True |
| ILSM-lin-noMem | 3.909 | 4.9 | 9.569e-07 | 4.784e-06 | True |
