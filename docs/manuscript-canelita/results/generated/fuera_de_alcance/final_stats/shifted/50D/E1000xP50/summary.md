# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 1.69e+01 (3.65e+00) | 8.63e+00 (3.65e+00) - | 1.59e+01 (4.07e+00) = | 1.28e+01 (5.11e+00) = | 1.09e+01 (4.85e+00) - | 1.85e+01 (1.24e+00) + |
| Shifted_Opfunu_Alpine01_50D | 1.46e-05 (1.99e-02) | 5.12e+00 (1.78e+00) + | 4.62e-03 (1.21e+00) + | 5.82e+00 (3.15e+00) + | 1.53e+00 (3.26e+00) + | 1.76e+00 (2.37e+00) + |
| Shifted_Opfunu_ChungReynolds_50D | 6.24e-19 (1.57e-15) | 2.01e+06 (4.06e+06) + | 1.29e-11 (6.46e-10) + | 3.69e+05 (1.06e+06) + | 4.01e-02 (2.85e+00) + | 1.49e-02 (9.50e+00) + |
| Shifted_Opfunu_Csendes_50D | 8.06e-07 (5.69e-07) | 2.44e-04 (9.30e-04) + | 8.02e-07 (7.16e-07) = | 5.78e-04 (2.33e-03) + | 1.72e-06 (1.01e-06) + | 1.20e-06 (9.15e-07) = |
| Shifted_Opfunu_DixonPrice_50D | 3.56e+00 (5.54e+00) | 3.89e+03 (3.55e+03) + | 6.61e+00 (4.42e+00) = | 1.86e+03 (5.69e+03) + | 3.23e+01 (3.93e+01) + | 2.38e+01 (5.11e+01) + |
| Shifted_Opfunu_Griewank_50D | 1.16e-01 (1.26e-01) | 1.45e+00 (4.17e-01) + | 8.67e-02 (1.11e-01) = | 1.13e+00 (1.47e-01) + | 1.60e-01 (2.04e-01) = | 3.05e-01 (4.96e-01) = |
| Shifted_Opfunu_Rastrigin_50D | 2.07e+02 (5.97e+01) | 1.54e+02 (2.68e+01) - | 2.02e+02 (4.03e+01) = | 1.73e+02 (4.37e+01) - | 1.36e+02 (2.84e+01) - | 2.21e+02 (4.70e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 9.49e+01 (6.27e+01) | 7.33e+05 (1.00e+06) + | 1.53e+02 (9.92e+01) = | 2.48e+05 (3.89e+05) + | 9.81e+02 (1.29e+03) + | 6.60e+02 (1.89e+03) + |
| Shifted_Opfunu_Salomon_50D | 6.05e+00 (2.20e+00) | 5.55e+00 (1.92e+00) = | 6.55e+00 (4.47e+00) = | 4.50e+00 (1.43e+00) = | 3.10e+00 (1.62e+00) - | 1.02e+01 (2.05e+00) + |
| Shifted_Opfunu_Sphere_50D | 2.80e-10 (3.09e-09) | 1.72e+03 (1.57e+03) + | 1.39e-05 (1.25e-04) + | 7.22e+02 (8.70e+02) + | 1.33e-01 (1.62e+00) + | 6.88e-02 (2.39e+00) + |
| Shifted_Opfunu_Zacharov_50D | 2.72e+02 (1.35e+02) | 9.55e+01 (5.10e+01) - | 3.65e+02 (1.32e+02) + | 1.97e+02 (1.34e+02) = | 7.31e+01 (5.99e+01) - | 1.97e+02 (8.64e+01) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 4 | 7 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 6 | 1 | 4 |
| ILSM-noUpd | 7 | 3 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.545 |
| ILSM-lin | 2.818 |
| ILSM-noMem | 2.818 |
| ILSM-noUpd | 4 |
| GWO | 4.364 |
| ILSM-lin-noMem | 4.455 |

Friedman chi2 = 11.78, p = 0.03794; Iman-Davenport F = 2.725, p = 0.02969; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.2727 | 0.3419 | 0.7324 | 1 | False |
| ILSM-noMem | 0.2727 | 0.3419 | 0.7324 | 1 | False |
| ILSM-noUpd | 1.455 | 1.823 | 0.06825 | 0.2047 | False |
| GWO | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| ILSM-lin-noMem | 1.909 | 2.393 | 0.0167 | 0.08352 | False |
