# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_120D | 1.89e+01 (6.33e-01) | 1.27e+01 (1.88e+00) - | 1.91e+01 (6.48e-01) = | 1.66e+01 (2.36e+00) - | 1.10e+01 (3.00e+00) - | 1.92e+01 (3.04e-01) = |
| Shifted_Opfunu_Alpine01_120D | 2.42e+01 (1.10e+01) | 4.50e+01 (1.85e+01) + | 3.25e+01 (7.19e+00) + | 5.92e+01 (1.06e+01) + | 1.78e+01 (1.09e+01) - | 4.01e+01 (1.31e+01) + |
| Shifted_Opfunu_ChungReynolds_120D | 1.44e+07 (2.82e+07) | 1.46e+08 (6.38e+07) + | 9.53e+07 (1.17e+08) + | 4.49e+08 (3.36e+08) + | 1.69e+06 (5.47e+06) - | 1.17e+08 (1.22e+08) + |
| Shifted_Opfunu_Csendes_120D | 2.09e-03 (4.08e-03) | 2.71e-02 (2.89e-02) + | 6.47e-03 (1.33e-02) + | 1.94e-01 (9.70e-02) + | 4.45e-04 (7.91e-04) - | 8.66e-03 (1.46e-02) + |
| Shifted_Opfunu_DixonPrice_120D | 2.24e+04 (3.56e+04) | 1.83e+05 (9.91e+04) + | 8.99e+04 (1.05e+05) + | 7.14e+05 (5.84e+05) + | 5.83e+03 (8.12e+03) - | 1.31e+05 (1.55e+05) + |
| Shifted_Opfunu_Griewank_120D | 2.03e+00 (6.19e-01) | 4.16e+00 (1.20e+00) + | 3.09e+00 (1.45e+00) + | 6.71e+00 (1.72e+00) + | 1.35e+00 (3.11e-01) - | 3.45e+00 (1.08e+00) + |
| Shifted_Opfunu_Rastrigin_120D | 6.51e+02 (7.00e+01) | 5.78e+02 (7.50e+01) - | 6.86e+02 (9.91e+01) = | 6.38e+02 (7.60e+01) = | 4.22e+02 (1.02e+02) - | 7.02e+02 (7.82e+01) = |
| Shifted_Opfunu_Rosenbrock_120D | 1.30e+06 (1.30e+06) | 7.72e+06 (5.87e+06) + | 2.68e+06 (3.49e+06) + | 2.61e+07 (9.53e+06) + | 1.60e+05 (2.05e+05) - | 6.12e+06 (6.49e+06) + |
| Shifted_Opfunu_Salomon_120D | 1.47e+01 (3.72e+00) | 1.44e+01 (1.65e+00) = | 1.60e+01 (2.88e+00) = | 1.62e+01 (3.30e+00) = | 5.85e+00 (2.05e+00) - | 1.96e+01 (2.20e+00) + |
| Shifted_Opfunu_Sphere_120D | 4.56e+03 (4.50e+03) | 1.19e+04 (6.62e+03) + | 9.30e+03 (4.62e+03) + | 2.37e+04 (8.61e+03) + | 1.64e+03 (1.45e+03) - | 1.35e+04 (9.10e+03) + |
| Shifted_Opfunu_Zacharov_120D | 1.63e+03 (3.18e+02) | 1.03e+03 (1.43e+02) - | 1.75e+03 (4.96e+02) = | 1.61e+03 (3.03e+02) = | 1.69e+03 (3.18e+02) = | 1.41e+03 (2.39e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 1 | 3 |
| ILSM-lin | 7 | 4 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 1 | 10 |
| ILSM-noUpd | 8 | 2 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.364 |
| ILSMGWO | 2.636 |
| ILSM-lin | 3.727 |
| GWO | 3.727 |
| ILSM-noUpd | 4.455 |
| ILSM-lin-noMem | 5.091 |

Friedman chi2 = 27.83, p = 3.927e-05; Iman-Davenport F = 10.24, p = 8.476e-07; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.273 | -1.595 | 0.1106 | 0.3318 | False |
| ILSM-lin | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| GWO | 1.091 | 1.368 | 0.1715 | 0.3429 | False |
| ILSM-noUpd | 1.818 | 2.279 | 0.02265 | 0.09062 | False |
| ILSM-lin-noMem | 2.455 | 3.077 | 0.002091 | 0.01046 | True |
