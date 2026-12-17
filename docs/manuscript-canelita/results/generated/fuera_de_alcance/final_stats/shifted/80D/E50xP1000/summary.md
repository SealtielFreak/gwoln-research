# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_80D | 1.51e+01 (3.79e+00) | 1.03e+01 (2.05e+00) - | 1.67e+01 (2.43e+00) + | 1.39e+01 (2.32e+00) = | 7.25e+00 (2.05e+00) - | 1.73e+01 (2.27e+00) + |
| Shifted_Opfunu_Alpine01_80D | 1.53e+01 (4.84e+00) | 1.68e+01 (6.03e+00) = | 2.36e+01 (7.27e+00) + | 3.31e+01 (8.28e+00) + | 1.19e+01 (5.38e+00) - | 2.06e+01 (6.83e+00) + |
| Shifted_Opfunu_ChungReynolds_80D | 4.15e+06 (4.79e+06) | 1.17e+07 (1.60e+07) + | 2.88e+07 (2.57e+07) + | 6.50e+07 (7.62e+07) + | 9.73e+05 (1.60e+06) - | 1.65e+07 (1.79e+07) + |
| Shifted_Opfunu_Csendes_80D | 1.18e-03 (1.91e-03) | 2.94e-03 (3.90e-03) + | 9.59e-03 (1.13e-02) + | 3.78e-02 (3.82e-02) + | 4.74e-04 (5.15e-04) - | 4.32e-03 (6.14e-03) + |
| Shifted_Opfunu_DixonPrice_80D | 1.45e+04 (9.30e+03) | 4.44e+04 (3.41e+04) + | 5.94e+04 (4.68e+04) + | 1.21e+05 (9.98e+04) + | 4.77e+03 (2.82e+03) - | 3.54e+04 (2.18e+04) + |
| Shifted_Opfunu_Griewank_80D | 1.68e+00 (4.25e-01) | 2.03e+00 (5.09e-01) + | 2.29e+00 (6.12e-01) + | 3.17e+00 (1.00e+00) + | 1.26e+00 (2.80e-01) - | 2.13e+00 (4.25e-01) + |
| Shifted_Opfunu_Rastrigin_80D | 3.26e+02 (4.78e+01) | 3.02e+02 (5.77e+01) = | 3.51e+02 (5.07e+01) + | 3.56e+02 (4.82e+01) + | 2.76e+02 (4.94e+01) - | 3.21e+02 (3.01e+01) = |
| Shifted_Opfunu_Rosenbrock_80D | 9.18e+05 (5.20e+05) | 1.66e+06 (2.17e+06) + | 4.31e+06 (2.90e+06) + | 7.09e+06 (6.38e+06) + | 2.24e+05 (2.68e+05) - | 1.84e+06 (9.49e+05) + |
| Shifted_Opfunu_Salomon_80D | 7.70e+00 (1.32e+00) | 7.70e+00 (1.72e+00) = | 1.06e+01 (1.65e+00) + | 1.01e+01 (1.17e+00) + | 4.35e+00 (8.50e-01) - | 1.01e+01 (1.95e+00) + |
| Shifted_Opfunu_Sphere_80D | 2.23e+03 (1.28e+03) | 4.14e+03 (2.29e+03) + | 6.04e+03 (3.43e+03) + | 9.17e+03 (4.13e+03) + | 9.51e+02 (8.88e+02) - | 4.29e+03 (1.67e+03) + |
| Shifted_Opfunu_Zacharov_80D | 8.04e+02 (1.25e+02) | 4.12e+02 (8.22e+01) - | 6.37e+02 (9.91e+01) - | 5.43e+02 (1.69e+02) - | 5.59e+02 (1.29e+02) - | 6.03e+02 (1.50e+02) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 6 | 3 | 2 |
| ILSM-lin | 10 | 0 | 1 |
| ILSM-lin-noMem | 9 | 1 | 1 |
| ILSM-noMem | 0 | 0 | 11 |
| ILSM-noUpd | 9 | 1 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.182 |
| GWO | 2.727 |
| ILSMGWO | 2.727 |
| ILSM-noUpd | 4.091 |
| ILSM-lin | 5.091 |
| ILSM-lin-noMem | 5.182 |

Friedman chi2 = 38.58, p = 2.879e-07; Iman-Davenport F = 23.5, p = 4.54e-12; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.545 | -1.937 | 0.05271 | 0.1581 | False |
| GWO | 0 | 0 | 1 | 1 | False |
| ILSM-noUpd | 1.364 | 1.709 | 0.08738 | 0.1748 | False |
| ILSM-lin | 2.364 | 2.963 | 0.003047 | 0.01219 | True |
| ILSM-lin-noMem | 2.455 | 3.077 | 0.002091 | 0.01046 | True |
