# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_50D | 8.76e+00 (1.76e+00) | 8.82e+00 (1.94e+00) = | 1.18e+01 (2.70e+00) + | 1.07e+01 (2.90e+00) + | 5.68e+00 (1.11e+00) - | 1.06e+01 (2.92e+00) + |
| Shifted_Opfunu_Alpine01_50D | 6.70e+00 (2.99e+00) | 9.12e+00 (3.83e+00) + | 1.17e+01 (4.07e+00) + | 1.45e+01 (5.64e+00) + | 6.26e+00 (3.75e+00) = | 8.16e+00 (4.58e+00) = |
| Shifted_Opfunu_ChungReynolds_50D | 3.19e+05 (2.41e+05) | 8.88e+05 (1.56e+06) + | 1.80e+06 (1.91e+06) + | 4.21e+06 (4.62e+06) + | 1.24e+05 (3.13e+05) = | 8.28e+05 (6.23e+05) + |
| Shifted_Opfunu_Csendes_50D | 2.23e-04 (2.20e-04) | 1.64e-04 (5.02e-04) = | 1.45e-03 (2.06e-03) + | 1.45e-03 (2.66e-03) + | 4.51e-05 (7.05e-05) - | 4.35e-04 (5.79e-04) + |
| Shifted_Opfunu_DixonPrice_50D | 1.17e+03 (1.14e+03) | 4.13e+03 (3.70e+03) + | 6.13e+03 (3.56e+03) + | 9.38e+03 (8.21e+03) + | 5.35e+02 (6.44e+02) - | 1.86e+03 (1.48e+03) + |
| Shifted_Opfunu_Griewank_50D | 1.13e+00 (8.09e-02) | 1.29e+00 (2.19e-01) + | 1.39e+00 (1.95e-01) + | 1.52e+00 (2.62e-01) + | 1.06e+00 (4.25e-02) - | 1.19e+00 (1.18e-01) + |
| Shifted_Opfunu_Rastrigin_50D | 1.68e+02 (3.01e+01) | 1.67e+02 (7.09e+01) = | 1.87e+02 (4.72e+01) + | 1.88e+02 (4.25e+01) + | 1.36e+02 (3.45e+01) - | 1.79e+02 (3.59e+01) = |
| Shifted_Opfunu_Rosenbrock_50D | 9.08e+04 (8.26e+04) | 3.60e+05 (2.74e+05) + | 5.73e+05 (4.43e+05) + | 7.02e+05 (4.78e+05) + | 3.28e+04 (2.39e+04) - | 2.01e+05 (1.95e+05) + |
| Shifted_Opfunu_Salomon_50D | 4.35e+00 (1.11e+00) | 4.70e+00 (1.23e+00) = | 6.20e+00 (1.08e+00) + | 5.70e+00 (1.20e+00) + | 2.71e+00 (5.50e-01) - | 5.50e+00 (9.84e-01) + |
| Shifted_Opfunu_Sphere_50D | 5.79e+02 (2.76e+02) | 1.17e+03 (8.04e+02) + | 1.74e+03 (1.16e+03) + | 2.19e+03 (8.29e+02) + | 2.74e+02 (1.77e+02) - | 9.15e+02 (3.63e+02) + |
| Shifted_Opfunu_Zacharov_50D | 1.67e+02 (7.12e+01) | 8.27e+01 (2.57e+01) - | 1.41e+02 (6.38e+01) = | 1.03e+02 (3.38e+01) - | 1.13e+02 (2.21e+01) - | 1.49e+02 (5.50e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 6 | 4 | 1 |
| ILSM-lin | 10 | 1 | 0 |
| ILSM-lin-noMem | 10 | 0 | 1 |
| ILSM-noMem | 0 | 2 | 9 |
| ILSM-noUpd | 8 | 3 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.182 |
| ILSMGWO | 2.545 |
| GWO | 3.182 |
| ILSM-noUpd | 3.545 |
| ILSM-lin | 5.091 |
| ILSM-lin-noMem | 5.455 |

Friedman chi2 = 40.04, p = 1.467e-07; Iman-Davenport F = 26.76, p = 4.704e-13; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.364 | -1.709 | 0.08738 | 0.2621 | False |
| GWO | 0.6364 | 0.7977 | 0.425 | 0.425 | False |
| ILSM-noUpd | 1 | 1.254 | 0.21 | 0.42 | False |
| ILSM-lin | 2.545 | 3.191 | 0.001418 | 0.005673 | True |
| ILSM-lin-noMem | 2.909 | 3.647 | 0.0002656 | 0.001328 | True |
