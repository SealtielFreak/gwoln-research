# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 4.64e+03 (7.51e+02) | 4.84e+03 (4.84e+02) = | 4.41e+03 (6.84e+02) = | 4.83e+03 (8.96e+02) = | 4.42e+03 (1.03e+03) = | 4.59e+03 (8.08e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 4.88e+03 (5.40e+02) | 4.68e+03 (9.98e+02) = | 4.67e+03 (1.23e+03) = | 4.93e+03 (7.65e+02) = | 4.66e+03 (8.78e+02) = | 4.80e+03 (8.49e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (5.64e-01) | 1.20e+03 (3.47e-01) = | 1.20e+03 (4.10e-01) = | 1.20e+03 (3.05e-01) = | 1.20e+03 (4.00e-01) = | 1.20e+03 (3.55e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.06e-01) | 1.30e+03 (5.86e-02) - | 1.30e+03 (1.91e-01) = | 1.30e+03 (1.05e-01) - | 1.30e+03 (9.95e-02) = | 1.30e+03 (1.07e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (9.68e-02) | 1.40e+03 (2.39e-01) = | 1.40e+03 (1.06e-01) = | 1.40e+03 (3.43e-01) = | 1.40e+03 (2.35e-01) = | 1.40e+03 (8.79e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.51e+03 (2.07e+00) | 1.51e+03 (1.34e+00) = | 1.51e+03 (3.24e+00) = | 1.51e+03 (2.08e+00) = | 1.51e+03 (1.98e+00) - | 1.51e+03 (2.16e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (5.21e-01) | 1.61e+03 (6.57e-01) = | 1.61e+03 (6.16e-01) = | 1.61e+03 (8.18e-01) = | 1.61e+03 (4.57e-01) = | 1.61e+03 (3.56e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 1.54e+05 (1.25e+05) | 1.32e+05 (1.19e+05) = | 1.78e+05 (1.85e+05) = | 1.37e+05 (1.11e+05) = | 1.31e+05 (1.11e+05) = | 1.64e+05 (1.37e+05) = |
| CEC14_F18: Hybrid Function 2_20D | 5.12e+04 (1.94e+04) | 2.01e+05 (1.24e+05) + | 5.27e+04 (1.85e+04) = | 6.62e+04 (2.29e+04) = | 6.71e+04 (1.73e+04) + | 5.15e+04 (1.98e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.92e+03 (4.68e+00) | 1.99e+03 (2.03e+02) + | 1.92e+03 (2.92e+00) = | 1.92e+03 (1.65e+01) = | 1.92e+03 (3.78e+01) + | 1.92e+03 (3.90e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 1.81e+06 (1.20e+06) | 7.61e+06 (6.29e+06) + | 3.10e+06 (2.41e+06) = | 3.22e+06 (2.84e+06) + | 1.50e+06 (1.13e+06) = | 2.37e+06 (1.55e+06) = |
| CEC14_F20: Hybrid Function 4_20D | 5.46e+04 (3.56e+04) | 8.80e+04 (5.62e+04) = | 5.63e+04 (4.28e+04) = | 8.32e+04 (6.34e+04) = | 7.19e+04 (5.18e+04) = | 5.06e+04 (4.01e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 2.46e+05 (2.80e+05) | 7.98e+05 (9.56e+05) + | 4.24e+05 (6.20e+05) = | 7.62e+05 (1.01e+06) + | 2.37e+05 (4.19e+05) = | 3.26e+05 (4.36e+05) = |
| CEC14_F22: Hybrid Function 6_20D | 3.02e+03 (7.16e+02) | 5.03e+03 (1.61e+03) + | 3.20e+03 (7.84e+02) = | 4.07e+03 (1.27e+03) + | 3.51e+03 (1.25e+03) = | 3.13e+03 (7.31e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.52e+03 (2.72e+00) | 2.52e+03 (9.30e+00) = | 2.52e+03 (2.34e+00) = | 2.53e+03 (2.36e+00) + | 2.52e+03 (7.51e+00) = | 2.52e+03 (1.48e+00) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (3.95e+00) | 2.62e+03 (1.31e+00) - | 2.62e+03 (6.26e+00) = | 2.62e+03 (4.08e+00) = | 2.62e+03 (5.93e+00) = | 2.62e+03 (3.54e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (1.79e+00) | 2.71e+03 (1.39e+00) = | 2.71e+03 (1.56e+00) = | 2.71e+03 (1.08e+00) = | 2.70e+03 (1.06e+00) - | 2.71e+03 (2.57e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.75e-01) | 2.70e+03 (8.66e-02) = | 2.70e+03 (1.34e-01) = | 2.70e+03 (8.86e-02) = | 2.70e+03 (9.37e-02) = | 2.70e+03 (1.01e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.10e+03 (1.21e+00) | 3.11e+03 (5.25e+00) + | 3.10e+03 (2.50e+00) = | 3.10e+03 (2.53e+00) = | 3.10e+03 (2.26e+00) = | 3.10e+03 (2.49e+00) = |
| CEC14_F28: Composition Function 6_20D | 3.57e+03 (2.88e+02) | 3.67e+03 (3.82e+02) = | 3.62e+03 (2.22e+02) = | 3.70e+03 (2.59e+02) = | 3.63e+03 (2.77e+02) = | 3.62e+03 (2.37e+02) = |
| CEC14_F29: Composition Function 7_20D | 3.11e+04 (2.57e+04) | 2.86e+04 (1.11e+04) = | 3.13e+04 (3.22e+04) = | 2.48e+04 (2.08e+04) = | 2.16e+04 (1.97e+04) = | 2.32e+04 (2.95e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 3.30e+07 (1.96e+07) | 5.19e+07 (5.99e+07) + | 7.34e+07 (5.40e+07) + | 6.21e+07 (5.41e+07) + | 2.46e+07 (2.71e+07) = | 3.69e+07 (3.17e+07) = |
| CEC14_F30: Composition Function 8_20D | 2.60e+06 (4.62e+06) | 1.30e+07 (2.54e+07) = | 5.86e+06 (1.23e+07) = | 1.15e+07 (1.83e+07) = | 2.46e+06 (4.88e+06) = | 2.45e+06 (6.01e+06) = |
| CEC14_F3: Rotated Discus Function_20D | 7.72e+03 (5.82e+03) | 8.01e+03 (4.79e+03) = | 1.01e+04 (5.63e+03) = | 7.92e+03 (5.42e+03) = | 6.89e+03 (3.23e+03) = | 8.68e+03 (5.47e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.88e+02 (4.77e+01) | 4.83e+02 (6.59e+01) = | 4.97e+02 (4.86e+01) = | 4.86e+02 (5.62e+01) = | 4.58e+02 (4.63e+01) = | 4.81e+02 (4.33e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (1.01e-01) | 5.21e+02 (1.12e-01) = | 5.21e+02 (9.75e-02) = | 5.21e+02 (9.93e-02) = | 5.21e+02 (7.08e-02) = | 5.21e+02 (6.55e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.07e+02 (2.18e+00) | 6.07e+02 (2.04e+00) = | 6.08e+02 (1.20e+00) + | 6.07e+02 (2.21e+00) = | 6.06e+02 (1.56e+00) = | 6.07e+02 (1.81e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.01e+02 (2.58e-01) | 7.02e+02 (1.25e+00) + | 7.02e+02 (6.58e-01) = | 7.02e+02 (7.30e-01) + | 7.01e+02 (2.31e-01) = | 7.01e+02 (3.88e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.61e+02 (3.90e+01) | 8.87e+02 (3.93e+01) = | 8.51e+02 (2.73e+01) = | 8.69e+02 (3.93e+01) = | 8.59e+02 (4.62e+01) = | 8.50e+02 (2.04e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.50e+02 (3.00e+01) | 9.92e+02 (4.54e+01) = | 9.52e+02 (2.38e+01) = | 9.79e+02 (5.05e+01) = | 9.81e+02 (4.68e+01) = | 9.44e+02 (3.04e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 20 | 2 |
| ILSM-lin | 2 | 28 | 0 |
| ILSM-lin-noMem | 6 | 23 | 1 |
| ILSM-noMem | 2 | 26 | 2 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSM-noUpd | 2.967 |
| ILSMGWO | 3.1 |
| ILSM-lin | 4 |
| GWO | 4.167 |
| ILSM-lin-noMem | 4.367 |

Friedman chi2 = 26.57, p = 6.912e-05; Iman-Davenport F = 6.243, p = 2.831e-05; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.7 | -1.449 | 0.1473 | 0.2946 | False |
| ILSM-noUpd | -0.1333 | -0.276 | 0.7825 | 0.7825 | False |
| ILSM-lin | 0.9 | 1.863 | 0.06244 | 0.1873 | False |
| GWO | 1.067 | 2.208 | 0.02723 | 0.1089 | False |
| ILSM-lin-noMem | 1.267 | 2.622 | 0.008735 | 0.04368 | True |
