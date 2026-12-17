# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 2.93e+03 (9.65e+02) | 3.14e+03 (1.36e+03) = | 3.13e+03 (1.31e+03) = | 2.84e+03 (7.98e+02) = | 2.43e+03 (6.68e+02) = | 3.01e+03 (8.47e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.04e+03 (1.17e+03) | 4.07e+03 (1.11e+03) - | 8.26e+03 (3.24e+03) = | 4.91e+03 (4.12e+03) = | 4.00e+03 (2.01e+03) - | 4.55e+03 (3.24e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.48e-01) | 1.20e+03 (6.80e-01) = | 1.20e+03 (5.14e-01) = | 1.20e+03 (5.14e-01) = | 1.20e+03 (4.53e-01) = | 1.20e+03 (4.39e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (2.02e-01) | 1.30e+03 (1.08e-01) = | 1.30e+03 (1.42e-01) = | 1.30e+03 (1.41e-01) = | 1.30e+03 (1.24e-01) = | 1.30e+03 (2.27e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (8.20e-02) | 1.40e+03 (5.85e-01) = | 1.40e+03 (5.74e-02) = | 1.40e+03 (9.96e-02) = | 1.40e+03 (9.46e-02) = | 1.40e+03 (6.15e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.52e+03 (8.74e+00) | 1.52e+03 (1.18e+01) = | 1.52e+03 (8.11e+00) = | 1.51e+03 (9.58e+00) = | 1.51e+03 (5.14e+00) - | 1.53e+03 (2.12e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (4.84e-01) | 1.61e+03 (6.04e-01) = | 1.61e+03 (7.33e-01) = | 1.61e+03 (4.83e-01) = | 1.61e+03 (4.86e-01) = | 1.61e+03 (1.03e+00) = |
| CEC14_F17: Hybrid Function 1_30D | 7.50e+04 (6.18e+04) | 7.07e+05 (7.32e+05) + | 9.71e+04 (6.68e+04) = | 2.12e+05 (2.68e+05) + | 7.56e+04 (7.92e+04) = | 7.33e+04 (4.84e+04) = |
| CEC14_F18: Hybrid Function 2_30D | 7.67e+04 (3.21e+04) | 1.04e+05 (3.03e+04) + | 8.03e+04 (3.02e+04) = | 1.13e+05 (3.42e+04) + | 1.05e+05 (2.68e+04) + | 7.32e+04 (2.85e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (1.17e+01) | 2.30e+03 (1.93e+03) + | 1.93e+03 (1.67e+02) = | 1.95e+03 (7.58e+02) = | 1.93e+03 (1.24e+02) = | 1.93e+03 (7.76e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 1.63e+06 (1.37e+06) | 3.53e+07 (1.94e+07) + | 3.83e+06 (2.93e+06) + | 1.58e+07 (1.19e+07) + | 2.27e+06 (2.21e+06) = | 4.69e+06 (3.25e+06) + |
| CEC14_F20: Hybrid Function 4_30D | 5.72e+04 (3.12e+04) | 1.35e+05 (4.06e+04) + | 7.08e+04 (3.39e+04) = | 9.86e+04 (4.81e+04) + | 7.17e+04 (5.07e+04) = | 6.10e+04 (3.81e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 2.66e+04 (1.20e+04) | 3.32e+05 (4.60e+05) + | 3.17e+04 (1.13e+04) = | 7.04e+04 (2.15e+04) + | 3.59e+04 (2.56e+04) = | 2.88e+04 (2.21e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 2.86e+03 (4.90e+02) | 4.59e+03 (1.27e+03) + | 3.06e+03 (7.08e+02) = | 3.40e+03 (9.24e+02) + | 3.07e+03 (6.18e+02) = | 2.98e+03 (4.35e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (2.27e-12) | 2.52e+03 (1.86e+00) + | 2.52e+03 (1.04e-08) + | 2.54e+03 (4.94e+00) + | 2.52e+03 (1.91e-06) + | 2.52e+03 (3.34e-04) + |
| CEC14_F24: Composition Function 2_30D | 2.65e+03 (1.04e+01) | 2.60e+03 (2.06e-02) - | 2.65e+03 (6.83e+00) = | 2.64e+03 (5.90e+00) = | 2.64e+03 (4.63e+00) = | 2.65e+03 (5.66e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.73e+03 (9.56e+00) | 2.71e+03 (4.63e+00) - | 2.73e+03 (7.41e+00) = | 2.72e+03 (7.46e+00) = | 2.71e+03 (1.08e+01) - | 2.73e+03 (1.36e+01) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (2.43e-01) | 2.70e+03 (7.48e+01) = | 2.70e+03 (2.38e-01) = | 2.70e+03 (1.72e-01) = | 2.70e+03 (2.24e-01) = | 2.70e+03 (7.53e+01) = |
| CEC14_F27: Composition Function 5_30D | 3.53e+03 (1.21e+02) | 3.28e+03 (7.85e+01) - | 3.52e+03 (6.83e+01) = | 3.38e+03 (1.10e+02) - | 3.34e+03 (8.93e+01) - | 3.60e+03 (1.06e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.80e+03 (1.46e+02) | 3.76e+03 (1.07e+02) = | 3.76e+03 (1.89e+02) = | 3.87e+03 (2.55e+02) = | 3.80e+03 (1.57e+02) = | 3.90e+03 (2.46e+02) = |
| CEC14_F29: Composition Function 7_30D | 1.08e+04 (6.92e+03) | 7.91e+05 (4.50e+06) + | 1.12e+04 (1.11e+04) = | 2.14e+06 (6.66e+06) + | 1.45e+04 (8.47e+04) = | 1.24e+04 (1.10e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 3.00e+02 (2.37e+02) | 3.01e+08 (4.36e+08) + | 2.85e+02 (2.67e+02) = | 2.16e+06 (4.70e+06) + | 2.05e+02 (1.05e+01) - | 2.38e+02 (1.38e+02) = |
| CEC14_F30: Composition Function 8_30D | 4.73e+04 (1.11e+05) | 2.44e+07 (2.92e+07) + | 2.84e+05 (4.56e+05) + | 7.57e+06 (1.09e+07) + | 2.93e+05 (5.50e+05) + | 1.50e+05 (2.26e+05) = |
| CEC14_F3: Rotated Discus Function_30D | 9.53e+02 (3.11e+03) | 1.03e+04 (6.58e+03) + | 2.20e+03 (5.30e+03) = | 9.98e+03 (1.38e+04) + | 2.30e+03 (3.39e+03) = | 1.95e+03 (5.67e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 4.79e+02 (3.56e+01) | 5.63e+02 (4.44e+01) + | 4.89e+02 (6.96e+01) = | 5.63e+02 (4.14e+01) + | 5.36e+02 (3.85e+01) = | 5.21e+02 (6.17e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (5.73e-02) | 5.21e+02 (7.24e-02) + | 5.21e+02 (9.01e-02) = | 5.21e+02 (4.95e-02) + | 5.21e+02 (5.85e-02) + | 5.21e+02 (6.28e-02) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.20e+02 (4.21e+00) | 6.11e+02 (2.80e+00) - | 6.20e+02 (6.10e+00) = | 6.12e+02 (4.19e+00) - | 6.13e+02 (3.67e+00) - | 6.23e+02 (5.04e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (5.05e-02) | 7.04e+02 (5.45e+00) + | 7.00e+02 (5.99e-02) = | 7.01e+02 (5.31e-01) + | 7.00e+02 (1.91e-02) = | 7.00e+02 (1.48e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.86e+02 (3.86e+01) | 8.68e+02 (4.09e+01) = | 8.84e+02 (3.26e+01) = | 8.46e+02 (1.68e+01) - | 8.47e+02 (2.06e+01) - | 8.77e+02 (2.44e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.01e+03 (5.17e+01) | 9.76e+02 (3.98e+01) = | 9.98e+02 (2.04e+01) = | 9.68e+02 (2.50e+01) - | 9.63e+02 (2.24e+01) - | 1.01e+03 (4.25e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 10 | 5 |
| ILSM-lin | 3 | 27 | 0 |
| ILSM-lin-noMem | 14 | 12 | 4 |
| ILSM-noMem | 4 | 18 | 8 |
| ILSM-noUpd | 4 | 26 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.8 |
| ILSMGWO | 2.833 |
| ILSM-lin | 3.267 |
| ILSM-noUpd | 3.667 |
| ILSM-lin-noMem | 4.133 |
| GWO | 4.3 |

Friedman chi2 = 17.64, p = 0.003436; Iman-Davenport F = 3.864, p = 0.002567; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.03333 | -0.06901 | 0.945 | 0.945 | False |
| ILSM-lin | 0.4333 | 0.8971 | 0.3697 | 0.7393 | False |
| ILSM-noUpd | 0.8333 | 1.725 | 0.0845 | 0.2535 | False |
| ILSM-lin-noMem | 1.3 | 2.691 | 0.007118 | 0.02847 | True |
| GWO | 1.467 | 3.036 | 0.002395 | 0.01198 | True |
