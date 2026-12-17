# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 1.31e+04 (4.52e+03) | 7.82e+03 (6.48e+03) = | 7.57e+03 (6.10e+03) = | 6.95e+03 (1.65e+03) - | 4.55e+03 (9.65e+02) - | 5.29e+03 (8.62e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.51e+04 (4.51e+02) | 1.20e+04 (7.08e+03) = | 1.53e+04 (4.60e+02) = | 9.49e+03 (5.67e+03) - | 1.46e+04 (1.51e+03) - | 1.26e+04 (7.22e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (4.18e-01) | 1.20e+03 (3.97e-01) = | 1.20e+03 (3.91e-01) = | 1.20e+03 (3.92e-01) = | 1.20e+03 (2.85e-01) = | 1.20e+03 (3.99e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.05e-01) | 1.30e+03 (1.97e-01) = | 1.30e+03 (1.47e-01) = | 1.30e+03 (2.08e-01) = | 1.30e+03 (1.21e-01) = | 1.30e+03 (1.39e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (6.59e-02) | 1.40e+03 (6.37e-01) = | 1.40e+03 (6.49e-02) = | 1.40e+03 (4.02e-01) = | 1.40e+03 (4.60e-01) + | 1.40e+03 (6.05e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.55e+03 (1.77e+01) | 1.57e+03 (4.86e+01) = | 1.57e+03 (4.09e+01) = | 1.63e+03 (1.20e+02) + | 1.53e+03 (1.57e+01) - | 1.58e+03 (6.13e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (6.54e-01) | 1.62e+03 (5.12e-01) - | 1.62e+03 (6.42e-01) = | 1.62e+03 (6.95e-01) - | 1.62e+03 (4.90e-01) = | 1.62e+03 (8.39e-01) - |
| CEC14_F17: Hybrid Function 1_50D | 6.65e+05 (4.83e+05) | 3.09e+06 (2.84e+06) + | 9.42e+05 (6.96e+05) = | 2.58e+06 (2.30e+06) + | 1.61e+06 (1.19e+06) + | 7.95e+05 (8.66e+05) = |
| CEC14_F18: Hybrid Function 2_50D | 1.24e+05 (3.08e+04) | 2.92e+05 (1.31e+05) + | 1.26e+05 (3.40e+04) = | 1.94e+05 (4.22e+04) + | 1.86e+05 (4.79e+04) + | 1.27e+05 (3.79e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.95e+03 (7.45e+01) | 4.12e+03 (5.90e+03) + | 1.99e+03 (3.88e+02) = | 2.20e+03 (1.78e+03) + | 1.96e+03 (1.39e+02) = | 1.99e+03 (3.03e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 1.07e+07 (8.10e+06) | 5.21e+07 (3.39e+07) + | 1.91e+07 (1.13e+07) + | 4.45e+07 (2.39e+07) + | 1.38e+07 (8.46e+06) = | 1.60e+07 (1.22e+07) = |
| CEC14_F20: Hybrid Function 4_50D | 1.60e+05 (3.74e+04) | 2.28e+05 (5.34e+04) + | 1.69e+05 (4.83e+04) = | 2.54e+05 (9.50e+04) + | 2.34e+05 (8.63e+04) + | 1.57e+05 (3.27e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 5.47e+05 (5.76e+05) | 2.63e+06 (2.74e+06) + | 7.70e+05 (6.68e+05) = | 1.61e+06 (9.82e+05) + | 6.57e+05 (6.43e+05) = | 5.08e+05 (5.44e+05) = |
| CEC14_F22: Hybrid Function 6_50D | 4.65e+03 (9.22e+02) | 7.08e+03 (1.38e+03) + | 5.06e+03 (9.42e+02) = | 5.92e+03 (1.02e+03) + | 4.93e+03 (8.13e+02) = | 4.36e+03 (7.61e+02) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (3.88e-01) | 2.54e+03 (2.17e-01) = | 2.54e+03 (7.78e-01) + | 2.55e+03 (9.33e+00) + | 2.54e+03 (3.99e-01) = | 2.54e+03 (1.44e+00) + |
| CEC14_F24: Composition Function 2_50D | 2.71e+03 (1.15e+01) | 2.61e+03 (6.24e+00) - | 2.71e+03 (7.97e+00) = | 2.72e+03 (1.16e+01) = | 2.70e+03 (6.05e+00) - | 2.71e+03 (9.71e+00) = |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (1.18e+01) | 2.73e+03 (5.10e+00) - | 2.76e+03 (1.61e+01) = | 2.74e+03 (1.03e+01) - | 2.72e+03 (5.78e+00) - | 2.75e+03 (1.27e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.70e+03 (2.86e-01) | 2.70e+03 (1.92e-01) = | 2.70e+03 (2.79e-01) = | 2.70e+03 (1.34e-01) = | 2.70e+03 (2.34e-01) = | 2.70e+03 (2.34e-01) = |
| CEC14_F27: Composition Function 5_50D | 4.07e+03 (1.51e+02) | 3.63e+03 (1.27e+02) - | 4.06e+03 (1.26e+02) = | 3.78e+03 (1.56e+02) - | 3.53e+03 (1.01e+02) - | 4.07e+03 (1.74e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.47e+03 (4.06e+02) | 4.79e+03 (7.80e+02) = | 4.37e+03 (7.60e+02) = | 4.71e+03 (3.73e+02) = | 4.42e+03 (5.78e+02) = | 4.72e+03 (9.32e+02) = |
| CEC14_F29: Composition Function 7_50D | 5.60e+05 (6.31e+05) | 1.16e+07 (4.30e+07) + | 1.78e+06 (2.42e+06) + | 5.79e+07 (5.86e+07) + | 1.86e+06 (9.74e+06) = | 1.21e+06 (1.50e+06) = |
| CEC14_F2: Rotated Bent Cigar Function_50D | 6.26e+06 (8.06e+06) | 1.72e+09 (1.41e+09) + | 6.99e+07 (5.96e+07) + | 7.52e+08 (9.37e+08) + | 8.83e+05 (2.52e+06) - | 6.78e+07 (1.61e+08) + |
| CEC14_F30: Composition Function 8_50D | 9.54e+06 (1.29e+07) | 1.43e+08 (1.47e+08) + | 3.27e+07 (2.53e+07) + | 9.27e+07 (7.68e+07) + | 1.25e+07 (9.62e+06) = | 1.60e+07 (1.40e+07) = |
| CEC14_F3: Rotated Discus Function_50D | 4.06e+04 (2.69e+04) | 3.24e+04 (1.35e+04) = | 3.97e+04 (2.36e+04) = | 6.12e+04 (1.88e+04) + | 4.88e+04 (2.13e+04) = | 2.68e+04 (2.03e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 6.20e+02 (5.84e+01) | 7.02e+02 (1.61e+02) = | 6.98e+02 (7.55e+01) + | 7.71e+02 (1.13e+02) + | 5.85e+02 (5.70e+01) = | 6.70e+02 (1.03e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (3.56e-02) | 5.21e+02 (6.31e-02) = | 5.21e+02 (4.78e-02) = | 5.21e+02 (3.50e-02) = | 5.21e+02 (5.49e-02) = | 5.21e+02 (3.55e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.40e+02 (4.87e+00) | 6.26e+02 (3.88e+00) - | 6.42e+02 (5.41e+00) = | 6.30e+02 (6.41e+00) - | 6.22e+02 (3.47e+00) - | 6.44e+02 (6.84e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.01e+02 (1.98e-01) | 7.16e+02 (8.30e+00) + | 7.02e+02 (1.53e+00) + | 7.11e+02 (1.11e+01) + | 7.01e+02 (4.39e-01) - | 7.02e+02 (1.35e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.54e+02 (3.63e+01) | 9.38e+02 (3.89e+01) = | 9.64e+02 (4.11e+01) = | 9.36e+02 (3.13e+01) = | 8.91e+02 (2.48e+01) - | 9.62e+02 (3.25e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.12e+03 (5.74e+01) | 1.09e+03 (6.43e+01) = | 1.12e+03 (5.03e+01) = | 1.07e+03 (3.15e+01) - | 1.03e+03 (6.04e+01) - | 1.12e+03 (3.85e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 14 | 5 |
| ILSM-lin | 7 | 23 | 0 |
| ILSM-lin-noMem | 15 | 8 | 7 |
| ILSM-noMem | 4 | 15 | 11 |
| ILSM-noUpd | 5 | 23 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.633 |
| ILSMGWO | 2.9 |
| ILSM-noUpd | 3.3 |
| ILSM-lin | 3.733 |
| ILSM-lin-noMem | 4.067 |
| GWO | 4.367 |

Friedman chi2 = 19.52, p = 0.001535; Iman-Davenport F = 4.339, p = 0.00104; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.2667 | -0.5521 | 0.5809 | 0.8153 | False |
| ILSM-noUpd | 0.4 | 0.8281 | 0.4076 | 0.8153 | False |
| ILSM-lin | 0.8333 | 1.725 | 0.0845 | 0.2535 | False |
| ILSM-lin-noMem | 1.167 | 2.415 | 0.01573 | 0.0629 | False |
| GWO | 1.467 | 3.036 | 0.002395 | 0.01198 | True |
