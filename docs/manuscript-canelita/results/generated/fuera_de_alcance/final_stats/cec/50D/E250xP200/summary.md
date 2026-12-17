# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 7.77e+03 (8.55e+03) | 6.33e+03 (9.24e+02) = | 7.03e+03 (3.01e+03) = | 6.37e+03 (1.29e+03) = | 4.42e+03 (7.35e+02) - | 5.82e+03 (1.00e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.52e+04 (6.54e+02) | 8.73e+03 (7.95e+03) - | 1.52e+04 (5.89e+02) = | 9.59e+03 (4.76e+03) - | 1.47e+04 (3.85e+03) = | 1.11e+04 (8.21e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (5.00e-01) | 1.20e+03 (3.38e-01) = | 1.20e+03 (4.55e-01) = | 1.20e+03 (4.52e-01) = | 1.20e+03 (3.85e-01) = | 1.20e+03 (4.00e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.18e-01) | 1.30e+03 (1.12e-01) + | 1.30e+03 (1.23e-01) = | 1.30e+03 (1.40e-01) = | 1.30e+03 (1.38e-01) = | 1.30e+03 (1.23e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (5.52e-02) | 1.40e+03 (7.02e-01) + | 1.40e+03 (7.37e-02) = | 1.40e+03 (4.63e-01) = | 1.40e+03 (9.65e-02) = | 1.40e+03 (6.35e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.55e+03 (2.31e+01) | 1.56e+03 (6.12e+01) = | 1.57e+03 (4.38e+01) = | 1.58e+03 (3.86e+01) + | 1.53e+03 (1.52e+01) - | 1.60e+03 (9.02e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (8.00e-01) | 1.62e+03 (7.63e-01) = | 1.62e+03 (6.05e-01) = | 1.62e+03 (8.19e-01) = | 1.62e+03 (3.50e-01) = | 1.62e+03 (1.05e+00) = |
| CEC14_F17: Hybrid Function 1_50D | 4.09e+05 (3.22e+05) | 3.38e+06 (1.97e+06) + | 6.26e+05 (5.01e+05) = | 2.36e+06 (1.58e+06) + | 5.32e+05 (6.24e+05) = | 4.99e+05 (4.15e+05) = |
| CEC14_F18: Hybrid Function 2_50D | 1.28e+05 (3.34e+04) | 2.04e+05 (1.02e+05) + | 1.27e+05 (2.81e+04) = | 1.76e+05 (5.50e+04) + | 1.83e+05 (5.77e+04) + | 1.32e+05 (2.96e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.96e+03 (6.11e+01) | 3.02e+03 (6.56e+03) + | 2.00e+03 (1.93e+02) = | 2.09e+03 (1.50e+03) = | 1.96e+03 (1.13e+02) = | 1.97e+03 (1.56e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 6.97e+06 (3.77e+06) | 5.49e+07 (4.32e+07) + | 1.15e+07 (6.23e+06) + | 3.06e+07 (1.91e+07) + | 7.13e+06 (3.10e+06) = | 1.14e+07 (7.42e+06) + |
| CEC14_F20: Hybrid Function 4_50D | 1.36e+05 (3.30e+04) | 2.60e+05 (8.85e+04) + | 1.67e+05 (6.70e+04) = | 2.41e+05 (8.63e+04) + | 2.11e+05 (6.66e+04) + | 1.38e+05 (4.24e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 3.47e+05 (2.45e+05) | 1.83e+06 (2.61e+06) + | 6.77e+05 (5.59e+05) = | 1.30e+06 (1.53e+06) + | 5.35e+05 (5.97e+05) = | 4.92e+05 (3.95e+05) = |
| CEC14_F22: Hybrid Function 6_50D | 4.46e+03 (8.55e+02) | 7.20e+03 (1.10e+03) + | 4.89e+03 (9.09e+02) = | 5.75e+03 (1.13e+03) + | 5.23e+03 (1.08e+03) = | 4.41e+03 (1.18e+03) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (1.20e-02) | 2.54e+03 (3.44e-01) + | 2.54e+03 (1.51e-01) + | 2.54e+03 (4.62e+00) + | 2.54e+03 (3.24e-02) = | 2.54e+03 (2.98e-01) + |
| CEC14_F24: Composition Function 2_50D | 2.71e+03 (8.86e+00) | 2.60e+03 (1.13e-01) - | 2.71e+03 (9.48e+00) + | 2.72e+03 (9.84e+00) + | 2.70e+03 (7.03e+00) = | 2.72e+03 (1.28e+01) + |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (1.37e+01) | 2.73e+03 (5.86e+00) - | 2.75e+03 (1.72e+01) = | 2.73e+03 (6.78e+00) - | 2.72e+03 (6.25e+00) - | 2.76e+03 (1.34e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.80e+03 (1.00e+02) | 2.70e+03 (1.00e+02) = | 2.80e+03 (1.00e+02) = | 2.70e+03 (1.02e+02) = | 2.70e+03 (1.00e+02) = | 2.80e+03 (1.00e+02) = |
| CEC14_F27: Composition Function 5_50D | 4.08e+03 (1.20e+02) | 3.65e+03 (1.25e+02) - | 4.12e+03 (1.50e+02) = | 3.78e+03 (1.53e+02) - | 3.63e+03 (1.52e+02) - | 4.14e+03 (1.00e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.47e+03 (5.36e+02) | 4.49e+03 (6.21e+02) = | 4.43e+03 (5.74e+02) = | 4.88e+03 (7.37e+02) + | 4.45e+03 (6.27e+02) = | 4.73e+03 (5.00e+02) = |
| CEC14_F29: Composition Function 7_50D | 1.22e+05 (1.09e+05) | 6.29e+06 (2.07e+07) + | 3.77e+05 (5.30e+05) + | 5.46e+07 (6.79e+07) + | 6.04e+05 (1.24e+06) + | 4.10e+05 (3.71e+05) + |
| CEC14_F2: Rotated Bent Cigar Function_50D | 2.68e+04 (9.06e+04) | 1.51e+09 (9.69e+08) + | 7.01e+05 (1.74e+06) + | 5.31e+08 (6.68e+08) + | 1.78e+04 (2.29e+04) = | 3.15e+07 (7.49e+07) + |
| CEC14_F30: Composition Function 8_50D | 3.62e+06 (2.62e+06) | 1.49e+08 (1.44e+08) + | 6.72e+06 (9.09e+06) + | 5.25e+07 (5.93e+07) + | 5.74e+06 (5.53e+06) = | 6.29e+06 (4.39e+06) + |
| CEC14_F3: Rotated Discus Function_50D | 1.91e+04 (1.74e+04) | 3.18e+04 (7.07e+03) + | 2.49e+04 (1.87e+04) = | 5.80e+04 (2.38e+04) + | 4.97e+04 (2.97e+04) + | 2.51e+04 (1.34e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.68e+02 (4.75e+01) | 7.04e+02 (1.80e+02) + | 6.19e+02 (6.88e+01) + | 7.64e+02 (1.30e+02) + | 5.67e+02 (4.41e+01) = | 6.35e+02 (8.66e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.28e-02) | 5.21e+02 (6.36e-02) = | 5.21e+02 (5.66e-02) = | 5.21e+02 (5.09e-02) = | 5.21e+02 (4.93e-02) = | 5.21e+02 (4.69e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.43e+02 (4.01e+00) | 6.25e+02 (6.78e+00) - | 6.42e+02 (6.34e+00) = | 6.29e+02 (4.00e+00) - | 6.24e+02 (4.19e+00) - | 6.44e+02 (5.57e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (2.97e-01) | 7.18e+02 (1.04e+01) + | 7.01e+02 (4.37e-01) + | 7.09e+02 (8.41e+00) + | 7.00e+02 (1.68e-01) = | 7.01e+02 (1.12e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.81e+02 (3.01e+01) | 9.55e+02 (4.63e+01) = | 9.76e+02 (3.83e+01) = | 9.26e+02 (2.65e+01) - | 9.01e+02 (3.57e+01) - | 9.84e+02 (6.02e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.14e+03 (4.25e+01) | 1.08e+03 (7.71e+01) = | 1.14e+03 (6.77e+01) = | 1.06e+03 (4.67e+01) - | 1.03e+03 (2.95e+01) - | 1.14e+03 (7.11e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 16 | 9 | 5 |
| ILSM-lin | 8 | 22 | 0 |
| ILSM-lin-noMem | 16 | 8 | 6 |
| ILSM-noMem | 4 | 19 | 7 |
| ILSM-noUpd | 9 | 20 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSMGWO | 2.9 |
| ILSM-noUpd | 3.633 |
| ILSM-lin | 3.633 |
| ILSM-lin-noMem | 4.1 |
| GWO | 4.333 |

Friedman chi2 = 22.8, p = 0.0003686; Iman-Davenport F = 5.198, p = 0.0002032; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5 | -1.035 | 0.3006 | 0.3869 | False |
| ILSM-noUpd | 0.7333 | 1.518 | 0.129 | 0.3869 | False |
| ILSM-lin | 0.7333 | 1.518 | 0.129 | 0.3869 | False |
| ILSM-lin-noMem | 1.2 | 2.484 | 0.01298 | 0.05193 | False |
| GWO | 1.433 | 2.967 | 0.003004 | 0.01502 | True |
