# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 1.36e+04 (2.61e+03) | 8.29e+03 (6.57e+03) = | 7.51e+03 (6.59e+03) = | 8.46e+03 (5.93e+03) = | 6.67e+03 (1.66e+03) - | 5.48e+03 (7.64e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.52e+04 (4.57e+02) | 1.47e+04 (9.73e+02) = | 1.49e+04 (8.85e+02) = | 1.45e+04 (4.90e+03) = | 1.45e+04 (1.53e+03) - | 1.46e+04 (4.79e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (4.50e-01) | 1.20e+03 (4.49e-01) = | 1.20e+03 (3.63e-01) = | 1.20e+03 (3.81e-01) = | 1.20e+03 (2.33e-01) = | 1.20e+03 (4.32e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.56e-01) | 1.30e+03 (1.31e-01) = | 1.30e+03 (9.11e-02) = | 1.30e+03 (1.47e-01) = | 1.30e+03 (1.22e-01) = | 1.30e+03 (1.46e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (6.12e-02) | 1.40e+03 (6.59e-01) = | 1.40e+03 (6.40e-02) = | 1.40e+03 (5.47e-01) = | 1.40e+03 (3.77e-01) = | 1.40e+03 (7.65e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.57e+03 (3.08e+01) | 1.55e+03 (5.22e+01) = | 1.63e+03 (9.97e+01) + | 1.64e+03 (1.62e+02) + | 1.53e+03 (1.49e+01) - | 1.61e+03 (6.83e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (6.88e-01) | 1.62e+03 (8.61e-01) = | 1.62e+03 (7.21e-01) = | 1.62e+03 (5.67e-01) = | 1.62e+03 (4.07e-01) = | 1.62e+03 (6.32e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 1.27e+06 (7.97e+05) | 3.10e+06 (2.32e+06) + | 1.66e+06 (9.52e+05) = | 2.55e+06 (1.81e+06) + | 1.84e+06 (1.93e+06) = | 1.51e+06 (1.16e+06) = |
| CEC14_F18: Hybrid Function 2_50D | 1.28e+05 (4.07e+04) | 6.03e+05 (3.12e+05) + | 1.22e+05 (2.98e+04) = | 1.88e+05 (7.00e+04) + | 1.81e+05 (6.08e+04) + | 1.30e+05 (4.03e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.97e+03 (1.55e+02) | 3.35e+03 (7.59e+03) + | 2.03e+03 (1.75e+03) = | 6.02e+03 (9.90e+03) + | 2.03e+03 (4.88e+02) = | 2.00e+03 (1.72e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 1.74e+07 (1.17e+07) | 6.01e+07 (3.45e+07) + | 3.36e+07 (1.98e+07) + | 6.45e+07 (3.41e+07) + | 2.59e+07 (1.05e+07) = | 2.58e+07 (1.38e+07) = |
| CEC14_F20: Hybrid Function 4_50D | 1.62e+05 (5.92e+04) | 2.70e+05 (8.78e+04) + | 1.78e+05 (4.28e+04) = | 2.48e+05 (7.45e+04) + | 2.40e+05 (9.10e+04) + | 1.64e+05 (4.05e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 9.86e+05 (8.78e+05) | 3.36e+06 (2.73e+06) + | 1.14e+06 (1.07e+06) = | 3.71e+06 (3.22e+06) + | 1.45e+06 (1.09e+06) = | 1.06e+06 (1.04e+06) = |
| CEC14_F22: Hybrid Function 6_50D | 4.56e+03 (7.72e+02) | 7.02e+03 (1.32e+03) + | 5.04e+03 (8.60e+02) = | 6.13e+03 (1.16e+03) + | 6.20e+03 (2.31e+03) + | 4.66e+03 (1.13e+03) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (1.55e+00) | 2.54e+03 (2.16e-01) = | 2.54e+03 (2.67e+00) + | 2.55e+03 (7.19e+00) + | 2.54e+03 (2.08e+00) = | 2.54e+03 (2.15e+00) + |
| CEC14_F24: Composition Function 2_50D | 2.71e+03 (1.04e+01) | 2.66e+03 (6.04e+00) - | 2.72e+03 (9.23e+00) + | 2.73e+03 (1.61e+01) + | 2.70e+03 (6.53e+00) - | 2.72e+03 (8.61e+00) = |
| CEC14_F25: Composition Function 3_50D | 2.76e+03 (1.04e+01) | 2.73e+03 (6.98e+00) - | 2.75e+03 (1.18e+01) = | 2.74e+03 (1.08e+01) - | 2.72e+03 (5.53e+00) - | 2.76e+03 (1.18e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.70e+03 (2.06e-01) | 2.70e+03 (1.43e-01) = | 2.70e+03 (1.47e-01) = | 2.70e+03 (1.69e-01) = | 2.70e+03 (1.75e-01) = | 2.70e+03 (2.87e-01) = |
| CEC14_F27: Composition Function 5_50D | 4.02e+03 (1.80e+02) | 3.68e+03 (1.63e+02) - | 3.99e+03 (1.08e+02) = | 3.81e+03 (1.23e+02) - | 3.58e+03 (1.24e+02) - | 4.02e+03 (1.57e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.33e+03 (1.98e+02) | 4.70e+03 (1.18e+03) + | 4.49e+03 (3.66e+02) = | 5.11e+03 (9.77e+02) + | 4.34e+03 (5.13e+02) = | 4.46e+03 (4.05e+02) = |
| CEC14_F29: Composition Function 7_50D | 3.85e+06 (3.90e+06) | 2.38e+07 (2.42e+07) + | 6.62e+06 (1.64e+07) = | 5.81e+07 (7.16e+07) + | 4.51e+06 (1.12e+07) = | 4.67e+06 (5.21e+06) = |
| CEC14_F2: Rotated Bent Cigar Function_50D | 1.14e+08 (9.32e+07) | 2.04e+09 (1.36e+09) + | 5.01e+08 (4.12e+08) + | 2.03e+09 (9.60e+08) + | 5.57e+07 (5.79e+07) - | 3.47e+08 (3.65e+08) + |
| CEC14_F30: Composition Function 8_50D | 4.45e+07 (2.96e+07) | 1.77e+08 (1.94e+08) + | 5.78e+07 (5.19e+07) = | 2.05e+08 (2.15e+08) + | 3.55e+07 (2.36e+07) = | 4.53e+07 (2.63e+07) = |
| CEC14_F3: Rotated Discus Function_50D | 5.49e+04 (1.79e+04) | 3.61e+04 (1.13e+04) - | 4.45e+04 (2.45e+04) = | 5.56e+04 (2.08e+04) = | 4.98e+04 (2.42e+04) = | 4.31e+04 (2.36e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 6.95e+02 (9.70e+01) | 7.17e+02 (1.04e+02) = | 7.87e+02 (1.09e+02) + | 8.08e+02 (1.44e+02) + | 6.21e+02 (7.40e+01) - | 7.32e+02 (1.09e+02) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (5.63e-02) | 5.21e+02 (4.75e-02) = | 5.21e+02 (6.23e-02) = | 5.21e+02 (4.07e-02) = | 5.21e+02 (3.26e-02) = | 5.21e+02 (4.42e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.38e+02 (4.62e+00) | 6.29e+02 (4.83e+00) - | 6.40e+02 (4.62e+00) = | 6.32e+02 (5.01e+00) - | 6.23e+02 (4.05e+00) - | 6.39e+02 (6.26e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.02e+02 (7.21e-01) | 7.15e+02 (7.60e+00) + | 7.06e+02 (3.01e+00) + | 7.17e+02 (9.71e+00) + | 7.02e+02 (7.63e-01) = | 7.05e+02 (3.94e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.49e+02 (4.00e+01) | 9.60e+02 (2.37e+01) = | 9.71e+02 (2.44e+01) = | 9.46e+02 (3.45e+01) = | 9.13e+02 (1.83e+01) - | 9.55e+02 (3.59e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.10e+03 (2.71e+01) | 1.08e+03 (5.80e+01) = | 1.11e+03 (3.14e+01) = | 1.10e+03 (5.75e+01) = | 1.06e+03 (8.14e+01) = | 1.10e+03 (5.41e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 12 | 13 | 5 |
| ILSM-lin | 7 | 23 | 0 |
| ILSM-lin-noMem | 16 | 11 | 3 |
| ILSM-noMem | 3 | 17 | 10 |
| ILSM-noUpd | 4 | 25 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.6 |
| ILSMGWO | 3 |
| ILSM-noUpd | 3.033 |
| ILSM-lin | 3.8 |
| GWO | 3.967 |
| ILSM-lin-noMem | 4.6 |

Friedman chi2 = 23.96, p = 0.0002208; Iman-Davenport F = 5.513, p = 0.0001118; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.4 | -0.8281 | 0.4076 | 0.8153 | False |
| ILSM-noUpd | 0.03333 | 0.06901 | 0.945 | 0.945 | False |
| ILSM-lin | 0.8 | 1.656 | 0.09769 | 0.2931 | False |
| GWO | 0.9667 | 2.001 | 0.04537 | 0.1815 | False |
| ILSM-lin-noMem | 1.6 | 3.312 | 0.0009253 | 0.004626 | True |
