# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 1.31e+04 (2.40e+03) | 1.35e+04 (6.02e+03) = | 1.04e+04 (6.27e+03) = | 9.85e+03 (5.07e+03) = | 1.01e+04 (5.32e+03) = | 8.04e+03 (3.97e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.52e+04 (7.55e+02) | 1.47e+04 (2.58e+03) = | 1.51e+04 (3.81e+02) = | 1.48e+04 (9.76e+02) = | 1.50e+04 (7.64e+02) = | 1.46e+04 (1.55e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (5.17e-01) | 1.20e+03 (4.16e-01) = | 1.20e+03 (3.71e-01) = | 1.20e+03 (4.07e-01) = | 1.20e+03 (4.26e-01) = | 1.20e+03 (4.15e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.32e-01) | 1.30e+03 (1.41e-01) = | 1.30e+03 (1.11e-01) = | 1.30e+03 (9.59e-02) = | 1.30e+03 (1.30e-01) = | 1.30e+03 (1.08e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (9.38e-02) | 1.40e+03 (6.55e-01) = | 1.40e+03 (7.54e+00) = | 1.41e+03 (1.30e+01) + | 1.40e+03 (8.65e-02) = | 1.40e+03 (6.22e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.63e+03 (7.77e+01) | 1.60e+03 (5.70e+01) = | 1.84e+03 (4.38e+02) + | 2.00e+03 (4.74e+02) + | 1.56e+03 (5.34e+01) - | 1.79e+03 (2.39e+02) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (5.43e-01) | 1.62e+03 (5.18e-01) - | 1.62e+03 (8.61e-01) = | 1.62e+03 (5.11e-01) - | 1.62e+03 (5.31e-01) = | 1.62e+03 (6.47e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 2.20e+06 (1.52e+06) | 4.69e+06 (2.26e+06) + | 2.32e+06 (1.34e+06) = | 4.69e+06 (2.67e+06) + | 2.96e+06 (2.40e+06) = | 2.34e+06 (1.36e+06) = |
| CEC14_F18: Hybrid Function 2_50D | 1.33e+05 (2.35e+04) | 1.11e+06 (3.77e+05) + | 1.36e+05 (2.23e+04) = | 2.18e+05 (6.46e+04) + | 1.88e+05 (5.23e+04) + | 1.34e+05 (1.95e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 2.09e+03 (8.28e+02) | 4.43e+03 (1.45e+04) + | 2.27e+03 (1.23e+03) = | 2.91e+03 (5.47e+03) = | 2.23e+03 (7.41e+03) = | 2.37e+03 (1.52e+03) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 4.56e+07 (2.80e+07) | 8.23e+07 (4.19e+07) + | 6.27e+07 (2.61e+07) = | 6.97e+07 (4.14e+07) + | 5.14e+07 (2.95e+07) = | 4.79e+07 (3.04e+07) = |
| CEC14_F20: Hybrid Function 4_50D | 1.85e+05 (4.21e+04) | 2.55e+05 (9.90e+04) + | 1.92e+05 (6.21e+04) = | 2.69e+05 (6.64e+05) + | 2.48e+05 (9.17e+04) + | 1.97e+05 (5.64e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 1.97e+06 (1.92e+06) | 4.20e+06 (4.71e+06) + | 2.68e+06 (4.68e+06) = | 8.44e+06 (6.43e+06) + | 1.84e+06 (2.75e+06) = | 2.12e+06 (1.54e+06) = |
| CEC14_F22: Hybrid Function 6_50D | 5.37e+03 (1.07e+03) | 7.26e+03 (1.67e+03) + | 5.59e+03 (1.06e+03) = | 6.60e+03 (9.13e+02) + | 6.76e+03 (1.76e+03) + | 5.10e+03 (1.27e+03) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (5.17e+00) | 2.54e+03 (1.75e+00) - | 2.55e+03 (5.23e+00) + | 2.56e+03 (1.07e+01) + | 2.55e+03 (5.94e+00) = | 2.54e+03 (4.52e+00) = |
| CEC14_F24: Composition Function 2_50D | 2.72e+03 (1.16e+01) | 2.70e+03 (2.38e+01) - | 2.73e+03 (1.22e+01) + | 2.74e+03 (9.24e+00) + | 2.72e+03 (4.98e+00) = | 2.73e+03 (1.12e+01) = |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (7.09e+00) | 2.74e+03 (6.32e+00) - | 2.76e+03 (1.39e+01) = | 2.75e+03 (9.97e+00) = | 2.73e+03 (5.28e+00) - | 2.76e+03 (1.06e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.70e+03 (1.92e-01) | 2.70e+03 (1.75e-01) = | 2.70e+03 (2.56e-01) = | 2.70e+03 (1.89e+00) = | 2.70e+03 (1.57e-01) = | 2.70e+03 (1.78e-01) = |
| CEC14_F27: Composition Function 5_50D | 4.00e+03 (1.67e+02) | 3.81e+03 (1.49e+02) - | 4.05e+03 (1.41e+02) = | 3.97e+03 (1.28e+02) = | 3.73e+03 (1.41e+02) - | 3.98e+03 (1.29e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.42e+03 (2.93e+02) | 5.22e+03 (1.21e+03) + | 4.61e+03 (5.78e+02) = | 5.27e+03 (8.22e+02) + | 4.69e+03 (4.28e+02) = | 4.64e+03 (3.64e+02) = |
| CEC14_F29: Composition Function 7_50D | 1.52e+07 (1.48e+07) | 2.88e+07 (7.74e+07) = | 4.36e+07 (4.03e+07) + | 8.79e+07 (1.39e+08) + | 2.73e+07 (5.37e+07) = | 2.83e+07 (2.45e+07) = |
| CEC14_F2: Rotated Bent Cigar Function_50D | 1.18e+09 (4.14e+08) | 2.57e+09 (1.75e+09) + | 3.15e+09 (9.77e+08) + | 3.37e+09 (1.94e+09) + | 6.27e+08 (4.27e+08) - | 1.70e+09 (9.06e+08) + |
| CEC14_F30: Composition Function 8_50D | 1.33e+08 (8.00e+07) | 3.85e+08 (2.42e+08) + | 1.59e+08 (1.04e+08) = | 5.48e+08 (2.68e+08) + | 1.09e+08 (9.46e+07) = | 1.31e+08 (7.15e+07) = |
| CEC14_F3: Rotated Discus Function_50D | 6.36e+04 (2.30e+04) | 4.80e+04 (1.18e+04) - | 5.96e+04 (1.42e+04) = | 5.85e+04 (3.44e+04) = | 5.34e+04 (2.29e+04) = | 5.60e+04 (1.87e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 8.56e+02 (1.37e+02) | 7.99e+02 (1.99e+02) = | 1.03e+03 (1.70e+02) + | 1.07e+03 (3.33e+02) + | 7.27e+02 (6.97e+01) - | 9.53e+02 (1.53e+02) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.58e-02) | 5.21e+02 (5.78e-02) = | 5.21e+02 (6.38e-02) = | 5.21e+02 (4.54e-02) = | 5.21e+02 (4.59e-02) = | 5.21e+02 (5.01e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.39e+02 (5.44e+00) | 6.31e+02 (4.24e+00) - | 6.42e+02 (4.43e+00) = | 6.37e+02 (4.13e+00) = | 6.29e+02 (2.89e+00) - | 6.39e+02 (5.99e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.14e+02 (7.88e+00) | 7.20e+02 (1.08e+01) = | 7.33e+02 (8.88e+00) + | 7.42e+02 (1.24e+01) + | 7.08e+02 (4.58e+00) - | 7.20e+02 (1.03e+01) = |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.71e+02 (4.91e+01) | 9.67e+02 (6.31e+01) = | 9.90e+02 (3.84e+01) = | 9.94e+02 (5.07e+01) = | 9.57e+02 (3.19e+01) = | 9.77e+02 (3.97e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.13e+03 (4.95e+01) | 1.14e+03 (1.26e+02) = | 1.16e+03 (4.47e+01) = | 1.15e+03 (6.33e+01) = | 1.14e+03 (7.46e+01) = | 1.15e+03 (4.96e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 13 | 7 |
| ILSM-lin | 7 | 23 | 0 |
| ILSM-lin-noMem | 16 | 13 | 1 |
| ILSM-noMem | 3 | 20 | 7 |
| ILSM-noUpd | 2 | 28 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.6 |
| ILSMGWO | 2.9 |
| ILSM-noUpd | 3 |
| GWO | 3.7 |
| ILSM-lin | 4.067 |
| ILSM-lin-noMem | 4.733 |

Friedman chi2 = 28.3, p = 3.173e-05; Iman-Davenport F = 6.745, p = 1.109e-05; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.3 | -0.6211 | 0.5346 | 1 | False |
| ILSM-noUpd | 0.1 | 0.207 | 0.836 | 1 | False |
| GWO | 0.8 | 1.656 | 0.09769 | 0.2931 | False |
| ILSM-lin | 1.167 | 2.415 | 0.01573 | 0.0629 | False |
| ILSM-lin-noMem | 1.833 | 3.795 | 0.0001474 | 0.0007371 | True |
