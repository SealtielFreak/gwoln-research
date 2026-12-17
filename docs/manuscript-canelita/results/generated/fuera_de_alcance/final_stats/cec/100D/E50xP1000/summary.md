# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 2.30e+04 (1.49e+04) | 1.94e+04 (1.36e+04) = | 1.78e+04 (6.50e+03) = | 2.02e+04 (3.57e+03) = | 1.87e+04 (3.75e+03) = | 1.65e+04 (3.14e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.28e+04 (6.86e+02) | 3.20e+04 (1.01e+04) = | 3.26e+04 (1.05e+03) = | 3.20e+04 (8.60e+03) = | 3.26e+04 (1.21e+03) = | 3.15e+04 (9.77e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (3.02e-01) | 1.20e+03 (4.02e-01) = | 1.20e+03 (4.32e-01) = | 1.20e+03 (3.82e-01) = | 1.20e+03 (3.62e-01) = | 1.20e+03 (3.45e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.11e-01) | 1.30e+03 (1.17e-01) + | 1.30e+03 (1.69e-01) = | 1.30e+03 (2.31e+00) = | 1.30e+03 (1.52e-01) = | 1.30e+03 (1.62e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.43e+03 (1.94e+01) | 1.44e+03 (1.96e+01) = | 1.47e+03 (2.61e+01) + | 1.49e+03 (2.84e+01) + | 1.41e+03 (2.29e+01) - | 1.46e+03 (2.04e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 8.34e+03 (4.06e+03) | 4.91e+03 (3.20e+03) = | 2.73e+04 (1.96e+04) + | 5.06e+04 (5.01e+04) + | 4.58e+03 (3.33e+03) - | 1.32e+04 (1.18e+04) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (4.61e-01) | 1.65e+03 (4.88e-01) - | 1.65e+03 (5.71e-01) = | 1.65e+03 (6.60e-01) - | 1.65e+03 (6.79e-01) = | 1.65e+03 (7.16e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 1.65e+07 (6.74e+06) | 2.11e+07 (1.68e+07) = | 2.75e+07 (1.39e+07) + | 3.80e+07 (1.99e+07) + | 1.76e+07 (1.18e+07) = | 1.98e+07 (6.30e+06) = |
| CEC14_F18: Hybrid Function 2_100D | 3.20e+05 (1.32e+05) | 5.44e+06 (5.73e+06) + | 1.15e+06 (9.42e+05) + | 9.18e+06 (6.62e+06) + | 4.64e+05 (1.26e+05) + | 4.06e+05 (2.11e+05) = |
| CEC14_F19: Hybrid Function 3_100D | 7.62e+03 (3.13e+04) | 3.58e+04 (1.65e+05) = | 1.86e+04 (1.56e+05) = | 1.42e+05 (4.14e+05) + | 1.44e+04 (2.65e+04) = | 2.05e+04 (1.86e+05) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 2.05e+08 (7.55e+07) | 2.77e+08 (1.08e+08) + | 2.67e+08 (1.10e+08) = | 4.11e+08 (1.50e+08) + | 2.58e+08 (1.44e+08) = | 2.15e+08 (7.06e+07) = |
| CEC14_F20: Hybrid Function 4_100D | 4.94e+05 (5.59e+05) | 1.37e+06 (4.77e+08) = | 1.16e+07 (1.03e+08) + | 1.87e+07 (2.00e+08) + | 4.37e+05 (9.88e+04) = | 1.24e+06 (6.10e+06) = |
| CEC14_F21: Hybrid Function 5_100D | 2.08e+07 (9.81e+06) | 3.89e+07 (2.87e+07) + | 3.52e+07 (2.27e+07) + | 9.09e+07 (5.90e+07) + | 3.00e+07 (2.35e+07) = | 2.38e+07 (1.30e+07) = |
| CEC14_F22: Hybrid Function 6_100D | 8.86e+03 (1.44e+03) | 1.03e+04 (1.37e+03) + | 9.54e+03 (1.52e+03) = | 1.18e+04 (2.30e+03) + | 1.05e+04 (2.42e+03) + | 9.09e+03 (1.70e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.54e+03 (4.96e+00) | 2.51e+03 (1.83e+00) - | 2.55e+03 (7.21e+00) + | 2.60e+03 (2.23e+01) + | 2.56e+03 (1.20e+01) + | 2.55e+03 (7.06e+00) + |
| CEC14_F24: Composition Function 2_100D | 2.93e+03 (2.63e+01) | 2.81e+03 (2.66e+01) - | 2.96e+03 (2.95e+01) + | 3.00e+03 (3.24e+01) + | 2.89e+03 (2.02e+01) - | 2.95e+03 (3.65e+01) = |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (3.04e+01) | 2.80e+03 (1.55e+01) - | 2.84e+03 (2.29e+01) = | 2.84e+03 (2.44e+01) = | 2.79e+03 (9.06e+00) - | 2.83e+03 (2.73e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.81e+03 (2.02e+00) | 2.81e+03 (4.10e+00) = | 2.81e+03 (4.43e+00) + | 2.83e+03 (1.67e+01) + | 2.82e+03 (6.81e+00) + | 2.81e+03 (3.12e+00) = |
| CEC14_F27: Composition Function 5_100D | 5.64e+03 (1.74e+02) | 4.82e+03 (2.95e+02) - | 5.74e+03 (1.98e+02) = | 5.40e+03 (1.68e+02) - | 4.80e+03 (1.46e+02) - | 5.70e+03 (1.83e+02) = |
| CEC14_F28: Composition Function 6_100D | 7.58e+03 (1.16e+03) | 1.00e+04 (1.61e+03) + | 7.97e+03 (1.25e+03) = | 1.06e+04 (1.34e+03) + | 7.47e+03 (6.20e+02) = | 8.35e+03 (1.35e+03) = |
| CEC14_F29: Composition Function 7_100D | 5.84e+08 (2.31e+08) | 1.20e+09 (6.10e+08) + | 1.04e+09 (5.45e+08) + | 2.20e+09 (7.56e+08) + | 8.13e+08 (4.42e+08) = | 8.23e+08 (4.20e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 1.39e+10 (5.29e+09) | 1.51e+10 (7.14e+09) = | 2.65e+10 (1.01e+10) + | 3.22e+10 (1.25e+10) + | 6.18e+09 (3.77e+09) - | 2.14e+10 (7.73e+09) + |
| CEC14_F30: Composition Function 8_100D | 1.68e+09 (8.42e+08) | 5.26e+09 (3.64e+09) + | 2.55e+09 (1.40e+09) + | 6.52e+09 (4.57e+09) + | 2.02e+09 (2.04e+09) = | 1.86e+09 (8.57e+08) = |
| CEC14_F3: Rotated Discus Function_100D | 1.94e+05 (3.54e+04) | 1.48e+05 (2.42e+04) - | 1.67e+05 (2.67e+04) = | 1.98e+05 (4.35e+04) = | 2.11e+05 (4.03e+04) = | 1.64e+05 (3.38e+04) - |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 1.88e+03 (4.05e+02) | 1.77e+03 (5.52e+02) = | 2.79e+03 (6.59e+02) + | 3.88e+03 (1.03e+03) + | 1.40e+03 (3.16e+02) - | 2.65e+03 (7.68e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (3.05e-02) | 5.21e+02 (2.59e-02) = | 5.21e+02 (2.14e-02) = | 5.21e+02 (3.17e-02) = | 5.21e+02 (2.75e-02) = | 5.21e+02 (3.32e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.09e+02 (1.07e+01) | 6.80e+02 (6.17e+00) - | 7.12e+02 (7.15e+00) = | 6.95e+02 (6.12e+00) - | 6.75e+02 (5.71e+00) - | 7.09e+02 (6.96e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 8.39e+02 (6.28e+01) | 8.57e+02 (9.02e+01) = | 9.49e+02 (5.22e+01) + | 1.02e+03 (1.09e+02) + | 7.62e+02 (3.51e+01) - | 9.05e+02 (6.83e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.32e+03 (7.07e+01) | 1.26e+03 (6.24e+01) - | 1.38e+03 (6.25e+01) = | 1.34e+03 (4.79e+01) = | 1.21e+03 (7.98e+01) - | 1.35e+03 (6.29e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.61e+03 (8.14e+01) | 1.46e+03 (8.17e+01) - | 1.65e+03 (7.86e+01) = | 1.58e+03 (8.62e+01) = | 1.52e+03 (1.19e+02) - | 1.63e+03 (7.55e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 8 | 13 | 9 |
| ILSM-lin | 14 | 16 | 0 |
| ILSM-lin-noMem | 18 | 9 | 3 |
| ILSM-noMem | 4 | 15 | 11 |
| ILSM-noUpd | 7 | 21 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.5 |
| ILSMGWO | 2.567 |
| GWO | 3.233 |
| ILSM-noUpd | 3.367 |
| ILSM-lin | 4.133 |
| ILSM-lin-noMem | 5.2 |

Friedman chi2 = 45.01, p = 1.444e-08; Iman-Davenport F = 12.43, p = 4.798e-10; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.06667 | -0.138 | 0.8902 | 0.8902 | False |
| GWO | 0.6667 | 1.38 | 0.1675 | 0.3351 | False |
| ILSM-noUpd | 0.8 | 1.656 | 0.09769 | 0.2931 | False |
| ILSM-lin | 1.567 | 3.243 | 0.001182 | 0.004726 | True |
| ILSM-lin-noMem | 2.633 | 5.452 | 4.994e-08 | 2.497e-07 | True |
