# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 1.42e+04 (1.36e+03) | 1.42e+04 (1.39e+03) = | 1.42e+04 (1.01e+03) = | 1.46e+04 (1.26e+03) = | 1.40e+04 (1.37e+03) = | 1.33e+04 (1.65e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.50e+04 (5.64e+02) | 1.51e+04 (6.73e+02) = | 1.51e+04 (4.45e+02) = | 1.50e+04 (9.82e+02) = | 1.50e+04 (5.95e+02) = | 1.50e+04 (5.46e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (3.96e-01) | 1.20e+03 (4.11e-01) = | 1.20e+03 (5.44e-01) = | 1.20e+03 (4.74e-01) = | 1.20e+03 (5.44e-01) = | 1.20e+03 (4.14e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (5.67e-01) | 1.30e+03 (1.74e-01) - | 1.30e+03 (1.16e+00) + | 1.30e+03 (1.82e+00) = | 1.30e+03 (1.80e-01) - | 1.30e+03 (1.27e+00) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.43e+03 (1.09e+01) | 1.42e+03 (6.48e+00) = | 1.44e+03 (1.07e+01) + | 1.43e+03 (1.17e+01) = | 1.42e+03 (1.06e+01) - | 1.43e+03 (8.30e+00) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 5.70e+03 (3.58e+03) | 2.63e+03 (1.70e+03) - | 9.35e+03 (6.02e+03) + | 5.79e+03 (4.96e+03) = | 2.51e+03 (1.24e+03) - | 6.17e+03 (6.94e+03) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (5.07e-01) | 1.62e+03 (6.46e-01) = | 1.62e+03 (7.13e-01) = | 1.62e+03 (5.49e-01) = | 1.62e+03 (6.27e-01) = | 1.62e+03 (6.21e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 7.54e+06 (4.59e+06) | 9.46e+06 (4.69e+06) = | 1.11e+07 (6.27e+06) = | 8.84e+06 (9.06e+06) = | 6.91e+06 (4.37e+06) = | 8.47e+06 (5.65e+06) = |
| CEC14_F18: Hybrid Function 2_50D | 1.10e+06 (1.01e+06) | 4.92e+06 (3.45e+06) + | 1.08e+06 (7.57e+05) = | 2.64e+06 (4.09e+06) + | 2.12e+06 (1.82e+06) = | 1.02e+06 (7.78e+05) = |
| CEC14_F19: Hybrid Function 3_50D | 1.11e+04 (3.18e+04) | 1.12e+04 (1.73e+04) = | 1.59e+04 (3.12e+04) = | 2.12e+04 (5.49e+04) = | 8.52e+03 (3.97e+04) = | 1.11e+04 (3.56e+04) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 1.47e+08 (7.28e+07) | 1.54e+08 (5.65e+07) = | 1.94e+08 (8.85e+07) = | 1.81e+08 (7.97e+07) = | 1.22e+08 (6.15e+07) = | 1.62e+08 (8.50e+07) = |
| CEC14_F20: Hybrid Function 4_50D | 3.66e+05 (9.16e+06) | 4.30e+08 (1.62e+09) = | 2.48e+06 (1.75e+08) = | 1.11e+08 (6.44e+08) = | 4.61e+06 (1.34e+08) = | 1.06e+06 (5.46e+07) = |
| CEC14_F21: Hybrid Function 5_50D | 1.21e+07 (9.92e+06) | 1.52e+07 (1.45e+07) = | 1.93e+07 (1.38e+07) = | 1.82e+07 (2.32e+07) = | 8.74e+06 (9.39e+06) = | 1.72e+07 (1.30e+07) = |
| CEC14_F22: Hybrid Function 6_50D | 6.81e+03 (1.21e+03) | 7.42e+03 (1.05e+03) = | 6.81e+03 (1.06e+03) = | 6.99e+03 (1.44e+03) = | 7.45e+03 (1.16e+03) = | 6.57e+03 (1.33e+03) = |
| CEC14_F23: Composition Function 1_50D | 2.57e+03 (1.03e+01) | 2.56e+03 (6.07e+00) - | 2.57e+03 (1.20e+01) = | 2.58e+03 (1.51e+01) + | 2.57e+03 (9.53e+00) = | 2.57e+03 (1.06e+01) = |
| CEC14_F24: Composition Function 2_50D | 2.76e+03 (8.99e+00) | 2.73e+03 (1.42e+01) - | 2.76e+03 (1.34e+01) = | 2.77e+03 (1.03e+01) + | 2.75e+03 (1.10e+01) = | 2.76e+03 (1.25e+01) = |
| CEC14_F25: Composition Function 3_50D | 2.76e+03 (1.15e+01) | 2.75e+03 (1.10e+01) - | 2.77e+03 (9.12e+00) = | 2.76e+03 (1.15e+01) = | 2.75e+03 (8.62e+00) - | 2.76e+03 (1.01e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.70e+03 (7.46e-01) | 2.70e+03 (1.57e-01) = | 2.70e+03 (1.78e+00) = | 2.70e+03 (1.99e+00) = | 2.70e+03 (4.44e-01) = | 2.70e+03 (9.26e-01) = |
| CEC14_F27: Composition Function 5_50D | 4.20e+03 (1.26e+02) | 4.08e+03 (1.26e+02) - | 4.23e+03 (1.43e+02) = | 4.26e+03 (1.20e+02) = | 4.10e+03 (1.47e+02) = | 4.20e+03 (1.36e+02) = |
| CEC14_F28: Composition Function 6_50D | 5.41e+03 (9.11e+02) | 6.85e+03 (1.58e+03) + | 5.74e+03 (1.37e+03) = | 7.12e+03 (1.69e+03) + | 6.71e+03 (1.78e+03) = | 6.09e+03 (1.37e+03) = |
| CEC14_F29: Composition Function 7_50D | 1.90e+08 (1.11e+08) | 2.28e+08 (1.37e+08) = | 2.67e+08 (1.98e+08) = | 3.35e+08 (3.02e+08) + | 2.04e+08 (1.75e+08) = | 1.95e+08 (1.55e+08) = |
| CEC14_F2: Rotated Bent Cigar Function_50D | 1.03e+10 (3.24e+09) | 8.64e+09 (4.69e+09) = | 1.17e+10 (3.90e+09) = | 1.12e+10 (5.48e+09) = | 7.45e+09 (2.97e+09) - | 1.04e+10 (2.72e+09) = |
| CEC14_F30: Composition Function 8_50D | 8.06e+08 (4.35e+08) | 1.38e+09 (1.76e+09) = | 1.41e+09 (1.13e+09) = | 2.20e+09 (2.43e+09) + | 1.23e+09 (1.36e+09) = | 9.58e+08 (6.51e+08) = |
| CEC14_F3: Rotated Discus Function_50D | 8.06e+04 (1.96e+04) | 6.71e+04 (1.96e+04) = | 8.53e+04 (1.77e+04) = | 7.25e+04 (1.46e+04) = | 6.88e+04 (1.83e+04) = | 7.50e+04 (1.94e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 1.65e+03 (3.54e+02) | 1.38e+03 (3.60e+02) - | 2.08e+03 (6.58e+02) + | 1.67e+03 (4.03e+02) = | 1.35e+03 (3.62e+02) - | 1.84e+03 (6.22e+02) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (5.82e-02) | 5.21e+02 (4.72e-02) = | 5.21e+02 (4.45e-02) = | 5.21e+02 (6.44e-02) = | 5.21e+02 (6.17e-02) = | 5.21e+02 (5.35e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.47e+02 (6.34e+00) | 6.44e+02 (5.63e+00) = | 6.48e+02 (5.44e+00) = | 6.48e+02 (7.80e+00) = | 6.43e+02 (5.94e+00) = | 6.47e+02 (4.34e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 8.17e+02 (4.35e+01) | 7.86e+02 (4.41e+01) = | 8.38e+02 (5.86e+01) = | 8.29e+02 (5.37e+01) = | 7.83e+02 (4.00e+01) = | 8.29e+02 (4.40e+01) = |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 1.09e+03 (6.01e+01) | 1.15e+03 (1.11e+02) = | 1.12e+03 (5.07e+01) = | 1.15e+03 (6.75e+01) + | 1.13e+03 (6.47e+01) = | 1.11e+03 (6.25e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.29e+03 (8.61e+01) | 1.28e+03 (6.97e+01) = | 1.29e+03 (5.98e+01) = | 1.27e+03 (5.55e+01) = | 1.31e+03 (6.54e+01) = | 1.28e+03 (7.34e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 2 | 21 | 7 |
| ILSM-lin | 4 | 26 | 0 |
| ILSM-lin-noMem | 7 | 23 | 0 |
| ILSM-noMem | 0 | 24 | 6 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSMGWO | 2.8 |
| ILSM-noUpd | 3.167 |
| GWO | 3.267 |
| ILSM-lin-noMem | 4.567 |
| ILSM-lin | 4.8 |

Friedman chi2 = 40.23, p = 1.343e-07; Iman-Davenport F = 10.63, p = 1.032e-08; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.4 | -0.8281 | 0.4076 | 1 | False |
| ILSM-noUpd | 0.3667 | 0.7591 | 0.4478 | 1 | False |
| GWO | 0.4667 | 0.9661 | 0.334 | 1 | False |
| ILSM-lin-noMem | 1.767 | 3.657 | 0.0002548 | 0.001019 | True |
| ILSM-lin | 2 | 4.14 | 3.467e-05 | 0.0001734 | True |
