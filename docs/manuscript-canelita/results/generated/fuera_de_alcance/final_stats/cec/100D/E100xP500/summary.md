# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.49e+04 (7.72e+03) | 1.61e+04 (1.27e+03) = | 1.61e+04 (4.80e+03) = | 1.84e+04 (2.81e+03) = | 1.37e+04 (2.18e+03) = | 1.41e+04 (1.23e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.29e+04 (9.20e+02) | 3.14e+04 (1.39e+04) - | 3.29e+04 (1.06e+03) = | 3.25e+04 (8.50e+03) = | 3.18e+04 (1.75e+03) - | 3.15e+04 (1.36e+04) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (2.55e-01) | 1.20e+03 (2.87e-01) = | 1.20e+03 (2.26e-01) = | 1.20e+03 (3.05e-01) = | 1.20e+03 (3.39e-01) = | 1.20e+03 (3.38e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.01e-01) | 1.30e+03 (1.16e-01) + | 1.30e+03 (1.11e-01) = | 1.30e+03 (1.59e+00) = | 1.30e+03 (1.78e-01) = | 1.30e+03 (9.35e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (9.19e+00) | 1.43e+03 (2.43e+01) + | 1.43e+03 (1.92e+01) + | 1.47e+03 (1.82e+01) + | 1.40e+03 (4.33e-01) = | 1.43e+03 (2.91e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 2.67e+03 (1.04e+03) | 3.62e+03 (2.50e+03) = | 6.06e+03 (5.95e+03) + | 4.13e+04 (4.62e+04) + | 1.88e+03 (2.90e+02) - | 5.97e+03 (2.64e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (5.55e-01) | 1.65e+03 (8.95e-01) - | 1.65e+03 (7.49e-01) = | 1.65e+03 (8.60e-01) - | 1.65e+03 (6.50e-01) - | 1.65e+03 (4.99e-01) - |
| CEC14_F17: Hybrid Function 1_100D | 8.84e+06 (4.93e+06) | 1.87e+07 (8.49e+06) + | 1.42e+07 (1.24e+07) = | 3.41e+07 (2.51e+07) + | 1.44e+07 (7.94e+06) + | 1.11e+07 (4.64e+06) = |
| CEC14_F18: Hybrid Function 2_100D | 2.72e+05 (5.46e+04) | 2.29e+06 (3.44e+06) + | 2.72e+05 (5.98e+04) = | 1.16e+06 (1.81e+06) + | 3.82e+05 (6.46e+04) + | 2.73e+05 (4.34e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.21e+03 (7.86e+02) | 2.93e+04 (1.36e+05) + | 3.91e+03 (5.46e+03) + | 1.25e+04 (5.46e+05) + | 2.53e+03 (6.68e+03) = | 3.60e+03 (4.24e+03) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 1.48e+08 (3.42e+07) | 3.03e+08 (1.04e+08) + | 1.94e+08 (7.04e+07) + | 3.88e+08 (1.46e+08) + | 1.74e+08 (5.79e+07) = | 1.71e+08 (5.96e+07) = |
| CEC14_F20: Hybrid Function 4_100D | 3.15e+05 (6.75e+04) | 5.04e+05 (2.77e+06) + | 3.56e+05 (1.04e+05) = | 6.08e+05 (1.41e+06) + | 4.55e+05 (9.70e+04) + | 3.55e+05 (1.13e+05) = |
| CEC14_F21: Hybrid Function 5_100D | 1.06e+07 (8.07e+06) | 3.65e+07 (1.73e+07) + | 1.96e+07 (1.16e+07) + | 6.03e+07 (3.46e+07) + | 1.31e+07 (7.23e+06) = | 1.62e+07 (8.92e+06) = |
| CEC14_F22: Hybrid Function 6_100D | 8.39e+03 (1.40e+03) | 1.11e+04 (1.95e+03) + | 8.91e+03 (9.38e+02) = | 1.05e+04 (1.84e+03) + | 1.00e+04 (1.26e+03) + | 8.47e+03 (1.53e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.53e+03 (6.62e+00) | 2.50e+03 (1.10e-01) - | 2.54e+03 (1.02e+01) + | 2.58e+03 (1.78e+01) + | 2.54e+03 (8.70e+00) + | 2.54e+03 (6.75e+00) + |
| CEC14_F24: Composition Function 2_100D | 2.91e+03 (2.47e+01) | 2.69e+03 (4.01e+01) - | 2.93e+03 (3.11e+01) + | 2.98e+03 (3.50e+01) + | 2.86e+03 (2.59e+01) - | 2.94e+03 (2.86e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (2.33e+01) | 2.80e+03 (1.11e+01) - | 2.84e+03 (2.57e+01) = | 2.83e+03 (2.67e+01) = | 2.78e+03 (2.18e+01) - | 2.84e+03 (1.99e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.81e+03 (1.88e+00) | 2.81e+03 (4.18e+00) = | 2.81e+03 (4.05e+00) = | 2.83e+03 (1.26e+01) + | 2.82e+03 (6.27e+00) + | 2.81e+03 (2.54e+00) = |
| CEC14_F27: Composition Function 5_100D | 5.74e+03 (3.37e+02) | 4.87e+03 (1.45e+02) - | 5.79e+03 (2.99e+02) = | 5.22e+03 (1.08e+02) - | 4.68e+03 (1.52e+02) - | 5.89e+03 (1.92e+02) = |
| CEC14_F28: Composition Function 6_100D | 7.80e+03 (1.53e+03) | 9.23e+03 (1.89e+03) + | 7.99e+03 (1.89e+03) = | 9.02e+03 (9.75e+02) + | 6.94e+03 (7.57e+02) - | 8.75e+03 (1.68e+03) = |
| CEC14_F29: Composition Function 7_100D | 2.26e+08 (1.14e+08) | 8.55e+08 (5.63e+08) + | 5.48e+08 (4.26e+08) + | 1.56e+09 (8.67e+08) + | 3.30e+08 (3.15e+08) = | 4.69e+08 (2.07e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 5.89e+09 (4.55e+09) | 1.30e+10 (7.12e+09) + | 1.30e+10 (8.76e+09) + | 2.97e+10 (9.21e+09) + | 2.42e+09 (1.62e+09) - | 1.25e+10 (6.91e+09) + |
| CEC14_F30: Composition Function 8_100D | 4.60e+08 (4.05e+08) | 3.75e+09 (1.99e+09) + | 1.07e+09 (6.54e+08) + | 4.19e+09 (2.40e+09) + | 4.82e+08 (5.39e+08) = | 7.31e+08 (5.33e+08) = |
| CEC14_F3: Rotated Discus Function_100D | 1.37e+05 (5.27e+04) | 1.23e+05 (1.90e+04) = | 1.53e+05 (5.12e+04) = | 1.94e+05 (3.89e+04) + | 1.82e+05 (3.92e+04) + | 1.11e+05 (4.09e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 1.47e+03 (2.98e+02) | 1.52e+03 (3.94e+02) = | 1.98e+03 (4.58e+02) + | 2.92e+03 (9.93e+02) + | 1.10e+03 (1.24e+02) - | 1.84e+03 (4.18e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (1.85e-02) | 5.21e+02 (2.40e-02) = | 5.21e+02 (2.91e-02) = | 5.21e+02 (3.61e-02) = | 5.21e+02 (3.12e-02) = | 5.21e+02 (4.28e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.11e+02 (6.12e+00) | 6.75e+02 (7.15e+00) - | 7.12e+02 (7.37e+00) = | 6.89e+02 (1.14e+01) - | 6.67e+02 (6.64e+00) - | 7.14e+02 (1.17e+01) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.63e+02 (4.86e+01) | 8.12e+02 (4.74e+01) + | 8.30e+02 (3.69e+01) + | 9.42e+02 (7.80e+01) + | 7.18e+02 (8.46e+00) - | 8.34e+02 (8.04e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.29e+03 (4.96e+01) | 1.24e+03 (7.56e+01) = | 1.33e+03 (4.55e+01) = | 1.26e+03 (7.95e+01) = | 1.14e+03 (7.55e+01) - | 1.34e+03 (1.02e+02) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.58e+03 (9.30e+01) | 1.45e+03 (9.91e+01) - | 1.60e+03 (1.04e+02) = | 1.53e+03 (6.22e+01) = | 1.50e+03 (7.44e+01) - | 1.62e+03 (9.75e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 8 | 8 |
| ILSM-lin | 12 | 18 | 0 |
| ILSM-lin-noMem | 19 | 8 | 3 |
| ILSM-noMem | 7 | 10 | 13 |
| ILSM-noUpd | 9 | 19 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.533 |
| ILSMGWO | 2.633 |
| ILSM-noUpd | 3.267 |
| GWO | 3.633 |
| ILSM-lin | 4 |
| ILSM-lin-noMem | 4.933 |

Friedman chi2 = 34.82, p = 1.635e-06; Iman-Davenport F = 8.767, p = 2.748e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.1 | -0.207 | 0.836 | 0.836 | False |
| ILSM-noUpd | 0.6333 | 1.311 | 0.1898 | 0.3796 | False |
| GWO | 1 | 2.07 | 0.03843 | 0.1153 | False |
| ILSM-lin | 1.367 | 2.829 | 0.004665 | 0.01866 | True |
| ILSM-lin-noMem | 2.3 | 4.761 | 1.922e-06 | 9.61e-06 | True |
