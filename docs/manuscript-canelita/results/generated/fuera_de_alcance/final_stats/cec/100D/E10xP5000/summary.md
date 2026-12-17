# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 3.08e+04 (2.88e+03) | 3.20e+04 (1.54e+03) = | 3.13e+04 (2.19e+03) = | 3.09e+04 (2.81e+03) = | 3.05e+04 (1.89e+03) = | 3.06e+04 (4.76e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.26e+04 (9.48e+02) | 3.20e+04 (1.26e+03) = | 3.27e+04 (6.95e+02) = | 3.24e+04 (5.68e+02) = | 3.24e+04 (4.99e+02) = | 3.20e+04 (1.29e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (3.56e-01) | 1.20e+03 (2.96e-01) = | 1.20e+03 (4.43e-01) = | 1.20e+03 (4.02e-01) = | 1.20e+03 (3.25e-01) = | 1.20e+03 (4.11e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (4.36e-01) | 1.30e+03 (4.16e-01) - | 1.31e+03 (3.42e-01) + | 1.30e+03 (3.82e-01) = | 1.30e+03 (4.56e-01) - | 1.30e+03 (4.79e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.63e+03 (4.29e+01) | 1.59e+03 (3.02e+01) - | 1.66e+03 (5.27e+01) + | 1.64e+03 (2.90e+01) = | 1.58e+03 (3.47e+01) - | 1.64e+03 (6.06e+01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 3.65e+05 (1.82e+05) | 1.55e+05 (1.55e+05) - | 6.02e+05 (4.67e+05) = | 3.06e+05 (3.79e+05) = | 1.77e+05 (1.74e+05) - | 4.61e+05 (2.66e+05) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (5.94e-01) | 1.65e+03 (6.40e-01) = | 1.65e+03 (4.90e-01) = | 1.65e+03 (4.80e-01) = | 1.65e+03 (5.05e-01) = | 1.65e+03 (3.71e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 7.70e+07 (3.63e+07) | 5.79e+07 (2.71e+07) = | 8.66e+07 (3.50e+07) = | 9.63e+07 (2.71e+07) = | 5.74e+07 (3.18e+07) = | 7.69e+07 (4.17e+07) = |
| CEC14_F18: Hybrid Function 2_100D | 4.49e+08 (1.90e+08) | 1.44e+08 (1.03e+08) - | 7.18e+08 (4.59e+08) = | 5.96e+08 (3.51e+08) = | 1.89e+08 (1.28e+08) - | 5.03e+08 (2.81e+08) = |
| CEC14_F19: Hybrid Function 3_100D | 9.02e+06 (1.08e+07) | 1.67e+06 (4.50e+06) - | 2.11e+07 (3.39e+07) + | 1.13e+07 (1.36e+07) = | 2.96e+06 (2.37e+06) - | 1.55e+07 (2.09e+07) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 8.04e+08 (1.98e+08) | 8.30e+08 (2.60e+08) = | 9.58e+08 (2.79e+08) = | 9.24e+08 (2.91e+08) = | 6.57e+08 (2.08e+08) = | 7.59e+08 (2.84e+08) = |
| CEC14_F20: Hybrid Function 4_100D | 6.01e+11 (1.21e+12) | 1.93e+10 (2.39e+10) - | 1.29e+12 (2.55e+12) = | 7.36e+10 (3.02e+11) - | 1.13e+10 (2.20e+10) - | 7.93e+11 (1.16e+12) = |
| CEC14_F21: Hybrid Function 5_100D | 2.53e+08 (1.79e+08) | 1.80e+08 (1.31e+08) = | 3.30e+08 (2.15e+08) = | 2.35e+08 (1.76e+08) = | 1.61e+08 (7.46e+07) = | 2.86e+08 (1.21e+08) = |
| CEC14_F22: Hybrid Function 6_100D | 1.21e+07 (3.04e+07) | 6.52e+04 (4.78e+05) - | 4.58e+07 (1.45e+08) = | 2.70e+06 (4.51e+07) = | 5.06e+05 (9.57e+05) - | 2.82e+07 (8.01e+07) = |
| CEC14_F23: Composition Function 1_100D | 2.61e+03 (2.37e+01) | 2.60e+03 (1.42e+01) = | 2.63e+03 (3.87e+01) = | 2.68e+03 (4.43e+01) + | 2.62e+03 (3.15e+01) = | 2.62e+03 (2.73e+01) = |
| CEC14_F24: Composition Function 2_100D | 3.06e+03 (2.58e+01) | 3.00e+03 (4.61e+01) - | 3.10e+03 (4.15e+01) + | 3.09e+03 (3.63e+01) + | 3.04e+03 (4.41e+01) = | 3.07e+03 (2.31e+01) = |
| CEC14_F25: Composition Function 3_100D | 2.88e+03 (2.75e+01) | 2.87e+03 (1.70e+01) = | 2.89e+03 (2.34e+01) = | 2.90e+03 (3.54e+01) = | 2.88e+03 (3.23e+01) = | 2.88e+03 (2.73e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.84e+03 (1.27e+01) | 2.84e+03 (1.07e+01) = | 2.84e+03 (1.87e+01) = | 2.86e+03 (1.80e+01) + | 2.85e+03 (1.37e+01) = | 2.84e+03 (1.69e+01) = |
| CEC14_F27: Composition Function 5_100D | 6.10e+03 (1.44e+02) | 5.84e+03 (2.22e+02) - | 6.12e+03 (1.88e+02) = | 6.09e+03 (1.57e+02) = | 5.93e+03 (1.75e+02) - | 6.08e+03 (2.54e+02) = |
| CEC14_F28: Composition Function 6_100D | 1.36e+04 (2.16e+03) | 1.75e+04 (1.80e+03) + | 1.51e+04 (1.64e+03) = | 1.83e+04 (1.73e+03) + | 1.62e+04 (1.78e+03) + | 1.39e+04 (2.62e+03) = |
| CEC14_F29: Composition Function 7_100D | 3.92e+09 (6.69e+08) | 3.74e+09 (6.06e+08) = | 4.67e+09 (1.40e+09) = | 4.56e+09 (1.13e+09) = | 3.60e+09 (1.07e+09) = | 4.07e+09 (1.12e+09) = |
| CEC14_F2: Rotated Bent Cigar Function_100D | 8.60e+10 (1.38e+10) | 7.37e+10 (1.74e+10) - | 1.05e+11 (1.65e+10) + | 8.89e+10 (1.44e+10) = | 6.61e+10 (8.12e+09) - | 9.17e+10 (1.91e+10) = |
| CEC14_F30: Composition Function 8_100D | 2.17e+10 (1.66e+10) | 2.27e+10 (1.60e+10) = | 2.38e+10 (1.66e+10) = | 2.95e+10 (1.94e+10) = | 2.24e+10 (1.31e+10) = | 2.40e+10 (1.26e+10) = |
| CEC14_F3: Rotated Discus Function_100D | 2.64e+05 (3.33e+04) | 2.46e+05 (3.07e+04) = | 2.71e+05 (3.50e+04) = | 2.46e+05 (3.54e+04) = | 2.37e+05 (5.33e+04) - | 2.73e+05 (3.20e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 9.83e+03 (3.24e+03) | 7.49e+03 (2.08e+03) - | 1.13e+04 (2.94e+03) = | 1.01e+04 (4.32e+03) = | 7.08e+03 (2.54e+03) - | 9.87e+03 (3.51e+03) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (3.42e-02) | 5.21e+02 (3.56e-02) = | 5.21e+02 (2.53e-02) = | 5.21e+02 (2.30e-02) = | 5.21e+02 (4.67e-02) = | 5.21e+02 (2.89e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.19e+02 (8.03e+00) | 7.18e+02 (8.00e+00) = | 7.25e+02 (6.19e+00) = | 7.23e+02 (5.97e+00) = | 7.18e+02 (6.79e+00) = | 7.24e+02 (8.56e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 1.50e+03 (1.34e+02) | 1.38e+03 (1.90e+02) - | 1.64e+03 (1.86e+02) + | 1.48e+03 (1.52e+02) = | 1.33e+03 (1.50e+02) - | 1.58e+03 (1.84e+02) = |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.73e+03 (1.12e+02) | 1.72e+03 (9.79e+01) = | 1.72e+03 (1.17e+02) = | 1.78e+03 (7.93e+01) = | 1.74e+03 (9.19e+01) = | 1.70e+03 (9.34e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.95e+03 (1.23e+02) | 1.91e+03 (1.13e+02) = | 1.98e+03 (9.85e+01) = | 1.93e+03 (9.35e+01) = | 1.93e+03 (8.38e+01) = | 1.95e+03 (9.88e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 1 | 17 | 12 |
| ILSM-lin | 6 | 24 | 0 |
| ILSM-lin-noMem | 4 | 25 | 1 |
| ILSM-noMem | 1 | 17 | 12 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.067 |
| GWO | 2.233 |
| ILSMGWO | 3.233 |
| ILSM-noUpd | 3.8 |
| ILSM-lin-noMem | 4.367 |
| ILSM-lin | 5.3 |

Friedman chi2 = 66.95, p = 4.408e-13; Iman-Davenport F = 23.38, p = 3.532e-17; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.167 | -2.415 | 0.01573 | 0.0629 | False |
| GWO | -1 | -2.07 | 0.03843 | 0.07687 | False |
| ILSM-noUpd | 0.5667 | 1.173 | 0.2408 | 0.2408 | False |
| ILSM-lin-noMem | 1.133 | 2.346 | 0.01896 | 0.0629 | False |
| ILSM-lin | 2.067 | 4.278 | 1.882e-05 | 9.412e-05 | True |
