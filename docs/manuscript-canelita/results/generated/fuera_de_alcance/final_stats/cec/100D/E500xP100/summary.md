# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.26e+04 (2.14e+03) | 1.53e+04 (2.94e+03) + | 1.28e+04 (2.06e+03) = | 1.61e+04 (2.57e+03) + | 1.12e+04 (1.31e+03) - | 1.36e+04 (1.59e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.29e+04 (1.24e+03) | 1.72e+04 (1.61e+04) - | 3.24e+04 (1.93e+03) = | 2.49e+04 (1.01e+04) = | 3.20e+04 (1.47e+03) = | 1.94e+04 (1.58e+04) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (4.23e-01) | 1.20e+03 (3.98e-01) = | 1.20e+03 (4.17e-01) = | 1.20e+03 (3.12e-01) = | 1.20e+03 (4.68e-01) = | 1.20e+03 (4.59e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.32e-01) | 1.30e+03 (1.29e-01) + | 1.30e+03 (1.20e-01) = | 1.30e+03 (1.30e-01) = | 1.30e+03 (1.52e-01) = | 1.30e+03 (1.30e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (5.70e-02) | 1.44e+03 (1.32e+01) + | 1.40e+03 (7.39e-02) = | 1.46e+03 (3.37e+01) + | 1.40e+03 (4.49e-01) + | 1.41e+03 (2.03e+01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 2.21e+03 (8.48e+02) | 6.62e+03 (6.76e+03) + | 2.48e+03 (6.79e+02) = | 7.08e+04 (1.15e+05) + | 2.33e+03 (1.83e+03) = | 5.52e+03 (4.59e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (7.17e-01) | 1.65e+03 (6.62e-01) = | 1.65e+03 (7.91e-01) = | 1.65e+03 (7.36e-01) = | 1.65e+03 (7.06e-01) = | 1.65e+03 (7.17e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 2.36e+06 (1.56e+06) | 1.82e+07 (1.33e+07) + | 4.73e+06 (3.95e+06) + | 2.49e+07 (1.66e+07) + | 3.34e+06 (1.21e+06) = | 5.47e+06 (4.23e+06) + |
| CEC14_F18: Hybrid Function 2_100D | 2.70e+05 (4.84e+04) | 9.47e+05 (1.16e+06) + | 2.69e+05 (3.36e+04) = | 4.25e+05 (2.07e+05) + | 3.98e+05 (7.15e+04) + | 2.76e+05 (5.05e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.13e+03 (1.29e+02) | 9.22e+03 (3.03e+04) + | 2.11e+03 (1.69e+02) = | 5.01e+03 (1.81e+05) + | 2.03e+03 (1.63e+02) = | 2.22e+03 (3.51e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 7.47e+07 (3.39e+07) | 2.76e+08 (1.16e+08) + | 1.13e+08 (4.66e+07) + | 3.43e+08 (1.51e+08) + | 1.03e+08 (5.51e+07) + | 1.14e+08 (6.04e+07) + |
| CEC14_F20: Hybrid Function 4_100D | 2.95e+05 (5.63e+04) | 4.25e+05 (3.13e+06) + | 2.95e+05 (4.53e+04) = | 5.26e+05 (4.06e+05) + | 4.32e+05 (5.88e+04) + | 3.04e+05 (6.72e+04) = |
| CEC14_F21: Hybrid Function 5_100D | 5.89e+06 (3.30e+06) | 3.17e+07 (2.31e+07) + | 9.91e+06 (4.97e+06) + | 4.38e+07 (3.10e+07) + | 1.00e+07 (4.87e+06) = | 1.02e+07 (5.68e+06) + |
| CEC14_F22: Hybrid Function 6_100D | 7.66e+03 (1.38e+03) | 1.03e+04 (1.84e+03) + | 8.54e+03 (1.80e+03) = | 1.10e+04 (2.34e+03) + | 9.12e+03 (1.70e+03) + | 8.83e+03 (1.50e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.51e+03 (9.22e+00) | 2.50e+03 (7.07e-10) - | 2.52e+03 (7.35e+00) + | 2.58e+03 (1.63e+01) + | 2.53e+03 (8.68e+00) + | 2.53e+03 (8.80e+00) + |
| CEC14_F24: Composition Function 2_100D | 2.87e+03 (1.93e+01) | 2.60e+03 (1.70e-01) - | 2.90e+03 (3.45e+01) + | 2.98e+03 (3.28e+01) + | 2.88e+03 (3.35e+01) = | 2.92e+03 (3.83e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (1.92e+01) | 2.79e+03 (1.82e+01) - | 2.83e+03 (2.41e+01) = | 2.84e+03 (3.97e+01) = | 2.79e+03 (2.32e+01) - | 2.83e+03 (2.42e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (1.58e+00) | 2.80e+03 (1.89e+00) = | 2.80e+03 (1.95e+00) + | 2.83e+03 (1.18e+01) + | 2.81e+03 (3.42e+00) + | 2.80e+03 (3.04e+00) + |
| CEC14_F27: Composition Function 5_100D | 6.02e+03 (2.49e+02) | 4.99e+03 (1.85e+02) - | 5.96e+03 (1.89e+02) = | 5.32e+03 (2.47e+02) - | 5.12e+03 (2.02e+02) - | 6.12e+03 (2.29e+02) = |
| CEC14_F28: Composition Function 6_100D | 7.89e+03 (1.29e+03) | 8.87e+03 (1.23e+03) = | 8.19e+03 (1.69e+03) = | 8.50e+03 (9.39e+02) = | 7.67e+03 (7.15e+02) = | 9.93e+03 (1.67e+03) + |
| CEC14_F29: Composition Function 7_100D | 1.92e+07 (1.40e+07) | 9.64e+08 (6.23e+08) + | 6.01e+07 (7.50e+07) + | 1.46e+09 (6.42e+08) + | 2.12e+08 (2.93e+08) + | 1.29e+08 (2.17e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 9.76e+08 (2.07e+09) | 2.18e+10 (1.09e+10) + | 3.29e+09 (3.45e+09) = | 2.18e+10 (1.04e+10) + | 1.37e+09 (2.77e+09) = | 7.39e+09 (5.26e+09) + |
| CEC14_F30: Composition Function 8_100D | 5.63e+07 (2.57e+07) | 3.39e+09 (1.54e+09) + | 1.30e+08 (8.64e+07) + | 1.83e+09 (1.69e+09) + | 1.13e+08 (9.96e+07) + | 2.18e+08 (1.59e+08) + |
| CEC14_F3: Rotated Discus Function_100D | 4.54e+04 (2.18e+04) | 1.26e+05 (2.71e+04) + | 6.23e+04 (3.91e+04) = | 2.50e+05 (5.64e+04) + | 1.16e+05 (5.84e+04) + | 7.14e+04 (3.35e+04) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 9.83e+02 (1.83e+02) | 1.93e+03 (5.16e+02) + | 1.13e+03 (2.87e+02) + | 2.63e+03 (1.26e+03) + | 1.07e+03 (1.72e+02) = | 1.66e+03 (6.32e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (2.15e-02) | 5.21e+02 (2.71e-02) = | 5.21e+02 (2.08e-02) = | 5.21e+02 (2.99e-02) = | 5.21e+02 (3.67e-02) = | 5.21e+02 (4.25e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.19e+02 (5.89e+00) | 6.77e+02 (7.64e+00) - | 7.19e+02 (8.85e+00) = | 6.90e+02 (7.48e+00) - | 6.80e+02 (6.67e+00) - | 7.22e+02 (1.06e+01) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.09e+02 (1.32e+01) | 8.64e+02 (8.51e+01) + | 7.31e+02 (2.63e+01) + | 9.06e+02 (5.62e+01) + | 7.14e+02 (1.90e+01) = | 7.97e+02 (6.91e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.33e+03 (8.46e+01) | 1.26e+03 (7.64e+01) - | 1.34e+03 (7.21e+01) = | 1.29e+03 (7.18e+01) = | 1.14e+03 (6.51e+01) - | 1.39e+03 (6.13e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.62e+03 (1.09e+02) | 1.43e+03 (7.84e+01) - | 1.64e+03 (1.06e+02) = | 1.60e+03 (1.59e+02) = | 1.38e+03 (9.37e+01) - | 1.66e+03 (1.22e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 17 | 5 | 8 |
| ILSM-lin | 10 | 20 | 0 |
| ILSM-lin-noMem | 19 | 9 | 2 |
| ILSM-noMem | 10 | 14 | 6 |
| ILSM-noUpd | 14 | 15 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.533 |
| ILSM-noMem | 2.767 |
| ILSM-lin | 2.967 |
| GWO | 3.767 |
| ILSM-noUpd | 4.067 |
| ILSM-lin-noMem | 4.9 |

Friedman chi2 = 35.22, p = 1.361e-06; Iman-Davenport F = 8.898, p = 2.17e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.2333 | 0.483 | 0.6291 | 0.7393 | False |
| ILSM-lin | 0.4333 | 0.8971 | 0.3697 | 0.7393 | False |
| GWO | 1.233 | 2.553 | 0.01067 | 0.03202 | True |
| ILSM-noUpd | 1.533 | 3.174 | 0.001502 | 0.006008 | True |
| ILSM-lin-noMem | 2.367 | 4.899 | 9.61e-07 | 4.805e-06 | True |
