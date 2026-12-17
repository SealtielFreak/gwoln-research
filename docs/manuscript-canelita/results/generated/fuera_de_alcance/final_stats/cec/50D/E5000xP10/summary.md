# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 6.99e+03 (1.29e+03) | 6.73e+03 (1.08e+03) = | 6.95e+03 (1.39e+03) = | 9.01e+03 (1.38e+03) + | 9.12e+03 (1.22e+03) + | 8.35e+03 (1.09e+03) + |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.17e+04 (7.08e+03) | 7.62e+03 (1.48e+03) - | 1.43e+04 (6.73e+03) = | 1.13e+04 (1.31e+03) = | 1.02e+04 (1.03e+03) = | 8.97e+03 (1.82e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (3.34e-01) | 1.20e+03 (5.02e-01) = | 1.20e+03 (6.99e-01) = | 1.20e+03 (1.91e+00) = | 1.20e+03 (8.59e-01) = | 1.20e+03 (6.53e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.87e-01) | 1.30e+03 (1.33e+00) + | 1.30e+03 (2.05e-01) = | 1.31e+03 (1.13e+00) + | 1.31e+03 (8.68e-01) + | 1.30e+03 (2.02e+00) + |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (1.25e-01) | 1.43e+03 (2.13e+01) + | 1.40e+03 (2.74e-01) = | 1.59e+03 (6.59e+01) + | 1.58e+03 (6.93e+01) + | 1.45e+03 (4.60e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 2.38e+03 (9.37e+02) | 4.81e+03 (8.24e+03) + | 2.62e+03 (9.12e+02) = | 1.79e+06 (3.64e+06) + | 1.49e+06 (3.31e+06) + | 1.44e+05 (1.98e+05) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (9.19e-01) | 1.62e+03 (5.59e-01) = | 1.62e+03 (9.92e-01) = | 1.62e+03 (9.63e-01) = | 1.62e+03 (1.05e+00) = | 1.62e+03 (7.08e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 3.52e+05 (2.83e+05) | 3.19e+06 (2.89e+06) + | 5.64e+05 (3.69e+05) = | 3.71e+07 (3.82e+07) + | 2.99e+07 (3.28e+07) + | 4.67e+06 (5.41e+06) + |
| CEC14_F18: Hybrid Function 2_50D | 1.79e+05 (4.59e+04) | 2.05e+05 (6.03e+04) = | 1.73e+05 (4.56e+04) = | 1.25e+08 (3.36e+08) + | 8.20e+07 (2.53e+08) + | 3.44e+05 (2.44e+06) + |
| CEC14_F19: Hybrid Function 3_50D | 2.01e+03 (1.45e+02) | 3.31e+03 (5.91e+03) + | 2.03e+03 (6.75e+02) = | 2.72e+07 (8.65e+07) + | 2.21e+07 (1.11e+08) + | 2.94e+04 (4.73e+04) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 7.17e+06 (4.00e+06) | 9.33e+07 (4.31e+07) + | 1.24e+07 (8.49e+06) + | 6.39e+08 (6.88e+08) + | 5.94e+08 (5.05e+08) + | 1.52e+08 (1.80e+08) + |
| CEC14_F20: Hybrid Function 4_50D | 1.09e+05 (5.70e+04) | 2.61e+05 (7.19e+05) + | 1.63e+05 (4.20e+04) + | 1.41e+11 (3.00e+12) + | 7.03e+10 (1.18e+12) + | 3.85e+07 (5.49e+08) + |
| CEC14_F21: Hybrid Function 5_50D | 6.18e+05 (4.28e+05) | 3.75e+06 (6.19e+06) + | 6.70e+05 (1.30e+06) = | 1.67e+08 (1.77e+08) + | 1.21e+08 (1.64e+08) + | 7.91e+06 (1.10e+07) + |
| CEC14_F22: Hybrid Function 6_50D | 5.70e+03 (1.21e+03) | 6.24e+03 (1.19e+03) = | 6.41e+03 (8.48e+02) = | 7.15e+08 (7.17e+09) + | 1.28e+07 (7.74e+08) + | 8.47e+03 (2.76e+03) + |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (6.64e-02) | 2.54e+03 (8.86e-01) + | 2.54e+03 (1.39e+00) = | 2.74e+03 (1.20e+02) + | 2.71e+03 (1.24e+02) + | 2.58e+03 (7.09e+01) + |
| CEC14_F24: Composition Function 2_50D | 2.73e+03 (1.44e+01) | 2.60e+03 (2.85e-02) - | 2.73e+03 (1.51e+01) = | 2.94e+03 (8.33e+01) + | 2.92e+03 (6.32e+01) + | 2.84e+03 (3.38e+01) + |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (4.45e+01) | 2.73e+03 (1.37e+01) = | 2.75e+03 (2.85e+01) = | 2.81e+03 (3.64e+01) + | 2.81e+03 (3.13e+01) + | 2.78e+03 (2.83e+01) + |
| CEC14_F26: Composition Function 4_50D | 2.80e+03 (7.52e+01) | 2.80e+03 (2.70e-01) = | 2.80e+03 (9.84e+01) = | 2.83e+03 (2.97e+01) + | 2.83e+03 (2.56e+01) + | 2.81e+03 (5.66e+00) + |
| CEC14_F27: Composition Function 5_50D | 4.63e+03 (1.56e+02) | 3.80e+03 (1.50e+02) - | 4.64e+03 (2.32e+02) = | 4.49e+03 (2.13e+02) = | 4.52e+03 (2.36e+02) = | 4.70e+03 (1.30e+02) = |
| CEC14_F28: Composition Function 6_50D | 6.19e+03 (1.49e+03) | 5.51e+03 (8.71e+02) = | 6.29e+03 (1.88e+03) = | 8.77e+03 (9.85e+02) + | 8.67e+03 (7.80e+02) + | 8.28e+03 (1.69e+03) + |
| CEC14_F29: Composition Function 7_50D | 8.53e+04 (8.21e+05) | 5.61e+07 (9.84e+07) + | 3.88e+05 (3.55e+06) = | 1.37e+09 (8.58e+08) + | 1.27e+09 (7.07e+08) + | 2.94e+08 (2.60e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_50D | 5.01e+05 (5.70e+07) | 1.37e+10 (1.00e+10) + | 1.29e+06 (1.02e+07) = | 7.39e+10 (2.64e+10) + | 7.44e+10 (3.06e+10) + | 2.56e+10 (1.96e+10) + |
| CEC14_F30: Composition Function 8_50D | 1.03e+06 (2.04e+06) | 1.69e+08 (1.65e+08) + | 2.83e+06 (2.95e+06) = | 3.11e+09 (3.76e+09) + | 2.83e+09 (2.51e+09) + | 1.41e+08 (8.22e+07) + |
| CEC14_F3: Rotated Discus Function_50D | 3.05e+04 (1.74e+04) | 5.71e+04 (1.63e+04) + | 3.64e+04 (2.39e+04) = | 2.01e+05 (5.57e+04) + | 1.73e+05 (4.91e+04) + | 8.74e+04 (5.10e+04) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.63e+02 (6.13e+01) | 1.54e+03 (1.08e+03) + | 6.19e+02 (8.45e+01) + | 1.11e+04 (1.05e+04) + | 9.79e+03 (7.12e+03) + | 3.30e+03 (1.93e+03) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.05e-02) | 5.21e+02 (4.09e-02) = | 5.21e+02 (6.51e-02) = | 5.21e+02 (4.25e-02) = | 5.21e+02 (7.43e-02) = | 5.21e+02 (4.41e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.60e+02 (7.25e+00) | 6.32e+02 (4.48e+00) - | 6.61e+02 (3.86e+00) = | 6.53e+02 (7.86e+00) - | 6.53e+02 (5.22e+00) - | 6.62e+02 (5.08e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (8.98e-01) | 8.05e+02 (8.35e+01) + | 7.01e+02 (1.31e+00) = | 1.41e+03 (3.93e+02) + | 1.39e+03 (3.15e+02) + | 9.46e+02 (1.38e+02) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 1.11e+03 (5.39e+01) | 1.01e+03 (4.56e+01) - | 1.09e+03 (6.19e+01) = | 1.19e+03 (7.20e+01) + | 1.17e+03 (1.00e+02) + | 1.15e+03 (6.83e+01) + |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.33e+03 (1.27e+02) | 1.14e+03 (4.43e+01) - | 1.34e+03 (1.15e+02) = | 1.42e+03 (1.11e+02) + | 1.40e+03 (1.18e+02) = | 1.38e+03 (1.02e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 9 | 6 |
| ILSM-lin | 3 | 27 | 0 |
| ILSM-lin-noMem | 24 | 5 | 1 |
| ILSM-noMem | 23 | 6 | 1 |
| ILSM-noUpd | 23 | 7 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.1 |
| GWO | 2.4 |
| ILSM-lin | 2.467 |
| ILSM-noUpd | 4.033 |
| ILSM-noMem | 4.633 |
| ILSM-lin-noMem | 5.367 |

Friedman chi2 = 79.64, p = 9.99e-16; Iman-Davenport F = 32.82, p = 2.746e-22; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.3 | 0.6211 | 0.5346 | 0.8956 | False |
| ILSM-lin | 0.3667 | 0.7591 | 0.4478 | 0.8956 | False |
| ILSM-noUpd | 1.933 | 4.002 | 6.271e-05 | 0.0001881 | True |
| ILSM-noMem | 2.533 | 5.244 | 1.567e-07 | 6.268e-07 | True |
| ILSM-lin-noMem | 3.267 | 6.763 | 1.355e-11 | 6.775e-11 | True |
