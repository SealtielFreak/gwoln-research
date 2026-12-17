# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 4.06e+03 (1.41e+03) | 3.09e+03 (9.22e+02) - | 3.88e+03 (7.64e+02) = | 4.79e+03 (6.40e+02) + | 4.85e+03 (8.36e+02) = | 4.19e+03 (7.63e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 5.38e+03 (3.70e+03) | 4.04e+03 (7.54e+02) - | 5.30e+03 (3.07e+03) = | 6.19e+03 (8.10e+02) = | 5.71e+03 (7.56e+02) = | 4.97e+03 (1.20e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.90e-01) | 1.20e+03 (5.46e-01) = | 1.20e+03 (3.23e-01) = | 1.20e+03 (1.50e+00) = | 1.20e+03 (2.18e+00) - | 1.20e+03 (1.25e+00) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.65e-01) | 1.30e+03 (1.76e-01) = | 1.30e+03 (1.79e-01) = | 1.30e+03 (1.51e+00) + | 1.30e+03 (1.22e+00) + | 1.30e+03 (2.04e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (1.12e-01) | 1.40e+03 (7.78e+00) = | 1.40e+03 (9.76e-02) = | 1.48e+03 (4.55e+01) + | 1.49e+03 (4.69e+01) + | 1.40e+03 (1.78e+01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.61e+03 (1.77e+02) | 1.62e+03 (1.55e+02) = | 1.66e+03 (2.19e+02) = | 1.61e+05 (5.10e+05) + | 2.10e+05 (4.94e+05) + | 7.26e+03 (1.17e+04) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (6.59e-01) | 1.61e+03 (5.58e-01) = | 1.61e+03 (9.30e-01) = | 1.61e+03 (9.43e-01) = | 1.61e+03 (7.38e-01) = | 1.61e+03 (8.41e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 6.23e+04 (8.28e+04) | 7.20e+05 (1.05e+06) + | 1.01e+05 (1.87e+05) = | 1.77e+07 (2.10e+07) + | 1.65e+07 (1.98e+07) + | 1.57e+06 (1.72e+06) + |
| CEC14_F18: Hybrid Function 2_30D | 9.33e+04 (4.06e+04) | 9.69e+04 (4.42e+04) = | 9.52e+04 (2.99e+04) = | 5.45e+05 (1.57e+06) + | 4.27e+05 (7.47e+06) + | 1.02e+05 (3.81e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (9.71e+01) | 2.11e+03 (3.89e+03) + | 1.94e+03 (3.15e+02) = | 1.31e+04 (2.28e+05) + | 1.57e+04 (1.93e+05) + | 2.79e+03 (4.70e+03) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 1.32e+06 (2.46e+06) | 5.20e+07 (4.63e+07) + | 4.86e+06 (4.99e+06) = | 4.04e+08 (2.76e+08) + | 3.82e+08 (2.55e+08) + | 6.64e+07 (8.57e+07) + |
| CEC14_F20: Hybrid Function 4_30D | 7.70e+04 (3.52e+04) | 1.20e+05 (6.53e+04) + | 9.14e+04 (3.90e+04) = | 4.56e+09 (1.52e+10) + | 2.49e+09 (6.94e+09) + | 1.88e+05 (2.19e+06) + |
| CEC14_F21: Hybrid Function 5_30D | 3.47e+04 (2.22e+04) | 5.85e+05 (1.64e+06) + | 4.09e+04 (2.48e+04) = | 1.30e+07 (3.61e+07) + | 8.24e+06 (4.47e+07) + | 1.56e+05 (4.16e+05) + |
| CEC14_F22: Hybrid Function 6_30D | 3.83e+03 (1.11e+03) | 4.66e+03 (1.22e+03) = | 3.88e+03 (8.35e+02) = | 6.48e+03 (1.54e+03) + | 5.92e+03 (1.75e+03) + | 5.44e+03 (2.08e+03) + |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (2.13e-08) | 2.54e+03 (5.95e+00) + | 2.52e+03 (1.08e-05) = | 2.62e+03 (2.84e+01) + | 2.61e+03 (5.98e+01) + | 2.55e+03 (1.45e+01) + |
| CEC14_F24: Composition Function 2_30D | 2.65e+03 (1.09e+01) | 2.60e+03 (1.29e-02) - | 2.65e+03 (5.67e+00) = | 2.72e+03 (2.14e+01) + | 2.72e+03 (2.23e+01) + | 2.68e+03 (3.24e+01) + |
| CEC14_F25: Composition Function 3_30D | 2.73e+03 (1.53e+01) | 2.72e+03 (6.07e+00) - | 2.73e+03 (1.43e+01) = | 2.75e+03 (2.91e+01) + | 2.75e+03 (2.36e+01) + | 2.74e+03 (1.63e+01) + |
| CEC14_F26: Composition Function 4_30D | 2.80e+03 (7.31e+01) | 2.80e+03 (9.93e+01) = | 2.80e+03 (4.46e-01) = | 2.81e+03 (8.89e+01) + | 2.81e+03 (9.08e+01) + | 2.80e+03 (3.61e+00) + |
| CEC14_F27: Composition Function 5_30D | 3.81e+03 (1.33e+02) | 3.39e+03 (8.26e+01) - | 3.82e+03 (1.66e+02) = | 3.83e+03 (1.34e+02) = | 3.82e+03 (1.11e+02) = | 3.86e+03 (1.42e+02) = |
| CEC14_F28: Composition Function 6_30D | 4.28e+03 (6.77e+02) | 4.01e+03 (4.13e+02) = | 4.21e+03 (7.36e+02) = | 5.33e+03 (7.17e+02) + | 5.48e+03 (6.61e+02) + | 5.03e+03 (8.16e+02) + |
| CEC14_F29: Composition Function 7_30D | 1.22e+04 (1.32e+04) | 4.74e+06 (1.09e+07) + | 1.54e+04 (1.27e+04) = | 2.12e+08 (1.58e+08) + | 2.03e+08 (1.71e+08) + | 8.98e+06 (1.12e+07) + |
| CEC14_F2: Rotated Bent Cigar Function_30D | 1.71e+04 (2.44e+04) | 2.48e+09 (3.72e+09) + | 1.36e+04 (2.14e+04) = | 2.44e+10 (1.68e+10) + | 2.22e+10 (1.64e+10) + | 3.20e+09 (4.75e+09) + |
| CEC14_F30: Composition Function 8_30D | 1.36e+05 (2.59e+05) | 3.77e+07 (3.78e+07) + | 1.91e+05 (3.74e+05) = | 1.10e+09 (1.52e+09) + | 1.01e+09 (1.07e+09) + | 2.87e+07 (2.44e+07) + |
| CEC14_F3: Rotated Discus Function_30D | 1.14e+04 (1.78e+04) | 2.43e+04 (7.87e+03) = | 1.12e+04 (1.25e+04) = | 1.29e+05 (4.88e+04) + | 1.11e+05 (5.78e+04) + | 2.93e+04 (2.44e+04) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 4.88e+02 (5.39e+01) | 6.67e+02 (9.98e+01) + | 5.32e+02 (4.33e+01) = | 2.82e+03 (2.66e+03) + | 2.51e+03 (2.04e+03) + | 8.14e+02 (3.95e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (7.88e-02) | 5.21e+02 (5.89e-02) + | 5.21e+02 (6.81e-02) = | 5.21e+02 (6.89e-02) + | 5.21e+02 (5.07e-02) + | 5.21e+02 (7.65e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.30e+02 (4.88e+00) | 6.12e+02 (3.68e+00) - | 6.31e+02 (4.52e+00) = | 6.27e+02 (4.35e+00) = | 6.28e+02 (2.56e+00) = | 6.31e+02 (3.31e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (2.35e-01) | 7.18e+02 (4.07e+01) + | 7.00e+02 (6.37e-01) = | 9.36e+02 (9.27e+01) + | 9.25e+02 (1.13e+02) + | 7.44e+02 (8.49e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 9.45e+02 (3.56e+01) | 8.81e+02 (2.87e+01) - | 9.39e+02 (5.87e+01) = | 9.62e+02 (6.24e+01) = | 9.51e+02 (3.52e+01) = | 9.60e+02 (4.49e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.07e+03 (6.11e+01) | 1.01e+03 (4.71e+01) - | 1.08e+03 (6.74e+01) = | 1.11e+03 (5.56e+01) = | 1.10e+03 (5.41e+01) = | 1.09e+03 (4.88e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 12 | 10 | 8 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 23 | 7 | 0 |
| ILSM-noMem | 22 | 7 | 1 |
| ILSM-noUpd | 18 | 12 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 1.867 |
| GWO | 2.4 |
| ILSM-lin | 2.467 |
| ILSM-noUpd | 3.967 |
| ILSM-noMem | 4.933 |
| ILSM-lin-noMem | 5.367 |

Friedman chi2 = 91.73, p = 2.905e-18; Iman-Davenport F = 45.66, p = 3.887e-28; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.5333 | 1.104 | 0.2695 | 0.4284 | False |
| ILSM-lin | 0.6 | 1.242 | 0.2142 | 0.4284 | False |
| ILSM-noUpd | 2.1 | 4.347 | 1.378e-05 | 4.133e-05 | True |
| ILSM-noMem | 3.067 | 6.349 | 2.173e-10 | 8.691e-10 | True |
| ILSM-lin-noMem | 3.5 | 7.246 | 4.302e-13 | 2.151e-12 | True |
