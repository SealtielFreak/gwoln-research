# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 6.52e+03 (1.02e+03) | 5.86e+03 (8.09e+02) = | 6.49e+03 (1.37e+03) = | 6.76e+03 (9.55e+02) = | 6.33e+03 (7.64e+02) = | 6.77e+03 (7.17e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.46e+04 (7.40e+03) | 1.35e+04 (8.21e+03) = | 1.30e+04 (7.78e+03) = | 9.51e+03 (1.77e+03) = | 7.75e+03 (1.56e+03) - | 7.63e+03 (1.38e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (2.92e-01) | 1.20e+03 (4.97e-01) = | 1.20e+03 (5.23e-01) = | 1.20e+03 (1.76e+00) = | 1.20e+03 (5.55e-01) = | 1.20e+03 (4.89e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.52e-01) | 1.30e+03 (1.81e-01) + | 1.30e+03 (1.62e-01) = | 1.30e+03 (3.19e-01) = | 1.30e+03 (2.08e-01) = | 1.30e+03 (1.91e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (5.47e-02) | 1.40e+03 (1.33e+01) + | 1.40e+03 (6.42e-02) = | 1.42e+03 (1.45e+01) + | 1.40e+03 (1.39e+01) = | 1.40e+03 (6.21e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.70e+03 (1.74e+02) | 1.85e+03 (4.73e+02) = | 1.69e+03 (2.31e+02) = | 1.63e+04 (3.31e+04) + | 8.46e+03 (1.25e+04) + | 2.91e+03 (1.39e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (1.03e+00) | 1.62e+03 (5.09e-01) = | 1.62e+03 (6.44e-01) = | 1.62e+03 (7.56e-01) = | 1.62e+03 (7.34e-01) = | 1.62e+03 (9.33e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 2.88e+05 (1.14e+05) | 3.28e+06 (1.61e+06) + | 4.10e+05 (2.44e+05) + | 3.90e+06 (4.02e+06) + | 1.28e+06 (1.83e+06) + | 5.58e+05 (7.77e+05) + |
| CEC14_F18: Hybrid Function 2_50D | 1.40e+05 (3.74e+04) | 1.93e+05 (7.96e+04) + | 1.52e+05 (3.98e+04) = | 1.99e+05 (4.90e+04) + | 1.97e+05 (6.37e+04) + | 1.48e+05 (4.01e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.99e+03 (6.55e+01) | 2.34e+03 (1.49e+03) + | 1.99e+03 (8.82e+01) = | 4.84e+03 (1.34e+04) + | 2.24e+03 (1.54e+03) + | 2.04e+03 (5.41e+02) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 3.62e+06 (1.84e+06) | 7.20e+07 (4.57e+07) + | 4.86e+06 (4.69e+06) = | 1.00e+08 (6.06e+07) + | 4.68e+07 (2.32e+07) + | 1.35e+07 (1.41e+07) + |
| CEC14_F20: Hybrid Function 4_50D | 6.02e+04 (2.55e+04) | 2.60e+05 (9.78e+04) + | 8.99e+04 (2.85e+04) + | 3.22e+05 (2.66e+05) + | 2.62e+05 (9.60e+04) + | 1.59e+05 (3.61e+04) + |
| CEC14_F21: Hybrid Function 5_50D | 2.16e+05 (2.59e+05) | 1.99e+06 (2.64e+06) + | 3.73e+05 (4.36e+05) = | 6.09e+06 (6.38e+06) + | 2.20e+06 (2.56e+06) + | 8.98e+05 (5.38e+05) + |
| CEC14_F22: Hybrid Function 6_50D | 4.73e+03 (9.97e+02) | 6.50e+03 (1.34e+03) + | 4.80e+03 (1.24e+03) = | 7.11e+03 (1.83e+03) + | 6.09e+03 (1.22e+03) + | 5.83e+03 (1.02e+03) + |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (1.52e-04) | 2.54e+03 (3.33e-01) + | 2.54e+03 (1.58e-02) + | 2.57e+03 (1.31e+01) + | 2.55e+03 (1.50e+01) + | 2.54e+03 (2.21e+00) + |
| CEC14_F24: Composition Function 2_50D | 2.72e+03 (1.21e+01) | 2.60e+03 (3.14e-02) - | 2.72e+03 (1.79e+01) = | 2.77e+03 (2.91e+01) + | 2.74e+03 (1.79e+01) + | 2.74e+03 (1.81e+01) + |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (2.08e+01) | 2.73e+03 (1.01e+01) - | 2.76e+03 (2.20e+01) = | 2.76e+03 (1.96e+01) = | 2.75e+03 (3.19e+01) = | 2.77e+03 (2.43e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.80e+03 (2.63e-01) | 2.80e+03 (7.33e+01) = | 2.80e+03 (1.98e-01) = | 2.81e+03 (6.23e+00) + | 2.80e+03 (3.98e+00) + | 2.80e+03 (5.57e-01) + |
| CEC14_F27: Composition Function 5_50D | 4.43e+03 (1.42e+02) | 3.70e+03 (1.27e+02) - | 4.42e+03 (1.23e+02) = | 4.20e+03 (1.39e+02) - | 4.10e+03 (1.38e+02) - | 4.47e+03 (2.08e+02) = |
| CEC14_F28: Composition Function 6_50D | 5.01e+03 (8.44e+02) | 4.87e+03 (9.81e+02) = | 4.69e+03 (1.10e+03) = | 6.24e+03 (1.13e+03) + | 5.97e+03 (8.73e+02) + | 6.14e+03 (1.01e+03) + |
| CEC14_F29: Composition Function 7_50D | 4.46e+04 (7.35e+04) | 2.59e+07 (3.88e+07) + | 6.08e+04 (6.49e+04) = | 2.10e+08 (1.51e+08) + | 1.02e+08 (1.52e+08) + | 1.66e+06 (5.00e+06) + |
| CEC14_F2: Rotated Bent Cigar Function_50D | 2.95e+03 (1.29e+04) | 6.15e+09 (4.87e+09) + | 7.28e+03 (2.10e+04) = | 9.53e+09 (9.57e+09) + | 2.67e+09 (2.17e+09) + | 7.79e+07 (3.97e+08) + |
| CEC14_F30: Composition Function 8_50D | 5.89e+05 (5.22e+05) | 1.57e+08 (1.67e+08) + | 1.45e+06 (9.39e+05) + | 2.07e+08 (2.98e+08) + | 4.76e+07 (6.06e+07) + | 5.30e+06 (5.17e+06) + |
| CEC14_F3: Rotated Discus Function_50D | 1.88e+04 (1.25e+04) | 4.23e+04 (1.79e+04) + | 2.15e+04 (1.69e+04) = | 1.17e+05 (3.41e+04) + | 4.92e+04 (2.69e+04) + | 2.66e+04 (2.40e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.55e+02 (8.48e+01) | 9.28e+02 (3.26e+02) + | 5.86e+02 (6.15e+01) = | 1.90e+03 (1.10e+03) + | 1.35e+03 (6.71e+02) + | 7.13e+02 (2.17e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.47e-02) | 5.21e+02 (4.34e-02) = | 5.21e+02 (5.89e-02) = | 5.21e+02 (7.45e-02) = | 5.21e+02 (5.78e-02) = | 5.21e+02 (5.40e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.52e+02 (6.53e+00) | 6.28e+02 (5.33e+00) - | 6.52e+02 (6.72e+00) = | 6.43e+02 (6.48e+00) - | 6.42e+02 (6.15e+00) - | 6.56e+02 (6.91e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (1.70e-01) | 7.52e+02 (3.95e+01) + | 7.00e+02 (1.57e-01) = | 7.92e+02 (5.59e+01) + | 7.29e+02 (3.99e+01) + | 7.03e+02 (3.68e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 1.04e+03 (8.91e+01) | 9.61e+02 (4.75e+01) - | 1.03e+03 (7.73e+01) = | 1.02e+03 (5.42e+01) = | 9.92e+02 (7.25e+01) = | 1.08e+03 (7.05e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.21e+03 (5.50e+01) | 1.10e+03 (5.45e+01) - | 1.25e+03 (8.09e+01) = | 1.17e+03 (6.90e+01) = | 1.15e+03 (6.50e+01) - | 1.24e+03 (7.19e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 16 | 8 | 6 |
| ILSM-lin | 4 | 26 | 0 |
| ILSM-lin-noMem | 19 | 9 | 2 |
| ILSM-noMem | 18 | 8 | 4 |
| ILSM-noUpd | 16 | 13 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.467 |
| ILSM-lin | 2.7 |
| GWO | 3.4 |
| ILSM-noUpd | 3.633 |
| ILSM-noMem | 3.867 |
| ILSM-lin-noMem | 4.933 |

Friedman chi2 = 33.64, p = 2.81e-06; Iman-Davenport F = 8.383, p = 5.483e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.2333 | 0.483 | 0.6291 | 0.6291 | False |
| GWO | 0.9333 | 1.932 | 0.05334 | 0.1067 | False |
| ILSM-noUpd | 1.167 | 2.415 | 0.01573 | 0.04718 | True |
| ILSM-noMem | 1.4 | 2.898 | 0.003752 | 0.01501 | True |
| ILSM-lin-noMem | 2.467 | 5.106 | 3.282e-07 | 1.641e-06 | True |
