# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 3.84e+03 (3.99e+03) | 3.05e+03 (8.77e+02) = | 3.20e+03 (4.47e+03) = | 2.88e+03 (8.99e+02) = | 2.53e+03 (6.34e+02) - | 2.78e+03 (8.55e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.54e+03 (5.33e+02) | 4.34e+03 (3.31e+03) - | 8.54e+03 (3.78e+02) = | 4.89e+03 (1.20e+03) - | 5.06e+03 (4.44e+03) - | 4.87e+03 (4.35e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.77e-01) | 1.20e+03 (3.90e-01) = | 1.20e+03 (3.69e-01) = | 1.20e+03 (4.78e-01) = | 1.20e+03 (4.23e-01) = | 1.20e+03 (4.62e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.14e-01) | 1.30e+03 (1.49e-01) = | 1.30e+03 (1.18e-01) = | 1.30e+03 (1.15e-01) = | 1.30e+03 (1.37e-01) = | 1.30e+03 (6.56e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (6.75e-02) | 1.40e+03 (5.42e-01) + | 1.40e+03 (9.15e-02) = | 1.40e+03 (6.31e-02) = | 1.40e+03 (8.53e-02) = | 1.40e+03 (4.69e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.51e+03 (1.04e+01) | 1.52e+03 (3.89e+00) = | 1.51e+03 (5.18e+00) = | 1.51e+03 (3.32e+00) - | 1.51e+03 (4.10e+00) - | 1.52e+03 (1.19e+01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (8.95e-01) | 1.61e+03 (7.08e-01) = | 1.61e+03 (7.14e-01) = | 1.61e+03 (8.27e-01) = | 1.61e+03 (3.60e-01) = | 1.61e+03 (7.70e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 7.80e+04 (9.43e+04) | 3.72e+05 (2.14e+05) + | 1.30e+05 (1.22e+05) = | 2.64e+05 (3.40e+05) + | 8.93e+04 (9.31e+04) = | 7.59e+04 (7.41e+04) = |
| CEC14_F18: Hybrid Function 2_30D | 6.98e+04 (1.82e+04) | 1.05e+05 (3.31e+04) + | 6.99e+04 (2.08e+04) = | 1.02e+05 (3.61e+04) + | 9.23e+04 (3.08e+04) + | 6.89e+04 (1.55e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (9.18e+00) | 2.07e+03 (3.66e+03) + | 1.93e+03 (1.11e+01) = | 1.94e+03 (8.74e+02) = | 1.93e+03 (1.72e+02) = | 1.93e+03 (1.19e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 2.77e+06 (2.30e+06) | 2.85e+07 (1.98e+07) + | 4.45e+06 (4.43e+06) = | 1.64e+07 (2.03e+07) + | 2.61e+06 (2.17e+06) = | 4.90e+06 (4.20e+06) = |
| CEC14_F20: Hybrid Function 4_30D | 6.48e+04 (3.31e+04) | 1.38e+05 (4.70e+04) + | 7.64e+04 (1.97e+04) = | 9.19e+04 (6.19e+04) + | 9.28e+04 (7.74e+04) = | 6.06e+04 (4.50e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 2.86e+04 (1.61e+04) | 4.35e+05 (4.33e+05) + | 2.51e+04 (1.46e+04) = | 5.06e+04 (2.92e+04) + | 3.03e+04 (1.78e+04) = | 2.93e+04 (1.34e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 2.91e+03 (5.11e+02) | 5.27e+03 (8.52e+02) + | 2.96e+03 (4.87e+02) = | 3.68e+03 (8.94e+02) + | 3.07e+03 (4.84e+02) = | 2.96e+03 (3.70e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (7.79e-09) | 2.52e+03 (1.61e+00) + | 2.52e+03 (1.65e-04) + | 2.54e+03 (8.89e+00) + | 2.52e+03 (8.88e-08) = | 2.52e+03 (3.67e-03) + |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (8.00e+00) | 2.60e+03 (2.56e-02) - | 2.64e+03 (5.80e+00) = | 2.64e+03 (6.96e+00) = | 2.64e+03 (6.76e+00) = | 2.64e+03 (5.19e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.72e+03 (6.47e+00) | 2.71e+03 (3.80e+00) - | 2.72e+03 (8.96e+00) = | 2.72e+03 (7.47e+00) - | 2.71e+03 (4.26e+00) - | 2.73e+03 (5.84e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (1.93e-01) | 2.70e+03 (1.40e-01) = | 2.70e+03 (1.27e-01) = | 2.70e+03 (2.07e-01) = | 2.70e+03 (1.60e-01) = | 2.70e+03 (2.79e-01) = |
| CEC14_F27: Composition Function 5_30D | 3.53e+03 (1.12e+02) | 3.24e+03 (8.14e+01) - | 3.48e+03 (1.10e+02) = | 3.37e+03 (6.99e+01) - | 3.31e+03 (9.62e+01) - | 3.50e+03 (1.16e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.73e+03 (4.96e+01) | 3.71e+03 (8.69e+01) = | 3.77e+03 (8.80e+01) = | 3.80e+03 (1.37e+02) = | 3.73e+03 (8.43e+01) = | 3.81e+03 (1.32e+02) = |
| CEC14_F29: Composition Function 7_30D | 1.15e+04 (6.18e+03) | 6.39e+05 (3.78e+06) + | 1.64e+04 (1.12e+04) = | 1.78e+06 (6.73e+06) + | 8.63e+03 (1.59e+04) = | 1.53e+04 (1.44e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 3.13e+02 (1.62e+02) | 2.50e+08 (2.65e+08) + | 1.05e+03 (2.35e+03) = | 2.22e+06 (4.13e+06) + | 2.09e+02 (2.26e+01) - | 3.16e+03 (7.17e+03) + |
| CEC14_F30: Composition Function 8_30D | 2.66e+05 (3.44e+05) | 1.51e+07 (2.10e+07) + | 7.69e+05 (1.40e+06) = | 7.90e+06 (1.68e+07) + | 5.37e+05 (2.09e+06) = | 2.84e+05 (3.85e+05) = |
| CEC14_F3: Rotated Discus Function_30D | 1.43e+03 (3.90e+03) | 8.84e+03 (2.43e+03) + | 2.46e+03 (5.62e+03) = | 8.56e+03 (6.53e+03) + | 1.51e+03 (1.82e+03) = | 7.33e+02 (3.46e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 4.85e+02 (6.04e+01) | 5.66e+02 (2.75e+01) + | 5.17e+02 (5.86e+01) = | 5.61e+02 (4.18e+01) + | 5.29e+02 (3.80e+01) = | 5.33e+02 (5.38e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (6.52e-02) | 5.21e+02 (6.21e-02) = | 5.21e+02 (3.73e-02) = | 5.21e+02 (6.56e-02) = | 5.21e+02 (6.54e-02) = | 5.21e+02 (3.69e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.19e+02 (3.63e+00) | 6.12e+02 (3.91e+00) - | 6.19e+02 (3.18e+00) = | 6.12e+02 (3.27e+00) - | 6.10e+02 (5.56e+00) - | 6.21e+02 (3.74e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (2.58e-02) | 7.04e+02 (3.02e+00) + | 7.00e+02 (2.57e-02) = | 7.01e+02 (4.85e-01) + | 7.00e+02 (2.64e-02) = | 7.00e+02 (9.36e-02) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.65e+02 (2.84e+01) | 8.62e+02 (1.78e+01) = | 8.67e+02 (3.21e+01) = | 8.52e+02 (1.56e+01) = | 8.42e+02 (1.26e+01) - | 8.75e+02 (3.41e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.00e+03 (2.76e+01) | 9.80e+02 (3.40e+01) = | 1.00e+03 (3.93e+01) = | 9.67e+02 (2.34e+01) - | 9.58e+02 (2.01e+01) - | 1.00e+03 (4.15e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 10 | 5 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 13 | 11 | 6 |
| ILSM-noMem | 1 | 20 | 9 |
| ILSM-noUpd | 3 | 26 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.7 |
| ILSM-lin | 3.167 |
| ILSMGWO | 3.167 |
| ILSM-noUpd | 3.7 |
| ILSM-lin-noMem | 4 |
| GWO | 4.267 |

Friedman chi2 = 14.91, p = 0.01073; Iman-Davenport F = 3.202, p = 0.009003; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.4667 | -0.9661 | 0.334 | 0.8086 | False |
| ILSM-lin | 0 | 0 | 1 | 1 | False |
| ILSM-noUpd | 0.5333 | 1.104 | 0.2695 | 0.8086 | False |
| ILSM-lin-noMem | 0.8333 | 1.725 | 0.0845 | 0.338 | False |
| GWO | 1.1 | 2.277 | 0.02277 | 0.1139 | False |
