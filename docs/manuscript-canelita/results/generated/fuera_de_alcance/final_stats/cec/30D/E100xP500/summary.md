# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 7.02e+03 (3.94e+03) | 3.50e+03 (1.16e+03) = | 3.59e+03 (3.30e+03) = | 2.98e+03 (8.01e+02) - | 2.27e+03 (4.29e+02) - | 2.57e+03 (6.50e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.29e+03 (5.51e+02) | 7.41e+03 (4.25e+03) = | 8.32e+03 (5.54e+02) = | 5.19e+03 (3.99e+03) = | 5.52e+03 (4.14e+03) = | 5.84e+03 (3.93e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.47e-01) | 1.20e+03 (3.33e-01) = | 1.20e+03 (3.89e-01) = | 1.20e+03 (4.66e-01) = | 1.20e+03 (4.72e-01) = | 1.20e+03 (4.72e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.17e-01) | 1.30e+03 (1.17e-01) = | 1.30e+03 (1.32e-01) = | 1.30e+03 (1.21e-01) = | 1.30e+03 (8.20e-02) = | 1.30e+03 (1.30e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (9.96e-02) | 1.40e+03 (6.31e-01) = | 1.40e+03 (6.48e-02) = | 1.40e+03 (8.04e-02) = | 1.40e+03 (2.46e-01) = | 1.40e+03 (9.05e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.51e+03 (6.01e+00) | 1.52e+03 (4.16e+00) + | 1.51e+03 (8.03e+00) = | 1.51e+03 (5.29e+00) = | 1.51e+03 (5.34e+00) = | 1.52e+03 (9.88e+00) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (6.13e-01) | 1.61e+03 (8.70e-01) = | 1.61e+03 (7.39e-01) = | 1.61e+03 (6.22e-01) - | 1.61e+03 (4.76e-01) - | 1.61e+03 (4.61e-01) - |
| CEC14_F17: Hybrid Function 1_30D | 1.12e+05 (6.83e+04) | 4.27e+05 (9.32e+05) + | 1.43e+05 (9.06e+04) = | 2.79e+05 (2.42e+05) + | 1.44e+05 (2.41e+05) = | 1.09e+05 (1.45e+05) = |
| CEC14_F18: Hybrid Function 2_30D | 6.29e+04 (2.03e+04) | 1.08e+05 (4.31e+04) + | 6.21e+04 (2.20e+04) = | 1.05e+05 (4.05e+04) + | 9.67e+04 (2.88e+04) + | 6.20e+04 (2.80e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.92e+03 (1.21e+01) | 2.23e+03 (2.83e+03) + | 1.93e+03 (1.57e+02) = | 1.94e+03 (4.25e+02) = | 1.93e+03 (1.01e+02) = | 1.93e+03 (9.92e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 6.39e+06 (5.27e+06) | 2.90e+07 (2.43e+07) + | 1.10e+07 (5.55e+06) = | 1.94e+07 (1.11e+07) + | 4.37e+06 (4.77e+06) = | 8.13e+06 (5.73e+06) = |
| CEC14_F20: Hybrid Function 4_30D | 7.96e+04 (3.81e+04) | 1.39e+05 (5.06e+04) + | 8.17e+04 (4.30e+04) = | 1.21e+05 (5.35e+04) + | 9.46e+04 (7.39e+04) = | 7.95e+04 (5.21e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 3.32e+04 (1.76e+04) | 5.69e+05 (5.01e+05) + | 3.68e+04 (1.45e+04) = | 8.32e+04 (6.20e+04) + | 4.05e+04 (2.48e+04) = | 3.66e+04 (1.32e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 3.26e+03 (5.32e+02) | 5.37e+03 (1.59e+03) + | 3.11e+03 (5.43e+02) = | 3.66e+03 (9.30e+02) = | 3.23e+03 (6.61e+02) = | 3.10e+03 (3.92e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (3.77e-03) | 2.52e+03 (2.29e+00) + | 2.52e+03 (1.83e+00) + | 2.54e+03 (5.09e+00) + | 2.52e+03 (7.77e-03) = | 2.52e+03 (2.30e+00) + |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (8.48e+00) | 2.60e+03 (1.74e-01) - | 2.64e+03 (7.89e+00) = | 2.64e+03 (5.47e+00) = | 2.64e+03 (9.08e+00) = | 2.64e+03 (6.92e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.72e+03 (1.01e+01) | 2.71e+03 (4.13e+00) - | 2.72e+03 (1.11e+01) = | 2.72e+03 (4.91e+00) = | 2.71e+03 (4.77e+00) - | 2.73e+03 (7.32e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (9.25e-02) | 2.70e+03 (1.07e-01) = | 2.70e+03 (1.27e-01) = | 2.70e+03 (1.10e-01) = | 2.70e+03 (1.14e-01) = | 2.70e+03 (1.21e-01) = |
| CEC14_F27: Composition Function 5_30D | 3.47e+03 (1.09e+02) | 3.26e+03 (1.01e+02) - | 3.48e+03 (1.43e+02) = | 3.33e+03 (1.33e+02) - | 3.23e+03 (8.08e+01) - | 3.50e+03 (1.08e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.72e+03 (9.36e+01) | 3.74e+03 (8.05e+01) = | 3.74e+03 (7.25e+01) = | 3.76e+03 (1.07e+02) = | 3.70e+03 (7.59e+01) = | 3.79e+03 (1.53e+02) = |
| CEC14_F29: Composition Function 7_30D | 1.80e+04 (2.55e+04) | 1.66e+06 (4.03e+06) + | 5.53e+04 (1.32e+05) = | 2.17e+06 (8.01e+06) + | 5.05e+04 (1.69e+05) = | 3.49e+04 (8.57e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 9.04e+03 (1.19e+04) | 2.07e+08 (2.82e+08) + | 1.94e+04 (2.79e+04) = | 1.04e+07 (1.98e+07) + | 1.33e+04 (1.93e+04) = | 1.55e+04 (2.47e+04) = |
| CEC14_F30: Composition Function 8_30D | 1.06e+06 (1.85e+06) | 2.22e+07 (3.13e+07) + | 4.01e+06 (8.12e+06) = | 1.75e+07 (2.24e+07) + | 1.40e+06 (4.89e+06) = | 9.88e+05 (1.76e+06) = |
| CEC14_F3: Rotated Discus Function_30D | 5.11e+03 (8.08e+03) | 9.20e+03 (5.53e+03) = | 5.21e+03 (8.51e+03) = | 8.87e+03 (5.88e+03) = | 4.73e+03 (6.22e+03) = | 6.38e+03 (6.63e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 5.38e+02 (3.68e+01) | 5.57e+02 (3.41e+01) + | 5.45e+02 (1.66e+01) = | 5.75e+02 (4.10e+01) + | 5.38e+02 (2.00e+01) = | 5.37e+02 (4.06e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (9.81e-02) | 5.21e+02 (5.92e-02) = | 5.21e+02 (8.47e-02) = | 5.21e+02 (6.66e-02) = | 5.21e+02 (6.31e-02) = | 5.21e+02 (5.33e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.18e+02 (5.69e+00) | 6.11e+02 (3.72e+00) - | 6.18e+02 (3.37e+00) = | 6.12e+02 (3.79e+00) - | 6.07e+02 (3.32e+00) - | 6.20e+02 (3.50e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (2.47e-02) | 7.03e+02 (2.77e+00) + | 7.00e+02 (1.15e-01) + | 7.01e+02 (1.67e-01) + | 7.00e+02 (1.11e-02) = | 7.00e+02 (6.35e-02) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.57e+02 (1.79e+01) | 8.65e+02 (2.91e+01) = | 8.60e+02 (2.27e+01) = | 8.50e+02 (1.84e+01) = | 8.37e+02 (1.22e+01) - | 8.66e+02 (2.21e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 9.91e+02 (2.81e+01) | 9.79e+02 (3.98e+01) = | 9.86e+02 (3.33e+01) = | 9.64e+02 (2.04e+01) - | 9.59e+02 (3.04e+01) = | 9.88e+02 (3.36e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 12 | 4 |
| ILSM-lin | 2 | 28 | 0 |
| ILSM-lin-noMem | 11 | 14 | 5 |
| ILSM-noMem | 1 | 23 | 6 |
| ILSM-noUpd | 3 | 25 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.5 |
| ILSMGWO | 3.033 |
| ILSM-noUpd | 3.2 |
| ILSM-lin | 3.7 |
| ILSM-lin-noMem | 3.867 |
| GWO | 4.7 |

Friedman chi2 = 25.05, p = 0.0001364; Iman-Davenport F = 5.813, p = 6.35e-05; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5333 | -1.104 | 0.2695 | 0.5391 | False |
| ILSM-noUpd | 0.1667 | 0.345 | 0.7301 | 0.7301 | False |
| ILSM-lin | 0.6667 | 1.38 | 0.1675 | 0.5026 | False |
| ILSM-lin-noMem | 0.8333 | 1.725 | 0.0845 | 0.338 | False |
| GWO | 1.667 | 3.45 | 0.0005599 | 0.0028 | True |
