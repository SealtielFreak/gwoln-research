# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 1.01e+04 (7.99e+03) | 6.24e+03 (2.92e+03) = | 7.11e+03 (2.06e+03) = | 6.16e+03 (8.96e+02) = | 4.33e+03 (8.18e+02) - | 5.09e+03 (1.28e+03) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.52e+04 (4.22e+02) | 8.32e+03 (7.22e+03) - | 1.52e+04 (5.09e+02) = | 9.61e+03 (4.85e+03) - | 1.47e+04 (5.15e+03) - | 1.17e+04 (7.79e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (2.88e-01) | 1.20e+03 (4.67e-01) = | 1.20e+03 (4.04e-01) = | 1.20e+03 (3.58e-01) = | 1.20e+03 (3.83e-01) = | 1.20e+03 (4.87e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.44e-01) | 1.30e+03 (1.15e-01) + | 1.30e+03 (1.33e-01) = | 1.30e+03 (2.15e-01) = | 1.30e+03 (8.47e-02) = | 1.30e+03 (1.89e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (5.43e-02) | 1.40e+03 (7.22e-01) = | 1.40e+03 (5.39e-02) = | 1.40e+03 (4.05e-01) + | 1.40e+03 (4.25e-01) = | 1.40e+03 (6.95e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.56e+03 (2.06e+01) | 1.57e+03 (7.21e+01) = | 1.57e+03 (3.42e+01) = | 1.59e+03 (9.54e+01) + | 1.53e+03 (1.53e+01) - | 1.59e+03 (1.00e+02) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (1.07e+00) | 1.62e+03 (5.37e-01) = | 1.62e+03 (7.34e-01) = | 1.62e+03 (9.07e-01) = | 1.62e+03 (4.96e-01) = | 1.62e+03 (7.43e-01) = |
| CEC14_F17: Hybrid Function 1_50D | 4.94e+05 (4.78e+05) | 2.41e+06 (2.28e+06) + | 6.18e+05 (5.45e+05) = | 2.57e+06 (1.53e+06) + | 7.29e+05 (5.77e+05) = | 6.81e+05 (6.04e+05) = |
| CEC14_F18: Hybrid Function 2_50D | 1.26e+05 (3.54e+04) | 2.37e+05 (8.26e+04) + | 1.29e+05 (4.20e+04) = | 1.85e+05 (4.94e+04) + | 1.81e+05 (5.89e+04) + | 1.25e+05 (4.16e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.96e+03 (7.66e+01) | 3.48e+03 (1.15e+04) + | 2.00e+03 (1.54e+02) = | 2.61e+03 (2.68e+03) + | 1.99e+03 (5.00e+02) = | 2.00e+03 (1.33e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 7.30e+06 (2.85e+06) | 6.25e+07 (4.10e+07) + | 1.11e+07 (6.23e+06) + | 3.54e+07 (2.17e+07) + | 9.94e+06 (7.62e+06) = | 1.10e+07 (5.45e+06) = |
| CEC14_F20: Hybrid Function 4_50D | 1.40e+05 (5.26e+04) | 2.73e+05 (7.88e+04) + | 1.66e+05 (3.86e+04) = | 2.65e+05 (6.16e+04) + | 2.27e+05 (8.58e+04) + | 1.52e+05 (4.24e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 3.21e+05 (3.08e+05) | 1.59e+06 (9.84e+05) + | 5.16e+05 (3.49e+05) = | 1.52e+06 (9.20e+05) + | 4.83e+05 (5.29e+05) = | 4.53e+05 (3.59e+05) = |
| CEC14_F22: Hybrid Function 6_50D | 4.43e+03 (8.99e+02) | 6.65e+03 (2.02e+03) + | 4.70e+03 (4.13e+02) = | 5.58e+03 (1.17e+03) + | 4.77e+03 (9.61e+02) = | 4.37e+03 (7.61e+02) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (5.67e-02) | 2.54e+03 (1.96e-01) + | 2.54e+03 (4.59e-01) + | 2.54e+03 (9.05e+00) + | 2.54e+03 (2.99e-02) = | 2.54e+03 (6.25e-01) + |
| CEC14_F24: Composition Function 2_50D | 2.71e+03 (1.03e+01) | 2.60e+03 (2.46e-01) - | 2.71e+03 (1.02e+01) = | 2.72e+03 (9.10e+00) + | 2.70e+03 (1.39e+01) = | 2.71e+03 (1.50e+01) = |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (1.57e+01) | 2.73e+03 (7.62e+00) - | 2.75e+03 (1.98e+01) = | 2.74e+03 (1.01e+01) - | 2.72e+03 (6.69e+00) - | 2.76e+03 (1.18e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.70e+03 (1.00e+02) | 2.80e+03 (1.00e+02) = | 2.70e+03 (1.00e+02) = | 2.70e+03 (1.03e+02) = | 2.75e+03 (1.01e+02) = | 2.70e+03 (1.00e+02) = |
| CEC14_F27: Composition Function 5_50D | 4.07e+03 (9.20e+01) | 3.57e+03 (1.23e+02) - | 4.15e+03 (1.46e+02) = | 3.78e+03 (1.27e+02) - | 3.60e+03 (1.40e+02) - | 4.19e+03 (1.62e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.38e+03 (7.00e+02) | 4.50e+03 (8.10e+02) = | 4.40e+03 (5.56e+02) = | 4.73e+03 (7.63e+02) = | 4.52e+03 (5.07e+02) = | 4.68e+03 (8.80e+02) = |
| CEC14_F29: Composition Function 7_50D | 1.77e+05 (2.11e+05) | 2.78e+07 (4.98e+07) + | 3.36e+05 (4.30e+05) + | 3.25e+07 (4.76e+07) + | 3.41e+05 (4.12e+06) = | 3.94e+05 (7.84e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_50D | 5.53e+04 (3.21e+05) | 1.88e+09 (1.24e+09) + | 2.20e+06 (4.56e+06) + | 4.38e+08 (5.47e+08) + | 1.50e+04 (5.69e+04) = | 1.20e+07 (5.27e+07) + |
| CEC14_F30: Composition Function 8_50D | 4.66e+06 (3.23e+06) | 1.01e+08 (8.40e+07) + | 1.09e+07 (8.19e+06) + | 6.67e+07 (4.89e+07) + | 6.24e+06 (8.37e+06) = | 6.49e+06 (3.37e+06) = |
| CEC14_F3: Rotated Discus Function_50D | 2.31e+04 (1.36e+04) | 3.46e+04 (1.04e+04) = | 3.35e+04 (1.65e+04) = | 5.60e+04 (1.85e+04) + | 4.26e+04 (1.91e+04) + | 2.35e+04 (1.14e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.85e+02 (6.48e+01) | 7.44e+02 (8.91e+01) + | 6.58e+02 (8.75e+01) + | 6.76e+02 (1.52e+02) + | 5.45e+02 (7.62e+01) = | 6.41e+02 (6.49e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.51e-02) | 5.21e+02 (5.57e-02) = | 5.21e+02 (4.87e-02) = | 5.21e+02 (3.88e-02) = | 5.21e+02 (4.98e-02) = | 5.21e+02 (4.27e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.43e+02 (5.31e+00) | 6.27e+02 (5.17e+00) - | 6.43e+02 (5.94e+00) = | 6.29e+02 (5.42e+00) - | 6.23e+02 (4.99e+00) - | 6.45e+02 (4.03e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (2.99e-01) | 7.16e+02 (7.74e+00) + | 7.01e+02 (4.24e-01) + | 7.09e+02 (7.24e+00) + | 7.00e+02 (1.85e-01) = | 7.01e+02 (9.62e-01) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.71e+02 (3.71e+01) | 9.49e+02 (3.42e+01) - | 9.71e+02 (4.40e+01) = | 9.24e+02 (2.12e+01) - | 8.99e+02 (1.99e+01) - | 9.77e+02 (3.82e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.12e+03 (5.25e+01) | 1.08e+03 (4.42e+01) - | 1.13e+03 (5.55e+01) = | 1.07e+03 (4.04e+01) - | 1.03e+03 (2.80e+01) - | 1.14e+03 (4.08e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 9 | 7 |
| ILSM-lin | 7 | 23 | 0 |
| ILSM-lin-noMem | 17 | 7 | 6 |
| ILSM-noMem | 3 | 19 | 8 |
| ILSM-noUpd | 5 | 23 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.7 |
| ILSM-noMem | 2.733 |
| ILSM-lin | 3.367 |
| ILSM-noUpd | 3.633 |
| ILSM-lin-noMem | 4.233 |
| GWO | 4.333 |

Friedman chi2 = 21.39, p = 0.0006834; Iman-Davenport F = 4.823, p = 0.000414; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.03333 | 0.06901 | 0.945 | 0.945 | False |
| ILSM-lin | 0.6667 | 1.38 | 0.1675 | 0.3351 | False |
| ILSM-noUpd | 0.9333 | 1.932 | 0.05334 | 0.16 | False |
| ILSM-lin-noMem | 1.533 | 3.174 | 0.001502 | 0.006008 | True |
| GWO | 1.633 | 3.381 | 0.0007214 | 0.003607 | True |
