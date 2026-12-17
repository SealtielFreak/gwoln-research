# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 5.99e+03 (1.73e+03) | 6.47e+03 (1.15e+03) = | 5.61e+03 (1.97e+03) = | 6.28e+03 (1.23e+03) = | 4.92e+03 (8.77e+02) - | 5.87e+03 (7.54e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.50e+04 (6.71e+02) | 8.17e+03 (7.98e+03) - | 1.51e+04 (9.04e+02) = | 9.30e+03 (2.48e+03) - | 1.08e+04 (6.95e+03) - | 7.42e+03 (7.99e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (4.46e-01) | 1.20e+03 (5.60e-01) = | 1.20e+03 (3.93e-01) = | 1.20e+03 (3.91e-01) = | 1.20e+03 (3.17e-01) = | 1.20e+03 (4.05e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.45e-01) | 1.30e+03 (8.21e-02) + | 1.30e+03 (1.68e-01) = | 1.30e+03 (1.43e-01) = | 1.30e+03 (1.49e-01) = | 1.30e+03 (1.25e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (8.83e-02) | 1.40e+03 (7.19e-01) = | 1.40e+03 (9.32e-02) = | 1.40e+03 (3.98e-01) = | 1.40e+03 (5.36e-01) + | 1.40e+03 (6.12e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.57e+03 (3.95e+01) | 1.59e+03 (7.20e+01) = | 1.59e+03 (7.00e+01) = | 1.68e+03 (2.21e+02) + | 1.54e+03 (2.54e+01) - | 1.66e+03 (1.14e+02) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (7.43e-01) | 1.62e+03 (7.39e-01) = | 1.62e+03 (1.26e+00) = | 1.62e+03 (8.00e-01) = | 1.62e+03 (6.88e-01) = | 1.62e+03 (1.06e+00) = |
| CEC14_F17: Hybrid Function 1_50D | 3.24e+05 (1.63e+05) | 2.35e+06 (2.59e+06) + | 5.09e+05 (4.67e+05) + | 2.11e+06 (2.30e+06) + | 3.29e+05 (2.81e+05) = | 4.77e+05 (2.90e+05) = |
| CEC14_F18: Hybrid Function 2_50D | 1.37e+05 (3.13e+04) | 1.98e+05 (5.28e+04) + | 1.40e+05 (3.06e+04) = | 1.89e+05 (3.75e+04) + | 1.97e+05 (3.63e+04) + | 1.36e+05 (3.88e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.95e+03 (1.39e+01) | 3.18e+03 (4.13e+03) + | 1.97e+03 (4.91e+01) = | 2.06e+03 (4.66e+02) + | 1.95e+03 (5.47e+01) = | 1.96e+03 (4.91e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 5.50e+06 (2.57e+06) | 6.19e+07 (4.74e+07) + | 7.06e+06 (4.08e+06) = | 4.26e+07 (2.74e+07) + | 5.76e+06 (2.95e+06) = | 8.60e+06 (5.98e+06) + |
| CEC14_F20: Hybrid Function 4_50D | 1.00e+05 (4.98e+04) | 2.41e+05 (8.03e+04) + | 1.40e+05 (4.39e+04) = | 2.57e+05 (9.38e+04) + | 1.80e+05 (4.43e+04) + | 1.41e+05 (5.12e+04) = |
| CEC14_F21: Hybrid Function 5_50D | 2.76e+05 (3.73e+05) | 1.71e+06 (2.26e+06) + | 4.08e+05 (6.78e+05) = | 1.27e+06 (1.30e+06) + | 2.70e+05 (3.70e+05) = | 4.33e+05 (3.80e+05) = |
| CEC14_F22: Hybrid Function 6_50D | 4.44e+03 (1.14e+03) | 6.83e+03 (8.82e+02) + | 4.87e+03 (1.25e+03) = | 5.38e+03 (1.23e+03) = | 4.50e+03 (1.33e+03) = | 4.94e+03 (9.70e+02) = |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (5.29e-03) | 2.54e+03 (1.68e-01) + | 2.54e+03 (1.84e-02) + | 2.55e+03 (8.26e+00) + | 2.54e+03 (2.87e-01) + | 2.54e+03 (3.48e-01) + |
| CEC14_F24: Composition Function 2_50D | 2.71e+03 (1.20e+01) | 2.60e+03 (6.24e-02) - | 2.72e+03 (1.17e+01) = | 2.72e+03 (1.10e+01) = | 2.71e+03 (1.90e+01) = | 2.72e+03 (1.62e+01) = |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (1.71e+01) | 2.73e+03 (8.90e+00) - | 2.76e+03 (1.54e+01) = | 2.74e+03 (1.39e+01) - | 2.72e+03 (1.04e+01) - | 2.75e+03 (1.70e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.80e+03 (9.99e+01) | 2.80e+03 (1.00e+02) = | 2.80e+03 (1.00e+02) = | 2.80e+03 (1.05e+02) = | 2.70e+03 (1.00e+02) = | 2.75e+03 (1.00e+02) = |
| CEC14_F27: Composition Function 5_50D | 4.16e+03 (1.75e+02) | 3.66e+03 (1.04e+02) - | 4.18e+03 (1.12e+02) = | 3.85e+03 (2.07e+02) - | 3.73e+03 (1.35e+02) - | 4.19e+03 (1.52e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.65e+03 (7.61e+02) | 4.58e+03 (7.94e+02) = | 4.76e+03 (8.61e+02) = | 4.91e+03 (7.63e+02) = | 4.61e+03 (1.11e+03) = | 5.48e+03 (8.41e+02) + |
| CEC14_F29: Composition Function 7_50D | 5.56e+04 (3.86e+04) | 7.83e+06 (3.65e+07) + | 1.45e+05 (1.84e+05) = | 5.05e+07 (7.32e+07) + | 3.99e+05 (1.73e+07) = | 3.56e+05 (5.02e+05) + |
| CEC14_F2: Rotated Bent Cigar Function_50D | 7.93e+03 (1.35e+04) | 2.49e+09 (2.53e+09) + | 2.62e+04 (4.20e+04) = | 3.34e+08 (5.93e+08) + | 3.37e+04 (1.98e+05) + | 5.45e+06 (2.08e+07) + |
| CEC14_F30: Composition Function 8_50D | 1.44e+06 (1.45e+06) | 9.97e+07 (8.44e+07) + | 2.28e+06 (2.19e+06) = | 5.64e+07 (5.08e+07) + | 3.22e+06 (2.99e+06) + | 3.82e+06 (2.28e+06) + |
| CEC14_F3: Rotated Discus Function_50D | 1.32e+04 (1.63e+04) | 2.99e+04 (1.27e+04) + | 1.87e+04 (1.09e+04) = | 6.05e+04 (4.02e+04) + | 3.48e+04 (1.75e+04) + | 1.57e+04 (1.11e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.49e+02 (5.34e+01) | 7.49e+02 (1.55e+02) + | 5.89e+02 (7.21e+01) = | 7.65e+02 (1.80e+02) + | 5.79e+02 (8.60e+01) = | 6.25e+02 (7.56e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (5.67e-02) | 5.21e+02 (3.22e-02) = | 5.21e+02 (6.00e-02) = | 5.21e+02 (5.88e-02) = | 5.21e+02 (4.12e-02) = | 5.21e+02 (5.58e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.45e+02 (5.60e+00) | 6.26e+02 (3.63e+00) - | 6.45e+02 (6.76e+00) = | 6.31e+02 (6.64e+00) - | 6.30e+02 (6.32e+00) - | 6.47e+02 (6.32e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (8.98e-02) | 7.23e+02 (1.04e+01) + | 7.00e+02 (4.70e-01) + | 7.08e+02 (9.45e+00) + | 7.00e+02 (4.35e-01) + | 7.01e+02 (8.42e-01) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 9.96e+02 (4.95e+01) | 9.45e+02 (4.95e+01) - | 9.98e+02 (4.63e+01) = | 9.27e+02 (1.83e+01) - | 9.21e+02 (3.29e+01) - | 1.00e+03 (3.89e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.16e+03 (5.92e+01) | 1.07e+03 (6.56e+01) - | 1.16e+03 (4.95e+01) = | 1.08e+03 (2.76e+01) - | 1.05e+03 (4.87e+01) - | 1.17e+03 (5.22e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 8 | 7 |
| ILSM-lin | 3 | 27 | 0 |
| ILSM-lin-noMem | 14 | 10 | 6 |
| ILSM-noMem | 8 | 14 | 8 |
| ILSM-noUpd | 9 | 20 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.367 |
| ILSM-noMem | 2.667 |
| ILSM-lin | 3.433 |
| ILSM-noUpd | 3.967 |
| GWO | 4.167 |
| ILSM-lin-noMem | 4.4 |

Friedman chi2 = 29.62, p = 1.753e-05; Iman-Davenport F = 7.135, p = 5.377e-06; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.3 | 0.6211 | 0.5346 | 0.5346 | False |
| ILSM-lin | 1.067 | 2.208 | 0.02723 | 0.05446 | False |
| ILSM-noUpd | 1.6 | 3.312 | 0.0009253 | 0.002776 | True |
| GWO | 1.8 | 3.726 | 0.0001943 | 0.0007771 | True |
| ILSM-lin-noMem | 2.033 | 4.209 | 2.56e-05 | 0.000128 | True |
