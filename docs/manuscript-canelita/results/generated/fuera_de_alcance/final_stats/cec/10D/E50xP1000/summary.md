# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.19e+03 (3.17e+02) | 1.23e+03 (3.04e+02) = | 1.08e+03 (1.20e+02) = | 1.17e+03 (1.30e+02) = | 1.10e+03 (1.23e+02) = | 1.10e+03 (1.51e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 2.18e+03 (9.93e+02) | 1.66e+03 (6.75e+02) = | 1.83e+03 (9.36e+02) = | 1.59e+03 (5.38e+02) = | 1.67e+03 (1.03e+03) = | 1.56e+03 (3.23e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (2.25e-01) | 1.20e+03 (3.52e-01) = | 1.20e+03 (2.59e-01) = | 1.20e+03 (3.25e-01) = | 1.20e+03 (3.54e-01) = | 1.20e+03 (3.47e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (5.18e-02) | 1.30e+03 (9.35e-02) = | 1.30e+03 (1.13e-01) = | 1.30e+03 (8.73e-02) = | 1.30e+03 (6.48e-02) = | 1.30e+03 (7.03e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (5.75e-02) | 1.40e+03 (1.33e-01) = | 1.40e+03 (1.20e-01) = | 1.40e+03 (9.54e-02) = | 1.40e+03 (8.04e-02) = | 1.40e+03 (1.08e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (6.62e-01) | 1.50e+03 (5.85e-01) + | 1.50e+03 (6.18e-01) = | 1.50e+03 (9.61e-01) = | 1.50e+03 (9.16e-01) = | 1.50e+03 (6.39e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (3.95e-01) | 1.60e+03 (6.68e-01) = | 1.60e+03 (3.77e-01) = | 1.60e+03 (7.20e-01) = | 1.60e+03 (6.10e-01) = | 1.60e+03 (6.39e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 3.54e+03 (1.44e+03) | 1.12e+04 (9.39e+03) + | 4.03e+03 (1.66e+03) = | 7.12e+03 (8.51e+03) + | 4.79e+03 (4.63e+03) = | 3.17e+03 (9.92e+02) = |
| CEC14_F18: Hybrid Function 2_10D | 2.42e+03 (1.75e+03) | 3.06e+04 (1.40e+04) + | 2.54e+03 (1.80e+03) = | 2.90e+03 (3.36e+03) = | 2.83e+03 (1.68e+03) = | 2.12e+03 (1.56e+03) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (4.25e+00) | 1.91e+03 (6.07e+00) + | 1.91e+03 (4.45e+00) = | 1.90e+03 (7.62e+00) = | 1.90e+03 (2.78e+00) = | 1.90e+03 (4.57e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 1.63e+04 (3.41e+04) | 4.61e+05 (4.71e+05) + | 1.60e+04 (5.81e+04) = | 3.90e+04 (6.17e+04) = | 2.41e+04 (7.16e+04) = | 1.41e+04 (4.07e+04) = |
| CEC14_F20: Hybrid Function 4_10D | 7.05e+03 (7.46e+03) | 2.06e+04 (1.48e+04) + | 7.21e+03 (6.24e+03) = | 1.02e+04 (9.16e+03) = | 7.41e+03 (8.94e+03) = | 5.76e+03 (5.19e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.44e+03 (3.07e+02) | 6.08e+03 (5.99e+03) + | 2.45e+03 (3.08e+02) = | 2.40e+03 (3.36e+02) = | 2.28e+03 (2.28e+02) = | 2.40e+03 (3.07e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.44e+03 (2.17e+02) | 2.23e+03 (2.18e+02) = | 2.32e+03 (2.18e+02) = | 2.22e+03 (2.16e+02) = | 2.22e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.52e+03 (4.22e+01) = | 2.54e+03 (4.55e-13) = | 2.54e+03 (2.00e-10) + | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (7.31e+00) | 2.52e+03 (9.86e+00) = | 2.52e+03 (6.57e+00) = | 2.51e+03 (3.21e+00) = | 2.51e+03 (4.73e+00) = | 2.52e+03 (7.90e+00) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (8.80e-02) | 2.70e+03 (2.82e-01) = | 2.70e+03 (2.41e-01) = | 2.70e+03 (1.60e-01) = | 2.70e+03 (5.97e-02) = | 2.70e+03 (9.33e-02) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (9.07e-02) | 2.70e+03 (5.22e-02) = | 2.70e+03 (8.58e-02) = | 2.70e+03 (7.29e-02) - | 2.70e+03 (5.20e-02) = | 2.70e+03 (8.41e-02) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (2.08e-01) | 3.10e+03 (3.96e+02) = | 3.10e+03 (1.85e-01) = | 3.10e+03 (3.20e+02) = | 3.10e+03 (3.96e+02) = | 3.10e+03 (2.98e-01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (2.25e+01) | 3.17e+03 (1.11e+02) = | 3.18e+03 (1.13e+01) = | 3.18e+03 (9.91e+01) = | 3.18e+03 (9.79e+01) = | 3.18e+03 (5.24e+01) = |
| CEC14_F29: Composition Function 7_10D | 5.10e+06 (8.11e+05) | 5.31e+06 (3.66e+05) + | 4.89e+06 (8.11e+05) = | 5.31e+06 (8.11e+05) = | 5.10e+06 (8.11e+05) = | 4.50e+06 (8.11e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 1.10e+03 (2.34e+03) | 6.53e+04 (4.10e+04) + | 9.16e+02 (1.55e+03) = | 1.70e+03 (2.79e+03) = | 2.05e+03 (2.87e+03) = | 9.94e+02 (1.73e+03) = |
| CEC14_F30: Composition Function 8_10D | 4.99e+04 (4.44e+04) | 5.99e+04 (2.44e+04) = | 4.41e+04 (5.03e+04) = | 4.04e+04 (4.78e+04) = | 3.99e+04 (4.49e+04) = | 3.84e+04 (4.42e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 8.48e+02 (1.74e+03) | 7.49e+02 (4.69e+02) = | 5.52e+02 (5.29e+02) = | 5.14e+02 (4.07e+02) = | 6.51e+02 (5.11e+02) = | 6.15e+02 (8.84e+02) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (3.03e+01) | 4.35e+02 (4.44e-01) + | 4.35e+02 (3.02e+01) = | 4.35e+02 (2.63e+01) = | 4.35e+02 (3.00e+01) = | 4.35e+02 (3.04e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.34e-01) | 5.20e+02 (6.92e-02) = | 5.20e+02 (1.21e-01) = | 5.20e+02 (4.43e-02) = | 5.20e+02 (9.39e-02) = | 5.20e+02 (9.12e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.78e+00) | 6.01e+02 (1.01e+00) = | 6.02e+02 (1.84e+00) = | 6.01e+02 (1.53e+00) = | 6.00e+02 (1.20e+00) - | 6.02e+02 (1.94e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (7.38e-02) | 7.01e+02 (2.29e-01) + | 7.00e+02 (6.71e-02) = | 7.00e+02 (5.61e-02) = | 7.00e+02 (6.18e-02) = | 7.00e+02 (8.86e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.04e+02 (2.74e+00) | 8.09e+02 (1.04e+01) + | 8.04e+02 (2.98e+00) = | 8.06e+02 (5.70e+00) = | 8.06e+02 (3.73e+00) = | 8.05e+02 (3.98e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.08e+02 (6.96e+00) | 9.15e+02 (1.63e+01) = | 9.10e+02 (4.97e+00) = | 9.08e+02 (2.74e+00) = | 9.08e+02 (6.89e+00) = | 9.09e+02 (5.72e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 12 | 18 | 0 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 2 | 27 | 1 |
| ILSM-noMem | 0 | 29 | 1 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.617 |
| ILSM-noUpd | 2.817 |
| ILSM-lin-noMem | 3.433 |
| ILSM-lin | 3.483 |
| ILSMGWO | 3.483 |
| GWO | 5.167 |

Friedman chi2 = 34.88, p = 1.594e-06; Iman-Davenport F = 8.785, p = 2.659e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8667 | -1.794 | 0.07279 | 0.2911 | False |
| ILSM-noUpd | -0.6667 | -1.38 | 0.1675 | 0.5026 | False |
| ILSM-lin-noMem | -0.05 | -0.1035 | 0.9176 | 1 | False |
| ILSM-lin | 0 | 0 | 1 | 1 | False |
| GWO | 1.683 | 3.485 | 0.0004924 | 0.002462 | True |
