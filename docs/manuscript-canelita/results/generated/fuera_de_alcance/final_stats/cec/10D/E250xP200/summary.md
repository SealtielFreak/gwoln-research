# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.17e+03 (3.15e+02) | 1.26e+03 (2.54e+02) = | 1.14e+03 (1.20e+02) = | 1.16e+03 (2.14e+02) = | 1.14e+03 (1.69e+02) = | 1.16e+03 (1.84e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 2.32e+03 (8.48e+02) | 1.44e+03 (2.92e+02) - | 1.58e+03 (4.87e+02) = | 1.45e+03 (3.97e+02) - | 1.47e+03 (3.59e+02) - | 1.48e+03 (3.64e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (3.66e-01) | 1.20e+03 (3.04e-01) = | 1.20e+03 (4.11e-01) = | 1.20e+03 (3.53e-01) = | 1.20e+03 (3.05e-01) = | 1.20e+03 (4.05e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (1.10e-01) | 1.30e+03 (5.74e-02) = | 1.30e+03 (9.42e-02) = | 1.30e+03 (7.74e-02) = | 1.30e+03 (9.48e-02) = | 1.30e+03 (1.18e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (1.10e-01) | 1.40e+03 (9.64e-02) = | 1.40e+03 (1.02e-01) = | 1.40e+03 (1.46e-01) = | 1.40e+03 (1.37e-01) = | 1.40e+03 (9.80e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (6.65e-01) | 1.50e+03 (9.63e-01) + | 1.50e+03 (4.98e-01) = | 1.50e+03 (4.96e-01) = | 1.50e+03 (4.13e-01) = | 1.50e+03 (7.35e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (7.54e-01) | 1.60e+03 (6.99e-01) = | 1.60e+03 (6.51e-01) = | 1.60e+03 (6.84e-01) = | 1.60e+03 (7.09e-01) = | 1.60e+03 (1.05e+00) = |
| CEC14_F17: Hybrid Function 1_10D | 2.33e+03 (5.31e+02) | 1.40e+04 (1.07e+04) + | 2.59e+03 (9.74e+02) = | 3.62e+03 (2.41e+03) + | 3.08e+03 (1.39e+03) + | 2.39e+03 (4.54e+02) = |
| CEC14_F18: Hybrid Function 2_10D | 1.89e+03 (2.85e+02) | 2.85e+04 (1.33e+04) + | 2.04e+03 (4.53e+02) = | 2.03e+03 (5.79e+02) = | 1.90e+03 (2.59e+02) = | 1.88e+03 (1.52e+02) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (4.24e+00) | 1.91e+03 (7.37e+00) = | 1.91e+03 (8.99e+00) = | 1.91e+03 (9.49e+00) = | 1.91e+03 (3.70e+00) = | 1.91e+03 (8.64e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 4.60e+03 (6.23e+03) | 5.28e+05 (1.36e+06) + | 9.46e+03 (3.05e+04) = | 4.29e+04 (5.12e+04) + | 1.02e+04 (1.34e+04) = | 3.62e+03 (5.67e+03) = |
| CEC14_F20: Hybrid Function 4_10D | 6.44e+03 (6.30e+03) | 2.27e+04 (1.14e+04) + | 6.95e+03 (8.13e+03) = | 8.38e+03 (8.64e+03) = | 6.90e+03 (1.20e+04) = | 5.39e+03 (5.18e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.40e+03 (3.22e+02) | 8.43e+03 (5.94e+03) + | 2.40e+03 (3.31e+02) = | 2.34e+03 (3.83e+02) = | 2.23e+03 (3.90e+02) = | 2.41e+03 (3.75e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.43e+03 (2.17e+02) | 2.27e+03 (2.16e+02) = | 2.43e+03 (2.18e+02) = | 2.43e+03 (2.17e+02) = | 2.33e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.50e+03 (4.09e+01) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (8.98e+00) | 2.52e+03 (9.03e+00) = | 2.52e+03 (9.19e+00) = | 2.52e+03 (8.38e+00) = | 2.52e+03 (5.44e+00) = | 2.52e+03 (1.16e+01) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (4.73e-01) | 2.70e+03 (3.78e-01) = | 2.70e+03 (1.02e+00) = | 2.70e+03 (3.09e-01) = | 2.70e+03 (4.73e-01) = | 2.70e+03 (4.09e-01) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (1.10e-01) | 2.70e+03 (5.73e-02) = | 2.70e+03 (1.14e-01) = | 2.70e+03 (6.30e-02) - | 2.70e+03 (8.10e-02) = | 2.70e+03 (1.29e-01) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (1.76e-01) | 3.10e+03 (9.95e-01) + | 3.10e+03 (1.56e-01) = | 3.10e+03 (2.51e-01) = | 3.10e+03 (3.47e-01) = | 3.10e+03 (2.17e-01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (1.01e+02) | 3.17e+03 (1.08e+02) = | 3.21e+03 (9.98e+01) = | 3.19e+03 (1.11e+02) = | 3.18e+03 (1.14e+02) = | 3.21e+03 (1.01e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (4.24e+05) | 5.31e+06 (3.17e+05) = | 5.31e+06 (4.24e+05) = | 5.31e+06 (8.11e+05) = | 5.31e+06 (6.84e+05) = | 5.31e+06 (3.18e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 6.78e+02 (8.11e+02) | 1.14e+04 (8.79e+03) + | 6.38e+02 (8.47e+02) = | 8.60e+02 (1.59e+03) = | 6.54e+02 (1.05e+03) = | 3.19e+02 (8.79e+02) = |
| CEC14_F30: Composition Function 8_10D | 1.10e+04 (2.68e+04) | 4.68e+04 (7.37e+04) = | 1.04e+04 (2.82e+04) = | 5.01e+04 (4.74e+04) = | 1.22e+04 (4.46e+04) = | 1.28e+04 (4.15e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 3.20e+02 (1.24e+02) | 1.02e+03 (7.53e+02) + | 3.56e+02 (1.45e+02) = | 3.58e+02 (1.05e+02) = | 3.84e+02 (1.21e+02) = | 3.24e+02 (5.86e+01) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (2.28e+01) | 4.35e+02 (3.25e-01) + | 4.35e+02 (5.68e-14) = | 4.35e+02 (4.68e-05) + | 4.35e+02 (5.68e-14) = | 4.35e+02 (2.27e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.44e-01) | 5.20e+02 (1.24e-01) = | 5.20e+02 (1.62e-01) = | 5.20e+02 (1.30e-01) = | 5.20e+02 (8.47e-02) + | 5.20e+02 (1.17e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.88e+00) | 6.01e+02 (1.48e+00) = | 6.02e+02 (1.79e+00) = | 6.01e+02 (2.55e+00) = | 6.01e+02 (1.91e+00) = | 6.03e+02 (1.96e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (6.27e-02) | 7.01e+02 (1.83e-01) + | 7.00e+02 (5.59e-02) = | 7.00e+02 (4.31e-02) = | 7.00e+02 (5.47e-02) = | 7.00e+02 (7.50e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.08e+02 (3.98e+00) | 8.09e+02 (1.32e+01) = | 8.06e+02 (4.97e+00) = | 8.07e+02 (5.72e+00) = | 8.06e+02 (4.97e+00) = | 8.07e+02 (5.72e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.09e+02 (3.73e+00) | 9.12e+02 (1.14e+01) = | 9.11e+02 (5.97e+00) = | 9.11e+02 (4.97e+00) = | 9.08e+02 (5.97e+00) = | 9.10e+02 (5.72e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 18 | 1 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 3 | 25 | 2 |
| ILSM-noMem | 2 | 27 | 1 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.667 |
| ILSMGWO | 3.1 |
| ILSM-lin | 3.4 |
| ILSM-lin-noMem | 3.633 |
| ILSM-noUpd | 3.7 |
| GWO | 4.5 |

Friedman chi2 = 17.2, p = 0.004141; Iman-Davenport F = 3.755, p = 0.003159; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.4333 | -0.8971 | 0.3697 | 0.8568 | False |
| ILSM-lin | 0.3 | 0.6211 | 0.5346 | 0.8568 | False |
| ILSM-lin-noMem | 0.5333 | 1.104 | 0.2695 | 0.8568 | False |
| ILSM-noUpd | 0.6 | 1.242 | 0.2142 | 0.8568 | False |
| GWO | 1.4 | 2.898 | 0.003752 | 0.01876 | True |
