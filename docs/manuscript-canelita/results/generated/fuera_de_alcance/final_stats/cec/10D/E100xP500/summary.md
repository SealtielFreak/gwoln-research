# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.15e+03 (2.59e+02) | 1.19e+03 (1.41e+02) = | 1.13e+03 (1.27e+02) = | 1.15e+03 (1.12e+02) = | 1.07e+03 (1.20e+02) = | 1.13e+03 (1.36e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 2.36e+03 (6.48e+02) | 1.44e+03 (3.09e+02) - | 2.17e+03 (9.55e+02) = | 1.67e+03 (3.65e+02) - | 1.42e+03 (5.45e+02) - | 1.58e+03 (1.02e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (3.92e-01) | 1.20e+03 (2.80e-01) = | 1.20e+03 (3.12e-01) = | 1.20e+03 (3.33e-01) = | 1.20e+03 (1.72e-01) = | 1.20e+03 (3.19e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (6.51e-02) | 1.30e+03 (5.40e-02) = | 1.30e+03 (9.17e-02) = | 1.30e+03 (1.17e-01) = | 1.30e+03 (4.99e-02) = | 1.30e+03 (1.05e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (8.72e-02) | 1.40e+03 (7.73e-02) = | 1.40e+03 (1.25e-01) = | 1.40e+03 (1.24e-01) = | 1.40e+03 (6.99e-02) = | 1.40e+03 (1.62e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (1.02e+00) | 1.50e+03 (1.12e+00) + | 1.50e+03 (4.53e-01) = | 1.50e+03 (1.31e+00) = | 1.50e+03 (5.13e-01) = | 1.50e+03 (5.67e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (3.68e-01) | 1.60e+03 (7.33e-01) = | 1.60e+03 (5.02e-01) = | 1.60e+03 (8.35e-01) = | 1.60e+03 (5.85e-01) = | 1.60e+03 (7.59e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 2.92e+03 (9.78e+02) | 1.20e+04 (9.51e+03) + | 3.06e+03 (1.29e+03) = | 6.78e+03 (5.13e+03) + | 4.43e+03 (3.61e+03) = | 2.90e+03 (9.31e+02) = |
| CEC14_F18: Hybrid Function 2_10D | 2.03e+03 (3.61e+02) | 2.45e+04 (1.05e+04) + | 2.03e+03 (6.80e+02) = | 2.69e+03 (3.24e+03) = | 1.89e+03 (3.61e+02) = | 1.95e+03 (3.01e+02) = |
| CEC14_F19: Hybrid Function 3_10D | 1.90e+03 (3.61e+00) | 1.91e+03 (6.12e+00) + | 1.91e+03 (6.55e+00) = | 1.91e+03 (5.31e+00) = | 1.90e+03 (3.28e+00) = | 1.91e+03 (8.30e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 1.45e+04 (1.94e+04) | 4.53e+05 (9.68e+05) + | 1.58e+04 (2.98e+04) = | 7.32e+04 (7.82e+04) + | 2.53e+04 (4.76e+04) = | 1.46e+04 (2.74e+04) = |
| CEC14_F20: Hybrid Function 4_10D | 6.96e+03 (6.62e+03) | 2.03e+04 (1.09e+04) + | 7.61e+03 (6.14e+03) = | 1.20e+04 (1.57e+04) = | 9.67e+03 (9.96e+03) = | 6.30e+03 (7.13e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.45e+03 (2.98e+02) | 7.14e+03 (3.87e+03) + | 2.40e+03 (3.73e+02) = | 2.28e+03 (2.84e+02) = | 2.26e+03 (3.37e+02) = | 2.42e+03 (3.42e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.44e+03 (2.17e+02) | 2.23e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = | 2.44e+03 (2.15e+02) = | 2.44e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.54e+03 (4.22e+01) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (4.55e-13) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (9.43e+00) | 2.52e+03 (6.75e+00) = | 2.52e+03 (7.31e+00) = | 2.52e+03 (4.46e+00) = | 2.52e+03 (6.44e+00) = | 2.52e+03 (5.17e+00) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (3.76e-01) | 2.70e+03 (3.07e-01) = | 2.70e+03 (3.73e-01) = | 2.70e+03 (3.16e-01) = | 2.70e+03 (4.83e-02) = | 2.70e+03 (3.63e-01) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (7.27e-02) | 2.70e+03 (7.10e-02) = | 2.70e+03 (1.10e-01) = | 2.70e+03 (8.76e-02) = | 2.70e+03 (4.83e-02) = | 2.70e+03 (8.08e-02) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (2.03e-01) | 3.10e+03 (7.08e-01) + | 3.10e+03 (1.80e-01) = | 3.10e+03 (3.84e-01) = | 3.10e+03 (1.85e-01) = | 3.10e+03 (1.85e-01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (8.53e+01) | 3.17e+03 (1.09e+02) = | 3.18e+03 (7.55e+01) = | 3.18e+03 (1.02e+02) = | 3.18e+03 (1.08e+02) = | 3.18e+03 (9.99e+01) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (8.11e+05) | 5.31e+06 (8.03e+05) + | 5.31e+06 (3.18e+05) = | 5.31e+06 (7.39e-02) = | 5.31e+06 (1.86e-09) = | 5.31e+06 (2.79e-09) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 6.71e+02 (1.25e+03) | 2.84e+04 (1.50e+04) + | 8.51e+02 (1.91e+03) = | 1.90e+03 (3.42e+03) = | 1.13e+03 (1.67e+03) = | 6.55e+02 (6.89e+02) = |
| CEC14_F30: Composition Function 8_10D | 9.73e+03 (4.41e+04) | 6.37e+04 (5.68e+04) + | 2.46e+04 (4.34e+04) = | 4.66e+04 (4.36e+04) = | 1.05e+04 (4.52e+04) = | 2.70e+04 (4.27e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 4.89e+02 (6.68e+02) | 9.59e+02 (6.06e+02) = | 5.80e+02 (6.14e+02) = | 4.41e+02 (4.91e+02) = | 4.54e+02 (1.04e+03) = | 3.54e+02 (1.36e+02) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (3.42e+01) | 4.35e+02 (6.86e-01) + | 4.35e+02 (3.40e+01) = | 4.35e+02 (6.13e-04) + | 4.35e+02 (5.68e-14) = | 4.35e+02 (3.30e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.23e-01) | 5.20e+02 (1.11e-01) = | 5.20e+02 (9.31e-02) = | 5.20e+02 (1.03e-01) = | 5.20e+02 (1.14e-01) = | 5.20e+02 (7.15e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.66e+00) | 6.01e+02 (1.27e+00) = | 6.02e+02 (1.48e+00) = | 6.01e+02 (1.65e+00) = | 6.00e+02 (1.83e+00) = | 6.02e+02 (2.15e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (6.58e-02) | 7.01e+02 (1.94e-01) + | 7.00e+02 (4.80e-02) = | 7.00e+02 (4.55e-02) = | 7.00e+02 (7.06e-02) = | 7.00e+02 (8.00e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.05e+02 (2.98e+00) | 8.08e+02 (1.48e+01) + | 8.05e+02 (5.72e+00) = | 8.07e+02 (2.98e+00) = | 8.05e+02 (2.98e+00) = | 8.07e+02 (5.72e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.08e+02 (6.72e+00) | 9.10e+02 (6.44e+00) = | 9.10e+02 (4.73e+00) = | 9.08e+02 (5.47e+00) = | 9.08e+02 (4.73e+00) = | 9.09e+02 (3.98e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 15 | 1 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 3 | 26 | 1 |
| ILSM-noMem | 0 | 29 | 1 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.75 |
| ILSMGWO | 3.133 |
| ILSM-lin | 3.15 |
| ILSM-noUpd | 3.567 |
| ILSM-lin-noMem | 3.8 |
| GWO | 4.6 |

Friedman chi2 = 18.72, p = 0.002165; Iman-Davenport F = 4.136, p = 0.001532; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.3833 | -0.7936 | 0.4274 | 1 | False |
| ILSM-lin | 0.01667 | 0.0345 | 0.9725 | 1 | False |
| ILSM-noUpd | 0.4333 | 0.8971 | 0.3697 | 1 | False |
| ILSM-lin-noMem | 0.6667 | 1.38 | 0.1675 | 0.6702 | False |
| GWO | 1.467 | 3.036 | 0.002395 | 0.01198 | True |
