# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 3.46e+03 (1.39e+03) | 2.81e+03 (2.36e+03) = | 2.23e+03 (1.94e+03) = | 2.33e+03 (1.64e+03) = | 2.19e+03 (1.50e+03) = | 2.08e+03 (1.87e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 4.51e+03 (1.41e+03) | 3.36e+03 (2.13e+03) = | 2.73e+03 (2.75e+03) = | 3.27e+03 (2.47e+03) = | 2.95e+03 (2.58e+03) = | 2.39e+03 (2.64e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (4.61e-01) | 1.20e+03 (5.30e-01) = | 1.20e+03 (3.31e-01) = | 1.20e+03 (3.49e-01) = | 1.20e+03 (5.35e-01) = | 1.20e+03 (3.85e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.10e-01) | 1.30e+03 (7.81e-02) = | 1.30e+03 (1.32e-01) = | 1.30e+03 (9.20e-02) - | 1.30e+03 (1.05e-01) - | 1.30e+03 (1.35e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (8.36e-02) | 1.40e+03 (3.32e-01) = | 1.40e+03 (8.62e-02) = | 1.40e+03 (8.83e-02) = | 1.40e+03 (2.93e-01) = | 1.40e+03 (6.92e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.51e+03 (4.11e+00) | 1.51e+03 (1.99e+00) = | 1.50e+03 (1.56e+00) = | 1.51e+03 (4.36e+00) = | 1.51e+03 (5.26e+00) = | 1.50e+03 (4.49e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (5.98e-01) | 1.61e+03 (7.11e-01) = | 1.61e+03 (6.77e-01) = | 1.61e+03 (7.71e-01) - | 1.61e+03 (4.78e-01) = | 1.61e+03 (8.92e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 6.53e+04 (5.35e+04) | 1.09e+05 (1.04e+05) = | 6.31e+04 (7.02e+04) = | 1.11e+05 (1.02e+05) = | 8.45e+04 (5.64e+04) = | 5.74e+04 (3.79e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 5.06e+04 (1.45e+04) | 8.35e+04 (2.80e+04) + | 5.16e+04 (1.22e+04) = | 6.64e+04 (1.93e+04) = | 7.32e+04 (2.90e+04) + | 5.15e+04 (1.71e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (2.80e+00) | 1.93e+03 (5.09e+01) + | 1.91e+03 (3.52e+00) = | 1.91e+03 (8.56e+00) = | 1.91e+03 (6.16e+00) = | 1.91e+03 (3.90e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 5.45e+05 (4.09e+05) | 5.00e+06 (3.04e+06) + | 6.58e+05 (4.57e+05) = | 7.76e+05 (8.63e+05) = | 5.08e+05 (5.71e+05) = | 5.74e+05 (5.06e+05) = |
| CEC14_F20: Hybrid Function 4_20D | 3.53e+04 (1.77e+04) | 1.01e+05 (6.26e+04) + | 3.84e+04 (2.35e+04) = | 6.69e+04 (4.07e+04) + | 6.12e+04 (4.16e+04) + | 3.85e+04 (1.91e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 2.66e+04 (3.42e+04) | 2.60e+05 (6.08e+05) + | 4.59e+04 (5.04e+04) = | 9.24e+04 (1.09e+05) + | 3.45e+04 (3.26e+04) = | 2.96e+04 (4.44e+04) = |
| CEC14_F22: Hybrid Function 6_20D | 2.35e+03 (1.47e+02) | 3.38e+03 (1.46e+03) + | 2.41e+03 (1.67e+02) = | 2.75e+03 (3.88e+02) + | 2.47e+03 (2.52e+02) = | 2.42e+03 (1.81e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.51e+03 (2.88e+01) | 2.50e+03 (2.79e+01) = | 2.52e+03 (2.82e+01) = | 2.51e+03 (2.63e+01) = | 2.49e+03 (6.84e+00) = | 2.52e+03 (2.86e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (4.70e+00) | 2.61e+03 (2.50e+00) - | 2.62e+03 (6.09e+00) = | 2.62e+03 (5.64e+00) = | 2.61e+03 (1.60e+00) - | 2.62e+03 (5.22e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.70e+03 (1.37e+00) | 2.70e+03 (8.12e-01) = | 2.70e+03 (2.52e+00) = | 2.70e+03 (8.43e-01) = | 2.70e+03 (4.96e-01) = | 2.70e+03 (1.80e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.16e-01) | 2.70e+03 (1.03e-01) = | 2.70e+03 (1.42e-01) = | 2.70e+03 (8.87e-02) = | 2.70e+03 (1.14e-01) = | 2.70e+03 (1.10e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.10e+03 (9.42e-01) | 3.10e+03 (4.46e+00) + | 3.10e+03 (7.51e-01) = | 3.10e+03 (2.78e+00) = | 3.10e+03 (6.96e-01) = | 3.10e+03 (2.32e+00) = |
| CEC14_F28: Composition Function 6_20D | 3.47e+03 (1.59e+02) | 3.56e+03 (1.77e+02) = | 3.52e+03 (1.49e+02) = | 3.57e+03 (2.47e+02) = | 3.49e+03 (1.62e+02) = | 3.52e+03 (1.28e+02) = |
| CEC14_F29: Composition Function 7_20D | 1.50e+04 (1.32e+04) | 1.38e+04 (1.52e+04) = | 1.16e+04 (1.02e+04) = | 1.19e+04 (1.41e+04) = | 7.49e+03 (4.48e+03) = | 1.45e+04 (1.44e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.58e+04 (1.93e+04) | 4.08e+07 (5.53e+07) + | 2.17e+05 (2.68e+05) + | 1.45e+06 (3.40e+06) + | 2.67e+04 (2.68e+04) = | 5.71e+04 (3.25e+04) = |
| CEC14_F30: Composition Function 8_20D | 1.49e+05 (2.88e+05) | 4.22e+05 (1.68e+06) = | 3.37e+05 (7.57e+05) = | 1.24e+06 (2.48e+06) + | 1.39e+05 (1.13e+05) = | 2.19e+05 (3.16e+05) = |
| CEC14_F3: Rotated Discus Function_20D | 3.03e+03 (2.90e+03) | 4.78e+03 (4.42e+03) = | 3.58e+03 (3.26e+03) = | 3.59e+03 (3.42e+03) = | 2.46e+03 (3.00e+03) = | 2.89e+03 (2.87e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.25e+02 (3.67e+01) | 4.49e+02 (6.04e+01) = | 4.41e+02 (6.15e+01) = | 4.41e+02 (5.13e+01) = | 4.29e+02 (1.72e+01) = | 4.27e+02 (5.32e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (6.51e-02) | 5.21e+02 (8.60e-02) + | 5.21e+02 (1.51e-01) = | 5.21e+02 (9.35e-02) + | 5.21e+02 (1.31e-01) = | 5.21e+02 (1.14e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.04e+02 (2.59e+00) | 6.04e+02 (2.17e+00) = | 6.05e+02 (2.55e+00) = | 6.04e+02 (2.06e+00) = | 6.02e+02 (1.60e+00) - | 6.05e+02 (2.66e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (8.50e-02) | 7.02e+02 (4.50e-01) + | 7.01e+02 (3.57e-01) + | 7.01e+02 (3.28e-01) + | 7.00e+02 (8.54e-02) = | 7.00e+02 (1.96e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.22e+02 (1.42e+01) | 8.29e+02 (2.47e+01) = | 8.27e+02 (1.07e+01) = | 8.27e+02 (1.07e+01) = | 8.24e+02 (9.71e+00) = | 8.25e+02 (1.06e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.27e+02 (1.17e+01) | 9.38e+02 (7.28e+01) = | 9.33e+02 (1.43e+01) = | 9.30e+02 (1.33e+01) = | 9.26e+02 (9.83e+00) = | 9.33e+02 (1.33e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 19 | 1 |
| ILSM-lin | 2 | 28 | 0 |
| ILSM-lin-noMem | 7 | 21 | 2 |
| ILSM-noMem | 2 | 25 | 3 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.233 |
| ILSMGWO | 2.967 |
| ILSM-noUpd | 3.067 |
| ILSM-lin | 3.833 |
| ILSM-lin-noMem | 4.133 |
| GWO | 4.767 |

Friedman chi2 = 35.94, p = 9.751e-07; Iman-Davenport F = 9.139, p = 1.412e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.7333 | -1.518 | 0.129 | 0.258 | False |
| ILSM-noUpd | 0.1 | 0.207 | 0.836 | 0.836 | False |
| ILSM-lin | 0.8667 | 1.794 | 0.07279 | 0.2184 | False |
| ILSM-lin-noMem | 1.167 | 2.415 | 0.01573 | 0.0629 | False |
| GWO | 1.8 | 3.726 | 0.0001943 | 0.0009713 | True |
