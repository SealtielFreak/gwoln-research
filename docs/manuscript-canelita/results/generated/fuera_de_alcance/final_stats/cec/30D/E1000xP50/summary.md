# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 3.08e+03 (6.97e+02) | 2.89e+03 (8.85e+02) = | 3.22e+03 (8.48e+02) = | 3.14e+03 (8.11e+02) = | 2.83e+03 (6.81e+02) = | 3.06e+03 (7.11e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.29e+03 (3.51e+03) | 4.28e+03 (3.84e+03) - | 6.81e+03 (3.75e+03) = | 4.92e+03 (1.47e+03) - | 3.96e+03 (7.70e+02) - | 4.60e+03 (7.66e+02) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.91e-01) | 1.20e+03 (5.37e-01) = | 1.20e+03 (4.43e-01) = | 1.20e+03 (4.35e-01) = | 1.20e+03 (2.33e-01) = | 1.20e+03 (5.06e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.26e-01) | 1.30e+03 (7.13e-02) = | 1.30e+03 (1.03e-01) = | 1.30e+03 (1.47e-01) = | 1.30e+03 (1.31e-01) = | 1.30e+03 (1.11e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (1.05e-01) | 1.40e+03 (5.70e-01) = | 1.40e+03 (8.62e-02) = | 1.40e+03 (8.73e-02) = | 1.40e+03 (6.38e-02) = | 1.40e+03 (8.64e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.52e+03 (1.62e+01) | 1.52e+03 (7.97e+00) = | 1.52e+03 (1.35e+01) = | 1.53e+03 (3.10e+01) = | 1.52e+03 (1.60e+01) = | 1.55e+03 (5.85e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (9.81e-01) | 1.61e+03 (3.84e-01) = | 1.61e+03 (8.59e-01) = | 1.61e+03 (9.89e-01) = | 1.61e+03 (3.76e-01) = | 1.61e+03 (9.76e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 6.22e+04 (4.88e+04) | 7.20e+05 (5.90e+05) + | 8.93e+04 (4.87e+04) = | 3.42e+05 (3.75e+05) + | 8.13e+04 (5.37e+04) = | 6.82e+04 (1.14e+05) = |
| CEC14_F18: Hybrid Function 2_30D | 8.17e+04 (3.49e+04) | 1.07e+05 (5.02e+04) = | 8.00e+04 (3.94e+04) = | 1.04e+05 (3.07e+04) = | 9.53e+04 (3.79e+04) = | 7.97e+04 (2.33e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (5.13e+01) | 2.05e+03 (1.95e+03) + | 1.93e+03 (9.12e+00) = | 1.94e+03 (2.96e+02) = | 1.93e+03 (1.80e+01) = | 1.93e+03 (9.65e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 7.84e+05 (8.24e+05) | 2.75e+07 (3.36e+07) + | 2.45e+06 (1.93e+06) + | 2.79e+07 (2.36e+07) + | 3.41e+06 (4.45e+06) + | 3.83e+06 (5.22e+06) + |
| CEC14_F20: Hybrid Function 4_30D | 5.36e+04 (2.31e+04) | 1.41e+05 (5.29e+04) + | 6.06e+04 (3.60e+04) = | 1.10e+05 (5.49e+04) + | 6.32e+04 (5.32e+04) = | 7.76e+04 (2.69e+04) + |
| CEC14_F21: Hybrid Function 5_30D | 2.23e+04 (1.39e+04) | 2.90e+05 (3.27e+05) + | 2.61e+04 (2.09e+04) = | 7.04e+04 (3.67e+04) + | 3.08e+04 (2.40e+04) = | 2.70e+04 (1.61e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 2.97e+03 (5.26e+02) | 4.70e+03 (1.16e+03) + | 3.06e+03 (4.62e+02) = | 3.77e+03 (7.70e+02) + | 3.23e+03 (5.09e+02) = | 3.15e+03 (6.54e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (3.18e-12) | 2.53e+03 (4.01e+00) + | 2.52e+03 (2.18e-11) = | 2.54e+03 (6.29e+00) + | 2.52e+03 (1.08e+00) + | 2.52e+03 (2.05e-04) + |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (8.16e+00) | 2.60e+03 (2.52e-02) - | 2.65e+03 (1.05e+01) = | 2.65e+03 (8.03e+00) = | 2.65e+03 (6.12e+00) = | 2.65e+03 (7.87e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.73e+03 (1.09e+01) | 2.71e+03 (4.47e+00) - | 2.73e+03 (6.29e+00) = | 2.72e+03 (8.18e+00) = | 2.72e+03 (1.04e+01) - | 2.73e+03 (9.91e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (9.96e+01) | 2.70e+03 (9.96e+01) = | 2.70e+03 (9.97e+01) = | 2.70e+03 (1.01e+02) = | 2.70e+03 (9.98e+01) = | 2.75e+03 (9.97e+01) = |
| CEC14_F27: Composition Function 5_30D | 3.60e+03 (1.34e+02) | 3.32e+03 (6.78e+01) - | 3.60e+03 (1.09e+02) = | 3.47e+03 (1.28e+02) - | 3.44e+03 (7.98e+01) - | 3.67e+03 (7.94e+01) = |
| CEC14_F28: Composition Function 6_30D | 3.80e+03 (1.77e+02) | 3.77e+03 (1.39e+02) = | 3.84e+03 (2.57e+02) = | 3.88e+03 (2.83e+02) = | 3.92e+03 (3.88e+02) = | 3.93e+03 (3.07e+02) = |
| CEC14_F29: Composition Function 7_30D | 1.35e+04 (9.44e+03) | 1.04e+06 (8.94e+06) + | 1.38e+04 (1.16e+04) = | 6.18e+06 (1.06e+07) + | 1.23e+05 (1.76e+06) + | 1.51e+04 (1.41e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 2.74e+02 (2.00e+02) | 3.06e+08 (3.01e+08) + | 9.83e+02 (1.61e+03) + | 1.27e+07 (5.79e+07) + | 3.28e+02 (2.54e+03) = | 2.35e+02 (1.92e+03) = |
| CEC14_F30: Composition Function 8_30D | 2.79e+04 (4.09e+04) | 2.59e+07 (2.23e+07) + | 5.36e+04 (1.81e+05) = | 2.33e+07 (2.66e+07) + | 3.29e+05 (1.29e+06) + | 1.28e+05 (1.11e+05) + |
| CEC14_F3: Rotated Discus Function_30D | 7.78e+02 (1.22e+03) | 1.39e+04 (4.77e+03) + | 1.33e+03 (2.92e+03) = | 2.24e+04 (1.75e+04) + | 2.05e+03 (2.84e+03) = | 2.32e+03 (5.26e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 4.79e+02 (5.88e+01) | 5.75e+02 (4.78e+01) + | 5.16e+02 (5.98e+01) = | 6.09e+02 (5.13e+01) + | 5.48e+02 (4.88e+01) + | 5.44e+02 (3.50e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (6.90e-02) | 5.21e+02 (6.24e-02) + | 5.21e+02 (1.01e-01) = | 5.21e+02 (7.81e-02) + | 5.21e+02 (8.48e-02) = | 5.21e+02 (6.50e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.22e+02 (4.78e+00) | 6.12e+02 (4.76e+00) - | 6.22e+02 (5.52e+00) = | 6.16e+02 (3.19e+00) - | 6.16e+02 (3.01e+00) - | 6.24e+02 (2.59e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (4.78e-02) | 7.06e+02 (3.90e+00) + | 7.00e+02 (4.18e-02) = | 7.01e+02 (3.77e-01) + | 7.00e+02 (2.38e-01) = | 7.00e+02 (1.56e-01) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.89e+02 (3.53e+01) | 8.67e+02 (2.13e+01) = | 8.99e+02 (2.91e+01) = | 8.61e+02 (3.07e+01) = | 8.63e+02 (2.79e+01) - | 8.96e+02 (3.33e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.03e+03 (3.51e+01) | 9.86e+02 (7.00e+01) = | 1.02e+03 (3.23e+01) = | 9.81e+02 (3.07e+01) - | 9.77e+02 (2.49e+01) - | 1.02e+03 (3.95e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 11 | 5 |
| ILSM-lin | 2 | 28 | 0 |
| ILSM-lin-noMem | 13 | 13 | 4 |
| ILSM-noMem | 5 | 19 | 6 |
| ILSM-noUpd | 7 | 22 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.667 |
| ILSM-noMem | 3.033 |
| ILSM-lin | 3.2 |
| GWO | 3.833 |
| ILSM-noUpd | 3.9 |
| ILSM-lin-noMem | 4.367 |

Friedman chi2 = 17.35, p = 0.003878; Iman-Davenport F = 3.794, p = 0.002936; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.3667 | 0.7591 | 0.4478 | 0.5391 | False |
| ILSM-lin | 0.5333 | 1.104 | 0.2695 | 0.5391 | False |
| GWO | 1.167 | 2.415 | 0.01573 | 0.04718 | True |
| ILSM-noUpd | 1.233 | 2.553 | 0.01067 | 0.04269 | True |
| ILSM-lin-noMem | 1.7 | 3.519 | 0.0004326 | 0.002163 | True |
