# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 7.09e+03 (1.15e+03) | 7.68e+03 (7.95e+02) = | 7.21e+03 (1.27e+03) = | 7.46e+03 (1.58e+03) = | 7.34e+03 (1.26e+03) = | 7.33e+03 (1.87e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.30e+03 (3.76e+02) | 8.27e+03 (7.00e+02) = | 8.47e+03 (6.76e+02) = | 8.33e+03 (5.28e+02) = | 8.24e+03 (7.17e+02) = | 8.53e+03 (5.54e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.66e-01) | 1.20e+03 (3.08e-01) = | 1.20e+03 (4.07e-01) = | 1.20e+03 (4.10e-01) = | 1.20e+03 (5.90e-01) = | 1.20e+03 (4.00e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.32e-01) | 1.30e+03 (1.32e-01) = | 1.30e+03 (1.67e-01) = | 1.30e+03 (1.62e-01) = | 1.30e+03 (1.18e-01) = | 1.30e+03 (8.49e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (8.93e-02) | 1.40e+03 (8.95e-02) = | 1.40e+03 (1.03e-01) = | 1.40e+03 (3.39e+00) = | 1.40e+03 (7.92e-02) = | 1.40e+03 (1.10e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.54e+03 (2.83e+01) | 1.52e+03 (1.79e+01) - | 1.56e+03 (5.53e+01) = | 1.54e+03 (3.48e+01) = | 1.53e+03 (7.10e+00) - | 1.55e+03 (4.18e+01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (5.69e-01) | 1.61e+03 (7.23e-01) = | 1.61e+03 (5.05e-01) = | 1.61e+03 (4.65e-01) = | 1.61e+03 (5.44e-01) = | 1.61e+03 (8.03e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 6.93e+05 (6.20e+05) | 1.25e+06 (1.06e+06) = | 1.53e+06 (1.35e+06) = | 1.10e+06 (1.41e+06) = | 7.51e+05 (7.58e+05) = | 9.76e+05 (1.23e+06) = |
| CEC14_F18: Hybrid Function 2_30D | 7.22e+04 (1.87e+04) | 9.39e+05 (5.44e+05) + | 6.65e+04 (1.88e+04) = | 9.02e+04 (3.46e+04) + | 1.21e+05 (4.51e+04) + | 7.24e+04 (1.90e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 2.04e+03 (1.01e+03) | 4.00e+03 (9.34e+03) + | 2.72e+03 (1.87e+03) = | 2.82e+03 (1.54e+04) = | 3.18e+03 (1.04e+04) = | 2.45e+03 (2.12e+03) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 4.90e+07 (1.87e+07) | 5.11e+07 (5.36e+07) = | 5.97e+07 (3.44e+07) = | 5.44e+07 (3.43e+07) = | 3.96e+07 (2.67e+07) = | 5.56e+07 (3.21e+07) = |
| CEC14_F20: Hybrid Function 4_30D | 1.06e+05 (2.48e+04) | 1.29e+05 (3.68e+04) = | 1.04e+05 (3.46e+04) = | 1.24e+05 (5.65e+04) = | 1.16e+05 (4.06e+04) = | 1.05e+05 (3.01e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 4.99e+05 (2.28e+05) | 1.01e+06 (1.15e+06) = | 4.90e+05 (4.60e+05) = | 4.34e+05 (8.27e+05) = | 4.79e+05 (7.65e+05) = | 5.58e+05 (5.77e+05) = |
| CEC14_F22: Hybrid Function 6_30D | 4.48e+03 (8.25e+02) | 5.91e+03 (1.21e+03) + | 4.73e+03 (1.05e+03) = | 5.47e+03 (1.62e+03) = | 5.16e+03 (1.56e+03) = | 4.74e+03 (1.03e+03) = |
| CEC14_F23: Composition Function 1_30D | 2.55e+03 (4.87e+00) | 2.55e+03 (4.70e+00) = | 2.55e+03 (4.86e+00) = | 2.55e+03 (7.39e+00) = | 2.55e+03 (4.67e+00) = | 2.55e+03 (3.87e+00) = |
| CEC14_F24: Composition Function 2_30D | 2.65e+03 (5.79e+00) | 2.65e+03 (5.17e+00) = | 2.66e+03 (6.37e+00) = | 2.66e+03 (7.84e+00) + | 2.65e+03 (5.36e+00) = | 2.65e+03 (6.22e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.73e+03 (3.93e+00) | 2.72e+03 (4.94e+00) = | 2.73e+03 (4.65e+00) = | 2.72e+03 (6.30e+00) = | 2.72e+03 (6.06e+00) - | 2.73e+03 (4.30e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (1.13e-01) | 2.70e+03 (1.46e-01) = | 2.70e+03 (2.77e-01) = | 2.70e+03 (1.27e-01) = | 2.70e+03 (1.36e-01) = | 2.70e+03 (1.51e-01) = |
| CEC14_F27: Composition Function 5_30D | 3.52e+03 (1.27e+02) | 3.48e+03 (8.52e+01) = | 3.56e+03 (1.09e+02) = | 3.55e+03 (1.64e+02) = | 3.47e+03 (1.24e+02) = | 3.54e+03 (1.33e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.94e+03 (2.63e+02) | 4.22e+03 (4.01e+02) = | 4.02e+03 (2.52e+02) = | 4.24e+03 (5.18e+02) + | 4.08e+03 (4.14e+02) = | 3.98e+03 (2.17e+02) = |
| CEC14_F29: Composition Function 7_30D | 9.75e+06 (1.26e+07) | 2.10e+07 (3.23e+07) = | 1.67e+07 (1.69e+07) = | 3.04e+07 (1.73e+07) + | 1.18e+07 (1.92e+07) = | 1.32e+07 (1.97e+07) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 1.06e+09 (7.67e+08) | 7.64e+08 (6.20e+08) = | 1.48e+09 (1.01e+09) = | 1.49e+09 (1.00e+09) = | 6.83e+08 (3.32e+08) = | 1.14e+09 (4.49e+08) = |
| CEC14_F30: Composition Function 8_30D | 1.07e+08 (1.07e+08) | 2.64e+08 (3.66e+08) + | 1.60e+08 (8.35e+07) = | 2.85e+08 (2.55e+08) + | 1.24e+08 (1.33e+08) = | 1.43e+08 (1.19e+08) = |
| CEC14_F3: Rotated Discus Function_30D | 3.11e+04 (9.44e+03) | 2.81e+04 (8.33e+03) = | 3.89e+04 (1.53e+04) = | 3.00e+04 (1.57e+04) = | 2.37e+04 (8.50e+03) = | 3.27e+04 (1.07e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 6.57e+02 (9.71e+01) | 6.24e+02 (7.21e+01) = | 7.12e+02 (1.22e+02) = | 6.78e+02 (8.39e+01) = | 6.13e+02 (6.05e+01) = | 6.77e+02 (5.52e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (5.75e-02) | 5.21e+02 (6.21e-02) = | 5.21e+02 (5.55e-02) = | 5.21e+02 (5.99e-02) = | 5.21e+02 (8.30e-02) = | 5.21e+02 (7.01e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.21e+02 (3.61e+00) | 6.20e+02 (3.29e+00) = | 6.23e+02 (3.51e+00) = | 6.23e+02 (4.80e+00) = | 6.20e+02 (4.16e+00) = | 6.23e+02 (3.49e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.11e+02 (3.32e+00) | 7.09e+02 (5.97e+00) = | 7.16e+02 (6.98e+00) + | 7.16e+02 (6.58e+00) + | 7.08e+02 (3.10e+00) = | 7.11e+02 (7.07e+00) = |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 9.16e+02 (4.40e+01) | 9.62e+02 (5.90e+01) + | 9.19e+02 (4.61e+01) = | 9.37e+02 (4.07e+01) = | 9.44e+02 (5.55e+01) = | 9.10e+02 (4.06e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.05e+03 (6.88e+01) | 1.06e+03 (6.17e+01) = | 1.05e+03 (4.10e+01) = | 1.06e+03 (5.80e+01) = | 1.07e+03 (3.74e+01) = | 1.05e+03 (6.06e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 5 | 24 | 1 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 6 | 24 | 0 |
| ILSM-noMem | 1 | 27 | 2 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.667 |
| ILSM-noMem | 2.733 |
| ILSM-noUpd | 3.633 |
| GWO | 3.733 |
| ILSM-lin | 3.9 |
| ILSM-lin-noMem | 4.333 |

Friedman chi2 = 18.93, p = 0.001978; Iman-Davenport F = 4.189, p = 0.001384; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.06667 | 0.138 | 0.8902 | 0.8902 | False |
| ILSM-noUpd | 0.9667 | 2.001 | 0.04537 | 0.09074 | False |
| GWO | 1.067 | 2.208 | 0.02723 | 0.08169 | False |
| ILSM-lin | 1.233 | 2.553 | 0.01067 | 0.04269 | True |
| ILSM-lin-noMem | 1.667 | 3.45 | 0.0005599 | 0.0028 | True |
