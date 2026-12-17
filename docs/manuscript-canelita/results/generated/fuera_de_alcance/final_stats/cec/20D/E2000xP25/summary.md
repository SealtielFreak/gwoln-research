# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 2.14e+03 (4.31e+02) | 2.02e+03 (7.83e+02) = | 2.18e+03 (3.39e+02) = | 2.29e+03 (5.29e+02) = | 2.18e+03 (4.57e+02) = | 2.35e+03 (5.60e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.73e+03 (5.34e+02) | 2.09e+03 (5.85e+02) = | 2.59e+03 (5.60e+02) = | 2.33e+03 (5.81e+02) = | 2.27e+03 (5.36e+02) = | 2.57e+03 (6.41e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (4.89e-01) | 1.20e+03 (4.96e-01) = | 1.20e+03 (1.38e+00) = | 1.20e+03 (1.77e+00) = | 1.20e+03 (1.63e+00) - | 1.20e+03 (1.95e+00) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.49e-01) | 1.30e+03 (1.12e-01) - | 1.30e+03 (1.91e-01) = | 1.30e+03 (2.29e-01) = | 1.30e+03 (1.62e-01) = | 1.30e+03 (2.34e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (1.33e-01) | 1.40e+03 (3.77e-01) = | 1.40e+03 (1.22e-01) = | 1.40e+03 (1.08e-01) = | 1.40e+03 (3.23e-01) = | 1.40e+03 (8.24e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.51e+03 (8.32e+00) | 1.51e+03 (3.73e+00) = | 1.51e+03 (4.51e+00) = | 1.51e+03 (2.28e+01) = | 1.51e+03 (8.86e+00) = | 1.53e+03 (3.74e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (6.41e-01) | 1.61e+03 (8.15e-01) = | 1.61e+03 (6.78e-01) = | 1.61e+03 (7.31e-01) = | 1.61e+03 (1.24e+00) = | 1.61e+03 (9.44e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 4.22e+04 (4.06e+04) | 9.14e+04 (1.40e+05) + | 5.29e+04 (3.90e+04) = | 4.61e+05 (5.40e+05) + | 6.94e+04 (5.67e+04) = | 5.34e+04 (6.80e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.59e+04 (2.27e+04) | 8.78e+04 (3.92e+04) + | 4.68e+04 (2.49e+04) = | 7.01e+04 (2.78e+04) + | 6.37e+04 (1.89e+04) = | 4.28e+04 (2.34e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (4.88e+00) | 1.92e+03 (9.03e+00) + | 1.91e+03 (3.62e+00) = | 1.91e+03 (6.53e+00) = | 1.91e+03 (6.10e+00) = | 1.91e+03 (5.34e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 6.58e+04 (1.30e+05) | 6.86e+06 (5.49e+06) + | 1.64e+05 (3.53e+05) = | 1.32e+06 (1.35e+06) + | 4.32e+05 (5.78e+05) + | 2.58e+05 (4.95e+05) + |
| CEC14_F20: Hybrid Function 4_20D | 3.43e+03 (2.46e+03) | 9.53e+04 (4.04e+04) + | 4.46e+03 (3.02e+03) = | 7.29e+04 (4.96e+04) + | 4.33e+04 (3.93e+04) + | 1.88e+04 (1.08e+04) + |
| CEC14_F21: Hybrid Function 5_20D | 9.88e+03 (6.88e+03) | 2.90e+05 (9.65e+05) + | 1.13e+04 (9.76e+03) = | 2.30e+05 (4.10e+05) + | 1.84e+04 (2.98e+04) + | 1.29e+04 (1.09e+04) = |
| CEC14_F22: Hybrid Function 6_20D | 2.26e+03 (2.14e+02) | 3.06e+03 (8.62e+02) + | 2.38e+03 (2.79e+02) = | 2.89e+03 (7.90e+02) + | 2.51e+03 (4.81e+02) + | 2.63e+03 (6.45e+02) + |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (2.16e+01) | 2.52e+03 (2.77e+01) + | 2.49e+03 (2.16e+01) = | 2.51e+03 (1.74e+01) + | 2.50e+03 (1.02e+01) + | 2.49e+03 (2.88e+01) + |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (3.61e+00) | 2.60e+03 (9.84e-03) - | 2.62e+03 (6.26e+00) = | 2.62e+03 (4.50e+00) = | 2.62e+03 (7.60e+00) = | 2.63e+03 (7.20e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (4.11e+00) | 2.70e+03 (9.95e-01) - | 2.71e+03 (4.84e+00) = | 2.71e+03 (2.28e+00) = | 2.71e+03 (3.37e+00) = | 2.71e+03 (4.23e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (2.36e-01) | 2.70e+03 (1.59e-01) = | 2.70e+03 (1.30e-01) = | 2.70e+03 (1.97e-01) = | 2.70e+03 (1.55e-01) = | 2.70e+03 (1.74e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.23e+03 (8.74e+01) | 3.10e+03 (4.67e+01) - | 3.26e+03 (1.16e+02) = | 3.21e+03 (8.81e+01) = | 3.21e+03 (1.01e+02) = | 3.33e+03 (9.68e+01) = |
| CEC14_F28: Composition Function 6_20D | 3.70e+03 (1.65e+02) | 3.68e+03 (1.78e+02) = | 3.75e+03 (1.68e+02) = | 3.88e+03 (1.88e+02) + | 3.94e+03 (4.20e+02) + | 3.87e+03 (2.04e+02) + |
| CEC14_F29: Composition Function 7_20D | 7.81e+03 (4.57e+03) | 1.38e+04 (7.00e+04) + | 8.87e+03 (7.65e+03) = | 8.17e+04 (2.02e+06) + | 1.57e+04 (1.85e+05) + | 7.15e+03 (5.16e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (5.68e-14) | 7.01e+07 (6.51e+07) + | 2.00e+02 (5.68e-14) = | 7.12e+05 (3.45e+06) + | 2.77e+02 (1.75e+03) + | 2.00e+02 (2.09e-11) + |
| CEC14_F30: Composition Function 8_20D | 2.45e+04 (2.37e+04) | 2.08e+05 (1.64e+06) + | 2.84e+04 (2.22e+04) = | 5.54e+06 (1.74e+07) + | 9.07e+05 (8.73e+06) + | 3.99e+04 (4.09e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 1.81e+03 (1.52e+03) | 6.68e+03 (2.20e+03) + | 3.43e+03 (4.00e+03) = | 1.03e+04 (1.23e+04) + | 2.09e+03 (4.12e+03) = | 1.14e+03 (3.28e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.14e+02 (1.46e+01) | 4.69e+02 (9.56e+01) + | 4.16e+02 (3.86e+00) = | 4.94e+02 (6.63e+01) + | 4.70e+02 (8.72e+01) + | 4.18e+02 (5.45e+00) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.20e+02 (1.39e-01) | 5.21e+02 (7.45e-02) + | 5.20e+02 (1.60e-01) = | 5.21e+02 (1.11e-01) + | 5.21e+02 (1.00e-01) + | 5.21e+02 (1.13e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.10e+02 (2.14e+00) | 6.04e+02 (2.20e+00) - | 6.10e+02 (3.22e+00) = | 6.08e+02 (3.01e+00) - | 6.08e+02 (1.86e+00) - | 6.13e+02 (2.77e+00) + |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (1.84e-01) | 7.02e+02 (1.29e+00) + | 7.00e+02 (4.99e-02) = | 7.01e+02 (8.34e-01) + | 7.00e+02 (3.22e-01) = | 7.00e+02 (5.02e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.52e+02 (2.78e+01) | 8.34e+02 (2.18e+01) = | 8.50e+02 (1.99e+01) = | 8.39e+02 (1.61e+01) = | 8.41e+02 (1.18e+01) = | 8.60e+02 (1.92e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.61e+02 (1.82e+01) | 9.39e+02 (2.21e+01) = | 9.60e+02 (1.19e+01) = | 9.41e+02 (2.26e+01) = | 9.48e+02 (1.97e+01) = | 9.63e+02 (2.74e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 10 | 5 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 15 | 14 | 1 |
| ILSM-noMem | 11 | 17 | 2 |
| ILSM-noUpd | 10 | 20 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.75 |
| ILSM-lin | 3.017 |
| GWO | 3.5 |
| ILSM-noMem | 3.667 |
| ILSM-noUpd | 3.8 |
| ILSM-lin-noMem | 4.267 |

Friedman chi2 = 12.88, p = 0.02449; Iman-Davenport F = 2.725, p = 0.02197; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.2667 | 0.5521 | 0.5809 | 0.5809 | False |
| GWO | 0.75 | 1.553 | 0.1205 | 0.241 | False |
| ILSM-noMem | 0.9167 | 1.898 | 0.05774 | 0.1732 | False |
| ILSM-noUpd | 1.05 | 2.174 | 0.02973 | 0.1189 | False |
| ILSM-lin-noMem | 1.517 | 3.14 | 0.001691 | 0.008453 | True |
