# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 2.52e+03 (2.99e+03) | 2.37e+03 (2.06e+03) = | 1.97e+03 (2.26e+03) = | 1.84e+03 (7.13e+02) = | 1.50e+03 (3.35e+02) = | 1.61e+03 (3.63e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 4.27e+03 (3.22e+03) | 2.45e+03 (1.72e+03) = | 2.20e+03 (7.95e+02) = | 2.35e+03 (4.42e+02) = | 1.87e+03 (4.48e+02) = | 1.97e+03 (6.01e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (5.18e-01) | 1.20e+03 (5.10e-01) = | 1.20e+03 (3.45e-01) = | 1.20e+03 (4.47e-01) = | 1.20e+03 (4.95e-01) = | 1.20e+03 (2.83e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.53e-01) | 1.30e+03 (5.47e-02) - | 1.30e+03 (1.67e-01) = | 1.30e+03 (8.73e-02) - | 1.30e+03 (7.88e-02) - | 1.30e+03 (8.64e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (9.45e-02) | 1.40e+03 (4.20e-01) = | 1.40e+03 (1.10e-01) = | 1.40e+03 (3.18e-01) = | 1.40e+03 (2.00e-01) = | 1.40e+03 (9.02e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.50e+03 (2.32e+00) | 1.51e+03 (4.25e+00) = | 1.50e+03 (2.44e+00) = | 1.50e+03 (1.42e+00) = | 1.50e+03 (1.19e+00) = | 1.51e+03 (2.53e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (4.88e-01) | 1.61e+03 (5.79e-01) = | 1.61e+03 (9.02e-01) = | 1.61e+03 (8.19e-01) = | 1.61e+03 (6.20e-01) - | 1.61e+03 (9.84e-01) - |
| CEC14_F17: Hybrid Function 1_20D | 6.43e+04 (5.02e+04) | 7.97e+04 (4.20e+04) = | 5.89e+04 (4.49e+04) = | 7.31e+04 (6.04e+04) = | 7.55e+04 (7.06e+04) = | 5.54e+04 (4.20e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.20e+04 (1.91e+04) | 7.29e+04 (2.33e+04) + | 3.91e+04 (1.94e+04) = | 6.56e+04 (3.32e+04) + | 7.00e+04 (2.68e+04) + | 4.32e+04 (2.33e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (3.00e+00) | 1.92e+03 (1.27e+01) + | 1.91e+03 (3.49e+00) = | 1.91e+03 (8.31e+00) = | 1.91e+03 (5.09e+00) = | 1.91e+03 (3.21e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 1.72e+05 (1.99e+05) | 3.29e+06 (3.51e+06) + | 2.04e+05 (2.32e+05) = | 4.76e+05 (5.72e+05) = | 1.37e+05 (2.28e+05) = | 1.54e+05 (1.92e+05) = |
| CEC14_F20: Hybrid Function 4_20D | 1.63e+04 (1.47e+04) | 1.01e+05 (5.55e+04) + | 2.67e+04 (2.15e+04) = | 5.47e+04 (5.89e+04) + | 2.73e+04 (1.74e+04) = | 1.57e+04 (1.51e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 1.31e+04 (9.01e+03) | 3.87e+05 (5.31e+05) + | 1.45e+04 (1.31e+04) = | 2.95e+04 (2.65e+04) + | 1.93e+04 (1.65e+04) = | 1.05e+04 (9.11e+03) = |
| CEC14_F22: Hybrid Function 6_20D | 2.36e+03 (3.17e+02) | 2.75e+03 (7.10e+02) + | 2.45e+03 (3.01e+02) = | 2.53e+03 (2.86e+02) = | 2.37e+03 (2.34e+02) = | 2.43e+03 (3.25e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (2.88e+01) | 2.49e+03 (2.87e+01) = | 2.49e+03 (2.88e+01) = | 2.49e+03 (2.25e+01) = | 2.49e+03 (1.16e-06) = | 2.51e+03 (2.88e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.61e+03 (4.04e+00) | 2.60e+03 (7.25e-02) - | 2.61e+03 (5.71e+00) = | 2.61e+03 (2.45e+00) = | 2.61e+03 (1.74e+00) = | 2.62e+03 (5.69e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (2.65e+00) | 2.70e+03 (9.14e-01) - | 2.71e+03 (2.51e+00) = | 2.70e+03 (6.99e-01) - | 2.70e+03 (8.30e-01) - | 2.71e+03 (2.75e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (9.29e-02) | 2.70e+03 (9.79e-02) = | 2.70e+03 (1.11e-01) = | 2.70e+03 (1.31e-01) = | 2.70e+03 (9.50e-02) = | 2.70e+03 (8.03e-02) = |
| CEC14_F27: Composition Function 5_20D | 3.10e+03 (5.66e+01) | 3.07e+03 (4.74e+01) = | 3.10e+03 (4.67e+01) = | 3.09e+03 (5.03e+01) = | 3.07e+03 (6.97e+01) = | 3.13e+03 (7.38e+01) = |
| CEC14_F28: Composition Function 6_20D | 3.56e+03 (1.28e+02) | 3.55e+03 (1.69e+02) = | 3.57e+03 (2.43e+02) = | 3.57e+03 (1.62e+02) = | 3.52e+03 (1.68e+02) = | 3.63e+03 (1.67e+02) = |
| CEC14_F29: Composition Function 7_20D | 9.80e+03 (5.81e+03) | 8.94e+03 (1.06e+04) = | 1.01e+04 (8.37e+03) = | 7.83e+03 (3.84e+03) = | 6.45e+03 (1.94e+03) = | 8.10e+03 (4.26e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (1.57e-05) | 4.26e+07 (7.97e+07) + | 2.00e+02 (2.62e-02) + | 4.32e+03 (6.83e+03) + | 2.00e+02 (4.11e-06) = | 2.00e+02 (1.14e-02) + |
| CEC14_F30: Composition Function 8_20D | 7.85e+04 (7.70e+04) | 1.55e+05 (3.95e+05) = | 1.27e+05 (1.72e+05) = | 2.74e+05 (5.29e+05) + | 4.93e+04 (6.28e+04) = | 6.85e+04 (7.62e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 2.14e+03 (2.42e+03) | 3.84e+03 (2.95e+03) = | 2.07e+03 (1.51e+03) = | 2.08e+03 (2.91e+03) = | 1.70e+03 (2.04e+03) = | 1.21e+03 (1.93e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.18e+02 (7.96e+00) | 4.41e+02 (1.06e+01) + | 4.20e+02 (6.57e+00) = | 4.33e+02 (4.94e+01) + | 4.24e+02 (4.09e+00) = | 4.18e+02 (5.86e+00) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (2.06e-01) | 5.21e+02 (8.29e-02) + | 5.21e+02 (1.15e-01) = | 5.21e+02 (7.34e-02) + | 5.21e+02 (8.97e-02) + | 5.21e+02 (1.06e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.04e+02 (1.95e+00) | 6.04e+02 (1.75e+00) = | 6.05e+02 (1.61e+00) = | 6.02e+02 (2.20e+00) - | 6.02e+02 (1.89e+00) - | 6.06e+02 (2.82e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (2.21e-02) | 7.01e+02 (5.95e-01) + | 7.00e+02 (1.66e-02) = | 7.00e+02 (3.02e-02) = | 7.00e+02 (1.72e-02) = | 7.00e+02 (3.19e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.24e+02 (1.62e+01) | 8.28e+02 (1.71e+01) = | 8.25e+02 (1.29e+01) = | 8.23e+02 (1.06e+01) = | 8.16e+02 (6.72e+00) = | 8.24e+02 (1.09e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.24e+02 (1.27e+01) | 9.33e+02 (1.66e+01) = | 9.30e+02 (1.07e+01) = | 9.29e+02 (1.20e+01) = | 9.22e+02 (1.04e+01) = | 9.34e+02 (1.54e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 17 | 3 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 7 | 20 | 3 |
| ILSM-noMem | 2 | 24 | 4 |
| ILSM-noUpd | 2 | 27 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.233 |
| ILSMGWO | 3.3 |
| ILSM-noUpd | 3.4 |
| ILSM-lin | 3.567 |
| ILSM-lin-noMem | 3.867 |
| GWO | 4.633 |

Friedman chi2 = 26.38, p = 7.527e-05; Iman-Davenport F = 6.189, p = 3.135e-05; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.067 | -2.208 | 0.02723 | 0.1089 | False |
| ILSM-noUpd | 0.1 | 0.207 | 0.836 | 1 | False |
| ILSM-lin | 0.2667 | 0.5521 | 0.5809 | 1 | False |
| ILSM-lin-noMem | 0.5667 | 1.173 | 0.2408 | 0.7223 | False |
| GWO | 1.333 | 2.76 | 0.005775 | 0.02888 | True |
