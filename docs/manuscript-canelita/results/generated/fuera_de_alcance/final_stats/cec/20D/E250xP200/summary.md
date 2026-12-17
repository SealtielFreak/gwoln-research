# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 1.94e+03 (6.08e+02) | 2.03e+03 (1.63e+03) = | 1.63e+03 (3.39e+02) = | 1.74e+03 (5.49e+02) = | 1.62e+03 (4.90e+02) = | 1.81e+03 (4.71e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.26e+03 (2.60e+03) | 2.26e+03 (5.45e+02) = | 2.23e+03 (9.66e+02) = | 2.14e+03 (5.58e+02) = | 1.73e+03 (4.34e+02) = | 2.23e+03 (5.54e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (4.10e-01) | 1.20e+03 (4.63e-01) = | 1.20e+03 (4.67e-01) = | 1.20e+03 (8.30e-01) = | 1.20e+03 (5.86e-01) = | 1.20e+03 (3.43e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.63e-01) | 1.30e+03 (1.00e-01) = | 1.30e+03 (1.49e-01) = | 1.30e+03 (7.56e-02) - | 1.30e+03 (8.60e-02) = | 1.30e+03 (1.40e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (1.06e-01) | 1.40e+03 (4.04e-01) = | 1.40e+03 (8.38e-02) = | 1.40e+03 (1.24e-01) = | 1.40e+03 (1.17e-01) = | 1.40e+03 (6.08e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.50e+03 (2.09e+00) | 1.51e+03 (3.09e+00) + | 1.50e+03 (2.94e+00) = | 1.50e+03 (1.04e+00) = | 1.50e+03 (1.17e+00) = | 1.50e+03 (2.85e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (4.28e-01) | 1.61e+03 (8.88e-01) = | 1.61e+03 (1.18e+00) = | 1.61e+03 (7.43e-01) = | 1.61e+03 (8.47e-01) = | 1.61e+03 (1.02e+00) = |
| CEC14_F17: Hybrid Function 1_20D | 4.04e+04 (2.54e+04) | 9.64e+04 (8.63e+04) + | 5.68e+04 (3.95e+04) = | 7.70e+04 (6.21e+04) + | 5.79e+04 (3.75e+04) = | 3.87e+04 (2.78e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.23e+04 (1.05e+04) | 7.51e+04 (3.75e+04) + | 4.30e+04 (1.35e+04) = | 6.73e+04 (2.89e+04) + | 6.92e+04 (3.01e+04) + | 4.42e+04 (1.33e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (4.50e+00) | 1.92e+03 (1.20e+01) + | 1.91e+03 (3.38e+00) = | 1.91e+03 (4.76e+00) = | 1.91e+03 (5.27e+00) = | 1.91e+03 (4.24e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 4.71e+04 (6.77e+04) | 3.37e+06 (3.39e+06) + | 9.64e+04 (1.23e+05) = | 1.55e+05 (3.63e+05) = | 6.46e+04 (1.19e+05) = | 6.85e+04 (1.34e+05) = |
| CEC14_F20: Hybrid Function 4_20D | 9.44e+03 (1.10e+04) | 9.07e+04 (4.60e+04) + | 1.44e+04 (1.31e+04) = | 2.83e+04 (2.13e+04) + | 1.26e+04 (1.91e+04) = | 8.59e+03 (9.85e+03) = |
| CEC14_F21: Hybrid Function 5_20D | 9.60e+03 (5.97e+03) | 3.06e+05 (7.77e+05) + | 1.29e+04 (7.04e+03) = | 1.96e+04 (1.93e+04) + | 1.57e+04 (1.94e+04) = | 9.67e+03 (6.06e+03) = |
| CEC14_F22: Hybrid Function 6_20D | 2.24e+03 (1.29e+02) | 3.03e+03 (8.76e+02) + | 2.29e+03 (2.27e+02) = | 2.47e+03 (4.81e+02) + | 2.30e+03 (4.17e+02) = | 2.25e+03 (1.74e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (2.88e+01) | 2.49e+03 (2.87e+01) + | 2.49e+03 (2.16e+01) = | 2.49e+03 (2.88e+01) + | 2.49e+03 (2.16e+01) = | 2.49e+03 (2.88e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (6.28e+00) | 2.60e+03 (3.21e-02) - | 2.62e+03 (6.80e+00) = | 2.62e+03 (7.27e+00) = | 2.61e+03 (2.58e+00) = | 2.62e+03 (7.22e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (2.67e+00) | 2.70e+03 (7.85e-01) - | 2.71e+03 (3.09e+00) = | 2.70e+03 (9.88e-01) - | 2.70e+03 (1.00e+00) - | 2.71e+03 (2.93e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.37e-01) | 2.70e+03 (7.46e-02) = | 2.70e+03 (1.23e-01) = | 2.70e+03 (1.40e-01) = | 2.70e+03 (7.58e-02) = | 2.70e+03 (1.22e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.11e+03 (4.58e+01) | 3.06e+03 (4.72e+01) - | 3.14e+03 (8.39e+01) = | 3.08e+03 (7.68e+01) = | 3.05e+03 (6.94e+01) - | 3.18e+03 (8.09e+01) + |
| CEC14_F28: Composition Function 6_20D | 3.56e+03 (1.78e+02) | 3.50e+03 (1.75e+02) = | 3.59e+03 (1.75e+02) = | 3.62e+03 (2.58e+02) = | 3.60e+03 (2.44e+02) = | 3.65e+03 (2.27e+02) = |
| CEC14_F29: Composition Function 7_20D | 9.67e+03 (4.81e+03) | 7.88e+03 (8.27e+03) = | 9.63e+03 (4.87e+03) = | 7.53e+03 (1.31e+04) = | 7.32e+03 (6.04e+03) = | 9.53e+03 (8.66e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (0.00e+00) | 4.70e+07 (4.93e+07) + | 2.00e+02 (1.39e-12) + | 2.29e+02 (1.51e+02) + | 2.00e+02 (2.84e-14) = | 2.00e+02 (1.82e-12) + |
| CEC14_F30: Composition Function 8_20D | 4.82e+04 (4.34e+04) | 1.45e+05 (3.53e+05) + | 8.14e+04 (1.20e+05) = | 1.72e+05 (2.32e+05) + | 3.56e+04 (5.78e+04) = | 5.75e+04 (7.18e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 6.59e+02 (1.41e+03) | 3.96e+03 (2.57e+03) + | 1.05e+03 (1.72e+03) = | 1.51e+03 (3.00e+03) = | 7.24e+02 (2.07e+03) = | 8.78e+02 (9.06e+02) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.16e+02 (1.66e+01) | 4.52e+02 (5.65e+01) + | 4.17e+02 (1.18e+01) = | 4.33e+02 (5.39e+01) + | 4.20e+02 (5.80e+00) = | 4.17e+02 (5.63e+00) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (1.37e-01) | 5.21e+02 (1.04e-01) + | 5.21e+02 (1.86e-01) = | 5.21e+02 (8.01e-02) + | 5.21e+02 (1.54e-01) + | 5.21e+02 (1.06e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.06e+02 (2.56e+00) | 6.04e+02 (2.24e+00) - | 6.06e+02 (3.56e+00) = | 6.04e+02 (2.28e+00) - | 6.03e+02 (2.11e+00) - | 6.07e+02 (2.60e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (1.91e-02) | 7.02e+02 (1.17e+00) + | 7.00e+02 (1.72e-02) = | 7.00e+02 (2.15e-02) = | 7.00e+02 (2.40e-02) = | 7.00e+02 (2.95e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.29e+02 (1.24e+01) | 8.30e+02 (1.70e+01) = | 8.32e+02 (1.97e+01) = | 8.22e+02 (1.25e+01) = | 8.21e+02 (9.89e+00) - | 8.35e+02 (2.06e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.35e+02 (1.19e+01) | 9.29e+02 (5.43e+01) = | 9.36e+02 (1.57e+01) = | 9.26e+02 (8.60e+00) = | 9.20e+02 (9.70e+00) - | 9.43e+02 (2.21e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 11 | 4 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 10 | 17 | 3 |
| ILSM-noMem | 2 | 23 | 5 |
| ILSM-noUpd | 3 | 27 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSMGWO | 3.067 |
| ILSM-lin | 3.533 |
| ILSM-lin-noMem | 3.567 |
| ILSM-noUpd | 3.867 |
| GWO | 4.567 |

Friedman chi2 = 22.98, p = 0.000341; Iman-Davenport F = 5.246, p = 0.0001856; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.6667 | -1.38 | 0.1675 | 0.5026 | False |
| ILSM-lin | 0.4667 | 0.9661 | 0.334 | 0.6012 | False |
| ILSM-lin-noMem | 0.5 | 1.035 | 0.3006 | 0.6012 | False |
| ILSM-noUpd | 0.8 | 1.656 | 0.09769 | 0.3908 | False |
| GWO | 1.5 | 3.105 | 0.001901 | 0.009504 | True |
