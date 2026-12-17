# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 2.48e+03 (6.50e+02) | 2.36e+03 (7.88e+02) = | 2.45e+03 (5.70e+02) = | 2.93e+03 (5.50e+02) = | 2.97e+03 (4.80e+02) = | 2.75e+03 (4.79e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.84e+03 (6.93e+02) | 2.27e+03 (5.71e+02) - | 2.77e+03 (4.22e+02) = | 3.20e+03 (5.66e+02) = | 3.19e+03 (9.36e+02) = | 2.81e+03 (6.47e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (2.19e+00) | 1.20e+03 (4.80e-01) = | 1.20e+03 (1.47e+00) = | 1.20e+03 (5.10e-01) = | 1.20e+03 (1.67e-01) = | 1.20e+03 (3.82e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (2.29e-01) | 1.30e+03 (1.37e-01) = | 1.30e+03 (1.87e-01) = | 1.30e+03 (1.51e+00) + | 1.30e+03 (1.26e+00) + | 1.30e+03 (2.67e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (1.35e-01) | 1.40e+03 (4.32e-01) = | 1.40e+03 (1.03e-01) = | 1.42e+03 (1.47e+01) + | 1.42e+03 (1.49e+01) + | 1.40e+03 (4.99e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.55e+03 (7.16e+01) | 1.51e+03 (1.69e+01) - | 1.55e+03 (9.42e+01) = | 1.20e+04 (3.53e+04) + | 8.94e+03 (3.70e+04) + | 2.32e+03 (1.84e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (1.08e+00) | 1.61e+03 (8.35e-01) = | 1.61e+03 (7.13e-01) = | 1.61e+03 (8.02e-01) = | 1.61e+03 (7.28e-01) = | 1.61e+03 (5.86e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 4.63e+04 (3.46e+04) | 8.04e+04 (8.23e+04) + | 6.11e+04 (5.04e+04) = | 1.01e+06 (2.99e+06) + | 8.21e+05 (1.16e+06) + | 3.56e+05 (8.56e+05) + |
| CEC14_F18: Hybrid Function 2_20D | 5.98e+04 (3.46e+04) | 7.60e+04 (3.91e+04) = | 6.60e+04 (3.60e+04) = | 9.25e+04 (5.66e+04) = | 8.98e+04 (5.77e+04) = | 6.88e+04 (2.85e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (4.38e+00) | 1.92e+03 (9.11e+00) + | 1.91e+03 (4.58e+00) = | 1.93e+05 (4.43e+05) + | 1.51e+05 (4.76e+05) + | 1.93e+03 (5.98e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 3.16e+05 (4.74e+05) | 9.53e+06 (1.54e+07) + | 6.09e+05 (7.83e+05) = | 6.75e+07 (8.95e+07) + | 6.76e+07 (8.62e+07) + | 2.68e+06 (5.22e+06) + |
| CEC14_F20: Hybrid Function 4_20D | 6.85e+03 (7.01e+03) | 9.20e+04 (3.63e+04) + | 1.30e+04 (7.43e+03) = | 2.18e+05 (2.98e+07) + | 2.21e+05 (1.17e+07) + | 6.23e+04 (3.55e+04) + |
| CEC14_F21: Hybrid Function 5_20D | 1.22e+04 (1.09e+04) | 9.24e+05 (1.26e+06) + | 1.64e+04 (1.58e+04) = | 4.71e+06 (1.27e+07) + | 4.11e+06 (1.66e+07) + | 3.19e+05 (9.96e+05) + |
| CEC14_F22: Hybrid Function 6_20D | 2.67e+03 (3.94e+02) | 3.39e+03 (7.64e+02) + | 2.57e+03 (2.93e+02) = | 5.16e+03 (2.85e+03) + | 5.02e+03 (2.52e+03) + | 4.65e+03 (2.46e+03) + |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (5.45e-08) | 2.52e+03 (2.34e+01) + | 2.49e+03 (2.16e+01) = | 2.57e+03 (2.97e+01) + | 2.56e+03 (2.34e+01) + | 2.52e+03 (2.11e+01) + |
| CEC14_F24: Composition Function 2_20D | 2.63e+03 (9.48e+00) | 2.60e+03 (9.63e-03) - | 2.63e+03 (8.95e+00) = | 2.65e+03 (2.13e+01) + | 2.65e+03 (2.04e+01) + | 2.64e+03 (1.60e+01) + |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (5.96e+00) | 2.70e+03 (1.05e+00) - | 2.71e+03 (7.11e+00) = | 2.72e+03 (6.79e+00) + | 2.71e+03 (6.41e+00) + | 2.71e+03 (6.84e+00) + |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (3.62e-01) | 2.70e+03 (1.74e+00) = | 2.70e+03 (3.21e-01) = | 2.70e+03 (6.21e+00) + | 2.70e+03 (7.65e+00) + | 2.70e+03 (9.98e+01) = |
| CEC14_F27: Composition Function 5_20D | 3.39e+03 (1.32e+02) | 3.15e+03 (7.07e+01) - | 3.40e+03 (9.73e+01) = | 3.39e+03 (1.37e+02) = | 3.37e+03 (1.25e+02) = | 3.48e+03 (1.32e+02) = |
| CEC14_F28: Composition Function 6_20D | 3.83e+03 (3.57e+02) | 3.78e+03 (2.62e+02) = | 3.89e+03 (2.87e+02) = | 4.57e+03 (4.20e+02) + | 4.46e+03 (3.94e+02) + | 4.28e+03 (5.31e+02) + |
| CEC14_F29: Composition Function 7_20D | 8.62e+03 (8.31e+03) | 2.58e+04 (7.12e+05) + | 9.16e+03 (8.06e+03) = | 1.93e+07 (1.81e+07) + | 1.31e+07 (2.73e+07) + | 5.56e+04 (3.80e+05) + |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (1.19e-09) | 1.25e+08 (2.88e+08) + | 2.00e+02 (4.02e-11) = | 4.43e+09 (3.56e+09) + | 3.95e+09 (5.40e+09) + | 1.30e+08 (4.35e+08) + |
| CEC14_F30: Composition Function 8_20D | 3.73e+04 (3.68e+04) | 6.35e+05 (4.55e+06) + | 4.73e+04 (1.07e+05) = | 1.99e+08 (2.99e+08) + | 1.94e+08 (4.33e+08) + | 6.73e+05 (2.10e+06) + |
| CEC14_F3: Rotated Discus Function_20D | 4.03e+03 (4.77e+03) | 9.33e+03 (5.18e+03) + | 3.70e+03 (4.78e+03) = | 5.52e+04 (2.02e+04) + | 4.87e+04 (2.10e+04) + | 9.26e+03 (8.47e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.16e+02 (9.98e+00) | 5.00e+02 (1.62e+02) + | 4.17e+02 (7.16e+00) = | 9.21e+02 (8.00e+02) + | 9.31e+02 (9.40e+02) + | 5.47e+02 (1.01e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (1.54e-01) | 5.21e+02 (6.25e-02) + | 5.20e+02 (1.88e-01) = | 5.21e+02 (1.21e-01) + | 5.21e+02 (1.32e-01) + | 5.21e+02 (1.74e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.13e+02 (3.27e+00) | 6.06e+02 (2.14e+00) - | 6.16e+02 (5.13e+00) = | 6.15e+02 (3.02e+00) = | 6.14e+02 (2.30e+00) = | 6.17e+02 (4.68e+00) + |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (4.46e-01) | 7.03e+02 (3.62e+00) + | 7.00e+02 (1.16e-01) = | 7.52e+02 (6.32e+01) + | 7.53e+02 (4.63e+01) + | 7.04e+02 (6.51e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.70e+02 (3.62e+01) | 8.47e+02 (2.26e+01) - | 8.70e+02 (3.93e+01) = | 8.84e+02 (3.11e+01) = | 8.94e+02 (3.48e+01) = | 8.76e+02 (2.71e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.67e+02 (2.21e+01) | 9.48e+02 (2.46e+01) - | 9.73e+02 (2.31e+01) = | 9.87e+02 (3.79e+01) = | 9.94e+02 (2.64e+01) = | 9.83e+02 (2.52e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 8 | 8 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 21 | 9 | 0 |
| ILSM-noMem | 21 | 9 | 0 |
| ILSM-noUpd | 17 | 13 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.067 |
| ILSM-lin | 2.233 |
| GWO | 2.5 |
| ILSM-noUpd | 3.867 |
| ILSM-noMem | 4.9 |
| ILSM-lin-noMem | 5.433 |

Friedman chi2 = 89.92, p = 6.972e-18; Iman-Davenport F = 43.41, p = 3.466e-27; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.1667 | 0.345 | 0.7301 | 0.7393 | False |
| GWO | 0.4333 | 0.8971 | 0.3697 | 0.7393 | False |
| ILSM-noUpd | 1.8 | 3.726 | 0.0001943 | 0.0005828 | True |
| ILSM-noMem | 2.833 | 5.866 | 4.476e-09 | 1.791e-08 | True |
| ILSM-lin-noMem | 3.367 | 6.97 | 3.177e-12 | 1.589e-11 | True |
