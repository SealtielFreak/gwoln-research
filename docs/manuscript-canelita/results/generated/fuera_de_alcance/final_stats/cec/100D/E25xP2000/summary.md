# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 2.74e+04 (1.13e+04) | 2.56e+04 (1.07e+04) = | 2.21e+04 (9.13e+03) = | 2.41e+04 (3.92e+03) = | 2.90e+04 (1.01e+04) = | 2.10e+04 (6.24e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.24e+04 (1.18e+03) | 3.21e+04 (6.94e+03) = | 3.23e+04 (8.37e+02) = | 3.25e+04 (1.40e+03) = | 3.21e+04 (9.90e+02) = | 3.21e+04 (1.31e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (2.67e-01) | 1.20e+03 (3.56e-01) = | 1.20e+03 (3.13e-01) = | 1.20e+03 (2.77e-01) = | 1.20e+03 (3.68e-01) = | 1.20e+03 (2.68e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.89e+00) | 1.30e+03 (1.17e-01) = | 1.30e+03 (4.13e-01) + | 1.30e+03 (3.99e-01) + | 1.30e+03 (1.50e-01) - | 1.30e+03 (9.18e-01) + |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.48e+03 (1.57e+01) | 1.47e+03 (2.89e+01) = | 1.53e+03 (3.79e+01) + | 1.53e+03 (3.63e+01) + | 1.46e+03 (2.88e+01) - | 1.50e+03 (3.33e+01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 3.12e+04 (3.01e+04) | 1.68e+04 (1.21e+04) - | 8.04e+04 (5.76e+04) + | 1.17e+05 (1.00e+05) + | 1.18e+04 (1.08e+04) - | 4.34e+04 (4.58e+04) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (6.23e-01) | 1.65e+03 (6.88e-01) = | 1.65e+03 (7.68e-01) = | 1.65e+03 (9.33e-01) = | 1.65e+03 (6.37e-01) = | 1.65e+03 (6.19e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 3.46e+07 (1.55e+07) | 2.68e+07 (1.32e+07) = | 5.18e+07 (2.75e+07) = | 5.45e+07 (2.29e+07) + | 2.97e+07 (1.33e+07) = | 4.12e+07 (2.32e+07) = |
| CEC14_F18: Hybrid Function 2_100D | 4.78e+06 (4.83e+06) | 1.34e+07 (8.28e+06) + | 2.18e+07 (1.83e+07) + | 4.51e+07 (3.08e+07) + | 5.61e+06 (4.93e+06) = | 1.01e+07 (9.70e+06) + |
| CEC14_F19: Hybrid Function 3_100D | 5.32e+04 (3.66e+05) | 1.27e+05 (5.55e+05) = | 2.05e+05 (3.59e+05) = | 4.13e+05 (8.22e+05) + | 1.01e+05 (3.64e+05) = | 1.20e+05 (4.49e+05) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 3.30e+08 (1.08e+08) | 4.26e+08 (1.85e+08) = | 4.18e+08 (1.18e+08) + | 5.29e+08 (1.75e+08) + | 3.41e+08 (1.30e+08) = | 3.57e+08 (9.81e+07) = |
| CEC14_F20: Hybrid Function 4_100D | 1.82e+08 (8.13e+08) | 5.21e+07 (4.64e+08) = | 2.84e+09 (7.01e+09) + | 1.67e+09 (5.55e+09) + | 1.29e+06 (5.74e+07) - | 1.11e+09 (2.85e+09) = |
| CEC14_F21: Hybrid Function 5_100D | 5.30e+07 (2.48e+07) | 6.03e+07 (2.64e+07) = | 9.14e+07 (4.20e+07) + | 1.17e+08 (1.00e+08) + | 4.67e+07 (3.17e+07) = | 6.78e+07 (2.83e+07) = |
| CEC14_F22: Hybrid Function 6_100D | 9.85e+03 (1.27e+03) | 1.10e+04 (9.01e+02) = | 1.03e+04 (2.41e+03) = | 1.23e+04 (1.25e+04) + | 1.10e+04 (2.11e+03) = | 1.04e+04 (2.45e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.56e+03 (9.38e+00) | 2.53e+03 (6.11e+00) - | 2.58e+03 (1.36e+01) + | 2.62e+03 (1.88e+01) + | 2.58e+03 (1.10e+01) + | 2.57e+03 (1.36e+01) = |
| CEC14_F24: Composition Function 2_100D | 2.96e+03 (3.33e+01) | 2.87e+03 (1.45e+01) - | 3.00e+03 (3.14e+01) + | 3.02e+03 (3.68e+01) + | 2.95e+03 (2.80e+01) = | 2.97e+03 (2.99e+01) = |
| CEC14_F25: Composition Function 3_100D | 2.85e+03 (3.34e+01) | 2.82e+03 (1.98e+01) - | 2.85e+03 (3.27e+01) = | 2.86e+03 (3.96e+01) = | 2.82e+03 (3.31e+01) = | 2.85e+03 (3.64e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.81e+03 (5.18e+00) | 2.82e+03 (5.38e+00) = | 2.82e+03 (4.81e+00) + | 2.84e+03 (1.62e+01) + | 2.83e+03 (1.03e+01) + | 2.82e+03 (5.30e+00) = |
| CEC14_F27: Composition Function 5_100D | 5.73e+03 (1.26e+02) | 5.15e+03 (1.58e+02) - | 5.75e+03 (1.79e+02) = | 5.61e+03 (1.90e+02) = | 5.15e+03 (1.40e+02) - | 5.78e+03 (1.68e+02) = |
| CEC14_F28: Composition Function 6_100D | 8.47e+03 (1.48e+03) | 1.15e+04 (1.24e+03) + | 9.81e+03 (1.15e+03) + | 1.20e+04 (6.05e+02) + | 9.26e+03 (1.17e+03) = | 9.55e+03 (1.60e+03) + |
| CEC14_F29: Composition Function 7_100D | 1.52e+09 (5.48e+08) | 1.80e+09 (7.29e+08) = | 2.39e+09 (1.05e+09) + | 2.84e+09 (9.65e+08) + | 1.40e+09 (4.62e+08) = | 1.74e+09 (5.43e+08) = |
| CEC14_F2: Rotated Bent Cigar Function_100D | 3.31e+10 (6.69e+09) | 2.39e+10 (6.67e+09) - | 5.11e+10 (1.39e+10) + | 4.91e+10 (1.29e+10) + | 2.14e+10 (7.43e+09) - | 4.13e+10 (8.41e+09) + |
| CEC14_F30: Composition Function 8_100D | 3.60e+09 (1.70e+09) | 9.39e+09 (4.04e+09) + | 6.10e+09 (2.70e+09) + | 1.26e+10 (6.67e+09) + | 5.70e+09 (3.45e+09) + | 5.11e+09 (2.18e+09) = |
| CEC14_F3: Rotated Discus Function_100D | 2.04e+05 (5.63e+04) | 1.74e+05 (2.58e+04) - | 1.98e+05 (4.64e+04) = | 2.26e+05 (4.45e+04) = | 2.05e+05 (4.15e+04) = | 1.97e+05 (5.38e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 3.59e+03 (9.23e+02) | 2.64e+03 (6.49e+02) - | 5.71e+03 (1.36e+03) + | 5.37e+03 (2.05e+03) + | 2.34e+03 (6.07e+02) - | 4.26e+03 (1.05e+03) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (3.09e-02) | 5.21e+02 (4.44e-02) = | 5.21e+02 (3.70e-02) = | 5.21e+02 (3.01e-02) = | 5.21e+02 (3.08e-02) = | 5.21e+02 (3.56e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.07e+02 (5.62e+00) | 6.88e+02 (5.71e+00) - | 7.10e+02 (7.75e+00) = | 7.07e+02 (7.54e+00) = | 6.89e+02 (6.40e+00) - | 7.10e+02 (9.90e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 1.01e+03 (8.67e+01) | 9.48e+02 (1.02e+02) = | 1.20e+03 (6.99e+01) + | 1.17e+03 (9.34e+01) + | 9.05e+02 (4.59e+01) - | 1.09e+03 (8.60e+01) = |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.42e+03 (7.89e+01) | 1.39e+03 (5.89e+01) = | 1.46e+03 (7.43e+01) + | 1.48e+03 (9.63e+01) + | 1.37e+03 (7.21e+01) = | 1.43e+03 (7.82e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.72e+03 (7.00e+01) | 1.59e+03 (7.93e+01) - | 1.76e+03 (9.87e+01) = | 1.73e+03 (1.36e+02) = | 1.63e+03 (8.61e+01) = | 1.71e+03 (9.30e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 3 | 17 | 10 |
| ILSM-lin | 17 | 13 | 0 |
| ILSM-lin-noMem | 20 | 10 | 0 |
| ILSM-noMem | 3 | 18 | 9 |
| ILSM-noUpd | 4 | 26 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.333 |
| GWO | 2.633 |
| ILSMGWO | 2.667 |
| ILSM-noUpd | 3.433 |
| ILSM-lin | 4.567 |
| ILSM-lin-noMem | 5.367 |

Friedman chi2 = 63.71, p = 2.071e-12; Iman-Davenport F = 21.41, p = 5.262e-16; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.3333 | -0.6901 | 0.4902 | 0.9803 | False |
| GWO | -0.03333 | -0.06901 | 0.945 | 0.9803 | False |
| ILSM-noUpd | 0.7667 | 1.587 | 0.1125 | 0.3374 | False |
| ILSM-lin | 1.9 | 3.933 | 8.376e-05 | 0.000335 | True |
| ILSM-lin-noMem | 2.7 | 5.59 | 2.277e-08 | 1.138e-07 | True |
