# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.29e+04 (1.44e+03) | 1.59e+04 (3.38e+03) + | 1.46e+04 (2.76e+03) = | 1.66e+04 (2.38e+03) + | 1.08e+04 (1.91e+03) - | 1.40e+04 (2.05e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.32e+04 (8.44e+02) | 2.59e+04 (1.57e+04) - | 3.27e+04 (7.25e+02) = | 2.49e+04 (9.88e+03) - | 3.20e+04 (1.89e+03) - | 2.99e+04 (1.55e+04) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (2.67e-01) | 1.20e+03 (3.80e-01) = | 1.20e+03 (2.90e-01) = | 1.20e+03 (3.67e-01) = | 1.20e+03 (2.78e-01) = | 1.20e+03 (2.33e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.26e-01) | 1.30e+03 (8.26e-02) + | 1.30e+03 (1.35e-01) = | 1.30e+03 (1.42e-01) - | 1.30e+03 (1.12e-01) = | 1.30e+03 (1.00e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (5.75e-02) | 1.44e+03 (1.88e+01) + | 1.40e+03 (7.37e-02) = | 1.45e+03 (2.48e+01) + | 1.40e+03 (4.41e-01) + | 1.41e+03 (2.15e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 2.00e+03 (4.10e+02) | 4.00e+03 (3.52e+03) + | 2.71e+03 (1.65e+03) + | 3.39e+04 (3.94e+04) + | 1.83e+03 (2.29e+02) = | 4.28e+03 (2.81e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (8.42e-01) | 1.65e+03 (8.46e-01) = | 1.65e+03 (8.27e-01) = | 1.65e+03 (7.51e-01) = | 1.65e+03 (5.87e-01) = | 1.65e+03 (6.04e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 4.63e+06 (1.39e+06) | 1.67e+07 (1.01e+07) + | 7.34e+06 (5.90e+06) + | 3.25e+07 (1.41e+07) + | 6.01e+06 (3.42e+06) = | 7.30e+06 (5.06e+06) + |
| CEC14_F18: Hybrid Function 2_100D | 2.73e+05 (5.36e+04) | 1.40e+06 (1.02e+06) + | 2.69e+05 (4.81e+04) = | 4.68e+05 (1.63e+05) + | 3.99e+05 (8.11e+04) + | 2.68e+05 (4.27e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.10e+03 (2.30e+02) | 1.37e+04 (2.18e+05) + | 2.18e+03 (3.13e+02) = | 2.04e+04 (1.83e+05) + | 2.02e+03 (2.24e+02) = | 2.15e+03 (1.48e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 9.20e+07 (3.89e+07) | 2.91e+08 (1.09e+08) + | 1.25e+08 (6.44e+07) = | 3.17e+08 (8.58e+07) + | 1.01e+08 (5.27e+07) = | 1.37e+08 (4.75e+07) + |
| CEC14_F20: Hybrid Function 4_100D | 3.04e+05 (4.68e+04) | 3.99e+05 (6.22e+05) + | 3.18e+05 (4.75e+04) = | 4.93e+05 (1.89e+05) + | 4.33e+05 (7.82e+04) + | 3.09e+05 (7.11e+04) = |
| CEC14_F21: Hybrid Function 5_100D | 8.83e+06 (7.09e+06) | 2.89e+07 (1.79e+07) + | 1.35e+07 (9.28e+06) = | 5.07e+07 (3.47e+07) + | 9.63e+06 (6.53e+06) = | 1.08e+07 (8.97e+06) = |
| CEC14_F22: Hybrid Function 6_100D | 7.95e+03 (1.87e+03) | 1.02e+04 (1.98e+03) + | 8.84e+03 (2.05e+03) = | 1.10e+04 (1.91e+03) + | 8.74e+03 (2.27e+03) = | 8.63e+03 (1.79e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.52e+03 (8.24e+00) | 2.50e+03 (4.02e-05) - | 2.53e+03 (7.03e+00) + | 2.59e+03 (1.71e+01) + | 2.53e+03 (1.30e+01) + | 2.53e+03 (7.14e+00) + |
| CEC14_F24: Composition Function 2_100D | 2.89e+03 (2.30e+01) | 2.60e+03 (1.72e+00) - | 2.91e+03 (2.65e+01) + | 2.96e+03 (3.02e+01) + | 2.86e+03 (2.41e+01) - | 2.93e+03 (3.28e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.84e+03 (2.77e+01) | 2.79e+03 (1.25e+01) - | 2.83e+03 (2.41e+01) = | 2.82e+03 (2.27e+01) = | 2.78e+03 (1.77e+01) - | 2.84e+03 (2.27e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (2.53e+00) | 2.80e+03 (1.74e+00) = | 2.81e+03 (1.98e+00) + | 2.83e+03 (9.50e+00) + | 2.81e+03 (4.82e+00) + | 2.81e+03 (2.46e+00) + |
| CEC14_F27: Composition Function 5_100D | 5.82e+03 (2.46e+02) | 4.82e+03 (2.16e+02) - | 5.93e+03 (2.44e+02) = | 5.14e+03 (1.84e+02) - | 4.80e+03 (1.78e+02) - | 5.98e+03 (2.07e+02) + |
| CEC14_F28: Composition Function 6_100D | 8.10e+03 (6.68e+02) | 8.67e+03 (1.04e+03) = | 8.05e+03 (1.71e+03) = | 8.86e+03 (9.10e+02) + | 7.14e+03 (7.19e+02) - | 9.04e+03 (1.15e+03) + |
| CEC14_F29: Composition Function 7_100D | 5.16e+07 (4.00e+07) | 8.60e+08 (7.30e+08) + | 1.36e+08 (8.86e+07) + | 1.37e+09 (5.52e+08) + | 1.98e+08 (1.67e+08) + | 2.39e+08 (1.87e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 1.81e+09 (2.22e+09) | 1.30e+10 (5.55e+09) + | 4.98e+09 (4.32e+09) + | 2.22e+10 (7.19e+09) + | 5.39e+08 (1.48e+09) - | 8.92e+09 (7.73e+09) + |
| CEC14_F30: Composition Function 8_100D | 1.28e+08 (1.05e+08) | 3.33e+09 (1.57e+09) + | 2.73e+08 (1.80e+08) + | 3.24e+09 (3.10e+09) + | 1.64e+08 (2.18e+08) = | 2.71e+08 (2.32e+08) = |
| CEC14_F3: Rotated Discus Function_100D | 6.37e+04 (3.40e+04) | 1.22e+05 (2.30e+04) + | 1.11e+05 (4.45e+04) + | 2.30e+05 (5.34e+04) + | 1.60e+05 (5.02e+04) + | 7.22e+04 (2.59e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 1.12e+03 (1.47e+02) | 1.80e+03 (5.72e+02) + | 1.39e+03 (3.27e+02) + | 2.56e+03 (5.49e+02) + | 1.04e+03 (1.24e+02) - | 1.48e+03 (3.05e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (4.06e-02) | 5.21e+02 (3.19e-02) = | 5.21e+02 (2.14e-02) = | 5.21e+02 (3.81e-02) = | 5.21e+02 (2.82e-02) = | 5.21e+02 (2.94e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.12e+02 (1.25e+01) | 6.75e+02 (8.34e+00) - | 7.18e+02 (9.45e+00) = | 6.86e+02 (9.21e+00) - | 6.70e+02 (1.11e+01) - | 7.17e+02 (9.44e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.22e+02 (2.50e+01) | 8.32e+02 (4.07e+01) + | 7.40e+02 (2.53e+01) + | 9.11e+02 (7.04e+01) + | 7.07e+02 (1.20e+01) - | 8.03e+02 (8.53e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.31e+03 (8.43e+01) | 1.24e+03 (5.83e+01) - | 1.33e+03 (7.55e+01) = | 1.26e+03 (9.89e+01) = | 1.12e+03 (5.49e+01) - | 1.35e+03 (6.10e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.60e+03 (1.10e+02) | 1.42e+03 (9.38e+01) - | 1.61e+03 (8.80e+01) = | 1.56e+03 (1.31e+02) = | 1.34e+03 (8.23e+01) - | 1.62e+03 (1.06e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 17 | 5 | 8 |
| ILSM-lin | 11 | 19 | 0 |
| ILSM-lin-noMem | 20 | 6 | 4 |
| ILSM-noMem | 7 | 11 | 12 |
| ILSM-noUpd | 13 | 16 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSMGWO | 2.533 |
| ILSM-lin | 3.567 |
| ILSM-noUpd | 3.7 |
| GWO | 3.967 |
| ILSM-lin-noMem | 4.833 |

Friedman chi2 = 35.87, p = 1.01e-06; Iman-Davenport F = 9.113, p = 1.478e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.1333 | -0.276 | 0.7825 | 0.7825 | False |
| ILSM-lin | 1.033 | 2.139 | 0.03242 | 0.06484 | False |
| ILSM-noUpd | 1.167 | 2.415 | 0.01573 | 0.04718 | True |
| GWO | 1.433 | 2.967 | 0.003004 | 0.01202 | True |
| ILSM-lin-noMem | 2.3 | 4.761 | 1.922e-06 | 9.61e-06 | True |
