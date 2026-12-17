# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.45e+04 (2.61e+03) | 1.57e+04 (1.41e+03) = | 1.52e+04 (2.49e+03) = | 2.26e+04 (1.48e+03) + | 2.26e+04 (1.49e+03) + | 1.96e+04 (3.00e+03) + |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 2.76e+04 (1.54e+04) | 1.63e+04 (2.58e+03) - | 1.98e+04 (1.51e+04) = | 2.61e+04 (1.98e+03) = | 2.47e+04 (1.82e+03) = | 2.16e+04 (2.13e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (3.00e-01) | 1.20e+03 (3.05e-01) = | 1.20e+03 (3.45e-01) = | 1.20e+03 (7.68e-01) = | 1.20e+03 (3.47e-01) = | 1.20e+03 (5.01e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (9.52e-02) | 1.30e+03 (1.12e+00) + | 1.30e+03 (1.20e-01) = | 1.31e+03 (1.04e+00) + | 1.31e+03 (9.54e-01) + | 1.31e+03 (1.23e+00) + |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (6.18e-01) | 1.55e+03 (4.19e+01) + | 1.43e+03 (4.55e+01) + | 2.08e+03 (1.53e+02) + | 2.03e+03 (1.32e+02) + | 1.74e+03 (1.40e+02) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 7.94e+03 (8.56e+03) | 4.07e+04 (5.91e+04) + | 1.71e+04 (2.12e+04) = | 2.38e+07 (1.73e+07) + | 1.97e+07 (1.35e+07) + | 2.07e+06 (3.44e+06) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (1.82e+00) | 1.65e+03 (6.91e-01) = | 1.65e+03 (8.73e-01) = | 1.65e+03 (7.76e-01) = | 1.65e+03 (7.98e-01) = | 1.65e+03 (1.50e+00) = |
| CEC14_F17: Hybrid Function 1_100D | 2.84e+06 (1.62e+06) | 2.00e+07 (1.18e+07) + | 6.20e+06 (2.48e+06) + | 2.77e+08 (2.00e+08) + | 2.88e+08 (1.82e+08) + | 6.63e+07 (3.21e+07) + |
| CEC14_F18: Hybrid Function 2_100D | 3.55e+05 (5.99e+04) | 7.85e+06 (3.85e+07) + | 3.51e+05 (6.62e+04) = | 6.00e+09 (3.34e+09) + | 4.78e+09 (4.13e+09) + | 3.74e+08 (4.24e+08) + |
| CEC14_F19: Hybrid Function 3_100D | 2.23e+03 (3.09e+02) | 2.32e+04 (5.58e+04) + | 2.33e+03 (1.17e+03) = | 8.05e+08 (1.15e+09) + | 7.70e+08 (1.16e+09) + | 7.04e+06 (3.22e+07) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 1.06e+08 (5.83e+07) | 3.07e+08 (1.47e+08) + | 1.63e+08 (7.75e+07) = | 2.59e+09 (1.81e+09) + | 2.32e+09 (1.05e+09) + | 7.67e+08 (4.71e+08) + |
| CEC14_F20: Hybrid Function 4_100D | 4.12e+05 (8.46e+04) | 4.03e+07 (3.86e+08) + | 4.50e+05 (5.26e+04) = | 7.93e+14 (2.78e+15) + | 7.32e+14 (2.06e+15) + | 4.18e+12 (2.54e+13) + |
| CEC14_F21: Hybrid Function 5_100D | 8.62e+06 (3.92e+06) | 4.78e+07 (2.91e+07) + | 1.41e+07 (9.67e+06) = | 1.97e+09 (1.37e+09) + | 1.66e+09 (1.11e+09) + | 2.20e+08 (1.33e+08) + |
| CEC14_F22: Hybrid Function 6_100D | 1.16e+04 (2.36e+03) | 1.08e+04 (2.02e+04) = | 1.16e+04 (2.30e+03) = | 2.45e+12 (1.99e+13) + | 1.77e+12 (1.15e+13) + | 2.72e+09 (7.77e+10) + |
| CEC14_F23: Composition Function 1_100D | 2.53e+03 (1.03e+01) | 2.50e+03 (4.55e-13) - | 2.53e+03 (1.50e+01) = | 3.48e+03 (5.31e+02) + | 3.40e+03 (3.66e+02) + | 2.77e+03 (1.97e+02) + |
| CEC14_F24: Composition Function 2_100D | 2.92e+03 (3.17e+01) | 2.60e+03 (4.01e-02) - | 2.95e+03 (5.10e+01) + | 3.51e+03 (1.29e+02) + | 3.52e+03 (1.31e+02) + | 3.28e+03 (7.84e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.84e+03 (2.45e+01) | 2.70e+03 (5.91e-12) - | 2.83e+03 (3.51e+01) = | 3.02e+03 (1.15e+02) + | 3.03e+03 (9.48e+01) + | 2.91e+03 (3.35e+01) + |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (2.90e+00) | 2.80e+03 (9.24e-01) - | 2.81e+03 (4.30e+00) + | 2.97e+03 (9.00e+01) + | 2.95e+03 (9.45e+01) + | 2.85e+03 (2.14e+01) + |
| CEC14_F27: Composition Function 5_100D | 6.65e+03 (3.06e+02) | 5.24e+03 (1.88e+02) - | 6.60e+03 (2.45e+02) = | 6.58e+03 (2.02e+02) = | 6.60e+03 (2.23e+02) = | 6.90e+03 (1.82e+02) + |
| CEC14_F28: Composition Function 6_100D | 1.11e+04 (2.10e+03) | 1.11e+04 (1.25e+03) = | 1.12e+04 (2.55e+03) = | 1.84e+04 (2.15e+03) + | 1.77e+04 (2.65e+03) + | 1.80e+04 (3.40e+03) + |
| CEC14_F29: Composition Function 7_100D | 3.04e+07 (6.80e+07) | 1.53e+09 (5.18e+08) + | 1.11e+08 (1.28e+08) + | 8.27e+09 (2.97e+09) + | 8.61e+09 (2.17e+09) + | 3.30e+09 (1.04e+09) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 5.85e+09 (9.80e+09) | 5.47e+10 (1.42e+10) + | 9.92e+09 (8.31e+09) = | 2.52e+11 (4.27e+10) + | 2.45e+11 (3.67e+10) + | 1.40e+11 (5.13e+10) + |
| CEC14_F30: Composition Function 8_100D | 3.77e+07 (3.01e+07) | 3.41e+09 (2.49e+09) + | 1.04e+08 (6.79e+07) + | 6.04e+11 (4.36e+12) + | 7.41e+11 (2.89e+12) + | 5.57e+09 (8.88e+09) + |
| CEC14_F3: Rotated Discus Function_100D | 6.35e+04 (4.73e+04) | 1.60e+05 (3.36e+04) + | 7.92e+04 (3.96e+04) = | 5.84e+05 (1.53e+05) + | 5.51e+05 (1.31e+05) + | 2.68e+05 (1.57e+05) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 1.21e+03 (3.75e+02) | 5.18e+03 (2.52e+03) + | 1.68e+03 (9.35e+02) + | 5.34e+04 (2.26e+04) + | 5.42e+04 (1.68e+04) + | 2.09e+04 (9.44e+03) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (2.96e-02) | 5.21e+02 (3.10e-02) = | 5.21e+02 (3.24e-02) = | 5.21e+02 (3.26e-02) = | 5.21e+02 (2.87e-02) = | 5.21e+02 (4.34e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.40e+02 (5.49e+00) | 6.86e+02 (7.04e+00) - | 7.38e+02 (8.55e+00) = | 7.28e+02 (8.12e+00) - | 7.29e+02 (6.48e+00) - | 7.41e+02 (1.03e+01) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 8.07e+02 (1.36e+02) | 1.26e+03 (1.16e+02) + | 8.35e+02 (1.23e+02) = | 3.19e+03 (4.86e+02) + | 3.02e+03 (4.60e+02) + | 1.93e+03 (3.87e+02) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.57e+03 (1.26e+02) | 1.37e+03 (5.52e+01) - | 1.56e+03 (1.09e+02) = | 1.89e+03 (1.22e+02) + | 1.94e+03 (1.82e+02) + | 1.77e+03 (6.79e+01) + |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.90e+03 (1.31e+02) | 1.53e+03 (8.81e+01) - | 1.89e+03 (2.04e+02) = | 2.23e+03 (1.73e+02) + | 2.22e+03 (1.68e+02) + | 2.11e+03 (2.10e+02) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 6 | 9 |
| ILSM-lin | 7 | 23 | 0 |
| ILSM-lin-noMem | 24 | 5 | 1 |
| ILSM-noMem | 24 | 5 | 1 |
| ILSM-noUpd | 25 | 5 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.167 |
| GWO | 2.433 |
| ILSM-lin | 2.433 |
| ILSM-noUpd | 3.867 |
| ILSM-noMem | 4.867 |
| ILSM-lin-noMem | 5.233 |

Friedman chi2 = 77.66, p = 2.593e-15; Iman-Davenport F = 31.13, p = 1.981e-21; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.2667 | 0.5521 | 0.5809 | 1 | False |
| ILSM-lin | 0.2667 | 0.5521 | 0.5809 | 1 | False |
| ILSM-noUpd | 1.7 | 3.519 | 0.0004326 | 0.001298 | True |
| ILSM-noMem | 2.7 | 5.59 | 2.277e-08 | 9.107e-08 | True |
| ILSM-lin-noMem | 3.067 | 6.349 | 2.173e-10 | 1.086e-09 | True |
