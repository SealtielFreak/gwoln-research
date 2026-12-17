# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.51e+04 (1.83e+04) | 1.62e+04 (1.65e+04) = | 1.54e+04 (4.42e+03) = | 1.72e+04 (2.22e+03) = | 1.19e+04 (2.16e+03) = | 1.35e+04 (1.77e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.31e+04 (7.56e+02) | 3.18e+04 (1.30e+04) - | 3.25e+04 (9.15e+02) = | 2.49e+04 (1.02e+04) - | 3.24e+04 (1.42e+03) = | 2.91e+04 (1.54e+04) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (3.55e-01) | 1.20e+03 (3.49e-01) = | 1.20e+03 (2.23e-01) = | 1.20e+03 (3.99e-01) = | 1.20e+03 (4.42e-01) = | 1.20e+03 (3.06e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (9.96e-02) | 1.30e+03 (1.18e-01) + | 1.30e+03 (9.93e-02) = | 1.30e+03 (1.26e-01) = | 1.30e+03 (1.21e-01) = | 1.30e+03 (1.18e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (6.52e-02) | 1.44e+03 (3.32e+01) + | 1.40e+03 (7.39e+00) = | 1.46e+03 (2.98e+01) + | 1.40e+03 (4.16e-01) = | 1.41e+03 (2.33e+01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 2.11e+03 (7.85e+02) | 3.76e+03 (2.82e+03) + | 3.25e+03 (1.29e+03) + | 2.89e+04 (4.27e+04) + | 1.71e+03 (1.74e+02) - | 3.83e+03 (2.72e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (5.84e-01) | 1.65e+03 (4.40e-01) - | 1.65e+03 (6.29e-01) - | 1.65e+03 (6.75e-01) - | 1.65e+03 (5.83e-01) - | 1.65e+03 (4.92e-01) - |
| CEC14_F17: Hybrid Function 1_100D | 5.14e+06 (1.46e+06) | 1.81e+07 (1.00e+07) + | 6.99e+06 (7.27e+06) = | 2.48e+07 (1.72e+07) + | 5.73e+06 (2.89e+06) = | 8.48e+06 (5.76e+06) + |
| CEC14_F18: Hybrid Function 2_100D | 2.59e+05 (5.57e+04) | 1.55e+06 (1.57e+06) + | 2.64e+05 (5.08e+04) = | 5.03e+05 (5.05e+05) + | 3.81e+05 (5.59e+04) + | 2.61e+05 (3.44e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.12e+03 (2.31e+02) | 4.82e+04 (2.59e+05) + | 2.37e+03 (7.00e+02) = | 7.29e+03 (9.03e+04) + | 2.05e+03 (2.13e+02) = | 2.44e+03 (7.99e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 1.01e+08 (4.90e+07) | 2.81e+08 (1.48e+08) + | 1.42e+08 (5.08e+07) = | 3.18e+08 (1.16e+08) + | 1.16e+08 (5.53e+07) = | 1.39e+08 (8.03e+07) + |
| CEC14_F20: Hybrid Function 4_100D | 3.01e+05 (4.05e+04) | 3.70e+05 (9.83e+04) + | 3.15e+05 (4.90e+04) = | 5.24e+05 (3.94e+05) + | 4.55e+05 (8.12e+04) + | 3.31e+05 (5.62e+04) = |
| CEC14_F21: Hybrid Function 5_100D | 9.30e+06 (5.79e+06) | 3.34e+07 (2.05e+07) + | 1.18e+07 (7.64e+06) = | 4.23e+07 (3.13e+07) + | 1.03e+07 (5.39e+06) = | 1.19e+07 (8.67e+06) = |
| CEC14_F22: Hybrid Function 6_100D | 8.25e+03 (1.16e+03) | 1.04e+04 (1.47e+03) + | 9.08e+03 (1.83e+03) = | 1.03e+04 (1.83e+03) + | 8.77e+03 (1.97e+03) = | 8.48e+03 (1.54e+03) = |
| CEC14_F23: Composition Function 1_100D | 2.52e+03 (8.54e+00) | 2.50e+03 (5.48e-04) - | 2.53e+03 (7.65e+00) + | 2.57e+03 (1.54e+01) + | 2.53e+03 (1.10e+01) + | 2.53e+03 (5.97e+00) + |
| CEC14_F24: Composition Function 2_100D | 2.89e+03 (2.29e+01) | 2.61e+03 (2.49e+00) - | 2.92e+03 (1.92e+01) + | 2.96e+03 (4.49e+01) + | 2.86e+03 (1.90e+01) - | 2.93e+03 (2.72e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (2.28e+01) | 2.79e+03 (1.27e+01) - | 2.84e+03 (2.61e+01) = | 2.83e+03 (3.12e+01) = | 2.78e+03 (1.31e+01) - | 2.84e+03 (2.05e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (2.57e+00) | 2.80e+03 (2.84e+00) = | 2.81e+03 (1.53e+00) = | 2.83e+03 (1.04e+01) + | 2.81e+03 (2.76e+00) + | 2.81e+03 (2.74e+00) = |
| CEC14_F27: Composition Function 5_100D | 5.84e+03 (2.56e+02) | 4.94e+03 (1.97e+02) - | 5.83e+03 (2.59e+02) = | 5.12e+03 (9.17e+01) - | 4.72e+03 (1.79e+02) - | 5.94e+03 (2.49e+02) = |
| CEC14_F28: Composition Function 6_100D | 7.77e+03 (1.32e+03) | 9.29e+03 (1.63e+03) + | 8.42e+03 (1.43e+03) = | 8.86e+03 (1.17e+03) = | 7.27e+03 (6.52e+02) = | 9.22e+03 (1.60e+03) + |
| CEC14_F29: Composition Function 7_100D | 8.64e+07 (9.47e+07) | 7.46e+08 (4.12e+08) + | 2.37e+08 (1.50e+08) + | 1.25e+09 (6.52e+08) + | 2.41e+08 (2.00e+08) + | 3.40e+08 (2.59e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 2.72e+09 (2.92e+09) | 1.47e+10 (7.31e+09) + | 5.77e+09 (2.86e+09) + | 2.33e+10 (9.19e+09) + | 6.42e+08 (6.97e+08) - | 9.16e+09 (6.62e+09) + |
| CEC14_F30: Composition Function 8_100D | 1.56e+08 (1.43e+08) | 3.12e+09 (1.54e+09) + | 4.35e+08 (3.65e+08) + | 2.68e+09 (1.64e+09) + | 2.30e+08 (2.55e+08) = | 2.65e+08 (1.41e+08) + |
| CEC14_F3: Rotated Discus Function_100D | 6.67e+04 (2.29e+04) | 1.25e+05 (2.61e+04) + | 1.07e+05 (4.15e+04) + | 2.27e+05 (6.60e+04) + | 1.81e+05 (6.75e+04) + | 8.08e+04 (2.96e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 1.24e+03 (2.35e+02) | 1.60e+03 (5.03e+02) + | 1.49e+03 (3.14e+02) + | 2.64e+03 (7.89e+02) + | 9.75e+02 (1.28e+02) - | 1.61e+03 (4.44e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (4.49e-02) | 5.21e+02 (2.74e-02) = | 5.21e+02 (2.89e-02) = | 5.21e+02 (2.38e-02) = | 5.21e+02 (3.85e-02) = | 5.21e+02 (3.41e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.13e+02 (9.22e+00) | 6.77e+02 (8.78e+00) - | 7.12e+02 (1.12e+01) = | 6.85e+02 (6.40e+00) - | 6.68e+02 (5.15e+00) - | 7.15e+02 (8.65e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.27e+02 (1.98e+01) | 8.41e+02 (4.58e+01) + | 7.62e+02 (5.02e+01) + | 8.95e+02 (7.43e+01) + | 7.06e+02 (4.44e+00) - | 7.89e+02 (5.75e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.33e+03 (7.89e+01) | 1.23e+03 (7.13e+01) - | 1.33e+03 (1.00e+02) = | 1.22e+03 (6.93e+01) - | 1.13e+03 (5.75e+01) - | 1.36e+03 (7.84e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.58e+03 (1.32e+02) | 1.44e+03 (9.51e+01) - | 1.59e+03 (9.59e+01) = | 1.56e+03 (9.94e+01) = | 1.37e+03 (1.38e+02) - | 1.62e+03 (1.05e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 17 | 4 | 9 |
| ILSM-lin | 9 | 20 | 1 |
| ILSM-lin-noMem | 18 | 7 | 5 |
| ILSM-noMem | 6 | 13 | 11 |
| ILSM-noUpd | 11 | 17 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.333 |
| ILSM-noMem | 2.567 |
| ILSM-lin | 3.533 |
| GWO | 3.867 |
| ILSM-noUpd | 3.9 |
| ILSM-lin-noMem | 4.8 |

Friedman chi2 = 36.15, p = 8.854e-07; Iman-Davenport F = 9.209, p = 1.246e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.2333 | 0.483 | 0.6291 | 0.6291 | False |
| ILSM-lin | 1.2 | 2.484 | 0.01298 | 0.02597 | True |
| GWO | 1.533 | 3.174 | 0.001502 | 0.004726 | True |
| ILSM-noUpd | 1.567 | 3.243 | 0.001182 | 0.004726 | True |
| ILSM-lin-noMem | 2.467 | 5.106 | 3.282e-07 | 1.641e-06 | True |
