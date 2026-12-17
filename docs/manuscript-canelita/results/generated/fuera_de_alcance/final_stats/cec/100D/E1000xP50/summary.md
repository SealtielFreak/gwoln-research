# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.25e+04 (1.60e+03) | 1.48e+04 (1.79e+03) + | 1.39e+04 (1.75e+03) = | 1.57e+04 (1.96e+03) + | 1.23e+04 (1.50e+03) = | 1.40e+04 (1.60e+03) + |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.30e+04 (8.35e+02) | 1.70e+04 (1.65e+04) - | 3.04e+04 (1.15e+04) - | 2.40e+04 (5.71e+03) - | 3.12e+04 (1.02e+04) - | 1.94e+04 (1.52e+04) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (3.71e-01) | 1.20e+03 (4.02e-01) = | 1.20e+03 (3.07e-01) = | 1.20e+03 (3.20e-01) = | 1.20e+03 (3.39e-01) = | 1.20e+03 (4.05e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.28e-01) | 1.30e+03 (1.91e-01) + | 1.30e+03 (9.53e-02) = | 1.30e+03 (2.27e+00) + | 1.30e+03 (9.22e-02) = | 1.30e+03 (1.10e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (6.28e-02) | 1.46e+03 (2.95e+01) + | 1.40e+03 (8.86e-02) = | 1.48e+03 (4.50e+01) + | 1.40e+03 (2.67e+01) + | 1.42e+03 (3.28e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 2.83e+03 (1.47e+03) | 7.35e+03 (6.19e+03) + | 2.65e+03 (9.24e+02) = | 1.17e+05 (1.96e+05) + | 8.59e+03 (8.92e+03) + | 1.22e+04 (8.88e+03) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (7.37e-01) | 1.65e+03 (6.48e-01) = | 1.65e+03 (1.07e+00) = | 1.65e+03 (8.12e-01) = | 1.65e+03 (7.38e-01) = | 1.65e+03 (5.97e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 2.11e+06 (1.14e+06) | 1.59e+07 (7.08e+06) + | 3.21e+06 (1.95e+06) + | 3.58e+07 (2.00e+07) + | 5.35e+06 (2.86e+06) + | 5.29e+06 (4.89e+06) + |
| CEC14_F18: Hybrid Function 2_100D | 2.81e+05 (4.60e+04) | 1.54e+06 (1.38e+06) + | 2.74e+05 (5.17e+04) = | 6.04e+05 (6.01e+05) + | 4.14e+05 (6.33e+04) + | 2.85e+05 (4.16e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.12e+03 (8.69e+01) | 6.25e+04 (1.98e+05) + | 2.13e+03 (1.84e+02) = | 1.52e+04 (6.61e+04) + | 2.18e+03 (7.25e+02) = | 2.22e+03 (5.81e+02) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 5.02e+07 (2.44e+07) | 3.18e+08 (1.72e+08) + | 7.67e+07 (3.14e+07) + | 4.28e+08 (1.61e+08) + | 1.63e+08 (1.01e+08) + | 1.30e+08 (5.67e+07) + |
| CEC14_F20: Hybrid Function 4_100D | 3.00e+05 (6.14e+04) | 3.98e+05 (5.11e+05) + | 3.34e+05 (5.99e+04) = | 8.10e+06 (5.76e+07) + | 4.69e+05 (9.41e+04) + | 3.45e+05 (8.79e+04) + |
| CEC14_F21: Hybrid Function 5_100D | 5.77e+06 (4.50e+06) | 2.37e+07 (1.54e+07) + | 8.65e+06 (3.80e+06) = | 5.23e+07 (5.01e+07) + | 9.79e+06 (7.64e+06) + | 1.16e+07 (4.71e+06) + |
| CEC14_F22: Hybrid Function 6_100D | 7.53e+03 (1.30e+03) | 1.05e+04 (1.22e+03) + | 8.58e+03 (1.67e+03) = | 1.09e+04 (2.00e+03) + | 8.17e+03 (1.88e+03) = | 9.53e+03 (1.59e+03) + |
| CEC14_F23: Composition Function 1_100D | 2.51e+03 (7.65e+00) | 2.50e+03 (9.09e-13) - | 2.52e+03 (9.36e+00) = | 2.60e+03 (3.54e+01) + | 2.54e+03 (7.81e+00) + | 2.53e+03 (1.25e+01) + |
| CEC14_F24: Composition Function 2_100D | 2.88e+03 (2.05e+01) | 2.60e+03 (6.87e-02) - | 2.91e+03 (5.13e+01) + | 3.03e+03 (2.69e+01) + | 2.92e+03 (3.27e+01) + | 2.96e+03 (3.80e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (3.30e+01) | 2.78e+03 (9.12e+01) - | 2.83e+03 (2.42e+01) = | 2.85e+03 (3.44e+01) = | 2.82e+03 (2.99e+01) = | 2.84e+03 (3.53e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (1.09e+00) | 2.80e+03 (1.16e+00) - | 2.80e+03 (1.53e+00) + | 2.83e+03 (1.17e+01) + | 2.81e+03 (5.42e+00) + | 2.81e+03 (2.54e+00) + |
| CEC14_F27: Composition Function 5_100D | 6.17e+03 (1.87e+02) | 4.96e+03 (2.33e+02) - | 6.16e+03 (3.24e+02) = | 5.51e+03 (1.79e+02) - | 5.42e+03 (1.88e+02) - | 6.24e+03 (2.22e+02) + |
| CEC14_F28: Composition Function 6_100D | 8.79e+03 (1.47e+03) | 9.11e+03 (1.64e+03) = | 9.27e+03 (2.48e+03) = | 9.64e+03 (1.01e+03) + | 8.44e+03 (1.24e+03) = | 1.04e+04 (1.46e+03) + |
| CEC14_F29: Composition Function 7_100D | 8.00e+06 (1.46e+07) | 7.24e+08 (5.43e+08) + | 3.32e+07 (5.35e+07) + | 1.64e+09 (6.00e+08) + | 4.43e+08 (4.61e+08) + | 1.81e+08 (1.42e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 7.10e+08 (3.23e+09) | 2.32e+10 (6.83e+09) + | 2.04e+09 (4.36e+09) = | 3.16e+10 (1.73e+10) + | 5.82e+09 (6.37e+09) + | 1.14e+10 (7.92e+09) + |
| CEC14_F30: Composition Function 8_100D | 2.32e+07 (1.44e+07) | 2.71e+09 (2.52e+09) + | 6.94e+07 (4.91e+07) + | 2.72e+09 (2.04e+09) + | 2.84e+08 (3.29e+08) + | 1.42e+08 (8.50e+07) + |
| CEC14_F3: Rotated Discus Function_100D | 4.24e+04 (1.92e+04) | 1.25e+05 (2.35e+04) + | 5.62e+04 (2.75e+04) = | 3.25e+05 (8.66e+04) + | 1.20e+05 (6.70e+04) + | 8.61e+04 (3.49e+04) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 9.30e+02 (1.14e+02) | 2.25e+03 (6.98e+02) + | 1.13e+03 (2.38e+02) + | 5.22e+03 (1.96e+03) + | 1.70e+03 (4.50e+02) + | 1.57e+03 (4.74e+02) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (4.17e-02) | 5.21e+02 (4.63e-02) = | 5.21e+02 (4.08e-02) = | 5.21e+02 (4.14e-02) = | 5.21e+02 (3.53e-02) = | 5.21e+02 (2.08e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.24e+02 (7.93e+00) | 6.81e+02 (8.93e+00) - | 7.23e+02 (8.09e+00) = | 6.96e+02 (9.96e+00) - | 6.92e+02 (1.05e+01) - | 7.25e+02 (1.09e+01) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.04e+02 (1.43e+01) | 9.08e+02 (6.48e+01) + | 7.20e+02 (4.50e+01) + | 1.02e+03 (1.28e+02) + | 7.57e+02 (6.30e+01) + | 8.03e+02 (4.62e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.39e+03 (6.80e+01) | 1.27e+03 (5.45e+01) - | 1.40e+03 (9.07e+01) = | 1.38e+03 (6.65e+01) = | 1.25e+03 (6.33e+01) - | 1.43e+03 (6.53e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.65e+03 (1.34e+02) | 1.43e+03 (8.09e+01) - | 1.65e+03 (1.13e+02) = | 1.68e+03 (8.94e+01) = | 1.43e+03 (1.18e+02) - | 1.70e+03 (1.27e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 17 | 4 | 9 |
| ILSM-lin | 8 | 21 | 1 |
| ILSM-lin-noMem | 21 | 6 | 3 |
| ILSM-noMem | 16 | 9 | 5 |
| ILSM-noUpd | 20 | 9 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.2 |
| ILSM-lin | 2.567 |
| ILSM-noMem | 3.3 |
| GWO | 3.567 |
| ILSM-noUpd | 4.2 |
| ILSM-lin-noMem | 5.167 |

Friedman chi2 = 50.34, p = 1.179e-09; Iman-Davenport F = 14.65, p = 1.287e-11; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.3667 | 0.7591 | 0.4478 | 0.4478 | False |
| ILSM-noMem | 1.1 | 2.277 | 0.02277 | 0.04555 | True |
| GWO | 1.367 | 2.829 | 0.004665 | 0.014 | True |
| ILSM-noUpd | 2 | 4.14 | 3.467e-05 | 0.0001387 | True |
| ILSM-lin-noMem | 2.967 | 6.142 | 8.17e-10 | 4.085e-09 | True |
