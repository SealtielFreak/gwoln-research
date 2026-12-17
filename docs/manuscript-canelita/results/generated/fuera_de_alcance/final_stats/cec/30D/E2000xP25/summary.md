# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 3.71e+03 (1.22e+03) | 3.12e+03 (8.92e+02) = | 3.91e+03 (8.27e+02) = | 3.47e+03 (6.13e+02) = | 3.47e+03 (6.62e+02) = | 3.71e+03 (4.78e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 7.58e+03 (3.92e+03) | 4.23e+03 (1.01e+03) = | 7.19e+03 (3.33e+03) = | 4.95e+03 (6.67e+02) = | 4.00e+03 (1.14e+03) - | 4.72e+03 (7.93e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (6.65e-01) | 1.20e+03 (3.86e-01) = | 1.20e+03 (5.08e-01) = | 1.20e+03 (5.18e-01) = | 1.20e+03 (4.54e-01) = | 1.20e+03 (4.35e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.98e-01) | 1.30e+03 (1.09e-01) = | 1.30e+03 (2.08e-01) = | 1.30e+03 (1.57e-01) = | 1.30e+03 (2.10e-01) = | 1.30e+03 (1.17e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (1.07e-01) | 1.40e+03 (5.79e-01) = | 1.40e+03 (1.41e-01) = | 1.40e+03 (5.27e-01) = | 1.40e+03 (2.96e-01) = | 1.40e+03 (1.05e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.54e+03 (4.59e+01) | 1.52e+03 (2.35e+01) = | 1.53e+03 (2.23e+01) = | 1.74e+03 (9.81e+02) + | 1.57e+03 (1.60e+02) = | 1.62e+03 (1.72e+02) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (8.72e-01) | 1.61e+03 (5.17e-01) = | 1.61e+03 (6.54e-01) = | 1.61e+03 (9.71e-01) = | 1.61e+03 (7.25e-01) = | 1.61e+03 (8.08e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 4.93e+04 (3.21e+04) | 7.28e+05 (6.38e+05) + | 9.19e+04 (1.16e+05) = | 5.12e+05 (8.68e+05) + | 2.01e+05 (2.68e+05) + | 1.37e+05 (1.68e+05) + |
| CEC14_F18: Hybrid Function 2_30D | 8.20e+04 (3.29e+04) | 9.50e+04 (2.99e+04) = | 8.62e+04 (3.60e+04) = | 9.99e+04 (3.45e+04) = | 9.50e+04 (3.44e+04) = | 8.35e+04 (3.67e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (6.64e+00) | 2.04e+03 (4.86e+02) + | 1.93e+03 (9.21e+00) = | 2.19e+03 (1.82e+03) + | 1.95e+03 (2.51e+02) = | 1.93e+03 (1.36e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 7.70e+05 (7.59e+05) | 3.22e+07 (2.60e+07) + | 1.76e+06 (8.28e+05) + | 7.21e+07 (3.87e+07) + | 2.44e+07 (2.39e+07) + | 5.01e+06 (3.70e+06) + |
| CEC14_F20: Hybrid Function 4_30D | 4.84e+04 (2.78e+04) | 1.30e+05 (6.38e+04) + | 5.05e+04 (2.90e+04) = | 1.27e+05 (4.73e+04) + | 1.04e+05 (5.47e+04) + | 7.35e+04 (3.16e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 2.08e+04 (1.47e+04) | 3.42e+05 (5.54e+05) + | 2.87e+04 (1.59e+04) = | 1.50e+05 (1.58e+05) + | 5.86e+04 (5.00e+04) + | 3.18e+04 (1.63e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 3.20e+03 (6.10e+02) | 4.44e+03 (1.25e+03) + | 3.20e+03 (4.46e+02) = | 4.04e+03 (1.27e+03) + | 3.71e+03 (8.20e+02) = | 3.64e+03 (8.22e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (7.91e-11) | 2.53e+03 (9.95e+00) + | 2.52e+03 (3.14e-11) = | 2.55e+03 (9.02e+00) + | 2.54e+03 (6.13e+00) + | 2.52e+03 (5.58e-01) + |
| CEC14_F24: Composition Function 2_30D | 2.65e+03 (7.14e+00) | 2.60e+03 (1.62e-02) - | 2.65e+03 (8.39e+00) = | 2.66e+03 (1.20e+01) + | 2.65e+03 (7.56e+00) = | 2.65e+03 (1.06e+01) = |
| CEC14_F25: Composition Function 3_30D | 2.73e+03 (1.46e+01) | 2.72e+03 (2.44e+00) - | 2.72e+03 (1.28e+01) = | 2.73e+03 (7.98e+00) = | 2.72e+03 (9.80e+00) = | 2.73e+03 (1.11e+01) = |
| CEC14_F26: Composition Function 4_30D | 2.80e+03 (9.95e+01) | 2.80e+03 (9.97e+01) = | 2.80e+03 (9.96e+01) = | 2.80e+03 (1.03e+02) = | 2.75e+03 (1.01e+02) = | 2.80e+03 (9.95e+01) = |
| CEC14_F27: Composition Function 5_30D | 3.69e+03 (9.68e+01) | 3.33e+03 (7.60e+01) - | 3.67e+03 (1.04e+02) = | 3.54e+03 (1.35e+02) - | 3.60e+03 (1.24e+02) - | 3.78e+03 (1.16e+02) + |
| CEC14_F28: Composition Function 6_30D | 3.87e+03 (3.34e+02) | 3.84e+03 (1.92e+02) = | 3.80e+03 (3.81e+02) = | 4.24e+03 (6.14e+02) + | 4.34e+03 (3.73e+02) + | 4.13e+03 (7.97e+02) + |
| CEC14_F29: Composition Function 7_30D | 1.11e+04 (6.31e+03) | 2.04e+06 (1.02e+07) + | 1.29e+04 (9.00e+03) = | 1.99e+07 (3.71e+07) + | 3.93e+06 (1.14e+07) + | 2.20e+04 (4.18e+04) + |
| CEC14_F2: Rotated Bent Cigar Function_30D | 6.32e+02 (1.05e+03) | 5.92e+08 (1.16e+09) + | 6.13e+03 (7.76e+03) + | 4.67e+08 (7.07e+08) + | 2.65e+07 (4.64e+07) + | 6.12e+03 (1.92e+04) + |
| CEC14_F30: Composition Function 8_30D | 3.92e+04 (8.76e+04) | 2.90e+07 (3.42e+07) + | 8.95e+04 (2.14e+05) = | 5.25e+07 (8.55e+07) + | 1.08e+07 (2.44e+07) + | 2.87e+05 (5.03e+05) + |
| CEC14_F3: Rotated Discus Function_30D | 2.33e+03 (3.72e+03) | 1.74e+04 (6.49e+03) + | 4.30e+03 (4.31e+03) = | 3.38e+04 (3.31e+04) + | 1.09e+04 (1.93e+04) + | 3.34e+03 (5.25e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 4.80e+02 (6.01e+01) | 5.81e+02 (6.33e+01) + | 4.85e+02 (6.19e+01) = | 6.97e+02 (1.14e+02) + | 6.34e+02 (9.56e+01) + | 5.43e+02 (5.21e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (8.92e-02) | 5.21e+02 (6.62e-02) + | 5.21e+02 (8.05e-02) = | 5.21e+02 (8.15e-02) = | 5.21e+02 (7.08e-02) = | 5.21e+02 (8.33e-02) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.25e+02 (3.28e+00) | 6.12e+02 (5.72e+00) - | 6.25e+02 (3.96e+00) = | 6.19e+02 (4.27e+00) - | 6.21e+02 (3.58e+00) - | 6.28e+02 (3.88e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (1.09e-01) | 7.06e+02 (7.29e+00) + | 7.00e+02 (7.62e-02) = | 7.04e+02 (6.36e+00) + | 7.01e+02 (2.54e+00) + | 7.00e+02 (8.34e-01) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.99e+02 (3.28e+01) | 8.68e+02 (2.43e+01) - | 8.98e+02 (3.06e+01) = | 8.78e+02 (2.30e+01) - | 8.78e+02 (3.00e+01) = | 9.07e+02 (2.68e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 1.04e+03 (6.14e+01) | 9.85e+02 (3.06e+01) - | 1.05e+03 (5.22e+01) = | 1.01e+03 (3.96e+01) = | 9.96e+02 (3.71e+01) - | 1.03e+03 (4.85e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 10 | 6 |
| ILSM-lin | 2 | 28 | 0 |
| ILSM-lin-noMem | 16 | 11 | 3 |
| ILSM-noMem | 12 | 14 | 4 |
| ILSM-noUpd | 12 | 18 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.5 |
| ILSM-lin | 3 |
| GWO | 3.367 |
| ILSM-noMem | 3.5 |
| ILSM-noUpd | 3.767 |
| ILSM-lin-noMem | 4.867 |

Friedman chi2 = 27.49, p = 4.587e-05; Iman-Davenport F = 6.506, p = 1.731e-05; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.5 | 1.035 | 0.3006 | 0.3006 | False |
| GWO | 0.8667 | 1.794 | 0.07279 | 0.1456 | False |
| ILSM-noMem | 1 | 2.07 | 0.03843 | 0.1153 | False |
| ILSM-noUpd | 1.267 | 2.622 | 0.008735 | 0.03494 | True |
| ILSM-lin-noMem | 2.367 | 4.899 | 9.61e-07 | 4.805e-06 | True |
