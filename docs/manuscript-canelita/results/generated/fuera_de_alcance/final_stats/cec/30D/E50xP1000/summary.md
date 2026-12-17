# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 6.95e+03 (1.77e+03) | 4.21e+03 (4.28e+03) = | 4.09e+03 (4.09e+03) = | 3.67e+03 (1.66e+03) = | 2.85e+03 (1.19e+03) - | 2.95e+03 (7.65e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.35e+03 (5.80e+02) | 7.86e+03 (3.55e+03) = | 8.29e+03 (8.99e+02) = | 8.15e+03 (3.31e+03) = | 8.08e+03 (3.14e+03) = | 8.20e+03 (2.72e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (3.12e-01) | 1.20e+03 (4.17e-01) = | 1.20e+03 (5.14e-01) = | 1.20e+03 (4.42e-01) = | 1.20e+03 (5.90e-01) = | 1.20e+03 (5.46e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.40e-01) | 1.30e+03 (9.13e-02) = | 1.30e+03 (1.28e-01) = | 1.30e+03 (1.25e-01) = | 1.30e+03 (1.01e-01) = | 1.30e+03 (1.35e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (9.86e-02) | 1.40e+03 (5.29e-01) = | 1.40e+03 (8.73e-02) = | 1.40e+03 (7.67e-02) = | 1.40e+03 (6.37e-02) = | 1.40e+03 (7.76e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.51e+03 (8.73e+00) | 1.52e+03 (2.40e+00) = | 1.52e+03 (1.09e+01) = | 1.51e+03 (4.06e+00) = | 1.51e+03 (7.94e+00) = | 1.51e+03 (7.61e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (5.36e-01) | 1.61e+03 (5.04e-01) - | 1.61e+03 (7.87e-01) = | 1.61e+03 (5.81e-01) = | 1.61e+03 (6.35e-01) - | 1.61e+03 (6.30e-01) - |
| CEC14_F17: Hybrid Function 1_30D | 1.59e+05 (1.83e+05) | 5.00e+05 (5.25e+05) + | 1.74e+05 (1.83e+05) = | 4.05e+05 (2.71e+05) + | 2.76e+05 (3.81e+05) = | 1.28e+05 (1.56e+05) = |
| CEC14_F18: Hybrid Function 2_30D | 6.74e+04 (2.36e+04) | 1.69e+05 (6.30e+04) + | 7.11e+04 (2.45e+04) = | 9.97e+04 (3.54e+04) + | 1.02e+05 (2.22e+04) + | 7.09e+04 (1.98e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (1.15e+02) | 2.21e+03 (5.50e+03) + | 1.93e+03 (1.43e+02) = | 1.95e+03 (2.09e+02) = | 1.94e+03 (1.59e+02) = | 1.92e+03 (9.34e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 1.16e+07 (5.61e+06) | 2.58e+07 (1.73e+07) + | 1.44e+07 (6.45e+06) = | 2.51e+07 (1.75e+07) + | 1.00e+07 (1.04e+07) = | 1.24e+07 (6.64e+06) = |
| CEC14_F20: Hybrid Function 4_30D | 6.47e+04 (5.54e+04) | 1.49e+05 (7.67e+04) + | 7.93e+04 (4.09e+04) = | 1.28e+05 (5.71e+04) + | 9.97e+04 (6.01e+04) = | 7.18e+04 (4.25e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 3.45e+04 (1.66e+04) | 2.28e+05 (4.49e+05) + | 4.54e+04 (1.92e+04) = | 1.01e+05 (1.70e+05) + | 5.14e+04 (3.19e+04) = | 3.72e+04 (1.49e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 3.18e+03 (6.10e+02) | 5.83e+03 (1.22e+03) + | 3.21e+03 (6.04e+02) = | 4.11e+03 (1.25e+03) + | 3.23e+03 (4.76e+02) = | 3.07e+03 (6.24e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.53e+03 (3.25e+00) | 2.53e+03 (2.79e+00) = | 2.54e+03 (8.86e+00) + | 2.54e+03 (3.92e+00) + | 2.53e+03 (4.03e+00) = | 2.53e+03 (8.55e+00) = |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (6.63e+00) | 2.61e+03 (4.03e+00) - | 2.64e+03 (5.89e+00) = | 2.64e+03 (7.11e+00) = | 2.64e+03 (5.15e+00) = | 2.64e+03 (4.72e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.72e+03 (1.03e+01) | 2.71e+03 (4.21e+00) - | 2.72e+03 (8.80e+00) = | 2.72e+03 (5.26e+00) - | 2.71e+03 (4.23e+00) - | 2.72e+03 (7.82e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (1.70e-01) | 2.70e+03 (9.60e-02) = | 2.70e+03 (9.73e-02) = | 2.70e+03 (1.07e-01) = | 2.70e+03 (9.89e-02) = | 2.70e+03 (8.49e-02) = |
| CEC14_F27: Composition Function 5_30D | 3.43e+03 (9.84e+01) | 3.28e+03 (8.68e+01) - | 3.49e+03 (1.13e+02) = | 3.31e+03 (1.45e+02) = | 3.26e+03 (6.55e+01) - | 3.49e+03 (1.41e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.72e+03 (8.25e+01) | 3.75e+03 (1.26e+02) = | 3.75e+03 (1.02e+02) = | 3.79e+03 (8.05e+01) = | 3.72e+03 (6.15e+01) = | 3.80e+03 (1.16e+02) + |
| CEC14_F29: Composition Function 7_30D | 7.62e+04 (1.33e+05) | 1.12e+06 (3.89e+06) + | 3.70e+05 (1.21e+06) + | 2.47e+06 (5.48e+06) + | 2.72e+05 (6.66e+05) = | 1.33e+05 (2.29e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 7.86e+04 (5.55e+04) | 2.53e+08 (2.43e+08) + | 2.22e+06 (3.48e+06) + | 3.76e+07 (5.07e+07) + | 5.40e+04 (7.75e+04) = | 7.04e+05 (2.30e+06) + |
| CEC14_F30: Composition Function 8_30D | 3.99e+06 (4.40e+06) | 2.65e+07 (4.11e+07) + | 8.73e+06 (1.64e+07) = | 4.11e+07 (3.99e+07) + | 1.90e+06 (3.07e+06) = | 3.62e+06 (1.05e+07) = |
| CEC14_F3: Rotated Discus Function_30D | 6.51e+03 (1.07e+04) | 1.05e+04 (3.88e+03) = | 6.50e+03 (8.18e+03) = | 1.01e+04 (1.01e+04) = | 5.57e+03 (7.64e+03) = | 7.60e+03 (1.13e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 5.44e+02 (4.62e+01) | 5.70e+02 (2.56e+01) + | 5.54e+02 (4.58e+01) = | 5.65e+02 (2.99e+01) + | 5.36e+02 (2.82e+01) = | 5.57e+02 (4.13e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (6.32e-02) | 5.21e+02 (4.18e-02) = | 5.21e+02 (5.47e-02) = | 5.21e+02 (6.45e-02) = | 5.21e+02 (8.46e-02) = | 5.21e+02 (6.38e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.18e+02 (2.74e+00) | 6.13e+02 (2.62e+00) - | 6.18e+02 (2.97e+00) = | 6.13e+02 (4.46e+00) - | 6.08e+02 (2.52e+00) - | 6.17e+02 (3.44e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (1.66e-01) | 7.04e+02 (2.07e+00) + | 7.01e+02 (1.89e-01) + | 7.01e+02 (3.11e-01) + | 7.00e+02 (1.45e-01) - | 7.01e+02 (3.41e-01) + |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.53e+02 (1.42e+01) | 8.57e+02 (5.53e+01) = | 8.58e+02 (2.55e+01) = | 8.49e+02 (1.45e+01) = | 8.36e+02 (9.38e+00) - | 8.55e+02 (2.52e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 9.82e+02 (2.89e+01) | 9.85e+02 (8.71e+01) = | 9.89e+02 (2.01e+01) = | 9.64e+02 (1.95e+01) = | 9.58e+02 (2.34e+01) = | 9.84e+02 (2.68e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 12 | 13 | 5 |
| ILSM-lin | 4 | 26 | 0 |
| ILSM-lin-noMem | 12 | 16 | 2 |
| ILSM-noMem | 1 | 22 | 7 |
| ILSM-noUpd | 3 | 25 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.233 |
| ILSMGWO | 2.867 |
| ILSM-noUpd | 3.433 |
| ILSM-lin | 3.867 |
| ILSM-lin-noMem | 4 |
| GWO | 4.6 |

Friedman chi2 = 30.9, p = 9.824e-06; Iman-Davenport F = 7.522, p = 2.634e-06; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.6333 | -1.311 | 0.1898 | 0.3796 | False |
| ILSM-noUpd | 0.5667 | 1.173 | 0.2408 | 0.3796 | False |
| ILSM-lin | 1 | 2.07 | 0.03843 | 0.1153 | False |
| ILSM-lin-noMem | 1.133 | 2.346 | 0.01896 | 0.07586 | False |
| GWO | 1.733 | 3.588 | 0.0003328 | 0.001664 | True |
