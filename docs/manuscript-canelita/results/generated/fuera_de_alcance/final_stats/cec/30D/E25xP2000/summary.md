# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 7.10e+03 (1.06e+03) | 5.12e+03 (3.71e+03) = | 4.82e+03 (4.28e+03) = | 4.81e+03 (3.25e+03) = | 3.77e+03 (1.34e+03) - | 4.86e+03 (4.06e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.45e+03 (4.45e+02) | 8.10e+03 (7.60e+02) = | 8.00e+03 (1.07e+03) = | 8.18e+03 (1.23e+03) = | 8.36e+03 (1.09e+03) = | 8.12e+03 (2.33e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (5.56e-01) | 1.20e+03 (4.97e-01) = | 1.20e+03 (3.51e-01) = | 1.20e+03 (6.53e-01) = | 1.20e+03 (4.76e-01) = | 1.20e+03 (3.75e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.10e-01) | 1.30e+03 (9.65e-02) = | 1.30e+03 (1.18e-01) = | 1.30e+03 (1.60e-01) = | 1.30e+03 (1.42e-01) = | 1.30e+03 (1.15e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (8.28e-02) | 1.40e+03 (4.92e-01) = | 1.40e+03 (1.02e-01) = | 1.40e+03 (1.19e-01) = | 1.40e+03 (8.53e-02) = | 1.40e+03 (9.62e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.52e+03 (8.36e+00) | 1.52e+03 (3.63e+00) = | 1.52e+03 (1.26e+01) = | 1.51e+03 (9.16e+00) = | 1.51e+03 (7.02e+00) - | 1.52e+03 (1.02e+01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (6.02e-01) | 1.61e+03 (5.68e-01) - | 1.61e+03 (6.83e-01) = | 1.61e+03 (7.68e-01) - | 1.61e+03 (4.08e-01) = | 1.61e+03 (9.10e-01) = |
| CEC14_F17: Hybrid Function 1_30D | 2.05e+05 (1.58e+05) | 5.60e+05 (6.05e+05) + | 2.38e+05 (1.31e+05) = | 4.43e+05 (3.24e+05) + | 2.89e+05 (2.77e+05) = | 1.99e+05 (9.74e+04) = |
| CEC14_F18: Hybrid Function 2_30D | 6.49e+04 (2.55e+04) | 2.37e+05 (7.45e+04) + | 6.43e+04 (2.58e+04) = | 8.73e+04 (2.52e+04) + | 1.01e+05 (3.17e+04) + | 6.82e+04 (2.23e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (9.19e+01) | 3.10e+03 (1.18e+04) + | 1.93e+03 (1.37e+02) = | 2.02e+03 (3.53e+02) = | 1.96e+03 (2.30e+02) = | 1.93e+03 (1.45e+02) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 2.19e+07 (1.34e+07) | 3.00e+07 (2.08e+07) = | 2.60e+07 (1.22e+07) = | 3.16e+07 (1.67e+07) = | 1.89e+07 (1.16e+07) = | 2.20e+07 (1.11e+07) = |
| CEC14_F20: Hybrid Function 4_30D | 1.01e+05 (5.01e+04) | 1.36e+05 (4.60e+04) = | 9.99e+04 (4.50e+04) = | 1.25e+05 (5.81e+04) = | 1.22e+05 (5.82e+04) = | 9.13e+04 (4.07e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 7.21e+04 (7.06e+04) | 3.73e+05 (6.36e+05) + | 7.90e+04 (8.96e+04) = | 2.45e+05 (2.29e+05) + | 1.67e+05 (1.89e+05) = | 6.48e+04 (8.04e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 3.35e+03 (5.10e+02) | 6.25e+03 (1.32e+03) + | 3.59e+03 (6.02e+02) = | 5.06e+03 (1.33e+03) + | 4.18e+03 (9.54e+02) + | 3.44e+03 (4.37e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.54e+03 (9.20e+00) | 2.54e+03 (1.06e+01) = | 2.54e+03 (2.06e+00) + | 2.54e+03 (3.45e+00) + | 2.54e+03 (1.84e+00) = | 2.54e+03 (2.16e+00) = |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (6.38e+00) | 2.63e+03 (3.05e+00) - | 2.65e+03 (6.09e+00) = | 2.65e+03 (4.50e+00) + | 2.64e+03 (1.17e+01) = | 2.65e+03 (5.85e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.72e+03 (4.32e+00) | 2.71e+03 (4.21e+00) - | 2.72e+03 (6.46e+00) = | 2.72e+03 (5.80e+00) = | 2.71e+03 (5.11e+00) - | 2.72e+03 (6.51e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (1.28e-01) | 2.70e+03 (1.22e-01) = | 2.70e+03 (1.74e-01) = | 2.70e+03 (1.61e-01) = | 2.70e+03 (1.11e-01) = | 2.70e+03 (1.51e-01) = |
| CEC14_F27: Composition Function 5_30D | 3.43e+03 (1.61e+02) | 3.34e+03 (1.29e+02) = | 3.42e+03 (1.28e+02) = | 3.40e+03 (7.78e+01) = | 3.28e+03 (1.31e+02) - | 3.41e+03 (1.37e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.74e+03 (5.54e+01) | 3.84e+03 (1.20e+02) + | 3.76e+03 (7.28e+01) = | 3.81e+03 (1.35e+02) + | 3.72e+03 (7.20e+01) = | 3.74e+03 (9.27e+01) = |
| CEC14_F29: Composition Function 7_30D | 4.11e+05 (1.19e+06) | 8.51e+05 (4.25e+06) = | 1.12e+06 (5.25e+06) = | 6.57e+06 (1.05e+07) + | 1.19e+06 (3.37e+06) = | 7.26e+05 (1.87e+06) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 1.58e+07 (1.04e+07) | 2.28e+08 (3.26e+08) + | 9.10e+07 (7.76e+07) + | 2.03e+08 (1.17e+08) + | 8.87e+06 (1.31e+07) = | 2.98e+07 (3.36e+07) + |
| CEC14_F30: Composition Function 8_30D | 8.90e+06 (1.43e+07) | 5.24e+07 (6.49e+07) + | 2.45e+07 (3.91e+07) = | 4.98e+07 (4.02e+07) + | 1.18e+07 (2.49e+07) = | 1.39e+07 (2.24e+07) = |
| CEC14_F3: Rotated Discus Function_30D | 1.02e+04 (9.75e+03) | 1.53e+04 (9.09e+03) = | 1.24e+04 (1.00e+04) = | 1.58e+04 (5.82e+03) = | 9.64e+03 (4.24e+03) = | 1.16e+04 (1.10e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 5.79e+02 (5.23e+01) | 5.73e+02 (3.17e+01) = | 5.88e+02 (6.22e+01) = | 5.86e+02 (5.11e+01) = | 5.57e+02 (3.23e+01) = | 5.74e+02 (4.94e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (7.34e-02) | 5.21e+02 (3.39e-02) = | 5.21e+02 (5.92e-02) = | 5.21e+02 (7.50e-02) = | 5.21e+02 (7.42e-02) = | 5.21e+02 (7.43e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.17e+02 (3.40e+00) | 6.12e+02 (2.38e+00) - | 6.18e+02 (4.25e+00) = | 6.14e+02 (3.97e+00) = | 6.11e+02 (3.30e+00) - | 6.17e+02 (2.91e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.01e+02 (1.77e-01) | 7.04e+02 (1.83e+00) + | 7.02e+02 (1.12e+00) + | 7.03e+02 (2.26e+00) + | 7.01e+02 (1.50e-01) = | 7.01e+02 (4.53e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.60e+02 (2.10e+01) | 8.74e+02 (6.76e+01) = | 8.61e+02 (1.29e+01) = | 8.65e+02 (1.39e+01) = | 8.50e+02 (2.00e+01) = | 8.62e+02 (2.18e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 9.92e+02 (2.86e+01) | 9.88e+02 (4.30e+01) = | 9.95e+02 (2.36e+01) = | 9.80e+02 (3.24e+01) = | 1.01e+03 (9.25e+01) = | 9.92e+02 (3.58e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 17 | 4 |
| ILSM-lin | 3 | 27 | 0 |
| ILSM-lin-noMem | 11 | 18 | 1 |
| ILSM-noMem | 2 | 23 | 5 |
| ILSM-noUpd | 1 | 29 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.567 |
| ILSMGWO | 3.133 |
| ILSM-noUpd | 3.167 |
| ILSM-lin | 3.867 |
| GWO | 4.033 |
| ILSM-lin-noMem | 4.233 |

Friedman chi2 = 17.77, p = 0.003247; Iman-Davenport F = 3.898, p = 0.00241; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5667 | -1.173 | 0.2408 | 0.4815 | False |
| ILSM-noUpd | 0.03333 | 0.06901 | 0.945 | 0.945 | False |
| ILSM-lin | 0.7333 | 1.518 | 0.129 | 0.3869 | False |
| GWO | 0.9 | 1.863 | 0.06244 | 0.2497 | False |
| ILSM-lin-noMem | 1.1 | 2.277 | 0.02277 | 0.1139 | False |
