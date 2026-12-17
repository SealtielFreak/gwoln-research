# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_30D | 4.07e+03 (3.82e+03) | 3.08e+03 (1.23e+03) = | 3.08e+03 (1.67e+03) = | 2.99e+03 (8.05e+02) - | 2.13e+03 (6.06e+02) - | 3.01e+03 (7.21e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_30D | 8.55e+03 (4.10e+02) | 5.25e+03 (4.09e+03) - | 8.44e+03 (5.57e+02) = | 5.11e+03 (4.04e+03) - | 5.60e+03 (4.14e+03) - | 4.30e+03 (1.59e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_30D | 1.20e+03 (4.08e-01) | 1.20e+03 (4.57e-01) = | 1.20e+03 (2.34e-01) = | 1.20e+03 (5.67e-01) = | 1.20e+03 (4.42e-01) = | 1.20e+03 (3.84e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_30D | 1.30e+03 (1.07e-01) | 1.30e+03 (6.44e-02) = | 1.30e+03 (1.66e-01) = | 1.30e+03 (1.24e-01) = | 1.30e+03 (1.24e-01) = | 1.30e+03 (1.03e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_30D | 1.40e+03 (6.89e-02) | 1.40e+03 (5.21e-01) + | 1.40e+03 (6.91e-02) = | 1.40e+03 (3.58e-01) = | 1.40e+03 (3.46e-01) = | 1.40e+03 (1.01e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_30D | 1.51e+03 (6.94e+00) | 1.52e+03 (7.85e+00) = | 1.51e+03 (6.64e+00) = | 1.51e+03 (6.83e+00) = | 1.51e+03 (6.40e+00) = | 1.52e+03 (7.57e+00) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_30D | 1.61e+03 (5.98e-01) | 1.61e+03 (4.88e-01) = | 1.61e+03 (3.57e-01) = | 1.61e+03 (1.23e+00) = | 1.61e+03 (7.73e-01) = | 1.61e+03 (1.03e+00) = |
| CEC14_F17: Hybrid Function 1_30D | 7.10e+04 (4.88e+04) | 3.86e+05 (4.43e+05) + | 9.70e+04 (6.68e+04) = | 2.33e+05 (2.36e+05) + | 1.04e+05 (6.49e+04) = | 7.60e+04 (8.87e+04) = |
| CEC14_F18: Hybrid Function 2_30D | 6.83e+04 (2.06e+04) | 1.14e+05 (4.09e+04) + | 7.20e+04 (2.01e+04) = | 1.03e+05 (2.26e+04) + | 1.02e+05 (1.97e+04) + | 7.16e+04 (2.00e+04) = |
| CEC14_F19: Hybrid Function 3_30D | 1.93e+03 (5.60e+01) | 2.12e+03 (1.91e+03) + | 1.93e+03 (6.87e+01) = | 1.93e+03 (7.71e+01) = | 1.93e+03 (1.16e+02) = | 1.92e+03 (8.22e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_30D | 3.43e+06 (3.32e+06) | 2.81e+07 (1.43e+07) + | 5.72e+06 (4.40e+06) = | 1.63e+07 (9.22e+06) + | 2.36e+06 (2.29e+06) = | 5.76e+06 (5.20e+06) = |
| CEC14_F20: Hybrid Function 4_30D | 6.16e+04 (2.78e+04) | 1.29e+05 (4.80e+04) + | 7.70e+04 (4.13e+04) = | 1.01e+05 (3.33e+04) + | 8.51e+04 (4.44e+04) = | 6.75e+04 (2.97e+04) = |
| CEC14_F21: Hybrid Function 5_30D | 2.82e+04 (1.70e+04) | 2.85e+05 (7.47e+05) + | 3.76e+04 (1.71e+04) = | 4.88e+04 (2.25e+04) + | 3.09e+04 (1.94e+04) = | 3.24e+04 (2.09e+04) = |
| CEC14_F22: Hybrid Function 6_30D | 2.97e+03 (3.78e+02) | 5.14e+03 (1.35e+03) + | 3.15e+03 (8.48e+02) = | 3.52e+03 (6.36e+02) + | 3.08e+03 (4.89e+02) = | 2.98e+03 (4.61e+02) = |
| CEC14_F23: Composition Function 1_30D | 2.52e+03 (5.65e-07) | 2.52e+03 (2.29e+00) + | 2.52e+03 (1.36e-02) + | 2.54e+03 (8.14e+00) + | 2.52e+03 (1.46e-04) = | 2.52e+03 (7.19e-02) + |
| CEC14_F24: Composition Function 2_30D | 2.64e+03 (3.95e+00) | 2.60e+03 (4.38e-02) - | 2.64e+03 (5.76e+00) = | 2.64e+03 (7.94e+00) = | 2.64e+03 (7.06e+00) = | 2.65e+03 (7.06e+00) = |
| CEC14_F25: Composition Function 3_30D | 2.72e+03 (7.99e+00) | 2.71e+03 (5.79e+00) - | 2.72e+03 (7.42e+00) = | 2.72e+03 (4.73e+00) = | 2.71e+03 (4.99e+00) - | 2.72e+03 (7.66e+00) = |
| CEC14_F26: Composition Function 4_30D | 2.70e+03 (1.86e-01) | 2.70e+03 (1.13e-01) = | 2.70e+03 (1.41e-01) = | 2.70e+03 (2.46e-01) = | 2.70e+03 (1.36e-01) = | 2.70e+03 (1.73e-01) = |
| CEC14_F27: Composition Function 5_30D | 3.50e+03 (1.02e+02) | 3.28e+03 (8.11e+01) - | 3.53e+03 (1.38e+02) = | 3.36e+03 (1.06e+02) - | 3.29e+03 (9.23e+01) - | 3.55e+03 (1.35e+02) = |
| CEC14_F28: Composition Function 6_30D | 3.74e+03 (9.63e+01) | 3.74e+03 (1.43e+02) = | 3.77e+03 (1.28e+02) = | 3.79e+03 (1.86e+02) = | 3.76e+03 (1.33e+02) = | 3.80e+03 (2.16e+02) = |
| CEC14_F29: Composition Function 7_30D | 1.38e+04 (8.69e+03) | 8.85e+05 (3.92e+06) + | 1.76e+04 (1.46e+04) = | 1.65e+06 (5.21e+06) + | 1.20e+04 (1.61e+04) = | 1.66e+04 (2.07e+04) = |
| CEC14_F2: Rotated Bent Cigar Function_30D | 3.45e+02 (8.70e+02) | 2.32e+08 (2.44e+08) + | 7.35e+03 (1.18e+04) + | 3.06e+06 (5.04e+06) + | 2.08e+02 (1.49e+01) - | 7.34e+03 (1.04e+04) + |
| CEC14_F30: Composition Function 8_30D | 2.47e+05 (4.37e+05) | 2.14e+07 (3.09e+07) + | 1.14e+06 (2.22e+06) + | 1.45e+07 (1.47e+07) + | 3.67e+05 (1.09e+06) = | 3.00e+05 (9.34e+05) = |
| CEC14_F3: Rotated Discus Function_30D | 1.35e+03 (4.16e+03) | 7.80e+03 (3.91e+03) + | 1.92e+03 (4.34e+03) = | 6.74e+03 (6.86e+03) + | 1.06e+03 (2.77e+03) = | 1.20e+03 (1.43e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_30D | 5.32e+02 (5.77e+01) | 5.63e+02 (3.42e+01) + | 5.22e+02 (5.19e+01) = | 5.60e+02 (5.14e+01) + | 5.32e+02 (6.50e+01) = | 5.43e+02 (3.75e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_30D | 5.21e+02 (5.93e-02) | 5.21e+02 (4.41e-02) = | 5.21e+02 (8.06e-02) = | 5.21e+02 (5.84e-02) = | 5.21e+02 (4.09e-02) = | 5.21e+02 (7.54e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_30D | 6.20e+02 (3.49e+00) | 6.11e+02 (2.41e+00) - | 6.18e+02 (3.56e+00) = | 6.12e+02 (4.56e+00) - | 6.09e+02 (3.02e+00) - | 6.20e+02 (4.62e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_30D | 7.00e+02 (2.76e-02) | 7.03e+02 (2.82e+00) + | 7.00e+02 (3.47e-02) = | 7.01e+02 (2.51e-01) + | 7.00e+02 (1.66e-02) = | 7.00e+02 (5.63e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_30D | 8.62e+02 (2.14e+01) | 8.63e+02 (2.56e+01) = | 8.65e+02 (2.71e+01) = | 8.48e+02 (1.14e+01) = | 8.42e+02 (1.95e+01) - | 8.73e+02 (2.66e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_30D | 9.99e+02 (3.01e+01) | 9.80e+02 (3.75e+01) = | 9.95e+02 (3.50e+01) = | 9.66e+02 (1.93e+01) - | 9.57e+02 (1.43e+01) - | 1.00e+03 (3.78e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 10 | 5 |
| ILSM-lin | 3 | 27 | 0 |
| ILSM-lin-noMem | 13 | 12 | 5 |
| ILSM-noMem | 1 | 21 | 8 |
| ILSM-noUpd | 3 | 25 | 2 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.4 |
| ILSMGWO | 2.9 |
| ILSM-lin | 3.533 |
| ILSM-noUpd | 3.633 |
| ILSM-lin-noMem | 4.1 |
| GWO | 4.433 |

Friedman chi2 = 24.17, p = 0.0002012; Iman-Davenport F = 5.571, p = 0.0001003; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5 | -1.035 | 0.3006 | 0.3869 | False |
| ILSM-lin | 0.6333 | 1.311 | 0.1898 | 0.3869 | False |
| ILSM-noUpd | 0.7333 | 1.518 | 0.129 | 0.3869 | False |
| ILSM-lin-noMem | 1.2 | 2.484 | 0.01298 | 0.05193 | False |
| GWO | 1.533 | 3.174 | 0.001502 | 0.00751 | True |
