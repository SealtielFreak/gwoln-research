# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 1.61e+03 (4.16e+02) | 2.16e+03 (5.92e+02) + | 1.68e+03 (4.27e+02) = | 1.77e+03 (5.90e+02) = | 1.65e+03 (3.41e+02) = | 1.91e+03 (4.22e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.27e+03 (6.55e+02) | 2.21e+03 (6.21e+02) = | 2.15e+03 (6.42e+02) = | 2.26e+03 (4.23e+02) = | 2.08e+03 (4.49e+02) = | 2.40e+03 (4.48e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (6.55e-01) | 1.20e+03 (3.34e-01) = | 1.20e+03 (4.64e-01) = | 1.20e+03 (7.62e-01) = | 1.20e+03 (6.78e-01) = | 1.20e+03 (4.65e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.60e-01) | 1.30e+03 (7.69e-02) - | 1.30e+03 (1.36e-01) = | 1.30e+03 (1.23e-01) = | 1.30e+03 (8.50e-02) = | 1.30e+03 (1.99e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (4.90e-02) | 1.40e+03 (3.27e-01) + | 1.40e+03 (1.07e-01) = | 1.40e+03 (3.61e-01) = | 1.40e+03 (3.18e-01) = | 1.40e+03 (9.43e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.51e+03 (4.19e+00) | 1.50e+03 (6.12e+00) = | 1.51e+03 (2.45e+00) = | 1.50e+03 (1.43e+00) - | 1.50e+03 (8.54e-01) - | 1.51e+03 (6.68e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (9.27e-01) | 1.61e+03 (6.91e-01) + | 1.61e+03 (1.22e+00) = | 1.61e+03 (9.83e-01) = | 1.61e+03 (7.36e-01) = | 1.61e+03 (1.01e+00) = |
| CEC14_F17: Hybrid Function 1_20D | 4.62e+04 (3.85e+04) | 7.47e+04 (5.07e+04) + | 5.25e+04 (5.10e+04) = | 6.11e+04 (4.23e+04) = | 5.41e+04 (5.28e+04) = | 4.79e+04 (4.32e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.07e+04 (1.91e+04) | 8.32e+04 (2.51e+04) + | 4.90e+04 (2.37e+04) = | 6.79e+04 (3.62e+04) + | 6.17e+04 (2.65e+04) + | 4.37e+04 (2.19e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (3.01e+00) | 1.92e+03 (1.52e+01) + | 1.91e+03 (3.68e+00) = | 1.91e+03 (4.29e+00) = | 1.91e+03 (3.90e+00) = | 1.91e+03 (2.28e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 6.61e+04 (9.29e+04) | 5.63e+06 (4.21e+06) + | 1.46e+05 (1.24e+05) = | 3.51e+05 (3.75e+05) + | 4.53e+04 (9.51e+04) = | 4.62e+04 (8.70e+04) = |
| CEC14_F20: Hybrid Function 4_20D | 6.70e+03 (4.15e+03) | 1.13e+05 (4.66e+04) + | 1.12e+04 (9.47e+03) = | 4.32e+04 (2.77e+04) + | 1.80e+04 (1.26e+04) + | 7.09e+03 (1.11e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 9.41e+03 (7.10e+03) | 4.81e+05 (9.73e+05) + | 1.21e+04 (7.24e+03) = | 1.75e+04 (1.57e+04) + | 1.18e+04 (1.15e+04) = | 9.52e+03 (8.45e+03) = |
| CEC14_F22: Hybrid Function 6_20D | 2.25e+03 (1.82e+02) | 2.79e+03 (4.34e+02) + | 2.27e+03 (2.35e+02) = | 2.58e+03 (4.33e+02) + | 2.45e+03 (2.45e+02) = | 2.28e+03 (2.16e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.52e+03 (2.88e+01) | 2.51e+03 (2.87e+01) = | 2.51e+03 (2.88e+01) = | 2.50e+03 (2.88e+01) = | 2.49e+03 (2.88e+01) = | 2.49e+03 (2.88e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (8.01e+00) | 2.60e+03 (1.41e-02) - | 2.62e+03 (7.13e+00) = | 2.62e+03 (7.71e+00) = | 2.62e+03 (7.70e+00) = | 2.62e+03 (4.65e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (4.16e+00) | 2.70e+03 (1.00e+00) - | 2.71e+03 (4.40e+00) = | 2.70e+03 (6.18e-01) - | 2.70e+03 (5.53e-01) - | 2.71e+03 (3.38e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.21e-01) | 2.70e+03 (8.37e-02) = | 2.70e+03 (1.44e-01) = | 2.70e+03 (1.45e-01) = | 2.70e+03 (1.25e-01) = | 2.70e+03 (1.40e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.15e+03 (5.55e+01) | 3.09e+03 (7.02e+01) - | 3.18e+03 (9.35e+01) = | 3.10e+03 (7.42e+01) - | 3.10e+03 (7.41e+01) - | 3.21e+03 (1.54e+02) = |
| CEC14_F28: Composition Function 6_20D | 3.62e+03 (1.32e+02) | 3.59e+03 (2.23e+02) = | 3.60e+03 (2.08e+02) = | 3.67e+03 (2.01e+02) = | 3.69e+03 (1.92e+02) = | 3.73e+03 (1.88e+02) = |
| CEC14_F29: Composition Function 7_20D | 8.34e+03 (3.99e+03) | 8.07e+03 (8.70e+03) = | 7.88e+03 (3.05e+03) = | 6.06e+03 (4.59e+03) = | 6.65e+03 (3.77e+03) = | 8.48e+03 (4.33e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (0.00e+00) | 6.89e+07 (5.74e+07) + | 2.00e+02 (0.00e+00) = | 2.10e+02 (1.22e+02) + | 2.00e+02 (2.84e-14) = | 2.00e+02 (8.53e-14) + |
| CEC14_F30: Composition Function 8_20D | 2.97e+04 (3.35e+04) | 1.39e+05 (3.92e+05) + | 3.99e+04 (4.69e+04) = | 1.21e+05 (2.65e+05) + | 4.42e+04 (5.05e+04) = | 3.26e+04 (3.34e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 8.22e+02 (6.05e+02) | 4.02e+03 (4.63e+03) + | 7.83e+02 (1.15e+03) = | 3.18e+03 (3.02e+03) + | 1.09e+03 (2.35e+03) = | 8.23e+02 (1.43e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.15e+02 (1.27e+01) | 4.47e+02 (2.15e+01) + | 4.16e+02 (1.29e+01) = | 4.26e+02 (4.04e+01) + | 4.23e+02 (5.15e+00) + | 4.15e+02 (1.69e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (1.98e-01) | 5.21e+02 (7.48e-02) + | 5.21e+02 (1.59e-01) = | 5.21e+02 (7.06e-02) + | 5.21e+02 (1.11e-01) + | 5.21e+02 (1.27e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.07e+02 (3.62e+00) | 6.04e+02 (2.22e+00) - | 6.06e+02 (2.38e+00) = | 6.04e+02 (1.44e+00) - | 6.03e+02 (1.64e+00) - | 6.09e+02 (2.71e+00) + |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (2.39e-02) | 7.02e+02 (9.66e-01) + | 7.00e+02 (1.91e-02) = | 7.00e+02 (2.83e-02) = | 7.00e+02 (2.21e-02) = | 7.00e+02 (4.00e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.34e+02 (1.96e+01) | 8.33e+02 (3.04e+01) = | 8.33e+02 (1.97e+01) = | 8.26e+02 (1.29e+01) = | 8.25e+02 (1.12e+01) = | 8.38e+02 (2.45e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.39e+02 (1.74e+01) | 9.33e+02 (1.43e+01) = | 9.40e+02 (1.47e+01) = | 9.29e+02 (1.93e+01) = | 9.31e+02 (1.36e+01) = | 9.39e+02 (1.99e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 16 | 9 | 5 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 10 | 16 | 4 |
| ILSM-noMem | 4 | 22 | 4 |
| ILSM-noUpd | 3 | 27 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.867 |
| ILSMGWO | 2.967 |
| ILSM-lin | 3.367 |
| ILSM-lin-noMem | 3.6 |
| ILSM-noUpd | 3.933 |
| GWO | 4.267 |

Friedman chi2 = 12.81, p = 0.02522; Iman-Davenport F = 2.708, p = 0.02267; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.1 | -0.207 | 0.836 | 0.836 | False |
| ILSM-lin | 0.4 | 0.8281 | 0.4076 | 0.8153 | False |
| ILSM-lin-noMem | 0.6333 | 1.311 | 0.1898 | 0.5694 | False |
| ILSM-noUpd | 0.9667 | 2.001 | 0.04537 | 0.1815 | False |
| GWO | 1.3 | 2.691 | 0.007118 | 0.03559 | True |
