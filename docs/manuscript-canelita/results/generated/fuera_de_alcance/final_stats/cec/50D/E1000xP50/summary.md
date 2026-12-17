# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_50D | 5.84e+03 (1.57e+03) | 6.32e+03 (1.82e+03) = | 6.21e+03 (1.33e+03) = | 6.25e+03 (7.39e+02) = | 5.16e+03 (9.97e+02) = | 6.12e+03 (1.21e+03) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_50D | 1.51e+04 (5.66e+02) | 1.47e+04 (7.94e+03) = | 1.49e+04 (5.13e+03) = | 9.50e+03 (2.51e+03) - | 6.89e+03 (7.29e+03) - | 8.16e+03 (7.72e+03) - |
| CEC14_F12: Shifted and Rotated Katsuura Function_50D | 1.20e+03 (3.21e-01) | 1.20e+03 (5.15e-01) = | 1.20e+03 (6.93e-01) = | 1.20e+03 (5.21e-01) = | 1.20e+03 (5.36e-01) = | 1.20e+03 (3.25e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_50D | 1.30e+03 (1.76e-01) | 1.30e+03 (9.52e-02) + | 1.30e+03 (2.18e-01) = | 1.30e+03 (1.45e-01) = | 1.30e+03 (1.68e-01) = | 1.30e+03 (1.25e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_50D | 1.40e+03 (6.58e-02) | 1.40e+03 (7.71e+00) = | 1.40e+03 (9.16e-02) = | 1.40e+03 (1.69e+00) = | 1.40e+03 (3.89e-01) = | 1.40e+03 (5.28e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_50D | 1.61e+03 (1.03e+02) | 1.59e+03 (1.33e+02) = | 1.64e+03 (2.00e+02) = | 2.28e+03 (1.21e+03) + | 1.63e+03 (1.73e+02) = | 2.00e+03 (6.87e+02) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_50D | 1.62e+03 (1.29e+00) | 1.62e+03 (5.57e-01) = | 1.62e+03 (7.28e-01) = | 1.62e+03 (9.80e-01) = | 1.62e+03 (6.16e-01) = | 1.62e+03 (1.09e+00) = |
| CEC14_F17: Hybrid Function 1_50D | 2.50e+05 (1.20e+05) | 2.91e+06 (2.17e+06) + | 3.47e+05 (2.24e+05) = | 2.68e+06 (1.64e+06) + | 3.90e+05 (2.57e+05) + | 4.69e+05 (4.04e+05) + |
| CEC14_F18: Hybrid Function 2_50D | 1.47e+05 (3.41e+04) | 1.98e+05 (5.88e+04) + | 1.46e+05 (3.01e+04) = | 1.94e+05 (3.60e+04) + | 1.85e+05 (2.91e+04) + | 1.39e+05 (4.44e+04) = |
| CEC14_F19: Hybrid Function 3_50D | 1.96e+03 (5.49e+01) | 2.25e+03 (6.83e+03) + | 1.96e+03 (5.46e+01) = | 2.01e+03 (4.92e+02) = | 1.96e+03 (6.97e+01) = | 1.96e+03 (5.65e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_50D | 3.89e+06 (1.94e+06) | 6.05e+07 (3.20e+07) + | 7.45e+06 (2.75e+06) + | 6.13e+07 (3.88e+07) + | 9.73e+06 (7.66e+06) + | 9.97e+06 (6.79e+06) + |
| CEC14_F20: Hybrid Function 4_50D | 7.90e+04 (2.90e+04) | 2.66e+05 (4.65e+05) + | 1.17e+05 (3.08e+04) + | 2.59e+05 (8.77e+04) + | 1.58e+05 (6.17e+04) + | 1.28e+05 (3.99e+04) + |
| CEC14_F21: Hybrid Function 5_50D | 2.24e+05 (2.17e+05) | 1.87e+06 (2.46e+06) + | 4.69e+05 (3.55e+05) = | 2.33e+06 (2.59e+06) + | 4.04e+05 (6.65e+05) = | 5.32e+05 (5.37e+05) = |
| CEC14_F22: Hybrid Function 6_50D | 4.10e+03 (7.78e+02) | 6.37e+03 (1.12e+03) + | 4.70e+03 (9.15e+02) = | 5.66e+03 (1.29e+03) + | 4.65e+03 (9.42e+02) = | 4.92e+03 (1.30e+03) + |
| CEC14_F23: Composition Function 1_50D | 2.54e+03 (9.60e-06) | 2.54e+03 (2.38e-01) + | 2.54e+03 (3.17e-02) + | 2.55e+03 (1.40e+01) + | 2.54e+03 (7.96e+00) + | 2.54e+03 (8.62e-01) + |
| CEC14_F24: Composition Function 2_50D | 2.72e+03 (1.36e+01) | 2.60e+03 (3.19e-02) - | 2.71e+03 (1.85e+01) = | 2.73e+03 (1.82e+01) + | 2.72e+03 (1.48e+01) = | 2.72e+03 (2.10e+01) = |
| CEC14_F25: Composition Function 3_50D | 2.75e+03 (1.74e+01) | 2.73e+03 (7.10e+00) - | 2.75e+03 (1.61e+01) = | 2.74e+03 (1.03e+01) - | 2.73e+03 (1.70e+01) - | 2.76e+03 (1.52e+01) = |
| CEC14_F26: Composition Function 4_50D | 2.80e+03 (1.60e-01) | 2.80e+03 (9.98e+01) = | 2.80e+03 (3.28e-01) = | 2.80e+03 (1.06e+02) = | 2.80e+03 (1.01e+02) = | 2.80e+03 (6.31e-01) + |
| CEC14_F27: Composition Function 5_50D | 4.26e+03 (1.16e+02) | 3.69e+03 (1.23e+02) - | 4.23e+03 (1.61e+02) = | 3.94e+03 (1.58e+02) - | 3.94e+03 (1.68e+02) - | 4.34e+03 (1.32e+02) = |
| CEC14_F28: Composition Function 6_50D | 4.83e+03 (7.27e+02) | 4.61e+03 (4.03e+02) = | 4.86e+03 (1.08e+03) = | 5.33e+03 (6.51e+02) = | 5.22e+03 (6.60e+02) = | 5.68e+03 (9.28e+02) + |
| CEC14_F29: Composition Function 7_50D | 4.25e+04 (3.02e+04) | 2.66e+07 (7.54e+07) + | 9.65e+04 (7.52e+04) = | 5.72e+07 (1.38e+08) + | 8.89e+06 (3.49e+07) + | 3.72e+05 (6.54e+05) + |
| CEC14_F2: Rotated Bent Cigar Function_50D | 9.28e+03 (1.42e+04) | 3.25e+09 (4.58e+09) + | 1.04e+04 (2.27e+04) = | 1.93e+09 (3.19e+09) + | 1.05e+07 (8.43e+07) + | 5.05e+06 (2.23e+08) + |
| CEC14_F30: Composition Function 8_50D | 8.33e+05 (5.69e+05) | 9.98e+07 (1.56e+08) + | 1.95e+06 (2.05e+06) + | 5.72e+07 (5.40e+07) + | 6.62e+06 (7.23e+06) + | 2.87e+06 (4.17e+06) + |
| CEC14_F3: Rotated Discus Function_50D | 1.39e+04 (9.02e+03) | 3.33e+04 (9.91e+03) + | 1.87e+04 (1.04e+04) = | 7.58e+04 (3.01e+04) + | 3.31e+04 (4.29e+04) + | 2.43e+04 (1.39e+04) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_50D | 5.44e+02 (6.22e+01) | 8.18e+02 (2.28e+02) + | 5.67e+02 (5.10e+01) = | 8.84e+02 (2.41e+02) + | 6.74e+02 (1.38e+02) + | 6.31e+02 (9.07e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_50D | 5.21e+02 (4.13e-02) | 5.21e+02 (4.51e-02) = | 5.21e+02 (5.68e-02) = | 5.21e+02 (5.62e-02) = | 5.21e+02 (5.34e-02) = | 5.21e+02 (3.81e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_50D | 6.48e+02 (5.82e+00) | 6.26e+02 (3.46e+00) - | 6.47e+02 (6.61e+00) = | 6.38e+02 (6.20e+00) - | 6.35e+02 (4.75e+00) - | 6.52e+02 (6.65e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_50D | 7.00e+02 (7.83e-02) | 7.27e+02 (1.80e+01) + | 7.00e+02 (1.81e-01) = | 7.15e+02 (1.35e+01) + | 7.01e+02 (6.92e-01) + | 7.01e+02 (1.35e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_50D | 1.03e+03 (6.61e+01) | 9.55e+02 (4.02e+01) - | 1.02e+03 (7.51e+01) = | 9.54e+02 (4.75e+01) - | 9.37e+02 (4.89e+01) - | 1.04e+03 (5.60e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_50D | 1.19e+03 (9.75e+01) | 1.09e+03 (5.14e+01) - | 1.19e+03 (1.05e+02) = | 1.13e+03 (5.98e+01) - | 1.08e+03 (4.84e+01) - | 1.20e+03 (8.03e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 15 | 9 | 6 |
| ILSM-lin | 4 | 26 | 0 |
| ILSM-lin-noMem | 15 | 9 | 6 |
| ILSM-noMem | 11 | 13 | 6 |
| ILSM-noUpd | 13 | 16 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.333 |
| ILSM-lin | 2.833 |
| ILSM-noMem | 3.1 |
| ILSM-noUpd | 3.933 |
| GWO | 4.033 |
| ILSM-lin-noMem | 4.767 |

Friedman chi2 = 34.65, p = 1.769e-06; Iman-Davenport F = 8.711, p = 3.04e-07; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.5 | 1.035 | 0.3006 | 0.3006 | False |
| ILSM-noMem | 0.7667 | 1.587 | 0.1125 | 0.225 | False |
| ILSM-noUpd | 1.6 | 3.312 | 0.0009253 | 0.002776 | True |
| GWO | 1.7 | 3.519 | 0.0004326 | 0.001731 | True |
| ILSM-lin-noMem | 2.433 | 5.037 | 4.717e-07 | 2.359e-06 | True |
