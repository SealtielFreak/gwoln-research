# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.44e+03 (4.33e+02) | 1.26e+03 (2.52e+02) = | 1.53e+03 (4.53e+02) = | 1.46e+03 (2.15e+02) = | 1.49e+03 (2.23e+02) = | 1.44e+03 (3.81e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 1.86e+03 (3.99e+02) | 1.38e+03 (5.14e+02) - | 1.78e+03 (6.04e+02) = | 1.84e+03 (4.87e+02) = | 1.93e+03 (4.18e+02) = | 1.80e+03 (2.99e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (8.36e-01) | 1.20e+03 (3.53e-01) = | 1.20e+03 (5.49e-01) = | 1.20e+03 (6.90e-01) = | 1.20e+03 (1.01e+00) = | 1.20e+03 (1.07e+00) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (2.26e-01) | 1.30e+03 (7.61e-02) - | 1.30e+03 (2.09e-01) = | 1.30e+03 (2.59e-01) = | 1.30e+03 (2.73e-01) = | 1.30e+03 (2.33e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (3.84e-01) | 1.40e+03 (3.26e-01) - | 1.40e+03 (4.20e-01) = | 1.40e+03 (2.54e+00) = | 1.40e+03 (7.09e-01) = | 1.40e+03 (3.05e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (5.61e+00) | 1.50e+03 (1.17e+00) = | 1.50e+03 (1.70e+00) = | 1.53e+03 (1.96e+02) + | 1.53e+03 (2.93e+02) = | 1.51e+03 (3.76e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (8.31e-01) | 1.60e+03 (4.57e-01) = | 1.60e+03 (4.72e-01) = | 1.60e+03 (5.08e-01) = | 1.60e+03 (6.30e-01) = | 1.60e+03 (5.01e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 3.02e+03 (1.29e+03) | 1.29e+04 (1.30e+04) + | 3.91e+03 (2.06e+03) = | 1.91e+04 (1.59e+04) + | 2.05e+04 (1.45e+04) + | 7.76e+03 (4.26e+03) + |
| CEC14_F18: Hybrid Function 2_10D | 3.35e+03 (3.36e+03) | 2.88e+04 (7.96e+03) + | 3.65e+03 (3.82e+03) = | 2.58e+04 (2.69e+04) + | 2.19e+04 (1.92e+04) + | 6.45e+03 (8.29e+03) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (1.06e+01) | 1.91e+03 (5.37e+00) = | 1.91e+03 (1.63e+01) = | 1.92e+03 (3.25e+01) = | 1.92e+03 (2.33e+01) = | 1.91e+03 (1.34e+01) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 5.19e+04 (6.39e+04) | 3.29e+06 (3.06e+06) + | 6.06e+04 (9.49e+04) = | 1.85e+07 (3.92e+07) + | 1.83e+07 (3.91e+07) + | 4.87e+06 (1.10e+07) + |
| CEC14_F20: Hybrid Function 4_10D | 8.00e+03 (1.36e+04) | 1.99e+04 (1.61e+04) + | 1.11e+04 (1.39e+04) = | 2.40e+04 (1.63e+04) + | 2.97e+04 (2.27e+04) + | 1.76e+04 (2.09e+04) = |
| CEC14_F21: Hybrid Function 5_10D | 2.30e+03 (3.02e+02) | 7.83e+03 (4.27e+03) + | 2.33e+03 (3.41e+02) = | 1.40e+04 (1.06e+05) + | 1.01e+04 (6.22e+04) + | 2.41e+03 (2.87e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.44e+03 (2.34e+02) | 2.44e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = | 2.60e+03 (6.66e+02) = | 2.51e+03 (4.50e+02) = | 2.46e+03 (1.97e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (5.40e+00) | 2.50e+03 (4.55e-13) - | 2.54e+03 (4.55e-13) = | 2.56e+03 (3.05e+01) + | 2.56e+03 (2.38e+01) + | 2.54e+03 (4.08e-03) + |
| CEC14_F24: Composition Function 2_10D | 2.54e+03 (2.43e+01) | 2.52e+03 (1.18e+01) - | 2.54e+03 (2.37e+01) = | 2.55e+03 (2.53e+01) = | 2.54e+03 (2.96e+01) = | 2.55e+03 (4.17e+01) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (5.01e+00) | 2.70e+03 (1.20e+00) = | 2.70e+03 (5.74e+00) = | 2.70e+03 (3.23e+00) = | 2.70e+03 (3.11e+00) = | 2.70e+03 (3.92e+00) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (2.21e-01) | 2.70e+03 (1.88e-01) = | 2.70e+03 (2.10e-01) = | 2.70e+03 (2.10e+00) + | 2.70e+03 (1.42e+00) + | 2.70e+03 (3.83e-01) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (4.95e+01) | 3.10e+03 (6.74e+01) = | 3.13e+03 (7.58e+01) = | 3.15e+03 (7.46e+01) = | 3.13e+03 (7.72e+01) = | 3.15e+03 (8.54e+01) = |
| CEC14_F28: Composition Function 6_10D | 3.25e+03 (1.51e+02) | 3.26e+03 (1.16e+02) = | 3.26e+03 (1.59e+02) = | 3.36e+03 (1.51e+02) + | 3.37e+03 (1.55e+02) + | 3.39e+03 (1.78e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.80e+06 (2.05e+06) | 5.94e+06 (1.60e+06) = | 5.80e+06 (1.95e+06) = | 1.27e+07 (1.08e+07) + | 1.32e+07 (1.24e+07) + | 6.83e+06 (2.18e+06) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 1.40e+03 (4.99e+03) | 6.47e+03 (9.62e+03) = | 1.84e+03 (5.12e+03) = | 1.99e+08 (4.04e+08) + | 1.70e+08 (3.80e+08) + | 4.85e+03 (8.97e+03) = |
| CEC14_F30: Composition Function 8_10D | 5.21e+04 (8.88e+04) | 1.09e+05 (2.03e+05) = | 5.00e+04 (4.96e+04) = | 9.58e+05 (2.91e+07) + | 1.00e+06 (2.00e+07) + | 1.57e+05 (4.14e+05) = |
| CEC14_F3: Rotated Discus Function_10D | 4.26e+03 (4.85e+03) | 2.26e+03 (3.72e+03) = | 4.57e+03 (5.55e+03) = | 1.61e+04 (1.40e+04) + | 1.45e+04 (1.20e+04) + | 5.00e+03 (5.19e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.05e+02 (3.46e+01) | 4.35e+02 (1.84e+01) + | 4.05e+02 (3.45e+01) = | 4.85e+02 (6.24e+01) + | 4.78e+02 (5.32e+01) + | 4.35e+02 (2.72e+01) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.58e-01) | 5.20e+02 (1.04e-01) = | 5.20e+02 (1.63e-01) = | 5.20e+02 (1.04e-01) = | 5.20e+02 (7.42e-02) = | 5.20e+02 (1.18e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.06e+02 (2.31e+00) | 6.02e+02 (1.72e+00) - | 6.06e+02 (2.44e+00) = | 6.06e+02 (2.34e+00) = | 6.06e+02 (1.55e+00) = | 6.07e+02 (1.49e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (3.06e-01) | 7.01e+02 (1.78e+00) + | 7.00e+02 (1.75e-01) = | 7.10e+02 (1.42e+01) + | 7.08e+02 (1.19e+01) + | 7.03e+02 (6.64e+00) + |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.22e+02 (1.52e+01) | 8.15e+02 (1.69e+01) = | 8.23e+02 (1.74e+01) = | 8.24e+02 (1.64e+01) = | 8.21e+02 (1.33e+01) = | 8.27e+02 (1.42e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.20e+02 (1.47e+01) | 9.17e+02 (1.03e+01) = | 9.22e+02 (1.28e+01) = | 9.20e+02 (1.78e+01) = | 9.23e+02 (1.59e+01) = | 9.23e+02 (1.45e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 7 | 17 | 6 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 15 | 15 | 0 |
| ILSM-noMem | 14 | 16 | 0 |
| ILSM-noUpd | 6 | 24 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.217 |
| GWO | 2.3 |
| ILSM-lin | 2.683 |
| ILSM-noUpd | 4.133 |
| ILSM-noMem | 4.833 |
| ILSM-lin-noMem | 4.833 |

Friedman chi2 = 66.15, p = 6.459e-13; Iman-Davenport F = 22.88, p = 6.949e-17; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| GWO | 0.08333 | 0.1725 | 0.863 | 0.863 | False |
| ILSM-lin | 0.4667 | 0.9661 | 0.334 | 0.668 | False |
| ILSM-noUpd | 1.917 | 3.968 | 7.252e-05 | 0.0002175 | True |
| ILSM-noMem | 2.617 | 5.417 | 6.06e-08 | 3.03e-07 | True |
| ILSM-lin-noMem | 2.617 | 5.417 | 6.06e-08 | 3.03e-07 | True |
