# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.27e+03 (2.38e+02) | 1.27e+03 (2.45e+02) = | 1.31e+03 (2.46e+02) = | 1.31e+03 (3.10e+02) = | 1.26e+03 (2.14e+02) = | 1.24e+03 (1.98e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 1.59e+03 (4.48e+02) | 1.42e+03 (4.65e+02) = | 1.77e+03 (8.40e+02) = | 1.61e+03 (5.27e+02) = | 1.56e+03 (2.96e+02) = | 1.65e+03 (4.81e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (3.59e-01) | 1.20e+03 (4.82e-01) = | 1.20e+03 (4.49e-01) = | 1.20e+03 (9.07e-01) = | 1.20e+03 (8.43e-01) = | 1.20e+03 (3.33e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (1.06e-01) | 1.30e+03 (7.08e-02) - | 1.30e+03 (1.62e-01) = | 1.30e+03 (8.74e-02) = | 1.30e+03 (1.11e-01) = | 1.30e+03 (2.09e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (1.12e-01) | 1.40e+03 (1.02e-01) - | 1.40e+03 (1.87e-01) = | 1.40e+03 (3.55e-01) = | 1.40e+03 (2.24e-01) = | 1.40e+03 (1.72e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (1.04e+00) | 1.50e+03 (8.96e-01) + | 1.50e+03 (1.64e+00) = | 1.50e+03 (6.82e-01) = | 1.50e+03 (7.75e-01) = | 1.50e+03 (1.22e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (4.99e-01) | 1.60e+03 (6.05e-01) = | 1.60e+03 (7.35e-01) = | 1.60e+03 (7.97e-01) = | 1.60e+03 (7.19e-01) = | 1.60e+03 (6.49e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 2.79e+03 (1.26e+03) | 1.63e+04 (9.87e+03) + | 3.43e+03 (1.65e+03) = | 9.90e+03 (6.87e+03) + | 3.17e+03 (1.51e+03) = | 2.87e+03 (1.45e+03) = |
| CEC14_F18: Hybrid Function 2_10D | 2.14e+03 (1.08e+03) | 2.28e+04 (1.19e+04) + | 2.27e+03 (2.28e+03) = | 3.65e+03 (3.21e+03) = | 2.92e+03 (1.91e+03) = | 3.08e+03 (1.93e+03) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (6.04e+00) | 1.91e+03 (6.87e+00) = | 1.91e+03 (1.02e+01) = | 1.91e+03 (1.02e+01) = | 1.91e+03 (8.99e+00) = | 1.91e+03 (9.98e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 5.74e+03 (6.74e+03) | 1.52e+06 (2.81e+06) + | 1.48e+04 (3.39e+04) = | 1.50e+06 (3.09e+06) + | 8.72e+04 (1.26e+05) + | 2.31e+04 (6.87e+04) + |
| CEC14_F20: Hybrid Function 4_10D | 3.87e+03 (8.20e+03) | 2.00e+04 (1.41e+04) + | 3.86e+03 (1.13e+04) = | 1.05e+04 (1.25e+04) = | 5.15e+03 (5.98e+03) = | 4.89e+03 (5.01e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.32e+03 (3.39e+02) | 8.47e+03 (5.53e+03) + | 2.30e+03 (3.86e+02) = | 2.38e+03 (3.70e+02) = | 2.22e+03 (3.80e+02) = | 2.38e+03 (3.08e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.44e+03 (2.16e+02) | 2.44e+03 (2.15e+02) = | 2.44e+03 (2.17e+02) = | 2.44e+03 (2.16e+02) = | 2.44e+03 (2.16e+02) = | 2.44e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.50e+03 (4.55e-13) - | 2.54e+03 (0.00e+00) = | 2.54e+03 (3.99e-06) + | 2.54e+03 (5.00e-12) + | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.53e+03 (1.72e+01) | 2.51e+03 (9.03e+00) - | 2.53e+03 (1.36e+01) = | 2.52e+03 (1.33e+01) = | 2.52e+03 (1.31e+01) = | 2.53e+03 (1.14e+01) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (2.78e+00) | 2.70e+03 (6.15e-01) = | 2.70e+03 (2.60e+00) = | 2.70e+03 (2.03e+00) = | 2.70e+03 (1.64e+00) = | 2.70e+03 (3.24e+00) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (1.66e-01) | 2.70e+03 (5.48e-02) = | 2.70e+03 (1.26e-01) = | 2.70e+03 (1.73e-01) = | 2.70e+03 (1.47e-01) = | 2.70e+03 (1.78e-01) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (5.04e+01) | 3.10e+03 (6.10e+01) = | 3.10e+03 (1.56e+01) = | 3.11e+03 (2.70e+01) = | 3.10e+03 (3.80e+01) = | 3.10e+03 (5.18e+01) = |
| CEC14_F28: Composition Function 6_10D | 3.21e+03 (1.25e+02) | 3.26e+03 (1.12e+02) = | 3.22e+03 (1.20e+02) = | 3.32e+03 (1.31e+02) = | 3.30e+03 (1.39e+02) = | 3.27e+03 (1.21e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (7.90e+05) | 5.80e+06 (1.55e+06) + | 5.31e+06 (9.12e+05) = | 5.80e+06 (1.55e+06) = | 5.80e+06 (1.55e+06) = | 5.31e+06 (8.06e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 8.12e+02 (1.76e+03) | 3.98e+03 (9.14e+03) + | 4.93e+02 (2.26e+03) = | 2.30e+03 (4.23e+03) = | 9.34e+02 (1.81e+03) = | 9.12e+02 (3.01e+03) = |
| CEC14_F30: Composition Function 8_10D | 1.21e+04 (4.33e+04) | 3.18e+04 (7.76e+04) = | 2.55e+04 (5.28e+04) = | 6.65e+04 (3.04e+05) = | 5.12e+04 (1.13e+05) = | 1.23e+04 (4.37e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 7.05e+02 (1.21e+03) | 1.37e+03 (5.15e+02) = | 1.11e+03 (3.19e+03) = | 2.48e+03 (5.77e+03) = | 3.10e+02 (2.19e+01) - | 3.24e+02 (1.83e+02) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (3.04e+01) | 4.35e+02 (4.90e-01) + | 4.35e+02 (3.04e+01) = | 4.35e+02 (1.92e+01) + | 4.35e+02 (2.97e+01) = | 4.35e+02 (3.41e-13) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.24e-01) | 5.20e+02 (1.20e-01) + | 5.20e+02 (2.60e-01) = | 5.20e+02 (8.68e-02) + | 5.20e+02 (1.19e-01) + | 5.20e+02 (1.56e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.05e+02 (2.48e+00) | 6.01e+02 (2.55e+00) - | 6.05e+02 (1.96e+00) = | 6.03e+02 (2.04e+00) = | 6.03e+02 (1.85e+00) = | 6.05e+02 (1.50e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (8.32e-02) | 7.01e+02 (3.23e-01) + | 7.00e+02 (8.55e-02) = | 7.00e+02 (1.16e-01) = | 7.00e+02 (1.05e-01) = | 7.00e+02 (2.15e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.12e+02 (9.45e+00) | 8.09e+02 (6.69e+00) = | 8.15e+02 (1.04e+01) = | 8.11e+02 (7.96e+00) = | 8.11e+02 (9.20e+00) = | 8.13e+02 (8.71e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.18e+02 (1.22e+01) | 9.13e+02 (1.24e+01) = | 9.18e+02 (1.17e+01) = | 9.14e+02 (1.07e+01) = | 9.13e+02 (1.05e+01) = | 9.18e+02 (1.14e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 14 | 5 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 5 | 25 | 0 |
| ILSM-noMem | 3 | 26 | 1 |
| ILSM-noUpd | 2 | 28 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.8 |
| ILSM-noMem | 2.85 |
| ILSM-lin | 3.45 |
| GWO | 3.6 |
| ILSM-noUpd | 3.9 |
| ILSM-lin-noMem | 4.4 |

Friedman chi2 = 16.43, p = 0.005716; Iman-Davenport F = 3.567, p = 0.004512; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.05 | 0.1035 | 0.9176 | 0.9176 | False |
| ILSM-lin | 0.65 | 1.346 | 0.1784 | 0.3568 | False |
| GWO | 0.8 | 1.656 | 0.09769 | 0.2931 | False |
| ILSM-noUpd | 1.1 | 2.277 | 0.02277 | 0.09109 | False |
| ILSM-lin-noMem | 1.6 | 3.312 | 0.0009253 | 0.004626 | True |
