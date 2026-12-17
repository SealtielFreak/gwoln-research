# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.19e+03 (2.99e+02) | 1.22e+03 (2.38e+02) = | 1.12e+03 (2.32e+02) = | 1.16e+03 (2.17e+02) = | 1.14e+03 (1.44e+02) = | 1.07e+03 (1.32e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 1.53e+03 (1.04e+03) | 1.56e+03 (3.63e+02) = | 1.74e+03 (9.23e+02) = | 1.43e+03 (4.61e+02) = | 1.46e+03 (2.75e+02) = | 1.46e+03 (2.13e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (1.79e-01) | 1.20e+03 (3.79e-01) = | 1.20e+03 (3.63e-01) = | 1.20e+03 (3.61e-01) = | 1.20e+03 (3.04e-01) = | 1.20e+03 (4.00e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (9.43e-02) | 1.30e+03 (6.53e-02) = | 1.30e+03 (9.39e-02) = | 1.30e+03 (4.58e-02) = | 1.30e+03 (8.31e-02) = | 1.30e+03 (1.23e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (8.67e-02) | 1.40e+03 (8.99e-02) = | 1.40e+03 (1.03e-01) = | 1.40e+03 (1.36e-01) = | 1.40e+03 (9.32e-02) = | 1.40e+03 (1.84e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (3.68e-01) | 1.50e+03 (9.67e-01) + | 1.50e+03 (7.13e-01) = | 1.50e+03 (3.81e-01) = | 1.50e+03 (6.82e-01) = | 1.50e+03 (6.75e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (4.44e-01) | 1.60e+03 (4.54e-01) = | 1.60e+03 (5.56e-01) = | 1.60e+03 (6.61e-01) = | 1.60e+03 (7.35e-01) = | 1.60e+03 (6.58e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 2.60e+03 (6.52e+02) | 1.46e+04 (4.81e+03) + | 2.76e+03 (1.20e+03) = | 6.23e+03 (4.79e+03) + | 3.92e+03 (1.95e+03) = | 2.53e+03 (1.07e+03) = |
| CEC14_F18: Hybrid Function 2_10D | 1.93e+03 (2.54e+02) | 2.77e+04 (1.48e+04) + | 2.02e+03 (3.87e+02) = | 2.19e+03 (1.02e+03) = | 1.83e+03 (1.31e+02) = | 1.93e+03 (2.08e+02) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (5.97e+00) | 1.91e+03 (6.63e+00) = | 1.91e+03 (6.88e+00) = | 1.91e+03 (5.34e+00) = | 1.90e+03 (3.68e+00) = | 1.91e+03 (3.94e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 9.85e+03 (2.28e+04) | 8.05e+05 (1.10e+06) + | 2.05e+04 (5.95e+04) = | 5.85e+04 (8.56e+04) + | 2.05e+04 (4.17e+04) = | 9.02e+03 (1.71e+04) = |
| CEC14_F20: Hybrid Function 4_10D | 4.48e+03 (4.13e+03) | 2.41e+04 (1.27e+04) + | 6.96e+03 (7.84e+03) = | 6.71e+03 (1.47e+04) = | 6.72e+03 (8.50e+03) = | 4.86e+03 (6.08e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.35e+03 (3.27e+02) | 6.89e+03 (5.45e+03) + | 2.29e+03 (2.55e+02) = | 2.36e+03 (2.67e+02) = | 2.46e+03 (3.30e+02) = | 2.37e+03 (3.85e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.43e+03 (2.17e+02) | 2.44e+03 (2.18e+02) = | 2.44e+03 (2.18e+02) = | 2.44e+03 (2.17e+02) = | 2.44e+03 (2.15e+02) = | 2.22e+03 (2.18e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.50e+03 (4.22e+01) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (4.45e+00) | 2.51e+03 (6.56e+00) = | 2.52e+03 (6.40e+00) = | 2.52e+03 (7.92e+00) = | 2.52e+03 (4.64e+00) = | 2.52e+03 (9.18e+00) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (4.73e-01) | 2.70e+03 (3.50e-01) = | 2.70e+03 (3.90e-01) = | 2.70e+03 (1.22e-01) = | 2.70e+03 (5.46e-02) = | 2.70e+03 (1.50e+00) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (9.66e-02) | 2.70e+03 (5.74e-02) = | 2.70e+03 (1.33e-01) = | 2.70e+03 (5.94e-02) = | 2.70e+03 (6.05e-02) = | 2.70e+03 (8.00e-02) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (2.17e-01) | 3.10e+03 (1.00e+00) + | 3.10e+03 (1.74e-01) = | 3.10e+03 (2.75e-01) = | 3.10e+03 (2.18e-01) = | 3.10e+03 (2.41e-01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (1.02e+02) | 3.18e+03 (1.09e+02) = | 3.18e+03 (1.03e+02) = | 3.18e+03 (1.08e+02) = | 3.18e+03 (1.01e+02) = | 3.18e+03 (1.08e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (7.14e+05) | 5.31e+06 (3.67e+05) + | 5.31e+06 (1.86e-09) = | 5.31e+06 (4.89e+05) = | 5.31e+06 (3.66e+05) = | 5.31e+06 (7.14e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 7.12e+02 (1.38e+03) | 1.12e+04 (1.41e+04) + | 8.33e+02 (1.35e+03) = | 9.96e+02 (1.94e+03) = | 7.93e+02 (1.89e+03) = | 5.75e+02 (1.08e+03) = |
| CEC14_F30: Composition Function 8_10D | 9.24e+03 (4.17e+04) | 6.63e+04 (6.97e+04) = | 9.49e+03 (4.27e+04) = | 1.19e+04 (5.22e+04) = | 8.85e+03 (2.35e+04) = | 9.91e+03 (4.40e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 3.23e+02 (7.50e+01) | 6.43e+02 (6.39e+02) + | 3.34e+02 (1.68e+02) = | 3.38e+02 (1.24e+02) = | 3.52e+02 (1.37e+02) = | 3.10e+02 (2.26e+01) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (2.28e+01) | 4.35e+02 (5.01e-01) + | 4.35e+02 (3.02e+01) = | 4.35e+02 (2.72e-05) + | 4.35e+02 (1.27e+01) = | 4.35e+02 (1.27e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.79e-01) | 5.20e+02 (1.21e-01) = | 5.20e+02 (1.04e-01) = | 5.20e+02 (1.18e-01) = | 5.20e+02 (1.00e-01) = | 5.20e+02 (1.38e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.55e+00) | 6.01e+02 (8.50e-01) = | 6.02e+02 (2.05e+00) = | 6.01e+02 (1.73e+00) = | 6.01e+02 (1.48e+00) - | 6.03e+02 (1.52e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (6.70e-02) | 7.01e+02 (1.90e-01) + | 7.00e+02 (5.35e-02) = | 7.00e+02 (4.73e-02) = | 7.00e+02 (4.98e-02) = | 7.00e+02 (7.20e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.06e+02 (3.73e+00) | 8.12e+02 (9.15e+00) + | 8.06e+02 (4.48e+00) = | 8.05e+02 (2.98e+00) = | 8.05e+02 (3.73e+00) = | 8.09e+02 (5.47e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.10e+02 (3.98e+00) | 9.12e+02 (9.97e+00) = | 9.08e+02 (4.97e+00) = | 9.09e+02 (5.47e+00) = | 9.09e+02 (5.76e+00) = | 9.09e+02 (8.95e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 13 | 17 | 0 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 3 | 27 | 0 |
| ILSM-noMem | 0 | 29 | 1 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.8 |
| ILSMGWO | 2.817 |
| ILSM-noUpd | 3.4 |
| ILSM-lin | 3.517 |
| ILSM-lin-noMem | 3.767 |
| GWO | 4.7 |

Friedman chi2 = 21.93, p = 0.0005394; Iman-Davenport F = 4.966, p = 0.0003154; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.01667 | -0.0345 | 0.9725 | 0.9725 | False |
| ILSM-noUpd | 0.5833 | 1.208 | 0.2272 | 0.4544 | False |
| ILSM-lin | 0.7 | 1.449 | 0.1473 | 0.4419 | False |
| ILSM-lin-noMem | 0.95 | 1.967 | 0.04922 | 0.1969 | False |
| GWO | 1.883 | 3.899 | 9.664e-05 | 0.0004832 | True |
