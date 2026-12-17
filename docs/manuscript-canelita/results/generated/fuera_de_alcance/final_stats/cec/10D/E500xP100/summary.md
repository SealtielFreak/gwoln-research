# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.19e+03 (2.72e+02) | 1.20e+03 (1.35e+02) = | 1.11e+03 (2.25e+02) = | 1.16e+03 (8.20e+01) = | 1.16e+03 (1.29e+02) = | 1.21e+03 (2.19e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 1.58e+03 (8.80e+02) | 1.51e+03 (5.39e+02) = | 1.79e+03 (9.13e+02) = | 1.61e+03 (2.52e+02) = | 1.48e+03 (3.60e+02) = | 1.65e+03 (3.58e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (2.42e-01) | 1.20e+03 (3.08e-01) + | 1.20e+03 (6.32e-01) = | 1.20e+03 (3.14e-01) = | 1.20e+03 (3.05e-01) = | 1.20e+03 (2.28e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (1.14e-01) | 1.30e+03 (6.00e-02) = | 1.30e+03 (8.89e-02) = | 1.30e+03 (8.87e-02) = | 1.30e+03 (1.24e-01) = | 1.30e+03 (9.60e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (1.52e-01) | 1.40e+03 (1.30e-01) - | 1.40e+03 (1.24e-01) = | 1.40e+03 (1.70e-01) = | 1.40e+03 (1.83e-01) = | 1.40e+03 (1.67e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (4.19e-01) | 1.50e+03 (1.20e+00) = | 1.50e+03 (4.98e-01) = | 1.50e+03 (5.52e-01) = | 1.50e+03 (3.46e-01) = | 1.50e+03 (1.16e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (6.15e-01) | 1.60e+03 (6.73e-01) = | 1.60e+03 (6.76e-01) = | 1.60e+03 (1.06e+00) = | 1.60e+03 (5.21e-01) = | 1.60e+03 (8.04e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 2.57e+03 (1.06e+03) | 1.22e+04 (6.14e+03) + | 3.01e+03 (1.00e+03) = | 3.44e+03 (1.98e+03) + | 2.55e+03 (8.28e+02) = | 2.49e+03 (1.14e+03) = |
| CEC14_F18: Hybrid Function 2_10D | 1.96e+03 (4.48e+02) | 2.13e+04 (1.58e+04) + | 2.15e+03 (1.06e+03) = | 2.25e+03 (1.09e+03) = | 1.85e+03 (2.26e+02) = | 1.90e+03 (2.00e+02) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (7.40e+00) | 1.91e+03 (5.68e+00) = | 1.91e+03 (4.79e+00) = | 1.91e+03 (9.50e+00) = | 1.91e+03 (5.99e+00) = | 1.91e+03 (8.25e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 3.87e+03 (6.43e+03) | 6.76e+05 (7.97e+05) + | 8.52e+03 (1.07e+04) = | 6.71e+04 (1.04e+05) + | 4.69e+03 (4.66e+03) = | 4.47e+03 (7.84e+03) = |
| CEC14_F20: Hybrid Function 4_10D | 5.16e+03 (5.01e+03) | 2.28e+04 (1.96e+04) + | 5.89e+03 (7.40e+03) = | 1.08e+04 (1.84e+04) = | 1.18e+04 (1.40e+04) = | 3.98e+03 (3.43e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.30e+03 (2.77e+02) | 6.02e+03 (5.37e+03) + | 2.30e+03 (3.38e+02) = | 2.18e+03 (2.89e+02) = | 2.25e+03 (1.74e+02) = | 2.28e+03 (2.82e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.22e+03 (2.17e+02) | 2.22e+03 (2.18e+02) = | 2.33e+03 (2.17e+02) = | 2.33e+03 (2.17e+02) = | 2.32e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.50e+03 (2.78e+01) - | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (5.67e+00) | 2.51e+03 (9.12e+00) = | 2.52e+03 (8.69e+00) = | 2.52e+03 (9.77e+00) = | 2.52e+03 (6.76e+00) = | 2.52e+03 (1.02e+01) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (6.27e-01) | 2.70e+03 (2.84e-01) = | 2.70e+03 (6.68e-01) = | 2.70e+03 (4.51e-01) = | 2.70e+03 (4.11e-01) = | 2.70e+03 (2.11e+00) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (7.68e-02) | 2.70e+03 (7.41e-02) = | 2.70e+03 (1.54e-01) = | 2.70e+03 (1.08e-01) = | 2.70e+03 (1.41e-01) = | 2.70e+03 (1.48e-01) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (9.12e+00) | 3.10e+03 (2.85e+01) = | 3.10e+03 (1.80e+01) = | 3.10e+03 (4.96e+01) = | 3.10e+03 (3.26e+01) = | 3.10e+03 (3.68e-01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (8.45e+01) | 3.17e+03 (1.00e+02) = | 3.19e+03 (9.61e+01) = | 3.21e+03 (1.03e+02) = | 3.20e+03 (1.03e+02) = | 3.20e+03 (1.02e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (9.31e-10) | 5.31e+06 (4.89e+05) = | 5.31e+06 (1.86e-09) = | 5.31e+06 (4.89e+05) = | 5.31e+06 (4.89e+05) = | 5.31e+06 (3.66e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 8.28e+02 (1.67e+03) | 6.39e+03 (5.96e+03) + | 1.01e+03 (1.66e+03) = | 8.50e+02 (2.82e+03) = | 5.29e+02 (8.85e+02) = | 8.29e+02 (8.30e+02) = |
| CEC14_F30: Composition Function 8_10D | 1.06e+04 (4.41e+04) | 6.63e+04 (1.02e+05) = | 2.17e+04 (4.32e+04) = | 5.13e+04 (6.95e+04) = | 4.92e+04 (5.17e+04) = | 1.30e+04 (4.35e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 3.29e+02 (1.42e+02) | 9.77e+02 (8.17e+02) + | 3.90e+02 (3.86e+02) = | 3.48e+02 (7.50e+01) = | 3.48e+02 (1.17e+02) = | 3.04e+02 (1.08e+01) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (2.28e+01) | 4.35e+02 (4.37e-01) + | 4.35e+02 (3.04e+01) = | 4.35e+02 (2.25e+01) + | 4.35e+02 (3.04e+01) = | 4.35e+02 (3.44e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.50e-01) | 5.20e+02 (1.09e-01) = | 5.20e+02 (1.32e-01) = | 5.20e+02 (1.55e-01) = | 5.20e+02 (1.02e-01) = | 5.20e+02 (1.08e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.39e+00) | 6.01e+02 (1.53e+00) = | 6.02e+02 (1.70e+00) = | 6.01e+02 (1.76e+00) = | 6.02e+02 (1.56e+00) = | 6.03e+02 (1.34e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (5.72e-02) | 7.01e+02 (2.52e-01) + | 7.00e+02 (4.31e-02) = | 7.00e+02 (3.69e-02) = | 7.00e+02 (4.85e-02) = | 7.00e+02 (5.61e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.06e+02 (3.98e+00) | 8.09e+02 (1.43e+01) = | 8.08e+02 (4.97e+00) = | 8.08e+02 (5.72e+00) = | 8.06e+02 (4.97e+00) = | 8.09e+02 (5.47e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.12e+02 (7.21e+00) | 9.12e+02 (8.18e+00) = | 9.09e+02 (6.47e+00) = | 9.09e+02 (4.97e+00) = | 9.10e+02 (3.72e+00) = | 9.12e+02 (7.96e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 18 | 2 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 3 | 27 | 0 |
| ILSM-noMem | 0 | 30 | 0 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.6 |
| ILSMGWO | 2.767 |
| ILSM-lin-noMem | 3.467 |
| ILSM-lin | 3.65 |
| ILSM-noUpd | 4.217 |
| GWO | 4.3 |

Friedman chi2 = 22.21, p = 0.0004767; Iman-Davenport F = 5.041, p = 0.0002736; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.1667 | -0.345 | 0.7301 | 0.7301 | False |
| ILSM-lin-noMem | 0.7 | 1.449 | 0.1473 | 0.2946 | False |
| ILSM-lin | 0.8833 | 1.829 | 0.06745 | 0.2023 | False |
| ILSM-noUpd | 1.45 | 3.002 | 0.002684 | 0.01074 | True |
| GWO | 1.533 | 3.174 | 0.001502 | 0.00751 | True |
