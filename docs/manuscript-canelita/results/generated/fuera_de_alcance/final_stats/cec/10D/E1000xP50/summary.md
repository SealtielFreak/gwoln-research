# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.16e+03 (3.12e+02) | 1.27e+03 (2.90e+02) = | 1.20e+03 (2.22e+02) = | 1.28e+03 (2.99e+02) = | 1.19e+03 (1.61e+02) = | 1.17e+03 (2.70e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 1.48e+03 (3.36e+02) | 1.44e+03 (3.07e+02) = | 1.61e+03 (4.10e+02) = | 1.58e+03 (3.48e+02) = | 1.48e+03 (2.16e+02) = | 1.61e+03 (2.61e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (4.77e-01) | 1.20e+03 (1.84e-01) = | 1.20e+03 (4.16e-01) = | 1.20e+03 (7.71e-01) = | 1.20e+03 (3.98e-01) = | 1.20e+03 (2.95e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (1.35e-01) | 1.30e+03 (7.36e-02) = | 1.30e+03 (1.89e-01) = | 1.30e+03 (1.09e-01) = | 1.30e+03 (8.75e-02) = | 1.30e+03 (1.20e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (1.31e-01) | 1.40e+03 (1.44e-01) = | 1.40e+03 (1.12e-01) = | 1.40e+03 (1.68e-01) = | 1.40e+03 (1.16e-01) = | 1.40e+03 (1.45e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (6.38e-01) | 1.50e+03 (9.21e-01) + | 1.50e+03 (9.41e-01) = | 1.50e+03 (6.00e-01) = | 1.50e+03 (5.62e-01) = | 1.50e+03 (1.19e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (6.91e-01) | 1.60e+03 (8.15e-01) = | 1.60e+03 (8.40e-01) = | 1.60e+03 (9.46e-01) = | 1.60e+03 (6.94e-01) = | 1.60e+03 (7.43e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 2.49e+03 (1.08e+03) | 1.67e+04 (1.20e+04) + | 2.40e+03 (1.16e+03) = | 4.12e+03 (4.87e+03) + | 2.64e+03 (1.40e+03) = | 2.49e+03 (6.24e+02) = |
| CEC14_F18: Hybrid Function 2_10D | 1.94e+03 (2.43e+02) | 2.71e+04 (1.96e+04) + | 2.28e+03 (6.20e+02) = | 2.71e+03 (4.58e+03) = | 1.84e+03 (9.06e+01) = | 2.17e+03 (8.54e+02) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (8.18e+00) | 1.91e+03 (5.33e+00) = | 1.91e+03 (9.28e+00) = | 1.91e+03 (1.15e+01) = | 1.91e+03 (5.99e+00) = | 1.91e+03 (8.65e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 3.41e+03 (2.93e+03) | 7.07e+05 (1.07e+06) + | 1.30e+04 (1.53e+04) + | 6.58e+04 (9.04e+04) + | 3.29e+03 (3.44e+03) = | 8.01e+03 (1.55e+04) + |
| CEC14_F20: Hybrid Function 4_10D | 4.73e+03 (9.51e+03) | 2.82e+04 (1.14e+04) + | 5.26e+03 (1.52e+04) = | 1.44e+04 (1.89e+04) + | 5.81e+03 (6.70e+03) = | 3.29e+03 (4.10e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.29e+03 (2.96e+02) | 6.50e+03 (3.96e+03) + | 2.36e+03 (3.30e+02) = | 2.31e+03 (3.52e+02) = | 2.21e+03 (3.78e+02) = | 2.35e+03 (3.24e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.44e+03 (2.18e+02) | 2.22e+03 (2.17e+02) = | 2.44e+03 (2.17e+02) = | 2.39e+03 (2.16e+02) = | 2.44e+03 (2.18e+02) = | 2.34e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (0.00e+00) | 2.50e+03 (4.55e-13) - | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = | 2.54e+03 (0.00e+00) = |
| CEC14_F24: Composition Function 2_10D | 2.53e+03 (1.29e+01) | 2.52e+03 (6.31e+00) - | 2.52e+03 (9.51e+00) = | 2.52e+03 (7.05e+00) = | 2.52e+03 (9.14e+00) = | 2.52e+03 (1.53e+01) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (2.38e+00) | 2.70e+03 (4.76e-01) = | 2.70e+03 (2.47e+00) = | 2.70e+03 (6.57e-01) = | 2.70e+03 (6.39e-01) = | 2.70e+03 (2.86e+00) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (1.41e-01) | 2.70e+03 (7.66e-02) = | 2.70e+03 (1.50e-01) = | 2.70e+03 (1.53e-01) = | 2.70e+03 (1.23e-01) = | 2.70e+03 (1.85e-01) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (3.62e+01) | 3.06e+03 (8.14e+01) = | 3.10e+03 (3.15e+01) = | 3.10e+03 (4.51e+01) = | 3.09e+03 (4.98e+01) = | 3.10e+03 (2.52e+01) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (5.66e+01) | 3.22e+03 (1.16e+02) = | 3.18e+03 (9.53e+01) = | 3.27e+03 (9.57e+01) = | 3.28e+03 (1.14e+02) = | 3.20e+03 (1.08e+02) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (3.66e+05) | 5.31e+06 (1.56e+06) = | 5.31e+06 (3.66e+05) = | 5.31e+06 (1.24e+06) = | 5.56e+06 (1.53e+06) = | 5.31e+06 (1.28e+06) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 6.40e+02 (1.00e+03) | 5.12e+03 (6.69e+03) + | 7.45e+02 (1.36e+03) = | 1.58e+03 (2.60e+03) = | 6.71e+02 (1.24e+03) = | 4.45e+02 (5.81e+02) = |
| CEC14_F30: Composition Function 8_10D | 2.43e+04 (4.45e+04) | 3.29e+04 (7.58e+04) = | 4.52e+04 (5.22e+04) = | 5.14e+04 (5.36e+04) = | 3.85e+04 (4.19e+04) = | 4.82e+04 (5.43e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 3.53e+02 (3.61e+02) | 1.07e+03 (6.82e+02) + | 5.56e+02 (8.91e+02) = | 4.33e+02 (3.75e+02) = | 3.11e+02 (2.53e+01) = | 3.04e+02 (1.47e+01) - |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (3.46e+01) | 4.35e+02 (4.63e-01) + | 4.35e+02 (3.45e+01) = | 4.35e+02 (2.95e+01) + | 4.35e+02 (3.02e+01) = | 4.35e+02 (3.44e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.83e-01) | 5.20e+02 (9.55e-02) = | 5.20e+02 (1.51e-01) = | 5.20e+02 (8.76e-02) = | 5.20e+02 (1.10e-01) = | 5.20e+02 (1.41e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.04e+02 (1.41e+00) | 6.02e+02 (2.08e+00) - | 6.03e+02 (1.54e+00) = | 6.02e+02 (2.08e+00) = | 6.02e+02 (1.94e+00) = | 6.04e+02 (2.13e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (5.54e-02) | 7.01e+02 (5.23e-01) + | 7.00e+02 (6.33e-02) = | 7.00e+02 (4.37e-02) = | 7.00e+02 (5.84e-02) = | 7.00e+02 (6.21e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.12e+02 (5.71e+00) | 8.09e+02 (5.70e+00) = | 8.09e+02 (7.46e+00) = | 8.09e+02 (5.97e+00) = | 8.11e+02 (6.22e+00) = | 8.12e+02 (8.46e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.16e+02 (1.07e+01) | 9.19e+02 (1.28e+01) = | 9.12e+02 (1.02e+01) = | 9.12e+02 (8.95e+00) = | 9.09e+02 (4.97e+00) = | 9.14e+02 (8.95e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 17 | 3 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 4 | 26 | 0 |
| ILSM-noMem | 0 | 30 | 0 |
| ILSM-noUpd | 1 | 28 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.95 |
| ILSMGWO | 3.183 |
| ILSM-lin | 3.45 |
| ILSM-lin-noMem | 3.6 |
| GWO | 3.833 |
| ILSM-noUpd | 3.983 |

Friedman chi2 = 6.68, p = 0.2456; Iman-Davenport F = 1.352, p = 0.2461; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.2333 | -0.483 | 0.6291 | 1 | False |
| ILSM-lin | 0.2667 | 0.5521 | 0.5809 | 1 | False |
| ILSM-lin-noMem | 0.4167 | 0.8626 | 0.3884 | 1 | False |
| GWO | 0.65 | 1.346 | 0.1784 | 0.7137 | False |
| ILSM-noUpd | 0.8 | 1.656 | 0.09769 | 0.4884 | False |
