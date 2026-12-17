# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 1.71e+03 (5.91e+02) | 2.02e+03 (7.91e+02) = | 1.69e+03 (8.10e+02) = | 1.72e+03 (5.78e+02) = | 1.47e+03 (2.28e+02) = | 1.77e+03 (5.00e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.25e+03 (1.28e+03) | 2.39e+03 (8.92e+02) = | 2.31e+03 (9.06e+02) = | 2.28e+03 (5.65e+02) = | 1.84e+03 (5.75e+02) = | 2.19e+03 (6.85e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (3.41e-01) | 1.20e+03 (4.84e-01) = | 1.20e+03 (4.30e-01) = | 1.20e+03 (7.42e-01) = | 1.20e+03 (4.52e-01) = | 1.20e+03 (6.99e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.14e-01) | 1.30e+03 (1.17e-01) - | 1.30e+03 (1.04e-01) = | 1.30e+03 (1.03e-01) = | 1.30e+03 (1.02e-01) = | 1.30e+03 (2.45e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (7.11e-02) | 1.40e+03 (4.39e-01) = | 1.40e+03 (8.15e-02) = | 1.40e+03 (8.04e-02) = | 1.40e+03 (2.93e-01) = | 1.40e+03 (8.05e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.50e+03 (4.07e+00) | 1.51e+03 (2.43e+00) + | 1.50e+03 (2.16e+00) = | 1.50e+03 (1.13e+00) = | 1.50e+03 (2.07e+00) = | 1.51e+03 (2.88e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (6.90e-01) | 1.61e+03 (7.56e-01) = | 1.61e+03 (8.49e-01) = | 1.61e+03 (8.60e-01) = | 1.61e+03 (6.93e-01) = | 1.61e+03 (9.38e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 5.07e+04 (2.12e+04) | 8.77e+04 (9.28e+04) = | 5.33e+04 (3.66e+04) = | 6.74e+04 (5.61e+04) = | 6.03e+04 (8.04e+04) = | 4.52e+04 (1.83e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.46e+04 (1.26e+04) | 7.31e+04 (2.70e+04) + | 4.43e+04 (2.17e+04) = | 6.27e+04 (3.95e+04) + | 7.18e+04 (2.94e+04) + | 4.39e+04 (1.85e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (4.15e+00) | 1.92e+03 (1.09e+01) + | 1.91e+03 (4.05e+00) = | 1.91e+03 (4.71e+00) = | 1.91e+03 (5.22e+00) = | 1.91e+03 (3.18e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 6.61e+04 (9.43e+04) | 4.45e+06 (3.93e+06) + | 1.26e+05 (1.33e+05) = | 2.38e+05 (2.42e+05) + | 4.74e+04 (6.56e+04) = | 7.49e+04 (7.30e+04) = |
| CEC14_F20: Hybrid Function 4_20D | 1.36e+04 (1.52e+04) | 9.40e+04 (5.66e+04) + | 1.60e+04 (1.37e+04) = | 3.29e+04 (2.91e+04) + | 1.80e+04 (1.99e+04) = | 1.26e+04 (1.06e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 1.25e+04 (7.59e+03) | 2.06e+05 (3.33e+05) + | 1.22e+04 (9.67e+03) = | 1.92e+04 (2.37e+04) + | 1.54e+04 (1.33e+04) = | 9.87e+03 (6.48e+03) = |
| CEC14_F22: Hybrid Function 6_20D | 2.27e+03 (2.01e+02) | 2.93e+03 (9.20e+02) + | 2.42e+03 (4.21e+02) = | 2.55e+03 (3.04e+02) + | 2.45e+03 (2.22e+02) = | 2.29e+03 (2.12e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (2.88e+01) | 2.49e+03 (2.86e+01) = | 2.49e+03 (2.88e+01) = | 2.49e+03 (8.47e+00) = | 2.49e+03 (4.55e-13) - | 2.49e+03 (2.88e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (6.05e+00) | 2.60e+03 (3.90e-02) - | 2.62e+03 (7.00e+00) = | 2.62e+03 (5.75e+00) = | 2.61e+03 (1.88e+00) = | 2.62e+03 (7.20e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.70e+03 (3.44e+00) | 2.70e+03 (9.75e-01) - | 2.70e+03 (2.37e+00) = | 2.70e+03 (1.16e+00) - | 2.70e+03 (1.15e+00) - | 2.71e+03 (2.06e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.41e-01) | 2.70e+03 (9.53e-02) = | 2.70e+03 (1.17e-01) = | 2.70e+03 (1.38e-01) = | 2.70e+03 (1.44e-01) = | 2.70e+03 (1.18e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.13e+03 (6.89e+01) | 3.08e+03 (5.55e+01) - | 3.14e+03 (5.70e+01) = | 3.09e+03 (3.30e+01) - | 3.06e+03 (7.08e+01) - | 3.18e+03 (1.10e+02) = |
| CEC14_F28: Composition Function 6_20D | 3.61e+03 (1.37e+02) | 3.52e+03 (2.10e+02) = | 3.58e+03 (1.63e+02) = | 3.55e+03 (2.25e+02) = | 3.60e+03 (1.58e+02) = | 3.62e+03 (1.65e+02) = |
| CEC14_F29: Composition Function 7_20D | 8.83e+03 (5.66e+03) | 1.39e+04 (1.19e+04) = | 9.10e+03 (8.10e+03) = | 7.07e+03 (1.41e+04) = | 6.17e+03 (4.67e+03) = | 7.94e+03 (3.52e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (2.84e-14) | 4.93e+07 (5.53e+07) + | 2.00e+02 (1.33e-09) + | 3.98e+02 (2.12e+03) + | 2.00e+02 (0.00e+00) = | 2.00e+02 (9.90e-10) + |
| CEC14_F30: Composition Function 8_20D | 5.65e+04 (6.40e+04) | 1.83e+05 (3.64e+05) + | 8.34e+04 (7.49e+04) = | 1.52e+05 (1.91e+05) = | 4.52e+04 (4.60e+04) = | 5.55e+04 (6.27e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 5.25e+02 (5.38e+02) | 3.51e+03 (2.80e+03) + | 9.32e+02 (1.17e+03) = | 2.79e+03 (2.23e+03) + | 1.14e+03 (2.04e+03) = | 5.51e+02 (6.65e+02) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.16e+02 (1.65e+01) | 4.43e+02 (2.77e+01) + | 4.17e+02 (5.34e+00) = | 4.51e+02 (5.42e+01) + | 4.23e+02 (4.96e+00) + | 4.16e+02 (5.05e+00) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (1.40e-01) | 5.21e+02 (6.62e-02) + | 5.21e+02 (1.58e-01) = | 5.21e+02 (8.02e-02) + | 5.21e+02 (1.17e-01) + | 5.21e+02 (1.05e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.05e+02 (2.84e+00) | 6.03e+02 (1.82e+00) - | 6.07e+02 (2.54e+00) = | 6.03e+02 (2.03e+00) - | 6.03e+02 (2.36e+00) - | 6.06e+02 (2.62e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (2.40e-02) | 7.02e+02 (9.21e-01) + | 7.00e+02 (3.81e-02) = | 7.00e+02 (1.48e-02) = | 7.00e+02 (2.57e-02) = | 7.00e+02 (2.82e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.33e+02 (1.27e+01) | 8.25e+02 (1.42e+01) = | 8.33e+02 (1.04e+01) = | 8.25e+02 (9.82e+00) = | 8.21e+02 (8.71e+00) - | 8.32e+02 (1.21e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.29e+02 (9.45e+00) | 9.27e+02 (1.52e+01) = | 9.36e+02 (8.71e+00) = | 9.27e+02 (1.22e+01) = | 9.26e+02 (1.14e+01) = | 9.38e+02 (1.17e+01) + |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 13 | 12 | 5 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 9 | 18 | 3 |
| ILSM-noMem | 3 | 22 | 5 |
| ILSM-noUpd | 3 | 27 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.417 |
| ILSMGWO | 3.183 |
| ILSM-noUpd | 3.4 |
| ILSM-lin | 3.6 |
| ILSM-lin-noMem | 3.767 |
| GWO | 4.633 |

Friedman chi2 = 22.73, p = 0.0003799; Iman-Davenport F = 5.18, p = 0.0002104; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.7667 | -1.587 | 0.1125 | 0.4499 | False |
| ILSM-noUpd | 0.2167 | 0.4485 | 0.6538 | 0.7767 | False |
| ILSM-lin | 0.4167 | 0.8626 | 0.3884 | 0.7767 | False |
| ILSM-lin-noMem | 0.5833 | 1.208 | 0.2272 | 0.6816 | False |
| GWO | 1.45 | 3.002 | 0.002684 | 0.01342 | True |
