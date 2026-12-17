# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 3.73e+03 (2.04e+03) | 2.29e+03 (7.89e+02) = | 1.71e+03 (9.17e+02) - | 1.76e+03 (8.20e+02) - | 1.48e+03 (4.72e+02) - | 1.58e+03 (4.75e+02) - |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 4.28e+03 (2.66e+03) | 2.72e+03 (2.24e+03) = | 2.04e+03 (7.13e+02) = | 2.23e+03 (2.00e+03) = | 2.40e+03 (1.57e+03) = | 2.02e+03 (5.80e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (4.41e-01) | 1.20e+03 (3.10e-01) = | 1.20e+03 (5.03e-01) = | 1.20e+03 (4.02e-01) = | 1.20e+03 (2.76e-01) = | 1.20e+03 (4.66e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.09e-01) | 1.30e+03 (1.05e-01) - | 1.30e+03 (1.78e-01) = | 1.30e+03 (1.20e-01) - | 1.30e+03 (6.46e-02) - | 1.30e+03 (1.45e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (9.92e-02) | 1.40e+03 (3.60e-01) = | 1.40e+03 (1.18e-01) = | 1.40e+03 (3.16e-01) = | 1.40e+03 (2.96e-01) = | 1.40e+03 (8.55e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.50e+03 (5.13e+00) | 1.51e+03 (3.69e+00) = | 1.50e+03 (1.83e+00) = | 1.50e+03 (4.08e+00) = | 1.50e+03 (4.22e+00) = | 1.50e+03 (1.43e+00) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (7.27e-01) | 1.61e+03 (5.33e-01) = | 1.61e+03 (6.28e-01) = | 1.61e+03 (6.26e-01) = | 1.61e+03 (5.46e-01) = | 1.61e+03 (8.82e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 6.12e+04 (5.60e+04) | 8.67e+04 (9.70e+04) = | 6.38e+04 (5.35e+04) = | 9.09e+04 (5.95e+04) = | 5.82e+04 (6.68e+04) = | 5.09e+04 (5.04e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.42e+04 (2.27e+04) | 8.87e+04 (2.37e+04) + | 4.69e+04 (2.25e+04) = | 9.09e+04 (2.84e+04) + | 8.32e+04 (3.04e+04) + | 4.52e+04 (2.29e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (2.37e+00) | 1.93e+03 (5.66e+01) + | 1.91e+03 (3.61e+00) = | 1.91e+03 (6.82e+00) = | 1.91e+03 (5.25e+00) = | 1.91e+03 (3.94e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 1.54e+05 (1.99e+05) | 5.11e+06 (4.77e+06) + | 1.85e+05 (2.56e+05) = | 3.53e+05 (3.66e+05) = | 1.20e+05 (2.61e+05) = | 2.03e+05 (1.92e+05) = |
| CEC14_F20: Hybrid Function 4_20D | 2.01e+04 (1.34e+04) | 9.78e+04 (5.68e+04) + | 2.64e+04 (1.85e+04) = | 5.50e+04 (2.98e+04) + | 3.55e+04 (1.35e+04) = | 2.31e+04 (1.45e+04) = |
| CEC14_F21: Hybrid Function 5_20D | 1.83e+04 (1.29e+04) | 3.18e+05 (3.53e+05) + | 1.90e+04 (2.18e+04) = | 3.62e+04 (3.01e+04) + | 2.93e+04 (2.04e+04) = | 1.82e+04 (1.57e+04) = |
| CEC14_F22: Hybrid Function 6_20D | 2.32e+03 (2.69e+02) | 3.59e+03 (1.67e+03) + | 2.38e+03 (3.06e+02) = | 2.50e+03 (4.37e+02) = | 2.41e+03 (3.42e+02) = | 2.36e+03 (2.26e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.52e+03 (2.88e+01) | 2.52e+03 (2.83e+01) = | 2.49e+03 (2.88e+01) = | 2.50e+03 (2.79e+01) = | 2.49e+03 (2.88e+01) = | 2.49e+03 (2.88e+01) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (4.94e+00) | 2.60e+03 (9.46e+00) - | 2.62e+03 (5.15e+00) = | 2.62e+03 (4.76e+00) = | 2.61e+03 (1.66e+00) = | 2.62e+03 (6.43e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.70e+03 (2.48e+00) | 2.70e+03 (7.54e-01) = | 2.70e+03 (2.66e+00) = | 2.70e+03 (3.32e-01) = | 2.70e+03 (5.31e-01) - | 2.71e+03 (2.11e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (1.68e-01) | 2.70e+03 (5.74e-02) = | 2.70e+03 (1.41e-01) = | 2.70e+03 (1.43e-01) = | 2.70e+03 (6.65e-02) = | 2.70e+03 (1.01e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.10e+03 (1.55e+01) | 3.10e+03 (1.56e+01) = | 3.10e+03 (6.03e+01) = | 3.10e+03 (2.12e+01) = | 3.10e+03 (5.12e+01) = | 3.10e+03 (7.87e+01) = |
| CEC14_F28: Composition Function 6_20D | 3.51e+03 (1.64e+02) | 3.50e+03 (8.96e+01) = | 3.51e+03 (1.38e+02) = | 3.49e+03 (1.74e+02) = | 3.50e+03 (1.17e+02) = | 3.55e+03 (1.41e+02) = |
| CEC14_F29: Composition Function 7_20D | 9.81e+03 (8.89e+03) | 8.61e+03 (1.08e+04) = | 8.40e+03 (7.92e+03) = | 8.92e+03 (1.32e+04) = | 9.04e+03 (1.22e+04) = | 9.08e+03 (9.47e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.23e+02 (4.24e+01) | 4.99e+07 (5.26e+07) + | 2.36e+03 (6.66e+03) + | 6.77e+04 (1.03e+05) + | 2.05e+02 (3.63e+01) = | 9.03e+02 (6.06e+03) + |
| CEC14_F30: Composition Function 8_20D | 8.09e+04 (7.87e+04) | 1.54e+05 (1.94e+05) = | 1.79e+05 (1.38e+05) = | 3.06e+05 (1.04e+06) + | 7.36e+04 (5.03e+04) = | 1.01e+05 (9.49e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 2.16e+03 (2.98e+03) | 3.24e+03 (3.00e+03) = | 1.88e+03 (2.33e+03) = | 3.49e+03 (2.91e+03) = | 1.98e+03 (2.22e+03) = | 2.03e+03 (2.50e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.20e+02 (1.25e+01) | 4.44e+02 (6.82e+01) + | 4.21e+02 (2.06e+01) = | 4.34e+02 (5.32e+01) + | 4.24e+02 (1.01e+01) = | 4.20e+02 (1.20e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.21e+02 (8.70e-02) | 5.21e+02 (9.90e-02) + | 5.21e+02 (1.01e-01) = | 5.21e+02 (1.05e-01) + | 5.21e+02 (7.79e-02) + | 5.21e+02 (1.24e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.04e+02 (2.34e+00) | 6.04e+02 (2.00e+00) = | 6.05e+02 (1.56e+00) = | 6.03e+02 (2.20e+00) = | 6.01e+02 (1.34e+00) - | 6.05e+02 (2.80e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (2.34e-02) | 7.01e+02 (8.58e-01) + | 7.00e+02 (1.67e-02) = | 7.00e+02 (1.41e-01) + | 7.00e+02 (2.15e-02) = | 7.00e+02 (2.59e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.20e+02 (6.71e+00) | 8.25e+02 (3.62e+01) = | 8.26e+02 (1.17e+01) = | 8.21e+02 (1.30e+01) = | 8.17e+02 (5.82e+00) = | 8.26e+02 (1.17e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.25e+02 (8.71e+00) | 9.32e+02 (2.47e+01) = | 9.27e+02 (7.71e+00) = | 9.25e+02 (1.47e+01) = | 9.22e+02 (1.36e+01) = | 9.29e+02 (1.47e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 10 | 18 | 2 |
| ILSM-lin | 1 | 28 | 1 |
| ILSM-lin-noMem | 8 | 20 | 2 |
| ILSM-noMem | 2 | 24 | 4 |
| ILSM-noUpd | 1 | 28 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.467 |
| ILSM-lin | 3.333 |
| ILSMGWO | 3.333 |
| ILSM-noUpd | 3.467 |
| ILSM-lin-noMem | 3.867 |
| GWO | 4.533 |

Friedman chi2 = 19.94, p = 0.001281; Iman-Davenport F = 4.447, p = 0.0008474; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.8667 | -1.794 | 0.07279 | 0.2911 | False |
| ILSM-lin | 0 | 0 | 1 | 1 | False |
| ILSM-noUpd | 0.1333 | 0.276 | 0.7825 | 1 | False |
| ILSM-lin-noMem | 0.5333 | 1.104 | 0.2695 | 0.8086 | False |
| GWO | 1.2 | 2.484 | 0.01298 | 0.06491 | False |
