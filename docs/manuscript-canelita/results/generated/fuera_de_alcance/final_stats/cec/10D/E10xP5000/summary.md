# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.76e+03 (3.83e+02) | 1.93e+03 (6.20e+02) = | 1.66e+03 (6.00e+02) = | 1.95e+03 (6.50e+02) = | 1.59e+03 (6.98e+02) = | 1.72e+03 (5.37e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 2.19e+03 (4.32e+02) | 2.42e+03 (3.38e+02) = | 2.27e+03 (6.40e+02) = | 2.17e+03 (5.73e+02) = | 2.11e+03 (5.55e+02) = | 2.19e+03 (5.09e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (3.49e-01) | 1.20e+03 (4.46e-01) = | 1.20e+03 (2.70e-01) = | 1.20e+03 (2.79e-01) = | 1.20e+03 (4.15e-01) = | 1.20e+03 (3.43e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (8.74e-02) | 1.30e+03 (4.77e-02) = | 1.30e+03 (7.77e-02) = | 1.30e+03 (8.11e-02) - | 1.30e+03 (5.61e-02) - | 1.30e+03 (5.12e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (1.18e-01) | 1.40e+03 (1.13e-01) = | 1.40e+03 (1.82e-01) = | 1.40e+03 (2.02e-01) = | 1.40e+03 (1.21e-01) = | 1.40e+03 (1.24e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (1.10e+00) | 1.50e+03 (6.10e-01) = | 1.50e+03 (9.83e-01) = | 1.50e+03 (8.99e-01) = | 1.50e+03 (5.70e-01) = | 1.50e+03 (9.74e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (4.53e-01) | 1.60e+03 (6.19e-01) = | 1.60e+03 (4.61e-01) = | 1.60e+03 (4.25e-01) = | 1.60e+03 (6.64e-01) = | 1.60e+03 (6.26e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 9.95e+03 (6.96e+03) | 1.16e+04 (8.34e+03) = | 1.01e+04 (4.91e+03) = | 1.38e+04 (9.23e+03) = | 9.31e+03 (9.56e+03) = | 9.68e+03 (5.84e+03) = |
| CEC14_F18: Hybrid Function 2_10D | 4.37e+03 (2.44e+03) | 2.93e+04 (2.05e+04) + | 7.14e+03 (4.32e+03) = | 1.23e+04 (9.51e+03) + | 5.02e+03 (5.10e+03) = | 5.32e+03 (3.59e+03) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (7.01e+00) | 1.91e+03 (7.87e+00) = | 1.91e+03 (8.20e+00) = | 1.91e+03 (4.47e+00) = | 1.91e+03 (2.32e+00) = | 1.91e+03 (4.44e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 2.04e+05 (2.91e+05) | 6.98e+05 (1.10e+06) + | 3.75e+05 (6.31e+05) = | 3.26e+05 (4.74e+05) = | 1.96e+05 (1.83e+05) = | 2.04e+05 (3.63e+05) = |
| CEC14_F20: Hybrid Function 4_10D | 1.54e+04 (9.39e+03) | 2.49e+04 (1.81e+04) + | 1.41e+04 (9.82e+03) = | 2.12e+04 (1.78e+04) = | 1.98e+04 (1.56e+04) = | 1.40e+04 (9.22e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.86e+03 (5.11e+02) | 1.03e+04 (9.00e+03) + | 3.28e+03 (2.18e+03) = | 3.65e+03 (3.30e+03) = | 3.30e+03 (2.14e+03) = | 2.89e+03 (1.54e+03) = |
| CEC14_F22: Hybrid Function 6_10D | 2.23e+03 (2.17e+02) | 2.34e+03 (2.17e+02) = | 2.44e+03 (2.18e+02) = | 2.44e+03 (2.18e+02) = | 2.44e+03 (2.17e+02) = | 2.26e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (4.76e-03) | 2.54e+03 (5.63e-03) = | 2.54e+03 (1.88e-02) = | 2.54e+03 (1.12e-02) = | 2.54e+03 (2.72e-03) = | 2.54e+03 (5.03e-03) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (9.67e+00) | 2.52e+03 (1.70e+01) = | 2.52e+03 (8.04e+00) = | 2.52e+03 (1.36e+01) = | 2.52e+03 (1.41e+01) = | 2.52e+03 (8.55e+00) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (2.76e-01) | 2.70e+03 (4.09e-01) = | 2.70e+03 (4.39e-01) = | 2.70e+03 (4.63e-01) = | 2.70e+03 (2.37e-01) = | 2.70e+03 (3.17e-01) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (6.76e-02) | 2.70e+03 (6.76e-02) = | 2.70e+03 (8.41e-02) = | 2.70e+03 (5.08e-02) = | 2.70e+03 (5.96e-02) = | 2.70e+03 (7.00e-02) = |
| CEC14_F27: Composition Function 5_10D | 2.70e+03 (1.37e+00) | 2.70e+03 (2.62e+00) = | 2.71e+03 (2.09e+00) = | 2.70e+03 (2.24e+00) = | 2.70e+03 (2.00e+00) = | 2.70e+03 (2.30e+00) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (1.07e+02) | 3.28e+03 (1.22e+02) = | 3.18e+03 (2.60e+01) = | 3.25e+03 (1.25e+02) = | 3.25e+03 (1.15e+02) = | 3.18e+03 (9.93e+01) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (8.11e+05) | 5.31e+06 (4.89e+05) + | 5.31e+06 (8.09e+05) = | 5.31e+06 (2.83e+05) = | 5.31e+06 (4.89e+05) = | 5.31e+06 (7.97e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 1.67e+04 (2.15e+04) | 8.22e+05 (6.25e+05) + | 2.37e+04 (2.96e+04) = | 3.21e+04 (5.46e+04) = | 1.37e+04 (1.72e+04) = | 1.65e+04 (1.09e+04) = |
| CEC14_F30: Composition Function 8_10D | 3.99e+04 (8.14e+04) | 1.26e+05 (2.11e+05) + | 5.38e+04 (1.02e+05) = | 8.18e+04 (1.22e+05) = | 4.97e+04 (7.45e+04) = | 6.60e+04 (1.24e+05) = |
| CEC14_F3: Rotated Discus Function_10D | 1.46e+03 (1.12e+03) | 1.46e+03 (1.76e+03) = | 1.74e+03 (1.62e+03) = | 1.48e+03 (1.10e+03) = | 1.04e+03 (1.07e+03) = | 1.40e+03 (1.44e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (2.86e-01) | 4.35e+02 (5.27e-01) = | 4.35e+02 (6.85e+00) = | 4.35e+02 (5.40e-01) = | 4.35e+02 (1.28e+01) = | 4.35e+02 (1.64e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (1.08e-01) | 5.20e+02 (9.49e-02) = | 5.20e+02 (8.32e-02) = | 5.20e+02 (1.26e-01) = | 5.20e+02 (9.70e-02) = | 5.20e+02 (9.38e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.21e+00) | 6.02e+02 (1.36e+00) = | 6.02e+02 (1.15e+00) = | 6.02e+02 (1.29e+00) = | 6.01e+02 (1.18e+00) = | 6.02e+02 (1.32e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.01e+02 (3.22e-01) | 7.01e+02 (1.51e-01) + | 7.01e+02 (2.62e-01) = | 7.01e+02 (2.83e-01) = | 7.01e+02 (2.19e-01) = | 7.00e+02 (3.42e-01) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.08e+02 (8.53e+00) | 8.23e+02 (1.70e+01) + | 8.09e+02 (6.45e+00) = | 8.10e+02 (1.34e+01) = | 8.09e+02 (7.26e+00) = | 8.07e+02 (5.48e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.12e+02 (1.14e+01) | 9.16e+02 (1.71e+01) = | 9.16e+02 (1.10e+01) = | 9.15e+02 (1.42e+01) = | 9.16e+02 (1.98e+01) = | 9.13e+02 (1.78e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 9 | 21 | 0 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 1 | 28 | 1 |
| ILSM-noMem | 0 | 29 | 1 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.533 |
| ILSM-noUpd | 3 |
| ILSMGWO | 3.067 |
| ILSM-lin | 3.633 |
| ILSM-lin-noMem | 3.9 |
| GWO | 4.867 |

Friedman chi2 = 29.3, p = 2.029e-05; Iman-Davenport F = 7.038, p = 6.433e-06; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.5333 | -1.104 | 0.2695 | 0.7223 | False |
| ILSM-noUpd | -0.06667 | -0.138 | 0.8902 | 0.8902 | False |
| ILSM-lin | 0.5667 | 1.173 | 0.2408 | 0.7223 | False |
| ILSM-lin-noMem | 0.8333 | 1.725 | 0.0845 | 0.338 | False |
| GWO | 1.8 | 3.726 | 0.0001943 | 0.0009713 | True |
