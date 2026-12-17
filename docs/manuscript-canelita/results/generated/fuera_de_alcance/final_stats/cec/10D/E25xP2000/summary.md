# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_10D | 1.19e+03 (4.29e+02) | 1.37e+03 (4.27e+02) = | 1.15e+03 (4.11e+02) = | 1.27e+03 (6.59e+02) = | 1.16e+03 (5.21e+02) = | 1.14e+03 (2.08e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_10D | 2.05e+03 (7.96e+02) | 1.77e+03 (9.97e+02) = | 1.64e+03 (8.77e+02) = | 1.61e+03 (9.18e+02) = | 1.90e+03 (9.63e+02) = | 1.82e+03 (7.37e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_10D | 1.20e+03 (3.81e-01) | 1.20e+03 (2.29e-01) = | 1.20e+03 (3.21e-01) = | 1.20e+03 (4.70e-01) = | 1.20e+03 (3.46e-01) = | 1.20e+03 (3.66e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_10D | 1.30e+03 (7.14e-02) | 1.30e+03 (6.29e-02) = | 1.30e+03 (9.06e-02) = | 1.30e+03 (8.43e-02) - | 1.30e+03 (5.87e-02) = | 1.30e+03 (6.50e-02) = |
| CEC14_F14: Shifted and Rotated HGBat Function_10D | 1.40e+03 (9.41e-02) | 1.40e+03 (9.81e-02) = | 1.40e+03 (1.29e-01) = | 1.40e+03 (1.15e-01) = | 1.40e+03 (4.81e-02) = | 1.40e+03 (9.70e-02) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_10D | 1.50e+03 (1.03e+00) | 1.50e+03 (6.39e-01) = | 1.50e+03 (1.14e+00) = | 1.50e+03 (1.04e+00) = | 1.50e+03 (1.02e+00) = | 1.50e+03 (8.66e-01) = |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_10D | 1.60e+03 (5.46e-01) | 1.60e+03 (6.71e-01) = | 1.60e+03 (4.32e-01) = | 1.60e+03 (5.81e-01) = | 1.60e+03 (4.69e-01) = | 1.60e+03 (5.74e-01) = |
| CEC14_F17: Hybrid Function 1_10D | 5.34e+03 (2.53e+03) | 1.06e+04 (5.44e+03) + | 4.70e+03 (3.92e+03) = | 9.87e+03 (5.88e+03) + | 8.06e+03 (6.73e+03) = | 5.54e+03 (4.01e+03) = |
| CEC14_F18: Hybrid Function 2_10D | 2.18e+03 (2.49e+03) | 3.12e+04 (1.93e+04) + | 2.75e+03 (1.43e+03) = | 3.00e+03 (1.91e+03) = | 3.12e+03 (2.00e+03) = | 2.28e+03 (2.09e+03) = |
| CEC14_F19: Hybrid Function 3_10D | 1.91e+03 (4.51e+00) | 1.91e+03 (6.66e+00) + | 1.91e+03 (4.49e+00) = | 1.91e+03 (5.67e+00) = | 1.91e+03 (6.82e+00) = | 1.91e+03 (9.11e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_10D | 2.53e+04 (3.01e+04) | 4.95e+05 (4.90e+05) + | 3.38e+04 (4.18e+04) = | 6.85e+04 (6.78e+04) = | 5.38e+04 (8.17e+04) = | 3.52e+04 (3.44e+04) = |
| CEC14_F20: Hybrid Function 4_10D | 8.99e+03 (6.21e+03) | 2.62e+04 (2.37e+04) + | 9.96e+03 (8.17e+03) = | 1.55e+04 (1.53e+04) = | 1.04e+04 (1.67e+04) = | 9.48e+03 (6.63e+03) = |
| CEC14_F21: Hybrid Function 5_10D | 2.37e+03 (3.05e+02) | 6.69e+03 (3.44e+03) + | 2.41e+03 (3.14e+02) = | 2.38e+03 (2.60e+02) = | 2.32e+03 (2.59e+02) = | 2.36e+03 (2.97e+02) = |
| CEC14_F22: Hybrid Function 6_10D | 2.22e+03 (2.17e+02) | 2.23e+03 (2.17e+02) = | 2.22e+03 (2.17e+02) = | 2.22e+03 (2.16e+02) = | 2.22e+03 (2.17e+02) = | 2.22e+03 (2.17e+02) = |
| CEC14_F23: Composition Function 1_10D | 2.54e+03 (3.28e-08) | 2.54e+03 (4.01e+00) = | 2.54e+03 (5.84e-08) = | 2.54e+03 (5.34e-06) + | 2.54e+03 (1.40e-08) = | 2.54e+03 (2.63e-08) = |
| CEC14_F24: Composition Function 2_10D | 2.52e+03 (6.68e+00) | 2.52e+03 (1.55e+01) = | 2.52e+03 (6.48e+00) = | 2.51e+03 (6.18e+00) = | 2.51e+03 (6.68e+00) = | 2.52e+03 (5.02e+00) = |
| CEC14_F25: Composition Function 3_10D | 2.70e+03 (1.18e-01) | 2.70e+03 (4.31e-01) = | 2.70e+03 (1.69e-01) = | 2.70e+03 (2.49e-01) = | 2.70e+03 (1.49e-01) = | 2.70e+03 (2.81e-01) = |
| CEC14_F26: Composition Function 4_10D | 2.70e+03 (7.99e-02) | 2.70e+03 (7.41e-02) = | 2.70e+03 (8.59e-02) = | 2.70e+03 (5.06e-02) - | 2.70e+03 (6.21e-02) - | 2.70e+03 (6.23e-02) = |
| CEC14_F27: Composition Function 5_10D | 3.10e+03 (3.96e+02) | 3.10e+03 (3.98e+02) = | 2.90e+03 (3.96e+02) = | 3.10e+03 (3.96e+02) = | 3.10e+03 (3.97e+02) = | 2.71e+03 (3.96e+02) = |
| CEC14_F28: Composition Function 6_10D | 3.18e+03 (5.29e+00) | 3.18e+03 (1.12e+02) = | 3.18e+03 (1.05e+01) = | 3.18e+03 (1.07e+02) = | 3.18e+03 (1.04e+02) = | 3.18e+03 (8.19e+01) = |
| CEC14_F29: Composition Function 7_10D | 5.31e+06 (8.11e+05) | 5.31e+06 (4.05e+02) + | 5.31e+06 (8.11e+05) = | 5.31e+06 (4.24e+05) = | 5.31e+06 (1.38e-06) = | 5.31e+06 (8.11e+05) = |
| CEC14_F2: Rotated Bent Cigar Function_10D | 1.28e+03 (2.54e+03) | 1.91e+05 (1.28e+05) + | 9.04e+02 (3.34e+03) = | 1.25e+03 (3.30e+03) = | 8.63e+02 (3.76e+03) = | 1.24e+03 (2.23e+03) = |
| CEC14_F30: Composition Function 8_10D | 3.15e+04 (5.19e+04) | 7.57e+04 (5.48e+04) + | 1.37e+04 (5.16e+04) = | 5.60e+04 (7.08e+04) = | 5.01e+04 (5.40e+04) = | 2.22e+04 (5.62e+04) = |
| CEC14_F3: Rotated Discus Function_10D | 9.63e+02 (1.11e+03) | 8.88e+02 (6.87e+02) = | 7.04e+02 (1.08e+03) = | 6.49e+02 (4.66e+02) = | 7.42e+02 (8.09e+02) = | 9.47e+02 (1.22e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_10D | 4.35e+02 (3.01e+01) | 4.35e+02 (6.78e-01) + | 4.35e+02 (1.67e+01) = | 4.35e+02 (1.74e+01) = | 4.35e+02 (1.27e+01) = | 4.35e+02 (2.99e+01) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_10D | 5.20e+02 (9.05e-02) | 5.20e+02 (8.93e-02) = | 5.20e+02 (7.98e-02) = | 5.20e+02 (9.61e-02) = | 5.20e+02 (8.58e-02) = | 5.20e+02 (1.15e-01) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_10D | 6.02e+02 (1.05e+00) | 6.01e+02 (1.36e+00) = | 6.02e+02 (1.71e+00) = | 6.01e+02 (9.93e-01) = | 6.00e+02 (8.72e-01) - | 6.02e+02 (1.47e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_10D | 7.00e+02 (1.34e-01) | 7.01e+02 (1.74e-01) + | 7.00e+02 (5.42e-02) = | 7.00e+02 (7.53e-02) = | 7.00e+02 (8.44e-02) = | 7.00e+02 (8.50e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_10D | 8.04e+02 (3.94e+00) | 8.14e+02 (1.66e+01) + | 8.04e+02 (2.74e+00) = | 8.08e+02 (6.58e+00) = | 8.06e+02 (4.02e+00) = | 8.05e+02 (3.73e+00) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_10D | 9.10e+02 (1.09e+01) | 9.12e+02 (1.96e+01) = | 9.10e+02 (8.84e+00) = | 9.10e+02 (6.98e+00) = | 9.07e+02 (5.72e+00) = | 9.08e+02 (6.09e+00) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 12 | 18 | 0 |
| ILSM-lin | 0 | 30 | 0 |
| ILSM-lin-noMem | 2 | 26 | 2 |
| ILSM-noMem | 0 | 28 | 2 |
| ILSM-noUpd | 0 | 30 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 2.567 |
| ILSM-lin | 2.8 |
| ILSM-noUpd | 3.233 |
| ILSMGWO | 3.667 |
| ILSM-lin-noMem | 3.8 |
| GWO | 4.933 |

Friedman chi2 = 30.9, p = 9.824e-06; Iman-Davenport F = 7.522, p = 2.634e-06; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -1.1 | -2.277 | 0.02277 | 0.09109 | False |
| ILSM-lin | -0.8667 | -1.794 | 0.07279 | 0.2184 | False |
| ILSM-noUpd | -0.4333 | -0.8971 | 0.3697 | 0.7393 | False |
| ILSM-lin-noMem | 0.1333 | 0.276 | 0.7825 | 0.7825 | False |
| GWO | 1.267 | 2.622 | 0.008735 | 0.04368 | True |
