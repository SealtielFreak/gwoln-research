# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_20D | 1.79e+03 (5.04e+02) | 2.05e+03 (5.45e+02) = | 1.81e+03 (7.26e+02) = | 1.87e+03 (5.23e+02) = | 1.88e+03 (6.57e+02) = | 1.99e+03 (6.19e+02) = |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_20D | 2.29e+03 (6.55e+02) | 2.28e+03 (7.16e+02) = | 2.52e+03 (5.17e+02) = | 2.37e+03 (5.62e+02) = | 2.13e+03 (6.74e+02) = | 2.30e+03 (4.20e+02) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_20D | 1.20e+03 (5.13e-01) | 1.20e+03 (5.32e-01) = | 1.20e+03 (6.27e-01) = | 1.20e+03 (1.45e+00) = | 1.20e+03 (9.82e-01) = | 1.20e+03 (1.50e+00) - |
| CEC14_F13: Shifted and Rotated HappyCat Function_20D | 1.30e+03 (1.75e-01) | 1.30e+03 (8.43e-02) = | 1.30e+03 (1.92e-01) = | 1.30e+03 (1.29e-01) = | 1.30e+03 (1.40e-01) = | 1.30e+03 (1.95e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_20D | 1.40e+03 (1.13e-01) | 1.40e+03 (4.17e-01) = | 1.40e+03 (1.03e-01) = | 1.40e+03 (3.50e-01) = | 1.40e+03 (2.76e-01) = | 1.40e+03 (1.20e-01) = |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_20D | 1.51e+03 (4.11e+00) | 1.51e+03 (3.96e+00) = | 1.51e+03 (3.23e+00) = | 1.50e+03 (2.75e+00) = | 1.50e+03 (2.37e+00) - | 1.51e+03 (1.06e+01) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_20D | 1.61e+03 (8.77e-01) | 1.61e+03 (7.72e-01) = | 1.61e+03 (1.10e+00) = | 1.61e+03 (9.36e-01) = | 1.61e+03 (7.46e-01) = | 1.61e+03 (9.38e-01) = |
| CEC14_F17: Hybrid Function 1_20D | 3.70e+04 (4.29e+04) | 8.42e+04 (8.60e+04) + | 6.05e+04 (5.67e+04) = | 6.78e+04 (6.92e+04) = | 4.76e+04 (2.94e+04) = | 5.77e+04 (5.00e+04) = |
| CEC14_F18: Hybrid Function 2_20D | 4.33e+04 (2.46e+04) | 8.71e+04 (2.49e+04) + | 5.03e+04 (2.56e+04) = | 6.50e+04 (4.38e+04) = | 6.27e+04 (4.61e+04) = | 4.95e+04 (2.41e+04) = |
| CEC14_F19: Hybrid Function 3_20D | 1.91e+03 (4.53e+00) | 1.92e+03 (1.13e+01) + | 1.91e+03 (3.93e+00) = | 1.91e+03 (5.76e+00) = | 1.91e+03 (5.63e+00) = | 1.91e+03 (3.83e+00) = |
| CEC14_F1: Rotated High Conditioned Elliptic Function_20D | 4.39e+04 (8.16e+04) | 6.59e+06 (5.62e+06) + | 1.32e+05 (1.57e+05) = | 4.22e+05 (4.25e+05) + | 5.24e+04 (3.55e+04) = | 1.47e+05 (1.20e+05) = |
| CEC14_F20: Hybrid Function 4_20D | 3.80e+03 (3.97e+03) | 1.02e+05 (2.79e+04) + | 8.15e+03 (1.06e+04) = | 4.63e+04 (3.80e+04) + | 1.39e+04 (1.85e+04) + | 1.02e+04 (9.64e+03) + |
| CEC14_F21: Hybrid Function 5_20D | 8.49e+03 (8.44e+03) | 5.24e+05 (1.01e+06) + | 9.62e+03 (8.81e+03) = | 2.07e+04 (2.54e+04) + | 1.29e+04 (1.21e+04) = | 1.04e+04 (8.22e+03) = |
| CEC14_F22: Hybrid Function 6_20D | 2.26e+03 (2.18e+02) | 3.28e+03 (1.29e+03) + | 2.26e+03 (2.23e+02) = | 2.62e+03 (5.40e+02) + | 2.45e+03 (3.29e+02) = | 2.43e+03 (3.18e+02) = |
| CEC14_F23: Composition Function 1_20D | 2.49e+03 (2.88e+01) | 2.50e+03 (2.85e+01) + | 2.49e+03 (2.88e+01) = | 2.49e+03 (2.78e+01) = | 2.49e+03 (5.89e-03) = | 2.49e+03 (5.42e-10) = |
| CEC14_F24: Composition Function 2_20D | 2.62e+03 (7.09e+00) | 2.60e+03 (9.65e-03) - | 2.62e+03 (7.26e+00) = | 2.62e+03 (6.20e+00) = | 2.62e+03 (6.69e+00) = | 2.62e+03 (5.80e+00) = |
| CEC14_F25: Composition Function 3_20D | 2.71e+03 (3.98e+00) | 2.70e+03 (7.29e-01) - | 2.71e+03 (3.57e+00) = | 2.70e+03 (1.02e+00) = | 2.70e+03 (6.38e-01) - | 2.71e+03 (3.86e+00) = |
| CEC14_F26: Composition Function 4_20D | 2.70e+03 (2.04e-01) | 2.70e+03 (6.60e-02) = | 2.70e+03 (2.18e-01) = | 2.70e+03 (1.50e-01) = | 2.70e+03 (1.70e-01) = | 2.70e+03 (1.24e-01) = |
| CEC14_F27: Composition Function 5_20D | 3.19e+03 (9.58e+01) | 3.08e+03 (5.94e+01) - | 3.21e+03 (1.15e+02) = | 3.14e+03 (7.27e+01) = | 3.13e+03 (9.31e+01) = | 3.25e+03 (1.02e+02) + |
| CEC14_F28: Composition Function 6_20D | 3.68e+03 (1.42e+02) | 3.67e+03 (1.46e+02) = | 3.70e+03 (1.56e+02) = | 3.83e+03 (2.62e+02) = | 3.83e+03 (2.98e+02) = | 3.75e+03 (2.53e+02) = |
| CEC14_F29: Composition Function 7_20D | 7.76e+03 (5.69e+03) | 1.40e+04 (1.87e+04) = | 7.01e+03 (3.91e+03) = | 9.54e+03 (1.37e+04) = | 6.29e+03 (6.52e+03) = | 8.29e+03 (5.27e+03) = |
| CEC14_F2: Rotated Bent Cigar Function_20D | 2.00e+02 (0.00e+00) | 6.59e+07 (8.14e+07) + | 2.00e+02 (5.68e-14) + | 3.75e+02 (4.32e+03) + | 2.00e+02 (0.00e+00) = | 2.00e+02 (2.84e-13) + |
| CEC14_F30: Composition Function 8_20D | 3.24e+04 (2.10e+04) | 1.76e+05 (5.33e+05) + | 3.44e+04 (4.43e+04) = | 5.19e+05 (1.19e+06) + | 7.55e+04 (9.26e+04) = | 4.02e+04 (7.58e+04) = |
| CEC14_F3: Rotated Discus Function_20D | 8.06e+02 (1.65e+03) | 4.99e+03 (3.02e+03) + | 1.50e+03 (2.52e+03) = | 6.30e+03 (6.17e+03) + | 6.62e+02 (8.74e+02) = | 8.47e+02 (1.44e+03) = |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_20D | 4.15e+02 (3.71e+00) | 4.51e+02 (3.21e+01) + | 4.16e+02 (3.77e+00) = | 4.39e+02 (5.75e+01) + | 4.24e+02 (7.17e+00) + | 4.16e+02 (4.02e+00) = |
| CEC14_F5: Shifted and Rotated Ackley’s Function_20D | 5.20e+02 (1.19e-01) | 5.21e+02 (9.24e-02) + | 5.20e+02 (1.69e-01) = | 5.21e+02 (1.50e-01) + | 5.21e+02 (1.39e-01) + | 5.21e+02 (1.29e-01) + |
| CEC14_F6: Shifted and Rotated Weierstrass Function_20D | 6.07e+02 (2.77e+00) | 6.04e+02 (1.95e+00) - | 6.08e+02 (2.88e+00) = | 6.05e+02 (2.50e+00) - | 6.06e+02 (1.88e+00) - | 6.10e+02 (2.54e+00) + |
| CEC14_F7: Shifted and Rotated Griewank’s Function_20D | 7.00e+02 (4.66e-02) | 7.02e+02 (1.59e+00) + | 7.00e+02 (4.00e-02) = | 7.00e+02 (4.53e-02) = | 7.00e+02 (3.63e-02) = | 7.00e+02 (7.68e-02) = |
| CEC14_F8: Shifted Rastrigin’s Function_20D | 8.39e+02 (2.03e+01) | 8.30e+02 (1.53e+01) = | 8.40e+02 (2.22e+01) = | 8.32e+02 (1.29e+01) = | 8.33e+02 (1.52e+01) = | 8.51e+02 (1.77e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_20D | 9.45e+02 (2.51e+01) | 9.37e+02 (1.56e+01) = | 9.44e+02 (1.32e+01) = | 9.36e+02 (9.82e+00) = | 9.36e+02 (2.06e+01) = | 9.44e+02 (2.09e+01) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 14 | 12 | 4 |
| ILSM-lin | 1 | 29 | 0 |
| ILSM-lin-noMem | 9 | 20 | 1 |
| ILSM-noMem | 3 | 24 | 3 |
| ILSM-noUpd | 6 | 23 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.65 |
| ILSM-noMem | 2.717 |
| ILSM-lin | 3.2 |
| ILSM-noUpd | 4.067 |
| ILSM-lin-noMem | 4.133 |
| GWO | 4.233 |

Friedman chi2 = 23.05, p = 0.0003308; Iman-Davenport F = 5.264, p = 0.0001792; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | 0.06667 | 0.138 | 0.8902 | 0.8902 | False |
| ILSM-lin | 0.55 | 1.139 | 0.2549 | 0.5097 | False |
| ILSM-noUpd | 1.417 | 2.933 | 0.003359 | 0.01008 | True |
| ILSM-lin-noMem | 1.483 | 3.071 | 0.002135 | 0.00854 | True |
| GWO | 1.583 | 3.278 | 0.001046 | 0.005231 | True |
