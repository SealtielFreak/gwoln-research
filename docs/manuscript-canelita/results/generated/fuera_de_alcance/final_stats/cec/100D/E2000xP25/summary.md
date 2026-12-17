# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| CEC14_F10: Shifted Schwefel’s Function_100D | 1.35e+04 (1.95e+03) | 1.51e+04 (1.98e+03) + | 1.35e+04 (1.39e+03) = | 1.72e+04 (1.92e+03) + | 1.54e+04 (1.05e+03) + | 1.52e+04 (1.90e+03) + |
| CEC14_F11: Shifted and Rotated Schwefel’s Function_100D | 3.11e+04 (1.67e+04) | 2.51e+04 (1.61e+04) = | 3.11e+04 (1.34e+04) = | 2.38e+04 (4.01e+03) = | 2.43e+04 (1.39e+04) = | 1.82e+04 (2.17e+03) = |
| CEC14_F12: Shifted and Rotated Katsuura Function_100D | 1.20e+03 (2.40e-01) | 1.20e+03 (4.44e-01) = | 1.20e+03 (2.06e-01) = | 1.20e+03 (4.24e-01) = | 1.20e+03 (4.35e-01) = | 1.20e+03 (2.75e-01) = |
| CEC14_F13: Shifted and Rotated HappyCat Function_100D | 1.30e+03 (1.26e-01) | 1.30e+03 (1.67e+00) + | 1.30e+03 (1.81e-01) = | 1.30e+03 (9.28e-01) + | 1.30e+03 (1.49e+00) + | 1.30e+03 (2.41e-01) = |
| CEC14_F14: Shifted and Rotated HGBat Function_100D | 1.40e+03 (7.47e-02) | 1.49e+03 (4.84e+01) + | 1.40e+03 (5.98e-01) = | 1.64e+03 (1.21e+02) + | 1.50e+03 (5.14e+01) + | 1.45e+03 (4.41e+01) + |
| CEC14_F15: Shifted and Rotated Expanded Griewank’s plus Rosenbrock’s Function_100D | 3.46e+03 (1.45e+03) | 1.44e+04 (1.78e+04) + | 3.61e+03 (2.40e+03) = | 8.90e+05 (1.03e+06) + | 2.62e+05 (3.11e+05) + | 3.12e+04 (2.86e+04) + |
| CEC14_F16: Shifted and Rotated Expanded Scaffer’s F6 Function_100D | 1.65e+03 (5.98e-01) | 1.65e+03 (4.93e-01) = | 1.65e+03 (1.46e+00) = | 1.65e+03 (1.25e+00) = | 1.65e+03 (4.18e-01) = | 1.65e+03 (7.97e-01) = |
| CEC14_F17: Hybrid Function 1_100D | 2.00e+06 (1.14e+06) | 1.63e+07 (7.39e+06) + | 3.30e+06 (1.82e+06) + | 4.52e+07 (4.48e+07) + | 2.32e+07 (8.05e+06) + | 7.39e+06 (3.75e+06) + |
| CEC14_F18: Hybrid Function 2_100D | 2.85e+05 (6.02e+04) | 9.55e+05 (1.16e+06) + | 3.03e+05 (5.96e+04) = | 4.26e+07 (7.12e+07) + | 5.93e+05 (5.56e+05) + | 3.12e+05 (7.39e+04) = |
| CEC14_F19: Hybrid Function 3_100D | 2.14e+03 (1.35e+02) | 1.05e+04 (5.53e+04) + | 2.18e+03 (2.61e+02) = | 7.91e+05 (1.65e+06) + | 3.65e+04 (3.09e+05) + | 2.60e+03 (3.14e+03) + |
| CEC14_F1: Rotated High Conditioned Elliptic Function_100D | 5.11e+07 (3.34e+07) | 3.25e+08 (1.49e+08) + | 9.04e+07 (3.20e+07) + | 6.09e+08 (2.39e+08) + | 3.78e+08 (1.84e+08) + | 1.60e+08 (9.18e+07) + |
| CEC14_F20: Hybrid Function 4_100D | 2.94e+05 (6.64e+04) | 1.47e+06 (8.89e+06) + | 3.58e+05 (7.59e+04) + | 7.67e+09 (2.18e+10) + | 6.06e+07 (5.51e+08) + | 4.02e+05 (1.36e+05) + |
| CEC14_F21: Hybrid Function 5_100D | 4.42e+06 (4.00e+06) | 2.81e+07 (2.01e+07) + | 8.95e+06 (5.34e+06) + | 1.65e+08 (1.38e+08) + | 6.34e+07 (6.89e+07) + | 1.53e+07 (6.08e+06) + |
| CEC14_F22: Hybrid Function 6_100D | 8.22e+03 (1.45e+03) | 1.01e+04 (2.20e+03) + | 9.17e+03 (1.54e+03) = | 1.93e+04 (1.18e+06) + | 1.12e+04 (2.43e+03) + | 1.09e+04 (1.46e+03) + |
| CEC14_F23: Composition Function 1_100D | 2.51e+03 (9.25e+00) | 2.50e+03 (4.55e-13) - | 2.52e+03 (1.15e+01) + | 2.65e+03 (5.19e+01) + | 2.60e+03 (4.34e+01) + | 2.54e+03 (2.20e+01) + |
| CEC14_F24: Composition Function 2_100D | 2.89e+03 (3.94e+01) | 2.60e+03 (7.68e-02) - | 2.91e+03 (4.73e+01) = | 3.14e+03 (5.61e+01) + | 3.07e+03 (6.71e+01) + | 3.01e+03 (6.67e+01) + |
| CEC14_F25: Composition Function 3_100D | 2.83e+03 (3.80e+01) | 2.73e+03 (8.52e+01) - | 2.82e+03 (3.08e+01) = | 2.88e+03 (3.91e+01) + | 2.86e+03 (5.25e+01) = | 2.85e+03 (3.34e+01) = |
| CEC14_F26: Composition Function 4_100D | 2.80e+03 (7.91e-01) | 2.80e+03 (1.38e+00) - | 2.80e+03 (2.05e+00) + | 2.85e+03 (1.99e+01) + | 2.83e+03 (1.06e+01) + | 2.81e+03 (3.91e+00) + |
| CEC14_F27: Composition Function 5_100D | 6.37e+03 (2.11e+02) | 5.07e+03 (2.13e+02) - | 6.27e+03 (2.02e+02) = | 5.87e+03 (1.99e+02) - | 5.78e+03 (2.40e+02) - | 6.47e+03 (2.62e+02) = |
| CEC14_F28: Composition Function 6_100D | 9.69e+03 (1.56e+03) | 1.00e+04 (1.04e+03) = | 9.66e+03 (1.66e+03) = | 1.15e+04 (1.87e+03) + | 1.06e+04 (1.30e+03) + | 1.18e+04 (2.98e+03) + |
| CEC14_F29: Composition Function 7_100D | 5.18e+06 (7.31e+06) | 9.26e+08 (6.65e+08) + | 3.85e+07 (5.97e+07) + | 2.54e+09 (1.09e+09) + | 1.72e+09 (5.58e+08) + | 4.24e+08 (2.60e+08) + |
| CEC14_F2: Rotated Bent Cigar Function_100D | 4.98e+08 (1.10e+09) | 3.29e+10 (1.42e+10) + | 2.98e+09 (3.89e+09) = | 7.29e+10 (2.21e+10) + | 3.97e+10 (2.93e+10) + | 1.96e+10 (1.53e+10) + |
| CEC14_F30: Composition Function 8_100D | 1.73e+07 (1.57e+07) | 2.95e+09 (1.84e+09) + | 4.11e+07 (3.71e+07) + | 5.50e+09 (4.45e+09) + | 1.55e+09 (1.34e+09) + | 1.87e+08 (1.76e+08) + |
| CEC14_F3: Rotated Discus Function_100D | 4.15e+04 (2.82e+04) | 1.43e+05 (2.56e+04) + | 5.24e+04 (2.75e+04) = | 4.08e+05 (8.36e+04) + | 2.05e+05 (5.29e+04) + | 9.86e+04 (5.69e+04) + |
| CEC14_F4: Shifted and Rotated Rosenbrock’s Function_100D | 9.10e+02 (1.25e+02) | 2.89e+03 (1.41e+03) + | 1.10e+03 (3.20e+02) + | 1.08e+04 (4.76e+03) + | 7.48e+03 (3.57e+03) + | 2.80e+03 (1.38e+03) + |
| CEC14_F5: Shifted and Rotated Ackley’s Function_100D | 5.21e+02 (2.77e-02) | 5.21e+02 (3.88e-02) = | 5.21e+02 (3.64e-02) = | 5.21e+02 (3.75e-02) = | 5.21e+02 (3.80e-02) = | 5.21e+02 (3.45e-02) = |
| CEC14_F6: Shifted and Rotated Weierstrass Function_100D | 7.29e+02 (6.15e+00) | 6.82e+02 (7.59e+00) - | 7.29e+02 (9.44e+00) = | 7.06e+02 (7.24e+00) - | 7.05e+02 (7.94e+00) - | 7.31e+02 (6.87e+00) = |
| CEC14_F7: Shifted and Rotated Griewank’s Function_100D | 7.04e+02 (8.41e+00) | 1.03e+03 (1.11e+02) + | 7.12e+02 (1.30e+01) = | 1.38e+03 (1.56e+02) + | 1.16e+03 (2.87e+02) + | 8.89e+02 (7.95e+01) + |
| CEC14_F8: Shifted Rastrigin’s Function_100D | 1.42e+03 (9.01e+01) | 1.31e+03 (8.06e+01) - | 1.42e+03 (1.06e+02) = | 1.54e+03 (7.35e+01) + | 1.41e+03 (8.68e+01) = | 1.49e+03 (8.05e+01) = |
| CEC14_F9: Shifted and Rotated Rastrigin’s Function_100D | 1.73e+03 (1.52e+02) | 1.49e+03 (7.76e+01) - | 1.73e+03 (9.63e+01) = | 1.87e+03 (1.51e+02) + | 1.75e+03 (1.84e+02) = | 1.76e+03 (1.16e+02) = |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 17 | 5 | 8 |
| ILSM-lin | 9 | 21 | 0 |
| ILSM-lin-noMem | 24 | 4 | 2 |
| ILSM-noMem | 21 | 7 | 2 |
| ILSM-noUpd | 19 | 11 | 0 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSMGWO | 2.2 |
| ILSM-lin | 2.5 |
| GWO | 2.967 |
| ILSM-noUpd | 3.6 |
| ILSM-noMem | 4.467 |
| ILSM-lin-noMem | 5.267 |

Friedman chi2 = 60.34, p = 1.032e-11; Iman-Davenport F = 19.52, p = 7.829e-15; 30 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-lin | 0.3 | 0.6211 | 0.5346 | 0.5346 | False |
| GWO | 0.7667 | 1.587 | 0.1125 | 0.225 | False |
| ILSM-noUpd | 1.4 | 2.898 | 0.003752 | 0.01126 | True |
| ILSM-noMem | 2.267 | 4.692 | 2.7e-06 | 1.08e-05 | True |
| ILSM-lin-noMem | 3.067 | 6.349 | 2.173e-10 | 1.086e-09 | True |
