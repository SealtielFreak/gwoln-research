# Final-quality comparison

Control: ILSMGWO. Direction: minimize. Alpha: 0.05. Runs per cell: 30 to 30.

## Per-problem table

Cells: median (IQR). Markers compare the control with each competitor: + control significantly better, = no significant difference, - control significantly worse (two-sided Wilcoxon rank-sum, Holm-adjusted over all problem-by-competitor tests).

| problem | ILSMGWO | GWO | ILSM-lin | ILSM-lin-noMem | ILSM-noMem | ILSM-noUpd |
| --- | --- | --- | --- | --- | --- | --- |
| Shifted_Opfunu_Ackley01_10D | 4.00e-15 (0.00e+00) | 5.90e-02 (1.96e-02) + | 4.00e-15 (0.00e+00) = | 8.71e-13 (2.71e-12) + | 4.00e-15 (0.00e+00) = | 4.00e-15 (3.89e-15) = |
| Shifted_Opfunu_Alpine01_10D | 6.72e-16 (5.97e-16) | 4.08e-02 (3.98e-02) + | 8.63e-16 (7.75e-16) = | 7.57e-12 (1.26e-10) + | 1.71e-16 (5.44e-16) = | 3.18e-16 (1.21e-15) = |
| Shifted_Opfunu_ChungReynolds_10D | 2.55e-57 (0.00e+00) | 7.97e-01 (2.62e+01) + | 2.55e-57 (0.00e+00) = | 5.53e-47 (1.07e-43) + | 2.55e-57 (0.00e+00) = | 2.55e-57 (0.00e+00) = |
| Shifted_Opfunu_Csendes_10D | 3.91e-96 (1.22e-96) | 7.46e-11 (2.22e-09) + | 5.21e-96 (1.37e-94) = | 2.37e-55 (1.14e-53) + | 3.91e-96 (0.00e+00) = | 3.91e-96 (9.55e-97) = |
| Shifted_Opfunu_DixonPrice_10D | 6.67e-01 (0.00e+00) | 7.45e-01 (3.24e-01) + | 6.67e-01 (1.60e-13) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (0.00e+00) = | 6.67e-01 (8.57e-07) = |
| Shifted_Opfunu_Griewank_10D | 6.89e-02 (5.35e-02) | 3.96e-01 (3.15e-01) + | 7.38e-02 (3.39e-02) = | 6.28e-02 (4.62e-02) = | 4.92e-02 (3.66e-02) = | 7.63e-02 (4.06e-02) = |
| Shifted_Opfunu_Rastrigin_10D | 5.97e+00 (3.77e+00) | 1.01e+01 (1.21e+01) + | 6.47e+00 (3.98e+00) = | 5.97e+00 (5.72e+00) = | 3.98e+00 (2.98e+00) = | 7.96e+00 (4.73e+00) = |
| Shifted_Opfunu_Rosenbrock_10D | 3.14e+00 (1.69e+00) | 8.20e+01 (1.03e+02) + | 4.35e+00 (8.58e-01) = | 6.88e+00 (3.20e+00) + | 4.25e+00 (1.14e+00) = | 3.84e+00 (8.97e-01) = |
| Shifted_Opfunu_Salomon_10D | 9.99e-02 (2.94e-09) | 3.00e-01 (2.00e-01) + | 9.99e-02 (1.00e-01) = | 9.99e-02 (1.07e-12) - | 9.99e-02 (1.93e-10) = | 9.99e-02 (1.00e-01) = |
| Shifted_Opfunu_Sphere_10D | 1.01e-28 (0.00e+00) | 1.30e-02 (8.36e-03) + | 1.01e-28 (0.00e+00) = | 4.70e-24 (1.04e-21) + | 1.01e-28 (0.00e+00) = | 1.01e-28 (0.00e+00) = |
| Shifted_Opfunu_Zacharov_10D | 8.57e-25 (2.09e-23) | 3.46e-02 (8.88e-02) + | 5.64e-18 (1.59e-15) + | 2.83e-10 (6.89e-10) + | 7.03e-27 (3.52e-26) - | 3.54e-26 (1.61e-25) - |

## Wins, ties and losses of the control

| competitor | wins | ties | losses |
| --- | --- | --- | --- |
| GWO | 11 | 0 | 0 |
| ILSM-lin | 1 | 10 | 0 |
| ILSM-lin-noMem | 7 | 3 | 1 |
| ILSM-noMem | 0 | 10 | 1 |
| ILSM-noUpd | 0 | 10 | 1 |

## Friedman average ranks

Per-problem median of the loss; rank 1 is best.

| algorithm | average_rank |
| --- | --- |
| ILSM-noMem | 1.955 |
| ILSMGWO | 2.591 |
| ILSM-noUpd | 3.045 |
| ILSM-lin | 3.5 |
| ILSM-lin-noMem | 3.909 |
| GWO | 6 |

Friedman chi2 = 35.97, p = 9.645e-07; Iman-Davenport F = 18.9, p = 1.661e-10; 11 problems, 6 algorithms.

## Post-hoc against the control (Holm)

| competitor | rank_difference | z | p_raw | p_holm | control_better |
| --- | --- | --- | --- | --- | --- |
| ILSM-noMem | -0.6364 | -0.7977 | 0.425 | 0.8501 | False |
| ILSM-noUpd | 0.4545 | 0.5698 | 0.5688 | 0.8501 | False |
| ILSM-lin | 0.9091 | 1.14 | 0.2545 | 0.7634 | False |
| ILSM-lin-noMem | 1.318 | 1.652 | 0.09845 | 0.3938 | False |
| GWO | 3.409 | 4.274 | 1.924e-05 | 9.62e-05 | True |
