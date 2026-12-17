## Limitations

**The tested code is not the manuscript's algorithm.** The LNGWO that ran uses ln e in its schedule, so a = 0 at the first iteration. The manuscript's GWO_LN uses ln max(e, 2). At 10×5000 this wastes 1 of 9 iterations. In a small diagnostic, the defect reverses the 10×5000 result on Sphere and Ackley, but not on Rastrigin. The new 10×5000 column therefore neither confirms nor refutes the manuscript's result for that profile.

**Engineering evaluation is not equal across algorithms.** Five problems (MPBP, PS01P, PS02P, PSADP, PVDP) round integer variables in place, and GWO's evaluation path differs from that of the other algorithms in the sweep. Without these five problems, LNGWO against GWO gives 0/4/12, 0/4/12, 0/6/10, 0/9/7 and 0/9/7 from 10×5000 to 5000×10, so the direction of the engineering result holds.

**Coverage is partial.** The sweep contains no CEC functions, and this analysis covers 5 of its 10 budget profiles. The off-origin group consists of nine unshifted functions, so it is not a shifted benchmark test.

**Comparison with November is not like-for-like.** On the 45 shared cells at 10×5000, the W/T/L count fell from 35/10/0 to 14/23/8. The first-iteration rule is the likely reason, but code, evaluations spent, trials and Holm families also differ.

**The mechanism is only indicated.** A diagnostic (D = 30, three functions, medians, no tests) suggests that the loss away from the origin comes mainly from the logarithmic schedule rather than from C = a·r. This diagnostic is not paper data. A proper schedule × C ablation, with 30 or more runs, is still needed.
