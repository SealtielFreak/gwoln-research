# Verdict on `math_cec_metrics.xlsx` (2026-12-07)

Tables: [results.md](results.md). Small diagnostic, not paper data: [diagnostic.md](diagnostic.md).
Two independent advisors (statistics and protocol; algorithm design) reviewed the material.

## Verdict

**These data do not support GWO_LN (LNGWO) as a general improvement over GWO.** The result depends on the profile:

- Optimum at the origin: clear gains at 25×2000 (69/44/5) and 100×500 (31/79/8); mostly ties with slightly more
  losses at 500×100 (6/104/8) and 5000×10 (2/109/7).
- Optimum elsewhere: more losses than wins in every profile.
- Engineering: no win in any profile.

The first-iteration defect below makes LNGWO worse, so the 10×5000 and 25×2000 columns stay open until rerun.

*Corrected 2026-12-07:* an earlier version rested the conclusion on 500×100 and 5000×10 only, which left out
100×500 without reason.

**They cannot go into the manuscript's tables as they are**, for the reasons under "Before these data can be used".

## What the file contains

- 219 math function-dimension cells (D = 10 to 120) and 21 engineering problems; 15 runs; 50,000 evaluations.
- **No CEC functions**, despite the file name.
- 5 of the sweep's 10 budget profiles.

## LNGWO vs GWO (wins / ties / losses, Holm within D)

Profiles are epochs × population.

| group | 10×5000 | 25×2000 | 100×500 | 500×100 | 5000×10 |
|---|---|---|---|---|---|
| optimum at origin (118) | 23/68/27 | 69/44/5 | 31/79/8 | 6/104/8 | 2/109/7 |
| optimum elsewhere (54) | 5/25/24 | 12/27/15 | 6/33/15 | 0/40/14 | 0/44/10 |
| engineering (21) | 0/6/15 | 0/6/15 | 0/7/14 | 0/12/9 | 0/12/9 |

- 41 cells with a wrong or unconfirmed declared optimum and 6 noisy cells are listed apart in results.md.
- "Optimum elsewhere" is nine unshifted functions. It is not a shifted CEC test.
- The engineering result holds without the five problems affected by the rounding defect below.

## ILSMGWO

- Against GWO it does better where the optimum is not at the origin (32/13/9 at 500×100) and worse where it is
  (9/55/54 at 500×100).
- From code reading (translation and collapse also checked with 3 seeds):
  - fA and fC enter the move only as the product fA·fC, so the success memory acts as one step-scale factor, which
    its Lehmer mean tends to push upward.
  - The step has no floor, so small populations collapse: exploration is 2.9% at 5000×10 and the success rate is
    below GWO's (31.8% vs 42.7%).
  - It is translation-equivariant only up to initialisation and bound clipping, and it is not rotation-invariant.
- It is the more promising design, but it changes the move, the A/C memory, the schedule and the scaling at once,
  so nothing can be attributed yet. It needs its own ablation and stronger comparators. Keep it out of the GWO_LN paper.

## Why LNGWO behaves this way (diagnostic only: D = 30, three functions, medians, no tests)

- On Sphere and Rastrigin the loss away from the origin comes mainly from the **log schedule**. Sphere with the optimum at
  half the bound: GWO 0.15, C = a·r alone 0.42, log schedule alone 2430, both 2510.
- On Ackley the two changes interact: 1.84 with the schedule alone, 0.26 with C = a·r alone, 10.2 with both.
- Likely reason: away from the origin only a shrinks the step, and the log schedule keeps a high until late.
- So the intended control role of C has no performance support here.

## Before these data can be used

1. **The LNGWO that ran is not the manuscript's GWO_LN.** It uses ln e, so a = 0 at the first iteration; the manuscript
   uses ln max(e, 2), and so did the code that produced the November data (checked in the git history). This wastes 1 of 9 iterations at 10×5000. In the diagnostic it reverses the 10×5000 result on
   Sphere and Ackley (not on Rastrigin). It is the likely reason the shared cells fell from 35/10/0 to 14/23/8,
   but the two datasets differ in other ways too.
2. **Engineering evaluation is not equal across algorithms.** Five problems (MPBP, PS01P, PS02P, PSADP, PVDP) round
   integer variables in place, and GWO's evaluation path differs from the other two.
3. **No CEC results yet.**

## Effect on the current manuscript

- The cautious conclusions (depends on the budget profile, not uniformly better) stand and get stronger.
- The new 10×5000 column does not test the manuscript's GWO_LN, so it neither confirms nor refutes the 69/20/2 there.
- That 69/20/2 is still weak: the manuscript's functions are mostly origin-centred, and the new data show no clear
  advantage away from the origin.
- The 10% extra evaluations in the November runs do not seem to be what inflates it: in the diagnostic, the extra
  iteration changes almost nothing (pilot evidence for the referee's open caveat).

## Next steps, in order

1. Fix the first-iteration rule to ln max(e, 2) and give every algorithm a copy of the input on engineering problems,
   ideally before the CEC2014 run starts.
2. Rerun LNGWO (short-epoch profiles at least).
3. Analyse CEC2014 per dimension with Holm, Friedman and A12.
4. Run the schedule × C ablation properly (30 or more runs, optimum and bounds shifted separately).
5. Then decide the paper's framing. Recommended: an analysis of how schedule timing interacts with the origin
   dependence of GWO, not a "better optimizer" paper.

## Limits of this analysis

- Per-run values came from the sweep's output folder; their means match the workbook.
- Mean ranks in results.md pool dimensions and carry no Friedman test; use them as a summary only.
- Engineering wins/losses test penalised fitness; the feasibility-first ranks in results.md point the same way.
- The sweep's output folder already holds more profiles than the workbook; they are not analysed here.
- Success-rate averages include the cells with unconfirmed optima.
