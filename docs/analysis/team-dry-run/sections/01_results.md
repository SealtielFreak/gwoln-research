## Results: LNGWO against GWO

We compared LNGWO with the Grey Wolf Optimizer (GWO; Mirjalili, Mirjalili, & Lewis, 2014) in the December 2026 sweep: 15 runs of 50,000 evaluations each, under five budget profiles (epochs × population). Table 1 counts wins, ties and losses (W/T/L) for LNGWO, with Holm correction within dimension. The math groups count function-dimension cells.

**Table 1.** LNGWO against GWO (W/T/L).

| Group (cells) | 10×5000 | 25×2000 | 100×500 | 500×100 | 5000×10 |
|---|---|---|---|---|---|
| Optimum at origin (118) | 23/68/27 | 69/44/5 | 31/79/8 | 6/104/8 | 2/109/7 |
| Optimum elsewhere (54) | 5/25/24 | 12/27/15 | 6/33/15 | 0/40/14 | 0/44/10 |
| Engineering (21) | 0/6/15 | 0/6/15 | 0/7/14 | 0/12/9 | 0/12/9 |

These data do not support LNGWO as an improvement over GWO. Its gains come mainly on functions with the optimum at the origin, a location that this family of moves favours. They are clearest at 25×2000 (69 wins, 5 losses) and 100×500 (31 wins, 8 losses), but at 10×5000 losses outnumber wins even in this group (this profile is exposed to the first-iteration defect; see Limitations).

Away from the origin, LNGWO mostly ties or loses. On the engineering problems it records no win under any profile.

This conclusion rests on the 500×100 and 5000×10 profiles, which the first-iteration defect described under Limitations barely touches. There, the origin group gives 6/104/8 and 2/109/7, the off-origin group 0/40/14 and 0/44/10, and the engineering group 0/12/9 in both.

A further 41 cells with a wrong or unconfirmed declared optimum and 6 noisy cells are excluded from Table 1; they are counted apart in the sweep's analysis tables.
