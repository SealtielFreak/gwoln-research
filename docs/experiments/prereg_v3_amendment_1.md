# Amendment 1 to prereg_v3.md (2026-12-10, before any Part A or Part B data exist)

This amendment fixes implementation details that prereg_v3.md left open. It does not change any hypothesis, test, family, profile or seed.

## Integrity check (prereg §5): outcome and decision
- **What cmenlab-development ran:** the v2 block math/30D/E5000xP10, re-run at commit 3216623 for LNGWO, GWO and ILSMGWO.
- **Result:**
  - 1575 of 1665 rows (35 deterministic functions × 3 × 15) are identical in every column except `Runtime_s`, which is wall-clock time.
  - The other 90 rows are Opfunu_Quartic_30D and Opfunu_XinSheYang01_30D. These functions draw noise from an unseeded generator inside opfunu, so no re-run can reproduce them.
- **Decision:**
  - The check **passes** for every deterministic function. Part B pairs the new variants with the v2 runs of LN, GWO and ILS, which are not re-run.
  - The noisy group was already excluded from the evidence groups, and it stays excluded. Its Part B results are reported descriptively only.

## mGWO (Mittal et al., 2016)
- **Update:** the GWO update of the sweep (greedy replacement, clipping, t = 1..T, T = E − 1) with a = 2(1 − t²/T²).
- **Status of the formula:** this formula comes from cmenlab's and the coordinator's recollection of the paper. Neither the publisher page nor a PDF could be read on 2026-12-10.
- **Before the article cites mGWO results:**
  - The formula is marked [[NEEDS-CHECK]] until the authors confirm it against the PDF.
  - If it differs, mGWO is re-run. No other algorithm is affected.

## I-GWO (Nadimi-Shahraki et al., 2021)
- **Sources:** implemented from the paper's description and the authors' reference MATLAB code (IGWO.m).
- **Each iteration:**
  - The GWO move uses A = a(2r₁ − 1) and C = 2r₂. Its candidates are evaluated (N evaluations).
  - R_i = ‖X_i − X_i,GWO‖. The neighbours of wolf i are the wolves within R_i, i included.
  - The DLH move is X_DLH,i,d = X_i,d + rand·(X_n,d − X_r,d), with n drawn per dimension from the neighbours and r a random wolf. Its candidates are evaluated (N evaluations).
  - The better of the two candidates replaces X_i only if it is strictly better.
- **Decisions:**
  1. *Bounds:* keep the authors' repair, a midpoint between the parent and the violated bound. This is fidelity to the published method. It differs from the clipping used by GWO, LN, ILS and mGWO, and the paper will say so.
  2. *Leaders:* α, β and δ are the three best wolves of the current population at each iteration. The authors' code keeps them across iterations under strict-inequality updates, which can leave β and δ stale.
  3. *Schedule:* a = 2 − 2t/T with t = 1..T, so a reaches 0 at the last iteration. This follows the convention of the other four algorithms. The reference code starts at 2 and never reaches 0. The difference is one step of a.
  4. *Budget:* T = ceil((E − 1)/2), because each iteration costs 2N evaluations.
     - At 10×5000 this gives 4 full iterations plus the GWO half of a fifth.
     - The run stops at exactly 50,000 evaluations.
     - Candidates evaluated in the truncated iteration count toward the best-so-far, but they do not enter the population.

## Outputs
- **Trajectories:** best-so-far at every epoch boundary (NFE, best). Per-evaluation trajectories are not needed.
- **Init_Best:** the best of the initial population, kept per run.
- **Other files:** runs.csv, trajectories.csv.gz, shift_vectors.csv, moved_bounds.csv and versions.json, as proposed by cmenlab-development.
