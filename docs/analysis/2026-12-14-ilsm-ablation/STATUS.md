# v5: ILSMGWO ablation + dynamics trace (internal analysis, not for the manuscript)

User decision (2026-12-14): study ILSMGWO's memory operators and its logarithmic dynamic exploration. Ablation plus trace. Internal analysis only.

- **Run by:** cmenlab-development, using `examples/gwo_v5_ablation.py`.
- **Code:** commit `d69111f8994b60ecef995916fe4848150edcd7dd`, branch `refactoring/cmenpy-2026b2`, not pushed. `uncommitted_changes=false`.
- **Log:** `examples_output/gwo_v5.log`
- **Output:** `/home/deal/Development/LTSIM/cmenpylab/examples_output/gwo_budget_sweep_v5_ilsm/`
- **Design:** the v4 design:
  - 30 trials, seeds 1000–1029;
  - 50,000 NFE;
  - 10 profiles;
  - shift seed 2027;
  - suites eng, cec, shifted, math.
- **GWO and LNGWO:** not re-run; they come from v4, paired by seed.

## ILSMGWO components (source: `cmenpylab/examples/gwo_budget_sweep.py:95-150`)
1. **Invariant move:** `Y_j = X_j - A·C·|X_j - x_i|`, with A and C drawn per dimension. GWO and LNGWO use `|C·X_j - x_i|`, which depends on the origin.
2. **Scaling:**
   - `A = 2·fA·a·(2r-1)`, `C = 4·fC·r`.
   - With fA = fC = 0.5 this gives GWO's A and C.
3. **Memory (L-SHADE):**
   - H = 6 slots, M_f = 0.5 at the start.
   - Each wolf picks a random slot; fA and fC are drawn independently with `randc` (truncated Cauchy, scale 0.1, capped at 1).
   - Update with the weighted Lehmer mean over successes, weights |Δf|. fA and fC share the memory.
4. **Log schedule:**
   - ILSMGWO: `a = 2(1 - (t/T)^ln(t+1))`.
   - LNGWO: `a = 2(1 - (t/T)^ln(max(t,2)))`.
   - They differ only at small t.

The schedule keeps `a ≈ 2` (exploration) for most of the run and then drops sharply at the end:

| Schedule | 50 % of T | 75 % of T | 90 % of T |
|---|---|---|---|
| GWO, T = 99 | 0.99 | 0.51 | 0.20 |
| ILSMGWO, T = 99 | 1.86 | 1.43 | 0.76 |
| ILSMGWO, T = 4999 | 1.99 | 1.81 | 1.18 |

LNGWO shares this schedule but loses to GWO in v4. So the schedule alone does not explain ILSMGWO's advantage; the invariance and the memory are the candidates.

## Variants

| Variant | Move | fA, fC | Memory update | Schedule | Trace |
|---|---|---|---|---|---|
| ILSM-full | invariant | randc(M_f) | yes | log | yes |
| ILSM-noUpd | invariant | randc(0.5) | no | log | yes |
| ILSM-noMem | invariant | 0.5 fixed | — | log | no |
| ILSM-lin | invariant | randc(M_f) | yes | linear | yes |
| ILSM-lin-noMem | invariant | 0.5 fixed | — | linear | no |

## Planned contrasts (paired Wilcoxon + Holm, per suite × D × profile)
- **Adaptation:** full vs noUpd.
- **Cauchy noise:** noUpd vs noMem.
- **Schedule:** full vs lin, and noMem vs lin-noMem.
- **Invariance:** lin-noMem vs GWO (v4). This is GWO's design with only the move changed.
- **Trace:**
  - M_f trajectory: does it rise or fall, and by profile?
  - success_rate against a(t).
  - mean fA and fC per phase.

## Progress

| Suite | Blocks | Status | check |
|---|---|---|---|
| eng | 10/10 | done, 75 min | PASS: 31,500 rows |
| cec | 50/50 | done, 31,330 s after resume | PASS: 225,000 rows |
| shifted | 60/60 | done, 6,784 s | PASS: 99,000 rows |
| math | 60/60 | done, 15,738 s | PASS: 310,500 rows |

## Pre-run checks (2026-12-14)
- **Reproducibility:** ILSM-full vs ILSMGWO from v4 on eng/fixed/E10xP5000, with and without trace: Final, Init_Best and CV identical in 630/630, maximum difference 0.0. Tracing consumes no random numbers.
- **--quick (checked here):**
  - 4 manifests OK; the 5 variants are present.
  - ILSM-noUpd keeps M_f = 0.5.
  - ILSM-lin has linear a.
  - ILSM-full starts at a(1) = 1.564.
- **Estimated trace size:** about 31.2 M rows, 1.2–1.9 GB gz. The whole of v5 should be about 5–7 GB.
- **Library change in the same commit:** `ProblemAlgorithmStats.trials_epoch_series` stores the per-run epoch series. 199 tests pass.
- **Power outage (2026-12-14, ~13:16):**
  - The process died.
  - The 22 finished blocks (eng 10, cec 12) were re-read after the outage: CSV, traces, trajectories and xlsx all intact, 4,500 rows per cec block, 0 NaN. The eng manifest still verifies.
  - Block cec/20D/E500xP100 had not been written; it will be redone.
  - The original session cmenlab-development no longer exists. Resume requested from cmenpylab-12.
- **Resume:** the 22 finished blocks were skipped. The eng manifest was regenerated with the same hash (33e3298a…) and still verifies here.
- **Run complete (2026-12-15, log says `v5 finished`):**
  - 180/180 blocks, 666,000 trial rows, 6.5 GB.
  - All 4 suites PASS `check_suite`.
  - ILSM-full == v4 ILSMGWO exactly on 133,200/133,200 runs (eng 6,300; cec 45,000; shifted 19,800; math 62,100).

## Preliminary findings (2026-12-15; internal; no Opus review yet)
- **Files:**
  - `analyze_v5.py` → `results_v5.md` and `tests_v5.csv`. W/T/L counted from the first variant's side; Holm per suite × D × profile.
  - `trace_summary.py` → `trace_summary.md` and `trace_summary.csv`.
- **Sanity:** the ILSM-full vs GWO results reproduce v4 ILSMGWO vs GWO exactly on cec, shifted and math. Eng differs slightly (75/64/71 vs 68/66/76) because the Deb ranks are computed over 6 algorithms instead of 3.
- **Adaptation (full vs noUpd):** strongly positive. eng 30/164/16, cec 425/1022/53, shifted 371/260/29, math 680/1266/124.
- **Cauchy noise without adaptation (noUpd vs noMem):** neutral to harmful. On shifted it is 95/205/360.
- **Log schedule:**
  - With memory (full vs lin): cec 328/1160/12, shifted 276/372/12, math 548/1478/44.
  - Without memory (noMem vs lin-noMem): cec 656/832/12, shifted 447/207/6, math 1040/939/91.
  - So the schedule is a main contributor *inside* ILSMGWO. This corrects the earlier note above, which said the schedule alone does not explain ILSMGWO's advantage.
- **Invariant move alone (lin-noMem vs GWO):** loses. eng 59/63/88, cec 234/810/456, shifted 231/139/290, math 367/616/1087.
- **Trace:**
  - M_f rises from 0.5 to about 0.6–0.7, most of all in the last 20 % of the run. The memory learns larger fA and fC (bigger steps).
    - Caveat: the Lehmer mean is biased upward, so part of the rise may be bias.
  - Under the linear schedule, the late-phase success rate collapses at the long-epoch profiles: 0.000 at 5000x10, 0.019 at 2000x25. Under the log schedule it stays at 0.17–0.81.
