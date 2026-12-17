## 6. Ablation and Memory Dynamics

This section answers RQ3 (what each component contributes) and RQ4 (how the memory behaves during a run). The ablation uses the budget, seeds, profiles, suites and statistics of Section 5. Every contrast is its own Holm family, so the exploratory caveat applies with more force, and claims are tied to a named profile or a per-dimension table.

### 6.1 Design of the ablation

ILSMGWO has three components that GWO (with greedy replacement) lacks: a translation-invariant distance term, a logarithmic schedule, and a success-history memory with Cauchy sampling. The ablation removes or replaces one at a time (Table 6 defines the variants and Table 7 the seven contrasts, counted from the first arm's side). The three memory contrasts form a chain, so their counts are not additive, and the paired tests share arms, so the contrasts are not independent. The comparison of ILSM-full with GWO in the ablation run is a reproducibility check and not a contrast: it equals the result of Section 5 in 4430 of 4430 <!-- L:check:full-vs-main --> cells.

### 6.2 Results per contrast

Tables 18, 19 and 21 to 25 give each contrast as W/T/L per suite and profile, summed over dimensions, and Tables 20 and 26 give the shifted suite per dimension where a claim depends on it. Figure 5 gives an overview of all eight comparisons pooled over dimensions and profiles; the pooling hides the profile dependence that matters most, so the claims rest on the tables.

![Figure 5. Share of tests in which the first-named arm is significantly better (W, right, blue) or significantly worse (L, left, orange), for the main contrast and the seven ablation contrasts, by suite, pooled over dimensions and profiles.](../figures/fig_ablation.png){width=100%}

*The invariant move plus the log schedule (schedule_only).* At short and mid profiles this arm carries most of ILSMGWO's gain over GWO on the shifted suite: from 25 × 2000 to 200 × 250 its counts run from 46/17/3 <!-- L:wtl-sum:schedule_only:shifted:25x2000 --> to 63/0/3 <!-- L:wtl-sum:schedule_only:shifted:200x250 -->. The same holds on CEC2014 (80/62/8 <!-- L:wtl-sum:schedule_only:cec:100x500 --> at 100 × 500). At long-epoch profiles it breaks down: at 5000 × 10 the shifted count is 0/0/66 <!-- L:wtl-sum:schedule_only:shifted:5000x10 -->, with every shifted function lost at every dimension, and the CEC2014 count is 3/17/130 <!-- L:wtl-sum:schedule_only:cec:5000x10 -->. At 2000 × 25 it is already mixed (23/25/18 <!-- L:wtl-sum:schedule_only:shifted:2000x25 -->). On unshifted math it loses overall (500/757/813 <!-- L:wtl-sum:schedule_only:math-all:all -->), driven by the origin group (46/463/611 <!-- L:wtl-sum:schedule_only:origin:all --> against 262/113/165 <!-- L:wtl-sum:schedule_only:off-origin:all --> off the origin).

**Table 18.** schedule_only (ILSM-noMem vs GWO): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_schedule_only@@

*The memory block (memory_total).* The memory is harmful at short and mid profiles on the shifted suite and carries the result at long-epoch profiles. On shifted functions the count is 1/19/46 <!-- L:wtl-sum:memory_total:shifted:50x1000 --> at 50 × 1000 and 0/26/40 <!-- L:wtl-sum:memory_total:shifted:100x500 --> at 100 × 500, with losses exceeding wins at every dimension at 50 × 1000 (Table 20). At 5000 × 10 the picture reverses (57/9/0 <!-- L:wtl-sum:memory_total:shifted:5000x10 -->), with wins at every dimension. CEC2014 follows the same pattern (17/97/36 <!-- L:wtl-sum:memory_total:cec:10x5000 --> at 10 × 5000 and 111/32/7 <!-- L:wtl-sum:memory_total:cec:5000x10 --> at 5000 × 10), and so does unshifted math at 5000 × 10 (157/48/2 <!-- L:wtl-sum:memory_total:math-all:5000x10 -->).

**Table 19.** memory_total (ILSM-full vs ILSM-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_memory_total@@

The two contrasts separate at 10 × 5000 at high dimension. On shifted functions at $D = 120$ the invariant move plus the log schedule has 1/10/0 <!-- L:wtl:schedule_only:shifted:120D:10x5000 --> where the memory block has 1/1/9 <!-- L:wtl:memory_total:shifted:120D:10x5000 -->, and on CEC2014 at $D = 100$ the two are 1/26/3 <!-- L:wtl:schedule_only:cec:100D:10x5000 --> and 3/14/13 <!-- L:wtl:memory_total:cec:100D:10x5000 -->. With nine epochs the arms do separate, and the high-dimension losses of ILSMGWO at this profile follow the memory block.

**Table 20.** Shifted functions, per dimension: schedule_only (ILSM-noMem vs GWO) and memory_total (ILSM-full vs ILSM-noMem) at three profiles (11 functions per dimension). The last row is a summary over dimensions, not a test.

@@perd_sm@@

*Complementarity across budget profiles.* The two contrasts above are the main finding of the ablation. The invariant move plus the log schedule is strong where the run is short in epochs and breaks down where it is long, and the memory block does harm at short and mid profiles and decides the result at long ones. ILSMGWO combines both, so it gives up part of the first component's advantage in exchange for the second's. On shifted functions at 100 × 500 its main count is 52/5/9 <!-- L:wtl-sum:main:shifted:100x500 --> against 62/1/3 <!-- L:wtl-sum:schedule_only:shifted:100x500 --> for the invariant move plus the log schedule, and on CEC2014 71/53/26 <!-- L:wtl-sum:main:cec:100x500 --> against 80/62/8 <!-- L:wtl-sum:schedule_only:cec:100x500 -->. In return it keeps performance at 5000 × 10 (43/2/21 <!-- L:wtl-sum:main:shifted:5000x10 --> on shifted functions and 67/42/41 <!-- L:wtl-sum:main:cec:5000x10 --> on CEC2014). These are counts, and the mechanisms are not tested here (Section 7).

*Cauchy sampling and adaptation (cauchy, adaptation).* The memory block has two parts, and the two contrasts pull in different directions. Adaptation is positive overall (371/260/29 <!-- L:wtl-sum:adaptation:shifted:all --> on shifted functions, 425/1022/53 <!-- L:wtl-sum:adaptation:cec:all --> on CEC2014). Cauchy sampling around 0.5 without adaptation hurts at fewer than 2000 epochs on shifted functions (4/18/44 <!-- L:wtl-sum:cauchy:shifted:10x5000 --> at 10 × 5000) and on CEC2014, and it helps at 5000 × 10 in every suite (shifted 46/18/2 <!-- L:wtl-sum:cauchy:shifted:5000x10 -->, CEC2014 89/53/8 <!-- L:wtl-sum:cauchy:cec:5000x10 -->). The exceptions are unshifted math at 10 × 5000, where it already helps (54/114/39 <!-- L:wtl-sum:cauchy:math-all:10x5000 -->), and shifted functions at 2000 × 25, where the gain is modest (33/11/22 <!-- L:wtl-sum:cauchy:shifted:2000x25 -->). Adaptation recovers part of the harm that Cauchy sampling does at short and mid profiles. On shifted functions at 25 × 2000 the cauchy count is 2/17/47 <!-- L:wtl-sum:cauchy:shifted:25x2000 --> and the adaptation count 36/24/6 <!-- L:wtl-sum:adaptation:shifted:25x2000 -->, yet the memory contrast is still 2/26/38 <!-- L:wtl-sum:memory_total:shifted:25x2000 -->, so the repair is partial. At 10 × 5000 the adaptation count is 4/62/0 <!-- L:wtl-sum:adaptation:shifted:10x5000 -->, nearly all ties, and no repair appears. These readings use the chain of contrasts and are exploratory.

**Table 21.** adaptation (ILSM-full vs ILSM-noUpd): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_adaptation@@

**Table 22.** cauchy (ILSM-noUpd vs ILSM-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_cauchy@@

*Log against linear schedule (schedule_mem, schedule_nomem).* The log schedule wins on shifted, CEC2014 and unshifted math functions, with few losses, with memory (276/372/12 <!-- L:wtl-sum:schedule_mem:shifted:all --> on shifted functions) and without it (447/207/6 <!-- L:wtl-sum:schedule_nomem:shifted:all -->). On engineering problems it is level with memory (13/177/10 <!-- L:wtl-sum:schedule_mem:eng:all -->) and ahead without it (44/148/8 <!-- L:wtl-sum:schedule_nomem:eng:all -->). With memory the advantage shrinks as epochs grow (shifted 42/24/0 <!-- L:wtl-sum:schedule_mem:shifted:10x5000 --> at 10 × 5000, 10/56/0 <!-- L:wtl-sum:schedule_mem:shifted:5000x10 --> at 5000 × 10), and without memory it stays large until 2000 × 25 and falls at 5000 × 10 (5/61/0 <!-- L:wtl-sum:schedule_nomem:shifted:5000x10 -->). The shape of the log schedule depends on $T$ (Section 3.5), so this contrast mixes the effect of the exponent with that of the horizon.

**Table 23.** schedule_mem (ILSM-full vs ILSM-lin): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_schedule_mem@@

**Table 24.** schedule_nomem (ILSM-noMem vs ILSM-lin-noMem): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_schedule_nomem@@

*The distance-term change under GWO's linear schedule (invariant).* This contrast loses to GWO overall: 231/139/290 <!-- L:wtl-sum:invariant:shifted:all --> on shifted functions, 234/810/456 <!-- L:wtl-sum:invariant:cec:all --> on CEC2014, 367/616/1087 <!-- L:wtl-sum:invariant:math-all:all --> on unshifted math and 57/64/79 <!-- L:wtl-sum:invariant:eng:all --> on engineering problems. On shifted functions it depends on dimension and profile (Table 26). It wins at mid profiles and low dimension (11/0/0 <!-- L:wtl:invariant:shifted:20D:50x1000 --> at $D = 20$ and 50 × 1000), at $D = 50$ it wins only at 100 × 500 and 1000 × 50 (4/5/2 <!-- L:wtl:invariant:shifted:50D:100x500 --> and 3/6/2 <!-- L:wtl:invariant:shifted:50D:1000x50 -->), and at 80 and 120 dimensions it has no win at 100 × 500 (0/0/11 <!-- L:wtl:invariant:shifted:80D:100x500 --> at both). It loses at 5000 × 10 at every dimension (0/0/66 <!-- L:wtl-sum:invariant:shifted:5000x10 --> in sum). On unshifted math it loses off the origin (150/115/275 <!-- L:wtl-sum:invariant:off-origin:all -->, with the profile pattern of Section 5.3), loses more heavily at the origin (70/285/765 <!-- L:wtl-sum:invariant:origin:all -->) and is ahead on unverified functions (147/216/47 <!-- L:wtl-sum:invariant:unverified:all -->).

**Table 25.** invariant (ILSM-lin-noMem vs GWO): W/T/L per suite and profile, summed over dimensions (summary, not a test).

@@sp_invariant@@

**Table 26.** invariant, shifted functions: W/T/L per dimension at five profiles (11 functions per dimension). The last row is a summary over dimensions, not a test.

@@inv_d@@

A candidate explanation for the late losses, untested, is that the invariant step is exactly zero when a wolf coincides with a leader, so a small population can stop moving late in the run. The fall of the late success rate to zero under the linear schedule (Section 6.3) is consistent with this, but that trace belongs to ILSM-lin, which has the memory, not to ILSM-lin-noMem, so the evidence is indirect. The contrast shows that the distance-term change under a linear schedule does not by itself produce the gain over GWO, and with the profile pattern of its off-origin losses it is consistent with the schedule and the memory carrying part of the off-origin wins of Section 5.3. No arm combines GWO's move with the log schedule, so the schedule and the move cannot be separated in this design.

### 6.3 Memory dynamics

The traces (Section 4.4) cover ILSM-full, ILSM-lin and ILSM-noUpd, and their values are averages over the four suites unless noted. A move succeeds when the child replaces its parent. Because $f_A$ and $f_C$ are drawn around the same slot, their means are nearly identical (0.630 <!-- L:trace:ILSM-full:10x5000:4:mean_fA --> and 0.630 <!-- L:trace:ILSM-full:10x5000:4:mean_fC --> in the last phase at 10 × 5000), and we report $M_f$ alone.

*The memory value.* Figure 6 and Table 27 show $M_f$ by profile and phase. At short-epoch profiles it rises from about 0.51–0.58 to about 0.63–0.70 over the run: from 0.511 <!-- L:trace:ILSM-full:10x5000:0:Mf_mean --> to 0.629 <!-- L:trace:ILSM-full:10x5000:4:Mf_mean --> at 10 × 5000 and from 0.554 <!-- L:trace:ILSM-full:50x1000:0:Mf_mean --> to 0.700 <!-- L:trace:ILSM-full:50x1000:4:Mf_mean --> at 50 × 1000. At profiles with 200 epochs or more it starts at about 0.57–0.59, dips in the middle of the run and rises again in the last fifth (at 5000 × 10, 0.592 <!-- L:trace:ILSM-full:5000x10:0:Mf_mean -->, 0.564 <!-- L:trace:ILSM-full:5000x10:2:Mf_mean --> and 0.614 <!-- L:trace:ILSM-full:5000x10:4:Mf_mean --> in the first, third and last phase). The last-phase value is similar across suites (0.659 <!-- L:trace-suite:ILSM-full:shifted:4:Mf_mean --> on shifted, 0.664 <!-- L:trace-suite:ILSM-full:cec:4:Mf_mean --> on CEC2014, 0.669 <!-- L:trace-suite:ILSM-full:math:4:Mf_mean --> on math, 0.620 <!-- L:trace-suite:ILSM-full:eng:4:Mf_mean --> on engineering). Under the linear schedule $M_f$ rises more steadily, up to about 0.80 (0.815 <!-- L:trace:ILSM-lin:200x250:4:Mf_mean --> at 200 × 250).

![Figure 6. Mean memory value $M_f$ of ILSM-full (left) and ILSM-lin (right) over five phases of the run, one line per profile, averaged over the four suites.](../figures/fig_memory.png){width=100%}

**Table 27.** Mean memory value $M_f$ of ILSM-full by profile and phase of the run (share of the run; averaged over the four suites).

@@mf@@

*The success rate.* Figure 7 and Table 28 give the success rate. For ILSM-full it falls through the first part of the run and recovers in the last fifth at every profile except 5000 × 10, where it keeps falling (from 0.181 <!-- L:trace:ILSM-full:5000x10:3:success_rate --> to 0.174 <!-- L:trace:ILSM-full:5000x10:4:success_rate -->). At 5000 × 10 the last-phase rate is 0.000 <!-- L:trace:ILSM-lin:5000x10:4:success_rate --> for ILSM-lin (linear schedule with memory), 0.038 <!-- L:trace:ILSM-noUpd:5000x10:4:success_rate --> for ILSM-noUpd (log schedule, Cauchy sampling without adaptation) and 0.174 for ILSM-full. At 2000 × 25 the values are 0.019 <!-- L:trace:ILSM-lin:2000x25:4:success_rate -->, 0.195 <!-- L:trace:ILSM-noUpd:2000x25:4:success_rate --> and 0.216 <!-- L:trace:ILSM-full:2000x25:4:success_rate -->, so ILSM-noUpd fails at the longest horizon only.

What the traces can attribute depends on what each comparison holds fixed. ILSM-noUpd and ILSM-full share the log schedule, and their last-fifth $a$ is the same (1.030 <!-- L:trace:ILSM-noUpd:5000x10:4:a --> and 1.030 <!-- L:trace:ILSM-full:5000x10:4:a -->), so among the three traced variants only this pair isolates the memory updates, which are associated with the higher late success rate. ILSM-lin differs from ILSM-full in the schedule, and its last-fifth $a$ is 0.192 <!-- L:trace:ILSM-lin:5000x10:4:a --> against 1.030, so that contrast is confounded by the step amplitude. Larger multipliers alone do not prevent the stall: ILSM-lin has a higher $M_f$ (0.700 <!-- L:trace:ILSM-lin:5000x10:4:Mf_mean -->) than ILSM-full (0.614 <!-- L:trace:ILSM-full:5000x10:4:Mf_mean -->) in the last fifth at 5000 × 10 and still has zero success. There are no traces of ILSM-noMem or ILSM-lin-noMem, so the schedule and the memory cannot be separated further.

![Figure 7. Success rate (fraction of moves in which the child replaces its parent) over five phases of the run for ILSM-full, ILSM-lin and ILSM-noUpd, one line per profile, averaged over the four suites.](../figures/fig_success_phase.png){width=100%}

**Table 28.** Success rate in the last fifth of the run (80–100 %) by profile for the three traced variants, averaged over the four suites.

@@succ@@

*Two sources of upward drift in the sampled factors.* The weighted Lehmer mean that updates the memory is biased upward relative to the weighted arithmetic mean, even when the weights carry no information about which samples succeeded. The truncation of the Cauchy draw is a second source: ILSM-noUpd never updates its memory and no selection acts on its values, yet its mean sampled $f_A$ in the last fifth at 5000 × 10 is 0.534 <!-- L:trace:ILSM-noUpd:5000x10:4:mean_fA -->, above its location of 0.5. Part of the rise of $M_f$ in Figure 6 may therefore be drift and not learning, and without a no-selection control we cannot say how much. The ablation shows that the memory block affects performance, but the traces do not show that $M_f$ tracks a useful factor.

### 6.4 Where to find the full ablation

Appendix B gives, for each contrast, suite and dimension, the W/T/L counts and the mean $\hat{A}_{12}$ per profile, not per-problem results: Tables B1–B18 for schedule_only, B19–B36 for memory_total, B37–B54 for adaptation, B55–B72 for cauchy, B73–B90 for schedule_mem, B91–B108 for schedule_nomem and B109–B126 for invariant. Within each contrast the tables run over the six shifted dimensions, the five CEC2014 dimensions, the six math dimensions and engineering. The per-problem results of every contrast, with the $p$-value, the Holm-adjusted $p$-value, $A_{12}$ and the outcome of each paired test, are in Supplementary file S1. Section 7 discusses the mechanisms as candidate explanations.

<!-- Open markers and assumptions (06_ablation.md):
- No [[NEEDS-*]] marker is open in this file.
- Tables 18-28 and Figures 5-7 are numbered globally. The variants table and the contrast bullets of the earlier draft were removed (Tables 6 and 7 carry them); the per-dimension tables for schedule_only and memory_total were merged into Table 20, which adds the 10 x 5000 column needed for the high-dimension claim.
- "Headline softened on purpose": adaptation "recovers part of the harm" of Cauchy sampling, with the 25 x 2000 and 10 x 5000 shifted counts; at 10 x 5000 adaptation is nearly all ties and memory_total stays harmful.
- "Wins at mid profiles / low D" for invariant and the "no win at 80 and 120 D at 100 x 500" statement are read from Table 26; other profiles are in Appendix B and S1.
- Phase ranges quoted without ids ("about 0.51-0.58 to 0.63-0.70", "0.57-0.59", "up to about 0.80") are the BRIEF wording; they are bracketed by ledger ids in Table 27.
- The explanation of the invariant contrast's late losses is a candidate explanation; no trace exists for ILSM-lin-noMem.
- The statement that ILSM-full's success rate recovers in the last fifth except at 5000 x 10 was checked against the trace ids of all ten profiles (Table 28 prints only the last phase).
- Attribution in 6.3 is limited to the three traced variants: noUpd vs full holds a fixed (1.030), lin vs full is confounded by a (0.192 vs 1.030).
- The Lehmer bias is a mathematical property; the truncation drift is evidenced by the noUpd mean f_A of 0.534 at 5000 x 10 (no selection acts).
- The claim that high-dimension losses at 10 x 5000 follow the memory block rests on the D = 120 shifted and D = 100 CEC2014 counts (Table 20 and the ids cited) and on Table 19; other high-D cells are in Table 20.
-->
