# Claims ledger v3: index

Total entries: 30625. Source: see `build_ledger_v3.py` docstring for the id scheme. Cite as `<!-- L:<id> -->`.

| family | entries | examples |
|---|---:|---|
| wtl | 2880 | `wtl:main:shifted:10D:1000x50` = 6/5/0; `wtl:main:shifted:10D:100x500` = 11/0/0 |
| a12 | 2880 | `a12:main:shifted:10D:1000x50` = 0.883; `a12:main:shifted:10D:100x500` = 0.987 |
| wtl-sum | 638 | `wtl-sum:main:shifted:10x5000` = 19/20/27; `wtl-sum:main:shifted:25x2000` = 36/14/16 |
| wtl-d | 288 | `wtl-d:main:shifted:10D` = 91/14/5; `wtl-d:main:shifted:20D` = 89/17/4 |
| a12-mean | 56 | `a12-mean:main:shifted:all` = 0.712; `a12-mean:main:cec:all` = 0.611 |
| check | 1 | `check:full-vs-main` = 4430 of 4430 |
| outcome | 4430 | `outcome:main:Shifted_Opfunu_Ackley01_10D:1000x50` = T; `outcome:main:Shifted_Opfunu_Alpine01_10D:1000x50` = T |
| err | 8880 | `err:GWO:Shifted_Opfunu_Ackley01_10D:1000x50` = 2.255899e-02; `err:ILSMGWO:Shifted_Opfunu_Ackley01_10D:1000x50` = 0.000000e+00 |
| succ | 8460 | `succ:GWO:Shifted_Opfunu_Ackley01_10D:1000x50` = 0.0; `succ:ILSMGWO:Shifted_Opfunu_Ackley01_10D:1000x50` = 63.3 |
| feas | 420 | `feas:GWO:Enoppy_BPSP_38D:1000x50` = 0.0; `feas:ILSMGWO:Enoppy_BPSP_38D:1000x50` = 0.0 |
| eng-duplicate | 1 | `eng-duplicate` = RobotGripperProblem is a duplicate of SC |
| feas-mean | 20 | `feas-mean:ILSMGWO:10x5000` = 57.2; `feas-mean:ILSMGWO:25x2000` = 59.3 |
| eng-never | 12 | `eng-never:10x5000` = Enoppy_BPSP_38D, Enoppy_HENDC1P_9D, Enop; `eng-never:25x2000` = Enoppy_BPSP_38D, Enoppy_HENDC1P_9D, Enop |
| hit | 44 | `hit:ILSMGWO:origin:all` = 34.431; `hit:ILSMGWO:origin:10x5000` = 11.478 |
| runtime | 80 | `runtime:GWO:cec:1000x50` = 2.4158; `runtime:GWO:cec:100x500` = 2.0860 |
| ceiling | 77 | `ceiling:main:shifted:10x5000` = 1 of 20; `ceiling:main:shifted:25x2000` = 0 of 14 |
| trace | 750 | `trace:ILSM-full:1000x50:0:Mf_mean` = 0.572; `trace:ILSM-full:1000x50:0:success_rate` = 0.358 |
| trace-suite | 60 | `trace-suite:ILSM-full:cec:0:Mf_mean` = 0.572; `trace-suite:ILSM-full:cec:1:Mf_mean` = 0.579 |
| trace-suite-p | 600 | `trace-suite-p:ILSM-full:cec:10x5000:0:Mf_mean` = 0.512; `trace-suite-p:ILSM-full:cec:10x5000:1:Mf_mean` = 0.533 |
| count | 48 | `count:tests:main` = 4430; `count:tests:schedule_only` = 4430 |

## Selected values

- `wtl-sum:main:shifted:all` = 431/90/139
- `wtl-sum:main:cec:all` = 676/532/292
- `wtl-sum:main:math-all:all` = 574/726/770
- `wtl-sum:main:eng:all` = 70/67/63
- `wtl-sum:main:origin:all` = 87/443/590
- `wtl-sum:main:off-origin:all` = 304/97/139
- `wtl-sum:main:unverified:all` = 183/186/41
- `check:full-vs-main` = 4430 of 4430
- `count:tests:all` = 39870
- `eng-never:all` = Enoppy_BPSP_38D, Enoppy_HENDC1P_9D, Enoppy_HENDC2P_11D, Enoppy_PINBNSP_48D, Enoppy_RobotGripperProblem_5D (duplicate of SCPP), Enoppy_SCPP_5D
