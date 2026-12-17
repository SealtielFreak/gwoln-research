# v3 Part A: pre-registered analysis

| hypothesis | profile | contrast | cells | delta>0 | delta<0 | zero | median_delta | p | p_adj | reject_H0 |
|---|---|---|---|---|---|---|---|---|---|---|
| P1 | 10x5000 | unshifted - shifted | 48 | 48 | 0 | 0 | 0.4478 | 3.553e-15 | 3.553e-15 | True |
| S1 | 100x500 | unshifted - shifted | 48 | 41 | 7 | 0 | 0.3117 | 3.12e-07 | 6.24e-07 | True |
| S1 | 5000x10 | unshifted - shifted | 48 | 27 | 21 | 0 | 0.03 | 0.2354 | 0.2354 | False |
| S2 | 10x5000 | unshifted - moved | 48 | 44 | 2 | 2 | 0.145 | 3.075e-11 | 3.075e-11 | True |

## S3: W/T/L per version x D x profile (Holm over the 8 functions), per pair


### LNGWO vs GWO

| version | dimension | 10 | 100 | 5000 |
|---|---|---|---|---|
| moved | 10D | 5/3/0 | 0/7/1 | 0/7/1 |
| moved | 120D | 5/2/1 | 6/1/1 | 0/6/2 |
| moved | 20D | 6/2/0 | 3/5/0 | 1/7/0 |
| moved | 30D | 7/0/1 | 3/4/1 | 1/7/0 |
| moved | 50D | 7/0/1 | 5/2/1 | 0/8/0 |
| moved | 80D | 6/2/0 | 6/1/1 | 1/5/2 |
| shifted | 10D | 0/3/5 | 0/4/4 | 0/4/4 |
| shifted | 120D | 3/5/0 | 1/2/5 | 0/8/0 |
| shifted | 20D | 0/3/5 | 0/2/6 | 0/8/0 |
| shifted | 30D | 0/8/0 | 0/3/5 | 0/8/0 |
| shifted | 50D | 1/7/0 | 0/2/6 | 0/8/0 |
| shifted | 80D | 0/8/0 | 0/5/3 | 0/8/0 |
| unshifted | 10D | 3/5/0 | 0/7/1 | 1/6/1 |
| unshifted | 120D | 7/1/0 | 6/1/1 | 2/4/2 |
| unshifted | 20D | 8/0/0 | 3/5/0 | 0/8/0 |
| unshifted | 30D | 7/1/0 | 2/5/1 | 0/8/0 |
| unshifted | 50D | 7/1/0 | 4/3/1 | 0/8/0 |
| unshifted | 80D | 7/1/0 | 6/1/1 | 0/6/2 |

### ILSMGWO vs GWO

| version | dimension | 10 | 100 | 5000 |
|---|---|---|---|---|
| moved | 10D | 0/8/0 | 2/5/1 | 2/1/5 |
| moved | 120D | 1/2/5 | 1/0/7 | 0/0/8 |
| moved | 20D | 0/7/1 | 1/3/4 | 1/2/5 |
| moved | 30D | 1/1/6 | 1/1/6 | 0/1/7 |
| moved | 50D | 1/1/6 | 0/0/8 | 0/0/8 |
| moved | 80D | 1/1/6 | 0/0/8 | 0/0/8 |
| shifted | 10D | 7/1/0 | 7/1/0 | 5/0/3 |
| shifted | 120D | 1/0/7 | 5/0/3 | 5/0/3 |
| shifted | 20D | 1/7/0 | 8/0/0 | 6/0/2 |
| shifted | 30D | 0/6/2 | 6/2/0 | 6/0/2 |
| shifted | 50D | 0/2/6 | 6/1/1 | 5/0/3 |
| shifted | 80D | 1/1/6 | 5/1/2 | 5/0/3 |
| unshifted | 10D | 0/8/0 | 2/5/1 | 2/2/4 |
| unshifted | 120D | 1/0/7 | 0/0/8 | 0/0/8 |
| unshifted | 20D | 1/4/3 | 1/4/3 | 2/1/5 |
| unshifted | 30D | 1/2/5 | 1/2/5 | 0/3/5 |
| unshifted | 50D | 1/0/7 | 0/0/8 | 0/0/8 |
| unshifted | 80D | 1/0/7 | 0/0/8 | 0/0/8 |

### ILSMGWO vs LNGWO

| version | dimension | 10 | 100 | 5000 |
|---|---|---|---|---|
| moved | 10D | 0/4/4 | 2/6/0 | 2/1/5 |
| moved | 120D | 2/1/5 | 0/0/8 | 0/0/8 |
| moved | 20D | 2/0/6 | 1/3/4 | 1/1/6 |
| moved | 30D | 1/1/6 | 0/2/6 | 0/1/7 |
| moved | 50D | 2/0/6 | 0/0/8 | 0/0/8 |
| moved | 80D | 1/1/6 | 0/0/8 | 0/0/8 |
| shifted | 10D | 7/1/0 | 7/1/0 | 5/0/3 |
| shifted | 120D | 1/0/7 | 5/0/3 | 5/0/3 |
| shifted | 20D | 6/2/0 | 8/0/0 | 6/0/2 |
| shifted | 30D | 1/4/3 | 8/0/0 | 6/0/2 |
| shifted | 50D | 1/1/6 | 7/0/1 | 5/0/3 |
| shifted | 80D | 1/0/7 | 6/0/2 | 5/0/3 |
| unshifted | 10D | 0/3/5 | 2/6/0 | 1/3/4 |
| unshifted | 120D | 1/0/7 | 0/0/8 | 0/0/8 |
| unshifted | 20D | 0/1/7 | 1/3/4 | 1/2/5 |
| unshifted | 30D | 1/0/7 | 0/3/5 | 0/3/5 |
| unshifted | 50D | 1/0/7 | 0/0/8 | 0/0/8 |
| unshifted | 80D | 1/0/7 | 0/0/8 | 0/0/8 |

### I-GWO vs GWO

| version | dimension | 10 | 100 | 5000 |
|---|---|---|---|---|
| moved | 10D | 0/1/7 | 0/7/1 | 2/6/0 |
| moved | 120D | 0/1/7 | 1/0/7 | 1/4/3 |
| moved | 20D | 0/0/8 | 0/4/4 | 2/6/0 |
| moved | 30D | 0/0/8 | 0/2/6 | 2/6/0 |
| moved | 50D | 0/0/8 | 0/2/6 | 1/6/1 |
| moved | 80D | 0/0/8 | 0/1/7 | 1/5/2 |
| shifted | 10D | 0/1/7 | 2/5/1 | 8/0/0 |
| shifted | 120D | 0/1/7 | 0/0/8 | 7/1/0 |
| shifted | 20D | 0/0/8 | 0/8/0 | 8/0/0 |
| shifted | 30D | 0/0/8 | 0/8/0 | 8/0/0 |
| shifted | 50D | 0/0/8 | 0/6/2 | 8/0/0 |
| shifted | 80D | 0/0/8 | 0/4/4 | 8/0/0 |
| unshifted | 10D | 0/1/7 | 1/4/3 | 2/5/1 |
| unshifted | 120D | 0/1/7 | 0/0/8 | 1/5/2 |
| unshifted | 20D | 0/0/8 | 0/4/4 | 2/6/0 |
| unshifted | 30D | 0/0/8 | 0/2/6 | 2/5/1 |
| unshifted | 50D | 0/0/8 | 0/1/7 | 1/6/1 |
| unshifted | 80D | 0/0/8 | 0/0/8 | 1/5/2 |

### LNGWO vs I-GWO

| version | dimension | 10 | 100 | 5000 |
|---|---|---|---|---|
| moved | 10D | 7/1/0 | 1/7/0 | 0/6/2 |
| moved | 120D | 7/1/0 | 7/1/0 | 2/5/1 |
| moved | 20D | 8/0/0 | 5/3/0 | 1/6/1 |
| moved | 30D | 8/0/0 | 6/2/0 | 0/7/1 |
| moved | 50D | 8/0/0 | 7/1/0 | 0/7/1 |
| moved | 80D | 8/0/0 | 8/0/0 | 3/4/1 |
| shifted | 10D | 1/7/0 | 0/2/6 | 0/0/8 |
| shifted | 120D | 8/0/0 | 6/0/2 | 0/1/7 |
| shifted | 20D | 8/0/0 | 0/0/8 | 0/0/8 |
| shifted | 30D | 8/0/0 | 0/0/8 | 0/0/8 |
| shifted | 50D | 8/0/0 | 0/7/1 | 0/0/8 |
| shifted | 80D | 8/0/0 | 2/5/1 | 0/0/8 |
| unshifted | 10D | 7/1/0 | 2/6/0 | 1/5/2 |
| unshifted | 120D | 8/0/0 | 7/0/1 | 2/5/1 |
| unshifted | 20D | 8/0/0 | 6/2/0 | 0/6/2 |
| unshifted | 30D | 8/0/0 | 6/2/0 | 1/6/1 |
| unshifted | 50D | 8/0/0 | 6/2/0 | 0/7/1 |
| unshifted | 80D | 8/0/0 | 7/0/1 | 2/5/1 |

## Tie classes (ceiling / floor / unresolved) per version x profile, LNGWO vs GWO

| version | 10 | 100 | 5000 |
|---|---|---|---|
| moved | 1/0/8 | 12/0/8 | 17/0/23 |
| shifted | 0/0/34 | 0/0/18 | 0/0/44 |
| unshifted | 1/0/8 | 11/0/11 | 22/0/18 |
