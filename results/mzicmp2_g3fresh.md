# Stage G3 summary: the grid start on fresh data (notes/CSDA_PHASE1_SPEC.md)

Data sets with a grBAR_free result: 800 of 800 expected. Verdict (rules set in the spec): **VALIDATED**.

| rule | value | pass |
|---|---|---|
| grBAR_free failures at most 5% in every setting | 0.010 | yes |
| grid-start data sets: grBAR_free minus grBAR_true, mean MCC (failures as 0) at least -0.05 | -0.039 | yes |

grBAR_free stopped by the time limit (no grid flag, counted as failures in rule 1): s2 r42, s6 r64.
Grid-start data sets: 52; grBAR_true missing on 0 of them.

## Where the grid start was used (descriptive)

grBAR_free finished on 52 of 52; phi_hat at a bound in 3; empty model in 3; both true count groups 24, one 23, none 5; a wrong count group in 0. Paired mean MCC (failures as 0): grBAR_free 0.558, grBAR_true 0.597.

## By setting (descriptive; failure shares and mean MCC with failures as 0)

| s | nu | rho | data sets | grid used | fail grBAR_free | fail gLasso | fail gALasso | gALasso ridge fallback | MCC grBAR_free | MCC gLasso | MCC gALasso |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.5 | 0 | 100 | 2 | 0.000 | 0.000 | 0.000 | 3 | 0.513 | 0.418 | 0.558 |
| 2 | 0.5 | 0 | 100 | 6 | 0.010 | 0.050 | 0.040 | 3 | 0.478 | 0.404 | 0.575 |
| 3 | 0.5 | 0.8 | 100 | 2 | 0.000 | 0.000 | 0.000 | 4 | 0.645 | 0.457 | 0.669 |
| 4 | 0.5 | 0.8 | 100 | 9 | 0.000 | 0.010 | 0.000 | 1 | 0.589 | 0.559 | 0.641 |
| 5 | 2 | 0 | 100 | 1 | 0.000 | 0.000 | 0.000 | 2 | 0.538 | 0.384 | 0.596 |
| 6 | 2 | 0 | 100 | 10 | 0.010 | 0.010 | 0.010 | 2 | 0.582 | 0.371 | 0.676 |
| 7 | 2 | 0.8 | 100 | 7 | 0.000 | 0.000 | 0.000 | 3 | 0.717 | 0.465 | 0.709 |
| 8 | 2 | 0.8 | 100 | 15 | 0.000 | 0.000 | 0.000 | 3 | 0.668 | 0.573 | 0.681 |

## Failures by reason

- grBAR_free: time limit 2
- gLasso_bar: no group BAR estimate 2; time limit 5
- gALasso_bar: no group BAR estimate 2; time limit 3
- grBAR_true: none
