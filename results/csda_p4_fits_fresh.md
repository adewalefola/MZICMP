# Amendment P4-1 fits, set fresh: series against hybrid (both with the amended code, new data) (notes/CSDA_PHASE1_SPEC.md)

Pairs: 200. both finished, within 199; one at the time limit only 1.

Estimator unchanged (P3-3 rules, every pair): PASS.

Where both finished (199): same chosen lambda 199, same groups 199; largest coefficient or tau difference at the chosen lambda 1.7e-08 (threshold 1e-5); largest BIC difference 1.5e-06 (threshold 1e-3); smallest gap to the second-best BIC -29.8; largest coefficient difference along the whole path 7.4e+00.

| data | job | pairs | both finished | within | largest coef diff | largest BIC diff | failures series | failures hybrid |
|---|---|---|---|---|---|---|---|---|
| N | gALasso_bar | 50 | 50 | 50 | 5.4e-09 | 1.5e-06 | 0 | 0 |
| N | gLasso_bar | 50 | 50 | 50 | 1.5e-09 | 1.3e-07 | 0 | 0 |
| N | grBAR_free | 50 | 50 | 50 | 1.7e-08 | 5.5e-07 | 0 | 0 |
| N | grBAR_true | 50 | 49 | 49 | 7.5e-16 | 3.0e-11 | 1 | 0 |

Failures by reason: series: time limit 1. Hybrid: none.

Pairs outside the rules or not compared:
- fresh_N_s4_r0004_grBAR_true: one at the time limit only; index NA / 25; groups {NA} / {1,7}; coef diff NA; BIC diff NA; series time limit, hybrid ok
