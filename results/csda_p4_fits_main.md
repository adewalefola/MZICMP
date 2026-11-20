# Amendment P4-1 fits, set main: series against hybrid (Stage P3 series runs against the reruns with H') (notes/CSDA_PHASE1_SPEC.md)

Pairs: 400. both finished, within 397; one at the time limit only 3.

Estimator unchanged (P3-3 rules, every pair): PASS.

Where both finished (397): same chosen lambda 397, same groups 397; largest coefficient or tau difference at the chosen lambda 7.9e-08 (threshold 1e-5); largest BIC difference 2.0e-06 (threshold 1e-3); smallest gap to the second-best BIC  -15; largest coefficient difference along the whole path 6.5e+00.

| data | job | pairs | both finished | within | largest coef diff | largest BIC diff | failures series | failures hybrid |
|---|---|---|---|---|---|---|---|---|
| F | gALasso_bar | 50 | 50 | 50 | 7.6e-09 | 7.7e-07 | 0 | 0 |
| F | gLasso_bar | 50 | 50 | 50 | 7.6e-09 | 2.3e-07 | 0 | 0 |
| F | grBAR_free | 50 | 50 | 50 | 7.9e-08 | 2.0e-06 | 0 | 0 |
| F | grBAR_true | 50 | 48 | 48 | 3.6e-15 | 6.0e-11 | 2 | 0 |
| M | gALasso_bar | 50 | 50 | 50 | 2.1e-11 | 5.5e-09 | 0 | 0 |
| M | gLasso_bar | 50 | 50 | 50 | 4.8e-15 | 6.5e-11 | 0 | 0 |
| M | grBAR_free | 50 | 50 | 50 | 1.3e-09 | 3.8e-08 | 0 | 0 |
| M | grBAR_true | 50 | 49 | 49 | 7.6e-15 | 1.8e-11 | 1 | 0 |

Failures by reason: series: time limit 3. Hybrid: none.

Series runs on Part M data reproducing the main study's saved groups: 199 of 199.

Pairs outside the rules or not compared:
- main_F_s2_r0004_grBAR_true: one at the time limit only; index NA / 28; groups {NA} / {1,2}; coef diff NA; BIC diff NA; series time limit, hybrid ok
- main_F_s4_r0003_grBAR_true: one at the time limit only; index NA / 25; groups {NA} / {1,2,6}; coef diff NA; BIC diff NA; series time limit, hybrid ok
- main_M_s4_r0005_grBAR_true: one at the time limit only; index NA / 24; groups {NA} / {1,2,6}; coef diff NA; BIC diff NA; series time limit, hybrid ok
