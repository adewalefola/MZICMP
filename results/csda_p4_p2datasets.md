# Stage P2 data-set check: hybrid against series (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2)

Region table: results/csda_p2_regions.csv (sha256 ec4c52a7ae451675). Cases: 500; evaluated by both: 500; not evaluated: 0.

Within 1e-10 for log-likelihood, score and information: 500 of 500. Largest errors: log-likelihood 2.6e-16, score 5.7e-15, information 1.3e-14.

Observations evaluated with G: 45493 of 180000 (25.3%).

| case | data sets | G share | largest log-lik error | largest score error | largest information error | time S (s, sum) | time H (s, sum) |
|---|---|---|---|---|---|---|---|
| truth | 100 | 0.021 | 1.8e-16 | 5.7e-15 | 2.1e-15 | 5.4 | 5.1 |
| b0+2 | 100 | 0.256 | 2.6e-16 | 1.3e-15 | 1.3e-14 | 10.4 | 7.6 |
| b0+5 | 100 | 0.960 | 2.2e-16 | 2.6e-16 | 5.9e-15 | 41.4 | 5.0 |
| phi=-6 | 100 | 0.000 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 68.7 | 68.1 |
| phi=3 | 100 | 0.027 | 0.0e+00 | 2.7e-16 | 5.6e-16 | 2.5 | 2.5 |

All cases evaluated.
