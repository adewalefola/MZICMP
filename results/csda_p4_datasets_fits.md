# Stage P3 data-set checks, part fits (notes/CSDA_PHASE1_SPEC.md, Stage P3)

Region table hash ec4c52a7ae451675. Tasks: 600; finished: 600; not finished: 0.

## P3-2 (b): what the optimiser sees

Cases evaluated: 600 of 600 (information positive definite as it is: 120; shifted as the solvers do: 480, largest mu 1.0e+00 of the largest diagonal entry; no shift found: 0). Largest |delta| = 6.1e-14 (threshold 1e-9): PASS. Largest |ll_H - ll_S| = 4.5e-13.

| data | job | fits | largest |delta| | shifted | not evaluated |
|---|---|---|---|---|---|
| M | gALasso_bar | 50 | 6.7e-15 | 40 | 0 |
| M | gLasso_bar | 50 | 6.6e-15 | 40 | 0 |
| M | grBAR_free | 50 | 5.7e-15 | 40 | 0 |
| M | grBAR_true | 50 | 3.5e-14 | 40 | 0 |
| F | gALasso_bar | 50 | 4.0e-15 | 40 | 0 |
| F | gLasso_bar | 50 | 2.5e-15 | 40 | 0 |
| F | grBAR_free | 50 | 2.1e-14 | 40 | 0 |
| F | grBAR_true | 50 | 5.7e-15 | 40 | 0 |
| N | gALasso_bar | 50 | 6.1e-14 | 40 | 0 |
| N | gLasso_bar | 50 | 1.8e-14 | 40 | 0 |
| N | grBAR_free | 50 | 3.9e-15 | 40 | 0 |
| N | grBAR_true | 50 | 5.9e-15 | 40 | 0 |

## P3-1 (a): against the reference (fits on data not used to build the hybrid: gens F and N)

Evaluated: 400 of 400 (100%; at least 95% required). Hybrid against the reference, largest: log-likelihood 8.8e-14, score 1.5e-11, information 4.3e-13 (threshold 1e-10). Series: 8.8e-14, 1.5e-11, 4.3e-13. Verdict: PASS.
