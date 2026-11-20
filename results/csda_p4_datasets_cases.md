# Stage P3 data-set checks, part cases (notes/CSDA_PHASE1_SPEC.md, Stage P3)

Region table hash ec4c52a7ae451675. Tasks: 500; finished: 500; not finished: 0.

## P3-2 (b): what the optimiser sees

Cases evaluated: 500 of 500 (information positive definite as it is: 20; shifted as the solvers do: 480, largest mu 1.0e+02 of the largest diagonal entry; no shift found: 0). Largest |delta| = 2.7e-13 (threshold 1e-9): PASS. Largest |ll_H - ll_S| = 5.8e-11.

| case | cases | largest |delta| | shifted | not evaluated |
|---|---|---|---|---|
| truth | 100 | 2.2e-14 | 80 | 0 |
| b0+2 | 100 | 2.0e-14 | 100 | 0 |
| b0+5 | 100 | 2.7e-13 | 100 | 0 |
| phi=-6 | 100 | 0.0e+00 | 100 | 0 |
| phi=3 | 100 | 1.1e-17 | 100 | 0 |

## P3-1 (a): against the reference (cases with r = 1, 2)

Evaluated: 100 of 100 (100%; at least 95% required). Hybrid against the reference, largest: log-likelihood 4.3e-13, score 1.8e-11, information 5.8e-11 (threshold 1e-10). Series against the reference: 4.3e-13, 1.8e-11, 5.8e-11. Verdict: PASS.

| case | evaluated | hybrid: log-lik | score | information |
|---|---|---|---|---|
| truth | 20 | 5.6e-14 | 1.0e-11 | 3.2e-13 |
| b0+2 | 20 | 1.2e-13 | 4.3e-13 | 2.2e-13 |
| b0+5 | 20 | 1.9e-15 | 6.8e-15 | 4.5e-15 |
| phi=-6 | 20 | 2.2e-15 | 3.9e-13 | 4.4e-13 |
| phi=3 | 20 | 4.3e-13 | 1.8e-11 | 5.8e-11 |

## P3-1 (b): against COMPoissonReg::dzicmp (all 500 cases)

Evaluable by COMPoissonReg: 383 of 500 (not evaluable: 117). Largest |ll_H - ll_COMPoissonReg| / (n x 1e-8) = 1.8e-06. Beyond the threshold: 0; of these, the hybrid off the reference by more than 1e-10: 0. Verdict: PASS.

| case | evaluable | largest difference / threshold |
|---|---|---|
| truth | 100 of 100 | 1.4e-07 |
| b0+2 | 83 of 100 | 1.4e-06 |
| b0+5 | 0 of 100 | - |
| phi=-6 | 100 of 100 | 1.1e-07 |
| phi=3 | 100 of 100 | 1.8e-06 |
