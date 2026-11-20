# Stage P2 grid check: accuracy of G and S, and the regions (notes/CSDA_PHASE1_SPEC.md, Amendment P2-1)

Points: 7124 (status ok 7124; t from G 8). Cells: 3441, all with 5 points: TRUE.

Points passing every target: G 3944, S 7116 (of 7116 with S evaluated). Cells G-good: 1846; cells using G after the neighbour rule: 1777 of 3441.

Largest S error over all points (logZ, logS, t, m, el, V, C, W, k3, k21, k12): 6.8e-15, 2.2e-16, 5.3e-16, 2.2e-16, 6.9e-11, 9.3e-16, 1.0e-10, 1.8e-10, 2.0e-10, 1.9e-10, 2.7e-10.

Cells with series windows above 1e4 terms: 1065, of which G is used in 1002; above 1e5: 433, G in 433.

Cost per observation and evaluation at the cell centres (microseconds; median [quartiles]): S 453.1 [17.1, 9250.0]; G 6.8 [6.6, 6.8]; in the G cells, S 7250.0 [843.8, 43000.0] against G 6.8 [6.6, 6.8].

## G cells by nu row

| log nu | G from log mean | to | contiguous | cells | above 18 (rule) | extra points pass | t from G |
|---|---|---|---|---|---|---|---|
| -6.00 | 10.25 | 18.00 | TRUE | 32 | G | TRUE | 1 |
| -5.75 | 10.25 | 18.00 | TRUE | 32 | G | TRUE | 1 |
| -5.50 | 10.00 | 18.00 | TRUE | 33 | G | TRUE | 1 |
| -5.25 | 9.75 | 18.00 | TRUE | 34 | G | TRUE | 1 |
| -5.00 | 9.50 | 18.00 | TRUE | 35 | G | TRUE | 1 |
| -4.75 | 9.25 | 18.00 | TRUE | 36 | G | TRUE | 1 |
| -4.50 | 9.00 | 18.00 | TRUE | 37 | G | TRUE | 1 |
| -4.25 | 8.75 | 18.00 | TRUE | 38 | G | TRUE | 1 |
| -4.00 | 8.50 | 18.00 | TRUE | 39 | G | TRUE | 0 |
| -3.75 | 8.25 | 18.00 | TRUE | 40 | G | TRUE | 0 |
| -3.50 | 8.00 | 18.00 | TRUE | 41 | G | TRUE | 0 |
| -3.25 | 7.75 | 18.00 | TRUE | 42 | G | TRUE | 0 |
| -3.00 | 7.50 | 18.00 | TRUE | 43 | G | TRUE | 0 |
| -2.75 | 7.25 | 18.00 | TRUE | 44 | G | TRUE | 0 |
| -2.50 | 7.00 | 18.00 | TRUE | 45 | G | TRUE | 0 |
| -2.25 | 6.75 | 18.00 | TRUE | 46 | G | TRUE | 0 |
| -2.00 | 6.50 | 18.00 | TRUE | 47 | G | TRUE | 0 |
| -1.75 | 6.25 | 18.00 | TRUE | 48 | G | TRUE | 0 |
| -1.50 | 6.00 | 18.00 | TRUE | 49 | G | TRUE | 0 |
| -1.25 | 5.75 | 18.00 | TRUE | 50 | G | TRUE | 0 |
| -1.00 | 5.50 | 18.00 | TRUE | 51 | G | TRUE | 0 |
| -0.75 | 5.25 | 18.00 | TRUE | 52 | G | TRUE | 0 |
| -0.50 | 5.00 | 18.00 | TRUE | 53 | G | TRUE | 0 |
| -0.25 | 4.75 | 18.00 | TRUE | 54 | G | TRUE | 0 |
| 0.00 | 4.50 | 18.00 | TRUE | 55 | G | TRUE | 0 |
| 0.25 | 4.25 | 18.00 | TRUE | 56 | G | TRUE | 0 |
| 0.50 | 4.00 | 18.00 | TRUE | 57 | G | TRUE | 0 |
| 0.75 | 3.75 | 18.00 | TRUE | 58 | G | TRUE | 0 |
| 1.00 | 3.50 | 18.00 | TRUE | 59 | G | TRUE | 0 |
| 1.25 | 3.25 | 18.00 | TRUE | 60 | G | TRUE | 0 |
| 1.50 | 3.25 | 18.00 | TRUE | 60 | G | TRUE | 0 |
| 1.75 | 3.25 | 18.00 | TRUE | 60 | G | TRUE | 0 |
| 2.00 | 3.25 | 18.00 | TRUE | 60 | G | TRUE | 0 |
| 2.25 | 3.50 | 18.00 | TRUE | 59 | G | TRUE | 0 |
| 2.50 | 3.75 | 18.00 | TRUE | 58 | G | TRUE | 0 |
| 2.75 | 4.00 | 18.00 | TRUE | 57 | G | TRUE | 0 |
| 3.00 | 4.00 | 18.00 | TRUE | 57 | G | TRUE | 0 |
