# Stage S1: unpenalized refits at a common nu (notes/CSDA_PHASE1_SPEC.md; descriptive, oracle description)

Data sets read: 450 of 450 files (evaluator hybrid; region table ec4c52a7ae451675). Not finished: none.

Supports refitted: 15084 (data set x common nu x support); with a refit: 13967; winning start S1 5510, S2 6312, S3 2145.

## Common nu: group BAR's phi-hat (primary)

| setting | method | data sets | same choice | both true groups, penalized | both, refit | part MCC, penalized | part MCC, refit | overall MCC, penalized | overall MCC, refit | no zero group, penalized | no zero group, refit |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | group BAR | 100 | 0.98 | 0.66 | 0.65 | 0.87 | 0.86 | 0.62 | 0.62 | 0.36 | 0.35 |
| 3 | adaptive group lasso | 100 | 0.56 | 0.85 | 0.80 | 0.90 | 0.91 | 0.64 | 0.58 | 0.36 | 0.57 |
| 3 | group lasso | 100 | 0.52 | 0.94 | 0.97 | 0.81 | 0.91 | 0.45 | 0.51 | 0.85 | 0.83 |
| 4 | group BAR | 100 | 0.95 | 0.34 | 0.34 | 0.71 | 0.71 | 0.60 | 0.61 | 0.21 | 0.18 |
| 4 | adaptive group lasso | 97 | 0.54 | 0.64 | 0.55 | 0.79 | 0.77 | 0.65 | 0.60 | 0.23 | 0.33 |
| 4 | group lasso | 99 | 0.42 | 0.86 | 0.91 | 0.81 | 0.91 | 0.58 | 0.56 | 0.55 | 0.67 |
| 7 | group BAR | 100 | 0.97 | 0.58 | 0.60 | 0.84 | 0.84 | 0.70 | 0.71 | 0.07 | 0.06 |
| 7 | adaptive group lasso | 97 | 0.62 | 0.88 | 0.77 | 0.95 | 0.91 | 0.68 | 0.67 | 0.33 | 0.31 |
| 7 | group lasso | 100 | 0.41 | 1.00 | 1.00 | 0.70 | 0.95 | 0.43 | 0.51 | 0.78 | 0.90 |
| 8 | group BAR | 100 | 0.97 | 0.38 | 0.39 | 0.75 | 0.76 | 0.67 | 0.67 | 0.04 | 0.05 |
| 8 | adaptive group lasso | 98 | 0.62 | 0.58 | 0.50 | 0.82 | 0.79 | 0.67 | 0.66 | 0.13 | 0.18 |
| 8 | group lasso | 100 | 0.43 | 1.00 | 1.00 | 0.73 | 0.91 | 0.59 | 0.58 | 0.42 | 0.63 |
| 9 | group BAR | 50 | 0.92 | 0.54 | 0.46 | 0.82 | 0.79 | 0.91 | 0.90 | 0.00 | 0.00 |
| 9 | adaptive group lasso | 50 | 0.66 | 0.98 | 0.64 | 0.99 | 0.86 | 1.00 | 0.93 | 0.00 | 0.00 |
| 9 | group lasso | 50 | 0.66 | 0.98 | 0.84 | 0.96 | 0.93 | 0.94 | 0.95 | 0.00 | 0.00 |

Classes, penalized choice (rows) against refit choice (columns), count part (settings 3, 4, 7, 8) and zero part (setting 9):

count part, group BAR:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 194 | 2 | 0 | 0 |
| passed over, clean fit on the path | 4 | 116 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 64 | 14 |
| not on the path | 0 | 0 | 0 | 6 |

count part, adaptive group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 255 | 33 | 1 | 0 |
| passed over, clean fit on the path | 2 | 73 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 24 | 0 |
| not on the path | 0 | 0 | 0 | 4 |

count part, group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 375 | 3 | 1 | 0 |
| passed over, clean fit on the path | 8 | 5 | 0 | 0 |
| both only with a wrong group | 4 | 0 | 2 | 1 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, group BAR:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 23 | 4 | 0 | 0 |
| passed over, clean fit on the path | 0 | 23 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, adaptive group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 32 | 17 | 0 | 0 |
| passed over, clean fit on the path | 0 | 1 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 41 | 7 | 1 | 0 |
| passed over, clean fit on the path | 1 | 0 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

The one-group step on the refits (best clean support against the best one-group support on the same path; median [quartiles]; clean minus one-group):

| part | method | data sets | change in -2 loglik | change in log(n) k | refit BIC difference | clean preferred |
|---|---|---|---|---|---|---|
| count | group BAR | 168 | -38.6 [-56.7, -28.6] | 42.4 [42.4, 42.4] | 10.8 [-5.2, 18.7] | 0.30 |
| count | adaptive group lasso | 349 | -145.6 [-364.4, -34.6] | 42.4 [42.4, 84.8] | -91.7 [-299.3, 12.7] | 0.70 |
| count | group lasso | 301 | -227.7 [-371.0, -130.6] | 42.4 [42.4, 42.4] | -174.1 [-320.8, -72.7] | 0.97 |
| zero | group BAR | 50 | -52.1 [-66.0, -41.3] | 55.3 [55.3, 55.3] | 3.1 [-10.7, 14.0] | 0.46 |
| zero | adaptive group lasso | 49 | -63.5 [-73.3, -44.2] | 55.3 [55.3, 55.3] | -8.3 [-18.0, 11.1] | 0.63 |
| zero | group lasso | 36 | -66.3 [-73.7, -61.3] | 55.3 [55.3, 55.3] | -11.0 [-18.4, -6.1] | 0.81 |

Data sets where both paths hold a clean and a one-group support with a refit:

| part | pair | data sets | same refit choice | group BAR keeps both, penalized | the lasso keeps both, penalized | group BAR keeps both, refit | the lasso keeps both, refit |
|---|---|---|---|---|---|---|---|
| count | group BAR against adaptive group lasso | 154 | 0.42 | 0.27 | 0.79 | 0.27 | 0.66 |
| zero | group BAR against adaptive group lasso | 49 | 0.78 | 0.53 | 0.98 | 0.45 | 0.63 |
| count | group BAR against group lasso | 124 | 0.09 | 0.26 | 0.96 | 0.26 | 0.96 |
| zero | group BAR against group lasso | 36 | 0.67 | 0.56 | 0.97 | 0.47 | 0.81 |

Penalized choices with no zero group (settings 3, 4, 7, 8): is a support with a zero group on the path, and what does it cost (best such support minus the chosen one)?

| setting | method | data sets with no zero group | zero group on the path (eligible) | penalized: change in -2 loglik | change in log(n) k | BIC difference | refit: change in -2 loglik | refit BIC difference | first lambda index with a zero group, when none is eligible |
|---|---|---|---|---|---|---|---|---|---|
| 3 | group BAR | 36 | 36 | -33.3 [-38.8, -26.2] | 42.4 [42.4, 42.4] | 14.4 [6.6, 19.1] | -35.0 [-40.0, -28.5] | 11.8 [5.8, 16.6] | - |
| 3 | adaptive group lasso | 36 | 36 | -32.4 [-65.2, -17.3] | 63.6 [42.4, 84.8] | 23.3 [13.1, 36.4] | -41.8 [-67.1, -24.7] | 20.8 [14.1, 37.9] | - |
| 3 | group lasso | 85 | 85 | -40.1 [-64.9, -25.1] | 84.8 [42.4, 127.2] | 37.2 [21.8, 56.5] | -49.7 [-67.4, -38.6] | 24.6 [9.0, 46.2] | - |
| 4 | group BAR | 21 | 21 | -42.3 [-244.4, -36.3] | 84.8 [42.4, 339.1] | 16.6 [6.1, 68.0] | -41.5 [-79.6, -38.6] | 8.8 [2.6, 81.3] | - |
| 4 | adaptive group lasso | 22 | 22 | -31.5 [-52.5, -22.5] | 42.4 [42.4, 84.8] | 19.5 [12.7, 29.4] | -41.7 [-72.1, -31.2] | 11.7 [1.9, 33.7] | - |
| 4 | group lasso | 54 | 54 | -54.6 [-82.1, -28.5] | 84.8 [42.4, 127.2] | 24.3 [13.4, 36.2] | -58.3 [-78.5, -41.6] | 22.9 [8.1, 42.3] | - |
| 7 | group BAR | 7 | 7 | -38.8 [-41.0, -36.1] | 42.4 [42.4, 42.4] | 3.6 [1.4, 6.3] | -40.5 [-41.1, -38.0] | 1.9 [1.3, 4.3] | - |
| 7 | adaptive group lasso | 32 | 32 | -40.5 [-71.7, -25.8] | 84.8 [42.4, 84.8] | 16.1 [9.3, 27.2] | -52.4 [-88.5, -40.1] | 5.8 [-4.6, 22.7] | - |
| 7 | group lasso | 78 | 77 | -78.8 [-99.8, -44.9] | 127.2 [84.8, 169.5] | 41.1 [26.2, 61.6] | -77.9 [-98.2, -60.7] | 35.0 [9.8, 64.0] | - |
| 8 | group BAR | 4 | 4 | -97.7 [-161.8, -34.5] | 148.4 [42.4, 254.3] | 49.0 [18.8, 80.0] | -72.4 [-104.9, -37.5] | 80.8 [15.1, 144.1] | - |
| 8 | adaptive group lasso | 13 | 13 | -64.3 [-79.4, -33.7] | 84.8 [42.4, 84.8] | 12.0 [5.4, 29.9] | -76.0 [-93.1, -55.8] | 7.8 [-8.3, 18.1] | - |
| 8 | group lasso | 42 | 39 | -60.3 [-85.2, -36.9] | 84.8 [84.8, 127.2] | 28.5 [17.8, 42.7] | -64.4 [-77.2, -48.4] | 18.2 [6.1, 39.4] | 47.5 [46.2, 48.8] |

## Common nu: the true nu (oracle)

| setting | method | data sets | same choice | both true groups, penalized | both, refit | part MCC, penalized | part MCC, refit | overall MCC, penalized | overall MCC, refit | no zero group, penalized | no zero group, refit |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | group BAR | 100 | 0.94 | 0.66 | 0.65 | 0.87 | 0.86 | 0.62 | 0.62 | 0.36 | 0.38 |
| 3 | adaptive group lasso | 100 | 0.56 | 0.85 | 0.79 | 0.90 | 0.91 | 0.64 | 0.58 | 0.36 | 0.56 |
| 3 | group lasso | 100 | 0.51 | 0.94 | 0.90 | 0.81 | 0.89 | 0.45 | 0.50 | 0.85 | 0.84 |
| 4 | group BAR | 100 | 0.93 | 0.34 | 0.32 | 0.71 | 0.72 | 0.60 | 0.61 | 0.21 | 0.20 |
| 4 | adaptive group lasso | 97 | 0.52 | 0.64 | 0.54 | 0.79 | 0.77 | 0.65 | 0.60 | 0.23 | 0.33 |
| 4 | group lasso | 99 | 0.43 | 0.86 | 0.86 | 0.81 | 0.90 | 0.58 | 0.56 | 0.55 | 0.67 |
| 7 | group BAR | 100 | 0.94 | 0.58 | 0.58 | 0.84 | 0.84 | 0.70 | 0.70 | 0.07 | 0.08 |
| 7 | adaptive group lasso | 97 | 0.57 | 0.88 | 0.75 | 0.95 | 0.90 | 0.68 | 0.64 | 0.33 | 0.41 |
| 7 | group lasso | 100 | 0.41 | 1.00 | 1.00 | 0.70 | 0.96 | 0.43 | 0.51 | 0.78 | 0.92 |
| 8 | group BAR | 100 | 0.94 | 0.38 | 0.36 | 0.75 | 0.75 | 0.67 | 0.67 | 0.04 | 0.04 |
| 8 | adaptive group lasso | 98 | 0.62 | 0.58 | 0.51 | 0.82 | 0.80 | 0.67 | 0.65 | 0.13 | 0.23 |
| 8 | group lasso | 100 | 0.39 | 1.00 | 1.00 | 0.73 | 0.94 | 0.59 | 0.57 | 0.42 | 0.69 |
| 9 | group BAR | 50 | 0.92 | 0.54 | 0.46 | 0.82 | 0.79 | 0.91 | 0.90 | 0.00 | 0.00 |
| 9 | adaptive group lasso | 50 | 0.66 | 0.98 | 0.64 | 0.99 | 0.86 | 1.00 | 0.93 | 0.00 | 0.00 |
| 9 | group lasso | 50 | 0.66 | 0.98 | 0.84 | 0.96 | 0.93 | 0.94 | 0.95 | 0.00 | 0.00 |

Classes, penalized choice (rows) against refit choice (columns), count part (settings 3, 4, 7, 8) and zero part (setting 9):

count part, group BAR:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 188 | 7 | 1 | 0 |
| passed over, clean fit on the path | 3 | 117 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 60 | 18 |
| not on the path | 0 | 0 | 0 | 6 |

count part, adaptive group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 251 | 37 | 1 | 0 |
| passed over, clean fit on the path | 3 | 72 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 24 | 0 |
| not on the path | 0 | 0 | 0 | 4 |

count part, group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 368 | 3 | 8 | 0 |
| passed over, clean fit on the path | 7 | 6 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 7 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, group BAR:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 23 | 4 | 0 | 0 |
| passed over, clean fit on the path | 0 | 23 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, adaptive group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 32 | 17 | 0 | 0 |
| passed over, clean fit on the path | 0 | 1 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

zero part, group lasso:

| penalized \ refit | both chosen | passed over, clean fit on the path | both only with a wrong group | not on the path |
|---|---|---|---|---|
| both chosen | 41 | 7 | 1 | 0 |
| passed over, clean fit on the path | 1 | 0 | 0 | 0 |
| both only with a wrong group | 0 | 0 | 0 | 0 |
| not on the path | 0 | 0 | 0 | 0 |

The one-group step on the refits (best clean support against the best one-group support on the same path; median [quartiles]; clean minus one-group):

| part | method | data sets | change in -2 loglik | change in log(n) k | refit BIC difference | clean preferred |
|---|---|---|---|---|---|---|
| count | group BAR | 168 | -36.8 [-49.8, -26.6] | 42.4 [42.4, 42.4] | 11.3 [-0.4, 19.7] | 0.26 |
| count | adaptive group lasso | 348 | -118.0 [-295.4, -33.1] | 42.4 [42.4, 84.8] | -61.3 [-240.3, 11.5] | 0.69 |
| count | group lasso | 300 | -187.2 [-318.3, -103.1] | 42.4 [42.4, 42.4] | -134.1 [-269.7, -50.0] | 0.97 |
| zero | group BAR | 50 | -52.2 [-64.2, -41.5] | 55.3 [55.3, 55.3] | 3.0 [-8.9, 13.7] | 0.46 |
| zero | adaptive group lasso | 49 | -62.4 [-72.1, -43.5] | 55.3 [55.3, 55.3] | -7.1 [-16.9, 11.8] | 0.63 |
| zero | group lasso | 36 | -65.2 [-73.3, -60.3] | 55.3 [55.3, 55.3] | -9.9 [-18.1, -5.0] | 0.81 |

Data sets where both paths hold a clean and a one-group support with a refit:

| part | pair | data sets | same refit choice | group BAR keeps both, penalized | the lasso keeps both, penalized | group BAR keeps both, refit | the lasso keeps both, refit |
|---|---|---|---|---|---|---|---|
| count | group BAR against adaptive group lasso | 151 | 0.42 | 0.26 | 0.79 | 0.25 | 0.64 |
| zero | group BAR against adaptive group lasso | 49 | 0.78 | 0.53 | 0.98 | 0.45 | 0.63 |
| count | group BAR against group lasso | 124 | 0.08 | 0.25 | 0.96 | 0.23 | 0.95 |
| zero | group BAR against group lasso | 36 | 0.67 | 0.56 | 0.97 | 0.47 | 0.81 |

Penalized choices with no zero group (settings 3, 4, 7, 8): is a support with a zero group on the path, and what does it cost (best such support minus the chosen one)?

| setting | method | data sets with no zero group | zero group on the path (eligible) | penalized: change in -2 loglik | change in log(n) k | BIC difference | refit: change in -2 loglik | refit BIC difference | first lambda index with a zero group, when none is eligible |
|---|---|---|---|---|---|---|---|---|---|
| 3 | group BAR | 36 | 36 | -33.3 [-38.8, -26.2] | 42.4 [42.4, 42.4] | 14.4 [6.6, 19.1] | -36.2 [-40.5, -29.0] | 9.8 [5.0, 15.4] | - |
| 3 | adaptive group lasso | 36 | 36 | -32.4 [-65.2, -17.3] | 63.6 [42.4, 84.8] | 23.3 [13.1, 36.4] | -39.8 [-62.5, -24.0] | 22.1 [17.4, 36.5] | - |
| 3 | group lasso | 85 | 85 | -40.1 [-64.9, -25.1] | 84.8 [42.4, 127.2] | 37.2 [21.8, 56.5] | -49.9 [-62.0, -38.7] | 26.0 [10.1, 50.3] | - |
| 4 | group BAR | 21 | 21 | -42.3 [-244.4, -36.3] | 84.8 [42.4, 339.1] | 16.6 [6.1, 68.0] | -40.3 [-45.8, -39.2] | 3.1 [1.9, 15.2] | - |
| 4 | adaptive group lasso | 22 | 22 | -31.5 [-52.5, -22.5] | 42.4 [42.4, 84.8] | 19.5 [12.7, 29.4] | -40.8 [-71.6, -26.0] | 13.2 [1.6, 32.0] | - |
| 4 | group lasso | 54 | 54 | -54.6 [-82.1, -28.5] | 84.8 [42.4, 127.2] | 24.3 [13.4, 36.2] | -59.8 [-76.7, -40.7] | 21.1 [7.8, 43.9] | - |
| 7 | group BAR | 7 | 7 | -38.8 [-41.0, -36.1] | 42.4 [42.4, 42.4] | 3.6 [1.4, 6.3] | -39.0 [-40.8, -38.3] | 3.4 [1.6, 4.1] | - |
| 7 | adaptive group lasso | 32 | 32 | -40.5 [-71.7, -25.8] | 84.8 [42.4, 84.8] | 16.1 [9.3, 27.2] | -50.5 [-77.7, -39.8] | 7.0 [0.4, 24.3] | - |
| 7 | group lasso | 78 | 77 | -78.8 [-99.8, -44.9] | 127.2 [84.8, 169.5] | 41.1 [26.2, 61.6] | -72.7 [-91.2, -57.1] | 39.3 [13.0, 77.3] | - |
| 8 | group BAR | 4 | 4 | -97.7 [-161.8, -34.5] | 148.4 [42.4, 254.3] | 49.0 [18.8, 80.0] | -69.4 [-101.8, -38.3] | 76.2 [17.3, 136.4] | - |
| 8 | adaptive group lasso | 13 | 13 | -64.3 [-79.4, -33.7] | 84.8 [42.4, 84.8] | 12.0 [5.4, 29.9] | -64.4 [-85.5, -56.9] | 10.2 [4.7, 22.5] | - |
| 8 | group lasso | 42 | 39 | -60.3 [-85.2, -36.9] | 84.8 [84.8, 127.2] | 28.5 [17.8, 42.7] | -59.2 [-77.6, -46.3] | 26.2 [8.5, 45.6] | 47.5 [46.2, 48.8] |

## Supports with no refit

1117 of 15084 (no start converged); by size k: 8: 6, 16: 6, 24: 3, 32: 1, 40: 12, 48: 48, 56: 88, 64: 192, 72: 370, 80: 391.

