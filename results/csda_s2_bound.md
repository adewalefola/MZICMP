# Stage S2: data sets with phi-hat at a bound (notes/CSDA_PHASE1_SPEC.md; descriptive, oracle description)

Stage G3 grBAR_free: 800 data sets, 798 finished. phi-hat at a bound: 12 (lower bound -6: 10; upper bound 3: 2), 1.5% of those finished.

By setting (at a bound / finished): 1: 1 / 100; 2: 8 / 99; 3: 0 / 100; 4: 3 / 100; 5: 0 / 100; 6: 0 / 99; 7: 0 / 100; 8: 0 / 100.

Of these, chosen groups empty: 9; grid start used: 3.

Profiles: 12 data sets read, 12 finished.

Reading guide: chosen support has the lower or equal BIC 9; true support has the lower BIC 3.

| setting | r | true nu | phi-hat | chosen groups | chosen BIC (path) | best BIC, chosen support | best BIC, true support | true support's profile peak (phi) | kind |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 81 | 0.5 | -6.00 | {} | 824.71 | 824.71 | 853.16 | inside (-0.50) | chosen support has the lower or equal BIC |
| 2 | 32 | 0.5 | -6.00 | {} | 768.24 | 768.24 | 820.13 | inside (-1.00) | chosen support has the lower or equal BIC |
| 2 | 46 | 0.5 | -6.00 | {} | 708.07 | 708.07 | 680.14 | inside (0.25) | true support has the lower BIC |
| 2 | 48 | 0.5 | 3.00 | {1,2,3,4,5,6,7,8,9,10} | 756.03 | 755.39 | 756.58 | inside (0.00) | chosen support has the lower or equal BIC |
| 2 | 54 | 0.5 | -6.00 | {} | 741.68 | 741.68 | 732.29 | inside (-0.25) | true support has the lower BIC |
| 2 | 61 | 0.5 | -6.00 | {} | 717.59 | 717.59 | 738.38 | inside (-0.25) | chosen support has the lower or equal BIC |
| 2 | 71 | 0.5 | -6.00 | {} | 713.55 | 713.55 | 769.48 | inside (-1.25) | chosen support has the lower or equal BIC |
| 2 | 76 | 0.5 | -6.00 | {} | 717.05 | 717.05 | 727.06 | inside (-0.50) | chosen support has the lower or equal BIC |
| 2 | 96 | 0.5 | 3.00 | {1,2,3,4,5,6,7,8,9,10} | 820.23 | 815.39 | 823.40 | inside (-0.50) | chosen support has the lower or equal BIC |
| 4 | 31 | 0.5 | -6.00 | {2} | 736.49 | 717.92 | 736.63 | inside (-0.25) | chosen support has the lower or equal BIC |
| 4 | 54 | 0.5 | -6.00 | {} | 744.56 | 744.56 | 758.78 | inside (-0.75) | chosen support has the lower or equal BIC |
| 4 | 71 | 0.5 | -6.00 | {} | 784.66 | 784.66 | 742.67 | inside (0.00) | true support has the lower BIC |

Profile peaks by support (grid phi of the largest log-likelihood):

| support | data sets | peak at the lower bound | inside | at the upper bound | grid points converged (median of 37) |
|---|---|---|---|---|---|
| empty | 12 | 12 | 0 | 0 | 37 |
| true | 12 | 0 | 12 | 0 | 37 |
| chosen | 3 | 0 | 1 | 2 | 13 |

