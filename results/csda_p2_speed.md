# Stage P2 rerun for speed: series against hybrid (notes/CSDA_PHASE1_SPEC.md, Amendment P2-2)

Fits: 40; finished on both: 40; region table hash: ec4c52a7ae451675.

Speed-up (series time / hybrid time), median [quartiles] over the fits finished on both: 1.02 [1.01, 1.08]; range 0.97 to 34.75.

Clear-gain criterion (median at least 3 times faster on the profiled typical fits): NOT MET.

Chosen groups identical, hybrid against series: 40 of 40. Series rerun against the Stage P1 fit: 40 of 40.

Total time: series 16642 s, hybrid 7785 s.

| fit type | fits | series s (median) | hybrid s (median) | speed-up median [quartiles] | groups identical |
|---|---|---|---|---|---|
| gALasso_bar | 10 | 64 | 64 | 1.02 [1.00, 1.07] | 10 |
| gLasso_bar | 10 | 64 | 61 | 1.03 [1.00, 1.05] | 10 |
| grBAR_free | 10 | 151 | 147 | 1.01 [1.00, 1.01] | 10 |
| grBAR_true | 10 | 179 | 88 | 1.25 [1.08, 14.06] | 10 |

| setting | series s (sum of 4 fits) | hybrid s | speed-up of the sum |
|---|---|---|---|
| 1 | 259 | 204 | 1.27 |
| 2 | 2975 | 259 | 11.47 |
| 3 | 458 | 408 | 1.12 |
| 4 | 6865 | 2591 | 2.65 |
| 5 | 121 | 122 | 0.99 |
| 6 | 920 | 910 | 1.01 |
| 7 | 1213 | 1196 | 1.01 |
| 8 | 1953 | 270 | 7.24 |
| 9 | 1250 | 1233 | 1.01 |
| 10 | 629 | 593 | 1.06 |

No fit's chosen groups differ.
