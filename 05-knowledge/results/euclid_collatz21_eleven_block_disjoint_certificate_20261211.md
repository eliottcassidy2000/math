# Eleven disjoint increments at depth 21 in the finite inverse Collatz game

2026-12-11. This is about the finite inverse Bellman game, not positive-integer Collatz convergence.

Across all 774,840,978 valid lane values, with the state offset restored:

| horizons | smaller increment | count | larger increment | count |
|---|---:|---:|---:|---:|
| 1972 to 2118 | 295 | 767355885 | 296 | 7485093 |
| 512 to 2118 | 3245 | 673828538 | 3246 | 101012440 |

The first line is the continuation scanner, the second an independent streamed comparison. The earlier lag-146 bracket [295,296] from h=512 propagates to every h>=512 by monotonicity and additive homogeneity. The lag-1606 bracket [3245,3246] propagates the same way. Therefore each lane sees at most one increment of 296 among eleven consecutive lag-146 increments, for any h>=512. The rate lies in [295/146,3246/1606], width 1/1606, improving the [ten-block certificate](euclid_collatz21_ten_block_disjoint_certificate_20261211.md). No exact rate is claimed.

On the checked raw-max prefix, max(1606 R_h−3246h)=7826 at h=6, with R_6=17. The propagated upper bound yields the same global maximum, hence sharp upper intercept 7826/1606.

## Replay contract

Compressed snapshot digests:
```
h512  a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d
h2118 6b06cb348431c04546daf5ddf3718394de2eb620db4cf925748c52ac5c970876
```
The latter is 265793336 bytes. Read seven little-endian header ints: (922624,20,512,1017,1036,1039,367) and (922624,20,2118,4262,4281,4284,367). Stream exactly 4*258280326 bytes apiece, compare the first three bytes of each four-byte group as signed arithmetic after high-minus-low offset correction of 4262−1017. Then read h+1 little-endian raw maxima followed by 16*367 checkpoint bytes, require clean EOF, and compare the common raw prefix before evaluating the upper intercept in the later file.

The next finite check is h2264−h512: expected certificate bracket [3540,3541], not yet verified.
