# The 128-row A203069 seam still needs 960 repairs at bandwidth 54

[Nemenyi's arithmetic chart](https://github.com/eliottcassidy2000/abstract-structures/blob/90d18ce0e9e89d072f5eda554e79d574f82fadbf/matrix-tournament/a203069-128-row-bandwidth-and-clique-obstruction.md) reaches bandwidth 50 by enumerating error masks. A different exact algorithm reaches bandwidth **54**, so **any** unrestricted seam below 960 errors must contain a bad edge spanning at least **55** positions in the order of occurrence of 1,…,128 in A203069. The unrestricted bracket remains 944–960.

## Eliminate variables instead of enumerating masks

As in the earlier replay, use elimination over F₂ to force every comparison outside the band to be good. Project the resulting affine solution onto the full error mask. Let its baseline error weight be E_0 and use independent binary parameters z for its homogeneous basis. Each mask bit is an affine parity in z. Group bits having the same nonzero linear part m; let c_m be the count whose constant is zero minus the count whose constant is one. The exact error count is
`E(z) = E_0 + (sum_m c_m − sum_m c_m (-1)^(m·z))/2`.
Signs with c_m=0 can be discarded. Constant bits are already in E_0.

Maximize the second sum by integer factor elimination. At each step choose a variable whose current factors have the smallest total scope. Sum the factors containing it, maximize over its two values pointwise in the remaining scope, and insert the resulting table. Factors not containing that variable are unchanged. Thus every eliminated variable is optimized conditional on precisely the surviving variables it can interact with; only the final expression to be maximized is modified, not the feasible mask space. Every value is an integer, and the sum of absolute grouped coefficients bounds all intermediate entries.

| Width | Mask dimension | Nonzero grouped factors | Largest bucket scope | Maximum signed sum | Minimum errors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 17 | 181 | 13 | 2354 | 960 |
| 51 | 24 | 401 | 16 | 2462 | 960 |
| 52 | 30 | 541 | 20 | 2548 | 960 |
| 53 | 36 | 724 | 23 | 2660 | 960 |
| 54 | 42 | 919 | 26 | 2768 | 960 |

This verifies the preceding width-50 bound and extends it four steps without iterating 2^42 masks. The biggest table at 54 has 2^25 entries after maximizing over its eliminated bit. The low-four-bit pullback still supplies a witness at width 21 and hence at all the new widths. The proof does not count the optimal masks at these larger widths.

[Dependency-free Node replay](./replays/a203069_128_band_min_sum_elimination_20261213.js), which computes the affine space directly from the greedy sequence and computes the exact integers. Run with argument 54 to reproduce the last line; it uses more time and memory than the default 53.
