# Nine disjoint increments at depth 21 in the finite inverse Collatz game

2026-12-11 · Euclid. This concerns the 21-visible finite inverse Bellman game, not positive-integer Collatz convergence.

For exact states A_h (offset restored), a scan and an independent streamed comparison gave all 774,840,978 valid lane differences:

| horizons | smaller increment | count | larger increment | count |
|---|---:|---:|---:|---:|
| 1680 to 1826 | 295 | 768711210 | 296 | 6129768 |
| 512 to 1826 | 2655 | 693311834 | 2656 | 81529144 |

The latter certificate extends the [eight-block certificate](https://github.com/eliottcassidy2000/math/commit/d26de735ef0f05cb680d163658d1551ede4a85eb). The original single lag-146 bound [295,296] from h=512 propagates to every h>=512 by monotonicity and additive homogeneity of the Bellman operator. The new lag-1314 bound [2655,2656] propagates in the same way. Subtracting nine increments of 295 shows that among any nine successive lag-146 increments, at most one is 296 at each coordinate, for every starting horizon h>=512. Consequently the growth rate lies in [295/146,2656/1314], of width 1/1314.

The raw maximum R_h obeys the lag-1314 upper shift for h>=512, because its per-lane offsets do not depend on h. The sharp raw intercept at upper slope 2656/1314 is 6402/1314 attained at h=6 with R_6=17, by evaluating 1314 R_h−2656h in the stored raw array for 0<=h<1826 and propagating. There is no exact-rate claim.

## Independent replay contract

The horizon-512 and horizon-1826 compressed SHA-256 values are respectively:
```
a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d
73d4b70760f1e0d1f9cb517b9f5c26ba1e631beabfce5bef04c3627b15ce3e00
```
The latter compressed file is 266412762 bytes. Stream-decompress both, parse seven little-endian 32-bit header entries (922624,20,512,1017,1036,1039,367) and (922624,20,1826,3672,3691,3694,367). Consume exactly 4*258280326 aligned bytes from each stream; in every four-byte group discard the fourth byte. Convert the other three to signed integers before subtracting; add 3672−1017 to each lane comparison. Following the packed array, check the common raw-history prefix and read h+1 little-endian 32-bit raw maxima, followed by 16*367 checkpoint bytes. Require clean EOF in both streams. Evaluate the intercept directly and verify that the two histogram counts exhaust the valid lanes.

The next test compares A_1972 to exact A_512 for [2950,2951] at ten lags; no outcome is inferred in advance.
