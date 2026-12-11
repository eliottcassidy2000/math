# Six-block disjointness, 21-visible inverse game

Continuation of the five-block certificate on this branch. Not a claim about convergence of integer Collatz orbits.

For each of 774,840,978 valid compressed coordinates, an exact streamed subtraction of the horizon-512 array from the horizon-1388 array gives:

| Difference | Coordinates |
|---:|---:|
| 1770 | 732,279,734 |
| 1771 | 42,561,244 |

The independent terminal-step comparison from 1242 to 1388 gave 295 on 762,464,519 coordinates and 296 on 12,376,459. The original 146-step bounds propagate to all horizons at least 512 by monotonicity and additive homogeneity of the Bellman operator; the same argument propagates the new 876-step bounds. Since six increments in {295,296} sum to at most 1771, the six sets of coordinates attaining 296 in consecutive blocks are disjoint, for every base horizon at least 512.

The asymptotic rate is therefore in [295/146, 1771/876]. Maximizing 876 times the raw value minus 1771 times the horizon over the initial sufficient window gives 4266 at horizon 6; the 876-step bound propagates the resulting upper affine envelope. This yields raw upper intercept 4266/876 at slope 1771/876.

Replay: align exact packed snapshots h=512 and h=1388, decompress, mask to the valid coordinates of the prior certificate, and subtract elementwise in signed precision. The compressed SHA-256 hashes respectively are `a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d` and `bcd329ccdd146274b87d7267f3caa41f940c67d372e157c37cbb5d7db68d35ae`. The terminal compressed size is 270,759,766 bytes.

The next test is whether the difference h=1534 minus h=512 remains in {2065,2066}, which would give an analogous seven-block bound.
