# Ten disjoint increments at depth 21 in the finite inverse Collatz game

2026-12-11. This is a certificate for the finite inverse Bellman game, not the positive-integer Collatz conjecture.

Across all 774,840,978 valid lane values, with the state offset restored:

| horizons | smaller increment | count | larger increment | count |
|---|---:|---:|---:|---:|
| 1826 to 1972 | 295 | 762842775 | 296 | 11998203 |
| 512 to 1972 | 2950 | 681313631 | 2951 | 93527347 |

The first line is the continuation scanner result. The second is an independent streamed comparison. The earlier lag-146 increment range [295,296] from h=512 propagates to every later horizon by monotonicity and additive homogeneity. The new lag-1460 range [2950,2951] propagates the same way. Thus for any h>=512, at each lane at most one of the ten consecutive lag-146 increments is 296. The rate interval is [295/146,2951/1460], width 1/1460, improving the [nine-block certificate](euclid_collatz21_nine_block_disjoint_certificate_20261211.md). No exact drift is asserted.

The stored raw maximum R_h gives max(1460 R_h−2951h)=7114 at h=6 (R_6=17) on the checked initial segment. The propagated upper bound ensures the same global maximum; its sharp raw intercept at this slope is 7114/1460.

## Replay contract

Use compressed snapshots with SHA-256 values:
```
h512  a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d
h1972 babe7e301952860de2600746146e0d38c7dcfdbb57ecf2ef0712308c15e14c46
```
Their seven little-endian header integers are (922624,20,512,1017,1036,1039,367) and (922624,20,1972,3967,3986,3989,367). The latter compressed file is 264853663 bytes. Consume exactly 4*258280326 packed bytes apiece. In each four-byte group keep the first three, promoting to signed arithmetic before subtracting, and add 3967−1017 to the high-minus-low comparison. Histograms must total 774840978. Then consume h+1 raw integers plus 16*367 checkpoint bytes in each stream and require clean EOF. Compare the two histories on their common prefix. Evaluate the affine intercept from the high raw-max array.

The next test is eleven lag blocks, h2118−h512 in [3245,3246], not yet certified here.
