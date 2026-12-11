# Thirteen disjoint increments at depth 21 in the finite inverse Collatz game

December 11, 2026. This certifies the **finite inverse Bellman game**, not positive-integer Collatz convergence.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
| 2264 → 2410 | 295 | 760813930 | 296 | 14027048 |
| 512 → 2410 | 3835 | 653331772 | 3836 | 121509206 |

Both comparisons cover all 774,840,978 entries. The first is a lag check by the continuation scanner, the second an independent streamed comparison with horizon 512 and restored signed lane offsets. The common raw-max history was also verified.

Monotonicity and additive homogeneity of the Bellman operator propagate the lag-146 [295,296] bound and lag-1898 [3835,3836] bound from horizon 512 to every later horizon. Thus each lane gains 296 at most once among any thirteen consecutive lag-146 blocks in that range. The asymptotic bracket is now

    295/146 <= rate <= 3836/1898,
    width = 1/1898.

The earlier [twelve-block width was 1/1752](https://github.com/eliottcassidy2000/math/blob/75335826d908ded841ece5b25d4b0ae761f2debd/05-knowledge/results/euclid_collatz21_twelve_block_disjoint_certificate_20261211.md). No exact rate is inferred. The raw upper intercept at the new slope is 9250/1898, attained at horizon 6 (R_6=17). The checked prefix 512 through 2409 supplies all starting residues for propagating this bound by lag 1898. The next horizon under test is 2556.

## Replay contract

SHA256 of the horizon-512 frame: a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d. SHA256 of the horizon-2410 frame: 1595ad3c28c9c0e2a2fdba77f663c5a70ee3b757ff47b050fbe91d4310a4d83d (263785847 bytes). The seven little-endian header ints are:
       
    (922624, 20, 512, 1017, 1036, 1039, 367)
    (922624, 20, 2410, 4852, 4871, 4874, 367).

Compare the first three lanes of each of 258280326 four-byte groups, using header offset 4852−1017=3835. Read the h+1 signed little-endian raw maxima, compare the common prefix, then read the 16·367 diagnostic bytes and require clean end of frame. The second histogram and maximum of 1898 R_h−3836h are the independent assertions.
