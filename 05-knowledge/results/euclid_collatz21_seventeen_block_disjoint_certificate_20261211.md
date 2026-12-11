# Seventeen disjoint increments at depth 21 in the finite inverse Collatz game

11 December 2026. This is the 21-visible **finite inverse Bellman game**, not convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
| 2848 to 2994 | 295 | 769878681 | 296 | 4962297 |
| 512 to 2994 | 5015 | 631193570 | 5016 | 143647408 |

Each comparison covers all 774,840,978 physical lanes. The continuation scanner and a separate streaming replay agree on the lag-146 histogram. A distinct comparison against h512 restores signed lane offsets, verifies the common raw-max prefix and full compressed frames, and gives the long histogram.

The Bellman update is monotone and commutes with adding constants. Each displayed lower and upper inequality therefore persists at every later start. Since 2482=17*146 and 5015=17*295, each lane has at most one +296 gain over any seventeen consecutive lag-146 blocks starting at h>=512. The growth rate is bounded by

    295/146 <= growth rate <= 5016/2482,    width 1/2482.

This improves [the sixteen-block width](euclid_collatz21_sixteen_block_disjoint_certificate_20261211.md) of 1/2336. Maximizing 2482*R_h−5016*h over the raw-max prefix and extending by the upper recurrence proves the raw intercept 12098/2482, attained at h=6 (raw maximum 17). No exact rate is inferred.

## Lossless checkpoint and replay

The packed frame is seven little-endian 32-bit words, 258280326 groups of four bytes (first three physical lanes), then signed raw maxima from h=0 through terminal horizon, then 16*367 diagnostic bytes.

- h512 SHA-256 a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d; header (922624,20,512,1017,1036,1039,367).
- h2848 SHA-256 13e3f4b7b99ab9a7932054fd466f5af3c4195381f6cfa69cf8038b84895de38d; header (922624,20,2848,5737,5756,5759,367).
- h2994 SHA-256 43271b06625800a8608b92f98b8363e2e8e6ee51caabaeb24a12126aec523e93; header (922624,20,2994,6032,6051,6054,367), 264269488 compressed bytes. Its lossless delta against h2848 is only 12284807 bytes with SHA-256 48b63385ffc25d5eb743b65bc1b155f356315df73fee8df357babecf4b226462. The [streaming codec](euclid_p21_depth21_delta.py) reconstructed the *identical compressed SHA* in the replay. Reconstructed raw SHA-256: 52f42246132f569f1992d2e8dfe730c5d67b71c0a5d7a024b4e5886850dfcc2b.

Add offsets 6032−5737=295 or 6032−1017=5015 to the normalized byte differences. The delta is storage only, not an approximation in the scan. The next terminal horizon for the same length increment is h3140.
