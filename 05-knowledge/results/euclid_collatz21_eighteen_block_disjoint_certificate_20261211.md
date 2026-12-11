# Eighteen disjoint increments at depth 21 in the finite inverse Collatz game

11 December 2026. This is the 21-visible **finite inverse Bellman game**, not convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
| 2994 to 3140 | 295 | 768241385 | 296 | 6599593 |
| 512 to 3140 | 5310 | 624593977 | 5311 | 150247001 |

All 774,840,978 physical lanes are included. The continuation scanner and independent frozen-frame streaming comparator agree on the lag-146 histogram. The second streaming comparison checks the longer gap against h512, restores the absolute byte offsets, checks the common raw-max prefix, and consumes both complete frames.

The Bellman operator is monotone and commutes with adding constants. The lane-wise lag-146 and lag-2628 inequalities therefore persist at every later start. Since 2628=18*146 and 5310=18*295, every lane has at most one +296 gain in any eighteen consecutive lag-146 blocks starting at h>=512. The rate lies in

    295/146 <= growth rate <= 5311/2628, width 1/2628.

This tightens [the seventeen-block bracket](euclid_collatz21_seventeen_block_disjoint_certificate_20261211.md). The raw-max bound has intercept 12810/2628, attained at h=6 (raw maximum 17), by maximizing the scaled affine intercept on the frozen prefix and propagating the upper inequality. No exact rate is asserted.

## Reproducibility contract

The packed frame begins with seven little-endian 32-bit words, contains 258280326 groups of four bytes (first three physical lanes), then signed raw maxima from h=0 through terminal horizon, then 16*367 diagnostic bytes. The h512 and h2994 baseline checksums are in the preceding certificate. Add 6328−6032=296 and 6328−1017=5311 to the normalized byte differences for the two comparisons respectively.

- h3140 SHA-256 `2d7104411546c78243121e1f400a74a739c2fd1ec6cd8fdca7cfadeaed869e4e`, header (922624,20,3140,6328,6346,6349,367), compressed length 263674439.
- The [lossless delta](euclid_p21_depth21_delta.py) against h2994 is 16409835 bytes with SHA-256 `7472baaca4905c822b80f7e5226ab9ff7b5c69cefa634ded3f868ec826c951ed`. Applying it reconstructed the identical compressed SHA. Raw SHA-256 `215c5f91868fb79fbeb69e3a982aa71cf930e2a572ae96f531979451495fa0fe`.

An auxiliary checkpoint also verified the phase-aligned storage strategy: h3104 minus the h2958 base is one lag-146 block, so an intermediate frame can use a small one-block delta as well. This is storage only; both reported numeric comparisons use the complete data. The next full comparison horizon is 3286.
