# Sixteen disjoint increments at depth 21 in the finite inverse Collatz game

11 December 2026. This is the 21-visible **finite inverse Bellman game**, not convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
| 2702 to 2848 | 295 | 769167286 | 296 | 5673692 |
| 512 to 2848 | 4720 | 636155867 | 4721 | 138685111 |

Each row covers the entire 774,840,978-lane state vector. The continuation scanner and the independent streaming comparator agree on the lag-146 histogram. The latter also independently checks h512 against h2848. It restores signed lane offsets, verifies the common raw-max prefix and complete compressed frames, and finds the raw intercept below.

The Bellman update is monotone and commutes with adding a constant. Therefore each displayed lower and upper difference persists at every later start. Since 2336 = 16*146 and 4720 = 16*295, every lane has a +296 gain at most once over any sixteen consecutive lag-146 blocks starting at h>=512. The exact bracket for asymptotic growth is

    295/146 <= growth rate <= 4721/2336,  width 1/2336.

This improves [the fifteen-block bracket](euclid_collatz21_fifteen_block_disjoint_certificate_20261211.md), of width 1/2190. The raw maximum satisfies the corresponding upper affine bound with intercept 11386/2336, attained at h=6 (raw maximum 17). The finite scan maximizes 2336*R_h-4721*h on the available prefix, and propagation on the raw maxima extends it for all horizons. This does not identify the rate exactly.

## Replay contract

The packed frame is seven little-endian 32-bit words, 258280326 groups of four bytes (first three physical lanes), then signed little-endian raw maxima from h=0 to the terminal horizon, then 16*367 diagnostic bytes. Frozen frames:

- h512 SHA-256 a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d; header (922624,20,512,1017,1036,1039,367).
- h2702 SHA-256 be277790b63161cea1bf2c0eb0b51c36abd5cec96f6f93e1985a933a1f85a20c; header (922624,20,2702,5442,5461,5464,367).
- h2848 SHA-256 13e3f4b7b99ab9a7932054fd466f5af3c4195381f6cfa69cf8038b84895de38d; header (922624,20,2848,5737,5756,5759,367); 264062422 compressed bytes.

Add 5737-5442=295 or 5737-1017=4720 to the byte differences respectively. As before this is an exact prefix-and-propagation certificate, not a fit. The next full-vector horizon is 2994.
