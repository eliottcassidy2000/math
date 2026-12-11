# The off-phase depth-21 bracket holds one lag farther

11 December 2026. Exact computation for the 21-visible **finite inverse Bellman game**, not convergence of positive-integer Collatz.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
|3250 to 3396|295|765,995,761|296|8,845,217|
|512 to 3396|5827|448,764,257|5828|326,076,721|

The scanner and independent frozen-frame compare agree on the lag-146 histogram. Both streaming comparisons include all 774,840,978 lanes, restore absolute offsets, and consume both complete frames. The h512 comparison also verifies the common raw maximum prefix.

As in the [previous certificate](euclid_collatz21_nineteen_block_offphase_certificate_20261211.md), shift-equivariance and monotonicity propagate the inequalities. Thus the best bracket is now
```
295/146 <= growth rate <= 5828/2884,
width 27/105266 (approximately 0.00025649).
```
The raw affine upper intercept is 14060/2884, attained at horizon 6 (raw maximum 17). This improves the h3250 off-phase upper slope 5533/2738. The long increment again has only two consecutive possibilities, even though 8.8 million lanes attained the +296 exceptional increment in the newest short block. This is a bound, not an exact slope.

## Frame contract

h3396 header (922624,20,3396,6845,6864,6866,367), 264,556,429 compressed bytes; SHA-256 `b84217438b057fdde4823dee5f4602a94eaaeba763413ed2bf2f20ba981a17df`. Adding 6845−6550 restores the lag-146 offset; adding 6845−1017 restores the h512 offset. The [lossless delta](euclid_p21_depth21_delta.py) against h3250 is 19,582,358 bytes with SHA-256 `0cbf2048abc2c67d831bb23bdd39620420a34111b6740cc63f6034b20ebb1703`; its raw reconstructed SHA-256 is `11355d9ea33d3dc8cd0d437214c4b7d3bba4581d09d7ad14982ed4d96b4c0151`. Reconstruction reproduced the complete compressed frame byte-for-byte.
