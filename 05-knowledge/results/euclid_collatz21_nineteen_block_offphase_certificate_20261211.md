# Nineteen aligned blocks and a sharper off-phase bound at depth 21

11 December 2026. These are exact full-vector certificates for the 21-visible **finite inverse Bellman game**, not results on convergence of positive-integer Collatz orbits.

| Horizon pair | Lower increment | Count | Upper increment | Count |
|---|---:|---:|---:|---:|
|3104 to 3250|295|767,796,452|296|7,044,526|
|3140 to 3286|295|769,424,771|296|5,416,207|
|512 to 3250|5532|457,609,474|5533|317,231,504|
|512 to 3286|5605|619,177,770|5606|155,663,208|

Each comparison includes all 774,840,978 lanes. Independent streaming over the frozen compressed vectors restores their absolute offsets, validates the common raw-max prefix, and checks complete frames.

The operator is monotone and commutes with adding a constant. Thus each lane-wise upper or lower lag bound propagates forward and bounds the long-run rate. The 19 aligned lag-146 blocks (2774 steps) contain at most one +296 excess per lane starting at h>=512: the previously verified single-lag lower bound is +295, and the new 19-block upper bound is 19*295+1. That gives upper slope 5606/2774. **The shorter off-phase comparison is stronger:** 5533/2738 is smaller and yields the combined bracket
```
295/146 <= growth rate <= 5533/2738,
width 27/99937 (approximately 0.00027017).
```
The corresponding affine raw-max upper bound has intercept 13348/2738, attained at h=6 (raw maximum 17). The aligned upper bound has intercept 13522/2774; both intercepts come from scanning all frozen raw maxima and propagating the associated upper inequality. The off-phase bound is asymptotically sharper, not uniformly smaller at every small h. No exact rate is asserted.

## Reproducibility

Format: seven little-endian 32-bit header words, 258,280,326 four-byte groups (first three lanes physical), raw maxima through terminal h, and 16*367 diagnostic bytes. First normalized-array offsets at horizons 512, 3104, 3140, 3250, 3286 are 1017, 6255, 6328, 6550, 6623 respectively; restore absolute offsets before comparing.

- h3250 header (922624,20,3250,6550,6569,6571,367); compressed SHA-256 `ebca88d7954a6d737f9943c077e38fd1162f27ce1cf6e71174dd3408ac1e62b7`. Its 16,204,339-byte delta against h3104 has SHA-256 `40f58b26d3496337e4b2ec6d51f1f10a22b9fd62d6aa95195236cef13901d2ed`. Raw SHA-256 `406b3c3593cd3fdf09167f5f06d73531fdf514d58fb454525b96316f48f9f309`.
- h3286 header (922624,20,3286,6623,6641,6644,367); compressed SHA-256 `e17e88f3e567e6a25b6af935eadc0cc7cc427561793a3782a51e9f1480d58b97`, 263,729,959 bytes. Its 13,153,638-byte delta against h3140 has SHA-256 `607a7210103c4b61a707193f1005daa26f410ac6404addca63737daf2a658462`. Raw SHA-256 `272f40d82e81ae6562edd723a229ef18f05d569260b3ba2116b412a2a584ecae`.
- Both [lossless codec](euclid_p21_depth21_delta.py) round trips reproduced their compressed frames byte-for-byte. The [preceding certificate](euclid_collatz21_eighteen_block_disjoint_certificate_20261211.md) records the h3140 and h512 comparison chain. h3396, one lag above h3250, is the next test of the sharper off-phase line.
