# Exact unrestricted additive seam at 524,288 rows: 17,179,607,040

The exact minima extend to **4,294,836,224 at 262,144 rows** and **17,179,607,040 at 524,288 rows**. At either size the minimizing masks are exactly eight parallel affine flats, with bad edges inside the flats only. This reaches rank 19, not all ranks.

Start from [Erdős's rank-17 result](https://github.com/eliottcassidy2000/math/blob/16a8b2f0a435f19ebfb0b456dcbb91914f218460/research/erdos_additive_seam_signed_rectangle_gap_cascade_20261213.md): the exact minimum at 131,072 rows is 1,073,676,288, and the nonminimum floor at 65,536 is 268,423,168. With that stronger half floor, recompute [Shannon's signed clique recurrence](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) at rank 17. The minimum in the no-optimal-half relaxation is **1,073,737,996**. This is above the [matched-half one-row gap](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md), so the next rank-17 total is exactly **1,073,725,440**, attained by a one-row edit of a pullback.

For q rows, each edge appears in q/2−1 affine halves and there are 2(q−1) such halves. Without an optimal half, a half nonminimum floor H therefore gives a full lower bound 4H(q−1)/(q−2), rounded upward to even. When it exceeds the pullback minimum M₀, the [rigid matched join](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) both forces all optimal boards into the classified branch and gives a nonminimum floor at least min(the no-optimal-half floor, M₀+3q/8).

| Rows | Pullback total | No-optimal-half floor | Conclusion |
| ---: | ---: | ---: | --- |
| 262,144 | 4,294,836,224 | 4,294,918,144 | exact; next floor 4,294,918,144 |
| 524,288 | 17,179,607,040 | 17,179,705,344 | exact; next floor 17,179,705,344 |
| 1,048,576 | 68,718,952,448 | 68,718,886,912 | bracket only |

The first two rank-18 and rank-19 next floors are not claimed attainable. The rank-18 optimum agrees with the [independent signed/rectangle certificate](https://github.com/eliottcassidy2000/math/blob/39c4ce3ccd25e4b779021f965a92ce855e90bc1d/research/additive_seam_16384_32768_bootstrapped_signed_rectangle_certificate.md). The last row records precisely where half incidence alone stops.

[Standalone replay](./replays/additive_seam_rank19_incidence_20261213.js) checks the rank-17 signed recurrence and then uses integer arithmetic for the incidence propagation.
