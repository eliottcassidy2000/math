# The unrestricted 65,536-row additive seam is exact: 268,402,688

Use the [signed clique / rectangle bootstrap](https://github.com/eliottcassidy2000/math/blob/9bdfc664490fdf581300e173afcb516736c407fb/research/heraclitus_additive_seam_exact_16384_signed_rectangle_feedback_20261213.md) and the [matched optimal-half theorem and next gap](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). The resulting minima and first nonminimum lower bounds are:

| Rows | Exact minimum | Nonminimum floor |
| ---: | ---: | ---: |
| 16,384 | 16,769,024 | 16,770,508 |
| 32,768 | 67,092,480 | 67,095,548 |
| 65,536 | 268,402,688 | 268,409,224 |

The middle exact minimum agrees with the [independent 16,384/32,768 replay](https://github.com/eliottcassidy2000/math/blob/5ce468fecca9c97846fc3cdd57dd0cf01b5127f0/research/additive_seam_16384_32768_bootstrapped_signed_rectangle_certificate.md). To propagate beyond it, the relevant quantity is its *nonminimum* floor, not merely its minimum.

At rank 15 with half floor 16,770,508, the signed clique/half budget gives 67,093,464 in the no-optimal-half branch. The coupled rectangle scan improves that to 67,095,548. The pullback is smaller, and any nonminimum in the optimal-half branch exceeds the pullback by at least 3q/8, so the new nonminimum floor holds over all boards. At rank 16, entering this improved half floor gives raw signed bound 268,404,943, which rounds up to even, again already above the pullback. The coupled scan improves this further to 268,409,224. The optimal-half branch has its usual join lower bound, equal to the pullback, and its gap is again larger than the claimed nonminimum floor.

At 65,536 every optimizer therefore has an optimal affine half. Matching its eight fiber classes across the join gives precisely eight parallel affine 13-flats, with errors inside the flats only. The three-bit pullback attains the bound. Nothing here claims that the nonminimum floors are attained or closes all ranks.

[Standalone replay](./replays/additive_seam_65536_nonminimum_bootstrap_20261213.js) recomputes the previous ranks, checks the raw rank-15 and rank-16 bounds, and rejects every even total up to each new floor. The rectangle comparison and monotonicity test are the same as in the linked rank-14 proof.
