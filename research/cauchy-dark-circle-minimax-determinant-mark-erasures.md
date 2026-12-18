# Equal log-energy spacing is minimax against arbitrary mark loss

The [Green determinant formula](https://github.com/eliottcassidy2000/abstract-structures/blob/8bae873ef5c0fdda546bdc73ed56f325976970b1/abstract-concepts/strict-gap-pair-jet-green-determinant-and-optimal-new-mark.md) and [un-erased design theorem](https://github.com/eliottcassidy2000/math/blob/5b7f689951575884e15793f43ff719be02e1c55a/research/weil-dark-circle-green-conditioning-and-multimark-design.md) optimize placements when every mark is retained. Equal log-energy spacing is also the **unique** optimal initial design when any e of the N marks may be lost and the objective is the smallest determinant of the surviving covariance, with N−e≥2.

For circumference L put a=L/N. The exact guaranteed determinant is

    [sinh(a)]^(N−e−1) sinh((e+1)a) / [2(cosh L−1)].

For e≥2 the worst erasures in this design are exactly a contiguous run of e marks. For e=0 or 1 this description is automatic. Losing marks means removing their rows and columns: the survivor covariance is the same periodic Green kernel sampled at the surviving sites, with consecutive gaps merged.

**At the equal design.** Each surviving gap has length k_i a, for positive integers k_i summing to N. Let f(t)=log sinh(t). Since f is strictly concave, a vector with two k_i>1 can have its sum of f strictly *reduced* by moving one unit from the smaller of those two entries to the larger. Hence the smallest product occurs precisely at the integer partition (e+1,1,…,1), in any order; this is contiguous deletion on the circle.

**Any other initial design.** Write its cyclic gaps as g₁,…,g_N. Consider only deletions of e consecutive marks, and average their log determinants over all N rotations of the deletion. Apart from the shared normalization, the average is

    (N−e−1)/N · Σ_i f(g_i)
      + (1/N) Σ_i f(g_i+g_(i+1)+…+g_(i+e)).

The individual gaps have mean a and the merged sums mean (e+1)a. Jensen bounds this average above by the log determinant of the worst equal-spaced deletion. If the g_i are not all equal, the first term is strictly smaller, since N−e−1≥1. The worst deletion of the competing design is bounded by the average of these contiguous deletions. This proves minimax optimality and uniqueness up to rotation.

If one mark survives, its determinant is just the diagonal kernel value and no initial design is distinguished. If some marks are already fixed, the uniform-placement conclusion need not be feasible; we have not solved that constrained robust allocation. This is a determinant guarantee under whole-mark losses, not the adversarial wrong-answer budget for [named pair comparisons](https://github.com/eliottcassidy2000/math/blob/90510b08b74242fdc8629adf0ddb56cd81161216/research/cauchy-dark-circle-adaptive-one-error-all-sizes-ear-construction.md).
