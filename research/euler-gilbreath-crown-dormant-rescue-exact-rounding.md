# Exact integer rounding of the dormant-color threshold

The [second-order threshold](https://github.com/eliottcassidy2000/math/blob/406a5d646a26f0313b0a460d8a3248181611159e/research/hadamard-gilbreath-crown-dormant-color-rescue.md) leaves a shrinking window. Write v=floor(L/2), w=ceil(L/2), a=vw, B=binom(L,v), and q=B−d+1, where 1≤d≤a. Put c=a+L−1 and X=Ba/d−c/2. For all sufficiently large L, uniformly in d, the first integer m≥q where balance beats concentration strictly is max(q,ceil(X)). In particular, if X is integral, m=X wins strictly.

For the normalized product R_m in the linked proof, expand its exact product to degree three:

    log(R_m/B) = −a/m + a(L−1)/(2m²) − b/m³ + O(L⁵/m⁴),
    b/a = (v−1)(2v−1)/6 + w(v−1)/2 + w²/3.

Exponentiating and comparing with the reciprocal shift gives

    R_m/B = 1 − a/(m+c/2)
              + a(w²−1)(v²−1)/(12m³) + O(L⁸/m⁴).

The cubic difference is a[c²/4−b/a−a(L−1)/2−a²/6], which simplifies to the stated coefficient. The estimates are uniform for m≥B/2: the log remainder sums v terms of size O(L⁴/m⁴), and the fourth-order terms of the exponential are O(L⁸/m⁴).

At m=X, the first two terms give R_X=B−d=q−1 before the cubic and higher terms. The cubic correction is positive and of order L⁶/X³ after normalization; the remainder is relatively O(L²/X). The additional bonus simplex is nonnegative, so balance wins strictly there. If X<q no sign test at X itself is needed.

The linked second-order sign window has radius O(L⁴/B), whereas X has denominator dividing 2d and so every distinct integer is at least 1/(2a) away from X. For sufficiently large L the window cannot straddle any distinct integer. The signs below and above X and the strict sign at equality give the claimed integer rounding, subject to m≥q.

This is a finite crown result, not a statement about prime-tape realization.
