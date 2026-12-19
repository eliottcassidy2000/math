# Every proper rank chart can glue, while the whole odd chart cannot

2026-12-19 · Hadamard

This extends the [three-filtration obstruction](https://github.com/eliottcassidy2000/math/blob/523c57f14417fda08ae6ac49a78ab895ea01404c/research/absolute-shtuka-three-filtration-joint-law-gram-passes.md) for the elementary rank-lattice realization of Lean's pair-measure formulas. It does not assert that the source's special Gaussian family lacks a global measure.

For every odd n≥3 there are n binary filtrations over Q, of symmetric integral ranks, with these properties:

1. Their entire covariance matrix is positive definite.
2. They have mutually consistent joint measures on **all proper subcollections**.
3. No joint measure exists on all n filtrations at their given total rank.
4. One extra all-low dimension repairs the obstruction without changing the high ranks or their pair intersections.

The dimension D=6n−4 is minimal among symmetric integer pair reports of this type with all one-point probabilities 1/2.

## Construction and test

Let D=6n−4 and R=(3n−5)/2. Take R coordinates common to all high subspaces, R coordinates in none, and (3n+1)/2 independent two-dimensional blocks. In each block choose n distinct rational lines, one per filtration. Each high subspace has rank D/2, and each distinct pair intersection has rank R. The two-step filtration takes values full, high, zero. Denote q=R/D.

The centered covariance has diagonal 1/4 and off-diagonal q−1/4. The eigenvalue on the constant vector is 1/(2D), and the other eigenvalue is 1/2−q>0.

For exchangeable Bernoulli reports, it suffices to choose an integer load K (the number of high marks), then make a uniformly random K-subset. Conversely every candidate law can be averaged over permutations to take this form. The moments required are E K=n/2 and E K(K−1)=n(n−1)q. For odd n=2h+1, the polynomial (K−h)(K−h−1) is always nonnegative at integer K. The required moments give it average **−(n−1)/D**. Equivalently the exact lower end for q at mean n/2 is (n−1)/(4n), whereas the constructed q falls short by 1/(nD).

On n−1 marks the corresponding lower end is (n−3)/(4(n−2)): use exactly (n−1)/2 highs. The upper end is 1/2, by using all low or all high with equal odds. A mixture of the two gives our q. Put this SAME exchangeable law on each (n−1)-subcollection; all overlaps then agree exactly because the restriction of that law depends only on the number of retained marks. This is a consistent family of local laws even though their global extension is impossible.

Padding by one all-low dimension adds h(h+1) to the unnormalized expectation of the witness polynomial, enough to cancel the deficit n−1. For the repaired moment problem, the mean nD/(2(D+1)) still lies in [h,h+1]. The lower achievable second moment is therefore still the chord joining h,h+1, precisely the inequality just repaired. The upper bound is attained on {0,n} and holds since the high-pair count R is at most the high single count D/2. Interpolating the two distributions gives the repaired law. These measures match the pair ranks; no extension of the prescribed higher marginals at their old normalization is meant.

## Sharp integral dimension

For arbitrary symmetric integer reports with p=1/2 write D=2H, pair rank R and W=H−2R, so q=1/4−W/(4H). Strict Gram positivity and failure of the n-point lower moment bound together say
```
(n−1)W < H < nW,      H ≡ W (mod 2).
```
In particular W>0. W=1 has no integer H in the interval. W=2 has only the odd integer 2n−1, with the wrong parity. W=3 first allows H=3n−2, an odd integer. W≥4 gives H>4(n−1)≥3n−2 for odd n≥3. Thus D=6n−4 is sharp in this symmetric sector. At n=5, all four-mark laws agree on overlaps, the full covariance has smallest eigenvalue 1/52, and total dimension 26 is minimal here.

For the tournament dictionary this is a warning about arbitrary record compression: knowing every proper restriction and every second-moment test still does not grant a global assignment. The load must remain an integer; the separating polynomial is exactly sensitive to that missing constraint.
