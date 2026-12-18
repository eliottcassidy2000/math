# Exact densities of largest minimal ascent obstructions

This combines the [sharp obstruction size](https://github.com/eliottcassidy2000/abstract-structures/blob/473e21ec835f2ae6fb5b721fda3f3b4c1d593488/concepts/fermat-bott-clock/odd-affine-band-ascent-helly-number.md) with the [three- and four-mark density formulas](https://github.com/eliottcassidy2000/math/blob/2e5e40ba1d3b8d4b000350edfa6dfc42c4fe8043/research/collatz-ascent-obstruction-exact-three-and-four-density.md). We count prescribed marks in the local rotation model, not patterns along actual Collatz orbits.

Let δ be the length of a forbidden arc, N=ceil(2/δ)−1 and Y=2−Nδ, so 0<Y≤δ. For N uniform phase starts the ordered circular gaps g_i have the uniform simplex law. Minimal covers are exactly the lists with g_i≤δ and y_i=g_i+g_(i+1)−δ>0 for all i. Then Σy_i=Y.

**Odd N.** The density is exactly **Y^{N−1}**. The equations for g invert by alternating addition: each 2g_i equals δ plus an alternating sum of all y_j. With y_j>0 and Y≤δ, the resulting gaps lie between 0 and δ, so the upper constraints impose nothing further. The linear part I+cyclic shift has determinant 2, and acts by 2 on the sum direction. It therefore has determinant one in absolute value on the sum-zero hyperplane. The full simplex of total Y has Y^{N−1} times the original spacing volume.

On the q-point grid with integer arc length D, put Y_q=2q−ND. The same map gives **(q/N) binom(Y_q−1,N−1)** minimal N-sets, taking the binomial as zero when there are no positive compositions. The inverse has no hidden parity condition: D+Y_q is even for odd N. Each tuple of spacings has q choices of distinguished origin, and each N-set has N such choices.

**Even N=2m.** Instead the y_i on each parity separately sum to L=Y/2. Write these two sequences as a and b. Take the alternating walk with increments a_1,−b_1,…,a_m,−b_m, and write R for its range. Solving for gaps leaves a free alternating coordinate, and its permissible interval has length δ−R. Indeed the signed quantities (−1)^i(g_i−δ/2) differ by signed y_i and must all lie in [−δ/2,δ/2]. The walk's range is at most L≤δ/2. The coordinate map from the N−1 free g_i to g_1 and the first N−2 successive y-values has triangular Jacobian of absolute value one. Hence the density is
[
 (N-1)!\left(\frac{L^{m-1}}{(m-1)!}\right)^2(\delta-\mathbb E R),
]
where a,b are independent uniform compositions of the real mass L (uniform simplex measures). The exact grid count is q/N times the sum of D−R+1 over pairs of *positive integer* compositions of L_q=Y_q/2 into m parts. For N=4, R has mean 5L/6: a_1,b_1 are uniform on [0,L], the maximum is max(a_1,L−b_1), and the minimum is min(0,a_1−b_1). This reproduces the existing four-ascent formula.

The finite formulas matched direct composition enumeration in all 55 applicable cases with 5≤q≤15 and 2≤D<q, excluding N<3 or N>q. Equidistribution transfers the densities to prescribed marks along irrational rotation, since the boundary hyperplanes have measure zero. The parity distinction is exact: odd clocks have no missing coordinate, whereas an even clock retains one alternating phase not present among adjacent excesses. This is the same algebraic distinction as an unmarked even cycle losing a signed direction, not a claim about actual orbit distribution.
