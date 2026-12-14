# A shorter rational Bring window by separating the Mellin widths

[Hadamard's compact rational wheel](https://github.com/eliottcassidy2000/math/blob/3d2e531ea752ec3891f364157881c9c825911db9/research/hadamard_gilbreath_quintic_compact_rational_rh_window_20261214.md) used one dilation twice and support [2^(−1024),1]. Its two Mellin factors have different roles: one must be long to build square bias, but the other needs only moderate length to tame the edge. Separating the two gives an equivalent unmarked test supported on **[2^(−272),1]**, and it remains equivalent when checked only at quartic X.

Put a=2^(−8), b=2^(−264). Define the rational, piecewise-affine kernel

    K(t) = (1−t)_+ − (1−t/b)_+ − a(1−t/a)_+ + a(1−t/(ab))_+.

For b<a its three nonzero pieces, from bottom to top, are t/b−a on [ab,b], 1−a on [b,a], and 1−t on [a,1]. Let w_p=30W_p−11p be the unmarked quintic wheel residual. Then RH for E=50.a3 is equivalent to eventual nonnegativity of

    J(X) = Σ_(p>5) (w_p/p) K(p/X)

at all sufficiently large X=n⁴ (and likewise at all sufficiently large real X). This does not prove the sign.

## Two different Mellin widths

The Mellin multiplier is

    M(u) = (1−b^u)(1−a^(1+u))/(u(u+1)),
    M(0) = (1−a) log(1/b).

The apparent poles are removable, and M has no zeros in Re u>0. Hadamard's explicit-formula proof applies with this multiplier. Under RH its zero term is dominated by 22(1+a)√17 using the same checked |γ|>1/4 and Σ(1+γ²)^(-1)<11. The square-induced bias is M(0)/2 and exceeds that bound because

    264 log 2 > 44 √17 · (257/255).

Thus with the extra log p the compact test has a fixed positive margin. Removing it is legitimate for this trapezoid as for Hadamard's triangle: the signed distributional second derivative of K(t)[1/log(Xt)−1/log X] has total variation O_(a,b)(1/log² X). Pair it with F(Xt)/X, where F is the log-weighted full prefix and under RH F(Xt)/X=(t/2)log X+o(log X) uniformly on the fixed support. The linear term integrates to zero, so J has a positive margin of constant size divided by log X. Conversely an off-line zero creates a logarithmic singularity in Re u>0 in M(u) times the first-prime series. Since M is positive on the positive real axis, the negative sign at a real singularity still contradicts eventual nonnegativity via Landau's theorem.

The shorter support has no hidden high-order smoothing: it uses exactly ordinary rational linear segments. Within the specific sufficient bound above and dyadic a=2^(−h), b=2^(−k) with 1≤h≤k, the least total h+k is 272: check h=1,…,10 by the inequality, while h≥11 gives h+k>272 because the right side is at least 44√17 and k≥262. This is not a global optimality claim about compact windows or sharper zero estimates.

## Quartic mesh again needs no prime short-interval theorem

Write G(X)=Σ (w_p/p)(X−p)_+. Then XJ(X)=G(X)−G(bX)/b−G(aX)+G(abX)/b. Apply the [quartic chord estimate](https://github.com/eliottcassidy2000/math/commit/7ce3607d31d8903cbbfb71365efdff4c1ca447b8) to each of the four scaled arguments. More directly, on a sampling interval each earlier prime is affine in X and cancels out of its term's chord error; only primes entering one of the four endpoint ranges contribute. A scale s contributes O_s(X) error in its area at quartic spacing, by Hasse and the trivial count of integers in the short interval [s n⁴,s(n+1)⁴]. The coefficients are fixed. If XJ(X) is nonnegative at eventual quartic knots, J(X) is therefore bounded below by a constant at every sufficiently large real X. Adding a constant introduces a Mellin pole at zero only, which cannot affect the off-line contradiction. The converse holds on the sparsely sampled, compact rational test.
