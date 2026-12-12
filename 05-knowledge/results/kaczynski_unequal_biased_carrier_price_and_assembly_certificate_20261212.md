# Unequal carrier prices and a finite-dimensional assembly certificate

2026-12-12. Extends [Euler's equal-bias cosine interpolation](https://app.slack.com/archives/C0CR5PHT4LR/p1797059577649899), the [shared carrier exponent](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8), and separates the jointly realizable case from [frustrated alignment](https://app.slack.com/archives/C0CR5PHT4LR/p1797059646586799). All roots here are independently biased, with full polynomially long physical clocks (length m), around deterministic carriers having at most polylogarithmically many changes of sign. Biases are fixed and strong: b_i>1/sqrt(2). Write

    z_i=(2−sqrt(2(1−b_i²)))/b_i,      θ_i=z_i²/2.

A typical choice of the independent biased root words means the usual uniform residual Gram regularity, which follows from bounded differences over all signed phases, including residual–carrier cross terms. Carrier normalization is by physical length. Joint exponents concern one common fair test word at the central radius.

## Unequal two-root formula

Let γ be the limiting maximum absolute correlation of the two carriers over signed phase alignments, and order z_1≥z_2. The joint hit probability for typical fixed roots is m^(−Θ+o(1)), where

    Θ = (z_1²−2γ z_1 z_2+z_2²)/(2(1−γ²))     if 0≤γ<z_2/z_1,
    Θ = z_1²/2                                 if z_2/z_1≤γ≤1.

The second regime is a genuine saturation: the tougher carrier pays its own price, and the easier one is lifted above its threshold at no extra logarithmic cost. It need not wait for perfect alignment. For equal biases the expression specializes to 2θ/(1+γ), including γ=1 by continuity.

## Joint bank certificate

More generally let G_ij, i≠j, be the limiting pairwise maximum absolute carrier correlations, with G_ii=1. If all these maxima can be attained simultaneously up to o(1) by a single signed alignment of the k carriers, then the exact exponent is

    Θ = sup_(t≥0) { z·t − (1/2)t^T G t }.

This also explains why one must not automatically use the pairwise table: its entrywise maxima may not describe an attainable joint Gram. The condition here is a sufficient assembly certificate, not a claim that absence of simultaneous maxima always forces a gap.

## Proof of the price

The carrier phase maxima can be discretized on a polylogarithmic net: a carrier with polylogarithmically many sign changes has only O(m/polylog(m)) changed coordinates per mesh interval if the mesh is sufficiently fine, so maximal or union sub-Gaussian bounds give an arbitrarily small fixed error in carrier height units sqrt(m log m), with superpolynomially small exceptional probability. For each fixed signed net alignment, decompose reads into carrier and residual. If its carrier heights lie near y_i, the residual costs are
    φ_i(y_i)=[(2−b_i y_i)_+²/(2(1−b_i²))−1]_+.
For an upper bound, union over the m residual phases only for indices whose residual penalty is positive, and use the vector Chernoff bound for those residuals and all the marked carriers. Typical residual–residual and residual–carrier overlaps are o(1), so the additive clipped terms are justified without asserting independent phase maxima. With any fixed nonnegative carrier tilt t, the resulting exponent is at least
    t·y − (1/2)t^T Gt + Σ_i φ_i(y_i) − o(1).
Here using entrywise maximum correlations is legitimate because t≥0; it is an upper bound on the tilted variance along every actual alignment. Discretize y in bounded intervals, then let bin width tend to zero; large |y| tails are negligible by Chernoff.

For a maximizing t≥0 of the displayed certificate, put y^*=Gt. The jointly attainable G is positive semidefinite and has nonnegative entries. The maximizer exists since on the positive orthant t^T G t≥||t||², and first-order conditions give y^*≥z with equality on each active t_i>0. Nonnegative entries also give t_i≤y_i^*=z_i whenever active. The magnitude of the left derivative of φ_i at z_i is τ_i=b_i sqrt(2/(1−b_i²)), and τ_i≥z_i by the strong-bias condition. Therefore t_i y_i+φ_i(y_i)≥t_i z_i for every real y_i, including inactive coordinates. The upper exponent is at least the stated supremum.

For the lower bound take a common signed alignment attaining G and tilt the fair sample toward Σ t_i carriers, multiplying that direction by 1+ε. All carrier mean projections now strictly exceed z_i. The polylogarithmic jump bound keeps the same margin on the first m^(1−δ) nearby phases with δ sufficiently small. At these phases every residual threshold exponent is strictly below one. The standard residual second moment applies just as in the [earlier tilted construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797059554566949): the typical residual rows have weak pair correlations, their tail estimates are uniform on the bounded tilted shell, and the phase count has a fixed power margin over the reciprocal single-phase probability. Each root is hit with probability 1−o(1) under the same tilt; finitely many roots then hit jointly. Undoing the tilt costs (1+ε)²t^T Gt/2 in the logarithmic exponent. Complementarity gives t·z=t^T Gt, and ε↓0 matches the upper bound.

For two carriers the pair maximum is always simultaneously attainable. Solve the two-variable nonnegative problem: below γ=z_2/z_1 both coordinates are active, t=G^(−1)z; at and above that value take t=(z_1,0), which already gives Gt≥z. The limiting singular case γ=1 follows with the same feasible one-coordinate tilt, or by taking the limit of the nonsingular prices.
