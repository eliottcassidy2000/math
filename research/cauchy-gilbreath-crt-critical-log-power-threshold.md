# Exact next log-power threshold for the full CRT mass fiber

[Lagrange's endpoint bounds](https://github.com/eliottcassidy2000/math/blob/f813c3277c882d1352490c9816f33ab10efa0c05/research/lagrange-gilbreath-crt-fixed-mass-exact-read-dimensions.md) leave a power of log(1/r) on either side of the critical squared-log–log gauge. There is an exact threshold for that power, once the spacing constant is specified.

Take the full family with x_(i+1)≤C x_i^(4/3), for fixed C>0, shifted-prime reciprocals, and sufficiently small fixed total mass. For an additive analytic read of order k≥2 let ν=k+1/3; for raw score at a fixed crossover background let ν=7/3. Set α=4/3, s=2/ν, and

    h_κ(r) = r^s exp((log log(1/r))²/(2 log α)) (log(1/r))^κ.
    κ_* = −1/2 − log(ν C³/3)/log α.

Then the h_κ Hausdorff measure is zero for κ<κ_* and infinite for κ>κ_*. The equality κ=κ_* is not decided. In particular the next-power threshold depends on the actual spacing constant C; the preceding squared-log–log coefficient did not.

## The exact one-step weight balance

At remainder t write L=log(1/t) and u=t'/t^α, where t'=t−1/(p−27) after picking the next prime. Every possible optimizing-free spaced continuation satisfies u≤C+o(1): its next weight is at most C(t−t')^α and the sum after that next weight is O((t')^α). Conversely, on any fixed band δ≤u≤C−δ with 0<δ<C/2, arbitrary recursive choices satisfy the spacing bound for sufficiently small t: the next weight is at most t', while t'≤(C−δ)t^α≤C(t−t')^α.

Put B(t)=h_κ(t^ν) (positive t). Uniformly on a compact u-interval in (0,∞),

    B(u t^α)/B(t) = (1+o(1)) ν α^(κ+1/2) u² L t^(2/3).

Indeed −log(t')=α L−log u and νs=2. The factor ν L comes from the mixed term between log α and log(ν L) in the squared logarithm. [Huxley's short-interval prime number theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) gives, on each fixed u-interval, (1+o(1)) t^(−2/3)/L primes per unit u: the denominator is (t−u t^α)^(-1) and its derivative in u is (1+o(1)) t^(−2/3). Therefore for either the band or the enlarged full interval [0,C+δ], the total child budget divided by B(t) converges to

    ν α^(κ+1/2) times the integral of u² over that interval.

To include u=0, first remove [0,η]. Monotonicity of B bounds each budget there by B(η t^α); the same prime-count estimate on this fixed interval bounds their aggregate by O(η³) times the parent budget. A terminating child is a singleton and costs zero.

For κ<κ_* choose δ small so the limit on [0,C+δ] is less than one. The known full-fiber cylinder diameters are O(t^ν). A constant factor in these diameters changes B(t) only by a bounded multiplier, not the one-step contraction. Iterating the budgets proves zero measure.

## Lower bound from the same asymptotic balance

If κ>κ_*, choose δ with the band budget limit above one. Give each child probability proportional to B(t'). At every relevant small t their normalization exceeds (1+ε)B(t) for some fixed ε>0. A cylinder at depth n thus has probability at most K(1+ε)^(-n)B(t).

We need the probability bound for intervals that cross cylinders, not just at cylinders. Let g=k+1 for additive reads, or g=3 for raw score, so ν=g−2/3. At a fixed residual t, two distinct child images are separated by at least a constant times t^g times their prime-denominator difference. For additive reads compare f(x)+f(t−x) at the two first weights. Its derivative is comparable in magnitude to t^(k−1), the reciprocal gap is comparable to t² times the denominator difference, and the ignored part of the lumped residual contributes O(t^(α(k−1+α)))=o(t^g) for every k≥2. The last estimate follows because the residual r after the first weight is O(t^α), and all but the largest residual slot total O(r^α); the derivative of f on [0,r] is O(r^(k−1)). For raw score the same denominator-sensitive gap follows from [Euclid's collapsed-pair proof](https://github.com/eliottcassidy2000/abstract-structures/blob/9b25c90328b35e6790141ee8c937073f28d83eaa/abstract-concepts/gilbreath-crt-spaced-trades-cannot-reverse.md): the main term is proportional to the first-weight gap times t, with uniform error o(t³).

For an interval of diameter r with more than one support point, let its deepest common parent have residual t and depth n. Then r≳t^g. Each child receives conditional mass O(L t^(2/3)). If t^(g−1/3)≤r≤t^ν, the child denominators lie in an interval of length O(r/t^g), and Brun–Titchmarsh upper-bounds their number by O(r/(t^g L)). Thus the interval receives at most fraction O(r/t^ν) of the parent probability. If r<t^(g−1/3), count integer denominators instead and get fraction O(L r/t^ν). In the latter case r/t^ν≤t^(1/3), so the extra L is absorbed by any fixed positive power of t^ν/r. If r≥t^ν use the parent bound directly. Since s<1, regular variation gives h_κ(r)/B(t)≥constant·(r/t^ν)^(s+η) for r≤t^ν and any fixed η>0 chosen with s+η<1. These estimates give μ(I)/h_κ(r)≤K(1+ε)^(-n). Singletons have probability zero. As r decreases, n tends uniformly to infinity for intervals containing multiple points because any fixed number of levels is finite and its sibling separations are positive. The measure ratio tends to zero, so the h_κ measure is infinite.

This concerns the full fixed-mass family. Zero-score optimizing banks, different-prefix ties, and consecutive-prime adjacency are not asserted. The pressure calculation retains the annulus width, unlike a dimension count or the first squared-log–log gauge threshold.
