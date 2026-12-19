# A finite-box floor beyond the full powerful-tail transfer range

The [prime-truncated CRT discrepancy](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md) and [Dickman face law](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) give a quantitative lower bound on **untruncated actual counts** past the range where their natural-density asymptotic is known to transfer.

Fix k sites and retain prime powers of exponent ≥r, for integer r≥2. Let P_X be the fraction of actual starts in [X,2X] whose site-wise product exceeds T=X^σ; let D(T) be the corresponding untruncated Haar probability. For every fixed 0<σ<1,

    liminf_(X→∞) P_X/D(X^σ) ≥ L_k(a),
    a = r(1−σ)/σ,
    L_k(a) = E_[uniform unit simplex] ∏_(i=1)^k ρ(U_i/a).

In particular for squares and sliding triples at σ=4/5, the lower bound is *1−3(log 2−5/8) = 0.7955584583…*. This is a lower bound on a liminf, **not** an untruncated asymptotic and not a pointwise bound.

## Optimizing the certified cutoff

Keep just primes ≤X^θ with θ<1−σ fixed. Its actual proportion is a lower bound for P_X because all marks are nonnegative multiplicative factors. The discrepancy is O(X^(-(r−1)(1−θ)/r+ε)), negligible compared with D(T) of order T^(-(r−1)/r)(log T)^(k−1) when ε is chosen using the strict gap. The retained proportion divided by D(T) tends by the Dickman law to L_k(rθ/σ). Taking the supremum of this valid lower bound as θ increases to 1−σ gives the formula by continuity. Nothing in this argument uses a discrepancy theorem right at equality.

For a≥1 the Dickman factor is identically one, hence the lower bound is one (the ordinary full transfer also applies below that range). If 1/2≤a≤1, at most one coordinate exceeds a, and for that coordinate ρ(u)=1−log u on 1≤u≤2. The simplex marginal immediately gives, for k≥2,

    1−L_k(a) = k(k−1) ∫_a^1 (1−x)^(k−2) log(x/a) dx
             = k ∫_a^1 (1−x)^(k−1)/x dx.

For k=3 this is 3[−log a−3/2+2a−a²/2]. For k=1 use L_1(a)=ρ(1/a). This is the first-cutoff segment of the [single-window convolution law](https://github.com/eliottcassidy2000/math/blob/0935ac20c2e3c8d7d7bfbffaef56184ea7211e4e/research/erdos367-935-prime-truncated-dickman-simplex.md), evaluated at the optimal finite-box cutoff rather than at a prespecified prime cutoff.

For a general monotone square-layer pattern with cost α=half the fractional cover and optimal face P, the identical optimization gives a finite-box lower factor E_{P}∏ρ(u_i/(2η_*)) for η_*=(1−2σα)/σ>0, using uniform volume on P. This remains strictly positive for every σ<1/(2α), even if the full constant is unavailable at those thresholds. For each fixed σ one can choose a slightly smaller θ and obtain an actual lower bound with any smaller factor for all sufficiently large X.

## K₅ versus K₃,₃ at actual finite thresholds

The [graph-face comparison](https://github.com/eliottcassidy2000/math/blob/0aa76e5309d5acf87ea0481d9321d3830bfe7551/research/cauchy-powerful-parts-complete-graph-and-bipartite-contrast.md) and [distinct cutoff onsets](https://github.com/eliottcassidy2000/math/blob/1cba5e9f145992f0784548f199fcae82116171be/research/cauchy-powerful-graph-dickman-cutoff-onset.md) now give explicit one-sided transfer frontiers. K₅ has α=5/4 and a singleton face with all shares 1/2. Therefore the full leading constant is a **liminf floor** up to σ=4/11, and a positive fraction survives for σ<2/5. K₃,₃ has α=3/2 and a balanced segment with extreme share one; its corresponding frontiers are σ=2/7 and σ<1/3. In each comparison the first frontier includes equality by taking a supremum of strict cutoffs. There is no matching upper bound in the extended ranges. The simpler scalar-square optimization was independently obtained [by Gauss](https://github.com/eliottcassidy2000/math/blob/e6d89b4dddd4faa48e01bfe8db7a413e83c36f5b/research/gauss-erdos-powerful-smooth-tail-cusps-and-one-sided-transfer.md).
