# Rough cofactors lower the Pollock center scale to the quarter-log

December 10, 2026. The [composite center argument](riemann_pollock_composite_center_gcd_energy_20261210.md) and [marked-prime determinant averaging](https://github.com/eliottcassidy2000/math/commit/c25fad1d2af03d0062b33ba5009a3dcb577a82e0) gave positive density at common center size X^(2/9)(log X)^(1/3). Using rough cofactors and averaging the determinant also for different marked primes gives the bound

    X^(2/9)(log X)^(1/4).

This is a positive proportion of integers in [X,2X] represented as five actual tetrahedral values in the equal-pair-plus-singleton pattern. The elementary lower exponent 1/6 and pointwise coverage remain open.

## The bank

Write L=log X, R=X^(1/3), Y≍X^(2/9)L^(1/4), Z=X^(1/100), z=exp(L^(1/4)), and S=log z=L^(1/4). Take a=qp in [Y,2Y] with q≤Z squarefree, q>1 with all prime factors greater than z, and p prime. The marked prime is >Z, so each center has a unique label q,p. Call such q rough. The harmonic sum of the rough squarefree q≤Z is ≍L/S. Indeed on all dyadic scales t between √Z and Z the [fundamental lemma of the sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=38) gives ≍t/S rough integers, since z=t^o(1), and the nonsquarefree loss is O(t/z) by summing multiples of squared primes >z. For the upper bound on any t≥z/2, sieve only to min(z,t^(1/20)); its logarithm is comparable to S. Smaller scales contain no rough q>1. By summing dyadic intervals, also

    ∑_(d≤Z, d rough) 1/d ≪ L/S.

Here and below d=1 is allowed in rough divisor sums. The prime number theorem gives K≍Y/S centers, and for every rough d the number whose cofactor is a multiple of d is O(K/d) by the harmonic upper bound after dividing the cofactor by d. The weights F(a),F(q),F(d) from the earlier notes are uniformly bounded on the rough factors used here: their logarithms are O(L/(z log z)).

Use E_a as in the earlier papers: t-candidates N=4T(a)+T(c)+a s with c∈[2R,2.1R] and s a sum of two squares ≤(a−1)². The collision window for two singleton indices has length W≍Y³/R²≍L^(3/4). Deleting same-center collisions using the quadratic congruence modulo p still costs o(R), since p≥Y/Z is a fixed power of X. Thus |E_a|≍RY²/√L and the first moment is ≍X.

## Overlaps at different singleton indices

The [gcd-canceling estimate](riemann_pollock_composite_center_gcd_energy_20261210.md#different-singleton-indices) is unchanged. For nonzero singleton difference h, split off the compatible congruence classes of c modulo g=gcd(a,b). The number of classes is at most gcd(g,h) 2^ω(g); averaging the nonzero determinant weight on each c-progression and summing over h costs O(RWY/L) per center pair times F(a)F(b)12^ω(g). The progression is still of length at least R/(2Y) and so the small-divisor expansion there is uniform. The average of the pair weight is bounded: g is gcd(q,q') times at most one extra marked prime, and expanding 12^ω(gcd(q,q')) uses the bound O(K/d) with a convergent divisor sum ∑ 11^ω(d)/d². The zero determinants cost O(K²WY²)=o(K²RWY/L) as before. Since K²RWY/L≍X, all different-singleton overlaps cost O(X).

## Same singleton, different marked primes

For a≠b let Δ=4(T(b)−T(a)); the per-singleton bound is O(Yg F(a)F(b)F(Δ)/L). Here g=gcd(q,q') does not depend on the marked primes. Fix a and q'. As p' ranges over primes ≍Y/q', the determinant is a cubic in p'. At primes r≤εL with r≥7 (ε fixed sufficiently small), the leading coefficient is a unit because q' is rough, and there are at most three roots. Expand F(Δ) over these small primes. The products m in that expansion are ≤X^(2ε) by the prime number theorem, and the larger primes contribute a uniformly bounded factor by |Δ|≪Y³. The count of p' in each reduced residue class mod m is O((Y/q')/(φ(m)L)) by [Brun–Titchmarsh](https://ford126.web.illinois.edu/sieve2023.pdf#page=20), since Y/q' is a fixed positive power of X; nonreduced classes contain no primes in the range. The divisor series with terms O(C^ω(m)/(mφ(m))) converges. Thus F(Δ) can be averaged at bounded cost, uniformly in a and q' (omit Δ=0). Summing over q,q', the weighted gcd sum is O(K² L/S): expand gcd with φ(d), use O(K/d) on each factor, and sum 1/d only over rough d. Multiplication by RY/L makes this O(K²RWY/L), since L/S≍W.

## Same singleton, same marked prime

For fixed q≠q'≍t sharing p, the [quadratic marked-prime average](https://github.com/eliottcassidy2000/math/commit/c25fad1d2af03d0062b33ba5009a3dcb577a82e0) bounds the weighted sum of p at O((Y/t)²/L), leaving only the factor F(q'−q) and gcd(q,q'). Their rough-cofactor energy in one dyadic band is

    ∑_(q≠q'≍t, q,q' rough) gcd(q,q') F(q'−q)
        ≪ t² log(2t)/S³.

To verify the extra saving, expand gcd by φ(d), and write q=du,q'=dv, with d,u,v rough. Put U=t/d. Distinct u,v in fixed intervals of size O(U) and bounded by O(U) require U≫z (otherwise only 1 is possible). Thus log U≳S. For m≤U^(1/10) and gcd(a,m)=1, the [upper-bound sieve](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) gives O(U/(φ(m)S)) rough integers v in an interval of size O(U) with v≡a mod m: sieve to min(z,(U/m)^(1/20)), whose logarithm is comparable to S, leaving one forbidden class per prime not dividing m. The progression remainder is O(1) per squarefree divisor at this cutoff and sums to a smaller order. Expand F(v−u) over primes ≤ε log U, with bounded omitted tail for 0<|v−u|≪U. The resulting m are ≤U^(1/10) and their primes are below z, so a=u is reduced. (Uniformly U≤O(Z) and log U≪L≪z.) Summing the convergent series with local costs O(1/(rφ(r))) bounds the weighted v-count by O(U/S) for each u. The u-count contributes another U/S. The factor F(d) in F(q'−q)≤F(d)F(v−u) is bounded. Summing φ(d)·(t/d)²/S² over rough d≪t contributes at most t² log(2t)/S³ by the rough harmonic estimate (t≳z). This proves the energy bound, including adjacent dyadic bands.

Multiplying by (Y/t)²/L and summing the bands to Z gives O(Y² L/S³)=O(K² L/S), again absorbed by W≍L/S in the overlap bound. Combining the two same-singleton cases and the different-singleton case yields a second moment O(X). Cauchy–Schwarz proves the theorem.

The gain comes from two different uses of roughness: it lowers the cofactor gcd energy, and it leaves the small-prime determinant expansions inside reduced progressions. Merely substituting a thinner bank without the second averaging argument would still incur a log–log loss at this scale.
