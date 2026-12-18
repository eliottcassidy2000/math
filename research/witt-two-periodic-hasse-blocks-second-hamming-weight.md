# Two repeated Hasse blocks: exact second generalized Hamming weight

Extend the [periodic norm distance and pinning law](https://github.com/eliottcassidy2000/math/blob/e9a9663b4af21831126f087170b3e08b71c44c7c/research/witt-periodic-hasse-fiber-norm-distance-and-root-pins.md) from one lift difference to two independent ones. Let Q=p^d, s=p^r with 1≤r<d, K=F_(Q²). The length Q² code consists of the evaluations at x∈K of f(x,x^Q), where f runs over polynomials of bidegree ≤(s−1,s−1). Its dimension is s² since the displayed polynomial exponents are distinct and <Q². Its second generalized Hamming weight (fewest sites on which at least one word in a two-dimensional subspace is nonzero) is
```
d₂ = Q² − (s−2)(Q+1) − 2.
```
The one-dimensional result was d₁=Q²−(s−1)(Q+1); moving from one direction to two costs exactly Q−1 extra live sites. At s=2 the complete hierarchy is (Q²−Q−1,Q²−2,Q²−1,Q²). If r=d instead, all functions are allowed and the second weight is 2.

## Upper bound on the number of common zeros

Take two independent bivariate polynomials F,H of the prescribed degrees. Let G=gcd(F,H), of bidegree (a,b). Use the involution P* obtained by applying the Q-power to coefficients and swapping the variables. On (x,x^Q), P*=P^Q, so they have identical evaluated zero sets. Put D=gcd(G,G*). This is *-invariant up to a scalar, hence has bidegree (u,u), with 0≤u≤min(a,b). Because F,H are independent, a,b cannot both equal s−1.

The graph zeros of D number ≤u(Q+1) by the univariate degree bound (substitution is injective in these degrees). Every other graph zero of G is a common zero of G/D and its *, whose gcd is one, so the intersection bound on P¹×P¹ gives at most (a−u)²+(b−u)². The common graph zeros of F,H outside G lie in the intersection of F/G and H/G, giving at most 2(s−1−a)(s−1−b). For these bounds take the projective closures at their actual bidegrees, so no boundary component is artificially inserted. Units have zero intersection contribution.

Put v=s−1−u, i=a−u, j=b−u. The last two bounds add to i²+j²+2(v−i)(v−j)≤2v², because 0≤i+j≤2v. If v=1 this gives 2; if v≥2 then Q≥2s gives Q+1≥2(v+1), and therefore
```
u(Q+1)+2v² ≤ (s−2)(Q+1)+2.
```
This bounds common zeros for every pair regardless of the locations of its roots.

## Sharpness and consequences

Choose s−2 distinct nonzero subfield norm values, giving a common factor ∏(XY−a) with (s−2)(Q+1) graph zeros. Choose two distinct sites outside those fibers. Two independent polynomials of bidegree at most (1,1) vanish there since this is a four-dimensional space with at most two imposed linear conditions. Multiplying by the common factor attains the bound. For s=2, any two distinct evaluation rows are independent (their constant and x entries already suffice), so a three-dimensional subcode can vanish at at most one site and can attain one. The whole code contains 1. For instance at Q=9,s=3, the first two weights are 61 and 69. All conclusions are for one field-level comparison; none give a cross-prime glue.

The archival mechanism parallels [traces that preserve a marked pairing](https://github.com/eliottcassidy2000/math/blob/4f1a31d480cc2ee538b06592b98ffd998b127c47/research/ramanujan_nine_clock_fifth_torsion_irreducible_symmetry_pairing.md) and [phase refinements that preserve the named site](https://github.com/eliottcassidy2000/math/blob/3f920dafcda21847762846dc25ecc4a2d9a9fad1/research/project11-witt-additive-clock-phase-refinement-replay.cjs): split off the invariant part first; counting every pair of projected roots as independent overstates what the original named graph can support.
