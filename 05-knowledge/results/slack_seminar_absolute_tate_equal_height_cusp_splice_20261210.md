# Equal-height elliptic companions with arbitrarily separated integral Tate depth

December 10, 2026. Improves the constant-height-*cost* test in [the elliptic integral comparison packet](elliptic_integral_comparison_tate_isogeny_20261209.md): on a fixed number field, the stable Faltings heights are **exactly equal**, not just at bounded difference, while the depth at a chosen different prime is arbitrarily large on either side of a fixed-ratio comparison.

Let m∈{2,3,4,5}, N=m², K=Q(ζ_m), and fix a finite place P of K of residue characteristic not dividing m. For every positive n there are E,E'/K and a cyclic isogeny φ:E→E' of degree N with the following properties.
- At P both are split Tate curves, with parameters q and q^N, where v_P(q)=n. Thus the minimal discriminant valuations are n and m²n, and the conductor exponent is 1 on both.
- The stable Faltings heights are exactly equal.
- The scaled comparison φ/m preserves polarization on every rational realization and on every integral coefficient-prime realization with coefficient prime not dividing m. The integral lattice at the coefficient prime dividing m detects the change in boundary multiplicity at P by its tame monodromy valuation.

No uniformly bounded claim is made for the absolute heights themselves. This gives a necessary test on a candidate comparison category for an absolute shtuka; it is not such a category or a Szpiro bound.

## Two different local cusps, one global marked comparison

All four X_0(N) in question are rational over Q (their genus is zero and there is a rational cusp); see [Maier's modular parametrizations](https://arxiv.org/abs/math/0611041). A point away from the special j-values represents an elliptic curve with a Galois-stable cyclic subgroup up to simultaneous twisting. More explicitly choose a curve with the specified j over K; over an algebraic closure the subgroup determined by the rational coarse point is Galois-stable, since automorphisms at such a j are ±1 and both preserve it. Its quotient realizes the comparison.

Use two kinds of local Tate comparisons. For P, use the usual end cusp
```
E(q) → E(q^N),       z ↦ z^N,
```
with any small q of valuation n; in fact every q of positive valuation is in the Tate chart. The kernel is μ_N and the differential multiplier is N. For each place L dividing m, use the middle cusp, with any small local q and
```
E(q) → E(ζ_m q),     z ↦ z^m.
```
The map respects the period lattices since q^m=(ζ_m q)^m. Its kernel is cyclic of order m², not a product of two m-groups: if z^m=ζ_m q, the class of z has mth power ζ_m of order m and hence exact order m². Both curves are split and the Tate differential pulls back with multiplier m.

These local types are open on X_0(N)(K_v) after excluding the cusps, at any chosen such point with j not a special value. Indeed their Tate parameter charts are analytic and the projection to j, given by the Tate j-series, has nonzero derivative at such a sufficiently small q (and on the ordinary Tate punctured disk); the p-adic inverse function theorem gives an open local choice. Shrink at P to retain valuation n. Equivalently these are the cusp branches with period widths (1,N) and (1,1); the middle branch is defined over K because the prescribed quotient uses ζ_m. Rational weak approximation on X_0(N)≅P¹ now gives a single global coarse point in these local opens. There is no need for independent choices of global curves at different primes.

The resulting pair may be the common local quadratic twist of the displayed Tate models. For a nonspecial j that is the only ambiguity, and both curves twist together because the isogeny is part of the comparison. A single global quadratic twist makes the pair split at all these marked places by weak approximation on local square classes. It changes neither stable height nor the isogeny degree.

## Exact metric and integral checks

On minimal Tate differentials, the multiplier is m at every L|m, and at all other places any extension needed for semistable reduction gives differential multiplier a unit (use the dual isogeny and the fact that m² is a unit). Thus after passing to a common semistable extension, the normalized log index of the isogeny on the differential lattice is exactly log m: the divisor of the scalar m has that normalized log norm. The stable isogeny height formula is
```
h_F(E')−h_F(E)= 1/2 log(deg φ) − normalized log differential index.
```
The two terms are both log m; they cancel exactly. See the height formula and bound in [von Känel's treatment of integral elliptic moduli](https://academic.oup.com/tlms/article/1/1/85/2841113) and the cited Faltings–Raynaud formula there. Rationally the pullback polarization scales by m², so φ/m preserves it, and off coefficient primes dividing m this map is integral and invertible by the dual. At P the Tate monodromy valuation is n versus m²n; its coefficient-adic valuations differ at primes of m even though the boundary prime itself is different.

Here the same global modular point supplies the two local comparisons and the archimedean metric. One cusp chooses the unbounded degeneration, while the other pays exactly the differential index needed to keep the stable height fixed along the comparison.
