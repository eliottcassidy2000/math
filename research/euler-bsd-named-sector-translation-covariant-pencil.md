# Transport a pencil through translation without changing its pole budget

[The generic secant translation](https://github.com/eliottcassidy2000/math/blob/288580442190ba1718fc3af32e40ac6d5689738e/research/bsd-secant-translation-torsion-fibers-and-uniform-reduction.md) produces rational translates at which a fixed linear pencil is primitive. Rather than assume a kernel estimate also follows the translate, one can keep the marked support fixed and pull back the pencil itself. The local algebra has two exact guarantees and one sharp limitation.

Let E/Q be a short Weierstrass curve, S rational, and f=ax+by with rational a,b not both zero. Set g=f∘τ_S where τ_S(P)=P+S. Its pole divisor is d[−S], with d=2 if b=0 and d=3 otherwise. Thus translating the pencil does not add any pole degree: the position, not the order, is the data that move. At every good prime q where the relevant functions and translations reduce, over any residue field on which g is finite,
```
g(P)^q−g(P)=f(Frob_q(P)+S)−f(P+S).
```
This follows from the fact that translation by the reduction of a rational point commutes with Frobenius. Hence equality of the two tests is exact on every named fibre; rather than invoking a new sector conversion, one has a conjugate operator on the shifted chart.

In fact the zero **divisor**, not just its support, transports. On E over F_q, the rational functions g^q−g and (f^q−f)∘τ_S are identical. The preimages of distinct base-field values are disjoint; at a point over such a value the other q−1 factors in ∏_(c in F_q)(g−c) are units, so the local multiplicity is exactly the pencil ramification index at that point. The pole is qd[−S]. Taking powers, local completions, or simultaneous named intersections commutes with this pullback. Locally one can either keep the original pencil and shift the section family, or keep the supported point and shift the pole and its jet; there is no extra degree error from the coordinate change.

## What can be kept at the original origin

If the comparison interface insists on a line bundle with divisor d[O] rather than the movable divisor d[−S], there is a genuine obstruction. On a genus-one curve the difference corresponds to the rational point −[d]S in Pic^0. Thus O(d[−S]) is isomorphic over Q to O(d[O]) if and only if [d]S=O. For a common degree-three bundle hosting both x and y, this reads [3]S=O: simply adding an unused third-order allowance to the vertical pencil does not make an arbitrary shift preserve the common degree-three bundle. The isomorphism criterion follows directly from the standard Picard group law identifying [A]−[O] with A.

A same-bundle repair exists if one allows higher degree: the common bundle O(d[O]+d[−S]) contains both pencils, each with one designated fixed base divisor. For n jet conditions at a point off these two divisors, multiplication by its nonvanishing base section gives an isomorphism on the local n-jet, so the comparison ranks there do not change. This costs d additional global degree, not an additional jet depth at the marked point. For independent repeated translated pencils one can retain their individual degree-d bundles and use their tensor product when it is actually required.

This gives an exact marked-chart test for a proposed extension of the BSD argument: local Frobenius and jet data transport covariantly, but fixing the very same global degree-d section lattice cannot be justified by local covariance alone. Whether an existing global comparison admits movable poles or can afford the larger common bundle is separate.
