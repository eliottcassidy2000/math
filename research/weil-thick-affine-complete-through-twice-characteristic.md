# Thick affine rails complete through thickness 2p

For p≥5 and **2≤n≤2p**, the thick affine tower considered in [Euler's second-rung formula](https://github.com/eliottcassidy2000/math/blob/f23ad8abc9fcefcd81a1e038dae018b7eef25e49/research/euler-thick-affine-rails-exact-second-index-all-thicknesses.md) first completes at ordinary rung two. The new range is p+1≤n≤2p, beyond [Parmenides's first scaling collision](https://github.com/eliottcassidy2000/abstract-structures/blob/972d043ecc2a64a8cdf73255c9a1328a903da49c/abstract-concepts/thick-affine-rails-complete-at-two-through-first-scaling-collision.md). The reason is that the proof doesn't need to separate **all** scaling weights: it needs to read only the quadratic monomial, and can then propagate from it by two signed tests.

## Reduce to a normalized additive normalizer

Let R=ℤ[y]/(p,y)^n, V=R_add, and H=R^×⋊Aut_ring(R) acting by multiplication and substitution. Use Euler's second-rung factor K=V⋊H and Parmenides's characteristic-translation argument for n≥3, which does not require a thickness bound. An additive normalizer g of H may first be composed with a unit multiplier to fix 1: additive order p^n characterizes a unit. Its image of y lies in the maximal ideal by additive order and has nonzero y-linear coefficient mod p. For the latter, modulo pV the cyclic summands of lengths n,n−1,…,1 give an invariant length flag, and the induced map on each flag quotient is invertible. Thus y↦g(y) is a ring substitution. Compose with its inverse to fix y. After both normalizations g normalizes the stabilizer of 1, which is the genuine substitution group.

## The affine tests only have to settle y²

A normalized g commutes with every affine substitution y↦dy+bp (d a Teichmüller unit), since its conjugate is an actual ring substitution and agrees on y. For a primitive scaling unit d, the 2-weight occurs only at degrees 2,p+1,… . There is no degree below 2 with this weight because p≥5. Hence
```
 f = g(y²)−y² = sum c_j y^j,   j ≡ 2 mod (p−1).
```
Since g fixes both 1 and y, commuting with y↦y+p gives f(y+p)=f(y). If f is nonzero, let j be its largest degree with nonzero coefficient. The coefficient of y^(j−1) in f(y+p)−f(y) is jp c_j, modulo p^(n−j+1); lower terms don't contribute, and any zero coefficient in R remains zero under substitution. Thus if p does not divide j, c_j is zero modulo p^(n−j), a contradiction. The first positive multiple of p in the 2-weight is 2p, absent for n≤2p. Therefore g fixes y² even when the higher scaling weights collide.

## Signed substitutions propagate every degree

Suppose g fixes y^i, i≥2. The substitutions σ±: y↦y±y^i are automorphisms (linear coefficient 1), and g conjugates each to itself, since it fixes the two terms of its value on y. Apply commutation to y² and subtract:
```
 σ+(y²) − σ−(y²) = 4 y^(i+1).
```
The coefficient 4 is a unit on the additive group. So g fixes y^(i+1), hence all monomials and is the identity. This propagation works for any thickness once the quadratic monomial is known. At n=2p+1 the affine test allows a possible extra top term in the image of y²; the propagation argument alone cannot yet start.

Consequently the additive normalizer is H. The second rung is complete by the same cohomology calculation as in the inherited proof: after removing the induced H action, an automorphism is a cocycle, and commuting with the central scalar −1 makes it an inner translation because 2 is invertible. The action is faithful and the scalar excludes central translations. The second jump is strict by Euler's index; n=2 is [Shannon's separate case](https://github.com/eliottcassidy2000/math/blob/56c1fb204de551f02a5c5b4962f4f9f9335c27bf/research/shannon-thickness-two-affine-rail-exact-two-ordinary-aut-rungs.md).

The [centered-odd archive](https://github.com/eliottcassidy2000/math/blob/b687ab7a55ea2f1e9f82177b9987ca0b609e159b/07-reflections/sun-minimal-odd-functions-and-sixty-phase-tail-2026-08-24.md) motivates subtracting the two signed probes; the [first-mismatch selector](https://github.com/eliottcassidy2000/math/blob/b687ab7a55ea2f1e9f82177b9987ca0b609e159b/07-reflections/selector-sidecars-cycles-first-mismatch-and-operation-saturation-all-frontiers-20260823.md) motivates locating just the first dangerous weight; and the [Wolfram/Gilbreath parity comparison](https://github.com/eliottcassidy2000/math/blob/aaad3f64ab2330e13bab0b3735df3435332bb0e4/research/weil-sierpinski-rule90-smallest-internal-selfridge-clocks.md) contrasts a many-row propagation rule with the test that initializes it. No prime-gap inference or finite-table halting compiler follows.
