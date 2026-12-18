# One marked rotation restores the entire Laurent window

**PROVED**, using the [two-pole Laurent transfer theorem](https://github.com/eliottcassidy2000/math/blob/38617f6b98498340daa6e77a1ecda66acb267b75/research/exponential-integral-laurent-two-pole-local-trace.md). The reciprocal same-fiber test from that note loses half the nonconstant window of q(x)=x^d+x^(-d). There is an exact repair with just one additional pair of endpoints, still in the *same fiber*. It requires naming a primitive rotation, not carrying another q-label.

Let b>1 be algebraic, ζ a primitive d-th root, d≥2, and ξ nonzero algebraic. For k=1,…,d−1 use the same test primitive A_k=x^k for both marked paths:
```
R_k(z) = integral from 1/b to b of exp(zq(x)) d(x^k),
U_k(z) = integral from b to ζ b of exp(zq(x)) d(x^k).
```
Every endpoint maps to the same q-value b^d+b^(-d). Nevertheless the 2(d−1) values R_k(ξ), U_k(ξ), together with 1, are linearly independent over the algebraic numbers.

## Proof

All monomial primitives here pass the pole-by-pole residue condition; multiples of d do not occur in the Laurent window. The Laurent transfer reduces independence at ξ to exclusion of an identically zero function combination. Path independence permits the following contours. For R use the real path, with reciprocity on its portion below one. Its pushforward to t>2 is the derivative of x^k−x^(-k) as x rises from 1 to b. For U, go radially from b to 1, travel on the unit circle from 1 to ζ, then go radially to ζ b. On the circle q=2 cos(dθ) is real and at most 2. Thus on t>2 the U pushforward is exactly the derivative of (ζ^k−1)x^k.

These are finite complex measures on a compact real t-interval, even at the turning points. A function combination identically zero means that all moments of the combined measure vanish; polynomial density annihilates the measure. Restrict to 2<t<b^d+b^(-d) and pull back by the strictly increasing q on (1,b). The combined density there is the derivative of
```
sum_k a_k(x^k−x^(-k)) + sum_k c_k(ζ^k−1)x^k.
```
Thus this Laurent polynomial is constant. Its negative exponents first force a_k=0, and the positive ones force c_k=0 because ζ is primitive. The algebraic constant value 1 is handled by the point-exponential (exponent zero) part of the transfer theorem. No extra analytic claim about unmarked endpoints is used.

## Exact loss under a coarser rotation

If the additional path instead ends at ζ^s b, then its entire integral for mode k vanishes when d divides sk: rotate the whole path primitive or sum the s identical sector arcs with multipliers ζ^(jk). For every other mode the same positive/negative coefficient argument still works. Hence the rank contributed by the two marked paths together is exactly 2d−1−gcd(d,s), not counting the independent constant. For d=12, a primitive shift gives 22 directions, a two-sector shift 21, a three-sector shift 20, and a half-turn only 17. Marking only reciprocity gives 11. This is a precise counterexample to treating all nontrivial rotations as interchangeable. The number of independent modes here is a linear statement, not algebraic independence or an absolute-shtuka claim.
