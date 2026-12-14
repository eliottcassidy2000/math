# Two approved residue colours force a much longer Newton digit plateau

This extends the [Newton digit contraction](https://github.com/eliottcassidy2000/math/blob/3e9ab45613ad1d50233fbc362ea1c94d878c4fb9/research/gilbreath_newton_wheel_digit_contraction_with_marked_prefixes_20261214.md), and the [affine-band prefix cutoff](https://github.com/eliottcassidy2000/math/blob/80fe5dcdb092d7839d22bf9a265da0c9071271b3/research/fermat_gilbreath_pascal_affine_digit_wheel_cutoff_20261214.md), from avoiding zero to allowing **exactly two prescribed colours** A,C in F_p, where p is odd and A≠C. Both may be chosen nonzero for a prime wheel. This is a wheel calculation, not a prime-occurrence theorem.

Use the Newton evaluation F(j)=Σ_(i≤r)c_i binom(j,i) mod p. Let q=p^k and r=a q+b, with 1≤a≤p−1 and 0≤b<q. By Lucas write j=y+qz, and let B(y) be the top coefficient, in binomial basis, of the z-polynomial. It is an independent lower Newton form of degree ≤b, and the coefficients of lower z powers range freely at each y, by the triangular lower base evaluation.

## Full wheel plateau

If a≤p−2 and every value is in {A,C}, every z-fiber is constant. Indeed for any z-polynomial of degree <p−1 the sum over all p inputs is zero mod p. For a two-colour fiber this sum is (C−A)k, where k is the integer number of entries of colour C. Thus k=0 or p. The full palette has exactly 2^q members throughout q≤r≤(p−1)q−1; no top-digit variation survives. The earlier nonzero-colour plateau at leading digit one is the p=3 instance, since then there are just two nonzero colours.

At leading digit p−1, the contrast is exact. In a full fiber the last binomial coefficient equals its sum of values modulo p, by the finite difference expression and binom(p−1,z)≡(−1)^z. Thus top coefficient u≠0 allows exactly binom(p,k) fibers, where k in {1,...,p−1} is u/(C−A) mod p; top zero has precisely the two constant fibers. Unlike the rootless-but-many-colour rule, these weights need not be equal across nonzero u.

## Exact prefix cutoff and closed weights at the end of the plateau

Set a=p−2 and test the first (p−1)q+s positions, 0≤s≤q. The y<s fibers are fully tested; the other fibers must take only the two colours on z=0,...,p−2, with their final value untested. Then the top band is forced to vanish precisely once **s≥b+1**. One label earlier exact Newton degree (p−2)q+b remains possible.

Specifically the number of allowed lifts of a chosen top polynomial B is zero unless B(y)=0 for y<s, and otherwise is
```
2^s · product_(s≤y<q) M(B(y)),
M(0) = (2^(p−1)+p−1)/p,
M(u≠0) = (2^(p−1)−1)/p.
```
For a partial fiber the first p−1 values interpolate a unique degree ≤p−2 polynomial. The top binomial coefficient is Δ^(p−2)F(0). Since its row weights modulo p are −(z+1), choosing which tested positions have colour C makes the top coefficient a fixed nonzero scalar times the subset sum of the chosen elements of F_p^×. The sum of the full set of weights is zero, so the A baseline contributes nothing. All nonzero target multiplicities agree by multiplicative symmetry. Orthogonality gives the zero-target count: the product ∏_(w in F_p^×)(1+ζ^(tw)) equals 2^(p−1) for t=0 and Φ_p(−1)=1 for t≠0. This gives M as displayed.

Every M(u) is positive. So finite prefix constraints on the top band are *only* B(0)=...=B(s−1)=0. Triangularity kills it when s≥b+1. For s=b choose B(y)=binom(y,b), and lift all fibers; this realizes exact top degree. If b≥2, one may at this sharp miss additionally set F(0)=A and F(1)=C in the two completed constant fibers. Choosing C−A=2 preserves first half-gap one without changing the conclusion.

**Checks.** Enumerated 70,740 subsets of F_p^× for p=3,5,7,11,13,17, checking exact M(u). Directly enumerated 1,053 ternary Newton vectors for q=3 and b=0,1,2 and matched all four prefix lengths against the closed weights. The [older CRT-tagged prime-patch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e9510ef7a04afadcadca306b384ef0eec304f2b8/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) uses a much larger label alphabet to name positions; this calculation instead treats the loss from selecting two fixed colours. It does not guarantee a prime sieve will land in a requested two-colour language.
