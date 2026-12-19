# Linearizing the Fermat orientation cube at every dyadic precision

The [second-bit census](euler-fermat-orientation-dyadic-second-bit-census.md) uses a linear approximation to tangent addition. The approximation can be removed using an integral 2-adic coordinate. This improves the information retained from actual Gaussian packets; it does not produce packets on unproved composite rungs.

Let u∈4Z₂ and set
```
 L(u)=u−u³/3+u⁵/5−u⁷/7+⋯.
```
For all u,v∈4Z₂:
```
 L((u+v)/(1−uv))=L(u)+L(v),
 v₂(L(u)−L(v))=v₂(u−v).
```
The first identity follows formally by differentiating with respect to u and matching the constant term at u=0: L′(u)=1/(1+u²), the tangent addition derivative cancels the transformed denominator. Substitution is valid in the 2-adic convergence domain. For the second, subtract the two series and factor u−v. Every contribution after the leading 1 is divisible by 16, because each odd denominator is a unit and every remaining monomial contains at least two factors u,v. In particular L is an isometry and sends zero to zero.

For the canonical point with tangent 2^M, let packet slopes be t_i, let λ_i=L(t_i), and put z=L(2^M). Then a subset S of conjugate packet switches gives exact logarithmic tangent
```
 z−2Σ_(i in S) λ_i.
```
Global conjugation negates this number, so a valuation test descends to orientation classes. For divisibility by 2^k with k≥2, set Q=2^(k−1) and C=z/2 mod Q. The number of orientations passing is exactly
```
 (1/(2Q)) Σ_(j mod Q) exp(−2πijC/Q) Π_i (1+exp(2πij λ_i/Q)).
```
Here λ_i means its finite residue mod Q. Orthogonality counts the exact target subset sums; the factor 1/2 identifies complements. For k≤M the target C is zero; beyond the canonical height the nonzero target must be kept (the empty subset no longer passes). Any λ_i mod Q is computed using only those odd exponents h with h·v₂(t_i)<k−1; no infinite data or approximation is required.

For example the apparent cubic correction in tangent coordinates at deep precision is just a change of coordinate, not new interaction between packet switches. The nonlinearity does survive in how the exact packet integers map to λ_i. This produces an all-depth clock on a known factor cube, not a proof that the cube has at least two independent directions for every n≥5.
