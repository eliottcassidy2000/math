# Finite cell moments can hide the moving signed-tail zero

The Gaussian envelope's [first smooth crossing](https://github.com/eliottcassidy2000/math/blob/e86f87b610db4832cd5b77508b1ac81797cf886b/research/heraclitus-gilbreath-tangent-signed-tail-unique-zero.md) is at cell phase ζ/k+O(k⁻³), where ζ=p(p+1)/(24(p+2)). [Parmenides' concurrent analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) asks what a coarse data reduction could see there. Here is a precise obstruction.

Fix p>0 and any finite integer m≥0. For every fixed γ>0 and all large k, one can replace the smooth decline measure in a single Gaussian cell, preserving:
- the sign of the decline and the exact location and mass of the positive corner atom;
- all polynomial moments of the decline through degree m;
- the exact power-weighted decline of the whole cell, and thus the signed weighted tail at every tangent total.

Yet the first within-cell zero of that signed tail moves to **ζ/(γk)+O(k⁻³)**. It is the only zero in the cell. The modified measures are comparison examples, not exact Gaussian optimizers or prime data. If m≥2, the fixed cell-kernel mass also survives, because the kernel identity pairs the quadratic polynomial test with its constant second derivative. Higher fixed Peano moments survive by the same two-degree shift.

**Construction.** Use cell phase u∈[0,1]. Let ρ_k(u) be the nonnegative smooth decline density for this phase (the negative of the nonatomic signed curvature). Uniformly on any compact subinterval to the left of the switch, ρ_k=A/k+O(k⁻²). Take L>max(ζ,ζ/γ), and replace ρ_k by γρ_k on [0,L/k]. The change has L¹ mass O(k⁻²). A smooth cutoff can be used outside this collar without affecting it. Leave the switch untouched. Correct the changed moments using m+2 fixed smooth unit-mass bumps supported in pairwise disjoint small intervals inside (1/4, 1/3). They are safely to the left of the switch for all sufficiently large k and disjoint from the collar.

To include the full power weight exactly without an ill-conditioned moment system, use the test basis 1,u,…,u^m together with
```
R_k(u) = [(1+u/k)^(−p) − Σ_(j=0)^m binom(−p,j)(u/k)^j] / [binom(−p,m+1) k^(−m−1)].
```
Uniformly R_k(u)=u^(m+1)+O(1/k). The matrix of integrals of the tests against the bumps tends to an invertible matrix: take the bumps sufficiently narrow around distinct centers, then the limit matrix is as close as desired to their Vandermonde matrix. Hence the correcting coefficients are O(k⁻²). The unmodified decline on the bump supports is bounded below by A/(2k), so the corrected decline stays positive. Matching R_k and the ordinary moments is equivalent to matching the raw power weight. The weighted tail at exact cell boundaries is therefore unchanged, even if this is done separately in every sufficiently large cell.

**Why the zero moves.** For u inside the collar the change in the signed tail from its left tangent value is exactly γ times the Gaussian change, since the weight and both integration endpoints are the same. The source's left-branch formula with u=O(k⁻¹) then gives the stated new leading coefficient and cubic-order error. The left tail is strictly increasing and already positive before the switch; the unmodified slope to the right and the strictly negative next tangent value forbid another zero. No fixed finite collection of polynomial moments, even with the exact tangent weighted tails added, resolves the leading crossing position without some boundary-local control.


## The left tangent jet and the midpoint value need not help either

The [midpoint refinement](https://github.com/eliottcassidy2000/math/blob/34c7601c07cf7c6c244b5ad7a8407209520e4595/research/erdos-gilbreath-tangent-tail-all-order-reflection.md) is preserved: the perturbation and compensators are all supported left of phase 1/3, so the entire tail profile for u≥1/3 is exactly unchanged. One can additionally keep the complete left tangent jet. Replace the constant collar multiplier by a fixed smooth positive function g(ku), equal to 1 on [0,a] for some a<ζ, and to 1 again beyond a fixed compact region. The same O(k⁻²) compensation works. The new leading crossing is u=x/k+O(k⁻³), where ∫_0^x g(t)dt=ζ; choose g≠1 on part of (a,ζ) to change x. Thus even reading every derivative exactly at the tangent, plus everything at and to the right of phase 1/3, does not locate the crossing. The sufficient leading-order statistic is the integrated decline over a moving collar of phase width O(1/k); replacing it by a fixed tangent jet is not valid in this comparison class.

**Sufficient uniform test.** If the left tangent tail agrees up to o(k^(−p−2)), and the power-weighted integrated decline on [0,x/k] agrees up to o(k^(−p−2)) uniformly on a compact x interval containing ζ in its interior, then the first crossing there satisfies ku→ζ. The limiting normalized equation is affine with nonzero slope, so it changes sign on both sides of any sufficiently small fixed bracket around ζ. This requires no approximation of the actual switch.
