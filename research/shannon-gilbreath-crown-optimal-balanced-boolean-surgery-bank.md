# Optimal balanced hidden bank: exact maximal arbitrary Boolean square size

2026-12-21 Shannon. The [simultaneous unimodular inventory bank](https://github.com/eliottcassidy2000/math/blob/b489b4e08a3e7edf472535e520b2ed81072d93d5/research/shannon-gilbreath-crown-unimodular-inventory-bank-arbitrary-boolean-surgery.md) installs arbitrary binary matrices on a balanced all-one square. Its bank size is **optimal**, even if a completely different integral basis is allowed.

For m>=3 colors and K>=3, put h=floor(K/2), let L consist of compositions with a_i<=h for all i. A symmetric all-one induced square in the strict Hall support must be contained in L (apply the compatibility condition to a=a on the diagonal); conversely L×L is all ones.

The maximum size of J⊂L for which arbitrary integral values on J extend to a zero-marginal vector is
```
|J|max = [x^K](1+x+...+x^h)^m − 1       (K odd)
|J|max = [x^K](1+x+...+x^h)^m − m−1     (K even, K>=4).
```
For K=2 the corresponding answer is binom(m,2)−m (zero for m=3). For K=1 there are no hidden coordinates.

## Upper bound, valid over every field

For K odd, let g(a)=1−sum_i [a_i>h]. At most one component exceeds h. So g is exactly the indicator of L, and is a linear combination of one-color marginals. Every zero-marginal vector has total coefficient zero on L. At least one coordinate must therefore be left free outside J.

For K even, the same constraint holds, and for every color i the marginal indicator [a_i=h] is **not** supported only on L in general. Instead use the corrected function
```
g_i(a) = [a_i=h]·[a in L].
```
In fact for K=2h the two factors are redundant: if a_i=h, the remaining components total h and none exceeds h. Thus g_i=[a_i=h] is an ordinary margin. The m+1 constraints from g,g_i are independent on L for h>=2 over every field. Evaluate at an inventory with just a_i=h, two other positive components 1,h−1 (both less than h), and at an inventory with a_i=a_j=h. If c+sum_i δ_i g_i vanishes on L, these give c+δ_i=0 for every i and c+δ_i+δ_j=0 for every pair, forcing all coefficients zero. At least m+1 coordinates of L must remain outside J.

For K=2 the balanced compositions are unordered color pairs. The constraints are the incidence rows of the complete graph plus the constant row; the relation sum of incidence rows=2 times the constant row leaves rank at most m, and exactly m over every field (use any triple of color pairs and the constant). The resulting bound is |L|−m.

## Attainment over the integers

Use the anchor-star-extra bank B from the preceding paper and J=L\B. It has exactly the claimed size: for odd K none of the stars belongs to L and the extras have exactly one balanced member (s=h). For even K>=4, there are m−1 balanced anchor stars and two balanced extras (s=h−1,h). For K=2 the m−1 stars and one extra give m. The previous integer interpolation theorem proves all coordinates of J independent, integrally and simultaneously. Thus the upper bound is attained without any field localization.

One can also see the complete marginal relations supported on L. Let an additive margin function vanish on all inventories outside L. For K odd, fixing one high coordinate and splitting the remaining sum <=h across two other colors forces all low-bin functions to be affine with a common slope (and high-bin values then determined). Hence its restriction to L is constant. For K even the same argument gives the affine rule up to h−1, leaving the m middle-bin values at h free; the restriction to L is exactly a constant plus their indicators. This recovers the above dimensions, and the explicit B pivots give a split integral relation lattice.

At K=8,m=3, |L|=15 and |J|max=11. At K=8,m=4, |L|=[x^8](1+...+x^4)^4=85, so |J|max=80. Thus the universal arbitrary Boolean square grows rapidly with the number of colors, but the tiny marginal correction remains exactly one for odd K and m+1 for even K. It is the strict support's symmetry across its two shores that forces the balanced cap; no assertion is made about maximal asymmetric rectangular banks.

As before editing J×J by any 0/1 pattern directly adds the negative of that binary matrix as an independent integer block, not a rational approximation. The result is optimal in the precise class of symmetric all-one hereditary hidden banks, and not a proof that prime paths realize arbitrary edits.
