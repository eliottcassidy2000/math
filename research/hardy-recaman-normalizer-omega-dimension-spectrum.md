# Identical finite orbit data can hide every normalizer dimension from one half to one

Use [Littlewood's full-product realization](https://github.com/eliottcassidy2000/math/blob/4f35a145aff625d75648f9dd3fb846d5317002c5/research/littlewood-recaman-relative-normalizer-halting-uncolored-tournament.md) of Weil's Recamán clocks. Write K=∏ K_j with K_j=(Z/3^j)⋊ C_(3^(j−1)), and let d_j(a_j,b_j^m)=j−v₃(a_j), using v₃(0)=j. The order of K_j is 3^(2j−1), so fixing the first J coordinates cuts Haar mass to 3^(−J²). Use the corresponding ultrametric: the distance of different points agreeing exactly on the first J coordinates is 3^(−J²).

[Euclid showed](https://github.com/eliottcassidy2000/math/blob/9573d1d7b376ff9ea852573625cd60871e50fe29/research/euclid-normalizer-omega-finite-tuple-invisibility.md) that the ordinary nonhalting ω union, which has bounded depths d_j, is self-normalizing, Haar-null, and invisible to finite-tuple orbit tests. It has **Hausdorff dimension 1/2 but box dimension 1** in this specific metric. In fact the same finite-tuple orbits hide a continuum spectrum of Hausdorff dimensions.

## Move the cutoff without changing any finite orbit tests

For any sequence 0≤h_j≤j define
```
H(h) = {a in K : sup_j (d_j(a_j)−h_j)<∞}.
```
The finite additive slack is essential. The depth of a product is at most the maximum of the two depths, since multiplication acts on translations by units. Inversion preserves depth, so these sets are subgroups. Each contains the restricted direct sum, hence has the same orbits as K on all finite tuples of the block action. It is proper whenever j−h_j is unbounded. Each proper H(h) is Haar-null: the closed piece of slack n has coordinate probability 3^(−max(0,j−h_j−n)), which tends to zero along a subsequence. Countably many slack pieces still have measure zero.

Every H(h) is self-normalizing. The all-b tuple belongs to H(h), and conjugating it by g produces translation coordinates −3a_j. Their depths are max(0,d_j(g_j)−1), so if g normalizes H(h), applying the depth test to that one conjugate gives g∈H(h). The reverse inclusion is automatic. Equivalently these groups can all occur as the first stable ω stage of a relative tower: start at the closed product ∏ P(j,h_j); after n steps the product allows depths min(j,h_j+n), by the local normalizer calculation. If j−h_j is unbounded each finite step is strict and their union is exactly H(h).

## Dimension from the exact prefix count

For fixed integer slack n≥0, the log base 3 of the number of prefix cylinders meeting the closed piece is
```
sum_(j≤J) [ j−1 + min(j,h_j+n) ].
```
Uniform measure on that product gives each of those cylinders the reciprocal mass. Covering by equal prefix cylinders gives the Hausdorff upper bound at the liminf of the quotient by J²; the uniform product measure gives the lower bound, since for every smaller exponent s the cylinder masses are eventually ≤radius^s. Between consecutive radii any ball is the next prefix cylinder, and obeys the same bound. Adding fixed n changes the logarithm by at most nJ, so the countable union has exactly the same Hausdorff dimension:
```
dim_H H(h) = 1/2 + liminf_(J→∞) [sum_(j≤J) h_j]/J².
```
Density fills every prefix cylinder, giving box dimension 1 for each H(h). For h_j=0 the Hausdorff dimension is 1/2. The choices floor(αj), with 0≤α<1, realize (1+α)/2; h_j=j−⌈√j⌉ realizes dimension 1 while remaining proper and Haar-null. Thus even knowing all finite orbit relations and the full box dimension cannot distinguish a half-dimensional clock from a full-dimensional Haar-null one. These alternative clocks change the initial subgroup, not the ordinary finite-group Aut rule.

## The triangular finite-window law

In the unshifted clock choose an element uniformly from the first L factors, and let T_L be its first membership stage. Then for 0≤r≤L,
```
Pr(L−T_L ≥ r) = Pr(T_L≤L−r)=3^(−r(r+1)/2).
```
Indeed at stage L−r only the last r coordinate tests are active, with independent costs 3⁻¹,…,3⁻ʳ. This triangular number is an exact deficit law, not a proposed distribution for the Recamán values themselves. It quantifies why a finite window can look nearly saturated close to its own stopping depth even though the infinite subgroup remains Haar-null and never stops finitely.
