# Select the inverse-fiber radius by height: bounded Collatz carry

This removes the logarithmic loss from the [one-fiber correction](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md). The input is the exact residue encoding in the [public Principia notes](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md), together with distinct endpoints along one actual orbit. It requires no claim that valuations along that orbit are independent.

**Bound.** The odd states in any segment of distinct positive Collatz states, or in one simple cycle period, include at most O(X^0.967) values ≤X, with an absolute implied constant. In particular the sum of their reciprocals is bounded by an absolute constant, uniformly over segment lengths and values. On an infinite nonrepeating trajectory, the reciprocal sum over all states converges, and the sum over odd states ≥H is O(H^(−0.033)). A hypothetical divergent trajectory must therefore have its exact shortcut slope 3^s_N/2^N tending to infinity, not merely prevailing on some subsequence.

## Proof: small endpoints or few exceptional addresses

Write U for the map on successive odd states, k=floor((10/17) log₂ X), c=197/120 and A for the total number of halvings through k odd steps. For each odd state x≤X in the named segment, apart from its final k odd positions, retain its marked endpoint U^k(x). In a simple cycle take endpoints cyclically. These endpoints are distinct for the selected states.

If A>ck, the affine rule gives
```
   U^k(x) ≤ X (3/2^c)^k + (3/2)^k − 1.
```
The additive bound is just the maximal sum when all local slopes are 3/2 and all local offsets are 1/2. Distinct positive endpoints give that many good states at most. Both terms are O(X^0.967).

For A≤ck, a composition (a_1,…,a_k) of A determines one odd residue class modulo 2^(A+1). Summing the residue-class counts gives at most X/2 times the geometric product-measure tail, plus one per composition. This uses independence only for counting *residue classes*, not a forward-orbit measure. The number of such compositions over all A≤ck is at most 2^(ck). If Z has mass 2^(−a) at a≥1 and s=154/197, then E[s^Z]=s/(2−s)=77/120. The lower tail is at most q^k for q=(77/120)·s^(−c). Consequently the exceptional count is at most (X/2)q^k+2^(ck). These terms are also O(X^0.967).

The exponent check is exact: 3^30000<2^47567 and 77^30000·197^49250·2^1683<120^30000·154^49250. They give c−log₂3>561/10000 and −log₂q>561/10000, respectively. Multiplying by 10/17 gives a saving greater than 0.033, while (10/17)c<0.967. The final k positions are only O(log X). Summing the count divided by height in dyadic shells proves both reciprocal bounds. In the strictly even stretch before an odd y, the reciprocal sum is at most 1/y, by the geometric series; an initial or terminal even stretch does not create a divergence.

## What this says about the critical prefix

For the shortcut map, s_N odd steps multiply the real slope by 3^s_N/2^N. The multiplicative correction is the product over its odd inputs m of (1+1/(3m)). On any nonrepeating orbit that product converges to a finite positive limit. Because x_N→∞ on an infinite nonrepeating positive integer orbit, the exact slope must tend to infinity as well. On a simple cycle the correction per period is strictly greater than one, so the slope per period is strictly less than one instead. The theorem separates these two cases; it does not rule out either hypothetical divergent or nontrivial cyclic trajectories.

The key change from a fixed-depth Ferrers/inverse-fiber count is to select depth separately at each height, and to switch from a seed address to an endpoint count only when that endpoint is actually named and injective. This is the same finite versus pinned distinction as the Gilbreath first-hit boundary, and contrasts with compressing a tournament bank by coarse phase statistics alone.


## The fixed-depth canonical densities also tend to zero

For fixed k let C_k denote the least positive representative coprime to 3 in each nonempty U^k fiber. U^k is injective on C_k by definition. Apply exactly the good/bad count above to C_k inside [1,X], this time keeping k fixed and sending X to infinity. The affine intercept, residue rounding, and constant terms vanish after division by X. Good endpoints are odd, contributing at most (3/2^c)^k/2, and the bad states contribute at most q^k/2. Thus
```
   density(C_k) ≤ ((3/2^c)^k + q^k)/2 < 2^(−0.0561 k).
```
The same bound holds for upper density without presupposing existence. So the exact canonical densities computed by [Hadamard](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md) do tend to zero exponentially. This does not make their intersection empty: a particular integer is a pointwise question, while a vanishing density is not.
