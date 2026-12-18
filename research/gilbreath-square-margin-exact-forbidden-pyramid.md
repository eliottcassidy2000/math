# The square-margin read really has the pyramid packing obstruction

The [four-pin square-pyramid construction](https://github.com/eliottcassidy2000/math/blob/dcf92eed4ec6da330a80750d3cb3090aace0c44b/research/littlewood-gilbreath-four-pin-square-pyramid-report.md) uses an injective lattice packing of projected points, although its test only needs to distinguish one-cell support from larger supports. Within this particular projection those demands have the **same leading cost**. In fact the exact forbidden displacement set differs from the full difference body only at named boundary points.

Fix N≥2 and project the four exponents to (S,A,B)=(total, first row sum, first column sum) as in the cited construction. At height S all integer pairs (A,B) in [0,S]² occur; acceptance is exactly the four corners (one at S=0). Write a difference as (k,r,s), oriented so k≥0. Every difference lies in the ranges 0≤k≤N and r,s∈[k−N,N]. Within these ranges:

* If k>0, the displacement is forbidden except when **both** horizontal coordinates are endpoints of [k−N,N].
* If k=0, it is forbidden except when **both** horizontal coordinates belong to {−N,0,N}.

“Forbidden” means a pair of opposite verdicts realizes the displacement. In particular the zero displacement is never forbidden.

## Direct check

Use the accepted corner at height N−k and a rejected point at height N. For each horizontal coordinate separately, a valid endpoint at height N is possible because the intervals [k−N,k] and [0,N] overlap. An interior coordinate at height N is possible when the displacement coordinate belongs to [k−N+1,k−1] or [1,N−1]. For k>0 this is precisely the set of integer coordinates strictly between k−N and N. For k=0 it is every coordinate except −N,0,N. If at least one coordinate is interior, the point at height N is rejected, giving the witness.

If k>0 and both coordinates are endpoints of the range, both heights must be N−k and N, with both points corners. Reversing which verdict is at the larger height does not help. If k=0 and some coordinate is ±N, both heights must be N. Each extremal horizontal displacement forces both input coordinates to be endpoints, and each zero displacement makes the corresponding coordinates identical; therefore either both points are corners or neither is, regardless of which point is named first. If both coordinates vanish the points coincide in the projection. This proves the stated exceptions. Direct enumeration through N=16 matched the rule.

## Consequence for any finite group after this projection

Let P be the unit square pyramid in (S,A,B) coordinates. The kernel of any valid finite report on this projected integer lattice avoids every nonzero integer in (N−1)(P−P), because that smaller body's horizontal extremes stay at least one step away from the outer extremes and k≤N−1. Hence the kernel determinant is at least (N−1)^3 Δ(P−P), where Δ is the critical determinant (the infimum for lattices avoiding the interior). In particular Minkowski's convex body theorem gives
```
minimum alphabet in this projection ≥ (7/12)(N−1)^3:
vol(P−P)=14/3, divided by 2³.
```
For the volume, use coordinates (2A−S,2B−S,S), where the cross-section at z has area 4(2−|z|)² for |z|≤1 and the coordinate Jacobian is four. The explicit packing in the earlier note gives the upper bound (39/64)N³+O(N²). Thus the loss cannot be explained by packing all projected points rather than just separating verdicts: the asymptotic obstruction in this chart is the full difference body. [Bezdek and Kuperberg](https://arxiv.org/abs/1008.2398) report a lattice packing density 112/117 for the difference body from Betke and Henk via private communication, which would give Δ(P−P)=39/64; the unconditional lower bound here does not use that reported computation. A different initial projection or report that does not factor through the square margins is not covered by this stronger lower bound.

This is a wheel-phase alphabet problem, not a claim about physical prime gaps.
