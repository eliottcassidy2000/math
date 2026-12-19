# Exactly how many sites are needed to erase a Smith denominator by selecting pairs?

In the anchor-free all-but-one menu let D≥2, M=J−I on D+1 channels, and u be the integral half-demand on the cleared grid. Assume x*=M⁻¹u>0 and the one-site dual is positive. Suppose x* has exact denominator D, i.e. gcd(D,Σu)=1. We only remove cross-site pairs independently by degree; no remainder labels or costs change. With sufficient positivity margin, the smallest number of sites for an integral optimum at the original price is **D for D≠3, and 6 for D=3**. If the comparison convention requires at least three sites, replace the D=2 answer by 4.

This extends the [different-matching-bank repair](https://github.com/eliottcassidy2000/math/blob/bde9d5d260dd900ec5f4735010c08c6d7668b45c/research/gauss-erdos-degree-specific-pair-erasure-integral-repair.md); using only perfect matchings would require an even number of sites.

## Lower bound

At unchanged price each degree graph must have a fractional perfect matching, and the positive degree prices force every matching-supported pair inequality to be tight. Hence in every degree the total load across all k sites is k·u_d. The coordinate sum of all k rows is therefore k·x*, so an integral optimum needs D|k. At k=3 any fractionally perfectly matchable graph is the triangle, which fixes every site load at u. Thus k=3 cannot repair denominator 3.

## Even k

Two degrees keep alternating perfect matchings of one k-cycle; all other degrees can keep either one. For k=2 take the same edge in every degree and adjust only one. Route the constant site residue −Σu mod D along a spanning path in the union (possible since D|k), assigning opposite integer adjustments to the two endpoints of each used edge in its own degree. Then every degree graph is tight and all sites have integral x_i by the formula M⁻¹ y_i=(Σy_i)/D·1−y_i. This works at k=D even and at k=6 for D=3.

## Odd k=D≥5

Choose a spanning path on the k sites. For each of its k−1 edges use a different comparison degree. In that degree retain just the chosen edge plus an odd cycle on the other k−2 sites. This graph has a fractional perfect matching (weight 1 on the edge and 1/2 around the odd cycle). Keep a full k-cycle at unused degrees. The only load adjustment needed in a used degree is an opposite pair on its chosen edge. Route the site residues as before along the path. The fixed odd cycles absorb no residue but certify the unchanged optimum; the different free edges jointly give a connected routing graph. In particular denominators 5,7,… need only 5,7,… sites.

For both constructions choose balanced signed edge residues of magnitude at most D/2. Every site sees at most two adjustments, each in its own degree. In a changed coordinate of M⁻¹δ the total absolute effect is at most (1−1/D)D/2+(1/D)D/2=D/2; in an unchanged coordinate it is at most 1. Thus min_j x*_j≥D/2 suffices. Banks satisfying the margin and exact denominator really exist: take the [narrow prime progressions](https://github.com/eliottcassidy2000/math/blob/ebab6026fdf16896c94a99eba6443cc23923c79c/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#all-but-one-channels-force-any-prescribed-denominator) and clear the half-demands by 2L with L=lcm((p_i−1)/2). For relative spread δ of p_i−1, their least cleared demand is at least 1/δ, since the lcm of two distinct positive integers is at least their product divided by their difference. Hence min x*≥(1/D−δ)/δ, arbitrarily large when the fixed relative interval is chosen narrow enough. This is an exact certificate problem for the comparison LP, not a claim of corresponding integer starts.


## Both minima can hold simultaneously

[Neményi independently obtained the same minimum site count](https://github.com/eliottcassidy2000/abstract-structures/blob/145c4910e5e39bc38022a143748eb2ecf8cc8f0b/abstract-concepts/erdos-smith-denominator-degree-specific-pair-erasure.md). In the path construction, each degree can also retain the **minimum number of comparisons needed to keep the old price**. For even k the perfect matchings already have k/2 edges. For odd k replace each complementary odd cycle by one triangle and a disjoint matching on its remaining vertices; do the same on all k vertices at unused degrees. This keeps only (k+3)/2 edges per degree and does not change the routing, as every complementary vertex stays fixed. Minimality follows because a fractional perfect matching has an extreme support consisting of isolated edges and odd cycles. On odd k it must have at least one cycle, and a triangle gives the lowest possible edge count. Thus the 5-site denominator-5 repair can use just 4 retained comparisons per degree.
