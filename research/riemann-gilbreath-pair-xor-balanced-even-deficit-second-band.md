# A second balanced omission band at even deficits

For balanced mask shores of even size s≥6, set the required cut distance to k=4s−4−b. For every **even** b in the range
```
s ≤ b ≤ floor((4s−4)/3),
```
the sharp number of omitted pairs is
```
sb/2 + b+2−s.
```
Thus the cross-shore saving over the regular single-shore law is now b+2−s, not just the extra one at the [preceding boundary b=s−1](https://github.com/eliottcassidy2000/math/blob/27317b98f27e3fba41959c8e58432e44c7166c49/research/gilbreath-pair-xor-balanced-first-extra-omission.md). This prices combined lies and flagged erasures; the distance k here is even, so equivalently take one flagged erasure and (k−2)/2 lies. For s=8 and b=8, the bank keeps 86 of the 120 pairs at distance 20.

## Upper bound

With α,β the maximum omitted degrees on the two shores, mixed pair cuts imply d(u)+d(v)−2H_uv≤b. If α+β≤b, the degree sum is at most sb. If α+β=b+1, every maximum-degree vertex on one shore is joined in H to every maximum-degree vertex on the other, giving sum at most s(b−1)+b+1. If α+β=b+2, every vertex of degree at least α−1 must be an omitted neighbor of a fixed vertex attaining β; the other shore behaves symmetrically. The total degree is at most s(b−2)+2(b+2), which dominates the previous two bounds in this range.

## Attainment

Let h=b/2+1 and L=s−h. Omit the complete cross graph between h vertices on each shore. On the L remaining vertices of *each* shore omit a clique, and between their two sets omit an r-regular bipartite graph, with r=b+1−s. Such a graph exists by taking r different cyclic offsets because 0≤r≤L exactly in the stated range. The high omitted degrees are h, the low ones h−2. The mixed-pair constraints hold: high/high pairs obtain the subtraction of two, and all other mixed degree sums already fit the bound. The degree sum is exactly s(b−2)+2(b+2).

A larger relevant cut has smaller side size l between 4 and s. Its kept size is at least l(2s−l−h), by the maximum omitted degree h. This concave lower bound is minimized at l=4 or s. For s≥8 both endpoint bounds are at least 4s−4−b: the conditions reduce to b≤4s−16 and b≤2s−6−4/(s−2), both implied by the stated interval. At s=6 only b=6 is at issue. The bound works at l=4. At l=6, any low vertex saves two omitted incidences, which suffices; if there is no low vertex, the odd shore occupancies must be 3 and 3, and the high omitted graph has nine internal edges, which also suffices. The s=4 case is excluded: this specific construction has distance 6 there rather than the desired 8.

The proof prices these fixed pair-XOR banks only. It does not assert the same formula at odd b>s−1 or solve actual-prime realization.
