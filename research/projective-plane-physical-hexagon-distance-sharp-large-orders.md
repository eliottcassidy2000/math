# Exact physical hexagon distance at projective-plane order q ≥ 11

[Gauss's comparison cuts](https://github.com/eliottcassidy2000/math/blob/52a93a7e590f50f0bdbe48aa91ccbde98807f7c5/research/gauss-projective-plane-triangle-report-distance.md) prove distance q² for unrestricted point pairs and a strictly larger lower bound for actual flags. Averaging the errors over vertices makes the physical answer exact at every projective-plane order q≥11, over every field of characteristic other than two. The distance is **q³**, attained only by a single flag, up to the kernel. The same holds for nonconstant deviations from a common report value. No field coordinates on the projective plane are needed.

Let v=q²+q+1. Write w(ij)=x(i,L)+x(j,L) for the flags on their unique line, and y(ijk) for the sum of the three pair weights on a noncollinear triple. Suppose y differs from a common t at W≤q³ triples. Let δ=q(q−1). Call a point good when fewer than δ/2 bad triples contain it. The number b of other points satisfies
```
b δ/2 ≤ 3W ≤ 3q³,    b ≤ 6q+6,
g=v−b ≥ q²−5q−5 ≥ q²/2       (q≥11).
```
The second inequality uses 6q²/(q−1)=6q+6+6/(q−1). Count each bad triple at its three points.

For any two good anchors a,b, use Gauss's comparison graph on the other points. Each deleted equation comes from a bad triple through a or b, so fewer than δ edges disappear. His minimum-degree and cut estimates give edge-connectivity at least δ, and the same graph has a nonbipartite surviving component after fewer than δ deletions (indeed his stronger bound applies for q≥4). Thus the whole surviving comparison graph is connected and nonbipartite. Along its edges the differences w(ai)−w(bi) alternate sign. Since 2 is invertible, every difference is zero.

It follows that good-good weights are constant λ. A noncollinear good triple exists because g>q+1; hence t=3λ unless every such triple is bad. In fact the latter possibility is ruled out by counting: there are at least g(g−1)(g−q−1)/6 noncollinear good triples (each pair has at most q−1 additional collinear points), more than q³ for q≥11. For each nongood a, its weights to good points have a common value λ_a, by agreement between all good rows. If λ_a≠λ, every noncollinear triple through a and two good vertices differs from t by 2(λ_a−λ). The q+1 lines through a hold at most q good points apiece, so there are at least g(g−q)/2 such triples, strictly exceeding q³ since g≥q²/2 and q>10. Therefore **every exceptional pair is between two nongood vertices**.

Let E count those pairs with weight ≠λ. Each gives at least g−q+1 bad triples by adjoining a good vertex not on its line. These triples have just two nongood vertices, so none is charged to two pairs. As g−q+1>q²/3, this yields E<3q. Now count all noncollinear triples containing exceptional pairs, allowing overlap. Each pair belongs to q² triples and two distinct pairs lie together in at most one triple. For a triple containing j exceptional pairs, the bad-indicator is at least j−2 binom(j,2) (trivial for j≥2 and exact for j=0,1). Therefore
```
W ≥ E q² − E(E−1).
```
If 2q≤E<3q this exceeds q³ at every q≥11 (the quadratic is increasing on this range and its value at 2q is 2q³−4q²+2q). Hence E<2q.

On a projective line with m=q+1 points, subtract λ/2 from its flags. If r of the adjusted flags are nonzero with 1≤r<m, then at least r(m−r) pair sums are nonzero, from pairs with one zero flag. If all m are nonzero, a zero pair must join opposite values, and at most floor(m²/4) pairs have zero sum. For m≥6 these bounds give at least m−1=q nonzero pair sums on any active line, with equality possible only for a single nonzero flag. In the only extra boundary case, r=m−1, at least one internal pair is nonzero (three nonzero values cannot be pairwise negatives). Since E<2q, at most one line is active. A noncollinear triple contains at most one pair from that line, so W=E q². This is either zero or at least q³, with equality exactly at a single nonzero adjusted flag. A single flag attains the bound.

Thus with the same original report bank, [splitting just one line](https://github.com/eliottcassidy2000/abstract-structures/blob/a1d057aa8a935fe0fc69d34ae9455798df9d3c66/abstract-concepts/triangle-distance-from-comparison-cuts-and-thin-lifts.md) drops the distance by a full factor q for every q≥11. The proof deliberately leaves smaller orders 3 through 10 outside its claim; it supplies no deterministic Chowla cancellation.
