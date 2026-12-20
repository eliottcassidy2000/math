# The next exact integral-box threshold after a full shortest plane

In the [Ferrers hierarchy](https://github.com/eliottcassidy2000/math/blob/359b8057dd494e7a7fea5abd53dceca83171b9de/research/heraclitus-bsd-rainbow-box-ferrers-worst-erasure-hierarchy.md), if at least three shortest axes have length s≥2, the least number of erasures hiding 2s independent marks is **s²+s−1**. This is the exact step after [Nemenyi's first plane](https://github.com/eliottcassidy2000/math/blob/6c2613dd4265fa5d8d57fcb882e6800b599f50ca/research/nemenyi-bsd-rainbow-box-first-two-s-compressed-erasure-thresholds.md). The lower bound holds even if only two axes are shortest. The statement is for dimension over a field, or a completion-count threshold of |A|^(2s) over a nontrivial finite abelian group.

Use a compressed downset and choose 2s distinct outer cells. Choose one last coordinate at each cell, giving distinct full lines. At each intersection charge the repetitions by a star, producing Nemenyi's simple triangle-free graph F. If its edge count is ≤s²−s+1, the union has at least 2s²−(s²−s+1) cells and we are done.

If F is nonbipartite, this bound on its edges always holds. Choose a shortest odd cycle of length 2j+1, j≥2. It is induced, each outside vertex meets at most j of its vertices (its neighbors are independent on the cycle), and the outside graph is triangle-free. Mantel gives
```
e(F) ≤ (2j+1)+j(2s−2j−1)+floor((2s−2j−1)^2/4)
     = s²−s−j²+2j+1 ≤ s²−s+1.
```

Otherwise let its bipartition sizes be s−u and s+u, u≥0, and suppose it has at least s²−s+2 edges. At most s−2−u² bipartite edges are missing. Hence any two lines in one part have at least two common neighbors: the lower bounds on the two possible parts are u²−u+2 and u²+u+2. Both parts have at least two vertices because a star on 2s vertices cannot exceed s²−s+1 edges (the s=2 bound is equality). Every vertex has a neighbor and the graph is connected.

Any four lines forming a 4-cycle of the charged graph alternate between two parallel families: their four intersections give a closed four-segment orthogonal walk, with no zero segment. If a segment were zero, three consecutive lines would be concurrent and the last line would meet the first and third there too, requiring a 4-cycle in a single charged star. Each direction in a nonzero closed four-segment walk must occur at least twice, so the directions alternate. The common-neighbor property therefore makes each part a parallel family. Connectivity places these families in one coordinate plane. All opposite lines then intersect, and no third selected line is incident at such a crossing, so the charged graph is complete bipartite.

If one plane direction has length greater than s, the union has at least s²+u²+(s−u)≥s²+s cells. If both have length s, each family has at most s lines, so both sizes are exactly s and the two families fill the entire plane. But the last row and last column then have the same chosen outer cell (their shared last corner). That contradicts the choice of distinct marks. This rules out every cheaper compressed mask.

For attainment erase a full s×s plane on shortest axes, plus one full line in a third shortest direction through the origin of that plane. The resulting downset has s²+s−1 cells. The plane contributes 2s−1 outer-face cells and the new line endpoint contributes one more. In 3³ the next threshold after the first five values 3,5,7,8,9 is therefore 11. This is an exact finite ambiguity threshold, not an arithmetic height comparison.