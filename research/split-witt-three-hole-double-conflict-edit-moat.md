# Double conflicts widen the edit moat around a perfect parity shore

For a distance-four parity shore A missing three centers in a dyadic cube, and any perfect parity shore P of the same parity, either A is contained in P or the number s of original centers that must be removed to reach P is at least **31 at d=16, 148 at d=32, and 639 at d=64**. The numbers to add are 34, 151, and 642. This improves the [quadratic edit moat](https://github.com/eliottcassidy2000/math/blob/52002ed6056d545f52afa06d8badc9a3f0e535e2/research/split-witt-three-hole-perfect-parity-edit-moat.md), giving leading coefficient 1/6 rather than 1/8 as d grows. It is a lower bound, not a completion theorem.

Write q=d/2, t=|P|−|A|, and r=s+t=|P\\A|. An outsider x in A\\P conflicts with exactly q removed centers at distance two. Their two-coordinate differences from x partition the d coordinates: each of the d neighbors of x is covered once by P, and a conflict covers exactly two. Two outsiders share at most two conflicts, and can share any only at distance four.

## The two-conflict graph is locally a line graph

Join outsiders if they share two conflicts and call this graph J. Fix x and its partition into q coordinate pairs. Any J-neighbor y differs from x in the union of **two blocks** of that partition: a shared conflict's two coordinates must be included in the four-coordinate support where x and y differ, and there are two such disjoint blocks. Thus the neighbors of x inject into the edges of K_q. If two of these neighbors are adjacent in J, they have Hamming distance four, so their edges of K_q intersect. Each edge meets at most 2(q−2) others. Therefore the two endpoints of every J-edge have at most 2(q−2) common J-neighbors. In particular deg(x)+deg(y)<=s+2(q−2) along every edge.

If J has M edges, sum that bound and use Cauchy–Schwarz:
```
4M²/s <= sum degree² <= M(s+2(q−2)),
so 2M <= s(s+2(q−2))/2.
```
This also holds for M=0. Counting repeated conflict incidences with right-hand conflict degrees k_i, charge every outsider pair at most once, then charge J-edges once more. Hence
```
s²q²/r <= sum k_i² <= s q + 2 binom(s,2) + 2M
                         <= s [ 3s/2 + 2q−3 ].
```
For s>0 the necessary test is s q²/(s+t) <= 3s/2+2q−3. Equivalently solve the upward quadratic 3s²/2+(2q−3+3t/2−q²)s+t(2q−3)>=0. For q>=8 and t<=3 the test fails at s=1, so positive s must be at least the ceiling of the larger root. Substituting t=3 gives the stated integers and s>=d²/6−O(d). The proof applies to nonlinear perfect shores: it uses only the partition of each outsider's conflict pairs, not a linear syndrome map.

This restricts possible near-perfect counterexamples but does not show that any such three-hole obstruction exists.
