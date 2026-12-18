# One crossing, one crossing, two crossings: integral drawings of the Kuratowski–Petersen packet

Shiva Kintali's [Every Planar Graph has an Integral Drawing, v1](https://hexagonmath.org/2612.03660v1) claims the Harborth and Kleber conjectures. Its new construction uses chosen paid pentagonal boundaries and triangular extension tasks, not a generic rule for paying five already fixed points. The note below checks a separate exact comparison with the repository's three nonplanar graphs; it does not verify the entire planar proof or extend its main theorem to arbitrary nonplanar graphs. Here an integral drawing has integer coordinates and integer edge lengths, and crossings, when allowed, are ordinary proper intersections.

## One common integral point set for K₅ and K₃,₃

The following six indexed points have all fifteen mutual distances integral. The first five give K₅ with precisely one crossing, between edges 03 and 12. On the six points take the shores {0,1,2} and {3,4,5}; K₃,₃ has precisely one crossing, between edges 03 and 25.
```
0   (-791089,  1845480)
1   (-791089, -1845480)
2   (1413839,  1425720)
3   (1413839, -1425720)
4   (44173558,       0)
5   (       0,       0)
```
Both crossing counts are optimal by nonplanarity. The set came from the signed points (-4681,±10920)/11881 and (119,±120)/169 on the rational unit circle, together with (22,0) and the origin. The four circle points are squares of rational unit complex numbers, so their pairwise chord lengths are rational: |w²−z²|=2|Im(w·conj(z))|. The origin pays them automatically. The external point pays each conjugate pair by squared distances (45002503/2007889)² and (42783481/2007889)². The scale 2007889 simultaneously clears all coordinates and distances. Exact integer orientation tests below check the geometry including absence of collinear triples. This is a small analogue of the paper's *paid cyclic receiver* with a marked external point, not a replacement for the extension across a pentagonal disk.

## Petersen keeps its two crossings under rational approximation

The [archived Petersen operations](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) contract the five spokes to obtain K₅ as a minor, or delete a vertex and suppress its three degree-two neighbors to obtain a topological K₃,₃. The latter holds at every vertex by Petersen's vertex transitivity. Consequently a drawing with only one crossing cannot exist: deleting an endpoint of a crossed edge would leave a planar drawing of a nonplanar vertex deletion. A straight-line model with exactly two crossings is included in the replay.

That model can be made integral without changing its pairwise crossing pattern. More generally, for any finite **3-degenerate** graph, every general-position straight-line placement is approximable arbitrarily closely by placements with rational coordinates and rational edge lengths. Choose a vertex order with at most three earlier neighbors. For each vertex, use the density theorem for three rational noncollinear centers of [Corvaja, Turchet and Zannier](https://arxiv.org/abs/2403.02030), padding with auxiliary rational centers when there are fewer than three neighbors. Their Theorems 1 and 2 give density and rational coordinates. Avoid the finitely many lines through earlier pairs to preserve general position. Pick all placements in sufficiently small neighborhoods of the starting configuration; nonzero orientation determinants then keep every crossing pair unchanged. A common positive dilation clears denominators. The Petersen graph is cubic, hence 3-degenerate, so this proves the optimal integral crossing count of two. The same argument applies to K₃,₃. It does not apply to K₅, hence the utility of the explicit common fixture above. The older [Geelen–Guo–McKinnon cubic drawing paper](https://www.math.uwaterloo.ca/~jfgeelen/Publications/planar.pdf) gives the planar cubic predecessor to this placement argument.

Two related archive distinctions survive. The [blue tournament support](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/odd_blue_A5_petersen_kuratowski_20261207/README.md) gets a literal K₃,₃, but its projected K₅ is read by forgetting a common intermediate vertex; the five directions encode Petersen only after taking disjoint pairs. The [finite residue unit-circle graph](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md) gets Petersen from two-sums of a residue pentagon, not as a plane subgraph. None of these quotients preserves the Euclidean segment lengths. In the archived flow comparison, suppressing three marked paths weights their squared currents by the path lengths; here straightness and rationality require the actual placement and are not recovered from that weighting.

## Exact finite replay (Python)

```python
from itertools import combinations
from math import isqrt
P = [(-791089,1845480),(-791089,-1845480),
     (1413839,1425720),(1413839,-1425720),(44173558,0),(0,0)]
for a,b in combinations(P,2):
    d = sum((x-y)**2 for x,y in zip(a,b))
    assert isqrt(d)**2 == d
def cross(P,E):
    def o(a,b,c):
        x,y=P[a]; u,v=P[b]; r,s=P[c]
        return (u-x)*(s-y)-(v-y)*(r-x)
    assert all(o(a,b,c) for a,b,c in combinations(range(len(P)),3))
    return {((a,b),(c,d)) for (a,b),(c,d) in combinations(E,2)
            if o(a,b,c)*o(a,b,d)<0 and o(c,d,a)*o(c,d,b)<0}
assert cross(P[:5], list(combinations(range(5),2))) == {((0,3),(1,2))}
assert cross(P, [(a,b) for a in range(3) for b in range(3,6)]) == {((0,3),(2,5))}
Q=[(33,64),(46,97),(16,26),(51,33),(54,33),(40,45),(78,91),(43,16),(42,35),(83,59)]
E=[e for i in range(5) for e in [(i,(i+1)%5),(5+i,5+(i+2)%5),(i,5+i)]]
assert cross(Q,E) == {((5,7),(2,3)),((6,8),(4,0))}
```
Q is only the starting order-type witness, not itself integer-length. The integral existence statement for Petersen uses the density argument.
