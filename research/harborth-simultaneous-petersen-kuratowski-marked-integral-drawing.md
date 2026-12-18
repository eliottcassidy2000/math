# One integral frame for both Kuratowski exits from Petersen

**Theorem.** There are ten distinct integer points supporting (i) a straight-line drawing of the Petersen graph with exactly two crossings; (ii) a straight-line drawing of the marked K5 quotient on five of those same points with exactly one crossing; and (iii) a straight-line drawing of the marked K3,3 suppression on six of those same points with exactly one crossing. Every edge in **all three** drawings, including all new chords, has integer length in the same dilation. All three crossing counts are individually optimal. Before dilation one can fix the five K5 positions throughout; their five partners can be arbitrarily near them. In (ii) contraction means identifying matching pairs combinatorially and redrawing on the named representatives, not moving along the edges of (i) without geometric change.

This extends the archived [Petersen–Kuratowski marked comparisons](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md), [seven-unit-edge repairs](https://github.com/eliottcassidy2000/math/commit/f631a1c1d807197d717cc5314ffdf3d0aea282a5), [Pollock K5 port / marked K3,3 hexagons](https://github.com/eliottcassidy2000/math/commit/6b10eb527571bf9bc60f78306b58aefafeb9258b), and the concurrent [convex crossing census](https://github.com/eliottcassidy2000/math/commit/84d3edb8658a0dcaff023db0902526cc3127d972) and [planar deletion census](https://github.com/eliottcassidy2000/math/commit/447d907bf196fcbd766ba11601a369bf9fd2dba1). No assumption about the general claim in [Kintali's preprint](https://hexagonmath.org/2612.03660v1) is needed. The precise borrowed idea is to keep the named boundary positions fixed once their lengths are paid; the mechanism used here is three-center density, not a five-distance insertion.

## Fixed anchors and marked lifts

Let D=38061929116875. The five anchor positions A_i (i=0,...,4), expressed as numerator pairs over D, are
```text
30537209023125 22719800025000
30537209023125 -22719800025000
-34871997031221 15253008593472
0 0
1887731201875 0
```
They have one crossing, 03 against 24, and no collinear triples. The distances in lexicographic pair order are the following numerators over D:
```text
45439600050000 65834012569050 38061929116875 36564762991250 75632654528550 38061929116875 36564762991250 38061929116875 39798641822600 1887731201875
```
An origin for the numbers: the outer anchors have circle angles given by the squares of the rational unit points with half-angle parameters 5/31 (both conjugates) and 13/16. The center is anchor 3, and anchor 4 is 43/867 along the horizontal radius. The two rational slopes in the distance equation r=1+ud, at d=43/867, are u=−23/29 and 23/25 for the two outer real parts. Chords between the outer anchors have rational lengths because the unit points are squares of rational unit points: |a²−b²|=2|Im(a/b)|.

Petersen uses A_i at label i and B_i at label 5+i. Put the 5-cycle 0–1–3–2–4 on the A-shore, its complementary cycle on the B-shore, and match i to i+5. Contract the latter five edges and use the A_i as representatives; this gives the complete graph. Instead delete 0 and suppress 1,4,5. The three new chords are 36,29,78. The remaining vertices have shores {2,6,8} and {3,7,9}, and all nine cross-edges.

Put each preliminary B_i at A_i+t d_i with d_i listed below and t>0 small:
```text
-45 39
-37 -31
-36 16
16 11
5 -2
```
The signed determinant of each triple is a polynomial of degree at most 2. The first nonzero coefficients give the following crossings, with no collinear triples: Petersen 58/24 and 13/69, and the marked straight K3,3 29/78. The exact checker below verifies these leading signs and the rational anchors. In particular the deleted vertex 0 is not on any crossed edge. Both original crossing pairs are broken at subsequent suppressions, and the new K3,3 crossing is between **two shortcuts**, not the tracing of old crossing edges. This distinguishes straightening from the topological deletion operation in the [concurrent marked census](https://github.com/eliottcassidy2000/math/commit/e94bb43511971711dc6365b7b05ea6faea691132).

## Pay the new chords without moving the anchors

In the union of Petersen edges and the three extra chords, eliminate the five moving vertices in order 5,7,8,9,6, leaving the fixed anchors. Their remaining degrees at elimination are at most three; the successive remaining neighbors are {0,7,8}, {2,6,8}, {3,9}, {2,4,6}, {1,3}. Reinsert in reverse. For three noncollinear rational centers, the real points at rational distances from all three are dense, by [Corvaja–Turchet–Zannier, Theorem 1](https://link.springer.com/article/10.1007/s10711-025-01019-0). Such points are rational: subtract two squared-distance equations from the third to get two independent rational linear equations for the coordinates. For fewer centers add rational auxiliary centers to obtain a noncollinear triple. Use sufficiently small neighborhoods of the preliminary points, where all 120 determinant signs stay fixed. Thus all lengths are rational, with the anchored K5 lengths already paid. Clear coordinates and lengths by a **single** common denominator. This is an existence and terminating search proof (enumerate rational points in each open neighborhood); it does not bound the required lattice size.

K5 and K3,3 are nonplanar by the Euler edge bounds. Petersen stays nonplanar after deleting any one edge: deleting one of its endpoints from the original graph gives the same subdivision of K3,3 as above, up to transitivity on vertices in the two-subset model. So a single crossing would contradict this deletion test.

## Exact replay (Python 3, standard library)

```python
from itertools import combinations
from math import isqrt
P = [[30537209023125,22719800025000],[30537209023125,-22719800025000],[-34871997031221,15253008593472],[0,0],[1887731201875,0]]
delta = [(0,0)]*5 + [[-45,39],[-37,-31],[-36,16],[16,11],[5,-2]]
R = P+P
EP = [[0,1],[5,7],[5,8],[0,4],[6,7],[1,3],[6,9],[2,3],[2,4],[8,9],[0,5],[1,6],[2,7],[3,8],[4,9]]
EK = [[6,7],[6,9],[2,3],[8,9],[2,7],[3,8],[3,6],[2,9],[7,8]]
E5 = list(combinations(range(5),2))

def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def lead(i,j,k):
    ids = (i,j,k)
    a = orient(*(R[i] for i in ids))
    c = orient(*(delta[i] for i in ids))
    b = orient(*([R[i][j]+delta[i][j] for j in range(2)] for i in ids))-a-c
    return a or b or c

def crossings(E):
    return [((a,b),(c,d)) for (a,b),(c,d) in combinations(E,2)
            if len({a,b,c,d})==4 and lead(a,b,c)*lead(a,b,d)<0
            and lead(c,d,a)*lead(c,d,b)<0]

assert all(lead(*v) for v in combinations(range(10),3))
assert crossings(E5)==[((0,3),(2,4))]
assert crossings(EP)==[((5,8),(2,4)),((1,3),(6,9))]
assert crossings(EK)==[((2,9),(7,8))]
for a,b in E5:
    n = sum((x-y)**2 for x,y in zip(P[a],P[b]))
    assert isqrt(n)**2==n
```

## What transfers to Pollock

The arithmetic carrier is still the archive's graph of named slot repairs: K5 names one two-slot choice, Petersen asks when two choices are disjoint, and a marked K3,3 side reads the six simultaneous matchings. The new result separates three constraints: one named set of representatives, new edge conditions after suppression, and crossing/ordering constraints. The geometry satisfies all three precisely because the **union** admits a relative three-neighbor elimination. Paying each exit in isolation would miss this. A corresponding arithmetic transfer would need a density theorem in prescribed height windows for three simultaneous constraints on the *same* integer representatives. Local Pollock coverage alone gives no such opening; the integral drawing theorem does not bound tetrahedral or octahedral summands.
