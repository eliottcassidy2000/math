# The closest-coclique graph has no four-cycles

In a hypothetical degree-57 Moore graph, join two maximum cocliques when their intersection has size 343. [The preceding closest-neighbor calculation](https://github.com/eliottcassidy2000/math/blob/37200778fa6c322d3c84b0976e828c8478610eac/research/weil-moore-maximum-coclique-closest-intersection-graph.md) proved triangle-freeness, and ruled out four-cycles when the two switches through a common vertex have disjoint subplanes. The missing overlap cases also give a unique common neighbor. Thus the closest-coclique graph has girth at least five.

## Notation and two counting tools

Fix C and two distinct closest cocliques C₁=(C−P)∪L(P), C₂=(C−Q)∪L(Q). Here P,Q are the 57-point subplanes in the 400-point design and L denotes their line-vertex sets. These sets of line vertices are perfect codes in the same outside graph, by [Hadamard's correspondence](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md). Between the exclusive parts of the two codes there is a perfect matching. Each exclusive vertex of one code has exactly one neighbor in the other code; it cannot neighbor a shared code vertex because its own code is independent. Consequently if X is any coclique, and k,l are the respective numbers of its selected *exclusive* line vertices, then
```
k+l ≤ 57−|L(P)∩L(Q)|.
```

Let I=C₁∩C₂, and suppose X is a closest neighbor of both C₁,C₂. Put a=|I−X|. Set t=|P∩Q|+|L(P)∩L(Q)|, so |I|=286+t. Inclusion-exclusion gives |X−(C₁∪C₂)|=t−a, in particular 0≤a≤t. Intersecting X with C₁ and C₂ also shows that the numbers of omitted *exclusive points* in P and Q are respectively
```
l + (|L(P)∩L(Q)|) − a,    k + (|L(P)∩L(Q)|) − a.
```
For example, X meets C₂ in its retained |I|−a points plus selected points of P−Q and l line vertices, totaling 343. Each chosen P-line must avoid the chosen P-points, so its union with other chosen P-lines, outside P∩Q, must fit in the first omitted-point budget. The argument is symmetric for Q.

For k distinct blocks all of size r, with any two sharing at most one point, their union has at least
```
r² k / (k+r−1)
```
points: the squared sum of point multiplicities is at most rk+k(k−1), and Cauchy–Schwarz gives the inequality. We apply this before or after deleting a line at infinity.

## When the switches share one point

Now |P∩Q|=1, the code intersection is empty, and t=1. For 1≤k≤55 the union of k projective lines has at least k+2 points; indeed 64k/(k+7)>k+1 throughout that range. Deleting the shared point leaves at least k+1, so l−a≥k+1. If l lies in the same range, its symmetric inequality contradicts this one. If l≥56 it covers all 57 Q-points (a point is on eight lines, of which at most one was omitted); after deleting the shared point it would force k−a≥56, again a contradiction. Thus neither k nor l lies in 1..55. If one is at least 56, it forces the other at least 56 and contradicts the perfect matching. Hence k=l=0. The omitted budgets now force a=0 and X contains 399 points of C. Every vertex outside C neighbors eight points of C, so no such vertex can be in X; thus X=C.

## When the switches share one line

Now |P∩Q|=8, the code intersection consists of the single common line vertex, and t=9. Every exclusive P-line is a seven-point affine line after removing the shared line. For 1≤k≤41 its union with k−1 others has at least k+2 points, since 49k/(k+6)>k+1. If both k,l lie in this range, the omitted budgets give l+1−a≥k+2 and k+1−a≥l+2, impossible. If one is at least 42, the matching forces the other at most 14; the large union has at least ceil(49·42/48)=43 points and cannot fit the other budget. If one is zero and the other is positive, a single seven-point line already exceeds the at-most-one omitted-point budget on its shore. Thus k=l=0.

The omitted budgets now give a≤1 and at most two points omitted outside the shared line: on the exclusive P and Q sets at most 2(1−a), plus at most a omitted among the original coclique points in I. Any outside vertex other than the shared line vertex represents a design block meeting that line in at most one point, so cannot have all eight of its C-neighbors in the omitted points. Hence X is contained in C together with at most that one line vertex. Selecting the line vertex would require dropping all eight points it neighbors in C, leaving fewer than 400 vertices. Therefore X=C here too.

The common-neighbor rigidity joins the [343-site perfect-code converse](https://github.com/eliottcassidy2000/abstract-structures/blob/a003959dc386c8ac423dd3c213981b1f8c4dfadf/concepts/marked-path-jet-comparison/moore-projective-seam-perfect-code-converse.md), the [49-site next separation](https://github.com/eliottcassidy2000/math/blob/f63e06f8e2ef0de0c038c98c6e30ae63c888f98f/research/moore57-343-residue-third-coclique-affine-subplane.md), and the [minimal packet trade](https://github.com/eliottcassidy2000/math/blob/fa0c23576bfe096dbfddfd92677ba047740bc976/research/weil-mondrian-published-four-move-smallest-three-packet-trade.md). The comparison graph inherits a no-triangle/no-square feature of the original Moore geometry, although it is not asserted to be regular, have diameter two, or exist at all.
