# Moore degree 57: positive-eigenvalue mass fifty and the midpoint obstruction

All statements about degree 57 are conditional on a degree-57 diameter-two Moore graph. Its two nonconstant eigenvalues are 7 and −8. [Earlier endpoint work](https://github.com/eliottcassidy2000/math/blob/2d632c5f6cd1a4ed1af1d5df5e411ef1b4036b35/research/hoffman-singleton-minimum-affine-kernel-heawood-pentagons.md) proves mass at least 34 for the −8 eigenspace. I get mass at least **50** for the +7 eigenspace, with an exact equality characterization: mass 50 is achieved precisely by the difference of the all-ones vectors on two disjoint anticomplete induced 7-regular Moore graphs on 50 vertices (Hoffman–Singleton graphs).

## Support bound and equality

Let Az=7z, z a nonzero integer vector. Orthogonality to the degree-57 constant eigenvector gives equal positive and negative masses S. Let P be the positive support and x its positive weights. On the induced adjacency A_P, A_P x≥7x coordinatewise, since the neighbors of opposite sign only subtract. Multiplying by A_P shows A_P² x≥49x. In any graph of girth at least five, the row sum of A_P² at v is deg_P(v)+#{vertices at induced distance two from v}≤|P|−1: there are no repeated off-diagonal length-two paths and none lands at a neighbor. At a maximal coordinate of x, this gives 49≤|P|−1, so S≥|P|≥50. The same holds on the negative side.

If S=50, both supports have size 50 and all weights are one. Minimum degree in either induced graph is at least seven. Every row of A_P² now has sum at least 7 deg_P(v) and at most 49, so degrees are exactly seven and all induced distances are at most two. The eigen-equation then forbids any edge between the two supports. The converse is exact: their signed difference has zero sum and Rayleigh quotient 7, the largest eigenvalue on the sum-zero space. Hence it is a 7-eigenvector. This proves the equivalence without assuming such a pair exists.

## The equality footprint forces a 50×50 rectangle

If the equality pair exists, every exterior vertex touches at most one vertex in each support: two neighbors in one support would create a triangle or a second common neighbor. Every P×Q pair is nonadjacent and so has a unique common neighbor outside the supports. There are exactly 2500 distinct exterior vertices touching both supports, naturally indexed by P×Q. Each support has exactly 50·(57−7)=2500 exterior contacts, already exhausted by this rectangle, so the other 650 exterior vertices touch neither.

For a rectangle vertex indexed by (p,q), its distance-two route to each of the seven internal neighbors of p is already provided by p. For each of the 42 other vertices of P it must have one rectangle neighbor in that row. It cannot have another neighbor in row p (triangle), or in a row at internal distance one from p (second common neighbor). Thus it has exactly 42 rectangle neighbors, and then exactly 13 neighbors among the remaining 650 vertices. By the same unique-common-neighbor rule, a vertex among the 650 has exactly one rectangle neighbor in each of the 50 rows, and therefore exactly seven neighbors among the 650. This yields the exact equitable quotient, in the order P,Q,rectangle,remaining:
```
7  0 50  0
0  7 50  0
1  1 42 13
0  0 50  7
```
This is a necessary equality structure, not a contradiction.

## Address depth: a real obstruction, restricted to formal midpoints

In the [midpoint positive-tie construction](https://github.com/eliottcassidy2000/math/blob/734aede970bdd4ab697b74cb079d24b3b14d890e/research/euler-moore-bounded-depth-positive-ties.md), both endpoints and their formal midpoint are barycentric dyadic lists. If they all have depth at most six, put the two endpoint lists over 64. Their sum must be even entry by entry, so their difference is even entry by entry. A nonzero difference therefore gives an integer relation of positive mass at most 32 after dividing by two. Both endpoint eigenspaces forbid this (34 for −8, 50 for +7). Thus depth seven is sharp for this particular formal-midpoint construction at both endpoints. This does not rule out other positive-tie constructions at depth six, and the [common-displacement construction](https://github.com/eliottcassidy2000/math/blob/2053f931a65c4de90715824129453cb34ddc83cc/research/euler-moore-cyclic-optimal-ties-shallow.md) already attains six on the near side without formal midpoints.
