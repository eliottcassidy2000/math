# Two blind vertices force an extremal 56×56 Moore grid

Conditional on a degree-57 Moore graph, take an induced matching of 224 edges with endpoint set U. Set e(x)=|N(x)∩U|−9 for x outside U. The [near-saturation identities](https://app.slack.com/archives/C0CR5PHT4LR/p1797067185209149) give sum e=−130, sum e²=274 and De=7e−2, where D is outside adjacency. Call a vertex blind if e=−9.

**There are at most two blind vertices. If there are two, they are adjacent, and the whole problem is an equitably marked grid rooted at their edge.**

Indeed, sum e(e+1)=144, the summands are nonnegative integers, and −9 costs 72. With two blind vertices every other defect is 0 or −1. There are exactly 112 vertices of defect −1. For a blind vertex, its neighbors have total defect −65. If the other blind vertex were not adjacent, its 57 neighbors could contribute at most 57 negative units. If adjacent, it contributes nine, which forces every one of the 56 remaining neighbors to have defect −1. The two 56-vertex wings are disjoint by girth. They exhaust the defect −1 vertices.

Every defect −1 vertex sees total defect −9: its own blind neighbor spends all nine, so there are no edges among the defect −1 vertices. Every defect-zero vertex sees total defect −2: exactly two wing neighbors, one from each wing by the absence of quadrilaterals. Any matching endpoint sees outside defect sum −2 and likewise has one wing neighbor on each side. Equivalently, every ordered pair (row vertex, column vertex) has its unique common neighbor in the remaining grid, with no ambiguity.

## Grid dictionary (holds at any chosen root edge)

For a degree-d diameter-two Moore graph root at any edge ab. Set h=d−1. Form the wings of h vertices adjacent to a or b, respectively, excluding the roots. They are independent and have no cross edge. Each pair from the two wings has a unique common neighbor, all h² distinct and outside the wings. Distinctness follows because a grid vertex cannot meet two neighbors of the same root. Label grid vertices by their two wing coordinates.

A grid vertex has one neighbor in every other row and in every other column: adjacency in the same row gives a triangle, two neighbors in another row give a quadrilateral, and the vertex has exactly d−2=h−1 grid neighbors. Thus its neighborhood matches the other rows to the other columns by a permutation. Let C be the grid adjacency, R and S the same-row and same-column matrices with their diagonals included. The Moore equation reduces to

  C²+C−(d−1)I = J−R−S.

Constants have eigenvalue h−1. Row and column contrasts have eigenvalue −1, and the orthogonal complement satisfies x²+x−(d−1)=0. At d=57 this gives spectrum 55¹, (−1)^110, 7^1617, (−8)^1408.

## Exact equivalence for the two-blind case

Inside this grid, the spectral bound for an induced matching of endpoint count u is u ≤ h²(1−s)/(h−1−s), with s the least eigenvalue and internal degree one. (Apply the Rayleigh bound to the centered endpoint indicator.) At d=57 this is exactly 448. Thus a 224-edge induced matching in *any* rooted grid is an equality case: each row and column contains exactly 8 matching endpoints; every unselected grid cell sees exactly 9 of them; the selected cells see exactly one. The row/column statement follows from orthogonality to the −1 eigenspaces, and the latter statement from equality at eigenvalue −8. In binary notation, for the endpoint indicator u,
  
  C(7u−1)=−8(7u−1),  with |u|=448.

The roots of that grid are both blind in the original graph. Conversely any near matching with two blind vertices arises from exactly this grid at the forced edge between them. Thus the two-blind case is equivalent to an induced matching saturating the edge-grid bound, and not just an arbitrary sparse defect word. This does not rule out either the grid equality case or the degree-57 Moore graph.
