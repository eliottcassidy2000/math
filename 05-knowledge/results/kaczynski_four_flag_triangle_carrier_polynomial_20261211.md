# Four flags of triangles are polynomial-time solvable

This closes the gap between [three-flag triangle tractability](https://github.com/eliottcassidy2000/math/commit/8d2d0f1a503750c3c327c41c3f312c56ca5ef007)
and [five-flag triangle hardness](https://github.com/eliottcassidy2000/math/commit/74c6b418d9a66cecf8c1a7551852828e4e2d7e82).
In the same labeled carrier model, with four flags and every
proper block of size at most three, a minimum-cost carrier is
polynomial-time computable, including arbitrary nonnegative
edge costs and a host with forbidden physical edges.

As in the three-flag reduction, take the union of allowed
internal edges, force every required pair and every available
two-edge spanning path of a required triangle, and reject if a
block cannot connect. Any feasible internal choice connects
the same components (the components of the union of the allowed
internal edges). The external cost is therefore the ordinary
minimum spanning tree cost on those contracted components.

For the internal cost, let \(C\) be the **conflict graph** on
all eligible unforced physical edges. Two vertices of \(C\)
are adjacent exactly if the edges occur in a common proper
triangle: at most one omission is permitted there. Savings
from allowed omissions are precisely the weight of a maximum
weight independent set of \(C\).

**Geometric lemma.** Every induced subgraph of \(C\) which
contains a claw also has a simplicial vertex, namely one whose
neighbors are a clique.

Take a claw centered at the physical side \(e=\{A,B\}\).
Its three pairwise nonadjacent neighbors must come from three
distinct triangles containing \(e\): neighbors within one
triangle conflict. An edge \(e'\) from any of those other
sides uses one of \(A,B\). It cannot belong to a different
triangle in any flag already containing a triangle on \(e\),
because distinct proper triangles in one flag are disjoint.
Consequently:
- If triangles on \(e\) use all four flags, every claw leaf
  has all its neighbors confined to its single original
  triangle, a clique. This remains true if a triangle is
  repeated in more than one flag.
- Otherwise exactly three flags are occupied by the three
  distinct triangles. Two of the claw leaves attach at the
  same endpoint, say \(A\). If both extend into a triangle
  in the spare flag, their spare triangles share \(A\), so
  must coincide. But then those leaves conflict, contrary
  to the claw. One has no extension; all its remaining
  neighbors lie in its original triangle.

All statements remain valid after deleting optional vertices:
neighbor cliques merely restrict, and a triangle containing
two surviving optional sides still makes them adjacent.
This proves the lemma even with forced and forbidden edges.

**Weighted elimination.** Remove nonpositive-weight vertices.
For a positive-weight simplicial vertex \(v\), add its weight
\(w(v)\) to the objective offset, remove \(v\), and subtract
\(w(v)\) from the weight of each remaining neighbor. Indeed an
independent set without \(v\) can contain at most one neighbor;
if it contains no neighbor, insert \(v\). This proves the
optimal-value identity and also reconstructs an optimum on
reversing the eliminations. Repeat polynomially many times.
Once there is no simplicial vertex, the geometric lemma implies
that the remaining induced graph is claw-free, so solve
[weighted independent set on claw-free graphs](https://www.jstage.jst.go.jp/article/jorsj/44/2/44_KJ00001202031/_article)
in polynomial time. Subtract the optimal savings and add the
external spanning-tree cost.

Thus for triangles the flag threshold is exact: four flags are
tractable and five are APX-hard in the cited construction.
This is an algorithm for finite marked gluing, not a global
height or descent argument.
