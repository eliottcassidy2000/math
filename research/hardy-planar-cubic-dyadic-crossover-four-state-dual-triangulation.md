# Planar cubic pure-dyadic crossover via a triangulated four-state dual

**The missing radix-two planar branch closes.** This extends [the planar b≥3 reduction](https://github.com/eliottcassidy2000/math/commit/a3c4953523b6f602aeaa96eed0adb7df4b5ce2e7) using [the plane dual height formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1797967101404939). The decision problem is the weighted binary-balance relaxation, not actual tournament J-realizability.

## 1. The four-state height trick

Take an unequal-weight crossing of two directed wires U and V, powers of two times a common multiplier. Around a dual quadrilateral write its corner heights, as functions of two independent Boolean bits x,y,

```
A=0, B=Ux, C=Ux+Vy, D=Vy.
```

The four boundary edges have weights U,V,U,V, and orientation from A through either B or D to C. Their planar dual terminal edges therefore form two crossing pairs, two inputs and two outputs. We will fill this quadrilateral with triangles, all of whose edge jumps on every one of the four states are either zero or a single fixed dyadic weight. A directed triangle boundary gives the local primal conservation identity by telescoping. The important point is that the **height functions** are four-coordinate vectors, not four unrelated embeddings of the gadget.

Set w=min(U,V), a=U/w, b=V/w; a,b are powers of two. Decompose the horizontal increment Ux first into a equal w·x increments by a binary carry tree. Decompose each increment as

```
w·x = w·[x=1,y=0] + w·[x=1,y=1].
```

The two indicators are disjoint, so this is a legal triangle of three edges each of weight w. Similarly decompose each of the b copies of w·y into

```
w·y = w·[x=0,y=1] + w·[x=1,y=1].
```

The resulting ordered horizontal list a_i has length 2a; vertical list b_j length 2b. Every increment is weight w supported on a **single** one of the four states.

## 2. Triangulate the commuting grid

Use grid vertices (i,j), 0≤i≤2a, 0≤j≤2b, with four-state height

```
h(i,j) = Σ_{t≤i} a_t + Σ_{t≤j} b_t.
```

Orient all horizontal and vertical grid edges toward increasing coordinate, of weight w. Add the lower-left to upper-right diagonal of every elementary square, directed toward increasing coordinates. Its height difference is a_i+b_j. If those atoms are disjoint the difference is zero or w, so give the diagonal weight w. If they have equal singleton support the difference is zero or 2w, so give it weight 2w. This triangulates the inner grid with valid dyadic jumps for all four states.

Along each of its four sides put a triangulated cap between the fine side path and the outer unsplit edge. The binary carry tree followed by the disjoint two-indicator split specifies a triangulation of this polygon: each parent is a chord spanning its child interval, so every face is a triangle, with child jumps summing to the parent's jump. The chord orientation is along the side's increasing path. The two opposite caps on the same type of side use the same tree and are merely translated in height. The four caps fit in disjoint strips around the grid, sharing only the four corners A,B,C,D. The only edges on the outside boundary are the original unsplit weights U,V,U,V. Topologically this is a triangulated disk; bend the inner side paths slightly inward if needed, so the caps are nondegenerate. No topological crossings are used.

## 3. Take the planar dual inside the disk

There is a primal vertex for each small triangle, connected across shared edges; each of the four outside edges is a terminal half-edge. Give each primal edge the weight of its dual edge and orient it so the dual's increasing direction has high face on the right (or the consistent global mirror convention).

Every primal internal vertex has total degree three, because every dual face is triangular. It is simple: two distinct triangles cannot share two edges in this triangulation. For each of the four (x,y) states, select precisely the primal edges whose named dual height differences equal their designated weights. Telescoping around every small dual triangle gives conservation. In particular x,y traverse their respective opposite terminal pairs.

Conversely **every** balanced selection of the gadget satisfies total boundary conservation U(x_in−x_out)+V(y_in−y_out)=0. Since U≠V and the two differences are in {−1,0,1}, each difference is zero. Thus the boundary relation is exactly the independent two-bit crossover. Interior lifts need not be unique; the reduction needs only existence and the exact boundary relation.

### No hidden internal cycle

All grid edges have a directed path from A to C passing through their endpoints, and the cap diagonals only add forward shortcuts. In particular **every dual vertex lies on an oriented A→C path**. A directed internal primal cycle (take a simple cycle if necessary) would surround at least one dual vertex, with every crossing dual edge oriented the same way across the enclosed cut. Both A and C lie outside the cycle since they are on the disk boundary. But an A→C path through an enclosed vertex must cross this cut in both directions. Contradiction. The primal inside the box is therefore a DAG. Also, when all four terminal bits are zero, the outer dual heights are equal and every interior dual vertex is sandwiched along an increasing A→C path, so there is no nonempty internal balanced selection.

Size: 8ab inner triangles plus 2(2a−1)+2(2b−1) cap triangles, i.e. 8ab+4a+4b−4 internal primal vertices. Since min(a,b)=1, the size is linear in max(U,V)/min(U,V). For U=2w,V=w it is exactly 24 vertices. All inner weights are w or 2w; the cap weights are intermediate powers of two up to the original boundary weights.

## 4. Complete planar cubic hardness

Start from the [pure radix-two degree-three NP-hard compiler](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7), with polynomial weights and a single feedback edge. Scale all weights by two. Draw the remaining DAG in topological order with pairwise transverse wire crossings and the old return edge around the outside.

* At unequal crossings use the cubic box just proved. It transmits the two bits independently and introduces no internal directed cycle.
* At an equal crossing split one wire into two half-weight strands using the binary carry gate immediately before the crossing, cross both strands separately with the other wire using the unequal cubic boxes, then merge them back afterward. The shared high bit forces both strands active or both absent. This uses only degree-three stars, is planar, and is a serial topological replacement.

Every balanced original selection lifts, and every balanced planarized selection projects to an original selection with the same endpoint conservation. A zero original selection cannot have a nonzero gadget-only selection, since every box is acyclic. Replacing topological crossing boxes in order preserves acyclicity after deleting the original feedback edge: each terminal input enters its box, each output exits, internal graph acyclic. Size is polynomial because the original weights and hence their ratios are polynomially bounded.

Now apply the [binary wire-buffer trick](https://github.com/eliottcassidy2000/math/commit/52e065c660c36e021afd2844a0c4812b041d0fc0) to each planar edge in its strip, with one direct and one subdivided small-weight path between split and merge. This preserves degree three and gives interface width at most three. Subdivide every edge once to make the primal bipartite; the earlier local port argument shows width stays at most three. All directions and positive weights still support conservation only on full or absent arcs. The named feedback edge can be any high segment of its buffer.

Thus binary selected circulation is NP-complete already for simple **planar bipartite subcubic** graphs of pure dyadic weights, ordinary-region interface width at most three, polynomial weights, and one named feedback edge. Together with the established width-two algorithm and degree-two no-carry lemma, the 2→3 threshold is now sharp even in this planar regime.

The result uses a dual triangulation of four simultaneous Boolean scenarios. It does NOT prove that a hard weighted chart is realizable by an actual tournament, or any complexity separation beyond the NP-completeness reduction.

## Archive connections

* [Triangular-grid versus binary matrix gluing](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858): the rectangular register grid becomes a cubic adjacency graph by triangulating each literal square.
* [Two-anchor Hadamard witness banks](https://github.com/eliottcassidy2000/math/commit/bcf612f52c16f845025853eb0e566027f260495a): the four-coordinate height vectors retain all two-bit scenarios simultaneously rather than optimizing a separate embedding per bit.
* [Four-page tetrahedral and octahedral balls](https://github.com/eliottcassidy2000/math/commit/85c41ed6f970f3e46fca708990d0b9e87aba9fc1): replacing a projected interface by its actual triangulated physical neighbor structure is the shared move, not a transfer of the Erdős #151 conclusion.
* The current paper's covering/recovery distinction motivates certifying the exact projected boundary relation and separately the absence of spurious internal solutions; no large-cardinal result is used.
