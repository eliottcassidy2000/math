# Hexagon readings on every finite projective plane

The [Heawood cut/constant computation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) extends to every finite projective plane, including non-Desarguesian planes. In fact the extension works in every abelian coefficient group.

Let the plane have order q ≥ 2, v = q²+q+1 points and v lines. Its incidence graph has e = v(q+1) flags. Write M for the unsigned hexagon-by-flag matrix. If A is any abelian group, write A[d] for the elements killed by d. Then every x in ker(M : A^e → A^hex) has the form
```
x(P,L) = z + u(P) + h(L),
z in A[3], u(P), h(L) in A[2].
```
The only redundancy is adding the same element of A[2] to all point and line labels. Thus the integer row lattice has full rank and the Smith entries are e−2v+1 copies of 1, 2v−2 copies of 2, and one 6. In particular the result does not depend on coordinates, field multiplication, or plane isomorphism type.

## Proof

1. Put w(P,Q) = x(P,PQ)+x(Q,PQ). Hexagon readings are the sums w(P,Q)+w(Q,R)+w(R,P) on the noncollinear triples.
2. For distinct a,b put f(i)=w(a,i)−w(b,i) on the other points. Connect i,j if both aij and bij are noncollinear. Then f(i)+f(j)=0 on adjacency. The graph is connected: every point of ab other than a,b is joined to every point off ab. It also has a triangle: fix c on ab other than a,b and i off ab, and choose j outside ab∪ai∪bi. There are (q−1)² choices. So 2f(i)=0 for every i. Therefore 2w is constant across pairs (first compare pairs sharing an endpoint, then chain); its constant is killed by 3 by doubling any triangle equation. In particular 6w=0.
3. Split w into its 2- and 3-parts by w=3w−2w. The 3-part is constant, say k. In the 2-part, every collinear triangle equation follows by adding the three noncollinear equations joining its edges to one external point; the doubled edges disappear. The 2-part is therefore u(P)+u(Q): fix a base point, put its label zero, and read the edges from that point.
4. Subtract 2k+u(P) from each flag x(P,L). Every residual pair sum on every line is zero because 2·(2k)=k. A line has at least three points, so its residual flag values all agree and are killed by 2. Conversely any assignment in the display vanishes on all hexagons. Uniqueness follows by separating 2- and 3-torsion and using connectedness of the incidence graph. Taking A=Q gives full rank; taking A=Q/Z gives precisely the claimed elementary divisors.

## What additional readings repair it?

For any bank of extra walk sums (repeated edges counted), the half-cut contribution telescopes to the endpoint labels, and the constant phase contributes the walk length times z. Consequently the bank recovers integral saturation **iff** the endpoint graph on all 2v vertices is connected and at least one walk length is not divisible by 3. The conditions are separately necessary by testing A[2] and A[3], and jointly sufficient by coprimality. The exact minimum is 2v−1 readings, attained by a spanning tree of single edges. This is stronger than the spanning-tree rule: paths of length 3 alone can never repair, even with a connected endpoint graph. Closed curves of any lengths cannot see the binary part, but one octagon eliminates the ternary phase. Such an octagon comes from joining four points with no three collinear in cyclic order.

The type of reading matters: changing cycle length can remove the constant phase while leaving all cut phases perfectly hidden. This is an exact scope limit for using cycle-perimeter tests as proxies for the fixed-prime sign problem. It does not imply Hardy–Littlewood cancellation.

## Sharp fault budgets using only two- and three-edge path sums

Assume the hexagon data are trusted, and permit arbitrary errors only in the extra readings. For each nonzero difference of fractional assignments, the nonzero responses lie on the union of two sets: the corresponding cut of the endpoint graph and, if its 3-phase is nonzero, the measurements of length not divisible by 3. The two contributions cannot cancel since their orders are coprime. Thus the exact distance is the minimum of endpoint edge-connectivity and the number of lengths not divisible by 3. An unflagged error requires distance three, and an erasure requires distance two.

A pair on the same shore always has a two-edge path (via its unique joining line or intersection point). The point–line **nonincidence** graph is q²-regular on equal shores, hence has a perfect matching by the degree count in Hall's condition. Every such matched pair has a three-edge path: go through a point of the matched line and its joining line to the starting point. Number the matched pairs 1,…,v. Form an endpoint prism: one cycle on the points, the identically ordered cycle on the lines, plus the matching. It has 3v reads, of which 2v have length two. Each proper nonempty cut crosses at least three edges: splitting both rings already crosses at least four, splitting just one crosses at least two cycle edges and a matching edge, and separating the intact rings crosses the whole matching. Conversely, distance three requires every endpoint degree to be at least three, so 3v is optimal. For one erasure, go along the two opposite shore paths and use only the first and last matched rungs, a Hamilton cycle of the endpoint graph with 2v reads. Deleting one rung gives the noiseless tree with 2v−1 reads. The degree and connectivity lower bounds give equality in all three models without any singleton edge reads.

At q=2 the three optimal budgets are 13, 14 and 21. They agree with the known physical-edge budgets in that case but use a different measurement bank and do not require a Hamilton cycle in the incidence graph itself.

## Independent finite check

Enumerate normalized nonzero triples in F_p^3 as points and dual line normals. Use vanishing dot product for incidence, and for every noncollinear triple set the six bits of its three two-flag paths. Modular row elimination gave:

| p | Flags | Hexagons | rank mod 2 | rank mod 3 | rank mod 5 | rank mod 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 21 | 28 | 8 | 20 | 21 | 21 |
| 3 | 52 | 234 | 27 | 51 | 52 | 52 |
| 5 | 186 | 3875 | 125 | 185 | 186 | 186 |

