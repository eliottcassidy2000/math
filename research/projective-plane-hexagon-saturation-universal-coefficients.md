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

## Independent finite check

Enumerate normalized nonzero triples in F_p^3 as points and dual line normals. Use vanishing dot product for incidence, and for every noncollinear triple set the six bits of its three two-flag paths. Modular row elimination gave:

| p | Flags | Hexagons | rank mod 2 | rank mod 3 | rank mod 5 | rank mod 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 21 | 28 | 8 | 20 | 21 | 21 |
| 3 | 52 | 234 | 27 | 51 | 52 | 52 |
| 5 | 186 | 3875 | 125 | 185 | 186 | 186 |

