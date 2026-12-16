# One-way incidences are forced in the conditional Moore-57 projective seam

In the [114-site equality case](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md), **at least 7,546 unordered exterior pairs have exactly 41 shortest paths**, not 40 or 42. Among pairs sharing a Steiner neighbor, at most **74,431** have 42 shortest paths. This is a necessary condition under Moore-57 existence and the plane equality, not a construction.

## A polarity defect on each Steiner star

The 57 antiflags adjacent to a given Steiner vertex label a bijection pi from plane points to plane lines, with p not on pi(p). Form its 57-by-57 matrix M(p,q)=1 iff p lies on pi(q). Its diagonal is zero; its row and column sums are eight. Both MMᵀ and MᵀM equal 7I+J by the projective plane condition. In particular M commutes with its transpose.

Let H=M−Mᵀ, and let L count the directed incidences with no converse, i.e. the unordered pairs with exactly one incidence. Then
```
 L = 456 − trace(M²) = (1/2) sum H(p,q)².
```
It is even. We prove **L≥22** for every such marked bijection, not just on average.

Let U be the support of the rows of H, with m vertices. A nonzero row has t plus and t minus entries, 1≤t≤4, since M is balanced. Every such row contributes t to L. As HM=MH, every row of HM is supported in U. On the other hand it is the signed sum of 2t different rows of M, each of size eight, and any two rows of M meet just once. Thus at least
```
 16t − 2 binom(2t,2) = 18t − 4t²
```
positions have multiplicity one and cannot cancel. To see the bound, a position of multiplicity k≥2 contributes k at most 2 binom(k,2) to the non-singleton incidences. Consequently m is at least 14, 20, 18, 8 when a row of type t=1,2,3,4 is present.

Suppose L≤20. If no t=1 row is present, then m≤10; t=2 and t=3 require larger m, and all t=4 would require m≤5, too few to have eight neighbors. Therefore m≥14. A t=2 row is then impossible: m≥20 and the extra one arc makes L≥21. A t=3 row needs m≥18 and uses two extra arcs, so is possible only as a unique large row (at m=18,L=20). Otherwise all non-unit rows have t=4, each with three extra arcs, so there are at most two.

At every t=1 vertex, its predecessor and successor in the one-way incidence digraph have the same M row outside U, by HM=MH. Any transitive class of this equality has size at most two: if the common outside set has size one, three rows would require three disjoint seven-sets inside U. If it is empty, three rows would need three eight-sets meeting pairwise once, with union of size at least 21. Both exceed m≤20. This limits every directed segment through unit-degree vertices between large vertices: length at most three for different ends, and a returning segment must have length four. An odd returning segment joins all its vertices in one equality class, while an even one ties each parity chain separately. A large vertex can have at most one length-four return, since two would tie it to two distinct halfway vertices. A component with no large vertices must be a directed four-cycle.

If there is only one large vertex, its outgoing arcs cannot all return in a single segment. If there are exactly two large vertices, both have t=4 and m=14,L=20. Their incidence requires eight segments. With no length-two segment between them there could be at most four segments: one direct, one length-three, and two length-four returns. The length-three bound uses the fact that each such segment ties each large vertex to a distinct unit vertex. With a length-two segment, the large vertices are tied to each other, so there are no length-three segments or returns. The only possible segment lengths are one and two. There is at most one direct segment. Counting the 12 unit vertices, with unused components of size four, leaves eight length-two segments and one disjoint four-cycle. Balance forces four of those paths in each direction.

It remains to rule out two explicit skew configurations. If all vertices have t=1, H is a union of oriented four-cycles and has only ±2i as nonzero eigenvalues. In the two-large-vertex configuration it also has one pair ±4i: the eight paths give a skew bipartite block whose rectangular off-diagonal part has two opposite rows of length eight with entries ±1. In either case decompose the centered space into the rational invariant eigenspaces of H², with eigenvalues 0, −4, and possibly −16. On these spaces M has eigenvalue modulus sqrt(7) and imaginary parts respectively 0, ±1, ±2, since H=M−Mᵀ and M is normal. Its real parts are therefore respectively ±sqrt(7), ±sqrt(6), ±sqrt(3). Each restricted trace is rational and a sum of these real parts, hence zero. The trace of M would be eight, from the constant vector, contradicting its zero diagonal. As L is even, L≥22.

## Back to shortest paths

On a single Steiner star, an unordered pair of distinct antiflags has 40 plus the number of crossed point-line incidences as its number of length-three walks in the exterior, by the [named third-power ledger](https://github.com/eliottcassidy2000/math/blob/9b590438d1debc8d7cf60f70f09cc0268ddd77e2/research/fermat-moore57-projective-seam-external-spectrum-and-short-cycles.md). These are shortest paths because the two vertices share their Steiner vertex outside the induced exterior, and cannot be adjacent or share an exterior neighbor. One-way incidences therefore give at least 22 such pairs with 41 paths per star. Mutual incidences give at most (456−22)/2=217 pairs with 42 paths. Two blocks share at most one Steiner vertex by the Moore girth. Multiply by 343 to obtain the two bounds.

This upgrades the aggregate variance target to a defect forced on each individual marked resolution, in the same spirit as the [two labeled contact matrices](https://github.com/eliottcassidy2000/math/blob/c8a1b3a94e953e260b35a001855eaec1e82f79a7/research/littlewood-moore57-projective-antiflag-local-cycle-and-signed-ledger.md). The exact minimum L for an anti-incidence bijection is not claimed.
