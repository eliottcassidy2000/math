# The full mod-16 comparison certificate is a bipartite matching problem

In the [mod-16 named-cone ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md), subtract the flat term and divide by four. The signed answer is a vector-valued quadratic over Z/4 in the independent named comparison bits m_g. The earlier criterion leaves a vertex-cover problem; the key new point is that the remaining graph is automatically **bipartite at all layers together**, for an arbitrary packet of named even sources.

Fix one completed board m. A certificate is a set of coordinate signs and their actual values that fixes the answer for all completions of that partial board. Let
```
P(g) = binom(a,j) mod 2,                    g=(a,j)
S(g) = vector of sourced suffix sums mod 2
D(g) = -L_g + 2 Σ_h Q_gh m_h mod 4
F = {g : D(g) is nonzero}.
```
Draw an undirected edge for each nonzero vector Q_gh and delete F to get H. The exact minimum certificate size at m is
```
|F| + maximum matching size of H.
```
With unequal nonnegative query costs, replace the first term by the total cost on F, and the second by a bipartite minimum-weight vertex cover, equivalently the corresponding source–sink min cut. This is a certificate for a completed board, not an online strategy that already knows F.

## Proof

A certificate must include every g with D(g)≠0, because flipping only that unread bit at m changes the answer. It must also cover the interaction graph: if an edge has both endpoints unread, take their two-bit mixed difference, which is nonzero regardless of other choices. Conversely, after including F and covering the edges, the restricted polynomial is affine and every unread coefficient equals its derivative at m. These vanish, so the answer is constant.

The individual coefficient reduced mod 2 is exactly P(g)S(g); the quadratic corrections to the derivative are even. Thus every gate of type P=1, S≠0 is forced, on every assignment. On a surviving edge directed backward in layer order g→h, the coefficient factorization requires P(g)=1 and S(h)≠0, as well as a nonzero Lucas bridge. Since both endpoints survived, this gives P(g)=1, S(g)=0 and P(h)=0, S(h)≠0. The sender and receiver classes are disjoint, and every surviving edge crosses them. Now König's theorem identifies minimum vertex-cover size with maximum matching size; the weighted version follows by the standard min-cut construction. No restriction to two layers was used.

## Actual prime fixtures as frozen boards

The depth-three full-gap fixture from the source gives a minimum certificate of **four of six** signs on *each* of the boards starting 5717 and 7741; all four are forced at those assignments. The named-source distance-seven pair starting 941023 and 6037639 gives minimum certificates of **14 and 15 of 28**, respectively. For the first board there are 12 forced signs and two residual disjoint edges in a maximum matching: (3,0)—(4,1) and (1,0)—(4,2). For the second there are 14 forced signs and a residual matching of size one, witnessed by (3,0)—(4,1). This certifies the symbolic read at those actual board assignments; it does not assert that independently changing those signs continues to be prime-realizable.

A direct replay tested 160 parameter boards at depths 1–4, including vector-valued two-source reads and nonflat assignments, against the definition by enumerating subsets of coordinates and all assignments in each fiber. The general factorization plus bipartite duality proves the result beyond the replay sizes. At higher precision, cubic terms can survive; this particular reduction says nothing about whether that hypergraph of interactions stays tractable. No wall-height or Gilbreath proof follows.
