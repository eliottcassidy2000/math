# 009: Centered label-collision moments are exactly nowhere-zero flow counts

Scope: [000009-hash-based-ppss](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000009-hash-based-ppss) is a cryptographic directory, metadata only. The following independent probability/graph theorem uses generic equality indicators of independent finite labels. No hash construction, password procedure, or adversarial analysis is considered.

Let G=(V,E) be a finite undirected loopless graph, with one independent uniform label X_v in a finite abelian group A of order q at each vertex. For an edge e=uv let C_e=1[X_u=X_v]-1/q. Fix any orientation solely to write differences. Then
E prod_{e in E} C_e = q^(-|E|) * #{nowhere-zero A^*-valued flows on G},
where A^* is the character group and a flow assigns a nontrivial character to each edge with signed product trivial at each vertex.

Proof: the elementary finite Fourier identity is
1[x=0]-1/q = q^-1 sum_{chi nontrivial} chi(x).
Expand the edge product and average independent vertex labels. Orthogonality cancels exactly every term whose incident character product at some vertex is nontrivial. The remaining terms are precisely the stated flows. This proves the moment is always nonnegative, despite the signed centered variables. For q prime, identify the characters with F_q; q=3 gives exactly the number of orientations with divergence zero mod3. Hence the previous session's complete tournament modular boundary census is also the normalized high-order centered collision moment of a complete graph.

Consequences:
* Any graph containing a bridge has zero centered product moment, because the cut around the bridge would force its character to be trivial.
* For a simple cycle of length l, the moment is (q-1)/q^l, since choose the nonzero character once and propagate around the cycle.
* For q=2, every edge character must be the unique nontrivial one, so the moment is either 2^(-|E|) if every vertex has even degree, or zero otherwise.
* Equality indicators indexed by graph edges are mutually independent iff the graph is a forest: on a forest, for every edge subset F the all-equal event has probability q^(-|F|) by component counts, which identifies the independent Bernoulli joint law; if a cycle is present its centered moment is nonzero. In particular all proper edge subsets of a simple cycle are independent but the full cycle is not. Triangle and pentagon closure are the first nontrivial tests at their respective girths.

For a particular prescribed equality/inequality pattern, contract the edges required equal and count proper q-colorings of the remaining graph; if any inequality edge becomes a loop the count is zero. The joint probability is that chromatic count divided by q^|V| (one label freely per contracted vertex). Thus the full equality distribution and all its centered moments are exact dual graph-polynomial quantities, not just a second-moment approximation.

At q=3, K5 and K6 have zero-divergence orientation counts 24 and80 respectively (session [215](https://github.com/eliottcassidy2000/math/commit/e0888890b0da28b56030bcde1c22cc456220c8db)), so their full centered moments are 24/3^10 and80/3^15; K4 has zero count, even though its 3-cycle moments are nonzero. This is a concrete small-order odd/even seam in higher information.

Three roots: [Petersen missing torsion bit](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [four-flag cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rank-one-blind-four-flag-circuit-dual-cancellation.md), [cycle parity and weighted Smith cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-deletion-and-weighted-smith-cycles.md). Independent-label models do not establish independence of actual prime signs; this dictionary identifies exactly what the fair-label control does and does not retain. No cryptographic application is claimed.
