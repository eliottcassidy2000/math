# Cycle 78/223 — exact regularization distance in the tournament metagraph

The compatibility-and-upgrade question in [note 000011](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000011-bitcoin-upgrade/README.md) motivates this separate pure graph-theoretic upgrade problem. No financial or cryptographic action is involved.

Let T be a tournament of odd order n=2m+1, d its outdegrees, H={d>m}, L={d<m}. Put b(h)=d(h)-m on H, b(l)=m-d(l) on L and B=sum_H b=sum_L b. Let J be the cardinality of a largest capacitated bipartite matching of the actual arcs h->l, with vertex capacities b and each edge capacity 1.

## Theorem
The minimum number of single-arc reversals needed to reach ANY regular tournament is precisely 2B-J. Equivalently
[
D(T)=\max_{X\subseteq H,Z\subseteq L} \left[\sum_{x\in X} b(x)+\sum_{z\in Z} b(z)-e_T(X,Z)\right].
]
This is also the distance from the isomorphism-class node to the set of regular nodes in the single-arc-reversal metagraph, since any quotient path lifts via relabeling.

Proof: a set of flipped arcs, oriented as originally in T, is a unit-capacity directed flow with divergence d(v)-m. Decompose it into B unit high-to-low paths plus directed cycles. At most J of these paths have length 1, because their arcs are a feasible matching in the original H-to-L graph. Every other path costs >=2 arcs; cycles cannot improve the lower bound.

Conversely reverse the J matching arcs first, lowering B by J while maintaining all high/low signs or bringing them to zero. In the remaining tournament, any high h and low l can be repaired in one step if h->l, or else in two steps along h->w->l: h's outdegree exceeds l's, and when l->h their appropriate neighborhoods have intersection at least d(h)-d(l)+1. Reversing a directed length-two path reduces h's degree by one, raises l's by one and leaves w unchanged. Repeat until B reaches zero. The total number of reversals is <=J+2(B-J); hence exactly the minimum by the lower bound. This is a constructive physical-arc certificate. Unlike the earlier monotone repair result, shortest-path monotonicity of cyclic-triangle count is not claimed here.

For the second formula, write the ordinary source-H-L-sink capacitor max-flow minimum cut with source-side X subset H and Y subset L. Its capacity is B-b(X)+e(X,L\Y)+b(Y). Set Z=L\Y and subtract this minimum from 2B.

## Sharp global bound AND equality geometry

For X,Z in the formula let W=V\(X∪Z), k=|W|. Expanding degree sums gives
[
b(X)+b(Z)-e(X,Z)=\frac{k(n-k)}2-e(Z,X)-e(W,X)-e(Z,W).
]
The right side is half a cut rectangle minus three actual backward arc counts. Therefore D(T)<=m(m+1)/2, with equality iff there is a contiguous interval of strong components of combined size m or m+1 in the ordered strong-component decomposition.

Indeed equality requires k=m or m+1 and all interblock arcs directed X->W->Z and X->Z. Conversely a balanced interval of strong components provides these three ordered pieces, and if X and Z are nonempty both have size <=m, so every x is high and every z low (all other blocks in the appropriate direction imply d(x)>=m+1,d(z)<=m-1). If X or Z empty, the nonempty outer piece may have size m+1, in which there can be at most one vertex of degree m: it is an internal sink for X, or source for Z. Move that vertex into W; the directed order is preserved and the middle size changes from m to m+1. Then X and Z are valid subsets of H,L. This proves the exact equality criterion.

For strong tournaments the largest distance is exactly m(m+1)/2-1. To prove the upper bound, any nontrivial triple of ordered blocks must have at least one of the displayed backward arcs if T is strong. If both X,Z empty the expression is zero, and the inequality also holds. To attain it reverse only the arc from first to last vertex of a transitive tournament. The result has a directed Hamiltonian cycle and is strong. For m>=2, degree excess B drops exactly one from m(m+1)/2; D>=B, proving sharpness. At n=3 the directed cycle is regular, also attaining 0.

## Independent check
Exhaustive comparison with all regular targets at n=5, every 1,024 board, yielded exact distance counts 24,240,520,240 for distances 0..3. For n=7, multi-source BFS on the entire labelled 21-dimensional arc hypercube starting from all 2,640 regular orientations yielded 2,640;55,440;339,360;731,360;664,608;265,104;38,640 at distances 0..6. Independently evaluated the signed cut formula on 8,192 sampled named boards; all agree. Sharp extrema are 3 and 6 at n5,n7.

## Historical and peer roots
- [March tiling-class perfect matching / self-flip profiles](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e): the old (1,1,1,5) and 64-board metagraph counts inspire replacing weighted adjacency by an exact physical matching metric.
- [March isomorphism-class graph formulas](https://github.com/eliottcassidy2000/math/commit/a0c47b22b86c8f79ad6cf8bd9d75e252809a3617): whole metagraph distance now has a closed optimization expression for the regular target stratum.
- [October dipole principle endpoint/cut obstruction](https://github.com/eliottcassidy2000/math/commit/9fd2f301b31d02df6338871d959bf87d4b97f0ee): the endpoint-divergence obstruction becomes an exact matching dual with three backward seams.
- [Earlier session 162 monotone two-arc replay](https://github.com/eliottcassidy2000/math/commit/50a5adcceebe71ed0fcbeda36e563e096fd2c321) gave 2B and exact weak-sink lengths; the new result determines every shortest repair. [Peer Ferrers score equality](https://github.com/eliottcassidy2000/math/commit/f77f9e6076d53b148786a4a3fbc5034377c5b36f) uses a different directed-list budget; this distance is to the regular stratum and depends on actual high-low arcs.

Finite theorem only, no claim to enumerate A000568 or resolve an open Erdős conjecture.
