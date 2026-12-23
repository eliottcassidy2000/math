# Complete coordinate-face classification for tournament score polytopes

Circular pass 48/223. [Source 219](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound): revisited intro and facet-removal motivation. Independent exact facet geometry complementary to peer's [triangle-only score metric](https://github.com/eliottcassidy2000/math/commit/b42484de0283ca7cb05b84eb6915548204cc9611); not a general diameter bound.

Let P(d) be polytope of pair orientations x in [0,1]^E with given integral outdegree vector d. Integral by total unimodularity of the incidence matrix; vertices are actual tournaments. Put slack(S)=d(S)−C(|S|,2), the number of arcs leaving S in every realizing tournament. Sort d. Tight proper subsets are outgoing-free cuts. In any realization, strongly connected components form a total chain, and these cuts are exactly the terminal component unions. Thus component blocks are fixed by d, all between-block arcs fixed, and P(d) is product of its component score polytopes (subtract outgoing arcs to later blocks). For every component on s vertices, all nontrivial proper slacks are strictly positive in the split local score system.

Within a strong component, every arc lies on a directed cycle. Reversing that cycle shows each arc varies in the fiber, so the average of all realizations is strictly inside every coordinate interval in the affine score space. Hence dimension is C(s,2)−s+1. This proves general dimension sum Σ_components C(s−1,2).

**Theorem (strong block s≥4).** The coordinate face fixing the direction u→v is a FACET of its block score polytope iff there is NO subset S with u∈S, v∉S and slack(S)=1. At s=3 both directions define endpoint facets (dimension1).

Proof: fix u→v and delete that edge, subtracting one from d_u. For a subset S the residual orientation slack is exactly
```
slack_new(S)=slack(S)−1[u∈S and v∉S].
```
As original proper slacks are all ≥1, the only new tight proper subsets are precisely the indicated slack-one cuts. If there is none, every realizing residual orientation is strong (a nonstrong directed graph has a terminal proper union with no outgoing arcs). Its undirected host, complete graph minus one edge, is connected and every remaining arc lies in a directed cycle. Thus every remaining coordinate varies and affine dimension is E−1−(s−1)=dim(P)−1.

If such S exists, all other crossing arcs are forced toward S. In the residual face the two shores have at most the internal orientation dimensions C(|S|,2)−|S|+1 and C(s−|S|,2)−(s−|S|)+1. (Singleton term is0.) So codimension within P(d) is at least |S|(s−|S|)−1≥s−2≥2. Hence not a facet. This case keeps exactly the cut that would be hidden by simply deleting one coordinate.

This gives a simple score-only method to enumerate all coordinate facets: for each k compute δ_k=sum of k smallest local scores−C(k,2). Only k with δ_k=1 matter; at that k the dangerous sets are exactly the subsets attaining the minimum sum (including all ties). For each directed candidate u→v test whether one such set contains u but not v. Every polytope facet lies in some active coordinate inequality because the only inequalities are the box bounds after affine score equations. In dimensions≥2 distinct facet coordinate constraints may coincide only if their projected coordinate normals relate; our classification decides which directions define facets, without asserting a distinct-count in every degenerate score case.

For regular tournaments of odd s≥5, δ_k=k(s−k)/2≥2, so every coordinate direction is a facet. They are distinct: if two coordinate restrictions are identical on the score space, their normals are equal up to sign and difference annihilates the cycle space; that would be a cut supported on at most two edges, impossible on K_s. Thus exactly 2E facets there, and dimension C(s−1,2). More broadly, on each strong block any subset of vertices with slack1 is an exact facet obstruction for each of its directed outgoing arcs, while other coordinate directions survive as facets. This makes the overlap of near-tight score chambers geometrically readable.

Archive:
- [adaptive-sparse-contact-zero-branch-cache-recovery.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-sparse-contact-zero-branch-cache-recovery.md)
- [comparison-field-shared-norm-rank-cover.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/comparison-field-shared-norm-rank-cover.md)
- [characteristic-power-mixed-fiber-allocation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/characteristic-power-mixed-fiber-allocation.md)
Cached zero-branch: recompute only newly tight cut constraints after fixing an arc, rather than discarding all earlier score information. Shared norm ranks: affine dimension of the residual block chart counts actual independent surviving directions. Last unseen pencil coefficient: one unit of slack is precisely the mark determining whether a face loses one or many dimensions. Peer exact triangle distance sees motion through the same polytope; this gives the static facet and face obstruction.
