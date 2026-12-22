# Exact adaptive Gram-entry budget: orthogonal-color adversary, theta mass probes
2026-12-22. Independent finite real Gram reconstruction theorem.

## Theorem
Let m unit vectors in R^d be unknown, where 1<=d<=m; promise rank at most d. A query reads exactly one named off-diagonal Gram entry. The worst-case exact deterministic adaptive query complexity for the entire Gram matrix is
`dm-d(d+1)/2`.
For d>=2 the fixed (nonadaptive) panel must read every one of the binom(m,2) entries; for d=1 a spanning tree suffices and is necessary by connectivity. When d=2 the adaptive answer is 2m-3 (m>=2), including collinear degeneracies. This is a physical entry-query theorem, not a lower bound on arbitrary linear measurements.

**Upper bound.** Process vectors in order, maintaining an independent set of already processed vectors, with its Gram matrix known. Query the next vector against every current basis vector. The known inverse basis Gram gives its projection and residual norm from its known unit norm. If residual is nonzero, adjoin it; otherwise it lies in the span, so all cross-entries to earlier vectors are computable. If the final independent subset has k<=d members, the kth member cost k-1 and the remaining m-k vectors cost at most k. Thus total <=km-k(k+1)/2<=dm-d(d+1)/2.

**Lower bound.** Restrict inputs to signed coordinate axes +/-e_1,...,+/-e_d. Maintain a zero-query graph Z; all positive answers are +1. The adversary answers 0 whenever adding that comparison to Z still admits a proper coloring with at most d colors; otherwise answers +1. Every proper d-coloring of the current Z is consistent with *all* previous positive answers when all signs are +: a positive answer is forced equality of the colors in every coloring at that time and remains so after more zero constraints. Thus if the reconstruction finishes, Z must have a unique partition into color classes (up to permutation) among all proper colorings with <=d colors. Distinct partitions give distinct Gram matrices even with all signs positive.

The unique partition uses all d colors: if fewer and m>=d, split any nonsingleton independent color class using a new color. Write sizes n_1,...,n_d. For each pair of classes, the bipartite subgraph induced by their union must be connected. If disconnected, swap the two colors on just one component. This is proper and changes the partition, apart from the whole-swap case (excluded by taking a proper component); a monochromatic isolated vertex can also move to the other class. Hence Z has at least sum_{i<j}(n_i+n_j-1)=(d-1)m-d(d-1)/2 edges.

Furthermore, inside each class, the graph of positive queries must be connected. Otherwise flip signs on one component of it. Zero answers are unchanged because they join orthogonal axes, and queried positives are unchanged, but an unread cross-component entry in that class changes from +1 to -1. This costs at least sum_i(n_i-1)=m-d positive queries. Adding gives the upper bound exactly. Repeated queries never help. The adversary is consistent with actual signed-axis input at every step. Lower bound does not assume a generic configuration.

For fixed query sets and d>=2, omit any pair {i,j}. Put all other vectors at e_1, put i at e_2, and choose j=e_2 or -e_2. Only the omitted entry changes. This proves every edge necessary. For d=1 inner products determine relative signs along a tree.

## Physical translation to scalar theta mass tomography
For a theta graph with m internally disjoint paths, each of length >=2, fix known positive edge weights. Let U_i be the unit complex path holonomy, D_i(z) the interior path determinant with variable independent diagonal mass, and w_i^* the product edge weight. The phase dependent part of the determinant of zI-L is
-2 sum_{i<j} w_i^*w_j^* Re(U_i conj(U_j)) prod_{r not in {i,j}}D_r(z),
with convention-dependent overall sign if the matrix is defined differently. Use the sign convention in the preceding [theta mass polynomial](https://github.com/eliottcassidy2000/math/commit/a9480d6fa4905ec7bd228675035662c5dbe3b040).
For any desired pair make exactly D_i=D_j=0 at one common z while keeping the other path determinants nonzero. Each interior tridiagonal path determinant is affine in an adjustable end diagonal, with nonzero slope for generic z and other diagonals; choose z above the relevant fixed eigenvalues if positive mass is required. These independent settings isolate the one cosine with known nonzero coefficient. Subtract the known phase-independent determinant contribution. For the physical protocol restricted to such pair-isolating readings, exactly 2m-3 adaptive queries vs binom(m,2) fixed is therefore sharp. An unrestricted mass probe can mix all pair entries; the lower bound does not apply to that more general oracle. Paths of length one excluded here. Relation to Littlewood's 3m-2 general-purpose baseline/single/pair finite-difference mass plan: the extra baseline and singles are unnecessary if individual determinant-zero tuning is available.

## Exact small replay
For each m=2,...,5, d=1,...,m enumerated all edge sets Z and all partitions into <=d independent classes. The minimum size of a uniquely colorable Z exactly attained the zero-edge bound. Results:
```json
[{"m":2,"d":1,"unique":1,"min":0,"target":0},{"m":2,"d":2,"unique":1,"min":1,"target":1},{"m":3,"d":1,"unique":1,"min":0,"target":0},{"m":3,"d":2,"unique":3,"min":2,"target":2},{"m":3,"d":3,"unique":1,"min":3,"target":3},{"m":4,"d":1,"unique":1,"min":0,"target":0},{"m":4,"d":2,"unique":19,"min":3,"target":3},{"m":4,"d":3,"unique":6,"min":5,"target":5},{"m":4,"d":4,"unique":1,"min":6,"target":6},{"m":5,"d":1,"unique":1,"min":0,"target":0},{"m":5,"d":2,"unique":195,"min":4,"target":4},{"m":5,"d":3,"unique":85,"min":7,"target":7},{"m":5,"d":4,"unique":10,"min":9,"target":9},{"m":5,"d":5,"unique":1,"min":10,"target":10}]
```

## Archive mechanisms
- [Hall simple spanning-tree sign chambers](https://github.com/eliottcassidy2000/math/commit/018eab20ab11745a26c14394e1038bc38b759e40): separate information needed for relative signs from magnitude transport; the positive comparison trees here play exactly that role.
- [Petersen priority chart two cubes](https://github.com/eliottcassidy2000/math/commit/08ffa7b858a900c26c33c265ba8c5a31ee9bc154): fixed reads must distinguish each individually vulnerable coordinate; adaptive selects a chart first.
- [March half-step perpendicular phase](https://github.com/eliottcassidy2000/math/commit/b36e67d199eaf02a89021bcf6e4c89b1757b4bf5): the four phases {+1,-1,+i,-i} are exactly the two signed orthogonal axes used as the adversary, not an approximate oscillation model.

No inference about any open conjecture follows without an independent reduction to this query model. In particular this theorem is about real Gram information with named queries, not arithmetic or cryptographic constructions.
