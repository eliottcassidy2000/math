# No hexagons in the conditional Moore closest-coclique graph

Use the [reduction to opposite overlaps 268](https://github.com/eliottcassidy2000/math/blob/72a93cd141b425b145ac44931de32f0346700caf/research/hardy-moore-hexagon-excludes-238-type.md), the [minimum mass and weighted bound](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md), and the [bipartition](https://github.com/eliottcassidy2000/math/blob/51a8530654f7b69e5f2c621207a3d738a07280bc/research/lagrange-moore-closest-coclique-graph-bipartite-mod15.md). Assume a six-cycle of closest 400-point cocliques in a hypothetical degree-57 Moore graph. Its indicator Gram matrix has entries 400,343,295,268 at cyclic distances 0,1,2,3.

## Every membership is an interval

Under rotations, reflection and complementation the noninterval subsets of Z/6 have the following four representatives: size two at either distance two or distance three, a size-three adjacent pair plus a separated point, and the alternating triple. For each representative the table gives an integral zero-sum combination of the six coclique indicators having absolute coefficient two on that membership and squared norm below 196. Rotations and reflections preserve the Gram matrix; complementing flips the tested coordinate because the coefficient vector has sum zero.

| Membership indices | Combination in order 0,...,5 | Squared norm |
|---|---|---:|
| {0,2} | (1,-1,1,0,-1,0) | 174 |
| {0,3} | (1,-1,0,1,-1,0) | 120 |
| {0,1,3} | (-1,0,1,-1,0,1) | 120 |
| {0,2,4} | (-1,1,0,0,-1,1) | 186 |

The weighted -8 eigenvector bound forces positive mass at least 98 if a coefficient of absolute value two occurs (these combinations have no possible larger magnitude). Integrality gives squared norm at least twice the positive mass. Thus every membership is a circular interval, including the empty and full cases.

## Opposite triple groups must be too small for their edges

Opposite switch edges have inner product 268−295−295+268=−54. Under the interval rule the coordinates common to their supports are precisely the two complementary consecutive triple groups, and each contributes −1. Thus each complementary triple pair has total size 54.

At position j the 295 law and its shared-line proof give eight vertices belonging only to the middle coclique of the consecutive three, and one vertex belonging to its two neighbors but not the middle. The interval rule promotes these to eight exact singletons at j and one vertex missing only j. That last vertex sees all eight singletons: it needs eight neighbors in coclique j, and no other group in coclique j is disjoint from its membership. Any vertex in an exact triple not containing j is nonadjacent to this star center by a shared coclique and hence has at most one neighbor among its singletons.

Now take a vertex p in one exact consecutive triple, and label the complementary path a,b,c. Let s_a,s_b,s_c be its singleton neighbor counts, each at most one. The only other possible nonempty memberships of neighbors are the two adjacent pairs in the path and its full triple. Call their counts u,v,t, respectively. By Hoffman equality at a,b,c,
```
s_a+u+t=8,   s_b+u+v+t=8,   s_c+v+t=8.
```
So t=8−s_a−s_c+s_b≥6. Every vertex of either triple group needs at least six neighbors in the other. Neither group is empty; the larger has size at least 27, the smaller at most 27. The larger therefore uses at least 27·binom(6,2)=405 distinct pairs of neighbors in the smaller, which only contains binom(27,2)=351 pairs. Reuse is forbidden by girth.

This excludes the final hexagon type. Together with bipartiteness and the square exclusion, the closest-coclique graph has girth at least eight if it contains a cycle. This is a restriction on the graph of maximum cocliques, not a proof about the existence of the ambient Moore graph.
