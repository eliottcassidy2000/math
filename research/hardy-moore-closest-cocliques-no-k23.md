# The closest-coclique graph has no K(2,3)

This is conditional on Moore-57 and the relevant 400-vertex maximum cocliques. Join two cocliques when their overlap has size 343. Use [Cauchy's 295-intersection theorem](https://github.com/eliottcassidy2000/math/blob/bc8cb094674ffbaeb7fbe3a7b32164da98f36efa/research/cauchy-moore-coclique-plane-intersections-295.md), including its proof that two different closest neighbors of the same coclique remove 57-point planes meeting in exactly one 8-point line, and that their added parts meet in exactly one vertex.

Let B,D have at least one common neighbor in this graph. Then S=B∩D has size 295, and T=B\D has size 105. For *each* common neighbor X, apply the theorem with center X and neighbors B,D: their common vertices inside X number 400−2·57+8=294, and their common vertices outside X number 1. Therefore:

- The plane P_X=B\X omits exactly one vertex s_X of S and 56 vertices of T.
- The retained set K_X=X∩T has size 49.

For distinct common neighbors X,Y, now apply the theorem with center B and neighbors X,Y: P_X∩P_Y is a line of size eight. Its S part has size [s_X=s_Y]. In the 105-set T, complementation gives the exact rule
```
|K_X ∩ K_Y| = 105 − 56 − 56 + 8 − [s_X=s_Y]
             = 1 − [s_X=s_Y].
```
Three common neighbors would give three 49-sets in T with pairwise overlap at most one, and hence union of size at least 147−3=144>105. Thus any pair of vertices has at most two common neighbors. In particular there is no K(2,3) even as a non-induced subgraph. A length-two path is in at most one four-cycle; if such a square exists, its two retained 49-sets on each of B\D and D\B are disjoint precisely when the two alternative middle vertices miss the same shared vertex of B∩D.

This uses actual line/vertex gluing, not just a 295-entry Gram matrix. It does not exclude all four-cycles or assert existence of a maximum coclique.
