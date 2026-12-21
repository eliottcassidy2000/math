# Involutions in Moore-57: the fixed spread is impossible

Conditional on a degree-57 diameter-two Moore graph G. For any nontrivial involution σ let F be its fixed vertices and let U be the vertices adjacent to their σ-partners. The following matching observation sharpens [the projective 3-space fixed-spread test](https://github.com/eliottcassidy2000/math/blob/5114e58e5ccc19c8a2a2932b64e0a2d288bdc174/research/euler-moore-pg3-involution-fixed-spread.md).

**Adjacent partners induce a matching.** If vertices in two distinct σ-pairs in U were adjacent, that edge and its image, together with the two partner edges, would form a square. Also, a nonfixed vertex not in U has exactly one fixed neighbor: its unique common neighbor with its partner is fixed. Conversely, a vertex in U has no fixed neighbor, by triangle-freeness.

If U is nonempty, fix u in U. It has exactly one neighbor in U. For each v in F, the unique common neighbor of u and v is a nonfixed vertex outside U. These common neighbors are distinct for distinct v, since each has exactly one fixed neighbor. Conversely every neighbor of u outside U is one of these common neighbors, as u has no fixed neighbor. Therefore
    57=1+|F|.
So whenever there is an adjacent partner pair, the number of fixed vertices is **56**.

## The general fixed-set profile

If U is empty then every nonfixed vertex has one fixed neighbor. With f=|F| and e=e(G[F]), edge counting gives 3250=58f−2e, in particular f>1. The induced fixed graph is connected of diameter at most two because the unique common neighbor of two nonadjacent fixed vertices is fixed. Such a graph, without triangles or squares, is regular or a star. One short proof: its adjacency T satisfies T²+T=J+diag(degrees)−I. Commuting with T shows any two nonadjacent vertices have equal degrees. If degree classes differ, they are complete to one another, so triangles and squares force a star.

For a regular fixed graph of degree d we have f=d²+1 and 3250=(58−d)(d²+1). The resulting cubic factors as (d−57)(d−8)(d+7)=0. The identity d=57 is inadmissible for a nontrivial involution, and d=8 would give 65 fixed vertices, impossible on the even vertex set. For a star, e=f−1 gives f=58. With U empty, tr(Aσ)=0; on the constants and the two ambient eigenvalues 7, −8 the contributions give 0=57+7t_+−8t_−, with t_++t_−=57. The resulting t_+=399/15 is not integral. Thus U cannot be empty.

Consequently any involution would have exactly 56 fixed vertices. Their induced graph must be a star because 55 is not a square. The crossing count is 57·56−2·55=3082, leaving 112 vertices in U (56 adjacent partner pairs). The argument does not rule out that star profile in the ambient graph.

## Consequence for projective 3-space

A coclique-stabilizing involution in the conditional projective 3-space extreme would fix 172, 82 or 50 vertices, as in the linked fixed-spread calculation. None is 56. Thus the stabilizer of that coclique is of **odd order**. In particular the nonsplit involution with a fixed Hoffman–Singleton spread does not survive either. This is a symmetry restriction, not a proof that the equality extreme or the Moore graph cannot exist.
