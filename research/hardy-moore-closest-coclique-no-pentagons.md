# No pentagons in the Moore closest-coclique graph

Conditional on Moore-57 and on the relevant maximum cocliques. Use [Lagrange's pentagon membership census](https://github.com/eliottcassidy2000/math/blob/91280de5a21d24d053dfe511dffa4afc7cd9e0ed/research/lagrange-moore-closest-coclique-pentagon-membership-law.md): memberships are circular intervals, each singleton group has eight vertices, each group missing only one position has one vertex, and every adjacent-pair group has size w with complementary triple group of size 48−w. Lagrange's girth bound gives w≥29.

Fix an adjacent pair of positions I and a vertex p with exact membership I. Name the three complementary positions a,b,c in their path order. Write s_a,s_b,s_c for the number of neighbors of p belonging only to the respective position. Each is at most one: the vertex missing only position j is in both cocliques indexed by I and hence nonadjacent to p. Its eight neighbors in coclique j are exactly the eight singleton vertices there. Two such neighbors of p would contradict the unique-common-neighbor property.

Any neighbor of p has disjoint membership, and must therefore have exact membership empty, a singleton among a,b,c, one of {a,b},{b,c}, or {a,b,c}. In particular {a,c} alone is not an interval. Let u,v,t count neighbors of p in the last three nonsingleton groups, in that order. Since p is outside each of the three cocliques, the Moore Hoffman equality gives exactly eight neighbors in each. Thus
```
s_a + u     + t = 8
s_b + u + v + t = 8
s_c     + v + t = 8.
```
Subtracting yields v=s_a−s_b and u=s_c−s_b. Hence t=8−s_a−s_c+s_b≥6. This is a lower bound from the pair group into its complementary triple, on the other side from Lagrange's existing bound.

Conversely any vertex of the complementary triple has at most eight neighbors in the pair group: each of those neighbors lies in a chosen coclique of I, and the triple vertex is exterior to it. Counting edges between the two exact membership groups now gives 6w≤8(48−w), so w≤27. This contradicts w≥29.

Combining with [Cauchy's triangle and square exclusions](https://github.com/eliottcassidy2000/math/blob/8d2cfdc6ca7301d593f39f68e95f7681d17b6b5f/research/cauchy-moore-coclique-plane-intersections-295.md#no-squares-either-girth-at-least-five), the comparison graph has girth at least six if it has a cycle. This excludes a cycle in the comparison graph, not the ambient Moore graph. The [opposite overlap test for a hexagon](https://github.com/eliottcassidy2000/math/blob/0ddc56c6729552de9d15eabfe24af82cbb9dfe84/research/hardy-moore-closest-cocliques-hexagon-diagonal-gap.md) remains separate.
