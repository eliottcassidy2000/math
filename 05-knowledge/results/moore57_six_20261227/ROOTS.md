# When do the six projections determine the six internal matchings?

**PROVED.** Keep all slot names and the four branch colors. Take a cubic cover $D$ of $K_4$ without triangles or quadrilaterals. Its square $L$ joins distinct vertices at distance one or two. In the Moore problem $L$ is read directly from the exterior quadruples. Between each two branches mark exactly the slot pairs **missing** from that projection. On each connected component of $L$ the following alternatives are exhaustive.

* The six internal matchings are uniquely recoverable.
* There are exactly two labelled roots. The component is built by the construction below from a connected $k$-sheet cover of $K_4$. It has $5k$ slots per branch and admits a **five-sheet quotient with transport group $A_5$**. The two choices are isomorphic even by a color-preserving permutation.

In particular a connected 56-sheet system is unique. In a disconnected system the choices are independent, and every ambiguous component has at most 50 slots per branch. Indeed no component can have just one slot per branch and $55+1$ is impossible. The number of labelled roots is at most $2^{10}$, before checking any remaining exterior constraints. Even solvable transport is enough for uniqueness. The same is true for transport inside the [semilinear group of order 1,512](DIGITS.md), since 5 does not divide that order.

The general result of [Anna and Michał Adamaszek, Theorem 2.2 and Lemma 2.1](https://arxiv.org/pdf/0912.2291) gives uniqueness **up to isomorphism** for girth at least six, and equality on a connected component if a length-two path is shared. Here the prescribed colors and the specific cubic degrees permit a labelled classification. Girth five cannot occur here. On a five-cycle every two vertices would have different colors, since even two neighbors of a vertex have different colors.

## The construction giving ambiguity

Let $H$ be a connected $k$-sheet cover of $K_4$, with colors $0,1,2,3$ and arbitrary matchings. $H$ can have triangles. Use two kinds of vertices.

1. For each vertex $a$ of $H$ use two vertices $a_+,a_-$ in $S$, with the color of $a$.
2. For an edge $ab$ of $H$ use two vertices in $R$. One links $a_+$ to $b_-$ and one links $a_-$ to $b_+$. Join these two linking vertices to each other as mates. If $a,b$ have colors $i,j$, the two mates get the two remaining colors $p,q$. Give the link from $a_+$ to $b_-$ the color $p$ for which $(i,j,p,q)$ is even, and its mate the other. Reversing $a,b$ gives the same convention.

Each vertex sees all three other colors. Collapsing the two signs and the edge gadgets recovers $H$, and each gadget connects all four endpoints, so the graph is connected. Without the mate edges the graph is a subdivision of the bipartite double cover of $H$. A cycle with a single mate edge would require a shared endpoint or a route of at least four edges between mates. Shared endpoints are absent, and a four-edge route between mates would require an edge of the double cover between endpoints of the two opposite lifts of the same edge. There is none. A cycle with two or more mate edges uses at least six edges. This proves the girth condition.

Now interchange the two signs at every vertex of $S$, leaving $R$ fixed. The resulting root is different and has the same square. Among $S$ vertices the square records the bipartite double cover, among $R$ vertices it records mates and incidence at common endpoints, and between the two kinds it records both endpoints of both signs at each link. These three relations are invariant. There are $8k+12k=20k$ vertices.

## Why all exceptions have this form

Suppose $D'$ is another labelled root on the same connected component. Call the center and three neighbors of a vertex its star. Each star is a four-clique in $L$. If a four-clique contains a direct $D$ edge $uv$, it must be the star of $u$ or $v$. Indeed, every common square neighbor is adjacent in $D$ to at least one endpoint by girth six, and two vertices on opposite sides of that edge cannot be within distance two. Stars have distinct centers and distinct vertex sets.

Call a vertex retained if its $D$ star still occurs as a $D'$ star, possibly at a different center. For every $D$ edge $uv$ the number of retained endpoints equals $1+\mathbf1_{uv\in D'}$. This counts $D'$ stars containing the pair, two for adjacency and one for distance two. Thus the set $S$ of unretained centers is independent. The retained vertices $R$ induce exactly the common edges of $D,D'$. This is a matching by the shared-path lemma. For completeness, a shared path $u,v,w$ recovers the closed neighborhood of $u$ as
$$
 ((L[u]\cap L[v])\setminus L[w])\cup\{u,v\},
$$
where brackets denote closed neighborhoods. This follows from girth six, and propagates along shared edges by using the newly recovered neighbors. In a cubic graph it recovers the whole connected root.

Every retained vertex $u$ has a mate. Otherwise its three incident edges are lost. Its star cannot become a $D'$ star at $u$, and centering at a different member would retain their edge. For mates $u,v$ the two common stars must be centered at $u,v$ in some order, necessarily exchanged since the other original edges were lost. Thus each retained vertex has two $S$ neighbors, and in $D'$ it takes the two $S$ neighbors of its mate. In particular $3|S|=2|R|$.

Regard a retained vertex $u$ as an edge between its two $S$ neighbors in a graph $J$ on $S$. This is a simple cubic graph by girth. Mates have disjoint endpoint sets and identical unordered endpoint colors. At $a\in S$ of color $i$, the three adjacent retained vertices have all three other colors $p$, and their mates also have all three other colors $q$ by the $D'$ condition. So $p\mapsto q$ is a derangement of three letters. The remaining color $j$ at the other endpoint of each $J$ edge runs over all three choices. In particular $J$ is itself a cover of $K_4$.

Give $a$ the sign of the permutation $(i,j,p,q)$. This is independent of the chosen edge because the three choices are cyclic. Along an edge of $J$ the sign reverses, by exchanging $i,j$.

The mate permutation on edges of $J$ preserves incidence. Indeed, for nonmates in $R$ incidence is exactly adjacency in $L$, and the change of root applies the mate permutation to those incidences. The images of the three edges at $a$ must meet at a single vertex of color $i$. They meet pairwise and their three color pairs have only $i$ in common, so no triangle can account for them. Thus taking mates induces an involution of $J$ on its vertices, preserving colors and reversing the sign by exchanging $p,q$. It is free. Its quotient is a connected cover $H$ of $K_4$. Connectivity follows also by mapping the original component to its vertices and edges. The graph $J$ is its bipartite double cover and the original component is exactly the construction above. This gives the factor five.

## Why a third root is impossible

Count the common **open** square neighbors at each square edge. Every direct edge gives exactly four by girth. Call the number of incident edges with count four the score of a vertex. In the 20-vertex construction from $H=K_4$, the remaining pairs have the following counts, directly enumerated in [the checker](check_roots.py).

| Distance-two types | Ordered pairs | Common count |
|---|---:|---:|
| $S,S$ | 24 | 2 |
| $R,R$ | 48 | 3 |
| $S,R$ and $R,S$ | 48 | 4 |

Every constructed component covers this 20-vertex graph by forgetting the sheet in $H$. The map is injective on each closed radius-two ball by girth six of the base and the local bijection. Thus the first two rows can never gain common neighbors in a lift. The cross pairs stay at four since they become direct in the other root. Hence the score is six on $S$ and five on $R$. This identifies $S$ from $L$ itself. Given one root and $S$, the other is forced by exchanging the centers of the retained stars.

With branch zero as reference, the three remaining matchings in the base generate $A_5$ by the short closure in [the output](check_roots.out). Any lifted closed transport maps onto this group by projecting the paths. Thus this factor five is forced by ambiguity, without assuming a partition of the 56 slots into equal fives.

## The explicit four-star chart

For [the simultaneous construction](SIX.md), the components already have eight slots in each branch. The three translation offsets generate the additive group of the field. In fact the checker reconstructs all 336 direct edges by the count-four rule alone. Thus retaining even just the six projected pair sets leaves no alternative internal matchings. Retaining those sets still allows different exterior tuples or regroupings.

Run `python3 -B check_roots.py`. Besides the base and the 56-sheet chart, this checks connected cyclic examples through five quotient sheets and at ten. It starts with every possible star at one fixed vertex and propagates across direct edges. The examples certify ambiguity of square roots, with no assertion that their complements admit exterior rows.
