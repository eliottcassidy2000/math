# Conjectures.io overnight: clone splitting and light clique witnesses

Two constructive graph results inspired by the [Moore contact ledger](../moore_pentagon_residual_spectrum_20261128/README.md). They are not Lean submissions.

## Erdős 60 companion: an exact initial supersaturation band for arbitrary clone splits

The [catalog](https://conjectures.io/problems/erdos60-erdos-60) marks the universal square-root claim solved with documentation pending. [Howe–Huffman–Kohlmeyer–Kruer](https://hexagonmath.org/pdf/2611.00751v1) give a counterexample sequence using a two-clone polarity split, extending a construction in earlier work associated with [He–Ma–Yang](https://arxiv.org/abs/1912.00986). We study an exact, restricted problem: how far can *any* split into $k$ clones go before it necessarily creates a four-cycle, and how many are necessary for the first few extra edges?

**Theorem.** Let a $C_4$-free simple graph contain a vertex $u$ with $q$ neighbors forming an independent set. Replace $u$ by $k\ge2$ clones, choose any simple graph $F$ on the clones, and for each old neighbor $x$ join it to a nonempty subset $S_x$ of clones. Make no changes elsewhere. Write $L=\binom{k}{2}$ and let $g$ be the increase in edge count. If $q\ge2L$, the minimal new four-cycle count for $0\le g\le2L+\lfloor k/2\rfloor$ is
$$
\max\{0,\ g-L-\lfloor k/2\rfloor\}.
$$
The lower bound holds without the hypothesis on $q$ or the stated range of $g$. Thus the largest $C_4$-free gain in this template is $L+\lfloor k/2\rfloor$, and one more edge needs and suffices for one four-cycle.

**Exact cycle ledger.** For clone pair $i,j$, let $a_{ij}$ be its codegree in $F$ and $b_{ij}=\#\{x:i,j\in S_x\}$. The result has
$$
C_4(F)+\sum_{i<j}\left[\binom{b_{ij}}2+a_{ij}b_{ij}\right]
$$
four-cycles, with $g=e(F)+\sum_x(|S_x|-1)$. A cycle with no internal clone edges must use at least two clones, since otherwise it would descend to a base four-cycle. Its clones are opposite, so exactly two old neighbors count its term $\binom b2$. A cycle with one internal edge would require two adjacent old neighbors, which are absent. A cycle with two internal edges uses an internal two-path and its endpoints' common old neighbor. Three internal edges are impossible, and four give a cycle of $F$. In fact, for an independent set of old centers each with independent neighborhood, the same ledger holds simultaneously and the split contributions add. No cycle can involve clones from different centers: to use two different split centers they must be opposite and occur in a projected four-cycle with two common old neighbors, impossible in the base.

**Lower bound.** Write $P$ for the number of clone pairs with $a_{ij}>0$. The sum in the ledger is at least $\sum b_{ij}-L+P$: apply $\binom b2+ab\ge b-\mathbf1_{a=0}$ to each pair. And $\sum b_{ij}=\sum_x\binom{|S_x|}2\ge\sum_x(|S_x|-1)$. It remains to show
$$
e(F)-P-C_4(F)\le\lfloor k/2\rfloor.
$$
Delete at most $C_4(F)$ internal edges to leave a $C_4$-free $F'$. Its number $P'$ of positive-codegree pairs satisfies $P'\le P$. In $F'$ every codegree is at most one, so $P'=\sum_v\binom{d(v)}2$. Therefore
$$
e(F)-P-C_4(F)\le e(F')-P'=\frac12\sum_v d(v)(2-d(v))\le k/2,
$$
and the left side is integral. The resulting bound is sharp by choosing $F$ a maximum matching (no internal two-paths), assigning one distinct old neighbor to each clone pair, and then assigning each of the next $\ell$ old neighbors to a different previously used pair. Exactly $\ell$ four-cycles appear. For gains below the zero-cycle threshold, use only as many internal matching edges and first-use pairs as needed. Remaining old neighbors attach to single clones. This explains the factor $2L$ in the sufficient degree hypothesis.

In a characteristic-two orthogonal polarity graph of order $q$, the $q+1$ absolute vertices are pairwise nonadjacent and each has an independent neighborhood of size $q$ (their polar line meets the absolute line only at its own point). Consequently for $q\ge2L$ the construction on $q^2+q+k$ vertices gives $E_q+L+\lfloor k/2\rfloor+\ell$ edges and exactly $\ell$ four-cycles for $0\le\ell\le L$, where $E_q=q(q+1)^2/2$. This proves a lower bound on the unrestricted extremal number at the new order, not an upper bound; it does not identify the true first supersaturation point there. For a fixed budget of added vertices, concentrating them on one center maximizes the zero-cycle gain among independent-center splits when the degree condition holds: $\binom{a+b-1}2-\binom a2-\binom b2=(a-1)(b-1)$ dominates the possible loss of one from the floors.

## Erdős 151: a triangle-free witness using one low-incidence vertex per maximal clique

The [catalog target](https://conjectures.io/problems/erdos151-erdos-151) is $\tau(G)\le n-H(n)$, where $\tau$ is the minimum hitting set for maximal cliques of size at least two and $H(n)$ is the minimum independence number of a triangle-free graph on $n$ vertices. Existing reductions include [the edge-Folkman approach](https://github.com/1337isnot1337/solved-conjectures/issues/228) for the $K_4$-free case. We give a structural sufficient condition that does not need a bound on the sizes of the cliques.

**Theorem.** If every maximal clique of size at least two has a vertex lying in at most two such maximal cliques, then the target inequality holds. In fact there is a triangle-free spanning subgraph whose edges hit the maximal cliques in the sense that every maximal clique contains at least one of its edges.

Call a vertex *light* when its incidence count is at most two. For each maximal clique $Q$ with at least two light vertices, choose an edge between two of them. If there is only one light vertex $x$ in $Q$, choose its partner $y$ outside the other maximal clique containing $x$, if such a clique exists. It is always possible because the two maximal cliques are distinct and neither contains the other. If $x$ has no other clique, choose any different partner from $Q$.

If the spanning graph of chosen edges contained a triangle, its three edges would come from three distinct chosen cliques, because each clique chooses only one edge. At least two triangle vertices $x,y$ are light. Let $Q$ be the clique choosing $xy$. In $G$ the triangle extends to a maximal clique. This maximal clique must be $Q$: it contains both $x,y$, whose respective two available incident cliques are their two distinct selection cliques, with $Q$ the only common one. If the third vertex $z$ were light, it would now be in $Q$ and both other selection cliques, impossible. If $z$ is not light, edge $xz$ had to be chosen by a clique whose only light vertex is $x$, but then its partner was required to be outside $Q$, again impossible. So the chosen spanning graph is triangle-free. The complement of an independent set of size $H(n)$ in it hits every maximal clique of $G$.

**Safe peeling extension.** In the incidence family one may first repeatedly remove any clique with a private vertex and with at most two vertices shared with the remaining family. Before removing it, choose an edge from that private vertex to another vertex of the clique. In the final family, count only the incidences of its remaining cliques. If each has a light vertex in this reduced count, the same construction works. A triangle made only of final-family edges extends to some original maximal clique, which cannot have been removed: it would have had three vertices still present in the final clique family when removed. Thus the final-family proof applies. A triangle using recorded peel edges cannot exist either: its earliest chosen peel edge has a private endpoint that cannot belong to any of the later cliques of that triangle. The shared-vertex guard is important; merely having a private vertex does not show that all triangles in the residual pair-shadow are contained in residual cliques.

This forces an explicit obstruction in any potential counterexample: after safe peeling, at least one residual maximal clique consists solely of vertices of incidence at least three. It supplies a checkable witness on the other side without enumerating independent sets or using computed Ramsey numbers. The condition is sufficient, not necessary.

## Replay

Run the standalone Node script. It checks the clone ledger in 22,398 split-star cases and reproduces the entire initial sharp band in the polarity graphs for $(q,k)=(8,3),(16,4)$. Separately it enumerates all labeled simple graphs through six vertices; all 32,293 of 32,768 order-six graphs accepted by the structural witness test pass direct triangle and maximal-clique coverage checks. The remaining graphs are not counterexamples; the witness theorem simply does not apply to them.

