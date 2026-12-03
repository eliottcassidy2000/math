# The triple filter, odd path sets and a connectivity test for each node

## Which equivalence is proved

For a positive integral Pythagorean triple with odd leg $t$ and $c-b=1$, the identity $t^2=(c-b)(c+b)$ gives $b=(t^2-1)/2$ and $c=(t^2+1)/2$. Every odd $t\ge3$ gives a primitive triple of this form. The correspondence with diameter-two Moore graphs uses the spectral parameter $t^2=4d-3$, so $d=(t^2+3)/4$. The first six triples, starting at $t=3$, and the next candidate are as follows.

| Position | Triple | Degree | Diameter-two graph |
|---:|---|---:|---|
| 1 | $(3,4,5)$ | 3 | Petersen |
| 2 | $(5,12,13)$ | 7 | Hoffman–Singleton |
| 3 | $(7,24,25)$ | 13 | Impossible |
| 4 | $(9,40,41)$ | 21 | Impossible |
| 5 | $(11,60,61)$ | 31 | Impossible |
| 6 | $(13,84,85)$ | 43 | Impossible |
| 7 | $(15,112,113)$ | 57 | Open |

**CITED / PROVED implication.** For $d>2$ the Moore eigenvalue multiplicities force $t\mid15$. In particular $t=15$ passes the same arithmetic filter as 3 and 5. On this ray, “no triple beyond $(5,12,13)$ corresponds to a Moore graph” **is equivalent to nonexistence of a degree-57 Moore graph**. The seventh listed triple is the sixth application of Berggren's $A$. The degree-two pentagon is exceptional because $\sqrt{4d-3}=\sqrt5$. [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) · [Repository derivation and indexing](../berggren_sixth_moore_deletions_20261202/README.md)

**OPEN.** Chan–Pak Conjecture 6.2 says that every positive odd integer other than 7 and 21 occurs as the number $H(T)$ of directed Hamilton paths of some finite tournament, and that 7 and 21 never occur. The two exclusions are proved. To equate this with Moore nonexistence one would have to show both that a degree-57 graph forces an additional *all-tournaments* gap and that any additional gap forces a degree-57 graph. A finite set of graph-compatible paths in one tournament provides neither implication. For example $t^2-t+1$ gives 7 and 21 at the two known rows and 211 at $t=15$. A tournament already realizes 211. The different marked construction giving 377,001 also has an ordinary realization. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) · [THM-1370, all-order exclusions](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Prior marked Moore inverse and explicit ordinary witnesses](../moore_chanpak_inverse_20261129/README.md)

## A 15-site class in which both forbidden integers appear as filtered counts

Use the [squeezed decoder](../moore_diagonal_tiling_atlas_20261203/README.md). For a Hamiltonian word $p=(p_0,\ldots,p_n)$ put an edge $ij$ in $G_p$, $i<j$, precisely when $p_{j+1}\to p_i$. Define $h_G(T)=|\{p:G_p\cong G\}|$. This statistic is invariant under relabelling of $T$. If considering the proposition that an involution on a finite set of odd size must have a fixed point, it applies to each stable set of odd cardinality separately. The fact that the full Hamilton-path set has odd size by Rédei does not prescribe cardinalities of these graph filters. The [reflection test](../moore_diagonal_tiling_atlas_20261203/README.md) in fact forces even cardinality on the Moore filter within a self-converse class, since no compatible board is fixed by order reversal. The remaining unfiltered paths can supply the odd parity.

**PROVED.** Given tournaments $T,U$, form $T\oplus U$ with all interblock arcs pointing from $T$ to $U$. Every spanning path is uniquely $p q$ with $p$ a spanning path of $T$ and $q$ one of $U$. Its squeezed graph has the form
$$
                     G_{p q}=G_p\ \sqcup\ K_1\ \sqcup\ G_q .
$$
The graph site at the junction is isolated: every potential edge touching it or crossing from left to right would need a reversed interblock arc. This also shows that a connected graph on at least two sites can occur only in a strongly connected tournament node, since a cut with all arcs in one direction would produce this isolated site.

**FINITE-EXACT witness.** Label sites from zero and write each row of the tournament as a bit mask, with bit $j$ recording an arc from that site to $j$. The following 11-site tournament $T$ has exactly 43,283 Hamilton paths; exactly seven decode to Petersen $P$.

```text
1958 884 1784 1395 1569 960 1937 1306 532 1160 290
```

**A collision in the ordinary count and every labelled score.** A second tournament $T'$ on the same eleven sites has rows

```text
1468 1457 1898 1010 1412 1680 1587 1860 608 19 776
```

Both have the same labelled outdegrees $(7,6,7,7,4,4,6,5,3,3,3)$, 41 cyclic triples, vertex connectivity three and six minimum vertex cuts, each an in- or out-neighborhood. Both have **exactly 43,283 Hamilton paths**. The numbers of paths decoding to Petersen are **seven in $T$ and zero in $T'$**. The replay enumerates all paths in both tournaments and tests their decoded masks against all 30,240 labelled Petersen boards. Thus even the joint observation consisting of the score vector, ordinary height and these connectivity statistics cannot decide whether a tournament class contains a Petersen presentation. Reversing random directed triangles of $T$ preserved its labelled scores during the search; the two displayed matrices suffice to reproduce the conclusion without the search.

For the four-site tournament $U$ with rows $(6,12,8,1)$, the five paths decode once to an edge and an isolated site, three times to the three-site path $P_3$, and once to $K_3$. By the displayed product, the **single 15-site node** $T\oplus U$ has the following statistics:

| Filter on its 216,415 ordinary paths | Paths |
|---|---:|
| $G_p\cong P\sqcup K_1\sqcup P_3$ | 21 |
| $G_p\cong P\sqcup K_1\sqcup K_3$ | 7 |
| $G_p\cong P\sqcup K_1\sqcup (K_2\sqcup K_1)$ | 7 |

Petersen is connected on ten vertices, so the ten graph sites from the first block must supply it whole in each filter. All other components must come from the displayed four-site block and the junction. More generally attach $m$ such four-site blocks in order. The type consisting of $P$, $m$ junction isolates, $j$ copies of $P_3$ and $m-j$ copies of $K_3$ has exactly $7\binom mj3^j$ paths in a single node. This construction retains one Petersen component and explicitly identifies every extra component. For a single connected Petersen support, seven is attained in the original 11-site node, and the prior complete census has maximum twelve.

## Exact strong connectivity as an unmarked class constraint

**PROVED with a finite-exact Petersen case.** Every tournament arising by squeezing any order of a degree-$d$ diameter-two Moore graph has directed vertex connectivity exactly $d$ for $d=3,7,57$, conditional at 57. Its minimum indegree, minimum outdegree and directed arc connectivity also equal $d$. The constraint is measured on the unmarked class. It holds for every ordering, regardless of the number of compatible paths.

First compute the degree floor. For interior tournament site $k$, put $S=\{k,\ldots,n-1\}$ in the underlying $n$-vertex graph. Its outdegree is
$$
     d+|S|-|N(k-1)\cap S|-|N(k)\cap S|.
$$
The original forward order had $|S|$ outgoing arcs. Later neighbors of graph site $k$ reverse outgoing arcs, and earlier neighbors of site $k-1$ reverse incoming arcs. When $k-1,k$ are graph-adjacent their neighborhoods are disjoint. Otherwise they have one common neighbor but their union misses $k\in S$. In both cases the displayed expression is at least $d$. The last tournament site has outdegree $d$ exactly; reversing the graph order gives the same bound for indegrees, with equality at the first tournament site. Consequently removing $d$ sites can destroy strong connectivity.

For the lower bound at degrees seven and 57 we use a small separator lemma for the underlying graph. Removing $q\le d+1$ sites cannot leave a separation $L,R$ with $|L|,|R|\ge2$. Indeed every cross pair must have its unique common neighbor in the erased set. Each vertex of the smaller side therefore needs at least $\lceil |R|/(d-1)\rceil$ neighbors in that set. At degree seven $|R|\ge21$ and this lower bound is 4; at degree 57 it is 29. Three vertices on the smaller side would require at least $3\cdot4-3=9>8$ or $3\cdot29-3=84>58$ erased sites, since their neighborhoods have pairwise intersections of size at most one. With just two vertices on that side, each needs at least $d-1$ erased neighbors, requiring at least $2(d-1)-1>d+1$. This proves the lemma. [Stronger degree-57 separator threshold](../moore57_oriented_supergraphs_20261202/RECONSTRUCTION.md)

Suppose at most $d-1$ tournament sites are erased and the remainder has a nontrivial directed cut $A\to B$. Both shores have at least three sites: on one or two sites there is a source and a sink, which would need all $d$ original in- or out-neighbors to be erased. The surviving sequence of $A,B$ memberships along the original path order cannot contain a subsequence $B,B,A,A$. Four such sites $b_1<b_2<a_1<a_2$ require all four arcs from the $a$ sites back to the $b$ sites. In particular $b_2+1<a_1$, since consecutive sites point forward. The four underlying graph sites $b_1,b_2,a_1-1,a_2-1$ are distinct and would form a square.

Let $a$ be the penultimate $A$ position and $b$ the second $B$ position. The forbidden subsequence gives $a<b$. Choose a tournament position $p$: if $|B|\ge4$, set $p=a+1$; if $|B|=3$, set $p=b-1$. In the latter case $|A|\ge4$ by the total number of survivors. Match graph sites $i<p$ to tournament position $i$ and graph sites $j\ge p$ to position $j+1$. This is a bijection onto all tournament positions except $p$. Retain on the left only $A$ sites and on the right only $B$ sites. On each side at least two remain, by the choice of $p$. Apart from the erased positions, only the first $B$ and last $A$ can have the wrong membership, so at most $(d-1)+2=d+1$ graph sites were discarded. An edge between retained left and right graph sites would be a backwards tournament arc from $B$ to $A$. The two retained sets thus contradict the separator lemma.

For Petersen, the [replay](arithmetic_check.py) checks forward and backward reachability after each two-site deletion in all 30,240 distinct labelled boards, 1,663,200 checks in total. Strong connectivity after fewer deletions follows as well (a separating cut would survive extra deletions leaving sites in both shores). Finally the standard inequality vertex connectivity $\le$ arc connectivity $\le$ minimum semidegree gives the arc version. For the 3,251-site case this supplies a rejection test for an entire class before enumerating any candidate Hamiltonian paths. A class passing this necessary test still needs the actual Moore adjacency equations.

**The minimum cuts at degrees three and seven.** In Petersen, over all boards and all $4,989,600$ choices of a three-site deletion, exactly 113,988 disconnect strong reachability. In every case the erased set is precisely a site's whole out-neighborhood or in-neighborhood. For Hoffman–Singleton the underlying restricted separator threshold is 12. To see the lower bound, suppose $q\le11$ removed sites separate two sides of sizes $l,r\ge2$ with $l\le r$. Every vertex on the smaller side needs at least $a=\lceil r/6\rceil$ neighbors among the removed sites. By square-freeness, no pair of removed sites can serve as two neighbors of more than one such vertex. Hence $l{a\choose2}\le {11\choose2}$. Initially $r\ge20$ gives $a\ge4$, hence $l\le9$. Next $r\ge30$ gives $a\ge5$ and $l\le5$. Finally $r\ge34$ gives $a\ge6$ and $l\le3$. Three sites would need at least $18-3=15$ removed neighbors. For two adjacent sites their six exterior neighbors apiece are disjoint, and two nonadjacent sites need seven apiece with overlap at most one. This excludes both. Deleting the twelve exterior neighbors of an edge achieves equality. Applying the tournament cut argument through nine erasures shows that here too every minimum seven-site cut is an entire in- or out-neighborhood.

**Stronger degree-57 cut profile.** The proof mapping a directed cut back into the graph used the semidegree bound only to guarantee at least three vertices in each shore. Independently of semidegree, any cut with that property after $k$ tournament erasures gives the forbidden graph separation after at most $k+2$ graph erasures. The sharp underlying separator threshold is 112. Hence for any $k\le109$ tournament erasures, the remainder has a strong component containing **all but at most four** surviving sites. Indeed order its strong components and take the first cumulative prefix with at least three vertices. It has at most two predecessors' vertices and at most two vertices after it; otherwise there is a forbidden cut. For $k=57$, every vertex cut must therefore supply the entire original in-neighborhood of a site or the entire original out-neighborhood of a site. A shore of at most two has an internal source or sink, respectively, and the $57$ erased sites must supply all its requisite neighbors. [Sharp 112-site graph separator threshold](../moore57_oriented_supergraphs_20261202/RECONSTRUCTION.md)

Run `python3 -B arithmetic_check.py` in this directory for the arithmetic, filtered counts and Petersen deletion census.
