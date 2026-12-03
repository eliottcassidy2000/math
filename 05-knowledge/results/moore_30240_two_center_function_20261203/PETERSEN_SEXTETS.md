# A six-graph quotient of the 30,240 labelled Petersen graphs

**CITED.** Cameron and Cioabă use the $S_5<S_6$ construction to cover each edge of $K_{10}$ twice by six Petersen graphs. **PROVED below.** Its orbit partitions the labelled Petersen adjacency matrices into 5,040 sets of six. Inside one set, binary addition produces 31 nonzero graphs, including ten 27-edge graphs with a $K_{3,3}$ description. A separate group-theoretic obstruction excludes a relabelling-equivariant quotient onto 56 symbols. [A Graph Partition Problem](https://arxiv.org/abs/1408.0371)

## Reconstruct the six graphs from any one member

The ten sites are the unordered splits of a six-element set $X$ into two triples. For each $x\in X$, identify a site with the pair of other letters on the side containing $x$. Make two sites adjacent when those pairs are disjoint. This gives a Petersen graph $P_x$, the disjointness graph on the pairs of five letters.

Overlaying any two distinct splits gives four intersection cells of sizes $1,1,2,2$. The two sites are adjacent in exactly the graphs indexed by the letters in the two singleton cells. Thus each of the 45 edges has a two-letter color. Each color $\{x,y\}$ occurs three times, as a matching on the six sites that separate $x$ and $y$. Indeed the other four letters can be split into two pairs $A,B$ in three ways. The associated edge joins $xA\mid yB$ to $xB\mid yA$. The nine colors at any site are precisely the nine pairs crossing its split.

Every permutation of the six letters acts on the sextet. Conversely a permutation of the ten sites preserving the sextet acts faithfully on its six graphs. An element in the kernel preserves every edge color and hence fixes each site, since its set of nine incident colors recovers the split. Therefore the stabilizer is exactly $S_6$. Its $S_{10}$-orbit has $10!/6!=5{,}040$ sextets. This orbit covers every labelled Petersen graph by transitivity. The number of incidences is $6\cdot5{,}040=30{,}240=10!/5!$, so each matrix occurs exactly once. This uniqueness is within the relabelling orbit of the displayed split construction.

There is a direct inverse. In a supplied Petersen graph its five independent sets of size four are the stars in the two-subset model. A pairwise intersecting family of edges of $K_5$ without a common endpoint lies in a triangle, proving the assertion about stars. Each site belongs to two stars. Append a new letter $x$ to those two star labels to recover the $x$-side of that site's split. This recovers the sextet and its distinguished member from the graph alone.

These six are exactly the cubic members of its Seidel switching class, as in the [repo's balanced-sign frame construction](../session314_metagraph_constraint_algebra_20261113/HISTORICAL_BRIDGES.md). Switching complements all edges across a vertex cut. For distinct $x,y$, the four sites where $x,y$ lie together form one shore, and the six sites separating $x,y$ form the other. Along an edge of color $\{u,v\}$, one split is obtained from the other by exchanging $u,v$ between its sides. Whether $x,y$ are separated therefore toggles precisely when exactly one of them is in the color. Thus $P_x\mathbin{\triangle}P_y$ is the whole $K_{4,6}$ cut. Conversely, if a nonempty cut of smaller shore size $s\le5$ preserves cubicity, each vertex in that shore must have $(10-s)/2\le3$ original neighbors outside. Hence $s=4$ and the shore is one of the five independent stars.

## The binary graph code, degree parity, and a 27-edge graph

XOR the adjacency matrices $P_x$ for $x$ in a subset $A\subseteq X$, recording the 45 upper-triangular entries. An edge of color $\{x,y\}$ survives exactly when $A$ separates $x,y$. Thus the binary code is the cut space of $K_6$, with each edge coordinate repeated three times. Its only relation among the six generators is their full sum. The two complementary subsets give the same word. Its weight at $|A|=s$ is $3s(6-s)$, so the weight enumerator by number of edges is

$$1+6z^{15}+15z^{24}+10z^{27}.$$

This gives **31 nonzero words**. Since each Petersen graph has odd degree at every vertex, the empty word and the 15 words of weight 24 have every degree even. Each weight-24 graph is a $K_{4,6}$ cut. The remaining 16 have every degree odd and form a coset of this four-dimensional space of cuts. These are ordinary vertex-degree parities of the undirected binary graphs.

For a weight-27 word the cut $A\mid A^c$ is itself a site. All nine incident colors cross it, so that site is universal. Index the other sites by the nine choices $(a,b)\in A\times A^c$: exchange $a$ and $b$ in the split. Two of these sites are adjacent in the word exactly when both coordinates differ. If they share a coordinate, their two singleton colors lie on the same side of the original split. If both differ, the singletons are the unused letter of $A$ and the unused letter of $A^c$. **Each weight-27 graph is the cone over the complement of the $3\times3$ rook graph $L(K_{3,3})$.** Its degree sequence is $(9,5^9)$. The ten weight-27 graphs recover the ten original sites from their universal vertices.

There is also a small design on the binary graphs themselves. Join an even word to an odd word when they differ by a single generator $P_x$. Each of the 16 even words has six neighbors. Two distinct even words differ by the class of a unique two-letter subset $\{x,y\}$, so they have exactly two common neighbors, obtained by adding $P_x$ or $P_y$ to the first word. The odd side satisfies the same calculation. Consequently this incidence matrix $B$ is a symmetric $2$-$(16,6,2)$ design in the sense of equal numbers of points and blocks. It yields an order-16 Hadamard matrix $J-2B$, since $BB^\mathsf T=4I+2J$ and all row and column sums are six.

## Six disjoint sets of Hamiltonian paths

Choose any base tournament on the ten sites. For each $x$ reverse precisely the arcs supported on $P_x$ to obtain $T_x$. Any two of these tournaments disagree on the entire $K_{4,6}$ cut and agree inside each shore. Thus they share no directed Hamiltonian path, because every spanning path crosses the cut. For three chosen letters $A$, the common arcs are confined to three disjoint triangles and an isolated site. Indeed only colors contained in $A^c$ agree in all three tournaments. In the swap coordinates above they join sites with the same first coordinate. The same pairwise-disjointness proof applies to all 16 tournaments obtained by reversing the odd-degree codewords. The full-class version is the repository's [THM-474, unique switching normalization on a spanning path](../../../01-canon/theorems/THM-474-tilings-are-switching-classes.md).

For a transitive base, order sites by the lexicographic order of the triple containing letter 0. The six directed Hamiltonian path counts in letter order $0,\ldots,5$ are $11{,}491$, $11{,}635$, $8{,}205$, $7{,}411$, $5{,}593$, and $1{,}597$. Their union has **45,932 distinct directed orders**. These numbers depend on the base order. Pairwise disjointness holds for every base.

## The switching class remembers the sparse graph at degrees 7 and 57

For a $d$-regular graph on $n>4d+2$ vertices, the graph is the unique least-edge member of its labelled switching class. The gap to the next possible edge count is exactly $g=n-1-2d$, attained precisely by singleton cuts. Indeed, switching a cut with smaller shore $S$ of size $s$ increases the edge count by

$$s(n-s)-2e(S,S^c)\ \ge\ s(n-s-2d)
=g+(s-1)(n-2d-1-s).$$

The last factor is positive since $s\le n/2$, and a singleton gives equality. In particular the assignment to switching classes is injective on labelled $d$-regular graphs under this bound. After taking orbits under vertex permutations it still distinguishes the ordinary isomorphism classes. Petersen, below the bound, has the six-to-one fibres above.

Each erroneous unordered edge bit changes a difference of two switching weights by at most two. After at most $r=\lfloor(g-1)/2\rfloor$ arbitrary bit errors, the member with the original switching choice is still the unique minimum, with the errors retained. This radius is sharp: toggling $\lceil g/2\rceil$ original nonedges incident to one vertex makes its singleton switch tie or beat the original choice. For Hoffman–Singleton $(n,d)=(50,7)$ the gap is **35** and the radius is **17**. For a hypothetical degree-57 Moore graph $(3250,57)$ the gap is **3,135** and the radius is **1,567**. The bounds use regularity alone and therefore do not decide Moore existence.

## Why 56 cannot be the number of quotient classes

**Proposition.** Every nonconstant quotient of the set of labelled Petersen graphs equivariant for all ten-site relabellings has a number of classes divisible by five.

**Proof.** The set is the transitive $S_{10}$-set $S_{10}/H$ with $H\cong S_5$ acting on pairs of five letters. A quotient is $S_{10}/K$ with $H\le K\le S_{10}$. The action of $H$ on ten sites is primitive. Indeed a block containing a given pair is invariant under its stabilizer, whose two other orbits have sizes 3 and 6. The possible block sizes $1,4,7,10$ intersect the divisors of 10 only in 1 and 10. Thus $K$ is also primitive on the ten sites.

If $[S_{10}:K]$ is coprime to 5 then $K$ contains a full Sylow 5-subgroup of $S_{10}$. Such a group is conjugate to the group generated by two disjoint 5-cycles and hence contains a single 5-cycle fixing five sites. Jordan's prime cycle theorem now gives $A_{10}\le K$. A transposition in $S_5$ acts on its pairs by three transpositions, so $H$ contains an odd permutation. Hence $K=S_{10}$. ∎ [Jordan's theorem as stated in Jones, Theorem 1.1](https://arxiv.org/abs/1209.5169)

Although $30{,}240/56=540$, there is therefore no map onto 56 symbols commuting with arbitrary relabellings. A proposal for the degree-57 Moore alphabet using these matrices would need additional marked structure or a different group action. The six members in a sextet do carry an $S_6$ action, as do the ports in the [Hoffman–Singleton edge-grid calculation](../moore_recursive_ternary_rule_20261203/README.md). Identifying those two actions geometrically would require a specified map from the Hoffman–Singleton data.

**FINITE-EXACT.** Run `python3 05-knowledge/results/moore_30240_two_center_function_20261203/petersen_sextets_check.py`. It constructs the sextet on ten splits, checks the code, pairwise intersections, degree parities, all ten cones and the design, then enumerates its entire labelled orbit under nine adjacent relabellings.
