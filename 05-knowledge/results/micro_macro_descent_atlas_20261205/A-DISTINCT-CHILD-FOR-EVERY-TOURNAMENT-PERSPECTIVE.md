# A distinct child for every tournament perspective

## What the early counts counted

The March [simplex/cube draft](https://github.com/eliottcassidy2000/math/blob/0b39c933082d0c5b6357260799e6b079d7a408d5/03-artifacts/drafts/simplex-cube-perspectives-S25g.md) defines a perspective as a vertex orbit of a tournament, not a Hamilton-spine tiling. The transitive triple gives three views and the cyclic triple one. At order four the transitive and strong classes each give four views; the two classes with a cycle plus a source or sink give two each. Thus \(12=4+4+2+2=4+(3+3+1+1)\), with the last four supplying one baseline per class. There is a second literal \(3+3+1+1\): a cyclic triple acts by rotation on its three attachment bits, with raw orbit sizes 3,3,1,1. These eight raw words yield **four** quotient words, one per weight. The transitive triple has eight singleton orbits. This realizes the same 12 as an extension from orders three to four, *marking the arriving vertex*, rather than claiming eight orbit weights themselves add to 12.

The [March census and extension map](https://github.com/eliottcassidy2000/math/commit/ec22f2c30bef2f4733957226953e60af3669a2f6), [S92t score audit](https://github.com/eliottcassidy2000/math/commit/e0091bee56), [THM-260 automorphism layers](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-260-rooted-tournament-layer-decomposition.md), and [June departing-observer study](https://github.com/eliottcassidy2000/math/blob/db210f961e9d2bad9f4d3b0b270da1d97e42ed25/07-reflections/lrc-observer-coupled-perspective-gap-s586.md) establish the key distinctions: all 56 order-six targets have parents; the unrestricted extension map treats all roots of one parent identically; deeper local profiles can recover all 48 rooted classes without making those classes into 56. The [June k-depth ladder](https://github.com/eliottcassidy2000/math/blob/b02d6b5a1963f071d51bcebc0f643ca2f137808b/05-knowledge/hypotheses/HYP-3047-a000568-k-depth-perspective-ladder.md) finds \(5,41,48\) types from score to depth one and two, and suggests incident coupling instead of further depth. The [December pointing/derivative note](https://github.com/eliottcassidy2000/math/tree/main/05-knowledge/results/tournament_pointing_derivative_20261202) counts Hamilton-spine tilings instead of vertex orbits; [two-port Hamilton response](https://github.com/eliottcassidy2000/math/commit/18d15082df) and the earlier [root-response deck](https://github.com/eliottcassidy2000/math/commit/6b88969b93) record how one marked location can be refined using oriented endpoint data. This note adds a distinct-child result rather than redoing those counts.

## The corrected recursive species

Let \(U(n)\) be the unrooted count, \(P(n)\) the rooted count. Delete the root of a rooted child; keep its entire binary comparison word on the core, modulo \(\operatorname{Aut}\) of the core. This is a bijection; adding the vertex is the inverse. If \(g\) has vertex cycle lengths \(a_i\), its fixed binary words have weight polynomial \(\prod_i(1+z^{a_i})\). Thus the contribution of a core \(T\) is
\[
F_T(z)=\frac1{|\operatorname{Aut}T|}\sum_g\prod_i(1+z^{a_i}),
\]
and \(\sum_{[T]}F_T(z)\) counts rooted children by root outdegree. For orders 3,4,5 this gives coefficient vectors \((1,2,1),(2,4,4,2),(4,12,16,12,4)\). For order 5 there were two rigid order-four cores, each contributing 16, and two cores with a rotating triangle and a fixed vertex, each contributing \(2\cdot4=8\). Same answer from the parent-view side: seven rigid order-five classes, four with one 3-cycle orbit and two singleton orbits, and one vertex-transitive, giving \(35+12+1=48\).

With \(k\) distinct ordered ports, remember an orientation on the ports and one \(2^k\)-color per unmarked vertex. That is a bijective carrier for every size. The palette cycle polynomial is \(\sum_\lambda 2^{e(\lambda)}q^{c(\lambda)}/z_\lambda\), on odd partitions of the core, evaluated at \(q=2^k\) and multiplied by \(2^{\binom k2}\). Fixing a source port instead sets its incident word to a constant, yielding exactly \(U(n-1)\), consistent with S582/HYP-2120. Fixing a Hamiltonian spine is different: its arrow constraints cost \(n-1\) edge bits overall, and on a given tournament its presentations are indexed by path orbits of size \(H/|\operatorname{Aut}|\), not root orbits.

**Concrete first failure of a compressed viewpoint.** On labels 0..4 take all arrows forward except \(3\to0,4\to0\) (mask 72 in colex order). Roots 2 and 3 are in distinct orbits, even though their outdegree is 2, their in-neighborhood and out-neighborhood each consist of one arc, and their root-deleted cores are isomorphic. In fact their neighborhoods of outgoing arrows are \(\{3,4\}\) and \(\{0,4\}\); the Hamilton-path position vectors are \((3,1,1,4,2)\) and \((2,4,1,1,3)\). Both have total 11. Exhaustive orbit check finds no same-parent collision of this combined statistic through order four. Appending a common sink preserves the collision as an invariant test at all greater orders (the original root positions remain distinguished). A named endpoint port or a relational response can see information the separate margins miss.

## A proof of the permanent break

For an odd partition \(\lambda\) of \(n-1\), with \(f\) singleton cycles and \(c\) total cycles, \(e(\lambda)=\sum_i(a_i-1)/2+\sum_{i<j}\gcd(a_i,a_j)\). Its term in \(P(n)\) is \(2^{e+c}/z_\lambda\), by [ordinary odd-cycle Burnside](https://link.springer.com/article/10.1007/s10801-022-01197-0) with the new root fixed. In \(U(n+1)\), compare to the term formed by adding two singletons. This multiplies by
\[
\frac{2^{c+1}}{(f+1)(f+2)}.
\]
Any leftover terms have 0 or 1 singleton. For nonidentity \(\lambda\), \(c\ge f+1\) gives ratio \(>1\), since \(2^{f+2}>(f+1)(f+2)\) for \(f=0,1,2\) and the ratio increases for \(f\ge2\). At the identity, the ratio is \(2^n/[n(n+1)]>1\) for \(n\ge5\), whereas it is \(2/3,2/3,4/5\) at 2,3,4, permitting compensation by leftover terms. At 1 it is exactly 1. This proves \(P(n)<U(n+1)\) for every \(n\ge5\). The first gap of 8 splits as \(128/45+16/9+16/9+8/5\), coming from the enlarged identities, \((3,1)\mapsto(3,1,1,1)\), the rootless \((3,3)\), and \((5,1)\), respectively. Thus the rootless term matters but does not explain all eight.

## Replacement theorem: guarded Hall extension

**Every rooted order-\(n\) tournament class can be assigned its own distinct unrooted order-\(n+1\) extension with the new vertex beating the old root.** The same holds with the arrow reversed. For \(n\ge6\), one can even prescribe the sign separately for each rooted class before selecting children.

Proof for \(n\ge6\). Take an arbitrary set of old perspectives for Hall's test, and group it by the underlying unrooted core \(T\). Let \(T\) have \(r\) vertex orbits of sizes \(a_i\); exactly \(s\) of these orbits are selected in the test. They all have odd sizes, because tournament automorphism groups have odd order. Every count vector of a subset \(X\) on those orbits defines at least one attachment orbit. Orient the new vertex toward exactly \(X\). At a selected orbit a prescribed beating arc can be realized whenever \(X\) meets that orbit, and a prescribed losing arc whenever \(X\) omits any vertex of that orbit. To see sufficiency, use a core automorphism to transport the chosen point to the marked representative. Thus a count vector is acceptable unless every selected orbit is at its forbidden boundary (empty or full accordingly). There are at least
\[
N(T,s)=\left(\prod_{\rm selected}(a_i+1)-1\right)\prod_{\rm other}(a_i+1)
\]
admissible *new-rooted* children over \(T\). Distinct cores give distinct new-rooted children. Each unrooted child can absorb at most \(n+1\) new-rooted children. It suffices to get \(s(n+1)\) over each core.

For \(s<r\), minimizing the display at fixed \(n,r,s\) gives \((2^s-1)2^{r-s-1}(n-r+2)\): concentrate all excess orbit size in one orbit within each group (products decrease when one transfers size from a smaller to a larger part); the resulting product of two linear expressions is concave as excess moves between groups, and placing it outside the selected group is the smaller endpoint. For \(s=r\) the lower bound is \(2^{r-1}(n-r+2)-1\). For \(r\ge5\) these bounds divided by \(n+1\) are minimized at \(n=r\), where \(2^r(1-2^{-s})\ge s(r+1)\), because \((1-2^{-s})/s\) decreases in \(s\) and \(2^r-1\ge r(r+1)\). At \(r=4\) check \(n=6\) (bounds \(16,24,28,31\)); the ratios increase thereafter.

At \(r=3\), odd orbit sizes give odd \(n\). The crude bounds suffice except for \(n=7,s=3\) with sizes \((1,1,5)\); the sizes \((1,3,3)\) give 31. A vertex-transitive orbit of size at least 5 has both transitive and cyclic triples, giving an extra attachment orbit at weight 3, not at a forbidden boundary. At \(r=2\) with both parts at least 3 the bounds are at least \(3(n-2)\) and \(4(n-2)-1\); these suffice at \(n\ge6\). With sizes \(1,m\) for odd \(m\ge5\), distinguish both types of triples and their complements in the large orbit, adding two attachment orbits over its size histogram (the sizes 3 and \(m-3\) are distinct). This makes the singleton-only bound at least \(m+3\), the large-only bound at least \(2m\), and both at least \(2(m+3)-1\). At \(r=1\) the same distinction gives at least \(n+3\) attachment orbits before excluding one boundary. All needed inequalities follow. After forgetting the arriving root, Hall holds, and augmenting paths produce the distinct-child assignment. The proof deliberately chooses the port words independently of the exact Hamiltonian height; it is not prescribed-height Chan–Pak coverage.

Small certificates \(n\le5\) for one common sign (reverse everything for the other): bits are backward arrows in colex order \(01,02,12,03,\ldots\); scan minimum orbit masks then minimum vertices of root orbits, both increasing. For each row below assign the listed minimum mask of the unrooted child. To verify, append all words whose bit at the given old root is 1 (new beats root), then minimize the child over all permutations and check the listed mask occurs. All entries in each row are distinct.
\[
\begin{array}{c|l}
1&0\\
2&2,0\\
3&2,9,0,8\\
4&72,9,0,8,66,2,200,81,65,64,67,80
\end{array}
\]
Order five:
```
1024 1033 1089 1035 0 66 1051 2 1177 1041 1043 1034
8 1165 1040 9 3136 1153 3138 1162 1088 3137 1152 3142
1159 1025 1090 1157 1154 1155 1026 1027 1156 1158 1096 1169
1171 3157 1032 3152 1161 1104 3153 1160 3340 3141 1105 1224
```

**Why not insist on a natural bijection at order four?** No order-four rooted class is self-converse: a reversing involution fixes at most one vertex and at even order has no fixed vertex. If any anti-automorphism fixed the root, its odd power that isolates its 2-part would be a reversing involution fixing it (automorphisms have odd order). But eight of the twelve unrooted order-five classes are self-converse. Thus even though a guarded bijection exists at \(4\to5\), no bijection there can commute with converse. The enduring structure is a reversible attachment description and a selectable extension, not equality of scalars or a canonical mirror-preserving matching.

## Search trail

Read the March simplex/cube draft and original 48→56 incidence census, the THM-260 layer account, the June observer-coupled reflection and depth ladder; followed leads into path-pointing, root-response, edge sectors, four-vertex XOR/blue-black state splitting, and moving-root exact-height work. The final two independently phrased repository/history search batches covered perspective/Hall matching, pointed extension orbits, twins, two-singleton Burnside shifts, canonical observers, and converse transport, with no new matches. This is saturation of the accessible searches used, not a claim about unaudited or inaccessible chats.
