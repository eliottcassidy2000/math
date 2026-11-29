# An exact Moore existence test in a marked tournament

**PROVED.** Let a tournament contain a distinguished family of \(n\) different directed odd cycles. Join two of the marked cycles when their vertex sets are disjoint. Assume no three are mutually disjoint and there are no four distinct cycles disjoint consecutively around a square, including the last from the first. Write \(Z(2)\) for the sum of \(2^{|P|}\) over vertex-disjoint packs of marked cycles, including the empty pack. Then
\[
 Z(2)\le 1+2n(1+\sqrt{n-1}).
\]
For \(n=d^2+1\) and odd \(d\ge3\), equality occurs in some tournament **if and only if a diameter-two Moore graph of degree \(d\) exists**. In that case the tournament may use just \(n\) vertices and every marked cycle can have exactly \(d\) vertices. The underlying packing graph uses disjointness. The more usual conflict graph uses intersection. [Grinberg–Stanley](https://arxiv.org/abs/2307.05569) · [Earlier marked-pentagon transfer](../moore_chanpak_pentagon_packing_20261128/README.md)

**From cycles to a graph.** Let \(D\) denote the disjointness graph. The hypotheses give girth at least five, and \(Z(2)=1+2n+4|E(D)|\). No walk of length two without immediate reversal duplicates an edge or another such walk with the same ordered endpoints. Summing the lengths of all these lists gives \(\sum_v\deg(v)^2\le n(n-1)\), hence average degree at most \(\sqrt{n-1}\). Equality forces regularity by the sum of squares inequality and forces every ordered pair of distinct vertices to be reached. For \(d\ge2\) this gives diameter two and girth five. The reverse count follows immediately for a Moore graph.

**From a graph to cycles.** Use the original graph vertices as tournament sites. On each open neighborhood \(N(v)\) of an odd-degree Moore graph choose a cyclic ordering and orient its cycle. Adjacent vertices have no common neighbor and nonadjacent vertices have exactly one. Hence two neighborhoods share at most one site, so no prescribed edge receives two orientations. Fill every unused pair arbitrarily. The disjointness graph of these marked cycles is exactly the original graph. This construction does not require a vertex labeling respected by its automorphisms.

| Input | Marked cycles | Disjoint pairs | Extremal marked value |
|---|---:|---:|---:|
| Petersen | 10 | 15 | 81 |
| Hoffman–Singleton | 50 | 175 | 801 |
| Degree 57, conditional | 3,250 | 92,625 | 377,001 |

In particular, a degree-57 construction is equivalent to attaining **377,001** with these 3,250 marks and disjointness restrictions. The unrestricted integer 377,001 is already represented. Indeed \(377001=27\cdot13963\), the [eleven-vertex subset-DP certificate](neighborhood_check.py) realizes the second factor, and three directed triangles in ordered join with its witness multiply the count by 27. [Royle's exact census](https://mathoverflow.net/questions/232751/the-number-of-hamiltonian-paths-in-a-tournament)

The degree-two graphs at diameter \(r\) are \(C_{2r+1}\); only \(C_5\) has diameter two. For \(C_5\), add a different private point to each two-element neighborhood and orient the resulting triangles. The disjointness graph remains \(C_5\), so the marked bound 31 is attained. Marks and completions matter even in this smallest example. [Exact full-count minima for marked catalogues](FORBIDDEN-SHADOWS.md)

## Why the neighborhood construction has optimal width

Let \(G\) be a degree-\(d\) diameter-two Moore graph. Give its vertices distinct sets \(B_u\), at most \(w\) sites each, so that adjacent vertices have disjoint sets and nonadjacent vertices meet at exactly one site. This is a restriction on the physical supports of marked cycles.

**PROVED.** For \(d\ge4\) the least possible \(w\) is exactly \(d\). Petersen allows \(w=2\), its standard model by the two-subsets of five points. If uniform odd cycle supports are required, the optimal widths are 3 for Petersen, 7 for Hoffman–Singleton, and 57 in the conditional case.

Take any edge \(uv\). Exactly \((d-1)^2\) vertices outside it are nonadjacent to both ends. Such a vertex determines a pair in \(B_u\times B_v\). No pair can occur twice since distinct supports meet at most once. Hence \(w\ge d-1\). If equality holds, \(B_u\) and \(B_v\) have full size and every pair is used. Every vertex is on an edge, so all sets have size \(w=d-1\), and every site in them is shared. Given two nonadjacent vertices meeting at site \(a\), exactly \(w^2-1\) other vertices are nonadjacent to both. At most \((w-1)^2\) meet their supports away from \(a\). Therefore at least \(2w\) sets contain \(a\), counting the initial pair. Through a fixed \(B_u\), the number of nonneighbors of \(u\) is now at least \(w(2w-1)\), while the Moore parameters give exactly \(w(w+1)\). Thus \(w\le2\). The open neighborhoods attain \(w=d\).

**PROVED host order and duality.** In the three odd-degree cases every uniformly \(d\)-site representation above needs at least \(n=d^2+1\) sites. When there are exactly \(n\), the sites themselves carry another degree-\(d\) Moore graph. Join two sites when no marked cycle contains both. To see this, write \(B\) for the zero-one support matrix and \(A\) for the original Moore adjacency. Then
\[
 BB^\mathsf T=(d-1)I+J-A=A^2.
\]
Both nonprincipal roots of \(x^2+x-(d-1)\) are nonzero, so \(A^2\) has rank \(n\). At the minimum host order \(B\) is square and invertible. Its row sums are \(d\), so \(BB^\mathsf T\mathbf1=d^2\mathbf1\) forces column sums \(d\) as well. The matrix \(A'=(d-1)I+J-B^\mathsf T B\) is the site disjointness adjacency. It is simple because two shared columns in two rows violate linearity. The matrix \(B\) commutes with \(J\), and intertwines \(A'\) with \(A\). Conjugating the Moore identity gives \((A')^2+A'=(d-1)I+J\), as asserted. For the neighborhood witness, taking the dual returns the original graph. These width and order optimality statements require the specified linear intersections. The extremal bound itself holds with no intersection-multiplicity assumption.

## What happens when every odd cycle is included

**PROVED.** If the disjointness graph of *all* directed odd cycles of a tournament is nonempty and regular, it is complete multipartite with equal part sizes. In particular a diameter-two Moore graph of degree at least two **cannot** be the full disjointness graph of any tournament.

Separate the strongly connected components containing cycles and write \(m_i\) for their numbers of directed odd cycles. All cycles in different components are disjoint. In each such component an odd directed cycle uses all but at most one vertex: take a Hamilton cycle at odd order and use strong-tournament pancyclicity at length one less at even order. That cycle intersects every odd cycle in its component. If there are \(M\) cycles in total it has disjointness degree exactly \(M-m_i\). Every cycle of the same component already has those \(M-m_i\) external neighbors. Regularity therefore forces zero internal disjointness for every cycle, and forces all \(m_i\) to agree. The full path count in this situation is \((1+2m)^k\) for \(k\) parts of size \(m\). A regular complete multipartite graph of degree at least two either has a triangle, has a square, or fails to have diameter two. [Inherited universal-cycle lemma](../session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md) · [Moon's strong-tournament results](https://doi.org/10.4153/CMB-1966-038-7)

In the optimal neighborhood construction, the overlap graph is the complement of the Moore graph and is connected: for two adjacent Moore vertices there are \((d-1)^2\) common nonneighbors. The union of the marked cycles is therefore strong and covers all \(d^2+1\) sites. At degree 57 its actual Hamiltonian-path count is at least \(5^{1083}\) by Busch. The integer 377,001 is the weighted marked coefficient sum and the unrestricted spectrum contains that integer elsewhere. [Busch's strong-tournament minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)

For \(n=d^2+1\) linear supports of size \(d\) on exactly \(n\) sites, a useful exact defect is available even before checking rectangles. If \(b_x\) counts the supports through site \(x\) and no three supports are disjoint, then
\[
 Z(2)=1+2n(d+1)-2\sum_x(b_x-d)^2.
\]
Indeed the intersecting pairs number \(\sum_x\binom{b_x}{2}\) and \(\sum_x b_x=nd\). Thus attaining the scalar bound in this fixed-size chart forces perfect site balance. The disjointness-square test is the extra condition that converts balance into a Moore graph.

## Removing one hypothesis already permits a false positive at 377,001

**PROVED.** Even 3,250 marked odd cycles, with no three mutually disjoint and with marked weight exactly 377,001, exist unconditionally if the square exclusion is omitted and the tournament order is free. For odd \(d\ge3\) split \(d^2+1\) graph vertices into two equal parts indexed cyclically. Join left \(i\) to right \(i,i+1,\ldots,i+d-1\). The result is triangle-free, has the required degree and contains a square on left 0,1 and right 1,2. To realize its disjointness graph, give each nonedge a new site shared by its two endpoints. Each vertex now has \(d(d-1)\) sites; add one private site to its set and cyclically orient that set. All support intersections have size at most one. This gives the desired marks without assuming that a degree-57 Moore graph exists. The square exclusion, which records *which* cycles are disjoint, distinguishes these examples from extremal Moore realizations.
