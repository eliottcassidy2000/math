# Moore graphs as joint tournament arc responses

**2026-12-01.** The object here is a family of marked flips in one tournament, not a graph hidden in a single Hamiltonian count. It ties the earlier [two-child mixed responses](../prime_quotient_reciprocity_squares_20261201/README.md) to the radius-two Moore condition. Unlike a Hamiltonian response, the directed-triangle response is exactly quadratic in the flip bits. Its second differences recover an orientation-independent spectral certificate.

## 1. The signed Hessian is a graph incidence Gram matrix

Let \(T\) be any tournament and let \(E\) be any set of distinct marked arcs. Write \(G\) for their undirected support. For arc \(e:u\to v\) put \(b_e=\mathbf e_v-\mathbf e_u\), and let \(B\) have columns \(b_e\). Flipping the arcs specified by a Boolean vector \(x\) changes the outdegree vector from \(s\) to \(s+Bx\).

Let \(C_3(x)\) count cyclic triangles. Each transitive triple has a unique source, so \(C_3(x)=\binom n3-\sum_i\binom{s_i+(Bx)_i}{2}\). Thus for distinct \(e,f\) the four-corner difference is \(-b_e^{\mathsf T}b_f\), at every background setting. It is zero for disjoint marked arcs, \(-1\) for the same incidence sign at their common endpoint, and \(+1\) for opposite signs. All mixed differences of order at least three vanish. Put minus these distinct-arc responses off the diagonal of \(M\), and put 2 on the diagonal. Then
\[
 M=B^{\mathsf T}B,\qquad L=BB^{\mathsf T}=D(G)-A(G).
\]
Changing the ambient tournament conjugates \(M\) by signs on the marked coordinates. In particular its spectrum is intrinsic to the marked support.

**Exact degree-57 test.** On any \(3250\)-vertex tournament, mark \(92625\) distinct arcs. Their support is a degree-57 diameter-two Moore graph if and only if the response matrix has the spectrum
\[
 50^{(1729)},\qquad 65^{(1520)},\qquad 0^{(89376)}.
\]
In one direction use the Moore adjacency eigenvalues \(57,7,-8\) and \(L=57I-A\). Conversely, \(M\) and \(L\) have the same nonzero spectrum. This gives \(\operatorname{rank}L=3249\), so the support is connected. The trace and squared trace say that the sum of its degrees is \(3250\cdot57\), and the sum of their squares is \(3250\cdot57^2\), because \(\operatorname{tr}L^2=\sum_v\deg(v)^2+\sum_v\deg(v)\). Equality in the variance bound forces all degrees to be 57. On the orthogonal complement of the all-ones vector, \((L-50I)(L-65I)=0\); on the constant vector it acts by \(3250\). Thus \((L-50I)(L-65I)=J\), i.e. \(A^2+A-56I=J\). Off the diagonal this is precisely the triangle-free and unique-midpoint condition. The large Hessian is conceptual; the smaller \(3250\)-by-\(3250\) identity is the direct verification test.

There is also an exact defect budget valid for every \(d\)-regular support on \(n=d^2+1\) vertices, whether or not Moore:
\[
 \|L^2-(2d+1)L+nI-J\|_F^2=12\,c_3(G)+8\,c_4(G),
\]
where \(c_3,c_4\) count undirected simple cycles, not triangles of the ambient tournament. The diagonal of the defect is zero. On an ordered pair \(i\ne j\) put \(z_{ij}=A_{ij}+(A^2)_{ij}\). Regularity gives \(\sum_{j\ne i}z_{ij}=n-1\), so in the sum \((z_{ij}-1)^2\) can be replaced by \(z_{ij}(z_{ij}-1)\). Expanding gives twice the number of ordered edge/common-neighbor incidences, \(12c_3\), and the number of ordered pairs of distinct common neighbors of ordered vertex pairs, \(8c_4\). This is a quantitative way to test a near-miss without demanding exact converse or any presentation symmetry.

## 2. Put the full Moore reversal inside the extremal triangle layer

For a Moore support \(G\), the unordered pairs partition into its edges and the pairs in the neighborhood \(N(z)\) of each vertex \(z\): a nonedge has exactly one center, and an edge has none. So an arbitrary global tournament is exactly an orientation of \(G\)'s own edges plus one independent local \(d\)-vertex tournament at each center. This is a partition of **arc coordinates**, not a Gallai module decomposition. Each tournament vertex belongs to \(d\) local boards. As a count,
\[
 \binom n2=nd/2+n\binom d2.
\]
The formula is reversible on labeled vertices for fixed \(G\).

For odd \(d\), choose all those local boards to be regular (e.g. cyclic), and orient \(G\)'s edges with outdegrees \((d\pm1)/2\). Such an orientation exists: add an apex adjacent to every vertex and orient Euler circuits in the resulting even-degree graph, then remove the apex. In the combined tournament, a vertex gets \(d(d-1)/2\) out-arcs from its local boards, then its balanced edge contribution. Hence its score is \((n-2)/2\) or \(n/2\). Reverse **all and only** the arcs of \(G\). This swaps the two score levels at each vertex and preserves all local boards.

Both tournaments attain the maximum possible number of cyclic triangles at order \(n\), because balanced outdegrees minimize \(\sum_v\binom{s_v}{2}\) at fixed sum. Nevertheless the Hamiltonian count need not agree. The [odd-cycle pack formula](https://arxiv.org/abs/2307.05569) explains what the triangle count lost: longer odd cycles and disjoint packs. For a literal Petersen pair, the same phenomenon is an exact \(+2\) move. Label the ten 2-subsets of \(\{0,1,2,3,4\}\) in lexicographic order. The two out-neighbor mask rows are
```
824, 713, 835, 356, 206, 534, 417, 557, 178, 344
184, 169, 531, 468, 706, 796, 295, 612, 151, 331
```
Every one of their 15 differences is a Petersen edge. Both have 40 cyclic triangles. Independent Hamiltonian subset DP gives \(15357\to15359\), with midpoint \(15358\equiv1\bmod3\), as in the earlier straddler search, but now the **whole** Moore support is the coordinated edit. The difference in single odd cycles (lengths 3,5,7,9) is \(0+1+4+10=15\), the difference in pairs (types \(3+3,3+5,3+7,5+5\)) is \(-1-3-5+2=-7\), and the triple-pack count is unchanged. Hence the odd-cycle pack formula independently gives \(2(15)+4(-7)=2\).

In fact, the triangle counts agree despite **moving** many triangle supports. If \(x,z\) are neighbors of \(y\) in \(G\), the triple \(x,y,z\) changes cyclic status precisely when one of the two \(G\)-arcs at \(y\) is incoming and the other outgoing: the fixed arc \(xz\) then closes exactly one of the before/after paths. Thus in the balanced construction each center contributes exactly \((d^2-1)/4\) such changed triples. Exactly half turn on and half turn off there, since a regular local tournament has the same number of arcs crossing in either direction between any two complementary sets (sum its scores on one set). The changed wedge triples are never double-counted. In the displayed Petersen pair 20 such wedge triples change, and another 32 change among triples with just one marked edge. For \(d=57\), there would be \(2,639,000\) changed wedge triples alone, equally split between on and off. Even without the balance assumption, preserving every individual triangle would force all incident \(G\)-arcs at every vertex to be incoming or all outgoing. This would bipartition \(G\), impossible for a Moore graph of girth five.

Hoffman–Singleton yields 175 flipped arcs between two tournaments with 5200 cyclic triangles apiece; a cyclic pair on five vertices gives the pentagon support and both counts 15. If degree 57 exists, it yields a pair of extremal tournaments with \(1,430,338,000\) cyclic triangles apiece connected by a single coordinated \(92,625\)-arc reversal. This does **not** require the Moore graph itself to be Hamiltonian.

## 3. Why the marked metagraph cannot use a blue converse shortcut

A marked board \((T,G)\) retains the undirected flip support. For any odd-degree diameter-two Moore graph, \((T,G)\) is never isomorphic to \((T^{\rm op},G)\). An anti-isomorphism preserving the support would have a power that is an involutive anti-isomorphism: if its order were divisible by four, its half-order power would be a nontrivial involutive *automorphism* of \(T\), impossible because it contains a transposed pair. Otherwise its odd-part power is the required anti-involution. An anti-involution of a tournament fixes at most one vertex, and here the order is even, so it must fix none.

But a fixed-point-free involution of \(G\) is impossible. If \(v,gv\) were not adjacent, their unique common neighbor would be fixed. Hence all swapped pairs must be edges. Any additional edge \(v,w\) gives the square \(v,w,gw,gv\). This also applies to Petersen and Hoffman–Singleton; the pentagon escapes the even-order step. It is a restriction on **support-preserving** blue symmetry, not on the converse class of the unmarked tournament.

There is a quantitative degree-57 addendum using [Ishida's no-involutions preprint](https://arxiv.org/abs/2606.29183) and the [Mačaj–Širáň automorphism order bound](https://www.sciencedirect.com/science/article/pii/S0024379509003735). For any odd-order \(g\in\operatorname{Aut}(G)\), each orbit on unordered pairs is odd and returns with endpoints unswapped. At least one mismatch with \(g(T^{\rm op})\) is forced per orbit (alternation around an odd cycle); one per orbit is attainable if tournament choice is free. Thus, using order at most 375, any support-preserving comparison to the converse needs at least \(\binom{3250}2/375=14079\) arc changes. That lower bound is for any board, without assuming it attains the triangle maximum.

The exact spectral correspondence poses a construction question on the tournament side. It does not show that some \(3250\)-vertex board admits the required flip set, and the support symmetry obstruction does not imply nonexistence of the graph. The earlier [rooted mask symmetry test](../moore_mask_symmetry_hexagon_counts_20261201/README.md) concerns a particular chart; the unmarked spectrum alone and the support-preserving converse question must not be conflated.

Run `node replay.js` for the three concrete supports, triangle scores, pairwise Hessian probes, small Hamiltonian counts and pack decompositions. For the earlier standard rooted matching search compare [Less is Moore](https://arxiv.org/abs/2610.04815).
