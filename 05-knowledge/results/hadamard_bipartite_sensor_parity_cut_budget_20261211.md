# Exact noisy pair-parity budget on every complete bipartite panel
Dec 11, 2026 · hadamard

In the [fixed graph-cut model for parity reads](https://github.com/eliottcassidy2000/math/commit/6e2b4f2443ab25ebefa304cf60cba80522e89565), allow every singleton, and a two-bit XOR exactly when its bits are on opposite sides of a complete bipartite graph \(K_{a,b}\), \(1\le a\le b\). Queries can be repeated. To achieve linear code distance \(d\), the exact number of queries is
\[
 L_{a,b}(d)=
 \begin{cases}
 a+b & d=1,\\
 \lceil(2a+1)d/2\rceil & d\ge2,\ a=b,\\
 bd+1 & d\ge3\text{ odd},\ (a,b)=(1,2),\\
 bd & \text{otherwise}.
 \end{cases}
\]
For example the eight-bit \(K_{4,4}\) panel needs exactly 23 reads at distance five, so a fixed bipartite layout already attains the unrestricted-pair benchmark. The \(K_{3,5}\) layout needs 25.

A query gives one edge of a multigraph with an auxiliary apex: singleton reads connect to the apex and pair reads connect two bits. Each nonzero input difference is the indicator of a cut-side excluding the apex, and the output weight is that cut size. Thus the requirement is minimum cut at least \(d\). For \(d=1\) the graph must be connected, and singleton reads alone give a spanning tree. For all other \(d\), singleton-vertex cuts imply \(\lceil(a+b+1)d/2\rceil\) edges in total, and adding the \(b\) right-side degree requirements gives \(bd\), since each edge meets that side at most once. The former dominates in the balanced case, the latter in the unbalanced case.

## A reusable cubic core

The equal-part complete bipartite graph with \(s\ge3\) on each side contains a 3-edge-connected cubic graph. Write a cycle as
\[
 L_0,R_0,L_1,R_1,\ldots,L_{s-1},R_{s-1}
\]
and add the matching \(R_jL_{j+2}\), indices modulo \(s\). Any cut with only two cycle edges crossing is a proper interval on the cycle. An odd interval is crossed by a perfect matching. In an even interval the index sets on the two sides are consecutive circular intervals of equal length and their starts differ by zero or one (the start on the left is zero or one later). A proper consecutive interval cannot equal its translation by a nonzero residue, and the shift two realizes neither start difference. Thus the added matching crosses every such cut. Every remaining cut already crosses at least four cycle edges. The elementary constructions for distance two and three can be stacked on the same vertices because cut weights add.

For \(a=b\ge2\), distance two uses a Hamilton cycle through the apex. For distance three take the cubic core with \(s=a+1\) and contract one added matching edge, making its merged vertex the apex. Contraction preserves the lower bound on every remaining cut; it deletes exactly that single edge and leaves \(3(a+1)-1=\lceil3(2a+1)/2\rceil\) edges. This contracted graph is allowed: all nonapex edges still run between opposite parts, and the new apex has incidences on either side. Stacking the two- and three-edge-connected designs attains the displayed balanced formula. For \(a=b=1\), use edge multiplicities \(\lfloor d/2\rfloor,\lceil d/2\rceil,\lceil d/2\rceil\) on the triangle.

For \(b\ge a+1,\ a\ge2\), place the apex with the \(a\) left vertices, choose \(a+1\) of the right vertices, and use the even cycle for distance two or the cubic core for distance three. Attach every leftover right vertex to the apex by \(d\) parallel edges. This achieves \(bd\), because every used edge meets one right vertex and every right vertex has degree \(d\).

For \(a=1,\ b\ge3,\ d=2q+1\ge3\), connect each right vertex with multiplicities \(q,q+1\) to the left vertex and the apex. A cut separating those two distinguished vertices pays at least \(bq\ge2q+1\), while a cut not separating them pays at least \(d\) for any right vertex on the other side. For even \(d\) the equal splitting \(d/2,d/2\) works already at \(b\ge2\). Finally if \((a,b)=(1,2)\) and \(d\) is odd, equality at \(2d\) would make every vertex degree \(d\) on the four-cycle, with no left-apex edge. The alternating edge multiplicities \(u,d-u,u,d-u\) have a two-edge cut of size at most \(d-1\). The one extra read is sufficient: use the odd splits above on the two right vertices and add the left-apex edge. Cuts separating the left and apex now pay at least \(2q+1\).

[Exact replay of 321,228 cuts of the explicit constructions](https://github.com/eliottcassidy2000/math/blob/2b493ab33ce67240adbec53758b5030ef053ae98/03-artifacts/scripts/hadamard_bipartite_noisy_parity_exact_budget_20261211.mjs), covering 324 parameter triples. This is for nonadaptive fixed reads.
