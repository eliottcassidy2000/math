# Kuratowski axes: one rank-36 lattice with 15 and 57

This is a different specification from the [cumulative rank-6/18/54 relay](ODD-CYCLE-RANK-RELAYS.md). There the 19-phase analogue of the three-sheet relay would *retain* the old rank-18 order-19 mode and add rank 36, totaling 54. Here the rank-36 crossed mode is isolated by killing the means on both axes. The starting graph interpretations are the [old \(K_5,K_{3,3}\), Petersen boundary comparison](../graph_pythagorean_20261018_synthesis.md) and [finite-unit-circle result](../../../01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md). The new invariant is the integer edge-flow lattice and its two permutation directions, not an equivalence of Kuratowski minors and Moore obstructions.

## 1. Use complete bipartite flows as the rectangular axis

Orient all edges of \(K_{a,b}\) from the left part to the right. An integer flow is an \(a\times b\) array \(X\), in which zero boundary is exactly the condition that **every row and column sum vanishes**. The image of the boundary map has rank \(a+b-1\), because all margins with equal totals occur, so the flow lattice has rank \((a-1)(b-1)\). Explicit independent coordinates are the upper-left \((a-1)\times(b-1)\) rectangle; the last row and column are forced. Equivalently the lattice is \(A_{a-1}\otimes A_{b-1}\), with generators \((e_i-e_a)\otimes(e_j-e_b)\).

| Graph | Edge slots | Independent boundary data | Remaining flow rank |
|---|---:|---:|---:|
| \(K_{3,3}\) | 9 | 5 | 4 |
| \(K_{3,5}\) | 15 | 7 | 8 |
| \(K_{3,19}\) | 57 | 21 | 36 |
| \(K_5\) | 10 | 4 | 6 |
| Petersen | 15 | 9 | 6 |

Thus \(15=7+8\) and \(57=21+36\) are the **same invariant formula**. The Chan–Pak labels 7 and 21 appear as boundary ranks, not as Hamiltonian-path obstructions in these bipartite graphs.

A warning from integral gluing: ranks add, but flow and cut lattices do not give an integral orthogonal splitting of the edge lattice. For \(K_{3,19}\),
\[
[\mathbb Z^{57}:\text{flow}\oplus\text{cut}]=3^{18}19^2,\quad
\text{quotient}\cong(\mathbb Z/3)^{18}\oplus(\mathbb Z/19)^2 .
\]
Indeed the flow Gram determinant is \(\det(A_2)^{18}\det(A_{18})^2=3^{18}19^2\). Since the flow lattice is primitive, projecting the ambient unimodular lattice orthogonally surjects onto its dual (an integral functional on a primitive sublattice extends to the ambient lattice). The kernel is the integer cut lattice; hence the quotient is the flow discriminant group. The projection formula removes each row mean and column mean and adds the grand mean. Its denominator divides 57, so this order and exponent determine the displayed primary groups. The same determinant gives \(3^4 5^2\) for \(K_{3,5}\), and 81 for \(K_{3,3}\). The square array loses precisely the margins when reduced to flows; the integral compatibility group records what naive orthogonal coordinates forget.

## 2. The clique axis and both periods on the same lattice

For the \(K_5\) axis, identify its oriented edge lattice with \(\bigwedge^2\mathbb Z^5\). Boundary is contraction with the coordinate-sum functional, so its kernel is \(\bigwedge^2 A_4\). This is an actual rank-six exterior-square lattice, not the same as the \(K_{3,3}\) flow lattice. A pentagon rotation on \(A_4\) has characteristic polynomial \(\Phi_5\); on \(\bigwedge^2 A_4\) it has characteristic polynomial \((X-1)^2\Phi_5\), because products of pairs of four distinct nontrivial fifth roots give two 1's and one of each nontrivial fifth root. So the 5-mode survives the passage from vertices to clique circulation.

Now take the rank-36 \(K_{3,19}\) lattice, with a 3-cycle on rows. There are two choices of column action:

* Cycle **all 19 columns**. On the 57 edge addresses this is one 57-cycle. On the flow space every eigenvalue is a product of a nontrivial third root and a nontrivial nineteenth root, so the characteristic polynomial is exactly \(\Phi_{57}\), of degree 36.
* Mark **five columns** and cycle them, fixing the remaining fourteen. The five marked labels carry the same pentagon action as in \(K_5\); the clique is a controller on column labels, not a literal clique subgraph of the bipartite graph. The \(3\times5\) block has an actual 15-cycle, with fourteen disjoint 3-cycles on the remaining edge addresses. On the flow lattice the characteristic polynomial is \(\Phi_{15}\Phi_3^{14}\). The primitive order-15 mode lives in the zero-extended \(K_{3,5}\) flow sublattice and has rank 8.

This realizes 15 and 57 with one common metric and the same row operation. They are **different and noncommuting** column operations. Requiring one rational operator to contain primitive modes of both orders needs rank \(8+36=44\); requiring two **commuting** operators each with its own primitive mode also needs at least 44. For the second assertion, take simultaneous eigencharacters. If one rational orbit meets both requirements, its field contains primitive roots of orders 15 and 57, so its degree is at least \(\varphi(285)=144\). If the requirements occur in two disjoint orbits, their degrees add to at least 44. Two disjoint cyclotomic blocks attain 44. This is why rank 36 can realize the pair only by changing the column move, not by making the two primitive modes commute.

At the metric level the 57-mode flow lattice is a cyclotomic ideal:
\[
X\longmapsto \sum_{i=0}^2\sum_{j=0}^{18}X_{ij}\zeta_3^i\zeta_{19}^j
\quad\text{identifies it with}\quad
(1-\zeta_3)(1-\zeta_{19})\,\mathbb Z[\zeta_{57}].
\]
The one-axis augmentation lattice maps to the corresponding ideal by \(e_k-e_0\mapsto\zeta_p^k-1\); the two cyclotomic fields are disjoint and their generators generate the full ring at conductor 57. The positive trace norm of the image is \(57\sum X_{ij}^2\): use \(\operatorname{Tr}_{\mathbb Q(\zeta_p)/\mathbb Q}(\zeta_p^d)=p[d=0\bmod p]-1\) in both axes; row and column sums cancel all three lower terms. Thus this is a metric lattice counterpart to the earlier golden lifts, not just matching dimensions.

The Pythagorean label \(15\) still determines the Moore candidate degree \(57=(15^2+3)/4\), by the earlier spectral filter. Here \(36=\varphi(57)\) is instead the rank of the primitive mixed period. In the previous notation the primitive degree labels \(3,7,57\) have cyclotomic ranks \(2,6,36\). These are counts in three distinct roles.

## 3. Why this exact 57-cycle does not promote to either geometric graph

For the abstract 57-cell, an order-19 symmetry splits the vertices into three 19-cycles, so the vertices can be used as marked array addresses. But the actual polytope group is [\(\mathrm{PSL}_2(19)\)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AA9994DA6BF77E302B7A3D6038FE60C2/S0008439500014958a.pdf/modular-reduction-in-abstract-polytopes.pdf#page=15). The centralizer of an order-19 element there has order 19: lift the element to a nontrivial unipotent in \(\mathrm{SL}_2(19)\); its centralizers are \(\begin{pmatrix}a&b\\0&a\end{pmatrix}\) with \(a=\pm1\), then divide by the center. A commuting permutation of the three orbits is therefore only an auxiliary relabeling, not a polytope automorphism.

For a putative degree-57 Moore graph, Macaj and Siráň already force faithfulness of the order-3 action on an order-19 subgroup in [Proposition 7 of *Search for properties of the missing Moore graph*](https://www.sciencedirect.com/science/article/pii/S0024379509003735). Here is a short proof in the present chart and a concrete description of what can replace the row rotation.

Let \(B\) be the adjacency matrix on the vertices fixed by a prime-order symmetry. Fixed nonadjacent vertices have a unique common neighbor, necessarily fixed. Adjacent ones have none. Thus for the fixed degree matrix \(D\),
\[
B^2+B=J+D-I.
\]
Commuting with \(B\) shows that nonadjacent fixed vertices have equal fixed degrees. If the complement is connected this gives regularity; if not, the fixed graph is a join, which must be a star because a triangle or quadrilateral is forbidden. In the nontrivial fixed-set case no star can occur when all fixed degrees are positive multiples of the prime: degrees are congruent to 57 mod that prime, and a star has degree-one leaves. For prime 19 or 3 the degree is thus a positive multiple of that prime when there is more than one fixed vertex. A regular diameter-two Moore graph of degree \(d\ge2\) satisfies \(t=\sqrt{4d-3}\). If \(t\) is irrational, the two conjugate eigenvalues must have equal multiplicity and the trace forces \(d=2\). For \(d>2\) the trace gives \(t\mid d(d-2)\), hence \(t\mid15\) since \(16d(d-2)=(t^2+3)(t^2-5)\). Therefore a nonidentity order-19 automorphism must fix exactly one vertex (at least one because \(3250\equiv1\bmod19\); degree 57 on its fixed graph would make it the full graph). An order-3 automorphism can only fix one vertex or ten vertices, since the only possible nonzero nonfull fixed degree divisible by 3 is 3.

The one-fixed-point alternative for order 3 is impossible. Let \(P\) be its permutation matrix and \(a,b\) its integer traces on the 7 and −8 adjacency eigenspaces. They are integers because those eigenspaces are rational and \(P\) has finite order. \(AP\) has zero trace: adjacency to your own image would create a triangle. Therefore \(a+b=f-1\) and \(57+7a-8b=0\), giving \(f\equiv10\bmod15\). Thus the fixed graph is the Petersen graph (ten vertices), with exactly three fixed neighbors of the common root if the order-3 element normalizes the order-19 group.

The 57 neighbors split into three 19-cycles under order 19. If an order-3 automorphism **commuted** with that automorphism, it would either rotate the three lanes and fix no neighbors, or preserve the lanes and fix all 57 neighbors (on a single lane the centralizer is cyclic of order 19). Neither agrees with exactly three fixed neighbors. This proves **no automorphism of order 57** in a putative graph, not nonexistence of the graph.

If an order-3 automorphism instead **normalizes** \(C_{19}\), it must preserve all three lanes setwise because permuting them would again fix no neighbor. Choose the unique fixed vertex in each lane as its origin. The allowed action is then \(x\mapsto a x\) within each lane, with \(a=7\) or 11 mod 19, not a rotation of the three lanes. This gives an exact semidirect replacement for the inadmissible cross-lane rotation: translations \(x\mapsto x+1\) and this multiplier generate \(C_{19}\rtimes C_3\). On the crossed rank-36 space, the multiplier has 12 fixed directions and 24 nontrivial third-root directions (one 19-lane has one fixed coordinate and six 3-cycles, so removing the constant gives 6 fixed and 12 nontrivial, tensored with the two row contrasts). These are necessary local symmetry data, not an existence result.
