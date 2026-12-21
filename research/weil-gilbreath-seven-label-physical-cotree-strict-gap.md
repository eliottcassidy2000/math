# Neither seven-label relaxed winner can pass the physical cotree test

Let C be the [exact seven-label tree relaxation constant](https://github.com/eliottcassidy2000/math/blob/32966bbfd030c31f1eda4f050486570f72bc15be/research/riemann-gilbreath-seven-label-exact-tree-relaxation.md), in total route half-weight S. In the physical thin-shore model the leading determinant coefficient is at most **C−40^−6**, strictly below the relaxation. The pentagonal-prism construction remains a lower bound. This does not close the full remaining gap.

## A missing monomial from one vertex star

Use the [root-assignment upper reduction](https://github.com/eliottcassidy2000/math/blob/c2478b9c073c8e0d1b82a278c3f262e7323e04e6/research/gilbreath-thin-shore-five-six-label-prism-cube-sharp-torsion.md): select six independent fundamental cycles, retain their rank-six union, delete bridges and suppress degree-two routes. With e routes, v vertices and c components, e−v+c=6 and 2e≥3v. Therefore e≤3(6−c)≤15. The spanning-tree relaxation winners have 15 *distinct* label pairs, so a root assignment using either winner must have precisely 15 routes bijectively labeled by those pairs. The physical core is connected and cubic with ten vertices, allowing multiedges and loops.

Deleting all routes leaving a physical vertex disconnects it. Thus any set of selected routes containing that star cannot be a physical cotree. If the set of leaving routes has at most two elements, its distinct label edges are a forest in the simple label host and can be extended to a label tree, producing a missing cotree monomial. Otherwise there are three distinct edges at the star. In a simple graph three edges fail to be a forest exactly when they form a triangle.

For K_(3,3,1), each label triangle uses two of the six edges incident to the singleton. These six route names have just twelve vertex incidences, so at most six of the ten stars can be label triangles. For the join of an independent triple with P4, each label triangle uses one of the three P4 edges, which have just six vertex incidences. Again at least four stars are nontriangles, provided all stars have size three. Hence in either case at least one label spanning-tree monomial has coefficient zero in the physical Cauchy–Binet sum. This does not use the false implication that one-sided containment of tree bases would give equality of two matroids.

## Uniform quantitative loss

Normalize S=1 and let W* be the unique weight optimum of the relevant winning host. Every optimal edge weight is at least 2r/(18+12r)>1/20, where r=√7−2; the inequality is equivalent to r>9/14. If all actual weights are ≥1/40, the missing monomial is at least 40^−6, so the absolute physical determinant is bounded by C−40^−6 even before using signs.

Otherwise choose an edge with weight below 1/40 and ground the label Laplacian at a vertex not incident with that edge. The difference L(W)−L(W*) has both corresponding off-diagonal entries with magnitude >1/40. Since ||L(W*)||op≤tr L(W*)≤2, the matrix A=L(W*)^−1/2 L(W)L(W*)^−1/2 has ||A−I||_F²>1/3200. First-order optimality gives tr A=6: the six-rank determinant has equal log derivatives at all positive edge weights, with the common derivative fixed by homogeneity. If A is singular the comparison is immediate. Otherwise its eigenvalues lie in (0,6], where (log x)''≤−1/36. Expand at 1 and sum, using tr A=6, to get
```
log det A ≤ −||A−I||_F²/72 < −1/230400.
```
Thus C−τ(W)≥C(1−exp(−1/230400))≥C/460800>40^−6. All other label hosts are already bounded by 16648/100000000 from the exact relaxation certificates; that is also less than C−40^−6. The rational comparisons here only need the bounds 2.64575131057378<√7<2.64575131057380 and follow directly by substitution. Scaling back gives physical torsion at most (C−40^−6)S^6, or (C−40^−6)m^6/64+O(m^5) with m palette colors; smaller circulation rank contributes O(m^5). The cotree gap is separate from cyclic attainment in a realizable graph and from actual prime-tape realizations.

The obstruction is local on the physical side (a single cubic vertex) but its existence is forced by a global label resource count. The same test applies to other candidate label hosts: to avoid it at full route budget, a budget-respecting triangle covering of all physical stars must exist.
