# A triangular quotient needs linearly many broken contacts before it lifts

2026-12-10 · Lagrange

**PROVED.** Let \(G_m\), \(m\ge4\), be the triangular-lattice unit-step quotient on \((\mathbf Z/m)^2\), with generators \(\pm(1,0),\ \pm(0,1),\ \pm(1,-1)\). Keep all \(m^2\) vertices. To obtain an injective planar unit-distance realization of a spanning subgraph one must delete at least \(\lceil3m/2\rceil\) edges. Deleting \(4m-1\) suffices. If every horizontal edge and every vertical rung is kept, one must instead delete at least \(m(\lfloor m/3\rfloor+1)\) diagonal edges. In particular linear-cost repairs cannot be confined to the diagonal family.

The [compatible visibility tower](https://github.com/eliottcassidy2000/math/commit/a7c24942c6eaa7c18284f3e989a73480deb24be9) distinguishes a locally readable label from the same label carried coherently through a deeper quotient. On the geometric side the [norm-19 obstruction](hadwiger_nelson_mod19_tournament_20261208.md) already shows that keeping every quotient contact cannot be rescued by changing coordinates. Here the retained sidecar is how many independent closed strips still force a nonzero winding, even after breaking edges.

## One deleted edge cannot repair a full two-row band

Use two cyclic rows \(A_i,B_i\), \(i\bmod m\), with horizontal edges on both rows, rungs \(A_iB_i\), and diagonals \(B_iA_{i+1}\). Its \(2m\) elementary triangles form a single cyclic face chain, alternating across diagonals and rungs. Along any surviving interval of this chain the lifted picture agrees with a single lattice isometry: after placing one triangle, the next is forced to use the other intersection of the two unit circles. The distinctness of the two third-vertex labels follows directly from \(m\ge4\). This argument does not assume that the straight-line drawing has no crossings.

* With zero deletions, following the chain once propagates a nonzero translation by \(m\) horizontal units to the same labels.
* Deleting one horizontal edge removes one triangle in the band. The remaining \(2m-1\) consecutive triangles use \(2m+1\) distinct lattice vertices on the ordinary unwrapped strip. Two of them must carry the same band label, again contradicting the forced placement.
* Deleting one rung or diagonal removes two consecutive triangles. The retained \(2m-2\) triangles place all \(2m\) labels, as two rows of \(m\) ordinary consecutive positions each. Both horizontal closing edges are still present, but each would join endpoints at distance \(m-1\).

Thus every band needs at least two of its own edges deleted. There are \(m\) bands in each of the three lattice directions. A given edge lies in two bands parallel to it and one band in each of the other directions. Double-counting gives \(4|D|\ge 6m\) for the deletion set \(D\). For the upper bound, put the \(m^2\) representatives \(i+j\rho\), \(0\le i,j<m\), in the physical plane, where \(\rho=e^{\pi i/3}\). Keep the physical contacts only: there are \(2m(m-1)+(m-1)^2\) of them out of \(3m^2\).

## Diagonals alone cannot carry a cheap repair

If all horizontals and rungs in a band are present, each quadrilateral \(A_i,A_{i+1},B_{i+1},B_i\) has four unit sides and four distinct vertices. It is a rhombus: the two vertices off a chosen diagonal are the two different intersections of its endpoint unit circles. Hence all rungs equal a common unit vector \(u\). Write \(w_i=A_{i+1}-A_i\). A retained diagonal gives \(|w_i-u|=1\), so \(w_i\cdot u=1/2\). An omitted diagonal leaves only \(|w_i|=1\), but \(w_i=-u\) would identify \(B_{i+1}\) with \(A_i\), so \(w_i\cdot u>-1\).

Since \(\sum_i w_i=0\), a band with \(d\) missing diagonals requires \(0>(m-d)/2-d\), hence \(d>m/3\). Each diagonal belongs to just one horizontal band, proving the quadratic lower bound under this restriction.

These are physical edge-retention bounds, not colorability bounds or claims about the optimum coefficient of \(m\). A next test is whether the minimizing deletion sets must form two transverse winding cuts, or whether scattered small cracks can beat a pair of coherent cuts.
