# Sparse Petersen deficits cannot survive all overlapping roots

Conditional on a degree-57 Moore graph G. This extends the [all-root wedge tests](../moore57_overlapping_petersen_votes_20261202/README.md), the [hexagon deficit ledger](../moore_heptagon_petersen_deficit_20261127/README.md), and the [published Petersen upper bound](https://ajc.maths.uq.edu.au/pdf/93/ajc_v93_p060.pdf). The maximum deck is still open. The new bound rules out **the first 54 integer totals below the maximum** and supplies a second, labelled gluing test.

## A deficit needs at least 325 pentagons on 36 vertices

Write \(f(C)\) for the number of Petersen completions of a pentagon C; \(0\le f(C)\le55\). Let \(\mathcal S\) be the deficient pentagons \(f(C)<55\), and H the union of their edges, with no isolates. Assume \(\mathcal S\ne\varnothing\). Between the two degree-56 lists of other neighbors of any edge uv, a cell \((x,y)\) names the unique pentagon completing the 3-path \(x-u-v-y\). Mark those in \(\mathcal S\). Each occupied line is a wedge used by a deficient pentagon, so it has at least four marks. In particular every vertex of H has degree at least five. At vertex v form a graph on its H-neighbors whose edges name active wedges centered at v. It has minimum degree at least four, from the occupied lines of those edge arrays. Thus at least \(8\deg_H(v)\) deficient pentagons pass through v: there are at least \(2\deg_H(v)\) active wedges, each with at least four different pentagons.

Define \(D_v=\sum_{C\ni v}(55-f(C))\). It is a multiple of six: the total number \(89,376\) of pentagons through v is divisible by six, and each Petersen through v contributes six such pentagons. A deficient pentagon has \(f\le53\) by the [single-wedge obstruction](../moore57_overlapping_petersen_votes_20261202/README.md). Therefore \(D_v\ge16\deg_H(v)\), with rounded floors 84, 96, 114 for degrees 5, 6, 7.

### Additional propagation from degree five

Every deficient pentagon through a degree-five vertex v has **exactly** 53 completions. Indeed take v as a tip of a wedge in that pentagon. There are only four available H-edges continuing past v, so the wedge has exactly four deficient pentagons, all of count 53. Consequently the number of deficient pentagons through v is divisible by three.

A wedge whose deficient pentagons all have count 53 cannot have **exactly five** deficiencies. Its deficit graph is 2-regular on the deficient slots, so with five it is one odd cycle. Each direction around that cycle would have to be a bad cycle of a different transport color. A color uses an even number of bad slots (all other slots are transpositions), a contradiction. Thus for a wedge centered at degree-five v, if either tip has degree at most six, the active count is exactly four: that tip bounds the count by five and all counts in the wedge are 53. In particular if at most one neighbor of v has degree at least seven, every one of its ten wedges is active (the active-wedge graph has minimum degree four) and contributes exactly four pentagons. This would give 40, not a multiple of three. **Each degree-five vertex therefore has at least two neighbors of degree at least seven.**

### The minimum size and total gap

Let \(n=|V(H)|\). Girth at least five gives \(n\ge1+\sum_{y\sim v}\deg_H(y)\) by counting the distinct distance-two routes at v. If \(n\le35\), maximum degree is at most six and the preceding rule forbids degree five. But minimum degree six then forces at least 37 vertices. Thus \(n\ge36\).

For \(36\le n\le38\), maximum degree is at most seven. If it is at most six, minimum degree is six and \(n\ge37\), already giving at least \(48n/5\) deficient pentagons and total deficit at least \(96n\). Otherwise let h count the degree-seven vertices. The radius-two bound shows each of them has at least \(43-n\) degree-five neighbors, since the excess above seven neighbors of degree five is at most \(n-36\). Each such low-degree neighbor sees at least two high vertices. Any two high vertices share at most one common neighbor. For a low vertex with t high neighbors, \(\binom t2\ge t/2\). Summing gives \(\binom h2\ge h(43-n)/2\), so \(h\ge44-n\). On the remaining vertices use the floors 84 for \(D_v\) and 42 for the rooted number of deficient pentagons (degree-five divisibility, or \(8\deg_H(v)\) for higher degree). Hence
\[
 \sum_v D_v\ge84n+30(44-n),\qquad
 5|\mathcal S|\ge42n+14(44-n).
\]
For \(n\ge39\) the floors give at least \(84n+12\) and \(42n+6\): H cannot have all degrees five. This proves the uniform lower bounds \(\sum_vD_v\ge3264\) and \(|\mathcal S|\ge325\).

Each Petersen is counted 12 times over pentagons, and each pentagon has five roots. If P counts induced Petersen copies, the exact ledger is \(\sum_vD_v=60(266,266,000-P)\). Therefore either \(P=266,266,000\) or
\[
 P\le\mathbf{266,265,945}.
\]
This refines the initial 44-copy floor from the occupied rows alone. Neither condition settles the maximal case or produces a Moore witness.

## A labelled cubic gluing test on the uncompleted hexagons

Call a hexagon exposed if it has no Petersen completion. Label its six vertices \(x_i,y_i\) for \(i=0,1,2\) so the cycle edges are \(x_i-y_j\) for \(i\ne j\). Let \(p_i\) be the unique common neighbor of \(x_i,y_i\) and \(t_i\) the unique common neighbor of \(p_j,p_k\) for the other two indices. The p's are distinct, independent and have no other contacts on the hexagon (each prohibited contact would give a triangle or square). The \(t_i\) are distinct and outside the nine sites, and cannot see the hexagon: each hexagon vertex either sees one of \(p_j,p_k\), giving a triangle, or reaches one in two edges, giving a square. Coinciding t's or a contact \(t_i-p_i\) would give the missing Petersen completion.

For each i the induced ten sites form Petersen minus the edge \(t_i-p_i\). The second exposed hexagon in this tile replaces \(x_i,y_i\) by \(p_j,p_k\). To see that it is exposed, its three antipodal common neighbors are \(x_i,y_i,t_i\). Any sixth-layer closure vertex would have to be \(p_i\), which misses \(t_i\). This move reverses itself. The three neighbors are different, each agrees with the original in four sites, and the replay checks that the tile has exactly two hexagons that it exposes internally. Define a graph on all exposed hexagons using these tile moves. It is cubic.

Its girth is at least eight. The two nonreturning children at depth two in branch i are
\[
 U_i=\{y_j,y_k,p_j,p_k,x_i,t_i\},\quad V_i=\{x_j,x_k,p_j,p_k,y_i,t_i\}.
\]
Let \(q_i\) and \(r_i\) be the unique common neighbors of \(t_i,x_i\) and \(t_i,y_i\), respectively. They are new and all six are distinct: the t's see no vertex of the initial hexagon, and their possible contacts with the p's cannot supply these pairs. Any common q/r serving two different x/y sites would make a triangle if those sites are adjacent, or a second common neighbor if they are not. The breadth-first children of \(U_i\) are \(\{p_j,y_k,t_i,x_i,x_j,q_i\}\) and its version exchanging j,k; the children of \(V_i\) exchange x and y and use \(r_i\). These follow by taking antipodal common neighbors in the child hexagon and applying the same replacement rule. The exact symbolic check verifies 22 distinct sets through depth three and intersections of size at most three among the depth-three sets. An edge would require intersection size four. This rules out every cycle of length ≤7, at every starting hexagon.

Thus each nonempty component contains at least \(2(1+2+4+8)=30\) hexagons by expanding from the ends of an edge. Using the [exact hexagon counts](../moore_heptagon_petersen_deficit_20261127/README.md), the cubic graph has \(10(266,266,000-P)\) vertices and \(15(266,266,000-P)\) edges. The new deficit floor already gives at least 550 vertices when it is nonempty. The cubic rule is useful for a different reason: a proposed shared-interface construction that exposes one hexagon must also supply its prescribed neighbors on the **same labels**, with no early collision. It is not enough to allocate a number of tiles without those contacts.

Replay: node replay.js checks the integer floors, the Petersen-minus-edge control and the complete symbolic breadth-first certificate at radius three.
