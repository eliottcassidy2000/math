# Every polynomial carry ending at 57, and the first collision at 87

**PROVED with FINITE-EXACT inventories.** Tournament orders are unrestricted. The number 57 in this statement counts Hamiltonian paths. It is a separate variable from graph degree.

* A single physical carry ending at height 57 is possible in exactly one way at the polynomial level. It starts at 115.
* No chain of two or more physical carries ends at 57. If only the two endpoints must be physical, there is exactly **one additional possibility**. It takes three steps from 459 through two impossible polynomials.
* No positive number of carries with physical endpoints ends at 29 or 35.
* On all tournaments through height 255 the readings $H=Z(2)$ and $Z(56)\bmod71$ first collide on different polynomials at **87**. The collision changes whether a physical carry exists. Adding $Z(14)\bmod71$ separates all 1,360 polynomials through 255. This is the other root of the same level-11 polynomial.

## Below twice the triangle minimum

Suppose a tournament contains $k\ge1$ vertex-disjoint directed triangles. If $H<2\cdot3^k$, its entire packing polynomial is one of
$$
 (1+z)^k,\qquad(1+2z)(1+z)^{k-1},\qquad
 (1+6z+z^2)(1+z)^{k-2},
$$
omitting the third option at $k=1$. All applicable possibilities occur. This strengthens the [earlier first gap](../../../research/torus-56-moore.md#physical-polynomial-versus-physical-value).

**Proof.** Fix the $k$ triangles. The baseline packings contribute $3^k$ at two. Each additional individual odd cycle touching $r$ fixed triangles contributes another $2\cdot3^{k-r}$ by choosing arbitrary untouched triangles. Contributions counted this way for distinct extra cycles are disjoint, since each uses exactly one extra cycle.

An outsider seeing one triangle nonuniformly gives a new mixed triangle on their four vertices, costing $2\cdot3^{k-1}$. Two such incidences already exceed the budget. A pair of triangles with nonuniform cross edges has height at least 17 on its six vertices by the [510 masks](check_heights.py). Below 18 its only profile is $1+6z+z^2$, hence it supplies four extra cycles, each meeting both triangles. Its cost above baseline is at least $8\cdot3^{k-2}$. Counting individual cycles, two mixed pairs or one mixed pair and an outsider incidence are impossible. This uses disjoint lists of extra cycles even when the two pairs share a triangle.

Thus there is at most one exceptional group, either a triangle and its mixed outsider or two triangles with mixed cross edges. The former has profile $1+2z$ by the two cyclic triples on the four vertices. The latter must have the profile just given since its local height multiplied by $3^{k-2}$ cannot reach the threshold. Every fixed triangle outside this group is a module, meaning that each other vertex sees it uniformly.

Call the group size in fixed triangles $j=0,1,2$, allowing the empty case. If there were a triangle outside the listed internal triangles (including all triangles inside the exceptional group in the list), let $r$ count the ordinary modules it meets. It uses just one vertex of each such module. Independent replacement in those modules gives $3^r$ distinct extra triangles, touching at most $r+j$ fixed triangles apiece. They add at least $2\cdot3^{k-j}$ beyond the current totals $3^k,5\cdot3^{k-1},17\cdot3^{k-2}$ respectively, exceeding the threshold in every case. Hence there are no other triangles.

Each exceptional group is strongly connected. If a vertex outside it saw it nonuniformly, some directed edge between the two parts of that group would give a triangle through the vertex. Thus this group too is a module. Contract the modules, retaining the other vertices as singletons. A triangle in the quotient would lift to a forbidden triangle. The quotient is therefore transitive and all cycles are internal. Multiplying the local profiles gives exactly the list. The local tournaments and ordinal sums realize every listed profile.

## All depths at the three targets

A carry on a nonlinear polynomial lowers degree by one. A physical polynomial of degree $k$ supplies $k$ disjoint triangles since each longer odd cycle contains a triangle among its vertices. For a nonlinear target of height $t$ and degree $m$, a source $d$ carries above it therefore satisfies
$$
            (t-1)2^d<H<(t+1)2^d,\qquad H\ge3^{d+m}.
$$
The interval follows by iterating the two signed children. All the target profiles at 29, 35 and 57 have degree two by the inventory below.

| Target | Depths settled by enumeration through height 255 | Further possibilities |
|---:|---|---|
| 29 | 1 through 3, none | At depth 4 already $3^6>30\cdot16$ |
| 35 | 1 and 2, none | At depth 3 the interval $(272,288)$ misses all three low profiles for $k=5$. At depth 4 already $3^6>36\cdot16$ |
| 57 | 1 with a single pair, 2 with none | Use the classification at depths 3 and 4. At depth 5 already $3^7>58\cdot32$ |

For 57 the depth-four interval $(896,928)$ misses the three profiles for $k=6$. At depth three the interval $(448,464)$ leaves exactly $17\cdot27=459$. The complete alternatives in coefficient order are
$$
\begin{aligned}
   (1,11,19,2)&\longmapsto(1,24,2),\\
   (1,9,22,22,9,1)&\longmapsto(1,26,22,9,1)
       \longmapsto(1,35,9,1)\longmapsto(1,26,1).
\end{aligned}
$$
The second line starts with $(1+6z+z^2)(1+z)^3$. Its heights are 459, 229, 115 and 57. Both intermediate polynomials are absent from the complete inventory, even though both intermediate heights occur. In particular the physical 115 on the first line cannot replace the intervening 115 on the second line. The inventory also gives no one-step physical carry ending at 71.

## The missing coefficient in the level-11 test

Use $Z\bmod(z^2+z+3,71)$ as a polynomial reading. Since the two roots are 56 and 14, this is just a pair of field elements. The [six-site calculation](SIX.md) showed why a single extra reading suffices there. At the first all-order failure take
$$
 A=(1+z)(1+12z+z^2),\qquad B=1+43z .
$$
The first is an ordinal sum of a triangle and six-site mask 154 from [the table](check_six.out). For the second use the eight outgoing bit masks $(16,5,17,7,170,79,31,111)$ in vertex order starting with bit zero. The collision has the exact cause
$$
                   A-B=z(z-2)(z+15).
$$
In particular both agree even over the integers at $-15$, the negative of the Moore eigenvalue separation. At $56=-15\bmod71$ both give 66. At the other root they give 8 and 35. Their carries are $1+19z+z^2$ and $1+21z$. The former is physical and the latter is impossible at height 43 by the [incoming all-order result](../../../research/torus-56-moore.md). The distinction is invisible to both the original height and a single field reading. No graph is assumed here.

## Quantifiers and reproduction

The [inventory method](../../../research/torus-56-moore.md#physical-polynomial-versus-physical-value) uses [THM-1370, strong deletion and insertion](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) and [THM-4744, strong inventories](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md). Run `python3 -B check_heights.py`. It calls the [shared strong tournament generator](../../../04-computation/experiments/torus_56_moore.py) with the increased height cap 255. Every strong tournament above order three has a strong parent under one deletion, and insertion cannot decrease the Hamiltonian count. The last nonempty order is eleven, with 31 classes, followed by an empty order. Ordinal products account for every possible strong component factorization. [Recorded output](check_heights.out).

Through height 43 there is also a short outgoing classification. A carry fails exactly at the four heights $13,15,41,43$ or the particular polynomial $(1+z)^3$ at 27. Indeed by the low-profile theorem degree three or higher in this range gives only $(1+z)^3$, excluded by [the quadratic test](CARRY.md). At smaller degree the output is constant or linear and the [six-site witnesses](SIX.md) cover every coefficient up to ten except three and ten. No claim about separation of signatures beyond height 255 is needed.
