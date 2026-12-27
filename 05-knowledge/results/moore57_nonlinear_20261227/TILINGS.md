# The six-edge cube contains the two Petersen atlases

**PROVED.** The twenty labelled simple graphs with four vertices and three edges arise in one construction. Half index opposite vertex pairs of a dodecahedral section of an edge cube. Their edge complements index a second copy of the same Petersen graph. The section is regular exactly when the two kinds of active three-edge determinant agree. Its regular parameter is $\sqrt5-2$.

We use [the marked trijection](../trijection_four_nodes_three_edges_20261020.md), [the score shells](../camion_busch_gaps_polyhedra_collatz_20261002.md), [the Hodge involution](../../../research/littlewood-hodge-cube-shear-tournament-score-repairs.md), [the three lattice cells](../../../research/platonic-slab-zonotope-score-discriminant-clock.md), [the tree tiles](../../../research/mondrian-zonotope-tournament-tree-tiles-one-four-sixteen.md) and [the two Petersen face atlases](../three_to_five_duality_berggren_platonic_petersen_faces_20261208.md). The calculation here keeps the two projections together and follows the **active edge labels** of a moving section.

## The image and its fibre

Number the vertices of a tetrahedron $0,1,2,3$ with coordinates
$$
 v_i=(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)
$$
in that order. In edge order $01,02,03,12,13,23$ use the matrix with columns $B_{ij}=(v_i-v_j)/2$. Let
$$
 *s=(s_{23},-s_{13},s_{12},s_{03},-s_{02},s_{01}),\quad
 x=Bs/2,\qquad y=B(*s)/2 .
$$
Here $s\in[-1,1]^6$. Its corners are the 64 labelled tournaments. Since $BB^T=4I$ and $B*B^T=0$, the full change of coordinates is orthogonal. The second coordinate parametrizes the fibre over the first. Applying $*$ interchanges them exactly. Ordinary tournament converse negates both.

The $x$ projection is the regular truncated octahedron
$$
 |x_i|\le 2,\qquad \sum_i|x_i|\le3 .
$$
Indeed the projected corners are all permutations and signings of $(2,1,0),(1,1,1),(1,0,0)$ with respective multiplicities $1,2,4$. These give the 24 extreme points, eight cube corners and six octahedral sites. The planes in the display cut precisely the convex hull of the first orbit. The centres of the eight hexagons are $(\pm1,\pm1,\pm1)$ and those of the six squares are $\pm2e_i$.

Now **section** the same cube by $y=t x$. Call the result in $x$ coordinates $Q_t$. The metric there differs from the induced metric by one common scale. By the inverse orthogonal transformation the six constraints are
$$
 |(B+tB*)_e\cdot x|\le2
$$
with $e$ an edge indexing the column. Combining the two constraints per opposite pair gives, for $-1\le t\le1$,
$$
 (1+t)|x_i|+(1-t)|x_{i+1}|\le2
 \quad (i\bmod 3).
$$
Thus $Q_0$ is the rhombic dodecahedron, precisely the hull of the fourteen face centres above. The diagonal and antidiagonal sections $Q_{\pm1}$ are cubes. The FCC and BCC Voronoi cells here occur as a section and a projection up to scale. Their ordinary polars have different combinatorics.

## The interior is dodecahedral

For $0<t<1$ put $u=(1-t)/(1+t)$, $A=1+u$, $C=1-u^2$. Then $Q_t$ has the eight cube corners and the twelve cyclic placements of
$$
 (\pm A,0,\pm C).
$$
To see this, on the supporting plane $x_1+u x_2=A$ one must have $x_1,x_2\ge0$. Put $z=x_2$. The other bounds give $0\le z\le A$ and
$$
 |x_3|\le\min(C+u^2 z,(A-z)/u).
$$
The two lines meet at $(z,|x_3|)=(1,1)$. This gives the five corners $(A,0,\pm C),(1,1,\pm1),(C,A,0)$ of the facet. Cyclic permutation and sign changes exhaust the facets. Negative $t$ reverses cyclic order. As $t$ falls to zero, the pairs $(A,0,\pm C)$ coalesce. As $t$ rises to one, the twelve extra points become cube-edge midpoints and neighbouring pentagons become coplanar.

Compare the edge joining $(A,0,\pm C)$, of length $2C$, with the edge from $(A,0,C)$ to $(1,1,1)$, of length $\sqrt{1+u^2+u^4}$. Equality gives $1-3u^2+u^4=0$. The unique root in $(0,1)$ is $u=\varphi^{-1}$, with $\varphi=(1+\sqrt5)/2$. Then
$$
 A=\varphi,\quad C=\varphi^{-1},\quad t=\varphi^{-3}=\sqrt5-2 .
$$
These are the regular dodecahedron coordinates. Indeed the third edge type from $(1,1,1)$ to $(C,A,0)$ has the same length, and all five facet vertices have the same radius about the origin, hence lie on a circle in the facet. Its polar has the twelve cyclic signed normals $(1,u,0)/A$, a regular icosahedron.

## What the twenty sparse graphs do

In the original trijection a coherent marked carrier fixes $n-1$ orientations. The $\binom{n-1}{2}$ unmarked pairs are free, independently of connectivity. For a marked directed path, directed cycle plus an isolated vertex, or coherent star the remaining choices are tournaments on one fewer label modulo respectively the trivial group, cyclic rotations, or all relabellings with a separate in/out tag. At four vertices the path fixes the full order, so all eight fillings survive. The triangle has rotation group $C_3$ acting on three bits, giving four orbits by Hamming weight. The star leaves either a transitive or a cyclic tournament on its three leaves, with two choices of star direction. This gives **8, 4, 4** marked types. Here we retain the underlying labelled edge sets instead. There are **12 paths, 4 triangles with an isolated vertex, 4 stars**. A disconnected graph is essential.

Write $M=B+tB*$. At every vertex of the section exactly three of the six absolute inequalities are tight. Opposite vertices have the same three-edge set. For $0<t<1$ the ten sets consist of the four stars and one parity of the twelve paths. At $(1,1,1)$ the active set is $01,02,03$. At $(A,0,C)$ it is $02,03,12$. Even relabellings of the tetrahedron, generated by cyclic coordinate shifts and sign changes in two coordinates, give all others. Path parity is the sign of its vertex order, independent of reversal because reversal of four places is even. An odd relabelling negates $t$ since $*$ anticommutes with it, exchanging the two path parities while keeping the star family.

For a three-edge set $F$ the absolute determinants on this interval are as follows. One representative per row suffices by the same symmetries.

| Kind | Representative | $\lvert\det M_F\rvert/2$ | Count |
|---|---|---:|---:|
| Active star | $01,02,03$ | $1+3t^2$ | 4 |
| Active path | $02,03,12$ | $(1-t^2)(1+t)$ | 6 |
| Complementary triangle | $12,13,23$ | $3t+t^3$ | 4 |
| Complementary path | $01,13,23$ | $(1-t^2)(1-t)$ | 6 |

The table follows by expanding the four representative determinants. The first minus the second is $t(t^2+4t-1)$. The third minus the fourth vanishes at the same positive root. Thus **the regular point is detected by the labelled carrier volumes alone**, with common active volume divided by common complementary volume equal to $\varphi$. In particular, the four disconnected triples that were singular at $t=0$ have become full rank.

The other ten sets really do belong to the orthogonal companion. The matrix $N=B*-tB$ has row space perpendicular to that of $M$ and both have the same row norms. The section for $N$ has the active labels obtained by taking opposite edges in the section for $B-tB*$. Opposition carries stars to triangles and preserves path parity, whereas ordinary edge complementation reverses path parity. Thus its active sets are precisely the complements of the ten for $M$. This compares two *collections*. Opposition and complementation disagree on each path.

## A pentagon becomes the degree-three Moore graph

Quotient the twenty vertices by antipodes. The cube corners give four sites $i$ labelled by their star centres. Each extra site is adjacent to exactly two corner sites $i,j$, and all six pairs occur. Name it $[ij]$. In coordinates the zero coordinate of $(A,0,C)$ is the sign that can vary between the two neighbours. Each such point also joins its mate $(A,0,-C)$, which gives the complementary pair. Thus the graph subdivides the six edges of $K_4$ once and adds the three edges joining complementary pairs.

With one new label $\infty$, send $i$ to $\{i,\infty\}$ and $[ij]$ to the complement of $\{i,j\}$ inside the four old labels. Adjacency is disjointness of duads. This is Petersen. Any two distinct nondisjoint duads have exactly one common neighbour, the complement of their union. It has ten vertices, degree three and diameter two. Its twelve pentagons are the degree-two Moore graph $C_5$ realized in twelve ways.

There are two useful incidence readings.

* In the ten active triples, every pair of edge labels occurs twice. There are two pair orbits, meeting and opposite. The four stars and six paths contribute $4\cdot3+6\cdot2=24$ meeting pairs and $6$ opposite pairs, on orbits of sizes 12 and 3. Two blocks intersect in two labels exactly for adjacent sites, since a polyhedral edge shares two constraints and every block has just three such partners. Taking complements preserves intersection sizes. Thus each half is a $2$-$(6,3,2)$ design with the same intersection graph.
* Every pentagon uses exactly two corner sites. With none there is only a matching, with one there are four consecutive pair sites, and three independent sites do not fit on a pentagon. Hence each pentagon has form
$$
 i,\ [ij],\ j,\ [jl],\ [ik],\ i .
$$
Its pair sites give the path $k-i-j-l$ and each path gives one pentagon. At a face the central site $[ij]$ has active triple $il,ij,jk$, of **opposite** parity to the path read on the boundary. For example $x_1+u x_2=A$ has boundary path $2-0-3-1$ and its central pair site $[03]$ carries $01,03,23$. Symmetry gives the rest. Consequently the two signs of $t$ select the two six-face atlases. On the displayed facet the middle edge is $03$, the index of its tight inequality. By symmetry this holds on every facet. Its sign orients the edge from lower to higher label at positive sign and in reverse at negative sign. Together the two signs give **all 24 directed Hamiltonian paths**, with no ordering of the isolated vertex supplied or needed.

## The three plane tilings and the five markings

For a three-edge set $F$, the two coordinate maps restricted to $F$ have ranks
$$
 \begin{array}{c|ccc}
 F&\text{triangle and solo}&\text{path}&\text{star}\\\hline
 (\operatorname{rank}B_F,\operatorname{rank}(B*)_F)&(2,3)&(3,3)&(3,2).
 \end{array}
$$
The first rank is four minus the number of components by the incidence matrix. For the second, take opposite edges first. On the path, the two end edges are disjoint, so their two equal-length vectors are orthogonal. They give a square lattice and the other projection gives the same lattice up to signs and interchange. Its dual cellulation is a translated square grid.

In either rank-two chart orient the three vectors $a,b,c$ around the corresponding triangle. Then $a+b+c=0$, lengths are equal and angles are $120^\circ$. The map from the integer three-cube lattice to their plane sends $h$ to $h_1a+h_2b+h_3c$. The fibre direction is $(1,1,1)$, so the sum of coordinates mod 3 is well-defined on its image $L$. In particular the affine equation $h_1+h_2+h_3-1=0$ selects precisely one lift of each point in residue 1. The parallel layer of sum $-1$ does the same for residue 2.

The sum-zero layer maps to $M=\langle a-b,b-c\rangle$, of index three in $L$. Its nearest-neighbour triangulation and the graph on $L\setminus M$ with unit steps $\pm a,\pm b,\pm c$ (units in their common length) are **exact planar duals**. The six points $\pm a,\pm b,\pm c$ form the regular hexagonal Voronoi cell's vertices at 0 for $M$, by bisecting its six shortest vectors. Translate by $M$. Each of the other two residues supplies alternate vertices. The same six points and 0 twice are the eight images of $\{0,1\}^3$. The disconnected triangle-plus-solo supplies exactly this rank-two image in the first chart.

With the convention that the rank loss in the first chart names the centre lattice and rank loss in the second names its dual, exchanging the image and fibre charts swaps triangles with hexagons and preserves squares. The convention matters. A bare exchange of coordinates is a linear map and cannot turn a vertex of valency six into one of valency three. It exchanges the chart carrying the rank loss. The planar dual is the incidence operation just specified.

For the regular symbols $\{p,q\}$, planar equality is $(p-2)(q-2)=4$ and spherical positivity is $(p-2)(q-2)<4$. Sorting by the sign of $q-p$ gives the three rows below. The solid representatives now occur in a common construction.

| Plane | Positive curvature | Construction |
|---|---|---|
| Triangular | octahedron, icosahedron | polars of the cube and the regular interior section |
| Square | tetrahedron | alternating four cube corners $v_i$ |
| Hexagonal | cube, dodecahedron | $Q_1$ and $Q_{\sqrt5-2}$ |

Polarity is the ordinary section/projection relation $(K\cap W)^\circ=\operatorname{proj}_W(K^\circ)$ for a centred polytope and a linear subspace, taking the polar in $W$. The polar in $W$ of the projected body is $K\cap W$ by the defining inequalities, proving the identity by taking polars again. Thus the triangular row uses projections of the reciprocal six-dimensional cross-polytope. Merely interchanging $x,y$ takes the slope to its reciprocal and does not by itself perform polarity.

Finally mark a pentagon by its path $k-i-j-l$. Root it at $[ij]=\{k,l\}$ in the duad model. Label each Petersen edge by the unique symbol absent from the union of its endpoint duads. The two pentagon edges at the root omit $j,i$, and its third edge omits $\infty$. Over the entire pentagon all five labels occur once. The reflection $(i\,j)(k\,l)$ fixes $\infty$ and exchanges the other four labels in two pairs. Send $k$ to $i$, $l$ to $j$ and fix $i,j,\infty$. This gives the promised equivariant $2|1|2$ map to the three root colours, using the end edges of the marked path. Reversing the path gives the same map. The fixed colour is the extra edge at the cubic root. The two flanks are completed along the degree-two pentagon.

An actual converse realization is the [five nontransitive, non-strong tournaments at order five](../../../research/lagrange-fcc-slab-five-tournament-branches-duality-towers.md). With $C$ the directed triangle and $R$ the strong four-vertex tournament, their ordered component lists are $1+C+1$ fixed, $C+1+1\leftrightarrow1+1+C$ and $R+1\leftrightarrow1+R$. These are the three converse orbits and five directed classes. Labelling the two pairs by the two colour pairs requires one choice of alignment. This identifies the involutions, without asserting that the tournaments have the edges of Petersen. Neither the cube nor these five labels establish existence or nonexistence of a degree-57 Moore graph.

**FINITE-EXACT.** Run `python3 -B check_tilings.py` in this directory. It checks the 64 corner reports, all twenty determinant polynomials and every signed triple intersection at the two rational test sections $t=\pm1/3$. It verifies the design parameters, the Moore property and the partition of the twelve paths by the two face atlases. The proof above handles the full open intervals.
