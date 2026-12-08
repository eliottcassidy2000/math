# One center, two flanks: 3→5 on Berggren, Platonic symbols, and Petersen face atlases

This follows the earlier [five insertion slots and three converse classes](hamilton_insertion_berggren_three_five_20261201/README.md), [Berggren 27-word study](berggren_27_catalan_petersen_closure_20261208/README.md), [Petersen quotient and Pythagorean Gram chart](erdos50_star_moore_platonic_20261207/MOORE-PLATONIC.md), and [the six midpoint layers/15 matchings](marked_pair_quintic_resolvent_six_layers_fermat_platonic_20261208.md).

## Exact five-to-three forgetful map on regular geometry

The Euclidean symbols are \((3,6),(4,4),(6,3)\). Attach signed data by remembering whether the second entry is larger, equal, or smaller. Planar duality exchanges the flanks and fixes the square class. The Platonic symbols are obtained from the integer inequality \((p-2)(q-2)<4\), with \(p,q\ge3\). The unique map to the flat list that preserves the sign of \(q-p\) is:
\[
\begin{array}{c|c}
\text{flat} & \text{spherical fiber}\\\hline
(3,6)&(3,4),(3,5)\\
(4,4)&(3,3)\\
(6,3)&(4,3),(5,3)
\end{array}
\]
The fixed center becomes the self-dual tetrahedron. The two flanks split into octahedron/icosahedron and cube/dodecahedron; duality exchanges the two fibers, matching octahedron to cube and icosahedron to dodecahedron. This is an exact duality-preserving classification, **not** a geometric deformation of the square grid into tetrahedra. In the tournament example the involution acts on fixed-spine insertion gaps: center \(2\) fixed, \(1\leftrightarrow3\), \(0\leftrightarrow4\). These are identical involution types on the three coarse and five fine labels; legality of paths and curvature are different constraints.

The right-triangle Gram chart makes the relationship with Pythagoras exact: the \((2,p,q)\) determinant is \(1-u^2-v^2\) at \(u=\cos(\pi/p),v=\cos(\pi/q)\). Flat triples give \((1/2,\sqrt3/2),(1/\sqrt2,1/\sqrt2),(\sqrt3/2,1/2)\) on the circular boundary. The five spherical possibilities lie strictly inside. Primitive Pythagorean ratios give all positive rational points on the same boundary, not the three crystallographic samples (none of those samples has both coordinates rational). Finiteness comes from the integer angle parameters, not from a tree of rational Pythagorean points stopping.

## The actual leg-swap conjugates the whole ternary tree

Take Euclid parameters \(m>n>0\), coprime, with slope \(t=m/n\). Retain the direction of the legs by allowing both parity sheets: opposite-parity parameters are normalized normally; for two odd parameters divide the raw triple by two. In slope coordinates the three Berggren moves are
\[
A(t)=2-1/t,\quad B(t)=2+1/t,\quad C(t)=t+2,
\]
with disjoint ranges \((1,2),(2,3),(3,\infty)\). Now set
\[
J(t)=\frac{t+1}{t-1}.
\]
Its parameter map \((m,n)\mapsto(m+n,m-n)\) doubles and swaps the legs of the raw triangle before clearing a common factor. It exchanges the parity sheets, carrying root \(2/1\) to \(3/1\) (the same 3–4–5 triangle with leg roles reversed). Direct matrix multiplication gives
\[
JAJ=C,\qquad JBJ=B,\qquad JCJ=A.
\]
Thus the identity holds on every word: conjugating the root-to-node computation simply interchanges letters A and C and leaves B unchanged. On the opposite-parity sheet the three inverse branch ranges recover the parent; on the other sheet the conjugacy carries the same rooted tree, with no additional choices. The middle is fixed **as a branch**, not pointwise; the only real fixed slope in the chamber is \(1+\sqrt2\), irrational. Modulo an odd prime the matrix still squares projectively to the identity, with fixed slopes precisely when 2 is a square; for example it has no fixed projective address mod 5. This is not the older finite five-column sign reflection, which fixes its center.

A concrete five-chamber refinement, proposed as a model rather than derived from curvature, keeps \((2,3)\) intact and cuts the outer arms at \(\varphi\) and \(\varphi^3\), which obey \(J(\varphi)=\varphi^3\). The first cut is uniquely selected on \(1<t<2\) by equating two operations on the parameter, leg-swap \(J(t)\) and the scalar cubic \(t^3\):
\[
(t-1)(t^3-J(t))=(t^2-t-1)(t^2+1).
\]
The other cut is its mirror. This reuses the golden trace \(\operatorname{Tr}(\varphi^3)=4\), but scalar cubing a slope is not cubing the normalized Gaussian point. The five chambers and the five solids have the same signed refinement; the proposed golden thresholds are not needed to prove the Platonic classification.

## Petersen: one graph, two six-pentagon atlases

The known dodecahedral graph \(G(10,2)\) projects to Petersen \(G(5,2)\) under reduction of both indices mod 5; this is the antipodal quotient. It is a local two-sheeted cover, not just a fit of 20 vertices to ten. The dual antipodal icosahedral graph is \(K_6\). Here is the label-level bridge to the recent six-midpoint construction:

- Petersen vertices are the ten two-subsets of five labels. Its edges are precisely the 15 ways to mark one leftover label and pair the other four. The two marked tournament arcs are thus an actual Petersen edge exactly when they are disjoint.
- The six midpoint layers are the six order-five cyclic subgroups of \(A_5\). On a cyclic order with those labels, the five perimeter duads give one pentagon in Petersen (step two between disjoint perimeter edges), and the five diagonals give another pentagon (step one between disjoint diagonals). A multiplier \(j\mapsto2j\), odd as a permutation, exchanges them. These two pentagons represent the same cyclic subgroup but different choices of face atlas.
- Petersen has exactly 12 pentagons. Each unoriented length-two path \(a-b-c\) is in exactly two: take either neighbor of \(a\) other than \(b\); it has a unique common neighbor with \(c\) by the Petersen Moore property, and girth five rules out all coincidences. There are 30 such length-two paths, yielding \(30\cdot2/5=12\).
- A perimeter pentagon has stabilizer \(D_5\) in \(S_5\) (its five original duads recover the five-label cycle), and \(D_5\subset A_5\). Therefore \(A_5\) splits the 12 pentagons into two sixes, exchanged by every odd relabeling. Each six gives a closed atlas: the stabilizer of a Petersen vertex permutes its three incident edges as \(S_3\), so \(A_5\) acts transitively on the 30 possible turns; each six has exactly 30 corners, using each turn once. Consequently links are circles and each edge has two faces. The Euler characteristic is \(10-15+6=1\), the projective plane. The orientable double is the twelve-face spherical dodecahedral map. The two atlases are isomorphic after odd relabeling but not identical as labeled face sets.
- In either atlas each pair of faces has one common edge: the action is doubly transitive on the six faces, and each of the 15 edges is in two faces. Each face has a cyclic-group label, but its boundary is **not** the corresponding midpoint layer. Its five marked edges use two perimeter duads or two diagonal duads, whereas the five midpoint marks use one of each.
- **Three different equivariant edge maps.** The midpoint incidence and the two face atlases give three bijections from the edges of the same K6 of cyclic-group labels to the 15 marked edges of Petersen. They are distinct because, at every group label, the three incident sets just described are disjoint. The comparison permutations form a group of order three: an A5-equivariant map of the transitive 15-mark set is determined by the image of one mark, which must be fixed by its V4 stabilizer. That stabilizer fixes precisely the three pairings with the same singleton and no others. Thus the three maps differ by rotating the three pairings at each fixed singleton. The two geometric quotient atlases and the arithmetic midpoint layout are related by this three-way permutation, not by equality of their crossings.

## Why the Platonic route stops at the cubic Moore graph

For the diameter-two [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) parameters a degree-\(d\) Moore graph has \(V=d^2+1,\ E=dV/2\), girth five. In a cellular embedding each facial walk has length at least five (no immediate backtracking at degree at least two), so \(F\le 2E/5\) and
\[
\chi\le (d^2+1)(1-3d/10),
\]
with equality when every face is pentagonal. At \(d=3\), the bound is 1, attained by the Petersen projective atlases above. At \(d=7\) the bound is \(-55\); at hypothetical \(d=57\) it is \(-52325\). Hence the higher diameter-two Moore degrees cannot use the same spherical or projective closure, whether or not one can find a pentagonal embedding on a higher-genus surface. Degree two allows odd cycles at arbitrary diameter (at fixed diameter two just \(C_5\)); ternary branching of arithmetic addresses is not graph degree or Euclidean dimension. This is an obstruction to a particular *geometric route*, not to existence of a degree-57 graph.
