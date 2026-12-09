# One fixed, two dual pairs: the cube frame, tournament ports, and the Pollock split

This continues the [Paley–Moore seven-link and pyramidal congruences](paley27_moore_seven_pyramidal_pollock_20261209.md), the [Mazur cusp and tournament dictionary](mazur_cusp_tournament_complexity_dictionary_20261209.md), and the [tournament correspondence surface](tournament_f1_correspondence_surface_20261209.md). [Exact replay](../../04-computation/platonic_ternary_split_and_ogg_replay_20261209.js) checks the five polynomial identities, port records, tested congruences and the supersingular pair counts up to 101.

## 1. There are exactly two duality-respecting kinds of 3→5

A Schläfli flag \((p,q)\) means \(p\)-sided faces and \(q\) faces at each vertex. Its right flag-triangle has angles \(\pi/2,\pi/p,\pi/q\). The excess \(\pi(1/p+1/q-1/2)\) is zero on the triangular, square and hexagonal tilings \((3,6),(4,4),(6,3)\). Positive excess gives
\[
(3,3),\quad(3,4)\leftrightarrow(4,3),\quad(3,5)\leftrightarrow(5,3)
\]
for tetrahedron, octahedron↔cube and icosahedron↔dodecahedron. Duality transposes the two flag parameters.

To make “3→5” precise, take a surjective specialization map from the five spherical flags to the three Euclidean flags that commutes with transposition. The fixed tetrahedron must map to the fixed square; the triangular and hexagonal fibers have equal nonzero size. A solid dual pair either maps entirely to the square or contributes one object to each of the other two fibers. There are exactly two kinds:

- **Fixed point stays single, both tilted ends split.** Square receives the tetrahedron. Triangle receives octahedron and icosahedron, by keeping \(p=3\); hexagon receives the duals cube and dodecahedron, by keeping \(q=3\). This is the flag-axis specialization.
- **Fixed point has three children.** Use the nearest Euclidean flag in the integer \(\ell^1\) distance on \((p,q)\). The unique nearest choices send tetrahedron, octahedron and cube to the square; icosahedron to triangle; dodecahedron to hexagon. For the square, reduce either one or both of its \(4\)'s to \(3\).

With names fixed there are four maps of each kind: in the first either orientation for each pair, in the second a choice of the pair retained at the square and a choice of orientation for the other. These two natural maps give both meanings of the proposed split; a duality-equivariant operation alone does not choose one.

Equivalently, keep the three triangular-faced spherical flags \((3,b)\) with \(b=3,4,5\). Complete each by its transpose. One completes to itself and the other two split into dual pairs. This is a three-seed **orbit** model; its three seeds are not literally the three flat tilings. The flag-axis map above links the two assertions without confusing them.

## 2. The cube as a frame and the exact tournament model

On the cube \(K=[-1,1]^3\), the parity condition \(xyz=1\) on the corners selects a tetrahedron; the other parity gives its polar up to scale. The six face normals are the vertices of the polar octahedron. The four body diagonals of the cube are another concrete \(1+3\): mark one as the parent, and rotations fixing its orientation cycle the other three. Indeed, the rotational cube group is \(S_4\) on the four diagonals, and the stabilizer of an **oriented** diagonal has order 3. Marking one face of the tetrahedron gives the same three-cycle on the other faces.

The golden pair fits this very same coordinate frame, with no assertion that a cube and an icosahedron have the same edges. Set \(\phi^2=\phi+1\). Put the vertices of the icosahedron at the signed cyclic permutations of \((0,1,\phi)\). Its dodecahedral polar, scaled to support threshold \(\phi^2\), consists of all cube corners together with signed cyclic permutations of \((\phi^{-1},0,\phi)\). For example \((1,1,1)\) attains support \(\phi^2\) on three icosahedron vertices; so does \((\phi^{-1},0,\phi)\). Sign changes and cyclic coordinate permutations give eight facets of the first kind and twelve of the second, accounting for the twenty icosahedral faces. Thus the cube is literally inscribed in the dual dodecahedron and organizes the other pair by normals. The cube frame makes a parent/three-children chart; it does not furnish a rotation that permutes different solid species.

**Tournament version.** Keep an unpointed directed triangle as the one self-converse object. For the other four objects add a marked root to a directed triangle and let \(r\in\{0,1,2,3\}\) count its outgoing arcs to the children. The marked isomorphism class is determined by \(r\), because rotating the triangle acts transitively on its one- and two-element subsets. Converse fixes the first object and acts on the four rooted objects by \(r\mapsto3-r\).

| Solid label | Tournament chart | All Hamilton paths | Paths starting/ending at root |
|---|---|---:|---|
| tetrahedron | bare directed triangle | 3 | not pointed |
| cube | sink root, \(r=0\) | 3 | \(0,3\) |
| octahedron | source root, \(r=3\) | 3 | \(3,0\) |
| icosahedron | \(r=1\) | 5 | \(1,2\) |
| dodecahedron | \(r=2\) | 5 | \(2,1\) |

For a particular beginning or end at the root, every legal adjacent child determines exactly one traversal of the triangle, giving the port pairs \((r,3-r)\). The two middle roots yield two cyclic triples, and the two extreme roots yield one, so the ordinary count is 5 or 3. The two middle objects become isomorphic when the root is forgotten. This is why **pointed** tournament structure is needed to realize five; the count alone cannot distinguish the two members of either dual pair.

## 3. The solid numbers have a marked ternary split, and a mixed theorem

Write \(T_n=\binom{n+2}{3}\), taking \(T_{-1}=T_0=0\). If \(P_m(n)\) sums the first \(n\) ordinary \(m\)-gonal numbers, then \(P_m(n)=T_n+(m-3)T_{n-1}\); hence both the polygonal and simplex constructions use the same shift basis. For the standard icosahedral and dodecahedral number conventions see [Basak, Dong, Saettone and Zaharescu](https://doi.org/10.1093/imrn/rnaf180).

| Family | Polynomial | Coefficients on \(T_n,T_{n-1},T_{n-2}\) | Summands for all powers of 3 | Summands for all moduli |
|---|---|---|---:|---:|
| tetrahedra | \(n(n+1)(n+2)/6\) | \(1,0,0\) | 1 | 2 |
| cubes | \(n^3\) | \(1,4,1\) | 4 | 4 |
| octahedra | \((2n^3+n)/3\) | \(1,2,1\) | 1 | 2 |
| icosahedra | \((5n^3-5n^2+2n)/2\) | \(1,8,6\) | 2 | 2 |
| dodecahedra | \((9n^3-9n^2+2n)/2\) | \(1,16,10\) | 1 | 2 |

The identities follow by expanding the shifts. In particular octahedra are \(P_4(n)+P_4(n-1)\) and cubes exceed octahedra by exactly \(2T_{n-1}\). The dodecahedral and icosahedral coefficients differ by \((0,8,4)\). These are exact shifts, not identities between dual polyhedra.

**At 3.** Tetrahedra use the chart \(n+1=3u\), where \(T_n=(9u^3-u)/2\), and octahedra use \(n=3u\), where the polynomial is \(18u^3+u\); both lift bijectively. Dodecahedra reduce to \(n\) mod 3 with derivative \(1\). Icosahedra have image \(\{0,1\}\) mod 3, with regular preimages \(n=0,1\); these give both full residue classes at all powers. Two sums cover, but one misses 2. Cubes have image \(\{0,1,-1\}\) mod 9, so three miss 4 and 5. Every value congruent to \(\pm1\) mod 9 is a cube in \(\mathbb Z_3\): substitute \(x=\pm1+3u\) and divide \(x^3-(\pm1)\) by 9 to obtain a polynomial with unit linear coefficient and higher coefficients divisible by 3. Every class mod 9 is a sum of at most four members of \(\{0,1,-1\}\), with at least one unit member available even for class 0 (use \(1,-1\)). Lift through that summand.

Thus the user's three-adic split is exact. In the cube-hidden picture, **icosahedral is the marked noncube** (it needs 2), and its three arithmetic children are tetrahedral, octahedral and dodecahedral (all need 1). Each nontrivial dual pair has a one-summand arm and a costlier arm, with excesses 3 and 1. Converse preserves unpointed Hamilton-path counts, so those excesses cannot be inferred from the counts alone.

**Every mixed pair except cube–cube is universal for congruences.** More precisely, take one term from each of any two of the five families, allowing the same noncube family twice. This hits every residue modulo every positive integer. At 3, two icosahedral terms already suffice, a one-summand family can carry any second, and for one cube plus one icosahedral term the cube supplies any needed residue mod 3 while the icosahedral term lifts through its regular branch. At 2, all four noncube forms are individually surjective: for tetrahedra use \(n+1=2u\); for octahedra use their original polynomial; for the two golden forms restrict \(n=1+2u\) and divide their numerator by 2. The linear coefficient is a unit in each chart, and higher coefficients are even.

For \(p\ge5\), translate/scale a noncube cubic modulo \(p\) to \(x^3+\beta x\) plus a constant. In the icosahedral case \(p=5\) gives a linear polynomial; otherwise \(\beta\ne0\) for all four. For instance the numerator \(ax^3+bx^2+cx\) of the two golden forms has \(3ac-b^2=5,-27\), respectively. The nondegenerate image has \((2p+\chi(-3))/3\) values, each with a regular preimage (the [collision-conic argument](paley27_moore_seven_pyramidal_pollock_20261209.md) proves it). Two noncube images therefore sum to the whole field and lift. Cubes at \(p\equiv2\bmod3\) hit all residues mod \(p\); at \(p\equiv1\bmod3\) they have \((p+2)/3\) values, giving total cardinality \(p+1\) when the image sizes are added to a nondegenerate solid image. A regular noncube input then lifts the pair in either case.

CRT combines the local input witnesses, reserving denominator precision as needed; indices can be made positive. Four cubes alone cover all moduli: at 2 the odd cube map is bijective on units and two odd cubes cover even residues; at odd \(p\ne3\) two cubes suffice except at 7, where three do, by the [finite-field cube argument](paley27_moore_seven_pyramidal_pollock_20261209.md). No noncube family alone covers all moduli (choose a prime with nondegenerate cubic and image smaller than \(p\)). This proves the all-moduli column and the stronger mixed result. These are local results; the global mixed problem has positivity and finite-interval constraints, as in [Admissible Pairs](https://arxiv.org/abs/2608.03309).

## 4. Mazur, Ogg, and what it means to forget a mark

For the rigid spherical triples \((2,3,b)\), \(b=3,4,5\), the orientation-preserving groups are \(A_4,S_4,A_5\), orders \(12,24,60\); their prime support is \(\{2,3,5\}\). The next triangle \((2,3,7)\) is hyperbolic, but has the finite quotient \(\mathrm{PSL}_2(7)\) (equivalently the Fano plane collineation group), of order 168. The union of these supports is \(\{2,3,5,7\}\), also Mazur's prime support for rational torsion. This equality is a dictionary, not a group-theoretic proof of Mazur.

A stronger arithmetic version compares actual levels of forgetting:
\[
 X_1(p)\longrightarrow X_0(p)\longrightarrow X_0(p)^+ .
\]
The first retains a specified point of order \(p\); the second remembers its cyclic subgroup, hence a direction of a \(p\)-isogeny; the third identifies the two directions of the isogeny by the Fricke involution. For prime levels, the genus-zero lists are nested:
\[
 \{2,3,5,7\}\subset \{2,3,5,7,13\}\subset
 \{2,3,5,7,11,13,17,19,23,29,31,41,47,59,71\}.
\]
For \(p\ge5\), the first genus is \((p-5)(p-7)/24\) by the torsion-free index \((p^2-1)/2\) and \(p-1\) cusps. The second has genus \((p+1)/12-(1+\left(\frac{-1}{p}\right))/4-(1+\left(\frac{-3}{p}\right))/3\). The third is [Ogg's genus-zero list](https://celebratio.org/Ogg_AP/article/1157/), also the Monster's prime support. Mazur's theorem says precisely \(2,3,5,7\) can occur as prime rational torsion over \(\mathbb Q\), not merely that the rest have positive genus. See [Mazur's Eisenstein ideal paper](https://www.numdam.org/item/PMIHES_1977__47__33_0/) and his [prime torsion account with Kamienny](https://www.numdam.org/article/AST_1995__228__81_0.pdf). For example, 13 permits a genus-zero unmarked cyclic-subgroup curve, but not rational points of order 13; 11 enters only after the Fricke quotient removes an orientation.

For the closest analogy to the Platonic involution, the genus of \(X_0(p)^+\) is exactly the number of nontrivial Frobenius pairs in the supersingular \(j\)-set [as explained by Ogg](https://celebratio.org/Ogg_AP/article/1157/). In the reduction picture the two \(j\)-lines are exchanged, together with Frobenius on the supersingular gluing points. A fixed supersingular \(j\) produces a smooth point in the quotient, whereas a nontrivial pair glues two different points on the single remaining component and contributes one node. Genus counts the pairs. The replay reconstructs these finite sets for primes through 101 using the Legendre Hasse polynomial and the \(j\)-map; for example 37 has one fixed supersingular \(j\) and one conjugate pair, hence genus 1; 71 has seven fixed and no pair, hence genus 0. This is a genuine fixed-versus-paired calculation. It does not transport the positive-integer bounds of Pollock or determine the full rational torsion group.
