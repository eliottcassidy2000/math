# From five prime polygons to five Platonic sequences and five Fermat return levels

**PROVED.** For a regular convex solid $P$, remove one vertex in the *vertex count* and let $s=V(P)-1$. The regular $s$-gon is the unique polygon with the same first $h$-coefficient as the pulled solid. For the five Platonic solids these are precisely the prime polygons $3,5,7,11,19$. They have the same peak $h$-coefficient as the associated solids. Use this common peak $d$ as the extension degree of a binary norm circle, or equivalently ask for a new returning odd prime at the dyadic clock tick $2d$ on the folded Berggren tree. The order of the circle and that unique new prime agree in every row.

| Solid $P$ | $s=V-1$ | Pulled $h$-vector (trailing zeros omitted) | Peak $d$ | First-return tick $2d$ | Norm-circle order and new tree prime $2^d+1$ | Historical Pollock budget $V+1$ |
|---|---:|---|---:|---:|---:|---:|
| Tetrahedron | 3 | $(1)$ | 1 | 2 | 3 | 5 |
| Octahedron | 5 | $(1,2,1)$ | 2 | 4 | 5 | 7 |
| Cube | 7 | $(1,4,1)$ | 4 | 8 | 17 | 9 |
| Icosahedron | 11 | $(1,8,6)$ | 8 | 16 | 257 | 13 |
| Dodecahedron | 19 | $(1,16,10)$ | 16 | 32 | 65,537 | 21 |

This is a bijection with a specified invariant. The polygons and solids above carry the figurate sequences used in the Pollock problem. The table labels the historical proposed budgets; the all-target icosahedral and dodecahedral budgets actually required are 15 and 22. [Representation results](README.md#from-faces-to-pollocks-five-sequences)

## The lift is a discrete integral with one cubic correction

Use the pulling triangulation of a convex 3-polytope from a vertex. Its internal edges all meet the pull vertex. If $b$ counts those edges, then $b\le V-4$, since at least three other vertices are boundary neighbors of the pull vertex. The triangulated boundary has $3V-6$ edges. The $h$-vector of the pulled three-ball is $(1,V-4,b,0,0)$ by face counting. For a regular solid with vertex valence $v$ and face size $r$, $b=V-1-v(r-2)$. The fan triangulation of a convex $s$-gon has $h$-vector $(1,s-3,0,0)$. Equality of the linear terms is precisely $s=V-1$, and the peak in both cases is $d=\max(1,V-4)$. The degree-zero term naturally handles the tetrahedron. These statements about the peak hold for arbitrary pulled convex three-polytopes as well. [Chamber and $h$-vector calculation](../platonic_chord_fermat_fibres_20261204/README.md)

Let $p_s(n)=n+(s-2)\binom n2$ be the ordinary $s$-gonal number. The actual three-dimensional figurate number satisfies
$$
                 P(n)=\sum_{j=1}^n p_s(j)+b\binom n3
                 \qquad(n\ge1).
$$
Indeed the generating series of $p_s(n)$ starting at $z^{n-1}$ is $(1+(s-3)z)/(1-z)^3$. Summing in the height variable adjoins the fourth denominator factor, exactly the pyramid over that polygon. The pulled solid has an additional $b z^2$ in its numerator, contributing $b\binom n3$. Thus the prime polygon already recovers the first two rows of the Platonic sequence. Its first missing coordinate is the count of interior chords. In particular the dodecahedral sequence is the cumulative 19-gonal sequence plus $10\binom n3$. Both the matching and its correction can be read directly from the integer sequences. [Rooted figurate formula](SHELLS.md)

## Reading the same number on the ternary tree

For $q=2^d$, the kernel of the norm from $\mathbb F_{q^2}^*$ to $\mathbb F_q^*$ is cyclic of order $2^d+1$. On the Berggren tree the three actual slope branches are $2-1/x,2+1/x,2+x$. Advancing the doubling observation $e$ ticks preserves every reachable parent's set of distinct children exactly when $p\mid 2^e-1$: the accessible address $\infty$ has folded children $\{\infty,2\}$ and forces the condition. For dyadic $d$ the primes returning at $2d$ and absent at $d$ are exactly the divisors of $2^d+1$. Every entry in the sixth column is prime. This proves the claimed first-return correspondence, including the base polygon. It compares **prime cycle order and first return**, with the binary extension degree supplied by the geometric peak. The measured object on the tree retains the ternary branches; the doubling observation is a specified part of the comparison. [Tree return theorem](../nim39_fraction_dynamics_20261210/FERMAT-CLOCK.md)

The next allowed degree in the binary tower is 32; its norm-circle order has factors 641 and 6,700,417, and the next first-return tick has those two new primes. A regular 35-gon would be required to match this degree on the shape axis ($s-3=32$); a pulled three-polytope would need 36 vertices. Both an arbitrary 36-vertex polytope and the 35-gon are available, while the Platonic classification ends at 20 vertices. Primality, regularity in dimension three, and the odd-prime polygon condition all have explicit tests here. The construction gives no finiteness theorem for Fermat primes.

## Can the polygon be walked on the solid?

**FINITE-EXACT.** Delete any fixed vertex from each Platonic skeleton. The numbers of undirected Hamilton cycles in the remaining graph, in the order of the table, are **1, 4, 0, 240, 0**. The cube is bipartite. On the dodecahedron the length-19 polygon also requires a boundary diagonal. For both solids a *single* diagonal on a face avoiding the deleted vertex suffices, so it can be included in the boundary triangulation used to pull from that same vertex. There are exactly three admissible one-diagonal choices on such faces for the cube, and 33 for the dodecahedron. Thus all five prime cycles occur as actual simple cycles of the corresponding pulled boundary for a choice of diagonals. The minimum number of new edges needed in the cycle is respectively $0,0,1,0,1$.

The replay uses vertex transitivity to fix vertex zero. It enumerates all simple paths visiting the remaining vertices once, and tests closure in the original edge set, or at the two endpoints of each permitted extra face diagonal. A fixed first vertex and reversal convention count an unoriented bare cycle exactly once. For example, in the NetworkX dodecahedral labeling the nineteen vertices
$$
  1,8,7,14,13,9,10,11,12,16,15,5,4,17,18,19,3,2,6
$$
close with the single face chord $6\! -\!1$, on face $(1,2,6,7,8)$ away from zero. Run `python3 -B 05-knowledge/results/prime_cycle_surfaces_20261207/shape_clock.py` from the repository root. The degree-two Moore classification separately admits every odd cycle; cubic Moore branching at diameter at least two selects Petersen. Here the convex regular solid classification and its figurate $h$-vector supply the finite list. [Moore distinction and two figurate axes](SUPPORTS.md)

At the first-return stages the pair-disjointness graph on all accumulated prime labels is cubic of diameter two exactly at the five-label stage. Its five independent stars realize actual cubes in the dodecahedral double cover. This is a second geometric map that starts with the primes themselves. [Moore selector and the five cubes](../nim39_fraction_dynamics_20261210/FERMAT-CLOCK.md#from-five-prime-labels-to-five-inscribed-cubes-and-all-five-platonic-types)

## A second way the five simplex ranks supply the return clock

The additive shift on the binary monomial box of degrees $2,3,6,18,36$ has Jordan lengths $32,48,52,54,56$. Exactly one of these lengths is a power of two: 32, with multiplicity 140. Also $L^{32}\ne0$ and $L^{64}=0$, and only the largest-rank variable survives the Frobenius expansion of $L^{32}$. The exponent sets themselves therefore supply the terminal period in the table. [Full Jordan and Nim histogram theorem](../nim39_fraction_dynamics_20261210/SOCLE.md)

To realize that clock as a binary cellular register, choose a Jordan chain of that length and replace its zero boundary condition with primitive linear feedback. The resulting 32-bit shift visits every nonzero state once per cycle, a period of $2^{32}-1$. Marking a starting state turns this orbit into a cyclic clock. Its prime-order quotients are unique at each prime and have orders precisely $3,5,17,257,65537$. The nilpotent shift alone has no such periodic orbit: primitive feedback is the explicit added operation. Taking the longest chain instead would already introduce prime 127 since $7\mid56$.

There are $\varphi(2^{32}-1)/32=2^{26}$ distinct primitive feedback polynomials. Indeed these are primitive exponents modulo Frobenius, which acts by multiplication by 2. More precisely, after choosing one primitive element as origin, their parameter set is a torsor for
$$
 (\mathbb Z/(2^{32}-1))^*/\langle2\rangle
       \simeq C_2\times C_8\times C_{128}\times C_{32768}.
$$
The five CRT factors have orders $2,4,16,256,65536$; in each, 2 has order $2,4,8,16,32$, respectively, since the corresponding halfway power is $-1$. Choosing cyclic generators gives coordinates $(1,1,2,16,2048)$ for the element 2. Adjoining that relation to the diagonal relation matrix gives Smith form $(1,2,8,128,32768)$. The multiplicity of available feedback polynomials therefore changes the marking while preserving the five quotient clocks.

## A dimension classification for preserving both the shape and its clock

**PROVED using the CITED classification of convex regular polytopes.** In each dimension $n\ge2$, take a convex regular polytope and a pulling triangulation using its vertices. Ask for an odd prime polygon whose fan triangulation agrees in **both** the linear $h$-coefficient and the largest $h$-coefficient. These observables prescribe the figurate shape and the binary clock degree used above. The complete answer is:

| Dimension | Convex regular polytopes satisfying the two equalities |
|---|---|
| $2$ | All regular polygons with an odd prime number of sides |
| $3$ | All five Platonic solids, with the prime polygons in the table |
| Every $n\ge4$ | Exactly the regular $n$-simplex, paired with the triangle |

The two tests are needed. In dimension five, the cube's first coefficient agrees with that of the prime 29-gon but its middle coefficient exceeds the polygon's peak. In dimension four, the 16-cell has the same linear coefficient and peak as the hexagon, whose number of sides fails the prime test. At dimension two the assertion addresses these two *geometric* equalities; whether a particular polygon's norm-circle order is also prime is a further arithmetic question. At dimensions three and above every pair in the table has prime norm-circle order. [Heckman, classification of regular polytopes](https://www.math.ru.nl/~heckman/CoxeterGroups.pdf#page=15)

Indeed $h_1=V-(n+1)$ for any triangulation with these vertices. The polygon is uniquely determined by $s=V-n+2$. The simplex has $s=3$ and $h=1$ in every dimension. In dimension four, the six possible vertex counts are $5,8,16,24,120,600$. Apart from the simplex all corresponding side counts $V-2$ are even and exceed two.

In dimensions $n\ge5$ the remaining possibilities are the cross-polytope and the cube. Pulling the cross-polytope from one pole joins the edge between opposite poles to the boundary of the $(n-1)$-dimensional cross-polytope. That boundary is the join of $n-1$ two-point sets, so the $h$-polynomial is $(1+z)^{n-1}$. Its quadratic coefficient exceeds its positive linear coefficient for $n\ge5$. A polygon with the same linear term peaks at the linear term.

Every pulling triangulation of the unit $n$-cube is unimodular. Induct on $n$: from a vertex it cones the pulling triangulations of the opposite facets, each at lattice height one. Hence its $h$-polynomial is the numerator of $\sum_{k\ge0}(k+1)^n z^k$. This identity follows by counting the lattice points of the homogenized cube in the relative interiors of its unimodular simplex cones: positive integer barycentric coefficients on a face with $j$ vertices give $(z/(1-z))^j$. The numerator is the Eulerian polynomial $A_n(z)$. Its linear and quadratic coefficients are both 11 at $n=4$. The recurrence
$$
 A(n+1,2)=3A(n,2)+(n-1)A(n,1),\qquad A(n+1,1)=2A(n,1)+n
$$
shows $A(n,2)>A(n,1)$ at every $n\ge5$. This completes the classification for every pulling order. The infinite-to-five-to-one phenomenon follows from retaining dimension-sensitive data even where the linear figurate term alone would allow more odd primes.

## Where the five polygons occur on the actual primitive Pythagorean tree

There is a distinguished ray in the ternary tree on Euclid parameters, starting at $(2,1)$ and taking the child $(m,n)\mapsto(2m-n,m)$ repeatedly. At depth $h\ge0$ it has parameters $(h+2,h+1)$, odd leg $s_h=2h+3$ and hypotenuse $c_h=(h+2)^2+(h+1)^2=(s_h^2+1)/2$. For every odd prime $s$ this ray contains the **unique** primitive right triangle having $s$ as a leg: $(m-n)(m+n)=s$ forces $m-n=1$ and $m+n=s$. The choice of polygon therefore determines an actual tree vertex before taking residues.

| Ray depth $h$ | Polygon leg | Primitive triple (odd leg, even leg, hypotenuse) | Solid |
|---:|---:|---|---|
| 0 | 3 | $(3,4,5)$ | Tetrahedron |
| 1 | 5 | $(5,12,13)$ | Octahedron |
| 2 | 7 | $(7,24,25)$ | Cube |
| 4 | 11 | $(11,60,61)$ | Icosahedron |
| 8 | 19 | $(19,180,181)$ | Dodecahedron |

The clock degree is $d=\max(1,2h)$. Beyond the root the norm-circle order is $4^h+1$; for it to be prime, $h$ must be a power of two. The first four such positive depths succeed. The next depth 16 has leg 35 and composite circle order $4^{16}+1$; at depth 32 the leg 67 is again prime while its circle order is composite. The finite dimension-three selection and the open future of Fermat primality can therefore be checked separately on the same ray.

**PROVED uniqueness for the rank-and-ray matching.** Keep the base simplex ranks $2,3,6$ (the unique strictly increasing reciprocal-sum-one triple) and try upper ranks $u,2u$. At their common index two the two new terms are $u+1$ and $2u+1$. Match the first term to the odd leg at doubled tree depth $2h$, and require their common-index sum plus the root hypotenuse 5 to equal the hypotenuse at depth $h$. For $h,u$ positive the *only* solution is
$$
                 h=4,\qquad u=18,\qquad
                 s_{2h}=19,\qquad (u+1)+(2u+1)=56,\qquad c_h=61.
$$
Indeed $u+1=s_{2h}=4h+3$ gives $u=4h+2$. Substitution in $c_h=3u+2+5$ gives $2(h-4)(h+1)=0$. Here $61=5^2+6^2$ along the actual tree, and $61=19+37+3+1+1$ in the actual five-rank figurate problem. These matching conditions identify precisely the ranks $18,36$ rather than postulating them after comparing counts. The independent facts that the first three-rank hole is 61 and that the binary Jordan length is 56 are established in the linked calculations. [Mixed-rank witnesses](DIMENSIONS.md) · [Nim/Jordan theorem](../nim39_fraction_dynamics_20261210/SOCLE.md)

## Two marked figurate readings select the five types without assuming regularity

**PROVED.** Start with *any* convex three-polytope. At every vertex read the second polygonal number of its link polygon. At every face read the third solid number of the polar polytope, pulled from the corresponding polar vertex. The following are equivalent:

1. The first reading is independent of the vertex and the second reading is independent of the face.
2. The face lattice is one of the five Platonic face lattices.

This permits metric distortions of the solids. No geometric symmetry, uniform edge length or common face shape is an input. A regular polygon representative of the link gives the same figurate reading as its combinatorial size. The peak-clock table above consequently applies to every shape passing these two tests.

**Proof.** A vertex of degree $r_v$ has an $r_v$-gon as its link and $p_{r_v}(2)=r_v$. Thus the first test gives a common valence $r\ge3$. Let $F$ be the number of primal faces and take one with $k$ sides. The other faces sharing any vertex with this face are exactly the cofacial vertices of its apex in the polar. There are $k(r-2)$ of them: the $k$ corners initially count $k(r-1)$ other face incidences, and precisely the $k$ edge-neighbors are counted twice. Distinct faces in a convex three-polytope intersect in a face, so there are no further duplicates. The dual interior chord count is therefore $b^*=F-1-k(r-2)$. At height three the cumulative $(F-1)$-gonal term is $4F-6$ and the coefficient of $b^*$ is one. Thus the actual dual read is
$$
                         P^*_f(3)=5F-7-(r-2)k .
$$
It determines the face degree individually. Its variance across marked faces is $(r-2)^2$ times the variance of the face degrees. It is constant precisely when the faces also have common degree $k$.

Euler gives $1/k+1/r>1/2$, leaving $(k,r)=(3,3),(3,4),(4,3),(3,5),(5,3)$. To see uniqueness of the face lattice, glue copies of the regular *spherical* $k$-gon from the corresponding Platonic tessellation to the given combinatorial faces, matching their edges. Its angle is $2\pi/r$. The edge and vertex charts thus give a locally round closed, simply connected sphere. Its development to the unit sphere is a covering and therefore an isometry. The first polygon and its neighboring polygon across any edge determine the reflected next polygon uniquely, so the developed tessellation is the Platonic one. Conversely each of the five types has constant face and vertex degrees. This is the classical uniqueness of the equivelar sphere; the marked formula is what makes that classification a test on the two figurate axes. [Equivelar sphere classification](https://www.kssarkaria.org/docs/Equivelar.pdf) · [Semi-equivelar sphere classification](https://www.sciencedirect.com/science/article/pii/S0012365X21003654)

**Sharp counterexample to using only the two peak clocks.** A decagonal prism has $(V,E,F)=(20,30,12)$ just as the dodecahedron does. Both it and its polar give exactly the same two vertex-count polygons, degrees 16 and 8, and primes 65,537 and 257 as the dodecahedron–icosahedron pair. Yet the prism has two decagonal and ten square faces. Its dual third read is 43 at the two former marks and 49 at the ten latter marks; for a dodecahedron every mark reads 48. On the primal side the interior chord counts are 7 for the prism and 10 for the dodecahedron. On the polar side height two only counts vertices for *every* apex, so three is the first height capable of this distinction. On vertex links the first height is always one, so two is the earliest informative height on that axis as well.

## How accurately do the marked readings recognize a solid?

**FINITE-EXACT with an exhaustive flip proof.** Among all convex cubic three-polytopes with the cube's $V=8$, and among all those with the dodecahedron's $V=20$, every other face lattice gives **at least four** incorrect height-three polar readings. Both gaps are sharp. In both universes the smallest positive sum of squared deviations from the Platonic reading is four. At the cube there is one minimizing alternative. At the dodecahedron there are precisely two, at one and two dual diagonal flips from the icosahedron. In the latter case six alternative face lattices attain four incorrect readings, with their magnitudes as follows.

| Four changes of face degree relative to five | Dual flip distances of the two alternatives |
|---|---|
| $-1,-1,1,1$ | 1, 2 |
| $-2,-1,1,2$ | 2, 4 |
| $-2,-2,2,2$ | 4, 6 |

For a cubic polytope the polar height-three reading is $5F-7-k$, so changing a face size changes the report by its negative. Euler gives six or twelve faces. The duals are precisely the simple triangulations of the sphere on this many vertices by planar duality and Steinitz's theorem. Start from the octahedral or icosahedral boundary, maintain the actual facial triangles, and flip each edge when the opposite diagonal is absent. Wagner's theorem guarantees connectivity of this flip graph at fixed order. Deduplicating the underlying graphs by canonical isomorphism is valid by uniqueness of the embedding of a three-connected planar graph on the sphere up to reflection. Breadth-first enumeration yields respectively 2 and 7,595 types including the regular one. The proof enumerates the whole universe, including triangulations with separating triangles. [Wagner's flip theorem and its setting](https://www.matem.unam.mx/~urrutia/online_papers/Flips.pdf#page=1) · [Replay with NetworkX and pynauty](platonic_defects.py)

With labelled faces in unknown order, three error-free probes that all give the regular response certify the cube, and nine certify the dodecahedron. For $m$ uniformly sampled distinct faces the exact worst-case probability of failing to detect an alternative is $\binom{F-4}{m}/\binom{F}{m}$, interpreting a vanishing numerator as zero. The four-defect examples attain the bound. With all face reports available, recognition also tolerates one arbitrary corrupted symbol; two can make the same received word compatible with a regular and a minimizing alternative. These statements presume the specified cubic valence and vertex count. The tetrahedron, octahedron and icosahedron are already forced by their respective common valence and vertex count: in each case Euler forces all faces to be triangular, and the equivelar sphere classification applies.

### Why at least four incorrect readings are necessary

**PROVED using spherical cone-angle rigidity.** The lower bound of four has a proof independent of enumeration. Give each triangle of a triangulated sphere on 6 or 12 vertices the regular spherical triangle with angles $2\pi/r$, for $r=4$ or $5$ respectively. These are faces of the corresponding spherical Platonic tiling. They glue along equal sides to a spherical metric, regular except at vertices of degree $d_i\ne r$, where the cone parameter is $\theta_i=d_i/r$. Euler gives $\sum(d_i-r)=0$. One defect is impossible. With two defects the angles differ, contrary to the equal-angle theorem for a spherical metric with two cone points.

Suppose there are three defects and put $a_i=\theta_i-1$. For $r=4$, simplicity bounds the degrees between 3 and 5. For $r=5$ their minimum is 3 and the sum condition gives maximum 9. Thus all three exceptional angles have nonintegral parameters. The singleton sign, say $a_i$, has magnitude equal to the sum of the other two magnitudes, and $|a_i|<1$. Consequently $a$ lies at $\ell^1$ distance exactly one from the odd integer lattice point $\operatorname{sign}(a_i)e_i$. Dey's angle theorem requires its distance from the *whole* odd lattice to exceed one. This contradiction proves the four-defect lower bound, including triangulations with separating triangles. One diagonal flip realizes four signed unit errors. [Dey, Theorem 7, and the two-cone case of Troyanov](https://arxiv.org/pdf/1704.04823#page=4)

### Two aggregate figurate readings detect all five solids

**PROVED.** For any convex 3-polytope let $r_v$ be a vertex degree, $k_f$ a face size, and let $s_f=P_f^*(3)$ be its polar height-three reading at the vertex marked by $f$. Then
$$
 s_f=5F-7-\sum_{v\in f}(r_v-2),\qquad
 \sum_f(5F-7-s_f)-\bigl(4E^2/V-4E\bigr)
       =\sum_v (r_v-2E/V)^2 .
$$
To count cofacial neighbors of the polar vertex, sum $r_v-1$ over the face corners, then subtract precisely one double count for each of its $k_f$ edges. This yields the first formula. Summing over faces counts each $r_v-2$ exactly $r_v$ times; completing the square gives the second.

Apply the same formula in the polar, exchanging $V,F$ and vertex and face degrees. The two unlabelled **totals** of height-three readings, along with $V,F$ (the respective height-two values), recover both sums of squared degree deviations. Their simultaneous vanishing characterizes the five Platonic face lattices among all convex three-polytopes. One can equivalently use the sum of the two deficits, since both are nonnegative. This detects a distortion of the combinatorics without finding or matching any exceptional face. At a Platonic $f$-vector of valence $r$ and face size $k$, the exact identity takes the simple form $\sum_f(s_*-s_f)=\sum_v(r_v-r)^2$ with $s_*=5F-7-(r-2)k$.

### The unique nontrivial uniform subdivision with a Fermat degree

**PROVED.** Divide every edge of a regular triangular-faced solid into $n\ge2$ parts and each face into the usual $n^2$ triangles. Take the resulting simplicial face lattice, realizable as a convex polyhedron by Steinitz. Among all tetrahedral, octahedral and icosahedral subdivisions of this kind, the **only** one whose peak degree $V-4$ is a power of two is the frequency-three tetrahedron. The polar peak is $F-4=2(V-4)$, so precisely the same subdivisions meet the dual test.

Indeed $V=2+(F_0/2)n^2$ for original face count $F_0=4,8,20$. For the tetrahedron, $n^2-1$ must be a power of two, and factoring $(n-1)(n+1)$ forces $n=3$. For the octahedron the odd part $2n^2-1$ exceeds one. For the icosahedron, even $n$ leaves odd factor $5n^2-1>1$; for odd $n$, $5n^2-1\equiv4\pmod8$, forcing $n=1$ if that factor is a power of two.

The exceptional subdivision has $(V,E,F)=(20,54,36)$. Its polygon leg and peak are 19 and 16, giving 65,537 exactly as for the dodecahedron. Its polar leg and peak are 35 and 32, giving the first composite Fermat number $2^{32}+1=641\cdot6700417$. Thus the last known prime rung meets the first composite rung across a single polar pair with $V+F=56$. The four original vertices have degree three and the sixteen new ones degree six. The triangles with one original corner give twelve polar readings of 164; the other twenty-four give 161. These explicit height-three readings expose the difference from a Platonic boundary.

The spherical-holonomy proof also forces the three possible four-defect signatures. A flat four-defect construction on the 19-gon shelf gives three different shapes with identical histograms in both polarities, distinguished by playing Nim toward a single marked defect. [Four-cone proof](FOUR-CONE-REPORTS.md) · [Three flat shapes and their game](TRIHEX-CLOCK.md)
