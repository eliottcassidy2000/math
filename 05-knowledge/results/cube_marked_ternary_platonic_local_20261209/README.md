# The hidden cube, the marked ternary tree, and the five Platonic sums

**Proved here:** an exact converse-equivariant five-state tournament model; a geometric realization generating the four other solids from a cube, with a uniquely forced golden completion in the chosen frame; an infinite \(4\)-then-\(3\) torsion tree with an explicit Ogg-prime Frobenius test; and a local universality theorem for **every pair of distinct** Platonic summand families. No global Pollock conclusion is claimed.

Inputs: the prior [signed flattening and Berggren leg-swap](../three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), the [same-row all-moduli budgets and Eisenstein fiber count](../mixed_harmonic_gauss_fermat_and_pollock_local_20261208.md), the historical [five-platonic-tournaments reflection and correction](../../../07-reflections/the-five-platonic-tournaments.md), the [fivefold boundary repair](../fivefold_boundary_20261018g.md), the [five-solid exchange lattice](../paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md), the [prior ternary-walk register](../ternary_walk_central_carry_20261209/README.md), the [old Ogg torsion and Paley calculation](../ogg_triangular_chowla_20260927.md) with its [audit](../ogg_triangular_chowla_20260927_audit.md), and the [Pollock matching chart](../paley27_moore_pollock_transport_20261209/POLLOCK.md).

## 1. Three flat vertices, five spherical vertices, two compatible readings

For a regular map write \((p,q)\) for face size and vertex valence. Keep both registers. A tightening move lowers one of them by one, stops at 3, and increases \(1/p+1/q\). Thus the flat boundary \((p-2)(q-2)=4\) and the positive side \((p-2)(q-2)<4\) admit the following **complete** integral move diagram (up to ignoring orientation of the display):
\[
\begin{array}{rcccl}
(3,6)&\to(3,5)&\to(3,4)&\to(3,3),\\
(6,3)&\to(5,3)&\to(4,3)&\to(3,3),\\
(4,4)&\to(3,4)\ \text{or}\ (4,3)&\to(3,3).
\end{array}
\]
Face–vertex duality transposes the two coordinates. In particular, preserving the triangular *faces* gives the icosahedron and octahedron if the tetrahedron is put into its own fiber; preserving the triangular *vertex figures* gives the dodecahedron and cube. Collapsing a spherical state to its corresponding flat state gives:
\[
(3,3)\mapsto(4,4),\quad
\{(3,4),(3,5)\}\mapsto(3,6),\quad
\{(4,3),(5,3)\}\mapsto(6,3).
\]
This is a \(1+2+2\) equivariant map, not a claim that one can surgically bend the entire infinite tiling with no combinatorial change. The full tightening diagram above retains the alternative square-to-cube and square-to-octahedron paths. The self-dual survivor among the solids is **tetrahedron**, not cube. The cube has another, genuinely constructive role below.

There is a second useful projection, which forgets direction in the finite side only: tetrahedron, cubic/octahedral pair, golden pair. These are the three spherical reflection triangles \((2,3,3),(2,3,4),(2,3,5)\); the dual members choose which of \(p,q\) is 3. The rotation orders are \(12,24,60\) by the spherical excess calculation. Do not identify this three-orbit projection with the flat three-element involution set: duality already interchanges the triangular and hexagonal tilings there. They are two different valid three-state readings.

## 2. Five states from a single four-vertex tournament rule

Keep the following marks, defined in terms of the tournament itself.

* If there is a singleton at either end of the strongly connected component order, choose and mark one such end. A transitive four-vertex board has two choices, source and sink; a directed triangle plus singleton has one choice, and the two tournaments are converse. Denote the sign by the orientation of the three marked spokes.
* If the board is strong, mark the **unoriented** edge on which an outdegree-one vertex beats an outdegree-two vertex. This edge is unique and is transported under converse.

Here is the resulting exact dictionary, with a choice of which polarity is called positive. Strip the mark to get the underlying tournament, or retain it to get the full five classes.

| Spherical pair | Solid | Marked tournament | Hamilton paths |
|---|---|---|---:|
| \(3,3\) | tetrahedron | strong board, marked upset edge | 5 |
| \(4,3\) | cube | transitive board, source marked | 1 |
| \(3,4\) | octahedron | transitive board, sink marked | 1 |
| \(5,3\) | dodecahedron | directed triangle, source marked | 3 |
| \(3,5\) | icosahedron | directed triangle, sink marked | 3 |

Proof of exhaustion: any nontransitive tournament contains a directed triangle. Its fourth vertex either sources/sinks the triangle, or has mixed incidences. The mixed cases all have outdegrees \(1,1,2,2\) and are one isomorphism class. Label the low-score pair with (a	o b) and the high-score pair with (c	o d). Vertex (a) loses to both high vertices; (c) has already spent its two wins on (a,d), so loses to (b); hence (d) beats (b). The internal edge in each score pair consumes one win for that pair; the two degree-one vertices have two wins total, hence exactly one cross win. Its edge is invariant as an unordered edge under reversing every arc and replacing each degree \(d\) by \(3-d\). Reversal exchanges the two signs in each nonstrong family. Equivalently, delete the mark to see whether the remaining three are transitive or cyclic, then retain the dominant/dominated bit. Thus the equality with the five-solid involution is exact **for this marked state space**, not a theorem that the full tournament flip cube is a 3-polytope. The replay checks all 64 labeled boards. The earlier [five insertion slots](../hamilton_insertion_berggren_three_five_20261201/README.md) are another realization of the action: send the strong mark to 0, the two transitive end marks to ±1, and the two triangle-cone end marks to ±2. This identifies the involutions, not the local path legality.

There are **88 labeled marked presentations**, with counts \(24;24,24;8,8\) in fixed / cubic-pair / golden-pair order. Indeed for each of the four choices of an extreme marked vertex and either sign, the three unmarked edges form an ordinary 3-cube of eight orientations: six transitive and two cyclic. This gives \(2\cdot4\cdot8=64\) marked end presentations, and there are \(64-24-2\cdot8=24\) strong boards each with one forced edge mark. Converse is free on the labeled data, making 44 pairs; the self-converse state appears **after** quotienting by relabeling. This is an independent source of the \(24,88\) counts, not an identification with the repo's [larger center-orbit count](../central_words_and_decimal_holes_20261209/README.md). It locates another exact place where an ordinary cube really sits inside the tetrahedral tournament geometry.

## 3. The cube really can produce the other four

Center the cube at the origin, with vertices \((\pm1,\pm1,\pm1)\).

1. **Tetrahedra:** take either parity of the product of the three coordinates. Each parity gives a regular tetrahedron. Their four vertex axes are precisely the four body diagonals of the cube; choosing one as parent leaves three others.
2. **Octahedron:** take the six cube face normals (equivalently polarize the cube about its center).
3. **Dodecahedron:** keep all eight cube vertices and add the twelve cyclic permutations of \((0,\pm a,\pm b)\), \(0<a<1<b\). Put the new vertices on the same sphere, so \(a^2+b^2=3\). The designated golden-to-golden edge flips the smaller coordinate. Its squared length is \(4a^2\). The designated golden-to-cube edges run to \((\pm1,1,1)\) from \((0,a,b)\), with squared length \(6-2(a+b)\). Equality gives \(b^2-a^2=a+b\), hence \(b-a=1\), \(ab=1\), and \(a=\phi^{-1}, b=\phi\). This is unique within the stated incidence and cyclic ansatz.
4. **Icosahedron:** take the twelve polar directions of the preceding dodecahedron, the cyclic permutations of \((0,\pm\phi,\pm1)\).

For the golden construction the supporting planes with those twelve normals have constant \(\phi+1\), and each meets five listed vertices. The five lie on a common circle and consecutive chords are the common shortest distance. One can check using the dot products in \(\mathbb Z[\phi]\): cube-to-cube distinct points have dot product at most 1, different golden coordinate families at most \(ab=1\), and the stated nearest-neighbor dot product is \(\sqrt5=2\phi-1\). Each of the thirty shortest edges belongs to exactly two of the twelve pentagons; these exhaust the facets, since the facet adjacency of a convex 3-polytope is connected. The exact signs, face counts and incidences are replayed. The original cube's edges are *not* dodecahedron edges. It is a hidden vertex frame, not a common edge skeleton.

## 4. One marked root and three children occur literally in 3-primary torsion

The projective lines in \(E[3]\cong(\mathbb Z/3)^2\) number four. Identify them abstractly with the four body diagonals. The rotation group of a cube acts on those diagonals as \(S_4\), and \(\mathrm{PGL}_2(\mathbb F_3)\) acts faithfully on its four lines, also as \(S_4\). On the cube, changing the parity tetrahedron is the nontrivial sign character of this action (a quarter turn already exchanges them); on the projective lines, the square class of the determinant gives that same sign character. In particular rotations preserving one of the tetrahedra and \(\mathrm{PSL}_2(\mathbb F_3)\) both give the alternating subgroup in their respective actions.

Continue by taking primitive projective lines in \((\mathbb Z/3^k)^2\), equivalently cyclic order-\(3^k\) subgroups in a compatible torsion lattice. Reduction (or multiplication by 3 on the torsion model) assigns each its parent. Each line has **exactly three** lifts: complete its generator to a basis, normalize the first coordinate to 1 and lift the second coordinate by one ternary digit. This is an actual tree of lines, not just a four-item labeling. It has four first-level branches and \(4\cdot3^{k-1}\) depth-\(k\) vertices. At every nonroot vertex, the one incoming parent and three children give the marked four-valent rule. The smaller moduli analogy \(E[2]\) instead gives four points (*three nonzero plus origin*) and three difference matchings among the edges of the marked tetrahedron. Do not identify those three matchings with the four lines of \(E[3]\).

**Ogg test.** For \(p>3\) and a supersingular \(E/\mathbb F_p\), Frobenius has trace 0 and acts on the \(3\)-adic Tate module with characteristic polynomial \(u^2+p\). Its determinant is \(p\) (also by the Weil pairing). Projectively its square is the identity. This gives an exact dichotomy:

| Prime | Action on the four branches | Fixed branches at each level | Cube parity |
|---|---|---:|---|
| \(p\equiv1\bmod3\) | double transposition, no eigenlines | 0 | preserves |
| \(p\equiv2\bmod3\) | transposition, split distinct eigenlines | 2 | swaps |

Indeed in the split case the two roots lift compatibly and differ by a unit, so the two eigensummands are a direct decomposition over \(\mathbb Z_3\); any fixed primitive projective line is one of them modulo every \(3^k\). In the nonsplit case a fixed higher line would have fixed reduction. Equivalently this counts the rational cyclic order-\(3^k\) subgroup schemes (kernels of rational isogenies), not rational torsion **points**. The split Ogg primes \(p>3\) are \(5,11,17,23,29,41,47,59,71\), and the nonsplit ones \(7,13,19,31\). The test works for *any* prime with an \(\mathbb F_p\)-rational supersingular \(j\); the extra Ogg condition is that **all** supersingular \(j\)'s are rational. It cannot be substituted by this split test.

The flat torus also gives an exact bridge: square periods have \(j=1728\), and the common translation lattice of the triangular/hexagonal pair yields the Eisenstein torus with \(j=0\). For \(p>3\), the Hasse coefficient of \(x^{p-1}\) in \((x^3-x)^{(p-1)/2}\) is nonzero exactly when \(p\equiv1\bmod4\); in \((x^3+1)^{(p-1)/2}\) exactly when \(p\equiv1\bmod3\), by the pure binomial exponents and nonzero coefficients. The latter torus is therefore supersingular in exactly the split-branch class above. This is a relation between two actual arithmetic invariants, not a derivation of all fifteen Ogg primes from a polyhedron.

There are two different torsion statements at play. [Ogg on supersingularity and Fricke genus](https://celebratio.org/Ogg_AP/article/1157/) explains why the prime list applies. In the [separate Ogg rational-torsion theorem proved by Mazur](https://celebratio.org/Ogg_AP/article/1173/), \(J_0(p)(\mathbb Q)_{\rm tor}\) has order \(\operatorname{num}((p-1)/12)\). Among the Ogg primes this is divisible by 3 **only for \(p=19\)**, where it is 3. Yet 19 is precisely in the nonsplit group, so none of its supersingular elliptic curves defined over \(\mathbb F_{19}\) admits a rational cyclic degree-three isogeny. This is a concrete separation of modular-Jacobian torsion from torsion-line descent on the elliptic curves themselves. The cube phase distinguishes them without conflating them.

## 5. The shifted tetrahedral axis and the ternary filtration

Write \(T(n)=\binom{n+2}{3}\). Rows below are coefficients on \(T(n),T(n-1),T(n-2)\); those shifts are in the integer-valued polynomial sense, with zero at the small boundary arguments required for \(n\ge0\).

| Solid | Coefficients | Exact maximum local budget over powers of 3 |
|---|---|---:|
| tetrahedron | \(1,0,0\) | 1 |
| cube | \(1,4,1\) | 4 |
| octahedron | \(1,2,1\) | 1 |
| icosahedron | \(1,8,6\) | 2 |
| dodecahedron | \(1,16,10\) | 1 |

Taking a forward difference turns the shifted tetrahedral rows directly into shifted triangular layers; e.g. \(T(n)-T(n-1)=\binom{n+1}{2}\). The order of operations (polygonal layer versus accumulated simplex) is now directly comparable. Swapping geometric duals does not preserve these rows or local budgets; the [two-register inventory correction](../paley_3_27_moore_edge_grid_platonic_trade_lattice_20261209.md#why-the-five-point-duality-does-not-preserve-the-five-polynomials) specifies exactly what modular data a coarse folder must retain.

For \(T,O,D\), the charts \(T(3v)=v(3v+1)(3v+2)/2\), \(O(3v)=v+18v^3\), and \(D(n)=n+9n^2(n-1)/2\) give one-summand surjectivity by simple-root lifting. For \(I(n)=n+5n^2(n-1)/2\), the classes \(n=0,1\bmod3\) give all outputs \(0,1\bmod3\), respectively, by simple-root lifting, and \(n=2\) does not give 2. Cube residues mod 9 are \(0,\pm1\); three sums miss \(\pm4\) and four suffice. In each \(+1\) or \(-1\) class mod 9, all higher digits are freely adjustable using \((\pm1+3v)^3\), whose correction divided by 9 is \(v\) modulo 3 with unit derivative. At each target mod 9 choose at most four of \(0,\pm1\) with a unit present (use \(1-1\) for zero), then lift that one unit. This gives the stated ternary vector at every height, with the sole threshold for the cube at \(3^2\).

## 6. New local theorem: every distinct pair is universal modulo every integer

For **any two different rows** \(F,G\) in the table, every residue modulo every positive integer has the form \(F(x)+G(y)\), \(x,y\ge0\). For comparison the previously established same-shape budgets for all moduli, in table order, are **\(2,4,2,2,2\)**. This yields ten heterogeneous two-term palettes, not just the previous same-shape ternary bounds.

* At 2, each noncube row is individually onto in every modulus \(2^k\). For \(T,I,D\) restrict to odd indices \(n=2v+1\); the induced polynomial has odd derivative and takes both values mod 2 (\(T(2v+1)=(2v+1)(v+1)(2v+3)/3\), and \(I,D\) give \(2v+1+c v(2v+1)^2\)). For \(O\), use \(O(n)\equiv n\bmod2\) and its odd derivative. Cubes need at most two, because odd units have unique odd cube roots and an even number is the sum of two odd numbers.
* At 3 the table proves every distinct pair except possibly cube plus icosahedron. There choose the cube \(0,1\) or \(-1\) first so the other residue is in \(0,1\bmod3\), then use the icosahedral lift.
* At 5,7,11 check the finite simple-root sets: all mixed pairs cover all residues with at least one unit derivative; the only same-shape failure is cubes mod 7, where three suffice and are needed. The executable table checks the finite cases. At 5, \(T,O,D\) individually have image \(0,1,4\); \(I\) is linear mod 5.
* For \(p\ge13\) every noncube cubic depresses to a multiple of \(u^3+au+b\) with \(a\ne0\); the depressed linear coefficients (before factoring out its leading coefficient) for \(T,O,I,D\) are \(-1/6,1/3,1/6,-1/2\). Such a cubic has \((2p+\chi(-3))/3\) values. To see this, count ordered distinct equal-value pairs on \(x^2+xy+y^2=-a\). This conic has \(p-\chi(-3)\) points (norm in the nonsplit case, product of two nonzero coordinates in the split case). Its diagonal points are the critical points and are equinumerous with output fibers of size two. Writing \(N_2,N_3\) for the two- and three-element output fibers gives \(3N_2+6N_3=p-\chi(-3)\), which yields the value-set formula. Every value in that image has a regular preimage: a multiple root is double (since \(a\ne0\)), and the same cubic then has a distinct third root, which is rational and simple. Therefore any two noncubes attain each residue with unit derivative by their image sizes.
* With one cube and one noncube, use the same image-size test. When \(p\equiv1\bmod3\), cubes have \((p+2)/3\) distinct values, and noncubes have \((2p+1)/3\); the sizes sum to \(p+1\). When \(p\equiv2\bmod3\), cubes are onto. In either case one can make the noncube index the nonsingular input. For two cubes and \(r\ne0\), the projective cubic \(X^3+Y^3=rZ^3\) is smooth, and for \(p\ge13\) the Hasse bound gives more than three rational points, hence an affine point. It is nonsingular in the affine chart. For \(r=0\) use \(1,-1\). Nonsingular solutions lift to all powers.
* CRT can combine \(x,y\) separately, using periods \(p^{e+v_p(d)}\) for a row with integer numerator and denominator \(d\); choose nonnegative representatives. A zero for padding is always available as \(F(0)=0\). The individual obstructions at 3, 9 and 5 already make the all-moduli budgets sharp.

In fact **even the union of all five one-term families misses \(2\bmod45\)**: cubes fail mod 9, icosahedrals mod 3, and the other three mod 5. The new two-term conclusion is purely local. Over actual nonnegative integers, each fixed pair has only \(O(X^{2/3})\) two-term candidates up to \(X\), by cubic growth, so those sums have density zero despite attaining every finite residue. This is a sharp example of what a successful finite torsion or tiling transport can establish, and exactly why it cannot by itself settle Pollock's unrestricted conjectures.

Replay: node replay.cjs. It checks the 64 tournament orientations, golden supporting faces, shifted polynomial rows, local tests, and exceptional Ogg data. The lifting and every-prime assertions use the arguments above, not finite extrapolation.
