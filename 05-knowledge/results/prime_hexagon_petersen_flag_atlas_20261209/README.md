# The prime hexagon and integral square in the Petersen flag atlas

**2026-12-09.** A rank-three flag complex puts the hexagon and square in one geometric object. On the golden side both descend to a marked Petersen map; the six flag positions at a root can be read as its six Moore pins, provided one distinguishes pin edges from comparisons of pins. The new exact face-incidence calculation forces two pentagonal atlases and explains why the arithmetic sheet swap exchanges them. Repeating a prime thickens the coefficient square without adding a primitive Pythagorean sheet. [Executable check](replay.cjs).

Inputs: [prime-order hexagon and integral square](../prime_hexagon_integral_square_20261208/README.md), [integral duality and twins](../prime_hexagon_duality_square_twin_wheel_20261208.md), [the marked Platonic \(1+2+2\)](../cube_marked_ternary_platonic_local_20261209/README.md), [second orientation and the Petersen pins](../second_orientation_petersen_65_20261209/README.md), [Fermat Pythagorean packets](../fermat_pythagorean_moore_packets_20261204/README.md), and the [Moore half-trace comparison](../half_trace_moore_comparison_projector_20261209/README.md).

## 1. One cell complex for the square, hexagon and Platonic split

On a regular \(\{p,q\}\) map use a flag \((v,e,f)\) with vertex, edge and face mutually incident. Let \(s_0,s_1,s_2\) change exactly the vertex, edge and face respectively, keeping the other two marks. The three two-generator chambers have cycle lengths
\[
 |(s_0,s_2)|=4,\qquad |(s_0,s_1)|=2p,\qquad |(s_1,s_2)|=2q
\]
where the notation denotes the length of the alternating loop, not the order of the product. The first is always a square (two ends and two sides of a fixed edge). The last is a hexagon when \(q=3\), or the middle is a hexagon when \(p=3\). The full flag graph is cubic even when the original solid graph is not. This is the same rank-three reflection geometry as in [McMullen–Schulte](https://doi.org/10.1017/CBO9780511546686); the incidence loop count needs no reflection-group classification.

| Flags of original map | Ordered flag-cell lengths (square, face, vertex) |
|---|---|
| Flat triangle \(\{3,6\}\), flat square \(\{4,4\}\), flat hexagon \(\{6,3\}\) | \((4,6,12),(4,8,8),(4,12,6)\) |
| Tetrahedron \(\{3,3\}\) | \((4,6,6)\) |
| Octahedron, cube | \((4,6,8),(4,8,6)\) |
| Icosahedron, dodecahedron | \((4,6,10),(4,10,6)\) |

On \(N\) flags, the three kinds of faces occur \(N/4,N/(2p),N/(2q)\) times. With \(3N/2\) edges, the Euler equation is
\[
                   \chi=N(1/(2p)+1/(2q)-1/4).
\]
It forces \(24,48,120\) spherical flags in the three types, and \(60\) for the antipodal quotient of the golden type at \(\chi=1\). The three flat possibilities have zero curvature; the five oriented spherical choices are exactly \(1+2+2\) by swapping the two non-square slots. This makes the dictionary explicit without treating all five solid graphs as degree-three Moore graphs. The tetrahedron's own flag graph is the \(S_4\) permutohedral graph; fixing one of four positions gives a genuine six-permutation face on the other three. In particular a fourth marked parent is not a fourth independent prime in the hexagon.

## 2. Exactly two pentagonal face atlases, forced by a Gram calculation

Use the Petersen model \(KG(5,2)\) from the [Moore packet](../second_orientation_petersen_65_20261209/README.md). Its vertices are edges of \(K_5\), and adjacency is disjointness. A Hamilton cycle in \(K_5\) gives a pentagon in Petersen because disjointness on its five edges is another pentagon. Conversely five vertices on a Petersen pentagon involve each of the original five labels at most twice (the vertices containing a label form an independent set on a pentagon). The incidence total is ten, so each label occurs exactly twice. The five edges therefore form a simple 2-regular graph on five sites, necessarily one Hamilton cycle. This gives all 12 pentagons.

The five-label \(S_5\) acts transitively; the stabilizer of a cycle is \(D_5\), all of whose elements are even. The 12 pentagons therefore form **two six-orbits of \(A_5\)**. Each of the 15 Petersen edges occurs twice per orbit, by \(A_5\)-transitivity on edges and the incidence count \(6\cdot5=30\). Each orbit is a closed surface face system: at a trivalent vertex each pair of incident edges occurs in exactly one corner (the three corner-count equations have unique solution \(1,1,1\)). Its Euler characteristic is \(10-15+6=1\), so it gives a projective-plane embedding. The known antipodal dodecahedral quotient supplies the equivalent geometric hemisphere interpretation; see [Zaslavsky's signed Petersen treatment](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=40).

**No other pentagonal face systems exist.** Pair each \(K_5\) Hamilton cycle to the complementary Hamilton cycle. The complement lies in the opposite orbit: on \(\mathbb F_5\), multiplication by 2 takes step-one to step-two and is odd. Order the 12 columns by the two face orbits with these opposites aligned. The edge-face incidence matrix \(D\) has Gram
\[
 D^\top D=
 \begin{pmatrix}4I+\mathbf J&2(\mathbf J-I)\\
 2(\mathbf J-I)&4I+\mathbf J\end{pmatrix}
 \qquad (6\times6\text{ blocks}).
\]
Here each same-orbit pair of distinct faces shares one edge, while opposite cycles share none and every other cross pair shares two. To prove both regularities, the order-five rotation fixing a face also fixes its complement, and acts transitively on each of the remaining five in its own orbit and in the other orbit: the only step-invariant Hamilton cycles are the step-one and step-two cycles. There are five edge incidences with *other* faces in the same orbit and ten with faces in the opposite orbit. This gives the claimed entries without guessing the embedding.

Splitting sums and differences of orbit coordinates gives \(2I+3\mathbf J\) and \(6I-\mathbf J\). Therefore the spectrum is \(20,2^{(5)},6^{(5)},0\), and the single kernel line is the difference of the two orbit indicators. A \(0/1\) face vector using every edge twice must differ from one orbit indicator by an element of that line. The only choices are the two orbits themselves. This gives a finite common-frame rigidity theorem, not just an equality of face counts.

## 3. A rooted prime-order hexagon, with its actual sheet action

Name the root \(\{u,v\}\) and the other three star labels \(w_1,w_2,w_3\). Its three Moore branches have pins \(\{u,w_i\},\{v,w_i\}\) in opposite sheets. The root stabilizer in the five-label action is \(C_2\times S_3\). The \(C_2\) factor exchanges \(u,v\); the \(S_3\) factor permutes branches. To preserve **one** pentagonal atlas, the permutation must be even. Thus the lift of a branch permutation \(\sigma\) is forced to swap sheets exactly when \(\sigma\) is odd. This even root stabilizer has order six and acts freely and transitively on the six pins: a transposition fixing a branch toggles its sheet. The untwisted lift would give two three-element orbits. The same deck swap that arises from the earlier nonglobal CRT sign is an *odd* star permutation, so it exchanges the two pentagonal atlases rather than merely switching invisible labels inside one.

At the root, a flag chooses one incident edge and one face containing it. Read the distance-two pin reached by following that face away from the root along the chosen edge. This identifies the six vertex flags with the six pins: each edge has two faces and they use the two different continuations through the corresponding neighbor (the local link is a triangle). Read a flag by the ordered triple of branches: first is its edge, second the other root-edge of its face, third the remaining branch. Then \(s_1\) swaps the first and second slots, and \(s_2\) swaps the second and third. Mark the three branches by independent prime packets \(p,q,r\). This is the **literal** adjacent-swap hexagon of six prime orders. Its two three-swap paths to reversal agree, because they act on the same ordered names, as does the CRT comparison. A concrete choice \(2,3,5\) gives product 30, the first such three-prime center, and the spherical flag orders \((2,3,5)\) independently. The rotations of orders 2, 3 and 5 in the flag group should not themselves be treated as commuting CRT operators.

There are two distinct edge sets on these six pins. For \(s_1\), the two pins in the same face are Petersen-adjacent. For \(s_2\), the two pins in the same branch are opposite in the last-layer \(C_6\); the comparison is a diameter, not an edge of Petersen. Thus the last-layer Moore hexagon and the rank-two flag hexagon use the same six addresses but are **not the same geometric path**. This explains why one had to mark both sides of the three-branch construction.

## 4. The repeated-prime square is a norm on the shared line

At a fixed edge of the same projective map, the four flags are its two endpoints times its two incident faces. The vertex switch and face switch commute, giving the \((s_0,s_2)\) flag square. They act independently on the full four-flag module. Write \(T_i=1+s_i\), the push-pull norm for each switch. On the common constant line over \(\mathbb Z\), each restricts to multiplication by 2. There, the intersection of images is \(2\mathbb Z\), but their composite image is \(4\mathbb Z\). The missing quotient is \(\mathbb Z/2\), the same repeated-prime comparison in the [prior integral square](../prime_hexagon_integral_square_20261208/README.md). The corresponding two-term Koszul row \((2,2)\) has \(H_0=H_1=\mathbb Z/2\); the homology records the incidence shortcut that ordinary multiplication misses. At depths \(a,b\), replace the norm factors on the constant line by \(2^a,2^b\) and obtain the missing quotient of order \(2^{\min(a,b)}\). The set square of full flags still commutes. The obstruction appears **after passing to the common integral line**, not from a broken geometric square. This is a test model for the normalized trace after gluing, not a claim that these norm operators are absolute Frobenius.

In the twin-sandwich notation \((2,3,6)\) already shows the distinction: 6 records a product and is not a third prime mark. In the *separate* curvature notation, \((2,3,6)\) is Euclidean; tightening 6 to 5 makes the golden flag chart. The same warning applies to \((2,4,8)\): as a repeated-prime chain its Koszul dimensions are \(1,2,1\) over \(\mathbb F_2\), while as Coxeter orders its reciprocal sum is \(7/8\), a hyperbolic deficit of one eighth. The number match does not identify conductor homology with angle defect.

## 5. Why the Fermat/Pythagorean sheet test and the repeated square separate

As a *hypotenuse* \(N\) supported on odd primes \(1\bmod4\), a primitive Gaussian representation chooses one conjugate side for each whole prime power; global reflection identifies the choices in pairs. Prime-power depth does not add a sheet: the two roots of \(-1\) modulo a split prime lift uniquely to every power. A new split prime doubles the marked packet choices, whereas replacing \(p^a\) by \(p^{a+1}\) changes the integral overlap lengths without adding a primitive angular orientation. For example \(65=5\cdot13\) has primitive spinors \((1,8),(4,7)\). Repeating support 5 gives \(325=5^2\cdot13\), with primitive spinors \((1,18),(6,17)\); its extra point \((10,15)\) is imprimitive. The Moore two-sheet picture remains, while repeating the 5-packet carries a nonzero integral 5-seam. For a Fermat rung \(2^{2^j}+1\), the absence of a proper prime power and the earlier Gaussian fibre theorem make the first new orientation a genuine split into distinct primes; this reasoning does not rule out a later Fermat prime.

The other [Fermat/Moore calculation](../fermat_pythagorean_moore_packets_20261204/README.md) uses the **odd leg** instead, with \(t^2=4d-3\). Its distinct packets 3 and 5 give \(t\mid15\) through spectral integrality, not through this face-atlas construction; the \(t=15\) case still does not decide the degree-57 Moore graph. This is why the packet labels, the orientation of a face and the depth of a repeated comparison must remain different marks.

The new proof interface for the absolute program is now explicit: branch permutations give a flat \(S_3\) comparison when their coordinate names survive; the same geometric flags carry a nontrivial integral repeated square on the descended line; the face Gram forces exactly one orientation bit for its projective atlas. What is still missing is a construction transporting those three kinds of data on [Scholze's absolute geometry](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), together with a global comparison bound. Neither the curvature count nor the local conductor can substitute for that bound.
