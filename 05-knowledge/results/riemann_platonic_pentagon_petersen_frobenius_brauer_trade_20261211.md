# A pentagon-to-Petersen switch invisible to every single Frobenius

December 11, 2026. The [marked Dickman inverse](shannon_erdos25_multishift_dickman_overlap_identifiability_20261211.md) distinguishes a cyclic reading from a genuinely paired reading. Here is an exact algebraic version on the [3→5 Moore geometry](https://github.com/eliottcassidy2000/math/commit/5a5688901b59ea1744bd3f92e1c5637da07ed480). Two eleven-mark objects agree on the **whole cycle type**, not just on the fixed-point count, for every single Frobenius. A triangle with its reflection, or one order-three and one order-five Frobenius together, separates them.

## Five actual cubes, a marked pentagon, and ten Petersen vertices

Use the rotation group \(A_5\) of the dodecahedron. Its five inscribed cubes give five labels. The six opposite-face axes are its six Sylow-five subgroups. For a concrete combinatorial check, a five-cycle on the labels makes the ten duads into two complementary pentagons in the complete graph: side duads and diagonal duads. The four nonidentity elements of that Sylow subgroup give those two pentagons, since inverse cycles have the same edges. There are twelve unoriented pentagons; the stabilizer of one in \(S_5\) is \(D_5\) of order ten, entirely even. So the twelve split into two \(A_5\)-orbits of six, interchanged by taking the complementary pentagon (multiply cyclic labels by 2, an odd permutation). Either six-orbit gives the same axis set.

Make duads adjacent when disjoint. On the two five-cycles of side and diagonal duads, this is the ordinary Petersen graph: one rail joins side-duad positions at distance two, the other joins diagonal-duad positions at distance one, and a side has exactly one disjoint diagonal. In particular the three-valent Moore graph is not a new planar pentagonal tiling. The order-five rotation, the two pentagonal rails and the six actual face axes are different objects.

Let \(Z_1,Z_5,Z_6,Z_{10}\) be the trivial mark, cubes, axes and Petersen vertices. Compare
\[
                      X=Z_1\sqcup Z_{10},\qquad Y=Z_5\sqcup Z_6.
\]
The fixed-point table, by element order, is
\[
\begin{array}{c|rrrr}
 &1&2&3&5\\ \hline
 Z_1&1&1&1&1\\
 Z_5&5&1&2&0\\
 Z_6&6&2&0&1\\
 Z_{10}&10&2&1&0
\end{array}
\]
Both classes of five-cycles give the same entries. On axes, an involution fixes two: each of six dihedral normalizers contains five involutions, and there are fifteen conjugate involutions. Order three is absent from those normalizers and order five lies in just its own. On duads the entries follow directly by counting invariant two-subsets. This yields a [Brauer relation](https://arxiv.org/abs/1103.2047); equality on all powers gives equality of cycle multiplicities by divisor inversion. It is the first possible nontrivial trade by total size for \(A_5\): below orbit size 12 the only possible transitive sizes are \(1,5,6,10\), each unique. Indeed simplicity excludes indices below 5; index 5 acts faithfully on five labels and the point stabilizers are the \(A_4\)'s (an order-12 subgroup on the original five labels must have a fixed point, since a \(3+2\) orbit split would force size at most six). Index 6 groups are Sylow-five normalizers. An order-six subgroup cannot act transitively on the five labels and cannot act on four transitively; an orbit of size three must occur, whose complement is a preserved duad. The four displayed columns of fixed counts have only the stated integral relation up to multiples, with size eleven per side.

## What two marks recover, including the archived triples

An order-three rotation of a triangle alone does not separate the objects. Add the involution reflecting the triangle and simultaneously swapping its complementary duad. Together they generate its setwise \(D_3\) stabilizer in \(A_5\), fixing exactly the complementary Petersen vertex and the extra mark in \(X\), and no mark in \(Y\). Indeed the triangle and the duad are the two orbits on cubes; no point is fixed, and a group of order six cannot stabilize a five-axis. Thus the cyclic table hides a triangle-with-reflection test giving **2 vs 0**.

There is a direct residue readout from the two archived signed triples. With labels \(\mathbb F_5\) in cyclic order, \((2,-5,3)\) and \((-1,5,-7)\) reduce to triangles \(\{0,2,3\}\) and \(\{0,3,4\}\). Their complementary Petersen vertices are \(\{1,4\}\) and \(\{1,2\}\), respectively a diagonal and a side. They lie on different pentagonal rails, are not adjacent (both contain 1), and their unique common neighbor is \(\{0,3\}\), exactly the overlap of the two triangle labels. The residue map is a choice of geometric chart, not an identification of the original recurrences or a claim that their integral data reduce to these marks.

Finally **any** order-three rotation and **any** order-five rotation generate the full group. The subgroup order must be divisible by fifteen, and order 15 would give a normal Sylow-five subgroup despite its normalizer having size ten; order 30 is excluded by simplicity. Hence the paired fixed-mark count is **1 vs 0**, independent of which representatives of the two classes are used.

## Comparison with genuine plane tilings and the five solids

For the regular triangular, hexagonal, and square plane tilings, quotient by \(m\) times the standard translation lattice, with \(m\) large, to obtain genuine torus cellulations preserved by the lattice rotations. For any such rotation \(g\), oriented cellular chains give the fixed-count identity
\[
 \#V^g+\#F^g+\#E^g-\#\vec E^{\,g}=2-\operatorname{Tr}(g\mid H_1(\mathbb T^2)).
\]
Here \(E\) is the set of unoriented edges, and \(\vec E\) has both directed versions. Their trace difference accounts for an inverted edge rather than counting it as a positive contribution. For rotations of orders 3, 4, 6 the right-hand side is respectively 3, 2, 1. There is no order-five lattice rotation: its would-be trace \(2\cos(2\pi/5)\) is not an integer. On the sphere, the same chain argument gives 2 for **each** of the five Platonic solids with no \(H_1\) term. These are actual face/edge/vertex counts on the tilings and solids, not a way to obtain the Petersen graph by wrapping a planar patch. The triangle-plus-reflection test uses the spherical five-label symmetry, not a claim of fivefold periodicity in the plane.

## Explicit arithmetic realization

Take \(f=x^5-x^4+2x^2-2x+2\), the [quintic field of discriminant \(18496\)](https://www.lmfdb.org/NumberField/5.1.18496.1). The polynomial discriminant is \(136^2\); reduction mod 3 has no linear or quadratic factor, and mod 11 it is \((x-2)(x-3)(x^3+4x^2+3x+4)\) with irreducible cubic. Thus the Galois group is \(A_5\) by the same order-three/order-five test. In a splitting field let \(\alpha_i\) be its roots, ordered so that their Vandermonde is \(+136\). The pair sums and the even pentagon neighbor-product sums give the following corresponding resolvents:
\[
\begin{split}
 d(x)&=x^{10}-4x^9+6x^8-2x^7-x^6-22x^5+40x^4-16x^3
                        +12x^2-24x+8,\\
 b(x)&=x^6+6x^4-56x^2-136x+8.
\end{split}
\]
For \(b\), the value assigned to a pentagon \(C\) is \(\sum_{\{i,j\}\in C}\alpha_i\alpha_j\), on the orbit of the cycle \(0,1,2,3,4\). For \(d\), the value is \(\alpha_i+\alpha_j\). They can be verified by exact CRT: use the following root tuples in their listed order, multiply the factors for the duads or the six even unoriented cycles, and reconstruct signed coefficients. The product of the four primes is \(4783488135637>2\max(7^{10},46^6)\), sufficient because every quintic root has absolute value at most 3 by the Cauchy bound, so the two coefficient bounds follow by expanding the products.

| Prime | Ordered roots mod the prime |
|---|---|
| 691 | 390,183,428,445,628 |
| 1039 | 51,244,492,502,790 |
| 2267 | 1287,1439,1913,2177,2253 |
| 2939 | 1240,1379,1496,2096,2607 |

At 691 each of the two individual resolvents has distinct roots, which certifies that the stabilizers are exactly those of the marks; the quintic and sextic products also have disjoint root orbits over characteristic zero by their different degrees. Thus \(x\,d(x)\) realizes \(X\) and \(f(x)b(x)\) realizes \(Y\). Their étale algebras have identical unramified Frobenius cycle types at every prime (polynomial factor degrees agree wherever the chosen reductions are squarefree). For example mod 31 and mod 3 both products are squarefree. The factor-degree lists are \((1,1,3,3,3)\) and \((1,5,5)\), respectively, on both sides. But their order-three/order-five simultaneous fixed-mark readings disagree, independent of lift choices of the Frobenius elements in this particular finite Galois group.

The comparison toward absolute shtukas is only a test. A construction retaining just separate Euler factors would forget an explicitly certified simultaneous fixed-mark invariant. In this example there really is a common finite Galois group. It does **not** supply a common field for the level-11 crystalline operators, identify their Hodge lines across primes, or by itself construct an absolute shtuka.
