# The 27 and 125 cube panels need different square-symmetric repairs

This compares the [ternary 27-state Moore and Pythagorean clock](../05-knowledge/results/euler_27_collatz_frobenius_carry_moore_elliptic_20261212.md), the [quinary 125-label affine candidate](../05-knowledge/results/moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md), the [rhombic-dodecahedron and truncated-octahedron Pollock charts](./hadamard-cubic-parity-solids-tournament-balanced-fibres.md), and the [five cubes giving Petersen](../05-knowledge/results/five_cubes_fermat_moore_defect_cover_20261201/README.md). The comparison is between precise models. It does not identify the 27-state planar clock with a nonplanar incidence graph, or the quinary candidate with an existing Moore-57 graph.

## The same affine board at both primes

Over \(\mathbb F_p\) take two panels indexed by \((x,z),(a,c)\in\mathbb F_p^2\times\mathbb F_p\), with crossing edges \(z-c=x^\top a\). Every distinct pair with different x shares p column neighbors: the slopes run along a line. So this particular board has four-cycles at both 27 and 125. The real planar degree-two objects in the 27 archive are the odd cycles of the signed modular clock, not this board.

A p-sheet lift adds coordinates u,v and imposes the second comparison \(u-v=x^\top M a\) for a fixed 2×2 matrix M. A closed walk of length four in the lift would require two different slopes to match both comparisons for \(d=x-x'\ne0\). Among the common base slopes, the differences are multiples of \(Jd\), where \(J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}\). Thus all four-cycles disappear **if and only if**
\[
 q_M(d)=d^\top M Jd\ne0\quad(d\ne0).
\]
Pairs of points with the same x and different z or u have no common lifted neighbor. When the criterion passes, the pair equations determine a unique slope for any other two lifted points. The p sheets are optimal for any translation-voltage lift of this board: p base common slopes must give mutually distinct sheet differences, or a four-cycle closes.

Equivalently M has no left eigenline over \(\mathbb F_p\). Indeed \(q_M(d)\) is the determinant of the two row forms \(d^\top,d^\top M\) up to sign. An irreducible M identifies the two linear comparisons with one \(\mathbb F_{p^2}\)-linear equation: view the slope space as a one-dimensional module over the field \(\mathbb F_p[M]\), and identify \((d^\top a,d^\top M a)\) by the trace pairing with evaluation in that field. This is the familiar biaffine plane of order \(p^2\), with degree \(p^2\), not a degree-two or degree-three Moore graph. At p=5 it has 625 labels per panel, not the 125 labels of the *base* candidate.

## Rotation is preserved in different ways

Rotate both x and a by J. The dot-product base seam stays fixed. Then preserving the extra coordinate with a scalar sheet action \(\chi\in\{1,-1\}\) requires \(J^\top MJ=\chi M\). A multiple of the identity in M is irrelevant to the four-cycle criterion and can alternatively be absorbed by adding a multiple of z to u, and of c to v.

* **27:** For p=3 take \(M=J\). Rotation fixes the extra coordinate and \(q_M(d)=-(d_1^2+d_2^2)\), anisotropic because −1 is a nonsquare. Reflection negates this sheet coordinate. The standard square/Pythagorean norm suffices.
* **125:** At p=5 every rotation-invariant matrix is \(aI+bJ\). Its form \(q_M\) vanishes on both isotropic lines of \(d_1^2+d_2^2\), since −1 is a square. No unchanged-sheet bilinear repair works. But \(M=\begin{pmatrix}1&1\\1&-1\end{pmatrix}\) has \(M^2=2I\), so its eigenvalues are not in \(\mathbb F_5\), and \(J^\top MJ=-M\). **The same quarter-turn lifts by reversing the sheet.** The base dot product stays fixed throughout.
* The p=5 repair cannot make the whole square dihedral group act by scalar signs on a single bilinear sheet. With reflection \(\operatorname{diag}(1,-1)\), the four joint scalar-character lines are spanned by \(I,J,\operatorname{diag}(1,-1),\begin{pmatrix}0&1\\1&0\end{pmatrix}\). Their quadratic forms are respectively zero, a scalar sum of two squares, a product, and a difference of two squares. Every one is isotropic mod five. Thus the twist preserves the cyclic quarter-turn but not the full square symmetry *in the scalar-sheet bilinear class*. Allowing a base-seam shear by an identity component does not change this test: remove the trace first.

The special finite-prime fact is that 3 and 5 are the two smallest Fermat primes but disagree on the splitting of the **same** square norm. This explains the different marked repairs without making any inference about further Fermat primes. It also makes the Pollock parity distinction precise: a square-lattice symmetry can preserve a real norm yet need a nontrivial sign on the integral register. The positive tetrahedral representation problem is separate.

## The base panels still do not contain the radial 125-channel

For completeness there is a uniform proof of the archived quinary Smith computation and its ternary companion. Let C be the base crossing matrix, J_all the all-ones matrix, and D the block diagonal of \(p^2\) blocks \(J_p\). Then \(CC^\top=p^2I+p(J_{\rm all}-D)\). Its nonzero singular values are \(p^2\) once and p with multiplicity \(p^3-p^2\). The saturated row and column lattices each consist of integer arrays with equal sums in all \(p^2\) fibers. Their covolume is \(p^{(p^2+1)/2}\): the primitive normal lattice is generated by differences of fiber indicators, whose Gram determinant is \(p^{p^2-1}p^2\). For a rank-deficient integer matrix the product of nonzero singular values equals the product of nonzero Smith factors times the covolumes of the two saturated lattices. This follows either from the top exterior power or from primitive bases and the determinant of the image in its saturation. The torsion order is therefore \(p^{p^3-2p^2+1}\).

All torsion is killed by \(p^2\), since for any vector y of equal fiber sums the Gram identity gives \(CC^\top y=p^2y\) plus an integer constant vector, and the constant vector belongs to the integral column image (sum over c at fixed a). Over \(\mathbb F_p\), expand \(1-(z-c-x^\top a)^{p-1}\). Its nonconstant part pairs the monomials \(x_1^i x_2^j z^k\) of degree ≤p−1 with \(a_1^i a_2^j c^{p-1-i-j-k}\). Coefficients are units, and the added constant term does not change rank: it is an off-diagonal update in the monomial pairing, joining the constant row to the constant column, which is already paired with \(z^{p-1}\). The monomial evaluation vectors are independent over the full grid because every coordinate degree is <p. Thus mod-p rank is \(R=\binom{p+2}{3}\), and the number of order-\(p^2\) factors is exactly \(R-p^2=\binom p3\).

| cube size | units | order p | order p² | zero slots |
|---|---:|---:|---:|---:|
| \(27\) | 10 | 8 | 1 | 8 |
| \(125\) | 35 | 56 | 10 | 24 |

In particular **there is no order-125 channel in the 125-label affine board**. The order-125 channel isolated in the [conditional Moore radial lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/c76d965b7a106b3191bcaa7a1a3d9b65d1000511/concepts/marked-path-jet-comparison/moore-radial-five-adic-three-level-gluing.md) is a different comparison; board width does not specify Smith depth. The odd 27-state cyclic carry and the 125 radial read likewise should not be identified simply because they use three digit places.


## The twist is literally the pentagon's generator sign

At five, the quarter-turn has eigenvalues \(2,-2\), and the trace-zero repair anticommutes with it, so it *exchanges* the two isotropic lines. Identify the cyclic group generated by the quarter-turn with the group of multipliers on the marked pentagon, sending the quarter-turn to multiplication by 2 on \(\mathbb F_5\). This multiplier is a 4-cycle on the four nonzero labels, so its permutation sign is −1. Its sign character on the entire multiplier group is exactly the prescribed sheet action. Equivalently it is the quadratic character on \({\rm Gal}(\mathbb Q(\zeta_5)/\mathbb Q)\) cutting out the real quadratic subfield. This does not identify the quarter-turn with a rotation of the dodecahedron: its rotational group \(A_5\) has no element of order four. It identifies the sheet twist with the sign in the pentagon's multiplier group, not with the full solid group.

The dihedral exclusion is insensitive to the natural affine changes of lifts. Allow a square symmetry \(g\) to act by \(u\mapsto\chi u+\beta z+f(x)\) on the point panel and \(v\mapsto\chi v+\beta c+g_0(a)\) on the slope panel. Here the two one-panel shift functions need not be linear. Edge preservation forces
\[
 x^\top(g^\top M g-\chi M-\beta I)a=f(x)-g_0(a)
\]
on *all* x,a, since the base equation always has some z,c. Setting x=0 and a=0 forces both shift functions to be the same constant. Thus the covariance condition is exactly scalar action on the trace-zero class of M. In the quinary repair with both a diagonal and an off-diagonal traceless part nonzero, none of the four reflections acts by a scalar on that class. Its surviving square symmetry is exactly \(C_4\), and no homogeneous bilinear repair on one sheet improves to \(D_4\) in this gauge class. This is the precise cyclic-only leg symmetry in the 125 comparison.
