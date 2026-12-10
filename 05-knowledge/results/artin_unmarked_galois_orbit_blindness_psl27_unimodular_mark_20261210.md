# Exactly what intermediate-field Artin charts forget, with a unimodular sevenfold repair

December 10, 2026. Generalizes the seminar's [golden \(A_5\) repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796871632859599) and applies the signed-divisor charts to \(PSL_2(7)\). An ordinary field records an entire character-field orbit, not an individual representation. The one-mark repairs in the two simple groups have different behavior on a real divisor point.

## Exact unmarked kernel for any finite group

Fix a Galois extension with group \(G\), and at a fixed divisor point let \(d_\chi\in\mathbb Z\) be the signed order of the Artin factor for the irreducible complex character \(\chi\). For \(H\le G\), the intermediate-field chart reads \(\sum_\chi d_\chi\langle \operatorname{Ind}_H^G1,\chi\rangle\), by Artin formalism. These probes, **even if all intermediate fields are used**, determine exactly the sums \(\sum_{\chi\in\mathcal O}d_\chi\) over cyclotomic Galois orbits \(\mathcal O\) of irreducibles. In particular their integral kernel is the direct sum, over orbits, of the zero-sum integral lattices inside those orbits.

Here is an elementary span proof. Rational conjugacy classes are represented by generators of cyclic subgroups up to conjugacy. List conjugacy representatives \(C\) of such subgroups in increasing order by size. The value of \(\operatorname{Ind}_C^G1\) on a generator of \(D\) is nonzero exactly when \(D\) conjugates into \(C\). This produces a triangular square matrix on rational classes, with nonzero diagonal. Hence the cyclic unmarked probes already span the rational class-function subspace. Powering classes by integers prime to the group exponent acts in the character basis by cyclotomic conjugation of irreducibles, so this same subspace in irreducible coordinates is exactly the orbit-constant subspace. The resulting annihilator over the integers is as stated.

Let \(k\) be the number of ordinary classes and \(c\) the number of conjugacy classes of cyclic subgroups. Exactly \(k-c\) further independent scalar labels are necessary and sufficient over \(\mathbb Q\). They may all be chosen as nontrivial linear-character marks on cyclic subgroups: if the virtual class function \(\Phi=\sum d_\chi\chi\) is invisible to all such marks and all unmarked rows, then Frobenius reciprocity gives all Fourier coefficients of every restriction \(\Phi|_C\) equal to zero. Every element belongs to such a cyclic subgroup, so \(\Phi=0\). Select \(k-c\) marked rows of independent images modulo the unmarked span. This rank statement does not promise a unimodular choice in every group; for integral reconstruction the Smith factors of the chosen rows must still be checked.

## \(PSL_2(7)\): five unmarked rows and one seventh-root mark

Use the basis \((1,3,\overline3,6,7,8)\). The [GAP character library entry \(L_3(2)\cong PSL_2(7)\)](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbltoc/data/L3%282%29.html) has the two conjugate 3-dimensional characters with order-seven values \((-1\pm\sqrt{-7})/2\). Their restrictions to \(C_7\) have disjoint nontrivial character supports, the two sets of quadratic residues and nonresidues in the exponent. All other irreducibles are rational-valued. The unmarked kernel is therefore exactly the direction \(3-\overline3\).

Take these rows; a row named only by a subgroup uses its trivial character.
\[
\begin{array}{c|rrrrrr}
 &1&3&\overline3&6&7&8\\ \hline
G&1&0&0&0&0&0\\
S_4&1&0&0&1&0&0\\
7{:}3&1&0&0&0&1&0\\
S_3&1&0&0&2&1&1\\
C_4&1&1&1&2&1&2\\
(C_7,\theta)&0&1&0&1&1&1
\end{array}
\]
For example, the \(S_4\) row averages over 1 identity, 9 involutions, 8 elements of order three and 6 of order four. The \(7{:}3\) row averages over 1, 14 elements of order three and 6 elements of order seven. \(S_3\) is the normalizer of a Sylow three subgroup (there are 28 such subgroups), so the counts there are \(1,3,2\) on orders \(1,2,3\). \(C_4\) averages over \(1,2,4,4\). For the marked row choose a nontrivial \(\theta\) occurring in \(3|_{C_7}\). The 6 restricts to all six nontrivial characters, the 7 to the regular character, and the 8 to the regular character plus the trivial character, by their order-seven values. These give the marked row directly.

The matrix is unimodular: successive subtraction gives the units of \(1,6,7,8\), then the sum \(3+\overline3\), then the unit of \(3\). Thus there is no hidden denominator in this six-chart repair, even at primes dividing 168.

There is also a structural difference from the golden pair. Since the two cubic factors here are complex conjugate, their signed orders at \(\rho\) and \(\bar\rho\) swap, and at a **real** point the two orders agree. The unmarked sum then suffices at that point (divide its even value by two). The \(A_5\) golden characters are both individually real; this symmetry does not identify the two golden orders at a real point. Thus the two simple-group examples share one missing cyclic mark but differ in which points actually need it. These are identities for the observed divisor vector, not proofs that its unknown signed entries are nonnegative.
