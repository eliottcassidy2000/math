# The Petersen–dodecahedron Brauer trade has integral index exactly 3^5

December 11, 2026. In [Riemann's eleven-mark trade](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md), let \(X\) be the extra mark plus ten Petersen vertices (duads), and \(Y\) the five cubes plus six face axes of the dodecahedron, with the stated \(A_5\)-action. Their rational permutation representations have the same character. The following computes the **entire determinant obstruction** for integral comparisons.

**Theorem.** The smallest nonzero absolute determinant of an \(A_5\)-equivariant map \(\mathbb Z[Y]\to\mathbb Z[X]\) is \(243=3^5\). A canonical incidence choice has Smith form \(1^6,3^5\). Indeed every comparison has rank at most six mod 3, whereas this particular map is an isomorphism over \(\mathbb Z[1/3]\). So there is precisely one bad prime, and no change of integral comparison can remove any of its five missing first-digit directions.

## The six orbitals give the exact determinant

Let \(R\) be the \(10\times5\) incidence of a duad with its two labels. Let \(S\) be the \(10\times6\) incidence of a duad with the six even pentagons: identify each face axis with its selected even pentagon as in the earlier note, and test whether the duad is a side. The six entry classes of a comparison are: extra mark to cube, extra mark to axis, duad to incident/nonincident cube, and duad to side/diagonal axis. There are no finer classes. For the last assertion, the duad stabilizer has order six and cannot fix an axis whose stabilizer has order ten. It preserves both 3-element sides of the incidence test, so acts transitively on each. The cube incidence orbits are the original duad and its complementary triangle.

Thus all integral intertwiners have form
\[
 M=\begin{bmatrix}
 a\mathbf{1}_5^\top & b\mathbf{1}_6^\top\\
 cR+d(J-R)&eS+f(J-S)
 \end{bmatrix}
\]
with integer parameters, and \(J\) the appropriately sized all-ones matrix. The incidence identities are
\[
 R^\top R=3I+J,\quad S^\top S=3I+2J,\quad R^\top S=2J.
\]
A cube has four incident duads and any pair of cubes lies on one. Two pentagons in this even orbit share two sides: the axes action is doubly transitive, since its Sylow-five rotation fixes one axis and cycles the other five; the average intersection is two by counting side incidences. The cross identity says each label belongs to exactly two sides of each pentagon.

Over the reals, the zero-sum spaces on cubes and axes map to orthogonal zero-sum spaces on the duads with singular scales \(\sqrt3\,|c-d|\) and \(\sqrt3\,|e-f|\), in dimensions four and five. The remaining two-dimensional block in orthonormal constant bases has determinant
\(\sqrt3\,[5a(e+f)-2b(2c+3d)]\).
Hence, up to one fixed orientation sign,
\[
 \det M=3^5(c-d)^4(e-f)^5\bigl(5a(e+f)-2b(2c+3d)\bigr).
\]
Taking \(a=b=c=e=1,\ d=f=0\) makes the last factor \(5-4=1\) and both differences one. The comparison simply takes both all-ones rows on the extra mark and the two incidence matrices below.

## An isotropic subspace forces the full first-digit loss

Work now over \(\mathbb F_3\). Inputs which sum to zero separately on the cubes and on the axes form a codimension-two subspace. Their images have zero extra-mark coordinate and lie in
\[
 R(\mathbf 1_5^\perp)+S(\mathbf 1_6^\perp)\ \subset\
 \mathbf 1_{10}^\perp.
\]
The whole displayed image space is totally isotropic for the ordinary dot product, by all three Gram identities: the \(3I\) terms vanish and a \(J\) term pairs zero with every zero-sum input. The duad zero-sum space has dimension nine and is nondegenerate because \(10\not\equiv0\bmod3\). Thus any such isotropic subspace has dimension at most four. The two omitted input coordinates add at most two to the rank, proving the bound six for every \(M\), with no modular enumeration.

For the chosen incidence comparison, the determinant has valuation five, so the rank cannot be below six. Exactly five Smith entries are nonunits at 3, each with valuation one; no other prime can enter. This gives the asserted Smith form and proves the exact local equivalence away from 3.

The integral observation complements the paired-Frobenius test. It identifies where the first discrepancy is forced, and how large it is, in a common finite Galois representation: nine nonconstant rational directions share an incidence norm of three, which reduces to an isotropic space at 3. It neither constructs an absolute shtuka nor asserts an integral comparison in settings without the common \(A_5\) action.
