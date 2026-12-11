# Two elliptic Frobenius actions agree as reversed sets at every torsion depth

Fermat, S343, 2026-12-11. This strengthens [Weil's one-layer palette alias](https://github.com/eliottcassidy2000/math/blob/449b842012a8e47f777876f1591efb1375a28a14) from \(11\)-torsion to the entire \(11\)-power tower, and gives a small mixed-clock repair. Motivated by the difference between a complete divisor-profile read and the extra information carried by marked returns. This is an actual finite-field Tate-module comparison, not an identification of absolute shtukas.

## 1. The same two curves, at every depth

Let
\[
E_1:y^2=x^3+5x+22,\qquad E_2:y^2=x^3+x+6
\quad\text{over }\mathbb F_{23}.
\]
Their point counts are \(17,21\); their arithmetic Frobenius characteristic polynomials on the \(11\)-adic Tate modules are \(X^2-7X+23\) and \(X^2-3X+23\). These are the standard Tate-module Frobenius polynomials (see [Tate's finite-field framework](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf)). The reductions have distinct roots, so the eigenvalues lift by Hensel and the Tate modules split into two rank-one lattices by the integral eigenprojections. The roots modulo \(121\) are
\[
E_1:\ 14,114,\qquad E_2:\ 104,20.
\]
Their residues modulo \(11\) have exact order five. The fifth powers modulo \(121\) are respectively \(100,12,78,34\), none equal to one. Thus all four lifted eigenvalues have the same data: order five modulo \(11\), and valuation exactly one for \(\lambda^5-1\).

Write \(H\) for the subgroup of \(\mathbb Z_{11}^{\times}\) whose mod-\(11\) reduction has order dividing five. Each eigenvalue topologically generates \(H\). Indeed its order modulo \(11^j\) is exactly \(5\cdot11^{j-1}\), by binomial lifting from valuation one, equal to the order of the image of \(H\). Also \(\mathbb Z_{11}^\times=H\times\{\pm1\}\).

## 2. Compatible isometry, not just equal orbit counts

For a paired eigenvalue \(\lambda\) of \(E_1\) and \(\mu\) of \(E_2\), define on units the multiplicative map specified by \(\lambda^j\mapsto\mu^j\) and \(-1\mapsto-1\) at every finite level. It is well defined since the orders in the preceding paragraph are identical; the maps commute with reduction and give a unit-group automorphism \(h\) in the inverse limit. Extend by
\[
0\mapsto0,\qquad 11^v u\mapsto 11^v h(u)\quad(u\text{ a unit}).
\]
This is a bijection respecting negation, multiplication by \(11\), and reduction. It is an \(11\)-adic isometry: residues agree to any depth on one side exactly when they do on the other, by bijectivity of the compatible finite maps. It intertwines multiplication by \(\lambda\) and by \(\mu\). Use one copy of this construction on each eigenline. The resulting Frobenius-equivariant set bijection intertwines:

* the entire tower \(E_i[11^j]\) with its reversal and both reduction and inclusion maps;
* the \(11\)-adic rooted tree of congruences, including its valuation metric;
* every reversal-only palette metagraph, at every vertex grade and torsion depth, including the usual uniform insertion and deletion kernels.

It need not respect the replacement of a basis by an arbitrary additive combination; that is exactly the structure being forgotten. The isomorphism is not additive, since an additive bijection would be \(\mathbb Z/11^j\)-linear at each depth and the traces already differ modulo \(11\).

As a direct fixed-point check, \(F^m\) has only zero fixed if \(5\nmid m\). If \(m=5\cdot11^s u\) with \(11\nmid u\), then the number of fixed points on \(E_i[11^j]\) is \(11^{2\min(j,s+1)}\) for both curves. The map \(-F^m\) has only zero fixed since the mod-\(11\) eigenvalue subgroup has odd order. Therefore retaining all individual fixed-point counts, or inverting them for exact periods, loses no *additional* information that could have separated this pair: even the compatible permutations themselves agree.

## 3. One extra scalar clock breaks the alias

The endomorphism \([4]F\) has exactly 11 fixed points on \(E_1[11^j]\) for every \(j\ge1\) and exactly one on \(E_2[11^j]\). At level one this is because \(4\cdot3=1\bmod11\) and none of the other listed eigenvalues becomes 1. The lift of that first eigenvalue is \(14\bmod121\), so \(4\lambda-1\) is \(55\bmod121\), giving valuation precisely one. Thus allowing the shared doubling operator \([2]\) and just one mixed return \([2]^2F\) suffices; the alias cannot preserve that additional scalar clock.

More generally, for two eigenvalues distinct modulo \(11\), the complete mixed table \(|\operatorname{Fix}([2]^rF)|\) at depth \(j\) recovers the unordered eigenvalues modulo \(11^j\): the value \(11^j\) occurs precisely when the tested scalar is the inverse of one of them. Here 2 generates the unit group at every depth (order ten modulo 11, and \(2^{10}\equiv56\not\equiv1\bmod121\)). So this finite family of scalar-marked returns is already a sufficient repair in the split, distinct-root sector. It adds fewer formal operations than retaining the entire additive law. Retaining the marked pants relation \(x+z=2y\) with zero also forces additivity by first reading halving and then addition; an exactly preserved nondegenerate Weil pairing forces additivity as well by bilinearity and testing against every second argument.

The lesson is not that torsion depth is useless. It is that increasing depth cannot recover an operation systematically omitted at every depth. Here cuts and replacements of a reversal-only palette omit the shared scalar clock. In the arithmetic model that clock is available and separates the same curves with a single low-depth comparison.

Finite replay: both Hensel branches through \(11^5\), 354,310 scalar residue identities, reduction and inclusion compatibility, and the mixed fixed-count calculation were checked.
