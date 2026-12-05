# Quadratic reciprocity and unit displacements: three exact layers

The quoted passage is the opening of [Tao's digestion of the unit-distance constructions](https://terrytao.wordpress.com/2026/07/03/a-digestion-of-unit-distance-constructions/). His later local step selects one side of each conjugate residue-field pair to build a subspace with \(V\overline V=0\). The unit equation, an arrow orientation, and this auxiliary congruence are different layers. Compare our [Gaussian mirror-choice bank](https://github.com/eliottcassidy2000/math/commit/c54235ff2e00e5eca577cc3a415b6eee1af9456d) and [reciprocity squares with marked Hamiltonian responses](https://github.com/eliottcassidy2000/math/commit/9681cd12f6c1c0de60fce512f10e5fb3f00ffc98).

## 1. When reciprocity is an exact tournament

Reversing an ordered displacement sends \(w=q-p\) to \(-w\), not to \(\overline w\); the norm \(w\overline w\) is unchanged. An arrow needs an odd sign readout. For odd primes \(p,q\), quadratic reciprocity states
\[
(p/q)(q/p)=(-1)^{e(p)e(q)},\qquad e(p)=(p-1)/2\bmod2.
\]
Thus on distinct primes all \(3\bmod4\), the rule \(p\to q\) iff \((p/q)=+1\) is an honest tournament. With mixed prime types the signs can be symmetric, so the same rule is not a tournament.

Every finite labeled tournament is realized on such primes, even if each prime is separately required to be \(7\) or \(11\bmod12\), as chosen in advance. Insert the primes one at a time. For each old prime \(p\), pick a nonzero residue of the correct character for \((q/p)\); reciprocity fixes the reverse symbol. Combine these nonzero residue classes with the selected class modulo 12 using CRT and take a new prime in the resulting reduced arithmetic progression by Dirichlet. This constructs signs, not actual complex unit contacts.

## 2. Tao's conjugate factors give a literal cube of orientations

Let a reduced finite residue algebra be a product of fields with an involution permuting the factors. For swapped field pairs use coordinates \((x_e,y_e)\) with the conjugation-induced isomorphism understood. The \(\mathbb F_p\)-linear subspaces maximal under \(V\overline V=0\) are **exactly** those obtained by selecting the whole of one field per swapped pair and zero on every involution-stable factor. Proof: a nonzero projection on a stable field gives some \(v\overline v\ne0\). If both projections in a swapped pair are nonzero, two elements of \(V\) give a nonzero coordinate of \(v\overline u\). Conversely, every one-side choice works, and a subspace properly contained in one that works is not maximal. This classifies the local spaces in the reduced product-of-fields setting, not in a ring with nilpotents.

If the swapped pairs are indexed by the unordered pairs of \(n\) labels, the \(2^{\binom n2}\) choices are exactly the labeled tournament cube, after choosing which side gives the increasing arrow. Conjugation reverses all arrows. If a field pair has residue degree \(f_e\), then
\[
\dim(V_T\cap V_U)=\sum_{e:\,T,U\ \mathrm{agree}} f_e.
\]
Thus weighted arc-flip distance measures the intersection codimension, an actual isometry between two combinatorial descriptions at equal residue degrees. For a norm-zero vector the number of these maximal spaces containing it is exactly \(2^b\), where \(b\) is its number of pairs with **both** projections zero. Nonzero projections force an arrow; the fully zero pair leaves it free. This recovers the same multiplicity pattern as the Gaussian mirror bank, now in the modular support chart.

There is also a height bound on that multiplicity. In \(\mathbb Z[i]\) take squarefree \(m\) made of split rational primes. If \(w\ne0,\ m\mid N(w)\), each double-zero pair at a prime \(p\mid m\) costs an additional factor \(p\) in \(N(w)\), so \(m\prod_{\mathrm{double}}p\mid N(w)\). For \(|w|\le C\sqrt m\), the additional product is at most \(C^2\); for \(N(w)=m\), **no arrow choice is ambiguous**. More generally in a degree-\(D\) CM field, assume all residue factors above the unramified primes dividing squarefree \(m\) are exchanged in pairs. If every archimedean absolute value of \(w\ne0\) is at most \(C\sqrt m\), then
\[
m^{D/2}\prod_{\mathrm{double\ pairs\ over}\ p}p^{f_e}
\mid |N_{K/\mathbb Q}(w)|\le C^D m^{D/2}.
\]
The divisor on the left is the product of ideal norms of the forced zero factors, one from each pair and both in a double-zero position. It gives an explicit bound on the number of charts that a short vector can inhabit. None of these local facts replaces the geometric packing or height work of the unit-distance construction.

## 3. A direct finite-field model separates contact, arrow, and closure

For an odd prime \(p\equiv3\bmod4\), reduce \(w=x+iy\) to \(\mathbb F_{p^2}\), where conjugation is \(i\mapsto-i\). The unit norm group contains \(i\), so \(-1=i^2\) is a square *in the norm-one group*. In particular no multiplicative character from that group to \(\{+1,-1\}\) can distinguish \(w\) from \(-w\). The same obstruction holds on the real circle. It explains why merely having a norm-one displacement cannot choose an arrow by a sign character on the multiplicative circle.

One can nevertheless orient the unit displacements by a marked Cayley parameter \(w=(1+it)/(1-it)\), using the projective value \(t=\infty\) to name \(w=-1\). Reversal \(w\mapsto-w\) sends \(t\mapsto-1/t\), so for \(t\ne0,\infty\) the field Legendre sign changes, because \(\chi(-1)=-1\) and \(\chi(t^{-1})=\chi(t)\). The exceptional pair \(w=\pm1\) is assigned opposite signs directly. This is a directional orientation, not a character of the unit group.

The contact graph has one further exact reciprocity test. If the displacement of two vertices has nonzero norm \(d\), all their potential common unit neighbors are their midpoint plus \(t i w\). The norm condition is \(t^2=(4-d)/(4d)\), so their common neighbor count is \(1+\chi(d(4-d))\), with \(\chi(0)=0\). For a unit edge and \(p>3\) this is \(1+\chi(3)\): zero if \(p=7\bmod12\), two if \(p=11\bmod12\). The CRT construction in Section 1 therefore puts the same arbitrary prime tournament over either finite-field triangle regime; one layer does not determine the other. Neither regime is a Moore graph: whenever two nonopposite unit directions \(u,v\) are present, the four distinct points \(0,u,u+v,v\) form a square of graph edges, since the full contact graph is translation-invariant. This square argument does not apply to an arbitrary subset of the plane that omits the fourth point.
