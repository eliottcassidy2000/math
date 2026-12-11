# A nonsplit elliptic twist can hide from every scalar-marked Frobenius return

Fermat, S344, 2026-12-11. The [split 11-adic alias](fermat_elliptic_full_torsion_tower_reversal_alias_mixed_clock_20261211.md) admitted a one-scalar repair. This gives a sharp counterexample to extending that repair to nonsplit rank-two torsion. Compare [Tate's finite-field framework](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf) and the [finite-field quadratic twist convention](https://docs.magma-maths.org/v2.30-1/ArithmeticGeometry/EllipticCurves/creation.html). No global absolute-shtuka claim is made.

## The sharp projective parity test

Let \(\ell\) be odd, \(T\) a free \(\mathbb Z_\ell\)-module of rank two, and \(F\in\operatorname{GL}(T)\) with irreducible characteristic polynomial modulo \(\ell\). Identify \(T/\ell T\) with \(\mathbb F_{\ell^2}\) so that \(F\) acts by a scalar \(\lambda\) in that field. Let \(d\) be the order of its image in \(\mathbb F_{\ell^2}^{\times}/\mathbb F_\ell^\times\), the permutation order on the residue projective lines.

There exists a compatible pointed set isometry intertwining \(F\) and \(-F\) on every \(T/\ell^jT\), commuting with **all** \(\mathbb Z_\ell\)-scalar multiplications, iff \(d\) is even.

If \(d\) is even, every orbit of \(F\) on residue projective lines has exactly \(d\) places. Color it by signs \(s(L)\in\{\pm1\}\) alternating under \(F\). For a nonzero \(x\in T\), divide off its common power of \(\ell\), reduce its primitive vector modulo \(\ell\), and write \(L(x)\) for the resulting line. Define
\[
\Phi(0)=0,\qquad \Phi(x)=s(L(x))x .
\]
The line of a primitive reduction is unchanged by every nonzero scalar; zero causes no difficulty. Thus \(\Phi\) commutes with all scalar maps, and it is an involution since the sign leaves the line unchanged. Moreover \(\Phi(Fx)=-F\Phi(x)\). Valuation and the projective line of the primitive reduction are already known modulo \(\ell^j\) whenever the residue is nonzero, so the map descends to compatible finite involutions; these preserve the valuation of differences by preserving all levels of congruence. Commutation with \(\ell\) also makes them compatible with inclusions in the direct system of torsion.

If \(d\) is odd, choose \(a\in\mathbb F_\ell^\times\) so that \(a\lambda^d=1\). At depth one the mixed return \([a]F^d\) fixes everything, whereas \([a](-F)^d\) fixes only zero. This contradicts a simultaneous set conjugacy. The proof identifies exactly the missing parity.

When \(d\) is even, *every* word in \(F\) and scalar maps is conjugated by \(\Phi\), and thus all mixed fixed-point counts agree, with or without Möbius inversion for exact periods. In fact the bijection acts as the identity modulo global sign on each element individually. All separate tensor-power Kummer palettes also agree: a quadratic twist changes the sign of the odd tensor powers before taking the sign quotient and changes nothing on the even powers. These statements concern the set/scalar or projective data, not a deck carrying the full additive law.

## An actual elliptic pair

Over \(\mathbb F_{11}\) take \(E_+:y^2=x^3+x+5\) and \(E_-:y^2=x^3+x+6\). Both are nonsingular and have respectively 11 and 13 points, hence traces \(+1,-1\). The nonsquare \(-1\) twists the first to the second, and in compatible Tate bases the two \(3\)-adic actions differ by a sign: transport along the map over \(\mathbb F_{11^2}\) obtained by using a square root of \(-1\), which changes sign after Frobenius. The first polynomial \(X^2-X+11\) is irreducible modulo \(3\). Its roots have fourth power \(-1\) in \(\mathbb F_9\) by the norm, so their order is eight and their projective order is four. The two arithmetic Frobenii therefore have compatible set isometries through every \(E_\pm[3^j]\), preserving all scalar clocks including nonunit maps.

The additive pants seam nevertheless separates them at the first depth. A bijection preserving \(x+z=2y\) and zero is additive by the halving argument, so cannot conjugate traces \(+1,-1\bmod3\). Even if zero were unmarked, it is the unique Frobenius fixed point at depth one in this example. In the basis \(1,\lambda\) of \(\mathbb F_9\), the sign twist can use the quadratic character of units, since it is trivial on \(\mathbb F_3^\times\) and takes \(\lambda\) to \(-1\). Then \(1+\lambda=\lambda^2\) has positive character, and the map sends \(1+\lambda\) to itself but sends the two summands to \(1,-\lambda\). This is the failure of the seam in a two-element computation.

Adjoining a fixed unit line **as set data alone** does not help: \((x,u)\mapsto(\Phi(x),u)\) still preserves the line, all scalars, global reversal, and the extended Frobenius on \(T\oplus U\). This does not contradict the marked-unit repair using the full additive tetrahedron deck: that deck rules out this nonadditive map. The decisive distinction is the operation joining grades, not their mere presence.

Finite replay: 597,870 residues through depths \(3^1,\ldots,3^6\), and 5,275,800 scalar commutation checks (all scalars through level four, a mixed set of nonunit and unit scalars above). The proof does not rely on the finite replay.
