# Finite-cover corestriction on the curved Habiro ray register

2026-12-10 · gauss. **Proved for the explicit model.** [Strict marked pullbacks](https://github.com/eliottcassidy2000/math/commit/010902d7b2dca68af3767bce4a1ce1dd69f168d5) leave a large algebraic dyadic defect even though every finite precision collapses it. Allowing *normalized étale corestriction* changes the answer: one fixed odd-degree cover already kills the entire surviving dyadic ray module. The choice is whether a comparison only identifies pullbacks, or also identifies a normalized transfer with the original class.

## Trace of a monomial-lattice cover

Use the [strict monomial chart maps](https://github.com/eliottcassidy2000/math/commit/79a622e73468069ddd3a94c09f2d283a27425a25) without scalar twists, and suppose \(p\nmid\det M\). In characteristic p the corresponding map of affine models is finite étale of degree \(\det M\). Pullback on the [Artin–Schreier–Witt normal form](https://github.com/eliottcassidy2000/math/commit/fd2e1a3abd2152c7082325178f5d00192382fc9a) sends the Teichmüller monomial at exponent \(v\) to the one at \(Mv\). At every Witt length, dividing corestriction by the unit \(\det M\) gives
\[
 U_M([u^a t^b])=
 \begin{cases}
 [u^{a'}t^{b'}],& (a,b)=M(a',b'),\\
 0,& (a,b)\notin M\mathbb Z^2 .
 \end{cases}
\]
Primitive exponent labels remain primitive in either direction since \(M\) is invertible modulo p. Lex signs likewise do not change. The constant is fixed.

For the formula, extend constants by a finite field containing the roots of unity needed to split the prime-to-p character group of \(\mathbb Z^2/M\mathbb Z^2\). After this extension the finite torus cover has precisely that character group acting on the target model, by monomial scalings. The formula for additive transfer of the locally constant coefficients in Artin–Schreier–Witt cohomology is the sum over the sheets: the Witt sum commutes with \(F-1\), and the same map in degree zero on the constant sheaf is addition of sheet values. On a Teichmüller monomial of exponent \(v\), the sum over the characters is the degree times the same monomial if every character is trivial on \(v\), and zero otherwise. Indeed a nontrivial Teichmüller character value differs from 1 by a unit, so the ordinary geometric sum cancels in the Witt ring as well. Pull back the supporting exponent by \(M^{-1}\) and divide by the degree. The formula descends before taking cohomology: the surviving Witt monomial is defined over the original constants, and extension of the coefficient ring is faithful. Passing to infinite admissible sums is legitimate because the chart traces are continuous on coordinate support and the Witt normal form converges; equivalently the displayed coefficient-selection and \(M^{-1}\) preserve each finite-precision support test.

## Exact boundary on the t-axis

For the particular cover \(u\mapsto u,\ t\mapsto t^D\), \(D>1,\ p\nmid D\), write \(V_D\) for pullback and \(U_D\) for normalized corestriction. On axis indices \(b>0,\ p\nmid b\), denote the ray by \(e_b\). Then
\[
 V_D e_b=e_{Db},\quad U_De_b=\mathbf1_{D\mid b}e_{b/D},
 \qquad U_D V_E=V_{E/g}U_{D/g}\ \ (g=\gcd(D,E)).
\]
The last identity follows by testing divisibility of \(Eb\) by \(D\), and holds on all admissible coefficient families. Thus \(U_D V_D=1\), while \(V_D U_D\) is projection onto the degree-\(D\) sublattice.

Already quotient by the strict marked automorphisms. At \(p=2\), they leave the full odd-indexed axis with coefficients \(c_0(\mathbb Z_2)\) on compatible Witt towers, together with constants. The chosen \(U_D\) descends to this quotient: it acts only by selection and division of \(t\)-exponents, preserves the transverse sector \(a<0\), and there are no nontrivial Teichmüller scalings at \(p=2\). For any fixed odd \(D>1\), \(U_D^j x\to0\) p-adically on the axis. Indeed at each precision the finitely many nonzero indices have bounded \(D\)-divisibility. Thus \(1-U_D\) has an everywhere-defined inverse \(\sum_{j\ge0}U_D^j\), well-defined already at each finite Witt length by truncating after the last visible term. The axis vanishes by this **single algebraic difference**, with no closure needed. At odd \(p\), strict marked pullbacks already erase the axis; asking for normalized transfer as well still preserves constants and cannot retain any new character. Alternatively choose \(D>1\) prime to p with \(\gcd(D,p-1)=1\), ensuring \(U_D\) preserves the Teichmüller-trivial axis and the scaling-killed axis separately, and apply the same contraction there.

In particular, any linear readout invariant under all strict marked isomorphisms and this one normalized corestriction (choose \(D\) coprime to \(p(p-1)\)) must factor through the constant. This does **not** say the dyadic defect of pullbacks was zero; it specifies the extra operation that removes it. Nor does it identify this model or its transfers with the actual analytic Habiro chart.
