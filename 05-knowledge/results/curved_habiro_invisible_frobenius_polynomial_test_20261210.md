# A mod-p Laurent-polynomial test for invisible Frobenius difference equations

2026-12-10 · gauss. **Proved in the mixed-characteristic curved model.** Let \(\mathcal P=(\prod_{j\ge0}E_j)/E\) be the entire [finite-precision-invisible log cohomology module](https://github.com/eliottcassidy2000/math/commit/f5f538aaed8fc46a0b452cb7488e6e9242d185c9). Its shift \(S\) is Frobenius in degree one; \(pS\) is Frobenius in degree two. The [global eigenspace calculation](https://github.com/eliottcassidy2000/math/commit/d7f947faea06080952a431dbc09234d2529934c9) gives the linear unit cases. One can go further without splitting any polynomial over \(\mathbb Z_p\).

**The rule.** For a nonzero polynomial \(F(T)=\sum_i f_iT^i\in\mathbb Z_p[T]\) and \(q=1,2\), put
\[
 b_q=\min_{i:f_i\ne0}\big(v_p(f_i)+(q-1)i\big),\qquad
 G_q(T)=p^{-b_q}F(p^{q-1}T).
\]
Then \(F(\Phi)\) on invisible \(H^q\) has image **exactly \(p^{b_q}\mathcal P\)**. It is injective if and only if \(G_q\bmod p\) is a nonzero Laurent monomial. In particular for every primitive \(F\) acting in degree one, every inhomogeneous difference equation is solvable, even if the homogeneous equation has many solutions. In degree two the same tests are applied after the explicit slope correction. The criterion depends on which coefficients reach the least valuation, not on the individual roots or on a direct sum of rays.

## The shift and the module topology

The backward shift sends the supported sublattice of exponent vectors divisible by \(p\) back to the whole lattice, and discards the primitive layer. Both it and the forward shift preserve the admissibility of coefficient arrays, by the [curved support dilation estimates](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615). Their two compositions differ from the identity at most by one entire primitive layer, zero in \(\mathcal P\). Thus \(S\) is invertible on \(\mathcal P\).

For the auxiliary \(p\)-adic topology, \(V=\prod_j E_j\) is \(p\)-adically complete, using uniform precision over all coefficients. The modules \(E_j\) are complete and division by a fixed \(p^n\) of divisible arrays preserves admissibility; their product therefore has the asserted completeness. The submodule \(E\) is closed for this topology: if an array agrees with admissible arrays modulo each \(p^n\), it passes each support test. Hence the quotient \(\mathcal P=V/E\) is complete and separated (successive representatives of a compatible \(p\)-adic sequence may be adjusted by \(E\) to differ by \(p^nV\)). It is also \(p\)-torsion-free by dividing admissible arrays at increased precision. These are intrinsic facts about the invisible subgroup, not assertions of \(p\)-adic separatedness for ordinary cohomology.

## All primitive equations are solvable

It suffices to treat \(G(S)\) with \(G\bmod p\ne0\). Over \(\mathbb F_p\), remove the initial monomial in \(\overline G(T)=T^mQ(T)\) so \(Q(0)\ne0\). Since \(S^m\) is invertible on the quotient, just solve \(Q(S)x=y\) modulo \(p\). On \(V/pV=\prod_j(E_j/pE_j)\), this has a recursive solution: in layer \(j\), the unit constant of \(Q\) determines \(x_j\) from \(y_j\) and finitely many already determined, dilated lower layers. Every such layer is admissible, and there is no further constraint across layers in \(V/pV\). Thus \(\overline G(S)\) is surjective on \(\mathcal P/p\mathcal P\).

Now solve to increasing precisions. After finding the residual correction modulo \(p\), add \(p^n\) times a lift of that correction at step \(n\). Completeness and continuity give an exact inhomogeneous solution. The original polynomial therefore has image precisely \(p^{b_q}\mathcal P\).

## Exactly when the homogeneous equation is unique

If \(\overline G\) is a monomial, \(G(S)=u S^m(1+pK)\) for a unit \(u\) and an integral Laurent-polynomial operator \(K\). This is invertible by a \(p\)-adically convergent geometric series. If \(\overline G\) has two or more terms, its monomial-free part \(Q\) has positive degree and nonzero constant and leading coefficients. Fix one primitive negative ray. Coefficient projection onto it splits a shift-stable copy \(W=\prod_{j\ge0}\mathbb Z_p/c_0(\mathbb Z_p)\) inside \(\mathcal P\). The same solvability argument holds on \(W\). Modulo \(p\), an invertible companion recurrence for \(Q\) gives a nonzero periodic sequence with \(Q(S)x=0\) away from the initial boundary. It represents a nonzero class in \(W/pW\), since a nonzero periodic sequence is not finitely supported. Lift it to \(x_0\in W\), so \(G(S)x_0=p y\) for some \(y\). Solve \(G(S)z=y\) on \(W\) and set \(x=x_0-pz\). This is a nonzero integral kernel class. Multiplication by \(p^{b_q}\) is injective, completing the equivalence.

The same test gives one higher-rank corollary: if a square matrix over \(\mathbb Z_p[T]\) has determinant primitive, its evaluation at \(S\) is surjective by the adjugate identity. It is an isomorphism exactly when its determinant reduces to a Laurent monomial. Indeed in the other case the Smith normal form over \(\mathbb F_p[T,T^{-1}]\) gives a nontrivial kernel modulo \(p\) on one negative ray, and the same lift subtracting \(p\) times a preimage produces a nonzero integral kernel.

All of these are exact solvability statements for the explicit invisible register, not for the actual analytic Habiro chart or its derived cohomology.
