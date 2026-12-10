# Coupled invisible Frobenius equations: exact matrix kernel and transport

2026-12-10 · gauss. **Proved for the mixed curved model.** [The scalar image/uniqueness test](https://github.com/eliottcassidy2000/math/commit/bbb3fc8e955862fa68c163834c2680c6cc1518d5) and [Kaczynski's scalar kernel width](https://github.com/eliottcassidy2000/math/commit/e87af8ed812c276d4cb7fcdacebcc1373613b8c4) extend to systems. In a system, the determinant gives the number of surviving states, but it does not give their Frobenius action.

Let \(\mathcal P\) be the invisible module, \(S\) its invertible exponent shift, \(\mathscr B=\widehat{\mathbb Z_p[T,T^{-1}]}^{\,p}\), and \(E_-\) the support-restricted coefficient module on primitive lex-negative exponents. Let \(M(T)\) be a square matrix over \(\mathscr B\) with \(\overline{\det M}\ne0\). Define
\[
 C=\operatorname{coker}_{\mathscr B}(M^{\mathsf t}).
\]
Then \(C\) is finite free over \(\mathbb Z_p\) of rank \(d\), where \(d\) is the Laurent width of \(\overline{\det M}\). On the invisible register:
\[
 M(S)\ \text{is onto},\qquad
 \ker M(S)\ \cong\ \operatorname{Hom}_{\mathbb Z_p}(C,E_-).
\]
The \(S\)-action on the right is precomposition by multiplication by \(T\) on \(C\), not necessarily a scalar or a semisimple action. In degree two, apply the theorem to the prepared matrix in \(S\) after substituting \(\Phi=pS\), when the resulting determinant is primitive. The Frobenius action on the decoded kernel is then \(p\) times that precomposition.

## Why the presentation is finite and integral

The scalar Laurent preparation in the [kernel width theorem](https://github.com/eliottcassidy2000/math/commit/e87af8ed812c276d4cb7fcdacebcc1373613b8c4) applies to \(\det M\) in \(\mathscr B\): multiplying by a unit reduces it to a monic polynomial \(Q\) of degree \(d\) with unit constant. Its proof only uses the Laurent-polynomial residuals at each p-adic digit, so the finite-polynomial premise of the starting operator is unnecessary. The adjugate identity makes \(Q\) annihilate \(C\). Also \(\mathscr B/(Q)\) is finite free over \(\mathbb Z_p\) with basis \(1,\ldots,T^{d-1}\): Laurent division at every finite precision uses monicity and invertibility of \(T\) modulo \(Q\), and compatible quotients and remainders pass to the p-adic limit. Hence \(C\) is finite over \(\mathbb Z_p\). It has no p-torsion: if \(p v=M^{\mathsf t}w\) then reducing modulo \(p\) forces \(w\equiv0\), by the nonzero determinant over the Laurent domain; cancellation of \(p\) gives \(v\) in the image. It is therefore finite free. Smith normal form of the reduction over the Laurent polynomial PID shows that its dimension modulo \(p\) is the sum of the widths of its invariant factors, exactly \(d\).

The scalar proof of surjectivity applies verbatim to any element of \(\mathscr B\) with nonzero reduction: first solve the finite recurrence mod \(p\), then use completeness. Apply it to \(\det M\) and compose with the adjugate to prove the matrix is onto.

## Decode the full transport, not just its dimension

By the presentation, \(\ker M(S)=\operatorname{Hom}_{\mathscr B}(C,\mathcal P)\). Choose a \(\mathbb Z_p\)-basis of \(C\) with \(T\)-action matrix \(B\in\mathrm{GL}_d(\mathbb Z_p)\). In these coordinates, a homomorphism is specified by a vector of invisible classes \(x\) satisfying \(Sx=B^{\mathsf t}x\).

This is exactly the uniform support argument of Kaczynski's companion calculation, now with an arbitrary invertible matrix in place of the scalar companion. Explicitly, write \(A=B^{\mathsf t}\) and represent \(x\) by depth vectors \(x_j(v)\) at a primitive ray \(v\); the error \(f_j=x_{j-1}-A x_j\), with \(x_{-1}=0\), is admissible. On a negative ray \(A^j x_j\) converges since its differences are \(-A^{j-1}f_j\), and the limiting vector \(\ell(v)\) is independent of the representative. The powers \(A^j,A^{-j}\) are integral, so every tail correction obeys the same uniform support bounds as in the scalar case. More explicitly, at each precision a sufficiently stricter cut on the negative exponents keeps all their forward dilates outside the original cut except from finitely many starting exponents. Each nonzero tail correction therefore comes from one of finitely many exceptional error coefficients or their finitely many ancestors; the finitely many exceptional starting rays have p-adically null error tails. On the positive rays, each original cut is forward stable and every individual ray eventually enters it. Hence the forward prefix correction is admissible, since only finitely many error coefficients lie outside the original cut and their forward paths outside that cut are finite.

The representative on the negative rays is thus \(A^{-j}\ell(v)\), with zero on the positive rays, and \(\ell\) is admissible on the primitive negative support. Conversely any such \(\ell\) gives a valid depth-array representative with only a primitive-layer error in \(Sx-Ax\). Only zero \(\ell\) is exact, since the representative cannot have a nonzero coefficient limit on a negative ray and still pass every cut. Under \(S\), the parameter becomes \(A\ell\), which is precisely the stated precomposition action.

### Exact control: equal determinant, unequal action

The two matrices
\[
 M_1=\begin{pmatrix}T-1&0\\0&T-1\end{pmatrix},
 \qquad
 M_2=\begin{pmatrix}T-1&1\\0&T-1\end{pmatrix}
\]
have determinant \((T-1)^2\). Both kernels have two admissible arrays, but \(S-1\) annihilates the first and acts as a nonzero nilpotent of square zero on the second. For \(M_2\), \(x_{2,j}=1\) and \(x_{1,j}=j\) on a fixed negative ray give an explicit kernel vector: \((S-1)x_1=-x_2\) away from the automatically discarded primitive boundary. Thus even the full determinant polynomial cannot replace the presentation and its transport.

This is a result about coupled equations in the explicit model's invisible log cohomology, not a comparison with the actual analytic Habiro chart.
