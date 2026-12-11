# The scalar loss of a quadratic seam network at arbitrary prime-power depth

This is the prime-power version of the [ternary network common-form criterion](https://github.com/eliottcassidy2000/math/commit/43ab5a5bcb0d9ea7b181fc920a736344d3c6da37). Let \(S=\mathbb Z/p^a,\ A=\mathbb Z/p^{2a}\), and let each chart have ring \(A\oplus V_i\), where \(V_i\) is an \(S\)-module and the product of two logarithmic generators is \(p^a B_i(u,v)\) for an \(S\)-bilinear symmetric form \(B_i\). This is associative as triple products vanish. Glue a finite diagram by identifying the specified linear seam generators. No freeness or injectivity is required for the resulting pushout \(W\) of the \(V_i\) over \(S\).

Define \(F=\bigoplus_i\operatorname{Sym}^2_S V_i\), let \(\Phi:F\to\operatorname{Sym}^2_S W\) be induced by the pushout, and write \(b:F\to S\) for the sum of the local scalar forms. Let \(b(\ker\Phi)=(p^j)\) in \(S\), with \(j=a\) for the zero ideal. Then
\[
\mathrm{char}(R_{\mathrm{glued}})=p^{a+j}.
\]
The same is the exponent of the additive group. The natural constant subring is exactly \(\mathbb Z/p^{a+j}\), and there is at most one additive Smith factor of order exceeding \(p^a\).

## Exactness

Start from the symmetric algebra on the \(A\)-module \(W\), where \(p^aW=0\). The quadratic chart relations are \(\Phi(f)=p^a b(f)\), \(f\in F\). In degrees 0 and 2 combined, their span is precisely the image of \(f\mapsto (-p^a b(f),\Phi(f))\). Multiplying a chart relation by any positive-degree monomial kills its scalar term, leaving a homogeneous term in degree at least 3. Thus higher relations cannot affect the degree 0 plus degree 2 block, even if that block has nontrivial torsion. Its intersection with the scalar copy of \(A\) is exactly \(p^a b(\ker\Phi)\), proving the characteristic formula. All positive-degree monomials are killed by \(p^a\). They and the single constant generate the group, which proves the statement about high Smith factors.

There is an equivalent linear test at every step: after fixing \(0\le k\le a\), a form \(B:\operatorname{Sym}^2_S W\to S\) with \(B\Phi=p^{a-k}b\) exists iff \(j\ge k\). The condition for such a functional on \(\operatorname{im}\Phi\) is exactly \(p^{a-k}b(\ker\Phi)=0\). Any functional from an \(S\)-submodule extends to the ambient finite module: map \(S\) to the subgroup of \(\mathbb Q/\mathbb Z\) killed by \(p^a\), extend using divisibility, and note that the ambient module is itself killed by \(p^a\). In particular it is the **scaled** right-hand side that extends over a nonfree integral pushout; just reducing a rational comparison would not test this.

## Every intermediate depth while all declared seams pass

Take three free rank-three charts A, B, C with bases \(x,y,u\), \(x',y',v\), \(c,s,t\). Use seams \(x=x'\), \(y=c\), \(y'=c\); thus \(W\) is free with basis \(x,y,u,v,s,t\) and all charts inject. Give every named basis vector unit norm. Let every cross term of the basis be zero except \(B_{\mathrm B}(x',y')=p^j\), where \(0\le j<a\). Every declared one-direction seam agrees on its entire form; any two of the three seams also admit a common form (choose it on the associated coordinate overlap, which is then at most one dimensional). With all three seams, the \(xy\) reading is imposed twice. All the other shared quadratic monomials agree, so \(b(\ker\Phi)=(p^j)\). The glued characteristic is exactly \(p^{a+j}\), not \(p^a\) or the full \(p^{2a}\) unless the chosen depth says so. Taking all cross terms zero gives \(j=a\).

This is a finite comparison theorem for the specified quadratic-log chart model. In particular it does not assert that the chart rings are realized by arithmetic shtukas.
