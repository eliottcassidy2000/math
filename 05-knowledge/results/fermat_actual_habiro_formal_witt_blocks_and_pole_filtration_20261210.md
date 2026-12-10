# Canonical formal Witt blocks and their exact pole budgets

Let \(R\) be the actual Habiro scalar ring in characteristic \(p\), and let \(t=s^{-1}\) for a **new formal variable** \(s\). Put \(K=R^{\rm perf}\). At Witt length \(n\), the common relative scalar character group of \(R[t]\) and \(R((s))\), modulo constants from \(R\), is canonically, after fixing \(t\),
\[
 \bigoplus_{\substack{m\ge1\\p\nmid m}}W_n(K),\qquad
    (c_m)_m\longmapsto\left[\sum_m c_m[t]^m\right].
\]
For the polynomial presentation the displayed expression is taken after perfection of the **coefficient ring**. At stable length it becomes the \(p\)-completed direct sum of \(W(K)\)-blocks, with coefficients of finite support modulo each \(p^n\). This refines the [level-one exponent-orbit calculation](fermat_actual_habiro_scalar_formal_laurent_test_20261210.md): there is no need to choose a vector-space basis of the perfected coefficients.

Over \(K((s))\), a relative character with blocks \(c_m\) admits a representative of weighted pole bound \(M\) **if and only if**
\[
 m\,p^{n-1-v_p(c_m)}\ \le M
 \quad\text{for every nonzero block }c_m.
\]
Here \(v_p(c)\) is the largest \(j\) with \(c\in p^jW_n(K)\), and the pole bound of a Witt vector \(x=(x_0,\ldots,x_{n-1})\) is \(\max_i p^{n-1-i}\operatorname{pole}(x_i)\), ignoring regular and constant terms. Over a perfect residue field this is the usual Brylinski–Kato filtration for the Swan conductor (see [Achinger, ramification section](https://link.springer.com/article/10.1007/s00222-017-0733-5)); for a perfect coefficient ring we use the algebraic weighted pole filtration only.

## Canonical blocks by reduction and multiplication

Passing \(R[t]\to K[t]\) does not change the small étale site by [topological invariance](https://stacks.math.columbia.edu/tag/04DY); the base coefficient perfection is a universal homeomorphism. Use the [Artin–Schreier–Witt sequence](https://www.numdam.org/item/10.5802/aif.1069.pdf#page=12) on the resulting affine, so a Witt vector maps to its class modulo \(F-1\). The constant inclusion splits by \(t=0\). The displayed block map is additive because multiplying by a Teichmüller monomial is additive on coefficients. At length one it is the direct exponent calculation. At each length its reduction to length \(n-1\) is the same map. The kernel on the source is \(p^{n-1}\) times the length-one blocks because the coefficient ring is perfect. On the relative scalar character groups, the kernel is the injection of length-one classes along \(\mathbf Z/p\to\mathbf Z/p^n\), by the exact coefficient sequences and affine vanishing. The two kernel maps agree: multiplying a lift by \(p^{n-1}\) is the coefficient injection on its mod-\(p\) class. Thus induction proves the isomorphism. The polynomial-to-Laurent comparison is an isomorphism at length one by the exponent calculation, and at each higher length by the same short exact coefficient sequences. This argument avoids asserting that \(R((s))\to K((s))\) itself is a universal homeomorphism.

## The pole bound

Weighted pole bound \(M\) defines an additive subgroup of the Witt vectors. Indeed the universal addition and negation polynomials in coordinate \(i\) are homogeneous of weighted degree \(p^i\) when the input in coordinate \(j\) has weight \(p^j\), giving precisely the claimed pole inequalities without cancellation assumptions.

For a length-one monomial \(a t^m\), the class of \(V^j([a t^m])\) is exactly the class of \(p^j[a][t]^m\): the identity \(p^j z=V^j F^j z\) holds in characteristic \(p\), and Frobenius acts as the identity modulo \(F-1\) and commutes with \(V\). The single nonzero Witt coordinate of \(V^j([a t^m])\) has weighted pole \(m p^{n-1-j}\). Expand each \(c_m\) in its Teichmüller \(p\)-digits, possible over \(K\). This proves sufficiency of the displayed bound.

For necessity, start with a representative of bound \(M\). At its first nonzero coordinate \(j\), split its Laurent series into constant, strictly positive \(s\)-part, and finitely many pole monomials. Subtract the sum of the corresponding Teichmüller lifts inserted at coordinate \(j\). The difference starts in higher coordinates and still satisfies the bound, by additivity just proved. The constant contributes only a constant character. The strictly positive part contributes no character: \(F-1\) is invertible on the Witt ideal with all coordinates in \(sK[[s]]\) by the convergent additive Frobenius telescoping sum. Each remaining monomial has exponent \(k\) with \(k p^{n-1-j}\le M\). If \(k=mp^a\), apply inverse Frobenius to its coefficient and replace \(t^k\) by \(t^m\) modulo \(F-1\). Its class then contributes only to \(p^jW_n(K)\) in block \(m\), and it still obeys the bound. Iterate past all coordinates. For each fixed \(m\) the allowed coefficient ideals \(p^jW_n(K)\) are nested, so summing cannot violate the bound. Block uniqueness proved above now gives necessity.

For example, formal substitution \(t\mapsto t^{u p^a}\) with \(p\nmid u\) sends block \(m\) to block \(mu\) and applies \(F^{-a}\) to its Witt coefficient. This follows directly from the block formula and \(F-1\) relation. This is a formal-coordinate operation, not a description of any substitution on the analytic Habiro parameter.
