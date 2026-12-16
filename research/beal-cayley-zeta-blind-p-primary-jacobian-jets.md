# The Cayley zeta function misses the full primary-exponent filtration

Take the rational Cayley report \(C_m\) from [the node-clock calculation](https://github.com/eliottcassidy2000/math/blob/ce87d7193e64fce23f0faa170ac08a7a1d19bb8c/research/beal-cayley-node-clock-aliquot-forty-and-general-monodromy.md), the reduced image of
\[
 a\longmapsto \left(-\left(\frac{a-1}{a+1}\right)^2,a^m\right)
       \quad\text{in }\mathbf P^1\times\mathbf P^1.
\]
Work over \(k=\mathbf F_Q,\ Q=p^f\) with \(p\) odd. Write \(m=p^e m_0\), \(p\nmid m_0\), and \(q=p^e\). This is the singular rational image, not the smooth genus-four cover.

**Theorem.** \(Z(C_m,T)=Z(C_{m_0},T)\) over every finite extension. Let \(U\) be the unipotent part of \(\operatorname{Pic}^0(C_m)\); over \(\mathbf F_Q\) it gives exactly the \(p\)-primary point group. For \(j\ge0\) put \(s_j=p^{\max(e-j,0)}\). Then
\[
 |U(k)[p^j]|=Q^{m_0(q-s_j)}.
\]
For \(1\le j<e\) the multiplicity of the cyclic factor of order \(p^j\) is \(f m_0(p-1)^2p^{e-j-1}\). The multiplicity of order \(p^e\), if \(e\ge1\), is \(f m_0(p-1)\). Thus the zeta-blind layer records all elementary divisors, not just a dimension. Its exponent is precisely \(p^e\) if \(e>0\).

## Local rings

The first coordinate identifies \(a\) only with \(a^{-1}\). These points give a genuine double report exactly at the reciprocal pairs of \(\mu_{2m_0}\setminus\{\pm1\}\). The map on the second coordinate given by \(q\)-power is bijective on geometric points, commutes with the field Frobenius and leaves the first coordinate unchanged. This gives equality of point counts at every extension. The normalization is rational: the degree-two extension induced by the first coordinate has nonidentity involution \(a\mapsto a^{-1}\), and the second coordinate is not invariant.

At a reciprocal pair, complete in the smooth first-coordinate parameter \(t\). Before the \(q\)-power, the two second-coordinate expansions differ with valuation one: one is the inverse of the other, and their common constant is \(\pm1\) while their derivatives are nonzero and opposite. After \(q\)-power they agree to exactly order \(q\). Over a splitting field the resulting ring is the subring of two normalized branches with identical reduction mod \(t^q\): the difference of their graph equations is \(t^q\) times a unit. At the two fixed reports use the Cayley parameter or its reciprocal, so the first coordinate reads \(t^2\) in a local chart. The separable second coordinate before \(q\)-power is a local parameter. Its \(q\)-power generates \(k[[t^q]]\), so the completed report ring there is exactly \(k[[t^2,t^q]]\). Its conductor is \(q-1\) and its missing monomials are the positive odd exponents below \(q\). Elsewhere the first coordinate is itself a local parameter on the lone branch.

## Finite groups

Use the normalization exact sequence for units and the rationality of the normalization; the connected Picard group is the product of the local unit quotients. See [Jordan–Ribet–Scholl on normalization and seminormalization](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/60031C6B9CE3CA2E79A834EB241978CF/S0010437X23007662a.pdf#page=8). Global constant units cancel. At a closed double report with residue field \(K=\mathbf F_{Q^\ell}\) and branch algebra \(B=K\times K\) or \(K_2\), the local principal-unit factor is
\[
 (1+tB[t]/t^q)/(1+tK[t]/t^q).
\]
The remaining constant factor \(B^\times/K^\times\) has prime-to-\(p\) cardinality \(Q^\ell-\varepsilon\), where \(\varepsilon\) is \(+1\) for split branches, \(-1\) for exchanged branches. Taking \(p^j\)-th powers replaces the truncated variable by \(t^{p^j}\), by perfectness, and leaves \(s_j-1\) coefficient slots upstairs and downstairs. In particular, if an image polynomial over \(B\) happens to belong to the smaller principal-unit group, its remaining coefficients lie in \(K\); hence the quotient image has \(Q^{\ell(s_j-1)}\) points even at a nonsplit contact. The ranks \(\ell\) sum to \(m_0-1\) over the double reports.

At either fixed cusp the ambient principal-unit factor is truncated at \(t^{q-1}\) and divided by the subgroup of even-power units. The image under \(p^j\) has \((s_j-1)/2\) surviving odd coefficient slots. Indeed before reaching the conductor the exponents are multiples of \(p^j\), and oddness is preserved by division by this odd number. The two cusps add \(s_j-1\) slots. Thus \(|p^jU(k)|=Q^{m_0(s_j-1)}\), yielding the displayed kernel count. Differences of successive logarithms give the cyclic-factor multiplicities. No logarithm, divided-power assumption, or splitting of the nonsplit branches over \(k\) is necessary.

## Reading the prime-to-p layer in the same chart

For \(N=2m_0\) and each \(d\mid N,\ d>2\), let \(\ell\) be the least positive return with \(Q^\ell\equiv\varepsilon\bmod d\), \(\varepsilon\in\{+1,-1\}\). The exact-order-\(d\) reciprocal sites comprise \(\varphi(d)/(2\ell)\) cycles of this type. Each contributes \(1-\varepsilon T^\ell\) to the zeta numerator over the normalization, by dividing the factors of the normalized branches by the factor of the glued site; each contributes \(Q^\ell-\varepsilon\) to the prime-to-\(p\) point-count factor. The unipotent layer is absent from this signed clock.

In characteristic five, \(C_4,C_{20},C_{100}\) share zeta numerator \((1-T^2)(1-T)\). Their prime-to-five point count over \(\mathbf F_5\) is \(96=(5^2-1)(5-1)\). The wild layers of their Jacobian point groups are respectively trivial, \((\mathbb Z/5)^{16}\), and \((\mathbb Z/5)^{64}\oplus(\mathbb Z/25)^{16}\). Thus the 20 and 100 reports can be distinguished by the orders of actual points even though their curve zeta functions agree over every extension. This is a degeneration-depth read in a concrete arithmetic family, not a global height bound or absolute-shtuka identification.

The wild local-ring comparison and the signed clock were extracted in the seminar's AI-assisted source analysis; the power-map calculation extends the first thickness read to every depth.
