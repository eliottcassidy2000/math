# A single linear curvature direction of full division index over the curved Habiro field

In the explicit curved support model, the one-parameter **linear** slice
\[
(\xi,\eta)=(S,U S),\qquad U=u^p,
\]
has division index \(p^2\) over the coefficient field of **every** minimal component of the Frobenius image. In contrast, the diagonal slice \((S,S)\) has index \(p\) on these same components. Thus the least generic splitting degree depends on the direction of a line, not merely on its dimension. The trick on the first line is to combine two order-\(p\) operators into a single element of valuation \(-1/p^2\).

This complements the [Artin–Schreier rank calculation on the rational Laurent core](https://github.com/eliottcassidy2000/math/commit/637caec2871e15608238e24e333c4594f6d47ebc): the slope here uses the marked Laurent coefficient itself, and the division test works over the enlarged coefficient field of the curved model. It does not claim an analytic comparison.

## Setup

Let \(K\) be the field at a minimal prime of \(A=R_f^p\). The [p-center calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_habiro_curved_log_p_center_azumaya_index_20261210.md) supplies \(U,T\in K^\times\) such that \(L=K(u,t)\), \(u^p=U,\ t^p=T\), is a field of degree \(p^2\) over \(K\). It also supplies an Azumaya algebra on the center, whose generic fiber on any slice contains \(L(S)\) and has basis \(X^iY^j\), \(0\le i,j<p\), over it. The relations are
\[
X^p-X=\xi,\quad Y^p-Y=\eta,\quad [X,Y]=0,\quad
[X,u]=u,\quad[Y,t]=t,\quad[X,t]=[Y,u]=0.
\]
In this proof all parameters and all of \(K\) are central.

## Laurent slopes give a single generator of ramification degree \(p^2\)

In fact the full-index assertion holds on the line \((S,h^p U^m S)\) for any \(h\in K^\times\) and any integer \(m\) prime to \(p\). Put \(c=h u^m\), \(g=c^p\) and \(E=Y-cX\). The commutation relation gives
\[
(cX)^p=c^p\prod_{j\in\mathbf F_p}(X+jm)=g(X^p-X).
\]
Since \(Y\) commutes with \(cX\), this implies
\[
E^p=Y^p-(cX)^p=Y,\qquad
E^{p^2}=E^p+gS.
\]
Moreover \(X=c^{-1}(E^p-E)\). For \(r\in L\), \([E,r]\) is the derivation \(\delta_t(r)-c\,\delta_u(r)\). Consequently the algebra over the completion \(F=K((z))\), \(S=z^{-1}\), is generated over \(L((z))\) by \(E\), with left basis \(1,E,\ldots,E^{p^2-1}\) by the degree relation and the existing dimension. The derivation is applied coefficientwise and fixes \(z\).

Give a nonzero expansion the minimum of \(v_z(b_j)-j/p^2\) for its nonzero summands \(b_jE^j\). The minimum is unique, by distinct fractional residues. Commuting \(E\) past a coefficient adds an error of strictly higher value, and reducing \(E^{p^2}\) has the unique lowest term \(g z^{-1}\). Thus two lowest terms multiply to a nonzero lowest term; all other products have strictly larger value. This proves multiplicativity. The finite-dimensional algebra is a domain, hence division. The fiber over \(K(S)\) was already division, since a nontrivial matrix factor could not disappear upon extension. Its degree, and hence index, is \(p^2\). Adjoining the two Artin–Schreier roots gives a splitting field of that degree (the index forces the degree to be at least that large).

The same argument works for slopes \(g=h^p\) with \(h\in K\setminus\mathbf F_p\), even though \(c=h\) then commutes with both operators. Indeed \(B=h-h^p\ne0\), \(E^p-E=B X\), and
\[
E^{p^2}=(1+B^{p-1})E^p-B^{p-1}E+B^p S .
\]
Again \(E\) generates both \(X,Y\) over \(L(S)\) and the unique bottom term after completion is the \(z^{-1}\) term. This includes a second family of full-index linear slices.

## Slopes in the prime field are different

For \(g=\lambda\in\mathbf F_p\), \(E=Y-\lambda X\) instead satisfies \(E^p-E=0\). Its \(p\) residue idempotents are permuted transitively by \(t\). The algebra is a \(p\)-by-\(p\) matrix algebra over the zero-residue corner. That corner contains \(X\) and \(v=u t^\lambda\), using an integer representative of \(\lambda\); both commute with \(E\), and \([X,v]=v\). The corner has dimension \(p^2\), so it is exactly the symbol \([S,U T^\lambda)\): the natural unital map from this central simple degree-\(p\) symbol into the corner is injective, hence onto by dimension. The unit \(UT^\lambda\) is not a \(p\)th power in \(K\) by \(p\)-independence, or just by the \(U\)-log derivation on \(K\). The same coefficient-field valuation with \(X\) of value \(-1/p\) proves the corner is division over \(K((z))\), hence over \(K(S)\). The index is therefore exactly \(p\), including the diagonal \(\lambda=1\).

No claim is made about all other slopes in \(K\), dimensions or strata in the actual analytic chart, or continuous maps from the curved topology to the valued fields. These are field extensions used to test an algebraic Brauer index.

## Complete slope test: the low-index locus is exactly the p-closed foliations

The examples above extend to **every** \(g\in K\). Set \(c=g^{1/p}\in L\); indeed \(L^p=K\) by localizing the Frobenius isomorphism from the model onto its image. On \(L\) put \(\partial=\delta_t-c\delta_u\). Then
\[
\operatorname{ind}(S,gS)=
\begin{cases}
p,&\partial^p=\partial,\\
p^2,&\partial^p\ne\partial.
\end{cases}
\]
Equivalently, the low-index slopes are exactly
\[
g=\left(\frac{\delta_t a}{\delta_u a}\right)^p,\qquad a\in L,\quad \delta_u a\ne0.
\]
For example \(a=u+t\) gives \(g=T/U\), so nonconstant marked slopes occur at **both** index values: \(T/U\) costs \(p\), while \(U\) costs \(p^2\). The two Artin–Schreier classes on the \(T/U\) line are independent over \(\mathbf F_p\) (every nontrivial combination has a simple pole at infinity). That independence does not force the full index for correlated slots.

**Power calculation.** If \(W=aX+bY\) with \(a,b\in L\), subtracting \(a^pX^p+b^pY^p\) from \(W^p\) leaves PBW total degree at most \(p-1\), since the graded algebra is commutative. This difference has the same coefficients at every central specialization: reduction of the remaining degree-\(<p\) terms uses no central power relations. At zero curvature, \(X,Y\) act on \(L\) as the log derivations, and the difference is a derivation; the \(p\)th power of a derivation in characteristic \(p\) is a derivation. The truncated PBW operators at zero curvature act faithfully: on \(u^it^j\) their eigenvalue-polynomial evaluation on the full \(\mathbf F_p^2\) grid determines their coefficient expansion, even with coefficients in \(L\). Hence the difference is an \(L\)-linear combination of \(X,Y\), with no constant. In particular 
\[
W^p=a^p\xi+b^p\eta+a_1X+b_1Y
\]
with \(a_1\delta_u+b_1\delta_t=(a\delta_u+b\delta_t)^p\); the two logarithmic derivations form a basis over \(L\).

Take \(E=Y-cX\). Since \(\partial^p(t)=t\), the \(Y\)-coefficient in \(E^p\) is one. Also the scalar part \(\eta-c^p\xi\) vanishes. Thus \(E^p-E=B X\) with \(B=(\partial^p(u)/u)+c\).

* **\(B\ne0\).** \(E\) generates \(X,Y\) over the coefficient field. Applying the power calculation to \(BX\) yields \((BX)^p=B^p S+C X\) with \(C\in L\). Therefore
  \[
  E^{p^2}=E^p+B^p S+C B^{-1}(E^p-E).
  \]
  The \(p^2\)-basis and the one-variable valuation proof above apply, since \(B^p S\) is again the unique term of value \(-1\) on the right. This gives index \(p^2\).

* **\(B=0\).** Put \(M=\ker\partial\subset L\). The operator \(\partial\) is diagonalizable with eigenvalues in \(\mathbf F_p\), and multiplication by \(t\) cycles them, so \(L=\bigoplus_{j=0}^{p-1}t^jM\) and \([M:K]=p\). Choose \(a\in M\setminus K\). If \(\delta_u a=0\), then \(\delta_t a=0\) too, impossible by the Laurent residue basis, so \(f=(\delta_u a)^{-1}\) exists. In the operator algebra set \(H=fX\), so \([H,a]=1\). Now \([E,H]\) is a coefficient times \(X\), since \([E,X]=\delta_u(c)X\); its commutator with \(a\) vanishes by Jacobi and \([E,a]=0\). Hence \([E,H]=0\). By the power calculation \(H^p=f^p S+C X\); commuting this with \(a\) forces \(C=0\). The \(p\) idempotents of \(E\) are transitive under \(t\) as before. The zero-residue corner therefore has dimension \(p^2\) and is generated by \(M\) and \(H\), with \(H^p=f^pS\). To see this presentation is faithful, \(M\) acts nontrivially in the nonzero corner; the \(p\) powers \(H^i\) are independent over \(M\) there by repeatedly commuting a proposed relation with \(a\) and using \([H,a]=1\). Over \(K((z))\) the left coefficient field is \(M((z))\). Give \(H\) value \(-1/p\); the same leading-term proof shows that the corner is division.

Finally, if \(a\in L\) has \(\delta_u a\ne0\) and \(c=\delta_t a/\delta_u a\), then \(\partial\) kills \(K(a)\) and sends \(t\) to \(t\). One has \(K(a,t)=L\), since \(\delta_u a\ne0\) excludes \(a\in K(t)\), and \([L:K(t)]=p\). Thus \(\partial^p=\partial\) on the basis \(1,t,\ldots,t^{p-1}\) over \(K(a)\). Conversely the zero-index-defect case \(B=0\) gave such an \(a\in M\). This proves the slope characterization purely over the model's coefficient field.
