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
