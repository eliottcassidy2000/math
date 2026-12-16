# The actual genus-four Beal carrier has non-CM elliptic factors

This distinguishes the **36-element monodromy group**, which also lives on the 3-torsion of the \(j=1728\) curve, from the Jacobian of the actual Galois carrier. Start from [Euler's genus-four normalization](https://github.com/eliottcassidy2000/math/blob/ed9d52daf2ad1d8d7137b82aed287cb1969ac4ac/research/beal-degree24-galois-closure-genus-four.md) and the [CM torsion-group comparison](https://github.com/eliottcassidy2000/math/blob/882d1e82719951cf66a8d3a6121834f3c7289912/research/beal-aliquot-support-cm-monodromy-and-frequency-overlap.md).

Let \(Y/\mathbb Q\) be the smooth projective model of
\[
 v^3=(1+u^3)/(1-u^3).
\]
It is the genus-four geometric normal carrier of the degree-24 shared quotient, and over the stated extension also the normal carrier used for the degree-12 cover. Its Jacobian is **\(\mathbb Q\)-isogenous to \(E^2\times (E^{(-3)})^2\)**, where
\[
 E: y^2=x^3+21x-26,\qquad j(E)=21^3/8.
\]
In particular over \(\overline{\mathbb Q}\) it is isogenous to the fourth power of a single **non-CM** curve. There is no elliptic quotient isogenous to the \(j=1728\) curve. The abstract torsion-action dictionary survives; the geometric-isogeny inference does not.

## Two rational genus-two reads

Use \(U=u^3\). Over \(\mathbb Q(\zeta_3)\) the map to the U-line has group \(C_3^2\). The two individual coordinate quotients are rational. The two diagonal quotients are obtained over \(\mathbb Q\) using \(w=uv\) or \(w=u/v\):
\[
\begin{array}{ll}
 w=uv: & U^2+(1+w^3)U-w^3=0,\\
 w=u/v: & U^2+(w^3-1)U+w^3=0.
\end{array}
\]
Their quadratic discriminants give \(z^2=w^6+6w^3+1\) and \(z^2=w^6-6w^3+1\); changing \(w\) to \(-w\) identifies the curves. Call the first one H. Pullback of the two genus-two spaces of differentials has zero intersection: membership in both would imply invariance under two distinct order-three groups, hence under all \(C_3^2\), and the full quotient is rational. Together they fill dimension four. Thus the pair of rational quotient maps gives \(\operatorname{Jac}(Y)\sim_{\mathbb Q}\operatorname{Jac}(H)^2\).

## Two elliptic reads of one genus-two curve, and the explicit three-isogeny

Use the two involutions \((w,z)\mapsto(w^{-1},\pm z/w^3)\). With \(x=w+w^{-1}\) and \(s=z(w\pm1)/w^2\), their quotients are
\[
 s^2=(x\pm2)(x^3-3x+6).
\]
Sending the simple root \(x=\mp2\) to infinity gives the elliptic curves
\[
 E_+: y^2=x^3-51x+142,\qquad E_-: y^2=x^3+21x-26.
\]
For example, on the plus quartic put \(u_1=1/(x+2)\) and \(v_1=s/(x+2)^2\); then \(v_1^2=4u_1^3+9u_1^2-6u_1+1\). Use \((4u_1,4v_1)\) and remove the quadratic term. On the minus quartic the analogous cubic has leading coefficient 8 and linear coefficient +6. The two quotient pulls separate into opposite eigenspaces for the reciprocal involution, so \(\operatorname{Jac}(H)\sim_{\mathbb Q}E_+\times E_-\).

The point \(P=(3,8)\) on \(E_-\) has order three: its tangent slope is 3 and doubling gives \((3,-8)\). Vélu's formula for the quotient by \(\{\mathcal O,P,-P\}\) gives coefficients \((-459,-3834)\), exactly the \(-3\) twist of \(E_+\). Thus \(E_+\sim_{\mathbb Q}E_-^{(-3)}\). The j-invariants are \(-51^3/2\) and \(21^3/8\); both are nonintegral rational numbers, hence not [CM j-invariants](https://ebooks.karbust.me/Mathematics/Joseph%20H.%20Silverman%20-%20Advanced%20Topics%20in%20the%20Arithmetic%20of%20Elliptic%20Curves%20%281994%29%20%5B978-1-4612-0851-8%5D.pdf#page=152). Non-CM is preserved under isogeny.

## Exact point-count contrast with the octal node correction

For every \(p>3\) both elliptic factors and this genus-four model have good reduction. Thus
\[
 \#Y(\mathbb F_p)=p+1-2(1+\chi_p(-3))a_p(E_-).
\]
For \(p\equiv2\bmod3\) the correction vanishes (also immediate from cubing being bijective). For \(p\equiv1\bmod3\) it is \(-4a_p(E_-)\). This is a **smooth genus-four trace**, not the mod-8 correction of the singular joint report curve. For example, direct homogeneous enumeration gives
\[
\begin{array}{c|rrrrrr}
p&5&7&11&13&19&31\\ \hline
a_p(E_-)&-3&-1&3&-4&2&5\\
\#Y(\mathbb F_p)&6&12&12&30&12&12
\end{array}
\]
Thus the same paper supports two very different finite-field reads: the octal split/nonsplit node register and a genuine elliptic trace with a cubic split gate. The numerator \(21^3\) is forced by the elliptic invariant of this quotient, not by the Chan–Pak gap 21 or by an aliquot count.
