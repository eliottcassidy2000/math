# Lower-degree fixed forms for the sharp Roth root-gate saving

The [degree-\(3r\) norm construction](https://github.com/eliottcassidy2000/math/blob/0209ef5c826e29fb50905f67eea045f155f1d99d/research/roth_root_gate_fixed_rational_form_prime_lane_sharp_saving.md) fixes one rational form and denominator \(t\) on the lane \(p\equiv3\pmod4\). There are two different improvements:

1. For any \(r\ge2\) prescribed nonzero distinct rational squares and **any quadratic lane** \((\Delta/p)=-1\) for a fixed nonsquare \(\Delta\), degree **\(3r-2\)** suffices with neither axis a root. The lane, form, and denominator are fixed before \(p\).
2. If the good prime set may instead be a positive-density Frobenius set discovered from the form, degree **\(2r\)** suffices for any distinct nonzero rational roots (not necessarily squares). Its root-free complement has density at least \(1/r\). No assertion is made that the full prime set must contain a predetermined congruence lane.

Both attain the sharp \(r-2\) saving in total rational reporting degree, not admission to the released polynomial terminal space.

## Rotate one interpolation value instead of adding a degree-r square

Write \(G=\prod_i(t-a_i)\), \(a_i=s_i^2\), and let \(D\in\mathbb Q[t]\) be the degree-\(<r\) interpolant of \(D(a_i)=1/(s_i^3G'(a_i))\). Let \(L_1\) be the Lagrange polynomial which is one at \(a_1\) and zero at the other named sites. In \(K=\mathbb Q(\sqrt\Delta)\) choose a norm-one element \(\lambda\notin\{1,-1\}\), and put
\[
P_\lambda=D+(\lambda-1)D(a_1)L_1,\qquad
h_\lambda=-P_\lambda P_{\lambda^{-1}},\qquad f=G h_\lambda .
\]
The factor \(h_\lambda\) is rational and has degree at most \(2r-2\), since both interpolants keep degree \(<r\). At the named roots the rotation only changes the phase, not the norm, so \(h_\lambda(a_i)=-1/(a_i^3 G'(a_i)^2)\).

The two conjugate factors do not share a root: their difference is a nonzero multiple of \(L_1\), whose only roots are the other named sites where \(D\ne0\). Each member of the pencil \(D+zL_1\) is squarefree outside finitely many \(z\), because a repeated root (not a zero of \(L_1\)) must be a critical point of the nonconstant rational map \(D/L_1\); there are finitely many critical values. At most one parameter cancels the leading coefficient. The infinitely many rational norm-one choices \(\lambda=(1+u\sqrt\Delta)/(1-u\sqrt\Delta)\), \(u\in\mathbb Q\), therefore allow both factors to be squarefree and of degree \(r-1\). Their product is nonzero at zero, since if one conjugate vanished at that rational point then both would vanish there. So the homogeneous form has exactly degree \(3r-2\) and neither axis is a root.

At an inert good prime, if the norm vanishes at an \(\mathbb F_p\) point the interpolant must vanish there over \(\mathbb F_{p^2}\); its conjugate then also vanishes. The rational resultant excludes this at all but finitely many primes. The unit roots are therefore precisely the prescribed \(a_i\). Their weights satisfy \(w(a)=a f'(a)=-1/(a^2G'(a))\). For \(N=p-1\) and \(W=(t^N-1)/G\), the gate is \(W/t\). Its canonical torus polynomial has degree \(N-1\) (the nonzero constant of \(W\) becomes the coefficient of \(t^{N-1}\)); the rational total degree is \(N-r+1\). This is sharp by the \(N-r\) nonroot zeros and the nonconstant denominator cost, as in the [finite rank-frontier result](https://github.com/eliottcassidy2000/math/blob/594e049c88b15b84098c364343e164008457685b/research/nemenyi_roth_arbitrary_root_gate_rank_frontier_sharp_total_saving_20261215.md).

For roots \(1,4,9\) and \(\Delta=-1\), take \(\lambda=i\). Clearing the denominator 8640 gives the explicit degree-seven form
\[
f_{\rm int}=(t-1)(t-4)(t-9)\bigl[(5t^2-49t+44)^2+(15t^2-195t+540)^2\bigr].
\]
Its complement reduces modulo 7 to ascending coefficients \(5,2,2,2,5\); the Euclidean remainders against its derivative have ascending lists \((6,0,4),(0,2),(6)\). The prescribed roots are distinct and are not zeros of the complementary norm at 7, so this also certifies squarefreeness over \(\mathbb Q\). Scaling and changing the overall sign changes only the scalar multiplying \(W/t\). This example improves degree nine to seven on the same lane.

There are prescribed sets for which degree \(r-1\) is unavoidable **within the imaginary-quadratic interpolant norm recipe**. The magnitude of the contribution to the leading coefficient from site \(i\) is \(1/(|s_i|^3 |G'(a_i)|^2)\), regardless of its phase. Fix \(a_1=1\) and make the others \(R^2 b_i\), with fixed distinct positive rational squares \(b_i\) and large rational \(R\). Then every other contribution is \(O(R^{-3})\) relative to the first. The first cannot be canceled by any choice of phases. This does not preclude other kinds of complementary factors.

## Lower degree with an unspecified Chebotarev set

For arbitrary distinct rational nonzero \(a_i\), let \(J\) be the degree-\(<r\) interpolant of \(J(a_i)=-1/(a_i^3G'(a_i)^2)\). The pencil \(J+cG\) is irreducible in \(\mathbb Q(c)[t]\): it is linear in \(c\) and its two coefficients in \(\mathbb Q[t]\) are coprime. By [Hilbert irreducibility](https://doi.org/10.1017/bsl.2023.37), choose one nonzero rational \(c\) for which \(H=J+cG\) remains irreducible of degree \(r\). Then \(H\) is separable, has no shared root with \(G\), and does not vanish at zero; \(f=GH\) has the required degree \(2r\).

The Galois action of the splitting field of \(H\) on its \(r\) roots is transitive. For uniform group element let \(F\) be its number of fixed roots. Burnside gives \(E F=1\) and \(E F(F-1)\ge1\) (there is at least one orbit on ordered distinct roots). Since \(F(F-1)\le r(F-1)\) when \(F\ge1\), and \(E[(F-1)1_{F\ge1}]=\Pr(F=0)\), the derangement fraction is at least \(1/r\). By [Chebotarev](https://www.numdam.org/item/PMIHES_1981__54__123_0/), outside bad reductions exactly those Frobenius classes give no complementary rational root. On their prime set the same \(W/t\) calculation holds. This route lowers the degree further but does not replace the quadratic congruence-lane guarantee.

### The degree-seven example works on exactly 5/8 of primes

For this explicit \(U+iV\), its quadratic discriminant is \(54(-76+105i)\); its norm is \(54^2\cdot16801\). Since \(129^2<16801<130^2\), the discriminant and its conjugate give independent square classes in \(\mathbb Q(i)\): their product is a positive rational nonsquare, still nonsquare in \(\mathbb Q(i)\); if either class were trivial its conjugate would be trivial too. The field obtained by adjoining the two square roots over \(\mathbb Q(i)\) is biquadratic and is Galois of degree eight over \(\mathbb Q\). At primes split in \(\mathbb Q(i)\), precisely the one Frobenius element changing the signs of both square roots leaves neither quadratic with a rational root. The element is invariant under conjugation over \(\mathbb Q\), which at most interchanges the two sign coordinates. It has density \(1/8\) of all primes by Chebotarev. At inert primes, the resultant argument gives no complementary rational roots, contributing another \(1/2\). Thus the prime set with exactly the prescribed unit roots has density \(5/8\), outside the finite bad set; this does not say how the source selector distributes primes.
