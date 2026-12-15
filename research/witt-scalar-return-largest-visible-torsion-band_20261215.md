# Resolve the scalar correction at the largest visible torsion band, not the return band

The [first cyclotomic-band theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b508e359a418d07015ee444a3ff6a273b86c2631/sources/witt-higher-order-scalar-return-cyclotomic-resolution.md) counts approximate correcting roots when the coefficient field sees all roots up to the order of the return, and no higher roots are close enough to compete. The same mechanism works if **additional true torsion is visible**. The correct first band is that of the largest correcting root actually contained in the upstairs field, not that of the return. The visible torsion can carry a nontrivial residue-field Galois action.

Let \(L/K\) be an unramified cyclic local extension of degree \(h\); let \(q\) be the residue size of \(K\), and use the common uniformizer valuation \(v(\pi)=1\), \(e=v(p)\). We seek \(x^{p^a}=1\) and \(N_{L/K}x=\lambda\) modulo \(\pi^k\), where \(\lambda\in K\) has order \(p^b\), \(1\le b\le a\). Put \(s\) equal to the largest \(j\le a\) such that \(\mu_{p^j}\subset L\). Assume either \(s=a\) or
\[
 e<(p-1)p^s .
\]
This condition allows many more ramification bands than the restriction \(e<(p-1)p^b\) when \(s>b\). Let \(p^B\) be the order of the image of the actual torsion norm \(\mu_{p^s}(L)\to K^\times\). If \(\sigma\) acts on this cyclic group by raising to \(\alpha\), compute \(B\) from the image of the exponent \(1+\alpha+\cdots+\alpha^{h-1}\) modulo \(p^s\).

Then:
- If \(b\le B\), there is an exact integral correction, so every precision passes.
- If \(b>B\), the last good precision is exactly
\[
 (a-b+1)e+\frac{e}{p-1}.
\]

## All digit counts

Set \(c_i=e/((p-1)p^{i-1})\), \(F(d)=d+\sum_{i=1}^a \varphi(p^i)\min(d,c_i)\), and let \(d\) be the least positive integer with \(F(d)\ge k\). It satisfies \(d\le k\) since \(F(k)\ge k\). Let \(j\) be the largest \(i\in\{0,\ldots,s\}\) such that \(\mu_{p^i}\subset 1+\pi^d\mathcal O_L\). Then the exact number of corrections modulo \(\pi^k\) is
\[
 \begin{cases}
 p^{s-j-\max(B-j,0)} q^{(h-1)(k-d)}, & b\le B\text{ or }d\le c_b,\\
 0,&\text{otherwise}.
 \end{cases}
\]

Indeed an approximate correcting root has residue one. If \(s<a\), every root of order greater than \(p^s\) has valuation of its difference from 1 strictly below one, hence cannot be closest. A closest root is therefore actually in \(\mu_{p^s}(L)\). If the closest distance has valuation \(D\) (or infinity), the cyclotomic factorization gives \(v(x^{p^a}-1)=F(D)\): equality at a competing distance cannot yield a better root than the closest one. Consequently the complete root set modulo \(\pi^k\) is \(\mu_{p^s}(L)\cdot U_d(L)/U_k(L)\), where \(U_d=1+\pi^d\mathcal O\). The torsion labels modulo \(U_d\) number \(p^{s-j}\). Their norm image modulo \(U_d(K)\) has order \(p^{\max(B-j,0)}\), since in both fields all \(p^i\)-torsion above level \(d\) is determined by \(c_i\ge d\). The target \(\lambda\) belongs to that quotient image exactly when \(b\le B\), or when the quotient forgets the whole target (\(d\le c_b\)); if \(b>B\), multiplying by a lower-order torsion norm cannot change the primitive \(p^b\) valuation. For each admissible label, the norm on principal units modulo \(\pi^k\) is onto and every fiber has size \(q^{(h-1)(k-d)}\) by residue trace on successive layers. This gives the count. Since \(c_b\) is integral (the base contains \(\lambda\)) and \(F(c_b)= (a-b+1)e+e/(p-1)\), it gives the boundary too.

## A field outside the first return band

Take \(K=\mathbf Q_2(\zeta_8)\), \(L/K\) unramified of degree four, rank \(2^a=16\), and return \(\lambda=i\). Here \(a=4,b=2,s=3,e=4\), so \(e\) is already outside the strict first band for an order-four return. The unramified extension has no primitive 16th roots, since \(\mathbf Q_2(\zeta_{16})/K\) is totally ramified. The torsion norm on \(\mu_8\) is fourth power, so \(B=1\), and the last good precision is **16**, with failure at **17**. At precision 16 the threshold is \(d=2\), the surviving torsion-label quotient has two labels, and both work; the count is \(2\cdot 2^{3(16-2)}=2^{43}\). This is a projective scalar correction count, not the number of possible frames.

Above the cut where roots absent from \(L\) can themselves be close to principal units (\(s<a\) and \(e\ge(p-1)p^s\)), this proof does not assert a formula. The all-field [deep-unit calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ca0173900723aa8314b67ab3e050b2b9bf9a791d/sources/witt-ramified-prime-order-scalar-return-exact-precision.md) still applies at sufficiently high precision, but is a different cutoff from the exact last admissible digit. Both are local tests on prescribed projective clocks, not a conclusion supplied by the fixed Witt completion.
