# The discriminant −23 cubic: exact progression variance beyond the Type I cutoff

December 10, 2026. The [smooth Type I estimate](grh_s3_cubic_theta_type_i_exact_cancellation_20261210.md) handles each nonramified unit packet past the lattice scale, uniformly to moduli \(X^{2/3-\epsilon}\). The same matched lattice geometry gives a stronger **typical-residue** result, up to moduli \(X^{1-\epsilon}\), and fixes the nonzero variance rather than merely bounding it.

Let \(a(n)\) be the weight-one dihedral coefficients of \(L(s)=\zeta_{\mathbb Q[x]/(x^3-x-1)}(s)/\zeta(s)\), \(w\in C_c^\infty(0,\infty)\), and
\[
 S_c(X;q)=\sum_{n\equiv c\bmod q}a(n)w(n/X).
\]
For \(0<\epsilon<1/4\) and primes \(X^{1/2+\epsilon}\le q\le X^{1-\epsilon}\), uniformly in \(q\),
\[
 \boxed{\quad \sum_{c\in\mathbb F_q^\times}|S_c(X;q)|^2
   =(\kappa+o_{w,\epsilon}(1))X\int_0^\infty |w(u)|^2du,\quad}
\]
where \(\kappa>0\) is the residue at 1 of \(\sum |a(n)|^2n^{-s}\). Thus the RMS on residues is on the square-root packet-size scale, well past the range controlled uniformly by the pointwise estimate. The result is **not** variance for primes, and by itself gives no bound on the identity packet alone.

## Exact dual shells

For either form \(Q_i(x)=x^\top A_i x\) in the linked note, \(\det A_i=23/4\), and \(\widetilde Q_i(\xi)=\xi^\top\operatorname{adj}(A_i)\xi=Q_i(J\xi)\) with a unimodular quarter-turn \(J\). Let \(\phi(y)=w(|y|^2)\) on \(\mathbb R^2\), and write its radial Fourier transform in the convention \(e^{-2\pi i y\cdot v}\) as \(\widehat\phi(v)=W(|v|^2)\). Poisson on the norm-slice condition gives the exact formula
\[
 S_c(X;q)=E(X)+\frac{2X\,\chi_q(-23)}{\sqrt{23}\,q^2}
     \sum_{n\ge1}a(n)\,W(n/Y)\,{\rm Kl}(-c,-n/23;q),
 \qquad Y=\frac{23q^2}{4X}.
\]
Here \(E(X)\), the term with zero additive norm frequency, is \(O_{w,A}(X^{-A})\) for any \(A\) (ordinary Poisson on the two full lattices); it is independent of \(c\). To check the signs and normalization, completing the square in the binary quadratic sum gives \(q\chi_q(-23)e_q(-\widetilde Q_i(\xi)/(23s))\) at unit frequency \(s\); the Euclidean transform is \(2X/\sqrt{23}\) times \(W(4X\widetilde Q_i(\xi)/(23q^2))\). Group each dual norm shell using the exact lattice rotation. The **difference** of the two shell multiplicities divided by two is the same \(a(n)\), not a pair of unsigned coefficients. The zero norm shell cancels.

Truncate the signed sequence \(u_n=a(n)W(n/Y)\) to \(n\le YX^{\epsilon/2}<q\). Rapid decay and \(|a(n)|\le\tau(n)\) make its discarded contribution negligible to arbitrary power; this remains true after summing all residue classes. No two surviving positive integer shells then collide mod \(q\). Finite Parseval twice, first in \(c\), then in the inverse of the unit frequency defining the Kloosterman sum, gives for this bank
\[
 \sum_{c\bmod q}\left|\sum_n u_n{\rm Kl}(-c,-n/23;q)\right|^2
      =q^2\sum_n|u_n|^2-q\left|\sum_n u_n\right|^2 .
\]
The final term restores the omitted frequency zero. By Cauchy its relative size is at most the number of retained shells divided by \(q\), hence \(o(1)\), without any bound on the sign of their sum. The \(c=0\) row is also negligible: \({\rm Kl}(0,-n/23;q)=-1\) for the surviving \(n\), and the same Cauchy bound applies. This proves the exact variance reduction before asymptotics.

## Evaluate the diagonal

The local first coefficients of the square mean Euler series are traces of \(V\otimes V\), where \(V\) is the standard two-dimensional representation of \(S_3\). Since \(V\otimes V=1\oplus {\rm sgn}\oplus V\), dividing that Euler series by \(\zeta(s)L(s,\chi_{-23})L(s,V)\) leaves an Euler product of \(1+O(p^{-2\Re s})\) at good primes and a holomorphic finite correction for \(\Re s>1/2\). At 1 all local ratios are positive; \(L(1,V)\) is positive by the Dedekind residue quotient, so the residue \(\kappa\) is positive. The mean square asymptotic follows by Wiener–Ikehara on this nonnegative Dirichlet series, and smooth summation yields \(\sum_n|u_n|^2\sim \kappa Y\int|W(v)|^2dv\) for nonzero \(w\). Since \(Y\to\infty\) throughout the range, the error is uniform in \(q\). Finally radial Euclidean Parseval gives \(\int_0^\infty|W(v)|^2dv=\int_0^\infty|w(v)|^2dv\). Substituting \(Y\) and the Poisson coefficient produces the boxed constant.

This is an actual signed energy calculation on the standard nonabelian row, not a reformulation of GRH. It explains both why very large rational charts do not destroy lattice cancellation for typical residue classes and why a square-root variance alone still does not control the single prime-deficit row or the remaining long-long logarithmic-derivative block.
