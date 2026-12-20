# An exact discriminant product reads the parity of unresolved lag quotient pairs

The [terminating hypergeometric quotient](https://github.com/eliottcassidy2000/math/blob/af393079f83bc556c8bd330037a8509846fa87c4/research/gauss-elliptic-lag-quotient-quartic-hypergeometric.md) yields a square-class formula for its discriminant. Thus the unmarked coefficients alone give the parity of the nonrational conjugate pairs without factoring the polynomial or choosing lag lifts. Let \(p=8m+r>3\), \(\gamma\) as in that formula, and \(Q_p\) the monic degree-\(m\) quotient. Then
\[
 \operatorname{disc}(Q_p)\equiv m!
 \prod_{j=0}^{m-2}\left(\frac{\gamma-1-j}{\gamma+j}\right)^{m-j-1}
 \pmod{(\mathbb F_p^\times)^2}.
\]
For degrees 0 and 1 this is the empty-product convention. Only exponents \(m-j-1\) odd need to be used for the character. If \(N_p\) is the number of rational generic \(B\)-values, this gives
\[
 (-1)^{(m-N_p)/2}
 =\chi\left(m!\prod_{j=0}^{m-2}
           \left(\frac{\gamma-1-j}{\gamma+j}\right)^{m-j-1}\right).
\]
In particular it determines \(N_p\bmod4\), not its exact value or how many of those rational values have completely split named octets.

Here is an exact product before taking square classes. Let \(f_k\) denote the monic version of \({}_2F_1(-(m-k),\gamma+k;1+k;z)\), for \(0\le k<m\). Put \(n=m-k\). Then \(f'_k=nf_{k+1}\), and for \(n\ge2\)
\[
 \operatorname{disc}(f_k)
 =(-1)^{n-1}\frac{n^n}{(\gamma+k)^{n-1}}\,
 f_{k+1}(0) f_{k+1}(1)\operatorname{disc}(f_{k+1}),
\quad
 f_{k+1}(0)f_{k+1}(1)=
 \frac{(k+2)_{n-1}(1-\gamma)_{n-1}}{(\gamma+k+1)_{n-1}^2}.
\]
To prove the first identity, use the hypergeometric differential equation at a root \(z_0\) of \(f_{k+1}\), obtaining \(f_k(z_0)=-z_0(1-z_0) f'_{k+1}(z_0)/(\gamma+k)\). Apply the product formula for the resultant of the two monic polynomials (swapping them contributes sign \(+1\) since \(n(n-1)\) is even), then \(\operatorname{disc}(f_k)=(-1)^{n(n-1)/2}n^n\operatorname{Res}(f_k,f_{k+1})\). The leading and endpoint coefficient formulas give the second identity by the finite Vandermonde sum. All the factors used are units: writing \(\gamma=s/8\) with \(1\le s\le7\), the positive rising factors multiplied by 8 lie below \(p\) throughout the displayed ranges.

Multiply the recurrence down to degree one. The product of \(n^n(k+2)_{n-1}\) has square class \(m!\), since \((k+2)_{n-1}=m!/(k+1)!\) and the resulting exponent of integer \(i=2,\ldots,m\) is \(2i-1\). The signed products from \((1-\gamma)_{n-1}\) and the other denominator give the displayed ratio to powers \(m-j-1\). The change \(B=16/z-8\) multiplies the Vandermonde discriminant by a square, so \(f_0\) and \(Q_p\) have the same square class. Finally Frobenius permutes the quotient roots in cycles of length 1 or 2: all are in \(\mathbb F_{p^2}\) by the [extremal lag theorem](https://github.com/eliottcassidy2000/math/blob/8844b0b69bdaa667b03293cabe3bb354012c41ad/research/weil-elliptic-tournament-lag-polynomial-and-even-extremal-extension.md). Its action on the Vandermonde is its permutation sign, giving the character formula. This reads a coarse Frobenius parity, distinct from the [splitting of an individual named octet](https://github.com/eliottcassidy2000/math/blob/1585ba7be27b57316d2e1daa2725456d885f09c1/research/gauss-elliptic-extremal-lag-frobenius-marked-octets.md).
