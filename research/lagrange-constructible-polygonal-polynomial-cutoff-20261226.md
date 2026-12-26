# A polynomial cutoff for constructible polygonal layers of both parities

**Status: proved.** For \(s\ge5\), put \(d=s-2\), \(w=d-2\), and \(P_s(k)=k(dk-w)/2\). If \(P_s(k)\) is the side count of a constructible regular polygon, then \(k=O(d^9)\) with an absolute constant. The argument works even with synthetic Fermat factors, provided \(F_5\) is omitted. It makes no claim about how many Fermat primes exist. See the earlier [odd-length cutoff](../05-knowledge/results/constructible_polygonal_tournament_lifts_20261208/README.md).

## A logarithmic-length digit obstruction

Let \(0<p<q\) be odd, and \(D\) the least power of two with \(2^D\ge2q\). The first \(2D\) digits of \(p/q\) in the 2-adic integers cannot match a Fermat product, even if composite Fermat factors are allowed.

For \(j\ge1\), the prefix residue \(r_j\in[0,2^j)\) is odd, and \(u_j=(p-qr_j)/2^j\) is an integer strictly between \(-q\) and zero. A run of \(D\) zeros from digit \(j\) would force \(2^D\mid u_j\), impossible. A Fermat product has a no-carry support of subset sums of chosen generator addresses \(1,2,4,8,\ldots\). Thus the block at addresses \(D,\ldots,2D-1\) is all zero if \(D\) is absent, and copies the first block if \(D\) is present. The zero block was just ruled out. For a copy of the first block \(R\in[0,2^D)\), we would have \(p(1-2^D)-qR\equiv0\pmod{2^{2D}}\). This integer is negative with magnitude at most \((p+q)(2^D-1)<2^{2D}\). Contradiction.

## Apply the obstruction to polygonal layers

Write \(k=2^a A,\ dk-w=2^b B\), with \(A,B\) odd disjoint Fermat products by Gauss–Wantzel. Write \(d=2^u d'\), \(w=2^v w'\) with odd \(d',w'\).

* If \(a+u>v\), then \(b=v\) and \(B\equiv -w'\pmod{2^{a+u-v}}\). Choose an address \(J\) with bit 5 set at or above the binary length of \(w'\), within the next 63 addresses. Its digit in \(-w'\) is 1; it is forbidden in \(B\) since \(F_5\) is omitted. So \(a+u-v\le J\). Together with the other case, \(2^a\le2^{64}d\).
* If \(b>v\), then \(a+u=v\), and \(A\equiv w'/d'\pmod{2^{b-v}}\). This is a positive proper rational, since \(w'/d'=w/(d2^a)\). The obstruction for \(q=d'\) gives \(b-v<2D<4\log_2(2q)\). Thus \(2^b\le16d^5\), also valid when \(b\le v\).

Set \(\alpha=d2^a\), \(\beta=2^b\), so \(\alpha A-\beta B=w\). If there is a Fermat factor, take the largest \(F\). The product of all smaller Fermat numbers is \(F-2\). If \(F\mid B\), write \(B=B_0F\) and \(F=cA+2\). Then \((\alpha-\beta B_0c)A=w+2\beta B_0\), whence \(A\le w+2\alpha\) and \(k=O(d^3)\). If \(F\mid A\), write \(A=A_0F\) and \(F=cB+2\). Now \((\alpha A_0c-\beta)B=w-2\alpha A_0<0\). The integer coefficient is at most \(-1\), and \(\alpha A_0<\beta\), so \(B\le2\beta\). Finally \(k=(w+\beta B)/d=O(d^9)\). If both odd parts are 1, the bound on \(2^a\) is sufficient.

The exponent is not claimed sharp. The digit obstruction was also checked on 8,385 odd pairs \(0<p<q<260\) using exact bit generation. A hostile control explains the \(F_5\) omission: when all formal Fermat factors are allowed, \(P_6(k)=k(2k-1)\) at \(k=2^{2^j-1}\) has odd part \(\prod_{i<j}F_i\) for arbitrarily large \(j\).

## Sharper bound: \(k=O(d^6)\)

The digit test needs only \(D+\ell\) bits, with \(\ell=\lceil\log_2(p+q)\rceil\) and \(D\) the least power of two at least \(\ell\). In the missing-generator case, just the first \(\ell\) zeros of the second block force the impossible divisibility \(2^\ell\mid u_D\). In the present-generator case, just the first \(\ell\) copied digits give the same congruence modulo \(2^{D+\ell}\), since \(2D\ge D+\ell\). The magnitude of the nonzero negative integer is less than \(2^D(p+q)\le2^{D+\ell}\). Consequently, when \(b>v\), with \(q=d'\),
\[
\beta=2^b=O(2^v q^3),\qquad \alpha=2^v q .
\]
In the branch \(F\mid A\), the disjoint factor sets also give \(A_0\mid c\) in \(F=cB+2\). Thus \(A_0^2\le A_0c<\beta/\alpha\). The same linear equation now bounds \(B\le 2\alpha A_0\le2\sqrt{\alpha\beta}\). Hence
\[
k\le\frac{w+2\beta^{3/2}\alpha^{1/2}}{d}
 =O\!\left(1+\frac{2^{2v} q^5}{d}\right)=O(d^6).
\]
When \(b\le v\), \(\beta\le d\) and the earlier \(B\le2\beta\) suffices. The branch \(F\mid B\) retains its original \(O(d^3)\) bound.

### Keeping the shared valuation: \(k=O(d^5)\)

In the last branch with \(b>v\), the coefficient \(\alpha A_0c-\beta\) actually has 2-adic valuation exactly \(v\), since \(d',A_0,c\) are odd and \(\beta\) has greater valuation. Dividing the magnitude inequality by \(2^v\) gives \(B\le2\sqrt{\alpha\beta}/2^v\). Therefore the same calculation refines the dominant term to \(O(2^v q^5/d)\), which is \(O(d^5)\) and \(O(d^4)\) when \(d\) is odd. The other branches are unchanged. The shared-valuation sharpening is due to Heraclitus; it combines with the partial-block digit bound and the disjoint cofactor inequality above.
