# The 220 / 820 aliquot rail and a double-null log-zeta filter

Here \(F\) counts nontrivial proper divisors, \(U\) counts proper prime divisors, \(S\) counts nontrivial proper squarefree divisors, and \(\tau=F+2\). Distinguish ordinary aliquot \(s(n)=\sigma(n)-n\) from its nonunit version \(s^\circ(n)=s(n)-1\). This distinction is essential at 20.

## 1. Why both numbers have exactly the same four coefficients

Form the row \(c=(1,-F,US,-\tau)\). For both \(220=2^2\cdot5\cdot11\) and \(820=2^2\cdot5\cdot41\), the [archived divisor classification](chanpak_moonshine_prime_blocks_20261118/DIVISOR_GOLDBACH_BRIDGE.md) gives \((F,U,S,\tau)=(10,3,7,12)\). The two nulls are different:
\[
\sum c_k=1-10+21-12=0,\qquad
\sum c_k/k=1-5+7-3=0.
\]
**Conversely, the simultaneous nulls characterize \(p^2qr\)** with distinct primes \(p,q,r\), among all integers \(n\ge2\). Write \(d=US\). The equations become \(3+d-2\tau=0\) and \(2+d/3-3\tau/4=0\), giving \(d=21,\tau=12\). Primes have \(U=0\), and for composites with \(r\) distinct primes, \(U=r\) and \(S=2^r-1-{\bf1}_{n\ {\rm squarefree}}\). The only solution is nonsquarefree with \(r=3\). With three factors at least two in \(\tau=\prod(a_i+1)=12\), the factors are \(2,2,3\). In particular this filter selects the three-prime branch of \(F=U+S\), not the prime and prime-cube branches.

There is also a base-rail derivation: try the coefficient row \((1,-m/2,s^\circ(m),-(r+1))\) for a core \(m=4q\) with \(q\) odd prime, and an added prime label \(r\). The two nulls force \(r=m-9\) and \(s^\circ(m)=3m/2-9\). But \(s^\circ(4q)=3q+6\), so \(q=5,m=20,r=11\). Thus \(220\) is uniquely selected by this core/marked-prime design. On that same core, \(41=2s^\circ(20)-1=\sigma(20)-1\) is the separate square-return label for \(\sigma\).

## 2. The two aliquot outcomes: an amicable return and a square divisor-sum

For a prime \(r\ne2,5\),
\[
\sigma(20r)=42(r+1),\qquad s(20r)=22r+42 .
\]
The core carries \(s(20)=22=2\cdot11\), while \(s^\circ(20)=21=3\cdot7\). At \(r=11\), the output is \(284=4\cdot71\), both divisor sums are 504, and the aliquot map returns to 220. This is the marked positive control from the [dual-certificate archive](session88_symmetry_certificates_20261028/arithmetic/DECISION_CERTIFICATES.md). At \(r=41\), the divisor sum is \(42^2=1764\), so \(820\to944=16\cdot59\to916\). The two-step drift is \(96\), not zero.

There is a clean uniqueness proof for the amicable member of the rail with a dyadic-prime partner. If the partner is \(tq\) with \(t\) a power of two and \(q\) odd prime, then \((t-1)q+2t-1=20r\) is the return equation and \(tq=22r+42\) is the outgoing equation. Hence
\[
(22-2t)r=2t^2+41t-42.
\]
Since the outgoing value is even, \(t\ge2\). Positivity forces \(t<11\), so \(t=2,4,8\) gives respectively \(r=8/3,11,69\); only 11 is prime. The \(41\) member is the unique \(20r\) with \(\sigma(20r)=\sigma(20)^2\). It is also the unique triangular number on this prime rail: if \(m(m+1)=40r\), the coprime consecutive factor not divisible by \(r\) divides 40. Testing the divisors \(1,2,4,5,8,10,20,40\) and the adjacent factor leaves \((m,r)=(40,41)\).

## 3. What the \(1/k\) weights actually do in log zeta

The [Euler product](https://dlmf.nist.gov/25.2) assigns weight \(x^k/k\) to the \(k\)-fold event at a prime, where \(x=p^{-s}\). Applying the row \(c_k\) to those local slots and discarding higher slots gives
\[
x-5x^2+7x^3-3x^4=x(1-x)^2(1-3x).
\]
The first null \(\sum c_k/k=0\) kills the value at \(x=1\); the second null \(\sum c_k=0\) kills the derivative there. The extra root is \(x=1/3\). At an individual prime its right-of-line real location in \(1/2<s<1\) happens only for \(p=5,7\), since \(s=\log3/\log p\) and \(3<p<9\). These are *zeros of the filter at a local prime slot*, not zeros of zeta.

Applying \(c_k\) directly to \(\log\zeta(ks)\) is a different operation: each \(\log\zeta(ks)\) also writes into its higher-multiple slots. To reproduce the four-slot polynomial with zeta logs, the forced first coefficients in \(\sum_{d\le4}a_d\log\zeta(ds)\) solve \(\sum_{d\mid k}d a_d=c_k\) for \(k\le4\). They are
\[
(a_1,a_2,a_3,a_4)=(1,-11/2,20/3,-1/2).
\]
Thus the numerators **11 and 20** reappear from the divisor-incidence correction, not by replacing \(p\) with an aliquot partner. Equality here is up to a tail holomorphic on \(\Re s>1/5\), initially defined in \(\Re s>1\) by absolutely summing the remaining \(k\ge5\) slots. Continuing logarithms may require branches, but after differentiation the comparison is meromorphic and unambiguous. Directly, with \(P(s)=\sum_p p^{-s}\), the four-slot function is \(P(s)-5P(2s)+7P(3s)-3P(4s)\); its negative derivative differs from \(-\zeta'/\zeta(s)\) by a holomorphic function for \(\Re s>1/2\). In particular the prepared row does not erase a right-of-line zeta zero or prove one absent.

## 4. The same row supplies a one-sided arithmetic observer without losing the square bias

Let \(f(t)=e^{-2t}A(e^t)\) and \(J_2(t)=\int_0^{\log2}e^{h/2}f(t+h)\,dh\), as in the [positive window](rh_prime_area_smoothed_hinges_94_defect_20261208.md). Set \(Q(z)=(1-z)^2(1-3z)\), and apply \(Q(T_4)\) to \(J_2\), where \(T_4\) translates by \(\log4\). The four observer weights are exactly \(1,-5,7,-3\). The Mellin multiplier \(Q(4^{s-1})(2^{s-1/2}-1)/(s-1/2)\) has no zeros in \(1/2<\Re s<1\): the extra root has real address \(1-\log3/\log4<1/2\). The double root cancels the main constant, not the square bias; \(Q(1/2)=-1/8\).

Under RH the prime-square bias contributes \(+(\log2)/12\) to \(e^{t/2}Q(T_4)J_2(t)\). The zero sum, divided by \(\log2\), has magnitude at most
\[
\frac{45}{8}\frac{2}{14\log2}(2+\gamma_E-\log(4\pi))<0.05356 .
\]
Use \(\max_{|z|=1/2}|Q(z)|\le45/8\), the box sinc bound, and \(|\gamma|>14\) from the [verified first ordinates](https://www.lmfdb.org/zeros/zeta/). Thus the normalized sign has conditional margin \(>0.0297\) in this scale. Conversely, eventual nonnegativity of this exact four-slot observer implies RH by the old Mellin/Landau argument: it removes the only real pole above the line while every off-line zero on the right remains visible. The conditional margin is not a proof of the arithmetic sign. It explains why the local \(1/k\) cancellation is useful when transferred to a fixed common height clock, and why centering the double zero at the square mode instead would throw away the directional bias.
