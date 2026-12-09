# Aliquot branches of 220 and 820 and the four log-zeta levels

**Status.** Exact divisor and aliquot identities, a restricted complete amicable classification, and an RH-equivalent integrated prime-power filter. The forward sign estimates use the [independently checked RH theorem](https://math.mit.edu/~drew/shortgrh/), not the aliquot classification.

## 1. The same balance but different returns

Use the [divisor ledger](collatz_mod6_20260917_divisor_balance_family.md): \(F,S,U\) count all proper nonunit divisors, the squarefree ones, and the prime ones. In the family \(N=20r=2^2\cdot5\cdot r\), for prime \(r\ne2,5\),
\[
(F,S,U)=(10,7,3),\qquad \sigma(N)=42(r+1),\qquad s(N)=22r+42.
\]
The common abundancy factor is literally \(\sigma(20)/20=21/10\). For 220 the first return is \(284=4\cdot71\), with \(\sigma(284)=504=\sigma(220)\); this is the old [marked-prime amicable certificate](session88_symmetry_certificates_20261028/arithmetic/DECISION_CERTIFICATES.md). For 820 the first return is \(944=16\cdot59\), and \(\sigma(820)=1764=42^2\) but \(\sigma(944)=1860\); the second return is 916, overshooting 820 by 96. The full exact chain is \(820,944,916,694,350,394,200,265,59,1,0\). More generally \(\sigma(20r)\) is a square iff \(r=42k^2-1\) is prime, by squarefreeness of 42. This explains why \(r=41\) is the first square-\(\sigma\) case. It is squarehood of \(\sigma\), not of \(s\), and it is not an amicability certificate.

There is a useful exact classification of the shallow return branches. Write
\[
m=s(20r)=4u,\quad u=(11r+21)/2=2^b v,\qquad v\text{ odd}.
\]
Amicability is equivalent to \(\sigma(m)=42(r+1)\). If \(b\ge2\), the 2-primary abundancy alone gives \(\sigma(m)/m\ge31/16\); hence the return overshoot is at least \(5(r+63)/8>0\). This excludes the whole \(b\ge2\) branch before factoring \(v\). In particular every square-\(\sigma\) branch with odd \(k\) has \(r\equiv1\bmod8\) and lands here.

The remaining two branches have exact linear aliquot equations:
\[
 b=0:\quad v=11s(v)+60;\qquad b=1:\quad v=55s(v)+140 .
\]
They follow by inserting \(\sigma(m)=(2^{b+3}-1)\sigma(v)\) and the expression for \(r\). If \(v\) is composite, these equations force every prime factor above 11 or 55 respectively: a smaller factor \(\ell\) would give \(s(v)\ge1+v/\ell\). Restricting to \(v\) with at most two prime factors counted with multiplicity, the classification is complete:

* In the first branch, the prime case gives \(v=71\) and \(r=11\). For \(v=ab\) with distinct primes, \((a-11)(b-11)=192\); the only positive even factor pairs producing two primes are \((2,96)\) and \((6,32)\). They give \(r=251,131\) and the amicable pairs \(5020\leftrightarrow5564\) and \(2620\leftrightarrow2924\). A square \(v=a^2\) would require discriminant \(405\), not a square.
* In the second branch the prime case gives the nonprime \(v=195\), and a square would require discriminant \(3805\), not a square. Distinct primes would require \((a-55)(b-55)=3220\); its positive even factor pairs with smaller member at most \(\sqrt{3220}\) are \((2,1610),(10,322),(14,230),(46,70)\). Every pair gives at least one composite candidate.

This does not exclude partners whose odd parts have three or more prime factors.

## 2. The two cancellations characterize the divisor shape

For \(N\ge2\) define the four local log-layer coefficients by
\[
(c_1,c_2,c_3,c_4)=(1,-F,3S,-4U).
\]
For \(\Re s>1\) the local Euler logarithm is \(\sum_{k\ge1}x^k/k\) at \(x=p^{-s}\). Applying those coefficients to the first four layers gives
\[
K_N(x)=x-\frac F2 x^2+Sx^3-Ux^4.
\]
Thus the proposed equality is \(K_N(1)=0\), cancellation of the mass in the four log layers, not an identity \(\log\zeta(s)=0\). The second condition \(K_N'(1)=0\) is cancellation of their first exponent moment, equivalently \(1-F+3S-4U=0\). Jointly they say \(S=2U+1,\ F=2U+4\).

These two cancellations characterize \(N=p^2qr\) with \(p,q,r\) distinct primes, **without first assuming \(F=S+U\)**. Primes fail immediately; for squarefree composites \(S=2^U-2\) is even, inconsistent with \(2U+1\). For nonsquarefree composites \(S=2^U-1\), and \(2^U=2U+2\) forces \(U=3\). Hence \(S=7\) and \(F=10\), and the three exponent-plus-one factors multiply to 12, giving \((2,1,1)\). Conversely every such shape works. For comparison the balanced \(p^3\) family gives \(K(x)=x-x^2+x^3-x^4\), with a simple, not double, zero at 1.

For both 220 and 820 the common kernel is therefore
\[
K(x)=x-5x^2+7x^3-3x^4=x(1-x)^2(1-3x).
\]
The positive packets at exponents \(1,3\) and negative packets at \(2,4\) have the same mass 8 and the same first moment 22. The second-moment difference is \(-4\), so \(K(e^{-t})=-2t^2+O(t^3)\). This is an exact local cancellation, analogous to keeping the polynomial rows of the [2-by-2 dilation filter](rh_octal_divisor_three_outgoing_prime_filter_20261209.md) separate. It preserves the common divisor shape but cannot distinguish amicability from square-\(\sigma\).

## 3. Put the four terms back into global zeta

With prime zeta \(P(s)=\sum_p p^{-s}\), define
\[
G(s)=\sum_p K(p^{-s})=P(s)-5P(2s)+7P(3s)-3P(4s),\qquad \Re s>1.
\]
By [prime-zeta Möbius inversion](https://doi.org/10.1007/BF01933420), its log-zeta expansion starts
\[
G(s)=\log\zeta(s)-\tfrac{11}2\log\zeta(2s)+\tfrac{20}3\log\zeta(3s)-\tfrac12\log\zeta(4s)+\cdots.
\]
The ellipsis contains higher multiples; it is not an exact four-tap identity in full \(\log\zeta\). Defining \(L(s)=-P'(s)=\sum_p(\log p)p^{-s}\), differentiation instead gives **exactly**
\[
-G'(s)=L(s)-10L(2s)+21L(3s)-12L(4s).
\]
Thus the original coefficients really do reappear, this time weighting the prime powers in a log-derivative series. In \(\Re s>1/2\) the scaled terms \(L(2s),L(3s),L(4s)\) are holomorphic. The first term retains every off-line zero pole via \(L(s)=-\zeta'/\zeta(s)-\sum_{k\ge2}L(ks)\). The double local zero at \(x=1\) cannot cancel those global poles.

This gives a concrete one-sided filter. Put \(A_k(X)=\sum_p(X-p^k)_+\log p\) and
\[
A_*(X)=A_1(X)-10A_2(X)+21A_3(X)-12A_4(X),
\quad F_*(X)=A_*(X)/X^2.
\]
Under RH,
\[
F_*(X)=\frac12-\frac{22}{3}X^{-1/2}
-\sum_\rho\frac{X^{\rho-1}}{\rho(\rho+1)}+o(X^{-1/2}).
\]
The square contribution is 11 times the original one: the integrated explicit formula covers \(A_1+A_2+\cdots\); subtracting the prime powers to recover \(A_1\) and the additional \(10 A_2\) removes \(11 A_2\) in total. The PNT gives \(A_2(X)\sim\tfrac23 X^{3/2}\); all terms \(k\ge3\) are lower order. Thus eventual \(A_*(X)<X^2/2\) follows from the absolutely summable zero cost \(C=2+\gamma_{\rm E}-\log(4\pi)<0.046192\). Conversely that sign, or eventual \(F_*(\lambda X)\ge F_*(X)\) for any fixed \(\lambda>1\), implies RH by the [one-sided Mellin/Landau argument](rh_prime_area_mobius_quartic_20261208.md#1-doubling-really-is-equivalent-to-rh). The scale difference kills the real density pole, and does not kill any right-of-line zero pole.

For a specific small dilation the amplified square term is useful: **at \(51/50\)** retain just the first two positive zero ordinates, in \((14,15)\) and \((21,22)\) by the [Platt table](https://www.lmfdb.org/zeros/zeta/Source). Let \(r=(51/50)^{-1/2}<0.9902,\ h=\log(51/50)<0.02\). On RH, the chord inequality \(|1-e^{(\rho-1)h}|\le h|\rho-1|\) gives head cost at most \(2h(1/14+1/21)\). The remainder costs at most \(2(C-2/(225+1/4)-2/(484+1/4))\), by removing the two conjugate pairs from the total \(C\) budget. Consequently
\[
\liminf_{X\to\infty}\sqrt X\,[F_*(51X/50)-F_*(X)]
\ \ge\ \frac{22}{3}\cdot0.0098
-2\left(0.046192-\frac2{225+1/4}-\frac2{484+1/4}\right)
-0.04(1/14+1/21)>0.0007 .
\]
This is a sign for the **modified four-layer area**, not for the original unmodified prime area at \(51/50\). The algebra explains the enhanced prime-square margin and why an off-line zero remains detectable. It does not independently bound the prime sum or prove RH.
