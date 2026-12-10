# Physical Haar failure gaps are a short-interval prime read

The [cubic Haar staircase](https://github.com/eliottcassidy2000/math/commit/634840d8ad3da7ba8b9e5c11af2c67e76fdf9bb9) and the [uncalibrated prime-index law](https://github.com/eliottcassidy2000/math/commit/ec7d304224bf378d44769bf695d318a0f044b05d) separate occupancy from prime geometry. The index law transfers to a physical exponential gap **if and only if** the underlying primes have the expected short-interval density there. The reverse implication permits a probabilistic reformulation of a short-progression PNT.

Use \(n\) independent uniform coefficients in \([1,B]\) as in the staircase, and suppose \(n/(B\log B)\to c\) with
\[
        \frac1{2(j+1)}<c<\frac1{2j},\qquad j\ge1 .
\]
Set \(x=\sqrt{B/(j+1)}\), \(a=(1-j/B)^n\), and \(w=2\log(x)/a\). Write \(P_B\) for the first failed eligible prime, and let \(\pi_2(J)\) count primes \(p\equiv2\bmod3\) in \(J\). For each fixed \(s>0\),
\[
  \Pr(P_B>x+s w)=
          \exp\{-a\,\pi_2((x,x+s w])\}+o(1).
\]
Thus \((P_B-x)/w\) tends to \(\mathrm{Exp}(1)\) precisely when
\[
  \pi_2((x,x+s w])\sim \frac{s w}{2\log x}
\]
for all fixed \(s>0\). In particular this physical law follows unconditionally if \(2cj>7/12\) from the fixed-modulus short-interval theorem of [Thorner–Zaman](https://arxiv.org/abs/2108.10878); it holds throughout every \(j\ge2\) plateau. The discrete prime-index law needs none of this prime asymptotic.

**Proof of the probability identity.** The window lies inside the tier with exactly \(j\) coupons per prime, since \(w=B^{cj+o(1)}=o(\sqrt B)\). Earlier tiers cause no failure with probability \(1-o(1)\), and the valuation-zero and valuation-one obstructions are negligible, by the staircase proof (a boundary prime at exactly \(x\) is in the earlier tier). Among the \(M=\pi_2((x,x+s w])\) eligible primes, the missing-coupon probability for each is \(a\). For any fixed \(k\) distinct primes the corresponding coupon sets are disjoint, and their joint missing probability is \((1-kj/B)^n=(1+o(1))a^k\), uniformly. If \(Ma\) tends to a finite positive constant, factorial moments give a Poisson limit. If \(Ma\to0\), the first moment suffices. If \(Ma\to\infty\), mixed covariances are nonpositive, since \((1-2j/B)^n\le (1-j/B)^{2n}\); the second moment then forces at least one missing label. Applying these three conclusions on subsequences proves the displayed identity even if the prime counts do not themselves converge after scaling. Since \(\exp(-s)>0\), the reverse implication follows by taking logarithms of the limiting survival probability.

**Reversing for arbitrary centers.** Fix a power \(\theta\in(j/(j+1),1)\). For any large real \(X\), set \(B\) to the nearest integer to \((j+1)X^2\) and \(n\) to the nearest integer to
\[
           \frac{B}{j}\,[\,\theta\log X-\log(2\log X)\,].
\]
Then \(x=X+O(X^{-1})\), \(w=X^\theta(1+O(1/B+(\log X)/B))\), and \(c=\theta/(2j)\) lies strictly inside the stated plateau. These endpoint errors change the prime count by \(O(1)\), negligible in the proposed normalization. Hence a universal physical Exp(1) law along this tuned family is equivalent to a PNT for primes \(2\bmod3\) in every interval \((X,X+sX^\theta]\). The \(j=1\) tuning covers \(\theta>1/2\), so below the known uniform short-progression range this reformulates a real arithmetic difficulty rather than proving the physical law from the coupon model. This is separate from, and does not prove, GRH.
