# Aliquot return on the \(20r\) rail and a twelve-step log-zeta filter

**PROVED:** an exact split of the \(220/820\) divisor-shape comparison, a periodic prime-power filter from the proposed cancellation, and a new weighted RH sign test at \(24p/25\). **Not a new proof of RH and not a replacement for the original first-prime sign.** The signed prime-power weights deliberately change the observable.

Inheritance: [balanced divisor shapes](collatz_mod6_20260917_divisor_balance_family.md), [the same-shape digit basin witness](rh_balanced_divisor_shape_and_digit_basins_20261208.md), [the classical amicable deficiency certificate](session177_odd_perfect_20261104/adjacent/AMICABLE_DEFICIENCY_BRIDGE.md), [marked aliquot rails](twin_aliquot_signed_contacts_chair44_20261208.md), [prime-power phase versus prime bias](grh_first_prime_lower_bound_20261208/README.md), and [one-sided zeta-quotient reads](one_sided_arithmetic_reads_frobenius_20261209/README.md). The source/target distinction is between a literal aliquot orbit, a periodic exponent clock, and a real-height Mellin read.

## 1. Same divisor shape, three different orbit/partner readings

For odd prime \(r\ne5\), \(N=20r=2^2\cdot5r\) has inherited \(F=U+S=10=3+7\). Its divisor sum and aliquot step are
\[
 \sigma(N)=42(r+1),\qquad s(N)=22r+42,\qquad
 \frac{\sigma(N)}N=\frac{21}{10}(1+1/r).
\]
Thus \(s(220)=284\), \(s(284)=220\), and both divisor sums are \(504\). For \(820\), \(\sigma(820)=1764=42^2\), but \(s(820)=944=16\cdot59\). Its aliquot sequence continues
\[
 820,944,916,694,350,394,200,265,59,1,0.
\]
The digit-square basins go the other way around these labels: \(220\) reaches the 89 cycle, \(820\) reaches 1. Equality of the divisor profile and congruence mod 600 do not give an orbit conjugacy or retain \(v_2(s(N))\).

The inherited fixed-kernel construction with \(a=4\) has a particularly simple equal-\(\sigma\) candidate: if \(q=6r+5\) is prime, then \(M'=4q\) has \(\sigma(M')=\sigma(N)\). This is the old \(12k-1\) rule in a fixed rail: \(6r+5\equiv11\bmod12\). The missing condition is that \(M'\) actually be the step:
\[
 M'-s(N)=2r-22.
\]
At \(r=11\) it vanishes. At \(r=41\), \(q=251\) is prime, so \(M'=1004\) really has the same divisor sum \(1764\) as \(820\), but it misses the actual partner \(944\) by 60. In particular \(s(1004)=760\), not \(820\). Equal divisor sums are not an amicable certificate on their own.

There is also an exact return obstruction beyond the prime-tail certificate. If \(N=20r\) returns after two steps, put \(s(N)=2^a m\), \(m\) odd. One has \(a\ge2\). If \(a\ge4\), then
\[
 \frac{\sigma(s(N))}{s(N)}\ge31/16
 >21/11>\frac{42(r+1)}{22r+42},
\]
so return is impossible (this excludes 820 without iterating further). If \(a=3\), then \(r=(4m-21)/11\) and the return equation would imply
\[
 55\sigma(m)=56m-140 .
\]
Thus \(5\mid m\), while the equation demands \(\sigma(m)/m<56/55<6/5\), impossible for a multiple of 5. The only remaining rail is \(a=2\), with the exact equivalent equation
\[
 11\sigma(m)=12m-60,\qquad m=(11r+21)/2.
\]
If \(m\) is prime this forces \(m=71,r=11\). This does not claim uniqueness across all composite \(m\) in the remaining rail.

## 2. What \(1-10/2+21/3-12/4=0\) cancels in log zeta

Realize the four denominators by the actual logarithmic Euler expansion. Let
\[
 Z_*(s)=\frac{\zeta(s)\zeta(3s)^7}{\zeta(2s)^5\zeta(4s)^3},\qquad
 a=(1,-5,7,-3).
\]
On \(\Re s>1\),
\[
 \log Z_*(s)=\sum_p\sum_{m\ge1}\frac{b(m)}{m}p^{-ms},\quad
 b(m)=\sum_{k\mid m,\ k\le4}k a_k
 =1-10\,1_{2\mid m}+21\,1_{3\mid m}-12\,1_{4\mid m}.
\]
The proposed expression is exactly **the mean of \(b\) over a complete period of 12**. It is not the value of the Euler series, and it is not cancellation of its prime row \(b(1)=1\). Rewriting the residue selectors by roots of unity gives
\[
 b(m)=-8(-1)^m+14\cos(2\pi m/3)-6\cos(\pi m/2).
\]
Thus the zero Fourier mode on this *prime-exponent* clock disappears, while the square row is strongly negative: \(b(2)=-9\). The two exponent cancellations \(\sum a_k=\sum k a_k=0\) also appear as
\[
 \sum_{k=1}^4 a_k u^k=u(1-u)^2(1-3u).
\]
A double root in \(u\) is a statement about the coefficients of the dilation polynomial, not a claim of a double zero of \(\log Z_*(s)\) at the principal pole.

There is a direct local polynomial comparison to the aliquot formula. Put \(x=p^{-s}\); the Euler factor of \(Z_*\) is
\[
 R(x)=\frac{(1+x)^8(1+x^2)^3}{(1+x+x^2)^7}.
\]
The factors \(1+x\) and \(1+x+x^2\) are the same divisor polynomials that give \(\sigma(\ell^j)/\ell^j\) at \(x=1/\ell\), but are combined here with signed multiplicities. In particular on \(20r\),
\[
 \log R(1/r)=8\log\!\left(\frac{\sigma(20r)/(20r)}{21/10}\right)
    +3\log(1+r^{-2})-7\log(1+r^{-1}+r^{-2}).
\]
The shared \(21/10\) is the normalized fixed-kernel divisor factor; in the exponent clock the coefficients 21 and 10 instead weight two residue families. The displayed identity specifies exactly what is and is not transported. In particular the normalized abundance difference between \(220\) and \(820\) is \(\log(82/77)\); the local log-zeta difference retains correction terms. The order agrees on this rail: the derivative of \(\log R(x)\) has numerator \((1-x)(1-6x+x^2)\) over the positive denominator \((1+x)(1+x^2)(1+x+x^2)\), hence is positive for \(0<x\le1/7\). It is not an orbit invariant.

Taking \(x=e^{-t}\to1^-\), the local \(\log t\) and linear contributions cancel by the two moment identities, and \(\log R(e^{-t})=\log(2048/2187)+t^2/6+O(t^4)\). In contrast \(Z_*(0)=1\) by analytic continuation of the finite quotient, and one must not exchange this limit with the continued Euler product. In particular local cancellation does not remove the pole at \(s=1\).

## 3. The surviving square row gives a stronger weighted sign window

Let \(\Lambda_b(p^m)=b(m)\log p\), zero on other integers. Then \(-Z_*'/Z_*=\sum\Lambda_b(n)n^{-s}\). Use the integrated area \(A_b(X)=\sum_n(X-n)_+\Lambda_b(n)\). For \(m\ge2\) compare to the ordinary von Mangoldt row, not to a prime-only square correction with different normalization. If \(A_{\Lambda}\) is ordinary Mangoldt area and \(A_2(X)=\sum_p(X-p^2)_+\log p\), then
\[
 A_b(X)=A_{\Lambda}(X)-10A_2(X)+O(X^{4/3}\log X).
\]
Indeed \(b(2)-1=-10\), the exponents \(\ge3\) have bounded weights, and Chebyshev bounds their total. Thus on RH
\[
 A_b(X)=\tfrac12X^2-X^{3/2}\bigl(20/3+S(\log X)+o(1)\bigr),
 \quad |S(t)|\le C=2+\gamma_{\!E}-\log(4\pi).
\]
The same integrated zero series drives the remainder, while PNT gives \(A_2(X)\sim(2/3)X^{3/2}\). Positivity of \(A_b(\lambda X)-\lambda^2A_b(X)\) now holds eventually, uniformly for all \(\lambda\ge\lambda_0\), provided
\[
 \lambda_0>\left(\frac{20/3+C}{20/3-C}\right)^2=1.0281029\ldots .
\]
For \(\lambda=25/24\), for example, the conditional lower margin is \(0.0469232\ldots X^{3/2}-o(X^{3/2})\). This smaller dilation is for a **signed prime-power area**, not the unsmoothed first-prime area.

The reverse implication is exact. In \(\Re s>1/2\), all \(k\ge2\) terms of the log derivative quotient are regular, so an off-line zeta zero still makes a pole with the original multiplicity. Mellin-transform the difference divided by \(X\); its multiplier is \((\lambda^{s+1}-\lambda^2)/(s(s+1))\), killing the real pole at 1 but none in the open strip. There is no other real singularity to the right of \(1/2\). Eventual positive sign for any fixed \(\lambda>1\) would give RH by the positive-tail Landau argument.

For \(\lambda=25/24\) these statements hold if tested on **just \(X=24p/25\) for all sufficiently large primes \(p\)**. Unlike the first-prime area, some signed prime-power jumps are positive also at *unscaled* points, so exact concavity between prime knots is not available. Instead use the [chord bound](rh_prime_area_half_primes_and_quartic_moments_20261208.md) with both signs of curvature: on an interval of length \(H\), scaled and unscaled prime powers are each separated by a fixed spacing and the weights are \(O(\log X)\), so the chord error is \(O_\lambda(H(H+1)\log X)\). [Short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06) makes \(H=O(X^{17/30+\epsilon})\) on this mesh, hence the error is \(o(X^{3/2})\). A knot sign therefore gives the relaxed one-sided bound \(D_{\lambda,b}(X)\ge-O(X^{3/2})\), which excludes the same poles by Landau. Under RH the positive margin already holds on all large reals. The surviving arithmetic challenge is to bound the signed read without RH; neither a zero exponent mean nor an exact same-\(\sigma\) mate supplies this inequality.
