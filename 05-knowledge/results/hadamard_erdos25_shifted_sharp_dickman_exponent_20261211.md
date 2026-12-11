# Sharp Dickman exponent for the uniformly shifted smooth-part test

December 11, 2026. This refines [Shannon's factorial-moment estimate](shannon_erdos25_coherent_squarefree_tier_tail_20261211.md) used in the coherent Erdős #25 quotient argument. The form of the power-size error is important: the sharper exponent is not asserted once that error dominates.

Let \(I\) be any interval of \(H\) consecutive integers, \(2\le K\le H\), \(y=K^\delta\ge e^4\), and \(b\) any integer. Write \(S_y(n-b)\) for the product of the prime-power factors with primes at most \(y\), with \(n=b\) counted as an exception. Fix \(0<\theta<1\) and \(0<\varepsilon<\theta\). For all sufficiently small \(\delta\) depending only on these two parameters, the exceptional fraction satisfies
\[
 \frac{\#\{n\in I:S_y(n-b)>K^\theta\}}{H}
 \ \ll_{\theta,\varepsilon}\
 \exp\!\left[-(\theta-\varepsilon)\delta^{-1}\log(1/\delta)\right]
 +K^{-c_{\theta,\varepsilon}},
\]
for some positive \(c_{\theta,\varepsilon}\). For each positive \(\varepsilon\) there are arbitrarily small \(\delta\) and examples with fraction at least
\[
 \exp\!\left[-(\theta+\varepsilon)\delta^{-1}\log(1/\delta)\right]
\]
and with \(\log K\gg\delta^{-2}\log(1/\delta)\), so no fixed coefficient larger than \(\theta\) can replace the upper exponent with a fixed power-size error. This is an extremal tail estimate, not a solution to the unrestricted coherent density problem.

## Separate off a smaller prime range before using reciprocal divisor weights

Put \(L=1/\delta\), \(z=\max(2,y^\delta)\), and fix \(0<\eta<\min(\varepsilon/4,\theta/4,(1-\theta)/4)\). First remove the event \(S_z(n-b)>K^\eta\). If \(z\ge e^4\), apply Shannon's estimate at auxiliary scale \(K'=K^{2\eta}\), with relative exponent \(\delta'=\delta^2/(2\eta)\). Its exponential term is negligible compared with \(\exp(-\theta L\log L)\), and the remaining errors are a fixed negative power of \(K\). If \(z<e^4\), only boundedly many primes occur: one of their powers must exceed \(K^{\eta/C}\) for an absolute \(C\), giving the same power-size bound by counting translated progressions.

On the remaining exceptional event the product supported on \(z<p\le y\) exceeds \(K^{\theta-\eta}\). Multiply individual prime factors from this range until first crossing that threshold. This gives a witness divisor \(d\) in \((K^{\theta-\eta},K^{\theta-\eta+\delta}]\) even when a prime is repeated. Each divisor is counted by exactly one translated residue class. The total of the \(1/H\) progression errors is at most \(K^{\theta-\eta+\delta}/H\), itself a fixed negative power of \(K\). The main term is bounded, for \(0<t\le1/4\), by Rankin's inequality:
\[
 K^{-(\theta-\eta)t}
 \prod_{z<p\le y}(1-p^{-1+t})^{-1}.
\]

The missing smaller primes matter. The baseline logarithm of this Euler product is \(O(1+\log L)\), not \(O(\log\log y)\), because \(\log y/\log z\le L\). More explicitly, if \(A'=t\log y\), the logarithm is
\[
 O(1+\log L+A'e^{A'}).
\]
Indeed the reciprocal sum on \((z,y]\) follows by Chebyshev and partial summation; the increase is bounded by \(e^{A'}t\sum_{p\le y}(\log p)/p\ll A'e^{A'}\), and the quadratic terms in the logarithm are uniformly summable when \(t\le1/4\).

Choose \(A=\log L-3\log\log L\), \(t=\min(1/4,A/\log y)\). In the uncapped case the negative logarithm is \(-(\theta-\eta)LA\); the displayed product error is \(o(L\log L)\). In the capped case, \(A'=\tfrac14\log y\le A\), so \(A'e^{A'}\ll(\log K)/(\log L)^3\) and \(\log L=o(\log K)\). Rankin then gives a fixed negative power of \(K\). Combining the two cases proves the uniform bound. At no point is the magnitude of the shift bounded.

## The constant cannot be increased

For a small fixed \(\rho>0\), take \(b=0\), \(y=\exp(L\log L)\), \(K=y^L\), and \(H\ge K\) a multiple of the product of all primes in \((y^{1-\rho},y]\). Thus the divisibility indicators at these primes are exactly independent under uniform counting on any \(H\)-point interval. Let \(r=\lfloor\theta L/(1-\rho)\rfloor+1\). Any \(r\) distinct successes in this range have product greater than \(K^\theta\).

The tier's reciprocal sum tends to \(-\log(1-\rho)>0\) by the prime reciprocal asymptotic, and its largest reciprocal is negligible compared with \(1/r\). The probability of exactly \(r\) successes equals \(\prod(1-1/p)\) times the \(r\)-th elementary symmetric sum of \(1/(p-1)\). The product is bounded below, and the symmetric sum is at least \(c_\rho^r/r!\): in the ordered distinct selection, deleting the already chosen coordinates removes \(o(1)\) of the mass at every step. Stirling gives the lower bound with coefficient \(\theta/(1-\rho)+o(1)\) on \(L\log L\). Choose \(\rho\) sufficiently small and note \(\log K=L^2\log L\), so a fixed power of \(K^{-1}\) is negligible.

The conditioning split is essential to the quantitative transfer: after the very small factors have been charged once, the remaining reciprocal-divisor normalizer costs only logarithmically in \(L\), allowing the Dickman coefficient to survive a uniform count of shifted short progressions.
