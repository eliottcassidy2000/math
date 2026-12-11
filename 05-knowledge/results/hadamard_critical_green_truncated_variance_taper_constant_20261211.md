# The logarithmic critical-variance coefficient has a factor one third

Let E_Y^(N) be the truncated critical Green energy, averaged over primitive characters modulo a prime q. Fix a>1/2, let Y tend to infinity with Y<=q^(1/2-epsilon), and set N=floor(q^(1/2-epsilon/2)). Then
\[
\operatorname{Var}\left(\frac{E_Y^{(N)}}{\log Y}\right)
\sim \frac{\Pi}{3a}\log Y,\qquad
\Pi=\frac1{\zeta(2)^2}\prod_p (1-1/p)^2\left(1+\frac{2p}{(p+1)^2}\right).
\]
This refines the corrected logarithmic variance result. It is for the alias-free truncated energy; the earlier L1 comparison does not transfer this exact second moment to untruncated energy. The factor 1/3 does not appear in the squared sum of the limiting fixed-ratio coefficients with a sharp ratio cutoff. It is the squared taper of the finite energy.

## The finite taper

Use the exact reduced-ratio coefficient C_{d,e} from the corrected note. Write L=log Y. Restrict initially to d<e, d/e>=rho>0 and e<=Y^(1-theta), where theta>0 is fixed. Since N/Y tends to infinity, the entire harmonic part k<=Y/d lies inside the number cutoff uniformly on this band. Divide it by L. Uniformly there,
\[
\frac{C_{d,e}}L
=\mu(d)\mu(e)\frac{d^{a-1/2}}{e^{a+1/2}}
 \left[\kappa(de)\left(1-\frac{\log e}{L}\right)+o(1)\right].
\]
Here is the uniformity argument. Ignore k<=Y^eta at cost at most O(eta) in normalized harmonic weight, where 0<eta<theta. For x>=Y^eta, the uniform squarefree coprime estimate
\(\sum_{k\le x,(k,de)=1}\mu(k)^2=\kappa(de)x+O(\tau(de)\sqrt{x})\)
gives o(1) normalized harmonic error by partial summation and the divisor bound (choose its exponent small relative to eta). The capped tail beyond Y/d before normalization costs O_a(1), and replacing log d by log e changes O_rho(1). Let eta decrease to zero. Squaring the displayed formula then costs o(log Y) after summing the band, since the sum of squared geometric weights is O(log Y).

## Arithmetic density and the geometric integral

On a dyadic rectangle X<=e<2X, rho e<=d<e, the arithmetic weight \(\mu(d)^2\mu(e)^2\mathbf1_{(d,e)=1}\kappa(de)^2\) has constant mean density Pi in Riemann sums. At each prime either neither coordinate is divisible, contributing (1-1/p)^2, or just one is divisible to exactly the first power, contributing (1-1/p)^2/p and a factor (p/(p+1))^2 in the weight. These give the product. The finite-prime CRT calculation passes to all primes because the exceptions from shared or squared divisors at large primes have density O(sum p^-2), and the remaining multiplicative weight differs from the finite weight by at most a constant times the sum of 1/p over large primes dividing either coordinate, also small in mean. This proves the weighted counting statement by approximation, including for continuous Riemann weights away from d/e=0.

The geometric factor in each full dyadic block therefore integrates to
\[
\Pi\log 2\int_\rho^1 r^{2a-1}\,dr .
\]
The log-height taper changes by O(1/L) within each such block. Summing the squared taper gives a further factor \(L\int_0^{1-\theta}(1-u)^2du\), with o(L) error by Cesaro averaging of the dyadic density errors. The two orientation orders give a factor of two.

The omitted ratio cusp d/e<rho is O_a(rho^(2a)L), by summing the bound from the corrected note first over e>=d/rho. The omitted end e>Y^(1-theta) at ratio >=rho is O_a(theta L+1+log(1/rho)): up to Y/rho use the harmonic bound, beyond it use the capped factor (Y/d)^(4a). Let theta and rho go to zero. The two integrals then give 1/(2a) and 1/3, respectively, proving the constant. At the prime-conductor stage all ratios are orthogonal since N^2<q, and dropping the principal character costs o(1) in the normalized second moment by the absolute O(Y) bound on its raw energy.

Thus small ratios explain nonconcentration at the mean, comparable-ratio shells determine the variance, and the actual finite energy integrates those shells with a squared linear taper. These are different readings of the same Green ledger.
