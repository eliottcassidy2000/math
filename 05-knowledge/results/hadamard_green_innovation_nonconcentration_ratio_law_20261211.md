# Correction: the critical Green ratio bank has logarithmically divergent second moment

The original version of this note claimed an L2 limiting random series and a distributional nonconcentration theorem. That claim is withdrawn. Summing the squared reduced-ratio bound over d<=e yields order 1/e, not 1/e^2. The finite ratio decomposition and the earlier exact conductor-average mean remain valid. The corrected conclusion is that the normalized truncated energies have variance of order log Y in an alias-free window, and the full normalized energies also have unbounded variance. Neither conclusion rules out concentration in probability with rare large spikes.

## Exact ratio decomposition

Fix a>1/2, primitive nonprincipal characters modulo a prime q, and take Y<=q^(1/2-epsilon) tending to infinity. Define E_Y^(N) to be the first Y critical innovation energies with each number tail truncated at N=floor(q^(1/2-epsilon/2)). The innovation prefactor squared is i^(2a)-(i-1)^(2a); summing it up to min(Y,n,m) telescopes. For coprime d,e the coefficient of chi(d) conjugate chi(e) is
\[
C_{d,e}=\frac{\mu(d)\mu(e)}{(de)^{a+1/2}}
 \sum_{\substack{k\le N/\max(d,e)\\(k,de)=1}}
 \frac{\mu(k)^2\min(Y,k\min(d,e))^{2a}}{k^{2a+1}}.
\]
For fixed d,e, C_(d,e)/log Y tends to
\[
c_{d,e}=\frac{\mu(d)\mu(e)\kappa(de)}{\sqrt{de}}
 \left(\frac{\min(d,e)}{\max(d,e)}\right)^a,\quad
\kappa(D)=\frac1{\zeta(2)}\prod_{p\mid D}\frac p{p+1}.
\]
These limits follow by partial summation of the squarefree count with fixed coprimality exclusions. The earlier numeric replay verified the finite decomposition only, not the withdrawn convergence step.

## Corrected second-moment result

For truncated packets average first over all characters. Ratios with d,e<=N are orthogonal because N^2<q. For d<=e, an upper bound for |C_(d,e)|/log Y is
\[
O_a\big(d^{a-1/2}e^{-a-1/2}\min(1,(Y/d)^{2a})\big).
\]
This follows by splitting the k sum at Y/d and using harmonic summation below and an integral bound above. Summing its square first over e>=d gives O_a((1/d)min(1,(Y/d)^{4a})); summing over d gives O_a(log Y).

For the lower bound use dyadic rectangles X<=d,e<2X, X<=Y^(1/4). A positive fraction of their pairs have d,e squarefree and coprime, and kappa(de) bounded below by a positive absolute constant. Indeed the finite local squarefree/coprime density tends to the positive product of 1-3/p^2+2/p^3, while the effects of primes above a cutoff are o_cutoff(1) by the square-divisor union bound. The average of sum_{p|de}1/p is bounded, so discarding a sufficiently high value still leaves a positive fraction, on which kappa(de) is bounded below. Uniformly on these pairs, the elementary count of squarefree integers coprime to D=de up to x is kappa(D)x+O(tau(D)sqrt x), by square-divisor inversion and inclusion-exclusion. Thus on Y^(1/2)<=k<=Y^(3/4)/2 the k sum produces a harmonic factor bounded below by a constant times log Y. This range lies below both caps Y/min(d,e) and N/max(d,e) for large Y. The divisor bound controls the error uniformly. Summing over each dyadic rectangle gives a positive constant to the variance since every squared coefficient is at least a constant times X^-2. This proves the logarithmic lower bound. The principal-character removal costs o(1) at this scale: its normalized squared energy is at most O_a(Y^2/(q log^2Y)) after dividing by the number of characters, and Y<=q^(1/2-epsilon).

For full (untruncated) packets, the discarded tail's expected energy is
O_a(Y^(2a)(N^-2a+q^-a-1/2 N^(1/2-a)))=o(1)
by diagonal and congruence-collision bounds. Hence full and truncated normalized energies differ by o(1) in mean absolute value. This does not transfer their variance directly. It transfers each fixed bounded ratio moment, however, and Bessel's inequality on increasingly large *fixed* ratio banks then forces divergence of the full normalized variance. No rate for the full variance and no distributional limit are asserted.

## A finite positive object survives

For any finite set P of primes, the limiting ratio coefficients supported on P are the Fourier coefficients of the nonnegative function
\[
\frac1{\zeta(2)}\int_{\mathbb R}
 \frac{a\,dt}{\pi(a^2+t^2)}
 \prod_{p\in P}\left(1-\frac{2\sqrt p}{p+1}\operatorname{Re}(U_p p^{it})\right).
\]
Here U_p are independent uniform unit-circle variables. Expanding the product and taking the Cauchy Fourier transform gives the coefficients above. As the prime bank grows this is a positive mean-preserving martingale under Haar prime phases. It is not bounded in L2 by the logarithmic ratio obstruction, and no identification of its almost-sure limit with the conductor energy law is claimed.
