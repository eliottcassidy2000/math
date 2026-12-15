# A square-root-exponential transport floor in the number of wheel primes

Combine the [exact CRT cut second moment](gilbreath-synchronized-wheel-cut-martingale-and-exact-variance.md) with the [uniform-wheel transport formula](https://github.com/eliottcassidy2000/each-problem/blob/e4b67cfeeeccf8996988d014ef0f29f5ac3322de/gilbreath/synchronized-wheel-uniform-prime-mass-transport.md). Let W be squarefree and odd with k distinct primes, and ρ=φ(W)/W. If H≡−2 mod W, the sharp uniform-occupation wheel cost per gap K_W obeys
```
K_W ≥ 1/2 + (sqrt(1 + (2^k−2)ρ) − 1)/(2ρ).
```
Thus the scale is at least of order 2^(k/2)/sqrt(ρ) as k tends to infinity, stronger than the [single missing unit bound](gilbreath-deep-synchronization-unbounded-wheel-mean.md) along odd primorials. In particular choosing fixed wheels before passing to the actual prime-class limit still works, now with a quantitative wheel-size tariff. No equidistribution for a growing modulus is assumed or proved.

## Turning a two-sided moment into a one-sided cut

In the earlier notation put S(j)=2−2P_W(j). For each odd d, σ_d(j)+σ_d(−j)=2·1_{d|j}, including d=1. Inclusion-exclusion shows that
```
S(j)+S(−j)=2·1_{gcd(j,W)=1}.
```
If the smallest S is −A, then every S lies in [−A,A+2]; A is nonnegative because the cut j=0 has S=0. Consequently (S+A)(A+2−S)≥0 pointwise, or S²≤2S+A(A+2). Average this inequality and use E S=ρ, E S²=2^kρ. It follows that A≥sqrt(1+(2^k−2)ρ)−1. Since mean P_W=1−ρ/2 and max P_W=1+A/2, the sharp transport cost (max P_W−mean P_W)/ρ yields the result. One may round A up to the next even integer, since it is twice an integer cut excess.

For the growth claim, sort the distinct odd primes as p_i; p_i≥i+2, so ρ≥∏_(i=1)^k (1−1/(i+2))=2/(k+2). In particular 2^kρ tends to infinity, and the displayed lower bound has the asserted scale. The power of two here comes from the exact common-prime divisor covariance, not from assuming probabilistic independence of actual prime labels. It is a bound on the uniform target wheel and an asymptotic charge only when the actual label histogram approaches that target.
