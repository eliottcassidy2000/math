# The exact maximizing starts have the endpoint large-deviation rate

For the #367/#935 powerful-block ratio R_k=Q_k/P_k, let C_k=max R_k and take n uniform modulo W_k=∏_(p<k)p². Then
```
Pr(R_k=C_k)=exp(−(I_*+o(1)) k/log k),
I_* = ∫_0^1 −log{1/x} dx = Σ_(j≥1) log(1+1/j)/j ≈ 1.257746887.
```
Here values at reciprocal-integer points in the integral do not matter. This is the **single maximal value**, not a neighborhood of that value. The constant equals the top endpoint of [Gauss's large-deviation rate](https://github.com/eliottcassidy2000/math/blob/cb4279e60ec73867324937eae07faf36e1cdceba/research/gauss-erdos-powerful-conversion-large-deviations.md), but the LDP alone does not give a point probability at the endpoint. The same exact-maximizer probability asymptotic holds in an actual interval [N,2N] if k→∞ and k≤(1/2−ε)log N.

## Price the stages that actually maximize each prime

From the [sharp marked conversion](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md) all local maxima must occur simultaneously, and they are CRT independent. Let A_p=ceil(k/p), and let r_p={k/p} except that r_p=1 if p|k. For p>k^(2/3) we have A_p<p for large k. To reach the local maximum A_p one must first see A_p multiples of p, which has probability r_p, and then none of their consecutive quotients can vanish modulo p. Conditional on the first condition the phase of those quotients is uniform mod p, so the second probability is exactly 1−A_p/p. This argument includes p>k/2: in that case the maximizing class needs both available multiples. Therefore
```
−log Pr(R_k=C_k) = Σ_(k^(2/3)<p<k) (−log r_p) + O(k^(2/3)+k^(1/3)+log k).
```
Indeed at the smaller primes a maximizing residue is available among p² possibilities, contributing at most 2Σ log p=O(k^(2/3)), while the sum of −log(1−A_p/p) above the cutoff is O(k∑_(p>k^(2/3)) p^(−2)+∑_(p≤k)1/p), bounded by the displayed error even without a sharp prime estimate.

## Uniformly control primes landing close to a missed extra multiple

The logarithmic singularity of −log r_p is the key issue. In a dyadic interval P≤p<2P with P≥k^(2/3)/2, imposing 0<{k/p}<v puts p in O(k/P) intervals, one per integer quotient, of length O(v P²/k). For k^(−1/12)≤v≤1, enlarge each interval to a common upper-bound length if needed. That length is at least of order k^(1/4), and the [Brun–Titchmarsh interval bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) gives O(v P/log k) primes in all of them together. Sum over the dyadic intervals to get O(v k/log k) primes. For v<k^(−1/12), the trivial integer count at v=k^(−1/12) is O(k^(11/12)+k^(1/3) log k), and a nonzero fractional part is at least 1/p≥1/k. Their entire contribution multiplied by log k is o(k/log k).

Consequently the omitted log tail above height T costs at most O((T+1)e^(−T)k/log k)+o(k/log k), by summing or integrating the threshold counts. At fixed T the bounded truncated function of p/k is Riemann integrable; the PNT gives its integral as the normalized sum. Let T grow. Changing variables u=1/x and integrating by parts on u∈[j,j+1] gives
```
∫_0^1 −log{1/x} dx
= Σ_(j≥1) ∫_0^1 [−log v]/(j+v)² dv
= Σ_(j≥1) log(1+1/j)/j .
```
At the upper endpoint of the earlier Legendre transform, the logarithmic integrand remaining as the tilt tends to +∞ is exactly −log r(x); monotone convergence gives the same I_*. The new step is the discrete uniform-integrability bound, which allows that endpoint to be realized by exact maximal registers rather than just by neighborhoods. Finally W_k=exp((2+o(1))k), so under the stated empirical width restriction the CRT sampling discrepancy is exponentially smaller than exp(−I_* k/log k).

Archive bridges: the [named CRT wheel](https://github.com/eliottcassidy2000/math/blob/836991d4c5e21e1fd74636841a68ac0841beb786/research/erdos-powerful-block-growing-marked-residue-law.md) records local maxima on their common start; the [logarithmic fluctuation comparison](https://github.com/eliottcassidy2000/math/blob/304874c984dd508ed5d1507b5a0baedbe6aef9d3/research/koizumi-domino-logarithmic-fluctuation-covariance.md) shows why a limiting law alone cannot handle singular log tests; the [critical discrete wheel switch](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) prices one residue click before taking the limit. Here that click is r_p, the chance of obtaining the last available p-multiple.
