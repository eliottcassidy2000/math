# Functional Gaussian limit for the moving powerful-part conversion

Let R_k(n) be the #367/#935 overlap multiplier, and μ_k the exact residue-average of log R_k. Sample a start n uniformly from any interval of H positive integer starts, with k→∞ and k=H^{o(1)}. On each fixed compact interval [0,T], form the polygonal interpolation of
```
Y_k(j/k) = (log R_k(n+j) − μ_k)/sqrt(k log k).
```
Then Y_k converges weakly in C[0,T] to the continuous stationary Gaussian version of [Riemann's finite-dimensional field](https://github.com/eliottcassidy2000/math/blob/f1b720cd8c8c5897b3cf8b6fa3404e02624eb7ad/research/riemann-erdos-powerful-conversion-gaussian-field-local-roughness.md). The un-interpolated staircase has the same limit in the Skorokhod topology. This controls whole moving paths and continuous functionals such as the maximum, not the individual powerful parts.

## Only the two boundary strips can change a local count

Write C_p and B_p for the number of multiples of p and p² in a width-k window. The local exponent is E_p=(C_p−B_p)1_(C_p≥2), and its range has bounded diameter. For a shift of d sites with 1≤d≤k, condition on a uniform phase mod p². If E_p changes, one of the two length-d boundary strips contains a multiple of p or p². The probability is at most
```
min(1,2d/p+2d/p²).
```
No assumption about whether two hit addresses coincide is needed. On independent prime phases set X_p=log(p)(E_p(n+d)−E_p(n)); it is centered. Summing the variance bound by Chebyshev summation (or dyadic prime bins) with h=d/k gives
```
V := Σ E X_p² ≪ d log k (1+log(k/d)).
```
For p≤d the weighted count is O(d log k). For p>d use log²p≤log k log p and Σ_(d<p≤k)log(p)/p≪1+log(k/d). The fourth moment of the sum is at most 3V²+O((log k)² V): expand the fourth power using independence and |X_p|≪log k. Therefore for grid points at distance h∈[1/k,1],
```
E |Y_k(t+h)−Y_k(t)|⁴
 ≪ [h log(e/h)]² + (log k)/k · h log(e/h).
```
For every fixed 0<epsilon<1 this is O_epsilon(h^(2−epsilon)), because h≥1/k permits (log k)/k≪_epsilon h^(1−epsilon/2). At bounded distances above 1 use the two marginal moment bounds.

## Actual intervals and continuity

In the fourth-moment expansion each monomial involves at most four prime-square phases, with joint period at most k⁸. The expectation on any interval of H consecutive integers differs from the independent model by at most O(k⁸/H) times the sup norm of that monomial. The at most k⁴ terms and normalization thus give uniform error O(k^10 (log k)²/H), even for arbitrary positions of the two windows in [0,T]. This is smaller than k^(-3) under the width condition. The grid increment bounds therefore transfer unchanged at their claimed scale. The identical argument for every fixed moment of a finite linear combination transfers Riemann's finite-dimensional laws; compare the [single-window bounded-moment transfer](https://github.com/eliottcassidy2000/math/blob/a063c87b106147f9b46941c5623a1d8a397d4385/research/erdos-367-935-conversion-gaussian-fluctuations.md).

For separations below one mesh size, interpolate using the fractional length spent in each of at most two mesh cells. The fourth-moment bound for a fractional mesh segment of relative length theta is O(theta⁴ k^(−2+epsilon))≤O((theta/k)^(2−epsilon)). For larger separations compare with grid points and the two end pieces. Hence the same moment bound holds for all interpolated pairs. Kolmogorov's tightness criterion and the known finite-dimensional distributions prove the functional limit. The maximum mesh jump tends to zero in probability by a union bound over O_T(k) fourth moments of order k^(−2+epsilon); interpolation and the staircase are asymptotically equivalent.

## A pathwise consequence of the logarithmic roughness

The limiting Gaussian satisfies var(G(t+h)−G(t))~2|h|log(1/|h|). Its continuous version has, almost surely on compact intervals, modulus O(sqrt(delta) log(1/delta)). Indeed at dyadic spacing 2^(−m) each increment has variance O(m 2^(−m)). A Gaussian tail estimate and a union bound over O_T(2^m) adjacent increments show that exceeding C m 2^(−m/2) has summable probability for sufficiently large C. Chain on dyadic grids and sum over finer scales. Conversely at any fixed point the process is almost surely not locally 1/2-Hölder: for each candidate fixed Hölder constant, the probability that even a single scaled increment stays within it tends to zero as the lag tends to zero. A countable union over starting scales and constants proves the assertion. This is an upper modulus, not a matching lower bound for the uniform modulus.

The boundary-strip claim was checked over all phases on 5,281 boards: p in {2,3,5,7,11,13,17}, p+1≤k≤p+45 and 1≤d≤min(18,k). The archived [named first-crossing mark](https://github.com/eliottcassidy2000/math/blob/48ccec2cdab1b20330ab2e31fdcdfdc682596d7c/research/erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) is analogous only in the bookkeeping sense: keep the boundary addresses that can change before assigning a global clock. No Gilbreath or pointwise Erdős statement follows here.
