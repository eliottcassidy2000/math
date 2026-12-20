# The cycle parity clock has an exact joint length/time crossover

The [finite cycle density](https://github.com/eliottcassidy2000/math/blob/f43c38ee88d4bc0412feb2bc6d4da1c12b2374db/research/gilbreath-cycle-parity-mixing-hexagon-versus-full-three-chart.md) sums the two edge lifts of every vertex parity. Here the cycle length L may grow with the number of repeated charts. Let η be the common signed edge-bit bias, η→0, and suppose Lη²→t with 0≤t<∞. Then the total variation from uniform on even vertex masks converges to
```
(1/2) E | exp(−t/2) cosh(sqrt(t) Z) − 1 |,    Z standard normal.
```
In particular there is a nonzero limiting profile when L grows like 3^(2k) for the symmetrized hexagon and like 3^(6k) for the full three-name chart. The [fixed hexagon](https://github.com/eliottcassidy2000/math/blob/82268dfb750ca11678cd4a8ad22a5b994bec66a1/research/euler-permutation-parity-hexagon-masking-law.md) is not assigned either bias without first specifying which cut it reads.

## Proof and explicit profile

Under uniform edge bits put S_L=sum of L independent Rademachers. The exact density of the even vertex mask is the random variable
```
g_L=(1−η²)^(L/2) cosh(atanh(η) S_L).
```
This rewrites the two-lift product. By the central limit theorem S_L/sqrt(L) converges in distribution to Z, and atanh(η) sqrt(L) tends in magnitude to sqrt(t). Thus g_L converges to g=exp(−t/2)cosh(sqrt(t)Z). Uniform integrability is automatic: expanding the square of the two-lift product gives E[g_L²]=((1+η²)^L+(1−η²)^L)/2, bounded for finite t. Therefore E|g_L−1| converges as claimed.

For t>0 set a=arcosh(exp(t/2))/sqrt(t) and let Φ be the Gaussian distribution function. The limiting variation equals
```
Φ(sqrt(t)−a)+Φ(−sqrt(t)−a)−2Φ(−a).
```
Indeed g>1 exactly when |Z|>a, and tilting the Gaussian law by g produces the equally weighted mixture of N(−sqrt(t),1) and N(sqrt(t),1). For t↓0 the variation is t/√(2πe)+O(t²), matching the large-L leading coefficient of the fixed-length law. At the other extreme, if η→0 and Lη²→∞, the variation tends to one: the event |S_L|>L|η|/2 has probability at most 4/(Lη²) under uniform edge bits and probability at least 1−4/(Lη²) under the mixture of the two biased edge laws. This event is invariant under the global flip, so it is directly measurable on the vertex parity chart.

The mark that matters is the unresolved sign of the lift: the limiting law is a symmetric Gaussian mixture, not a single displaced Gaussian. This is a finite repair mixing result and an asymptotic of that model, not a claim about prime adjacency.