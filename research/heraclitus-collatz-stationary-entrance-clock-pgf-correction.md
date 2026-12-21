# The stationary Collatz entrance clock has a sharp anti-clustering correction

[Riemann's infinite-time escape correction](https://github.com/eliottcassidy2000/math/blob/d8511618b04d2b4de1404c229251d59119075172/research/riemann-collatz-small-wall-logarithmic-second-order.md) and [Shannon's frozen Pell spacing deficit](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md) suggest looking directly at the *finite-time* Collatz entrance clock. Here one can sum the correction over all factorial moments and get a probability generating function, not just an asymptotic for initial survival.

In the stationary fair affine chain, count entrances from X>b to X≤b in n ticks. Let (N) be this count, (p=F(b)/2), (lambda=np), and (M=1+lfloorlog_2(1/(2b))floor). For bounded (lambda) and (z) in any fixed complex compact set, uniformly in the dyadic phase of (b),
```
 E[z^N] = exp(λ(z−1)) · [1 − λ p M (z−1)^2] + O(p).
```
In particular Var N = λ−2λp log₂(1/b)+O(p). For each fixed k≥0, if πλ(k) is the Poisson mass and zero for k<0, the probability at k has correction −λpM [πλ(k−2)−2πλ(k−1)+πλ(k)]+O(p). The no-entrance probability is e^(−λ)(1−λpM)+O(p). The correction concerns the unconditioned stationary clock at a finite scaled horizon. It does not by itself justify interchanging the limits needed for the infinite-time escape exponent.

## Exact prohibited lags and summable late errors

Use the [raw-bit entrance certificate](https://github.com/eliottcassidy2000/math/blob/14337e11251163e005991e74a2d387e803d9be7d/research/heraclitus-collatz-small-wall-sharp-entrance-escape-rate.md): an entrance is a height in I=(u,2u], u=2^(M−1)b∈(1/4,1/2], followed by M E bits. No two entrances can have lag h≤M, because the required all-even suffix for the later one would take a state already below the wall monotonically downward, without a fresh entrance.

Given any prior history that ends in an entrance, the post-entrance height lies in (0,b]. For a later lag h>M, let k=h−M. Its conditional entrance probability is 2^(−M) times the probability the state k steps ahead lies in I. The estimate
```
 |P_x(X_k∈I)−P_stationary(X∈I)| ≤ C(k+1)θ^k,    0≤x≤b
```
holds uniformly for some θ<1. To see this, couple from x and from an independent stationary height using the same bits; the square-root moment of their displacement is O(ρ₀^k) for ρ₀=E√A<1. The stationary concentration at scale δ is O(δ log(1/δ)), as in the fixed-odd-count argument of [Erdős's quantitative proof](https://github.com/eliottcassidy2000/math/blob/91b9ca0ef21f5f623ec260961e06789d7fcef7d3/research/erdos-collatz-small-wall-leading-dyadic-escape-profile.md#quantitative-refinement-the-remainder-is-ob-log1b). Indeed condition on the height j ticks back. With fixed odd count the affine multiplier is common and the offsets distinguish parity words modulo 2^j. They are spaced at least 2^(−j). Choose j at scale log₂(1/δ) and sum over j+1 odd counts. A coupling tolerance δ=ρ₀^k now gives the displayed bound, including the two endpoints of I.

Since p is comparable to 2^(−M), the conditional probability at the next admissible lag is p plus an error O(p f(k)), for a bounded summable f independent of b. This remains true when conditioning on any earlier entrances, by averaging over possible heights at the last entrance. It is stronger than convergence of an unmarked total count.

## Summing the expansion

For r≥2, write E binom(N,r) as a sum over increasing tuples of times. Only tuples with all adjacent gaps >M contribute. For these, the product of the conditional probabilities differs from p^r by at most p^r C^r times the sum of f(h−M) over adjacent gaps; this follows by telescoping products and the uniform one-step relative bound. For fixed adjacent position and fixed lag, deleting one endpoint bounds the number of tuples by binom(n,r−1). The total error at order r is therefore bounded by
```
 p (r−1) C₁^r λ^(r−1)/(r−1)! .
```
It is summable against |z−1|^r on any fixed compact set, so it contributes O(p) to the generating function.

The surviving spacing count is binom(n−(r−1)M,r), with zero for impossible tuples. Multiply by p^r and expand the product of factors 1−[((r−1)M+j)/n], 0≤j<r. Its first correction is −r(r−1)M/n; the ordinary falling-factorial correction −r(r−1)/(2n) contributes O(p) after summing. The remainder in the product is bounded by a constant times r^4(M+1)^2/n²: if all factors are nonnegative this is the elementary second Bonferroni bound; if a factor is nonpositive the spacing count is zero and the same bound follows since the sum of factor deficits is at least one. For λ bounded away from zero this remainder sums to O(p²(M+1)²)=o(p). For small λ use the same coefficient estimate directly: each r≥2 contributes λ^r/n²=λ^(r−2)p², and the remaining factorial series stays bounded. Finally the identity E z^N=Σ E binom(N,r)(z−1)^r yields the formula, with the coefficient −λpM(z−1)^2. Cauchy's formula gives the stated fixed probability and moment consequences; M=log₂(1/b)+O(1).
