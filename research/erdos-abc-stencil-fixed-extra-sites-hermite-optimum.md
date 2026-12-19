# Any fixed number of extra stencil sites: the eventual exact optimizer

[Euler's one-extra-site theorem](https://github.com/eliottcassidy2000/math/blob/77696805e49d28b34cd7d896ea2036451a7e8e43/research/erdos-abc-stencil-one-extra-site-optimal-budget.md) gives the exact minimum for every order t when one extra site is allowed. For each fixed integer s≥0, allow s extra sites: an integral stencil supported on 0,…,t+s, required to cancel through the first t logarithmic moments. Then **for all sufficiently large t depending on s the unique minimum-height stencils up to overall sign are**
```
(1−z)^t(1+z)^s .
```
Their weight per side is asymptotic to
```
2^(t+s−1) t^(−s/2) E|He_s(G)| ,
```
where G is a standard normal and He_s the probabilists' Hermite polynomial. Thus each available extra site buys a square-root height factor at fixed cancellation order, with an explicit nontrivial constant for the joint read. This concerns the cost in the [conditional abc reduction](https://github.com/eliottcassidy2000/math/blob/7ae2cbfceadbf81353875388a69fc4d59a93a434/research/erdos-367-935-abc-stencil-exact-height-budget.md), not higher cancellation order or an unconditional problem solution.

## Upper estimate and the quantized inverse

An admissible stencil is P=(1−z)^tQ, deg Q≤s, Q∈Z[z]. Divisibility follows by converting the t moments to the first t derivatives at z=1; integrality of Q follows from the constant term 1 of the divisor. Each side's weight is half the coefficient l¹ norm because P(1)=0. Use the candidate Q=(1+z)^s. Replace z by −z, giving (1+z)^t(1−z)^s. Let N=t+s, K∼Bin(N,1/2) and put
```
K_s(k)=[u^s](1−u)^k(1+u)^(N−k).
```
Choosing which s positions contribute a minus sign shows the candidate's k-th coefficient is binom(N,k) K_s(k)/binom(N,s). Under the fair independent signs model K_s(K) is the sum of products over all s-element subsets of the N signs. Distinct subsets are orthogonal, giving E K_s(K)²=binom(N,s). The candidate therefore has norm at most 2^N/sqrt(binom(N,s))=O_s(2^t t^(−s/2)).

For any minimizer, evaluate P on s+1 distinct points z_l=−exp(i l/sqrt(t)), 0≤l≤s (for s=0 the claim is immediate). At these points |1−z_l|^t≥c_s 2^t. Since evaluation on the unit circle is bounded by coefficient l¹ norm, |Q(z_l)|≤C_s t^(−s/2). Expand Q=Σ_(j=0)^s b_j(1+z)^j with integer b_j. The nodes sqrt(t)(1+z_l) tend to distinct limits −i l, so their fixed-size Vandermonde inverses are uniformly bounded for large t. Solving for the scaled coefficients gives |b_j|≤C'_s t^((j−s)/2). For every j<s this becomes less than one, forcing b_j=0 integrally. The nonzero coefficient b_s must then be +1 or −1 to minimize the norm. This is why a t-dependent choice of rounded weights cannot beat the candidate: the near-antipodal reads force exact zero on the earlier integer slots.

## Exact asymptotic constant

With G_N=(N−2K)/sqrt(N), the generating function for K_s(K)/N^(s/2), evaluated by replacing u with u/sqrt(N), tends in each fixed Taylor coefficient to exp(G u−u²/2): the linear term is G_N u, the quadratic term is −u²/2, and higher terms vanish in probability while G_N converges in law to G. Thus N^(s/2) K_s(K)/binom(N,s) converges in law to He_s(G). Its second moments are N^s/binom(N,s)→s!, so the first absolute moments converge by uniform integrability. Multiplying by 2^N and dividing by two gives the stated weight. At s=1 this recovers the asymptotic central binomial coefficient from Euler's all-t theorem. When n>0 the chosen stencil is a sum of shifted t-th log differences with nonnegative binomial weights, so the witness has nonzero gap of fixed sign and magnitude at most 2^s(t−1)! n^(−t).

The [exact marked Smith comparison](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) motivates forcing integer vanishings from increasingly precise near-diagonal reads; the [phase-coordinate Vandermonde read](https://github.com/eliottcassidy2000/math/blob/8c9009d691e83e385be10278e60723e382aed733/research/gilbreath-infinite-phase-ratio-sign-independent-rank-zero.md) separates which coordinates are detectable before taking limits; the [growing-width Gaussian seam](https://github.com/eliottcassidy2000/math/blob/e2abe13819ebb6a24773624e08344b0b8b4c3261/research/erdos-powerful-block-growing-width-typical-gaussian-seam.md) motivates calculating the marked Gaussian constant rather than fitting the square-root savings. The constant here is a Hermite moment, not the variance constant of the other problem.
