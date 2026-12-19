# Sharp omitted-label moments under independent thinning (Erdős #422)

The [fixed Poisson(2) ledger](https://github.com/eliottcassidy2000/each-problem/blob/42b9b3916f2ac01356aa690d7442ca93116dcd36/erdos-422/sharp-poisson-two-occupancy-moments-all-orders.md) gives sharp zero-occupancy bounds for the unthinned visit-count model. Here are both sharp bounds for every thinning rate: an occupancy with prescribed factorial moments 2^j through order m, thinned independently per visit with retention t, has prescribed factorial moments λ^j with λ=2t. The bounds below are sharp from the thinned moments alone, not necessarily in the smaller class of laws given as thinnings of an exact unthinned moment match. [The Hofstadter Q omission problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/422.lean) still requires actual occupancy moments and control of late visits.

Write S_d(λ)=Σ_(j=0)^d(−λ)^j/j!, and suppose m≥3. At a chosen order d≥2 define
```
B_d(λ) = S_d(λ)                                     if 0 ≤ λ ≤ 1,
B_d(λ) = S_d(λ) + (−1)^(d+1) 2(λ−1)λ^(d−1)/(d+1)!   if 1 ≤ λ ≤ 2.
```
For any nonnegative integer X with E[(X)_j]=λ^j through m, the infimum of P(X=0) is B_d(λ) for the largest odd d≤m; the supremum is B_d(λ) for the largest even d≤m. For λ>0 the endpoint of parity m is attained by the unique matching law supported on the corresponding certificate's zero set together with 0; the off-parity endpoint is not attained. At λ=0 both bounds are identically one. Example: with t=3/4 and five matching moments, the sharp range is [139/640,157/640), or 21.71875% through just below 24.53125%.

## Proof and quantitative certificate

For 0≤λ≤1 use the polynomial P_d(x)=∏_(r=1)^d(r−x)/r. At positive integers it has the required sign (nonpositive for odd d, nonnegative for even d). Its equality law has generating function Taylor_d[exp(λ(z−1))]; the coefficient at i≤d is λ^i S_(d−i)(λ)/i!, nonnegative by the alternating-series bounds. It has no mass above d, so the first omitted factorial moment is 0 instead of the prescribed positive λ^(d+1) when λ>0.

For 1≤λ≤2, use the same zero set as the unthinned proof: 1,…,d−2,d,d+1. The extremal generating function changes:
```
G_d(z) = Σ_(j=0)^d λ^j(z−1)^j/j! + 2(λ−1)λ^(d−1)(z−1)^(d+1)/(d+1)!.
```
It sums to one and matches through d. The coefficient at i≤d is (λ^i/i!) times C_(d−i), with
```
C_k = S_k(λ) + (−1)^(k+1) 2(λ−1)λ^(k−1)/(k+1)!.
```
Here C_0=2/λ−1≥0, C_1=0, C_2=(λ²−4λ+6)/6>0 and C_3=(2−λ)(λ²−3λ+6)/12≥0. For odd k≥5, S_k≥S_5(λ)≥S_5(2)=1/15 (differentiate S_5 and use the positive even Taylor bound); the correction is nonnegative. For even k≥4 the correction's magnitude is at most 2^k/(k+1)!≤2/15<e^(−2)≤S_k. The top coefficient is nonnegative because λ≥1. Thus the law is feasible, with the excluded i=d−1 carrying zero mass, and certifies the advertised expectation at zero. The first omitted factorial moment falls short by λ^(d−1)((λ−1)^2+1)>0.

At either branch, uniqueness on the permitted sites follows from the Vandermonde matrix. If the endpoint degree is d=m−1 and λ>0, equality is therefore impossible; approximation is possible. Mix the degree-d equality law with a positive amount η of Poisson(λ), add the remaining deficit in degree d+1 as a point mass at R divided by (R)_(d+1), and compensate the changes in degrees 0 through d at 0,1,…,d by triangular inversion. The compensations are O(1/R) and do not affect degree d+1, so positivity holds for R sufficiently large at fixed η. Send R→∞ then η→0.

The same certificate quantifies stability at every λ. The gap between the actual zero probability and the parity bound is the expectation of |P_d(X)| off the extremal support. For λ≤1, the smallest penalty off support is 1 (at d+1). For λ≥1, the first two possibilities are d−1 and d+2, with magnitudes 2/[d(d+1)] and (d−1)/3; beyond d+2 all factors grow. So a zero-frequency gap δ forces at most δ or d(d+1)δ/2 mass, respectively, outside the appropriate assumed extremal support. This gives a discrete readout of the shape of a fitted count histogram rather than just a missing fraction. Independent deletion of visits only interprets the varying parameter; none of these moment comparisons controls future first visits in Q.
