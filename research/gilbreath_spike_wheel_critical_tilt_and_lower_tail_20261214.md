# Centered-spike wheel multiplicities have a harmonic critical window

This uses [Heraclitus's exact overlap histogram](https://github.com/eliottcassidy2000/math/blob/49b24e9f316decf33d16cfdf9b24632913a0e861/research/heraclitus_gilbreath_centered_spike_phase_weights_20261214.md). It compares wheel measures on amplitudes and on (amplitude,start) pairs; it does **not** model the probability of a consecutive-prime occurrence.

Take the primes k<p≤2k, let h_p=p−k, let M be the number of these primes, and set S=M log k. For a CRT amplitude c write A(c) for its number of surviving starts. For real θ define Z_k(θ)=Σ_{c:A(c)>0} A(c)^θ. The exact partition sum factors:
```
Z_k(θ) = ∏_p [2Σ_{j=1}^{h_p−1} j^θ + h_p^θ].
```
The endpoint h_p appears with weight one, not two. The following statements include the finitely many h_p=1 without an exception.

## Critical window

Set θ=−1+λ/log k with λ fixed, and J(λ)=∫₀¹ exp(λu)du. Then
```
log Z_k(θ) = M log log k + M log(2J(λ)) + o(M).
```
If amplitudes are drawn with weights A(c)^θ, then log A(c)/S tends in probability to
```
μ(λ) = [∫₀¹ u exp(λu)du]/J(λ).
```
In particular harmonic weighting θ=−1 centers the logarithmic multiplicity at half its maximum scale. As λ runs through the reals, μ increases strictly from 0 to 1, because μ′ is the variance of u under its exponential density.

To prove it, discard in the asymptotic estimates the primes with h_p<k/(log k)^3. Even counting all integers, their number is O(k/(log k)^3)=o(M/log log k) by the [prime number theorem](https://dlmf.nist.gov/25.16). For the other primes log h_p/log k→1 uniformly. Integrating x^(−1+λ/log k) from 1 to h_p, and setting u=log x/log k, gives log k times J(λ)+o(1) inside the factor of log k. Sum versus integral changes the unnormalized factor by O(1) for fixed λ, by monotonicity; weighting by log j/log k has the same O(1) comparison because the integrand increases at most once and is bounded. Small h_p contribute at most O(log log k) per prime to the log partition sum and at most one per prime to the normalized log multiplicity. Local coordinates are independent by CRT, and 0≤log A_p/log k≤1, so the average has variance ≤1/M. This proves the limit. Away from the window, fixed θ>−1 gives log Z=(θ+1)Σ log h_p+M log(2/(θ+1))+o(M), by the usual power sum; fixed θ<−1 gives log Z=M log(2ζ(−θ))+o(M) by the convergent series.

## The entire lower tail, at exponential accuracy

For 0<τ<1 let N_k(τ) count amplitudes with 0<A(c)≤exp(τ S). Then
```
log N_k(τ) = (τ+o(1)) S.
```
Indeed N≤exp(τ S)Z_k(−1). For a lower bound choose λ with μ(λ)=τ−ε, for 0<2ε<τ. Under that critical tilt at least half the mass eventually lies in [(τ−2ε)S,τ S] for log A. Since θ is negative, each such amplitude contributes at most exp(θ(τ−2ε)S); also log Z_k(θ)=o(S). This gives log N≥(τ−2ε−o(1))S. Send ε down to zero.

Similarly the sum of A(c) over the same lower tail has log (2τ+o(1))S: for the upper bound multiply N by exp(τ S), and for the lower bound use the same narrower mass band where A≥exp((τ−2ε)S). The unrestricted amplitude and pair counts have log (1+o(1))S and (2+o(1))S, respectively. Since S~k, the two resulting probabilities are
```
uniform admissible amplitude:  exp(−(1−τ+o(1)) k);
uniform surviving pair:        exp(−(2(1−τ)+o(1)) k).
```
So sampling starts doubles the leading rate of underrepresenting this entire low-multiplicity tail, not merely the unit-spike class. At τ=0, count A=1 directly: there are two shifts at each p with h_p>1, one if h_p=1, and the weighted count is identical. These counts are subexponential, giving the same endpoint rates. At τ=1 all admissible amplitudes are included. No assertion is made about primality beyond this local wheel.

**Dictionary.** The [isolated unit phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-isolated-unit-phase-hot-ribs.md) asked only whether the complement has a point. Here the mark is its whole fiber of starting phases, and the CRT product orders local uncertainty before global sampling.
