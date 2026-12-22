# Repeated-110 cooling: a genuinely discontinuous arithmetic prefactor and its atomic Fourier law
2026-12-22. This extends the phase-resolved binomial/ballot law of the repeated-110 cylinder. It describes normalized measure of residue cylinders only, conditional on the forced 001 suffix; it neither selects a fixed positive multiplier nor proves Collatz.

Put a=log₂3, b=2a−3, p=(1−b)/a=4/a−2, θ=log(p/(1−p)), I=D(p||1/2). The free suffix after forced 001 has N=k−3 bits, barrier h=bk−3+a, and p_k=(N−h)/(aN)=(pk−1)/(k−3), d_k=ceil(pk)−pk. For independent Bernoulli(p) bits B_j define S_t=t−aΣ_{j≤t}B_j, and M=−min_{t≥0}S_t≥0. Its positive drift b guarantees that M is attained at finite time a.s. Write Ψ(g)=P(M≤g).

## 1. Normalize the cylinder law
If Q_k is uncooled residue-cylinder mass at total time 4k within this marked bank, the known coefficient-first-hit filter represents it by a fair free-word barrier event. Conditional on free terminal count ceil(Np_k)+u, u≥0, reversal gives a bridge with floor −a(d_k+u). Its first L bits can be coupled to iid Bernoulli(p) in total variation O((L²+L(1+u))/N). In the truncated range u,L=O(log N), the probability of a first breach after L is exponentially small in L uniformly in phase: sampling without replacement with odd fraction p+O(log N/N) has the same exponential Chernoff upper bound as iid (the exponential moment is an elementary symmetric average bounded by the corresponding power of the arithmetic mean). The floor is nonpositive, so a union bound over times≥L suffices. The binomial endpoint tail is geometrically summable uniformly, and Stirling on the retained u-window gives
Q_k = exp(−N D(p_k||1/2))/sqrt(2πN p(1−p)) [F(d_k)+O(log²N/N)],
F(d)=Σ_{u≥0}exp(−θ(d+u)) Ψ(a(d+u)), 0≤d<1.
In particular the fully k-normalized prefactor is
sqrt(k) exp(kI) Q_k = K F(d_k)+o(1),
K= exp(3I−θ(3p−1))/sqrt(2πp(1−p)).
This calculation is conditional only on the established exact coefficient height filter on this banking window; no billion-step claim is needed.

## 2. A single asymptotic constant does not exist
M is purely atomic: the walk has positive drift and the attained minimum has the value ar−t for some time t and odd count r. Distinct pairs give distinct values since a is irrational; M=0 has positive atom Ψ(0) (forcing many initial even bits, then a Chernoff union bound, proves positivity). No M=aℓ for positive integer ℓ, since a(r−ℓ)=t would imply t=0,r=0.

The series F is bounded, right-continuous, Riemann-integrable on [0,1], and its only jumps are countably many inherited atomic jumps (the tail geometric is uniform). At the phase seam the jump is EXACT:
F(0)−F(1−)=Ψ(0)>0.
Since p=4/a−2 is irrational, d_k is equidistributed by the elementary Fourier geometric-sum test. Approaching 0 from above and 1 from below along subsequences yields unequal limits of normalized mass, separated by KΨ(0). Thus even at the sharp k^(−1/2) scale there is no single asymptotic constant. The oscillation is arithmetic, not statistical noise in finite tests.

## 3. Exact phase Fourier spectrum and jump measure
Periodize F. For integer m set λ_m=θ+2πim. Splitting the positive real integral into unit cells and then integrating the cumulative distribution gives
Fhat(m)=∫₀¹F(d)e^(−2πim d) dd
       =∫₀∞e^(−λ_m x)Ψ(ax) dx
       = E exp(−λ_m M/a) / λ_m.
In particular the Cesàro average of sqrt(k) exp(kI) Q_k is
K E exp(−θM/a)/θ.
This is an exact mean over the actual sequence of cylinder bank scales, not a fitted constant.

For an explicit jump law define d_t=frac(−t/a), t=0,1,..., and J_t the jump at phase d_t, with d_0=0. All d_t distinct by irrationality. The event M=ar−t>0 has unique minimum time t. Reverse the first t steps: the prefix strictly stays negative, terminal odd count r, then the future walk from the minimum stays nonnegative independently with probability Ψ(0). Let N_{t,r} count binary words of length t, r odds, with every nonempty initial partial sum strictly negative. Hence
P(M=ar−t)=Ψ(0) p^r (1−p)^(t−r) N_{t,r}.
Every atom of time t contributes to the SAME phase d_t. Because p e^(−θ)=1−p, the total jump is
J_t= Ψ(0) [2(1−p) exp(θ/a)]^t P_{1/2}(S_j<0 for every 1≤j≤t),
including J_0=Ψ(0).
The bracket per step exceeds 1, but the fair negative-ballot probability decays; directly J_t≤P_p(S_t<0)≤exp(−t D(1/a||p)) for t≥1. Thus the jumps are absolutely summable. As a periodic distribution,
F' + θF = Σ_{t≥0} J_t δ_{d_t}.
One proof is termwise integration by parts in the unit-cell representation, including the endpoint seam. In particular Fhat(m)=(Σ J_t e^(−2πim d_t))/(θ+2πim). The numerator at m=0 is E exp(−θM/a). Along the denominators of irrational approximants to 1/a, the phase factors for each fixed t tend to1; dominated convergence gives (θ+2πim)Fhat(m)→E exp(−θM/a). This proves a sharp 1/|m| harmonic subsequence rather than a smooth phase modulation.

This is a renewal law for a growing deterministic arithmetic clock: the current phase is the actual irrational rotation d_k, and first-minimum times create its atomic jump alphabet. It cannot itself force a repeated-prefix or a fixed integer orbit to descend.

## 4. Numerical replay (not an exact floating-point certificate)
a≈1.584962500721156, p≈.523719014285830, θ≈.09494732202664, I≈.001125605670184, K≈.759178830454.
A forward DP for nonnegative prefixes gives Ψ(0)≈.239258369143. A DP for strictly negative prefixes gives E exp(−θM/a)≈.918619396296 by the atom decomposition. Consequently mean normalized mass ≈7.345087613 and the phase-seam jump ≈.181639889. The analytic horizon error bound at L=1800 is exp(−(L+1)D(1/a||p))/(1−exp(−D(1/a||p)))≈2.22e−17 (floating-point roundoff separately unverified). DP pseudocode:
- initialize positive[0]=negative[0]=1, weighted=1;
- at time t set next_p[r]=(1−p)positive[r]+p positive[r−1] if t−ar>0, else 0;
- next_n similarly from negative but keep precisely t−ar<0;
- add next_n[r] exp(−θ(r−t/a)) to weighted;
- Ψ_L(0)=sum positive; estimate E exp(−θM/a)=Ψ_L(0)·weighted.
Strict vs weak at nonzero times is immaterial by irrationality.

## 5. Three archive splices
- [Berggren shell irrational rotation and bounded remainder](https://github.com/eliottcassidy2000/math/commit/e6342efa92fee2bba357147f17c5f2640ad6dbd5): here the circle is exact d_k, with a distribution-valued jump observable rather than a binary chamber.
- [Signed resonance correction Riesz/theta](https://github.com/eliottcassidy2000/math/commit/e2a6750d4bec0c5a619120e936a5dd074db1d1b5): the 1/m Fourier decay is again literal; the atomic clock gives the sharp subsequence.
- [Marked-spine first-passage residual overshoot](https://github.com/eliottcassidy2000/math/commit/00a7a1f1eabeb8df74b460ff9719223df0121871): retaining the overshoot transform yields the precise phase observable, rather than only the exponential rate.

The earlier first-hit and ballot developments of Euler, Hardy and Parmenides supply the bank and scale; this result extracts its exact arithmetic phase distribution and a nonconstant prefactor.
