# The leading discrepancy profile for two and three real powers

A consequence of [Wang, Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1), not an extension of its exponent range. Keep the paper's dyadic block N<n≤2N. Write e(x)=exp(2πix), S(h)=Σ_(N<n≤2N)e(α h n^θ), µ_N for the uniform measure on the block modulo one, and D_k for the interval discrepancy of µ_N^{*k}. Let k=2 or 3 and 0<θ<43/117, α>0 fixed. Put a=αN^θ, b=α(2N)^θ, c=2^(1−θ), and
```
A_N(h) = (c e(hb) − e(ha))/(2π i αθ h), h≠0,
P_N(x) = Σ_(h≠0) A_N(h)^k e(−hx)/(−2π i h).
```
This is a real continuous periodic function. Then uniformly over all intervals I=[u,v) in [0,1],
```
N^(kθ)(µ_N^{*k}(I)−|I|) = P_N(v)−P_N(u) + o(1).
N^(kθ) D_k = osc(P_N) + o(1).
```
Unlike a two-sided order estimate, this gives the moving leading profile, a degree-(k+1) Bernoulli spline with k+1 endpoint combinations.

**Low frequencies.** For fixed h, sum-to-integral error is O_h(1+N^θ)=o(N^(1−θ)). Integrating the phase twice by parts gives main endpoint (c e(hb)−e(ha))N^(1−θ)/(2π i αθ h), with O_h(N^(1−2θ)) remainder. Thus N^θ S(h)/N=A_N(h)+o(1). Uniformly for 1≤h≤c₀N^(1−θ) with c₀ sufficiently small, the monotone phase derivative is between ≍hN^(θ−1) and 1/2, so the first-derivative exponential-sum bound gives |S(h)/N|≪N^(−θ)/h. This makes the k-th absolute-power Fourier tail divided by h from L to this threshold O(N^(−kθ)L^(−k)).

**High frequencies.** Take M=⌊N^(kθ+ε)⌋. On dyadic H above the first-derivative range, Wang's bound gives Σ_(H≤h<2H)|S(h)/N|²/h≪N^(−1)+N^(−2θ)/H²≪N^(−1). For k=2, its summed high tail is o(N^(−2θ)). For k=3, the second-derivative test for the phase α h t^θ gives
```
max_(h~H)|S(h)/N| ≪ H^(1/2)N^(θ/2−1) + H^(−1/2)N^(−θ/2).
```
Bound the first term by N^(2θ−1+ε/2) for H≤M and the second by N^(−θ/2). After the second-moment factor N^(−1), both are o(N^(−3θ)) with room for the O(log N) blocks, since θ<43/117<2/5. Empty high ranges cause no issue. Constants can depend on the fixed α and θ.

**Uniform interval conclusion.** The absolutely convergent series with nontrivial Fourier coefficients N^(−kθ)A_N(h)^k defines a continuous density after adding 1; it is positive for large N and bounded uniformly. Compare the two measures against the degree-M Selberg interval majorant and minorant. Their errors against the smooth density are O(1/M), and their nonzero coefficients are O(1/|h|) for 1≤|h|≤M. Fixed low frequencies agree to o(N^(−kθ)); the interval comparison above any fixed L then costs O(N^(−kθ)L^(−k))+o(N^(−kθ)) by the two tails, including the smooth model's absolutely summable tail. First let N grow and then L grow. Taking the largest absolute increment gives the oscillation.

**Subsequential constants.** Translating x by ka removes a from the oscillation. The remaining parameter δ=b−a modulo 1 runs through a dense set of limit points because α(2^θ−1)N^θ increases unboundedly with consecutive increments tending to zero. The profile series converges uniformly in (x,δ), so the limit-point set for normalized discrepancy is exactly the range of the continuous function δ↦osc(P_δ). Its minimum is positive: the h=1 coefficient has modulus bounded below using |c e(δ)−1|≥c−1. No claim is made as to the optimizers of the oscillation or a prime-supported analogue. In a prime version the crucial tests would be both the signed fixed-frequency boundary asymptotic and the weighted high-frequency second-moment bound; a moment bound alone gives no leading signed profile.
