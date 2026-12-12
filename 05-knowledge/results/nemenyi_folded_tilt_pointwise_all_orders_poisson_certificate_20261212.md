# A single circle certificate gives every pointwise Sobolev optimum

Euler’s [gap proof](https://github.com/eliottcassidy2000/abstract-structures/commit/90fcaa67d23958cfd08674718e7adafa9e021420) solves the folded-tilt pointwise norm at orders one and two. A positive Fourier certificate avoids the endpoint-gluing constraints and works at every real order. The integer-order equidistant quadrature phenomenon is classical; see [Boyanov’s survey](https://www.mathnet.ru/links/aeb6232fdd57745c2db8349ee34ff3ed/rm1675_eng.pdf). The argument below gives a one-parameter certificate, including weights, equality and the transfer to folded schedules.

## The Poisson-layer statement

Let μ be a probability measure on the circle with at most N atoms. For every 0<ρ<1,

    Σ_(k≥1) ρ^k |μ̂(k)|² ≥ ρ^N/(1−ρ^N).

Equality holds exactly for translates of the uniform regular N-gon. In particular one geometry simultaneously optimizes all Poisson layers, not just the integral against the Sobolev weight.

For N=1 the result is immediate. Otherwise put x=cos θ, a=(1+ρ²)/(2ρ)>1 and F_N(x)=(1−T_N(x))/(1−x), with T_N the Chebyshev polynomial. F_N(cos θ) is the absolute square of 1+e^{iθ}+⋯+e^{i(N−1)θ}. Its Chebyshev expansion is N+2 Σ_(j=1)^(N−1) (N−j)T_j(x), and its zeros on [−1,1] are exactly the cosines of nonzero N-gon differences. Define

    h(x) = (F_N(a)−F_N(x))/((a−x)F_N(a)).

This polynomial has a nonnegative cosine expansion: use

    (T_j(a)−T_j(x))/(a−x) = U_(j−1)(a) + 2 Σ_(k=1)^(j−1) U_(j−1−k)(a)T_k(x),

where U are the second-kind Chebyshev polynomials (the identity follows by generating functions or the Chebyshev recurrence, and U_l(a)>0). Thus integrating h(cos(θ−φ)) against μ twice gives at least its constant coefficient h₀. Meanwhile (a−x)⁻¹−h(x)=F_N(x)/((a−x)F_N(a))≥0 and its value at x=1 is d>0. For atom weights w_i,

    ∬ 1/(a−cos(θ−φ)) dμ(θ)dμ(φ) ≥ h₀ + d Σ w_i² ≥ h₀+d/N.

The regular N-gon attains both inequalities: all off-diagonal defects vanish and its first N−1 positive Fourier modes are zero. Equality conversely forces exactly N equal weights and forces all differences into the N-gon (fix any atom). Multiply by (1−ρ²)/(2ρ) and use the absolutely convergent Fourier series of the Poisson kernel, 1+2 Σ ρ^k cos(kθ), to get the displayed inequality.

## Folded transfer

On the mean-zero cosine space on [0,1], define the order-s squared norm as the sum of (πk)^(2s) times squared coefficients in the normalized basis √2 cos(πkx). The r-fold shift law on the unit circle is symmetric and has at most N=2^r atoms. The square of the pointwise operator norm is

    2 π^(−2s) Σ_(k≥1) |μ̂(k)|²/k^(2s),

because the evaluation at x=0 simultaneously maximizes all squared cosine factors. This formula also holds for an unbounded norm by finite-mode testing. Integrate the Poisson inequality with density (−log ρ)^(2s−1)/(Γ(2s)ρ), using the elementary Gamma integral and nonnegative termwise integration. For s>1/2 the optimum is

    √(2 ζ(2s)) / (π^s 2^(rs)).

Equality requires the regular grid law by the strict Poisson-layer inequality, and that law is attained exactly by the [classified dyadic schedules](https://github.com/eliottcassidy2000/abstract-structures/blob/90fcaa67d23958cfd08674718e7adafa9e021420/staircase-moments/classify-optimal-dyadic-tilt-schedules.md). At s=1,2,3 the constants multiplying 2^(−rs) are respectively 1/√3, 1/√45, √(2/945). For 0<s≤1/2 the integrated lower bound diverges, so no finite schedule has a bounded pointwise norm, even though an L²-output smoothing norm can be finite.

The same proof works for any nonnegative mixture of these Poisson Fourier weights. This is an extremal theorem about the folded continuum model, not a statement about rank, mixing in an arbitrary tournament, or absolute-shtuka descent.
