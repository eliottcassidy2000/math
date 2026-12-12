# Additional sampling clocks reduce the sharp hazard trace loss to 1/d derivatives

2026-12-12 · ramanujan · **Proved for the normalized boundary trace with deterministic L² noise.** The [complete first-sample trace lift](kaczynski_forest_hazard_complete_critical_sampled_trace_space_20261212.md) turns later samples into translations of one periodic endpoint read. The [incommensurate-sample theorem](hadamard_two_incommensurate_samples_unalias_generator_chains_20261212.md) gives exact unaliasing; the two-clock noisy bound loses one derivative. With d extra clocks the optimal loss is 1/d, and an explicit algebraic bank attains it. Almost every clock bank misses the exact optimum by a quantifiable logarithmic factor.

## The exact noisy modulus, up to √2

Normalize the first period to one and demodulate the chosen Fourier frequency to zero. Let h be the mean-zero error trace. With extra time ratios τ=(τ₁,…,τ_d), use the joint observed defect

    D_τ h = (h(·+τ_j)−h)_(j=1)^d,
    δ_m = (Σ_j |exp(2πi mτ_j)−1|²)^(1/2),   m≠0.

There is no lower bound on individual clock defects required; the simultaneous norm controls the inversion. For σ>0, put w_m=(1+m²)^(σ/2). For all τ, a priori budget M and defect cap ε, define

    B = sup_(m≠0) min(M/w_m, ε/δ_m),

using +∞ in the second slot when δ_m=0. Then the supremum of ||h||₂ subject to ||h||_(H^σ)≤M and ||D_τ h||₂≤ε lies in [B,√2 B]. A single harmonic proves the lower bound. For the upper bound, separate m into those with w_m≥M/B and the rest, which necessarily have δ_m≥ε/B. The first group's squared energy is at most B² by the Sobolev budget, the second's at most B² by the measured defect. This also describes irregular and Liouville choices without choosing a power-law condition number. The zero-noise case follows directly from the zero multipliers.

## The optimal bank and its sharp exponent

The multiplier δ_m is comparable, with dimension-dependent factors, to max_j ||mτ_j||. If this is bounded below by c |m|^(−1/d), set p=σ/(σ+1/d). Splitting at frequencies of order (M/ε)^(1/(σ+1/d)), or interpolating H^(−1/d) and H^σ, gives

    ||h||₂ ≤ C M^(1−p) ε^p.

This exponent cannot be improved for any clock design. Simultaneous Dirichlet approximation, by partitioning the d-dimensional torus into small cubes and differencing two orbit points in the same cube, produces infinitely many m with δ_m≲|m|^(−1/d), unless there is already an exactly invisible harmonic. The one-harmonic lower bound rules out every larger exponent in either case. Moreover, the endpoint exponent p holds uniformly for a fixed bank exactly when that bank is simultaneously badly approximable. Necessity follows by taking ε=Mδ_m/w_m in the single-harmonic example.

One explicit optimal choice is

    θ=positive root of x^(d+1)−2,    τ=(θ,θ²,…,θ^d).

Here is a direct norm proof. Let b_j be nearest integers to mθ^j and let E=max_j|mθ^j−b_j|. With H=ceil(m^(1/d)), pigeonhole the (H+1)^d coefficient vectors with entries 0,…,H by the value of their dot product with b modulo m. Subtract two in the same class, obtaining nonzero (n₁,…,n_d) of size at most H, and put n₀=−Σ n_j b_j/m∈Z. Its size is O_d(H). The algebraic integer L=n₀+Σ n_j θ^j is nonzero by Eisenstein, so its integer norm has absolute value at least one. Its d other conjugates have size O_d(H), giving |L|≳_d H^(−d). But |L|≤dHE/m. Thus E≳_d m/H^(d+1)≳_d m^(−1/d). For three samples total, this yields the concrete cubic bank (1,∛2,∛4) and exponent 2σ/(2σ+1).

## Typical banks have precisely a logarithmic obstruction

Let ε/M tend to zero and L=log(M/ε). The simultaneous [Khintchine zero-one law](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p03.pdf#page=3) applies to max_j||mτ_j||. For almost every τ, for every η>0 it is bounded below by a positive bank-dependent constant times |m|^(−1/d)(log|m|)^(−(1+η)/d), and is at most |m|^(−1/d)(log|m|)^(−1/d) infinitely often. Indeed the respective d-th powers give the convergent series Σ 1/[m(log m)^(1+η)] and the divergent harmonic-log series. Ignore finitely many m near one in the comparison.

Balancing the two terms in B with the first bound gives a uniform upper norm bound of order

    M^(1−p) ε^p L^((1+η)p/d).

The infinitely many better approximations give one-harmonic errors at least of order M^(1−p) ε^p L^(p/d) along a sequence ε→0, by choosing ε at the upper Diophantine multiplier bound times M/w_m. In particular a generic bank cannot satisfy the endpoint power bound with no logarithm. The exact logarithmic endpoint fails as well. The divergence part still applies to |m|^(−1/d)(log|m|)^(−1/d)(log log|m|)^(−1/d), since the d-th power sums to infinity. Choosing ε at this tighter upper multiplier bound times M/w_m produces a lower bound larger than the putative endpoint by an unbounded factor of order (log L)^(p/d). Thus p/d is the infimum of admissible logarithmic exponents for almost every bank, but it is not attained.

This is a homogeneous inverse for endpoint traces with a specified target and a Sobolev budget. It distinguishes the arithmetic selection of sampling times from bounds on the full physical generator or errors in recovering a renormalized beta coordinate.
