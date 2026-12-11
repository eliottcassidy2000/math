# The renormalized first phase response at the late Haar Collatz boundary

2026-12-11. Builds on [Gauss's quantitative phase flattening](gauss_collatz_haar_late_phase_quantitative_flattening_20261211.md) and Ramanujan's fixed-late normalization. The bounded-variation phase curve can have small-divisor losses in the uniform norm, but in a fixed smooth test topology it has an exact linear response, with all harmonic currents identified.

Use L=log 6, α=log 2/L, ε=θ−κ>0, and the late phase P_θ with its exact mean P̄_θ. Let the Fourier convention be e^(−2πijφ), set τ_j=2πj/L and λ_j=κ−iτ_j, and let Q be Ramanujan's critical reverse law of the letter ℓ and the perpetuity R=1/3+MR', where M=2^ℓ/6 and R' independent of ℓ. Let z denote the ordinary pole used there. Put

    h_j(ℓ)=Σ_(0≤o<ℓ) z^(−o) exp(2πij α o),
    N_j=E_Q[(1/3+MR')^(λ_j)−(MR')^(λ_j)],
    B_j=E_Q[h_j(ℓ)((1/3+MR')^(λ_j)−(MR')^(λ_j))],
    A_j=E_Q[h_j(ℓ) M^(λ_j)],
    K=lim_(θ↓κ) (θ−κ) J_θ >0,

where J_θ is the guarded total Mellin mass in the matching note. Then

    (P_θ/P̄_θ−1)/ε  →  T

in H^(−s) for every s>τ if ||jα||≥c|j|^(−τ). The limiting distribution has zero mean, and

    T_hat(j) = [κ L/(κ L−2πij)] [ A_j N_j/(1−E_Q M^(λ_j)) + B_j ] / K,
        j≠0.

In particular every fixed smooth phase probe of Sobolev order >τ has an O(ε) signed error with its explicit first-order coefficient. This is an iterated fixed-late model response, not a claim about uniform physical stopping-time scales, and it does not assume any particular harmonic is nonzero.

## Fixed harmonic and exact normalization

The periodizing kernel Ψ_θ of the matching note has Fourier j coefficient 1/(θ L−2πij), by integrating its explicit exponential over the unit interval. The circle mark oα−log R/L contributes exp(2πij α o) R^(−iτ_j) to that coefficient of the **translated** kernel. Thus before division by mean, its guarded harmonic factor is E_b[h_(j,θ)(ℓ)R^(θ−iτ_j)], with h_(j,θ) using b' in place of z. Split off R=1/3+MR'. The guarded moment is A_(j,θ) E_b R^(θ−iτ_j)+B_(j,θ), and the unguarded moment is N_(j,θ)/(1−E_b M^(θ−iτ_j)). The latter denominator is bounded away from zero at every fixed j≠0 by the consecutive lengths and irrational α.

The guard is uniformly bounded since b'>1. Each paired power difference is a derivative increment, bounded for fixed j by C_j(1+(MR')^ρ') with ρ'<κ. The distinct higher moment bound of the matching note yields uniform integrability, including for M under its exponentially tailed nearby parameter law. Thus each of A,B,N converges to the displayed critical expression; for A separately the exponential tail of the length has a fixed margin at this tilt since b'→z is strictly inside its analytic radius. Normalize by P̄_θ=J_θ/(θL) and εJ_θ→K to obtain the harmonic formula.

## Better function topology than termwise worst-case

Gauss's denominator and numerator estimates plus the extra kernel factor give the uniform domination

    |[((P_θ/P̄_θ−1)/ε)_hat](j)| ≪ 1/(ε+||jα||) ≤ 1/||jα||.

For J≤|j|<2J, distances of the points {jα} from each other and from zero are at least c'(J)^(-τ) under the stated Diophantine hypothesis. Ranking the distances to zero gives Σ_(J≤|j|<2J)||jα||^(−2)≪J^(2τ). Thus the uniform dyadic H^(−s) square tail is summable for s>τ, not only for s>τ+1/2 as individual coefficient bounds would give. Dominated tails and convergence on each finite set prove the stated strong Sobolev convergence. Matveev supplies some finite τ for the given log ratio as in Gauss's note. No stronger Diophantine conjecture is required.
