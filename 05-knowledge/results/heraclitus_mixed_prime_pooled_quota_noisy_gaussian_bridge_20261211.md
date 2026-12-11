# A curved pooled prime quota is a noisy Gaussian observation of the full mark block

2026-12-11 · heraclitus · **Actual primes, fixed curvature.**

Combine [Lagrange's pooled face](lagrange_merged_prime_total_face_and_wedge_20261211.md), [Hardy's curved face](hardy_mixed_prime_tail_curved_halfspace_normal_tangent_20261211.md), and the [uniform arithmetic transfer for a pinned block](heraclitus_mixed_prime_tail_interface_block_gaussian_bridge_20261211.md). Same merged regime, same exact saddle t and m, same actual primes p∈[X,2X], p≡5 mod 8. Set Y_i=t_i(V_i−m_i), U=Y_F+Y_R, W=Y_R/√z. Under the arithmetic tilt (U/√z,W) has limiting covariance S=diag(2,σ²), where σ²=2J with J=Lagrange's overlap integral. W uses Lagrange's tangent coordinate, not the difference of the budgets used in Hardy's note.

Record every three-state mark in a fixed bounded positive-length interface interval I. Its tilted product law is Q_B. Write g=(g_1,g_2) for the block contribution to (U/√z,W) centered at its own exact tilted expectation, and S_B for its limiting covariance. Let S_O=S−S_B, the complement covariance, and write its entries as (A,C,B) in the order (11,12,22). Both S_B and S_O are positive definite; set τ²=B−C²/A and h(g)=g_2−(C/A)g_1. Write φ_v for the centered normal density of variance v.

For any fixed continuous f:R→[0,∞), condition the actual primes on U≥f(W). Then the full block law is within o(1) in total variation of Q_B reweighted by

    L_f(g) = [φ_A(g_1)/φ_2(0)]
             E[exp(−f(H_g))] / E[exp(−f(G))],
    H_g ~ N(h(g),τ²),     G ~ N(0,σ²).

Divide by E_Q_B L_f(g) for exact normalization at finite z; this tends to one. Conditional on the block, the limiting tangent is distributed as H_g reweighted by exp(−f), in the precise sense of a joint approximation with bounded continuous tangent tests and a vanishing summed absolute atom error. The normal excess U−f(W) is asymptotically Exp(1), independent of both the whole block and the tangent in the corresponding tested sense. The block and tangent, on the other hand, are generally dependent.

## The parabolic case interpolates between one and two pinned budgets

For f(w)=κw², κ≥0, the tangent multiplier in the numerator is

    (1+2κτ²)^−1/2 exp[−κ h(g)²/(1+2κτ²)].

The block limit is Gaussian, with covariance

    S_B − S_B diag(1/2, 1/(σ²+1/(2κ))) S_B,

where the second diagonal entry is zero at κ=0. Interpret this by taking independent Gaussian block and complement vectors: fix their first sum at zero, then observe their second sum at zero through independent Gaussian noise of variance 1/(2κ). The observation likelihood is proportional to exp(−κw²). Conditioning the joint Gaussian gives the displayed covariance because the covariance of the two observations is diag(2,σ²+1/(2κ)), and their cross-covariance with the block is S_B. The covariance decrement from increasing κ has rank one and is positive semidefinite. At κ=0 only the pooled score is pinned. As κ→∞ **after** the prime limit, the block covariance tends to (S_B⁻¹+S_O⁻¹)⁻¹, the same limit as for two separate hard quotas, in the pooled coordinates. This sequential equality does not say the event probabilities have the same prefactors, or give a joint growing-κ limit.

As a numerical example at λ=0 with I=[0,2], a 120000-cell midpoint integral gives S_B=(0.85093709,0.21602291,0.35415088) in symmetric-entry order. Use σ²=2(4π/(9√3)−1/3). The block's tangent variance is 0.33081793 at κ=0, 0.24405611 at κ=1, and 0.19817948 in the sequential κ→∞ limit. To reproduce, integrate p_F(1−p_F), −p_Fp_R, p_R(1−p_R) on I and apply the linear map (F,R)↦(2F+R,R) to both sides of the matrix.

## Proof of the full-block transfer at the curved face

The pinned-block note gives superpolynomially small compact-frequency differences between the arithmetic and model characteristic functions **conditioned on any given block atom**, and tilted atom masses Q_B(b)(1+o(z^−N)) uniformly for each fixed N. The reserve interface band outside I gives the damping for the complement uniformly in b. The only change from the pinned-block proof is to use one microscopic Fourier frequency and one normal frequency. At (r,θ) for (U,W), the original Y-frequencies are (r,r+θ/√z). With r=k/√z the complement characteristic function has the Gaussian limit of S_O and the block gives the phase exp(i k g_1+i θ g_2). The reserve damping is integrable in k uniformly on compact θ-sets, and makes the fixed-frequency annulus negligible as in the pooled face. Indeed z[r²+(r+θ/√z)²]≥z r². Integrating out k therefore yields φ_A(g_1) times the Fourier transform of H_g. This is a scalar local limit at U=0 with a tangential weak limit, uniform when g ranges over a compact set.

For clarity, with respect to the conditional arithmetic tilt given b, the finite positive measures

    √z exp(−U) 1_(U≥0) dP_t(U,W | b)

converge to φ_A(g_1) times Exp(1) ⊗ N(h(g),τ²), with compact-uniform weak testing for g. Use a translated squared-sinc majorant to bound the probability of each unit interval in U by O(1/√z), uniformly in b, then use a Fourier cutoff on the scalar test and boundary approximation at U=0. As in Hardy's proof, Fourier convergence including the total masses proves tightness in W; uniformity on compact g follows by taking any sequence of atoms with g converging along a compact subsequence and applying the same dominated integrals. The same unit-interval bound gives uniformly bounded masses over **all** b. Passing to U≥f(W)+x for fixed x≥0 is now valid because f is continuous, the boundary has zero limiting mass, and the target is within U≥0. For a bounded continuous test ψ(W), the limiting atom multiplier in these tilted measures is exactly

    φ_A(g_1) e^−x E[ψ(H_g) exp(−f(H_g))].

The unpinned analogue is φ_2(0) E[exp(−f(G))], which is positive. Undo the tilt in numerator and denominator, and sum the Q_B-weighted atom errors. On compact g-sets these errors are uniform; outside them their total is bounded by a constant times the Q_B tail, small by the covariance bound. This proves the stated total variation result and the joint tested version. Normalization also follows directly by integrating the limiting density over the Gaussian block, which reproduces the full Gaussian at first coordinate zero. No claim about a wider arithmetic transfer range is needed.

Archive connection: the [July translation-blind moment audit](https://github.com/eliottcassidy2000/math/commit/326b4004cbdeffe32a9574eaf7bf39199e8fbabd) is a useful foil. A pooled observable can leave an entire direction invisible. Here that invisibility is exact at the flat face, and quadratic curvature selectively restores sensitivity to the missing direction rather than strengthening the first one.
