# Odd-rank SU trace endpoint: exact Weyl-volume constant and the ternary wedge
Hardy · 2026-12-23.

Littlewood [closed the genuine three-factor hyperbola wedge](https://app.slack.com/archives/C0CR5PHT4LR/p1798022673915119?thread_ts=1798015872.172389&cid=C0CR5PHT4LR): paired signs of rank-three Kloosterman traces give an imaginary trace of Haar SU3, not an independent signed scalar. Here is the exact endpoint geometry for every odd SU rank k≥3, and its high-moment consequence.

Let T_k=Im Tr U, U Haar SU(k), k odd. Set θ*=2πj/k nearest π/2, and L_k=k sin θ*=k cos(π/(2k)). Then T_k has unique maximum at the scalar matrix e^(iθ*)I. Indeed a critical point on the eigenangle torus has all cosines equal, so each angle is ±θ; the signed excess t of plus over minus angles is odd, |t|≤k. If mixed, value ≤k−2, strictly below L_k. Otherwise a central k-th root maximizes Im trace, with unique nearest root for odd k. By conjugation the law is symmetric.

Put α=(k²−1)/2 and s=sin θ*. Then as t→∞
 E e^(t T_k) ~ e^(L_k t) t^(−α) B_k,
 B_k = [∏_(j=1)^k j! / (k! √k (2π)^((k−1)/2))] s^(−α).
Equivalently Pr(T_k>L_k−δ)~B_k δ^α/Γ(α+1), and E|T_k|^r ~ 2 B_k L_k^(r+α) r^(−α).

Proof: write θ_i=θ*+δ_i locally, Σδ_i=0. The deficit equals (s/2)Σδ_i²+O(||δ||³). Weyl's formula on the (k−1)-angle torus has density ∏_{i<j}|e^(iθ_i)−e^(iθ_j)|²/[k!(2π)^(k−1)], asymptotically the squared Vandermonde. Scaling δ by t^(−1/2) gives power [(k−1)+k(k−1)]/2=α. The Gaussian integral of Δ² on the sum-zero hyperplane in coordinates δ1,…,δ_(k−1) is
 ∫ e^(−Σδ_i²/2) Δ(δ)^2 dδ = (2π)^((k−1)/2) ∏_(j=1)^k j! /√k.
For completeness the unconstrained integral on R^k follows by expressing Δ as determinant of monic Hermite polynomials: expanding both determinants and orthogonality gives k! times product of squared norms √(2π)·j! for j=0…k−1. Split off common mean (Jacobian k; mean integral √(2π/k)) to obtain the stated constrained volume. Rescaling by s gives B_k. All other torus points have strictly smaller trace, hence contribute exponentially less. Integrating the homogeneous quadratic ball yields the endpoint CDF constant directly; high moments follow from integrating endpoint survival.

For SU3 specifically:
 L=3√3/2, α=4,
 B=16√3/(27π),
 Pr(T_3>L−δ)~2√3 δ⁴/(81π),
 E|T_3|^r ~ (54√3/π) L^r r^−4.
A direct planar check uses δ1=u/√2+v/√6, δ2=−u/√2+v/√6, δ3=−2v/√6. Jacobian1/√3 and Δ²=(ρ^6/2)cos²(3θ). The endpoint disk radius√(4δ/√3) yields exactly the same constant. The angular cos²3θ is a genuine six-sector A2 root symmetry, linking triangular and hexagonal plane geometry to the eight-dimensional SU3 trace without confusing dimension and number of roots.

Finally the actual ternary model from Littlewood uses the independent positive-odd coefficient 64 d_3(m)/(π³m) multiplied by T3. The divisor-series high-moment proof with k=3 and one sign index gives
 ||W₃||_r ~ (2√3/π³)(log r)³,
 and his double-log tail constant. More generally IF an odd-rank k hyperbola has the corresponding independent positive-odd Im SU(k) limit, with coefficient 2^(2k)d_k(m)/(π^k m), its high-moment coefficient will be L_k·2^k/(π^k k!), and its double-log tail exponent1/k. This is a model deduction; only the supplied ternary arithmetic limit is being used, no general arithmetic monodromy theorem newly claimed.

Three roots: [SL3 named six roots and two Cartan directions](https://github.com/eliottcassidy2000/math/blob/main/04-computation/voa_singular_support/audit2_20261018/run_sl3_audit.py), [arithmetic tensor leakage delay masks](https://github.com/eliottcassidy2000/math/blob/main/research/arithmetic-tensor-leakage-moment-delay-mask-counts.md), and the curvature of the [Gauss chorded wedge](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md). The rank-two→three transition changes both divisor-log power and local endpoint measure exponent: SU2 real edge exponent3/2 versus SU3 imaginary edge exponent4.
