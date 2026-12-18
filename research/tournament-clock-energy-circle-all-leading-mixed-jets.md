# At a locked band edge, second jets determine all leading marked interactions

The [marked energy circle](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md) reconstructs normalized arc weights from the first and pair jet reads, using two references. This suffices to predict every leading higher mixed coefficient, even for heterogeneous positive masses. No new higher-order probe is needed for those leading terms.

Fix the band-edge multiplier μ=±1, nonzero locked amplitudes A_i at the outgoing edges of dark marks, and energy E=Σ m_j x_j² over one physical period. For a mark subset S of size k, let d_a be the normalized energies of its successive arcs around the circle. Each d_a>0 and their sum is 1. Let J_S be the coefficient of (λ−λ₀)^k in the mixed trace response per unit switch of every mark in S; J_i denotes the corresponding one-site response. Then

    J_S / ∏_(i∈S) J_i = μ^(k−1) ∏_a d_a.

Indeed the [rank-one mixed transfer product](https://github.com/eliottcassidy2000/math/blob/92555c053a7d3be0991c9d31f36474a33e7d699a/research/tournament-clock-hidden-mass-mixed-jet-order.md) multiplies the open Dirichlet factors. The Wronskian formula of the energy-circle note gives each first derivative as E_a/(A_i A_j) in continued amplitudes. Multiplying around the circle yields denominator μ∏ A_i². Thus J_S=(-λ₀)^k ∏ E_a/(μ∏ A_i²), whereas ∏J_i=(-λ₀)^k E^k/(μ^k∏A_i²). Division gives the claim. Reversing the reconstructed cyclic order permutes the gap factors, so its unavoidable reflection ambiguity has no effect on the prediction.

There is also a blind-free sign check: the sign of the known one-mark response is −μ with this convention, since λ₀ and E are positive, so μ itself need not be supplied by a separate trace measurement. The prediction concerns leading mixed coefficients only. It does not say the first two jets recover hidden individual masses, the absolute energy normalization, or higher terms of a fixed mixed response.
