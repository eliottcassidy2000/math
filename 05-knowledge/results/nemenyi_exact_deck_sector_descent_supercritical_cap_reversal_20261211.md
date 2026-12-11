# Exact pointwise deck-sector descent, and the supercritical cap reversal

[Riemann’s equivariant cusp law](https://github.com/eliottcassidy2000/math/commit/38bc7652a1448f89f97ec10e42266c3597770b1a/05-knowledge/results/riemann_cusp_mass_deck_equivariant_sectors_transport_20261211.md) gets the global cover-degree factor at the cusp for γ≤1. The factor actually holds *pointwise*, without a cap, in every unitary sector. Combining that identity with the [supercritical residue law](https://github.com/eliottcassidy2000/math/blob/83ab2fe6c49678bafc2d185f30666d1a2e267bbc/05-knowledge/results/nemenyi_supercritical_pants_cusp_global_residue_envelope_20261211.md) gives the finite-cap rule above the critical weight. It reverses which deck sector wins on the ramified pair-of-pants double cover.

## Exact equality off the punctures

Let π:Y→X be a connected degree d finite Galois cover of stable compact marked complex curves, étale off the marked sets with D_Y=π⁻¹D_X. Use the downstairs scalar weight pulled back upstairs. Let ρ be any nonzero finite-dimensional unitary representation of the deck group G. Let E^ρ_∞ be the optimized upstairs point norm divided by total mass, over all degrees and ρ-equivariant vector differentials. As usual, the point integrand in degree m is the norm to the power 2/m. Then at every u off D_Y,

    E^ρ_∞(u) = (1/d) E^X_∞(π(u)) |π′(u)|².

Assume positive weights comparable to a power of the cusp logarithm and bounded above and below locally away from the cusps. The identity itself does not require a particular logarithmic exponent.

The scalar invariant envelope is the right hand side: an invariant differential descends across the unramified locus and extends meromorphically across the marked points by its inertia power series. The pullback mass changes by d exactly.

For the upper bound in a general ρ-sector, take a section ω of degree m with nonzero point value. Choose a norm-one scalar functional ℓ attaining the norm at that target. Form the scalar invariant differential of degree km

    F_k = Σ_(g∈G) (ℓ(g^*ω))^k.

Each summand has point norm root at most ||ω||, by unitarity, so the mass of F_k is at most d^(2/(km)) times the mass of ω. At the target, the maximal-modulus summands before taking powers include the identity. A subsequence of k makes all their phases arbitrarily close to 1 simultaneously (recurrence of a point on a finite-dimensional torus, equivalently the pigeonhole argument for simultaneous approximation). All smaller-modulus terms are exponentially negligible. Thus the normalized point value of F_k approaches that of ω, and the invariant envelope is no smaller.

For the reverse inequality, choose one fixed ρ-equivariant seed η with nonzero value at the target, and with strictly subcritical orders at all punctures. Such a seed exists: at large degree, Riemann–Roch permits arbitrary vector interpolation on the free orbit of the target while allowing pole order at most (1−δ)m at the punctures for a fixed small δ>0. Assign the target a nonzero value and the other orbit members zero, then project equivariantly by the deck average. Multiply η by arbitrarily high powers of any scalar invariant differential σ. The masses of σ^b η converge to that of σ, since its integrands are weighted geometric means of the two original integrands with the weight of η tending to zero; the sum of those integrands dominates by weighted AM–GM. Point values converge for the same reason. Taking the supremum over σ proves the equality. In a scalar character sector the upper bound can also be proved simply by taking a power that kills its finite character.

## Supercritical cutoff at a ramified cusp

Assume now that X has genus zero and all weights are supercritical (γ>1). Write z=π(u)=a u^e(1+O(u)) and L=log(1/|u|). Let R_X be the positive downstairs residue-envelope coefficient at this cusp. In adapted coordinates write ω=U(u)(du/u)^m. Let k be the **least nonnegative** integer with exp(2πik/e) an eigenvalue of the inertia generator in ρ. Here the invariant eigenvalue contributes k=0, since a full logarithmic pole is integrable. For M/L→τ∈(0,∞] the sharp law is

    |u|² E^ρ_M(u) → (e²/d) R_X exp(−2k/τ).

For the upper bound, U is holomorphic and vanishes to order ≥k. Bound U/u^k at u by its maximum on the circle |u′|=exp(−√L); after taking the degree root and dividing by mass, the bound is that circle's unrestricted normalized density times exp(−2k(L−√L)/M). By exact pointwise descent and the residue-envelope theorem, the circle bound tends uniformly to e²R_X/d.

For the lower bound, choose a pulled-back scalar σ with full logarithmic pole and normalized leading coefficient arbitrarily close to e²R_X/d. Choose a fixed equivariant η with exactly the inertia-allowed order k at the target, by interpolation of the leading jet at the cusp orbit and the same equivariant projection (an eigenvector in the k-space survives). Both are integrable. Use σ^bη with degree as near M from below as its progression permits; when τ=∞ take any degrees much larger than L within the cap. The mass tends to that of σ by the preceding dominated convergence. The log coefficient at the target has the factor |u|^(2k/m), with its remaining factors tending to the appropriate leading coefficient of σ (the regular unit factors come from two fixed sections). This yields the lower bound. There is no analogous claim for a cap tending to zero on the L scale and bounded in absolute degree.

On z=u² from the four-punctured sphere to the pair of pants, the supercritical sign-to-invariant ratio at a ramified cusp tends to exp(−2/τ): the sign sector now *loses*, reversing the exp(+2/τ) advantage at the critical weight. At a split cusp it still ties. Every individual sign section has zero full logarithmic leading coefficient at a ramified cusp, but its unrestricted envelope on the punctured collar is identically the invariant envelope and has positive normalized limit. Thus taking the cusp limit before the degree supremum gives zero in this sector and taking it afterward gives a positive constant. This explains why the preceding unrestricted residue theorem used an unmarked polynomial space and cannot be restricted to the sign sector by a translation argument.

These are analytic identities on fixed marked complex curves; no arithmetic shtuka, effective Roth comparison, or finite-degree descent is asserted.

Archive draws: the [Mazur cusp-width audit](https://github.com/eliottcassidy2000/math/commit/95013bac981c96d40492e612ca6a9cb72fb9af30) separates local width from global cover degree, the [isotypic carrier pattern](https://github.com/eliottcassidy2000/math/commit/015aba19dd5befe23cb58fe331e3a99241efbec9) retains a sector through optimization, and the [Cayley-scale localization](https://github.com/eliottcassidy2000/math/commit/a29124dfc18437b0eb5ea893fc4d37ca156b6198) suggests comparing a fixed escaping collar before passing to the point limit.
