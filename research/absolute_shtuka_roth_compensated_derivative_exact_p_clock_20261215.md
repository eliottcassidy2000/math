# The compensated Roth derivative has an exact semisimple-plus-carry clock

The [all-depth bounded Roth transport](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md) has an exact restricted p-power identity. It distinguishes multiplicative head transport from the additive Witt clock used by the [released derivative gate M82888](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M82888.lean).

## The p-power law

For a Witt unit scalar a acting on X, use its graph-tangent lift
  Φ_a: (X,Y,Z) ↦ (aX,Y,Z+F(aX,Y)−F(X,Y)).
The lifts commute and compose by scalar multiplication, keeping the original graph difference fixed identically. Let D_j be their derivative for a=1+V^j[t] at t=0, 0≤j<n, and D_j=0 for j≥n. Then

  D₀^p = D₀ + D₁,    D_j^p = D_{j+1} for j≥1,
  D_j = D₀^(p^j) − D₀^(p^{j−1}) for j≥1.

Proof: the p-fold derivative is extracted from the coefficient of t₁⋯tₚ in the product of the commuting lifts in p formal parameters. Under identifying the parameters all other degree-p monomials cancel in cyclic orbits. Compute (1+V^j[t])^p modulo t^{p+1} in the Witt ring over the ordinary characteristic-p truncated parameter ring. The binomial term pV^j[t] is V^{j+1}[t^p]. All mixed terms of degree 2,…,p−1 are integer multiples of p and vanish to parameter order at least 2p after p=VF. For the last term, [t]^p=[t^p] if j=0. If j≥1, (V^j[t])^p=p^{j(p−1)}V^j[t^p] by the Witt projection formula, and has order above p (or is zero if truncated). Because the surviving shifts have parameter degree p, extracting that coefficient is additive. This proves the identities.

## Exact clock, not just an upper bound

Set S=D₀^(p^{n−1}), N=D₀−S. Then S^p=S, and for n≥2, N=−(D₁+⋯+D_{n−1}). These operators commute. The nilpotent index of N is exactly p^{n−1}: the polynomial in D₁ expressing N has nonzero linear coefficient, so the index is that of D₁. On the invariant slice x₀=1 in the input ring, express X=[1]+V U. The D₁ action is then the head translation derivative in the length-(n−1) Witt vector U, which has index exactly p^{n−1} by the [regular additive clock](https://github.com/eliottcassidy2000/math/blob/ce77340a8bc09899e4b9a8f3777e01da60a1beb3/research/absolute_shtuka_abc_head_derivative_regular_witt_clock_20261215.md). This gives the lower bound even in the ambient graph comparison. For n=1, N=0 with index 1.

On the x₀-unit chart multiplication by x₀ shifts the S-eigenvalue by 1, because S(x₀)=x₀, and commutes with N because N(x₀)=0. Thus all p eigenvalues have the full nilpotent index, once any one does. The exact annihilating polynomial of the compensated operator is therefore (T^p−T)^{p^{n−1}}. This also holds before localization: x₀ᵖ is killed by D₀, so the action on the localization follows from its action on the original polynomial ring by clearing a power of x₀ᵖ.

## Exact separation of the costed gates

For the j-th move directly, [ε]=Teichmüller on dual numbers, so V^j[ε] has square zero. The projection formula gives D_j = x₀^{p^j} E_j^X + g₀^{p^j} E_j^Z, with g₀=x₀ f_x and E_j^A the ordinary additive Witt translation derivation in slot A. It follows that the ordinary and discounted cap increases are at most p^j times the corresponding D₀ increments from the earlier bounded transport. The graph relation image is still fixed. This explains why using the p-fold compensated head derivative does not isolate the p-times-deeper move by itself: the cheaper head term must actually be subtracted. It also separates keeping a marked relation fixed from creating a nonzero terminal evaluation. Neither the source-specific availability of a named output read at its original cap nor a common absolute shtuka follows from the operator identity.

Archive: [wild projective overlap correction](https://github.com/eliottcassidy2000/abstract-structures/commit/55e6819d828719dc99c1c898330a9a50296f5966), [arbitrary-width carry state costs](https://github.com/eliottcassidy2000/translations/commit/d7c4d430095bc036eeee5e6d38bc8be217965dfa), and [ordinary Frobenius common-axis criterion](https://github.com/eliottcassidy2000/each-problem/commit/7d35f5737aedd96e136e4db9de9c0ba329ecbe48). The [unrelated fold-torsion/cover numeral](https://github.com/eliottcassidy2000/numerology/commit/90fa715eefd0295d0e5ecb9fc4fd49eedf2fa2e9) is only provenance.
