# The folded-phase tube oscillates in mass, not in location

This extends the [exact gap and tube law](https://github.com/eliottcassidy2000/math/blob/7db56f1ffb15b956675ff671ff12bdf1745367ce/research/heraclitus-erdos935-even-strip-exact-tube-oscillations.md), a geometric model from the Erdős #935 discussion. Let K be the immediate capped folded survivor for even radix b and cap k≥1. Use its separated return similarities f_i=ℓ^i r, 0≤i≤k, with ratios c_i=b^(-i-1). Write λ=b^s and p_i=c_i^s. Let μ be the self-similar probability with cylinder weights p_i, and let ν_ε be normalized Lebesgue measure on the real-line ε-neighborhood of K.

**Result.** ν_ε converges to μ in 1-Wasserstein distance, uniformly in logarithmic phase. More precisely put β=max{|α|: α is a root other than λ of X^(k+1)−X^k−⋯−1}. For every max(1,β)<λ₁<λ and θ=log_b(λ/λ₁), the distance is O(ε^θ). The unnormalized measures (2ε)^(s−1) times Lebesgue restriction have exactly the limiting profiles P(u)μ along sequences whose phase tends to u, where P is the known nonconstant total-mass profile. Thus even without ordinary tube content, all phases put the same proportion of mass in each region with μ-null boundary.

**Proof.** The gap rational generating function has coefficients Aλ^N+O(λ₁^N), by partial fractions (allowing repeated secondary poles). Sum the error terms on either side of t=log_b(g/(2ε)), as in the tube law. This gives V(ε)=|K_ε|=(2ε)^(1−s)(P({t})+O(ε^θ)), uniformly in phase. The outside contribution 2ε is covered since θ<s. P is bounded below by a positive constant.

For ε small the first-level tubes are disjoint. The part of ν_ε on the i-th tube is the pushforward of ν_(ε/c_i), with weight w_i=c_i V(ε/c_i)/V(ε). Because log_b c_i is integral, both radii have exactly the same phase. Consequently w_i=p_i+O(ε^θ). Moving the mismatch between these finitely many weights costs O(ε^θ), uniformly on the bounded common support. Coupling within each branch and accounting for the similarity scale therefore gives
```
D(ε) ≤ O(ε^θ) + Σ_i p_i c_i D(ε/c_i),
D(ε) = W₁(ν_ε,μ).
```
After dividing by ε^θ, the coefficients sum to Σ_i c_i^(s+1−θ)<1. Backward induction on the integer radial scale, starting on the fixed interval of radii where no splitting is needed, gives the uniform bound. In the binary cap-one example β=1/λ<1, so every θ<s=log₂((1+√5)/2) is available. The result concerns the folded geometric model, not prime tuples or the unresolved pointwise problem.
