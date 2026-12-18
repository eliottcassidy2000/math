# Critical marked shells converge to parallel-slice measures

The [exact unequal-modulus test](https://github.com/eliottcassidy2000/math/blob/ad2062601f37b9ed2a706d6e416a5beeed8bff88/research/gilbreath-unequal-shell-register-exact-dual-criterion.md) says that a bounded dual frequency prevents the full uniform law. The finite-scale convergent bound detects when error is small; the following describes what replaces the law when bounded frequencies remain but none collapse to zero.

**Limit statement.** Let Λ_j be the full-dimensional rescaled lattices for the named exponents and shell depth, and let t_j be the affine translation due to the residue and shell placement. Assume the shortest dual length is bounded below by a fixed positive constant. From every subsequence there is a further subsequence on which the covolume-weighted lattice counts
```
μ_j = covol(Λ_j) Σ_{x ∈ t_j+Λ_j} δ_x
```
converge locally weakly. Every such limit is Lebesgue measure along a translated family of parallel slices, with weights specified below. There is one independent slice constraint for each rank of the limiting bounded-frequency group. If that rank is zero, the limit is ordinary Lebesgue measure.

Let Δ be the limit of the dual lattices on bounded sets, along the extracted subsequence, and V=span_R Δ. Then Δ is a full-rank lattice in V. Let Γ be its dual *inside V*. There is v₀∈V such that the limit is
```
covol_V(Γ) Σ_{v ∈ v₀+Γ} Lebesgue on v+V^⊥.
```
For rank one a surviving generator ξ gives parallel hyperplanes with orthogonal spacing 1/||ξ|| and the same weight 1/||ξ|| per hyperplane. After restricting to a shell and a mark region whose boundary has zero limiting slice measure, this gives the leading count; when the shell's limiting mass is positive it gives the full conditional mark distribution. If a limiting slice sits in a face of the cutoff, the ambient measure statement still holds, but the side of approach must be retained to count through that face.

## Compactness and phase transport

A lower bound on the shortest dual length separates every pair of distinct dual points by that bound. Therefore the number of dual points in a ball of radius R is O((1+R)^k), uniformly in j, with k the ambient dimension. On compact balls, extract convergent point configurations by a diagonal subsequence, choosing radii avoiding the eventual limiting radii. This defines Δ, with the same separation; addition and negation pass to the limit using uniqueness of the eventual point converging to any specified ξ. Thus Δ is a discrete subgroup, free abelian of rank ≤k.

For each ξ∈Δ let ξ_j be the eventual corresponding dual point. Extract again so that exp(2πi ξ_j·t_j) tends to χ(ξ) for every ξ. The same uniqueness gives χ(ξ+η)=χ(ξ)χ(η). A lattice basis of Δ now lets one choose v₀∈V with χ(ξ)=exp(2πi ξ·v₀) for every ξ: prescribe its pairings with the basis modulo one.

## Poisson summation and the normalization

With the Fourier transform using exp(−2πi ξ·x), the [lattice Poisson formula](https://www.cslib.io/cslib-frontier/CslibFrontier/Foundations/Analysis/Lattice/Poisson.html) gives μ_j(f)=Σ_{ξ∈Λ_j*} exp(2πi ξ·t_j) f̂(ξ) for Schwartz f. The separation count makes the Fourier tails uniformly summable and uniformly negligible as the truncation grows. The bounded part converges by the point and phase extraction. Thus the limit is Σ_{ξ∈Δ} exp(2πi ξ·v₀) f̂(ξ).

Integrate f first over V^⊥ and apply Poisson summation in V to Γ. This is exactly the displayed weighted slice measure. For fixed compact sets, a smooth majorant has uniformly bounded μ_j-mass by the same Fourier-tail estimate. Smooth approximation now upgrades convergence to continuous compactly supported tests. For a moving shell polytope, squeeze between fixed inner and outer neighborhoods, which works at cutoffs whose boundaries have zero limit measure.

The two-track resonance where both marginals can look uniform but the mixed character survives is the rank-one version of this mechanism; higher rank allows multiple independent frozen mixed characters. This is an abstract limit for the wheel-phase register, not a claim that any particular rank is forced for a given tuple of prime logarithms or about actual prime runs.
