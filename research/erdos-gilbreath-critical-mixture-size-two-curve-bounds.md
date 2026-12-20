# Critical tape count: explicit lower and upper curves

[Gauss's finite-mixture threshold](gauss-gilbreath-long-overlap-finite-tape-mixture-threshold.md) places the transition at M/L tapes. Here are explicit bounds *on* that scale. Use an aligned overlap of L symbols, fixed alphabet size A≥2, and the de Bruijn edge count M=A^(L+1). Fix a common initial vertex, set q=exp(−τ/L), τ>0, and allow at most K∼c M/L tapes, c>0, with arbitrary mixture weights. Put a=exp(−τ), b=τ/c. For optimal TV from the uniform edge law U,
```
max_(x≥0) [1−a exp(−τx)−cx]
   ≤ liminf TV ≤ limsup TV
   ≤ ∫₀¹ (1−a b exp(−by)/(1−exp(−b)))_+ dy .
```
The lower expression is 1−a if ab≤1, and otherwise 1−[1+log(ab)]/b. The upper expression equals 1−a whenever a b/(1−exp(−b))≤1. Thus a finite multiple of M/L already attains the unrestricted-mixture limiting gap. The remaining interval between the two thresholds is not resolved here.

**Lower bound, any weights.** Take t₀=L−ceil(3 log_A L). The support of *all* reachable edges before t₀ has relative size O(L^(−3)), since at time j<L the edge can vary in at most j+1 letters. Through time t₀+floor(xL), the given K paths contribute at most K floor(xL)+O(K) further edges. This union therefore has uniform mass ≤cx+o(1), but discounted mixture mass at least 1−q^(t₀+floor(xL)). Testing against it and optimizing over fixed x gives the bound. No equal-weight restriction enters.

**Upper bound, equally spaced Euler entries.** Index an Euler tour cyclically by the M edge positions. Starting at the original vertex, use L appends to take each path to the source of its assigned edge; from then on, each path repeats the tour. Give the K paths equal weights and assign evenly spaced positions, up to rounding to an integer. To calculate the tail occupancy, work temporarily on a continuous circle of length M with within-tour density
```
h(t) = ρ exp(−ρt)/(1−exp(−ρM)),  0≤t<M,  ρ=τ/L.
```
Integrating over integer unit bins yields exactly the geometric occupancy of one tour entered at an integer position. Shifting this periodic density by at most one changes its L¹ norm by at most 2ρ: its total variation on the circle is 2ρ, including the jump. Thus rounding all K starts changes the mixture by o(1) in TV. Without rounding the translates average to a density with period H=M/K, and its density relative to the uniform circle law at phase y=t/H mod 1 is exactly ρH exp(−ρHy)/(1−exp(−ρH)). This follows from summing the K equally spaced exponential copies. Each exact edge frequency is obtained by binning, which cannot increase total variation or total positive deficit. The warm-up contributes a nonnegative edge measure; just the post-warm-up component already carries mass q^L=a. Dropping the former can only increase Σ_e(U_e−ν_e)_+, proving the bound as ρH→b.

This constructs actual unrestricted paths, not independent edge samples. It does not model the prime tape. The independent-tape threshold concerns a different limit from [the exact fixed-width near-flat attainment](heraclitus-gilbreath-discounted-flow-deterministic-interior.md).
