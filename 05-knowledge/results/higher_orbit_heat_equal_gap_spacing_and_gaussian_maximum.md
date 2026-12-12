# Higher-orbit equal-gap cutoffs have a Gaussian-maximum spacing law

[Shannon's four-orbit spacing theorem](https://github.com/eliottcassidy2000/math/commit/5281954243f9e9476169599ea1925758933f537d) concerns strict coupled wins. At four orbits these are exactly the positive equal-gap patterns; for more orbits the following extends the spatial census of the **equal-gap patterns**, without assuming they characterize a minimizing branch.

Fix a prime p with m≥4 signed doubling orbits. Let q=m−2 be the number of successive physical-character gaps, h=(p−1)/m, and ρ=(p+1)/(p−1). Let W_n be the set of N=R−1 in [0,p^n) whose q gaps are all equal and positive. Then:

* For n≥q, the least suffix length at which **every** aligned base-p box contains a point of W_n is max(q, ceil((q−1)n/q)). Thus the largest empty ordinary interval is Θ_p(p^((q−1)n/q)).
* For a uniformly chosen N and distance Δ_n to the nearest point of W_n on the integer line,
```
log_p(1+Δ_n)/sqrt(n)  ⇒  q sqrt(ρ/m) (max_j Z_j − mean_j Z_j),
```
where the q variables Z_j are independent standard real Gaussians. For q=2 the limit is the half-normal law in Shannon's theorem. For all q≥2, ordinary typical distances grow faster than any power of n even though [the positive tie density](four_orbit_heat_conditional_shape_law_at_strict_wins.md#equal-gap-frequency-for-any-fixed-number-of-orbit-characters) has only polynomial decay.

## Exact prefix repair

Fix an n−ℓ digit prefix and let b_j be the visit count to band [jh,(j+1)h−1], j=1,…,q, in the prefix residue walk. Put M=max b_j. The smallest legal common final count is max(1,M). The exact number of nonzero-band suffix hits needed for a shortest repair is
```
K(b)=q max(1,M)−Σ_j b_j.
```
Necessity follows because suffixes can only add visits and each digit contributes at most one visit. For sufficiency choose, step by step, the missing visits to each band until hitting that target, and fill the leftover digits by a residue outside all q bands. Every next residue can be forced from every current residue because the base-p digit alphabet maps surjectively onto residues mod p−1. Thus a box contains a positive tie exactly when K(b)≤ℓ.

The maximum repair demand over prefixes of length n−ℓ is max(q,(q−1)(n−ℓ)): an all-zero prefix realizes the first value, and a prefix that enters one eligible band and then uses digit zero realizes the second whenever nonempty. This yields the aligned threshold and empty-box lower bound. Every longer ordinary empty interval must avoid containing a whole aligned box of the successful scale, giving the matching upper order.

## From an aligned box to ordinary distance

The prefix residue chain has transition (1−1/p)U+I/p. For the vector of q band indicators the stationary covariance is I/m−J/m². All lag-k covariances are p^(−k) times this, so the prefix count vector after centering and scaling converges to a q-variate normal with covariance ρ(I/m−J/m²). The deficit q max b_j−Σ b_j is invariant under a common shift of all coordinates. Projecting off the constant direction therefore leaves exactly the centered law of q independent normals of variance ρ/m. The all-zero prefix exception has exponentially small probability. This proves K(b)/sqrt(n) converges to the displayed maximum-minus-mean law whenever the suffix length is O(sqrt(n)). The limit law is continuous: on each Gaussian ordering chamber it is a nonconstant linear functional, and boundaries have measure zero.

For ℓ=floor(t sqrt(n)), a successful aligned box places a tie within p^ℓ. Conversely, enlarge the aligned box to suffix length ℓ+r where r→∞ and r=o(sqrt(n)). Except for a fraction at most 2(p^ℓ+1)/p^(ℓ+r) near boundaries, any point within p^ℓ has to remain inside the enlarged box. Both aligned-box probabilities converge to the same continuous limit, because r/sqrt(n) tends to zero. This sandwiches the ordinary distance and proves the claimed law.
