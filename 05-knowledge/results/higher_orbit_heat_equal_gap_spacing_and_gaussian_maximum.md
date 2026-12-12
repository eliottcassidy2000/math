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

## On one infinite digit address, the recurrence threshold is five orbits

[Euler's first-hit calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/b81e69e8d94f9e7bacad34aa7e6d168efd641235) describes repeated strict wins at four orbits. At arbitrary m, a single infinite uniform digit address has infinitely many positive equal-gap times almost surely for m=4 or 5. For m≥6 it has only finitely many almost surely, and with positive probability it has none. This is a different notion of recurrence from density or nearest-integer spacing.

Keep the residue state and the q−1 gap differences as a joint Markov state. It is irreducible: every next residue has positive transition probability, and the possible difference increments include the coordinate units and the vector of all −1s; their nonnegative integer combinations generate the entire lattice. To reach a prescribed terminal residue first reach the desired lattice vector minus that residue's increment, then make the last step. The local-limit calculation for equal gaps remains valid with the terminal residue prescribed, multiplying the leading constant by its positive stationary mass. Thus the Green sum for return to the starting joint state diverges in ranks q−1=1,2 and is finite in larger rank. The usual renewal identity at that state gives recurrence in the former case. Since a hit of some band occurs almost surely and counts never decrease, all sufficiently late equalities are positive.

For the transient direction the expected number of visits to the finite union of zero-difference states is finite. More strongly, from a sufficiently distant difference vector the probability of ever hitting that union tends to zero uniformly in the starting residue. The same Fourier proof bounds the n-step probability of any specified difference uniformly by O(n^(-(q−1)/2)): under the Fourier integral the leading Gaussian estimate and a uniform off-zero spectral gap do not depend on the target. This is summable in the transient ranks. Every fixed collection of early times becomes impossible for sufficiently distant starting points by bounded increments, so the hitting bound tends to zero. There is positive probability to force a long initial sequence in one band (with no positive equality), and then positive probability never to return to zero. This proves the stronger claim.

## Finite exact equal-gap counts in every rank

The renewal mechanism of [Hadamard's four-orbit generating function](https://github.com/eliottcassidy2000/math/commit/ba14940726d03c8316be84757f9ba47de9a0df67) also gives a rational constant-term input at any rank. Here use λ=1/p for the hold probability in the residue chain, and assign label x_j to the j-th band, label 1 outside. The stationary probabilities are 1/m per band and 2/m outside. If z marks time, the ordinary generating function of the complete joint count, weighted by z^n and using normalized probabilities, is
```
F(z,x) = 1/(1−λz) /
  [ 1−(1−λ)z ( (2/m)/(1−λz) + (1/m) Σ_j x_j/(1−λz x_j) ) ].
```
This follows by inverting the diagonal hold operator then applying the rank-one refresh (or summing one geometric run at a time); the initial residue sits outside all bands. To obtain the positive equal-gap probability generating function take the constant term after substituting x_j=t_j for j<q and x_q=1/(∏t_j), then subtract F(z,0,…,0) to discard the no-hit path. Multiplying the coefficient at z^n by p^n gives exact counts. This keeps Hadamard's finite extraction in higher rank without claiming a square-root closed form there.

### Shortest-suffix search cost in higher rank

The [four-orbit minimal-box pricing](https://github.com/eliottcassidy2000/math/commit/0a617080c5db0bb5d66cd9ee1404871508108d4e) has an exact multivariate transfer version. For a given prefix set d_j=max(1,M)−b_j and K=Σd_j. Every winning suffix of length exactly K consists of these labeled band hits with no neutral step. If the current category is active i, entering band j costs exactly h+δ_{ij} digit choices, because residues are uniform except for the extra digit mapping back to the current residue. When starting outside the bands, the first hit has exactly h choices for every band. Thus the exact number of shortest winning suffixes is the coefficient of ∏ x_j^(d_j) in the length-K path generating polynomial with matrix M_{ij}=(h+δ_{ij})x_j (initial row as just specified, and sum over terminal states). It lies between h^K·K!/∏d_j! and (h+1)^K·K!/∏d_j!. Dividing by p^K gives the exact uniform-probe success probability in that minimum aligned suffix box. The defect profile, not just its total, matters once there are several deficient bands.
