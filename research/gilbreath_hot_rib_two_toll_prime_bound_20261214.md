# Two tolls on an actual prime-gap rib

Source-first: the [four-zero carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) separates the comparison from the residue. The [isolated unit phase](https://github.com/eliottcassidy2000/math/blob/0cf89a8c467cb316d9a51b5f9325802700cf0791/research/gilbreath_actual_prime_ribs_isolated_unit_phase_20261214.md) and its [growing version](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md) provide actual marked ribs. The [spine budget](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md) follows the larger parent. Here a rib is a fixed geometric address, not necessarily that larger-parent spine.

## Prime input buys one extra toll

Use half-gaps between odd primes. For a maximal run in one reduced class mod 2m, m odd and greater than one, choose one boundary, reverse if necessary, and write its outside seed as B and the ordered inside half-gaps as G=(g₀,g₁,…). Each gᵢ is a positive multiple of m; B is not a multiple of m. Let U=max G and ρ=min(B mod m, (−B) mod m). Write ℓ for the least odd prime not dividing m, and assume the run primes exceed ℓ. Set b₀=B, wⱼ=(DʲG)₀ and bⱼ₊₁=|bⱼ−wⱼ| up to the meeting, not including the fold of the two ribs together. All wⱼ are nonnegative multiples of m, and w₀≥m.

**Claim.** If t≥ℓ−1 before the meeting fold, then Σⱼ₌₀^{t−1} wⱼ≥2m. Otherwise that sum is exactly m: g₀=m and all wⱼ for 1≤j<t vanish. If g₀ through gⱼ₋₁ are m, then the first entry of Dʲ(g₀,…,gⱼ) is |gⱼ−m|, since the first difference has one possible defect, at its last position. Thus the first t inside gaps all equal m. Their first ℓ−1 gaps would give ℓ primes in an arithmetic progression of step 2m. The prime ℓ divides one of them, a contradiction. This argument uses primality beyond just the chosen marking modulus. Only the first t gaps and t+1 primes next to the chosen boundary are needed.

**Upper bound with or without a reflection.** Before the ribs are folded against one another,

    b_t ≤ max(B−2m, U−ρ)    for t≥ℓ−1,
    b_t ≤ max(B−m, U−ρ)     for 1≤t<ℓ−1.

Indeed, without a reflection b_t=B−Σwⱼ. If there is a reflection, take the *last* one: its output is at most U−ρ, since its driver is at most U and the entering rib height belongs to {±B} mod m and is at least ρ. All later steps subtract. One may replace U by max of the drivers seen so far in the reflection bound. The bound is local and does not constrain where a leading-column spine first encounters a marked run.

Consequence for a larger-parent spine: if the source cone is capped by C, the target has height ≥C−s, and the visited rib always stays above s, the spine cannot leave the rib before reaching the marked outside seed. At depth ℓ−1 or later along that rib, the spine then necessarily spends at least 2m before even reaching the top. Hence an s<2m path cannot use this stretch under the stated hot-height hypothesis. That hypothesis matters: the modular lower bound ρ may be much smaller than 2m, in which case the reflected branch cannot be discarded.

## Actual sharp cases and a hostile model

For m=3 and class 1 mod 6, the consecutive block
30593 | 30631, 30637, 30643, 30649, 30661 | 30671
has B=19, interior (3,3,3,6), drivers (3,0,0,3), and at depth 4 reaches exactly 13=B−2m without reflecting. The hypothetical all-3 interior of length four would instead give 16 and is ruled out by the missing prime 5.

The reflection term is also needed on actual primes. For m=7 and class 1 mod 14, the block
1008613 | 1008617, 1008659, 1008701 | 1008719
has B=2, interior (21,21), drivers (21,0), and depth-2 height 19=U−ρ after reflecting. The unreflected term is negative.

Numerical audit: enumerate consecutive primes through 2,000,000 by Eratosthenes. For (m,a)=(3,1),(5,1),(7,1),(15,7), scan complete maximal a-runs mod 2m with at least two primes and exterior primes above max(2m,ℓ). Read both ribs, testing all positive depths before their mutual fold. The numbers tested were 62,816; 12,214; 4,144; 1,110. Respectively 3,478; 1,378; 194; 0 fell in the deeper range and 8; 23; 1; 0 attained the upper bound there. The proof does not rely on this finite audit.

This is a tradeoff between the original height and the maximum inside the run. It is not a uniform upper bound on the prime-3 wall or a proof of Gilbreath's conjecture.
