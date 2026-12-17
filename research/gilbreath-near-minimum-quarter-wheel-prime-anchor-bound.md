# A prime-to-prime quarter-density bound for near-minimum openings

Combine the [quarter-density wheel](https://github.com/eliottcassidy2000/math/blob/78465104caa94b28f83af2ddce353934e846cfef/research/gilbreath-near-optimal-opening-prime-wheel-rarity.md) with the [marked-anchor double count](https://github.com/eliottcassidy2000/abstract-structures/blob/3f3b4d6ae5c6f609c73f362b852667a799cd58ab/research/gilbreath-near-optimal-opening-prime-density-and-anchor-charging.md). Count the anchors *among primes in reduced classes* instead of among all integers. This retains the exponential quarter and removes the logarithmic cost of the final prime normalization.

Fix the linear excess budget C≥0. For sufficiently large X and N above a C-dependent constant with N≤√X/10, the fraction of prime starts in [X,2X] of strict openings of N gaps and span ≤5N²/4+CN is
```
O_C(N² log(2z) · 4^(-π(z))),     z=floor(min(c_C N, (log X)/4)),
```
where c_C>0 is sufficiently small. The formula can be capped at 1.

By [stability](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) there is a middle stretch with Ω_C(N) consecutive regular pair transitions. Use its first Ω_C(N) pair boundaries as marked anchors, each with at least z complete pairs following it within the stretch. At any such anchor Y let L,H be the first low and high half-gaps. They are O_C(N): there are Ω_C(N) later high half-gaps in the entire opening, all at least H, and the span is O_C(N²). For a fixed Y at most N qualifying starts can use it, since each is a prime at most N ranks earlier. Its profile is determined by the consecutive primes following Y; counting profiles separately only enlarges the upper bound. Thus the Ω_C(N) anchors per start cancel the O(N) reverse multiplicity.

For fixed (L,H,orientation), write δ for the difference of the two discriminants: δ is one of 8(1−2L−H), 8(1+2L+H). Its absolute value is nonzero and O_C(N). At every 7≤p≤z each of the two quadratic tracks traverses every index class, so each discriminant must be a nonresidue. The prime anchor Y≥X is a unit at p. If p∤δ, the total count of simultaneous nonresidue pairs before imposing that Y is a unit is at most (p−1)/4, by the character-sum formula. It follows that even relative to the p−1 unit classes, at most 1/4 survive. If p|δ, the corresponding fraction is at most 1/2. For P the product of those primes, the number of allowed reduced CRT classes divided by φ(P) is at most O(4^(−π(z))·2^ω_z(δ)), with ω_z counting only prime divisors in [7,z].

All Y lie in [X,3X] for X sufficiently large depending on C. Since P≤X^(1/2), [Montgomery–Vaughan Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) bounds each allowed class by O(X/(φ(P) log X)) primes. Summing over classes, then dividing by the number of prime starts (≍X/log X), leaves no log X loss. Finally each δ occurs for O_C(N) profiles. The divisor expansion gives
```
Σ_(d≤K)2^ω_z(d)
 = Σ_(r≤K, r squarefree, all prime factors in [7,z]) floor(K/r)
 ≤ K ∏_(7≤p≤z)(1+1/p) ≪ K log(2z).
```
This proves the bound. The two key normalizations are against total *prime-rank incidences* and total *unit classes*, respectively.

For fixed B>0, the fraction admitting **some** length N with K≤N≤(log X)^B tends to zero uniformly as K→∞ in that range: sum the convergent tail O_C(N² log(2N) exp(−c'N/log(2N))) below the cap, and pay only polylogarithmically many profiles and lengths above the cap against exp(−c'' log X/log log X). This complements the fixed-length-dimension sieve in the anchor note, which is stronger for small lengths. Neither statement rules out near-minimum structures, and neither applies to arbitrary prime-gap tapes or proves the Gilbreath wall.
