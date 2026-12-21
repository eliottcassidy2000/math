# How many omitted characters still force a one-outlier optimum?

The [single-omission prime-clock result](https://github.com/eliottcassidy2000/math/blob/834ad794df2df0e01dcc17c235d5725b3bdf7e/research/riemann-arithmetic-tensor-two-orbit-all-mass-prime-frontier.md) and [Littlewood's mirror-half extension](https://github.com/eliottcassidy2000/math/blob/6f22e25a94fa03cb739516addaeaac745b82db5c/research/littlewood-arithmetic-tensor-mirror-halves-all-mass-pareto.md) compare a nonconcentrated integer tape with a one-outlier tape. For an odd prime p, take any half-system of representatives of nonzero characters up to sign, and omit any s of them. The orbit cost is the sum of minus log normalized Fourier magnitudes at retained characters. This compares each such cost individually, hence also any collection of these budgets.

**Two uniform guarantees.**
1. If 21s≤p−1, every measure on at least three sites costs strictly more than **every** one-outlier, for every mass m≥3. This shaves the constant 24 in the arbitrary odd-group bound when the group is prime.
2. At large mass much more can be discarded. For any fixed σ<0.137307743… (a fraction of p, or about **27.46% of a full half-system**), for all sufficiently large primes p and all sufficiently large m, the same conclusion holds uniformly over all s≤σp and all placements. The exact limiting threshold of the sufficient comparison below is the unique root in (0,1/4) of π−2πσ=3 sin(2πσ). This is a sufficient range, not a claim that the true frontier changes at its endpoint.

**All-mass bound.** Put P=Σ_(x<y)w_x w_y≥2m−3. At frequency k the loss in squared modulus is 4/m² times the sine-square-weighted pair sum. The full half-system contributes p/4 sine-square mass per pair, and each omission costs ≤1. Jensen with h=(p−1)/2−s retained terms gives the lower bound
```
−h/2 · ln(1−P(p−4s)/(h m²)).
```
For a one-outlier use the full prime half-system product, which gives cost strictly below (p/2)ln[m/(m−1)]. With t=1/m, a=2(p−4s)/(p−1−2s), b=2p/(p−1−2s), it suffices to show (1−t)^b−1+2at−3at²>0. Its second derivative is negative on 0≤t≤1/3: for s≥1 we have a≥34/19 and 2≤b≤(42/19)(23/22); for s=0 we have a=b∈[2,3]. At t=1/3 write σ=s/(p−1), u=1/(p−1). The difference decreases with σ and increases with u. For the latter, the derivative has sign ln(2/3)(2/3)^b+1/3>0 because b≥2. Hence the worst endpoint under σ≤1/21 is bounded by the limit u=0, σ=1/21, namely (2/3)^(42/19)−23/57>0, equivalently 2^42·57^19>3^42·23^19. Strict concavity and the value zero at t=0 finish the comparison.

**Finite sine-sum criterion behind the larger range.** Let g_i=sin²(πi/p), 1≤i≤(p−1)/2, in increasing order. Define E₋=p/4−sum of the s largest g_i, and E₊=p/4−sum of the s smallest. As p is prime, multiplying by any nonzero difference permutes the sign-pairs, so each pair against any retained system has sine-square sum in [E₋,E₊]. Thus a multisite measure costs at least 2P E₋/m² from −ln(1−v)≥v. A one-outlier costs at most 2(m−1)E₊/[m²(1−4(m−1)/m²)] from −ln(1−v)≤v/(1−v). The comparison is strict if
```
(2m−3)/(m−1) · (1−4(m−1)/m²) · E₋ > E₊.
```
The ratio E₊/E₋ is nondecreasing with s: the next amount subtracted from E₋ is at least the next amount subtracted from E₊. Uniform Riemann-sum estimates for s/p≤σ give at the top endpoint
```
E₋/p → 1/4 − σ/2 − sin(2πσ)/(4π),
E₊/p → 1/4 − σ/2 + sin(2πσ)/(4π).
```
The prefactor tends to 2 with m, giving exactly the stated root for this sufficient comparison. Both limits retain a strict gap for any fixed σ below it, so the result is uniform as asserted, not a sequential limit requiring m to grow first.

For all these guarantees a two-site tape is weakly improved by putting one of its sites at weight one and keeping its distance: every loss term is monotone in the product of the two weights. Consequently no extra multisite corner can appear in the guaranteed ranges. Thin separately capped systems, including the Fano marking, are not covered. All statements are about formal finite-clock tapes.
