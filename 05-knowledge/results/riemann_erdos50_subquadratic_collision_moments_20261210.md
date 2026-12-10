# The marked totient collision formula extends to every real order q>1

December 10, 2026. The [integer-copy theorem](https://github.com/eliottcassidy2000/math/commit/cbee20afc207294061f2ca41f247aef5ae643ee3) determines integer collision orders, and size-biased moments determine real orders q≥2. The previously missing range 1<q<2 follows from a stronger control of late landings: bound the ℓ^q norm of their *binned subprobability measure*, not just the probability of landing near one fixed center.

Let µ be the law of the residue-marked totient sum with nonzero bounded rational marks, independent Bernoulli parameters 1/p, and jumps −log(1−1/p) times the mark. As in the integer-copy theorem, the exceptional primes dividing the modulus may have any fixed nonzero rational marks. For every real q>1, every fixed norm, and L=log(1/h),

    L^q ∫ µ(B(x,h))^(q−1) dµ(x)
      → e^(−qγ) ∏_p [1+(p−1)^(−q)].

This remains a logarithmic-scale result, not a finite-slope theorem.

## Two elementary bin inequalities

Use a fixed grid of half-open cubes of side h in the ambient dimension; for a finite positive measure λ let b(λ) be its cube-mass sequence and ||λ||_(q,h)=||b(λ)||_q. A translated grid cube intersects at most a constant number of original cubes, so ||λ shifted by v||_(q,h)≪||λ||_(q,h), uniformly in v. Minkowski then gives the same bound for convolution by any probability measure.

For fixed q, write r=q−1. A ball of radius h intersects only a bounded list of neighboring cubes. Hölder gives the mixed estimate

    ∫ β(B(x,h))^r dα(x) ≪ ||α||_(q,h) ||β||_(q,h)^r.

We use this for 1<q<2 (so 0<r<1). If µ=g+b, subadditivity of x^r and the estimate above show that the difference between the collision integral for µ and that for g is between zero and

    O(||b||_(q,h)^q + ||b||_(q,h)||g||_(q,h)^r
                         + ||g||_(q,h)||b||_(q,h)^r).

Thus the error is negligible at scale L^(-q) if L||b||_(q,h) can be made small while L||g||_(q,h) stays bounded. The known case q≥2 is not needed for this argument.

## Late landing mass in the ℓ^q norm

Fix a large Q, and take K=h^(-1)L^(-C) with C(1−1/q)>4. Partition (Q,K] into blocks near P of length P/(log P)^2, allowing a truncated last block. The block hazard λ_P=∑ 1/p is O((log P)^(-2)) just by counting integers. The product of probabilities of no singleton in later blocks is O(log P/log K): compare with the empty product using Mertens and the bounded sum of squared hazards. Indeed the no-singleton probability differs from the empty probability by O(λ_P²).

Consider the subprobability measure whose last singleton block is the specified block near P. The rest of the sum is an independent translation distribution after imposing no singleton later, with total factor O(log P/log K). The singleton subprobability itself has mass ≤λ_P and cube masses

    ≪ (1+hP²)/P.

For the latter, on each of the finitely many nonzero rays the consecutive weights at integer indices have spacing ≫1/P². A cube of diameter O(h) therefore contains at most O(1+hP²) possible points per ray, each with weight O(1/P). An ℓ^q norm is bounded by the 1/q power of the total mass times the 1−1/q power of the maximum cube mass. Discarding the hazard factor λ_P^(1/q)≤1 and putting α=1−1/q gives, after scaling by L, the following bound for the sum over all last-singleton measures:

    O(∑_blocks (log P) [P^(−α)+(hP)^α])
      = O_q((log Q)^3/Q^α + (hK)^α (log K)^3).

The series estimate uses the block mesh P/(log P)^2 and holds also for the truncated block. The second term tends to zero by the choice of C. This argument works with rational or irrational nonzero marks from a fixed finite collection; rationality will be used only to separate finite prefix addresses.

The class with no singleton but at least one nonempty block has total probability

    O((log Q/log K)∑_(P≥Q)λ_P²).

The sum of squares is O((log Q)^(-2)) using λ_P≪(log P)^(-2) and summing 1/[p(log p)^2] over p>Q. Its mass, and hence its binned norm, is O(1/(L log Q)). Combining the two cases, the part with any selection in (Q,K] has L-scaled binned norm tending to zero as first h shrinks and then Q grows.

## Separate the finite addresses

In the remaining empty-middle event, extend the empty range to B=h^(-1)L^C. At fixed Q the discarded mass is o(1/L), by Mertens. Also discard tails beyond B of norm greater than h/3; their expectation is O(1/B), so their mass on the empty-range event is o(1/L). These discarded measures have binned norm at most their mass.

The resulting measure g consists of cohorts within h/3 of the finite addresses through Q. These addresses are distinct: clear the mark denominators and use the valuation of the largest differing prime in a coordinate with nonzero mark. At fixed Q, for sufficiently small h, each cohort is entirely within distance h of all its own points and is separated by more than h from other cohorts. Hence its collision integral is exactly the sum of the q-th powers of cohort masses. Each cohort corresponding to the selected prime subset A⊂{p≤Q} has mass

    (e^(−γ)/L)(1+o(1)) ∏_(p∈A) (p−1)^(-1).

Here log B∼L and the retained independent tail event has probability 1−o(1). Different cohorts also occupy disjoint cubes for small enough h, so L||g||_(q,h) is bounded by the q-th root of the same finite-product limit, uniformly in Q after taking h↓0. The limiting L^q-scaled collision integral of g is e^(−qγ)∏_(p≤Q)(1+(p−1)^(-q)). Use the mixed bin inequality for the discarded measure and let Q→∞. The product converges for every q>1, which proves the displayed formula also on the subquadratic range.
