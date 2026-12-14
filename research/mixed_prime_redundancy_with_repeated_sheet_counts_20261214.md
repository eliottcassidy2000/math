# Repeated sheet counts can make a robust Frobenius bank cheaper

The [degree-budget theorem for distinct sheet primes](https://github.com/eliottcassidy2000/math/blob/91d2eca536826e0271bac95e6676097f49ce886d/research/mixed_prime_hall_minimum_total_degree_robust_budget_20261214.md) charges each auxiliary field its full degree. Allow several auxiliary fields with the same sheet prime, counting each separately in the cost and in the error budget. The resulting distinction is between independent field coordinates and independent prime directions.

Let the distinct sheet primes be S, with multiplicities c_p≥1. Let d≥2 be the base degree and r=2e+b the overhead for e unknown corruptions and b flagged erasures. Then the bank guarantees universal exact recovery iff

    sum_(p in S minus J) log(2p) > log(2d)
    for every J⊆S with sum_(p∈J)c_p ≤ r.

This is an exact finite criterion, with no statistical assumption. Independent auxiliary extensions of the same prime order can be built with fresh inertia primes as in the [arithmetic realization](https://github.com/eliottcassidy2000/math/blob/62965f5774b27b44ecda7974676118e5f0a4aa57/research/hall_mixed_prime_arithmetic_auxiliary_lifts_and_exact_peeling_20261214.md), so copies can be genuinely separate fields, not duplicated data.

## Proof of the weighted tolerance criterion

Two different base cycle types whose legal records agree in even one coordinate of sheet prime p necessarily share the line sums in that prime direction. If their records have Hamming distance at most r, the set J of primes where they agree on *no* coordinates thus has total multiplicity at most r. By the [mixed-prime trade theorem](https://github.com/eliottcassidy2000/math/blob/7a2f81d25aab7eed2e5871dd33e94c6e02ee1543/research/signed_frobenius_mixed_prime_exact_erasure_threshold_20261214.md), agreement on the remaining nonempty set requires d≥(1/2)prod_(p∈S minus J)(2p). The empty remainder provides vacuous agreement, and also fails the displayed strict inequality. Conversely if that threshold fails for some affordable J, the checkerboard collision for S minus J can be copied on every occurrence of each of those primes. The other coordinates contribute at most r disagreements. For the empty remainder take arbitrary distinct base types. The standard error-and-erasure distance criterion now proves the claim. This prices universal guarantees in the same unrestricted permutation model as the original distinct-sheet theorem.

## Sharp budget within equal replication

With a fixed integer a≥1 copies of every chosen prime, adversarial loss can remove at most floor(r/a) prime directions. The worst choice removes the largest primes, because log(2p) is increasing. Thus the problem is *exactly* the distinct-prime optimization with effective overhead floor(r/a), with the final cost multiplied by a.

For r~β log d/log log d and constant β≥0 (interpret β=0 as little-oh), its sharp asymptotic total degree is therefore

    [ (a+2β+β²/a)/2 + o(1) ] · d(log d)²/log log d.

In particular two fields at each chosen prime beat every distinct-sheet bank as soon as β>sqrt(2). The optimal integer a in this equal-replication family increases from a to a+1 when β passes sqrt(a(a+1)); this follows by subtraction of the displayed coefficients. For example at β=2, double replication has coefficient 4, compared with 4.5 for distinct primes. No claim is made that uniform replication optimizes all multiplicity profiles; the exact weighted criterion is the starting point for that optimization. Repetition buys redundancy against faults, not new information on an honest prime direction.
