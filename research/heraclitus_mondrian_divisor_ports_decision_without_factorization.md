# Decide a Mondrian divisor-port menu without factoring its area

The [divisor-port identity and exact 42-piece realization](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) reduce a supplied rational prototype and fixed area to a positive integer M and an explicit set B of blocked divisors of M. Each tile pair blocks at most one divisor. The exact count is tau(M)−|B|, but **deciding whether it is positive does not require computing tau(M), enumerating the divisors, or factoring M**.

## An exact polynomial-time completeness test

The algorithm below takes M and the explicit list B in binary. Filter nondivisors and deduplicate. If either endpoint 1 or M is missing, answer YES (an aspect exists). Otherwise call an element b>1 of B *minimal* if it has no proper divisor greater than one in B. Compute those elements by pairwise divisibility tests.

1. If any minimal element is composite, answer YES. A proper nontrivial divisor of that element is necessarily missing from B. Test primality by [AKS](https://annals.math.princeton.edu/2004/160-2/p12), not by attempting to construct its factors.
2. Otherwise all the minimal elements are prime. Strip exactly their powers from M by repeated division. If the residual integer is greater than one, answer YES: any prime factor of the residual is missing, since every prime in B would have been minimal and stripped.
3. Otherwise the list itself supplied the complete factorization of M. Form the product of the prime exponents plus one. Answer YES iff this product exceeds |B|; equality means every divisor was blocked.

For M=1 this says directly that its only divisor 1 is allowed unless blocked. All steps are polynomial in the explicit bit size: at most |B|² divisibility tests, |B| primality tests, and logarithmically many divisions per supplied prime. The inverse reduction from prototype to B uses just the marked denominator lcms and pairwise rational arithmetic. For example, with normalized tile heights r_i and seed height denominator lcm D_h, the collision equation gives the candidate d²=A/(k D_h² r_i r_j). Reduce this rational exactly, then apply an integer square-root check and a divisibility check. This produces at most one candidate per pair, all in polynomial bit time. This gives a decision algorithm for a supplied rational profile with free integral aspect and prescribed area, not a graph-selection algorithm.

## Decision versus construction

When the final step knows all prime powers and some divisor is unblocked, one can generate divisors until finding a witness after at most |B|+1 generated values. A composite minimal element or a residual factor need not give a divisor explicitly. For the *abstract list problem* with B={1,M} and M a composite integer, constructing any unblocked divisor is exactly finding a nontrivial factor, even though deciding that it exists is just compositeness testing. The theorem does not assert that every such abstract list comes from a physical Mondrian profile, so this is not a factoring-hardness reduction for actual Mondrian layouts.

Example: M=30 with B={1,6,10,15,30} is accepted immediately because the minimal element 6 is composite. With B={1,2,3,6,10,15,30} the minimal elements are 2 and 3, leaving residual 5 and exposing another missing divisor. With B={1,2,3,5,6,10,15,30}, all factors are supplied and the count agrees, so the list really blocks every port. These distinguish the three branches without changing the geometric input model.
