# MC3 antichain division can erase a composite common core for decision, but not for counting

Extend the [prime-power antichain divisor theorem](https://github.com/eliottcassidy2000/math/blob/b01b4f5e3061a41423129470bf3a8cad2abd8a0e/research/mc3_prime_power_antichain_division_and_binary_exact_count_20261215.md) and [binary unranking](https://github.com/eliottcassidy2000/math/blob/c65f55d7b3b1839a490a4c9b54c10d13d946a984/research/mc3-prime-power-antichain-binary-unranking.md). Let d be a common divisor of the divisor periods, canonically their gcd. Assume the target support is an antichain under divisibility, and every divisor period after dividing by d is a prime power or 1. The original periods may have arbitrary composite factors in common.

**Decision and construction are polynomial on the binary cycle lists, with no factoring oracle.** Exact counting and indexed unranking also remain polynomial when the physical degrees of freedom in every eligible output group form a single prime chain (criterion below). Unrestricted counting in this enlarged family is at least as hard as integer factorization under deterministic polynomial-time Turing reductions, already with one input and one output period. This is a distinction between producing a positive lift and recovering how many lifts fit the same report.

## Recover the hidden common core without factoring it

Every target period must be a multiple of d; divide those periods by d but keep their multiplicities. Write each divisor period as d a. For an actual candidate quotient period t set `g=gcd(d,t)`, `u=t/g`. The cycle product identity in [the MC3 primary source](https://arxiv.org/html/2504.11943v2) gives
```
lcm(da,t)=d·lcm(a,u),     gcd(da,t)=g·gcd(a,u).
```
Both identities follow prime-by-prime, or by the product identity for gcd and lcm after proving the first one. Thus u identifies its normalized output tuple, and g multiplies every coefficient of that tuple's column by the same integer. For fixed u the possible g are *exactly*
```
g₀(u) | g | d,     g₀(u) = product_(p|u) p^v_p(d).
```
Necessity and sufficiency follow from the equality gcd(d,gu)=g. The factor g₀ is computed without factoring d: repeatedly take the gcd of u with the remaining part of d, divide it out and accumulate until the gcd is 1. There are at most log₂ d nontrivial steps.

Apply the normalized prime-power antichain theorem to enumerate the eligible u and group their columns by identical ordered LCM tuples. Within each group the u form a divisibility chain, and different groups have disjoint supports in the target. Let u₀ be the smallest member of one group. Its actual period t₀=u₀g₀(u₀) divides every physical period t=ug in the group: u₀ divides u and g₀(u₀) divides g₀(u). For a fixed tuple the actual column scales by t/t₀, since the contribution to an output period b is multiplicity(a)·(da)t/b. Therefore each group receives the entire restricted target if and only if that restricted vector is a nonnegative integer multiple M of the actual t₀ column. If it is, take M copies of the actual t₀ cycle. A target coordinate uncovered by any group forces failure. All enumeration and divisibility work remains polynomial in the binary input.

Simply solving the normalized division problem without the g₀ charge would be wrong. For divisor C₂ and target C₄ of multiplicity one, the normalized instance has divisor C₁ and target C₂, but the desired actual 4-cycle is hit with multiplicity at least 2. The common scale can be erased in the *tuple label*, not in its multiplicity.

## At the canonical gcd, the adjusted residual report is unique

When d is the full gcd, the normalized divisor support has gcd 1. Under the hypothesis it therefore either contains 1 or has two distinct prime bases. The normalized antichain theorem then makes every tuple group a singleton. The actually observed report fixes, for each eligible residual u, the single integer weighted multiplicity M in units of the minimal physical period u·g₀(u). In particular **all remaining quotient choices are entirely optional divisors of d/g₀(u)**, not ambiguity about the normalized periods or their adjusted multiplicities. The canonical gcd is enough to recognize the promised lane: if some common divisor produces only prime powers and 1, dividing further by their gcd cannot leave that class.

## The exact chain boundary for the counting proof

Within a normalized group with more than one u, the peer theorem shows that all differences use just one prime ℓ; the ratio u_max/u₀ is a positive power of ℓ. If there is only one member, omit ℓ. Put D=d/g₀(u₀). The set of primes whose exponents can vary in the physical periods of the group is exactly
```
support(D) union {ℓ, if the normalized group varies}.
```
Primes outside this union are fixed. If the union has size at most one, the physical periods form a divisibility chain. Conversely two primes dividing D vary independently already at u₀, giving incomparable periods. If D has one prime q≠ℓ and the normalized chain varies at ℓ, take the smallest u with the extra q factor and a larger u with its forced g only. The latter has a larger ℓ exponent and a smaller q exponent, so these are incomparable. Hence the criterion is an equivalence, not just a convenient sufficient test.

One can check the criterion without factoring d: test whether D is 1 or a prime power using exact roots and primality testing; when the normalized chain varies, compare its single prime with that of D. In a chain group enumerate the physical degrees by g=g₀(u) times the optional powers of that prime, deduplicate, and divide every period by t₀. The earlier compressed denomination-chain count and unranking apply to M. Thus the tractable counting lane gains genuinely composite d without losing the binary guarantee. In the canonical normalization the condition simplifies to every active optional core d/g₀(u) being a prime power or 1.

## Factorization-hardness of the unrestricted exact count

Given d>1, take divisor C_d and target M C_d. Every quotient period must be a divisor t of d, and its weight at the unique target coordinate is t. Thus the answer is the number of partitions of M using divisors of d, with unrestricted multiplicities. It is 1 for M less than the smallest prime factor of d (the all-ones partition), and at least 2 thereafter. Binary search on 1≤M≤d with an exact count oracle recovers that least prime factor, including the case d is prime. Strip it from d and repeat. There are polynomially many queries of polynomial bit length. In fact the yes/no test “is there a quotient other than the supplied all-ones quotient?” already suffices for this reduction. We are not claiming NP-hardness or #P membership for unrestricted succinct counting with potentially very long witnesses.

Every one of these instances has a trivial positive quotient, so this is a clean separation between the tractable existence problem and the factoring barrier for naming the rest of its fiber. The common d is an exact analogue of a marked scale that survives in the coefficient equations even when the visible tuple ignores it. This is a finite statement about cycle division, not a construction of the Project 11 comparison.

A direct replay compared the normalized tuples and all physical lifts on 13500 small cases; the same cases checked the chain criterion and divisibility by the least physical period.
