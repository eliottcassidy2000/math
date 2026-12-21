# Optimal odd Sylow detector banks for equal-time split ternary endpoints

For the [split ternary timing collision](https://github.com/eliottcassidy2000/math/blob/0c7f159335f95e38076e9403290cf86111e489a1/research/euclid-split-ternary-terminal-order-divisibility-and-odd-prime-blind-spots.md), the odd part of the terminal order ratio is 2^n−1, with n=b+1 running through all integers n≥4. An odd Sylow prime ℓ distinguishes the two terminal orders exactly when ord_ℓ(2)|n. We seek the best finite bank for these particular equal-time pairs, not for arbitrary groups.

## Optimal asymptotic coverage

With k named odd Sylow primes, the smallest possible natural density of missed collision indices is
    ∏_(j=1)^k (1−1/q_j),
where q_1,…,q_k are the first k primes. It is attained by choosing one odd prime ℓ_j with ord_(ℓ_j)(2)=q_j for every j.

Proof: any order d≥2 is divisible by a prime q, and the multiples of d are contained in the multiples of q. A detector of order q exists: any prime divisor of 2^q−1 has order q, since q is prime and order 1 would require dividing 2−1. Replace every composite order by such a prime order; this only increases coverage. Repeated replacement orders can be discarded, then filled with further distinct prime orders until there are k. Distinct prime orders admit exact CRT independent residue avoidance, giving missed density ∏(1−1/q). The factor is strictly increasing in q, so the minimum occurs at the first k primes. Choices for different orders always come from different Sylow primes. For instance, Sylow primes 3,7,31 have orders 2,3,5 and miss exactly density 4/15.

This is an exact design optimum over **all** choices of odd Sylow primes, not an estimate treating the original orders as independent. In particular choosing a Sylow prime of composite order can never improve optimal coverage. This contrasts with prime-order *existence* only: even granting arbitrarily large choices of odd primes, a fixed budget cannot rule out positive-density timing collisions.

## Exact finite coverage

For every N≥9 the fewest odd Sylow primes needed to distinguish all colliding pairs with indices 4≤n≤N is π(N). For the lower bound, test n=4, n=9, and every prime n between 5 and N. A detector that hits 4 has order 2 or 4; one that hits 9 has order 3 or 9; and one that hits a prime q≥5 has order exactly q. These order requirements are disjoint, proving necessity. For sufficiency, choose one detector of each prime order q≤N. Each n between 4 and N has such a prime divisor. For 4≤N≤8 the same argument gives π(N)−1: choose order 2 and any prime orders ≥5≤N, while order 3 is not required because the only composite odd index divisible by 3 in this range does not occur. This uses a marked collision index, not a claim about prime pairs of consecutive primes or about halting universality.
