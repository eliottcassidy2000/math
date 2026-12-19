# Exact fourth-anchor exclusion through 10^240 at discard one

The four [locally admissible threshold-12 orders](https://github.com/eliottcassidy2000/math/blob/00b3ec118731e729cc0b98f27b6fd820a9d54866/research/erdos-935-threshold-twelve-interior-pack-exact-adelic-orders.md) have no integer realization with fourth-power anchor W⁴ ≤ 10^240. This is a finite exclusion for the stated exact pack, not a full Erdős #935 result. It complements the [proved remainder-sensitive asymptotic bound](https://github.com/eliottcassidy2000/math/blob/36c7a073a776dfdc7646c05ffac9f263fa9ee010/research/erdos935-remainder-five-determinant-gap.md).

Build a membership set of all odd a^12 b^(12+r) up to 10^60+1 with b odd squarefree, for each r=1 and r=5. Odd primes of W−1 and W+1 are disjoint from the other factors of W⁴−1, so both of their odd parts must belong to this same family. For even W, W−1 itself is odd. For odd W, exactly one of W−1,W+1 has 2-valuation one. Thus every possible W is tested by trying the three starts h+1, 2h+1, 2h−1 for each named odd part h. No scanning up to W or large integer factorization is necessary.

The two sets contain 184,439 and 86,779 distinct odd parts, respectively. Their 531,792 and 250,550 in-range candidate reads leave W=3 alone on either branch (counts include repeated candidate reads). But 3⁴−1=80 has an exact valuation one at 5, so neither branch survives. Every positive anchor W≥2 up to 10^60 is covered.

[Reproduce with Node](../04-computation/erdos935-fourth-anchor-short-factor-gate.js).
