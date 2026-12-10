# A positive grade-one switch through v₃(D)=120

Let n be a minimum-grade odd preimage among all odd n for which the odd part of φ(n) equals D. For every such D with v₃(D)≤120, there is an explicit odd preimage of the same odd part and one grade higher. In particular Carmichael holds on these rays. This branch reduction does not establish a new classical size lower bound or resolve the [full conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

With v₅(D),v₁₇(D)≤1, the grade-one neighbor can be chosen to omit 5 and 17, and the [eight-grade bank](https://github.com/eliottcassidy2000/math/commit/4d58e98d30c852af067a5be95c7f337cd7fff1c1) follows across this full range. If 257 and 65537 are absent from D, the bank has length 32. What extends the earlier argument is charging each *already selected* prime to the next generation of actual switches, not just using a test for missing labels.

## The raised-prime closure

Denote by "raised" a prime q whose exponent in n is at least two. If 3 does not divide n, insert 3 at cost one. A minimum cannot contain 3 to exactly the first power (delete it). So write its exact power of 3 as 3^(t+1), t≥1.

Let C be a squarefree product of previously identified raised primes other than 3. Let p=1+2^u·3^e C be a new prime. These are two explicit grade-one switches if p is absent:

* For u=1 and 1≤e≤t, use n p/(3^e C). All old labels remain, and the removed odd factors in φ are exactly 3^e C. The grade rises by one.
* For t=e=1 and u=2, use n p/(9C). The whole 3² disappears, giving up odd part 3 and one unit of grade; the new p replaces the odd part and spends two units.

Both moves change actual prime powers, not just the support roster. In both cases if p is already selected but only to the first power, delete p, increase the exponent of 3 by e and those of the primes of C by one. This preserves D and strictly **lowers** the grade, contradicting minimality. Thus, in the absence of a grade-one switch, p is raised. Its contribution e to v₃(φ(n)) is distinct from the contribution t from the 3-power and from those of all previously listed p. A search can therefore either produce a literal switch on the original n or certify a strictly increasing v₃(D) lower bound as it forces more raised labels.

This also closes the previous small cusp without search: with t=1 and 7 and 13 already raised, 43 and 79 are eligible unit insertions and 157 is eligible by replacing 9 and reducing the exponent of 13. If all three already occur they each consume an additional 3 in the totient.

## Deterministic certificate

The following Python 3 replay uses exact trial division. It verifies two finite certificates, not a probability guess about primality. Start separately with t=1 and t≥2. The latter certificate uses only e=1,2 and the first type of switch, so it is uniform in t≥2. In both cases take C with up to three distinct already forced factors. Every pass uses only the preceding pass as parents.

```python
from itertools import combinations
from functools import cache
from math import isqrt, prod

LIMIT = 10**10
GOAL = 121

@cache
def prime(p):
    return p > 2 and p % 2 == 1 and all(
        p % d for d in range(3, isqrt(p) + 1, 2)
    )

def closure(is_t_one):
    raised = {3}
    choices = ((1, 1), (2, 1)) if is_t_one else ((1, 1), (1, 2))
    weight = 1 if is_t_one else 2
    for _ in range(50):
        parents = sorted(raised - {3})
        candidates = {}
        for size in range(4):
            for factors in combinations(parents, size):
                c = prod(factors)
                for u, e in choices:
                    p = 1 + 2**u * 3**e * c
                    if p < LIMIT and p not in raised and prime(p):
                        candidates[p] = e
        for p in sorted(candidates):
            raised.add(p)
            weight += candidates[p]
            if weight >= GOAL:
                return (weight, len(raised) - 1, p)
        if not candidates:
            break
    raise AssertionError("certificate did not close")

assert closure(True) == (121, 120, 602660533)
assert closure(False) == (121, 82, 8873763967)
```

The same ordered certificates were checked independently using a separate sieve of all primes up to 100,000 as exact trial divisors. In the no-switch case, the indicated sums force v₃(D)≥121. For the bank, the minimum omits 5 and 17 by the earlier normalization. The switches above introduce only primes congruent to 1 modulo 3, or introduce 3 itself, so do not reintroduce 5 or 17. The same observation applies to 257 and 65537. The old distinct binary-cost lifts can therefore be used on the actual neighbor.

## Relation to existing work and next test

This proof combines the [marked residual-divisor insertion test](https://github.com/eliottcassidy2000/math/commit/9d8f1625f0fe842b33dbc39b9c040f466f0dfd34) with the cost-two **replacement** at t=1. It does not strengthen the numerical size bound in [Ford's study](https://arxiv.org/abs/1104.3264). The capped construction is not a proof that either closure is infinite. In particular, turning one or both closure processes into a theorem of infinitude would need a new unconditional prime-production argument, not a bigger cutoff.

Three archive sources: [Session 219's Fermat-hole calculation](https://github.com/eliottcassidy2000/math/commit/fbaf4ba893a11ba0953a8690a571ea514b07d22f) supplied the original preimage-count bank and suggested checking the actual missing supplier; [the Syracuse primitive-clock census](https://github.com/eliottcassidy2000/math/commit/9289353766d94a48a36e6d7e27090e77b5e9b11c) suggested separate pinned recursions at the first and higher 3-adic depths; [the octonion seven-point spectral audit](https://github.com/eliottcassidy2000/math/commit/a86b99f92383631a68ba378c4b4142ffcd143180) suggests checking exact and lower-order traces separately. The parallel recoloring result that one should not pay twice for the same child motivated the disjoint prime-valuation charge. The packet-saturation work suggested reusing a gate as a parent only after proving its exact mark really is raised. No implication to those external topics is asserted.
