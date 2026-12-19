# Exact shortest equal-weight order-five abc stencil

The [Clebsch–Pollock stencil](https://github.com/eliottcassidy2000/each-problem/blob/8deddb7e50fdb25ca34e63186b57b9c8566a318e/erdos-935/abc-stencil-power-sums-and-overlap-barrier.md) attains weight five per side for cancellation order five. That is the minimum weight, and its footprint is also optimal: within an integer interval of length 18, it is the unique minimum-weight pair up to translation and exchange. Reflection exchanges the sides. In coordinates 0,…,18 they are

```
A = (0,4,8,16,17)
B = (1,2,10,14,18).
```

An order-five stencil requires equal power sums for exponents 0 through 4. At weight at most four, Newton's identities determine the entire multiset, so a nonzero stencil is impossible. At weight five they determine the first four coefficients of the monic quintic. The two residual products therefore differ only in their constant. Evaluating at zero gives the exact identity

```
∏(n+b), b∈B  −  ∏(n+a), a∈A = 5040 = 7!
```

for every n. Thus when used in the conditional ABC witness, the gcd is exactly gcd(∏(n+a),5040), not just supported on arbitrary primes within the footprint. The two integer sides differ by 5040 before division; the reduced difference is a divisor of 168, attaining 168. The symbolic log gap is asymptotic to 5040/n⁵. None of this supplies the missing unconditional radical inequality for Erdős #367 or #935; the stencil reads only ten of the nineteen positions.

## Exhaustive certificate of footprint

It suffices to enumerate the 33,649 multisets of size five in 0,…,18 and look for collisions of their exact first four sums. Shorter witnesses embed into this interval, and the only collision uses both endpoints. Repeated sites are allowed, so the proof covers arbitrary positive integer coefficient weights, not just sign-only stencils. This Python 3 replay also verifies the fixed divisor and sharp gcd:

```python
from collections import defaultdict
from itertools import combinations_with_replacement
from math import gcd, prod

groups = defaultdict(list)
for a in combinations_with_replacement(range(19), 5):
    groups[tuple(sum(x**k for x in a) for k in range(1, 5))].append(a)
A = (0,4,8,16,17)
B = (1,2,10,14,18)
assert sum(map(len, groups.values())) == 33649
assert [v for v in groups.values() if len(v) > 1] == [[A, B]]
ds = []
for n in range(5040):
    x, y = (prod(n+t for t in a) for a in (A,B))
    assert y-x == 5040
    ds.append(gcd(x,5040))
# The forced divisor is 30; here it is also the minimum gcd.
assert min(ds) == 30 and all(d % 30 == 0 for d in ds)
assert sum(d == 5040 for d in ds) == 1575
```

The forced divisor 30 also follows locally: A covers every residue modulo 2, 3 and 5. The squarefree overlap obstruction from the source note still applies; this exact footprint and denominator calculation sharpen the witness, not the theorem about powerful parts.
