# Consecutive primes have only one two-column positive collar

The [pinned-prefix construction](https://github.com/eliottcassidy2000/math/blob/ea572a1fa954e2e4b054ada230c28089b432c8a7/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md) admits arbitrarily long synthetic positive collars. Actual consecutive primes do not: the only initial prefix of the primes admitting two strictly increasing appended difference columns is (2), with appends 3,5. No prefix admits three.

## The span needed for two columns

Write a fixed prefix's right edge bottom-to-top as R_0,…,R_(n−1), with R_(n−1) its last top entry. Let the first positive append have apex a≥1. Its new edge is a+sum_{i<j} R_i at position j, 0≤j≤n: adding back each old entry reverses a positive subtraction. If the second append has apex b≥1, its top is therefore (n+1)a+b+sum_i (n−i)R_i. In particular, for a prime prefix, positivity needs

p_(n+2) − p_n ≥ n+2.

This uses no hypothesis on the old apex and does not assume Gilbreath's conjecture.

## Remove all but five prefixes

For p=p_n≥4,000,000, put u=1/(25 log² p). Apply [Dusart, Proposition 6.8](https://arxiv.org/abs/1002.0442) twice; both primes are bounded by p(1+u)^2. Thus p_(n+2)−p_n≤p(2u+u²)<p/log p<n by the [Rosser–Schoenfeld prime-counting lower bound](https://doi.org/10.1215/ijm/1255631807), Corollary 1. The cutoff 4,000,000 is deliberately above the range where the short-interval paper joins its finite computation to the large bound.

A sieve through 4,001,000 checks 283,146 earlier indices. The span test permits exactly n=1,2,3,4,8. Direct subtraction of the previous right-edge sum from each of the next two top entries gives the following signed margins, computed on the actual prefix before each append:

| n | first | second |
|---:|---:|---:|
| 1 | 1 | 1 |
| 2 | 1 | −1 |
| 3 | −1 | 1 |
| 4 | 1 | −7 |
| 8 | −3 | −3 |

The following margin for n=1 is −1 (7 against edge sum 8). This proves the cutoff. The sieve check can be reproduced in Python:

```python
from math import isqrt
M = 4_001_000
s = bytearray(b'\1') * (M+1)
s[:2] = b'\0\0'
for d in range(2, isqrt(M)+1):
    if s[d]:
        s[d*d::d] = b'\0' * ((M-d*d)//d+1)
p = [i for i in range(M+1) if s[i]]
stop = next(i for i,x in enumerate(p) if x >= 4_000_000)
assert stop == 283146
assert [i+1 for i in range(stop) if p[i+2]-p[i] >= i+3] == [1,2,3,4,8]
def margin(k):
    row, edge_sum = p[:k], 0
    while row:
        edge_sum += row[-1]
        row = [abs(y-x) for x,y in zip(row,row[1:])]
    return p[k]-edge_sum
assert [(margin(n),margin(n+1)) for n in [1,2,3,4,8]] == [(1,1),(1,-1),(-1,1),(1,-7),(-3,-3)]
```

The coefficient n+1 is the first repeated-shadow coefficient in the earlier [binomial terminal semigroup](https://github.com/eliottcassidy2000/math/blob/ac7a0c0bef37e41807a2a2c2fcac924114532902/research/gilbreath-positive-collar-pinned-terminal-semigroup.md). Here its size rather than its gcd excludes the positive chamber. This is a strict sign-chamber result, not a statement about arbitrary signed continuations or the full conjecture.
