# First exits from the frozen 25-prime square-sum bank

Status: unconditional elementary statements; the two first-cycle thresholds are finite exact. Neither a claim of infinitely many exits for one specified port nor a solution of Erdős #600.

Inspired by the [Slack archive route](https://app.slack.com/archives/C0CR5PHT4LR/p1797185155262829), the [first-25 prime atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md), and the [Ogg actual-label control](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md).

## Global exclusion versus first appearance

Vertices are primes and distinct p,q are adjacent iff p+q is square. The bipartition is primes 1 mod 4 together with 2, versus primes 3 mod 4. For odd endpoints the sum is an even square, so endpoints have opposite classes; for 2 the square is odd and the other endpoint is 7 mod 8. Thus no odd cycle can appear, even after extending beyond the bank and keeping 2.

The frozen first 25 primes have exactly three isolated ports, 37,43,67. Their first external primes are 107,101,257, respectively, at even roots 12,12,18. For 67 the earlier eligible roots 14 and 16 give 129 and 189, both composite. For 37 and 43 the first eligible root already works.

The *entire* three external neighborhoods are pairwise disjoint, not just their first contacts. The port 37 is on the other side of the bipartition from 43 and 67. The other pair has gap 24, which cannot be the difference of two even squares: dividing by 4 would make 6 the difference of two integer squares, which is impossible mod 4.

## Exact collision test and arbitrary-size disjoint registers

For distinct odd p<p' and a common neighbor q, write p+q=a² and p'+q=b². The roots are positive and of equal parity. Then
`p'−p=(b−a)(b+a) >= 4sqrt(p+q)+4`.
Conversely enumerate positive factor pairs d<e of p'−p of the same parity, set a=(e−d)/2, b=(e+d)/2, and keep q=a²−p only when q is a prime distinct from both ports. This gives all common neighbors exactly and implements the parity restrictions without any heuristic. In particular, any odd-prime ports in an interval of width at most 4sqrt(X), with left endpoint at least X, have globally disjoint neighborhoods. Partitioning [X,2X] into O(sqrt(X)) intervals of that width and using the prime number theorem gives some register with Omega(sqrt(X)/log X) odd-prime ports for every sufficiently large X. This controls collisions, not whether each register has contacts.

The first C4 by maximum vertex is (2,7,29,167), with successive square roots (3,6,14,13). Removing 2, the first is (13,3,193,131), roots (4,14,18,12). Keeping 2 therefore changes the earliest even-cycle threshold without producing an odd cycle. These minima are finite statements obtained by testing every two vertices on one bipartition side for two shared contacts on the other. The following replay checks the bank and both thresholds; it does not extrapolate beyond the finite range.

```python
from itertools import combinations
from math import isqrt

def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
def edge(p,q):
    return p != q and isqrt(p+q)**2 == p+q

P = [p for p in range(2,258) if prime(p)]
B = P[:25]
isolated = [p for p in B if not any(edge(p,q) for q in B)]
assert isolated == [37,43,67]
assert [(p,next(q for q in P[25:] if edge(p,q))) for p in isolated] == [(37,107),(43,101),(67,257)]
def cycles(P):
    L = [p for p in P if p == 2 or p%4 == 1]
    R = [p for p in P if p%4 == 3]
    return sorted((max(a,b,c,d),a,b,c,d) for a,b in combinations(L,2)
                  for c,d in combinations([q for q in R if edge(a,q) and edge(b,q)],2))
assert cycles(P)[0] == (167,2,29,7,167)
assert cycles(P[1:])[0] == (193,13,193,3,131)
```

For an Erdős #600 donor/recipient construction this gives a class of arithmetic contact graphs with no 4-cycle near a sufficiently short port register. It does not realize or repair an arbitrary extremizer: a graph of candidate contacts is not the triangle-support graph.