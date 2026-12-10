# LRC(14): exact two-shell prime clocks are doubling cycles

**Status: PROVED** for prime-denominator witnesses in the stated range, with a **FINITE-EXACT** CRT control. No bound on the full real-time problem. The threshold is 1/14 for 13 nonzero relative speeds; see the repository [LRC frontier](../../00-navigation/CURRENT-FRONTIER.md#lrc14) and [Perarnau–Serra's survey](https://arxiv.org/abs/2409.20160) for the standard formulation.

Fix a prime p with 28<p<42. If some speed is zero modulo p, no time a/p is good. Otherwise identify opposite nonzero residues in G=F_p^*/{±1}. A speed v forbids precisely the two projective time residues v^(-1) and 2v^(-1), because 1 and 2 are the only strictly positive least absolute residues below p/14. Multiplication by 2 permutes G into cycles. Regard each speed class as selecting the edge from x=v^(-1) to 2x. Repeated speed classes select the same edge, not additional edges.

## Exact decoder and enumeration

A projective time is good iff **both** of its incident edges are omitted. In a cycle with at least one selected edge, an omitted run of length l contributes l-1 such vertices. A wholly omitted cycle contributes its full length. Every good projective time gives two distinct good numerators modulo p.

For a cycle of length L, let x mark omitted edges and y mark good projective numerators. Its enumerator is
`trace([[1,x],[1,xy]]^L)`.
Indeed each matrix entry from old omission bit b to new bit c contributes x^c y^(bc). Take the product over the cycles. The trace enforces wraparound, and hence counts good vertices at the seam as well. The coefficient of x^r y^j counts labelled sets with r omitted edges and j good projective times. At y=0 this is the product of the ordinary independence polynomials on the cycles: failure is exactly that the omitted edges contain no consecutive pair.

A cardinality-only lower bound, sharp across all placements of m distinct occupied edges, is also explicit. Put V=|G|, K=sum floor(L/2), and let o be the number of odd cycles. At most
`2 min(m,K) + min(max(m-K,0),o)`
vertices can be covered. In a length-L cycle, up to floor(L/2) disjoint edges cover two vertices apiece; in the odd case the next edge covers the last vertex; every additional edge contributes zero. Filling these marginal gains in order attains the claimed bound, so the minimum good count is twice V minus twice this coverage.

| p | Doubling cycles | Minimum distinct speed classes that can block p | Blocking class-sets of size 13 |
|---:|:---|---:|---:|
| 29 | 1 × 14 | 7 | 14 |
| 31 | 3 × 5 | 9 | 90 |
| 37 | 1 × 18 | 9 | 1782 |
| 41 | 2 × 10 | 10 | 2640 |

For a replay, compute L as the first positive j with 2^j=±1 mod p. Then multiply identical cycle polynomials. The number of independent k-sets on an L-cycle is (L/(L-k))*binom(L-k,k), obtained by marking a selected site and distributing the nonempty cyclic gaps. In particular the same labelled per-cycle counts can give different answers: at p=31 omit two edges in one 5-cycle and none in the others; adjacent omissions give two good numerators, separated omissions give none. No choice of a numerical ordering of the speed classes can replace that adjacency data.

## A primitive speed bank that avoids all seven prime tests without zero residues

There exist 13 positive distinct speeds, including 1, with no speed divisible by any prime in (17,19,23,29,31,37,41), but with no good numerator for any of these prime clocks. For p=17,19,23 the forbidden projective shell is just v^(-1); choose speed labels hitting every projective class. For the remaining primes use the cycle cover above, starting with the edge labelled x=1, and extend to 13 distinct edge choices if needed. For each prime arrange that speed label 1 corresponds to the edge x=1 (or the class v=1 for the single-shell primes). CRT joins the congruences label by label. Distinct positive representatives can be chosen, and the speed carrying all the 1 labels can be taken literally equal to 1, ensuring primitivity.

One explicit witness is:

```python
V = [1,625521803,644722064,1373050072,1955275505,3412526012,3528154691,3581194032,3960186653,5417627968,5752876455,8133945088,8952160448]
P = [17,19,23,29,31,37,41]
assert len(set(V)) == 13 and min(V) == 1
for p in P:
    assert all(v % p for v in V)
    assert all(any(14*min((a*v)%p, (-a*v)%p) < p for v in V)
               for a in range(1,p))
```

This obstruction is limited to the seven prime clocks. Composite denominators, higher primes and untested real times may still work. At p=43 a third shell 3x enters; the two-edge decoder then no longer applies.
