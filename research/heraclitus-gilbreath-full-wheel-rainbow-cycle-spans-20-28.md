# First full-wheel rainbow guards at lengths 20 through 28

Extending [Euler's 12–18 palette calculation](https://github.com/eliottcassidy2000/math/blob/46bb68c635dbd9b53dbcdec2ea8dd546c9065e0a/research/gilbreath-two-hit-balanced-palettes-sharp-spans-12-18.md) and [Kaczynski's small-cycle argument](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md), the sharp spans in odd-slot coordinates are:

| Cycle length | Least span |
|---:|---:|
| 20 | 449 |
| 22 | 491 |
| 24 | 599 |
| 26 | 617 |
| 28 | 677 |

All five witnesses miss a residue class at **every odd prime**, not just 3, 5, 7, 11. Here "miss a residue" is an assertion about the vertex set, not a claim that it consists of actual consecutive primes. When the guards are prescribed, the chosen large prime intentionally marks its pair; any other finite wheel can use missing residues at the remaining primes, independently by CRT. For the associated odd integers b+2v, the coordinate map preserves this condition at odd primes, while the prime 2 simply requires b odd.

## Lower bound and verification

A guard length q>H/2 crosses the midpoint of [0,H]. The signed lengths on a circuit therefore alternate. The wheel at 3 leaves two residue classes; walking in the bipartite graph puts each shore in one fixed residue mod 3 because each guard q is nonzero mod 3. Every q is odd, so each shore also has fixed parity. Hence the lengths live in a single mod-six class. The two alternating sets of lengths each contain k distinct primes and their sums are equal. With U the union of their 2k labels, enumerate all choices of U, then use cardinality-marked subset sum to test for a k-element half of sum sum(U)/2. Distinctness across the halves is automatic because the other half is the complement. The congruence prefilter only rejects total sums not equal to 2kr mod 12, necessary if each label is r mod 6 and the halves balance.

It suffices to test a prime H for the palette threshold. If a palette fits any span H', let H be its largest used length. Then H≤H' and replacing H' by H keeps every used length in (H/2,H]. This finds the smallest conceivable span without enumerating vertex embeddings. Existence at that span is separately certified by the vertex words below. The 26-edge first balanced split tested did not give a witness; another split at the same span did. In the 20-edge case a first embedding passed the four-prime wheel but filled every residue modulo 13. Its replacement at the same span passes every odd prime; one only needs to check p≤number of distinct vertices. The bounds therefore hold even if the finite wheel is enlarged arbitrarily.

The 24-edge case is one new independent occurrence of 24: two disjoint equal-sum sets of twelve prime lengths and a sharp geometric window of 599. It does not identify the cycle with the 24-piece Mondrian partition: that construction balances tile areas, while this one balances signed guard lengths and then separately verifies an embedding.

## Exact replay

Executed in Python 3: all five threshold checks and all vertex/edge/residue tests passed. No prime tuple occurrence estimate or Gilbreath wall claim is made.

```python
from math import isqrt
from itertools import combinations

P=[p for p in range(2,678) if all(p%d for d in range(2,isqrt(p)+1))]
W={
20:(449,(0,449,186,443,54,413,30,299,60,371,144,425,6,359,126,419,18,335,84,431)),
22:(491,(0,491,42,323,60,413,102,485,6,407,138,455,36,425,168,461,30,473,12,371,120,467)),
24:(599,(0,599,42,425,114,515,54,545,24,455,96,539,30,497,180,569,6,485,132,581,12,431,84,587)),
26:(617,(0,617,156,545,36,437,120,611,48,497,138,581,12,443,96,563,42,461,108,587,30,533,222,605,6,593)),
28:(677,(0,677,246,593,132,485,42,641,78,461,12,665,72,473,6,653,162,551,30,671,168,527,18,635,48,617,138,557))
}
def threshold(k):
    for H in P:
        for r in (1,5):
            T=[p for p in P if 2*p>H>=p and p%6==r]
            for U in combinations(T,2*k):
                S=sum(U)
                if S%12!=2*k*r%12:continue
                # A bit j means sum j is reachable; descend in the count.
                dp=[1]+[0]*k
                for i,q in enumerate(U):
                    for c in range(min(k,i+1),0,-1):
                        dp[c]|=dp[c-1]<<q
                if (dp[k]>>(S//2))&1: return H
for n,(H,w) in sorted(W.items()):
    assert threshold(n//2)==H
    assert len(w)==len(set(w))==n and min(w)==0 and max(w)==H
    D=[abs(a-b) for a,b in zip(w,w[1:]+w[:1])]
    assert len(set(D))==n and all(q in P and 2*q>H for q in D)
    hits=[p for p in P if 3<=p<=n and len({x%p for x in w})==p]
    assert not hits
    print(n,H,"additional odd prime obstructions:",hits)
```
