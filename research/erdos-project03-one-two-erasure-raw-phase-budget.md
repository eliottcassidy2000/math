# Robust complete-packet phase design under announced erasures

**Proved finite exact extension.** The [optimal phase-count recursion](https://github.com/eliottcassidy2000/math/blob/ef526de3e768239c2e599e71021fd352a97669d0/research/erdos-project03-complete-packet-optimal-phase-count-dp.md) handles a reliable bank. Now discard up to e distinct selected phase reads, with locations known, and use the remaining raw polynomial tapes. For Q=8,L=64,D=8, the full-bank 136-digit extra-precision threshold needs exactly 40 phases with no erasures, 48 phases with one erasure, and 64 phases with two erasures. Three erasures make 136 impossible even using all 64; the full bank then needs 140 digits.

The [complete-packet sharp precision theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/25131c926a8562016ef67eacde58e89a60ddb98a/research/shannon-project03-complete-packet-raw-sharp-precision.md) remains applicable to every remaining bank. All erasures can concentrate in any one of the Q classes. Hence every class must itself be e-robust to the indicated one-mode penalty. Conversely, if all classes separately satisfy that guarantee, then any erasure pattern of total size at most e also satisfies it. There is no need to distribute the erasures statistically.

## Exact one-mode robust frontier at degree eight

In the depth-three binary tree, the table gives (selected leaves, worst reduced valuation minimized over banks), under e erasures. For all lists the erased locations are announced. Multiplying valuations by four and adding 108 gives the complete-packet digit budget, while multiplying leaf counts by eight gives total phase counts.

- e=0: 1→24, 2→12, 3→9, 4→8, 5→7, 6→7, 7→7, 8→7.
- e=1: 2→24, 3→16, 4→9, 5→9, 6→7, 7→7, 8→7.
- e=2: 3→24, 4→16, 5→14, 6→10, 7→8, 8→7.
- e=3: 4→24, 5→20, 6→14, 7→14, 8→8.
- e=4: 5→24, 6→20, 7→14, 8→14.

At e=1, there are 16 minimizing six-leaf banks for reduced loss seven. One is the residue set {0,1,2,3,4,5}. At e=2 the only bank at that precision is all eight leaves. At e=3 all eight leaves have worst reduced loss eight.

## Robust recursion for a supplied tree

A general finite dynamic program is also available. Let C_B(e,s) be the least number of stream entries ≤s that survive over all deletions of exactly e leaves of B. Use infinity for the unbounded stream from a single surviving leaf at nonnegative threshold; an empty tree contributes zero. A child after adding the index k has robust number of entries at threshold s equal to the largest r such that C_child(e,s−r+1)≥r. This follows by monotonicity of its stream, even if the minimizing deletions change with r. Then the parent robust count is the minimum, over all allocations of e deletions to its children, of the sum of those child counts. Thus robustness requires tracking the whole finite vector of thresholds across erasure counts, rather than merely evaluating the nominal kth entry. This rule is valid for arbitrary radix and supplied bank; optimization may enumerate tree shapes or use their resulting robust profiles.

## Exact small replay

The table uses direct exhaustive enumeration of the 255 possible nonempty banks in a depth-three binary tree. The raw penalty of each remaining set comes from the [arbitrary phase-tree theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1628da2d6eb698234862e46b15ac46b3aa9e0908/research/euler-one-mode-raw-smith-arbitrary-phase-bank.md).
```python
from itertools import combinations
D=8
def stream(A,h):
    if h==0:return [0]*(D+1)
    out=[]
    for c in range(2):
        B=[x//2 for x in A if x%2==c]
        if B: out.extend(v+k for k,v in enumerate(stream(B,h-1)))
    return sorted(out)[:D+1]
U=set(range(8))
cost={}
for n in range(1,9):
    for A in combinations(sorted(U),n):
        cost[A]=stream(A,3)[D]
for e in range(5):
    ans=[]
    for n in range(e+1,9):
        vals=[max(cost[B] for B in combinations(A,n-e))
              for A in combinations(sorted(U),n)]
        ans.append(min(vals))
    print(e,ans)
```
This establishes the finite optimum for that complete local packet only, not a robust global descent or Skolem theorem.
