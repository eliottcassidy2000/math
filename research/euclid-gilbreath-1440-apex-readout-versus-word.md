# Recovering the Gilbreath apex rather than the switch word on the 1440 witness

Source: [six-phase bank and 152 tapes](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md). The observation principle is [atlas B02, missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). Comparison: [one-erasure full-word storage](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) and [one wrong phase or checksum bit, full-word version](https://github.com/eliottcassidy2000/math/blob/2016aa9f8e82592f0a6183596dd4c0c6d40c052f/research/gilbreath-1440-four-bit-joint-phase-checksum-error.md).

## The useful bit

The seven gap pairs have half-gaps 576 and 579, with a final half-gap 576. If bit j of w is 0 the surviving midpoint gives first half-gap 579; if it is 1 it gives 576. At depth 14 the odd binomial coefficients pick even indices 0,2,...,14. On half-gaps the apex is 3 times (1 XOR parity(w)), hence on raw gaps it is 0 or 6. This is a finite synthetic tape whose chosen omissions are guarded, not an assertion of actual consecutive primes.

## Without added marks, even the apex needs the full readout

Take *any* subset of the seven phase coordinates and fix their exact observed values. Among the 3,807 nonempty such fibers, 3,231 contain multiple switch words. **Every one of those 3,231 contains a pair differing in exactly one switch and exactly one unread phase.** Thus whenever a valid noise-free adaptive transcript determines the apex, it already determines the entire word; replacing its terminal decoder by the full-word decoder costs no query. This is a statement about feasible transcripts, not just two minimax numbers that happen to match. It also includes prime 13. The sharp worst-case cost is six from the published full-word result. For uniform successful tapes, the optimal noise-free mean is 808/152=101/19, whether or not prime 13 is available. The recurrence partitions the remaining tapes by the next coordinate; the cost numerator is the number of tapes remaining plus the sum of child numerators, or zero on a terminal fiber.

This equivalence does not carry over to incorrect answers. A wrong answer requires a Hamming ball, not an exact fiber. A directly verified example allowing one missing report is (*,9,16,15,4,2,11): the two feasible words 33 and 48 have the same parity, so the apex is known and the word is not.

## If a check bit can be stored

A trusted bit storing apex parity suffices for every allowed phase error or erasure. At least one bit is required already for one phase fault. If the added bits can themselves be wrong or erased and the adversary may cause t errors and e announced erasures in total, the exact minimum number of binary check coordinates is **2t+e**, on top of the six phase coordinates. The proof is a distance bound, not an estimate: a pair of opposite apexes at phase distance one needs combined distance at least 2t+e+1, forcing at least 2t+e extra coordinates. Repeating the apex bit that many times attains that distance for every opposite-apex pair since the six phases already identify the word without faults. In particular one unknown error needs two extra bits, versus four to recover the word. This checksum is encoded from the synthetic marked word; it is not a cheap prime-side test for apex parity.

## Reproduce the exact fibers

Here M is the published list of guard tapes in the prime order 13,19,23,29,31,41,43, retaining both successful tapes when available.

```python
from collections import defaultdict
from itertools import combinations
from functools import cache
F = [(w,q) for w,Q in enumerate(M) for q in Q]
def dist(q,r):
    return sum(x!=y for x,y in zip(q,r))
fibers = ambiguous = 0
for R in range(128):
    G = defaultdict(list)
    for w,q in F:
        G[tuple(q[i] for i in range(7) if R>>i&1)].append((w,q))
    fibers += len(G)
    for S in G.values():
        if len({w for w,q in S})>1:
            ambiguous += 1
            assert any((w^v).bit_count()==1 and dist(q,r)==1
                       for (w,q),(v,r) in combinations(S,2))
assert (fibers,ambiguous)==(3807,3231)
@cache
def cost(S,R):
    if len({F[i][0] for i in S})==1: return 0
    out=10**9
    for j in range(7):
        if not R>>j&1: continue
        H=defaultdict(list)
        for i in S: H[F[i][1][j]].append(i)
        if len(H)>1:
            out=min(out,len(S)+sum(cost(tuple(v),R^(1<<j)) for v in H.values()))
    return out
assert cost(tuple(range(152)),127)==cost(tuple(range(152)),126)==808
assert {w for w,q in F if dist(q[1:],(9,16,15,4,2,11))<=1}=={33,48}
```

For the actual prime-side transfer, a real improvement must either find a different read bank which merges distinct words only within equal apex parity, or identify a coarser primality/adjacency witness that supplies the bit without reconstructing the word.
