# The square-sum cycle kernel corrects a lie without touching an edge twice

Use the graph and fixed, noiseless six-bit square-label parity report of the [cycle-palette theorem](first-25-square-sum-cycle-palette-and-five-edge-repair.md). Each report identifies an affine fiber of size 16. Want to identify the binary cycle within the fiber with one unflagged wrong answer among the additional edge reads. One read can query one edge or the XOR of two specified edges. Every physical edge may be used at most once per branch, including inside XORs. A known affine representative can be subtracted from every report, so it suffices to handle the zero fiber.

**Sharp budgets.** A fixed bank restricted to individual edges needs eight reads; feedback gives seven individual reads. If XORs of two edges are allowed, seven fixed reads suffice with one touch per physical edge, and exactly one XOR is necessary if the fixed bank has seven reads. The seven-read lower bound applies even with feedback and arbitrary XORs: for each possible cycle, no lie or a lie at any designated query yields at least q+1 distinct q-bit transcripts after padding; disjointness requires 16(q+1)≤2^q.

One optimal fixed bank is
```
(1–15) XOR (4–5); 2–14; 1–24; 4–12; 2–23; 3–22; 4–21.
```
The 15 nonzero differences have weights 3, 4 or 7 on the fixed bank (the distribution is 7, 7, 1). All eight physical edges are distinct. By contrast if only the previous five-edge erasure bank is available and each edge may be touched twice in a fixed bank, a queried pair itself creates an ambiguity: flipping precisely those two of the five bits is a legitimate error-state difference, and changes at most 2 reads since the paired read sees both and cancels. Without pairs, two touches can work with repeated reads, but with **no repeated query** five singles are the most available. With a cap of three and no repeats the answer on those five bits is seven: read singles at 1,2,3,4 and pairs (1,5),(2,5),(3,5), labeling the five physical edges in any order.

The contrast with [Heraclitus’s Hamilton-path reader](heraclitus-first25-adaptive-physical-edge-touch-budgets.md) is structural. Some paths there differ on just two *physical edges*, so one touch per edge cannot correct a lie. In the palette fiber here, invisible cycles have minimum physical weight six, leaving distinct physically redundant representatives of several parity forms.

## Small exact replay

The 8 fundamental cycles and edge order below come from the preceding note. Build the 15 nonzero palette-invisible differences. For each physical edge store its evaluation on the 16 states as a 16-bit mask (the least bit is the zero state). A fixed bank of singles has only 9 distinct nonzero forms to choose from. If 7 reads were enough, the resulting linear [7,4,3] code would have neither zero nor repeated coordinates: its parity-check columns are precisely the seven nonzero triples, so its dual has minimum weight four. It is therefore enough to check the 36 sets of seven distinct nonzero forms. The replay constructs an eight-single witness and checks the seven-read XOR bank.

For feedback, maintain masks A (no mismatch yet) and B (one mismatch). A query with truth mask f and answer 0 sends (A,B) to (A∩¬f,(B∩¬f)∪(A∩f)); answer 1 interchanges f and ¬f. Branch independently, stopping when one state remains. Physical multiplicities of a form, not just the list of forms, determine how many times it can be used. The code proves existence by exact finite recursion. At every reachable leaf compatible with an actual transcript there is just one candidate.
```python
from functools import lru_cache
from itertools import combinations
from collections import Counter
ed=[[1,3],[1,8],[1,15],[1,24],[2,7],[2,14],[2,23],[3,6],[3,13],[3,22],[4,5],[4,12],[4,21],[5,11],[5,20],[6,10],[6,19],[7,9],[7,18],[8,17],[9,16],[10,15],[11,14],[11,25],[12,13],[12,24],[13,23],[14,22],[15,21],[16,20],[17,19],[24,25]]
cy=[[21,15,7,0,2],[25,24,8,0,3],[26,24,11,10,13,22,5,6],[27,22,13,10,11,24,8,9],[28,2,0,8,24,11,12],[29,20,17,4,5,22,13,14],[30,19,1,0,7,16],[31,3,0,8,24,11,10,13,23]]
pal=[11,21,30,30,21,30,17,55]
ker=[0]
for s in range(1,256):
    x=w=0
    for j,ys in enumerate(cy):
        if s>>j&1:
            w ^= pal[j]
            for i in ys: x ^= 1<<i
    if w==0: ker.append(x)
assert len(ker)==16
masks=[sum(1<<j for j,x in enumerate(ker) if x>>i&1) for i in range(32)]
cap=Counter(f for f in masks if f)
F=list(cap)
def counts(rows):
    return Counter(sum(f>>j&1 for f in rows) for j in range(1,16))
def good(rows):
    return min(counts(rows))>=3
assert len(F)==9
assert not any(map(good,combinations(F,7)))
assert sum(map(good,combinations(F,8)))==3
def read(e): return masks[ed.index(list(e))]
assert counts([read((1,15))^read((4,5))]+[read(e) for e in
    [(2,14),(1,24),(4,12),(2,23),(3,22),(4,21)]]) == {3:7,4:7,7:1}

@lru_cache(None)
def possible(A,B,r,used):
    if (A|B).bit_count()<=1: return True
    if not r or (r+1)*A.bit_count()+B.bit_count()>1<<r: return False
    for i,f in enumerate(F):
        if used[i]==cap[f]: continue
        z=f^65535
        v=used[:i]+(used[i]+1,)+used[i+1:]
        if possible(A&z,(B&z)|(A&f),r-1,v) and possible(A&f,(B&f)|(A&z),r-1,v):
            return True
    return False
assert possible(65535,0,7,(0,)*len(F))
```

Adjacent uses of the retention principle: [physical triangle erasures](https://github.com/eliottcassidy2000/abstract-structures/commit/059007e784983613a2ee1006b9ef45930855051c), [common-start Gilbreath parity bands](https://github.com/eliottcassidy2000/math/commit/c4829749346cfdd490bea44767eda30fc3ce0635), [Witt kernel lie reads](https://github.com/eliottcassidy2000/math/commit/8c10326be6b8025ce182f2b17222adf5068dc3e0), and [Pell–Fermat Singer independence](https://github.com/eliottcassidy2000/math/commit/cbdb462634f28d650690363c28a6b67969e88d51). The fault profile is conditional on the palette report itself being exact; neither a fault bound on the Hamilton paths nor an infinite prime estimate follows.
