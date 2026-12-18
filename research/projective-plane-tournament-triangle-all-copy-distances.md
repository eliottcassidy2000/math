# All-distance copied triangle probes for six-vertex tournaments

Use the arc-flip triangle parities of the [distinct-read projective-plane model](https://github.com/eliottcassidy2000/math/blob/2d2c0328aea3296219d570e61c5908fab106ff1d/research/projective-plane-tournament-triangle-one-error-bank.md), now allowing separately corruptible copies of a named triangle. The unknown is any labeled tournament modulo reversing all arcs across a cut, not one of the ten projective-plane face rows. For distance d the exact fixed-bank costs are 10, 12, 16 at d=1,2,3, and

    5d + (d mod 2)    at every d≥4.

In particular two wrong reports take 26 reads; three take 36. An arbitrary wrong report costs two units of distance budget and a known erasure one. The result does not apply to faults affecting all copies of a named triangle at once.

## Short words and the lower bound

Every edge belongs to four triangles, so the full twenty-read difference word always has even weight. Its minimum weight is four, and those words are exactly the single-edge flip words. Indeed choose an active abc. Each of the three outside vertices u gives at least one active triangle formed by u and a pair from abc, via the zero XOR on four points. At weight four those are all the witnesses. If the pair associated to u were ab but the pair associated to v were not ab, the quadruple abuv would have just one active triangle: all triangles with two exterior vertices are outside the four-word support. Thus all three witnesses use the same edge. All other nonzero words have weight at least six.

In a multibank, let D_e be the multiplicity of the triangles containing edge e. Single-edge flips force D_e≥d. At each vertex the five incident D_e sum to an even integer because every selected triangle through it contributes two. Thus the sum at each vertex is at least 5d+(d mod 2). Summing over six vertices counts each reported triangle six times and gives the stated bound.

## Construction for every d≥4

Write d=4q+r, 0≤r≤3, with q≥1. Start with q full twenty-triangle banks. For the residual r use, respectively:

* zero: no extra reads;
* one: the six triangles 012,013,045,145,234,235, which cover every edge;
* two: the ten projective-plane faces, which cover every edge twice;
* three: both the six-triangle cover and the ten faces.

Their costs are 0, 6, 10, 16, and the singleton distance is at least d by construction. Other difference words already have distance at least 6q. The only potentially deficient case is q=1,r=3 and full weight six. The projective-face projection misses exactly one nonzero word (the all-nonface word of full weight ten), so every weight-six word gets a further report. This proves the lower bound is attained. The cover doubles exactly the matching 01,23,45.

## Small distances

At d=1 the rank is ten and the ten triangles through a fixed vertex are a basis. At d=3 the distinct-read construction already achieves the parity lower bound of sixteen.

At d=2 the ten faces plus any two different nonfaces work. Indeed face syndromes have even weight (each graph edge occurs in two faces). The only nonzero word with zero face syndrome is the all-nonface word. Ten reports would require D_e=2 everywhere, hence the unique projective-plane design up to relabeling, and would miss a bit. With eleven reports, there are just three edge-multiplicity units above two. Their degrees must be even, so those three units form a triangle: three repeated copies of an edge still have odd degree, and if any edge has multiplicity two the remaining single edge also has odd degrees. Name the excess triangle 012. The exact search below tests only decompositions of these forced edge multiplicities. Seven banks have distance zero and six distance one. Thus eleven fail.

```python
from itertools import combinations
from collections import Counter

E = list(combinations(range(6), 2))
T = list(combinations(range(6), 3))
A = [tuple(E.index(e) for e in combinations(t, 2)) for t in T]
free = [e for e in E if 0 not in e]
masks = [sum(1 << j for j, e in enumerate(free) if set(e) <= set(t)) for t in T]
words = [tuple((m & x).bit_count() % 2 for m in masks) for x in range(1, 1024)]
need = [3 if e[1] < 3 else 2 for e in E]
hist = Counter()

def visit(pos, bank):
    if len(bank) == 11:
        assert not any(need)
        hist[min(sum(w[j] for j in bank) for w in words)] += 1
        return
    if any(n and not any(i in a for a in A[pos:]) for i,n in enumerate(need)):
        return
    for j in range(pos, 20):
        if all(need[i] for i in A[j]):
            for i in A[j]: need[i] -= 1
            visit(j, bank+[j])
            for i in A[j]: need[i] += 1
visit(0, [])
assert hist == {0:7, 1:6}
```
