# Exactly 52 trusted symbols correct two wrong phases

This closes the 43–64 bracket in [Euler's two-error result](https://github.com/eliottcassidy2000/math/blob/386426f7db9231ffe26369f59db2616207c0ca04/research/gilbreath-1440-phase-budget-five-exact-64-symbols.md) for the [cap-43 1440 witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md). The model is six named phase reads, up to two wrong replies, no rereads or erasures, with a separate trusted checksum of the switch word. A checksum class must form a clique in the compatibility graph in which distinct words are adjacent if their minimum distance over successful six-phase tapes is at least five.

There are 1,152 triangles in this graph. Their vertices have triangle degrees 24, 36, 48, one of each. The corresponding three sets of vertices have counts 48, 32, 24 (another 24 vertices have degree zero in the triangle hypergraph). Therefore no four-clique exists and at most 24 disjoint triangles can be checksum classes. For C classes covering 128 words, this gives 128≤2C+24, or C≥52. The witness below has exactly 24 triples and 28 pairs, attaining the bound. Only 13 seed classes need to be stored: XOR by 0, 4, 8, 12 generates all 52. These four shifts form a Klein four group of graph automorphisms. The notable constraint is the size-24 triangle population, not simply the fact that classes have size at most three.

## Exact replay

Reconstruct `tapes` as in the [four-bit checksum proof](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md), including the switch-word label and six phase entries per successful tape. Then:
```python
from itertools import combinations
from collections import Counter
E = [set(range(128))-{w} for w in range(128)]
for (w,a),(v,b) in combinations(tapes,2):
    if w!=v and sum(x!=y for x,y in zip(a,b))<5:
        E[w].discard(v); E[v].discard(w)
T=[(i,j,k) for i in range(128) for j in E[i] if i<j
             for k in E[i]&E[j] if j<k]
C=Counter(x for t in T for x in t)
assert len(T)==1152
assert Counter(C[i] for i in range(128))=={0:24,24:48,36:32,48:24}
assert all(sorted(C[x] for x in t)==[24,36,48] for t in T)
seeds=[[0,14,117],[3,44,84],[16,46,71],[18,61,68],[17,70,104],[19,60,102],[1,62],[33,93],[35,95],[51,77],[82,127],[97,126],[99,124]]
H=(0,4,8,12)
assert all((v^h) in E[w^h] for w in range(128) for v in E[w] for h in H)
parts=[[w^h for w in p] for p in seeds for h in H]
assert len(parts)==52 and Counter(map(len,parts))=={3:24,2:28}
assert sorted(x for p in parts for x in p)==list(range(128))
assert all(y in E[x] for p in parts for x,y in combinations(p,2))
```

In particular the two-error alphabet drops from 64 (when one additional announced erasure is allowed) to 52. This is only an exact readout result for this witness.
