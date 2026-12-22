# Exactly 24 trusted symbols at total fault budget three

For the [1440 Gilbreath witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md), use six phase reads, no rereads, and a separately trusted checksum of the word. One wrong phase plus one announced erasure requires and suffices with **24 symbols**. The same holds for three announced erasures. This improves the [32-symbol XOR-linear optimum](https://github.com/eliottcassidy2000/math/blob/188efd57e38a10c0995810c2b62474b8b4c83155/research/gilbreath-1440-exact-xor-linear-checksum-spectrum.md) at the same total fault budget. It is between the [11 symbols at budget two](https://github.com/eliottcassidy2000/math/blob/8f2de53f958504504c59ae3565e3ec2d1c622750/research/gilbreath-1440-wrong-phase-trusted-11-symbol-checksum.md) and [52 at budget four](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/gilbreath-1440-two-wrong-phases-exact-52-symbols.md).

Two words can share a symbol precisely when all their successful six-phase tapes are at Hamming distance at least four. Make these pairs edges of the compatibility graph. There are 14,400 six-cliques in this graph. Exactly 32 words belong to 900 six-cliques each; call them distinguished. The graph induced by the other 96 words has no five-clique. Thus any checksum class contains at most four of those 96 words, forcing at least 24 classes.

The witness needs just three seed classes:
```
(0,28,101,123)
(1,6,44,58,75,117)
(17,22,42,91,103,124)
```
Translate all entries of each seed by each of the eight masks in the binary span of 4, 8, 64. The resulting 24 classes cover all 128 words and have the required distances.

## Exact replay

Construct the same 152 projected `tapes` as in the [four-bit paper](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md). In the following, an edge means *compatible* rather than confusable.
```python
from itertools import combinations
from collections import Counter
E=[set(range(128))-{w} for w in range(128)]
for (w,a),(v,b) in combinations(tapes,2):
    if w!=v and sum(x!=y for x,y in zip(a,b))<4:
        E[w].discard(v);E[v].discard(w)
def cliques(U,k):
    if k==0:
        yield ()
        return
    if len(U)<k:return
    for v in sorted(U):
        for T in cliques({w for w in U&E[v] if w>v},k-1):
            yield (v,*T)
C=list(cliques(set(range(128)),6))
assert len(C)==14400
D=Counter(v for K in C for v in K)
assert Counter(D.values())=={288:24,600:48,900:32,912:24}
assert next(cliques({v for v in D if D[v]!=900},5),None) is None
S=((0,28,101,123),(1,6,44,58,75,117),(17,22,42,91,103,124))
H=(0,4,8,12,64,68,72,76)
Q=[[v^h for v in s] for s in S for h in H]
assert len(Q)==24 and sorted(v for s in Q for v in s)==list(range(128))
assert all(v in E[u] for s in Q for u,v in combinations(s,2))
```

The use of six-clique degree is a way to find a large *marked subset with a smaller capacity*, not to assume that a uniformly sized partition exists. In this case three representatives under the same eightfold symmetry realize the lower bound exactly.
