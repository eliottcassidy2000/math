# Paley(7) torus faces form a 120-word code

[Gauss's labelled arc census](https://github.com/eliottcassidy2000/math/blob/e1155116ae1bc8b66455a03a9c94e33b390dff64/research/gauss-paley7-torus-restoration-six-flip-distance.md) has minimum distance six. Retaining only the unordered cyclic triples gives 120 binary words on the 35 possible triples, all of weight 14. The distance distribution from any word is

| Number of face insertions/deletions | 0 | 12 | 18 | 24 |
|---|---:|---:|---:|---:|
| Words | 1 | 42 | 56 | 21 |

Consequently nearest-word decoding corrects any five face edits (six is ambiguous), or eleven announced erasures (twelve can hide a minimum-distance pair). It restores the labelled unsigned torus, not the global arrow orientation. Each face word has two arc boards and these are global converses. An authenticated original arc distinguishes them.

Among the 21 arc boards at Hamming distance six, the seven produced by two disjoint directed triangle reversals have face distance 12, and the 14 produced by one directed six-cycle reversal have face distance 18. Thus the face observer separates the exact kinds of shortest retorusing move. This concerns the finite seven-vertex system, not a claim about elliptic ranks or coding for arbitrary primes.

## Full replay

```python
from collections import Counter
from itertools import combinations, permutations
T = tuple(combinations(range(7), 3))
E = tuple(combinations(range(7), 2))
def A(i,j):
    return (j-i)%7 in {1,2,4}
def pack(p):
    F = frozenset(m for m,(i,j,k) in enumerate(T)
                  if A(p[i],p[j]) == A(p[j],p[k]) == A(p[k],p[i]))
    B = frozenset(m for m,(i,j) in enumerate(E) if A(p[i],p[j]))
    return B,F
b,f = pack(tuple(range(7)))
boards = dict(pack(p) for p in permutations(range(7)))
assert len(boards) == 240
assert all(boards[frozenset(range(21))-B] == F for B,F in boards.items())
fibers = Counter(boards.values())
assert len(fibers) == 120 and set(fibers.values()) == {2}
assert Counter(len(F^f) for F in fibers) == {0:1,12:42,18:56,24:21}
assert Counter(len(F^f) for B,F in boards.items() if len(B^b)==6) == {12:7,18:14}
```

Transitive relabeling proves the histogram from the reference word applies from every word. As a check, a [single arc flip](riemann-paley7-one-flip-torus-puncture-decoder.md) changes three face coordinates, so these faults lie safely within the general face decoding radius.
