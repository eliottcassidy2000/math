# Opposite-edge tournament tiles: a hidden interaction with a complete read

The [marked atlas, O03 and T01](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) separates the three opposite-edge matchings of a tetrahedron from the choice of a tournament label frame. The separation gives a small exact test for the difference between a named partner contrast and a coarser read. This is not a transfer of the nine-clock or a Chan–Pak bound.

## The two-arc classification

A two-face of the labeled four-vertex tournament cube has four completions, from reversing either, neither or both of its two free arcs. The four isomorphism classes have sorted outdegrees 0123, 1113, 0222, 1122. To see completeness, a cyclic triple's fourth vertex either beats all three, loses to all three, or has a mixed orientation; both mixed cases have two cyclic triples and are isomorphic (rotate the triple and, when necessary, choose the other cyclic triple).

If the two free arcs are disjoint, the four fixed arcs form a bipartite square. There are four outcomes exactly when an odd number of those four arcs point from the first free pair to the second. Indeed, swapping endpoints within either pair and reversing all arcs reduce the odd case to one marked orientation. With edges 01,02,03,12,13,23 in that order, a bit 1 pointing forward, fix the word with only bit 02 set and let 01 and 23 vary. In (00,10,01,11) order the classes are (1113,0123,1122,0222). In the even case, the two cross-arcs pointing the same way are adjacent or opposite in the cross square, or all four cross-arcs point the same way. Up to row and column swaps these are the only cases and give two, one, or one classes, respectively. For incident free arcs the census below gives only two or three classes. In all: 24 rainbow faces, all disjoint, out of 240 labeled coordinate faces. The complete histogram by numbers of distinct classes is:
 
| Free arcs | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| Incident | 0 | 96 | 96 | 0 |
| Disjoint | 12 | 12 | 0 | 24 |

For fixed incident 01,02 an exhaustive 16-case certificate is:
```python
from collections import Counter
from itertools import combinations
E = list(combinations(range(4), 2))
def score(x):
    d = [0]*4
    for k,(i,j) in enumerate(E):
        d[i if (x>>k)&1 else j] += 1
    return tuple(sorted(d))
def check(i,j):
    a,b = 1<<i,1<<j
    return Counter(len({score(x),score(x|a),score(x|b),score(x|a|b)})
                   for x in range(64) if not (x&(a|b)))
assert check(0,1) == {2:8,3:8}
assert check(0,5) == {1:4,2:4,4:8}
```

## Gluing an arbitrarily deep invisible contrast

Put k copies of that odd cross-square tile in an ordered sum: all cross-tile arcs point forward in tile order. The isomorphism class of the full unmarked tournament recovers each tile class. Indeed, the strong components have an intrinsic linear order, and cumulative vertex counts locate the cut after every block of four. Therefore the unmarked isomorphism class recovers all 2k free bits. The construction can index tiles by any finite generation of a toothpick layout (use a fixed geometric order), but the independent-tile theorem does not claim that the actual touching geometry encodes the same partition.

Compare the uniform ensembles on even and odd parity of all 2k bits. Every fixed strict subset of free arcs has exactly the same joint law in the two ensembles, yet the full unmarked tournament distinguishes them perfectly. Even the *expected* number of directed triangles agrees for every k, including k=1: no triangle contains two free arcs, so its law depends on at most one free bit. On the single rainbow tile, the four triangle counts are (1,0,2,1), so the nonlinear event exactly one triangle reads the full parity, though the linear count has zero parity contrast.

Under independent flip probability rho on just the 2k designated arcs, the total variation distance between the two unmarked output laws is exactly |1-2rho|^(2k), since parity is the single surviving contrast and is still decoded without labels. Under a single uniformly selected designated flip per step, parity instead alternates with eigenvalue -1. For a negative rather than positive mode from a nontrivial mixture, fire that clock with probability t; the eigenvalue is 1-2t. This exhibits a clean algebraic reason that agreement on single-arc observables need not control named interactions, without identifying the mechanism with the return-permutation chain.
