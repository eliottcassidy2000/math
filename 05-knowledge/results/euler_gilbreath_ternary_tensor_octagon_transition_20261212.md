# The eight-flag transition in the ternary tensor board

Inside the depth-123 comparison board, take the four-factor slice of the previously identified ternary tensor block. Label the three nonzero vectors of each binary two-space by 0, 1, 2 (these are labels, not scalars), respectively the two basis vectors and their sum. Four-letter words index the 81 nonzero pure tensors. Distinct words have a legal tensor diagonal exactly at Hamming distance one.

There are **11,664** eight-element zero-XOR sets with all pair distances at least two. They are circuits: a proper dependence would split an eight-element relation into two nonempty relations, each with at least six elements. For the latter bound, a chordless set cannot contain a triangle, and a nonconstant coordinate rules out four and five by splitting into the three local symbols. Their tail sums must agree; a singleton against a double forces a legal chord in the double, two singleton sums coincide, and a two-class split requires both classes to sum to zero.

All eight-circuits here use every factor, and the group of independent symbol permutations and coordinate permutations has exactly three orbits on them.

Orbit data (boundary; size; cycle of internal flags):
```
0000 0011 0102 0121 1200 1211 2202 2221; 1944; 0001 0002 0202 1202 1201 1221 0221 0021 0001
0000 0011 0102 0121 1200 1211 2212 2220; 7776; 0100 0200 2200 2210 2211 0211 0111 0101 0100
0000 0011 0102 1021 1202 2121 2212 2220; 1944; 0001 0002 0202 2202 2222 2221 2021 0021 0001
```
Successive internal flags have a single differing coordinate; their XOR in that coordinate is the corresponding boundary flag. This fills the boundary in eight legal triangles. It cannot be filled in fewer: each triangle contains at most one boundary flag, since two would exhibit a legal diagonal. No flags outside the tensor block can supply a missing diagonal, because their leading degrees in the original comparison basis are lower.

## Replay

```python
from collections import defaultdict
from itertools import product,permutations

G=list(product(range(3),repeat=4))
V=[]
for a in G:
    v=1
    for j,c in enumerate(a):
        if c==1: v <<= 1<<j
        elif c==2: v ^= v << (1<<j)
    V.append(v)

n=len(G)
E=[{j for j in range(n) if sum(a!=b for a,b in zip(G[i],G[j]))>=2} for i in range(n)]
B=defaultdict(list)
for a in range(n):
    for b in sorted(x for x in E[a] if a<x):
        ab=E[a]&E[b]
        for c in sorted(x for x in ab if b<x):
            for d in sorted(x for x in ab&E[c] if c<x):
                B[V[a]^V[b]^V[c]^V[d]].append((a,b,c,d))

root=set()
for bucket in B.values():
    for I in bucket:
        if I[0]!=0: continue
        for J in bucket:
            if J[0]>I[-1] and all(j in E[i] for i in I for j in J):
                root.add(tuple(G[i] for i in I+J))
assert len(root)==1152
assert len(root)*81//8==11664
rows=[[["0000","0011","0102","0121","1200","1211","2202","2221"],1944,["0001","0002","0202","1202","1201","1221","0221","0021","0001"]],[["0000","0011","0102","0121","1200","1211","2212","2220"],7776,["0100","0200","2200","2210","2211","0211","0111","0101","0100"]],[["0000","0011","0102","1021","1202","2121","2212","2220"],1944,["0001","0002","0202","2202","2222","2221","2021","0021","0001"]]]
def dec(a): return tuple(map(int,a))
known=set()
I={a:j for j,a in enumerate(G)}
lookup={v:a for v,a in zip(V,G)}
for rep,size,cycle in rows:
    a=[dec(w) for w in rep]
    orbit=set()
    for p in permutations(range(4)):
        for tag in product(list(permutations(range(3))),repeat=4):
            orbit.add(tuple(sorted(tuple(tag[j][w[p[j]]] for j in range(4)) for w in a)))
    assert len(orbit)==size and not known & orbit
    known.update(orbit)
    c=list(map(dec,cycle))
    assert c[0]==c[-1]
    assert sorted(lookup[V[I[x]]^V[I[y]]] for x,y in zip(c,c[1:]))==a
assert {w for w in known if w[0]==G[0]}==root
```
