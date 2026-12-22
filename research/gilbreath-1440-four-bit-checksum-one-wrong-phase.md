# Four checksum bits are necessary and sufficient for one wrong phase read

The [one-trit checksum](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md) repairs an *announced* erasure from the six determining phases of the [1440 witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md). With one *unannounced wrong* phase and no rereads, exactly four binary checksum bits are necessary and sufficient, if the checksum is separately stored and trusted. This does not claim 16 checksum symbols are necessary.

Let G have the 128 words as vertices. Connect distinct words if some pair of their successful projected phase vectors is at Hamming distance at most two. Radius-one Hamming balls intersect exactly for vectors within distance two (here phases can be wrong in any named coordinate), so compatible checksum assignments are exactly proper colorings of G.

The successful-state check shows that edge XOR differences between the words are either one or two switch flips, or a triple containing both switch bits 1 and 5 (zero-based). Give switch bits 0..6 the nonzero distinct four-bit labels (4,1,5,6,7,2,8). The XOR checksum of active labels works: one or two labels cannot XOR to zero; a special triple would need a third label equal to 1 xor 2 = 3, which is unused.

The lower bound is finite and exact, not just a clique lower bound: G contains the clique (0,1,5,9,17,33,35,65), but the following exhaustive branching has **no** extension of its eight fixed colors. Treating these eight colors as fixed loses no options, since every proper eight-coloring labels the clique bijectively and we can rename colors. Saturation ordering only chooses which vertex to branch on. The following complete Python replay constructs G from the witness rather than assuming a model for its edge set.

```python
from itertools import product, combinations
P=(13,19,23,29,31,41,43)
D=((2,6,10),(5,6,9,12),(16,19),(15,18),(4,7),(2,5,30),(11,14,30,36,39))
tapes=[]
for w in range(128):
    T={1155*j for j in range(8)}|{7*1155+576}
    H=[]
    for j in range(7):
        a,b=1155*j+576,(j+1)*1155-576
        if (w>>j)&1: a,b=b,a
        H.append(a);T.add(b)
    A=[{r:sum(1<<j for j,h in enumerate(H) if h%p==r)
        for r in ds if all(t%p!=r for t in T)} for p,ds in zip(P,D)]
    for x in product(*A):
        z=0
        for i,r in enumerate(x): z|=A[i][r]
        if z==127:tapes.append((w,x[1:]))
assert len(tapes)==152
E=[set() for _ in range(128)]
for (w,a),(v,b) in combinations(tapes,2):
    if w!=v and sum(x!=y for x,y in zip(a,b))<=2:
        E[w].add(v);E[v].add(w)
from functools import reduce
from operator import xor
def check(w):
    return reduce(xor,(a for j,a in enumerate((4,1,5,6,7,2,8)) if (w>>j)&1),0)
assert all(check(w)!=check(v) for w in range(128) for v in E[w])
K=(0,1,5,9,17,33,35,65)
assert all(v in E[w] for w,v in combinations(K,2))
C=[-1]*128
for j,w in enumerate(K): C[w]=j
def search():
    U=[i for i,c in enumerate(C) if c<0]
    if not U:return True
    F={i:{C[j] for j in E[i] if C[j]>=0} for i in U}
    w=max(U,key=lambda i:(len(F[i]),len(E[i]),-i))
    for k in sorted(set(range(8))-F[w]):
        C[w]=k
        if search(): return True
        C[w]=-1
    return False
assert not search()
```

This is a trusted side-channel checksum of the word, not a new CRT phase, not correction of an error in the checksum itself, and not a Gilbreath-prime occurrence assertion.
