# Recovering the switch word from the exact 1440-phase bank

For the published [1440 optimal menu witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md), only **152 of the 1440 vectors** guard any of the 128 words. Exactly 104 words have a single vector and 24 have two. Both vectors for each ambiguous word differ only at prime 41. Every successful vector determines its word (a guarded site in one word is a desired site in the other if the relevant bit differs).

Six named prime reads are necessary and sufficient to decode the word *for any successful vector supplied to the decoder*. The unique fixed six-prime choice is (19,23,29,31,41,43): prime 13 can be dropped. Adaptive reading also needs six in the worst case, even if promised that the vector is the lexicographically first for its word. This is a property of the displayed optimal menu witness, not a statement about every optimum. The redundant decoder coordinate may still be needed for the guard certificate itself.

## Replay

```python
from itertools import product,combinations
from functools import cache
P=(13,19,23,29,31,41,43)
D=((2,6,10),(5,6,9,12),(16,19),(15,18),(4,7),(2,5,30),(11,14,30,36,39))
M=[]
for w in range(128):
    T={1155*j for j in range(8)}|{8661}
    H=[]
    for j in range(7):
        a=1155*j+576
        b=a+3
        x,y=(b,a) if w>>j&1 else (a,b)
        H.append(x); T.add(y)
    M.append([q for q in product(*D) if
              all(all(t%p!=r for t in T) for p,r in zip(P,q)) and
              all(any(h%p==r for p,r in zip(P,q)) for h in H)])
assert sorted(map(len,M))==[1]*104+[2]*24
assert all([p for p,a,b in zip(P,*Q) if a!=b]==[41] for Q in M if len(Q)==2)
F=[(w,q) for w,Q in enumerate(M) for q in Q]
def read(S):
    seen={}
    for w,q in F:
        a=tuple(q[i] for i in S)
        if a in seen and seen[a]!=w: return False
        seen[a]=w
    return True
assert [S for S in combinations(range(7),6) if read(S)]==[(1,2,3,4,5,6)]
# A five-coordinate decoder would provide two different six-coordinate extensions.
q=[Q[0] for Q in M]
@cache
def opt(W,I):
    if len(W)<=1: return 0
    out=99
    for i in I:
        groups={}
        for w in W: groups.setdefault(q[w][i],[]).append(w)
        if len(groups)>1:
            out=min(out,1+max(opt(tuple(G),tuple(j for j in I if j!=i))
                              for G in groups.values()))
    return out
assert opt(tuple(range(128)),tuple(range(7)))==6
```

The phase-product budget measures an independent rectangular menu, not the information actually read. The same certificate can spend 1440 Cartesian possibilities, use 152 successful marked states, and require only six coordinate reads, as three different exact counts.
