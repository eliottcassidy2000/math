# At cap 43 the six-contrast bank needs at least 576 possible phase vectors

This extends [Euler's seven-common-name bound](https://github.com/eliottcassidy2000/math/blob/1664b796d1600ba09f18fc95c9549b5c5b7bd48a/research/gilbreath-seven-common-prime-names-free-phase-caps.md) for the undilated palette (1152,1158). Here each named prime has a fixed *menu* of permitted residues and a word picks from the menus. The phase budget is the product of menu sizes. At cap 43, either of the two admissible common seven-name banks needs product at least 576 to cover all 128 optional-hole words. This is only a lower bound on the minimum and does not count the background holes.

For a single bank prime p and word w, form the *extendible residues* E(p,w): those legal phases of p which can cover the entire word in cooperation with the other six primes when their phase menus are unrestricted. Every valid menu at p hits all 128 sets E(p,w). Let t_p be the minimum size of such a hitting set. For the two possible banks the exact vectors, in prime order, are:
- (13,19,23,29,31,41,43): (3,4,2,2,2,2,2).
- (19,23,29,31,37,41,43): (4,2,2,2,3,2,2).

The independent lower bound is 384 in both cases, but none of the individually minimum menus can hit the sixth optional hole in the all-A-missing word (zero-based index 5). In either bank only primes with t_p=2 can hit that hole at all. At least one of them must therefore spend a third phase, so the lower bound rises to 384·3/2=576. This is a joint obstruction not visible by multiplying the separate menu minima or just counting the 128 words.

## Replay

```python
from functools import lru_cache
for P,t in [((13,19,23,29,31,41,43),(3,4,2,2,2,2,2)),
            ((19,23,29,31,37,41,43),(4,2,2,2,3,2,2))]:
    E=[[] for p in P]
    W=[]
    for w in range(128):
        T={1155*j for j in range(8)}|{7*1155+576}
        H=[]
        for j in range(7):
            z=(1155*j+576,1155*(j+1)-576)
            bit=(w>>j)&1
            H.append(z[bit]);T.add(z[1-bit])
        O=[]
        for p in P:
            F={z%p for z in T}
            O.append([(-1 if r in F else sum(1<<j for j,z in enumerate(H) if z%p==r))
                      for r in range(p)])
        W.append(O)
        for i,p in enumerate(P):
            G={0}
            for j,V in enumerate(O):
                if i!=j:
                    G={x|y for x in G for y in set(V) if y>=0}
            E[i].append(sum(1<<r for r,m in enumerate(O[i])
                            if m>=0 and any((m|x)==127 for x in G)))
    for i,p in enumerate(P):
        v=sorted(set(E[i]), key=lambda x:(x.bit_count(),x))
        v=tuple(r for j,r in enumerate(v) if not any(r&z==z for z in v[:j]))
        @lru_cache(None)
        def opt(U):
            if not U: return 0
            return 1+min(opt(tuple(z for z in U if not (z>>r)&1))
                         for r in range(p) if (U[0]>>r)&1)
        assert opt(v)==t[i]
        for r,m in enumerate(W[0][i]):
            if m>=0 and m&32:
                assert t[i]==2
                assert 1+opt(tuple(z for z in v if not (z>>r)&1))>t[i]
```

This result is for optional composite sites only; it neither forces simultaneous prime occurrences nor bounds all Gilbreath rows.
