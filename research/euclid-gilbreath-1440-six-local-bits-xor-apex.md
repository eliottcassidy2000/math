# Six local yes/no tests give the exact apex on the 1440 phase bank

The [exact-coordinate theorem](https://github.com/eliottcassidy2000/math/blob/eae1cdf6eec2a4a075e55bd8aed501a6680109c2/research/euclid-gilbreath-1440-apex-readout-versus-word.md) says that reading fewer complete prime coordinates cannot distinguish the two apexes without reconstructing the switch word. Keeping the number of primes but changing **what is read** at each prime does work.

On the [152 successful marked phase tapes](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md), the depth-14 raw apex divided by six is **the XOR** of these six membership predicates in half-offset phase coordinates:

| Prime | Return one precisely on |
|---:|:---|
|19|6, 12|
|23|19|
|29|18|
|31|7|
|41|5, 30|
|43|14, 30, 39|

Prime 13 is not read. All 64 possible six-bit outputs are realized: 24 fibers contain one switch word, 24 contain two, eight contain three, and eight contain four. Every fiber is apex-homogeneous. The combined alphabet 64 is optimal for independent fixed coarsenings (one map per prime, Cartesian product of their alphabet sizes): each of the six named primes has an opposite-apex pair differing only there. Thus each of those primes must remain nonconstant.

For comparison, the exact minimum product for recovering the entire switch word is **192**, attained by the following labels in the original menu order. It has 152 occupied states. The two products are readout costs on a fixed optimal guard bank, not alternative costs for arranging the guard bank or prime gaps.

```text
Menu P   13      19        23    29    31    41      43
Word   0 0 0   0 1 2 3   0 1   0 1   0 1   0 1 0   0 1 2 0 1
Apex   0 0 0   0 1 0 1   0 1   0 1   0 1   0 1 1   0 1 1 0 1
```

## Exact replay

Use M and D from the published successful phase-tape replay. The following branch tree ranges over all partitions of each phase alphabet. A pair that still agrees on every selected quotient must be separated later; discard a branch if its product already reaches the best witness. A distinct word pair is forbidden for the word problem, and an opposite-apex pair is forbidden for the apex problem.

```python
from collections import defaultdict, Counter
from itertools import combinations
F = [(w, tuple(D[i].index(q[i]) for i in range(7)))
     for w, Q in enumerate(M) for q in Q]
A = ((0,0,0),(0,1,0,1),(0,1),(0,1),(0,1),(0,1,1),(0,1,1,0,1))
W = ((0,0,0),(0,1,2,3),(0,1),(0,1),(0,1),(0,1,0),(0,1,2,0,1))
def apex(w): return 1 ^ (w.bit_count()%2)
def stamp(q,L): return tuple(L[i][u] for i,u in enumerate(q))
G = defaultdict(set)
for w,q in F:
    z = stamp(q,A)
    assert sum(z)%2 == apex(w)
    G[z].add(w)
assert Counter(map(len,G.values())) == {1:24,2:24,3:8,4:8}
assert len({stamp(q,W) for w,q in F}) == 152
for i in range(1,7):
    assert any(apex(w)!=apex(v) and
               [j for j in range(7) if q[j]!=r[j]]==[i]
               for (w,q),(v,r) in combinations(F,2))
def partitions(n,a=(0,)):
    if len(a)==n: yield a
    else:
        for j in range(max(a)+2): yield from partitions(n,a+(j,))
C = [(q,r) for (w,q),(v,r) in combinations(F,2) if w!=v]
B = [[] for _ in D]
for i,d in enumerate(D):
    for L in partitions(len(d)):
        live = sum(1<<k for k,(q,r) in enumerate(C) if L[q[i]]==L[r[i]])
        B[i].append((1+max(L),live))
order=(6,1,5,0,2,3,4)
def improves(k,live,p):
    if p>=192: return False
    if not live: return True
    if k==7: return False
    return any(improves(k+1,live&b,p*n) for n,b in B[order[k]])
assert not improves(0,(1<<len(C))-1,1)
```

The six local functions also give a new prime-side question: can a named membership condition be certified from a cheap divisibility observation without knowing a successful phase vector? This calculation proves no such transfer. In particular the seven guards concern optional holes in a synthetic tape, not the fixed background holes or actual consecutive primes.
