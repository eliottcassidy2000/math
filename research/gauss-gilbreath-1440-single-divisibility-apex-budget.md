# The six local apex bits cost exactly seven single-residue probes

**Status: exact finite replay.** On the 152 successful phase tapes of the 1440 witness, the depth-14 apex is recovered by six local membership bits, as in [Euclid's bank](https://github.com/eliottcassidy2000/math/blob/15f8da4ace96817a51c5fdf8d9892f2e54d43c82/research/euclid-gilbreath-1440-six-local-bits-xor-apex.md). Replace a membership question by a single question of the form “does prime p cover half-offset v?”, i.e. does the supplied phase equal v modulo p? The exact adaptive worst case is **seven** even if we allow arbitrary offsets, not only switch sites. A fixed seven-probe bank exists using only switch sites. There are precisely eight optimal fixed banks using switch sites after merging probes with identical answer columns.

One concrete bank of (prime, half-offset) pairs is

    (19,579), (23,4041), (29,2886), (31,7506), (41,576),
    (43,1731), (43,5199).

XOR the seven replies and multiply by six. Independently change any of the 23, 29 and 31 probes to the other member of its switch pair and toggle the output parity constant. This gives all eight optimal fixed banks. In particular the direct tests buy the membership answer by letting prime 43 speak twice, not by reading an extra prime.

## Exact replay

Start with P,D,M from the [152 tapes certificate](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md). There are 19 distinct nonzero answer columns in each model (the collections need not be equal). An unresolved support S survives d tests exactly when some probe splits it into two nonempty supports each surviving d−1. At d=0 read whether S has a constant apex.

```python
from functools import cache
from itertools import combinations, product
F=[(w,q) for w,Q in enumerate(M) for q in Q]
U=(1<<len(F))-1
A=sum(1<<i for i,(w,q) in enumerate(F) if 1^(w.bit_count()%2))
B=U^A
V=[1155*j+576+k for j in range(7) for k in (0,3)]
def bank(physical):
    X={}
    for i,p in enumerate(P):
        for v in (V if physical else D[i]):
            col=sum(1<<j for j,(w,q) in enumerate(F) if q[i]==v%p)
            if col not in (0,U): X.setdefault(col,(p,v))
    return X
for physical in (False,True):
    X=bank(physical)
    assert len(X)==19
    @cache
    def feasible(S,d):
        if not(S&A and S&B): return True
        if not d: return False
        for c in X:
            T=S&c
            if T and T!=S and feasible(T,d-1) and feasible(S^T,d-1):
                return True
        return False
    assert not feasible(U,6) and feasible(U,7)

X=bank(True)
win=set()
for C in combinations(X,7):
    cells=[U]
    for c in C:
        cells=[t for s in cells for t in (s&c,s&~c) if t]
    if all(not(s&A and s&B) for s in cells):
        win.add(frozenset(X[c] for c in C))
base={(19,579),(41,576),(43,1731),(43,5199)}
assert win=={frozenset(base|{(23,x),(29,y),(31,z)})
             for x,y,z in product((4041,4044),(2886,2889),(7506,7509))}
for j,(w,q) in enumerate(F):
    v=sum(q[P.index(p)]==x%p for p,x in base|{(23,4041),(29,2886),(31,7506)})
    assert (v&1)==int(bool(A&(1<<j)))
```

The [planned-omission result](https://github.com/eliottcassidy2000/math/blob/c3aae0c3e3da550abca8b841358d6d232637dca8/research/gauss-gilbreath-1440-planned-omission-checksum-frontier.md) prices omitted prime names; this result prices literal elementary observations with names retained. The [Ferrers selective strip](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) suggests making the two reads at the one nontrivial seam. The [reset-two frieze](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/05-knowledge/results/frieze_collatz_reset2_20261007.md) draws the distinction between decoding arithmetic data and certifying its provenance: here the successful-tape promise still remains. In particular this does not establish a similar guard or a sequence of consecutive primes.
