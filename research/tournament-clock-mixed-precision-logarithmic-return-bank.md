# Mixed-precision phase marks need only logarithmically many returns

Let a unimodular periodic transfer of period p start at a coordinate axis, with readings x_j given by the other coordinate after j steps (so x_0=0). Marks lie in [0,N]. Each mark j requires x_j to vanish in a potentially different quotient R/I_(k_j), where I_1 ⊇ I_2 ⊇ ⋯ ⊇ I_K are ideals of a commutative ring. For instance I_k=(ℓ^k) gives heterogeneous ℓ-adic precision. Carry the boundary mark at whatever precision is required; the origin is automatic at every precision.

For each occupied phase r≠0 choose one anchor with **maximum required precision** in that phase and keep its full test. Take origin 0 as the permanent phase-zero anchor. At level k let g_k be the gcd of |j−a_r|/p over marks demanding level k or deeper, where a_r is their phase anchor. An empty or all-zero gcd is zero. For each distinct nonzero g_k, check x_(p g_k) at the deepest level where that gcd occurs.

These tests are equivalent to the original bank, over any R and any ideal chain. In particular, with L=floor(N/p)≥1, they use at most p−1 actual anchors and 1+floor(log_2 L) synthetic return locations, independently of the number of marks and the number of precision levels. For L=0 there are no returns.

## Proof

Fix a level k. If any marked position in a phase demands that level, the full-depth anchor in its phase does too. Modulo I_k, an invertibly transported axis vector is unimodular. When one coordinate vanishes, the other is a unit, so the state generates the entire coordinate line. Therefore the original level-k zero tests are equivalent to the anchors there and to preservation of the initial line by the period matrix to each within-phase difference exponent. These exponents form a subgroup of Z, hence we need exactly the single gcd return condition at that level (none if g_k=0). This is the [uniform-depth integral argument](https://github.com/eliottcassidy2000/math/blob/59d18c8a54561daf12bb14e405ed93fd0d72c401/research/littlewood-tournament-clock-one-synthetic-phase-zero-mark.md) applied with fixed deepest anchors.

As k increases, fewer differences participate; along the positive gcds each one divides the next. If a positive gcd changes, it at least doubles, and no positive gcd exceeds L. Checking a return at the deepest relevant level checks it at every shallower level where it was requested. This proves the claim. The number of different gcd values in this compression can attain the bound: at phase zero, mark positions p,2p,…,2^h p at successively increasing depths. This is not a lower bound on every possible decoder.

Example: phase-zero marks 48,24,18 at depths 8,4,2, with p=3, compress to returns at physical positions 48,24,6 at those respective depths. Replacing them all by the last gcd return either overtests at depth 8 or forgets deeper constraints at depth 2.

## Replay

```python
from math import gcd
from random import Random
def compressed(p, marks, K):
    anchors = {0:(0,K)}
    for j,k in marks:
        r = j%p
        if r not in anchors or anchors[r][1]<k:
            anchors[r] = (j,k)
    returns = {}
    for k in range(1,K+1):
        g = 0
        for j,h in marks:
            if h>=k:
                g = gcd(g,abs(j-anchors[j%p][0])//p)
        if g:
            returns[g] = k
    return list(anchors.values())+[(p*g,k) for g,k in returns.items()]
assert set(compressed(3,[(48,8),(24,4),(18,2)],8)) == {(0,8),(48,8),(24,4),(6,2)}
rng = Random(84)
for _ in range(4000):
    p,K,N = rng.randrange(1,9),rng.randrange(1,10),50
    masses = [rng.randrange(1,5) for _ in range(p)]
    lam = rng.randrange(-10,10)
    marks = [(j,rng.randrange(1,K+1)) for j in range(1,N) if rng.randrange(11)<4]+[(N,K)]
    x = [0,1]
    for j in range(1,N):
        x.append((2-lam*masses[(j-1)%p])*x[-1]-x[-2])
    for ell in (2,3,5):
        def passes(bank): return all(x[j]%ell**k==0 for j,k in bank)
        assert passes(marks)==passes(compressed(p,marks,K))
```

Scope: compatible nested finite congruence tests for a periodic path. This does not construct a global arithmetic-geometric object or prove a section estimate.
