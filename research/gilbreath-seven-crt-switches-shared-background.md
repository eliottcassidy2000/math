# Gilbreath: a common background with seven independent CRT switches

The [541-prime cutoff](https://github.com/eliottcassidy2000/math/blob/3b34a30f3776b16bac673ac655ba87e6cd3c4043/research/shannon-gilbreath-128-unscaled-common-phase-541-guards.md) keeps the gaps unscaled and shares phases through 23; later guards can vary from word to word. Here is a different tradeoff: exactly seven prime phases vary, one per switch. Every other composite-guard phase is shared. The greedy cutoffs are 617 and 631 for the two sharp palettes, respectively.

Use half-offsets. For a=27 or 39 let U consist of the eight boundaries 105j (0≤j≤7), the final point 735+a, and both internal choices 105j+a and 105(j+1)−a (0≤j<7). Thus |U|=23. The intended word picks exactly one of each internal pair and retains all nine fixed points.

Choose seven primes on which U reduces injectively, and allocate one to each pair of internal sites. At its prime, forbid exactly the half-offset of the unchosen site. All other points of U survive that test. For every other odd guard prime, choose a single class, shared across all 128 words, disjoint from U. This covers the fixed complement of U independently of the seven switches. Force an odd start at prime 2. A forbidden half-offset class r means the start is −2r modulo that prime. CRT gives distinct starts for distinct 7-bit choices modulo the common guard product.

This is reversible on the seven marks: changing one choice changes just its named prime phase, and reading those phases recovers the mask without reading any gap. Seven is optimal *in the binary-phase model*, since d independent two-choice coordinates can distinguish at most 2^d words. This does not claim optimality when a prime may use more than two phases, nor minimum cutoff.

## Exact greedy replay for the shared background

```python
from math import isqrt
P=[p for p in range(3,632,2) if all(p%d for d in range(2,isqrt(p)+1))]
for a, expected, last_expected in (
    (27,[31,37,43,47,71,89,97],617),
    (39,[31,37,41,53,71,89,97],631)
):
    D=735+a
    U={D,*range(0,736,105)}
    for j in range(7):
        U.update([105*j+a,105*(j+1)-a])
    assert len(U)==23
    private=[p for p in P if p>23 and len({u%p for u in U})==23][:7]
    assert private==expected
    W=set(range(D+1))-U
    used=None
    for p in P:
        if p in private: continue
        free=set(range(p))-{u%p for u in U}
        cnt=[0]*p
        for w in W: cnt[w%p]+=1
        r=max(free,key=lambda r:(cnt[r],-r))
        if cnt[r]: used=p
        W={w for w in W if w%p!=r}
        if not W: break
    assert not W and used==last_expected
```

The guard assertions are unconditional for sufficiently large positive starts, where the guarded integers exceed their dividing primes. Dickson is still required to make the surviving sites prime simultaneously. For joint admissibility on all 2048 forms, primes above the guard cutoff and at most 2048 can be given extra **shared** phases disjoint from U (since each such prime exceeds 23). Choose distinct windows spaced by multiples of the common modulus. Any larger prime automatically misses a residue of the union. Thus the seven-coordinate dependency is retained even when adding those admissibility phases, and the construction is still about bulk windows rather than the leading wall at 2.
