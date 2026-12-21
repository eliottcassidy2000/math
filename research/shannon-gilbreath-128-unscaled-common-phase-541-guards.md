# One hundred small primes guard the unscaled 128-word Gilbreath trade

For the two sharp palettes found by [Lagrange](https://github.com/eliottcassidy2000/math/blob/3ebe46d539f3edef999f477589d3f16f02611847/research/lagrange-gilbreath-seven-switch-minimum-palette-without-dilation.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/ae611ec8cabd3b4cb504d83174c8e4f00fe2e143/research/hadamard-gilbreath-undilated-switch-bank-dickson.md), **every undesired site of all 128 windows can be guarded using only primes ≤541**, with the additional constraint that every window has the same starting phase through 23. No fresh prime longer than a window is needed. The Dickson realization is still conditional; the guard certificate is exact and unconditional.

Work in even-site coordinates, so the pair span is 105 and the short gap a is 27 or 39. In mask w the 16 desired sites are {105j:0≤j≤7}, one of 105j+a or 105(j+1)−a at each j=0,…,6, and 735+a. For each odd prime, choose a residue of half-offsets disjoint from the desired sites. At primes ≤23 enforce the same chosen class over all 128 words, maximizing the total new guards. Above 23 choose greedily for each word separately. The smallest residue breaks ties. At a prime p with chosen half-offset residue r, set the actual start c≡−2r mod p. Set c≡1 mod 2 for every window, so all odd offsets become composite. Separately chosen c can be spaced as far apart as needed by adding multiples of M=prod_(p≤541) p.

The shared half-offset classes at p=3,5,7,11,13,17,19,23 are (1,1,2,10,11,7,15,8) for a=27 and (1,3,1,10,11,2,5,1) for a=39. The last masks to finish are 32 and 64 respectively, both at p=541. This is an upper bound for the cutoff, not a proof no other phase bank finishes earlier.

```python
from math import isqrt
P=[p for p in range(3,542,2) if all(p%d for d in range(2,isqrt(p)+1))]
assert len(P)==99
for a, last in [(27,32),(39,64)]:
    D=735+a
    T=[{D,*range(0,736,105),
        *(105*j+(105-a if (w>>j)&1 else a) for j in range(7))}
       for w in range(128)]
    U=[set(range(D+1))-t for t in T]
    last_nonempty=None
    for p in P:
        forbidden=[{s%p for s in t} for t in T]
        count=[ [sum(s%p==r for s in u) for r in range(p)] for u in U]
        if p<=23:
            r=max(set(range(p))-set.union(*forbidden),
                  key=lambda r:(sum(c[r] for c in count),-r))
            R=[r]*128
        else:
            R=[max(set(range(p))-f,key=lambda r:(c[r],-r))
               for f,c in zip(forbidden,count)]
        last_nonempty=[i for i,u in enumerate(U) if u]
        U=[{s for s in u if s%p!=r} for u,r in zip(U,R)]
    assert last_nonempty==[last] and not any(U)
```

For comparison, without demanding the common phase, this deterministic greedy policy on a=27 finishes only at 563. Sharing the early residue is not inherently a cost: for these words it improves the worst-case greedy outcome. This is a finite example of a useful common CRT cut, unlike the signed Collatz mod-21 seam where the two desired gauges cannot be shared. The adaptive stage is a true spare-capacity step: use the same prime resource but different window-local readouts after the early joint constraints have been paid.

Finally, the jointly designated linear forms have 2,048 sites. At all primes dividing M they avoid zero by construction. For primes between 541 and 2,048 add admissibility-only phases, choosing a missing class independently for each window; a local 16-site pattern always misses some class there. At primes larger than 2,048 the full union is too small to exhaust the wheel. Thus Dickson applies and the guard bound concerns composite suppression, not the extra small-prime phases needed for joint admissibility.
