# A 111-bit word no Mondrian Bézout rail can start with

The [free-window result](https://github.com/eliottcassidy2000/math/blob/ed215df79906b3a5d3dd989e42dd30da92c54da7/research/mondrian-24-gap-primtivity-primitive-rail-patch-law.md) realizes every finite coprimality word away from a fixed origin. That freedom is essential. The first positive point of a signed-gap rail for the 24-tile chart is (u,v) with u≤275 or v≤672: otherwise subtract one positive lattice step (275,672). This imposes an exact finite test on prefixes and produces counterexamples for the two signed rails pooled together.

## Finite criterion

Fix the bounded coordinate a, its step D and the other step E. Thus (D,E)=(275,672) or (672,275), and 1≤a≤D. In a prefix of length L, write a_i=a+Di. A prime can force nonprimitivity only if it divides some a_i. For each such p, the allowed set of spoiled positions is selected by the freely chosen other coordinate b modulo p:

    M(p,b) = { i : p divides a_i and b+Ei ≡ 0 mod p }.

When p does not divide D, indices with p|a_i occupy a single class mod p. The mask is either that entire class in the window or empty; both are attainable, even when p divides E. When p divides D and divides a, the masks are the single residue classes mod p, including the empty mask only if some class is missing from the window. These statements use gcd(D,E)=1. An exact nonprimitive set is any union of one mask per prime. The necessity is immediate; for sufficiency the required residues of b combine by CRT, and b can be taken arbitrarily large. Then a≤D ensures index zero really is the first positive point, the signed gap is nonzero, and all L shape comparisons are strict except on finitely many b values (262 forbidden ratios, each hit at most once at any given index with a fixed bounded coordinate). In particular this test does not need to enumerate gaps or assume random residues.

## Counterexamples and replay

Use 1 for nonprimitive and 0 for primitive, reading from the first positive point. No rail can begin with this 111-bit word:

```
110111010010011010110001111000010000010001110100101101000001100111110000110001101101100001010010001101000100010
```

A sufficient negative test already rejects all 947 bounded-coordinate addresses: take the union of **all** masks contained in the required nonprimitive set, even allowing multiple choices for a prime. At each address some required nonprimitive position still remains uncovered. This relaxation proves impossibility; it is not the general sufficient criterion. The 110-bit truncation *is* realizable using bounded vertical scale a=83, as verified by the exact test below. No assertion that 111 is the shortest missing word is made.

There is also a sharp simple family: a prefix consisting of an initial 1 followed by only zeros has maximum length **661**. A prime p dividing both coordinates at the first point must divide the bounded positive coordinate, so p≤661 (largest prime ≤672). It recurs at position p, forbidding a longer prefix. Conversely use bounded vertical coordinate a=661, choose the other coordinate divisible by 661, and use CRT to avoid each other prime mask entirely. Such masks can be empty: no prime dividing D=672 divides 661, and the forced prime 661 has only its initial hit in length 661. The shape walls are again avoided by making the other coordinate large.

```python
from collections import defaultdict
from itertools import product
W = "110111010010011010110001111000010000010001110100101101000001100111110000110001101101100001010010001101000100010"

def primes(n):
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=1
    if n>1:
        yield n

def check(word, exact):
    L=len(word)
    want=sum(1<<i for i,b in enumerate(word) if b=="1")
    out=[]
    for D in (275,672):
        for a in range(1,D+1):
            by=defaultdict(int)
            for i in range(L):
                for p in primes(a+D*i):
                    by[p] |= 1<<i
            free=0
            forced=[]
            for p,M in by.items():
                if D%p:
                    if not (M & ~want):
                        free |= M
                else:
                    R=[0]*p
                    for i in range(L):
                        R[i%p] |= 1<<i
                    forced.append([x for x in set(R) if not x & ~want])
            if any(not f for f in forced):
                continue
            if not exact:
                for f in forced:
                    for z in f:
                        free |= z
                if free==want:
                    out.append((D,a))
            else:
                for masks in product(*forced):
                    x=free
                    for z in masks:
                        x |= z
                    if x==want:
                        out.append((D,a))
                        break
    return out

assert len(W)==111 and W.count("1")==49
assert not check(W,False)
assert (672,83) in check(W[:-1],True)
```

This contrasts two distinct filters: primitive shape failures are a [finite point set](https://github.com/eliottcassidy2000/math/blob/3e479d4cbb5a81d677d901549b18e7f18df64a06/research/mondrian-primitive-fixed-gap-shape-collision-exact-delay.md), whereas first-candidate arithmetic retains position-specific congruences even when all the shape walls are avoidable. The same union-of-local-masks viewpoint suggests a comparison with bounded-drift prime wheels, but the CRT here guarantees coprimality, not primality.
